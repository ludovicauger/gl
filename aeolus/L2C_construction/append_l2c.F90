module Append_L2C
  !  #[ Documentation
  ! ----------------------
  ! This module serves two main purposes:
  !
  ! * Checks the consistency between the Aeolus L2B product generated
  !   by the standalone L2B processor and IFS subroutine version of
  !   the L2B processor.
  !
  ! * If the L2B product is reasonably consistent between both versions,
  !   fill the L2C elements in the L2BC datasets of the standalone product
  !   with the L2C data generated in the IFS analysis run.
  !
  !
  ! L2BC input file format
  ! ----------------------
  !
  !   First row consists of the following 14 column names:
  !     'seqno', 'date', 'time', 'channel', 'lat_cog', 'lon_cog', 'los_azimuth',
  !     'hlos', 'hlos_err', 'bin2b', 'hlos_method', 'bg_hlos', 'bg_hlos_error',
  !     'an_hlos'
  !   Subsequent rows contain corresponding values or NULL for missig data.
  !   Rows are expected to be sorted by seqno, date, time, channel, bin2b
  !   and hlos_method.
  !     IMPORTANT: if the entire BRC has no valid observations it still has to
  !   be present in the input file (with missing data written as NULL) - i.e
  !   for every BRC in the standalone processor product we require
  !   corresponding BRC to be present in the subroutine processor output.
  !   (see also comments in the ParseBin() subroutine).
  !
  !     For an odb query producing a file in the described format, see for
  !   example aeolus/L2C_construction/create_testinput script.
  !
  ! History
  ! ----------------------
  ! Initial version: Blazej Krzeminski, ECMWF,  10-Aug-2010
  !
  ! Modifications:
  ! 11-Oct-2010 C. Payan     Adapt for NEC-SX optimization
  ! 02-Dec-2010 J. de Kloe   make 2 int-to-real conversions explicit,
  !                          and a small bugfix
  ! 18-Nov-2011 J. de Kloe   move bit handling to the helper routines
  !                          ee_bit_set, ee_bit_clear, ee_bit_test
  ! 24-Nov-2011 J. de Kloe   adapt to modified L2C_PCD structure
  ! 15-Mar-2012 J. de Kloe   some modifications in a first attempt to get
  !                          this one compiled for the new datastructure
  !
  !  #]
  !  #[ modules used
  use ParKind1, only:

  use Numerics, only: &
      r8_

  use Lexer, only: &
      lexer_type, lexer_init, lexer_gettoken, &
      lexer_ungettoken, tok_real, tok_int, &
      tok_word, tok_newline, tok_eof, &
      lexer_err_ioerr, lexer_err_msg, &
      ctype_symb

  use L2BC_DataStructure, only: &
      L2BC_HDR_DataType, L2BC_BRC_DataType

  use ErrorHandler, only: &
      no_error, error_reading_file

  use LunManager, only: &
      get_lun, free_lun, fileunit_stdout

  use EE_CFI_DataTypes, only: &
      ee_bit_set, ee_bit_clear, ee_bit_test, &
      IntAs, IntAuc, FAdoxy, &
      missing_indicator_IntAs, &
      missing_indicator_IntAl, &
      missing_indicator_IntAuc, &
      missing_indicator_FAdoxy, &
      IntAuc, IntAl, &
      SetFAdoFull_or_Missing, &
      SetIntAs_or_Missing, maxlen_IntAs

  use LatLon_Handling, only: &
      get_distance_grcircle

  use Logging, only: logmsg, log_error, log_warn, &
      log_info, log_progress, log_debug

  use AeolusConstants, only: N_Range_Gates

  !  #]
  !  #[ types, variables and parameters
  implicit none

  integer, parameter :: max_obs_type = 5
  integer, parameter :: stand_l2bp   = 1
  integer, parameter :: subrt_l2bp   = 2

  !Limits of acceptable differences between
  !standalone and subroutine generated output

  real   , parameter      :: geoloc_maxdiff   = 1.0    !km
  real   , parameter      :: azimuth_maxdiff  = 1.0    !deg
  integer, parameter      :: hlos_maxdiff     = 1      !cm/s
  real   , parameter      :: hloserr_maxdiff  = 0.01   !m/s

  type subrtobs_type
    integer               :: seqno                     !numeric
    integer               :: date                      !yyyymmdd
    integer               :: time                      !hhmmss
    integer               :: channel                   !numeric
    integer(kind=intAl)   :: latitude_cog              !degrees N * 10^6
    integer(kind=intAl)   :: longitude_cog             !degrees N * 10^6
    real(kind=FAdoxy)     :: los_azimuth               !degrees
    integer(kind=intAs)   :: wind_velocity             !cm/s
    real(kind=FAdoxy)     :: hlos_error_estimate       !m/s
    integer               :: bin2b                     !numeric
    integer(kind=intAuc)  :: obs_type                  !numeric
    integer(kind=intAs)   :: background_hlos           !cm/s
    integer(kind=intAs)   :: background_hlos_error     !cm/s
    integer(kind=intAs)   :: analysis_hlos             !cm/s
  end type

  type subrt_bin_type
    type (subrtobs_type)  :: stored_obs
    logical               :: obs_is_stored
    type (subrtobs_type)  :: obs(max_obs_type)    !array for a single bin
    integer               :: nobs                 !number of actual obs in a bin
  end type

  type obs_stats_type
    integer :: n_obs(2)        !number of valid standalone and subrt obs
    integer :: n_orphans(2)    !number of orphaned obs (stand and subrt)
    integer :: n_consistent    !counter for consistent data (same for STAND and SUBRT!)
    !more detailed statistics of inconsistent data:
    integer :: geoloc          !counter for inconsistent geolocation data
    integer :: hlos            !counter for inconsistent wind retrievals
    integer :: hlos_err        !counter for inconsistent wind retrieval errors
  end type

  type bin_stats_type
    type (obs_stats_type), pointer :: obs(:)
  end type

  type stats_type
    integer :: n_obs
    type (bin_stats_type), pointer :: bin(:)
  end type

  integer, save :: inull
  real, save    :: rnull

  !  #]
contains
  !=============================================================
  !      MAIN SUBROUTINE CALLED FROM L2C_PROCESSOR PROGRAM
  !=============================================================
  subroutine AppendL2C (L2BC_Headers, L2BC, odbcontents_path, error_flag)
    !  #[
    type(L2BC_HDR_DataType), intent(inout) :: L2BC_Headers
    type(L2BC_BRC_DataType), intent(inout) :: L2BC
    character(len=256)   :: odbcontents_path
    integer, intent(out) :: error_flag

    ! local variables
    type (subrt_bin_type):: subrt_bin       !structure for a single subrt bin
    type (lexer_type)    :: lex             !lexer object
    type(stats_type)     :: mie_stats       !Mie data consistency statistics
    type(stats_type)     :: rayleigh_stats  !Rayleigh data consistency stats
    integer              :: unit            !unit number
    logical              :: err             !error flag for parser calls
    logical              :: eof             !end of file flag
    integer              :: iBRC            !basic repeat cycle
    integer              :: ibin            !bin number
    integer              :: standalone_nwinds ! num L2B wind results (stand.)
    integer              :: subroutine_nwinds ! num L2B wind results (subr.)
    !actual input arguments for MatchSiblingObservations()
    integer(kind=intAuc) :: standalone_obstype
    logical              :: standalone_valid

    real(kind=FAdoxy)    :: lat1, lon1, lat2, lon2
    integer(kind=intAs)  :: x1_intAs, x2_intAs
    real(kind=FAdoxy)    :: x1_FAdoxy, x2_FAdoxy
    character(len=30)    :: s1, s2, s3, s4
    logical              :: geoloc_consistent
    logical              :: numvals_consistent
    integer              :: iobs, jobs
    integer              :: obstype = 0


    rnull = huge(lex%rval)
    inull = huge(lex%ival)

    call InitSubrtBin (subrt_bin)
    call InitStats (mie_stats)
    call InitStats (rayleigh_stats)

    unit = get_lun()
    open (unit=unit, file=odbcontents_path, status="OLD", err=997)

    call lexer_init(lex, unit)
    lex%path = odbcontents_path ! Remember input file name (for error msgs)
    lex%ctype(10) = ctype_symb  ! We want newlines (ASCII=10) to be tokenized
                                ! (default behavior is to ignore newlines)

    call ParseHeader (lex, err);  if (err) goto 999
;

    write (*,'(A10)') "REALACC(4)"


    standalone_nwinds = size(L2BC%Mie_MDS)

    do iwind = 1, standalone_nwinds

       call ParseBin (lex, subrt_bin, eof, err);
;       if (err) goto 999
       if (eof) goto 996

       ! todo: repair this if needed
       subroutine_nwinds = subrt_bin%nobs

       standalone_obstype = L2BC%Mie_MDS(iwind)%WindResult%observation_type
       standalone_valid   = L2BC%Mie_MDS(iwind)%WindResult%Validity_Flag

       !call MatchSiblingObservations (stand_obstype, stand_valid, stand_nobs, &
       !                               subrt_bin, ibin, sibling_of_stand,      &
       !                               sibling_of_subrt, mie_stats)
       
       !if (any(sibling_of_stand(1:stand_nobs) == 0) .or. &
       !     any(sibling_of_subrt(1:subrt_nobs) == 0)) then
       !   !print warnings and skip this pair of bins.
       !   call PrintObsMatchError ("Mie", iBRC, ibin, sibling_of_stand, &
       !                       stand_nobs, sibling_of_subrt, subrt_nobs)
       !endif

       !if (sibling_of_stand(iobs) == 0) then
       !   !Sibling is missing for this observation; set flag
       !   !and skip to the nex observation
       !   call SetMieObsQCFlag(L2BC, iBRC, ibin, iobs)
       !   cycle
       !endif

       !jobs = sibling_of_stand(iobs)
       !obstype = stand_obstype(iobs)

       ! Consistency check for Mie geolocation data
       
       numvals_consistent = .true. !reset flag
       geoloc_consistent = .true. !reset flag

       lat1 = IntAl2FAdoxy(L2BC%Geoloc_ADS(iwind)%WindResult_Geolocation%&
                                Latitude_COG,  scale=1.E-6)
       lon1 = IntAl2FAdoxy(L2BC%Geoloc_ADS(iwind)%WindResult_Geolocation%&
                                Longitude_COG, scale=1.E-6)
       lat2 = IntAl2FAdoxy(subrt_bin%obs(jobs)%latitude_cog,  scale=1.E-6)
       lon2 = IntAl2FAdoxy(subrt_bin%obs(jobs)%longitude_cog, scale=1.E-6)

       if (get_distance_grcircle (lat1,lon1,lat2,lon2) > geoloc_maxdiff) then
          geoloc_consistent = .false.
          call SetFAdoFull_or_Missing(lat1,s1,error_flag);
;          if (error_flag .ne. no_error) goto 998
          call SetFAdoFull_or_Missing(lon1,s2,error_flag);
;          if (error_flag .ne. no_error) goto 998
          call SetFAdoFull_or_Missing(lat2,s3,error_flag);
;          if (error_flag .ne. no_error) goto 998
          call SetFAdoFull_or_Missing(lon2,s4,error_flag);
;          if (error_flag .ne. no_error) goto 998
          call PrintConsistencyError(iBRC,ibin,iobs, &
               "Inconsistent Mie lat/lon       : STAND:" // trim(s1(1:10)) //&
               "/" // trim(s2(1:10)) // ", SUBRT:" // trim(s3(1:10)) // "/"//&
               trim(s4(1:10)))
       endif
       
       x1_FAdoxy = L2BC%Geoloc_ADS(iwind)% Mie_Geolocation(iobs)% &
            Height_Bin(ibin)%LOS_azimuth
       x2_FAdoxy = subrt_bin%obs(jobs)%los_azimuth

          if (abs(x1_FAdoxy - x2_FAdoxy) > azimuth_maxdiff) then
            geoloc_consistent = .false.
            call SetFAdoFull_or_Missing(x1_FAdoxy,s1,error_flag);
;            if (error_flag .ne. no_error) goto 998
            call SetFAdoFull_or_Missing(x2_FAdoxy,s2,error_flag);
;            if (error_flag .ne. no_error) goto 998
            call PrintConsistencyError(iBRC,ibin,iobs, &
                 "Inconsistent Mie LOS Azimuth   : STAND:" // trim(s1(1:10)) //&
                 ", SUBRT:" // trim(s2(1:10)))
          endif

          if (.not.geoloc_consistent) then
            mie_stats%bin(ibin)%obs(obstype)%geoloc = &
            mie_stats%bin(ibin)%obs(obstype)%geoloc + 1
            numvals_consistent = .false.
          endif


          ! Consistency check for Mie HLOS wind velocity retrieval


          x1_IntAs = L2BC%Mie_MDS(iwind)%Mie_Profile(iobs)%Height_Bin(ibin)% &
                     Mie_Wind_Velocity
          x2_IntAs = subrt_bin%obs(jobs)%wind_velocity

          if (x1_IntAs .ne. x2_intAs ) then
            numvals_consistent = .false.
            s1=" "; s2=" "
;            call SetIntAs_or_Missing(x1_IntAs,s1(1:maxlen_IntAs),error_flag);
;            if (error_flag .ne. no_error) goto 998
            call SetIntAs_or_Missing(x2_IntAs,s2(1:maxlen_IntAs),error_flag);
;            if (error_flag .ne. no_error) goto 998
            call PrintConsistencyError(iBRC,ibin,iobs, &
                 "Inconsistent Mie Wind          : STAND:" // trim(s1(1:10)) //&
                 ", SUBRT:" // trim(s2(1:10)))
            mie_stats%bin(ibin)%obs(obstype)%hlos = &
            mie_stats%bin(ibin)%obs(obstype)%hlos + 1
          endif


          ! Consistency check for Mie wind velocity retrieval error estimation


          x1_FAdoxy = L2BC%Wind_PCD_ADS(iwind)%&
                      Mie_Processing_QC%Obs_Mie_QC(iobs)% &
                      Obs_Mie_Bin_QC(ibin)%Hlos_Error_Estimate
          x2_FAdoxy = subrt_bin%obs(iobs)%hlos_error_estimate

          if (abs(x1_FAdoxy - x2_FAdoxy) > hloserr_maxdiff) then
            numvals_consistent = .false.
            s1=" "; s2=" "
;            call SetFAdoFull_or_Missing(x1_FAdoxy,s1,error_flag);
;            if (error_flag .ne. no_error) goto 998
            call SetFAdoFull_or_Missing(x2_FAdoxy,s2,error_flag);
;            if (error_flag .ne. no_error) goto 998
            call PrintConsistencyError(iBRC,ibin,iobs, &
                 "Inconsistent Mie HLOS Wind Err : STAND:" // trim(s1(1:10)) //&
                 ", SUBRT:" // trim(s2(1:10)))
            mie_stats%bin(ibin)%obs(obstype)%hlos_err = &
            mie_stats%bin(ibin)%obs(obstype)%hlos_err + 1
          endif



          if (.not.numvals_consistent) then
            !This pair of observatons is inconsistent;
            !raise a flag and skip to the next pair.
            call SetMieObsQCFlag(L2BC, iBRC, ibin, iobs)
            cycle
          else
            mie_stats%bin(ibin)%obs(obstype)%n_consistent = &
            mie_stats%bin(ibin)%obs(obstype)%n_consistent + 1
          endif


          ! Fill Mie L2C elements


          !L2BC%Assim_PCD_ADS(iwind)%L2C_Mie_Quality_Params(iobs)% &
          !            Obs_Type = subrt_bin%obs(iobs)%obs_type

          !L2BC%Assim_PCD_ADS(iwind)%L2C_Mie_Quality_Params(iobs)% &
          !           L2B_Mie_Obs_Screening% L2B_Mie_Obs_QC = ...

          !L2BC%Assim_PCD_ADS(iwind)%L2C_Mie_Quality_Params(iobs)% &
          !           L2B_Mie_Obs_Screening% L2B_Mie_Obs_QC_Flags = ...

          L2BC%Assim_PCD_ADS(iwind)% L2C_Mie_Quality_Params(iobs)% &
          L2C_Mie_Bin_QC(ibin)% Assimilation_Model_PCD% &
          Background_hlos = subrt_bin%obs(iobs)%background_hlos

          L2BC%Assim_PCD_ADS(iwind)% L2C_Mie_Quality_Params(iobs)% &
          L2C_Mie_Bin_QC(ibin)% Assimilation_Model_PCD% &
          Background_hlos_error = subrt_bin%obs(iobs)%background_hlos_error

          !L2BC%Assim_PCD_ADS(iwind)% L2C_Mie_Quality_Params(iobs)% &
          !           L2C_Mie_Bin_QC(ibin)% Assimilation_Model_PCD% &
          !           L2B_hlos_reliability = ...

          L2BC%Assim_PCD_ADS(iwind)%L2C_Mie_Quality_Params(iobs)% &
          L2C_Mie_Bin_QC(ibin)% Assimilation_Model_PCD% &
          Analysis_hlos = subrt_bin%obs(iobs)%analysis_hlos

          !L2BC%Assim_PCD_ADS(iwind)%L2C_Mie_Quality_Params(iobs)% &
          !           L2C_Mie_Bin_QC(ibin)% Assimilation_Model_PCD% &
          !           Zonal_Wind_Background_Error = ...

          L2BC%Mie_VecWind_MDS(iwind)%N_Obs_Mie_Actual = &
          L2BC%Mie_MDS(iwind)%N_Obs_Mie_Actual

          !L2BC%Mie_VecWind_MDS(iwind)%MieVec_Profile(iobs)% Obs_Type = ...

          !L2BC%Mie_VecWind_MDS(iwind)%MieVec_Profile(iobs)% &
          !     Height_Bin_VecWind(ibin)% Validity_Flag = ...

          !L2BC%Mie_VecWind_MDS(iwind)%MieVec_Profile(iobs)% &
          !     Height_Bin_VecWind(ibin)% Background_Zonal_WindVeloc = ...

          !L2BC%Mie_VecWind_MDS(iwind)%MieVec_Profile(iobs)% &
          !     Height_Bin_VecWind(ibin)% Background_Meridional_WindVeloc = ...

          !L2BC%Mie_VecWind_MDS(iwind)%MieVec_Profile(iobs)% &
          !     Height_Bin_VecWind(ibin)% Analysis_Zonal_WindVeloc = ...

          !L2BC%Mie_VecWind_MDS(iwind)%MieVec_Profile(iobs)% &
          !     Height_Bin_VecWind(ibin)% Analysis_Meridional_WindVeloc = ...


        enddo   !iobs
      enddo   !ibin


      standalone_nwinds = size(L2BC%Rayleigh_MDS)

      do ibin = 1, N_Range_Gates

        call ParseBin (lex, subrt_bin, eof, err);
;        if (err) goto 999
        if (eof) goto 996

        subrt_nobs = subrt_bin%nobs

        do iobs = 1, stand_nobs
          stand_obstype(iobs) = L2BC(iBRC)%Rayleigh_MDS% &
                                Rayleigh_Profile(iobs)%Obs_Type
          stand_valid(iobs)   = L2BC(iBRC)%Rayleigh_MDS%Rayleigh_Profile(iobs)%&
                                Height_Bin(ibin)%Validity_Flag
        enddo

        call MatchSiblingObservations (stand_obstype, stand_valid, stand_nobs, &
                                       subrt_bin, ibin, sibling_of_stand,      &
                                       sibling_of_subrt, rayleigh_stats)

        if (any(sibling_of_stand(1:stand_nobs) == 0) .or. &
            any(sibling_of_subrt(1:subrt_nobs) == 0)) then
          !Some observations do not have siblings;
          call PrintObsMatchError ("Rayleigh", iBRC, ibin, sibling_of_stand, &
                                   stand_nobs, sibling_of_subrt, subrt_nobs)
        endif

        !otherwise proceed to check the consistency of bins:


        do iobs = 1, stand_nobs

          if (sibling_of_stand(iobs) == 0) then
            !Sibling is missing for this observation; set flag
            !and skip to the nex observation
            call SetRayleighObsQCFlag(L2BC, iBRC, ibin, iobs)
            cycle
          endif

          jobs = sibling_of_stand(iobs)
          obstype = stand_obstype(iobs)


          ! Consistency check for Rayleigh geolocation data
          ! (latitude, longitude and LOS_azimuth)

          geoloc_consistent = .true.  !reset flag
          numvals_consistent = .true. !reset flag

          lat1 = IntAl2FAdoxy (L2BC(iBRC)%Geoloc_ADS%Rayleigh_Geolocation(iobs)&
                 %Height_Bin(ibin)%Latitude_COG,  scale=1.E-6)
          lon1 = IntAl2FAdoxy (L2BC(iBRC)%Geoloc_ADS%Rayleigh_Geolocation(iobs)&
                 %Height_Bin(ibin)%Longitude_COG, scale=1.E-6)
          lat2 = IntAl2FAdoxy (subrt_bin%obs(jobs)%latitude_cog,  scale=1.E-6)
          lon2 = IntAl2FAdoxy (subrt_bin%obs(jobs)%longitude_cog, scale=1.E-6)

          if (get_distance_grcircle (lat1,lon1,lat2,lon2) > geoloc_maxdiff) then
            geoloc_consistent = .false.
            call SetFAdoFull_or_Missing (lat1,s1,error_flag)
            if (error_flag .ne. no_error) goto 998
            call SetFAdoFull_or_Missing (lon1,s2,error_flag)
            if (error_flag .ne. no_error) goto 998
            call SetFAdoFull_or_Missing (lat2,s3,error_flag)
            if (error_flag .ne. no_error) goto 998
            call SetFAdoFull_or_Missing (lon2,s4,error_flag)
            if (error_flag .ne. no_error) goto 998
            call PrintConsistencyError (iBRC,ibin,iobs, &
                 "Inconsistent Rayleigh lat/lon       : STAND:"//trim(s1(1:10))&
                 // "/" // trim(s2(1:10)) // ", SUBRT:" // trim(s3(1:10))      &
                 // "/" // trim(s4(1:10)))
          endif

          x1_FAdoxy = L2BC(iBRC)%Geoloc_ADS%Rayleigh_Geolocation(iobs)% &
                      Height_Bin(ibin)%LOS_azimuth
          x2_FAdoxy = subrt_bin%obs(jobs)%los_azimuth

          if (abs(x1_FAdoxy - x2_FAdoxy) > azimuth_maxdiff) then
            geoloc_consistent = .false.
            call SetFAdoFull_or_Missing (x1_FAdoxy,s1,error_flag)
            if (error_flag .ne. no_error) goto 998
            call SetFAdoFull_or_Missing (x2_FAdoxy,s2,error_flag)
            if (error_flag .ne. no_error) goto 998
            call PrintConsistencyError (iBRC,ibin,iobs, &
                 "Inconsistent Rayleigh LOS Azimuth   : STAND:"//trim(s1(1:10))&
                 // ", SUBRT:" // trim(s2(1:10)))
          endif

          if (.not.geoloc_consistent) then
            rayleigh_stats%bin(ibin)%obs(obstype)%geoloc = &
            rayleigh_stats%bin(ibin)%obs(obstype)%geoloc + 1
            numvals_consistent = .false.
          endif


          ! Consistency check for Rayleigh HLOS wind retrieval


          x1_IntAs = L2BC(iBRC)%Rayleigh_MDS%Rayleigh_Profile(iobs)% &
                     Height_Bin(ibin)%Rayleigh_Wind_Velocity
          x2_IntAs = subrt_bin%obs(jobs)%wind_velocity

          if (abs(x1_IntAs - x2_IntAs) > hlos_maxdiff) then
            numvals_consistent = .false.
            s1=" "; s2=" "
;            call SetIntAs_or_Missing (x1_IntAs,s1(1:maxlen_IntAs),error_flag)
            if (error_flag .ne. no_error) goto 998
            call SetIntAs_or_Missing (x2_IntAs,s2(1:maxlen_IntAs),error_flag)
            if (error_flag .ne. no_error) goto 998
            call PrintConsistencyError (iBRC,ibin,iobs, &
                 "Inconsistent Rayleigh HLOS Wind     : STAND:"//trim(s1(1:10))&
                 // ", SUBRT:" // trim(s2(1:10)))
            rayleigh_stats%bin(ibin)%obs(obstype)%hlos = &
            rayleigh_stats%bin(ibin)%obs(obstype)%hlos + 1
          endif


          ! Consistency check for Rayleigh HLOS wind retrieval error estimation


          x1_FAdoxy = L2BC(iBRC)%Wind_PCD_ADS%&
               Rayleigh_Processing_QC%Obs_Rayleigh_QC(iobs)%&
               Obs_Rayleigh_Bin_QC(ibin)%Hlos_Error_Estimate
          x2_FAdoxy = subrt_bin%obs(iobs)%hlos_error_estimate

          if (abs(x1_FAdoxy - x2_FAdoxy) > hloserr_maxdiff) then
            numvals_consistent = .false.
            s1=" "; s2=" "
;            call SetFAdoFull_or_Missing (x1_FAdoxy,s1,error_flag);
;            if (error_flag .ne. no_error) goto 998
            call SetFAdoFull_or_Missing (x2_FAdoxy,s2,error_flag);
;            if (error_flag .ne. no_error) goto 998
            call PrintConsistencyError (iBRC,ibin,iobs, &
                 "Inconsistent Rayleigh HLOS Wind Err : STAND:"//trim(s1(1:10))&
                 // ", SUBRT:" // trim(s2(1:10)))
            rayleigh_stats%bin(ibin)%obs(obstype)%hlos_err = &
            rayleigh_stats%bin(ibin)%obs(obstype)%hlos_err + 1
          endif



          if (.not.numvals_consistent) then
            !This pair of observations is inconsistent;
            !Set the flag and skip to the next pair of obs
            call SetRayleighObsQCFlag(L2BC, iBRC, ibin, iobs)
            cycle
          else
            rayleigh_stats%bin(ibin)%obs(obstype)%n_consistent = &
            rayleigh_stats%bin(ibin)%obs(obstype)%n_consistent + 1
          endif


          ! Fill Rayleigh L2C elements


          !L2BC(iBRC)% Assim_PCD_ADS% L2C_Rayleigh_Quality_Params(iobs)% &
          !            Obs_Type = subrt_bin%obs(iobs)%obs_type

          !L2BC(iBRC)% Assim_PCD_ADS% L2C_Rayleigh_Quality_Params(iobs)% &
          !           L2B_Rayleigh_Obs_Screening% L2B_Rayleigh_Obs_QC = ...

          !L2BC(iBRC)% Assim_PCD_ADS% L2C_Rayleigh_Quality_Params(iobs)% &
          !           L2B_Rayleigh_Obs_Screening% L2B_Rayleigh_Obs_QC_Flags = ...

          L2BC(iBRC)% Assim_PCD_ADS% L2C_Rayleigh_Quality_Params(iobs)% &
          L2C_Rayleigh_Bin_QC(ibin)% Assimilation_Model_PCD% &
          Background_hlos = subrt_bin%obs(iobs)%background_hlos

          L2BC(iBRC)% Assim_PCD_ADS% L2C_Rayleigh_Quality_Params(iobs)% &
          L2C_Rayleigh_Bin_QC(ibin)% Assimilation_Model_PCD% &
          Background_hlos_error = subrt_bin%obs(iobs)%background_hlos_error

          !L2BC(iBRC)% Assim_PCD_ADS% L2C_Rayleigh_Quality_Params(iobs)% &
          !           L2C_Rayleigh_Bin_QC(ibin)% Assimilation_Model_PCD% &
          !           L2B_hlos_reliability = ...

          L2BC(iBRC)% Assim_PCD_ADS% L2C_Rayleigh_Quality_Params(iobs)% &
          L2C_Rayleigh_Bin_QC(ibin)% Assimilation_Model_PCD% &
          Analysis_hlos = subrt_bin%obs(iobs)%analysis_hlos

          !L2BC(iBRC)% Assim_PCD_ADS% L2C_Rayleigh_Quality_Params(iobs)% &
          !           L2C_Rayleigh_Bin_QC(ibin)% Assimilation_Model_PCD% &
          !           Zonal_Wind_Background_Error = ...

          L2BC(iBRC)% Rayleigh_VecWind_MDS% N_Obs_Rayleigh_Actual = &
          L2BC(iBRC)% Rayleigh_MDS% N_Obs_Rayleigh_Actual

          !L2BC(iBRC)% Rayleigh_VecWind_MDS% RayleighVec_Profile(iobs)% &
          !            Obs_Type = ...

          !L2BC(iBRC)% Rayleigh_VecWind_MDS% RayleighVec_Profile(iobs)% &
          !           Height_Bin_VecWind(ibin)% Validity_Flag = ...

          !L2BC(iBRC)% Rayleigh_VecWind_MDS% RayleighVec_Profile(iobs)% &
          !           Height_Bin_VecWind(ibin)% Background_Zonal_WindVeloc = ...

          !L2BC(iBRC)% Rayleigh_VecWind_MDS% RayleighVec_Profile(iobs)% &
          !           Height_Bin_VecWind(ibin)% Background_Meridional_WindVeloc = ...

          !L2BC(iBRC)% Rayleigh_VecWind_MDS% RayleighVec_Profile(iobs)% &
          !           Height_Bin_VecWind(ibin)% Analysis_Zonal_WindVeloc = ...

          !L2BC(iBRC)% Rayleigh_VecWind_MDS% RayleighVec_Profile(iobs)% &
          !           Height_Bin_VecWind(ibin)% Analysis_Meridional_WindVeloc = ...

        enddo !iobs

      enddo !ibin

    enddo !iBRC



    ! check if there is any data left in ODB contents input file

    call ParseBin (lex, subrt_bin, eof, err);
;    if (err) goto 999
    if (.not.eof) then
      call logmsg (log_warn, "SUBRT input file contains more data than STAND!")
    endif

    write (*,'(A10)') "ENDREALACC"


    !print to standard output
    call PrintStats(mie_stats,rayleigh_stats, err)
 
    !print to a file
    call PrintStats(mie_stats,rayleigh_stats, err,path="consistency_stats.txt")
    if (err) then
      error_flag = error_reading_file  !does this error code make sense?
      goto 777
    endif


    !TODO: analyse statistics and write a log message. This log message
    ! will be read by the calling script to determine if it should send
    ! a warning message to the operator and wheter to send the
    ! L2BC product to ESA.


    !cleanup and exit
    777 continue
    close(lex%funit)
    call free_lun(unit)
    call DeleteStats(mie_stats)
    call DeleteStats(rayleigh_stats)
    return

    !handling unexpected end of ODB contents file
    996 continue
    write (s1,"(I0.2)") ibin
    write (s2,"(I0.3)") iBRC
    call logmsg(log_error, "unexpected end of " // trim(odbcontents_path) // &
         " while trying to read rangebin " // trim(s1) // " in BRC " // trim(s2))
    error_flag = error_reading_file
    goto 777

    !handlig of open() error
    997 continue
    call logmsg(log_error, "error opening " // trim(odbcontents_path))
    error_flag = error_reading_file
    goto 777

    !handling of SetIntAl(), SetIntAuc(), SetFAdoxy() errors
    998 continue
    !error_flag = ?
    error_flag = error_reading_file
    goto 777

    !handling of parse errors
    999 continue
    error_flag = error_reading_file
    goto 777

  end subroutine AppendL2C
    !  #]
  !=======================================
  !  SUBROUTINES FOR PARSING INPUT FILE
  !=======================================
  subroutine ParseHeader (lex, err)
    !  #[
    type (lexer_type), intent(inout) :: lex
    logical, intent(out) :: err
    err = .false.
    call ParseExpectedWord (lex, 'seqno', err);           if (err) goto 999
;    call ParseExpectedWord (lex, 'date', err);            if (err) goto 999
;    call ParseExpectedWord (lex, 'time', err);            if (err) goto 999
;    call ParseExpectedWord (lex, 'channel', err);         if (err) goto 999
;    call ParseExpectedWord (lex, 'lat_cog', err);         if (err) goto 999
;    call ParseExpectedWord (lex, 'lon_cog', err);         if (err) goto 999
;    call ParseExpectedWord (lex, 'los_azimuth', err);     if (err) goto 999
;    call ParseExpectedWord (lex, 'hlos', err);            if (err) goto 999
;    call ParseExpectedWord (lex, 'hlos_err', err);        if (err) goto 999
;    call ParseExpectedWord (lex, 'bin2b', err);           if (err) goto 999
;    call ParseExpectedWord (lex, 'hlos_method', err);     if (err) goto 999
;    call ParseExpectedWord (lex, 'bg_hlos', err);         if (err) goto 999
;    call ParseExpectedWord (lex, 'bg_hlos_error', err);   if (err) goto 999
;    call ParseExpectedWord (lex, 'an_hlos', err);         if (err) goto 999
;    call ParseNewline (lex, err);                         if (err) goto 999
;    999 return
  end subroutine parseheader
    !  #]

  !---------------------------------------------------------
  !NOTE: Even if the whole BRC contains no valid observations,
  !we still expect some data for it to be present in the input file
  !(with the missing data represented by NULL values).
  !This is because we need to match every subroutine BRC
  !with the corresponding BRC from the standalone version of
  !the L2B processor. Currently we do not store BRC number in ODB and
  !if the entire BRC was missing in the odb contents input file, we would
  !not be able to detect it and skip the standalone BRC accordingly.
  !
  ! TODO: add BRC number to the ODB - we could avoid putting missing
  !       observations from the odb contents input file.
  !
  !NOTE2: This implementation can read file where bins
  !have varying number of observations (rows).
  !---------------------------------------------------------


  subroutine ParseBin (lex, subrt_bin, eof, err)
    !  #[
    type (lexer_type), intent(inout) :: lex
    type (subrt_bin_type), intent(inout) :: subrt_bin
    logical, intent(out) :: eof  !true = no more bins
    logical, intent(out) :: err
    !local variables
    type (subrtobs_type) :: obs
    integer :: iobs, nrows
    integer :: last_obs_idx
    err = .false.
    iobs = 0
    nrows = 0
    subrt_bin%nobs = 0

    do
      if (subrt_bin%obs_is_stored) then
        ! use obs stored away in the previous ParseBin() call
        obs = subrt_bin%stored_obs
        subrt_bin%obs_is_stored = .false.
      else
        ! read obs from input file
        call ParseObs (lex, obs, eof, err);
;        if (err) goto 999
        if (eof) then
          eof = .false.  !this is the last valid bin, do not return eof yet
          if (nrows == 0) then
            eof = .true. !previous bin was the last one, no more data.
          endif
          exit
        endif
      endif
      nrows = nrows + 1
      ! discard this obs if it does not contain valid observation
      if (obs%wind_velocity == missing_indicator_FAdoxy) cycle
      ! Does the observation/row belong to the current bin?
      last_obs_idx = subrt_bin%nobs
      if (last_obs_idx > 0) then
        if ( obs%seqno    /= subrt_bin%obs(last_obs_idx)%seqno     &
        .or. obs%channel  /= subrt_bin%obs(last_obs_idx)%channel   &
        .or. obs%bin2b    /= subrt_bin%obs(last_obs_idx)%bin2b     &
        .or. obs%obs_type <= subrt_bin%obs(last_obs_idx)%obs_type) &
        then
          ! This observation (row) belongs to the next bin -
          ! store away this observation and exit loop
          subrt_bin%stored_obs = obs
          subrt_bin%obs_is_stored = .true.
          exit
        endif
      endif
      ! append obs to the bin
      iobs = iobs + 1
      if (iobs > max_obs_type) then
        !TODO: print location in the input file where the problem occured!
        call logmsg(log_error, '!! INCREASE max_obs_type IN append_l2c.F90 !!')
        err = .true.
        goto 999
      endif
      subrt_bin%obs(iobs) = obs
      subrt_bin%nobs = iobs
    enddo

    998 return

    999 continue
    err = .true.
    goto 998
  end subroutine ParseBin
    !  #]
  subroutine ParseObs (lex, obs, eof, err)
    !  #[
    type (lexer_type), intent(inout) :: lex
    type (subrtobs_type), intent(inout) :: obs
    logical, intent(out) :: eof
    logical, intent(out) :: err
    !local variables
    real :: rval
    integer :: ival

    eof = .false.
    err = .false.


    !check for end of file
    call lexer_gettoken(lex)
    if (lex%err /= 0) then
      call PrintLexerError(lex)
      goto 999
    endif
    if (lex%token == tok_eof) then
      eof = .true.
      return
    endif
    call lexer_ungettoken(lex)



    call ParseInt  (lex, ival, err);
;    if (err) goto 999
    if (ival == inull .or. ival < 0) then
      call PrintParseError (lex, 'invalid seqno')
      goto 999
    endif
    obs%seqno = ival


    call ParseInt  (lex, ival, err);
;    if (err) goto 999
    if (ival < 19000101 .or. ival > 21000101) then
      call PrintParseError (lex, 'invalid date')
      goto 999
    endif
    obs%date = ival


    call ParseInt  (lex, ival, err)
    if (err) goto 999
    if (ival < 0 .or. ival > 235959) then
      call PrintParseError (lex, 'invalid time')
      goto 999
    endif
    obs%time = ival


    call ParseInt  (lex, ival, err)
    if (err) goto 999
    if (ival /= 0 .and. ival /= 1) then
      call PrintParseError (lex, 'invalid channel number')
      goto 999
    endif
    obs%channel = ival


    call ParseReal (lex, rval, err)
    if (err) goto 999
    if (rval > 999.0 .or. rval < -999.0) then
      call PrintParseError (lex, 'invalid latitude')
      goto 999
    endif
    obs%latitude_cog = real2intAl (rval, scale=10.0**6)


    call ParseReal (lex, rval, err)
    if (err) goto 999
    if (rval > 999.0 .or. rval < -999.0) then
      call PrintParseError (lex, 'invalid longitude')
      goto 999
    endif
    obs%longitude_cog = real2intAl (rval, scale=10.0**6)


    call ParseReal (lex, rval, err)
    if (err) goto 999
    if (rval > 999.0 .or. rval < -999.0) then
      call PrintParseError (lex, 'invalid LOS azimuth')
      goto 999
    endif
    obs%los_azimuth = real2FAdoxy(rval)


    call ParseReal (lex, rval, err)
    if (err) goto 999
    obs%wind_velocity = real2intAs (rval, scale=100.0)         !m/s -> cm/s


    call ParseReal (lex, rval, err)
    if (err) goto 999
    obs%hlos_error_estimate = real2FAdoxy (rval)


    call ParseInt  (lex, ival, err)
    if (err) goto 999
    if (ival > 24 .or. ival < 1) then
      call PrintParseError (lex, 'bin number out of range')
      goto 999
    endif
    obs%bin2b = ival


    call ParseInt (lex, ival, err)
    if (err) goto 999
    if (ival < 0 .or. ival > 5) then
      call PrintParseError (lex, 'hlos_method out of range')
      goto 999
    endif
    obs%obs_type = int2intAuc (ival)


    call ParseReal (lex, rval, err)
    if (err) goto 999
    obs%background_hlos = real2intAs (rval, scale=100.0)          !m/s -> cm/s


    call ParseReal (lex, rval, err)
    if (err) goto 999
    obs%background_hlos_error = real2intAs (rval, scale=100.0)    !m/s -> cm/s


    call ParseReal (lex, rval, err)
    if (err) goto 999
    obs%analysis_hlos = real2intAs (rval, scale=100.0)          !m/s -> cm/s


    call ParseNewline (lex, err);
;    if (err) goto 999

    return

    999 continue
    err = .true.
    return
  end subroutine ParseObs
    !  #]
  subroutine ParseReal (lex, rval, err)
    !  #[
    type (lexer_type), intent(inout) :: lex
    real, intent (out) :: rval
    logical, intent(out) :: err

    err = .false.
    call lexer_gettoken(lex)
    if (lex%err /= 0) then
      call PrintLexerError(lex)
      err = .true.
      return
    endif
    if (lex%token == tok_real) then
      rval = lex%rval
    else if (lex%cval == 'NULL') then
      rval = rnull
    else
      call PrintParseError (lex, 'expected real or NULL.')
      err = .true.
      return
    endif
  end subroutine ParseReal
    !  #]
  subroutine ParseInt (lex, ival, err)
    !  #[
    type (lexer_type), intent(inout) :: lex
    integer, intent (out) :: ival
    logical, intent(out) :: err
    err = .false.
    call lexer_gettoken(lex)
    if (lex%err /= 0) then
      call PrintLexerError(lex)
      err = .true.
      return
    endif
    if (lex%token == tok_int) then
      ival = lex%ival
    else if (lex%cval=='NULL' ) then
      ival = inull
    else
      call PrintParseError (lex, 'expected integer or NULL.')
      err = .true.
      return
    endif
  end subroutine ParseInt
    !  #]
  subroutine ParseExpectedWord (lex, word, err)
    !  #[
    type (lexer_type), intent(inout) :: lex
    character (len=*), intent(in) :: word
    logical, intent(out) :: err
    err = .false.
    call lexer_gettoken(lex)
    if (lex%err /= 0) then
      call PrintLexerError(lex)
      err = .true.
      return
    endif
    if (lex%cval /= word) then
      call PrintParseError (lex, 'expected "' // trim(word) // '".')
      err = .true.
      return
    endif
  end subroutine ParseExpectedWord
    !  #]
  subroutine ParseNewline (lex, err)
    !  #[
    type (lexer_type), intent(inout) :: lex
    logical, intent(out) :: err
    err = .false.
    call lexer_gettoken(lex)
    if (lex%err /= 0) then
      call PrintLexerError(lex)
      err = .true.
      return
    endif
    if (lex%token /= tok_newline) then
      call PrintParseError (lex, 'expected newline.')
      err = .true.
      return
    endif
  end subroutine ParseNewline
    !  #]
  !==============================
  !     PRINTING ERRORS
  !==============================
  subroutine PrintLexerError (lex)
    !  #[
    type (lexer_type), intent (inout) :: lex
    character(len=2) :: s
    if (lex%err == lexer_err_ioerr) then
      write(s,'(I2)') lex%iostat
      call logmsg(log_error, trim(lexer_err_msg(lex%err)) // ', IOSTAT:' // s)
    else
      call logmsg(log_error, trim(lexer_err_msg(lex%err)))
    endif
  end subroutine PrintLexerError
    !  #]
  subroutine PrintParseError (lex, info)
    !  #[
    type (lexer_type), intent(inout) :: lex
    character(len=*), intent(in) :: info
    character(len=15) :: s1, s2
    write (s1, '(I15)') lex%lineno
    write (s2, '(I15)') lex%column
    s1 = adjustl(s1)
    s2 = adjustl(s2)
    call logmsg(log_error, trim(lex%path) // ' line ' // trim(s1) // ' column '&
         // trim(s2) // ' token "' // trim(lex%cval) // '"; ' // trim(info))
;  end subroutine printparseerror
    !  #]
  subroutine PrintObsMatchError (channel_name, iBRC, ibin, sibling_of_stand, &
                                 stand_nobs, sibling_of_subrt, subrt_nobs)
    !  #[
    character(len=*), intent(in) :: channel_name
    integer, intent(in) :: iBRC
    integer, intent(in) :: ibin
    integer, intent(in) :: sibling_of_stand(:)
    integer, intent(in) :: stand_nobs
    integer, intent(in) :: sibling_of_subrt(:)
    integer, intent(in) :: subrt_nobs
    !----- local variables ----
    integer :: iobs
    character(len=400) :: s1
    character(len=10) :: s2
    write(s1,'(A4,I0.3,1X,A4,I0.2)') "BRC:", iBRC, "BIN:", ibin
    if (any(sibling_of_stand(1:stand_nobs) == 0)) then
      s1 = trim(s1) // ": no sibling for " // trim(channel_name) // " STAND obs nr."
      do iobs = 1, stand_nobs
        if (sibling_of_stand(iobs) == 0) then
          write(s2,'(1X,I0.2)') iobs
          s1 = trim(s1) // trim(s2)
        endif
      enddo
    endif
    !TODO: uncomment when better subrt L2BC data available
    !call logmsg(log_warn, trim(s1))

    write(s1,'(A4,I0.3,1X,A4,I0.2)') "BRC:", iBRC, "BIN:", ibin
    if (any(sibling_of_subrt(1:subrt_nobs) == 0)) then
      s1 = trim(s1) // ": no sibling for " // trim(channel_name) // " SUBRT obs nr."
      do iobs = 1, subrt_nobs
        if (sibling_of_subrt(iobs) == 0) then
          write(s2,'(1X,I0.2)') iobs
          s1 = trim(s1) // trim(s2)
        endif
      enddo
    endif
    !TODO: uncomment when better subrt L2BC data available
    !call logmsg(log_warn, trim(s1))
  end subroutine PrintObsMatchError
    !  #]
  subroutine PrintConsistencyError(iBRC, ibin, iobs, msg)
    !  #[
    integer, intent(in) :: iBRC, ibin, iobs
    character (len=*), intent(in) :: msg
    character (len=10) :: s
    s = " "
    !TODO: uncomment when better subrt L2BC data available
    !write(s,'(I0.3,1X,I0.2,1X,I0.2,1X)') iBRC, ibin, iobs
    !call logmsg(log_warn, s // msg)
  end subroutine PrintConsistencyError
    !  #]
  subroutine SetMieObsQCFlag (L2BC, iBRC, ibin, iobs)
    !  #[
    type(L2BC_BRC_DataType), intent(inout) :: L2BC(:)
    integer, intent(in) :: iBRC, ibin, iobs
    call ee_bit_set(L2BC(iBRC)%Assim_PCD_ADS%L2C_Mie_Quality_Params(iobs)% &
                    L2C_Mie_Bin_QC(ibin)%L2B_Mie_Obs_Screening%&
                    L2B_Mie_Obs_QC_Flags, &
                    1)
  end subroutine SetMieObsQCFlag
    !  #]
  subroutine SetRayleighObsQCFlag (L2BC, iBRC, ibin, iobs)
    !  #[
    type(L2BC_BRC_DataType), intent(inout) :: L2BC(:)
    integer, intent(in) :: iBRC, ibin, iobs
    call ee_bit_set(L2BC(iBRC)%Assim_PCD_ADS%L2C_Rayleigh_Quality_Params(iobs)% &
                    L2C_Rayleigh_Bin_QC(ibin)%L2B_Rayleigh_Obs_Screening%&
                    L2B_Rayleigh_Obs_QC_Flags, &
                    1)
  end subroutine SetRayleighObsQCFlag
    !  #]
  !=============================
  !     MISC SUBROUTINES
  !=============================
  subroutine InitSubrtBin (bin)
    !  #[
    type (subrt_bin_type), intent(out) :: bin
    integer :: iobs
    bin%nobs = 0
    do iobs = 1, max_obs_type
      bin%obs(iobs)% seqno                  = inull
      bin%obs(iobs)% date                   = inull
      bin%obs(iobs)% time                   = inull
      bin%obs(iobs)% channel                = inull
      bin%obs(iobs)% latitude_cog           = missing_indicator_intAl
      bin%obs(iobs)% longitude_cog          = missing_indicator_intAl
      bin%obs(iobs)% los_azimuth            = missing_indicator_FAdoxy
      bin%obs(iobs)% wind_velocity          = missing_indicator_intAs
      bin%obs(iobs)% hlos_error_estimate    = missing_indicator_FAdoxy
      bin%obs(iobs)% bin2b                  = inull
      bin%obs(iobs)% obs_type               = missing_indicator_intAuc
      bin%obs(iobs)% background_hlos        = missing_indicator_intAs
      bin%obs(iobs)% background_hlos_error  = missing_indicator_intAs
      bin%obs(iobs)% analysis_hlos          = missing_indicator_intAs
    enddo
    bin%stored_obs = bin%obs(1)
    bin%obs_is_stored = .false.
  end subroutine InitSubrtBin
    !  #]
  subroutine InitStats (stats)
    !  #[
    type (stats_type), intent(out) :: stats
    integer :: ibin, obstype, iver
    allocate (stats%bin(24))
    do ibin = 1, 24
      allocate (stats%bin(ibin)%obs(0:max_obs_type))
      do obstype = 0, max_obs_type
        do iver = 1, 2  !standalone / subroutine stats
          stats%bin(ibin)%obs(obstype)%n_obs(iver)          = 0
          stats%bin(ibin)%obs(obstype)%n_orphans(iver)      = 0
        enddo
        stats%bin(ibin)%obs(obstype)%n_consistent = 0
        stats%bin(ibin)%obs(obstype)%geoloc    = 0
        stats%bin(ibin)%obs(obstype)%hlos      = 0
        stats%bin(ibin)%obs(obstype)%hlos_err  = 0
      enddo
    enddo
  end subroutine InitStats
    !  #]
  subroutine DeleteStats (stats)
    !  #[
    type (stats_type), intent(out) :: stats
    integer :: bin
    do bin = 1, 24
      if (associated(stats%bin(bin)%obs)) then
        deallocate(stats%bin(bin)%obs)
        nullify(stats%bin(bin)%obs)
      endif
    enddo
    deallocate(stats%bin)
    nullify(stats%bin)
  end subroutine deletestats
    !  #]
  subroutine PrintStats(mie_stats, rayleigh_stats, err, path)
    !  #[
    type(stats_type), intent(in), target :: mie_stats
    type(stats_type), intent(in), target :: rayleigh_stats
    logical, intent(out) :: err
    character(len=*), intent(in), optional :: path
    !--------------------
    integer :: ibin, iobs
    integer :: unit = 0
    integer :: iostat = 0
    type(stats_type), pointer :: stats
    character(len=30) :: title
    integer :: i
    integer :: total_consistent = 0
    integer :: total_valid = 0
    integer :: perc_consistent = 0

    err = .false.

    if (present(path)) then
      unit = get_lun()
      open (unit, file=path, status='UNKNOWN', iostat=iostat)
      if (iostat /= 0) then
        call logmsg(log_error, "PrintStats(): error opening " // trim(path))
        goto 999
      endif
    else
      unit = fileunit_stdout
    endif

    do i = 1, 2           !1==mie, 2==rayleigh
      if (i==1) then
        title = "MIE STATISTICS"
        stats => mie_stats
      else
        title = "RAYLEIGH STATISTICS"
        stats => rayleigh_stats
      endif
      write (unit,*) ''
      write (unit,*) ''
      write (unit,*) ''
      write (unit,*) '                                         ', trim(title)
      write (unit,*) ''
      write (unit,*) ''
      write (unit,*) '                 obs type               obs type               obs type               obs type'
      write (unit,*) '      -------------------    -------------------    -------------------    -------------------'
      write (unit,*) '        1   2   3   4   5      1   2   3   4   5      1   2   3   4   5      1   2   3   4   5'
      write (unit,*) ''
      write (unit,*) 'bin       valid stand obs        valid subrt obs     standalone orphans     subroutine orphans'
      write (unit,*) '---   -------------------    -------------------    -------------------    -------------------'
      do ibin = 1, 24
        write (unit, '(I2,4X,5I4,3X,5I4,3X,5I4,3X,5I4)') ibin,  &
        stats%bin(ibin)%obs(1:5)%n_obs(stand_l2bp),     &
        stats%bin(ibin)%obs(1:5)%n_obs(subrt_l2bp),     &
        stats%bin(ibin)%obs(1:5)%n_orphans(stand_l2bp), &
        stats%bin(ibin)%obs(1:5)%n_orphans(subrt_l2bp)
      enddo
      write (unit,*) ''
      write (unit,*) '      inconsistent geoloc      inconsistent wind        inc. wind error'
      write (unit,*) '      -------------------    -------------------    -------------------'
      do ibin = 1, 24
        write (unit, '(I2,4X,5I4,3X,5I4,3X,5I4)') ibin, &
        stats%bin(ibin)%obs(1:5)%geoloc,                &
        stats%bin(ibin)%obs(1:5)%hlos,                  &
        stats%bin(ibin)%obs(1:5)%hlos_err
      enddo
      write (unit,*) ''
      !summary
      do ibin=1,24
        do iobs=1,5
          total_valid = total_valid + stats%bin(ibin)%obs(iobs)%n_obs(stand_l2bp)
          total_consistent = total_consistent + stats%bin(ibin)%obs(iobs)%n_consistent
        enddo
      enddo
    enddo

    if (total_valid > 0) then
      perc_consistent = nint (( real(total_consistent)/real(total_valid)) * 100.0)
    endif

    !Write total percentage of consistent data (Mie + Rayleigh)
    write (unit, *) " "
    write (unit, '(A29,I5)') 'TOTAL_NONMISSING_STAND_OBS   ', total_valid
    write (unit, '(A29,I5)') 'TOTAL_CONSISTENT_OBS         ', total_consistent
    write (unit, '(A29,I5)') 'TOTAL_CONSISTENT_OBS_PERCENT ', perc_consistent
    write (unit, *) " "

    !cleanup and return
    777 continue
    if (present(path)) then
      close(unit)
      call free_lun(unit)
    endif
    return

    !handling I/O error
    999 continue
    err = .true.
    goto 777

  end subroutine PrintStats
    !  #]
  subroutine MatchSiblingObservations (stand_obstype, stand_valid, stand_nobs, &
                                       subrt_bin, bin_num, sibling_of_stand,   &
                                       sibling_of_subrt, stats)
    !  #[
    integer(kind=intAuc), intent(in) :: stand_obstype(:)
    logical, intent(in) :: stand_valid(:)
    integer, intent(in) :: stand_nobs
    type (subrt_bin_type), intent(in) :: subrt_bin
    !bin number:
    integer, intent(in)  :: bin_num
    !standalone sibling of subroutine obs, if 0 then sibling obs is missing
    integer, intent(out) :: sibling_of_stand(:)
    !subroutine sibling of standalone obs, if 0 then sibling obs is missing
    integer, intent(out) :: sibling_of_subrt(:)
    type (stats_type), intent(out) :: stats

    !local variables
    integer :: iobs=0
    integer :: jobs=0
    integer :: obstype=0

    !For each valid standalone observation, find equivalent valid subroutine
    !observation. Count valid standalone observations which do not have
    !valid subroutine counterparts (do not care for consistency now).

    sibling_of_subrt(:) = 0
    sibling_of_stand(:) = 0

    do iobs = 1, stand_nobs
      obstype = stand_obstype(iobs)
      if (.not.stand_valid(iobs)) cycle
      stats%bin(bin_num)%obs(obstype)%n_obs(stand_l2bp) = &
      stats%bin(bin_num)%obs(obstype)%n_obs(stand_l2bp) + 1
      do jobs = 1, subrt_bin%nobs
        if (stand_obstype(iobs) == subrt_bin%obs(jobs)%obs_type) then
          !NOTE: we do not check for missing subroutine observations
          !as missing subrt observations are skipped in ParseBin()
          sibling_of_stand(iobs) = jobs
          exit
        endif
      enddo
      if (sibling_of_stand(iobs) == 0) then
        stats%bin(bin_num)%obs(obstype)%n_orphans(stand_l2bp) = &
        stats%bin(bin_num)%obs(obstype)%n_orphans(stand_l2bp) + 1
      endif
    enddo

    !For each subroutine observation, find equivalent valid standalone
    !version. Count subroutine observations which do not have standalone
    !equivalents.

    do iobs = 1, subrt_bin%nobs
      obstype = subrt_bin%obs(iobs)%obs_type
      if (subrt_bin%obs(iobs)%wind_velocity == missing_indicator_intAs) then
        cycle
      else
        stats%bin(bin_num)%obs(obstype)%n_obs(subrt_l2bp) = &
        stats%bin(bin_num)%obs(obstype)%n_obs(subrt_l2bp) + 1
      endif
      do jobs = 1, stand_nobs
        if (subrt_bin%obs(iobs)%obs_type == stand_obstype(jobs) &
            .and. stand_valid(jobs)) then
          sibling_of_subrt(iobs) = jobs
          exit
        endif
      enddo
      if (sibling_of_subrt(iobs) == 0) then
        stats%bin(bin_num)%obs(obstype)%n_orphans(subrt_l2bp) = &
        stats%bin(bin_num)%obs(obstype)%n_orphans(subrt_l2bp) + 1
      endif
    enddo

  end subroutine MatchSiblingObservations
    !  #]
  integer(kind=IntAs) function real2intAs (val, scale)
    !  #[
    real, intent(in) :: val
    real, optional, intent(in) :: scale
    real :: f = 1.0
    if (present(scale)) f = scale
    if (val /= rnull) then
      real2intAs = nint(val * f, IntAs)
    else
      real2intAs = missing_indicator_IntAs
    endif
  end function real2intAs
    !  #]  
  integer(kind=IntAl) function real2intAl (val, scale)
    !  #[
    real, intent(in) :: val
    real, optional, intent(in) :: scale
    real :: f = 1.0
    if (present(scale)) f = scale
    if (val /= rnull) then
      real2intAl = nint(val * f, IntAl)
    else
      real2intAl = missing_indicator_IntAl
    endif
  end function real2intAl
    !  #]
  integer(kind=IntAuc) function int2intAuc (val, scale)
    !  #[
    integer, intent(in) :: val
    integer, optional, intent(in) :: scale
    integer :: f = 1
    if (present(scale)) f = scale
    if (val /= inull) then
      int2intAuc = int(val * f, IntAuc)
    else
      int2intAuc = missing_indicator_IntAuc
    endif
  end function int2intAuc
    !  #]
  integer(kind=IntAs) function int2intAs (val, scale)
    !  #[
    integer, intent(in) :: val
    integer, optional, intent(in) :: scale
    integer :: f = 1
    if (present(scale)) f = scale
    if (val /= inull) then
      int2intAs = int(val * f, IntAs)
    else
      int2intAs = missing_indicator_IntAs
    endif
  end function int2intAs
    !  #]
  real(kind=FAdoxy) function real2FAdoxy (val, scale)
    !  #[
    real, intent(in) :: val
    integer, optional, intent(in) :: scale
    integer :: f = 1
    if (present(scale)) f = scale
    if (val /= rnull) then
      real2FAdoxy = real(val * real(f), FAdoxy)
    else
      real2FAdoxy = missing_indicator_FAdoxy
    endif
  end function real2FAdoxy
    !  #]
  real(kind=FAdoxy) function IntAl2FAdoxy (val, scale)
    !  #[
    integer(kind=IntAl), intent(in) :: val
    real, optional, intent(in) :: scale
    real(kind=FAdoxy) :: f = 1.0
    if (present(scale)) f = scale
    if (val /= missing_indicator_IntAl) then
      IntAl2FAdoxy = real(val * f, FAdoxy)
    else
      IntAl2FAdoxy = missing_indicator_FAdoxy
    endif
  end function IntAl2FAdoxy
    !  #]
  !---------------------------------------------------------
end module append_l2c
