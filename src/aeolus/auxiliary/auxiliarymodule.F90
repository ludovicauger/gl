module AuxiliaryModule
  !  #[ Description:

  !     A module to
  !     -temporary replace the module at ECMWF
  !      which retrieves the real NWP and auxiliary data
  !     OR
  !     -to serve as a template for a special local module to be
  !      defined by any MET-center that wishes to run the L2B processor 
  !      using their own model data.
  !
  !     This ECMWF temporary module assumes that odbviewer has 
  !     produced a report file from the following SQL
  !
  !  CREATE VIEW myview AS
  !    SELECT seqno@hdr, lat@hdr, lon@hdr, lat@aeolus_auxmet, \\
  !           lon@aeolus_auxmet, lev@aeolus_auxmet, \\
  !           ptop@aeolus_auxmet, pnom@aeolus_auxmet, \\
  !           ztop@aeolus_auxmet, znom@aeolus_auxmet, \\
  !           u@aeolus_auxmet, v@aeolus_auxmet, t@aeolus_auxmet, \\
  !           rh@aeolus_auxmet, q@aeolus_auxmet, \\
  !           cc@aeolus_auxmet, clwc@aeolus_auxmet, ciwc@aeolus_auxmet, \\
  !           timeslot@timeslot_index, tslot@index, \\
  !           date@hdr, time@hdr, \\
  !           andate@desc, antime@desc
  !      FROM hdr, sat, aeolus_hdr, aeolus_auxmet, \\
  !           timeslot_index, index, desc
  !  ORDERBY tslot, seqno, ptop
  ! ;
  !      FROM hdr, sat, aeolus_hdr, aeolus_auxmet
  !  ORDERBY seqno, ptop
  ! ;

  !  #]
  !  #[ Modifications:
  !      J. de Kloe  25-Feb-2005 Original version.
  !      D. Tan      17-Mar-2005 Read from aux data from ODB rpt.
  !      J. de Kloe  22-Apr-2005 added the error handling module
  !      D. Tan      03-May-2005 Print lat and lon for each profile
  !      D. Tan      09-May-2005 Limit which profiles are printed
  !      J. de Kloe  20-May-2005 added the write_aux_met_data routine
  !      J. de Kloe  31-May-2005 added simple_xml module
  !      D. Tan      21-Jun-2005 Convert geopotential to geop.height
  !      D. Tan      21-Jun-2005 Take profile lat/lon from data file.
  !      D. Tan      22-Jun-2005 Calculate profile date/time from tslot@index.
  !      D. Tan      05-Aug-2005 Read AMD from EE binary file (one profile).
  !      D. Tan      26-Aug-2005 Allow skipping of profiles when reading ODB rpt.
  !      J. de Kloe  30-Aug-2005 added REALACC/ENDREALACC to the output
  !      J. de Kloe  27-Sep-2005 moved L2B_AMD_SPH to its own module
  !      D. Tan      19-Oct-2005 No workaround for AMD_FH.
  !      J. de Kloe  24-Nov-2005 changed timestep to r8_ type
  !      J. de Kloe  03-Jan-2006 small xml-module interface change
  !      J. de Kloe  11-Jan-2006 added use of the new DateTime type
  !      P. Poli     25-Jan-2006 modified GetAuxiliaryData: added KNMI metdb reading
  !      D. Tan      31-Jan-2006 Additional parameters in Profile_Type.
  !      D. Tan      03-Feb-2006 Convertor RawProfile_to_AMD_DataStructure
  !      D. Tan      10-Feb-2006 Merge fixes
  !      D. Tan,     14-Feb-2006 Rename file_type_AMD with _20060131
  !      J. de Kloe  20-Feb-2006 Corrected handling of missing numbers
  !                              and adapted to changed Fill_MPH_items()
  !      D. Tan      27-Feb-2006 Trap negative rh and cc
  !      J. de Kloe  02-Mar-2006 adapted to changed XML_module
  !      D. Tan      06-Mar-2006 Profile_type r8_ precision
  !      D. Tan      10-Mar-2006 Read ODB variables into r8_ precision
  !      D. Tan      30-Mar-2006 Introduce fill_off_nadir flag.
  !      D. Tan      07-Apr-2006 Surface geopotential converted to metres
  !                              + 1st Convertor AMD_DataStructure_to_RawProfile
  !      D. Tan      12-May-2006 Null use of ParKind1 module
  !      J. de Kloe  31-Jul-2006 renamed set_file_pointer to SetFilePointer
  !      J. de Kloe  07-Aug-2006 added delete routine for L2B_AMD_SPH
  !      P. Poli     17-Aug-2006 Removed obsolete variables
  !      P. Ploi     04-Sep-2006 P. Poli     Fixed inconsistencies in (P,z)nom/base/top
  !                              in routine GetAuxiliaryData
  !      D. Tan      17-Apr-2007 Remove obsolete routines WriteAuxMetData,
  !                              WriteAMDtoBinaryFile (non-public),
  !                              ReadRawAMD_DBL,
  !                              GetRawAuxiliaryDataEEformat,
  !                              and obsolete file_type_AMD_20060131.
  !      D. Tan      03-May-2007 TestPrintAuxiliaryData with non-pointer argument
  !      D. Tan      29-May-2007 Move Copy_AMD_to_WorkingData() and
  !                              subsidiary routines from l2bp_module, and
  !                              hence remove AMD_DataStructure_to_RawProfile.
  !      P. Poli     06-Jun-2007 Fix memory leak: add routine Delete_Profile 
  !                              Remove variable knmi_z_1 (not set, not used)
  !      J. de Kloe  26-Jun-2007 added some prints for dummy variables that are set but
  !                              never used (except for stepping over unused parts of the
  !                              input file), to prevent the g95 compiler from printing
  !                              warnings about them.
  !  #]
  !  #[ Modules used:

  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE FixedHeader, only: FH_type, Init_FH, Fill_FH_items, &
                         Copy_FH_to_xml_tree, Get_FH_from_xml_tree
  USE MainProductHeader, only: MPH_type, Init_MPH, Fill_MPH_items, &
                         Copy_MPH_to_xml_tree, Get_MPH_from_xml_tree
  USE L2B_AMD_SPH, only: L2B_AMD_SPH_type, Init_L2B_AMD_SPH, &
                         Print_L2B_AMD_SPH, Fill_L2B_AMD_SPH_items, &
                         Copy_L2B_AMD_SPH_to_xml_tree,&
                         Get_L2B_AMD_SPH_from_xml_tree
  USE EE_CFI_Datatypes, only: DateTimeType,SetDateTime, IncrementDateTime, &
                         InitDateTime,&
                         TestDateTime, write_DateTime_to_bin_file, &
                         read_DateTime_from_bin_file, maxval_IntAl, &
                         IntAuc, IntAul,IntAl, IntAus, IntAs, FAdoxy, &
                         GetIntAus, &
                         format_IntAl, format_IntAus, format_IntAs, &
                         FAdoxy_to_IntAuc, FAdoxy_to_IntAs, FAdoxy_to_IntAus, &
                         FAdoxy_to_IntAl, FAdoxy_to_IntAul, IntAd

 ! define the default integer and real to be used by the module
  USE Compiler_Features, only: newline
  USE Numerics, only: i_, r_, i8_, i4_, r8_, r4_, missing_indicator_real
  USE LunManager, only: get_lun, free_lun
  USE VerbosityControl, only: VerbosityError, VerbosityWarn, &
                              VerbosityReport, print_verbosity_setting
  USE ErrorHandler, only: no_error, error_reading_file,&
                          error_opening_file, error_allocate, &
                          error_programming
  USE Interp1, only: finterp1, interpolate
  USE XML_module, only: Init_XML
!       xml_node_type, &
!       max_str_len, create_xml_tree, delete_xml_tree,&
!       xml_set_fixed_header, &
!       xml_tree_create_header, &
!       xml_tree_write, &
!       xml_load_file, xml_tree_print, &
!       xml_node_get_string

  USE KVT_module, only: write_kvt_string, Init_KVT_module
  USE DirectBinaryIO, only: Init_DirectBinaryIO_module, &
       write_int4_to_bin_file, write_int4array_to_bin_file, &
       write_real4_to_bin_file, write_real4array_to_bin_file, &
       write_real8_to_bin_file, write_real8array_to_bin_file, &
                        read_real4_from_bin_file, &
                        read_real4array_from_bin_file, &
                        read_real8_from_bin_file, &
                        read_real8array_from_bin_file, &
                        read_int4_from_bin_file, &
                        read_int4array_from_bin_file, &
                        SetFilePointer, & ! AdvanceFilePointer,
                        BigEndian

  ! define the AMD_DataStructure
  USE AMD_DataStructure, only: AMD_DataType
  USE AMD_Geoloc_ADS,    only: AMD_Geoloc_ADS_Type
  USE AMD_Met_MDS,       only: AMD_met_MDS_Type
  USE L2B_AMD_SPH,       only: Delete_L2B_AMD_SPH

  ! define the L1B_DataStructure
  USE L1B_DataStructure, only: L1B_DataType

  ! define the Working_DataStructure
  USE Working_DataStructure, only: WorkingDataType, &
                      WD_MieRangeGateType      => MieRangeGateType, &
                      WD_RayleighRangeGateType => RayleighRangeGateType

  !  #]
  !  #[ Parameter/Variable/Type declarations

  implicit none

  ! make all module contents private, unless explicitely stated otherwise

  private

  TYPE profile_type
     real(r8_)                        :: lat
     real(r8_)                        :: lon
     TYPE(DateTimeType)              :: datetime

     ! Meteorological surface parameters
     real(r8_)                        :: us
     real(r8_)                        :: vs
     real(r8_)                        :: ps
     real(r8_)                        :: err_ps
     real(r8_)                        :: zs

     integer(i_)                     :: nlevels
     ! will we define z compared to the geoid ? In that way we can
     ! just copy it from the model output (if I remember correctly).
     real(r8_), dimension(:), pointer :: z
     real(r8_), dimension(:), pointer :: T_nom ! was T_nwp
     real(r8_), dimension(:), pointer :: P_nom ! was P_nwp

     ! Further profile parameters defined in AMD IODD
     ! Available for use in baseline L2Bp.
     real(r8_), dimension(:), pointer :: P_base
     real(r8_), dimension(:), pointer :: P_top
     real(r8_), dimension(:), pointer :: z_base
     real(r8_), dimension(:), pointer :: z_top
     real(r8_), dimension(:), pointer :: err_T

     ! Further profile parameters defined in AMD IODD
     ! Not for use in baseline L2Bp.
     real(r8_), dimension(:), pointer :: u
     real(r8_), dimension(:), pointer :: v
     real(r8_), dimension(:), pointer :: rh
     real(r8_), dimension(:), pointer :: err_rh
     real(r8_), dimension(:), pointer :: q
     real(r8_), dimension(:), pointer :: cc
     real(r8_), dimension(:), pointer :: clwc
     real(r8_), dimension(:), pointer :: ciwc

     ! Provisional parameters.
     ! Geoid may be removed if present in L1B.

! TODO: type should be changed into r8_ !!!!!!
     real(r_)                        :: geoid_ground_level
     real(r_)                        :: ellipsoid_ground_level
  END TYPE profile_type

  ! the default verbosity setting is Err (as silent as possible)
  integer, private, save :: LocalVerbosity = VerbosityError

  TYPE L2B_AMD_HEADER_TYPE
     TYPE(FH_type),          pointer :: FH
     TYPE(MPH_type),         pointer :: MPH
     TYPE(L2B_AMD_SPH_type), pointer :: SPH
  END TYPE L2B_AMD_HEADER_TYPE

  !  #]
  !  #[ Module interface
  ! specify which routines are public, so are part of the interface
  ! to this module
  ! public parameters
  ! public types
  public :: profile_type
  ! public functions/subroutines
  public :: InitAuxiliaryModule, GetAuxiliaryData, &
            TestPrintAuxiliaryData, DeallocAuxiliaryData, &
            RawProfile_to_AMD_DataStructure, Copy_AMD_to_RawProfile,&
            Init_Profile, Delete_Profile, Copy_AMD_to_WorkingData
  !  #]
contains
  !------------------------------------------
  subroutine InitAuxiliaryModule(error_flag,ChoosenVerbosity)
    !  #[
    integer,           intent(out) :: error_flag
    integer, optional, intent(in)  :: ChoosenVerbosity

    error_flag = no_error

    IF (present(ChoosenVerbosity)) LocalVerbosity = ChoosenVerbosity

    IF (LocalVerbosity .ge. VerbosityReport) &
         call print_verbosity_setting(LocalVerbosity,&
                                      ModuleName="AuxiliaryModule")

    call Init_XML(error_flag) !(ChoosenVerbosity=LocalVerbosity)
    IF (error_flag .ne. no_error) return

    call Init_KVT_module ! (ChoosenVerbosity=VerbosityReport)

    call Init_DirectBinaryIO_module(error_flag,FileByteOrder=BigEndian)
    IF (error_flag .ne. no_error) return

  end subroutine InitAuxiliaryModule
    !  #]
  subroutine GetAuxiliaryData( &
  ! lat1,lon1,datetime,  & ! input
  ! lat2,lon2,timestep,  & ! input
                               in_file,             & ! input
                               num_profiles_to_skip,& ! input
                               nprofiles,profiles,  & ! output
                               error_flag,          & ! output
                               knmi_file,           & ! optional input
                               num_knmi_profiles_to_skip_in) ! optional input
    !  #[

    ! reads NWP data either from ODB ascii file of from KNMI ascii file
    ! WARNING: u,v elements are not yet available in the ODB file
    ! (are set to NULL) so these remain missing for now.

    ! if knmi_file is specified, the ODB is read in order to get
    ! the lat, lon, and time stamps, while the KNMI file is read
    ! to get T and P

! WARNING: lat1,lat2,lon1,lon2 are not used anymore in this code
!          should they be removed ??

    ! inputs
!    real(r_),        intent(in) :: lat1     ! in degrees
!    real(r_),        intent(in) :: lon1     ! in degrees
!    TYPE(DateTimeType), intent(in) :: datetime ! struct
!    real(r_),        intent(in) :: lat2     ! in degrees
!    real(r_),        intent(in) :: lon2     ! in degrees
!    real(r8_),       intent(in) :: timestep ! in seconds    
    character(len=*),intent(in) :: in_file  ! filename for reading input ODB data
    integer(i_),     intent(in) :: num_profiles_to_skip

    ! optional inputs
    character(len=*),intent(in), optional :: knmi_file ! filename for reading KNMI data
    integer(i_),     intent(in), optional :: num_knmi_profiles_to_skip_in

    ! outputs
    integer(i_),                  intent(out) :: nprofiles 
    TYPE(profile_type), dimension(:), pointer :: profiles
    integer(i_),                  intent(out) :: error_flag
    
    ! local variables
!    TYPE(DateTimeType) :: datetime_mid
    integer(i_)     :: AllocStatus
    integer(i_)     :: nlevels
    integer(i_)     :: ios

    integer(i_)     :: i_profiles_skipped
    
    ! For reading ODB report file
    character(len=431) :: data_line
    integer(i_)     :: in_unit, knmi_unit
    character       :: dummy_character
    
    integer(i_)     :: ncols, dummy_integer, nrows
    integer(i_)     :: ilevel, n_model_levels
    
    integer(i_)     :: seqno
    real(r8_)        :: lat_at_hdr, lon_at_hdr
    real(r8_)        :: lat_at_auxmet, lon_at_auxmet
    integer(i_)     :: model_level
    real(r8_)        :: ptop, pbase, pnom
    real(r8_)        :: ztop, zbase, znom
    real(r8_)        :: u, v
    real(r8_)        :: t
    real(r8_)        :: err_t
    real(r8_)        :: rh ! set as RMDI for now
    real(r8_)        :: err_rh
    real(r8_)        :: q
    real(r8_)        :: cc, clwc, ciwc
    
    real(r8_)        :: ps, zs
    real(r8_)        :: u10, v10

    real(r8_)       :: err_ps = missing_indicator_real
    
    integer(i_)         :: print_level, read_statement_number 
    
    real(r8_), parameter :: Rg = 9.80665 ! Would be appended with _JPRB in IFS
                                 ! Later, move to a universal parameter module

    TYPE(DateTimeType) :: datetime_analysis ! struct
    TYPE(DateTimeType) :: datetime_timeslot ! struct
    real(r8_)        :: time_change  ! in seconds    
    real(r_)         :: slot_seconds ! in seconds    
    integer(i_)      :: tslot_at_index
    integer(i_)      :: tslot_analysis

    integer(i_)      :: ibin, n_knmi_profiles, n_knmi_levels, &
                        n_knmi_levels_valid, num_knmi_profiles_to_skip
    integer(i_)      :: knmi_hs_1,knmi_he_1
    real(r_)         :: knmi_P_1,knmi_T_1
    real(r_), allocatable, dimension(:) :: knmi_z,knmi_P,knmi_T, &
                        knmi_z_out,knmi_z_out_base,knmi_z_out_top, &
                        knmi_P_out,knmi_P_out_base,knmi_P_out_top, &
                        knmi_T_out
    logical          :: flag_KNMI_entry_to_read

    character(len=12) :: an_date_string
    character(len=12) :: an_time_string
    character(len=150):: astuff150
    character(len=150):: test150
    integer   :: an_year, an_month, an_day
    integer   :: an_hour, an_minute
    real(r8_) :: an_second

!   The following values should be set in a setup routine.
!   They are assimilation dependent.
!
    slot_seconds   = 1800 ! 30 minute timeslots
    tslot_analysis = 7 ! assuming 12 hour 4d-var, early delivery system and 30 minute timeslots

    ! init
    error_flag = no_error

    ! define for which model levels some test data should be printed
    ! when the verbosity settings allow it (0=surface, 1=upper air)
    
    print_level = 1
!    print_level = 0

    !------------------
    ! Open input files
    !------------------

    ! open ODB file
    in_unit = get_lun()
    IF (in_unit .lt. 0) THEN
       ! no fileunits available, so report an error
       error_flag = error_opening_file
       return
    END IF
    print *,"opening aux met datafile: ",trim(in_file)
    open( UNIT=in_unit, FILE=in_file, FORM='formatted', status="old", err=998)

    ! open KNMI file, if required
    num_knmi_profiles_to_skip=0_i_
    IF (present(knmi_file)) THEN
       IF (present(num_knmi_profiles_to_skip_in)) &
       & num_knmi_profiles_to_skip=num_knmi_profiles_to_skip_in
       knmi_unit = get_lun()
       IF (knmi_unit .lt. 0) THEN
          ! no fileunits available, so report an error
          error_flag = error_opening_file
          return
       END IF
       print *,"GetAuxiliaryData: opening aux met KNMI datafile: "
       print *,trim(knmi_file)
       open( UNIT=knmi_unit, FILE=knmi_file, FORM='formatted', status="old", err=998)
    ENDIF
   
    n_model_levels = 60

    !---------------------------
    ! read ODB file first lines
    !---------------------------

    ! read the 1st header line and extract ncols, nrows from it
    read_statement_number = 1 !used as index for the error handler
    read( in_unit, '(A1,1X,I2,1X,I1,1X,I4)', iostat=ios) &
         dummy_character, ncols, dummy_integer, nrows
    IF (ios .ne. 0) goto 997

    IF (LocalVerbosity .ge. VerbosityReport) &
         write(6,*) 'AMD report, ncols = ', ncols, ', nrows = ', nrows
    
    ! read the next 5 header lines without using them
    read_statement_number = 2
    read( in_unit, '(A)', iostat=ios ) dummy_character
    IF (ios .ne. 0) goto 997
    read_statement_number = 3
    read( in_unit, '(A)', iostat=ios ) dummy_character
    IF (ios .ne. 0) goto 997
    read_statement_number = 4
    read( in_unit, '(A)', iostat=ios ) dummy_character
    IF (ios .ne. 0) goto 997
    read_statement_number = 5
    read( in_unit, '(A)', iostat=ios ) dummy_character
    IF (ios .ne. 0) goto 997
    read_statement_number = 6
    read( in_unit, '(A)', iostat=ios ) dummy_character
    IF (ios .ne. 0) goto 997
       
    !-----------------------------------------
    ! read KNMI file first lines, if required
    !-----------------------------------------

    IF (present(knmi_file)) THEN
       ! read the comment lines and verify that the file format is as expected
       ! check format for line definition 1
       read( knmi_unit, '(A150)', iostat=ios ) astuff150
       IF (ios .ne. 0) goto 997
       DO WHILE (astuff150(1:9) .ne. '# format:')
          read( knmi_unit, '(A150)', iostat=ios ) astuff150
          IF (ios .ne. 0) goto 997
       END DO
       IF (astuff150(1:20) .ne. '# format: (i3,1x,i3)') THEN
          print *,"GetAuxiliaryData: expected format: (i3,1x,i3)"
          print *,"GetAuxiliaryData: found    "//astuff150(3:len_trim(astuff150))
          error_flag = error_reading_file
          return
       ENDIF
       ! check format for line definition 2
       read( knmi_unit, '(A150)', iostat=ios ) astuff150
       IF (ios .ne. 0) goto 997
       DO WHILE (astuff150(1:9) .ne. '# format:')
          read( knmi_unit, '(A150)', iostat=ios ) astuff150
          IF (ios .ne. 0) goto 997
       END DO
       test150 = "# format: (f8.2,1x,f8.2,1x,f6.1,1x,es10.3e2,1x,f6.3,"//&
                 "1x,f6.3,1x,i1,1x,i4,1x,i2,1x,i2,1x,i2,1x,i2,1x,f5.2)"
       IF (astuff150(1:104) .ne. test150(1:104) ) THEN
          print *,"GetAuxiliaryData: expected format: "//trim(test150)
          print *,"GetAuxiliaryData: found "//trim(astuff150(3:))
          error_flag = error_reading_file
          return
       ENDIF
       ! check format for line definition 3
       read( knmi_unit, '(A150)', iostat=ios ) astuff150
       IF (ios .ne. 0) goto 997
       DO WHILE (astuff150(1:9) .ne. '# format:')
          read( knmi_unit, '(A150)', iostat=ios ) astuff150
          IF (ios .ne. 0) goto 997
       END DO
       test150 = "# format: (i6,1x,i6,1x,f6.1,1x,f5.1,1x,f5.1,1x,f5.1,1x,"//&
                 "f5.1,1x,f5.1,1x,es10.3e2,1x,es10.3e2,1x,es10.3e2,1x,"//&
                 "es10.3e2,1x,es10.3e2,1x,es10.3e2)"
       IF (astuff150(1:140) .ne. test150(1:140)) THEN
          print *,"GetAuxiliaryData: expected format: "//trim(test150)
          print *,"GetAuxiliaryData: found "//trim(astuff150(3:))
          error_flag = error_reading_file
          return
       ENDIF
       DO WHILE (astuff150(1:1) .eq. '#')
          read( knmi_unit, '(A150)', iostat=ios ) astuff150
          IF (ios .ne. 0) goto 997
       END DO
       ! read definition line 1
       read( astuff150, *, iostat=ios ) n_knmi_profiles, n_knmi_levels
       IF (ios .ne. 0) goto 997
       print '(A,I5)',"GetAuxiliaryData: n_knmi_profiles =",n_knmi_profiles
       print '(A,I5)',"GetAuxiliaryData: n_knmi_levels   =",n_knmi_levels
       ! now ready to read records, allocate knmi profile memory structure
       allocate (knmi_z(n_knmi_levels), &
               & knmi_P(n_knmi_levels), &
               & knmi_T(n_knmi_levels),STAT=AllocStatus)
       IF (AllocStatus .ne. 0) goto 999
       allocate (knmi_z_out(n_model_levels), &
               & knmi_z_out_base(n_model_levels), &
               & knmi_z_out_top(n_model_levels), &
               & knmi_P_out(n_model_levels), &
               & knmi_P_out_base(n_model_levels), &
               & knmi_P_out_top(n_model_levels), &
               & knmi_T_out(n_model_levels),STAT=AllocStatus)
       IF (AllocStatus .ne. 0) goto 999
       DO ibin=1,n_model_levels
          knmi_z_out(ibin)=REAL(ibin,r_)*400._r_
          knmi_z_out_base(ibin)=knmi_z_out(ibin)-200._r_
          knmi_z_out_top(ibin) =knmi_z_out(ibin)+200._r_
       ENDDO
    ENDIF

    !-------------------------
    ! allocate profile
    !-------------------------
    !  #[ initialisations and allocations

    flag_KNMI_entry_to_read=.false.

    ! allocate and fill 1 profile as test
    nprofiles = 1
    allocate(profiles(1),STAT=AllocStatus)
    IF (AllocStatus .ne. 0) goto 999
    
    ! set the lat,lon position to the middle of the track
    ! (assume a simple average will do for now, if we need a
    !  more fancy method we can make a special module for it later)
!    profiles(1)%lat = (lat1+lat2)/2
!    profiles(1)%lon = (lon1+lon2)/2
    ! The lat and lon for the profile are read in below from the
    ! data file.
    ! Any mismatch between the input position and the parameters
    ! lat1, lon1, lat2, lon2 should be tested elsewhere.
   
!    ! test the validity if the provided date and time 
!    call TestDateTime(datetime,error_flag)
!       
!    ! construct a date-time stamp in the middle of
!    ! (date,time) and (date,time+timestep)
!    datetime_mid = datetime
!    call IncrementDateTime(datetime_mid,timestep/2)
       
!    profiles(1)%datetime = datetime_mid
    
    ! The date and time for the profile are deduced below from the
    ! data file.
    ! Any mismatch between the input position and the parameters
    ! date_mid, time_mid should be tested elsewhere.
         
    ! fill the atmospheric profiles with data
    nlevels = n_model_levels 
    profiles(1)%nlevels = nlevels
    
    allocate(profiles(1)%z(nlevels),STAT=AllocStatus)
    IF (AllocStatus .ne. 0) goto 999
    
    allocate(profiles(1)%T_nom(nlevels),STAT=AllocStatus)
    IF (AllocStatus .ne. 0) goto 999
    
    allocate(profiles(1)%P_nom(nlevels),STAT=AllocStatus)
    IF (AllocStatus .ne. 0) goto 999

    ! Further profile parameters
    
    allocate(profiles(1)%P_base(nlevels),STAT=AllocStatus)
    IF (AllocStatus .ne. 0) goto 999
    
    allocate(profiles(1)%P_top(nlevels),STAT=AllocStatus)
    IF (AllocStatus .ne. 0) goto 999
    
    allocate(profiles(1)%z_base(nlevels),STAT=AllocStatus)
    IF (AllocStatus .ne. 0) goto 999

    allocate(profiles(1)%z_top(nlevels),STAT=AllocStatus)
    IF (AllocStatus .ne. 0) goto 999
    
    allocate(profiles(1)%err_T(nlevels),STAT=AllocStatus)
    IF (AllocStatus .ne. 0) goto 999

    allocate(profiles(1)%u(nlevels),STAT=AllocStatus)
    IF (AllocStatus .ne. 0) goto 999
    
    allocate(profiles(1)%v(nlevels),STAT=AllocStatus)
    IF (AllocStatus .ne. 0) goto 999
    
    allocate(profiles(1)%rh(nlevels),STAT=AllocStatus)
    IF (AllocStatus .ne. 0) goto 999
    
    allocate(profiles(1)%err_rh(nlevels),STAT=AllocStatus)
    IF (AllocStatus .ne. 0) goto 999

    allocate(profiles(1)%q(nlevels),STAT=AllocStatus)
    IF (AllocStatus .ne. 0) goto 999
    
    allocate(profiles(1)%cc(nlevels),STAT=AllocStatus)
    IF (AllocStatus .ne. 0) goto 999
    
    allocate(profiles(1)%clwc(nlevels),STAT=AllocStatus)
    IF (AllocStatus .ne. 0) goto 999

    allocate(profiles(1)%ciwc(nlevels),STAT=AllocStatus)
    IF (AllocStatus .ne. 0) goto 999
    
    ! fill the geoid/ellipsoid fields
    profiles(1)%geoid_ground_level     = 123.45
    profiles(1)%ellipsoid_ground_level = 456.78

    !  #]

    write(6,*) 'Number of profiles to skip =', num_profiles_to_skip

    !--------------------------------------
    ! skip lines in KNMI file, if required
    !--------------------------------------
    IF (present(knmi_file)) THEN
       flag_KNMI_entry_to_read=.TRUE.
       IF (num_knmi_profiles_to_skip .ge. 1) THEN
          !  #[ skip some profiles if needed, and read data for 1 profile 
          DO i_profiles_skipped = 0, num_knmi_profiles_to_skip
             write(6,*) 'KNMI profiles skipped so far =', i_profiles_skipped
             print *,"GetAuxiliaryData: reading KNMI profile"
             ! read line definition 1
             read( knmi_unit, '(A150)', iostat=ios ) astuff150
             IF (ios .ne. 0) goto 997
             !read( astuff150(1:len_trim(astuff150)),'(f8.2,1x,f8.2)',iostat=ios) lat_at_hdr,lon_at_hdr
             !IF (ios .ne. 0) goto 997
             n_knmi_levels_valid=0_i_
             ! read entire profile
             DO ibin=1,n_knmi_levels
                read( knmi_unit, '(A150)', iostat=ios ) astuff150
                IF (ios .ne. 0) goto 997
                read( astuff150(1:len_trim(astuff150)),'(i6,1x,i6,1x,f6.1,1x,f5.1)',iostat=ios) &
                  & knmi_hs_1,knmi_he_1,knmi_P_1,knmi_T_1
                IF (ios .ne. 0) goto 997
                IF (knmi_hs_1.ge.0 .or. knmi_he_1.ge.0 .or. &
                  & knmi_P_1.gt.0.  .or. knmi_T_1.gt.0.) THEN
                   n_knmi_levels_valid=n_knmi_levels_valid+1_i_
                   knmi_z(n_knmi_levels_valid)=(REAL(knmi_hs_1,r_)+REAL(knmi_he_1,r_))/2._r_
                   knmi_P(n_knmi_levels_valid)=knmi_P_1*100._r_  ! convert to hPa
                   knmi_T(n_knmi_levels_valid)=knmi_T_1
                ENDIF
             ENDDO
          ENDDO
          !  #]
          ! no need to read the next KNMI profile, it has already been read.
          flag_KNMI_entry_to_read=.FALSE.
       ENDIF
    ENDIF

    DO i_profiles_skipped = 0, num_profiles_to_skip
       write(6,*) 'Profiles skipped so far = ', i_profiles_skipped

       !--------------------------------
       ! read KNMI profile, if required
       !--------------------------------
       !  #[ 

       IF ( i_profiles_skipped .eq. num_profiles_to_skip .and. &
          & present(knmi_file)) then

          IF (flag_KNMI_entry_to_read) THEN
             !  #[ read one profile
             print *,"GetAuxiliaryData: reading KNMI profile"
             ! read line definition 1
             read( knmi_unit, '(A150)', iostat=ios ) astuff150
             IF (ios .ne. 0) goto 997
             !read( astuff150(1:len_trim(astuff150)),'(f8.2,1x,f8.2)',iostat=ios) lat_at_hdr,lon_at_hdr
             !IF (ios .ne. 0) goto 997
             n_knmi_levels_valid=0_i_
             ! read entire profile
             DO ibin=1,n_knmi_levels
                read( knmi_unit, '(A150)', iostat=ios ) astuff150
             IF (ios .ne. 0) goto 997
                read( astuff150(1:len_trim(astuff150)),'(i6,1x,i6,1x,f6.1,1x,f5.1)',iostat=ios) &
                  & knmi_hs_1,knmi_he_1,knmi_P_1,knmi_T_1
             IF (ios .ne. 0) goto 997
                IF (knmi_hs_1.ge.0 .or. knmi_he_1.ge.0 .or. &
                  & knmi_P_1.gt.0.  .or. knmi_T_1.gt.0.) THEN
                   n_knmi_levels_valid=n_knmi_levels_valid+1_i_
                   knmi_z(n_knmi_levels_valid)=(REAL(knmi_hs_1,r_)+REAL(knmi_he_1,r_))/2._r_
                   knmi_P(n_knmi_levels_valid)=knmi_P_1*100._r_  ! convert to hPa
                   knmi_T(n_knmi_levels_valid)=knmi_T_1
                ENDIF
             ENDDO
             !  #]
          ENDIF

          print *,"GetAuxiliaryData: n_knmi_levels_valid",n_knmi_levels_valid
          ! spline from KNMI levels to ODB levels
          knmi_P_out=REAL(finterp1(REAL(knmi_z(1:n_knmi_levels_valid),r8_), &
                              REAL(knmi_P(1:n_knmi_levels_valid),r8_), &
                              REAL(knmi_z_out(1:n_model_levels),r8_)),r_)
          knmi_P_out_base=REAL(finterp1(REAL(knmi_z(1:n_knmi_levels_valid),r8_), &
                              REAL(knmi_P(1:n_knmi_levels_valid),r8_), &
                              REAL(knmi_z_out_base(1:n_model_levels),r8_)),r_)
          knmi_P_out_top =REAL(finterp1(REAL(knmi_z(1:n_knmi_levels_valid),r8_), &
                              REAL(knmi_P(1:n_knmi_levels_valid),r8_), &
                              REAL(knmi_z_out_top (1:n_model_levels),r8_)),r_)
          knmi_T_out=REAL(finterp1(REAL(knmi_z(1:n_knmi_levels_valid),r8_), &
                              REAL(knmi_T(1:n_knmi_levels_valid),r8_), &
                              REAL(knmi_z_out(1:n_model_levels),r8_)),r_)

          ! the next KNMI profile will have to be read
          flag_KNMI_entry_to_read=.TRUE.
       ENDIF

       !  #]

       !  #[
       DO ilevel = 0, nlevels

          ! read one line in ODB file
          read_statement_number = 7
          read( in_unit, '(A431)', iostat=ios ) data_line
          IF (ios .ne. 0) goto 997

          if ( i_profiles_skipped .eq. num_profiles_to_skip ) then
             !  #[ read a profile

             ! split the line in substrings, and convert these to numbers
             read_statement_number = 8
             read( data_line(  1: 14), *, iostat=ios ) seqno
             IF (ios .ne. 0) goto 997
             read_statement_number = 9
             read( data_line( 15: 34), *, iostat=ios ) lat_at_hdr
             IF (ios .ne. 0) goto 997
             read_statement_number = 10
             read( data_line( 35: 54), *, iostat=ios ) lon_at_hdr
             IF (ios .ne. 0) goto 997
             read_statement_number = 11
             read( data_line( 55: 74), *, iostat=ios ) lat_at_auxmet
             IF (ios .ne. 0) goto 997
             read_statement_number = 12
             read( data_line( 75: 94), *, iostat=ios ) lon_at_auxmet
             IF (ios .ne. 0) goto 997
             read_statement_number = 13
             read( data_line( 95:114), *, iostat=ios ) model_level
             IF (ios .ne. 0) goto 997
          
             ! a test print
             IF (LocalVerbosity .ge. VerbosityReport) THEN
                if ( ( ( print_level .ge. 1 ) .and. ( model_level .gt. 0 ) ) .or. &
                     ( ( print_level .ge. 0 ) .and. ( model_level .eq. 0 ) ) ) then
                   write(6,*) 'Seqno = ',seqno
                   write(6,*) ' Model level = ',model_level
                   write(6,*) '  lat_at_hdr    = ', lat_at_hdr
                   write(6,*) '  lon_at_hdr    = ', lon_at_hdr
          ! removed these two from display since we do not save them
          !        write(6,*) '  lat_at_auxmet = ', lat_at_auxmet
          !        write(6,*) '  lon_at_auxmet = ', lon_at_auxmet
                end if
             END IF
            
             if ( model_level .gt. 0 ) then
                !  #[ Proper layers, i.e. not surface
             
                read_statement_number = 14
                read( data_line(115:134), *, iostat=ios ) ptop
                IF (ios .ne. 0) goto 997
                read_statement_number = 15
                read( data_line(135:154), *, iostat=ios ) pnom
                IF (ios .ne. 0) goto 997
                read_statement_number = 16
                read( data_line(155:174), *, iostat=ios ) ztop
                IF (ios .ne. 0) goto 997
                read_statement_number = 17
                read( data_line(175:194), *, iostat=ios ) znom
                IF (ios .ne. 0) goto 997

!       u and v are NULL
!                read_statement_number = 18
!                read( data_line(195:214), *, iostat=ios ) u
!                IF (ios .ne. 0) goto 997
!                read_statement_number = 19
!                read( data_line(215:234), *, iostat=ios ) v
!                IF (ios .ne. 0) goto 997
!                u=0.
!                v=0.
                u = missing_indicator_real
                v = missing_indicator_real                    
                read_statement_number = 20
                read( data_line(235:254), *, iostat=ios ) t
                IF (ios .ne. 0) goto 997
!      
!       RH is NULL
!                read_statement_number = 21
!                read( data_line(255:274), *, iostat=ios ) rh
!                IF (ios .ne. 0) goto 997
!                rh=0.
                rh = missing_indicator_real

                read_statement_number = 22
                read( data_line(275:294), *, iostat=ios ) q
                IF (ios .ne. 0) goto 997
                read_statement_number = 23
                read( data_line(295:314), *, iostat=ios ) cc
                IF (ios .ne. 0) goto 997
                read_statement_number = 24
                read( data_line(315:334), *, iostat=ios ) clwc
                IF (ios .ne. 0) goto 997
                read_statement_number = 25
                read( data_line(335:354), *, iostat=ios ) ciwc
                IF (ios .ne. 0) goto 997
   
                err_T  = 0.8_r4_ ! Kelvin
                err_rh = 0.4_r4_ ! 40% error in RH
             
                ! Convert from geopotential to geopotential height
                znom = znom / Rg

                ! use KNMI values, if required
                IF (present(knmi_file)) THEN
                   znom = knmi_z_out(n_model_levels-model_level+1)
                   zbase= knmi_z_out_base(n_model_levels-model_level+1) * Rg
                   ztop = knmi_z_out_top (n_model_levels-model_level+1) * Rg
                   t    = knmi_T_out(n_model_levels-model_level+1)
                   pnom = knmi_P_out(n_model_levels-model_level+1)
                   pbase= knmi_P_out_base(n_model_levels-model_level+1)
                   ptop = knmi_P_out_top (n_model_levels-model_level+1)
                   if ( model_level .eq. n_model_levels ) then
                           profiles(1)%z_base( model_level ) = zbase / Rg
                           profiles(1)%P_base( model_level ) = pbase
                   endif
               ENDIF

               if( print_level .ge. 1 ) then
                   IF (LocalVerbosity .ge. VerbosityReport) THEN
                      ! a test print
                      write(6,*) '  ptop = ', ptop
                      write(6,*) '  pnom = ', pnom
                      write(6,*) '  ztop = ', ztop
                      write(6,*) '  znom = ', znom
!                      write(6,*) '  u    = ', u
!                      write(6,*) '  v    = ', v
                      write(6,*) '  t    = ', t
!                      write(6,*) '  rh   = ', rh
                      write(6,*) '  q    = ', q
                      write(6,*) '  cc   = ', cc
                      write(6,*) '  clwc = ', clwc
                      write(6,*) '  ciwc = ', ciwc
                   END IF
                endif
             
                ! copy the data to the profile struct for later use
     
                profiles(1)%z(     model_level ) = znom
                profiles(1)%T_nom( model_level ) = t
                profiles(1)%P_nom( model_level ) = pnom
             
                if ( model_level .gt. 1 ) profiles(1)%P_base( model_level - 1 ) = ptop
                profiles(1)%P_top ( model_level ) = ptop

                if ( model_level .gt. 1 ) profiles(1)%z_base( model_level - 1 ) = ztop / Rg
                profiles(1)%z_top ( model_level ) = ztop / Rg
          
                profiles(1)%err_T( model_level ) = err_T
                profiles(1)%u( model_level ) = u
                profiles(1)%v( model_level ) = v
                profiles(1)%rh( model_level ) = rh
                profiles(1)%err_rh( model_level ) = err_rh
                profiles(1)%q( model_level ) = q
                profiles(1)%cc( model_level ) = cc
                profiles(1)%clwc( model_level ) = clwc
                profiles(1)%ciwc( model_level ) = ciwc
                !  #]
             else
                !  #[ model level eq 0, so we are on the surface 
   
                read_statement_number = 26
                read( data_line(115:134), *, iostat=ios ) ps
                IF (ios .ne. 0) goto 997
                read_statement_number = 27
                read( data_line(155:174), *, iostat=ios ) zs
                IF (ios .ne. 0) goto 997
                read_statement_number = 28
                read( data_line(195:214), *, iostat=ios ) u10
                IF (ios .ne. 0) goto 997
                read_statement_number = 29
                read( data_line(215:234), *, iostat=ios ) v10
                IF (ios .ne. 0) goto 997

!                read_statement_number = 30
!                read( data_line(355:370), *, iostat=ios ) timeslot_at_timeslotindex
!                IF (ios .ne. 0) goto 997
   
                read_statement_number = 31
                read( data_line(371:383), *, iostat=ios ) tslot_at_index
                IF (ios .ne. 0) goto 997

!                obs_date_string = data_line(384:395)
!                obs_time_string = data_line(396:407)

                an_date_string = data_line(408:419)
                an_time_string = data_line(420:431)
      
                read_statement_number = 36
                read( an_date_string( 5: 8), *, iostat=ios ) an_year
                IF (ios .ne. 0) goto 997
                read_statement_number = 37
                read( an_date_string( 9:10), *, iostat=ios ) an_month
                IF (ios .ne. 0) goto 997
                read_statement_number = 38
                read( an_date_string(11:12), *, iostat=ios ) an_day
                IF (ios .ne. 0) goto 997
                read_statement_number = 39
                read( an_time_string( 5: 8), *, iostat=ios ) an_hour
                IF (ios .ne. 0) goto 997
                read_statement_number = 40
                read( an_time_string( 9:10), *, iostat=ios ) an_minute
                IF (ios .ne. 0) goto 997
                read_statement_number = 41
                read( an_time_string(11:12), *, iostat=ios ) an_second
                IF (ios .ne. 0) goto 997

                call SetDateTime(datetime_analysis,&
                                 an_year,an_month,an_day,&
                                 an_hour,an_minute,an_second)

                ! Display these even though we do not save them in profiles
                ! for debugging purposes
                IF (LocalVerbosity .ge. VerbosityReport) THEN
                   if( print_level .ge. 0 ) then
                      write(6,*) '  ps  = ', ps
                      write(6,*) '  zs  = ',zs
                      write(6,*) '  u10 = ',u10
                      write(6,*) '  v10 = ',v10
                      write(6,*) '  tslot  = ', tslot_at_index
                      write(6,*) '  andate = ', an_date_string
                      write(6,*) '  antime = ', an_time_string
                  endif
                END IF
                
                profiles(1)%lat = lat_at_hdr
                profiles(1)%lon = lon_at_hdr
   
   
                ! construct a date-time stamp from the analysis and timeslot 
                ! information present in the IFS ODB (ascii input data file)
                datetime_timeslot = datetime_analysis
                time_change   = ( tslot_at_index - tslot_analysis ) * slot_seconds
                
                call TestDateTime(datetime_timeslot,error_flag)
                IF (error_flag .ne. no_error) return
   
                call IncrementDateTime(datetime_timeslot,time_change)
      
                profiles(1)%datetime = datetime_timeslot

                ! Meteorological surface parameters
                profiles(1)%us = u10
                profiles(1)%vs = v10
                profiles(1)%ps = ps
                profiles(1)%err_ps = err_ps
                profiles(1)%zs = zs / Rg ! geopotential converted to metres

                IF (.not.(present(knmi_file))) THEN
                   profiles(1)%P_base(nlevels) = ps
                   profiles(1)%z_base(nlevels) = zs / Rg
                ENDIF
             !  #]
             endif
             !  #]             
          endif ! i_profiles_skipped .eq. num_profiles_to_skip       

       END DO ! ilevel
       !  #]

    END DO ! i_profiles_skipped

    ! Close input file
    close( in_unit )
    call free_lun(in_unit)

    IF (present(knmi_file)) THEN
       close( knmi_unit )
       call free_lun(knmi_unit)
       deallocate(knmi_z,knmi_P,knmi_T,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) goto 999
       deallocate(knmi_z_out,knmi_P_out,knmi_T_out,STAT=AllocStatus)
       IF (AllocStatus .ne. 0) goto 999
    ENDIF

    return
    !  #[ error handlers 

    ! print warning and report the error in case a read statement failed
997 print *,"Could not properly read inputfile: ",trim(in_file)
    print *,"this is probably due to a problem reading the format at"
    print *,"read_statement_number: ",read_statement_number
    ! printing of these dummy variables suppresses several warnings about 
    ! variables that are set but never used, when compiling with g95, and
    ! since these print may also be usefull for debugging, I added them here
    print *,"dummy_character = ",dummy_character
    print *,"dummy_integer   = ",dummy_integer
    print *,"lat_at_auxmet   = ",lat_at_auxmet
    print *,"lon_at_auxmet   = ",lon_at_auxmet
    
    error_flag = error_reading_file
    return

    ! print warning and report the error in case the file could not be opened
998 print *,"Could not open inputfile: ",trim(in_file)
    error_flag = error_opening_file
    return

    ! print a warning and report the error in case of allocation problems
999 print *,"ERROR: allocation failure in: get_auxiliary_data"
    error_flag = error_allocate
    return
    !  #]
  end subroutine GetAuxiliaryData
    !  #]

  subroutine TestPrintAuxiliaryData(RawProfile)
    !  #[
    ! inputs
    TYPE(profile_type) :: RawProfile
    ! outputs none

    ! local variables
    integer(i_) :: i,j,nelements

    ! generate some testprints

       ! TODO: remove variable i and print when
       !       testoutput changes are acceptable
       i = 1
       print *,"contents of profile ",i

       print *,"REALACC(6) profile, lat, lon = ", &
                i, ", ",  RawProfile%lat, ", "
       print *, RawProfile%lon," ENDREALACC"

       IF (associated(RawProfile%z)) THEN
          nelements = size(RawProfile%z)
          print *,"z = "
          print *,"REALACC(5) ",(RawProfile%z(j),j=1,nelements),"ENDREALACC"
       ELSE
          print *,"z = [not associated]"
       END IF

       IF (associated(RawProfile%T_nom)) THEN
          nelements = size(RawProfile%T_nom)
          print *,"T_nom = "
          print *,"REALACC(5) ",(RawProfile%T_nom(j),j=1,nelements)," ENDREALACC"
       ELSE
          print *,"T_nom = [not associated]"
       END IF

       IF (associated(RawProfile%P_nom)) THEN
          nelements = size(RawProfile%P_nom)
          print *,"P_nom = "
          print *,"REALACC(5) ",(RawProfile%P_nom(j),j=1,nelements)," ENDREALACC"
       ELSE
          print *,"P_nom = [not associated]"
       END IF

  end subroutine TestPrintAuxiliaryData
    !  #]
  subroutine Init_Profile(profile,n_model_layers,error_flag)
    !  #[
    TYPE(profile_type), intent(out) :: profile ! output
    integer(IntAus),    intent(in)  :: n_model_layers
    integer,            intent(out) :: error_flag

    ! local variables
    integer(i_)     :: AllocStatus

    error_flag = no_error

    profile%lat     = missing_indicator_real
    profile%lon     = missing_indicator_real
    call InitDateTime(profile%datetime)
    profile%us      = missing_indicator_real
    profile%vs      = missing_indicator_real
    profile%ps      = missing_indicator_real
    profile%err_ps  = missing_indicator_real
    profile%zs      = missing_indicator_real
    profile%nlevels = -1
    nullify(profile%z)
    nullify(profile%T_nom)
    nullify(profile%P_nom)
    nullify(profile%P_base)
    nullify(profile%P_top)
    nullify(profile%z_base)
    nullify(profile%z_top)
    nullify(profile%err_T)
    nullify(profile%u)
    nullify(profile%v)
    nullify(profile%rh)
    nullify(profile%err_rh)
    nullify(profile%q)
    nullify(profile%cc)
    nullify(profile%clwc)
    nullify(profile%ciwc)
    profile%geoid_ground_level     = missing_indicator_real
    profile%ellipsoid_ground_level = missing_indicator_real

    profile%nlevels = n_model_layers

    !---------------------------
    ! Allocate profile arrays
    !---------------------------
    ! TODO: check that err_T is not needed in the baseline L2BP    
    ! (Poli, April 28 2006)
    allocate(profile%z(n_model_layers)    ,&
             profile%P_nom(n_model_layers),&
             profile%T_nom(n_model_layers),&
             profile%u(n_model_layers)    ,&
             profile%v(n_model_layers)    ,&
    !        profile%err_T(n_model_layers),&
             STAT=AllocStatus)
    IF (AllocStatus .ne. 0) THEN
       print *,"Allocation problem for profile in Init_Profile()"
       error_flag = error_allocate
       return
    END IF

  end subroutine Init_Profile
    !  #]
  subroutine Delete_Profile(profile,error_flag)
    !  #[
    TYPE(profile_type), intent(inout) :: profile
    integer,            intent(out)   :: error_flag

    error_flag = no_error

    IF (associated(profile%z)) deallocate(profile%z)
    IF (associated(profile%P_nom)) deallocate(profile%P_nom)
    IF (associated(profile%T_nom)) deallocate(profile%T_nom)
    IF (associated(profile%P_base)) deallocate(profile%P_base)
    IF (associated(profile%P_top)) deallocate(profile%P_top)
    IF (associated(profile%z_base)) deallocate(profile%z_base)
    IF (associated(profile%z_top)) deallocate(profile%z_top)
    IF (associated(profile%err_T)) deallocate(profile%err_T)
    IF (associated(profile%u)) deallocate(profile%u)
    IF (associated(profile%v)) deallocate(profile%v)
    IF (associated(profile%rh)) deallocate(profile%rh)
    IF (associated(profile%err_rh)) deallocate(profile%err_rh)
    IF (associated(profile%q)) deallocate(profile%q)
    IF (associated(profile%cc)) deallocate(profile%cc)
    IF (associated(profile%clwc)) deallocate(profile%clwc)
    IF (associated(profile%ciwc)) deallocate(profile%ciwc)

  end subroutine Delete_Profile
    !  #]
  subroutine DeallocAuxiliaryData(profiles) ! input
    !  #[

    ! inputs
    TYPE(profile_type), dimension(:), pointer :: profiles

    ! outputs none
    ! side effect: the profiles will be deallocated after this call

    ! local variables
    integer(i_) :: i

    IF (.not. associated(profiles)) THEN
       IF (LocalVerbosity .ge. VerbosityWarn) THEN
          print *,"WARNING in dealloc_auxiliary_data:"
          print *,"==> the profiles array seems not associated to any memory"
          print *,"nothing to do ..."
       END IF
       return
    END IF

    ! first deallocate the z, T_nom and P_nom arrays inside the profiles-struct
    DO i=1,size(profiles)
       IF (associated(profiles(i)%z)) THEN
         deallocate(profiles(i)%z)
       ELSE
          IF (LocalVerbosity .ge. VerbosityWarn) THEN
             print *,"WARNING in dealloc_auxiliary_data:"
             print *,"for profile ",i
             print *,"==> the z array seems not associated to any memory"
             print *,"nothing to do, continuing ..."
          END IF
       END IF

       IF (associated(profiles(i)%T_nom)) THEN
          deallocate(profiles(i)%T_nom)
       ELSE
          IF (LocalVerbosity .ge. VerbosityWarn) THEN
             print *,"WARNING in dealloc_auxiliary_data:"
             print *,"for profile ",i
             print *,"==> the T_nom array seems not associated to any memory"
             print *,"nothing to do, continuing ..."
          END IF
       END IF

       IF (associated(profiles(i)%P_nom)) THEN
          deallocate(profiles(i)%P_nom)
       ELSE
          IF (LocalVerbosity .ge. VerbosityWarn) THEN
             print *,"WARNING in dealloc_auxiliary_data:"
             print *,"for profile ",i
             print *,"==> the P_nom array seems not associated to any memory"
             print *,"nothing to do, continuing ..."
          END IF
       END IF

       IF (associated(profiles(i)%P_base)) THEN
          deallocate(profiles(i)%P_base)
       ELSE
          IF (LocalVerbosity .ge. VerbosityWarn) THEN
             print *,"WARNING in dealloc_auxiliary_data:"
             print *,"for profile ",i
             print *,"==> the P_base array seems not associated to any memory"
             print *,"nothing to do, continuing ..."
          END IF
       END IF

       IF (associated(profiles(i)%P_top)) THEN
          deallocate(profiles(i)%P_top)
       ELSE
          IF (LocalVerbosity .ge. VerbosityWarn) THEN
             print *,"WARNING in dealloc_auxiliary_data:"
             print *,"for profile ",i
             print *,"==> the P_top array seems not associated to any memory"
             print *,"nothing to do, continuing ..."
          END IF
       END IF

       IF (associated(profiles(i)%Z_base)) THEN
          deallocate(profiles(i)%Z_base)
       ELSE
          IF (LocalVerbosity .ge. VerbosityWarn) THEN
             print *,"WARNING in dealloc_auxiliary_data:"
             print *,"for profile ",i
             print *,"==> the Z_base array seems not associated to any memory"
             print *,"nothing to do, continuing ..."
          END IF
       END IF

       IF (associated(profiles(i)%Z_top)) THEN
          deallocate(profiles(i)%Z_top)
       ELSE
          IF (LocalVerbosity .ge. VerbosityWarn) THEN
             print *,"WARNING in dealloc_auxiliary_data:"
             print *,"for profile ",i
             print *,"==> the Z_top array seems not associated to any memory"
             print *,"nothing to do, continuing ..."
          END IF
       END IF

       IF (associated(profiles(i)%err_T)) THEN
          deallocate(profiles(i)%err_T)
       ELSE
          IF (LocalVerbosity .ge. VerbosityWarn) THEN
             print *,"WARNING in dealloc_auxiliary_data:"
             print *,"for profile ",i
             print *,"==> the err_T array seems not associated to any memory"
             print *,"nothing to do, continuing ..."
          END IF
       END IF

       IF (associated(profiles(i)%u)) THEN
          deallocate(profiles(i)%u)
       ELSE
          IF (LocalVerbosity .ge. VerbosityWarn) THEN
             print *,"WARNING in dealloc_auxiliary_data:"
             print *,"for profile ",i
             print *,"==> the u array seems not associated to any memory"
             print *,"nothing to do, continuing ..."
          END IF
       END IF

       IF (associated(profiles(i)%v)) THEN
          deallocate(profiles(i)%v)
       ELSE
          IF (LocalVerbosity .ge. VerbosityWarn) THEN
             print *,"WARNING in dealloc_auxiliary_data:"
             print *,"for profile ",i
             print *,"==> the v array seems not associated to any memory"
             print *,"nothing to do, continuing ..."
          END IF
       END IF

       IF (associated(profiles(i)%rh)) THEN
          deallocate(profiles(i)%rh)
       ELSE
          IF (LocalVerbosity .ge. VerbosityWarn) THEN
             print *,"WARNING in dealloc_auxiliary_data:"
             print *,"for profile ",i
             print *,"==> the rh array seems not associated to any memory"
             print *,"nothing to do, continuing ..."
          END IF
       END IF

       IF (associated(profiles(i)%err_rh)) THEN
          deallocate(profiles(i)%err_rh)
       ELSE
          IF (LocalVerbosity .ge. VerbosityWarn) THEN
             print *,"WARNING in dealloc_auxiliary_data:"
             print *,"for profile ",i
             print *,"==> the err_rh array seems not associated to any memory"
             print *,"nothing to do, continuing ..."
          END IF
       END IF

       IF (associated(profiles(i)%q)) THEN
          deallocate(profiles(i)%q)
       ELSE
          IF (LocalVerbosity .ge. VerbosityWarn) THEN
             print *,"WARNING in dealloc_auxiliary_data:"
             print *,"for profile ",i
             print *,"==> the q array seems not associated to any memory"
             print *,"nothing to do, continuing ..."
          END IF
       END IF

       IF (associated(profiles(i)%cc)) THEN
          deallocate(profiles(i)%cc)
       ELSE
          IF (LocalVerbosity .ge. VerbosityWarn) THEN
             print *,"WARNING in dealloc_auxiliary_data:"
             print *,"for profile ",i
             print *,"==> the cc array seems not associated to any memory"
             print *,"nothing to do, continuing ..."
          END IF
       END IF

       IF (associated(profiles(i)%clwc)) THEN
          deallocate(profiles(i)%clwc)
       ELSE
          IF (LocalVerbosity .ge. VerbosityWarn) THEN
             print *,"WARNING in dealloc_auxiliary_data:"
             print *,"for profile ",i
             print *,"==> the clwc array seems not associated to any memory"
             print *,"nothing to do, continuing ..."
          END IF
       END IF

       IF (associated(profiles(i)%ciwc)) THEN
          deallocate(profiles(i)%ciwc)
       ELSE
          IF (LocalVerbosity .ge. VerbosityWarn) THEN
             print *,"WARNING in dealloc_auxiliary_data:"
             print *,"for profile ",i
             print *,"==> the ciwc array seems not associated to any memory"
             print *,"nothing to do, continuing ..."
          END IF
       END IF
    END DO

    ! then deallocate the struct itself
    deallocate(profiles)
    nullify(profiles)

  end subroutine DeallocAuxiliaryData

    !  #]
  subroutine RawProfile_to_AMD_DataStructure( &
                               fill_off_nadir_flag, & ! input 
                               RawProfile,          & ! input
                               AMD,                 & ! output
                               error_flag           ) ! output

    !  #[ transfer values from RawProfile to AMD
    
    ! inputs
    logical           , intent(in) :: fill_off_nadir_flag
    TYPE(profile_type), intent(in) :: RawProfile

    ! outputs
    TYPE(AMD_DataType), intent(inout) :: AMD
    integer,            intent(out)   :: error_flag

    ! local variables
    TYPE(AMD_Geoloc_ADS_Type), pointer :: Geoloc_ADS_selected
    TYPE(AMD_Met_MDS_Type),    pointer ::    Met_MDS_selected
    integer(IntAus)                    :: i_layer
    real(r8_)                          :: rh_positive, cc_positive

    error_flag = no_error

    if ( fill_off_nadir_flag ) then
       Geoloc_ADS_selected => AMD%Geoloc_ADS_off_nadir
       Met_MDS_selected    => AMD%Met_MDS_off_nadir
    else
       Geoloc_ADS_selected => AMD%Geoloc_ADS_nadir
       Met_MDS_selected    => AMD%Met_MDS_nadir
    end if

! TO DO: some logic to select nadir instead.
!        Needs an input argument.

    Geoloc_ADS_selected%DateTime  = RawProfile%DateTime
    Geoloc_ADS_selected%Latitude  = FAdoxy_to_IntAl(RawProfile%lat,scale=1000000._r8_)
    Geoloc_ADS_selected%Longitude = FAdoxy_to_IntAl(RawProfile%lon,scale=1000000._r8_)

!! TODO: change start_of_obs_datetime to DateTime
!    Met_MDS_selected%Start_of_Obs_DateTime     = RawProfile%DateTime
! Num_of_Model_Layers?
    Met_MDS_selected%us           = FAdoxy_to_IntAs( RawProfile%us,scale=100._r8_)
    Met_MDS_selected%vs           = FAdoxy_to_IntAs( RawProfile%vs,scale=100._r8_)
    Met_MDS_selected%ps           = FAdoxy_to_IntAul(RawProfile%ps)
    Met_MDS_selected%err_ps       = RawProfile%err_ps
    Met_MDS_selected%zs           = FAdoxy_to_IntAl( RawProfile%zs,scale=100._r8_)
!    Met_MDS_selected%zs           = maxval_IntAl ! missing

    do i_layer = 1, size(RawProfile%P_base)
       Met_MDS_selected%Met_Layer(i_layer)%Validity_Flag = -2 ! -1 when p,z,T all valid, 0 when everything valid

       Met_MDS_selected%Met_Layer(i_layer)%pbase = FAdoxy_to_IntAul(RawProfile%P_base(i_layer) )
       Met_MDS_selected%Met_Layer(i_layer)%ptop  = FAdoxy_to_IntAul(RawProfile%P_top (i_layer) )
       Met_MDS_selected%Met_Layer(i_layer)%pnom  = FAdoxy_to_IntAul(RawProfile%P_nom (i_layer) )

       Met_MDS_selected%Met_Layer(i_layer)%zbase = FAdoxy_to_IntAl( RawProfile%z_base(i_layer),scale=100._r8_)
       Met_MDS_selected%Met_Layer(i_layer)%ztop  = FAdoxy_to_IntAl( RawProfile%z_top (i_layer),scale=100._r8_)
       Met_MDS_selected%Met_Layer(i_layer)%znom  = FAdoxy_to_IntAl( RawProfile%z     (i_layer),scale=100._r8_)
!        Met_MDS_selected%Met_Layer(i_layer)%zbase  = maxval_IntAl ! missing
!        Met_MDS_selected%Met_Layer(i_layer)%ztop   = maxval_IntAl ! missing
!        Met_MDS_selected%Met_Layer(i_layer)%znom   = maxval_IntAl ! missing

       Met_MDS_selected%Met_Layer(i_layer)%T     = FAdoxy_to_IntAus( RawProfile%T_nom (i_layer),scale=100._r8_)
       Met_MDS_selected%Met_Layer(i_layer)%err_T = FAdoxy_to_IntAus( RawProfile%err_T (i_layer),scale=100._r8_)

       Met_MDS_selected%Met_Layer(i_layer)%u     = FAdoxy_to_IntAs( RawProfile%u (i_layer),scale=100._r8_)
       Met_MDS_selected%Met_Layer(i_layer)%v     = FAdoxy_to_IntAs( RawProfile%v (i_layer),scale=100._r8_)

       rh_positive                               = max(        RawProfile%rh(i_layer), 0._r8_ )
       Met_MDS_selected%Met_Layer(i_layer)%rh    = FAdoxy_to_IntAuc( rh_positive,scale=100._r8_)

       Met_MDS_selected%Met_Layer(i_layer)%err_rh=              RawProfile%err_rh(i_layer) * 100._FAdoxy
       Met_MDS_selected%Met_Layer(i_layer)%q     =              RawProfile%q     (i_layer)

       cc_positive                               = max(         RawProfile%cc(i_layer), 0._r8_ )
       Met_MDS_selected%Met_Layer(i_layer)%cc    = FAdoxy_to_IntAuc( cc_positive,scale=100._r8_)
       Met_MDS_selected%Met_Layer(i_layer)%clwc  =              RawProfile%clwc  (i_layer)
       Met_MDS_selected%Met_Layer(i_layer)%ciwc  =              RawProfile%ciwc  (i_layer)

    end do

  end subroutine RawProfile_to_AMD_DataStructure
    !  #]
  subroutine Copy_AMD_to_WorkingData(from_off_nadir_flag, &
                                     AMD_DSR,&
                                     L1B,WorkingData,&
                                             error_flag)
    !  #[

    logical           ,     intent(in)    :: from_off_nadir_flag ! input
    TYPE(AMD_DataType),     intent(in)    :: AMD_DSR             ! input
    TYPE(L1B_DataType),     intent(in)    :: L1B
    TYPE(WorkingDataType),  intent(inout) :: WorkingData ! input (for the altitudes)
                                                         ! output (working data)
    integer(i_),            intent(out)   :: error_flag

    ! local variables
    TYPE(profile_type)                  :: raw_profile
    integer(IntAus)                     :: n_model_layers

    error_flag = no_error

    !-------------------------------------
    ! Determine the number of model layers
    !-------------------------------------
    call GetIntAus(AMD_DSR%SPH%Num_of_Model_Layers, n_model_layers, error_flag)
    IF (error_flag .ne. no_error) return
    ! print *, "n_model_layers =", n_model_layers

    call Init_Profile(raw_profile,n_model_layers,error_flag)
    IF (error_flag .ne. no_error) return

    call Copy_AMD_to_RawProfile(from_off_nadir_flag, AMD_DSR, &
                                raw_profile, error_flag)
    IF ( error_flag .ne. no_error ) return

    call Interp_RawProf_to_WorkingData(&
                                raw_profile, L1B, &
                                WorkingData, error_flag)
    IF ( error_flag .ne. no_error ) return

    call Delete_Profile(raw_profile,error_flag)
    IF ( error_flag .ne. no_error ) return

  end subroutine Copy_AMD_to_WorkingData

    !  #]
  subroutine Copy_AMD_to_RawProfile(from_off_nadir_flag, AMD_DSR, &
                                    RawProfile, error_flag)
    !  #[
    logical           ,     intent(in)    :: from_off_nadir_flag ! input
    TYPE(AMD_DataType),     intent(in)    :: AMD_DSR             ! input

    TYPE(profile_type), intent(out)   :: RawProfile          ! output
    integer(i_),            intent(out)   :: error_flag          ! output

    ! local variables
    TYPE(AMD_Geoloc_ADS_type), pointer :: AMD_Geoloc_ADS_Selected
    TYPE(AMD_Met_MDS_type),    pointer :: AMD_Met_MDS_Selected
    integer(IntAus) :: i_layer, n_model_layers
    integer(i_)        :: n_raw_profiles ! only needed for testoutput preservation

    error_flag = no_error

    !-------------------------------------
    ! Determine the number of model layers
    !-------------------------------------
    n_model_layers = RawProfile%nlevels

    !-------------------------------------
    ! Point to off_nadir or nadir datasets
    !-------------------------------------

    IF ( from_off_nadir_flag ) THEN
       AMD_Geoloc_ADS_selected => AMD_DSR%Geoloc_ADS_off_nadir
       AMD_Met_MDS_selected    => AMD_DSR%Met_MDS_off_nadir
    ELSE
       AMD_Geoloc_ADS_selected => AMD_DSR%Geoloc_ADS_nadir
       AMD_Met_MDS_selected    => AMD_DSR%Met_MDS_nadir
    END IF

    !---------------------------------------------------
    ! Copy from AMD_DSR to RawProfile non-array elements
    !---------------------------------------------------

    RawProfile%DateTime = AMD_Geoloc_ADS_selected%DateTime
    RawProfile%lat      = AMD_Geoloc_ADS_selected%Latitude  * 1.e-6_r8_
    RawProfile%lon      = AMD_Geoloc_ADS_selected%Longitude * 1.e-6_r8_

    RawProfile%us = AMD_Met_MDS_selected%us * 1.e-2_r8_
    RawProfile%vs = AMD_Met_MDS_selected%vs * 1.e-2_r8_
    RawProfile%ps = real(AMD_Met_MDS_selected%ps,r8_)
    RawProfile%err_ps = AMD_Met_MDS_selected%err_ps
    RawProfile%zs = AMD_Met_MDS_selected%zs * 1.e-2_r8_ ! activate when not missing

    !---------------------------------------
    ! Copy from AMD_DSR to RawProfile arrays
    !---------------------------------------

    layer_loop: DO i_layer = 1, n_model_layers
       RawProfile%z(i_layer)    = AMD_Met_MDS_selected%met_layer(i_layer)%znom * 1.e-2_r8_
       RawProfile%P_nom(i_layer)= AMD_Met_MDS_selected%met_layer(i_layer)%pnom
       RawProfile%T_nom(i_layer)= AMD_Met_MDS_selected%met_layer(i_layer)%t * 1.e-2_r8_
       RawProfile%u(i_layer)    = AMD_Met_MDS_selected%met_layer(i_layer)%u
       RawProfile%v(i_layer)    = AMD_Met_MDS_selected%met_layer(i_layer)%v
    END DO layer_loop


       ! Some prints to preserve testoutput
       ! TODO: Decide whether to remove the following 
       !       prints, resulting in testoutput changes
       !
       print *, 'Conversion from AMD_DataStructure to RawProfile ...'
       n_raw_profiles = 1
       print *,"n_raw_profiles = ",n_raw_profiles
       call TestPrintAuxiliaryData(RawProfile)

  end subroutine Copy_AMD_to_RawProfile
    !  #]
  subroutine Interp_RawProf_to_WorkingData( &
                                     raw_profile, L1B, &
                                     WorkingData, error_flag)

    !  #[
    TYPE(profile_type), intent(in)    :: raw_profile
    TYPE(L1B_DataType),     intent(in)    :: L1B
    TYPE(WorkingDataType),  intent(inout) :: WorkingData ! input (for the altitudes)
                                                         ! output (working data)
    integer(i_),            intent(out)   :: error_flag

    ! local variables
    TYPE(WD_MieRangeGateType),      pointer :: WD_MieRangeGate 
    TYPE(WD_RayleighRangeGateType), pointer :: WD_RayleighRangeGate 
    integer(i_) :: m, r

    ! this is no longer a parameter, but the actual value, 
    ! read from the L1B file, and used for dimensioning the Working datastructure
    integer(i_) :: N_meas
    integer(i_) :: N_range_gates
    real(r8_) :: altitude_mid_wgs84, geoid_above_wgs84 ! Both relative to WGS84
    real(r8_) :: altitude_mid                          ! Relative to geoid

    error_flag = no_error
    N_meas = size(WorkingData%MieMeas)
    N_range_gates = size(WorkingData%MieMeas(1)%RangeGate) ! 24 ! current used nr of gates    

!print *,"testjos: inside Interp_RawProf_to_WorkingData()"
!print *,"testjos: N_meas        = ",N_meas
!print *,"testjos: N_range_gates = ",N_range_gates
!print *,"testjos: "

    ! Get the geoid offset from L1B data for conversion of
    ! L1B altitudes to NWP geopotential height in interpolations
    !
    geoid_above_wgs84 = L1B%Geoloc_ADS%Obs_Geoloc%Geoid_Separation_of_Height_Bin

    meas_loop: DO m=1,N_meas
       rangegate_loop: DO r=1,N_range_gates
          ! set some pointers for shorter notation to the working data structs
          WD_RayleighRangeGate => WorkingData%RayleighMeas(m)%RangeGate(r)
          WD_MieRangeGate      => WorkingData%MieMeas(     m)%RangeGate(r)

          !=============================================================
          ! copy the needed Rayleigh data
          !=============================================================

          altitude_mid_wgs84 = &
               (WorkingData%RayleighMeas(m)%RangeGate(r)%alt_start + &
                WorkingData%RayleighMeas(m)%RangeGate(r)%alt_end      )/2._r8_
          altitude_mid = altitude_mid_wgs84 - geoid_above_wgs84 ! Now above geoid

          IF (.not. associated(raw_profile%z)) THEN
             print *,"ERROR in Interp_RawProf_to_WorkingData():"
             print *,"raw_profile%z seems not associated, so no NWP data is available!"
             print *,"or if they were, vertical interpolation is impossible....."
             error_flag = error_programming
             return
          END IF

          IF (associated(raw_profile%P_nom)) THEN
             WD_RayleighRangeGate%p = interpolate(raw_profile%z,raw_profile%P_nom,altitude_mid)
          ELSE
             print *,"ERROR in Interp_RawProf_to_WorkingData():"
             print *,"raw_profile%P_nom seems not associated, so no p data is available!"
             print *,"marking it as missing for now"
             WD_RayleighRangeGate%p = missing_indicator_real
          END IF

          IF (associated(raw_profile%T_nom)) THEN
             WD_RayleighRangeGate%T = interpolate(raw_profile%z,raw_profile%T_nom,altitude_mid)
          ELSE
             print *,"ERROR in Interp_RawProf_to_WorkingData():"
             print *,"raw_profile%T_nom seems not associated, so no T data is available!"
             print *,"marking it as missing for now"
             WD_RayleighRangeGate%T = missing_indicator_real
          END IF

          IF (associated(raw_profile%u)) THEN
             WD_RayleighRangeGate%u = interpolate(raw_profile%z,raw_profile%u,    altitude_mid)
          ELSE
             print *,"ERROR in Interp_RawProf_to_WorkingData():"
             print *,"raw_profile%u seems not associated, so no u data is available!"
             print *,"marking it as missing for now"
             WD_RayleighRangeGate%u = missing_indicator_real
          END IF

          IF (associated(raw_profile%v)) THEN
             WD_RayleighRangeGate%v = interpolate(raw_profile%z,raw_profile%v,    altitude_mid)
          ELSE
             print *,"ERROR in Interp_RawProf_to_WorkingData():"
             print *,"raw_profile%v seems not associated, so no v data is available!"
             print *,"marking it as missing for now"
             WD_RayleighRangeGate%v = missing_indicator_real
          END IF

!          RayleighRangeGate%SatRange = missing_indicator_real
!          RayleighRangeGate%IncAngle = missing_indicator_real
!          RayleighRangeGate%AziAngle = missing_indicator_real

!          print *,"testjos: r = ",r
!          print *,"testjos: altitude_mid = ",altitude_mid
!          print *,"testjos: p = ",RayleighRangeGate%p
!          print *,"testjos: T = ",RayleighRangeGate%T
!          print *,"testjos: u = ",RayleighRangeGate%u
!          print *,"testjos: v = ",RayleighRangeGate%v

          !=============================================================
          ! copy the needed Mie data
          !=============================================================

          altitude_mid_wgs84 = &
               (WorkingData%MieMeas(m)%RangeGate(r)%alt_start + &
                WorkingData%MieMeas(m)%RangeGate(r)%alt_end     )/2._r8_
          altitude_mid = altitude_mid_wgs84 - geoid_above_wgs84 ! Now above geoid

          IF (.not. associated(raw_profile%z)) THEN
             print *,"ERROR in Interp_RawProf_to_WorkingData():"
             print *,"raw_profile%z seems not associated, so no NWP data is available!"
             print *,"or if they were, vertical interpolation is impossible....."
             error_flag = error_programming
             return
          END IF

          IF (associated(raw_profile%P_nom)) THEN
             WD_MieRangeGate%p = interpolate(raw_profile%z,raw_profile%P_nom,altitude_mid)
          ELSE
             print *,"ERROR in Interp_RawProf_to_WorkingData():"
             print *,"raw_profile%P_nom seems not associated, so no p data is available!"
             print *,"marking it as missing for now"
             WD_MieRangeGate%p = missing_indicator_real
          END IF

          IF (associated(raw_profile%T_nom)) THEN
             WD_MieRangeGate%T = interpolate(raw_profile%z,raw_profile%T_nom,altitude_mid)
          ELSE
             print *,"ERROR in Interp_RawProf_to_WorkingData():"
             print *,"raw_profile%T_nom seems not associated, so no T data is available!"
             print *,"marking it as missing for now"
             WD_MieRangeGate%T = missing_indicator_real
          END IF

          IF (associated(raw_profile%u)) THEN
             WD_MieRangeGate%u = interpolate(raw_profile%z,raw_profile%u,    altitude_mid)
          ELSE
             print *,"ERROR in Interp_RawProf_to_WorkingData():"
             print *,"raw_profile%u seems not associated, so no u data is available!"
             print *,"marking it as missing for now"
             WD_MieRangeGate%u = missing_indicator_real
          END IF

          IF (associated(raw_profile%v)) THEN
             WD_MieRangeGate%v = interpolate(raw_profile%z,raw_profile%v,    altitude_mid)
          ELSE
             print *,"ERROR in Interp_RawProf_to_WorkingData():"
             print *,"raw_profile%v seems not associated, so no v data is available!"
             print *,"marking it as missing for now"
             WD_MieRangeGate%v = missing_indicator_real
          END IF

!          WD_MieRangeGate%SatRange = missing_indicator_real
!          WD_MieRangeGate%IncAngle = missing_indicator_real
!          WD_MieRangeGate%AziAngle = missing_indicator_real

!          print *,"testjos: r = ",r
!          print *,"testjos: altitude_mid = ",altitude_mid
!          print *,"testjos: p = ",WD_MieRangeGate%p
!          print *,"testjos: T = ",WD_MieRangeGate%T
!          print *,"testjos: u = ",WD_MieRangeGate%u
!          print *,"testjos: v = ",WD_MieRangeGate%v

       END DO rangegate_loop
    END DO meas_loop

  end subroutine Interp_RawProf_to_WorkingData

    !  #]
  !------------------------------------------

end module AuxiliaryModule
