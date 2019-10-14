program L1B_pred_orb_to_ODB
  !  #[ Description
  !     A standalone tool to extract geolocation info:lat, lon, date and time 
  !     from L1B product files and from a predicted orbit ASCII file.
  !     The geolocations are written to ODB-2 format.  All the available 
  !     L1B observation geolocation locations are written to ODB-2.  Only the 
  !     predicted orbit data sufficiently different in time from L1B 
  !     are written i.e. when L1B data is missing.
  !     If the L1B file(s) or predicted orbit file are not present, 
  !     then 'missing' should be passed in the appropriate arguments.
  !     If L1B files are missing, but predicted orbit is present, then
  !     only predicted orbit geolocations will go into ODB-2.
  !     Similarly, if only L1B present i.e. no pred. orbit
  !     then only L1B geolocations go into ODB-2.
  !
  ! Modifications:
  ! 21-Dec-2011  M. Rennie.  First attempt at tool starting from
  !                          Extract_Geolocation.F90
  ! 11-May-2012  M. Rennie   Adapt to interface changes
  ! 31-May-2012  M. Rennie   Use the odb2_module (wrapper)
  ! 20-Jun-2012  J. de Kloe  fix an integer portability issue
  ! 31-Jul-2012  M. Rennie   Ensure only L1B data in the time window are used
  ! 14-Nov-2012  J. de Kloe  remove unused use imports
  ! 28-Nov-2012  J. de Kloe  make conversions explicit
  ! 01-Aug-2013  M. Rennie   Use proper Aeolus groupid and reportype
  ! 04-Feb-2014  M. Rennie   Count nstring
  ! 17-Feb-2014  M. Rennie   Make it run a bit faster
  ! 27-Feb-2014  J. de Kloe  adapt to changes in DirectBinary module
  ! 15-Apr-2014  J. de Kloe  clean-ups to prevent real comparison warnings
  ! 17-Nov-2016  J. de Kloe  add a note on a possible rounding problem
  !
  !  #]
  !  #[ modules used
  USE ReadL1Bdata, only: ReadL1Bfile, InitReadL1BfileModule
  USE L1B_DataStructure, only: L1B_HDR_DataType, L1B_BRC_DataType, &
       Init_L1B_HDR_DataStructure, Init_L1B_BRC_DataStructure, &
       Delete_L1B_HDR_DataStructure, Delete_L1B_BRC_DataStructure
  USE DataSetDescriptor, only: get_nr_of_dataset_records
  USE EE_CFI_DataTypes, only: DateTime_1_after_or_eq_2, IntAus, &
       IntAul, GetIntAus, GetIntAuc, &
       DateTimeType, DateTime2String, missing_indicator_IntAl, &
       missing_indicator_FAdoxy, IntAl, missing_IntAl, &
       Get_Date_from_DateTime, &
       Get_Time_from_DateTime, GetIntAul
       !FAdoxy, IntAl, IntAuc
  USE L1B_Data_Extraction, only: L1B_IteratorType, L1B_ResultType, &
       init_L1B_Iterator, get_num_results, extract_next_L1B_result

  ! support modules
  USE Logging, only: logmsg,&
       log_info, log_progress, log_error, log_warn, &
       program_abort, init_logging
  !log_debug,log_warn,&
  USE ErrorHandler, only: no_error, &
       error_programming, error_cmdline_options, stop_iteration
       !error_allocate, error_no_data_selected,&
       !error_reading_file, error_writing_file, &
       !error_opening_file,&
  USE Numerics, only: r8_, missing_real
  USE LunManager, only: get_lun, free_lun
  USE Compiler_Features, only: iargc_aeolus,getarg_aeolus, bs
  USE StringTools, only: Split_path_and_filename
  USE AeolusConstants, only: Mie_Channel, pi !, Rayleigh_Channel
  USE DateTimeMod,  only: date_type, time_type, conv_date_to_daycount, &
                          convert_HHMMSS_to_time
  USE LatLon_Handling, only: get_distance, ensure_lon_range_180_180

  ! ODB-2 wrapper module
  USE odb2_module, only: ODB2_type, ODB2_write_setup, &
                         ODB2_write_row, ODB2_write_close, &
                         ODB_C_DOUBLE ! ,ODB_C_CHAR, ODB_C_INT 
  
  !  #]
  !  #[ Variables

  implicit none 

  ! local variables
  character(len=256), dimension(:), allocatable :: L1B_filenames
  character(len=256) :: NWPmetadataFilename
  character(len=256) :: nlevs, cycle_num, today, yest
  integer            :: error_flag, nr_of_arguments, i
  integer(IntAus)    :: nlevs_int, cycle_num_int
  integer(IntAul)    :: today_int, yest_int
  real(r8_), parameter :: eps = 1.e-10_r8_
  !  #]
  !  #[ Main Program code

  ! init
  error_flag = no_error

  !set logging level locally
  call Init_Logging(Stdout_Log_Level_txt="ERROR",&
                    Stderr_Log_Level_txt="NOOP",&
                    error_flag=error_flag)

  call logmsg(log_progress,"Start of L1B_pred_orb_to_ODB")
  call InitReadL1BfileModule(error_flag=error_flag)
  IF (error_flag .ne. no_error) THEN
     call program_abort(error_cmdline_options,'InitReadL1BfileModule')
  END IF

  ! commandline handling
  ! argument 1 = cycle number e.g. 00 12
  ! argument 2 = today e.g. 20081001
  ! argument 3 = yesterday e.g. 20080930
  ! argument 4 = number of ECMWF model levels
  ! argument 5 = NWPmetadataFilename
  ! argument 6, 7, n ... =  n L1B filename(s)
  ! read the L1B filename(s) without extension as the 6th onwards  
  ! commandline parameter:
  nr_of_arguments = iargc_aeolus()
  allocate(L1B_filenames(nr_of_arguments-5))
  L1B_filenames(:) = ' '

  IF (nr_of_arguments .lt. 6) THEN
     call print_usage
     call program_abort(error_cmdline_options,'L1B_pred_orb_to_ODB')
  END IF

  ! get the cycle
  call getarg_aeolus(1,cycle_num)
  call GetIntAus(cycle_num, cycle_num_int,&
                   error_flag)
  IF (error_flag .ne. no_error) &
      call program_abort(error_flag,"Get cycle_num")


  ! get today's date
  call getarg_aeolus(2,today)
  call GetIntAul(today, today_int,&
                   error_flag)
  IF (error_flag .ne. no_error) &
      call program_abort(error_flag,"Get today")
  
  ! get yesterday's date
  call getarg_aeolus(3,yest)
  call GetIntAul(yest, yest_int,&
                   error_flag)
  IF (error_flag .ne. no_error) &
      call program_abort(error_flag,"Get yest")

  ! get the no. of ECMWF model levels
  call getarg_aeolus(4,nlevs)

  call GetIntAus(nlevs, nlevs_int,&
                   error_flag)
  IF (error_flag .ne. no_error) &
      call program_abort(error_flag,"Get no. of model levels")

  ! get the output NWP metadata (predicted orbit) filename
  call getarg_aeolus(5,NWPmetadataFilename)


  DO i = 6,nr_of_arguments
    ! get the input L1B filename(s)
    call getarg_aeolus(i,L1B_filenames(i-5))
    L1B_filenames(i-5)=trim(L1B_filenames(i-5))
  END DO

  IF ((NWPmetadataFilename .EQ. 'missing').AND. &
     (L1B_filenames(1) .EQ. 'missing')) THEN
    error_flag=1
    call program_abort(error_flag,"Neither a predicted orbit nor a L1B file are present!")
  END IF

  ! this routine reads the L1B datafile(s), and produces a small text file
  ! describing the measurement geolocations (date,time,lat,lon)
  ! needed to retrieve NWP data 

  call do_geoloc_extraction(L1B_filenames, &
                            trim(NWPmetadataFilename), int(cycle_num_int), int(today_int), &
                            int(yest_int), int(nlevs_int), error_flag)
  IF (error_flag .ne. no_error) THEN
     call logmsg(log_error,"aborted do_geoloc_extraction")
     call program_abort(error_flag,"do_geoloc_extraction")
  END IF

  !  #]
contains
  !---------------------------------------------------------
  subroutine do_geoloc_extraction(L1Bfilenames,NWPmetadataFilename,cycle_num,today,yest,nlevs,error_flag)
    !  #[ 
    character(len=*), dimension(:), intent(in)  :: L1Bfilenames  !zero or more files
    character(len=*), intent(in)  :: NWPmetadataFilename !file with predicted orbit geolocations
    integer,  intent(in)          :: nlevs !no. of ECMWF model levels
    integer,  intent(in)          :: cycle_num !number of the DA cycle hour
    integer,  intent(in)          :: today !today's date YYYYMMDD
    integer,  intent(in)          :: yest  !yesterday's date YYYYMMDD
    integer,          intent(out) :: error_flag

    ! local variables
    integer :: i, Num_BRC, status, num_results, n_l1b, j, L1B_res_num
    integer, parameter :: expect_num_results_per_file = 500
    logical            :: L1B_present, pred_orb_present
    character(len=6)   :: iBRC_txt
    integer :: lev
    integer :: seqno_count

    ! a struct to hold the necessary input data for the processor
    TYPE(L1B_BRC_DataType), dimension(:), pointer :: L1B
    TYPE(L1B_HDR_DataType) :: L1B_Headers
    TYPE(L1B_IteratorType) :: L1B_Iterator
    type(L1B_ResultType)   :: L1B_Result


    !ODB 2 variables
    TYPE(ODB2_type) :: ODB_settings
    integer         :: odb_error
   
    !height conversion variables
    real(r8_)   :: lat, lon
    real(r8_), dimension(:), allocatable:: lat_array, lon_array, day_count_arr

    real(r8_)   :: geop_hgt, geop
    real(r8_), parameter    :: ifs_g   = 9.80665_r8_   !standard g, m/s2

    ! date time variables for writing odb
    TYPE(date_type) :: date_struc
    TYPE(time_type) :: time_struc

    integer         :: date_for_odb !YYYYMMDD
    integer         :: time_for_odb !HHMMSS
    integer, dimension(:), allocatable:: date_for_odb_arr, time_for_odb_arr

    !unit conversions and parameters
    real(r8_), parameter   :: latlonfac   = 1.0E-6_r8_ !convert from 10-6 deg to deg
    integer,   parameter   :: obstype     = 15         !NLIDAR
    integer,   parameter   :: codetype    = 187        !Aeolus
    integer,   parameter   :: varno       = 187        !HLS
    integer,   parameter   :: vertco_type = 2          !geop. height
    integer,   parameter   :: groupid     = 46         !testing value for now
    integer,   parameter   :: reportype   = 45001      !testing value for now
    integer,   parameter   :: missing_int = 2147483647 !missing integer value
    real(r8_), parameter   :: missing_int_real = -missing_int !missing integer value


    ! ASCII reading variables
    integer                              :: k, l, nvals
    integer, dimension(:), allocatable   :: date_in, time_in, type_in
    real(r8_), dimension(:), allocatable :: lat_in, lon_in
    logical, dimension(:), allocatable   :: use_in_AMD
    real(r8_)                            :: distance
    real(r8_), parameter                 :: dist_criterion = 50000.0_r8_  !km
    integer                              :: day_count_porb
    TYPE(time_type)                      :: time_struc_porb
    real(r8_)                            :: time_real_porb, day_frac_porb, time_diff
    real(r8_), parameter                 :: day_to_s = 60.0_r8_*60.0_r8_*24.0_r8_ 
    !fractions of day criterion
    real(r8_), parameter                 :: time_criterion = 7._r8_/day_to_s
    integer(IntAl) :: val_IntAl

    ! init
    call logmsg(log_progress,"Start of do_geoloc_extraction (within L1B_pred_orb_to_ODB) ")

    call logmsg(log_progress,"Setting up ODB-2")
    !------------
    ! ODB-2 setup, file in which to put the L1B and predicted orbit geolocations
    !------------
    !fill in ODB_settings structure
    ODB_settings%ncolumns = 35 !no. of odb columns to write
    ODB_settings%nreal = 22 !no. of columns with real values
    ODB_settings%ninteger = 12 !no. of columns with integer values
    ODB_settings%nstring = 0 !no. of columns with string values
    ODB_settings%nbitfield = 1 !no. of columns with bitfield values
    ODB_settings%filename = "aeolus_auxmet"
    
    ! reals first
    ODB_settings%column_names(1) = "lat@hdr"
    ODB_settings%column_names(2) = "lon@hdr"
    ODB_settings%column_names(3) = "obsvalue@body"
    ODB_settings%column_names(4) = "vertco_reference_1@body"
    ODB_settings%column_names(5) = "azimuth@sat"
    ODB_settings%column_names(6) = "obs_error@errstat"
    ODB_settings%column_names(7) = "final_obs_error@errstat"
    ODB_settings%column_names(8) = "ptop@aeolus_auxmet"       
    ODB_settings%column_names(9) = "pnom@aeolus_auxmet"  
    ODB_settings%column_names(10) = "ztop@aeolus_auxmet"    
    ODB_settings%column_names(11) = "znom@aeolus_auxmet"           
    ODB_settings%column_names(12) = "u@aeolus_auxmet"            
    ODB_settings%column_names(13) = "v@aeolus_auxmet"          
    ODB_settings%column_names(14) = "t@aeolus_auxmet"             
    ODB_settings%column_names(15) = "rh@aeolus_auxmet"           
    ODB_settings%column_names(16) = "q@aeolus_auxmet"         
    ODB_settings%column_names(17) = "cc@aeolus_auxmet"            
    ODB_settings%column_names(18) = "clwc@aeolus_auxmet"            
    ODB_settings%column_names(19) = "ciwc@aeolus_auxmet"      
    ODB_settings%column_names(20) = "error_t@aeolus_auxmet"     
    ODB_settings%column_names(21) = "error_rh@aeolus_auxmet"        
    ODB_settings%column_names(22) = "error_p@aeolus_auxmet" 

    !integers second
    ODB_settings%column_names(23) = "seqno@hdr"
    ODB_settings%column_names(24) = "groupid@hdr"
    ODB_settings%column_names(25) = "reportype@hdr"
    ODB_settings%column_names(26) = "obstype@hdr"
    ODB_settings%column_names(27) = "codetype@hdr"
    ODB_settings%column_names(28) = "retrtype@hdr"
    ODB_settings%column_names(29) = "date@hdr"
    ODB_settings%column_names(30) = "time@hdr"
    ODB_settings%column_names(31) = "entryno@body"
    ODB_settings%column_names(32) = "varno@body"
    ODB_settings%column_names(33) = "vertco_type@body"
    ODB_settings%column_names(34) = "lev@aeolus_auxmet"

    !strings third
    !none

    !bitfields last
    ODB_settings%column_names(35) = "aeolus_hdrflag@aeolus_hdr"
  
    ODB_settings%bitfield_names(1) = "nadir_location:orbit_predicted:omit_from_EE:" 
    ODB_settings%bitfield_vals(1) = "1:1:1:"
    
    call ODB2_write_setup(ODB_settings, odb_error)  
  
    !end of ODB-2 setup  

    error_flag = no_error

    n_l1b=size(L1Bfilenames)
    
    ! init
    L1B_present=.TRUE.   !i.e. L1B files are present by default
    ! can still work if no L1B files are present
    IF (L1Bfilenames(1) .EQ. 'missing') L1B_present=.FALSE.
    L1B_res_num = 0  !initialise
    !initialise sequence number
    seqno_count=0

    !only run if L1B present
    IF (L1B_present) THEN
      !arrays to hold the L1B lat, lon values and day_count values for
      !comparison with pred. orb. locations
      !allocate to be a number much larger than the max. number of L1B results
      allocate(lat_array(n_l1b*expect_num_results_per_file))
      allocate(lon_array(n_l1b*expect_num_results_per_file))
      allocate(day_count_arr(n_l1b*expect_num_results_per_file))
      allocate(date_for_odb_arr(n_l1b*expect_num_results_per_file))
      allocate(time_for_odb_arr(n_l1b*expect_num_results_per_file))

      call logmsg(log_progress,"Reading L1B data")
      DO j = 1,n_l1b !loop over the available L1B files
        ! initialise the L1B datastructure, but do not yet allocate its 
        ! substructures, that is only possible after reading the L1B_SPH
        call Init_L1B_HDR_DataStructure(L1B_Headers, error_flag)
        
        ! this read routine will automatically only allocate the
        ! selected dataset (geoloc in this case) so no explicit
        ! call to Allocate_L1B_BRC_DataStructure is needed
        call ReadL1Bfile(L1B_Headers, L1Bfilenames(j), error_flag, &
                        ReadHeaders=.true.)
        IF (error_flag .ne. no_error) return
    
        Num_BRC = get_nr_of_dataset_records(L1B_Headers%SPH%Geolocation_DSD)
        allocate(L1B(Num_BRC), stat=status)
        if (status .ne. 0) return
    
        DO i = 1,Num_BRC
          write(iBRC_txt,"(i6)",err=995) i
          call logmsg(log_info,"Reading data from BRC: "//&
                      trim(adjustl(iBRC_txt)))
    
          call Init_L1B_BRC_DataStructure(L1B(i))
    
          ! read only the binary Geolocation data for this BRC
          call ReadL1Bfile(L1B_Headers, L1Bfilenames(j), error_flag, &
                            L1B=L1B(i), Which_DSR=i, &
                            ReadGeoloc=.true., ReadPCD=.false.,&
                            ReadGWD =.false., ReadMeas=.false.,&
                            ReadMieCorePars=.false., ReadCal=.false.,&
                            ReadUS=.false., ReadWV=.false.)
          IF (error_flag .ne. no_error) return
        END DO
        
        ! extra safety check
        IF (.not. associated(L1B_Headers%SPH%Geolocation_DSD)) THEN
          error_flag = error_programming
          call logmsg(log_error,"do_geoloc_extraction: "//&
                "L1B%Geolocation_DSD seems not associated")
          return
        END IF
        
        ! get geolocation info every BRC for now, could do by measurements
        call init_L1B_Iterator(L1B_Headers, L1B, Mie_channel, &
                              extract_only_valid_wind_results=.false., &
                              report_on_measurement_level=.false., &
                              report_DEM_intersection_only=.true., &
                              L1B_Iterator=L1B_Iterator)
    
        call get_num_results(L1B_Iterator, num_results, error_flag)
        !print *,"Number L1B results available in this file = ",num_results
      
        ! loop over the BRC's in this L1B file
        call logmsg(log_info,"starting Geolocation extraction")
    
        extract_loop: DO
          call extract_next_L1B_result(L1B_Iterator, L1B_Result, error_flag)
          if (error_flag .eq. stop_iteration) then
              error_flag = no_error
              exit extract_loop
          end if
          if (error_flag .ne. no_error) return
    
          ! use the extracted data
          write(iBRC_txt,"(i6)",err=995) i
          call logmsg(log_info,"Geolocation extracted for BRC: "//&
                      trim(adjustl(iBRC_txt)))
    
        
          if ((L1B_Result%Geoloc_of_DEM_Intersection%&
                  lat_of_DEM_intersection .ne. missing_indicator_IntAl) .AND. &
              (L1B_Result%Geoloc_of_DEM_Intersection%&
                  lon_of_DEM_intersection .ne. missing_indicator_IntAl)) then
 
            ! Do time checking to ensure the L1B geolocations are those
            ! in the assimilation window
            ! Fill the date-time-DEM_intersection values using start-of-obs
            date_struc   = Get_Date_from_DateTime( L1B_Result%DateTime )
            time_struc   = Get_Time_from_DateTime( L1B_Result%DateTime )
            date_for_odb = date_struc%year*10000 + &
                           date_struc%month *100 + &
                           date_struc%day          !YYYYMMDD
            time_for_odb = time_struc%hour*10000 + &
                           time_struc%minute*100 + &
                           NINT(time_struc%second) !HHMMSS

            !Beware: if ran in DA/SCDA then will have different requirements
            if ( cycle_num == 00) then
              if (( date_for_odb == today .AND. time_for_odb < 090000) &
             .OR. ( date_for_odb == yest .AND. time_for_odb > 210000)) then
                ! OK
              else
                ! Not OK
                !print *, 'outside the time window for cycle 00: date, time', &
                !        date_for_odb, time_for_odb
                cycle extract_loop  !move onto next BRC
              endif
            endif
            !Beware: if ran in DA/SCDA then will have different requirements
            if ( cycle_num == 12) then
              if ( date_for_odb == today .AND. time_for_odb > 090000 &
                  .AND. time_for_odb < 210000 ) then
                ! OK
              else
                ! Not OK
                !print *, 'outside the time window for cycle 12: date, time', &
                !        date_for_odb, time_for_odb
                cycle extract_loop  !move onto next BRC
              endif
            endif

            ! a unique sequence number for each profile
            seqno_count  = seqno_count+1

            L1B_res_num = L1B_res_num + 1  !increment L1B result counter

            !fill lat_array and lon_array
            val_IntAl = L1B_Result%Geoloc_of_DEM_Intersection%&
                                   lat_of_DEM_intersection
            if (missing_IntAl(val_IntAl)) then
               lat_array(L1B_res_num) = missing_indicator_FAdoxy
            else
               lat_array(L1B_res_num) = val_IntAl
            end if

            val_IntAl = L1B_Result%Geoloc_of_DEM_Intersection%&
                                   lon_of_DEM_intersection
            if (missing_IntAl(val_IntAl)) then
               lon_array(L1B_res_num) = missing_indicator_FAdoxy
            else
               lon_array(L1B_res_num) = val_IntAl
            end if

            !fill day_count_array, necessary for checking times
            day_count_arr(L1B_res_num)=real(L1B_Result%DateTime%daycount, r8_) + &
                              L1B_Result%DateTime%seconds/(60.0_r8_*60.0_r8_*24.0_r8_)


            ! Geolocation information
            lat=L1B_Result%&
                    Geoloc_of_DEM_Intersection%&
                    lat_of_DEM_intersection*latlonfac ! latitude in units degN
            lon=ensure_lon_range_180_180(L1B_Result%&
                    Geoloc_of_DEM_Intersection%&
                    lon_of_DEM_intersection*latlonfac) !longitude in units degE

            !loop over model levels (+1 for surface level) to create space for AUX_MET data            
            DO lev = 1,nlevs+1
              !---------------------------------------
              ! Fill ODB-2 file with valid L1B information
              !---------------------------------------

              ! Fill in date/time info
              date_for_odb_arr(L1B_res_num)=date_for_odb
              time_for_odb_arr(L1B_res_num)=time_for_odb
              ODB_settings%one_row(29) = real(date_for_odb,ODB_C_DOUBLE) !date@hdr
              ODB_settings%one_row(30) = real(time_for_odb,ODB_C_DOUBLE) !time@hdr

              ! General info
              ODB_settings%one_row(23) = real(seqno_count,ODB_C_DOUBLE) !seqno@hdr
              ODB_settings%one_row(24) = real(groupid,ODB_C_DOUBLE)     !groupid@hdr
              ODB_settings%one_row(25) = real(reportype,ODB_C_DOUBLE)   !reportype@hdr
              ODB_settings%one_row(26) = real(obstype,ODB_C_DOUBLE)     !obstype@hdr
              ODB_settings%one_row(27) = real(codetype,ODB_C_DOUBLE)    !codetype@hdr
              ODB_settings%one_row(28) = real(1,ODB_C_DOUBLE)           !retrtype@hdr
            
              ! Fill geolocation information
              ODB_settings%one_row(1) = real(lat,ODB_C_DOUBLE) !lat@hdr
              ODB_settings%one_row(2) = real(lon,ODB_C_DOUBLE) !lon@hdr
        
              ! Obs variables
              ODB_settings%one_row(31) = real(1,ODB_C_DOUBLE)     !entryno@body
              ODB_settings%one_row(32) = real(varno,ODB_C_DOUBLE) !varno@body
              ODB_settings%one_row(3)  = real(0.0,ODB_C_DOUBLE)   !arbitrary value, obsvalue@body, units m/s
        
              geop_hgt = 500.  !convert geometric height to geopotential height, m
              geop     = ifs_g*geop_hgt             !convert to geopotential, m^2/s^2
              ODB_settings%one_row(4)  = real(geop,ODB_C_DOUBLE)  !arbitrary value, vertco_reference_1@body, geopotential, units m^2/s^2
        
              ODB_settings%one_row(5)  = real(0.*(pi/180.0_r8_),ODB_C_DOUBLE) !arbitrary value, azimuth@sat, units radians
              ODB_settings%one_row(33) = real(vertco_type,ODB_C_DOUBLE)      !vertco_type@body, geopotential height vertical co-ordinate type
              ODB_settings%one_row(6)  = real(50.,ODB_C_DOUBLE)               !obs_error@errstat, units m/s
              ODB_settings%one_row(7)  = real(50.,ODB_C_DOUBLE)               !final_obs_error@errstat, units m/s
              ODB_settings%one_row(35) = real(0,ODB_C_DOUBLE)                !aeolus_hdrflag@aeolus_hdr, needed to create aeolus_hdr table

              if (lev .EQ. nlevs+1) then
                ODB_settings%one_row(34) = real(0,ODB_C_DOUBLE) !lev@aeolus_auxmet
              else
                ODB_settings%one_row(34) = real(lev,ODB_C_DOUBLE)
              endif
              ! JK: note that gfortran sees a possible problem here,
              ! since the missing value of 2147483647_r8_ gets converted
              ! to a 4 byte real which has only 6 significant digits
              ! (or is this just a mistake in our dummy definition of
              !  ODB_C_DOUBLE in ../ODB2_file_handling/dummy_odb2_module.F90 ?)
              ODB_settings%one_row(8:22) = real(missing_int_real,ODB_C_DOUBLE)  !missing value for rest of @aeolus_auxmet
        
              call ODB2_write_row(ODB_settings, odb_error)

            END DO  
 
          else
            call logmsg(log_error,"Invalid lat or lon values")
          end if
    
        END DO extract_loop
    
        ! free allocated memory when done with the complete input file
        DO i = 1,Num_BRC
          call Delete_L1B_BRC_DataStructure(L1B(i))
        END DO
        deallocate(L1B)
        
        call Delete_L1B_HDR_DataStructure(L1B_Headers)
  
      END DO !end loop over L1B files
    ELSE
      call logmsg(log_warn,"No L1B available; only producing predicted orbit ODB-2")
    END IF
    
    print *, 'Total number of valid L1B results',L1B_res_num

    !----------------------------------
    ! Read in predicted orbit ASCII data
    !----------------------------------

    call logmsg(log_progress,"Reading in predicted orbit geolocations")
    pred_orb_present=.TRUE.  !file should be present by default

    ! do not use any predicted orbit, sine none are available
    IF (NWPmetadataFilename .EQ. 'missing') pred_orb_present=.FALSE.

    !only proceed if the predicted orbit file is present
    IF (pred_orb_present) THEN
      open(unit=10, file=NWPmetadataFilename)
      read (10,"(i8)") nvals
      !for both nadir and off-nadir
      nvals=2*nvals
      print *, 'Number of predicted orbit available', nvals
    
      allocate(date_in(nvals))
      allocate(time_in(nvals))
      allocate(lat_in(nvals))
      allocate(lon_in(nvals))
      allocate(type_in(nvals))
      allocate(use_in_AMD(nvals))
  
      ! the default is for all predicted orbit data to go into AUX_MET
      use_in_AMD(:)=.TRUE.

      ! loop through every predicted orbit point
      do k=1,nvals
        ! date, time lat, lon, type, seqno
        read (10,*) date_in(k), time_in(k), lat_in(k), lon_in(k), type_in(k) 
      enddo
      close(10)
      !Finish reading predicted orbit ASCII file
      
      !---------------------------------------
      ! Fill ODB-2 file with valid predicted orbit geolocation
      !---------------------------------------
      !loop over all pred. orbit data
      do k=1,nvals
        !loop over all L1B points (can be over many L1B files)
        do l=1,L1B_res_num
          
          if ( .not. (missing_real(lat_array(l)) .or. &
                      missing_real(lon_array(l))      ) ) then
            ! input in degrees, distance in km
            distance=get_distance(lat_in(k),lon_in(k),&
                                 lat_array(l)*latlonfac,lon_array(l)*latlonfac)
          else
            distance=missing_indicator_IntAl
            call logmsg(log_warn,"L1B lat and lon info missing; distance set to missing")
          endif
  
          if (abs(day_count_arr(l)-missing_indicator_IntAl).gt.eps) then
            !day count for predicted orbit data
            day_count_porb=conv_date_to_daycount(date_in(k))  !integer
            time_struc_porb=convert_HHMMSS_to_time(real(time_in(k), r8_))
            time_real_porb=real(60*60*time_struc_porb%hour + &
                      60*time_struc_porb%minute,    r8_) + &
                          time_struc_porb%second !result in seconds
  
            !fractions of day_count since 2000/01/01, to conform with L1B date time
            day_frac_porb=real(day_count_porb, r8_) + time_real_porb/day_to_s &
                          -36524.0_r8_       
  
            time_diff=ABS(day_frac_porb - day_count_arr(l))
          else
            distance=missing_indicator_IntAl
          endif
  
          if ( (abs(distance-missing_indicator_IntAl).gt.eps) .AND. &
               (abs(time_diff-missing_indicator_IntAl).gt.eps)      ) then
            if ((distance .LT. dist_criterion).AND.(time_diff .LT. time_criterion)) then
              !do not use the kth predicted orbit location
              
              use_in_AMD(k)=.FALSE.
  
              !print *, 'Reject predicted orbit data'
              !print *,'lat1,lon1,lat2,lon2',lat_in(k),lon_in(k),lat_array(l)*latlonfac,lon_array(l)*latlonfac
              !print *, 'distance (km)=', distance
    
              !print *,'date_in p. orb, time_in p.orb',date_in(k), time_in(k)
              !print *,'date L1B, time L1B',date_for_odb_arr(l), time_for_odb_arr(l)
              !print *,'day_count p. orb, day_count L1B',day_frac_porb, day_count_arr(l)
              !print *,'time diff (s) =', time_diff*day_to_s
              !print *, ''
              exit   
            endif
          endif
  
        enddo
        
        !write to ODB-2 with predicted orbit data when appropriate
        if (use_in_AMD(k)) then 
          
          ! a unique sequence number for each profile 
          seqno_count=seqno_count+1
          !loop over model levels (+1 for surface level) to create space for AUX_MET data
          DO lev = 1,nlevs+1
            ! General info
            ODB_settings%one_row(23) = real(seqno_count,ODB_C_DOUBLE) !seqno@hdr
            ODB_settings%one_row(24) = real(groupid,ODB_C_DOUBLE)     !groupid@hdr
            ODB_settings%one_row(25) = real(reportype,ODB_C_DOUBLE)   !reportype@hdr
            ODB_settings%one_row(26) = real(obstype,ODB_C_DOUBLE)     !obstype@hdr
            ODB_settings%one_row(27) = real(codetype,ODB_C_DOUBLE)    !codetype@hdr
            ODB_settings%one_row(28) = real(1,ODB_C_DOUBLE)           !retrtype@hdr
          
          
            ! Geolocation information      
            ODB_settings%one_row(1)   = real(lat_in(k),ODB_C_DOUBLE)     !lat@hdr, latitude in units degN 
            ODB_settings%one_row(2)   = real(ensure_lon_range_180_180(lon_in(k)),ODB_C_DOUBLE)  !lon@hdr, units degE  
            ODB_settings%one_row(29)  = real(date_in(k),ODB_C_DOUBLE)    !date@hdr, YYYYMMDD
            ODB_settings%one_row(30)  = real(time_in(k),ODB_C_DOUBLE)    !time@hdr, HHMMSS
          
            ! Obs variables
            ODB_settings%one_row(31) = real(1,ODB_C_DOUBLE)          !entryno@body
            ODB_settings%one_row(32) = real(varno,ODB_C_DOUBLE)      !varno@body
            ODB_settings%one_row(3)  = real(0.,ODB_C_DOUBLE)         !obsvalue@body, units m/s
            
            !convert geometric height to geopotential for the IFS
            geop     = ifs_g*500.             !convert to geopotential, m^2/s^2
            ODB_settings%one_row(4)  = real(geop,ODB_C_DOUBLE)  !vertco_reference_1@body, geopotential, units m^2/s^2  
            ODB_settings%one_row(5)  = real(0.*(pi/180.0_r8_),ODB_C_DOUBLE) !azimuth@sat, units radians
            ODB_settings%one_row(33)  = real(vertco_type,ODB_C_DOUBLE)   !vertco_type@body, geopotential height vertical co-ordinate type
            ODB_settings%one_row(6)  = real(50.,ODB_C_DOUBLE) !obs_error@errstat, units m/s 
            ODB_settings%one_row(7)  = real(50.,ODB_C_DOUBLE) !final_obs_error@errstat, units m/s
            
            !aeolus_hdrflag@aeolus_hdr, needed to create aeolus_hdr table
            if (type_in(k) .EQ. 0) ODB_settings%one_row(35) = real(3,ODB_C_DOUBLE) !nadir, bit 0 and bit 1
            if (type_in(k) .EQ. 1) ODB_settings%one_row(35) = real(2,ODB_C_DOUBLE) !off-nadir, bit 1 only

            if (lev .EQ. nlevs+1) then
              ODB_settings%one_row(34)  = real(0,ODB_C_DOUBLE) !lev@aeolus_auxmet
            else
              ODB_settings%one_row(34)  = real(lev,ODB_C_DOUBLE)
            endif
            ! JK: note that gfortran sees a possible problem here,
            ! since the missing value of 2147483647_r8_ gets converted
            ! to a 4 byte real which has only 6 significant digits
            ! (or is this just a mistake in our dummy definition of
            !  ODB_C_DOUBLE in ../ODB2_file_handling/dummy_odb2_module.F90 ?)
            ODB_settings%one_row(8:22) = real(missing_int_real,ODB_C_DOUBLE)  !missing value for rest of @aeolus_auxmet

            call ODB2_write_row(ODB_settings, odb_error)

          END DO
        endif
      enddo
    ELSE
      call logmsg(log_warn,"No predicted orbit data available; only producing L1B ODB-2")
    END IF

    !close the ODB-2 file
    call ODB2_write_close(ODB_settings, odb_error)

    !print *, 'Total number of profiles for AMD', seqno_count

    deallocate(L1B_filenames)
    if (ALLOCATED(date_in))deallocate(date_in)
    if (ALLOCATED(time_in))deallocate(time_in)
    if (ALLOCATED(lat_in))deallocate(lat_in)
    if (ALLOCATED(lon_in))deallocate(lon_in)
    if (ALLOCATED(type_in))deallocate(type_in)
    if (ALLOCATED(use_in_AMD)) deallocate(use_in_AMD)
    if (ALLOCATED(lon_array))deallocate(lon_array)
    if (ALLOCATED(lat_array))deallocate(lat_array)
    if (ALLOCATED(day_count_arr))deallocate(day_count_arr)
    if (ALLOCATED(date_for_odb_arr))deallocate(date_for_odb_arr)
    if (ALLOCATED(time_for_odb_arr))deallocate(time_for_odb_arr)


    call logmsg(log_progress,"end of Geolocation extraction ...")

    return

995 error_flag = error_programming
    call logmsg(log_error,"Error in do_geoloc_extraction: "//&
                "Could not convert BRC counter to a 6 digit string")
    return


  end subroutine Do_geoloc_extraction
    !  #]
  subroutine print_usage
    !  #[
    ! local variables
    character(len=256) :: executable_name, arg0, exe_path
    
    call getarg_aeolus(0,arg0)
    call Split_path_and_filename(arg0,exe_path,executable_name)
    
    print *,"============================================"
    print *,""
    print *,"Usage: "
    print *,trim(executable_name)//" "//bs
    print *,"       <cycle number e.g. 00> "//bs
    print *,"       <today e.g. 20081001> "//bs
    print *,"       <yesterday e.g. 20080930> "//bs
    print *,"       <no. of model levels e.g. 91> "//bs
    print *,"       <NWP metadatafilename> "//bs
    print *,"       <L1B filename 1[without extension]> "//bs
    print *,"       <L1B filename 2[without extension]> "//bs
    print *,"       ...........                         "//bs
    print *,"       <L1B filename n[without extension]> "
    print *,"============================================"
    
  end subroutine print_usage
  !  #]
  !---------------------------------------------------------
end program L1B_pred_orb_to_ODB
