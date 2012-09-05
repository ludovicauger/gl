program L1B_pred_orb_to_ODB
  !  #[ Description
  !     A standalone tool to extract geolocation info:lat, lon, date and time 
  !     from L1B product files and a predicted orbit ASCII file
  !     and write geolocations to ODB-2 format.  All L1B observation 
  !     geolocation locations are written to ODB-2.  Only the predicted 
  !     orbit ones are written when sufficiently different in time from L1B.
  !     If L1B or predicted orbit files are not present, then one
  !     should pass them as 'missing' in the arguments.
  !     If L1B is missing, but predicted orbit present, then
  !     only get predicted orbit in ODB-2.
  !     Simililarly if only L1B present i.e no pred. orbit
  !     then only get L1B in ODB-2.
  !
  ! Modifications:
  ! 21/12/2011  M. Rennie.  First attempt at tool starting from
  !                        Extract_Geolocation.F90
  ! 11/5/2012   M. Rennie  Adapt to interface changes
  ! 31/5/2012   M. Rennie   Use the odb2_module (wrapper)
  ! 
  !  #]
  !  #[ modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE ReadL1Bdata, only: ReadL1Bfile, InitReadL1BfileModule, &
       CloseReadL1BfileModule
  USE L1B_DataStructure, only: L1B_HDR_DataType, L1B_BRC_DataType, &
       Init_L1B_HDR_DataStructure, Init_L1B_BRC_DataStructure, &
       Delete_L1B_HDR_DataStructure, Delete_L1B_BRC_DataStructure
  USE DataSetDescriptor, only: get_nr_of_dataset_records
  USE EE_CFI_DataTypes, only: DateTime_1_after_or_eq_2, IntAuc, IntAus, &
       IntAl, FAdoxy, GetIntAus, GetIntAuc, CheckWithinTimeRange, &
       DateTimeType, DateTime2String, missing_indicator_IntAl, &
       missing_indicator_FAdoxy, Get_Date_from_DateTime, &
       Get_Time_from_DateTime
  USE L1B_Data_Extraction, only: L1B_IteratorType, L1B_ResultType, &
       init_L1B_Iterator, get_num_results, extract_next_L1B_result

  ! support modules
  USE Logging, only: logmsg,log_debug,log_info,log_progress,log_warn,&
                     log_error, program_abort
  USE ErrorHandler, only: no_error, error_no_data_selected,&
       error_allocate, error_reading_file, error_writing_file, &
       error_opening_file, error_programming, error_cmdline_options, &
       stop_iteration
  USE Numerics, only: r8_
  USE LunManager, only: get_lun, free_lun
  USE Compiler_Features, only: iargc_aeolus,getarg_aeolus, bs
  USE StringTools, only: Split_path_and_filename
  USE AeolusConstants, only: Mie_Channel, Rayleigh_Channel, pi
  USE DateTimeMod,  only: date_type, time_type, conv_date_to_daycount, &
                          convert_HHMMSS_to_time
  USE LatLon_Handling, only: get_distance, ensure_lon_range_180_180

  ! ODB-2 wrapper module
  USE odb2_module, only: ODB2_type, ODB2_write_setup, &
                         ODB2_write_row, ODB2_write_close

  !  #]
  !  #[ Variables

  implicit none 

  ! local variables
  character(len=256), dimension(:), allocatable :: L1B_filenames
  character(len=256) :: NWPmetadataFilename
  character(len=256) :: nlevs
  integer            :: error_flag, nr_of_arguments, i
  integer(IntAus)    :: nlevs_int 
 
  !  #]
  !  #[ Main Program code

  ! init
  error_flag = no_error


  call InitReadL1BfileModule(standalone_version=.true.,&
                             error_flag=error_flag)
  IF (error_flag .ne. no_error) THEN
     call program_abort(error_cmdline_options,'InitReadL1BfileModule')
  END IF

  ! commandline handling

  ! 1st argument = number of ECMWF model levels
  ! 2nd argument = NWPmetadataFilename
  ! 3rd + arguments = L1B filename(s)
  ! read the L1B filename(s) without extension as the 3rd onwards  
  ! commandline parameter:
  nr_of_arguments = iargc_aeolus()
  allocate(L1B_filenames(nr_of_arguments-2))
  L1B_filenames(:) = ' '

  IF (nr_of_arguments .lt. 3) THEN
     call print_usage
     call program_abort(error_cmdline_options,'Extract_Geolocation')
  END IF

  ! get the no. of ECMWF model levels
  call getarg_aeolus(1,nlevs)

  call GetIntAus(nlevs, nlevs_int,&
                   error_flag)
  IF (error_flag .ne. no_error) &
      call program_abort(error_flag,"Get no. of model levels")

  ! get the output NWP metadata (predicted orbit) filename
  call getarg_aeolus(2,NWPmetadataFilename)


  DO i = 3,nr_of_arguments
    ! get the input L1B filename
    call getarg_aeolus(i,L1B_filenames(i-2))
    L1B_filenames(i-2)=trim(L1B_filenames(i-2))
  END DO

  IF ((NWPmetadataFilename .EQ. 'missing').AND. &
     (L1B_filenames(1) .EQ. 'missing')) THEN
    error_flag=1
    call program_abort(error_flag,"Neither a predicted orbit nor a L1B file are present!")
  END IF

  ! this routine reads the L1B datafile, and produces a small text file
  ! describing the measurement geometry (date,time,lat,lon)
  ! needed to retrieve NWP data 

  call do_geoloc_extraction(L1B_filenames, &
                            trim(NWPmetadataFilename), nlevs_int, error_flag)
  IF (error_flag .ne. no_error) THEN
     call logmsg(log_error,"aborted do_geoloc_extraction")
     call program_abort(error_flag,"do_geoloc_extraction")
  END IF

  ! close the read module 
  call CloseReadL1BfileModule(standalone_version=.true.,&
                              error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"CloseReadL1BfileModule")


  !  #]
contains
  !---------------------------------------------------------
  subroutine do_geoloc_extraction(L1Bfilenames,NWPmetadataFilename,nlevs,error_flag)
    !  #[ 
    character(len=*), dimension(:), intent(in)  :: L1Bfilenames
    character(len=*), intent(in)  :: NWPmetadataFilename
    integer(IntAus),  intent(in)  :: nlevs !no. of ECMWF model levels
    integer,          intent(out) :: error_flag

    ! local variables
    integer :: i, Num_BRC, status, num_results, n_l1b, j, total_num_results
    integer, parameter :: large_val = 1000000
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
    integer,   parameter   :: missing_int = 2147483647 !missing integer value
    real(r8_), parameter   :: missing_real = -missing_int !missing integer value


    ! ASCII reading variables
    integer                                  :: k, l, nvals
    integer, dimension(:), allocatable       :: date_in, time_in, type_in
    real(r8_), dimension(:), allocatable     :: lat_in, lon_in
    logical, dimension(:), allocatable       :: use_in_AMD
    real(r8_)                                :: distance
    real(r8_), parameter                     :: dist_criterion = 50000.0_r8_  !km
    integer                                  :: day_count_porb
    TYPE(time_type)                          :: time_struc_porb
    real(r8_)                                :: time_real_porb, day_frac_porb, time_diff
    real(r8_), parameter                     :: day_to_s = 60.0_r8_*60.0_r8_*24.0_r8_ 
    !fractions of day criterion
    real(r8_), parameter                     :: time_criterion = 7._r8_/day_to_s

    !------------
    ! ODB-2 setup
    !------------
    !fill in ODB_settings structure
    ODB_settings%ncolumns = 35 !no. of odb columns to write
    ODB_settings%nreal = 22 !no. of columns with real values
    ODB_settings%ninteger = 12 !no. of columns with integer values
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

    !bitfields last
    ODB_settings%column_names(35) = "aeolus_hdrflag@aeolus_hdr"
  
    ODB_settings%bitfield_names(1) = "nadir_location:orbit_predicted:omit_from_EE:" 
    ODB_settings%bitfield_vals(1) = "1:1:1:"
    
    call ODB2_write_setup(ODB_settings, odb_error)  
  
    !end of ODB-2 setup  

    ! init
    call logmsg(log_progress,"start of Geolocation extraction ...")
    error_flag = no_error

    n_l1b=size(L1Bfilenames)
    
    ! init
    L1B_present=.TRUE.   !i.e. L1B files are present by default
    IF (L1Bfilenames(1) .EQ. 'missing') L1B_present=.FALSE.
    total_num_results=0  !initialise 

    !arrays to hold the L1B lat, lon values and day_count values for
    !comparison with pred. orb. locations
    !allocate to be a number much larger than the max. number of L1B results
    allocate(lat_array(large_val))
    allocate(lon_array(large_val))
    allocate(day_count_arr(large_val))
    allocate(date_for_odb_arr(large_val))
    allocate(time_for_odb_arr(large_val))

    !initialise sequence number
    seqno_count=0

    !only run if L1B present
    IF (L1B_present) THEN
      DO j = 1,n_l1b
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
                            ReadGeoloc=.true., ReadPCD=.true.,&
                            ReadGWD =.true., ReadMeas=.true.,&
                            ReadMieCorePars=.true., ReadCal=.true.,&
                            ReadUS=.true., ReadWV=.true.)
          IF (error_flag .ne. no_error) return
        END DO
        
        ! extra safety check
        IF (.not. associated(L1B_Headers%SPH%Geolocation_DSD)) THEN
          error_flag = error_programming
          call logmsg(log_error,"do_geoloc_extraction: "//&
                "L1B%Geolocation_DSD seems not associated")
          return
        END IF
        
        call init_L1B_Iterator(L1B_Headers, L1B, Mie_channel, &
                              extract_only_valid_wind_results=.false., &
                              report_on_measurement_level=.false., &
                              report_DEM_intersection_only=.true., &
                              L1B_Iterator=L1B_Iterator)
    
        call get_num_results(L1B_Iterator, num_results, error_flag)
        print *,"num_results = ",num_results
        total_num_results=total_num_results + num_results
      
        ! loop over the BRC's in this L1B file
        call logmsg(log_info,"starting Geolocation extraction")
    
        i=0
        extract_loop: DO
          call extract_next_L1B_result(L1B_Iterator, L1B_Result, error_flag)
          if (error_flag .eq. stop_iteration) then
              error_flag = no_error
              exit extract_loop
          end if
          if (error_flag .ne. no_error) return
          i = i + 1
    
          ! use the extracted data
          write(iBRC_txt,"(i6)",err=995) i
          call logmsg(log_info,"Geolocation extracted for BRC: "//&
                      trim(adjustl(iBRC_txt)))
    
          !fill lat_array and lon_array
          lat_array(i)=L1B_Result%Geoloc_of_DEM_Intersection%&
                  lat_of_DEM_intersection
          lon_array(i)=L1B_Result%Geoloc_of_DEM_Intersection%&
                  lon_of_DEM_intersection
          !fill day_count_array
          day_count_arr(i)=real(L1B_Result%DateTime%daycount, r8_) + &
                            L1B_Result%DateTime%seconds/(60.0_r8_*60.0_r8_*24.0_r8_)
    
        
          if ((L1B_Result%Geoloc_of_DEM_Intersection%&
                  lat_of_DEM_intersection .ne. missing_indicator_IntAl) .AND. &
              (L1B_Result%Geoloc_of_DEM_Intersection%&
                  lon_of_DEM_intersection .ne. missing_indicator_IntAl)) then
 
            ! a unique sequence number for each profile
            seqno_count  = seqno_count+1   
 
            !loop over model levels (+1 for surface level) to create space for AUX_MET data            
            DO lev = 1,nlevs+1
              !---------------------------------------
              ! Fill ODB-2 file with valid L1B information
              !---------------------------------------
              ! General info
              ODB_settings%one_row(23) = seqno_count   !seqno@hdr
              ODB_settings%one_row(24) = missing_int   !groupid@hdr
              ODB_settings%one_row(25) = missing_int   !reportype@hdr
              ODB_settings%one_row(26) = obstype       !obstype@hdr
              ODB_settings%one_row(27) = codetype      !codetype@hdr
              ODB_settings%one_row(28) = 1             !retrtype@hdr
            
              ! Geolocation information
              lat=L1B_Result%&
                      Geoloc_of_DEM_Intersection%&
                      lat_of_DEM_intersection*latlonfac ! latitude in units degN
              ODB_settings%one_row(1) = lat  !lat@hdr
              lon=ensure_lon_range_180_180(L1B_Result%&
                      Geoloc_of_DEM_Intersection%&
                      lon_of_DEM_intersection*latlonfac) !longitude in units degE
              ODB_settings%one_row(2) = lon   !lon@hdr
        
              ! Fill the date-time-DEM_intersection values using start-of-obs
              date_struc   = Get_Date_from_DateTime( L1B_Result%DateTime )
              time_struc   = Get_Time_from_DateTime( L1B_Result%DateTime )
              date_for_odb = date_struc%year*10000 + &
                            date_struc%month *100 + &
                            date_struc%day          !YYYYMMDD
              time_for_odb = time_struc%hour*10000 + &
                            time_struc%minute*100 + &
                            NINT(time_struc%second) !HHMMSS
    
              date_for_odb_arr(i)=date_for_odb    
              time_for_odb_arr(i)=time_for_odb
              ODB_settings%one_row(29) = date_for_odb      !date@hdr
              ODB_settings%one_row(30) = time_for_odb      !time@hdr
        
              ! Obs variables
              ODB_settings%one_row(31) = 1                !entryno@body
              ODB_settings%one_row(32) = varno            !varno@body
              ODB_settings%one_row(3) = 0.0               !obsvalue@body, units m/s
        
              geop_hgt = 500.  !convert geometric height to geopotential height, m
              geop     = ifs_g*geop_hgt             !convert to geopotential, m^2/s^2
              ODB_settings%one_row(4) = geop  !vertco_reference_1@body, geopotential, units m^2/s^2
        
              ODB_settings%one_row(5) = 0.*(pi/180.0_r8_) !azimuth@sat, units radians
              ODB_settings%one_row(33) = vertco_type      !vertco_type@body, geopotential height vertical co-ordinate type
              ODB_settings%one_row(6) = 50.               !obs_error@errstat, units m/s
              ODB_settings%one_row(7) = 50.               !final_obs_error@errstat, units m/s
              ODB_settings%one_row(35) = 0                !aeolus_hdrflag@aeolus_hdr, needed to create aeolus_hdr table

              if (lev .EQ. nlevs+1) then
                ODB_settings%one_row(34) = 0 !lev@aeolus_auxmet
              else
                ODB_settings%one_row(34) = lev
              endif
              ODB_settings%one_row(8:22) = missing_real  !missing value for rest of @aeolus_auxmet
        
              call ODB2_write_row(ODB_settings, odb_error)

            END DO  
 
          else
            print *, "invalid lat and lon"
          end if
    
        END DO extract_loop
    
        ! free allocated memory when done with the complete input file
        DO i = 1,Num_BRC
          call Delete_L1B_BRC_DataStructure(L1B(i))
        END DO
        deallocate(L1B)
        
        call Delete_L1B_HDR_DataStructure(L1B_Headers)
  
      END DO
    ELSE
      print *, 'No L1B available; only producing predicted orbit ODB-2'
    END IF
    
    print *, 'Total number of L1B results',total_num_results

    !----------------------------------
    ! Read in predicted orbit ASCII data
    !----------------------------------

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
        !loop over all L1B points
        do l=1,total_num_results
          
          if ((lat_array(l) .ne. missing_indicator_IntAl) .AND. &
            (lon_array(l)  .ne. missing_indicator_IntAl)) then
            ! input in degrees, distance in km
            distance=get_distance(lat_in(k),lon_in(k),lat_array(l)*latlonfac,lon_array(l)*latlonfac)
          else
            distance=missing_indicator_IntAl
          endif
  
  
          if (day_count_arr(l) .ne. missing_indicator_IntAl) then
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
  
          if ((distance .ne. missing_indicator_IntAl).AND.(time_diff .ne. missing_indicator_IntAl)) then
            if ((distance .LT. dist_criterion).AND.(time_diff .LT. time_criterion)) then
              !do not use the kth predicted orbit location
              
              use_in_AMD(k)=.FALSE.
              print *, 'Reject predicted orbit data'
              print *,'lat1,lon1,lat2,lon2',lat_in(k),lon_in(k),lat_array(l)*latlonfac,lon_array(l)*latlonfac
              print *, 'distance (km)=', distance
    
              print *,'date_in p. orb, time_in p.orb',date_in(k), time_in(k)
              print *,'date L1B, time L1B',date_for_odb_arr(l), time_for_odb_arr(l)
              print *,'day_count p. orb, day_count L1B',day_frac_porb, day_count_arr(l)
              print *,'time diff (s) =', time_diff*day_to_s
              print *, ''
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
            ODB_settings%one_row(23) = seqno_count     !seqno@hdr
            ODB_settings%one_row(24) = missing_int     !groupid@hdr
            ODB_settings%one_row(25) = missing_int     !reportype@hdr
            ODB_settings%one_row(26) = obstype         !obstype@hdr
            ODB_settings%one_row(27) = codetype        !codetype@hdr
            ODB_settings%one_row(28) = 1               !retrtype@hdr
          
          
            ! Geolocation information      
            ODB_settings%one_row(1)   = lat_in(k)     !lat@hdr, latitude in units degN 
            ODB_settings%one_row(2)   = ensure_lon_range_180_180(lon_in(k))  !lon@hdr, units degE  
            ODB_settings%one_row(29)  = date_in(k)    !date@hdr, YYYYMMDD
            ODB_settings%one_row(30)  = time_in(k)    !time@hdr, HHMMSS
          
            ! Obs variables
            ODB_settings%one_row(31) = 1          !entryno@body
            ODB_settings%one_row(32) = varno      !varno@body
            ODB_settings%one_row(3) = 0.          !obsvalue@body, units m/s
            
            !convert geometric height to geopotential for the IFS
            geop     = ifs_g*500.             !convert to geopotential, m^2/s^2
            ODB_settings%one_row(4)  = geop  !vertco_reference_1@body, geopotential, units m^2/s^2  
            ODB_settings%one_row(5)  = 0.*(pi/180.0_r8_) !azimuth@sat, units radians
            ODB_settings%one_row(33)  = vertco_type   !vertco_type@body, geopotential height vertical co-ordinate type
            ODB_settings%one_row(6)  = 50. !obs_error@errstat, units m/s 
            ODB_settings%one_row(7)  = 50. !final_obs_error@errstat, units m/s
            
            !aeolus_hdrflag@aeolus_hdr, needed to create aeolus_hdr table
            if (type_in(k) .EQ. 0) ODB_settings%one_row(35)  = 3   !nadir, bit 0 and bit 1
            if (type_in(k) .EQ. 1) ODB_settings%one_row(35)  = 2   !off-nadir, bit 1 only

            if (lev .EQ. nlevs+1) then
              ODB_settings%one_row(34)  = 0 !lev@aeolus_auxmet
            else
              ODB_settings%one_row(34)  = lev
            endif
            ODB_settings%one_row(8:22) = missing_real  !missing value for rest of @aeolus_auxmet

            call ODB2_write_row(ODB_settings, odb_error)

          END DO
        endif
      enddo
    ELSE
      print *, 'No predicted orbit data available; only producing L1B ODB-2'
    END IF

    !close the ODB-2 file
    call ODB2_write_close(ODB_settings, odb_error)

    print *, 'Total number of profiles for AMD', seqno_count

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
