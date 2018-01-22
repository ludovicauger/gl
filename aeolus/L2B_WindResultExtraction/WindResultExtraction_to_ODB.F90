program WindResultExtraction_to_ODB
  !  #[ Documentation
  !     A program to write L2B EE data to ODB-2 format (ECMWF).  
  !     This can be compiled standalone following a
  !     "use odb" command and using the pgi10 compiler.
  !     Developed from a test program for the WindResultIterator 
  !     implementation which is now part of the l2bc_datastructure 
  !     module.
  !
  !     written by: J. de Kloe (KNMI) and M. Rennie (ECMWF)
  !
  ! Modifications:
  ! 02-Nov-2011 J. de Kloe      Initial version
  ! 02-Dec-2011 M. Rennie       ODB-2 writing added
  ! 24-Nov-2011 J. de Kloe  adapted to l2b_pcd changes
  ! 01-Mar-2012 J. de Kloe  adapt to changes in l2bc_datastructure
  ! 12-Mar-2012 J. de Kloe  adapt to changes in ReadL2BCfile()
  ! 11-May-2012 M. Rennie   Update for new L2B file format
  ! 16-May-2012 M. Rennie   read in file number as an argument
  ! 30-May-2012 M. Rennie   Use the odb2_module (wrapper)
  ! 28-Nov-2012 J. de Kloe  make conversions explicit
  ! 01-Aug-2013 M. Rennie   Use proper Aeolus groupid and reportype
  ! 21-Nov-2013 M. Rennie   Set QC ODB columns
  ! 26-Nov-2013 M. Rennie   QC Mie-clear, Rayleigh-cloudy results
  ! 04-Feb-2014 M. Rennie   Include @desc variables
  ! 14-Feb-2014 J. de Kloe  Split a very long line in 2 parts
  ! 17-Feb-2014 M. Rennie   Reduce stdout to speed-up
  ! 27-Feb-2014 J. de Kloe  adapt to changes in DirectBinary module
  ! 27-Mar-2014 M. Rennie   Don't set data active, since then will be
  !                         assimilated regardless of rejection flags
  !                         set in IFS
  ! 16-Apr-2014 J. de Kloe  rename COG->VCOG
  ! 25-Aug-2015 M. Rennie   add distribtype@hdr to ODB-2 output
  ! 11-Apr-2016 M. Rennie   Adapt to 9 digit retrtype@hdr
  !
  !  #]
  !  #[ Modules used
  USE WindResultExtraction, only: WindResultIteratorType, WindResultType, &
       init_WindResultIterator, extract_next_windresult, get_num_wind_results
  USE L2BC_DataStructure, only: L2BC_HDR_DataType, L2BC_BRC_DataType, &
       Init_L2BC_HDR_DataStructure, Init_L2BC_BRC_DataStructure, &
       Delete_L2BC_HDR_DataStructure, Delete_L2BC_BRC_DataStructure
  USE L2B_parameters, only: Obs_Type_cloudy_returns, Obs_Type_clear_returns
                          ! Obs_Type_undefined [not used]
  USE ReadL2BCdata, only: ReadL2BCfile, InitReadL2BCfileModule
  USE DataSetDescriptor, only: get_nr_of_dataset_records
  USE AeolusConstants, only: Mie_Channel, Rayleigh_Channel, pi
  USE StringTools, only: Split_path_and_filename
  USE ErrorHandler, only: no_error, error_cmdline_options, &
       error_allocate, request_program_to_stop, stop_iteration
  USE Compiler_Features, only: iargc_aeolus,getarg_aeolus
  USE EE_CFI_Datatypes, only:  Get_Date_from_DateTime, &
       Get_Time_from_DateTime ! IntAs, IntAuc,
  USE Logging, only: Init_Logging, program_abort, &
                     log_progress, logmsg !, log_info
  USE DateTimeMod,  only: date_type, time_type
  USE height_conv, only: geom_to_geop
  USE Numerics, only: r8_
  USE latlon_handling, only: ensure_lon_range_180_180

  ! ODB-2 wrapper module
  USE odb2_module, only: ODB2_type, ODB2_write_setup, &
                         ODB2_write_row, ODB2_write_close, &
                         ODB_C_DOUBLE ! ,ODB_C_CHAR, ODB_C_INT

  !  #]
  !  #[ variables
  implicit none
  integer            :: error_flag, nr_of_arguments
  integer            :: channel
  integer            :: valid_count_Mie, invalid_count_Mie
  integer            :: valid_count_Rayleigh, invalid_count_Rayleigh
  integer            :: num_Mie_winds
  integer            :: num_Rayleigh_winds
  integer            :: hlos_wind
  integer            :: file_number
  integer            :: type_number
  integer            :: class_number
  integer            :: stream_number
  integer            :: andate
  integer            :: antime
  logical            :: hlos_wind_valid
  logical            :: extract_only_valid_results
  character(len=256) :: path_and_filename ! without extension
  character(len=256) :: txt_count
  character(len=256) :: exp_ver
  character(len=256) :: path
  character(len=256) :: filename ! without extension
  character(len=4)   :: extension
  TYPE(L2BC_HDR_DataType) :: L2BC_Headers
  TYPE(L2BC_BRC_DataType) :: L2BC
  TYPE(WindResultIteratorType) :: WindResultIterator
  TYPE(WindResultType)         :: WindResult

  ! ODB 2 variables
  TYPE(ODB2_type) :: ODB_settings
  integer         :: odb_error
   
  ! Date and time variables for ODB
  TYPE(date_type) :: date_struc
  TYPE(time_type) :: time_struc
  integer         :: date_for_odb !format YYYYMMDD
  integer         :: time_for_odb !format HHMMSS

  ! Height conversion variables for ODB
  real(r8_)   :: lat, tmp_lon
  real(r8_)   :: geop_hgt, geom_hgt, geop
  real(r8_), parameter    :: ifs_g   = 9.80665_r8_   ! standard g, m/s^2

  ! QC thresholds
  real(r8_), parameter    :: error_est_threshold_Mie = 5._r8_  ! m/s
  real(r8_), parameter    :: error_est_threshold_Ray = 7._r8_  ! m/s
  integer                 :: QC_event  ! e.g. 10 for observation error too big

  ! Unit conversions and parameters for ODB
  real(r8_), parameter   :: latlonfac   = 1.0E-6_r8_ !convert from 10-6 deg to deg
  real(r8_), parameter   :: windfac     = 1.0E-2_r8_ !convert from cm/s to m/s
  integer,   parameter   :: obstype     = 15         !LIDAR
  integer,   parameter   :: codetype    = 187        !Doppler Wind Lidar
  integer,   parameter   :: varno       = 187        !HLS
  integer,   parameter   :: vertco_type = 2          !geop. height
  integer,   parameter   :: groupid     = 46         !Doppler Wind Lidar
  integer,   parameter   :: reportype   = 45001      !AEOLUS HLOS Wind Level 2B 
  integer,   parameter   :: distribtype = 0          !type of distribution
  integer,   parameter   :: missing_int = 2147483647 !missing integer value
  real(r8_), parameter   :: missing_real = -missing_int !missing integer value
  

  !  #]
  !  #[ program code

  !----------------
  ! ODB-2 setup
  !----------------

  !fill in ODB_settings structure
  ODB_settings%ncolumns = 41 !no. of odb columns to write
  ODB_settings%nreal = 18 !no. of columns with real values
  ODB_settings%ninteger = 17 !no. of columns with integer values
  ODB_settings%nstring = 1 !no. of columns with string values
  ODB_settings%nbitfield = 5 !no. of columns with bitfield values
  ODB_settings%filename = "aeolus_l2b"
  
  ! reals first
  ODB_settings%column_names(1) = "lat@hdr"
  ODB_settings%column_names(2) = "lon@hdr"
  ODB_settings%column_names(3) = "obsvalue@body"
  ODB_settings%column_names(4) = "vertco_reference_1@body"
  ODB_settings%column_names(5) = "azimuth@sat"
  ODB_settings%column_names(6) = "obs_error@errstat"
  ODB_settings%column_names(7) = "final_obs_error@errstat"
  ODB_settings%column_names(8) = "hlos_ob_err@aeolus_l2c"
  ODB_settings%column_names(9) = "hlos_fg@aeolus_l2c"
  ODB_settings%column_names(10) = "u_fg@aeolus_l2c"
  ODB_settings%column_names(11) = "u_fg_err@aeolus_l2c"
  ODB_settings%column_names(12) = "v_fg@aeolus_l2c"
  ODB_settings%column_names(13) = "v_fg_err@aeolus_l2c"
  ODB_settings%column_names(14) = "hlos_fg_err@aeolus_l2c"
  ODB_settings%column_names(15) = "hlos_an@aeolus_l2c"
  ODB_settings%column_names(16) = "hlos_an_err@aeolus_l2c"
  ODB_settings%column_names(17) = "u_an@aeolus_l2c"
  ODB_settings%column_names(18) = "v_an@aeolus_l2c"

  !integers second
  ODB_settings%column_names(19) = "seqno@hdr"
  ODB_settings%column_names(20) = "groupid@hdr"
  ODB_settings%column_names(21) = "reportype@hdr"
  ODB_settings%column_names(22) = "obstype@hdr"
  ODB_settings%column_names(23) = "codetype@hdr"
  ODB_settings%column_names(24) = "retrtype@hdr"
  ODB_settings%column_names(25) = "date@hdr"
  ODB_settings%column_names(26) = "time@hdr"
  ODB_settings%column_names(27) = "distribtype@hdr"
  ODB_settings%column_names(28) = "entryno@body"
  ODB_settings%column_names(29) = "varno@body"
  ODB_settings%column_names(30) = "vertco_type@body"
  ODB_settings%column_names(31) = "type@desc"
  ODB_settings%column_names(32) = "class@desc"
  ODB_settings%column_names(33) = "stream@desc"
  ODB_settings%column_names(34) = "andate@desc"
  ODB_settings%column_names(35) = "antime@desc"

  !strings third
  ODB_settings%column_names(36) = "expver@desc"

  !bitfields last
  ODB_settings%column_names(37) = "aeolus_hdrflag@aeolus_hdr"
  ODB_settings%column_names(38) = "report_status@hdr"
  ODB_settings%column_names(39) = "report_event1@hdr"  
  ODB_settings%column_names(40) = "datum_status@body"
  ODB_settings%column_names(41) = "datum_event1@body" 

  ODB_settings%bitfield_names(1) = "nadir_location:orbit_predicted:omit_from_EE:" 
  ODB_settings%bitfield_vals(1) = "1:1:1:"

  !see odb/ddl/{type_definitions.h,hdr.h,body.h} for details 
  !report_status@hdr has 5 bits
  ODB_settings%bitfield_names(2) = "a:b:c:d:e:"
  ODB_settings%bitfield_vals(2) =  "1:1:1:1:1:"

  !report_event1@hdr has 8 bits
  ODB_settings%bitfield_names(3) = "a:b:c:d:e:f:g:h:"
  ODB_settings%bitfield_vals(3) =  "1:1:1:1:1:1:1:1:"

  !datum_status@body has 5 bits
  ODB_settings%bitfield_names(4) = "a:b:c:d:e:"
  ODB_settings%bitfield_vals(4) =  "1:1:1:1:1:"

  
  !datum_event1@body has 26 bits
  ODB_settings%bitfield_names(5) = "a:b:c:d:e:f:g:h:i:j:k:l:m:n:o:p:q:r:s:t:u:v:w:x:y:z:"
  ODB_settings%bitfield_vals(5) =  "1:1:1:1:1:1:1:1:1:1:1:1:1:1:1:1:1:1:1:1:1:1:1:1:1:1:"

  call ODB2_write_setup(ODB_settings, odb_error)  

  !end of ODB-2 setup  

  !  #[ initialisations
  error_flag = no_error

  ! initialise the logging system
  call Init_Logging(Stdout_Log_Level_txt="ERROR",&
                    Stderr_Log_Level_txt="NOOP",&
                    error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_Logging")  

  ! initialise the read module 
  call InitReadL2BCfileModule(error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitReadL2BCfileModule")

  !  #]
  !  #[ commandline handling

  ! read the filename without extension as 1st commandline parameter:
  nr_of_arguments = iargc_aeolus()
  IF (nr_of_arguments .ne. 8) THEN
     call Print_Usage
     call program_abort(error_cmdline_options, "WindResultExtraction_to_ODB")
  END IF

  ! get the filename
  call getarg_aeolus(1,path_and_filename)

  ! the first option might also be "-help" so take care of that possibility
  IF (trim(path_and_filename) .eq. "-help") THEN
     call Print_Usage
     call program_abort(request_program_to_stop, "WindResultExtraction_to_ODB")
  END IF

  call Split_path_and_filename(path_and_filename,path,filename)

  ! extra sanity check
  extension = filename(len_trim(filename)-3:len_trim(filename))
  IF ((extension .eq. ".DBL") .or. (extension .eq. ".HDR")) THEN
     print *,"ERROR in WindResultExtraction_to_ODB"//&
          ": could not load file"
     print *,"filename seems to end with an extension: "//extension
     print *,"file: "//trim(filename)
     print *,"but this tool requires the filename to be specified"
     print *,"without extension ....."
     call Print_Usage
     call program_abort(error_cmdline_options, "WindResultExtraction_to_ODB")
  END IF

  ! get the file number
  call getarg_aeolus(2,txt_count)
  read(txt_count,"(i6)",err=998) file_number

  ! get the type number
  call getarg_aeolus(3,txt_count)
  read(txt_count,"(i6)",err=998) type_number

  ! get the exp. version string
  call getarg_aeolus(4,exp_ver)

  ! get the class number
  call getarg_aeolus(5,txt_count)
  read(txt_count,"(i6)",err=998) class_number

  ! get the stream number
  call getarg_aeolus(6,txt_count)
  read(txt_count,"(i6)",err=998) stream_number

  ! get the andate
  call getarg_aeolus(7,txt_count)
  read(txt_count,"(i8)",err=998) andate

  ! get the antime
  call getarg_aeolus(8,txt_count)
  read(txt_count,"(i6)",err=998) antime

  !  #] end of commandline handling

  ! initialise the module and the header datastructure
  call Init_L2BC_HDR_DataStructure(L2BC_Headers, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_L2BC_HDR_DataStructure")

  ! read the headers only, to retrieve the nr of BRC's in this file
  call ReadL2BCfile(L2BC_Headers, trim(path_and_filename), &
                    error_flag, ReadHeaders=.true.)
  IF (error_flag .ne. no_error) call program_abort(error_flag,"ReadL2BCfile")



  ! init the BRC datastructure
  ! note: allocation is done inside ReadL2BCfile
  ! so no need to call Allocate_L2BC_BRC_DataStructure here
  call Init_L2BC_BRC_DataStructure(L2BC)

  ! read all datablocks
  call ReadL2BCfile(L2BC_Headers, trim(path_and_filename), error_flag, &
                    L2BC, &
                    ReadMeasMap         = .false., &
                    ReadMieGeoloc       = .true., &
                    ReadRayleighGeoloc  = .true., &
                    ReadAMDPCD          = .false., &
                    ReadMeasPCD         = .false., &
                    ReadMieWindPCD      = .true., &
                    ReadRayleighWindPCD = .true., &
                    ReadMieWind         = .true., &
                    ReadRayleighWind    = .true., &
                    ReadMieWindProfile      = .false., &
                    ReadRayleighWindProfile = .false.)

  IF (error_flag .ne. no_error) &
      call program_abort(error_flag,"ReadL2BCfile")

  extract_only_valid_results = .false.
  !extract_only_valid_results = .true.

  !  #[ test Mie wind extraction
  valid_count_Mie   = 0
  invalid_count_Mie = 0
  channel = Mie_channel
  call init_WindResultIterator(L2BC_Headers, L2BC, channel, &
                               extract_only_valid_results, WindResultIterator)

  call get_num_wind_results(WindResultIterator, num_Mie_winds, error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_allocate,"get_num_wind_results")

  call logmsg(log_progress,"Entering Mie loop")
  mie_wind_loop: DO
     call extract_next_windresult(WindResultIterator, WindResult, error_flag)
     if (error_flag .eq. stop_iteration) exit mie_wind_loop
     if (error_flag .ne. no_error) &
          call program_abort(error_flag,"extract_next_windresult")

     hlos_wind_valid = WindResult%Mie_Wind_Result%Validity_Flag
     hlos_wind       = WindResult%Mie_Wind_Result%Mie_Wind_Velocity
     if (hlos_wind_valid) then
        valid_count_Mie = valid_count_Mie + 1
        !print *," hlos wind = ", hlos_wind, " [cm/s]"

        !---------------------------------------
        ! Fill ODB-2 file with valid Mie results
        !---------------------------------------
        ! General info
        ODB_settings%one_row(19) = real(valid_count_Mie,ODB_C_DOUBLE)     !seqno@hdr
        ODB_settings%one_row(20) = real(groupid,ODB_C_DOUBLE)             !groupid@hdr
        ODB_settings%one_row(21) = real(reportype,ODB_C_DOUBLE)           !reportype@hdr
        ODB_settings%one_row(22) = real(obstype,ODB_C_DOUBLE)             !obstype@hdr
        ODB_settings%one_row(23) = real(codetype,ODB_C_DOUBLE)            !codetype@hdr

        ! Store various properties of wind in retrtype@hdr, a hashed value
        ODB_settings%one_row(24) = real(WindResult%Obs_type*100000000 + &  ! 1 digit needed
                                        channel             *10000000 + &  ! 1 digit needed
                                        file_number           *100000 + &  ! 2 digits needed
                                        WindResult%wind_id,ODB_C_DOUBLE)   ! 5 digits needed
                                                                           ! Total=9 digits needed
        ODB_settings%one_row(27) = real(distribtype,ODB_C_DOUBLE)          !distribtype@hdr


        ! Geolocation information
        lat=WindResult%Geolocation%Latitude_COG*latlonfac  ! latitude in units degN        
        ODB_settings%one_row(1) = real(lat,ODB_C_DOUBLE)  !lat@hdr
        tmp_lon = WindResult%Geolocation%Longitude_COG*latlonfac !degrees
        ODB_settings%one_row(2) = real(ensure_lon_range_180_180(tmp_lon),ODB_C_DOUBLE) !lon@hdr, units degE
        ! Fill the date-time-DEM_intersection values using start-of-obs
        date_struc   = Get_Date_from_DateTime( WindResult%Start_of_Obs_DateTime )
        time_struc   = Get_Time_from_DateTime( WindResult%Start_of_Obs_DateTime )
        date_for_odb = date_struc%year*10000 + &
                       date_struc%month *100 + &
                       date_struc%day          !YYYYMMDD
        time_for_odb = time_struc%hour*10000 + &
                       time_struc%minute*100 + &
                       NINT(time_struc%second) !HHMMSS

        ODB_settings%one_row(25) = real(date_for_odb,ODB_C_DOUBLE)     !date@hdr
        ODB_settings%one_row(26) = real(time_for_odb,ODB_C_DOUBLE)     !time@hdr

        ! Obs variables
        ODB_settings%one_row(28) = real(1,ODB_C_DOUBLE)                 !entryno@body
        ODB_settings%one_row(29) = real(varno,ODB_C_DOUBLE)             !varno@body
        ODB_settings%one_row(3)  = real(hlos_wind*windfac,ODB_C_DOUBLE)  !obsvalue@body, units m/s
        
        !convert geometric height to geopotential for the IFS
        geom_hgt = WindResult%Geolocation%Altitude_VCOG  !geometric height, units m
        geop_hgt = geom_to_geop(geom_hgt,lat) !convert geometric height to geopotential height, m
        geop     = ifs_g*geop_hgt             !convert to geopotential, m^2/s^2
        ODB_settings%one_row(4) = real(geop,ODB_C_DOUBLE)  !vertco_reference_1@body, geopotential, units m^2/s^2

        ODB_settings%one_row(5)  = real(WindResult%Geolocation%LOS_Azimuth*(pi/180.0_r8_),ODB_C_DOUBLE) !azimuth@sat, units radians
        ODB_settings%one_row(30) = real(vertco_type,ODB_C_DOUBLE)   !vertco_type@body, geopotential height vertical co-ordinate type
        ODB_settings%one_row(6)  = real(WindResult%Mie_Wind_QC%Hlos_Error_Estimate,ODB_C_DOUBLE) !obs_error@errstat, units m/s 
        ODB_settings%one_row(7)  = real(WindResult%Mie_Wind_QC%Hlos_Error_Estimate,ODB_C_DOUBLE) !final_obs_error@errstat, units m/s

        ! QC information
        ! Reject if obs error estimate is too large or if Mie-clear results
        IF ((WindResult%Mie_Wind_QC%Hlos_Error_Estimate .GT. error_est_threshold_Mie) .OR. &
            (WindResult%Obs_type .EQ. Obs_Type_clear_returns) ) THEN
          !note, if set rejected then it will still be monitored, i.e. O-B departures produced        
          QC_event=3
          ODB_settings%one_row(38) = real(2**(QC_event-1),ODB_C_DOUBLE) !report_status@hdr, event 3=rejected

          QC_event=2
          ODB_settings%one_row(39) = real(2**(QC_event-1),ODB_C_DOUBLE) !report_event1@hdr, event 2= all rejected

          QC_event=3
          ODB_settings%one_row(40) = real(2**(QC_event-1),ODB_C_DOUBLE) !datum_status@body, event 3=rejected

          QC_event=10
          ODB_settings%one_row(41) = real(2**(QC_event-1),ODB_C_DOUBLE) !datum_event1@body, event 10=too big observation error
        ELSE
          !QC_event=1
          !ODB_settings%one_row(38) = real(2**(QC_event-1),ODB_C_DOUBLE) !report_status@hdr, event 1=active
          !Do not set to active, since then it will be assimilated (via CCMA) no matter what e.g. ignores rejected
          !from FG-check         
          ODB_settings%one_row(38) = real(0,ODB_C_DOUBLE)   !report_status@hdr, nothing flagged
 
          ODB_settings%one_row(39) = real(0,ODB_C_DOUBLE)   !report_event1@hdr, nothing flagged
          
          !QC_event=1
          !ODB_settings%one_row(40) = real(2**(QC_event-1),ODB_C_DOUBLE) !datum_status@body, event 1=active
          ODB_settings%one_row(40) = real(0,ODB_C_DOUBLE) !datum_status@body, nothing flagged
          ODB_settings%one_row(41) = real(0,ODB_C_DOUBLE) !datum_event1@body, nothing flagged

        END IF

        ODB_settings%one_row(37) = real(0,ODB_C_DOUBLE)     !aeolus_hdrflag@aeolus_hdr, needed to create aeolus_hdr table
        !fill aeolus_l2c table with missing, to be filled in within ifstraj
        ! JK: note that gfortran sees a possible problem here,
        ! since the missing value of 2147483647_r8_ gets converted
        ! to a 4 byte real which has only 6 significant digits
        ! (or is this just a mistake in our dummy definition of
        !  ODB_C_DOUBLE in ../ODB2_file_handling/dummy_odb2_module.F90 ?)
        ODB_settings%one_row(8:18) = real(missing_real,ODB_C_DOUBLE)

        !fill description info
        ODB_settings%one_row(31) = real(type_number,ODB_C_DOUBLE) !type@desc, passed into code as argument
        ODB_settings%one_row(32) = real(class_number,ODB_C_DOUBLE) !class@desc, passed into code as argument
        ODB_settings%one_row(33) = real(stream_number,ODB_C_DOUBLE) !stream@desc, passed into code as argument
        ODB_settings%one_row(34) = real(andate,ODB_C_DOUBLE) !andate@desc, passed into code as argument
        ODB_settings%one_row(35) = real(antime,ODB_C_DOUBLE) !antime@desc, passed into code as argument
        ODB_settings%one_row(36) = transfer(exp_ver, ODB_settings%one_row(35))!expver@desc, passed into code as argument

        call ODB2_write_row(ODB_settings, odb_error)

     else
        invalid_count_Mie = invalid_count_Mie + 1
        !print *," invalid hlos wind", hlos_wind*windfac, 'm/s'
     end if
  END DO mie_wind_loop
  !  #]

  !  #[ test Rayleigh wind extraction
  valid_count_Rayleigh   = 0
  invalid_count_Rayleigh = 0
  channel = Rayleigh_channel
  call init_WindResultIterator(L2BC_Headers, L2BC, channel, &
                               extract_only_valid_results, WindResultIterator)


  call get_num_wind_results(WindResultIterator, num_Rayleigh_winds, error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_allocate,"get_num_wind_results")

  call logmsg(log_progress,"Entering Rayleigh loop")
  rayl_wind_loop: DO
     call extract_next_windresult(WindResultIterator, WindResult, error_flag)
     if (error_flag .eq. stop_iteration) exit rayl_wind_loop
     if (error_flag .ne. no_error) &
          call program_abort(error_flag,"extract_next_windresult")

     hlos_wind_valid = WindResult%Rayleigh_Wind_Result%Validity_Flag
     hlos_wind       = WindResult%Rayleigh_Wind_Result%Rayleigh_Wind_Velocity
     if (hlos_wind_valid) then
        valid_count_Rayleigh = valid_count_Rayleigh + 1
        !print *," hlos wind = ", hlos_wind, " [cm/s]"
        
        !--------------------------------------------
        ! Fill ODB-2 file with valid Rayleigh results
        !--------------------------------------------    
        ! General info
        ODB_settings%one_row(19) = real(valid_count_Rayleigh + valid_count_Mie,ODB_C_DOUBLE) !seqno@hdr
        ODB_settings%one_row(20) = real(groupid,ODB_C_DOUBLE)              !groupid@hdr
        ODB_settings%one_row(21) = real(reportype,ODB_C_DOUBLE)            !reportype@hdr
        ODB_settings%one_row(22) = real(obstype,ODB_C_DOUBLE)              !obstype@hdr
        ODB_settings%one_row(23) = real(codetype,ODB_C_DOUBLE)             !codetype@hdr

        ! Store various properties of wind in retrtype@hdr, a hashed value
        ODB_settings%one_row(24) = real(WindResult%Obs_type*100000000 + &  ! 1 digit needed
                                        channel             *10000000 + &  ! 1 digit needed
                                        file_number           *100000 + &  ! 2 digits needed
                                        WindResult%wind_id,ODB_C_DOUBLE)   ! 5 digits needed
                                                                           ! Total=9 digits needed
        ODB_settings%one_row(27) = real(distribtype,ODB_C_DOUBLE)          !distribtype@hdr

        ! Geolocation information
        lat=WindResult%Geolocation%Latitude_COG*latlonfac  ! latitude in units degN 
        ODB_settings%one_row(1) = real(lat,ODB_C_DOUBLE)     !lat@hdr
        tmp_lon      = WindResult%Geolocation%Longitude_COG*latlonfac !degrees
        ODB_settings%one_row(2) = real(ensure_lon_range_180_180(tmp_lon),ODB_C_DOUBLE) !lon@hdr, units degE
        ! Fill the date-time-DEM_intersection values using start-of-obs
        date_struc   = Get_Date_from_DateTime( WindResult%Start_of_Obs_DateTime )
        time_struc   = Get_Time_from_DateTime( WindResult%Start_of_Obs_DateTime )
        date_for_odb = date_struc%year*10000 + &
                       date_struc%month *100 + &
                       date_struc%day          !YYYYMMDD
        time_for_odb = time_struc%hour*10000 + &
                       time_struc%minute*100 + &
                       NINT(time_struc%second) !HHMMSS
        ODB_settings%one_row(25) = real(date_for_odb,ODB_C_DOUBLE)      !date@hdr
        ODB_settings%one_row(26) = real(time_for_odb,ODB_C_DOUBLE)      !time@hdr

        ! Obs variables
        ODB_settings%one_row(28) = real(1,ODB_C_DOUBLE)                !entryno@body
        ODB_settings%one_row(29) = real(varno ,ODB_C_DOUBLE)           !varno@body
        ODB_settings%one_row(3)  = real(hlos_wind*windfac,ODB_C_DOUBLE) !obsvalue@body, units m/s

        !convert geometric height to geopotential for the IFS
        geom_hgt = WindResult%Geolocation%Altitude_VCOG  !geometric height, units m
        geop_hgt = geom_to_geop(geom_hgt,lat) !convert geometric height to geopotential height, m
        geop     = ifs_g*geop_hgt             !convert to geopotential, m^2/s^2
        ODB_settings%one_row(4) = real(geop,ODB_C_DOUBLE)   !vertco_reference_1@body, geopotential, units m^2/s^2
        
        ODB_settings%one_row(5)  = real(WindResult%Geolocation%LOS_Azimuth*(pi/180.0_r8_),ODB_C_DOUBLE) !azimuth@sat, units radians
        ODB_settings%one_row(30) = real(vertco_type,ODB_C_DOUBLE)   !vertco_type@body, geopotential height vertical co-ordinate type
        ODB_settings%one_row(6)  = real(WindResult%Rayleigh_Wind_QC%Hlos_Error_Estimate,ODB_C_DOUBLE) !obs_error@errstat, units m/s
        ODB_settings%one_row(7)  = real(WindResult%Rayleigh_Wind_QC%Hlos_Error_Estimate,ODB_C_DOUBLE) !final_obs_error@errstat, units m/s

        ! QC information
        ! Reject if obs error estimate is too large or if Rayleigh-cloudy results
        IF ((WindResult%Rayleigh_Wind_QC%Hlos_Error_Estimate .GT. error_est_threshold_Ray) .OR. &
            (WindResult%Obs_type .EQ. Obs_Type_cloudy_returns) ) THEN 
          QC_event=3
          ODB_settings%one_row(38) = real(2**(QC_event-1),ODB_C_DOUBLE) !report_status@hdr, event 3=rejected

          QC_event=2
          ODB_settings%one_row(39) = real(2**(QC_event-1),ODB_C_DOUBLE) !report_event1@hdr, event 2= all rejected

          QC_event=3
          ODB_settings%one_row(40) = real(2**(QC_event-1),ODB_C_DOUBLE) !datum_status@body, event 3=rejected

          QC_event=10
          ODB_settings%one_row(41) = real(2**(QC_event-1),ODB_C_DOUBLE) !datum_event1@body, event 10=too big observation error
        ELSE
          !QC_event=1
          !ODB_settings%one_row(38) = real(2**(QC_event-1),ODB_C_DOUBLE) !report_status@hdr, event 1=active
          ODB_settings%one_row(38) = real(0,ODB_C_DOUBLE) !report_status@hdr,nothing flagged
          ODB_settings%one_row(39) = real(0,ODB_C_DOUBLE)   !report_event1@hdr, nothing flagged

          !QC_event=1
          !ODB_settings%one_row(40) = real(2**(QC_event-1),ODB_C_DOUBLE) !datum_status@body, event 1=active
          ODB_settings%one_row(40) = real(0,ODB_C_DOUBLE) !datum_status@body, nothing flagged
          ODB_settings%one_row(41) = real(0,ODB_C_DOUBLE) !datum_event1@body, nothing flagged

        END IF

        ODB_settings%one_row(37) = real(0,ODB_C_DOUBLE)     !aeolus_hdrflag@aeolus_hdr, needed to create aeolus_hdr table
        !fill aeolus_l2c table with missing, to be filled in within ifstraj
        ! JK: note that gfortran sees a possible problem here,
        ! since the missing value of 2147483647_r8_ gets converted
        ! to a 4 byte real which has only 6 significant digits
        ! (or is this just a mistake in our dummy definition of
        !  ODB_C_DOUBLE in ../ODB2_file_handling/dummy_odb2_module.F90 ?)
        ODB_settings%one_row(8:18) = real(missing_real,ODB_C_DOUBLE)

        !fill description info
        ODB_settings%one_row(31) = real(type_number,ODB_C_DOUBLE) !type@desc, passed into code as argument
        ODB_settings%one_row(32) = real(class_number,ODB_C_DOUBLE) !class@desc, passed into code as argument
        ODB_settings%one_row(33) = real(stream_number,ODB_C_DOUBLE) !stream@desc, passed into code as argument
        ODB_settings%one_row(34) = real(andate,ODB_C_DOUBLE) !andate@desc, passed into code as argument
        ODB_settings%one_row(35) = real(antime,ODB_C_DOUBLE) !antime@desc, passed into code as argument
        ODB_settings%one_row(36) = transfer(exp_ver, ODB_settings%one_row(35))!expver@desc, passed into code as argument

        call ODB2_write_row(ODB_settings, odb_error)

     else
        invalid_count_Rayleigh = invalid_count_Rayleigh + 1
        !print *," invalid hlos wind, altitude", WindResult%Geolocation%Altitude_VCOG, ' m'
        !print *, hlos_wind*windfac, 'm/s'
     end if
  END DO rayl_wind_loop

  !close the ODB-2 file
  call ODB2_write_close(ODB_settings, odb_error)

  print *,"Number of expected Mie winds: ",num_Mie_winds
  print *,"Number of expected Rayleigh winds: ",num_Rayleigh_winds

  print *,"Number of valid Mie winds extracted:   ",valid_count_Mie
  print *,"Number of invalid Mie winds extracted: ",invalid_count_Mie

  print *,"Number of valid Rayleigh winds extracted: ",valid_count_Rayleigh
  print *,"Number of invalid Rayleigh winds extracted: ",invalid_count_Rayleigh

  !  #]

  call logmsg(log_progress,"Deleting L2BC datasets")
  call Delete_L2BC_BRC_DataStructure(L2BC)

  call logmsg(log_progress,"Deleting Header datastructure")
  call Delete_L2BC_HDR_DataStructure(L2BC_Headers)

  goto 111

998 print *,"ERROR: could not convert argument: "//trim(txt_count)
    print *,"to an integer ..."
    call program_abort(error_cmdline_options,"WindResultExtraction_to_ODB")

111 continue

  !  #] end of the main program
contains ! helper subroutines
  !------------------------
  subroutine Print_Usage
    !  #[ 
    print *,"============================================"
    print *,""
    print *,"Usage: "
    print *,"WindResultExtraction_to_ODB <filename[without extension]> "//&
         "<file number> <type> <expver> <class> <stream> <andate> <antime>"
    print *,"or:"
    print *,"WindResultExtraction_to_ODB -help"
    print *,""
    print *,"============================================"

  end subroutine Print_Usage
    !  #]
  !------------------------
end program WindResultExtraction_to_ODB
