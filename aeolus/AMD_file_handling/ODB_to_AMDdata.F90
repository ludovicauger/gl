program ODB_to_AMDdata
  !  #[ Documentation
  !     A program to read ODB-2 for AUX_MET info. and write
  !     to AUX_MET EE-format for use by L2BP
  !
  !     written by: Michael Rennie (ECMWF)
  !     created:    13-Jan-2012
  !
  ! Modifications:
  ! 13-Jan-2012  M. Rennie   Original version.  Based on TestWriteAMDadata
  ! 11-May-2012  M. Rennie   Adapt to interface changes
  ! 31-May-2012  M. Rennie   Use odb2 wrapper module
  ! 02-Nov-2012  J. de Kloe  remove unused use imports
  ! 17-Feb-2014  M. Rennie   Speed up by reducing std. output
  ! 25-Feb-2014  J. de Kloe  some clean-ups
  ! 27-Feb-2014  J. de Kloe  adapt to changes in DirectBinary module
  ! 04-Nov-2014  J. de Kloe  adapt to new baseline field in mph
  ! 19-Dec-2014  M. Rennie   Add model resolution and timestep as arguments
  ! 03-Jun-2015  J. de Kloe  adapt no changes in init routines
  ! 09-Jun-2015  J. de Kloe  adapt to changed missing_datetime handling
  ! 07-Sep-2015  M. Rennie   Validity period to come from available data
  ! 17-May-2016  M. Rennie   Option to pass Baseline as argument
  ! 17-Nov-2016  J. de Kloe  prevent rounding warnings with gfortran
  ! 21-Jun-2017  M. Rennie   Make more robust to ODB missing values
  !
  !  #]
  !  #[ Modules used
  USE Numerics, only: r8_, missing_indicator_real
  USE AeolusConstants, only: pi
  ! define the date and time types
  USE DateTimeMod, only: date_type, time_type, convert_int_to_date, &
        convert_HHMMSS_to_time
  ! define some parameters for verbosity control
!  USE VerbosityControl, only: VerbosityError, VerbosityWarn, VerbosityReport
  ! define a module to handle errors and program aborts
  USE ErrorHandler, only: no_error, error_allocate, error_cmdline_options
                          !error_programming, 

  USE Compiler_Features, only: iargc_aeolus,getarg_aeolus

  ! define a module to read ascii met data into a profile_type
  USE AuxiliaryModule, only: profile_type, GetAuxiliaryData, &
       TestPrintAuxiliaryData,        DeallocAuxiliaryData, &
       InitAuxiliaryModule, RawProfile_to_AMD_DataStructure

  USE EE_CFI_Datatypes, only: DateTimeType,SetDateTime, IntAus, IntAl, &
                              IntAs, Convert_XML_to_Num_DateTime, &
                              InitDateTime, DateTimeMissing, &
                              Get_Date_from_DateTime, IncrementDateTime, &
                              DateTime2String
  USE FixedHeader, only: maxlen_System, systemstr_LOCAL_MET_INST
  USE MainProductHeader, only: maxlen_Baseline
  USE DataSetDescriptor, only: maxlen_dsd_filename=>maxlen_filename

  ! define a module to hold the AMD_DataStructure
  USE AMD_DataStructure, only: AMD_HDR_DataType, AMD_BRC_DataType, &
                               Init_AMD_HDR_DataStructure, &
                               Init_AMD_BRC_DataStructure, &
                               Delete_AMD_HDR_DataStructure, &
                               Delete_AMD_BRC_DataStructure, &
                               Print_AMD_HDR_DataStructure, &
                               Print_AMD_BRC_DataStructure, &
                               Handle_AMDHeaders
  USE AMD_Geoloc_ADS,   only: Init_AMD_Geoloc_ADS
  USE AMD_Met_MDS,      only: Init_AMD_Met_MDS
  USE L2B_AMD_SPH, only: maxlen_ref_nwp_suite
  USE WriteAMDdata,     only: InitWriteAMDfileModule, WriteAMDfile
  USE Logging, only: program_abort, logmsg, log_info, &
                     log_progress, init_logging, &
                     CheckIfFatalErrorOccurred,GetFatalError
                     ! log_warn,log_error, log_debug, ! not used


  ! ODB-2 wrapper module
  USE odb2_module, only: ODB2_type,ODB2_read_setup, ODB2_read_row, &
                         ODB2_read_close

  !  #]
  !  #[ local variables and parameters

  implicit none

  ! Variables related to reading of ASCII met file
  integer :: num_ecmwf_profiles
  integer :: Num_model_layers
  TYPE(date_type)     :: date_point, date_real_an, date_fake
  TYPE(time_type)     :: time_point, time_real_an
  TYPE(DateTimeType)  :: datetime_point, fake_an_datetime, real_an_datetime
  real(r8_)   :: time_change
  integer(kind=8)     :: date_time_int, max_date_time, min_date_time
  TYPE(DateTimeType)  :: max_date_time_struc
  TYPE(DateTimeType)  :: min_date_time_struc

  character(len=maxlen_Baseline)      :: Baseline

  TYPE(DateTimeType)                  :: ForceDateTimeStart ! struct(YYYY,MM,DD)
  TYPE(DateTimeType)                  :: ForceDateTimeStop  ! struct(YYYY,MM,DD)
  logical                             :: ForceDateTimeStart_set
  logical                             :: ForceDateTimeStop_set

  character(len=maxlen_Ref_NWP_Suite) :: ForceRef_NWP_Suite_txt
  character(len=maxlen_System)        :: ForceSystemString
  integer                             :: ForceResol
  integer                             :: ForceTimeStep

  TYPE(DateTimeType) :: FakeAnDate        ! To override dates in ascii file
  integer            :: FakeYear          ! To override year  in ascii file

  integer            :: nprofiles  ! nr of profiles read
  TYPE(profile_type), dimension(:), pointer :: profiles
  !character(len=256) :: text_string, conversion_message ! not used

  integer            :: Num_DSR1
  integer            :: Num_DSR2
  integer            :: Num_DSR

  integer :: current_dsr_DS1, current_dsr_DS2, &
             num_expected_L1B_obs, &
             num_profiles_L1B_Obs, num_missing_L1B_Obs, &
             num_computed_locations
  integer :: dsr_for_filling

  integer :: input_dsd_counter, count_input_dsd_filenames
  character(maxlen_dsd_filename), dimension(10) :: input_dsd_filenames
  !TODO: generalize 10 to max_amd_input_dsds

  ! Variables related to output EE file

  integer            :: error_flag, AllocStatus
  TYPE(AMD_BRC_DataType), dimension(:), allocatable :: AMD
  TYPE(AMD_HDR_DataType)                            :: AMD_Headers

  integer            :: i
  logical            :: fill_off_nadir_flag

  ! Variables related to commandline handling
  integer            :: nr_of_arguments, current_argument_nr
  integer            :: ios
  character(len=256) :: current_argument, txt_count
  character(len=256) :: arg_value

  !-----------------------
  ! ODB-2 declarations
  !-----------------------
  TYPE(ODB2_type)    :: ODB_settings
  integer            :: odb_error
  integer            :: nprof, nlev

  !  #]
  !  #[ program code

  !set logging level locally
  call Init_Logging(Stdout_Log_Level_txt="ERROR",&
                    Stderr_Log_Level_txt="NOOP",&
                    error_flag=error_flag)

  call logmsg(log_progress,"Starting ODB_to_AMDdata")

  !*** initialisations ***
  error_flag = no_error
  nullify(profiles)

  DO input_dsd_counter=1,10 ! max_amd_input_dsds
    input_dsd_filenames(input_dsd_counter)="[Undefined]"
  END DO
  count_input_dsd_filenames = 0

  ! initiate baseline value
  Baseline         = '0001'

  ! init to missing
  call InitDateTime(FakeAnDate)
  FakeYear=0 ! Only used if set to positive via commandline option

  call InitWriteAMDfileModule(error_flag=error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitWriteAMDfileModule()")

  call InitAuxiliaryModule(error_flag=error_flag)
  if (error_flag .ne. no_error) &
       call program_abort(error_flag,"InitAuxiliaryModule")

  call SetDateTime(ForceDateTimeStart,2004,12,01,00,00,00.0_r8_)
  call SetDateTime(ForceDateTimeStop ,2004,12,01,00,29,59.999000_r8_)
  ForceRef_NWP_Suite_txt = "CY31R1_hlosdir_reint"
  ForceSystemString = systemstr_LOCAL_MET_INST
  ForceResol = 399
  ForceTimeStep = 1800  

  ForceDateTimeStart_set=.false.
  ForceDateTimeStop_set=.false.

  ! num_expected_L1B_obs is set to 1542 for the 12-hour assimilation
  ! window used at ECMWF
  ! (was previously 200 as placeholder for roughly one orbit)
  num_expected_L1B_obs = 1542 ! int(12*60*60/28) ! Old: 200

  num_profiles_L1B_Obs = 0

  ! Handle commandline arguments
  nr_of_arguments = iargc_aeolus()
  current_argument_nr = 0
  argloop: DO WHILE (current_argument_nr .lt. nr_of_arguments)
     !  #[ process the given commandline arguments
     current_argument_nr = current_argument_nr+1
     call getarg_aeolus(current_argument_nr,current_argument)
     
     SELECT CASE (trim(current_argument))
     CASE ("-NumModelLayers")
        !  #[
        current_argument_nr = current_argument_nr+1
        IF (current_argument_nr .gt. nr_of_arguments) THEN
           print *,"============================================"
           print *,"count is missing after "//&
                trim(current_argument)//" option !!!"
           print *,"============================================"
           goto 999
        END IF
        call getarg_aeolus(current_argument_nr,txt_count)
        read(txt_count,"(i6)",err=998) num_model_layers
        
        print *,'setting num_model_layers to: ',num_model_layers
        !  #]
        
     CASE ("-NumEcmwfProfiles")
        !  #[
        current_argument_nr = current_argument_nr+1
        IF (current_argument_nr .gt. nr_of_arguments) THEN
           print *,"============================================"
           print *,"count is missing after "//&
                trim(current_argument)//" option !!!"
           print *,"============================================"
           goto 999
        END IF
        call getarg_aeolus(current_argument_nr,txt_count)
        read(txt_count,"(i6)",err=998) num_ecmwf_profiles
        
        print *,'setting num_ecmwf_profiles to: ',num_ecmwf_profiles
        !  #]
        
     CASE ("-FakeAnDate")
        !  #[
        ! read a datetime from the commandline and store in FakeAnDate
        ! fill the time part with zeros, since that part is not used
        current_argument_nr = current_argument_nr + 1
        IF (current_argument_nr .gt. nr_of_arguments) THEN
           print *,"============================================"
           print *,"FakeAnDate <yyyy-mm-dd> is missing after "//&
                trim(current_argument)//" option !!!"
           print *,"============================================"
           goto 999
        END IF
        call getarg_aeolus(current_argument_nr,arg_value)
        print *,"Using fake Date: "//trim(arg_value)
        FakeAnDate = Convert_XML_to_Num_DateTime(&
             "UTC="//trim(arg_value)//"T00:00:00.000000",&
             'commandline arg: FakeAnDate')
        if (CheckIfFatalErrorOccurred()) then
           error_flag = GetFatalError()
           call program_abort(error_flag,"Convert_XML_to_Num_DateTime()")
        end if
        !  #]
     CASE ("-FakeYear")
        !  #[
        ! read a year from the commandline and store in FakeYear
        current_argument_nr = current_argument_nr + 1
        IF (current_argument_nr .gt. nr_of_arguments) THEN
           print *,"============================================"
           print *,"FakeYear <yyyy> is missing after "//&
                trim(current_argument)//" option !!!"
           print *,"============================================"
           goto 999
        END IF
        
        ! read a year from the commandline and store in FakeYear
        call getarg_aeolus(current_argument_nr,arg_value)
        print *,"Using fake DateYear: "//trim(arg_value)
        read(arg_value,*,iostat=ios) FakeYear
        if (ios .ne. 0) then
           print *,"ERROR: could not convert string: ["//trim(arg_value)//&
                "] to a valid year..."
           goto 999
           
        end if
        !  #]
        
     CASE ("-ForceDateTimeStart")
        !  #[
        ! read a datetime from the commandline and store in ForceDateTimeStart
        ForceDateTimeStart_set=.true.
        current_argument_nr = current_argument_nr + 1
        IF (current_argument_nr .gt. nr_of_arguments) THEN
           print *,"============================================"
           print *,"ForceDateTimeStart <yyyy-mm-ddThh:mm:ss.uuuuuu> "//&
                "is missing after "//trim(current_argument)//" option !!!"
           print *,"============================================"
           goto 999
        END IF
        call getarg_aeolus(current_argument_nr,arg_value)
        print *,"Using DateTimeStart: "//trim(arg_value)
        ForceDateTimeStart = Convert_XML_to_Num_DateTime(&
             "UTC="//trim(arg_value),'commandline arg: ForceDateTimeStart')
        if (CheckIfFatalErrorOccurred()) then
           error_flag = GetFatalError()
           call program_abort(error_flag,"Convert_XML_to_Num_DateTime()")
        end if
        !  #]
        
     CASE ("-ForceDateTimeStop")
        !  #[
        ! read a datetime from the commandline and store in ForceDateTimeStop
        ForceDateTimeStop_set=.true.
        current_argument_nr = current_argument_nr + 1
        IF (current_argument_nr .gt. nr_of_arguments) THEN
           print *,"============================================"
           print *,"ForceDateTimeStop <yyyy-mm-ddThh:mm:ss.uuuuuu> "//&
                "is missing after "//trim(current_argument)//" option !!!"
           print *,"============================================"
           goto 999
        END IF
        call getarg_aeolus(current_argument_nr,arg_value)
        print *,"Using DateTimeStop: "//trim(arg_value)
        ForceDateTimeStop = Convert_XML_to_Num_DateTime(&
             "UTC="//trim(arg_value),'commandline arg: ForceDateTimeStop')
        if (CheckIfFatalErrorOccurred()) then
           error_flag = GetFatalError()
           call program_abort(error_flag,"Convert_XML_to_Num_DateTime()")
        end if
        !  #]
        
     CASE ("-ForceRef_NWP_Suite_txt")
        !  #[
        ! read a datetime from the commandline and 
        ! store in ForceRef_NWP_Suite_txt
        current_argument_nr = current_argument_nr + 1
        IF (current_argument_nr .gt. nr_of_arguments) THEN
           print *,"============================================"
           print *,"ForceRef_NWP_Suite_txt <string_without_spaces> "//&
                "is missing after "//trim(current_argument)//" option !!!"
           print *,"============================================"
           goto 999
        END IF
        call getarg_aeolus(current_argument_nr,arg_value)
        print *,"Using ForceRef_NWP_Suite_txt: "//&
             trim(arg_value(1:maxlen_Ref_NWP_suite))
        ForceRef_NWP_Suite_txt = trim(arg_value(1:maxlen_Ref_NWP_suite))
        !  #]
        
     CASE ("-ForceResol")
        !  #[
        ! read resolution from the commandline and store in ForceResol
        current_argument_nr = current_argument_nr + 1
        IF (current_argument_nr .gt. nr_of_arguments) THEN
           print *,"============================================"
           print *,"ForceResol <string_without_spaces> is missing after "//&
                trim(current_argument)//" option !!!"
           print *,"============================================"
           goto 999
        END IF
        call getarg_aeolus(current_argument_nr,txt_count)
        read(txt_count,"(i6)",err=998) ForceResol
        print *,'Using ForceResol: ',ForceResol
        !  #]
        
     CASE ("-ForceTimeStep")
        !  #[
        ! read model integration time step from the commandline and 
        ! store in ForceTimeStep
        current_argument_nr = current_argument_nr + 1
        IF (current_argument_nr .gt. nr_of_arguments) THEN
           print *,"============================================"
           print *,"ForceTimeStep <string_without_spaces> is missing after "//&
                trim(current_argument)//" option !!!"
           print *,"============================================"
           goto 999
        END IF
        call getarg_aeolus(current_argument_nr,txt_count)
        read(txt_count,"(i6)",err=998) ForceTimeStep
        print *,'Using ForceTimeStep: ',ForceTimeStep
        !  #]
        
     CASE ("-ForceSystemString")
        !  #[
        ! read a datetime from the commandline and store in ForceSystemString
        current_argument_nr = current_argument_nr + 1
        IF (current_argument_nr .gt. nr_of_arguments) THEN
           print *,"============================================"
           print *,"ForceSystemString <string_without_spaces> "//&
                "is missing after "//trim(current_argument)//" option !!!"
           print *,"============================================"
           goto 999
        END IF
        call getarg_aeolus(current_argument_nr,arg_value)
        print *,"Using ForceSystemString: "//trim(arg_value(1:maxlen_System))
        ForceSystemString = trim(arg_value(1:maxlen_System))
        !  #]
        
     CASE ("-Baseline")
        !  #[
        ! read the Baseline value from the commandline and 
        ! store in Baseline
        current_argument_nr = current_argument_nr + 1
        IF (current_argument_nr .gt. nr_of_arguments) THEN
           print *,"============================================"
           print *,"Baseline <string_without_spaces> "//&
                "is missing after "//trim(current_argument)//" option !!!"
           print *,"============================================"
           goto 999
        END IF
        call getarg_aeolus(current_argument_nr,arg_value)
        print *,"Using Baseline: "//&
             trim(arg_value(1:maxlen_Baseline))
        Baseline = trim(arg_value(1:maxlen_Baseline))
        !  #]

     CASE ("-InputDSDfilename")
        !  #[
        ! read a filename from the commandline and store in input_dsd_filenames
        current_argument_nr = current_argument_nr + 1
        IF (current_argument_nr .gt. nr_of_arguments) THEN
           print *,"============================================"
           print *,"InputDSDfilename <filename> is missing after "//&
                trim(current_argument)//" option !!!"
           print *,"============================================"
           goto 999
        END IF
        call getarg_aeolus(current_argument_nr,arg_value)
        count_input_dsd_filenames = count_input_dsd_filenames + 1
        if ( count_input_dsd_filenames <= 10 ) then
           ! TODO: 10 -> max_amd_input_dsds
           print *,"Using InputDSDfilename(",count_input_dsd_filenames,"): "//&
                trim(arg_value(1:maxlen_dsd_filename))
           input_dsd_filenames(count_input_dsd_filenames) = &
                trim(arg_value(1:maxlen_dsd_filename))
        else
           print *,"Limit exceeded, ignoring InputDSDfilename "//&
                trim(arg_value(1:maxlen_dsd_filename))
        endif
        
        !  #]
        
     CASE DEFAULT
        !  #[
        CALL Print_Usage_ODB_to_AMDdata;
        print *,"============================================"
        print *,"unrecognised commandline option: ",trim(current_argument)
        IF (current_argument(1:1) .ne. '-') THEN
           print *,"This argument does not start with: -"
           print *,"Maybe you forgot the - character to indicate that this"
           print *,"is an option, or maybe you supplied the wrong number"
           print *,"of items to an option."
        END IF
        print *,"============================================"
        error_flag = error_cmdline_options
        call program_abort(error_flag,"ODB_to_AMDdata")
        !  #]
     END SELECT
     
     !  #]
  END DO argloop
  
  print *,"-------------------------------------"
  print *,'ODB_to_AMDdata: assuming ',Num_model_layers,' model layers'
  print *,'ODB_to_AMDdata: assuming ',Num_ecmwf_profiles,' ecmwf profiles'
  print *,'ODB_to_AMDdata: Ref_NWP_Suite_txt  = ', ForceRef_NWP_Suite_txt
  print *,'ODB_to_AMDdata: ForceSystemString  = ', ForceSystemString
  print *,'ODB_to_AMDdata: ForceResol  = ', ForceResol
  print *,'ODB_to_AMDdata: ForceTimeStep  = ', ForceTimeStep
  DO input_dsd_counter=1,10 ! max_amd_input_dsds
     print *,'ODB_to_AMDdata: input_dsd_filenames(',input_dsd_counter,&
             ') = '//trim(input_dsd_filenames(input_dsd_counter))
  END DO

  ODB_settings%filename="aeolus_auxmet_result"

  call logmsg(log_info,'ODB_to_AMDdata: using geolocation and met data from ' &
                       //trim(ODB_settings%filename))

  ! Initialize counters
  current_dsr_DS1 = 0
  current_dsr_DS2 = 0
  Num_DSR1 = 0
  Num_DSR2 = 0
  num_computed_locations = 0

  ! Allocate profiles
  nprofiles = num_ecmwf_profiles
  allocate(profiles(nprofiles))

  !------------------------------------------
  ! ODB-2 read and put into profiles structure
  !------------------------------------------
  call ODB2_read_setup(ODB_settings, odb_error)
  
  
  ! The expected order of columns in the odb:
  ! ------------------------------------------
  ! 1= seqno@hdr, 2= lat@hdr, 3= lon@hdr, 4= lev@aeolus_auxmet, 5= ptop@aeolus_auxmet, 
  ! 6= pnom@aeolus_auxmet, 7= ztop@aeolus_auxmet, 
  ! 8= znom@aeolus_auxmet, 9= u@aeolus_auxmet, 10= v@aeolus_auxmet, 11= t@aeolus_auxmet, 
  ! 12= rh@aeolus_auxmet, 13= q@aeolus_auxmet, 14= cc@aeolus_auxmet, 15= clwc@aeolus_auxmet, 
  ! 16= ciwc@aeolus_auxmet, 17= timeslot@timeslot_index, 18= date@hdr, 19= time@hdr, 20= andate@desc, 
  ! 21= antime@desc, 22= error_t@aeolus_auxmet, 23= error_rh@aeolus_auxmet,24= error_p@aeolus_auxmet, 
  ! 25= aeolus_hdrflag@aeolus_hdr

  !initialise
  min_date_time=INT(999999999*1.0E6_r8_,8)
  max_date_time=INT(-999999999*1.0E6_r8_,8)

  do  nprof=1,Num_ecmwf_profiles 

    ! Allocate for each profile
    profiles(nprof)%nlevels = num_model_layers      
    allocate(profiles(nprof)%z(     num_model_layers), &
            profiles(nprof)%T_nom( num_model_layers), &
            profiles(nprof)%P_nom( num_model_layers), &
            profiles(nprof)%P_base(num_model_layers), &
            profiles(nprof)%P_top( num_model_layers), &
            profiles(nprof)%z_base(num_model_layers), &
            profiles(nprof)%z_top( num_model_layers), &
            profiles(nprof)%err_T( num_model_layers), &
            profiles(nprof)%u(     num_model_layers), &
            profiles(nprof)%v(     num_model_layers), &
            profiles(nprof)%rh(    num_model_layers), &
            profiles(nprof)%err_rh(num_model_layers), &
            profiles(nprof)%q(     num_model_layers), &
            profiles(nprof)%cc(    num_model_layers), &
            profiles(nprof)%clwc(  num_model_layers), &
            profiles(nprof)%ciwc(  num_model_layers))
 
    ! looping down from top of atmosphere to bottom
    do nlev=1,Num_model_layers+1
      !read next row of odb

      call ODB2_read_row(ODB_settings, odb_error)
      
!      print *,'one_row', one_row
              
      ! Fill in the profiles structure
      if (nlev .EQ. Num_model_layers+1) then

        ! variables defined once per profile
        profiles(nprof)%nlevels = Num_model_layers

        if (missing_real_odb(ODB_settings%one_row(2))) then
          profiles(nprof)%lat  = missing_indicator_real
        else
          profiles(nprof)%lat=ODB_settings%one_row(2)*(180.0_r8_/pi)  !degrees
        endif

        if (missing_real_odb(ODB_settings%one_row(3))) then
          profiles(nprof)%lon  = missing_indicator_real
        else
          profiles(nprof)%lon=ODB_settings%one_row(3)*(180.0_r8_/pi)  !degrees -180->180 deg E
        endif
    
        !Time information
        date_point=convert_int_to_date(INT(ODB_settings%one_row(18)))      
        time_point=convert_HHMMSS_to_time(real(ODB_settings%one_row(19),r8_))

        call SetDateTime(datetime_point,&
                        date_point%year,date_point%month,date_point%day,&
                        time_point%hour,time_point%minute,time_point%second)

        ! Construct an integer from the time information for finding earliest/latest date-time
        !43210987654321
        !yyyymmddhhmmss
        date_time_int = INT(ODB_settings%one_row(18)*1.0E6,8) + INT(ODB_settings%one_row(19),8)

        ! get values for use in HDR, i.e. validity start/stop
        if (date_time_int .lt. min_date_time) then
          min_date_time = date_time_int
          min_date_time_struc=datetime_point
        endif
       
        if (date_time_int .gt. max_date_time) then
          max_date_time = date_time_int
          max_date_time_struc=datetime_point
        endif

        !if FakeAnDate is set
        if ( .NOT. DateTimeMissing(FakeAnDate) ) then               

          ! Set-up datetime for the real analysis times    
          date_real_an=convert_int_to_date(INT(ODB_settings%one_row(20)))
          time_real_an=convert_HHMMSS_to_time(real(ODB_settings%one_row(21),r8_))

          call SetDateTime(real_an_datetime,&
                          date_real_an%year,date_real_an%month,date_real_an%day,&
                          time_real_an%hour,time_real_an%minute, time_real_an%second) 

          ! time difference in seconds, geolocation time minus real analysis time
          time_change= (datetime_point%daycount*86400.0_r8_ + datetime_point%seconds) - &
                       (real_an_datetime%daycount*86400.0_r8_ + real_an_datetime%seconds)


          ! Get date of fake analysis
          date_fake = Get_Date_from_DateTime( FakeAnDate )

          !set datetime of the fake analysis
          !note time is same as real analysis, date differs
          call SetDateTime(fake_an_datetime,&
                          date_fake%year,date_fake%month,date_fake%day,&
                          time_real_an%hour,time_real_an%minute, time_real_an%second) 

          ! increment fake analysis date_time by time_change, to match geolocation
          call IncrementDateTime(fake_an_datetime,time_change)

          profiles(nprof)%datetime = fake_an_datetime

!          print *, '1. profiles(nprof)%datetime', &
!          DateTime2String(profiles(nprof)%datetime,sep_date='-',sep_time=':',&
!                              round_floor=.true.)

        else
          profiles(nprof)%datetime = datetime_point

!          print *, '2. profiles(nprof)%datetime', &
!          DateTime2String(profiles(nprof)%datetime,sep_date='-',sep_time=':',&
!                              round_floor=.true.)
        endif
   
        !aeolus_hdrflag@aeolushdr info  
        !bit 0 = set if nadir location
        !bit 1 = set if predicted orbit
        
        ! .true. if off_nadir location
        profiles(nprof)%OffNadir              = .NOT. BTEST(INT(ODB_settings%one_row(25)),0)

        ! .true. if a predicted orbit location
        profiles(nprof)%Computed_L1B_Location = BTEST(INT(ODB_settings%one_row(25)),1)
!       print *, 'one_row(25)',one_row(25)
!       print *, 'profiles(nprof)%Computed_L1B_Location',profiles(nprof)%Computed_L1B_Location
!       print *, 'profiles(nprof)%OffNadir',profiles(nprof)%OffNadir


        ! fill the geoid/ellipsoid fields
        profiles(nprof)%geoid_ground_level     = missing_indicator_real
        profiles(nprof)%ellipsoid_ground_level = missing_indicator_real


        !Surface level data:    
        !pressure data

        if (missing_real_odb(ODB_settings%one_row(6))) then
          profiles(nprof)%ps  = missing_indicator_real
          profiles(nprof)%P_base(Num_model_layers) = missing_indicator_real
        else
          profiles(nprof)%ps = ODB_settings%one_row(6)
          profiles(nprof)%P_base(Num_model_layers) = ODB_settings%one_row(6)
        endif

        !height data
        if (missing_real_odb(ODB_settings%one_row(8))) then
          profiles(nprof)%zs  = missing_indicator_real
          profiles(nprof)%z_base(Num_model_layers) = missing_indicator_real
        else
          profiles(nprof)%zs = ODB_settings%one_row(8)
          profiles(nprof)%z_base(Num_model_layers) = ODB_settings%one_row(8)
        endif
    
        !wind data
        if (missing_real_odb(ODB_settings%one_row(9))) then
          profiles(nprof)%us = missing_indicator_real
        else
          profiles(nprof)%us = ODB_settings%one_row(9)
        endif

        if (missing_real_odb(ODB_settings%one_row(10))) then
          profiles(nprof)%vs = missing_indicator_real
        else
          profiles(nprof)%vs = ODB_settings%one_row(10)
        endif
    
        !error data
        if (missing_real_odb(ODB_settings%one_row(24))) then
          profiles(nprof)%err_ps  = missing_indicator_real
        else
          profiles(nprof)%err_ps = ODB_settings%one_row(24)
        endif

!         print *, 'lat',profiles(nprof)%lat
!         print *, 'lon',profiles(nprof)%lon
!         print *, 'datetime',profiles(nprof)%datetime
!         print *, 'ps',profiles(nprof)%ps
!         print *, 'zs',profiles(nprof)%zs
!         print *, 'L1B',profiles(nprof)%Computed_L1B_Location
!         print *, 'Off-nadir',profiles(nprof)%OffNadir
    
      else
        !upper-air level
        
        !pressure data
        if (missing_real_odb(ODB_settings%one_row(5))) then
          profiles(nprof)%P_top(nlev)  = missing_indicator_real
          if ( nlev .gt. 1 ) profiles(nprof)%P_base(nlev - 1) = missing_indicator_real
        else
          profiles(nprof)%P_top(nlev)  = ODB_settings%one_row(5)
          if ( nlev .gt. 1 ) profiles(nprof)%P_base(nlev - 1) = ODB_settings%one_row(5)
        endif

        if (missing_real_odb(ODB_settings%one_row(6))) then
          profiles(nprof)%P_nom(nlev)  = missing_indicator_real
        else
          profiles(nprof)%P_nom(nlev)  = ODB_settings%one_row(6)
        endif
    
        !height data
        if (missing_real_odb(ODB_settings%one_row(7))) then
          profiles(nprof)%z_top(nlev)  = missing_indicator_real
          if ( nlev .gt. 1 ) profiles(nprof)%z_base(nlev - 1) = missing_indicator_real
        else
          profiles(nprof)%z_top(nlev)  = ODB_settings%one_row(7)
          if ( nlev .gt. 1 ) profiles(nprof)%z_base(nlev - 1) = ODB_settings%one_row(7)
        endif

        if (missing_real_odb(ODB_settings%one_row(8))) then
          profiles(nprof)%z(nlev)  = missing_indicator_real
        else
          profiles(nprof)%z(nlev)  = ODB_settings%one_row(8)
        endif
    
        !wind data
        if (missing_real_odb(ODB_settings%one_row(9))) then
          profiles(nprof)%u(nlev)  = missing_indicator_real
        else
          profiles(nprof)%u(nlev)  = ODB_settings%one_row(9)
        endif

        if (missing_real_odb(ODB_settings%one_row(10))) then
          profiles(nprof)%v(nlev)  = missing_indicator_real
        else
          profiles(nprof)%v(nlev)  = ODB_settings%one_row(10)
        endif
    
        !temperature data
        if (missing_real_odb(ODB_settings%one_row(11))) then
          profiles(nprof)%T_nom(nlev)  = missing_indicator_real
        else
          profiles(nprof)%T_nom(nlev)  = ODB_settings%one_row(11)
        endif

        !humidity data
        if (missing_real_odb(ODB_settings%one_row(12))) then
          profiles(nprof)%rh(nlev)  = missing_indicator_real
        else
          profiles(nprof)%rh(nlev)  = ODB_settings%one_row(12)
        endif

        if (missing_real_odb(ODB_settings%one_row(13))) then
          profiles(nprof)%q(nlev)  = missing_indicator_real
        else
          profiles(nprof)%q(nlev)  = ODB_settings%one_row(13)
        endif
    
        !cloud data
        if (missing_real_odb(ODB_settings%one_row(14))) then
          profiles(nprof)%cc(nlev)  = missing_indicator_real
        else
          profiles(nprof)%cc(nlev)  = ODB_settings%one_row(14)
        endif

        if (missing_real_odb(ODB_settings%one_row(15))) then
          profiles(nprof)%clwc(nlev)  = missing_indicator_real
        else
          profiles(nprof)%clwc(nlev)  = ODB_settings%one_row(15)
        endif

        if (missing_real_odb(ODB_settings%one_row(16))) then
          profiles(nprof)%ciwc(nlev)  = missing_indicator_real
        else
          profiles(nprof)%ciwc(nlev)  = ODB_settings%one_row(16)
        endif
    
        !error data
        if (missing_real_odb(ODB_settings%one_row(22))) then
          profiles(nprof)%err_T(nlev)  = missing_indicator_real
        else
          profiles(nprof)%err_T(nlev)  = ODB_settings%one_row(22)
        endif 
        
        if (missing_real_odb(ODB_settings%one_row(23))) then
          profiles(nprof)%err_rh(nlev)  = missing_indicator_real
        else
          profiles(nprof)%err_rh(nlev)  = ODB_settings%one_row(23)
        endif
 
        !profiles(nprof)%err_p(nlev)  = ODB_settings%one_row(24)

!         print *, 'nlev,z_nom',nlev,profiles(nprof)%z(nlev)
!         print *, 'nlev,T_nom',nlev,profiles(nprof)%T_nom(nlev)
!         print *, 'nlev,P_nom',nlev,profiles(nprof)%P_nom(nlev)
!         print *, 'nlev,u',nlev,profiles(nprof)%u(nlev)
!         print *, 'nlev,q',nlev,profiles(nprof)%q(nlev)
    
      endif
    
    
!      print *, ''
    
    
    enddo
  enddo

  ! Check on first profile
  print *, 'profiles(1)%nlevels', profiles(1)%nlevels
  print *, 'profiles(1)%lat', profiles(1)%lat
  print *, 'profiles(1)%lon', profiles(1)%lon
  print *, 'profiles(1)%datetime', profiles(1)%datetime
  print *, 'profiles(1)%OffNadir', profiles(1)%OffNadir
  print *, 'profiles(1)%Computed_L1B_Location',profiles(1)%Computed_L1B_Location
  print *, 'profiles(1)%geoid_ground_level',profiles(1)%geoid_ground_level
  print *, 'profiles(1)%ellipsoid_ground_level',profiles(1)%ellipsoid_ground_level
  print *, 'profiles(1)%ps',profiles(1)%ps
  print *, 'profiles(1)%zs',profiles(1)%zs
  print *, 'profiles(1)%us',profiles(1)%us
  print *, 'profiles(1)%vs',profiles(1)%vs
  print *, 'profiles(1)%err_ps',profiles(1)%err_ps
  print *, 'profiles(1)%z(:)', profiles(1)%z(:)
  print *, 'profiles(1)%T_nom(:)',profiles(1)%T_nom(:)
  print *, 'profiles(1)%P_nom(:)',profiles(1)%P_nom(:)
  print *, 'profiles(1)%P_base(:)',profiles(1)%P_base(:)
  print *, 'profiles(1)%P_top(:)',profiles(1)%P_top(:)
  print *, 'profiles(1)%z_base(:)',profiles(1)%z_base(:)
  print *, 'profiles(1)%z_top(:)',profiles(1)%z_top(:)
  print *, 'profiles(1)%err_T(:)',profiles(1)%err_T(:)
  print *, 'profiles(1)%u(:)',profiles(1)%u(:)
  print *, 'profiles(1)%v(:)',profiles(1)%v(:)
  print *, 'profiles(1)%rh(:)',profiles(1)%rh(:)
  print *, 'profiles(1)%err_rh(:)',profiles(1)%err_rh(:)
  print *, 'profiles(1)%q(:)',profiles(1)%q(:)
  print *, 'profiles(1)%cc(:)',profiles(1)%cc(:)
  print *, 'profiles(1)%clwc(:)',profiles(1)%clwc(:)
  print *, 'profiles(1)%ciwc(:)',profiles(1)%ciwc(:)

  print *, 'max_date_time', max_date_time
  print *, 'min_date_time', min_date_time

  ! Use the max/min date times for the validity period of the file
  if ( .NOT. ForceDateTimeStart_set ) ForceDateTimeStart = min_date_time_struc
  if ( .NOT. ForceDateTimeStop_set )  ForceDateTimeStop  = max_date_time_struc

  call ODB2_read_close(ODB_settings, odb_error)

  !------------------------------------------
  ! Finish ODB-2 stage
  !------------------------------------------


  count_dsr_loop: do i=1,nprofiles
     !  #[
     if ( profiles(i)%OffNadir ) then
        Num_DSR1 = Num_DSR1 + 1
     else
        Num_DSR2 = Num_DSR2 + 1
     end if

     if ( profiles(i)%Computed_L1B_Location ) then
        num_computed_locations = num_computed_locations + 1
     else
        num_profiles_L1B_Obs = num_profiles_L1B_Obs + 1
     end if
  !  #]
  end do count_dsr_loop

  Num_DSR = max( Num_DSR1, Num_DSR2 )

  call Init_AMD_HDR_DataStructure(AMD_Headers, error_flag, &
                                  input_dsd_filenames_in=input_dsd_filenames)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Init_AMD_HDR_DataStructure")

  allocate(AMD(Num_DSR),stat=AllocStatus)
  IF (AllocStatus .ne. 0) &
       call program_abort(error_allocate,"ODB_to_AMDdata")

  init_dsr_loop: do i=1,Num_DSR
     call Init_AMD_BRC_DataStructure(AMD(i), Num_Model_Layers, error_flag)
     IF (error_flag .ne. no_error) &
          call program_abort(error_flag,"Init_AMD_BRC_DataStructure")

     !print *,'ODB_to_AMDdata: initialized AMD(',i,')'

     ! Initialize all Geoloc_ADS and Met_MDS, for both
     ! off-nadir and nadir, even if they remain unused.
     ! The not used one will just contain missing values.

     !if ( i .le. Num_DSR1 ) then
        call Init_AMD_Geoloc_ADS(AMD(i)%Geoloc_ADS_off_nadir)
        call Init_AMD_Met_MDS(AMD(i)%Met_MDS_off_nadir, &
                              Num_Model_Layers, error_flag)
        if (error_flag .ne. no_error) &
           call Program_Abort(error_flag,"Init_AMD_Met_MDS(offnadir)")
     !end if

     !if ( i .le. Num_DSR2 ) then
        call Init_AMD_Geoloc_ADS(AMD(i)%Geoloc_ADS_nadir)

        call Init_AMD_Met_MDS(AMD(i)%Met_MDS_nadir, &
                              Num_Model_Layers, error_flag)
        if (error_flag .ne. no_error) &
           call Program_Abort(error_flag,"Init_AMD_Met_MDS(nadir)")
     !end if

  end do init_dsr_loop

  profile_loop: do i=1,nprofiles
     !  #[

     !print *,'ODB_to_AMDdata: Processing BRC #',i,' =============='

     ! print the result before conversion
     !print *,"Pre-conversion result, profile number ", i
     !call TestPrintAuxiliaryData(profiles(i))

     ! Check the OffNadir flag to know whether DS1 or DS2 should be filled
     fill_off_nadir_flag=profiles(i)%OffNadir
     if(fill_off_nadir_flag)then
       current_dsr_DS1 = current_dsr_DS1 + 1
       dsr_for_filling = current_dsr_DS1
     else
       current_dsr_DS2 = current_dsr_DS2 + 1
       dsr_for_filling = current_dsr_DS2
     endif

     !write(text_string,'(I5)',err=997)i
     !conversion_message = 'ODB_to_AMDdata: converting profile '//&
     !                     trim(text_string)//' to AMD('
     !write(text_string,'(I5)',err=996)dsr_for_filling
     !conversion_message=trim(conversion_message)//trim(text_string)//')%'
     !if(fill_off_nadir_flag)then
     !   conversion_message=trim(conversion_message)//'...DS1 (off_nadir)'
     !else
     !   conversion_message=trim(conversion_message)//'...DS2 (nadir)'
     !endif
     !print *,trim(conversion_message)

     ! Transfer from raw profiles to AMD_DataStructure
     call RawProfile_to_AMD_DataStructure(fill_off_nadir_flag,profiles(i),&
                                          AMD(dsr_for_filling),error_flag)

     ! Print after conversion has been applied
     !print *,"Post-conversion result:"
     !call Print_AMD_BRC_DataStructure(AMD(dsr_for_filling), error_flag)
     !IF (error_flag .ne. no_error) &
     !     & call program_abort(error_flag,"Print_AMD_BRC_DataStructure")

  !  #]
  end do profile_loop ! i

  ! Handle Headers
     num_missing_L1B_Obs = num_expected_L1B_obs - num_profiles_L1B_Obs ! current_dsr_DS2 ! TODO: remove placeholder

     call logmsg(log_progress,'ODB_to_AMDdata: initializing AMD_Headers')

     ! there is no need to call this routine twice!
     !call InitWriteAMDfileModule(error_flag)
     !IF (error_flag .ne. no_error) &
     !     call program_abort(error_flag,"InitWriteAMDfile")

     call Handle_AMDHeaders(AMD_Headers, &
!          AMD(1), &
          error_flag, &
          Baseline, &
          int(profiles(1)%nlevels,IntAus), &
          int(num_DSR1,IntAl), &
          int(num_DSR2,IntAl), &
          int(num_profiles_L1B_Obs,IntAl), &
          int(num_missing_L1B_Obs,IntAl),  &
          int(num_computed_locations,IntAl), &
          switch_init=.true., &
          ForceDateTimeStart     = ForceDateTimeStart,     &
          ForceDateTimeStop      = ForceDateTimeStop,      &
          ForceRef_NWP_Suite_txt = ForceRef_NWP_Suite_txt, &
          ForceResol = int(ForceResol, IntAs),    &
          ForceTimeStep = int(ForceTimeStep, IntAl), &
          ForceSystemString      = ForceSystemString       )
     IF (error_flag .ne. no_error) &
          & call program_abort(error_flag,"Handle_AMDHeaders")
     call logmsg(log_progress,'ODB_to_AMDdata: initialized AMD(1) Headers')

  ! Write AMD DataStructure to EE file

  call logmsg(log_progress,'ODB_to_AMDdata: finished processing BRCs')

  call logmsg(log_progress,'ODB_to_AMDdata: calling WriteAMDfile')
  call WriteAMDfile(Num_DSR, AMD_Headers, AMD, error_flag)
  IF (error_flag .ne. no_error) call program_abort(error_flag,"WriteAMDfile")

  ! clean the used memory
  IF (ALLOCATED(AMD)) THEN
    DO i=1,size(AMD)
      call Delete_AMD_BRC_DataStructure(AMD(i))
    END DO
    deallocate(AMD)
  ENDIF
  call Delete_AMD_HDR_DataStructure(AMD_Headers)

  call DeallocAuxiliaryData(profiles)
  

  call logmsg(log_progress,"Finished ODB_to_AMDdata")

  goto 111

!996 print *,"ERROR: could not convert dsr_for_filling ",dsr_for_filling," to a string ..."
!  call program_abort(error_programming,"ODB_to_AMDdata")

!997 print *,"ERROR: could not convert profile_number i=",i," to a string ..."
!  call program_abort(error_programming,"ODB_to_AMDdata")

998 print *,"ERROR: could not convert count: "//trim(txt_count)
  print *,"given as commandline argument for option "//trim(current_argument)
  print *,"to an integer ..."
  call program_abort(error_cmdline_options,"ODB_to_AMDdata")

  ! error handler for commandline handling problems
999 CALL Print_Usage_ODB_to_AMDdata
  call program_abort(error_cmdline_options,"ODB_to_AMDdata")

111 continue
  print *,"done"
  ! the end
  !  #]
contains
  subroutine Print_Usage_ODB_to_AMDdata
    !  #[
    print *,""
    print *,"Possible commandline options for the ODB_to_AMDdata main program:"
    print *,""
    print *,"ODB_to_AMDdata"
    print *,"   [-NumModelLayers   <count> ]"
    print *,"   [-NumEcmwfProfiles <count> ]"
    print *,"   [-FakeAnDate       <Date>  ]"
    print *,"with <Date> having the format:"
    print *,"                   <yyyy-mm-dd>"
    print *,"   [-FakeYear         <yyyy>  ]"
    print *,"   [-ForceStartDateTime <DateTime>  ]"
    print *,"   [-ForceStopDateTime  <DateTime>  ]"
    print *,"with <DateTime> having the format:"
    print *,"                   <yyyy-mm-ddThh:mm:ss.uuuuuu>"
    print *,"   [-ForceRef_NWP_Suite_txt <text_without_spaces> ]"
    print *,"   [-ForceSystemString      <text_without_spaces> ]"
    print *,"   [-ForceResol <text_without_spaces> ]"
    print *,"   [-ForceTimeStep <text_without_spaces> ]"
    print *,"   [-Baseline <text_without_spaces> ]"
    print *,"   [ [-InputDSDfilename     <text_without_spaces> ] ... ]"
    print *,""
  end subroutine Print_Usage_ODB_to_AMDdata
  !  #]
  function missing_real_odb(x) result(m)
    !  #[
    real(r8_) :: x
    logical   :: m
    real(r8_), parameter :: ODB_missing=-2147483647.0_r8_ ! ODB missing real
    real(r8_), parameter :: eps = 1.e-5_r8_

    m=.false.
    if (abs(x - ODB_missing) .lt. eps) m=.true.
  end function missing_real_odb

end program ODB_to_AMDdata
