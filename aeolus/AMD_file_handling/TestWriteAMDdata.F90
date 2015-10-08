program TestWriteAMDdata
  !  #[ Documentation
  !     a test program for the WriteAMDdata module
  !
  !     The program reads raw aux met data in ascii format
  !     and writes to EE-format.
  !
  !     written by: David Tan (ECMWF)
  !     created:    02-Feb-2006
  !
  !  Modifications:
  !  02-Feb-2006  D. Tan       Original version
  !  03-Feb-2006  D. Tan       Off_nadir datasets filled via convertor
  !  30-Mar-2006  D. Tan       Fill nadir datasets with copy of off-nadir.
  !  31-Mar-2006  D. Tan       Remove incorrect looping
  !  03-May-2006  J. de Kloe   Removed returns (these are not allowed 
  !                            in a main program)
  !  12-May-2006  D. Tan       Null use of ParKind1 module
  !  17-Aug-2006  P. Poli      Removed obsolete variables
  !  24-Apr-2007  J. de Kloe   phase out the SummaryVars code
  !  06-Jun-2007  P. Poli      changed num_BRC, added knmi_file,
  !                            num_knmi_profiles_to_skip_in, infile
  !                            added environment variables KNMINUMBRC,
  !                            INFILENOINC, KNMIFILENOINC
  !  28-Jun-2007  J. de Kloe   moved all code related to handling KNMI
  !                            ascii files to a new tool named
  !                            ConvertKnmiAscToAMD.F90
  !  08-Aug-2007  D. Tan       New interface to GetAuxiliaryData which
  !                            returns multiple profiles
  !  09-Aug-2007  D. Tan       Process Profile_Type flags
  !  10-Aug-2007  D. Tan       Pass Num_Model_Layers to GetAuxiliaryData
  !  19-Oct-2007  P. Poli      split AMD_DataType in two parts:
  !                            AMD_HDR_DataType and AMD_BRC_DataType
  !  26-Oct-2007  J. de Kloe   added a forgotten initialisation and a
  !                            trim() in a print command
  !  16-Jan-2008  J. de Kloe   phase out integer kind i_
  !  17-Jan-2008  J. de Kloe   removed a last few 64bit incompatibilities
  !  12-Mar-2008  J. de Kloe   adapt to changed interface of DirectBinaryIO
  !  22-Jul-2008  D. Tan       Add some Commandline Options and
  !                                Print_Usage_TestWriteAMDdata
  !  23-Jul-2008  D. Tan       Add more Commandline Options
  !  08-Sep-2008  J. de Kloe   replaced a return statement by a call
  !                            to program_abort
  !  03-Feb-2009  D. Tan       Add [-FakeYear yyyy] Commandline Option
  !  13-Feb-2009  J. de Kloe   removed an unused module
  !  02-Apr-2009  D. Tan       Add [-InputDSDfilename text] multi-option
  !  08-May-2009  D. Tan       Increase num_expected_L1B_obs
  !  23-Feb-2012  J. de Kloe   adapt to interface changes
  !  02-Nov-2012  J. de Kloe   remove unused use imports
  !  27-Feb-2014  J. de Kloe   adapt to changes in DirectBinary module
  !  04-Nov-2014  J. de Kloe   adapt to new baseline field in mph
  !  03-Jun-2015  J. de Kloe   adapt no changes in print and init routines
  !  09-Jun-2015  J. de Kloe   adapt to changed missing_datetime handling
  !
  !  #]
  !  #[ Modules used
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE Numerics, only: r8_
  ! not used
  ! define the date and time types
  !USE DateTimeMod, only: date_type, time_type, set_time, set_date
  ! define some parameters for verbosity control
!  USE VerbosityControl, only: VerbosityError, VerbosityWarn, VerbosityReport
  ! define a module to handle errors and program aborts
  USE ErrorHandler, only: no_error, error_allocate, &
                          error_programming, error_cmdline_options
  USE Compiler_Features, only: iargc_aeolus,getarg_aeolus

  ! define a module to read ascii met data into a profile_type
  USE AuxiliaryModule, only: profile_type, GetAuxiliaryData, &
       TestPrintAuxiliaryData,        DeallocAuxiliaryData, &
       InitAuxiliaryModule, RawProfile_to_AMD_DataStructure

  USE EE_CFI_Datatypes, only: DateTimeType,SetDateTime, IntAus, IntAl, &
                              Convert_XML_to_Num_DateTime, &
                              InitDateTime, DateTimeMissing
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
  USE Logging, only: program_abort, &
       CheckIfFatalErrorOccurred,GetFatalError
  !  #]
  !  #[ local variables and parameters

  implicit none

  ! Variables related to reading of ascii met file

  integer :: num_ecmwf_profiles

!  integer        :: num_profiles_to_process  ! nr of profiles to process from in_file
! TODO: delete, or make num_profiles_to_process a command line option

  integer :: Num_model_layers

  integer        :: col_width_std         ! Column width, standard field
  integer        :: col_width_date        ! Column width, date     field
  integer        :: col_width_time        ! Column width, time     field
  integer        :: col_width_hdrflag     ! Column width, aeolus_hdrflag
  TYPE(DateTimeType)                  :: ForceDateTimeStart ! struct(YYYY,MM,DD)
  TYPE(DateTimeType)                  :: ForceDateTimeStop  ! struct(YYYY,MM,DD)
  character(len=maxlen_Ref_NWP_Suite) :: ForceRef_NWP_Suite_txt
  character(len=maxlen_System)        :: ForceSystemString

  TYPE(DateTimeType) :: FakeAnDate        ! To override dates in ascii file
  integer            :: FakeYear          ! To override year  in ascii file

  integer            :: nprofiles  ! nr of profiles read
  TYPE(profile_type), dimension(:), pointer :: profiles
  character(len=256) :: in_file ! filename to read aux data from

  character(len=256) :: text_string, conversion_message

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

  character(len=maxlen_Baseline)      :: Baseline

  ! Variables related to output EE file

  integer            :: error_flag, AllocStatus

  ! P. Poli: modified this structure so that it can store several BRCs
  TYPE(AMD_BRC_DataType), dimension(:), allocatable :: AMD
  TYPE(AMD_HDR_DataType)                            :: AMD_Headers

  integer            :: i
  logical            :: fill_off_nadir_flag

  ! Variables related to commandline handling
    integer            :: nr_of_arguments, current_argument_nr
    integer            :: ios
    character(len=256) :: current_argument, txt_count
    character(len=256) :: arg_value
  !  #]
  !  #[ program code

  print *,"starting TestWriteAMDdata"

  !*** initialisations ***
  error_flag = no_error
  nullify(profiles)

  DO input_dsd_counter=1,10 ! max_amd_input_dsds
    input_dsd_filenames(input_dsd_counter)="[Undefined]"
  END DO
  count_input_dsd_filenames = 0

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

  ! set defaults to be used when no command line option is used to change it
  Num_model_layers   = 60
  Num_ecmwf_profiles = 38 ! 19
  col_width_std        = 20
  col_width_date       = 12
  col_width_time       = 12
  col_width_hdrflag    = 34
  call SetDateTime(ForceDateTimeStart,2004,12,01,00,00,00.0_r8_)
  call SetDateTime(ForceDateTimeStop ,2004,12,01,00,29,59.999000_r8_)
  ForceRef_NWP_Suite_txt = "CY31R1_hlosdir_reint"
  ForceSystemString = systemstr_LOCAL_MET_INST
  in_file = "./infile.dat"

  ! num_expected_L1B_obs is set to 1542 for the 12-hour assimilation
  ! window used at ECMWF
  ! (was previously 200 as placeholder for roughly one orbit)
  num_expected_L1B_obs = 1542 ! int(12*60*60/28) ! Old: 200

  num_profiles_L1B_Obs = 0

  ! handle commandline arguments
  ! TODO: more commandline arguments
  nr_of_arguments = iargc_aeolus()
  !print *,'Debug: nr_of_arguments = ', nr_of_arguments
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
        
     CASE ("-ColWidthStd")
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
        read(txt_count,"(i6)",err=998) col_width_std
        
        print *,'setting col_width_std to: ',col_width_std
        !  #]
        
     CASE ("-ColWidthDate")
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
        read(txt_count,"(i6)",err=998) col_width_date
        
        print *,'setting col_width_date to: ',col_width_date
        !  #]
        
     CASE ("-ColWidthTime")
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
        read(txt_count,"(i6)",err=998) col_width_time
        
        print *,'setting col_width_time to: ',col_width_time
        !  #]
        
     CASE ("-ColWidthHdrflag")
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
        read(txt_count,"(i6)",err=998) col_width_hdrflag
        
        print *,'setting col_width_hdrflag to: ',col_width_hdrflag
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
           !call PrintUsage_TestWriteAMDdata
           !call program_abort(error_cmdline_options,"TestWriteAMDdata")
        end if
        !  #]
        
     CASE ("-ForceDateTimeStart")
        !  #[
        ! read a datetime from the commandline and store in ForceDateTimeStart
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
        ! read a datetime from the commandline and store 
        ! in ForceRef_NWP_Suite_txt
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
        CALL Print_Usage_TestWriteAMDdata;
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
        call program_abort(error_flag,"TestWriteAMDdata")
        !  #]
     END SELECT
     
     !  #]
  END DO argloop
  
  print *,"-------------------------------------"
  print *,'TestWriteAMDdata: assuming ',Num_model_layers,' model layers'
  print *,'TestWriteAMDdata: assuming ',Num_ecmwf_profiles,' ecmwf profiles'
  print *,'TestWriteAMDdata: assuming col_width_std     = ', col_width_std
  print *,'TestWriteAMDdata: assuming col_width_date    = ', col_width_date
  print *,'TestWriteAMDdata: assuming col_width_time    = ', col_width_time
  print *,'TestWriteAMDdata: assuming col_width_hdrflag = ', col_width_hdrflag
  !print *,'TestWriteAMDdata: DateTimeStart      = ', ForceDateTimeStart
  !print *,'TestWriteAMDdata: DateTimeStop       = ', ForceDateTimeStop
  print *,'TestWriteAMDdata: Ref_NWP_Suite_txt  = ', ForceRef_NWP_Suite_txt
  print *,'TestWriteAMDdata: ForceSystemString  = ', ForceSystemString
  DO input_dsd_counter=1,10 ! max_amd_input_dsds
     print *,'TestWriteAMDdata: input_dsd_filenames(',input_dsd_counter,&
             ') = '//trim(input_dsd_filenames(input_dsd_counter))
  END DO
  print *,'TestWriteAMDdata: using geolocation and met data from '//trim(in_file)
  print *,"-------------------------------------"

  ! Initialize counters
  current_dsr_DS1 = 0
  current_dsr_DS2 = 0
  Num_DSR1 = 0
  Num_DSR2 = 0
  num_computed_locations = 0

  if ( FakeYear > 0 ) then
      call GetAuxiliaryData( in_file,             & ! input
                             num_model_layers,    & ! input
                             num_ecmwf_profiles,  & ! input
                             col_width_std,       & ! input
                             col_width_date,      & ! input
                             col_width_time,      & ! input
                             col_width_hdrflag,   & ! input
                             nprofiles,profiles,  & ! output
                             error_flag,          & ! output
                             FakeYear = FakeYear)
  else
    if ( DateTimeMissing(FakeAnDate) ) then
      call GetAuxiliaryData( in_file,             & ! input
                             num_model_layers,    & ! input
                             num_ecmwf_profiles,  & ! input
                             col_width_std,       & ! input
                             col_width_date,      & ! input
                             col_width_time,      & ! input
                             col_width_hdrflag,   & ! input
                             nprofiles,profiles,  & ! output
                             error_flag)            ! output
    else
      call GetAuxiliaryData( in_file,             & ! input
                             num_model_layers,    & ! input
                             num_ecmwf_profiles,  & ! input
                             col_width_std,       & ! input
                             col_width_date,      & ! input
                             col_width_time,      & ! input
                             col_width_hdrflag,   & ! input
                             nprofiles,profiles,  & ! output
                             error_flag,          & ! output
                             FakeAnDate = FakeAnDate)
    endif
  endif

     
     if (error_flag .ne. no_error) &
          call program_abort(error_flag,"get_auxiliary_data")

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
       call program_abort(error_allocate,"TestWriteAMDdata")

  init_dsr_loop: do i=1,Num_DSR
     call Init_AMD_BRC_DataStructure(AMD(i), Num_Model_Layers, error_flag)
     IF (error_flag .ne. no_error) &
          call program_abort(error_flag,"Init_AMD_BRC_DataStructure")

     print *,'TestWriteAMDdata: initialized AMD(',i,')'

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

     !print *,'TestWriteAMDdata: Processing BRC #',i,' =============='

     ! print the result before conversion
     print *,"Pre-conversion result, profile number ", i
     call TestPrintAuxiliaryData(profiles(i))

     ! Check the OffNadir flag to know whether DS1 or DS2 should be filled
     fill_off_nadir_flag=profiles(i)%OffNadir
     if(fill_off_nadir_flag)then
       current_dsr_DS1 = current_dsr_DS1 + 1
       dsr_for_filling = current_dsr_DS1
     else
       current_dsr_DS2 = current_dsr_DS2 + 1
       dsr_for_filling = current_dsr_DS2
     endif

     write(text_string,'(I5)',err=997)i
     conversion_message = 'TestWriteAMDdata: converting profile '//&
                          trim(text_string)//' to AMD('
     write(text_string,'(I5)',err=996)dsr_for_filling
     conversion_message=trim(conversion_message)//trim(text_string)//')%'
     if(fill_off_nadir_flag)then
        conversion_message=trim(conversion_message)//'...DS1 (off_nadir)'
     else
        conversion_message=trim(conversion_message)//'...DS2 (nadir)'
     endif
     print *,trim(conversion_message)

     ! Transfer from raw profiles to AMD_DataStructure
     call RawProfile_to_AMD_DataStructure(fill_off_nadir_flag,profiles(i),&
                                          AMD(dsr_for_filling),error_flag)

     ! Print after conversion has been applied
     print *,"Post-conversion result:"
     call Print_AMD_BRC_DataStructure(AMD(dsr_for_filling), prefix="AMD", &
          PrintAll=.false., &
          WriteGeoloc_offnadir=.true., WriteGeoloc_nadir=.true., &
          WriteMet_offnadir=.true., WriteMet_nadir=.true., &
          error_flag=error_flag)
     IF (error_flag .ne. no_error) &
          & call program_abort(error_flag,"Print_AMD_BRC_DataStructure")

  !  #]
  end do profile_loop ! i

  ! Handle Headers
     num_missing_L1B_Obs = num_expected_L1B_obs - num_profiles_L1B_Obs ! current_dsr_DS2 ! TODO: remove placeholder

     print *,'TestWriteAMDdata: initializing AMD_Headers'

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
          ForceSystemString      = ForceSystemString       )
     IF (error_flag .ne. no_error) &
          & call program_abort(error_flag,"Handle_AMDHeaders")
     print *,'TestWriteAMDdata: initialized AMD(1) Headers'

  ! Write AMD DataStructure to EE file

  print *,'TestWriteAMDdata: finished processing BRCs'
  print *,'=========================================='

  print *,'TestWriteAMDdata: calling WriteAMDfile'
  call WriteAMDfile(Num_DSR, AMD_Headers, AMD, error_flag)
  IF (error_flag .ne. no_error) call program_abort(error_flag,"WriteAMDfile")

  ! clean the used memory
  DO i=1,size(AMD)
     call Delete_AMD_BRC_DataStructure(AMD(i))
  END DO
  deallocate(AMD)
  call Delete_AMD_HDR_DataStructure(AMD_Headers)

  call DeallocAuxiliaryData(profiles)
  

  goto 111

996 print *,"ERROR: could not convert dsr_for_filling ",dsr_for_filling," to a string ..."
  call program_abort(error_programming,"TestWriteAMDdata")

997 print *,"ERROR: could not convert profile_number i=",i," to a string ..."
  call program_abort(error_programming,"TestWriteAMDdata")

998 print *,"ERROR: could not convert count: "//trim(txt_count)
  print *,"given as commandline argument for option "//trim(current_argument)
  print *,"to an integer ..."
  call program_abort(error_cmdline_options,"TestWriteAMDdata")

  ! error handler for commandline handling problems
999 CALL Print_Usage_TestWriteAMDdata
  call program_abort(error_cmdline_options,"TestWriteAMDdata")

111 continue
  print *,"done"
  ! the end
  !  #]
contains
  subroutine Print_Usage_TestWriteAMDdata
    !  #[
    print *,""
    print *,"Possible commandline options for the TestWriteAMDdata main program:"
    print *,""
    print *,"TestWriteAMDdata"
    print *,"   [-NumModelLayers   <count> ]"
    print *,"   [-NumEcmwfProfiles <count> ]"
    print *,"   [-ColWidthStd      <count> ]"
    print *,"   [-ColWidthDate     <count> ]"
    print *,"   [-ColWidthTime     <count> ]"
    print *,"   [-ColWidthHdrflag  <count> ]"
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
    print *,"   [ [-InputDSDfilename     <text_without_spaces> ] ... ]"
    print *,""
  end subroutine Print_Usage_TestWriteAMDdata
  !  #]
end program TestWriteAMDdata
