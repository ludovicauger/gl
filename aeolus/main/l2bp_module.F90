module L2BP_module
  !  #[ Description

  !        this module contains the
  !        subroutines performing the main tasks of the L2B processor
  !     
  !     created 26-07-2005 by: J. de Kloe, KNMI, and David Tan, ECMWF
  !     mostly copied from the L2B_processor.F90 file
  !
  !     Modifications:
  !        26-jul-2005 J. de Kloe  initial version
  !        04-aug-2005 D. Tan,     Read raw AMD in EE-format
  !        26-aug-2005 D. Tan,     Specify skip of zero in interface to
  !                                reading of AMD profiles in ODB ascii format
  !        29-sep-2005 J. de Kloe, adapted to change in datastruct definition
  !        06-oct-2005 D. Tan,     Use L1B file(EE-format)in primary processing
  !        26-oct-2005 J. de Kloe, removed memory leaks for multiple BRC's
  !        04-Nov-2005 J. de Kloe, added use of Rayleigh MDS
  !        15-Nov-2005 J. de Kloe, added different classification possibilities
  !                                and change the architecture to allow
  !                                choosing between them
  !        28-Nov-2005 P. Poli     added call to WriteL2B and adequate wrapper
  !        30-Nov-2005 P. Poli     changed L2B variable into an array so that
  !                                it can store several BRCs (important for
  !                                writing out!)
  !        19-Dec-2005 J. de Kloe  small correction on allocatable L2B array
  !        02-Jan-2006 J. de Kloe, added code to allow using the actual 
  !                                numbers from the L1B inputfile
  !        11-Jan-2006 J. de Kloe  added use of new DateTime type
  !        12-Jan-2006 J. de Kloe  added use of new OpticalProperties module
  !        12-Jan-2006 J. de Kloe  added new methods switch for backscat calc.
  !        11-Jan-2006 J. de Kloe  added use of the new DateTime type
  !        16-Jan-2006 J. de Kloe  corrected determining of Num_BRC 
  !        18-Jan-2006 J. de Kloe  corrected a bug in the use of btest()
  !        22-Feb-2006 P. Poli     upgrade to DLR IODD L1B-IODD.231105
  !        22-Feb-2006 J. de Kloe  Precision changes, r_/r8_.
  !        04-Apr-2006 J. de Kloe  added Logging module, 
  !                                removed temporary ascii outputfile
  !        11-Apr-2006 P. Poli     added use of RBC file in EE-CFI format
  !        12-Apr-2006 D. Tan      Switches use_ECF_AX and use_ECF_truncated.
  !        21-Apr-2006 D. Tan      Interface to AUX_MET EE-format
  !        28-Apr-2006 P. Poli     Pass RBCfilename to WriteL2Bfile
  !        02-May-2006 J. de Kloe  added Copy_JobOrderData_Items 
  !        12-May-2006 D. Tan      Null use of ParKind1 module
  !        23-May-2006 D. Tan,     Include L2B_AuxPar argument to subroutines
  !        22-Jun-2006 D. Tan      Prepare for matchup of L2B BRC and AMD DSR.
  !        03-Jul-2006 D. Tan      Bugfix to indexing of Raw_Profiles
  !        20-Jul-2006 J. de Kloe  big reshuffle of code to create a clear 
  !                                interface to the L2BP_primary subroutine 
  !                                and enable creating a dummy 
  !                                Find_Matching_AMD_Profile() routine
  !        09-Aug-2006 J. de Kloe  added more use of JobOrder and AuxPar items
  !                                and reorganised classification calls
  !        24-Jul-2006 D. Tan      Change workaround in Load_All_AMD_Profiles
  !        17-Aug-2006 P. Poli     Removed obsolete variables
  !        31-Aug-2006 D. Tan      Use HLOS_retrieval module
  !        08-Sep-2006 J. de Kloe  disabled a test print
  !        15-Sep-2006 J. de Kloe  moved copy routines for extinction and
  !                                backscatter into the Opt. Properties module,
  !                                added Mie hlos profile printing
  !        05-Oct-2006 J. de Kloe  added use of the WorkingDataStructure
  !        23-Oct-2006 D. Tan      Use of WorkingDataStructure for old
  !                                L2B-working data elements
  !        01-Nov-2006 J. de Kloe  implemented Find_Matching_AMD_Profile()
  !        10-Nov_2006 J. de Kloe  moved the Load_All_AMD_Profiles routine 
  !                                to readamddata.F90, and moved 
  !                                Copy_L1B_fields2WorkingArrays to 
  !                                working_datastructure.F90, and moved 
  !                                Copy_JobOrderData_Items to l2b_proc_settings
  !        10-Nov_2006 J. de Kloe  moved the Find_Matching_AMD_Profile()
  !                                routine into its own module in a new
  !                                directory named Match_AMD
  !        13-Nov-2006 J. de Kloe  renamed Format_L2B_Output to 
  !                                Format_and_Copy_WD_to_L2B_Outp and copying
  !                                now from the working data struct
  !        19-Feb-2007 J. de Kloe  added some lines to copy N_Obs_*_Actual
  !        17-Apr-2007 D. Tan      Remove obsolete routine from Use statement
  !        18-Apr-2007 D. Tan      Geoid in Copy_RawNWP_Prof_to_WorkingData
  !        24-Apr-2007 D. Tan      Remove obsolete use of AuxPreProc_ecmwf_module.
  !        24-Apr-2007 J. de Kloe  phase out the SummaryVars code
  !        03-May-2007 D. Tan      Simplification: Copy_AMD_to_WorkingData()
  !        29-May-2007 D. Tan      Move Copy_AMD_to_WorkingData() and
  !                                   subsidiary routines to auxiliary module.
  !        18-Jul-2007 D. Tan      Import aeolus_l2bp_setup and
  !                                aeolus_l2bp_unsetup from L2B_processor.F90
  !        27-Jul-2007 J. de Kloe  moved call InitLatLonRanges() from the
  !                                aeolus_l2bp_setup routine to the main loop
  !                                in L2B_processor.F90
  !                                Added Init_Headers=.false. in call to
  !                                Init_L2BC_DataStructure.
  !        30-Jul-2007 P. Poli     Make RBC dataflow explicit
  !  #]
  !  #[ modules used

  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.

  ! modules defining L2B algoritms

  ! a module to read the L1B xml/kvt/binary files
  USE ReadL1Bdata, only: InitReadL1BfileModule, ReadL1Bfile

  ! define types and functions for auxiliary data
  ! rename the profile_type, to prevent confusion with the other profile_type 
  ! defined in profileinterpolate.F90
  USE AuxiliaryModule, only: &
                             InitAuxiliaryModule, &
                             Copy_AMD_to_WorkingData

  USE AMD_DataStructure, only: AMD_DataType
  USE ReadAMDdata, only: ReadAMDfile, InitReadAMDfileModule
  USE RBC_DataStructure, only: RBC_DataType

  ! routines to classify the atmosphere into cloud/no_cloud etc.
  USE LiteDataModule, only: Fill_WorkingData_with_Lite_Data, &
                            AddDummyLatLonData
  USE OpticalProperties, only: InitOpticalProperties, &
                               CloseOpticalProperties, &
                               Match_Mie_And_Rayleigh_Bins, &
                               Calc_BackscatterRatio, &
                               Calc_Extinction
  ! routines to classify the atmosphere into cloud/no_cloud etc.
  USE Classification, only: InitClassification, CloseClassification, &
                            Classify
  USE Construct_Obs, only:  Print_Constructed_Obs, &
                            Print_Constr_Obs_Matched, &
                            Construct_Rayleigh_Obs, Construct_Mie_Obs
  USE HLOS_retrieval, only: determine_vcog, &
                            Process_Mie_Observations, &
                            Process_Rayleigh_Observations

  ! a routine to define the globally used L1B data struct
  USE L1B_DataStructure, only: L1B_DataType, Init_L1B_DataStructure, &
                               Delete_L1B_DataStructure, &
                               Empty_L1B_BinaryDatasets, &
                               Init_L1B_Working_Arrays, &
                               Delete_L1B_Working_Arrays, &
                               L1B_RayleighRangeGateType

  USE L2B_AuxPar_DataStructure, only: L2B_AuxPar_Type, &
                            Init_L2B_AuxPar, Delete_L2B_AuxPar, &
                            AMD_Matchup_Params_type, &
                            Matchup_Dummy, Matchup_Nearest_Neighbour

  ! a routine to define the globally used L2B data struct
  USE L2BC_DataStructure, only: L2BC_DataType, Init_L2BC_DataStructure, &
                                Delete_L2BC_DataStructure, &
                                L2B_ObsRangeGateType, &
                                L2B_MieRangeGateType, L2B_RayleighRangeGateType
  USE L2B_Rayleigh_MDS, only: Print_L2B_Rayleigh_hlos_profile
  USE L2B_Mie_MDS, only: Print_L2B_Mie_hlos_profile
  USE L2B_PCD_ADS, only: Init_L2B_PCD_ADS, L2B_AMD_Collocations_Type, &
                         L2B_AMD_Coll_OK, L2B_AMD_Coll_Failed
  USE L2B_Geoloc_ADS, only: Geolocation_Bin_type
  USE L2B_Proc_Settings, only: L2BP_Settings_type, &
                               Init_L2B_Proc_Settings, &
                               Delete_L2B_Proc_Settings, &
                               Set_Derived_L2B_Proc_Settings, &
                               Print_L2B_Proc_Settings, &
                               Get_JobOrderName_from_CmdLine, &
                               Get_Additional_Cmdline_Options, &
                               do_primary_processing, &
                               Print_L2B_Proc_Settings, &
                               Copy_JobOrderData_Items, &
                               Extinction_Needed, BackscatterRatio_Needed, &
                               MolExt_Method, PartExt_Method, &
                               use_dummy_lat_lon, use_lite_test_data
  USE Working_DataStructure, only: WorkingDataType, &
                      InitWorkingData, DeleteWorkingData, &
                      WD_MieObsRangeGateType  => MieObsRangeGateType, &
                      WD_RaylObsRangeGateType => RayleighObsRangeGateType, &
                      Copy_L1B_fields2WorkingArrays
  USE EE_CFI_Datatypes, only: IntAs, IntAuc, FAdoxy_to_IntAl, &
                              SetFAdoFull_or_Missing, DateTime2String, &
                              get_averaged_datetime, get_time_difference
  USE Meas_Map, only: Print_Meas_Map
  USE Match_AMD_Module, only: Find_Matching_AMD_Profile

  ! L2B output
  USE WriteL2BCdata, only: InitWriteL2BCfileModule
  USE ErrorHandler, only: no_error, error_programming, &
       error_writing_file, error_reading_file, &
       error_opening_file, error_allocate
  USE Screening_L1B_Data, only: Screen_L1B_Data

  ! Set up datastructures etc
  USE JobOrder_DataStructure, only: JobOrderData_type, Print_JobOrderData, &
                                    Init_JobOrderData, Delete_JobOrderData
  USE ReadJobOrderData, only: ReadJobOrderFile
  USE Read_L2B_AuxPar_data, only: InitRead_L2B_AuxPar_fileModule, &
                                  Read_L2B_AuxPar_file
  USE RayleighBrillouinProcessing, only: Load_Rayl_Brill_Tables, &
                                         Unload_Rayl_Brill_Tables

  ! support modules

  ! define the default integer and real to be used by the program
  USE Numerics, only: i_, r8_, i1_, i2_, i4_, i8_, &
                      missing_indicator_real, missing_real
  ! define some parameters for verbosity control
!  USE VerbosityControl, only: VerbosityError, VerbosityWarn, VerbosityReport
  ! define error parameters
  USE ErrorHandler, only: no_error, error_programming, error_allocate, &
                          error_writing_file, error_opening_file
  USE LunManager, only: get_lun, free_lun
  USE LatLon_Handling, only: get_midpoint, get_distance
  USE Logging, only: Init_Logging, logmsg, &
                     log_debug,log_info,log_progress,log_warn,log_error
  USE AeolusConstants, only: N_range_gates, N_Obs_Max_Mie, N_Obs_Max_Rayleigh

  !  #]
  !  #[ Variables

  implicit none

  ! this is no longer a parameter, but the actual value, read from the L1B file
  integer(i_) :: N_meas

  ! temporary, te be removed when the Lite tests are removed
  character(len=*), parameter :: filename_LiteTestData = "backscatterdata.dat"
  !  #]
contains
  !---------------------------------------------------------
  subroutine Init_Modules(L2BP_Settings,error_flag)
    !  #[ initialise the modules used by the program

    TYPE(L2BP_Settings_type), intent(in)  :: L2BP_Settings
    integer(i_),              intent(out) :: error_flag

    error_flag = no_error

    IF (trim(L2BP_Settings%LogFilename) .eq. "[undefined]") THEN
       call Init_Logging(L2BP_Settings%Stdout_Log_Level,&
                         L2BP_Settings%Stderr_Log_Level,error_flag)
       if (error_flag .ne. no_error) return
    ELSE
       call Init_Logging(L2BP_Settings%Stdout_Log_Level,&
                         L2BP_Settings%Stderr_Log_Level,error_flag,&
                         OptionalLogFile_in = L2BP_Settings%LogFilename)
       if (error_flag .ne. no_error) return
    END IF

    call InitAuxiliaryModule(error_flag)!,ChoosenVerbosity=VerbosityError)
    IF (error_flag .ne. no_error) return
    
    call InitReadAMDfileModule(error_flag)!,ChoosenVerbosity=VerbosityError)
    IF (error_flag .ne. no_error) return

    call InitClassification(&
              L2BP_Settings%L2B_AuxPar%Data%WVM_Params%Classification_Params, &
              error_flag)!,ChoosenVerbosity=VerbosityError)
    IF (error_flag .ne. no_error) return

    ! Initialize reading of L1B file (EE-format)
    call InitReadL1BfileModule(error_flag)!,ChoosenVerbosity=VerbosityReport)
    IF (error_flag .ne. no_error) return

    ! GJM
    call InitOpticalProperties(PartExt_Method, error_flag)!, &
!                               ChoosenVerbosity=VerbosityError)
    IF (error_flag .ne. no_error) return

    call InitWriteL2BCfileModule(error_flag)
    IF (error_flag .ne. no_error) return
    
  end subroutine Init_Modules

    !  #]
  subroutine Close_Modules()
    !  #[ close the modules used by the program

    !  free the memory allocated by this module
    call CloseClassification()

    call CloseOpticalProperties()
    
  end subroutine Close_Modules
    !  #]
  subroutine aeolus_l2bp_setup(filename_JobOrder, &
                               JobOrderData, L2BP_settings, &
                               RBC, &
                               error_flag, standalone_version)
    !  #[ set up of the following datastructures

    !       - JobOrder
    !       - L2BP_Settings, including L2B_AuxPar
    !       - RBC
    !       - CLM ! TODO
    !       - CAL ! TODO

    character(len=256),       intent(out) :: filename_JobOrder
    TYPE(JobOrderData_type),  intent(out) :: JobOrderData
    TYPE(L2BP_Settings_type), intent(out) :: L2BP_Settings
    TYPE(RBC_DataType),       intent(out) :: RBC
    integer(i_),              intent(out) :: error_flag
    logical, optional,        intent(in)  :: standalone_version

    ! local variables
    logical :: is_standalone_version
    integer(i_) :: Task_Number

    ! init
    error_flag = no_error

    is_standalone_version = .false.
    IF (present(standalone_version)) is_standalone_version = standalone_version

    !  #[ Set the default L2B Processor Settings

    call Init_L2B_Proc_Settings(L2BP_Settings,error_flag)
    IF (error_flag .ne.  no_error) return

    !  #]

    !  #[ read the JobOrder file

    filename_JobOrder='JobOrder.AeolusL2BP.xml' ! Default for subroutine version
    IF (is_standalone_version) THEN
       call Get_JobOrderName_from_CmdLine(filename_JobOrder,error_flag)
       IF (error_flag .ne.  no_error) return
    END IF

    print *,"Reading JobOrder file: ",trim(filename_JobOrder)
    ! initialise the JobOrder datastructure
    call Init_JobOrderData(JobOrderData)
    ! load the JobOrder file
    call ReadJobOrderFile(JobOrderData,filename_JobOrder,&
                          Task_Number,error_flag,workaround=.true.)
    IF (error_flag .ne. no_error) return

    call logmsg(log_progress,"Joborder file: "//&
         trim(filename_JobOrder)//" loaded")

    ! do a test print of these settings
    call Print_JobOrderData(JobOrderData,Task_Number,&
         "JobOrderData",error_flag)
    IF (error_flag .ne. no_error) return

    ! copy items from the JobOrderData to the variables in the
    ! L2B_Proc_Settings module, so the processor will use them
    call Copy_JobOrderData_Items(JobOrderData,L2BP_Settings,error_flag)
    IF (error_flag .ne. no_error) return

    !  #]

    !  #[ read the AuxPar file

    ! not needed. It is already called from within Init_L2B_Proc_Settings()
    !call Init_L2B_AuxPar(L2BP_Settings%L2B_AuxPar,error_flag)
    !IF (error_flag .ne. no_error) return

    ! load the L2BAuxPar input file
    call InitRead_L2B_AuxPar_fileModule(error_flag)
    IF (error_flag .ne. no_error) return

    call Read_L2B_AuxPar_file(L2BP_Settings%L2B_AuxPar, &
                              L2BP_Settings%L2BAuxPar_filename,error_flag)
    IF (error_flag .ne. no_error) return

    call logmsg(log_progress,"L2B_AuxPar file: "//&
                trim(L2BP_Settings%L2BAuxPar_filename)//" loaded")
    !  #]

    !  #[ cmdline options and derived settings
    IF (is_standalone_version) THEN
      call logmsg(log_progress,"Reading commandline options")
      ! remark: the commandline switches can be used to override
      !         the settings from the JobOrder and AuxPar files
      !         that have been read above.
      call Get_Additional_Cmdline_Options(L2BP_Settings,error_flag)
      IF (error_flag .ne.  no_error) return
    END IF

    call Set_Derived_L2B_Proc_Settings(L2BP_Settings,error_flag)
    IF (error_flag .ne. no_error) return

    !  #]

    ! print the settings defined in Set_L2B_Proc_Settings
    ! and any changed added to them by the command line options
    call Print_L2B_Proc_Settings(L2BP_Settings,"L2BP_Settings",error_flag)
    IF (error_flag .ne. no_error) return

    ! init all modules used by primary or preprocessing
    ! remind that this initialisation uses Stdout_Log_Level, Stderr_Log_Level
    ! and PartExt_Method as input so it must be called after determining 
    ! all settings.
    call Init_Modules(L2BP_Settings,error_flag)
    IF (error_flag .ne. no_error) return
  
    ! REMARK: only after the above call to Init_Modules the settings 
    !         Stdout_Log_Level, Stderr_Log_Level from the JobOrder file
    !         have been activated.
    !         Before this call the default values are used for any
    !         message passed to the logging system !
    !         (this is the reason that the log_debug demonstration can
    !          only be done after this point)

    ! a debug log message, intended to demonstrate that the L2BP 
    ! properly reacts to the log level defined in the JobOrder file
    call logmsg(log_debug,"JobOrder loaded and initialisation was successfull")

    IF (do_primary_processing) THEN
       !  #[ load RBC, CLM, CAL data files

       ! this routine loads the auxiliary data needed for primary processing
       ! i.e. the RBC, CLM and CAL data.

       !call logmsg(log_progress,"Loading EE-auxiliary files")

       ! Load RBC tables in memory (EE-format)
       call Load_Rayl_Brill_Tables(RBC,L2BP_Settings%RBCfilename,error_flag)
       IF (error_flag .ne. no_error) return

       call logmsg(log_progress,"RBC file: "//&
                   trim(L2BP_Settings%RBCfilename)//" loaded")

       ! TODO: load CLM AND CAL data

       !  #]
    END IF ! do_primary_processing

  end subroutine aeolus_l2bp_setup
    !  #]
  subroutine aeolus_l2bp_unsetup( &
                               JobOrderData, L2BP_settings, RBC)
    !  #[ un-setup, in reverse order, of the following datastructures

    !       - JobOrder
    !       - L2BP_Settings%L2B_AuxPar
    !       - RBC
    !       - CLM ! TODO
    !       - CAL ! TODO

    TYPE(JobOrderData_type),  intent(out) :: JobOrderData
    TYPE(L2BP_Settings_type), intent(out) :: L2BP_Settings
    TYPE(RBC_DataType),       intent(inout) :: RBC

    IF (do_primary_processing) THEN
       !  #[

       ! this routine unloads the auxiliary data needed for primary processing
       ! i.e. the RBC, CLM and CAL data.

       !call logmsg(log_progress,"Unloading EE-auxiliary files")

       ! TODO: unload CAL data

       ! TODO: unload CLM data

       ! Unload RBC tables in memory
       call Unload_Rayl_Brill_Tables(RBC)

       !  #]
    END IF ! do_primary_processing

    call Delete_L2B_Proc_Settings(L2BP_Settings)
    call Delete_JobOrderData(JobOrderData)

  end subroutine aeolus_l2bp_unsetup
    !  #]

  subroutine L2BP_preprocess(L1Bfilename,NWPmetadataFilename,error_flag)
    !  #[ 

    character(len=*), intent(in)  :: L1Bfilename
    character(len=*), intent(in)  :: NWPmetadataFilename
    integer(i_),      intent(out) :: error_flag

    ! local variables
    integer(i_) :: i
    integer(i_) :: fileunit_hdr
    integer(i_) :: fileunit_body
    character(len=19)  :: datetime_string
    character(len=256) :: NWPmetadataFilename_hdr
    character(len=256) :: NWPmetadataFilename_body

    ! a struct to hold the necessary input data for the processor
    TYPE(L1B_DataType) :: L1B

    ! init
    print *,"start of L2BP_preprocess ..."
    error_flag = no_error

    ! initialise the L1B datastructure, but do not yet allocate its 
    ! substructures, that is only possible after reading the L1B_SPH
    ! note that for preprocessing we don't need (yet) the L1B working-arrays
    ! so they are not allocated in this subroutine
    call Init_L1B_DataStructure(L1B, error_flag, &
                                use_binary_datasets = .false.,&
                                use_Geoloc_dataset  = .true.)
    IF (error_flag .ne. no_error) return

    call ReadL1Bfile(L1B, L1Bfilename, error_flag, ReadHeaders=.true.)
    IF (error_flag .ne. no_error) return

    ! extra safety check
    IF (trim(NWPmetadataFilename) .eq. "[undefined]") THEN
       !print *,"ERROR in L2BP_preprocess():"
       !print *,"no output filename was defined for NWP metadata !!!"
       error_flag = error_opening_file
       call logmsg(log_error,"L2BP_preprocess: "//&
            "no output filename was defined for NWP metadata")
       return
    END IF

    ! create the NWP metadata files
    NWPmetadataFilename_hdr  = trim(NWPmetadataFilename)//".hdr"
    NWPmetadataFilename_body = trim(NWPmetadataFilename)//".body"

    fileunit_hdr = get_lun()
    IF (fileunit_hdr .lt. 0) THEN
       !print *,"ERROR in L2BP_preprocess():"
       !print *,"no free fileunits seem available when trying to open"
       !print *,"outfile: ",trim(NWPmetadataFilename_hdr)
       error_flag = error_writing_file
       call logmsg(log_error,"L2BP_preprocess: "//&
            "no free fileunits seem available when trying to open"//&
            "outfile: "//trim(NWPmetadataFilename_hdr))
       return
    END IF 

    open(unit=fileunit_hdr,file=NWPmetadataFilename_hdr,status="replace",&
         action="write",form="FORMATTED",ERR=996)

    write(fileunit_hdr,'(a)',err=998) " #hdr"
    write(fileunit_hdr,'(a)',err=998) " "
    write(fileunit_hdr,'(a)',err=998) ' statid = "AEOLUS"'
    write(fileunit_hdr,'(a)',err=998) " stalt = NULL"
    write(fileunit_hdr,'(a)',err=998) " obstype = 6"
    write(fileunit_hdr,'(a)',err=998) " codetype = 187"
    write(fileunit_hdr,'(a)',err=998) " sensor = 666"
    write(fileunit_hdr,'(a)',err=998) " areatype = 2"
    write(fileunit_hdr,'(a)',err=998) " sat.len = 1"
    write(fileunit_hdr,'(a)',err=998) " "
    write(fileunit_hdr,'(a)',err=998) &
         "   date   time        lat           lon    body.len   seqno"

    fileunit_body = get_lun()
    IF (fileunit_body .lt. 0) THEN
       print *,"ERROR in L2BP_preprocess():"
       print *,"no free fileunits seem available when trying to open"
       print *,"outfile: ",trim(NWPmetadataFilename_body)
       error_flag = error_writing_file
       call logmsg(log_error,"L2BP_preprocess: "//&
            "no free fileunits seem available when trying to open"//&
            "outfile: "//trim(NWPmetadataFilename_body))
       return
    END IF

    open(unit=fileunit_body,file=NWPmetadataFilename_body,status="replace",&
         action="write",form="FORMATTED",ERR=997)
  
    write(fileunit_body,'(a)',err=999) " #body"
    write(fileunit_body,'(a)',err=999) " "
    write(fileunit_body,'(a)',err=999) " an_depar = NULL"
    write(fileunit_body,'(a)',err=999) " fg_depar = NULL"
    write(fileunit_body,'(a)',err=999) " fg_check_1 = NULL"
    write(fileunit_body,'(a)',err=999) " fg_check_2 = NULL"
    write(fileunit_body,'(a)',err=999) " "
    write(fileunit_body,'(a)',err=999) &
         " varno   obsvalue      aux_1      press   entryno"

    ! extra safety check
    IF (.not. associated(L1B%SPH%Geolocation_DSD)) THEN
       !print *,"ERROR in L2BP_preprocess():"
       !print *,"L1B%Geolocation_DSD seems not associated"
       error_flag = error_programming
       call logmsg(log_error,"L2BP_preprocess: "//&
            "L1B%Geolocation_DSD seems not associated")
       return
    END IF

    ! loop over the BRC's in this L1B file
    print *,"starting BRC loop"
    DO i = 1,L1B%SPH%Geolocation_DSD%nr_of_dataset_records
       print *,"Reading Geolocation for BRC: ",i
       ! read only the binary Geolocation data for this BRC
       call ReadL1Bfile(L1B, L1Bfilename, error_flag, &
                        Which_DSR=i, ReadGeoloc=.true.)
       IF (error_flag .ne. no_error) return

       ! write data to the NWP metadata file
       datetime_string = &
            DateTime2String(L1B%Geoloc_ADS%Obs_AOCS%obs_centroid_datetime)
       !print *,"datetime: ",datetime_string
       !stop 1

       !print *,&
       !     "lat = ",&
       !     1.e-6*L1B%Geoloc_ADS%Obs_Geoloc%lat_of_DEM_intersection,&
       !     " lon = ",&
       !     1.e-6*L1B%Geoloc_ADS%Obs_Geoloc%lon_of_DEM_intersection
       write(fileunit_hdr,'(a8,1x,a6,1x,2(f11.6,1x),i6,i6)',err=999) &
            datetime_string(1:8),datetime_string(10:15),&
            1.e-6*L1B%Geoloc_ADS%Obs_Geoloc%lat_of_DEM_intersection, &
            1.e-6*L1B%Geoloc_ADS%Obs_Geoloc%lon_of_DEM_intersection, &
            1,i
       write(fileunit_body,'(i6,1x,3(f10.1,1x),i6)',err=999) &
            187, 1., 90., 1.*i, i

       ! empty the datasets that were defined inside the call
       ! to ReadL1Bfile(), in this case the Geoloc_ADS only,
       ! to trigger the next call to ReadL1Bfile() to define it again
       ! This might be needed if for example the nr. of measurements
       ! varies in a file between the different BRC's (is this possible?)
       call Empty_L1B_BinaryDatasets(L1B)
    END DO

    ! close the NWP metadata files
    close(unit=fileunit_hdr)
    call free_lun(fileunit_hdr)
    close(unit=fileunit_body)
    call free_lun(fileunit_body)

    ! free allocated memory when done with the complete input file
    call Delete_L1B_DataStructure(L1B)

    print *,"end of L2BP_preprocess ..."

    return

996 error_flag = error_opening_file
    !print *,"ERROR could not open outputfile: ",&
    !     trim(NWPmetadataFilename_hdr)
    call logmsg(log_error,"L2BP_preprocess: "//&
         "could not open outputfile: "//trim(NWPmetadataFilename_hdr))
    return

997 error_flag = error_opening_file
    !print *,"ERROR could not open outputfile: ",&
    !     trim(NWPmetadataFilename_body)
    call logmsg(log_error,"L2BP_preprocess: "//&
         "could not open outputfile: "//trim(NWPmetadataFilename_body))
    return

998 error_flag = error_writing_file
    !print *,"ERROR could write to outputfile: ",&
    !     trim(NWPmetadataFilename_hdr)
    call logmsg(log_error,"L2BP_preprocess: "//&
         "could not write to outputfile: "//trim(NWPmetadataFilename_hdr))
    return

999 error_flag = error_writing_file
    !print *,"ERROR could write to outputfile: ",&
    !     trim(NWPmetadataFilename_body)
    call logmsg(log_error,"L2BP_preprocess: "//&
         "could not write to outputfile: "//trim(NWPmetadataFilename_body))
    return

  end subroutine L2BP_preprocess

    !  #]
  subroutine L2BP_primary(L1B_input,L2B,AMD,RBC,iBRC,L2B_Auxpar,error_flag)
    !  #[

    TYPE(L1B_DataType),               intent(in)     :: L1B_input
    TYPE(L2BC_DataType),              intent(out)    :: L2B
    TYPE(AMD_DataType), dimension(:), pointer        :: AMD
    TYPE(RBC_DataType),               intent(inout)  :: RBC
    integer(i_),                      intent(in)     :: iBRC
    TYPE(L2B_AuxPar_Type),            intent(in)     :: L2B_AuxPar ! input
    integer(i_),                      intent(out)    :: error_flag

    ! remark: L1B should become intent(in), but for the moment it holds
    ! also some working arrays, which need to be allocated/filled in here,
    ! so it is intent(inout) for the moment
    ! Paul Poli: change arg L1B to "intent(in) L1B_input" and make local copy below

    ! local variables

    integer(i_)        :: o
    integer(i_)        :: nr_Lite_BRCs_available
    integer(i_)        :: which_AMD_DSR
    
    ! Variables for handling of AMD_DataStructure
    logical     :: from_off_nadir_flag

    ! the local working datastructure to store temporary processing results
    TYPE(WorkingDataType) :: WorkingData

    ! the local copy of the L1B DS
    TYPE(L1B_DataType) :: L1B

    ! init
    print *,"start of L2BP_primary ..."
    error_flag = no_error

    ! make a local copy of the L1B DS so that it can be edited
    L1B = L1B_input

    N_meas = L1B%SPH%N_Meas_Max

    print *,"initialising L2B data structure"
    call Init_L2BC_DataStructure(L2B,N_meas, &
         N_Obs_Max_Mie, N_Obs_Max_Rayleigh, int(N_range_gates,i_), &
         error_flag,Init_Headers=.false.)
    IF (error_flag .ne. no_error) return

    print *,"initialising working arrays..."
    call Init_L1B_Working_Arrays(L1B, N_meas, int(N_range_gates,i_),error_flag)
    IF (error_flag .ne. no_error) return
    print *,"done initialising working arrays"
    print *,"N_meas = ",L1B%nr_of_measurements

    call InitWorkingData(WorkingData, int(N_range_gates,IntAs), &
         int(N_Meas,IntAs), int(N_Obs_Max_Mie,IntAs), &
         int(N_Obs_Max_Rayleigh,IntAs), error_flag)
    IF (error_flag .ne. no_error) return
    
    IF (use_lite_test_data) THEN
       ! Temporary read of Lite data to be able to do classification.       
       ! Fills in the working datastructs the rangegate definitions
       ! (alt_start, alt_end) and the obs_signal_level with Lite data
       ! also reads expected molecular backscatter which was produced
       ! by using a parametrised (climatological) profile
       call Fill_WorkingData_with_Lite_Data(WorkingData, &
            filename_LiteTestData, iBRC, nr_Lite_BRCs_available, error_flag)
       IF (error_flag .ne. no_error) return
    ELSE
       call Copy_L1B_fields2WorkingArrays(L1B,WorkingData)
    END IF

    IF (use_dummy_lat_lon) THEN
       ! overwrite in the working datastructs the lat-lon values 
       ! (to generate lat-lon values, in case they are not yet 
       !  available in the L1B-file, i.e. when using Lite data)
       call AddDummyLatLonData(WorkingData)
       ! remind that Copy_L1B_fields2WorkingArrays() also fills 
       ! these lat-lon fields
    END IF

    ! screen the L1B input data and write the results to the
    ! L2B%PCD_ADS datastructure in case any problems are found.
    ! also sets missing_indicators in the L1B datastructure
    ! for those elements that we use, and are missing according
    ! to the L1B%PCD_ADS
    call Screen_L1B_Data(L1B, WorkingData, L2B%PCD_ADS%L1B_Input_Screening, &
         L2B_AuxPar%Data%Screening_Params%L1B_Screening_Params,error_flag)
    IF (error_flag .ne. no_error) return

    !dt
    !print *,'dt: after readl1bfile: REALACC(6) ', &
    !     L1B%MieMeas(1)%RangeGate(5)%lat, L1B%MieMeas(1)%RangeGate(5)%lon,&
    !     ' ENDREALACC'
    !print *,'dt: geoloc_lat(1): ', &
    !     L1B%Geoloc_ADS%Meas_Geoloc(1)%lat_of_DEM_intersection
    !print *,'dt: geoloc_lon(1): ', &
    !     L1B%Geoloc_ADS%Meas_Geoloc(1)%lon_of_DEM_intersection
    !print *,'dt: useful_signal_A(1):  REALACC(6) ', &
    !     L1B%US_MDS%Meas_US(1)%Rayleigh(1)%Useful_Signal_Channel_A,&
    !     ' ENDREALACC'

    ! this sets the vcog altitudes halfway in the range-bins.
    ! which is used to determine the altitudes for the NWP preprocessing
    call determine_vcog(WorkingData, error_flag)
    IF (error_flag .ne. no_error) return
       
    ! do_matching to select the proper AMD struct
    ! remark: the result may be: which_AMD_DSR=-1 
    !         when no suitable profile was found !
    ! TODO: return logical parameter from_off_nadir_flag
    call Find_Matching_AMD_Profile(AMD,WorkingData,&
         L2B_AuxPar%Data%WVM_Params%AMD_Matchup_Params,&
         L2B%PCD_ADS%L2B_AMD_Screening%L2B_AMD_Collocations, &
         which_AMD_DSR, iBRC,error_flag)
    IF (error_flag .ne. no_error) return

    print *,"Selected AMD profile nr.: ",which_AMD_DSR
    if (which_AMD_DSR .gt. 0) then
       !  #[ Transfer from AMD to WorkingData - via interpolation

       from_off_nadir_flag = .true. ! TODO: get from Matchup output
       call Copy_AMD_to_WorkingData(from_off_nadir_flag, &
                                    AMD(which_AMD_DSR),&
                                            L1B,&
                                            WorkingData,error_flag)
       IF (error_flag .ne. no_error) return

       !  #]
    end if

    ! here a new routine to do vertical interpolation for all range
    ! gates of all measurements can be added
       
    call Match_Mie_And_Rayleigh_Bins(WorkingData, error_flag)
    IF (error_flag .ne. no_error) return

    ! new, to add: copy_Meas_Geoloc_L1B_to_L2B
    ! (filling L2B Obs Geoloc. is done inside ConstructObservations)

    ! to add: calc_exp_molecular_backscatter from NWP or climatological data

    ! compare Rayleigh result to NWP/Climatological profiles
    ! to obtain an estimate of the extinction
    IF (Extinction_Needed) THEN
       call Calc_Extinction(L1B, WorkingData, &
                            MolExt_Method, PartExt_Method,&
                            error_flag, use_lite_test_data,&
                            calibr_on_upper_bin = (.not.use_lite_test_data))
       IF (error_flag .ne. no_error) return
    END IF

    ! derive the backscatter ratio
    IF (BackscatterRatio_Needed) THEN
       call Calc_BackscatterRatio(L1B, WorkingData, error_flag,             &
            Method         = L2B_AuxPar%Data%WVM_Params%&
                                Optical_Properties_Params%ScatRatio_Method, &
            FallbackMethod = L2B_AuxPar%Data%WVM_Params%&
                                Optical_Properties_Params%ScatRatio_Method2  )
       IF (error_flag .ne. no_error) return
    END IF

    ! to add: Apply_Extinction_Correction() to Mie

    call Classify(WorkingData, &
                  L2B_AuxPar%Data%WVM_Params%Classification_Params, &
                  error_flag)
    IF (error_flag .ne. no_error) return
      
    ! General remark:
    ! the routines above, to calculate extinction, backscatterratio
    ! and to classify measurements may be replaced by the routines
    ! from the L2A algorithm when they become available

    print *,"calling: Construct_Rayleigh_Obs"
    call Construct_Rayleigh_Obs(WorkingData, L2B, error_flag)
    IF (error_flag .ne. no_error) return

    print *,"calling: Construct_Mie_Obs"
    call Construct_Mie_Obs(WorkingData, L2B, error_flag)
    IF (error_flag .ne. no_error) return

    ! to add: calculation of backscatter ratio on the observation level
    ! to be used as input for the Illiad scheme.
    ! -based on weighted average of signal levels?
    ! -or on weigted average of backscatter ratio's on measurement level ?

    call Process_Rayleigh_Observations(L1B, WorkingData, RBC, L2B, error_flag)
    IF (error_flag .ne. no_error) return
    call Process_Mie_Observations(L1B, WorkingData, L2B_AuxPar, &
                                  L2B, error_flag)
    IF (error_flag .ne. no_error) return
       
    ! TODO:
    ! I think the code would become more clear if we would add a
    ! little subroutine here named:   Format_L2B_Outputs()
    ! which should do some trivial conversions which we should not do
    ! in our algorithms, but which are required before writing to the
    ! outputfile. A good example is the conversion of the lat_cog,
    ! lat_start, lat_stop, lon_cog, lon_start, lon_stop, items. 
    ! Since I changed the Copy_L1B_fields2WorkingArrays() routine
    ! to convert the lat,lon from L1B to proper degrees, these items
    ! are also calculated now in degrees.
    ! Before writing the file these should be converted by the factor 1.e6
    ! again.
    ! A similar thing may be done with conversions from m->km, Pa->hPa, etc.
    ! We could also use this routine to copy items from the WorkingData
    ! structure into the L2B datastructure. JK. 03-Nov-2006
    ! Here is a first try of such a subroutine:
    call Format_and_Copy_WD_to_L2B_Outp(WorkingData,L2B,error_flag)
    IF (error_flag .ne. no_error) return

    ! copy N_Obs_Actual from Mie/Rayleigh datasets to other datasets

    ! this line replaces the one in Update_L2B_PCD_N_Obs_Actual routine
    L2B%PCD_ADS%N_Obs_Mie_Actual = L2B%Mie_MDS%N_Obs_Mie_Actual
    ! this line replaces the one in Update_L2B_Geoloc_N_Obs_Actual
    L2B%Geoloc_ADS%N_Obs_Mie_Actual = L2B%Mie_MDS%N_Obs_Mie_Actual
    ! this line replaces the one in Update_L2B_PCD_N_Obs_Actual() routine
    L2B%PCD_ADS%N_Obs_Rayleigh_Actual = L2B%Rayleigh_MDS%N_Obs_Rayleigh_Actual
    ! this line replaces the one in Update_L2B_Geoloc_N_Obs_Actual 
    L2B%Geoloc_ADS%N_Obs_Rayleigh_Actual = &
         L2B%Rayleigh_MDS%N_Obs_Rayleigh_Actual

    ! print classification counts for this BRC
    print *,"----"
    call Print_Constructed_Obs(L2B)
    ! improved version printing the same numbers
    print *,"----"
    call Print_Constr_Obs_Matched(WorkingData,L2B)
    print *,"----"
    
    ! print BackscatterRatio, Extinction and classification
    ! result for a single Measurement
    !call PrintBackscatterRatio(L1B,L2B,Meas_Nr=1)

    ! print the results for a single Measurement as test
    !call PrintClassificationResult(L1B,L2B,Meas_Nr=1)
    
    ! print the Map describing which measurement contributed
    ! to which observation for the Rayleigh channel
    print *,"Map of Rayleigh Observations:"
    call Print_Meas_Map(L2B%Rayleigh_MDS%Map_of_L1B_Measurements_Used)!,&
    !        prefix="DummyPrefix",PrintAsMap=.true.,PrintAll=.false.,&
    !        error_flag=error_flag)
    !IF (error_flag .ne. no_error) return

    ! print the Map describing which measurement contributed
    ! to which observation for the Rayleigh channel
    print *,"Map of Mie Observations:"
    call Print_Meas_Map(L2B%Mie_MDS%Map_of_L1B_Measurements_Used)!,&
    !        prefix="DummyPrefix",PrintAsMap=.true.,PrintAll=.false.,&
    !        error_flag=error_flag)
    !IF (error_flag .ne. no_error) return
       
    ! at this point a second and better(?) vcog determination
    ! can be done, using the extinction from the L2A code
    ! (extinction is now only available after calling the classify 
    !  code below)
    !
    ! then with these new vcog values
    ! the new routine to do vertical interpolation for all range
    ! gates of all measurements can be called again
    
    !print *,"=========== printing L2B%Rayleigh_MDS: =============="
    !call Print_L2B_Rayleigh_MDS(L2B%Rayleigh_MDS,error_flag,PrintAll=.false.)
    print *,"=========== printing hlos_profiles:    =============="
    do o=1,L2B%Rayleigh_MDS%N_Obs_Rayleigh_Actual
       print *,"hlos profile for rayleigh observation nr. ",o
       call Print_L2B_Rayleigh_hlos_profile(L2B%Rayleigh_MDS,&
                                            error_flag,Obs_Nr=o)
    end do
    do o=1,L2B%Mie_MDS%N_Obs_Mie_Actual
       print *,"hlos profile for mie observation nr. ",o
       call Print_L2B_Mie_hlos_profile(L2B%Mie_MDS,&
                                       error_flag,Obs_Nr=o)
    end do

    !------------------------------------------------------------
    ! done with the L2BP algorithm for this BRC
    ! clean up to enable handling the next BRC
    !------------------------------------------------------------

    call Delete_L1B_Working_Arrays(L1B)

    call DeleteWorkingData(WorkingData)


    print *,"end of L2BP_primary ..."

    return

  end subroutine L2BP_primary

    !  #]
  subroutine Format_and_Copy_WD_to_L2B_Outp(WorkingData,L2B,error_flag)
    !  #[
    TYPE(WorkingDataType), intent(in)    :: WorkingData ! input 
    TYPE(L2BC_DataType),   intent(inout) :: L2B         ! some items filled
    integer(i_),           intent(out)   :: error_flag  ! output

    ! local variable
    TYPE(WD_RaylObsRangeGateType), pointer :: WD_RaylObsRangeGate 
    TYPE(WD_MieObsRangeGateType),  pointer :: WD_MieObsRangeGate 
    TYPE(Geolocation_Bin_type),    pointer :: L2B_Geoloc_Bin
    integer(i_) :: o,r,Nr_Obs

    ! remark: N_range_gates = 24 is defined in many different
    !         places in our software. We probably need to clean this and
    !         define a single definition somewhere.
    !         Maybe support/aeolusconstants.F90 is appropriate?
    integer(i_), parameter :: nr_of_range_gates = 24

    error_flag = no_error

    Nr_Obs = L2B%Rayleigh_MDS%N_Obs_Rayleigh_Actual
    obs_type_loop1: DO o=1,Nr_Obs
       rangegateloop1: DO r=1, nr_of_range_gates
          !  #[
          ! point to this ObsRangeGate for shorter notation
          WD_RaylObsRangeGate => WorkingData%RayleighObs(o)%RangeGate(r)
       
          ! copy all obtained geolocation results to the Geoloc_ADS datastruct
          L2B_Geoloc_Bin=>L2B%Geoloc_ADS%Rayleigh_Geolocation(o)%Height_Bin(r)

          L2B_Geoloc_Bin%Latitude_Start   = & ! [10^-6 degrees]
               FAdoxy_to_IntAl( WD_RaylObsRangeGate%lat_start,scale=1.e6_r8_)
          L2B_Geoloc_Bin%Latitude_Stop    = & ! [10^-6 degrees]
               FAdoxy_to_IntAl( WD_RaylObsRangeGate%lat_stop, scale=1.e6_r8_)
          L2B_Geoloc_Bin%Latitude_COG     = & ! [10^-6 degrees]
               FAdoxy_to_IntAl( WD_RaylObsRangeGate%lat_cog,  scale=1.e6_r8_)
          L2B_Geoloc_Bin%Longitude_Start  = & ! [10^-6 degrees]
               FAdoxy_to_IntAl( WD_RaylObsRangeGate%lon_start,scale=1.e6_r8_)
          L2B_Geoloc_Bin%Longitude_Stop   = & ! [10^-6 degrees]
               FAdoxy_to_IntAl( WD_RaylObsRangeGate%lon_stop, scale=1.e6_r8_)
          L2B_Geoloc_Bin%Longitude_COG    = & ! [10^-6 degrees]
               FAdoxy_to_IntAl( WD_RaylObsRangeGate%lon_cog,  scale=1.e6_r8_)
          L2B_Geoloc_Bin%Altitude_Bottom  = & ! [m] above geoid
               FAdoxy_to_IntAl( WD_RaylObsRangeGate%alt_start )
          L2B_Geoloc_Bin%Altitude_Top     = & ! [m] above geoid
               FAdoxy_to_IntAl( WD_RaylObsRangeGate%alt_end   )
          L2B_Geoloc_Bin%Altitude_COG     = & ! [m] above geoid
               FAdoxy_to_IntAl( WD_RaylObsRangeGate%alt_cog   )
          !  #]
       end DO rangegateloop1
    end DO obs_type_loop1

    Nr_Obs = L2B%Mie_MDS%N_Obs_Mie_Actual
    obs_type_loop2: DO o=1,Nr_Obs
       rangegateloop2: DO r=1, nr_of_range_gates
          !  #[
          ! point to this ObsRangeGate for shorter notation
          WD_MieObsRangeGate => WorkingData%MieObs(o)%RangeGate(r)
       
          ! copy all obtained geolocation results to the Geoloc_ADS datastruct
          L2B_Geoloc_Bin=>L2B%Geoloc_ADS%Mie_Geolocation(o)%Height_Bin(r)

          L2B_Geoloc_Bin%Latitude_Start   = & ! [10^-6 degrees]
               FAdoxy_to_IntAl( WD_MieObsRangeGate%lat_start,scale=1.e6_r8_)
          L2B_Geoloc_Bin%Latitude_Stop    = & ! [10^-6 degrees]
               FAdoxy_to_IntAl( WD_MieObsRangeGate%lat_stop, scale=1.e6_r8_)
          L2B_Geoloc_Bin%Latitude_COG     = & ! [10^-6 degrees]
               FAdoxy_to_IntAl( WD_MieObsRangeGate%lat_cog,  scale=1.e6_r8_)
          L2B_Geoloc_Bin%Longitude_Start  = & ! [10^-6 degrees]
               FAdoxy_to_IntAl( WD_MieObsRangeGate%lon_start,scale=1.e6_r8_)
          L2B_Geoloc_Bin%Longitude_Stop   = & ! [10^-6 degrees]
               FAdoxy_to_IntAl( WD_MieObsRangeGate%lon_stop, scale=1.e6_r8_)
          L2B_Geoloc_Bin%Longitude_COG    = & ! [10^-6 degrees]
               FAdoxy_to_IntAl( WD_MieObsRangeGate%lon_cog,  scale=1.e6_r8_)
          L2B_Geoloc_Bin%Altitude_Bottom  = & ! [m] above geoid
               FAdoxy_to_IntAl( WD_MieObsRangeGate%alt_start )
          L2B_Geoloc_Bin%Altitude_Top     = & ! [m] above geoid
               FAdoxy_to_IntAl( WD_MieObsRangeGate%alt_end   )
          L2B_Geoloc_Bin%Altitude_COG     = & ! [m] above geoid
               FAdoxy_to_IntAl( WD_MieObsRangeGate%alt_cog   )
          !  #]
       end DO rangegateloop2
    end DO obs_type_loop2
  
  end subroutine Format_and_Copy_WD_to_L2B_Outp
    !  #]
  !---------------------------------------------------------
end module L2BP_module

  
