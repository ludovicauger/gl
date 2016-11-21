program L2B_processor
  !  #[ Description
  !        a first version of the L2B processor
  !        to be developed into the full L2B processor
  !     
  !     created 08-04-2005 by: J. de Kloe, KNMI, and David Tan, ECMWF
  !        
  ! Modifications:
  ! 03-May-2005 D. Tan,     introduce preprocessed met data
  ! 30-may-2005 J. de Kloe, split data in L1B, L2B and
  !                         included preprocessed met data in L2B
  ! 03-jun-2005 J. de Kloe, added loop on BRC's
  ! 26-jul-2005 J. de Kloe, split into primary/preproc/main parts
  ! 04-aug-2005 D. Tan,     pass NWPfilename to primary
  ! 06-oct-2005 D. Tan,     pass L1Bfilename to primary
  ! 16-nov-2005 J. de Kloe, added use of L2B_Proc_Settings module and
  !                         moved commandline option handling to it.
  ! 04-Apr-2006 J. de Kloe  added Logging module
  ! 11-Apr-2006 P. Poli     added use of RBC file in EE-CFI format
  ! 24-Apr-2006 J. de Kloe  added Read_L2B_AuxPar and Read_JobOrderFile
  ! 28-Apr-2006 J. de Kloe  added use of some JobOrder settings
  ! 12-May-2006 D. Tan      Null use of ParKind1 module
  ! 23-May-2006 D. Tan,     Include L2B_AuxPar argument to L2BP_primary
  ! 20-Jul-2006 J. de Kloe  big reshuffle of code to create a clear 
  !                         interface to the L2BP_primary subroutine by
  !                         moving all file handling into this main 
  !                         program. (this is also needed to interface
  !                         with the IFS/ODB system)
  ! 21-Jul-2006 D. Tan      Pass L1B+L2BAuxPar filenames to WriteL2Bfile
  ! 09-Aug-2006 J. de Kloe  changed so it requires use of the JobOrder
  !                         AuxPar files for input now.
  ! 31-Aug-2006 J. de Kloe  added log messages in case reading of 
  !                         JobOrder of AuxPar files failed
  ! 07-Sep-2006 J. de Kloe  Activated workaround in ReadJobOrderFile()
  ! 08-Sep-2006 J. de Kloe  Activated L2Bresultdir setting, and removed
  !                         unwanted exceptions that caused the 
  !                         program to continue in case no JobOrder 
  !                         file is present
  ! 25-Oct-2006 J. de Kloe  added call to WriteProductList
  ! 10-Nov-2006 J. de Kloe  adapted to some moved code blocks
  ! 15-Feb-2007 J. de Kloe  adapted to allow applying a timewindow
  !                         in the JobOrder.
  ! 01-Mar-2007 J. de Kloe  added a test call to trigger a log_debug msg
  ! 01-Mar-2007 J. de Kloe  removed use of SummaryVars
  ! 21-Mar-2007 J. de Kloe  added call to inspect_luns_at_program_end()
  ! 27-Mar-2007 J. de Kloe  rename Fill_L2B_SPH to Fill_L2BC_SPH, &
  !                         Fill_L2B_FH to Fill_L2BC_FH, and &
  !                         Fill_L2B_MPH to Fill_L2BC_MPH
  ! 13-Jun-2007 J. de Kloe  adapted to changed interface of the
  !                         WriteL2BCfile routine
  ! 18-Jul-2007 D. Tan      Move code to new 
  !                         routines aeolus_l2bp_setup and
  !                         aeolus_l2bp_unsetup in l2bp_module.F90
  ! 26-Jul-2007 J. de Kloe  adapted to handle multiple AMD input files
  !                         and to use the corresponding timeranges
  ! 30-Jul-2007 J. de Kloe  moved Fill_L2BC_FH outside the BRC loop and
  !                         added some code to save and retrieve the
  !                         datetime-range for the processed L1B data
  ! 30-Jul-2007 J. de Kloe  adapted the MPH filling code to enable use
  !                         of the filename based on the DateTimeRange
  !                         which can only be composed after all
  !                         L1B processing is done.
  ! 30-Jul-2007 P. Poli     Make RBC dataflow explicit
  ! 22-Aug-2007 P. Poli     Move matching and screening from
  !                         L2BP_primary to aeolus_l2bp_prepare_primary
  ! 03-Sep-2007 P. Poli     Introduced L1B_Headers and L2B_Headers
  !                         change L1B_DataType to L1B_BRC_DataType 
  !                         and L1B_HDR_DataType, change L2BC_DataType 
  !                         to L2BC_BRC_DataType and L2BC_HDR_DataType
  ! 10-Oct-2007 J. de Kloe  adapted aeolus_l2bp_fill_L2B_Headers to 
  !                         take into account the default header fields.
  ! 11-Oct-2007 J. de Kloe  added some counters to count how many BRC's
  !                         were and were not processed, for each AMD
  !                         input file, and in total.
  ! 19-Oct-2007 P. Poli    split AMD_DataType in two parts:
  !                        AMD_HDR_DataType and AMD_BRC_DataType
  ! 07-Dec-2007 D. Tan     Adapt to new FH/MPH interface
  ! 16-Jan-2008 J. de Kloe phase out integer kind i_
  ! 17-Jan-2008 J. de Kloe removed a last few 64bit incompatibilities
  ! 12-Mar-2008 J. de Kloe adapt to changed interface of DirectBinaryIO
  ! 11-Aug-2008 Tan/Poli   Optional args for 
  !                        aeolus_l2bp_import_one_[AMD/L1B]_BRC
  ! 27-Jan-2009 J. de Kloe moved the Close_Logging() routine to be at 
  !                        the bottom of the main program in
  !                        L2B_processor.F90
  !                        (but only in standalone mode)
  ! 23-Mar-2010 J. de Kloe changed handling of AuxCal and AuxClm
  !                        filenames
  ! 29-Jun-2010 J. de Kloe added little workaround in 
  !                        inspect_luns_at_program_end to prevent
  !                        unneeded warning on the logfile
  ! 08-Jul-2010 J. de Kloe changed again handling of AuxCal and AuxClm
  !                        filenames, and add a check to let the program
  !                        abort in case no input data is selected.
  ! 28-Mar-2011 J. de Kloe adapt to changed datasetdescriptor interface
  ! 27-May-2011 J. de Kloe add call to start_buffering_logmsgs
  ! 22-Jun-2011 J. de Kloe switch to use program_abort from the logging 
  !                        module in stead of from the error_handler module,
  !                        since the logging variant also makes sure all 
  !                        buffered log messages are flushed before aborting.
  ! 21-Jul-2011 J. de Kloe remove all code related to the preprocessing option,
  !                        read all L1B data in memory, in stead of 1 BRC at
  !                        a time
  ! 25-Aug-2011 J. de Kloe implemented grouping of L1B BRCs
  ! 01-Sep-2011 J. de Kloe a collection of small improvements on grouping,
  !                        warmup handling, lite data handling and more
  ! 01-Dec-2011 J. de Kloe adapted to workingdata changes
  ! 08-Dec-2011 J. de Kloe moved several code blocks around,
  !                        and simplified looping
  ! 04-Jan-2012 J. de Kloe adapted to workingdata changes
  ! 10-Jan-2012 J. de Kloe a last few fixes to let the code run again
  ! 11-Jan-2012 J. de Kloe move 'No BRCs where selected' test forward
  ! 26-Jan-2012 J. de Kloe adapted to workingdata changes
  ! 03-Feb-2012 J. de Kloe adapted to workingdata changes
  ! 07-Feb-2012 J. de Kloe reorder some test prints
  ! 12-Mar-2012 J. de Kloe fully adapted to new L2BC datastructure
  ! 20-Mar-2012 J. de Kloe added filling of the group id fields
  ! 22-Mar-2012 J. de Kloe remove some obsolete variables
  ! 14-Nov-2012 J. de Kloe remove unused use imports
  ! 06-Feb-2014 M. Rennie  Put meas map prints inside scientific_debug
  ! 11-Feb-2014 J. de Kloe make method types consistent
  ! 14-Feb-2014 M. Rennie  Call Classify,Select_And_Weigh_*_Meas once
  ! 14-Apr-2014 J. de Kloe phase out standalone_version variable
  ! 13-Nov-2014 M. Rennie  Put in proper AMD screening
  ! 08-Jun-2015 J. de Kloe disable AUXRBC start/stop datetime check
  !                        as required by AE-IPF-225.
  ! 24-Jun-2015 J. de kloe add 2 explicit hardcoded prints to have at least
  !                        some output in case the user uses loglevel ERROR.
  ! 02-Jul-2015 J. de Kloe add datetime selection using Max_Analysis_Time_Diff
  ! 19-Nov-2015 J. de Kloe change log levels as suggested by PDGS
  ! 21-Mar-2016 J. de Kloe change order of opticalProperties and
  !                        grouping algorithms
  ! 09-Jun-2016 J. de Kloe add some REALACC commands
  ! 22-Aug-2016 M. Rennie  Fix for Screen_AMD_Data
  !
  !  #]
  !  #[ modules used

  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L2BP_module, only: L2BP_primary, &
                         aeolus_l2bp_setup, &
                         aeolus_l2bp_import_L1B_Headers, &
                         aeolus_l2bp_import_one_L1B_BRC, &
                         aeolus_l2bp_import_AMD_Headers, &
                         aeolus_l2bp_import_one_AMD_BRC, &
                         aeolus_l2bp_prepare_primary, &
                         aeolus_l2bp_export_one_L1B_BRC, &
                         aeolus_l2bp_fill_L2B_Headers, &
                         aeolus_l2bp_export_L1B_Headers, &
                         aeolus_l2bp_export_L2B_Headers, &
                         aeolus_l2bp_export_L2B_data, &
                         aeolus_l2bp_export_AMD_Headers, &
                         aeolus_l2bp_export_one_AMD_BRC, &
                         aeolus_l2bp_unsetup, &
                         Format_and_Copy_WD_to_L2B_Outp, &
                         Copy_L1B_fields_to_WorkingData, &
                         Copy_L1B_Calib_to_WorkingData
  USE L2B_Proc_Settings, only: L2BP_Settings_type, &
                               Extinction_Needed, scientific_debug
                               !BackscatterRatio_Needed
  USE ReadAMDdata, only: Load_All_AMD_Profiles
  USE JobOrder_DataStructure, only: JobOrderData_type
  USE L2B_AuxPar_DataStructure, only: PartExt_Method_Iterative
  USE ReadL1Bdata, only: ReadL1Bfile
  USE L1B_DataStructure, only: L1B_HDR_DataType, L1B_BRC_DataType
  USE L2BC_DataStructure, only: L2BC_HDR_DataType, L2BC_BRC_DataType, &
       Init_L2BC_BRC_DataStructure, Allocate_L2BC_BRC_DataStructure, &
       Print_L2B_Mie_hlos_profile, Print_L2B_Rayleigh_hlos_profile

  USE WriteL2BCdata, only: WriteL2BCfile, WriteProductListL2BC
  USE AMD_DataStructure, only: AMD_HDR_DataType, &
                               AMD_BRC_DataType
  USE RBC_DataStructure, only: RBC_DataType
  USE Working_DataStructure, only: WorkingDataType, InitWorkingData, &
       AllocateMeasLevelData, AllocateAMDinputScreening, DeleteWorkingData, &
       AllocateMieGroupResults, AllocateRaylGroupResults, &
       DetermineLatLonDateTimeRanges, AsciiWriteWorkingData
       !PrintMieMeasurement
       !PrintWorkingData
  !USE L2B_Geoloc_ADS, only: Geolocation_Bin_type
  USE L2B_Meas_Map_ADS, only: AsciiWrite_2D_Meas_Map

  USE DataSetDescriptor, only: get_nr_of_dataset_records
  USE Classification, only: CloseClassification, Classify
  USE Select_And_Weigh_Measurements, only: Select_And_Weigh_Rayleigh_Meas,&
                                           Select_And_Weigh_Mie_Meas,&
                                           LogWrite_RayleighSelectionMap,&
                                           LogWrite_MieSelectionMap
  USE Construct_Obs, only: Print_Constr_Obs_Mie, Print_Constr_Obs_Rayleigh
  USE EE_CFI_DataTypes, only:  FAdoxy, & ! IntAuc, IntAus, IntAl,
       GetIntAus, GetIntAuc, CheckWithinTimeRange, DateTimeType, &
       missing_indicator_FAdoxy, get_time_difference, &
       Convert_KVT_to_Num_DateTime, DateTime2String, &
       maxlen_FAdoxy_full, SetFAdoFull_or_Missing
  USE BrcGrouping, only: meas_group_type, init_meas_grouping, &
       find_grouping_possibilities_Mie, find_grouping_possibilities_Ray, &
       !grouping_method_classic, grouping_method_advanced, &
       get_next_Mie_group, get_next_Rayleigh_group, &
       get_nr_of_defined_Mie_groups, get_nr_of_defined_Rayl_groups, &
       rewind_Mie_grouplist, rewind_Rayleigh_grouplist, &
       Mie_channel, Rayleigh_channel, &
       delete_group_definitions_Mie, delete_group_definitions_Rayl
  USE Screening_AMD_Data, only: Screen_AMD_Data
  USE Screening_L1B_Data, only: Screen_L1B_Data
  USE OpticalProperties, only: Calc_BackscatterRatio, &
                               Calc_Extinction, Calibration_FP_On_Upper_Bin, &
                               Match_Mie_And_Rayleigh_Bins
  ! support modules
  USE Logging, only: logmsg,log_debug,log_info,log_progress,log_warn,&
                     log_error, Close_Logging, UseOptionalLogFile, &
                     OptionalLogFileUnit, start_buffering_logmsgs, &
                     program_abort, catch_error
  USE ErrorHandler, only: no_error, error_no_data_selected,&
       error_allocate, error_reading_file, & !error_programming, &
       error_opening_file
  USE LunManager, only: inspect_luns_at_program_end, fileunit_stdout, &
       get_lun, free_lun
  USE AeolusConstants, only: signal_unused_file !, N_range_gates
  !  #]
  !  #[ Variables

  implicit none 

  ! local variables
  integer :: error_flag, iBRC, Num_BRC
  integer :: nr_of_AMD_profiles, AMD_profile_nr, AMD_file
  integer :: Num_BRC_processed
  integer :: Num_BRC_not_processed
  integer :: Num_BRC_processed_this_AMD_file
  integer :: Num_BRC_not_proc_this_AMD_file
  integer :: AllocStatus
  integer :: m, id
  integer :: rayl_group_nr, mie_group_nr
  integer :: first_BRC_to_process, last_BRC_to_process
  integer :: current_meas, imeas
  integer :: total_num_L1B_meas_to_process
  logical :: ProcessBRC, IsWithinTimeRange
  real(FAdoxy)       :: lat_start, lat_stop, lon_start, lon_stop
  character(len=256) :: filename_AuxClm
  character(len=256) :: filename_AuxCal
  !logical            :: AuxClmFileUsed
  !logical            :: AuxCalFileUsed
  real(FAdoxy) :: timediff_analysis_to_brc
  TYPE(DateTimeType):: Num_Fcst_Initial_Time
  character(len=maxlen_FAdoxy_full) :: str_value_FAdoxy
  
  ! variables needed for grouping
  type(meas_group_type), pointer :: meas_group_Mie
  type(meas_group_type), pointer :: meas_group_Rayleigh
  integer :: mie_group_count, nr_of_Mie_groups
  integer :: rayleigh_group_count, nr_of_Rayl_groups

  ! variables needed by optical properties calculations
  logical :: calibr_on_upper_bin
  ! this should be imported from the calibration datasets
  ! but for now calculate it in here
  real(FAdoxy) :: calibration_and_solid_angle

  ! a structure to hold the JobOrder settings
  TYPE(JobOrderData_type) :: JobOrderData
  character(len=256)      :: filename_JobOrder
  character(len=30)       :: iBRC_txt
  character(len=30)       :: NumBRC_txt
  character(len=30)       :: AMD_file_txt
  character(len=30)       :: group_count_txt
  character(len=30)       :: total_nmeas_txt
  type(DateTimeType)      :: DateTimeStart, DateTimeStop

  ! a structure to hold all processor settings
  TYPE(L2BP_Settings_type) :: L2BP_Settings
  ! a struct to hold the necessary input data for the processor
  TYPE(L1B_BRC_DataType), dimension(:), pointer :: L1B
  ! a struct to hold the necessary input data for the processor
  TYPE(L1B_HDR_DataType)      :: L1B_Headers
  ! a struct to hold all results from the processor
  TYPE(L2BC_BRC_DataType) :: L2B
  ! a struct to hold all header results from the processor
  TYPE(L2BC_HDR_DataType) :: L2B_Headers
  ! a struct to hold all NWP data
  TYPE(AMD_BRC_DataType), dimension(:), pointer :: AMD
  TYPE(AMD_HDR_DataType)      :: AMD_Headers
  ! a struct to hold all RBC data
  TYPE(RBC_DataType) :: RBC
  ! a struct to hold all WorkingData
  TYPE(WorkingDataType) :: WorkingData

  ! TODO: to be added later:
  ! a struct to hold all AuxClim data
  !TYPE(AuxClim_DataType) :: AuxClim
  ! a struct to hold all AuxCal data
  !TYPE(AuxCal_DataType) :: AuxCal

  logical :: open_fileunit_found
  character(len=256) :: lun_message

  integer :: NumMeasurements
  integer :: NumMieWindResults, NumRayleighWindResults
  integer :: NumMieProfiles, NumRayleighProfiles
  integer :: NumAMDprofiles
  integer :: NumMieGroups, NumRayleighGroups
  integer :: first_meas, last_meas

  integer :: WD_fileunit
  integer :: DSR_info(3)
  character(len=256) :: WorkingData_dumpfile
  logical :: WD_dump

  real(FAdoxy) :: FP_On_Upper_Bin_mean,FP_On_Upper_Bin_stdv
  !  #]
  !  #[ Main Program code

  ! 1.1 init
  error_flag = no_error
  nullify(L1B)
  nullify(AMD)

  ! tell the logging module to store all logging output, untill 
  ! we have loaded the JobOrder, and know which log messages should
  ! be reported and which should not ...
  call start_buffering_logmsgs()

  ! NOTE: the matching call to stop_buffering_logmsgs()
  ! is done inside the aeolus_l2bp_setup() subroutine below

  print *,"Starting L2B-Processor"
  call logmsg(log_progress,"Starting L2B-Processor")

  ! load global data (settings, RBC) into memory that remains
  ! constant for all processed L1B BRCs
  call aeolus_l2bp_setup(filename_JobOrder, &
                         JobOrderData, L2BP_settings, &
                         RBC, &
                         error_flag, standalone_version=.true.)
  IF (error_flag .ne.  no_error) THEN
     call logmsg(log_error,"aborted aeolus_l2bp_setup")
     call program_abort(error_flag,"aeolus_l2bp_setup")
  END IF

  call logmsg(log_progress,"Starting primary L2B processing")
  
  ! import L1B header information, and fill Num_BRC variable
  ! needs to be done only once, even if we loop over multiple AMD
  ! files inside the AMD_file_loop below.
  call aeolus_l2bp_import_L1B_Headers(L1B_Headers, Num_BRC, error_flag, &
       L1B_filename=L2BP_Settings%L1Bfile%name)
  IF (error_flag .ne. no_error) THEN
     call logmsg(log_error,"aborted aeolus_l2bp_import_L1B_Headers")
     call program_abort(error_flag,"aeolus_l2bp_import_L1B_Headers")
  END IF
  
  call logmsg(log_progress,"Headers from L1B file: "//&
       trim(L2BP_Settings%L1Bfile%name)//" loaded")

  Num_BRC_processed     = 0
  Num_BRC_not_processed = 0

  ! 2.0 loop on all the AMD files
  ! Note that for each NWP file a L2B product file will be generated.
  ! in case there is L1B data matching the datetime range requested
  ! by the JobOrder file
  AMD_file_loop: do AMD_file=1,L2BP_Settings%NumNWPfiles
     !  #[
     ! 2.1 prepare processing for AMD file number AMD_file: get L1B_Headers, 
     ! allocate L2B array, and read AMD data
     
     Num_BRC_processed_this_AMD_file = 0
     Num_BRC_not_proc_this_AMD_file  = 0

     ! initialise the WorkingData structure (substructures not yet allocated)
     call InitWorkingData(WorkingData)
     
     !  #[ load the current AMD file

     ! import AMD header information
     call aeolus_l2bp_import_AMD_Headers (AMD_Headers, &
          nr_of_AMD_profiles, error_flag, &
          AMD_filename=L2BP_Settings%NWPfile(AMD_file)%name,DSR_info=DSR_info)
     IF (error_flag .ne. no_error) THEN
        call logmsg(log_error,"aborted aeolus_l2bp_import_AMD_Headers")
        call program_abort(error_flag,"aeolus_l2bp_import_AMD_Headers")
     END IF

     ! allocate AMD structure array
     allocate (AMD(nr_of_AMD_profiles),stat=AllocStatus)
     IF (AllocStatus .ne. 0) THEN
        error_flag = error_allocate
        call logmsg(log_error,"L2B_processor: Allocation problem"//&
             " could not get memory to allocate: AMD(nr_of_AMD_profiles)")
        call program_abort(error_flag,"L2B_processor")
     END IF

     ! allocate room for AMD inputscreening results
     call AllocateAMDinputScreening(WorkingData,nr_of_AMD_profiles, &
                                    error_flag)

     ! import AMD BRC information
     amd_loop: DO AMD_profile_nr = 1, nr_of_AMD_profiles
        call aeolus_l2bp_import_one_AMD_BRC( &
                    AMD(AMD_profile_nr), &
                    error_flag, &
                    AMD_Headers=AMD_Headers, &
                    AMD_iBRC=AMD_profile_nr, &
                    AMD_filename = L2BP_Settings%NWPfile(AMD_file)%name)
        IF (error_flag .ne. no_error) THEN
           call logmsg(log_error,"aborted aeolus_l2bp_import_one_AMD_BRC")
           call program_abort(error_flag,"aeolus_l2bp_import_one_AMD_BRC")
        END IF

        ! screen the AMD input information
        call Screen_AMD_Data(AMD(AMD_profile_nr),AMD_Headers, &
             L2BP_Settings%L2B_AuxPar%Data%Screening_Params%L2B_AMD_Screening_Params, &
             WorkingData%AMD_InputScreening(AMD_profile_nr), &
             AMD_profile_nr, &
             DSR_info,error_flag)

        IF (error_flag .ne. no_error) THEN
           call logmsg(log_error,"aborted Screen_AMD_Data")
           call program_abort(error_flag,"Screen_AMD_Data")
        END IF

     ENDDO amd_loop

     call logmsg(log_progress,"AMD file: "//&
                 trim(L2BP_Settings%NWPfile(AMD_file)%name)//" loaded")

     !  #]
     
     ! allocate L1B structure array
     ! Num_BRC has been determined by aeolus_l2bp_import_L1B_Headers
     ! called outside the AMD_file_loop
     allocate(L1B(Num_BRC),stat=AllocStatus)
     IF (AllocStatus .ne. 0) THEN
        error_flag = error_allocate
        call logmsg(log_error,"L2B_processor: Allocation problem"//&
                    " could not get memory to allocate: L1B(Num_BRC)")
        call program_abort(error_flag,"L2B_processor")
     END IF

     ! import all L1B BRCs
     brc_loop_L1B_1: DO iBRC=1,Num_BRC
        !  #[
        write(iBRC_txt,*,err=999) iBRC
        call logmsg(log_debug,"loading L1B BRC nr.: "//&
                    trim(adjustl(iBRC_txt)))
        ! 2.2.1 get the instrument data for that particular BRC, 
        call aeolus_l2bp_import_one_L1B_BRC (L1B(iBRC), error_flag, &
                     L1B_Headers=L1B_Headers, iBRC=iBRC, &
                     L1B_filename=L2BP_Settings%L1Bfile%name)
        call catch_error(error_flag,"aeolus_l2bp_import_one_L1B_BRC")

        call logmsg(log_progress," loaded dsr "//trim(adjustl(iBRC_txt))//&
                    " from L1B file: "//trim(L2BP_Settings%L1Bfile%name))
        !  #]
     end DO brc_loop_L1B_1

     ! copy over some L1B calibration data to the WorkingData structure
     ! note that the L1B file always contains just a single Cal_ADS
     ! dataset, so use a hardcoded DSR of 1 here.
     call Copy_L1B_Calib_to_WorkingData(L1B(1),&
                      L2BP_Settings%L2B_AuxPar,WorkingData,error_flag)
     call catch_error(error_flag,"Copy_L1B_Calib_to_WorkingData")

     ! 2.2a loop over all BRCs to find which BRCs are within the
     !      timerange defined in the JobOrder file on the L1B, AMD, AuxPar, 
     !      AuxCal, AuxClim and AuxRBC input files.
     !      Only data within the timerange defined on all these input
     !      files should be processed.
     !      Currently the code checks on the start_of_obs_datetime.
     !      as defined in the L1B Geolocation ADS section.
     !      In addition also determine a total number of measurements
     !      for the range of selected BRCs for allocation purposes.

     first_BRC_to_process = 0
     last_BRC_to_process  = 0
     total_num_L1B_meas_to_process = 0
     
     brc_loop_L1B_2: DO iBRC=1,Num_BRC
        !  #[ 2.2.1 verify time matching for this L1B BRC
        ProcessBRC = .true.

        write(iBRC_txt,*,err=999) iBRC
        
        ! to enable using a timerange in the JobOrder to select
        ! only part of the L1B BRC's to be processed, the following
        ! checks have been added.
        
        !  #[ check the timerange used on the current L1B file
        call CheckWithinTimeRange( &
                L1B(iBRC)%Geoloc_ADS%start_of_obs_datetime, &
                L2BP_Settings%L1Bfile%start, L2BP_Settings%L1Bfile%stop, &
                IsWithinTimeRange, error_flag)
        IF (error_flag .ne. no_error) THEN
           call logmsg(log_error,"aborted L2BP_primary")
           call program_abort(error_flag,"L2B_processor_primary")
        END IF
        
        IF (.not. IsWithinTimeRange) THEN
           ProcessBRC = .false.
           call logmsg(log_warn, "Skipping L1B BRC nr.: "//&
                trim(adjustl(iBRC_txt))//&
                " because it is outside the timewindow"//&
                " requested on L1B file: "//trim(L2BP_Settings%L1Bfile%name))
        END IF
        !  #]
        
        !  #[ check the timerange used on the current AMD file
        call CheckWithinTimeRange(L1B(iBRC)%Geoloc_ADS%start_of_obs_datetime, &
                                  L2BP_Settings%NWPfile(AMD_file)%start, &
                                  L2BP_Settings%NWPfile(AMD_file)%stop, &
                                  IsWithinTimeRange, error_flag)
        IF (error_flag .ne. no_error) THEN
           call logmsg(log_error,"aborted L2BP_primary")
           call program_abort(error_flag,"L2B_processor_primary")
        END IF
        
        IF (.not. IsWithinTimeRange) THEN
           ProcessBRC = .false.
           call logmsg(log_warn, "Skipping L1B BRC nr.: "//&
                       trim(adjustl(iBRC_txt))//&
                       " because it is outside the timewindow"//&
                       " requested on AMD file: "//&
                       trim(L2BP_Settings%NWPfile(AMD_file)%name))
        END IF
        !  #]

        !  #[ check the timerange used on the current L2B_AuxPar file
        call CheckWithinTimeRange(L1B(iBRC)%Geoloc_ADS%start_of_obs_datetime, &
                                  L2BP_Settings%L2BAuxParfile%start, &
                                  L2BP_Settings%L2BAuxParfile%stop, &
                                  IsWithinTimeRange, error_flag)
        IF (error_flag .ne. no_error) THEN
           call logmsg(log_error,"aborted L2BP_primary")
           call program_abort(error_flag,"L2B_processor_primary")
        END IF
        
        IF (.not. IsWithinTimeRange) THEN
           ProcessBRC = .false.
           call logmsg(log_warn, "Skipping L1B BRC nr.: "//&
                       trim(adjustl(iBRC_txt))//&
                       " because it is outside the timewindow"//&
                       " requested on L2B AuxPar file: "//&
                       trim(L2BP_Settings%L2BAuxParfile%name))
        END IF
        !  #]

        !  #[ x check the timerange used on the current RBC file
        !call CheckWithinTimeRange(L1B(iBRC)%Geoloc_ADS%start_of_obs_datetime, &
        !                          L2BP_Settings%RBCfile%start, &
        !                          L2BP_Settings%RBCfile%stop, &
        !                          IsWithinTimeRange, error_flag)
        !IF (error_flag .ne. no_error) THEN
        !   call logmsg(log_error,"aborted L2BP_primary")
        !   call program_abort(error_flag,"L2B_processor_primary")
        !END IF
        !
        !IF (.not. IsWithinTimeRange) THEN
        !   ProcessBRC = .false.
        !   call logmsg(log_warn, "Skipping L1B BRC nr.: "//&
        !               trim(adjustl(iBRC_txt))//&
        !               " because it is outside the timewindow"//&
        !               " requested on RBC file: "//&
        !               trim(L2BP_Settings%RBCfile%name))
        !END IF
        !  #]

        !  #[ x check the timerange used on the current AuxClm file
        !call CheckWithinTimeRange(L1B(iBRC)%Geoloc_ADS%start_of_obs_datetime, &
        !                          L2BP_Settings%AuxClmfile%start, &
        !                          L2BP_Settings%AuxClmfile%stop, &
        !                          IsWithinTimeRange, error_flag)
        !IF (error_flag .ne. no_error) THEN
        !   call logmsg(log_error,"aborted L2BP_primary")
        !   call program_abort(error_flag,"L2B_processor_primary")
        !END IF
        !
        !IF (.not. IsWithinTimeRange) THEN
        !   ProcessBRC = .false.
        !   call logmsg(log_warn, "Skipping L1B BRC nr.: "//&
        !               trim(adjustl(iBRC_txt))//&
        !               " because it is outside the timewindow"//&
        !               " requested on AuxClm file: "//&
        !               trim(L2BP_Settings%AuxClmfile%name))
        !END IF
        !  #]

        !  #[ x check the timerange used on the current AuxCal file
        !call CheckWithinTimeRange(L1B(iBRC)%Geoloc_ADS%start_of_obs_datetime, &
        !                          L2BP_Settings%AuxCalfile%start, &
        !                          L2BP_Settings%AuxCalfile%stop, &
        !                          IsWithinTimeRange, error_flag)
        !IF (error_flag .ne. no_error) THEN
        !   call logmsg(log_error,"aborted L2BP_primary")
        !   call program_abort(error_flag,"L2B_processor_primary")
        !END IF
        !
        !IF (.not. IsWithinTimeRange) THEN
        !   ProcessBRC = .false.
        !   call logmsg(log_warn,"Skipping L1B BRC nr.: "//&
        !               trim(adjustl(iBRC_txt))//&
        !               " because it is outside the timewindow"//&
        !               " requested on AuxCal file: "//&
        !               trim(L2BP_Settings%AuxCalfile%name))
        !END IF
        !  #]

        ! TODO:
        ! activate the timerange checks on the AuxClm, AuxCal
        ! input files as soon as we start using them.
        
        !  #[ analysis datetime check
        ! if active, make sure we do not use AUX_MET data
        ! with forecast datetime later than 12 hours after analysis time
        ! Usually for the ECMWF model we have new forecasts every 12 hours
        ! so AnalysisThreshold will be 12 hours

        if (L2BP_Settings%L2B_AuxPar%Data%WVM_Params%&
             AMD_Matchup_Params%Max_Analysis_Time_Diff .gt. 0) then
           Num_Fcst_Initial_Time = &
                Convert_KVT_to_Num_DateTime(AMD_Headers%SPH%Fcst_Initial_Time)
           
           ! get the time difference in seconds
           timediff_analysis_to_brc = &
                get_time_difference(Num_Fcst_Initial_Time,&
                             L1B(iBRC)%Geoloc_ADS%start_of_obs_datetime)
           
           ! a sanity check
           if (timediff_analysis_to_brc .lt. 0) then
              ProcessBRC = .false.
              call logmsg(log_warn, 'Skipping L1B BRC nr.: '//&
                   trim(adjustl(iBRC_txt))//&
                   " because it was sensed before the analysis time "//&
                   "of the model run used for the current AUX_MET file. "//&
                   "L1B("//trim(adjustl(iBRC_txt))//&
                   ")%Geoloc_ADS%start_of_obs_datetime = "//&
                   DateTime2String(L1B(iBRC)%Geoloc_ADS%start_of_obs_datetime,&
                                   sep_date='-',sep_time=':')//&
                   " AMD_Headers%SPH%Fcst_Initial_Time = "//&
                   DateTime2String(Num_Fcst_Initial_Time,&
                                   sep_date='-',sep_time=':'))

              call SetFAdoFull_or_Missing(timediff_analysis_to_brc, &
                                          str_value_FAdoxy, error_flag)
              if (error_flag .ne. no_error) &
                   call program_abort(error_flag,"main()")
              
              call logmsg(log_debug,"timediff_analysis_to_brc = "//&
                   trim(adjustl(str_value_FAdoxy))//' [s]')

              !AMD(0001)%Geoloc_ADS_off_nadir%DateTime
              !AMD(0001)%Geoloc_ADS_nadir%DateTime
           end if
           
           ! the actual analysis check
           if ( timediff_analysis_to_brc .gt. &
                L2BP_Settings%L2B_AuxPar%Data%WVM_Params%&
                AMD_Matchup_Params%Max_Analysis_Time_Diff) then
              ProcessBRC = .false.
              call logmsg(log_warn, "Skipping L1B BRC nr.: "//&
                   trim(adjustl(iBRC_txt))//&
                   " because the distance to the model analysis is "//&
                   "too large for the current AUX_MET file. "//&
                   "L1B("//trim(adjustl(iBRC_txt))//&
                   ")%Geoloc_ADS%start_of_obs_datetime = "//&
                   DateTime2String(L1B(iBRC)%Geoloc_ADS%start_of_obs_datetime,&
                                   sep_date='-',sep_time=':')//&
                   " AMD_Headers%SPH%Fcst_Initial_Time = "//&
                   DateTime2String(Num_Fcst_Initial_Time,&
                   sep_date='-',sep_time=':'))

              call SetFAdoFull_or_Missing(timediff_analysis_to_brc, &
                                          str_value_FAdoxy, error_flag)
              if (error_flag .ne. no_error) &
                   call program_abort(error_flag,"main()")

              call logmsg(log_debug,"timediff_analysis_to_brc = "//&
                   trim(adjustl(str_value_FAdoxy))//' [s]')

           end if
        end if
        !  #]
        
        write(iBRC_txt,*,err=999) iBRC
        count_brcs: IF (ProcessBRC) THEN
           ! remember the first BRC to be processed
           if (first_BRC_to_process .eq. 0) &
                first_BRC_to_process = iBRC

           ! remember the last BRC to be processed
           last_BRC_to_process = iBRC

           call logmsg(log_progress,"Selected "//&
                       "L1B BRC nr.: "//trim(adjustl(iBRC_txt))//&
                       " for processing based on its datetime stamp")

           ! count how many L1B measurements are to be processed
           ! for this AMD file
           total_num_L1B_meas_to_process = &
                total_num_L1B_meas_to_process + L1B(iBRC)%PCD_ADS%nmeas

           ! increment the counter of L1B BRCs to be processed 
           ! for this AMD file
           Num_BRC_processed_this_AMD_file = &
                Num_BRC_processed_this_AMD_file + 1
        ELSE

           call logmsg(log_progress,"Discarded "//&
                       "L1B BRC nr.: "//trim(adjustl(iBRC_txt))//&
                       " for processing based on its datetime stamp")
           Num_BRC_not_proc_this_AMD_file = &
                Num_BRC_not_proc_this_AMD_file + 1
        END IF count_brcs
        !  #]
     END DO brc_loop_L1B_2

     ! check if we process anything at all, and make sure the processor
     ! terminates and writes no product file in this case.
     ! This was agreed with C. Caspar, see his email dated 27-May-2010,
     ! titled "AI18.1 from L2B PM #18".
     if ( (first_BRC_to_process .eq. 0) .and. &
          (last_BRC_to_process  .eq. 0)       ) then
        call logmsg(log_error,"No BRCs where selected for processing, "//&
             "therefore no level 2B product was generated. Please look at "//&
             "the time intervals defined on the L1B and AUX_MET input files "//&
             "in the current JobOrder file to find out what went wrong.")
        call program_abort(error_no_data_selected,"main()")
     end if

     ! convert AMD counter to text
     write(AMD_file_txt,*,err=994) AMD_file

     ! convert BRC first/last counters to text
     write(iBRC_txt,*,err=999) first_BRC_to_process
     call logmsg(log_progress, "AMD file: "//trim(adjustl(AMD_file_txt))//&
          ' first L1B BRC to process: '//trim(adjustl(iBRC_txt)))
     write(iBRC_txt,*,err=999) last_BRC_to_process
     call logmsg(log_progress, "AMD file: "//trim(adjustl(AMD_file_txt))//&
          ' last L1B BRC to process: '//trim(adjustl(iBRC_txt)))

     ! convert total nmeas to text
     write(total_nmeas_txt,*,err=992) total_num_L1B_meas_to_process
     call logmsg(log_progress, "AMD file: "//trim(adjustl(AMD_file_txt))//&
          " total number of L1B measurements to process: "//&
          trim(adjustl(total_nmeas_txt)))

     ! allocate room for measurement information in our working data structure
     call logmsg(log_info,"initialising working arrays on meas. level ...")
     call AllocateMeasLevelData(WorkingData, total_num_L1B_meas_to_process, &
                                error_flag)
     call catch_error(error_flag,"AllocateMeasLevelData")

     ! screen and copy all needed L1B information 
     ! over to the working data structure
     call logmsg(log_info,"Screen and fill L1B fields in working arrays...")
     current_meas = 0
     brc_loop_L1B_3: DO iBRC=first_BRC_to_process,last_BRC_to_process
        !  #[
        meas_loop: DO imeas = 1, L1B(iBRC)%PCD_ADS%nmeas

           ! accumulating counter over all BRCs to be processed
           current_meas = current_meas+1

           ! store group properties
           WorkingData%Meas_Level_Data(current_meas)%&
                Which_L1B_BRC                       = iBRC
           WorkingData%Meas_Level_Data(current_meas)%&
                Which_L1B_Meas_within_this_BRC      = imeas

           ! screen the L1B input data and write the results to the
           ! L2B%PCD_ADS datastructure in case any problems are found.
           ! also sets missing_indicators in the L1B datastructure
           ! for those elements that we use, and are missing according
           ! to the L1B%PCD_ADS
           call Screen_L1B_Data(L1B, WorkingData, current_meas, &
                L2BP_Settings%L2B_AuxPar%Data%&
                Screening_Params%L1B_Screening_Params,&
                error_flag)
           call catch_error(error_flag,"Screen_L1B_Data")

           call Copy_L1B_fields_to_WorkingData(&
                     L1B(iBRC), & ! source
                     WorkingData%Meas_Level_Data(current_meas),& ! destination
                     imeas, error_flag) 
           call catch_error(error_flag,"Copy_L1B_fields_to_WorkingData")

        END DO meas_loop
        !  #]
     END DO brc_loop_L1B_3

     ! 2.2.3 clear L1B data from memory
     brc_loop_L1B_4: DO iBRC=1,Num_BRC        
        !  #[
        ! possibly export L1B, and free up memory
        call aeolus_l2bp_export_one_L1B_BRC(L1B(iBRC), error_flag)
        call catch_error(error_flag,"aeolus_l2bp_export_one_L1B_BRC")
        !  #]
     END DO brc_loop_L1B_4
     deallocate(L1B)

     ! the matchup needs to be done before the extinction and backscatter
     ! steps, since copying over these results from Mie to Rayleigh
     ! channel depends on the bin matchup information
     meas_loop1: DO m=1,size(WorkingData%Meas_Level_Data)
        call Match_Mie_And_Rayleigh_Bins(WorkingData, m, error_flag)
        call catch_error(error_flag,"Match_Mie_And_Rayleigh_Bins")
     end DO meas_loop1

     ! 2.2b construct the BRC grouping
     !      (in case the classic grouping method is used, each
     !       group will be equivalent to a single BRC)
     ! NOTE: the new optical properties code determines some
     ! calibration values on the upper bin for each rayleigh group,
     ! so grouping must be done before calling the opt. properties code
     call init_meas_grouping(&
          L2BP_Settings%L2B_AuxPar%Data%WVM_Params%brc_grouping_params,&
          error_flag)
     call catch_error(error_flag,"init_meas_grouping")

     call find_grouping_possibilities_Mie(WorkingData, error_flag)
     call catch_error(error_flag,"find_grouping_possibilities_Mie")

     call find_grouping_possibilities_Ray(WorkingData, error_flag)
     call catch_error(error_flag,"find_grouping_possibilities_Rayl")

     nr_of_Mie_groups  = get_nr_of_defined_Mie_groups()
     nr_of_Rayl_groups = get_nr_of_defined_Rayl_groups()

     call AllocateMieGroupResults(WorkingData, nr_of_Mie_groups, error_flag)
     call catch_error(error_flag,"AllocateMieGroupResults")

     call AllocateRaylGroupResults(WorkingData, nr_of_Rayl_groups, error_flag)
     call catch_error(error_flag,"AllocateRaylGroupResults")

     ! copy group definitions to the WorkingData structure
     mie_group_count = 0
     call get_next_Mie_group(meas_group_Mie)
     mie_group_loop_1: do while (associated(meas_group_Mie))
        !  #[
        mie_group_count = mie_group_count+1

        id = WorkingData%last_used_mie_group_result_id
        id = id+1
        WorkingData%last_used_mie_group_result_id = id

        WorkingData%Mie_Group_Results(mie_group_count)%group_result_id = id
        WorkingData%Mie_Group_Results(mie_group_count)%first_Meas = &
             meas_group_Mie%first_Meas
        WorkingData%Mie_Group_Results(mie_group_count)%last_Meas = &
             meas_group_Mie%last_Meas

        WorkingData%Mie_Group_Results(mie_group_count)%&
             reason_to_end_this_group = &
             meas_group_Mie%reason_to_end_this_group
        WorkingData%Mie_Group_Results(mie_group_count)%&
             rangebin_causing_group_to_end = &
             meas_group_Mie%rangebin_causing_group_to_end

        call get_next_Mie_group(meas_group_Mie)
        !  #]
     end do mie_group_loop_1

     rayleigh_group_count = 0
     call get_next_Rayleigh_group(meas_group_Rayleigh)
     rayleigh_group_loop_1: do while (associated(meas_group_Rayleigh))
        !  #[
        rayleigh_group_count = rayleigh_group_count+1

        id = WorkingData%last_used_rayl_group_result_id
        id = id+1
        WorkingData%last_used_rayl_group_result_id = id

        WorkingData%Rayleigh_Group_Results(rayleigh_group_count)%&
             group_result_id = id
        WorkingData%Rayleigh_Group_Results(rayleigh_group_count)%first_Meas = &
             meas_group_Rayleigh%first_Meas
        WorkingData%Rayleigh_Group_Results(rayleigh_group_count)%last_Meas = &
             meas_group_Rayleigh%last_Meas

        WorkingData%Rayleigh_Group_Results(rayleigh_group_count)%&
             reason_to_end_this_group = &
             meas_group_Rayleigh%reason_to_end_this_group
        WorkingData%Rayleigh_Group_Results(rayleigh_group_count)%&
             rangebin_causing_group_to_end = &
             meas_group_Rayleigh%rangebin_causing_group_to_end
        
        call get_next_Rayleigh_group(meas_group_Rayleigh)
        !  #]
     end do rayleigh_group_loop_1

     ! Prepare the processing:
     ! ==>determine vcog
     ! ==>collocate L1B measurements to AMD profile
     ! ==>copy interpolated AMD data to working data
     ! NOTE: this prepare steps needs to run before the optical
     ! properties code, to ansure the AUX_MET data is in place
     call aeolus_l2bp_prepare_primary(AMD, L2BP_Settings%L2B_AuxPar, &
                                      WorkingData, error_flag)
     call catch_error(error_flag,"aeolus_l2bp_prepare_primary")

     
     ! to add: calc_exp_molecular_backscatter from NWP or climatological data
     
     ! compare Rayleigh result to NWP/Climatological profiles
     ! to obtain an estimate of the extinction
     IF (Extinction_Needed) THEN
        !  #[
        ! note: Calibration_FP_On_Upper_Bin currently accumulates the
        ! upper rangebin data over a full BRC to estimate the FP calibration
        ! so extracting the meas loop from this one probably needs some 
        ! special care.

        ! this was optional for Calc_Extinction_Old
        ! but is required for Calc_Extinction_Iterative
        ! Just hardcode it to true for now.
        calibr_on_upper_bin = .true.
        
        ! ====  1.  FP calibration on upper bin
        calibration_and_solid_angle = missing_indicator_FAdoxy
        IF (calibr_on_upper_bin) THEN
           IF (int(L2BP_Settings%L2B_AuxPar%Data%WVM_Params%&
                Optical_Properties_Params%PartExt_Method) .eq. &
                PartExt_Method_Iterative)  THEN

              ! loop over Rayleigh groups and do the upper bin calibration
              do rayl_group_nr=1,WorkingData%nr_of_Rayleigh_groups
                 ! the upper bin calibration looks at all measurements
                 ! in a given Rayleigh group
                 first_meas = WorkingData%Rayleigh_Group_Results(rayl_group_nr)%first_Meas
                 last_meas  = WorkingData%Rayleigh_Group_Results(rayl_group_nr)%last_Meas
                 call Calibration_FP_On_Upper_Bin( &
                      WorkingData, first_meas, last_meas, &
                      L2BP_Settings%L2B_AuxPar%Data%WVM_Params%&
                      Optical_Properties_Params%MolExt_Method,&
                      calibration_and_solid_angle, &
                      FP_On_Upper_Bin_mean,FP_On_Upper_Bin_stdv, &
                      error_flag)
                 call catch_error(error_flag,"Calibration_FP_On_Upper_Bin")

                 ! store the result
                 WorkingData%Rayleigh_Group_Results(rayl_group_nr)%&
                      calibration_and_solid_angle = calibration_and_solid_angle
                 WorkingData%Rayleigh_Group_Results(rayl_group_nr)%&
                      FP_On_Upper_Bin_mean = FP_On_Upper_Bin_mean
                 WorkingData%Rayleigh_Group_Results(rayl_group_nr)%&
                      FP_On_Upper_Bin_stdv = FP_On_Upper_Bin_stdv
                 print *,'---'
                 print *,'Result for Rayleigh group: ', rayl_group_nr
                 print *,"REALACC(12)"
                 print *,'calibration_and_solid_angle = ', &
                      calibration_and_solid_angle
                 print *,'FP_On_Upper_Bin_mean = ', FP_On_Upper_Bin_mean
                 print *,'FP_On_Upper_Bin_stdv = ', FP_On_Upper_Bin_stdv
                 print *,"ENDREALACC"

                 meas_loop2: DO m=first_meas, last_meas
                    call Calc_Extinction(WorkingData, m, &
                         L2BP_Settings%L2B_AuxPar%Data%WVM_Params%&
                            Optical_Properties_Params%MolExt_Method,&
                         L2BP_Settings%L2B_AuxPar%Data%WVM_Params%&
                            Optical_Properties_Params%PartExt_Method,&
                         error_flag, &
                         calibr_on_upper_bin, calibration_and_solid_angle)
                    call catch_error(error_flag,"Calc_Extinction")

                 END DO meas_loop2

              end do
           END IF
        ELSE ! no calibration on upper bin
           ! this should be copied from the instrument calibration
           ! but set it to 1 for now
           calibration_and_solid_angle = 1._FAdoxy
           !print *,"JK: calibration placeholder for: ",&
           !     "calibration_and_solid_angle"
        END IF

        ! possible improvement:
        ! with the just derived extinction information a better vcog 
        ! determination can be done.
        ! note that determine_vcog is only called inside
        ! aeolus_l2bp_prepare_primary called below.
        ! (with these new vcog values we could redefine the p,T
        !  values for all range gates of all measurements
        !  as stored in the WorkingData structure.)
        
        !  #]
     END IF
     
     !IF (BackscatterRatio_Needed) THEN
     !  #[ derive the backscatter ratio
     
     ! NOTE (JK, 06-Dec-2007)
     ! We allways need scattering_ratio for Rayleigh processing,
     ! so not calculating it is not an option.
     ! TODO: Therefore the BackscatterRatio_Needed switch may be either
     ! phased out, or we need to split it, one switch for calculating
     ! scattering_ratio for calibration (that one might be switched off), 
     ! and another switch for calculating scattering_ratio for Rayleigh 
     ! processing (has to be done always). But then they may come
     ! from different sources, and must be stored in different variables,
     ! the first one on measurement level, the second one on observation level.

     meas_loop3: do m=1,size(WorkingData%Meas_Level_Data)
        call Calc_BackscatterRatio( &
               WorkingData, m, error_flag,        &
               Method         = L2BP_Settings%L2B_AuxPar%Data%WVM_Params%&
                                Optical_Properties_Params%ScatRatio_Method, &
               FallbackMethod = L2BP_Settings%L2B_AuxPar%Data%WVM_Params%&
                                Optical_Properties_Params%ScatRatio_Method2, &
               Min_Altitude_for_Assuming_Rho_1 = &
                    L2BP_Settings%L2B_AuxPar%Data%WVM_Params%&
                    Optical_Properties_Params%Min_Altitude_for_Assuming_Rho_1)
        call catch_error(error_flag,"Calc_BackscatterRatio")
    end do meas_loop3
    !  #]

     !Moved from L2BP_primary to here, only needs to run once
     call logmsg(log_debug,"calling: Classify")
     meas_loop4: DO m=1,size(WorkingData%Meas_Level_Data)
        call Classify(WorkingData, m, &
                     L2BP_Settings%L2B_AuxPar%Data%WVM_Params%Classification_Params, &
                     error_flag)
        call catch_error(error_flag,"Classify")
     END DO meas_loop4
     
     call logmsg(log_debug,"calling: Select_And_Weigh_Rayleigh_Meas")
     meas_loop5: DO m=1,size(WorkingData%Meas_Level_Data)
        call Select_And_Weigh_Rayleigh_Meas(WorkingData, m, error_flag)
        call catch_error(error_flag,"Select_And_Weigh_Rayleigh_Meas")
     END DO meas_loop5
     
     call LogWrite_RayleighSelectionMap(WorkingData, L2BP_Settings%L2B_AuxPar, &
                                       "Rayleigh selection result",error_flag)
     call catch_error(error_flag,"LogWrite_RayleighSelectionMap")
     
     call logmsg(log_debug,"calling: Select_And_Weigh_Mie_Meas")
     meas_loop6: DO m=1,size(WorkingData%Meas_Level_Data)
        call Select_And_Weigh_Mie_Meas(WorkingData, m, error_flag)
        call catch_error(error_flag,"Select_And_Weigh_Mie_Meas")
     END DO meas_loop6
     
     call LogWrite_MieSelectionMap(WorkingData, L2BP_Settings%L2B_AuxPar, &
          "Mie selection result",error_flag)
     call catch_error(error_flag,"LogWrite_MieSelectionMap")
     
     !END IF

     ! to add: Apply_Extinction_Correction() to Mie

     ! 2.2c loop over all Mie BRC groups in the L1B file
     !      for this AMD file and process the Mie channel only
     mie_group_count = 0
     call rewind_Mie_grouplist()
     call get_next_Mie_group(meas_group_Mie)
     mie_group_loop: do while (associated(meas_group_Mie))
        !  #[
        mie_group_count = mie_group_count+1

        write(group_count_txt,*,err=993) mie_group_count
        call logmsg(log_progress,"starting primary processing for "//&
                    "L2B Mie BRC group nr.: "//&
                    trim(adjustl(group_count_txt)))
           
        ! Do the actual L2B processing
        call L2BP_primary(WorkingData,RBC,&
                          L2BP_Settings%L2B_Auxpar,&
                          channel=Mie_channel,&
                          group_nr=mie_group_count,&
                          error_flag=error_flag)
        call catch_error(error_flag,"L2BP_primary")
        
        call logmsg(log_progress,"finished primary processing for "//&
                    "L2B Mie BRC group nr.: "//trim(adjustl(group_count_txt)))
           
        call get_next_Mie_group(meas_group_Mie)
        !  #]
     end do mie_group_loop

     ! 2.2d loop over all Rayleigh BRC groups in the L1B file
     !      for this AMD file and process the Rayleigh channel only
     rayleigh_group_count = 0
     call rewind_Rayleigh_grouplist()
     call get_next_Rayleigh_group(meas_group_Rayleigh)
     rayl_group_loop: do while (associated(meas_group_Rayleigh))
        !  #[
        rayleigh_group_count = rayleigh_group_count+1

        write(group_count_txt,*,err=993) rayleigh_group_count
        call logmsg(log_progress,"starting primary processing for "//&
                    "L2B Rayleigh BRC group nr.: "//&
                    trim(adjustl(group_count_txt)))
           
        ! Do the actual L2B processing
        call L2BP_primary(WorkingData,RBC,&
                          L2BP_Settings%L2B_Auxpar,&
                          channel=Rayleigh_channel,&
                          group_nr=rayleigh_group_count,&
                          error_flag=error_flag)
        call catch_error(error_flag,"L2BP_primary")
        
        call logmsg(log_progress,"finished primary processing for "//&
             "L2B Rayleigh BRC group nr.: "//trim(adjustl(group_count_txt)))
           
        call get_next_Rayleigh_group(meas_group_Rayleigh)
        !  #]
     end do rayl_group_loop

     ! update the overal process count
     ! (which accumulates over all AuxMet files)
     Num_BRC_processed = Num_BRC_processed + &
          (last_BRC_to_process-first_BRC_to_process)+1

     ! check if we did process anything at all, and make sure the processor
     ! terminates and writes no product file in this case.
     ! This was agreed with C. Caspar, see his email dated 27-May-2010,
     ! titled "AI18.1 from L2B PM #18".
     if (mie_group_count+rayleigh_group_count .eq. 0) then
        call logmsg(log_error,"No groups where selected for processing, "//&
             "therefore no level 2B product was generated. Please look at "//&
             "the grouping settings defined in the L2B AuxPar input file "//&
             "to find out what may be wrong.")
        call program_abort(error_no_data_selected,"main()")
     end if
     
     ! 2.3 gather statistics on the processed BRCs and fill L2B_Headers
     
     ! request lat-lon ranges of all currently selected
     ! measurements from the L1B file 
     call DetermineLatLonDateTimeRanges(WorkingData, &
                  lat_start, lat_stop, lon_start, lon_stop, &
                  DateTimeStart, DateTimeStop, error_flag)
     call catch_error(error_flag,"DetermineLatLonDateTimeRanges")

     call logmsg(log_info,"initialising L2B data structure")

     ! extract dimensions needed to allocate the L2B datastructure
     ! from the current WorkingData structure
     NumMeasurements        = WorkingData%total_nr_of_meas_in_L1B_file
     NumMieWindResults      = WorkingData%last_used_mie_wind_result_id
     NumRayleighWindResults = WorkingData%last_used_rayl_wind_result_id
     NumMieProfiles         = WorkingData%last_used_mie_profile_id
     NumRayleighProfiles    = WorkingData%last_used_rayl_profile_id
     NumAMDprofiles         = nr_of_AMD_profiles
     NumMieGroups           = WorkingData%last_used_mie_group_result_id
     NumRayleighGroups      = WorkingData%last_used_rayl_group_result_id

     ! The L2B struct must be initialised otherwise the call 
     ! to Delete_L2BC_DataStructure() below may crash with a 
     ! segmentation fault if we have no wind results at all.
     ! This next call just nullifies all pointers in this struct.
     call Init_L2BC_BRC_DataStructure(L2B)
     call Allocate_L2BC_BRC_DataStructure(L2B, NumMeasurements, &
              NumMieGroups, NumRayleighGroups, &
              NumMieWindResults, NumRayleighWindResults, &
              NumMieProfiles, NumRayleighProfiles, &
              NumAMDprofiles, error_flag)
     call catch_error(error_flag,"Allocate_L2BC_BRC_DataStructure")

     ! Copy the processing results from the WorkingData to the L2B output
     ! structure, and apply unit conversions like m->km, Pa->hPa, etc.
     call Format_and_Copy_WD_to_L2B_Outp(WorkingData,L2B,error_flag)
     call catch_error(error_flag,"Format_and_Copy_WD_to_L2B_Outp")

     !  #[ a collection of test prints for log level DEBUG
     !     mainly intended for use during development
  
     WD_dump=.FALSE.   
     IF (WD_dump) THEN
       WorkingData_dumpfile = "WorkingData_dumpfile.txt"
       WD_fileunit = get_lun()
       if (WD_fileunit .lt. 0) then
          call logmsg(log_error,"ERROR: could not acquire free fileunit")
          call program_abort(error_opening_file,"get_lun()")
       end if
       open(unit=WD_fileunit,file=WorkingData_dumpfile,status="replace",&
           action="write",err=991)
       call AsciiWriteWorkingData(WorkingData,WD_fileunit,prefix="WorkingData",&
                                  PrintAll=.true.,error_flag=error_flag)
       call catch_error(error_flag,"AsciiWriteWorkingData")
       close(unit=WD_fileunit)
       CALL free_lun(WD_fileunit)
     END IF

     ! TODO: convert these test prints to use logmsg 
     !       in stead of directly print/write
     DO mie_group_nr=1,nr_of_Mie_groups
        !channel = Mie_Channel
        call Print_Constr_Obs_Mie(WorkingData,mie_group_nr,error_flag)
        call catch_error(error_flag,"Print_Constr_Obs_Mie")
        
        first_meas = &
             WorkingData%Mie_Group_Results(mie_group_nr)%first_Meas
        last_meas  = &
             WorkingData%Mie_Group_Results(mie_group_nr)%last_Meas

        ! print the Map describing which measurement contributed
        ! to which observation for the Mie channel
        IF (scientific_debug) THEN
          print *,"Map of Mie winds:"
          call AsciiWrite_2D_Meas_Map(&
               L2B%Meas_Map_ADS(first_meas:last_meas)%&
                   Mie_Map_of_L1B_Meas_Used,&
               fileunit_stdout, prefix="MieMap",&
               error_flag=error_flag)
          call catch_error(error_flag,"AsciiWrite_2D_Meas_Map")
        END IF


        !print *,"=========== printing Mie hlos_profiles: =============="
        !do o=1,L2B(igroup)%Mie_MDS%N_Obs_Mie_Actual
        !   print *,"hlos profile for mie observation nr. ",o
        !   call Print_L2B_Mie_hlos_profile(L2B(igroup)%Mie_MDS,&
        !                                   error_flag,Obs_Nr=o)
        !end do
     END DO
     DO rayl_group_nr=1,nr_of_Rayl_groups
        !channel = Rayleigh_Channel
        call Print_Constr_Obs_Rayleigh(WorkingData,rayl_group_nr,error_flag)
        call catch_error(error_flag,"Print_Constr_Obs_Rayleigh")

        first_meas = &
             WorkingData%Rayleigh_Group_Results(rayl_group_nr)%first_Meas
        last_meas  = &
             WorkingData%Rayleigh_Group_Results(rayl_group_nr)%last_Meas

        ! print the Map describing which measurement contributed
        ! to which observation for the Rayleigh channel
        
        IF (scientific_debug) THEN
          print *,"Map of Rayleigh winds:"
          call AsciiWrite_2D_Meas_Map(&
               L2B%Meas_Map_ADS(first_meas:last_meas)%&
                   Rayleigh_Map_of_L1B_Meas_Used,&
               fileunit_stdout, prefix="RayleighMap",&
               error_flag=error_flag)
          call catch_error(error_flag,"AsciiWrite_2D_Meas_Map")
        END IF

        !print *,"=========== printing Rayleigh hlos_profiles: =============="
        !do o=1,L2B(igroup)%Rayleigh_MDS%N_Obs_Rayleigh_Actual
        !   print *,"hlos profile for rayleigh observation nr. ",o
        !   call Print_L2B_Rayleigh_hlos_profile(L2B(igroup)%Rayleigh_MDS,&
        !                                        error_flag,Obs_Nr=o)
        !end do
     END DO
     !  #]

     ! fill the L2B_Headers% FH,MPH,SPH
     ! and determine M_Meas0, M_Mie0 and M_Rayleigh0
     ! (by looking at the L2B structure!)
     call aeolus_l2bp_fill_L2B_Headers(L1B_Headers, L2B, L2B_Headers, &
             L2BP_settings, DateTimeStart, DateTimeStop, &
             lat_start, lat_stop, lon_start, lon_stop, error_flag)
     call catch_error(error_flag,"aeolus_l2bp_fill_L2B_Headers")
     
     ! 2.4 write the L2B data to file
     
     ! Write out file
     call logmsg(log_info,"L2BP_primary: Writing output")
     
     !AuxClmFileUsed = .false.
     !AuxCalFileUsed = .false.
     filename_AuxClm = signal_unused_file
     filename_AuxCal = signal_unused_file
     
     ! These file types are currently not used by the L2BP
     ! so signal this in the corresponding reference DSD's by filling
     ! the filename fields with "NOT USED" (this string is defined as 
     ! the constant string parameter signal_unused_file)
     !if (AuxClmFileUsed) filename_AuxClm = L2BP_Settings%AuxClm_filename
     !if (AuxCalFileUsed) filename_AuxCal = L2BP_Settings%AuxCal_filename
     
     call WriteL2BCfile(L2B_Headers, L2B, &
          L2BCresultdir = L2BP_Settings%L2Bresultdir,&
          L1Bfilename   = L2BP_Settings%L1Bfile%name, &
          NWPfilename   = L2BP_Settings%NWPfile(AMD_file)%name, &
          RBCfilename   = L2BP_Settings%RBCfile%name, &
          CLMfilename   = filename_AuxClm,&
          !CLMfilename   = L2BP_Settings%AuxClmfile%name, &
          CALfilename   = filename_AuxCal,&
          !CALfilename   = L2BP_Settings%AuxCalfile%name, &
          ParamFilename = L2BP_Settings%L2BAuxParfile%name, &
          error_flag    = error_flag)
     call catch_error(error_flag,"WriteL2BCfile")
     
     call WriteProductListL2BC(L2B_Headers,filename_JobOrder,error_flag)
     call catch_error(error_flag,"WriteProductListL2BC")
     
     call logmsg(log_progress,"Done writing L2B file")
     
     IF (L2BP_Settings%NumNWPfiles .gt. 1) THEN
        write(NumBRC_txt,*,err=995) Num_BRC_processed_this_AMD_file
        call logmsg(log_progress, "Number of BRC's processed for this "//&
                    "AMD file: "//trim(adjustl(NumBRC_txt)))
        write(NumBRC_txt,*,err=996) Num_BRC_not_proc_this_AMD_file
        call logmsg(log_progress, "Number of BRC's not processed for this "//&
                    "AMD file: "//trim(adjustl(NumBRC_txt)))
     END IF
     
     ! 2.5 clear L2B_Headers, and all AMD data from memory
     
     ! possibly export L2B_Headers, and free up memory
     call aeolus_l2bp_export_L2B_Headers (L2B_Headers, error_flag)
     call catch_error(error_flag,"aeolus_l2bp_export_L2B_Headers")
     
     ! possibly export L2B, and free up memory
     call aeolus_l2bp_export_L2B_data(L2B)
     
     IF (associated(AMD)) THEN
        DO AMD_profile_nr = 1, size(AMD)
           ! possibly export AMD, and free up memory
           call aeolus_l2bp_export_one_AMD_BRC (AMD(AMD_profile_nr), error_flag)
           call catch_error(error_flag,"aeolus_l2bp_export_one_AMD_BRC")
        ENDDO
     END IF
     
     deallocate(AMD)
     
     ! possibly export AMD_Headers, and free up memory
     call aeolus_l2bp_export_AMD_Headers (AMD_Headers, error_flag)
     call catch_error(error_flag,"aeolus_l2bp_export_AMD_Headers")
     
     ! cleanup the working data structure
     call DeleteWorkingData(WorkingData, error_flag)
     call catch_error(error_flag,"DeleteWorkingData")
    
     ! clean grouping results
     call delete_group_definitions_Mie()
     call delete_group_definitions_Rayl()
  
     !  #]
  end do AMD_file_loop
  
  ! possibly export L1B_Headers, and free up memory
  call aeolus_l2bp_export_L1B_Headers (L1B_Headers, error_flag)
  call catch_error(error_flag,"aeolus_l2bp_export_L1B_Headers")
     
  call logmsg(log_progress,"Primary L2B processing finished")
  
  Num_BRC_not_processed = Num_BRC - Num_BRC_processed
  
  write(NumBRC_txt,*,err=997) Num_BRC_processed
  call logmsg(log_progress, "Total number of BRC's processed: "//&
              trim(adjustl(NumBRC_txt)))
  write(NumBRC_txt,*,err=998) Num_BRC_not_processed
  call logmsg(log_progress, "Number of BRC's not processed: "//&
              trim(adjustl(NumBRC_txt)))

  ! 3.0 clean-up remaining items from memory
  
  ! clean up, free allocated memory
  call aeolus_l2bp_unsetup(JobOrderData, L2BP_settings, RBC,&
                           error_flag, standalone_version=.true.)
  call catch_error(error_flag,"aeolus_l2bp_unsetup")
  
  !  #]
  !  #[ Error handlers

  goto 111

991 call logmsg(log_error,"ERROR: Could not open file: "//&
         trim(WorkingData_dumpfile))
  error_flag = error_opening_file
  call program_abort(error_opening_file,"L2B_processor")
  ! note: this abort call contains a stop command and will stop the program
  
992 call logmsg(log_error,"Error in L2B_processor: "//&
                "Could not convert integer total_num_of_L1B_meas_to_process"//&
                " to a string")
  call program_abort(error_reading_file,"L2B_processor")
  ! note: this abort call contains a stop command and will stop the program

993 call logmsg(log_error,"Error in L2B_processor: "//&
                "Could not convert integer mie_group_count to a string")
  call program_abort(error_reading_file,"L2B_processor")
  ! note: this abort call contains a stop command and will stop the program

994 call logmsg(log_error,"Error in L2B_processor: "//&
                "Could not convert AMD_file "//&
                "counter to a string")
  call program_abort(error_reading_file,"L2B_processor")
  ! note: this abort call contains a stop command and will stop the program


995 call logmsg(log_error,"Error in L2B_processor: "//&
                "Could not convert Num_BRC_processed_this_AMD_file "//&
                "counter to a string")
  call program_abort(error_reading_file,"L2B_processor")
  ! note: this abort call contains a stop command and will stop the program

996 call logmsg(log_error,"Error in L2B_processor: "//&
                "Could not convert Num_BRC_not_proc_this_AMD_file "//&
                "counter to a string")
  call program_abort(error_reading_file,"L2B_processor")
  ! note: this abort call contains a stop command and will stop the program

997 call logmsg(log_error,"Error in L2B_processor: "//&
                "Could not convert Num_BRC_processed counter "//&
                "to a string")
  call program_abort(error_reading_file,"L2B_processor")
  ! note: this abort call contains a stop command and will stop the program

998 call logmsg(log_error,"Error in L2B_processor: "//&
                "Could not convert Num_BRC_not_processed counter "//&
                "to a string")
  call program_abort(error_reading_file,"L2B_processor")
  ! note: this abort call contains a stop command and will stop the program

999 call logmsg(log_error,"Error in L2B_processor: "//&
                "Could not convert iBRC counter to a string")
  call program_abort(error_reading_file,"L2B_processor")
  ! note: this abort call contains a stop command and will stop the program

111 continue

  !  #]
  !  #[ Closing
  if (UseOptionalLogFile) then
     call inspect_luns_at_program_end(open_fileunit_found,lun_message,&
                                      disregard_unit=OptionalLogFileUnit)
  else
     call inspect_luns_at_program_end(open_fileunit_found,lun_message)
  end if

  IF (open_fileunit_found) &
       call logmsg(log_warn,"Warning at end of L2B_Processor: "//&
               trim(lun_message)//". This looks like a programming mistake...")

  print *,"Finished L2B-Processor"
  call logmsg(log_progress, "Finished L2B-Processor")

  ! this one must be closed as last one, since it closes the optional
  ! logfile, that the other close routines might write to. No code should
  ! follow this statement (at least no code that might issue a log message).
  ! However, this conflicts with the inspect_luns_at_program_end routine
  ! above (which verifies that no files are left open), so therefore
  ! the logfile fileunti is passed as exception to that routine.
  call Close_Logging()

  !  #]
end program L2B_processor
