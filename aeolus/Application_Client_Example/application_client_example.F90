program application_client_example
  !  #[ Description
  !     An example of the calling sequence for the L2B processor subroutines
  !
  !     This example can serve for implementation inside an NWP assimilation
  !     system, for example.
  !     
  !     Created 18-12-2007 by: P. Poli, METEO-FRANCE
  !
  !     Note: Try not to be scared by the length of this program. 
  !     Half of it is made of instructions (catch_error) whose only 
  !     purposes are to stop the program if an error occurs
  !
  ! Modifications:
  ! 18-Dec-2007 P. Poli    Initial version
  ! 16-Jan-2008 J. de Kloe phase out integer kind i_
  ! 12-Mar-2008 J. de Kloe adapted to changed interface of DirectBinaryIO
  ! 11-Aug-2008 Tan/Poli   Optional args for 
  !                        aeolus_l2bp_import_one_[AMD/L1B]_BRC
  ! 13-Feb-2009 J. de Kloe add the now obliged standalone_version parameter
  !                        to the aeolus_l2bp_unsetup call
  ! 13-Feb-2009 J. de Kloe add a print at the end to catch problems with 
  !                        crashing executable after the last print in the
  !                        future (this should make our testsuite 
  !                        sensitive to this)
  ! 22-Jun-2009 J. de Kloe added workaround to allow reading old format 
  !                        L1B files
  ! 23-Mar-2010 J. de Kloe changed handling of AuxCal and AuxClm filenames
  ! 08-Jul-2010 J. de Kloe changed again handling of AuxCal and AuxClm 
  !                        filenames
  ! 23-Mar-2011 J. de Kloe removed Allow_Old_L1B_FileFormats workaround
  !                        and reformatted the white-space in this file
  ! 26-Aug-2011 J. de Kloe adapted to changed L2BP_primary interface
  ! 01-Sep-2011 J. de Kloe adapted to several interface changes
  ! 13-Sep-2011 J. de Kloe adapted to several interface changes
  ! 22-Sep-2011 J. de Kloe adapted to several interface changes
  ! 15-Dec-2011 J. de Kloe adapt to use of grouping algorithm
  ! 04-Jan-2012 J. de Kloe adapted to several interface changes
  ! 11-Jan-2011 J. de Kloe update to new workingdata structure
  ! 26-Jan-2012 J. de Kloe adapted to workingdata changes
  ! 03-Feb-2012 J. de Kloe adapted to workingdata changes
  ! 12-Mar-2012 J. de Kloe fully adapted to changed L2BC datastructure
  ! 20-Mar-2012 J. de Kloe update filling of WorkingData%*_Group_Results
  ! 22-Mar-2012 J. de Kloe remove some obsolete variables
  ! 14-Nov-2012 J. de Kloe remove unused use imports
  ! 11-Feb-2014 J. de Kloe make method types consistent
  ! 14-Feb-2014 J. de Kloe Call Classify,Select_And_Weigh_*_Meas once
  ! 15-Apr-2014 J. de Kloe remove standalone_version parameter in call
  !                        to L2BP_primary
  ! 13-Nov-2014 M. Rennie  Update AMD screening part
  ! 21-Mar-2016 J. de Kloe change order of opticalProperties and
  !                        grouping algorithms
  ! 22-Aug-2016 M. Rennie  Fix for Screen_AMD_Data
  !
  !  #]
  !  #[ modules used

  ! ParKind1 contains the integer/float variable type definitions
  USE ParKind1
  
  ! L2BP_module contains high-level points-of-entry/exit for the processor
  USE L2BP_module,            only:L2BP_primary, &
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
                                   aeolus_l2bp_load_data_to_vdas, &
                                   aeolus_l2bp_clear_vdas, &
                                   Format_and_Copy_WD_to_L2B_Outp, &
                                   Copy_L1B_fields_to_WorkingData, &
                                   Copy_L1B_Calib_to_WorkingData
  USE L2B_Proc_Settings,      only:L2BP_Settings_type, Extinction_Needed
  USE ReadAMDdata,            only:Load_All_AMD_Profiles
  USE JobOrder_DataStructure, only:JobOrderData_type
  USE ReadL1Bdata,            only:ReadL1Bfile
  USE L1B_DataStructure,      only:L1B_HDR_DataType, L1B_BRC_DataType, &
                                   Init_L1B_BRC_DataStructure
  USE L2BC_DataStructure,     only:L2BC_HDR_DataType, L2BC_BRC_DataType, &
       Init_L2BC_BRC_DataStructure, Allocate_L2BC_BRC_DataStructure, &
       Print_L2B_Mie_hlos_profile, Print_L2B_Rayleigh_hlos_profile
  USE L2B_Meas_Map_ADS, only: AsciiWrite_2D_Meas_Map
  USE WriteL2BCdata,          only:WriteL2BCfile
  USE AMD_DataStructure,      only:AMD_HDR_DataType, &
                                   AMD_BRC_DataType
  USE RBC_DataStructure,      only:RBC_DataType
  USE Working_DataStructure, only: WorkingDataType, InitWorkingData, &
       AllocateMeasLevelData, AllocateAMDinputScreening, DeleteWorkingData, &
       AllocateMieGroupResults, AllocateRaylGroupResults, &
       DetermineLatLonDateTimeRanges
  USE Screening_AMD_Data, only: Screen_AMD_Data
  USE Screening_L1B_Data, only: Screen_L1B_Data
  USE EE_CFI_DataTypes, only:DateTimeType, & !IntAuc, IntAus, IntAl, &
       FAdoxy, missing_indicator_FAdoxy, CheckWithinTimeRange
  USE BrcGrouping, only: meas_group_type, init_meas_grouping, &
       find_grouping_possibilities_Mie, find_grouping_possibilities_Ray, &
       get_next_Mie_group, get_next_Rayleigh_group, &
       get_nr_of_defined_Mie_groups, get_nr_of_defined_Rayl_groups, &
       Mie_channel, Rayleigh_channel, delete_group_definitions_Mie, &
       delete_group_definitions_Rayl, get_maxnum_meas_in_all_groups, &
        rewind_Mie_grouplist, rewind_Rayleigh_grouplist
  USE L2B_AuxPar_DataStructure, only: PartExt_Method_Iterative
       !grouping_method_classic, grouping_method_advanced, &
  USE OpticalProperties, only: Calc_BackscatterRatio, &
       Calc_Extinction, Calibration_FP_On_Upper_Bin, &
       Match_Mie_And_Rayleigh_Bins

  USE Classification, only: CloseClassification, Classify
  USE Select_And_Weigh_Measurements, only: Select_And_Weigh_Rayleigh_Meas,&
                                           Select_And_Weigh_Mie_Meas,&
                                           LogWrite_RayleighSelectionMap,&
                                           LogWrite_MieSelectionMap

  USE Construct_Obs, only: Print_Constr_Obs_Mie, Print_Constr_Obs_Rayleigh

  ! support modules
  USE ErrorHandler, only: no_error, error_allocate, & ! error_deallocate, &
       error_no_data_selected
  USE LunManager, only: fileunit_stdout
  USE AeolusConstants, only:signal_unused_file
  USE logging, only: catch_error, logmsg, log_info, log_error, &
                     log_debug, program_abort ! log_progress, log_warn
  !  #]
  !  #[ Variables

  implicit none 

  ! local variables
  integer                  :: iBRC, Num_BRC, Num_AMD_profiles, AMD_profile_nr
  integer                  :: AMD_file
  integer                  :: error_flag, AllocStatus
  integer                  :: id
  logical                  :: ProcessBRC,IsWithinTimeRange
  real(FAdoxy)             :: lat_start, lat_stop, lon_start, lon_stop
  character(len=256)       :: filename_JobOrder
  character(len=256)       :: filename_AuxClm
  character(len=256)       :: filename_AuxCal
  !logical                  :: AuxClmFileUsed
  !logical                  :: AuxCalFileUsed
  type(DateTimeType)       :: DateTimeStart, DateTimeStop
  logical                  :: do_standalone_processing
  integer :: first_BRC_to_process, last_BRC_to_process
  integer :: total_num_L1B_meas_to_process, current_meas, m
  integer :: rayl_group_nr, mie_group_nr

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
  TYPE(JobOrderData_type)  :: JobOrderData
  ! a structure to hold all processor settings
  TYPE(L2BP_Settings_type) :: L2BP_Settings
  ! a struct to hold the necessary input data for the processor
  ! make this an array, to remain compatibility with the standalone version
  TYPE(L1B_BRC_DataType), dimension(:), pointer :: L1B
  ! a struct to hold the necessary input data for the processor
  TYPE(L1B_HDR_DataType)   :: L1B_Headers
  ! a struct to hold all results from the processor
  TYPE(L2BC_BRC_DataType) :: L2B
  ! a struct to hold all header results from the processor
  TYPE(L2BC_HDR_DataType) :: L2B_Headers
  ! a struct to hold all NWP data
  TYPE(AMD_BRC_DataType), dimension(:), pointer :: AMD
  TYPE(AMD_HDR_DataType)   :: AMD_Headers
  ! a struct to hold all RBC data
  TYPE(RBC_DataType)       :: RBC
  ! a struct to hold all WorkingData
  TYPE(WorkingDataType)    :: WorkingData
  
  integer :: NumMeasurements
  integer :: NumMieWindResults, NumRayleighWindResults
  integer :: NumMieProfiles, NumRayleighProfiles
  integer :: NumAMDprofiles
  integer :: NumMieGroups, NumRayleighGroups
  integer :: first_meas, last_meas
  integer :: DSR_info(3)

  real(FAdoxy) :: FP_On_Upper_Bin_mean,FP_On_Upper_Bin_stdv
  !  #]
  !  #[ Main Program code

  ! basic init
  error_flag = no_error
  do_standalone_processing=.FALSE.
  nullify(L1B)
  nullify(AMD)
  ! note: the name of the JobOrder file to be used for this application
  ! client example is hardcoded to be 'JobOrder.AeolusL2BP.xml'
  ! and filled in aeolus_l2bp_setup (which is defined in l2bp_module.F90)
  filename_JobOrder(:) = ' '

  ! 1.1 L2BP initialization, get L2BP settings and filenames
  call aeolus_l2bp_setup (filename_JobOrder, JobOrderData, L2BP_Settings, &
          RBC, error_flag, &
          standalone_version=do_standalone_processing)
  call catch_error(error_flag,"aeolus_l2bp_setup")

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! 1.2 Read all the L1B data and all the AMD data ; store them inside a 
  ! virtual data assimilation system (module virtual_das)
  call aeolus_l2bp_load_data_to_vdas(L2BP_Settings, error_flag)
  call catch_error(error_flag,"aeolus_l2bp_load_input_data_to_virtual_das")

  ! import L1B header information
  ! not passing on the L1B_filename signals that the the
  ! vdas should be used as input in stead
  call aeolus_l2bp_import_L1B_Headers (L1B_Headers, &
       Num_BRC, error_flag)
  call catch_error(error_flag,"aeolus_l2bp_import_L1B_Headers")

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! 2.0 loop on all the AMD files
  AMD_file_loop: DO AMD_file = 1, L2BP_Settings%NumNWPfiles
     !  #[

     !  #[ load the current AMD file
     ! 2.1 prepare processing for AMD file number AMD_file: 
     ! get L1B_Headers, allocate L2B array, and read AMD data

     ! initialise the WorkingData structure (substructures not yet allocated)
     call InitWorkingData(WorkingData)

     ! import AMD header information
     ! not passing on the AMD_filename signals that the the
     ! vdas should be used as input in stead
     call aeolus_l2bp_import_AMD_Headers (AMD_Headers, &
          Num_AMD_profiles, error_flag, &
          iAMD_file=AMD_file, DSR_info=DSR_info)
     call catch_error(error_flag,"aeolus_l2bp_import_AMD_Headers")

     ! allocate AMD structure array
     allocate (AMD(Num_AMD_profiles),stat=AllocStatus)
     IF (AllocStatus.ne.0) error_flag=error_allocate
     call catch_error(error_flag,"allocate AMD(Num_AMD_profiles)")

     ! allocate room for AMD inputscreening results
     call AllocateAMDinputScreening(WorkingData,Num_AMD_profiles, &
                                    error_flag)

     ! import AMD BRC information
     amd_loop: DO AMD_profile_nr = 1, Num_AMD_profiles
        call aeolus_l2bp_import_one_AMD_BRC &
             (AMD(AMD_profile_nr),  &
             error_flag,  &
             AMD_Headers=AMD_Headers,  &
             AMD_iBRC=AMD_profile_nr, &
             iAMD_file=AMD_file)
        call catch_error(error_flag,"aeolus_l2bp_import_one_AMD_BRC")

        ! screen the AMD input information
        call Screen_AMD_Data(AMD(AMD_profile_nr),AMD_Headers, &
             L2BP_Settings%L2B_AuxPar%Data%Screening_Params%L2B_AMD_Screening_Params, &
             WorkingData%AMD_InputScreening(AMD_profile_nr), &
             AMD_profile_nr, &
             DSR_info,error_flag)

        call catch_error(error_flag,"Screen_AMD_Data")
     END DO amd_loop
     !  #]
     
     ! allocate the L1B structure array
     allocate (L1B(Num_BRC),stat=AllocStatus)
     IF (AllocStatus.ne.0) error_flag=error_allocate
     call catch_error(error_flag,"allocate L1B(Num_BRC)")

     ! no init needed here, since aeolus_l2bp_import_one_L1B_BRC only 
     ! fills some pointer references when using the vdas
     !call Init_L1B_BRC_DataStructure (L1B(...))

     ! to make the hlos output comparable to the standalone processor
     ! first process the Mie channel for all BRCs
     brc_loop_1: DO iBRC = 1, Num_BRC
        !  #[
        ! 2.2.1 get the instrument data for that particular BRC, 
        ! and verify time matching
        call aeolus_l2bp_import_one_L1B_BRC (L1B(iBRC), &
             error_flag, L1B_Headers=L1B_Headers, iBRC=iBRC) 
        call catch_error(error_flag,"aeolus_l2bp_import_one_L1B_BRC")
        !  #]
     END DO brc_loop_1

     ! copy over some L1B calibration data to the WorkingData structure
     ! note that the L1B file always contains just a single Cal_ADS
     ! dataset. For practical reasons we have replicated this single DS
     ! to each L1B BRC, so in the end it does not matter which one we
     ! use here. Any valid BRC number will do. 
     ! For simplicity, just take the first one.
     call Copy_L1B_Calib_to_WorkingData(L1B(1),&
                      L2BP_Settings%L2B_AuxPar,WorkingData,error_flag)
     call catch_error(error_flag,"Copy_L1B_Calib_to_WorkingData")
  
     !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
     ! 2.2a loop over all BRCs to find which BRCs are within the
     !      timerange defined in the JobOrder file on the L1B, AMD, AuxPar, 
     !      AuxCal, AuxClim and AuxRBC input files.
     !      Only data within the timerange defined on all these input
     !      files should be processed.
     !      Currently the code checks on the start_of_obs_datetime.
     ! NOTE: I'm not sure how usefull this is when operating from within
     !       a DAS but it is easy enough to switch of again in case
     !       it is not needed.
     first_BRC_to_process = 0
     last_BRC_to_process  = 0
     total_num_L1B_meas_to_process = 0

     ! to make the hlos output comparable to the standalone processor
     ! first process the Mie channel for all BRCs
     brc_loop_2: DO iBRC = 1, Num_BRC
        !  #[

        ProcessBRC = .TRUE.

        ! to enable using a timerange in the JobOrder to select
        ! only part of the L1B BRC's to be processed, the following
        ! checks have been added.

        !  #[ check the timerange used on the current L1B BRC data
        call CheckWithinTimeRange( &
                L1B(iBRC)%Geoloc_ADS%start_of_obs_datetime, &
                L2BP_Settings%L1Bfile%start, L2BP_Settings%L1Bfile%stop, &
                IsWithinTimeRange, error_flag)
        call catch_error(error_flag,"CheckWithinTimeRange L1B vs L2B")
        IF (.not.(IsWithinTimeRange)) ProcessBRC=.FALSE.
        !  #]

        !  #[ check the timerange used on the current AMD file
        call CheckWithinTimeRange &
             (L1B(iBRC)%Geoloc_ADS%start_of_obs_datetime, &
             L2BP_Settings%NWPfile(AMD_file)%start, &
             L2BP_Settings%NWPfile(AMD_file)%stop, &
             IsWithinTimeRange, error_flag)
        call catch_error(error_flag,"CheckWithinTimeRange L1B vs AMD")
        IF (.not.(IsWithinTimeRange)) ProcessBRC=.FALSE.
        !  #]

        !  #[ check the timerange used on the current L2B_AuxPar file
        call CheckWithinTimeRange &
             (L1B(iBRC)%Geoloc_ADS%start_of_obs_datetime, &
             L2BP_Settings%L2BAuxParfile%start, &
             L2BP_Settings%L2BAuxParfile%stop, &
             IsWithinTimeRange, error_flag)
        call catch_error(error_flag,"CheckWithinTimeRange L1B vs L2B_AuxPar")
        IF (.not.(IsWithinTimeRange)) ProcessBRC=.FALSE.
        !  #]

        !  #[ check the timerange used on the current AuxRBC file
        !call CheckWithinTimeRange &
        !     (L1B(iBRC)%Geoloc_ADS%start_of_obs_datetime, &
        !     L2BP_Settings%RBCfile%start, &
        !     L2BP_Settings%RBCfile%stop, &
        !     IsWithinTimeRange, error_flag)
        !call catch_error(error_flag,"CheckWithinTimeRange L1B vs RBC")
        !IF (.not.(IsWithinTimeRange)) ProcessBRC=.FALSE.
        !  #]

        !  #[ check the timerange used on the current AuxClm file
        !call CheckWithinTimeRange &
        !     (L1B(iBRC)%Geoloc_ADS%start_of_obs_datetime, &
        !     L2BP_Settings%AuxClmfile%start, &
        !     L2BP_Settings%AuxClmfile%stop, &
        !     IsWithinTimeRange, error_flag)
        !call catch_error(error_flag,"CheckWithinTimeRange L1B vs AuxClm")
        !IF (.not.(IsWithinTimeRange)) ProcessBRC=.FALSE.
        !  #]

        !  #[ check the timerange used on the current AuxCal file
        !call CheckWithinTimeRange &
        !     (L1B(iBRC)%Geoloc_ADS%start_of_obs_datetime, &
        !     L2BP_Settings%AuxCalfile%start, &
        !     L2BP_Settings%AuxCalfile%stop, &
        !     IsWithinTimeRange, error_flag)
        !call catch_error(error_flag,"CheckWithinTimeRange L1B vs AuxCal")
        !IF (.not.(IsWithinTimeRange)) ProcessBRC=.FALSE.
        !  #]

        ! TODO:
        ! activate the timerange checks on the AuxClm, AuxCal
        ! input files as soon as we start using them.

        count_brcs: IF (ProcessBRC) THEN
           ! remember the first BRC to be processed
           if (first_BRC_to_process .eq. 0) &
                first_BRC_to_process = iBRC

           ! remember the last BRC to be processed
           last_BRC_to_process = iBRC

           ! count how many L1B measurements are to be processed
           ! for this AMD file
           total_num_L1B_meas_to_process = &
                total_num_L1B_meas_to_process + L1B(iBRC)%PCD_ADS%nmeas

        !ELSE
           ! this BRC will not be processed
        END IF count_brcs
        !  #]
     END DO brc_loop_2

     ! check if we process anything at all, and make sure the processing
     ! is stopped in this case.
     ! This was agreed with C. Caspar, see his email dated 27-May-2010,
     ! titled "AI18.1 from L2B PM #18".
     if ( (first_BRC_to_process .eq. 0) .and. &
          (last_BRC_to_process  .eq. 0)       ) then
        call logmsg(log_error,"No BRCs where selected for processing, "//&
             "therefore no level 2B product was generated. Please look at "//&
             "the time intervals defined on the L1B and AUX_MET input files "//&
             "in the current JobOrder file to find out what went wrong.")
        error_flag = error_no_data_selected
        call catch_error(error_flag,"main()")
     end if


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
        meas_loop: DO m = 1, L1B(iBRC)%PCD_ADS%nmeas

           ! accumulating counter over all BRCs to be processed
           current_meas = current_meas+1

           ! store group properties
           WorkingData%Meas_Level_Data(current_meas)%&
                Which_L1B_BRC                       = iBRC
           WorkingData%Meas_Level_Data(current_meas)%&
                Which_L1B_Meas_within_this_BRC      = m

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
                     m, error_flag) 
           call catch_error(error_flag,"Copy_L1B_fields_to_WorkingData")

        END DO meas_loop
        !  #]
     END DO brc_loop_L1B_3

     ! free L1B structure (but the data remains in the vdas!)     
     brc_loop_L1B_4: DO iBRC=1,Num_BRC   
        !  #[
        call aeolus_l2bp_export_one_L1B_BRC (L1B(iBRC), error_flag)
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


     ! 2.2b construct the BRC grouping if required
     !      (in case the classic grouping method is used, each
     !       group will be equivalent to a single BRC)
     call init_meas_grouping( &
          L2BP_Settings%L2B_AuxPar%Data%WVM_Params%brc_grouping_params,&
          error_flag)
     call catch_error(error_flag,"init_meas_grouping")

     call find_grouping_possibilities_Mie(WorkingData, error_flag)
     call catch_error(error_flag,"find_grouping_possibilities_Mie")
     
     call find_grouping_possibilities_Ray(WorkingData, error_flag)
     call catch_error(error_flag,"find_grouping_possibilities_Ray")
        
     nr_of_Mie_groups  = get_nr_of_defined_Mie_groups()
     nr_of_Rayl_groups = get_nr_of_defined_Rayl_groups()
     
     call AllocateMieGroupResults(WorkingData, nr_of_Mie_groups, error_flag)
     call catch_error(error_flag,"aborted AllocateMieGroupResults")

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
     ! ==>collocate L1B measurements to AMD profile
     ! ==>copy interpolated AMD data to working data
     call aeolus_l2bp_prepare_primary(AMD, L2BP_Settings%L2B_AuxPar, &
                                      WorkingData, error_flag)
     call catch_error(error_flag,"aeolus_l2bp_prepare_primary")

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
           IF (L2BP_Settings%L2B_AuxPar%Data%WVM_Params%&
                   Optical_Properties_Params%PartExt_Method .eq. &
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
                 
                 ! store the result
                 WorkingData%Rayleigh_Group_Results(rayl_group_nr)%&
                      calibration_and_solid_angle = calibration_and_solid_angle
                 WorkingData%Rayleigh_Group_Results(rayl_group_nr)%&
                      FP_On_Upper_Bin_mean = FP_On_Upper_Bin_mean
                 WorkingData%Rayleigh_Group_Results(rayl_group_nr)%&
                      FP_On_Upper_Bin_stdv = FP_On_Upper_Bin_stdv

                 meas_loop2: DO m=1,size(WorkingData%Meas_Level_Data)
                    call Calc_Extinction(WorkingData, m, &
                         L2BP_Settings%L2B_AuxPar%Data%WVM_Params%&
                            Optical_Properties_Params%MolExt_Method,&
                         L2BP_Settings%L2B_AuxPar%Data%WVM_Params%&
                            Optical_Properties_Params%PartExt_Method,&
                         error_flag, &
                         calibr_on_upper_bin, calibration_and_solid_angle)
                    if (error_flag .ne. no_error) then
                       call logmsg(log_error,"aborted Calc_Extinction")
                       call program_abort(error_flag,"Calc_Extinction")
                    end if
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
        ! values for all range gates of all measurements
        ! as stored in the WorkingData structure.)
        
        !  #]
     END IF

     !  #[ derive the backscatter ratio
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
        if (error_flag .ne. no_error) then
           call logmsg(log_error,"aborted Calc_BackscatterRatio")
           call program_abort(error_flag,"Calc_BackscatterRatio")
        end if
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
 

     
     ! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
     ! 2.2c loop over all Mie BRC groups in the L1B file
     !      for this AMD file and process the Mie channel only
     mie_group_count = 0
     call rewind_Mie_grouplist()
     call get_next_Mie_group(meas_group_Mie)
     mie_group_loop: do while (associated(meas_group_Mie))
        !  #[
        mie_group_count = mie_group_count+1

        ! Do the actual L2B processing
        call L2BP_primary(WorkingData, RBC, &
                          L2BP_Settings%L2B_Auxpar, &
                          channel=Mie_channel,&
                          group_nr=mie_group_count,&
                          error_flag=error_flag)
        call catch_error(error_flag,"L2BP_primary")
        
        call get_next_Mie_group(meas_group_Mie)
        !  #]
     end do mie_group_loop

     rayleigh_group_count = 0
     call rewind_Rayleigh_grouplist()
     call get_next_Rayleigh_group(meas_group_Rayleigh)
     rayleigh_group_loop: do while (associated(meas_group_Rayleigh))
        !  #[
        rayleigh_group_count = rayleigh_group_count+1
           
        ! Do the actual L2B processing
        call L2BP_primary(WorkingData, RBC, &
                          L2BP_Settings%L2B_Auxpar, &
                          channel=Rayleigh_channel,&
                          group_nr=rayleigh_group_count,&
                          error_flag=error_flag)
        call catch_error(error_flag,"L2BP_primary")
        
        call get_next_Rayleigh_group(meas_group_Rayleigh)
        !  #]
     end do rayleigh_group_loop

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

     ! request lat-lon ranges of all currently selected
     ! measurements from the L1B file 
     call DetermineLatLonDateTimeRanges(WorkingData, &
                  lat_start, lat_stop, lon_start, lon_stop, &
                  DateTimeStart, DateTimeStop, error_flag)
     call catch_error(error_flag,"DetermineLatLonDateTimeRanges")

     ! extract dimensions needed to allocate the L2B datastructure
     ! from the current WorkingData structure
     NumMeasurements        = WorkingData%total_nr_of_meas_in_L1B_file
     NumMieWindResults      = WorkingData%last_used_mie_wind_result_id
     NumRayleighWindResults = WorkingData%last_used_rayl_wind_result_id
     NumMieProfiles         = WorkingData%last_used_mie_profile_id
     NumRayleighProfiles    = WorkingData%last_used_rayl_profile_id
     NumAMDprofiles         = Num_AMD_profiles
     NumMieGroups           = WorkingData%last_used_mie_group_result_id
     NumRayleighGroups      = WorkingData%last_used_rayl_group_result_id

     ! The L2B struct must be initialised otherwise the call 
     ! to Delete_L2BC_DataStructure() below may crash with a 
     ! segmentation fault if we have no wind results at all.
     ! This next call just nullifies all pointers in this struct.
     call Init_L2BC_BRC_DataStructure (L2B)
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
        print *,"Map of Mie winds:"
        call AsciiWrite_2D_Meas_Map(&
             L2B%Meas_Map_ADS(first_meas:last_meas)%&
                 Mie_Map_of_L1B_Meas_Used,&
             fileunit_stdout, prefix="MieMap",&
             error_flag=error_flag)
        call catch_error(error_flag,"AsciiWrite_2D_Meas_Map")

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
        print *,"Map of Rayleigh winds:"
        call AsciiWrite_2D_Meas_Map(&
             L2B%Meas_Map_ADS(first_meas:last_meas)%&
                 Rayleigh_Map_of_L1B_Meas_Used,&
             fileunit_stdout, prefix="RayleighMap",&
             error_flag=error_flag)
        call catch_error(error_flag,"AsciiWrite_2D_Meas_Map")

        !print *,"=========== printing Rayleigh hlos_profiles: =============="
        !do o=1,L2B(igroup)%Rayleigh_MDS%N_Obs_Rayleigh_Actual
        !   print *,"hlos profile for rayleigh observation nr. ",o
        !   call Print_L2B_Rayleigh_hlos_profile(L2B(igroup)%Rayleigh_MDS,&
        !                                        error_flag,Obs_Nr=o)
        !end do
     END DO
     !  #]
 
     ! fill the L2B_Headers% FH,MPH,SPH
     call aeolus_l2bp_fill_L2B_Headers (L1B_Headers, L2B, L2B_Headers, &
          L2BP_Settings, DateTimeStart, DateTimeStop, &
          lat_start, lat_stop, lon_start, lon_stop, error_flag)                
     call catch_error(error_flag,"aeolus_l2bp_fill_L2B_Headers")

     ! 2.4 write the L2B data to file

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
     
     ! 2.4 write the L2B data to file
     call WriteL2BCfile (L2B_Headers, L2B, &
          L2BCresultdir=L2BP_Settings%L2Bresultdir, &
          L1Bfilename=L2BP_Settings%L1Bfile%name, &
          NWPfilename=L2BP_Settings%NWPfile(AMD_file)%name, &
          RBCfilename=L2BP_Settings%RBCfile%name, &
          CLMfilename=filename_AuxClm,&
          !CLMfilename   = L2BP_Settings%AuxClmfile%name, &
          CALfilename=filename_AuxCal, &
          !CALfilename   = L2BP_Settings%AuxCalfile%name, &
          ParamFilename=L2BP_Settings%L2BAuxParfile%name, &
          error_flag=error_flag)
     call catch_error(error_flag,"WriteL2BCfile")

     ! writing a product list is not needed here, this is only
     ! requered inside the ThinLayer environment 
     
     ! export L2B_Headers, and free up memory
     call aeolus_l2bp_export_L2B_Headers(L2B_Headers, error_flag)
     call catch_error(error_flag,"aeolus_l2bp_export_L2B_Headers")

     ! possibly export L2B, and free up memory
     call aeolus_l2bp_export_L2B_data(L2B)

     IF (associated(AMD)) THEN
        DO AMD_profile_nr = 1, size(AMD)
           ! possibly export AMD, and free up memory
           call aeolus_l2bp_export_one_AMD_BRC (AMD(AMD_profile_nr), error_flag)
        END DO
     ENDIF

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
  END DO AMD_file_loop

  ! done looping on the AMD files
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  ! possibly export L1B_Headers, and free up memory
  call aeolus_l2bp_export_L1B_Headers(L1B_Headers, error_flag)
  call catch_error(error_flag,"aeolus_l2bp_export_L1B_Headers")

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! 3.0 clean-up remaining items from memory
  call aeolus_l2bp_unsetup (JobOrderData, L2BP_Settings, RBC, &
       error_flag, &
       standalone_version=do_standalone_processing)
  call catch_error(error_flag,"aeolus_l2bp_unsetup")
  
  ! 3.1 clear virtual data assimilation system (module virtual_das)
  call aeolus_l2bp_clear_vdas (error_flag)
  call catch_error(error_flag,"aeolus_l2bp_clear_vdas")
  
  ! if you manage to get there, you (probably) did not encounter 
  ! any visible error... good for you!
  print *,"end of application_client_example"

  !  #]
end program application_client_example

