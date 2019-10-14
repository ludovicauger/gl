program Test_HLOS_Retrieval
  !  #[ Description:
  !     A test program for the HLOS_retrieval module
  !   
  !     since the old copy created 2006, by D. Tan
  !     was in 2017 still a dummy that did not test the core hlos retrieval
  !     all code and the history log was deleted
  !     and a new test program was defined by J. de Kloe.
  !
  ! Modifications:
  ! 06-Apr-2017 J. de Kloe  Initial version
  ! 09-May-2017 J. de Kloe  added Rayl channel HLOS processing test
  ! 01-Jun-2017 J. de Kloe  added Mie channel HLOS processing test
  ! 08-Aug-2017 J. de Kloe  add 2nd set of MieCore parameters in
  !                         Mie channel HLOS processing test settings
  ! 
  !  #]
  !  #[ Modules used:

  USE HLOS_retrieval, only: determine_vcog, &
       calc_rayl_ground_corr_velocity, calc_mie_ground_corr_velocity, &
       Process_Rayleigh_Observations, Process_Mie_Observations
  USE MolScat, only: initmolscatmodule
  USE L2B_AuxPar_DataStructure, only: L2B_AuxPar_Type, Init_L2B_AuxPar, &
       Init_L2B_AuxPar_Data, Delete_L2B_AuxPar, &
       Mie_HghtAss_Meth_UseFixedWeight, &
       Rayl_HghtAssMeth_Calc_From_P_T, Rayl_HghtAssMeth_Climatological, &
       Rayl_HghtAssMeth_UseFixedWeight, &
       ZWC_scheme_use_total_L1B_corr, &
       ZWC_scheme_copy_L1B_settings, &
       ZWC_scheme_use_L2B_settings, &
       ZWC_Params_Type, &
       Altitude_Reference_Geoid
  USE L2B_parameters, only: classified_as_no_cloud, classified_as_cloud
  USE RBC_DataStructure, only: RBC_DataType
  USE RayleighBrillouinProcessing, only: Load_Rayl_Brill_Tables, &
                                         Unload_Rayl_Brill_Tables
  USE Working_Datastructure, only: &
       WorkingDataType, InitWorkingData, DeleteWorkingData, &
       Meas_Level_Data_Type, AllocateMeasLevelData, &
       AllocateRaylGroupResults, AllocateMieGroupResults, &
       RayleighRangeGateType,    MieRangeGateType, &
       RayleighProfileType,      MieProfileType, &
       AddRaylProfileToGroup,    AddMieProfileToGroup, &
       RayleighWindResultType,   MieWindResultType, &
       AddRaylWindResultToGroup, AddMieWindResultToGroup, &
       PrintRayleighWindResult,  PrintMieWindResult
       
  USE EE_CFI_Datatypes, only: missing_indicator_FAdoxy, SetDateTime, &
       IntAul !, SetIntAul, maxlen_IntAul
  
  ! support modules
  USE ProfileInterpolate, only: interp_type_linear, & ! extrap_type_linear, &
       extrap_type_none, init_profile, delete_profile
  USE Compiler_Features, only: iargc_aeolus,getarg_aeolus
  USE numerics, only: r8_, i4_
  USE ErrorHandler, only: no_error, error_allocate, error_cmdline_options, &
       error_programming
  USE Logging, only: Init_Logging, catch_error, program_abort, log_error, &
       log_progress, logmsg
  USE AeolusConstants, only: N_range_gates ! Mie_Channel, Rayleigh_Channel, 
  !  #]
  !  #[ Parameter/Variable/Type declarations

  implicit none

  ! variables
  integer            :: error_flag
  integer            :: nr_of_arguments, current_argument_nr
  character(len=256) :: current_argument
  
  !  #]
  !  #[ program code
  print *,"running testprogram: Test_HLOS_Retrieval"

  ! init
  error_flag = no_error
  
  call Init_Logging("DEBUG","NOOP",error_flag)
  call catch_error(error_flag,"Init_Logging")

  ! set defaults

  ! read commandline arguments
  nr_of_arguments = iargc_aeolus()
  current_argument_nr = 0  
  DO WHILE (current_argument_nr .lt. nr_of_arguments)
     !  #[ process the given commandline arguments
     current_argument_nr = current_argument_nr+1
     call getarg_aeolus(current_argument_nr,current_argument)
     SELECT CASE (trim(current_argument))
     CASE("--raylproc")
        call test_proc_rayl_obs()
     CASE("--mieproc")
        call test_proc_mie_obs()
     CASE("--vcog") 
        call test_determine_vcog(error_flag)
        call catch_error(error_flag,"test_determine_vcog")
     CASE("--raygndcorr") 
        call test_calc_rayl_gnd_corr_veloc(error_flag)
        call catch_error(error_flag,"test_calc_rayl_gnd_corr_veloc")
     CASE("--miegndcorr") 
        call test_calc_mie_gnd_corr_veloc(error_flag)
        call catch_error(error_flag,"test_calc_mie_gnd_corr_veloc")
     CASE DEFAULT
        print *,"commandline argument not recognised: ",trim(current_argument)
        print *,"possible arguments are:"
        print *,"    --raylproc"
        print *,"    --mieproc"
        print *,"    --vcog"
        print *,"    --raygndcorr"
        print *,"    --miegndcorr"
        error_flag = error_cmdline_options
        call program_abort(error_flag,"Test_HLOS_Retrieval")
     END SELECT
     !  #]
  END DO

  print *,'done'
  
  ! [#lines] routines to be tested:     called by:
  ! 22       variance_from_us_and_snr   ErrorQuantRay_ILIAD / bin_RayErrQuant_ref
  ! 16       EQRab_L1B                  ErrorQuantRay_1Bweighted
  !X51       ErrorQuantRay_1Bweighted   bin_RayErrQuant
  ! 133      ErrorQuantRay_ILIAD        bin_RayErrQuant
  ! 42       bin_RayErrQuant            Process_Rayleigh_Observations
  ! 102      bin_RayErrQuant_ref        Process_Rayleigh_Observations
  !X51       ErrorQuantMie_1Bweighted   bin_MieErrQuant
  !X102      ErrorQuantMie_core         bin_MieErrQuant
  ! 168      ErrorQuantMie_core2        bin_MieErrQuant
  ! 43       forward_model_gradient     ErrorQuantMie_core2
  ! 83       bin_MieErrQuant            Process_Mie_Observations
  ! 29       get_index_start_stop       Process_Rayleigh_Observations / Process_Mie_Observations
  ! 64       sum_with_weights           ErrorQuantRay_ILIAD /
  !                                     bin_RayErrQuant_ref / sum_with_weights_int / sum_with_weights_accd
  !                                     Process_Rayleigh_Observations / Process_Mie_Observations
  !X48       sum_with_weights_int       X 
  ! 56       sum_with_weights_accd      Process_Mie_Observations
  ! 27       spectral_nonlinear_correction  Process_Mie_Observations
  ! 15       convert_arr_to_str         Process_Rayleigh_Observations
  ! 
  ! public routines / entry points
  ! 
  ! 1202     Process_Rayleigh_Observations  main/l2bp_module.F90
  ! 1054     Process_Mie_Observations       main/l2bp_module.F90
  ! 104      calc_rayl_height_assignment    determine_vcog
  ! 33       calc_mie_height_assignment     determine_vcog
  ! 117      determine_vcog                 main/l2bp_module.F90
  ! 187      calc_rayl_ground_corr_velocity Process_Rayleigh_Observations
  ! 128      calc_mie_ground_corr_velocity  Process_Mie_Observations
  ! 

  !  #]
contains
  !--------------------------------------------
  subroutine test_proc_rayl_obs()
    !  #[ test the subroutine Process_Rayleigh_Observations

    ! local variables
    integer :: AllocStatus
    integer :: N_meas, m,  r ! N_winds, 
    integer(IntAul) :: id
    integer :: rayl_group_nr
    TYPE(RBC_DataType) :: RBC
    
    ! a struct to hold all necessary data for the processor
    TYPE(WorkingDataType) :: WorkingData
    TYPE(L2B_AuxPar_Type) :: L2B_AuxPar

    ! a struct that defines the current profile
    type(RayleighProfileType), pointer :: RayleighProfile

    ! a struct for shorter notation
    TYPE(RayleighRangeGateType), pointer :: RRG

    ! pointer to a struct that defines the current wind result
    TYPE(RayleighWindResultType), pointer :: this_wind_result
    
    ! define how the measurements are organised
    integer, parameter :: N_meas_max = 5 ! max used nr of meas.

    character(len=256) :: RBC_filename
    
    ! init
    call logmsg(log_progress, 'Starting test_proc_rayl_obs '//&
                'to test hlos retrieval (Rayleigh channel)')

    ! TODO:
    ! * move filling of L2B_AuxPar data structure with default values
    !   to its own subroutine. This makes it much easier to change
    !   one or a few parameters controlled by commandline options
    !   to enable testing different algorithms/features
    ! * move filling of WorkingData data structure with default
    !   Rayleigh values to its own subroutine for the same reason
    
    N_meas = N_meas_max
    ! N_winds = N_range_gates * N_meas
    RBC_filename = 'AE_TEST_AUX_RBC_L2_20101002T000000_20101002T002912_0001'
    id = -999
    
    ! initialise the data structures used by the program
    call Init_L2B_AuxPar(L2B_AuxPar, error_flag)
     if (error_flag .ne. no_error) return
    
    allocate(L2B_AuxPar%Data,STAT=AllocStatus)
    if (AllocStatus .ne. 0) then
       error_flag = error_allocate
       return
    end if

    call Init_L2B_AuxPar_Data(L2B_AuxPar%Data, error_flag)
    if (error_flag .ne. no_error) return
    
    call InitWorkingData(WorkingData)
    
    call AllocateMeasLevelData(WorkingData, N_Meas, error_flag)
    if (error_flag .ne. no_error) return
    
    call AllocateRaylGroupResults(WorkingData, 1, error_flag)
    if (error_flag .ne. no_error) return

    ! define a dummy grouping result
    WorkingData%Rayleigh_Group_Results(1)%first_Meas = 1
    WorkingData%Rayleigh_Group_Results(1)%last_Meas  = N_Meas

    call AddRaylProfileToGroup(WorkingData%Rayleigh_Group_Results(1),&
                               RayleighProfile, error_flag)

    ! define some constants normally given in the L1B file
    WorkingData%L1B_File_Level_Data%Frequency_to_Wind_Factor = -1.774e-7_r8_ ! [m]
    WorkingData%L1B_File_Level_Data%Rayleigh_Slope_OffNadir = 0.25_r8_ ! [MHz/km]
    WorkingData%L1B_File_Level_Data%Zero_Reference_Range_OffNadir =  0.079_r8_ ! [MHz/km]
    
    ! Fill_WorkingData on Meas level
    DO m=1,N_meas

       WorkingData%Meas_Level_Data(m)%AOCS_LOS_Velocity = 0._r8_ ! spacecraft_los_velocity_meas
       call SetDateTime(WorkingData%Meas_Level_Data(m)%meas_centroid_datetime, &
                        2017, 12, 27, 0, 23, 59.59_r8_)
       WorkingData%Meas_Level_Data(m)%RayleighMeas%ref_pulses_A_spectr_count = 100._r8_
       WorkingData%Meas_Level_Data(m)%RayleighMeas%ref_pulses_B_spectr_count = 100._r8_
       WorkingData%Meas_Level_Data(m)%RayleighMeas%ref_pulses_A_SNR = 10._r8_
       WorkingData%Meas_Level_Data(m)%RayleighMeas%ref_pulses_B_SNR = 10._r8_

       WorkingData%Meas_Level_Data(m)%copied_BRC_level_data%Measurement_Length = 2833._r8_ ! [m]
       WorkingData%Meas_Level_Data(m)%copied_BRC_Level_Data%lat_of_DEM_intersection = 50._r8_ + 0.1_r8_*m ! [deg]
       WorkingData%Meas_Level_Data(m)%copied_BRC_Level_Data%lon_of_DEM_intersection =  5._r8_ + 0.1_r8_*m ! [deg]
       WorkingData%Meas_Level_Data(m)%copied_BRC_Level_Data%alt_of_DEM_intersect_from_geoid = 0._r8_ ! [m]
       WorkingData%Meas_Level_Data(m)%copied_BRC_Level_Data%Geoid_Separation = 25._r8_ ! [m]

       ! in case ZWC_Params%ZWC_scheme_Rayleigh .eq. ZWC_scheme_use_total_L1B_corr
       ! then the only input is
       WorkingData%Meas_Level_Data(m)%copied_BRC_Level_Data%Rayl_ch_tot_zero_wind_corr = 0._r8_ ! [m/s]
       
       DO r=1,N_range_gates

          if (m .eq. 1) then
             ! add storage for the current wind result to this profile
             call AddRaylWindResultToGroup( &
                     WorkingData%Rayleigh_Group_Results(1), &
                     RayleighProfile, this_wind_result, r, error_flag)
             if (error_flag .ne. no_error) return
             
             ! assign the id number
             id = WorkingData%last_used_rayl_wind_result_id+1
             this_wind_result%wind_result_id = id
             WorkingData%last_used_rayl_wind_result_id = id
             ! mark it as a clear (no_cloud) wind
             this_wind_result%observation_type = classified_as_no_cloud
          end if
          
          RRG => WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)

          RRG%selected_scattering_ratio = 1._r8_
          RRG%T = 220.0_r8_ - 2.34_r8_*m! [K]
          RRG%p = 23.4_r8_  + 1.23_r8_*m! [Pa]
          
          RRG%Useful_Signal_Channel_A = 100._r8_ !+ 0.1234_r8_*m 
          RRG%Useful_Signal_Channel_B = 100._r8_ !- 0.0987_r8_*m
          RRG%Rayleigh_snr_channel_A = 10._r8_
          RRG%Rayleigh_snr_channel_B = 10._r8_

          RRG%weight = 1000._r8_
          RRG%lat = 50._r8_ + 0.1_r8_*m ! [deg]
          RRG%lon =  5._r8_ + 0.1_r8_*m ! [deg]

          RRG%alt_bottom_from_geoid = 2.e3_r8_*((24-r)-1) ! [m]
          RRG%alt_top_from_geoid    = 2.e3_r8_* (24-r)    ! [m]
          RRG%alt_vcog_from_geoid   = RRG%alt_bottom_from_geoid + 0.2e3_r8_ ! [m]

          RRG%satRange_bottom = 485.e3_r8_ + 1.5e3_r8_*((24-r)-1      ) ! [m]
          RRG%satRange_top    = 485.e3_r8_ + 1.5e3_r8_* (24-r)          ! [m]
          RRG%satrange_vcog   = 485.e3_r8_ + 1.5e3_r8_*((24-r)-0.5_r8_) ! [m]
          
          RRG%IncAngle_bottom = 37.2_r8_ + 0.04_r8_*((24-r)-1)       ! [deg]
          RRG%IncAngle_top    = 37.2_r8_ + 0.04_r8_* (24-r)          ! [deg]
          RRG%IncAngle_vcog   = 37.2_r8_ + 0.04_r8_*((24-r)-0.5_r8_) ! [deg]
          RRG%AziAngle = 87.3_r8_ + 0.001_r8_*m ! [deg]

          RRG%which_L2B_wind_result_id = id

       END DO
    END DO
    
    L2B_AuxPar%Data%WVM_Params%ZWC_Params%ZWC_scheme_Rayleigh = ZWC_scheme_use_total_L1B_corr

    L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%flag_cloud_Rayl_results_invalid = .true.
    L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%Do_Mie_Decontamination = .false.
    L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%LOS_min = -150._r8_ ! [m/s]
    L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%LOS_max =  150._r8_ ! [m/s]
    L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%LOS_ref_min = -150._r8_ ! [m/s]
    L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%LOS_ref_max =  150._r8_ ! [m/s]
    L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%dLOSdR_min = -500._r8_ ! [m/s]
    L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%dLOSdR_max =  500._r8_ ! [m/s]
    L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%dLOSdT_min = -0.5_r8_ ! [m/sK]
    L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%dLOSdT_max =  0.5_r8_ ! [m/sK]
    L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%dLOSdP_min = -0.01_r8_ ! [m/shPa]
    L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%dLOSdP_max =  0.01_r8_ ! [m/shPa]
    L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%dLOSdrho_min = -6.5_r8_ ! [m/s] 
    L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%dLOSdrho_max =  5.0_r8_ ! [m/s] 

    L2B_AuxPar%Data%WVM_Params%RDB_Params%Do_Rayleigh_RDB_corr = .false.
    L2B_AuxPar%Data%WVM_Params%Line_of_Sight_Wind_Flag = .false.
    
    call Load_Rayl_Brill_Tables(RBC, RBC_filename, error_flag)
    if (error_flag .ne. no_error) return
    
    rayl_group_nr = 1

    call Process_Rayleigh_Observations(WorkingData, L2B_AuxPar, RBC, rayl_group_nr, error_flag)
    if (error_flag .ne. no_error) return

    ! print the results
    this_wind_result => WorkingData%Rayleigh_Group_Results(1)%first_wind_result
    do while (associated(this_wind_result))
       call PrintRayleighWindResult(this_wind_result, "TestRaylWindResult", error_flag)
       if (error_flag .ne. no_error) return
       this_wind_result => this_wind_result%next_wind_result
    end do
    
    ! inputs for Process_Rayleigh_Observations:
    !
    ! RBC
    !
    ! WorkingData%
    ! WorkingData%Rayleigh_Group_Results(rayl_group_nr)%first_Meas
    ! WorkingData%Rayleigh_Group_Results(rayl_group_nr)%last_Meas
    !
    ! WD_RayleighWindResult%observation_type
    !
    ! WorkingData%Meas_Level_Data(m_in_group)%&
    !     AOCS_LOS_Velocity                                   [input for hlos]
    !     RayleighMeas%ref_pulses_A_spectr_count              [input for hlos]
    !     RayleighMeas%ref_pulses_B_spectr_count              [input for hlos]
    !     RayleighMeas%RangeGate(r)%alt_top_from_geoid        [?NOT USED?]
    !     RayleighMeas%RangeGate(r)%alt_bottom_from_geoid     [?NOT USED?]
    !     RayleighMeas%RangeGate(r)%Useful_Signal_Channel_A   [input for hlos; err.quant]
    !     RayleighMeas%RangeGate(r)%Useful_Signal_Channel_B   [input for hlos; err.quant]
    !     RayleighMeas%RangeGate(r)%Rayleigh_snr_channel_A    [err.quant]
    !     RayleighMeas%RangeGate(r)%Rayleigh_snr_channel_B    [err.quant]
    !     RayleighMeas%RangeGate(r)%ref_pulses_A_spectr_count [err.quant]
    !     RayleighMeas%RangeGate(r)%ref_pulses_B_spectr_count [err.quant]
    !     RayleighMeas%RangeGate(r)%ref_pulses_A_SNR          [err.quant]
    !     RayleighMeas%RangeGate(r)%ref_pulses_B_SNR          [err.quant]
    !     RayleighMeas%RangeGate(r)%selected_scattering_ratio [input for hlos]
    !     RayleighMeas%RangeGate(r)%T                         [input for hlos; height assignm]
    !     RayleighMeas%RangeGate(r)%p                         [input for hlos; height assignm]
    !     RayleighMeas%RangeGate(r)%which_L2B_wind_result_id  [needed to get weights]
    !     RayleighMeas%RangeGate(r)%weight                    [input for hlos]
    !     RayleighMeas%RangeGate(r)%lat                       [input for Integration_Length]
    !     RayleighMeas%RangeGate(r)%lon                       [input for Integration_Length]
    !     RayleighMeas%RangeGate(r)%meas_centroid_datetime    [copied over for meas start/cog/stop]
    !     copied_BRC_level_data%Measurement_Length            [input for Integration_Length]
    !
    ! WorkingData%Meas_Level_Data(meas_index_cog_int_in_group)%&
    !     copied_BRC_Level_Data%lat_of_DEM_intersection       [copied at cog]
    !     copied_BRC_Level_Data%lon_of_DEM_intersection       [copied at cog]
    !     copied_BRC_Level_Data%alt_of_DEM_intersect_from_geoid [copied at cog]
    !     copied_BRC_Level_Data%Geoid_Separation              [copied at cog]
    !     copied_BRC_Level_Data%Rayl_ch_tot_zero_wind_corr    [ground corr]
    !     copied_BRC_Level_Data%Rayleigh_ground_corr_velocity [ground corr]
    !     copied_BRC_Level_Data%HBE_Rayl_grnd_corr_vel        [ground corr]
    !     copied_BRC_Level_Data%Mie_ground_corr_velocity      [ground corr]
    !     copied_BRC_Level_Data%HBE_Mie_grnd_corr_vel         [ground corr]
    !     RayleighMeas%RangeGate(r)%lat                       [copied at cog]
    !     RayleighMeas%RangeGate(r)%lon                       [copied at cog]
    !     meas_centroid_datetime                              [copied at cog]
    !     RayleighMeas%RangeGate(r)%alt_bottom_from_geoid     [height assignm]
    !     RayleighMeas%RangeGate(r)%alt_top_from_geoid        [height assignm]
    !     RayleighMeas%RangeGate(r)%alt_vcog_from_geoid       [copied at cog]
    !     RayleighMeas%RangeGate(r)%SatRange_bottom           [RDB corr]
    !     RayleighMeas%RangeGate(r)%SatRange_top              [RDB corr]
    !     RayleighMeas%RangeGate(r)%satrange_vcog             [RDB corr]
    !     RayleighMeas%RangeGate(r)%IncAngle_VCOG             [input for hlos]
    !     RayleighMeas%RangeGate(r)%AziAngle                  [height assignm]
    !     RayleighMeas%RangeGate(r)%IncAngle_Bottom           [height assignm]
    !     RayleighMeas%RangeGate(r)%IncAngle_Top              [height assignm]
    !
    ! WorkingData%L1B_File_Level_Data%&
    !     Rayleigh_Slope_OffNadir            [RDB]
    !     Zero_Reference_Range_OffNadir      [RDB]
    !     Error_Quantifiers%Mie_Err_Quant_K1 [err.quant mie]
    !     Error_Quantifiers%Mie_Err_Quant_K2 [err.quant mie]
    !     Error_Quantifiers%Mie_Err_Quant_K3 [err.quant mie]
    !     frequency_to_wind_factor           [err.quant mie]
    !     Mie_Radiometric_Gain               [err.quant mie]
    !  
    ! L2B_AuxPar
    ! in case ZWC_Params%ZWC_scheme_Rayleigh .eq. ZWC_scheme_use_total_L1B_corr
    ! then the only input is
    ! WorkingData%Meas_Level_Data(m)%copied_BRC_Level_Data%Rayl_ch_tot_zero_wind_corr    
    !
    ! L2B_AuxPar%Data%WVM_Params%ZWC_Params
    ! 
    ! L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%Do_Mie_Decontamination
    ! L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%LOS_min
    ! L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%LOS_max
    ! L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%LOS_ref_min
    ! L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%LOS_ref_max
    ! L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%dLOSdR_min
    ! L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%dLOSdR_max
    ! L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%dLOSdT_min
    ! L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%dLOSdT_max
    ! L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%dLOSdP_min
    ! L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%dLOSdP_max
    ! L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%dLOSdrho_min
    ! L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%dLOSdrho_max
    ! L2B_AuxPar%Data%WVM_Params%RDB_Params%Do_Rayleigh_RDB_corr
    ! L2B_AuxPar%Data%WVM_Params%Line_of_Sight_Wind_Flag
    ! L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%flag_cloud_Rayl_results_invalid
    
    ! outputs are collected in:
    ! WD_RayleighWindResult =>
    ! WorkingData%Rayleigh_Group_Results(rayl_group_nr)%first_wind_result
    ! 
    ! WD_RayleighWindResult%which_range_bin
    ! WD_RayleighWindResult%wind_result_id
    ! WD_RayleighWindResult%lat_start
    ! WD_RayleighWindResult%lat_cog
    ! WD_RayleighWindResult%lat_stop
    ! WD_RayleighWindResult%lon_start
    ! WD_RayleighWindResult%lon_cog
    ! WD_RayleighWindResult%lon_stop
    ! WD_RayleighWindResult%datetime_start
    ! WD_RayleighWindResult%datetime_cog
    ! WD_RayleighWindResult%datetime_stop
    ! WD_RayleighWindResult%Integration_Length
    ! WD_RayleighWindResult%meas_index_cog_int_in_group
    ! WD_RayleighWindResult%lat_of_DEM_intersection
    ! WD_RayleighWindResult%lon_of_DEM_intersection
    ! WD_RayleighWindResult%alt_of_DEM_intersect_from_geoid
    ! WD_RayleighWindResult%Geoid_Separation
    ! WD_RayleighWindResult%alt_bottom_from_geoid
    ! WD_RayleighWindResult%alt_top_from_geoid
    ! WD_RayleighWindResult%alt_vcog_from_geoid 
    ! WD_RayleighWindResult%satrange_bottom
    ! WD_RayleighWindResult%satrange_top
    ! WD_RayleighWindResult%satrange_vcog
    ! WD_RayleighWindResult%ground_corr_velocity
    ! WD_RayleighWindResult%T_ref
    ! WD_RayleighWindResult%p_ref
    ! WD_RayleighWindResult%flags1
    ! WD_RayleighWindResult%flags2
    ! WD_RayleighWindResult%flags3
    ! WD_RayleighWindResult%rho
    ! WD_RayleighWindResult%hlos_cog
    ! WD_RayleighWindResult%hlos_error
    ! WD_RayleighWindResult%AziAngle
    ! WD_RayleighWindResult%IncAngle_Bottom
    ! WD_RayleighWindResult%IncAngle_VCOG
    ! WD_RayleighWindResult%IncAngle_Top
    ! WD_RayleighWindResult%LOS_Sat_Velocity
    ! WD_RayleighWindResult%Validity_Flag
    ! WD_RayleighWindResult%dHLOS_dP
    ! WD_RayleighWindResult%dHLOS_dT
    ! WD_RayleighWindResult%dHLOS_drho
    ! WD_RayleighWindResult%rho
    
    ! clean up memory
    call DeleteWorkingData(WorkingData, error_flag)
    if (error_flag .ne. no_error) return
    
    call Unload_Rayl_Brill_Tables(RBC)

    call Delete_L2B_AuxPar(L2B_AuxPar)

    call logmsg(log_progress, &
         'Finished testing hlos retrieval (Rayleigh channel)')
    
  end subroutine test_proc_rayl_obs
    !  #]
  subroutine test_proc_mie_obs()
    !  #[ test the subroutine Process_Mie_Observations

    ! local variables
    integer :: AllocStatus
    integer :: N_meas, m, r ! N_winds, 
    integer(IntAul) :: id
    integer :: mie_group_nr
    
    ! a struct to hold all necessary data for the processor
    TYPE(WorkingDataType) :: WorkingData
    TYPE(L2B_AuxPar_Type) :: L2B_AuxPar

    ! a struct that defines the current profile
    type(MieProfileType), pointer :: MieProfile

    ! a struct for shorter notation
    TYPE(MieRangeGateType), pointer :: MRG

    ! pointer to a struct that defines the current wind result
    TYPE(MieWindResultType), pointer :: this_wind_result
    
    ! define how the measurements are organised
    integer, parameter :: N_meas_max = 5 ! max used nr of meas.
    
     ! init
    print *, 'Start testing hlos retrieval (Mie channel)'

    ! TODO:
    ! * move filling of L2B_AuxPar data structure with default values
    !   to its own subroutine. This makes it much easier to change
    !   one or a few parameters controlled by commandline options
    !   to enable testing different algorithms/features
    ! * move filling of WorkingData data structure with default
    !   Rayleigh values to its own subroutine for the same reason

    N_meas = N_meas_max
    ! N_winds = N_range_gates * N_meas
    id = -999

    ! initialise the data structures used by the program
    call Init_L2B_AuxPar(L2B_AuxPar, error_flag)
    if (error_flag .ne. no_error) return
    
    allocate(L2B_AuxPar%Data,STAT=AllocStatus)
    if (AllocStatus .ne. 0) &
         call program_abort(error_allocate,"Test_HLOS_Retrieval")
    
    call Init_L2B_AuxPar_Data(L2B_AuxPar%Data, error_flag)
    if (error_flag .ne. no_error) return
    
    call InitWorkingData(WorkingData)

    call AllocateMeasLevelData(WorkingData, N_Meas, error_flag)
    if (error_flag .ne. no_error) return

    call AllocateMieGroupResults(WorkingData, 1, error_flag)
    if (error_flag .ne. no_error) return

    ! define a dummy grouping result
    WorkingData%Mie_Group_Results(1)%first_Meas = 1
    WorkingData%Mie_Group_Results(1)%last_Meas  = N_Meas
    
    call AddMieProfileToGroup(WorkingData%Mie_Group_Results(1),&
                              MieProfile, error_flag)

    ! define some constants normally given in the L1B file
    WorkingData%L1B_File_Level_Data%Frequency_to_Wind_Factor = -1.774e-7_r8_ ! [m]
    WorkingData%L1B_File_Level_Data%Mie_Slope_OffNadir = 6.4e-2_r8_ ! [MHz/km]
    WorkingData%L1B_File_Level_Data%Zero_Reference_Range_OffNadir =  501.21_r8_ ! [MHz/km]
    WorkingData%L1B_File_Level_Data%Tripod_Obscur_Corr(:) = &
         (/ 1.00_r8_, 0.95_r8_, 0.95_r8_, 0.99_r8_, 0.98_r8_, 0.92_r8_, 0.93_r8_, 0.88_r8_, &
            0.95_r8_, 0.99_r8_, 0.99_r8_, 1.00_r8_, 0.99_r8_, 1.00_r8_, 1.00_r8_, 1.00_r8_ /)
 
    WorkingData%L1B_File_Level_Data%Mie_Ref_Pulse_Zero_Freq = 8.5_r8_
    WorkingData%L1B_File_Level_Data%Mie_Meas_Zero_Freq = 8.5_r8_
    WorkingData%L1B_File_Level_Data%Ref_Pulse_Mean_Sensitivity =  -1.0334e-8_r8_
    WorkingData%L1B_File_Level_Data%Meas_Mean_Sensitivity = -1.0319-8_r8_

    ! allocate the threshold profiles
    allocate(WorkingData%L1B_File_Level_Data%mie_meas_nonlin_correct_data,&
             WorkingData%L1B_File_Level_Data%mie_intref_nonlin_correct_data,&
             STAT=AllocStatus)
    if (AllocStatus .ne. 0) then
       call logmsg(log_error,"Allocation failure for nonlin_correct profiles")
       call program_abort(error_allocate,"Test_HLOS_Retrieval")
    end if
    
    ! fill these profiles
    call init_profile( &
         WorkingData%L1B_File_Level_Data%mie_meas_nonlin_correct_data, &
         (/ 3.33_r8_, 13.40_r8_ /), & ! raw_response
         (/ -1.00E-3_r8_, -5.32E-3_r8_ /), & ! correction
         size=2, & ! num. elements in incoming profile
         name="meas_correction_data", &
         error_flag=error_flag,&
         interpolation_type      = interp_type_linear,&
         extrapolation_type_up   = extrap_type_none, &
         extrapolation_type_down = extrap_type_none)
    if (error_flag .ne. no_error) return

    call init_profile( &
         WorkingData%L1B_File_Level_Data%mie_intref_nonlin_correct_data, &
         (/ 3.33_r8_, 13.40_r8_ /), & ! raw_response
         (/ -1.16E-3_r8_, -5.46E-3_r8_ /), & ! correction
         size=2, & ! num. elements in incoming profile
         name="meas_correction_data", &
         error_flag=error_flag,&
         interpolation_type      = interp_type_linear,&
         extrapolation_type_up   = extrap_type_none, &
         extrapolation_type_down = extrap_type_none)
    if (error_flag .ne. no_error) return

!%SNR_threshold    = 10._r8_
    WorkingData%L1B_File_Level_Data%Mie_Core_Pars_To_Use%start_FWHM = 1.61_r8_
    WorkingData%L1B_File_Level_Data%Mie_Core_Pars_To_Use%residual_error_threshold = 1.0e-3_r8_
    WorkingData%L1B_File_Level_Data%Mie_Core_Pars_To_Use%max_iterations_Lorentz_fit = 30
    WorkingData%L1B_File_Level_Data%Mie_Core_Pars_To_Use%FWHM_upper_threshold = 2.30_r8_
    WorkingData%L1B_File_Level_Data%Mie_Core_Pars_To_Use%FWHM_lower_threshold = 1.00_r8_
    WorkingData%L1B_File_Level_Data%Mie_Core_Pars_To_Use%peak_height_upper_threshold = 1.60_r8_
    WorkingData%L1B_File_Level_Data%Mie_Core_Pars_To_Use%peak_height_lower_threshold = 0.90_r8_
    WorkingData%L1B_File_Level_Data%Mie_Core_Pars_To_Use%peak_location_threshold = 1.00_r8_
    WorkingData%L1B_File_Level_Data%Mie_Core_Pars_To_Use%nonlinear_opt_threshold = 1.00e-3_r8_
    WorkingData%L1B_File_Level_Data%Mie_Core_Pars_To_Use%max_iterations_nonlin_opt = 50
    WorkingData%L1B_File_Level_Data%Mie_Core_Pars_To_Use%num_spectral_sub_samples = 5

    ! copy meas. setings to intref settings
    WorkingData%L1B_File_Level_Data%Mie_Core_Pars_To_Use_rp = WorkingData%L1B_File_Level_Data%Mie_Core_Pars_To_Use
    
    WorkingData%L1B_File_Level_Data%Error_Quantifiers%Mie_Err_Quant_K1 = 1._r8_
    WorkingData%L1B_File_Level_Data%Error_Quantifiers%Mie_Err_Quant_K2 = 0._r8_
    WorkingData%L1B_File_Level_Data%Error_Quantifiers%Mie_Err_Quant_K3 = 1._r8_
    WorkingData%L1B_File_Level_Data%Mie_Radiometric_Gain = 0.8856_r8_
    
    ! Fill_WorkingData on Meas level
    DO m=1,N_meas
       WorkingData%Meas_Level_Data(m)%AOCS_LOS_Velocity = 0._r8_ ! spacecraft_los_velocity_meas
       call SetDateTime(WorkingData%Meas_Level_Data(m)%meas_centroid_datetime, &
                        2017, 12, 27, 0, 23, 59.59_r8_)

       WorkingData%Meas_Level_Data(m)%MieMeas%ref_pulses_spectr_count(:) = &
!            (/ 1799_i4_, 1799_i4_, 1815_i4_, 1815_i4_, 1815_i4_, &
!               1815_i4_, 1815_i4_, 1814_i4_, 1814_i4_, 2155_i4_, &
!               2787_i4_, 1955_i4_, 1845_i4_, 1815_i4_, 1815_i4_, &
!               1815_i4_, 1815_i4_, 1815_i4_, 1799_i4_, 1799_i4_ /)
!
            (/ 1798_i4_, 1799_i4_, 1837_i4_, 1848_i4_, 1858_i4_, &
               1884_i4_, 1929_i4_, 2039_i4_, 2373_i4_, 3414_i4_, &
               3459_i4_, 2408_i4_, 2048_i4_, 1936_i4_, 1885_i4_, &
               1862_i4_, 1845_i4_, 1838_i4_, 1795_i4_, 1793_i4_ /)
       
       WorkingData%Meas_Level_Data(m)%copied_BRC_level_data%Measurement_Length = 2833._r8_ ! [m]
       WorkingData%Meas_Level_Data(m)%copied_BRC_level_data%lat_of_DEM_intersection = 50._r8_ + 0.1_r8_*m ! [deg]
       WorkingData%Meas_Level_Data(m)%copied_BRC_level_data%lon_of_DEM_intersection =  5._r8_ + 0.1_r8_*m ! [deg]
       WorkingData%Meas_Level_Data(m)%copied_BRC_level_data%alt_of_DEM_intersect_from_geoid = 0._r8_ ! [m]
       WorkingData%Meas_Level_Data(m)%copied_BRC_level_data%Geoid_Separation = 25._r8_ ! [m]

       ! in case ZWC_Params%ZWC_scheme_Mie .eq. ZWC_scheme_use_total_L1B_corr
       ! then the only needed input is:
       WorkingData%Meas_Level_Data(m)%copied_BRC_level_data%Mie_ch_tot_zero_wind_corr = 0._r8_ ! [m/s]

       ! fill range gate data
       DO r=1,N_range_gates

          if (m .eq. 1) then
             ! add storage for the current wind result to this profile
             call AddMieWindResultToGroup( &
                     WorkingData%Mie_Group_Results(1), &
                     MieProfile, this_wind_result, r, error_flag)
             if (error_flag .ne. no_error) return

             ! assign the id number
             id = WorkingData%last_used_mie_wind_result_id+1
             this_wind_result%wind_result_id = id
             WorkingData%last_used_mie_wind_result_id = id
             ! mark it as a cloudy wind
             this_wind_result%observation_type = classified_as_cloud
          end if

          MRG => WorkingData%Meas_Level_Data(m)%MieMeas%RangeGate(r)
          
          MRG%spectrometer_count(:) = &
!               (/ 1799_i4_, 1799_i4_, 1815_i4_, 1815_i4_, 1815_i4_, &
!                  1815_i4_, 1815_i4_, 1814_i4_, 1814_i4_, 1855_i4_, &
!                  1815_i4_, int(2202+2*r, i4_), int(2787+2*m, i4_), 1853_i4_, 1815_i4_, &
!                  1815_i4_, 1815_i4_, 1815_i4_, 1799_i4_, 1799_i4_ /)

               (/ 1798_i4_, 1804_i4_, 1816_i4_, 1813_i4_, 1828_i4_, &
                  1834_i4_, 1832_i4_, 1826_i4_, 1829_i4_, 1848_i4_, &
                  1908_i4_, 2062_i4_, 1950_i4_, 1869_i4_, 1853_i4_, &
                  1826_i4_, 1838_i4_, 1822_i4_, 1798_i4_, 1795_i4_ /)

          MRG%weight = 1000._r8_
          MRG%lat = 50._r8_ + 0.1_r8_*m ! [deg]
          MRG%lon =  5._r8_ + 0.1_r8_*m ! [deg]

          MRG%alt_bottom_from_geoid = 1.e3_r8_*((24-r)-1) ! [m]
          MRG%alt_top_from_geoid    = 1.e3_r8_* (24-r)    ! [m]
          MRG%alt_vcog_from_geoid   = MRG%alt_bottom_from_geoid + 0.2e3_r8_ ! [m]
          
          MRG%satRange_bottom = 485.e3_r8_ + 0.7e3_r8_*((24-r)-1      ) ! [m]
          MRG%satRange_top    = 485.e3_r8_ + 0.7e3_r8_* (24-r)          ! [m]
          MRG%satrange_vcog   = 485.e3_r8_ + 0.7e3_r8_*((24-r)-0.5_r8_) ! [m]

          MRG%IncAngle_bottom = 37.2_r8_ + 0.04_r8_*((24-r)-1)       ! [deg]
          MRG%IncAngle_top    = 37.2_r8_ + 0.04_r8_* (24-r)          ! [deg]
          MRG%IncAngle_vcog   = 37.2_r8_ + 0.04_r8_*((24-r)-0.5_r8_) ! [deg]
          MRG%AziAngle = 87.3_r8_ + 0.001_r8_*m ! [deg]

          MRG%which_L2B_wind_result_id = id
       END DO
    END DO

    mie_group_nr = 1
    
    L2B_AuxPar%Data%WVM_Params%ZWC_Params%ZWC_scheme_Mie = ZWC_scheme_use_total_L1B_corr

    L2B_AuxPar%Data%WVM_Params%Mie_Algorithm_Params%flag_clear_Mie_results_invalid = .true.
    L2B_AuxPar%Data%WVM_Params%Mie_Algorithm_Params%Offset_Subtr_Col20_Weight = 1.0_r8_
    L2B_AuxPar%Data%WVM_Params%Mie_Algorithm_Params%Skip_Mie_Non_Linearity_Corr = .false.
    L2B_AuxPar%Data%WVM_Params%Mie_Algorithm_Params%Use_Ref_Pulse_Zero_Freq = .false.
    L2B_AuxPar%Data%WVM_Params%Mie_Algorithm_Params%Use_Meas_Zero_Freq = .true.

    allocate(L2B_AuxPar%Data%WVM_Params%Mie_Algorithm_Params%SNR_Threshold(3), &
             STAT=AllocStatus)
    if (AllocStatus .ne. 0) then
       call logmsg(log_error,"Allocation failure for SNR_threshold profiles")
       call program_abort(error_allocate,"Test_HLOS_Retrieval")
    end if
    
    L2B_AuxPar%Data%WVM_Params%Mie_Algorithm_Params%SNR_Threshold(:)%Altitude_Low = (/ -1._r8_, 0._r8_, 16._r8_ /) ! [km]
    L2B_AuxPar%Data%WVM_Params%Mie_Algorithm_Params%SNR_Threshold(:)%Altitude_High = (/ 2._r8_, 16._r8_, 40._r8_ /) ! [km]
    L2B_AuxPar%Data%WVM_Params%Mie_Algorithm_Params%SNR_Threshold(:)%Altitude_Reference = Altitude_Reference_Geoid
    L2B_AuxPar%Data%WVM_Params%Mie_Algorithm_Params%SNR_Threshold(:)%Threshold_Value = (/ 17._r8_, 10._r8_, 10._r8_ /)
    
    L2B_AuxPar%Data%WVM_Params%RDB_Params%Do_Mie_RDB_corr = .false.
    L2B_AuxPar%Data%WVM_Params%Line_of_Sight_Wind_Flag = .false.
    
    mie_group_nr = 1

    call Process_Mie_Observations(WorkingData, L2B_AuxPar, mie_group_nr, error_flag)
    if (error_flag .ne. no_error) return

    ! print the results
    this_wind_result => WorkingData%Mie_Group_Results(1)%first_wind_result
    do while (associated(this_wind_result))
       call PrintMieWindResult(this_wind_result, "TestMieWindResult", error_flag)
       if (error_flag .ne. no_error) return
       this_wind_result => this_wind_result%next_wind_result
    end do
    
! mie_group_nr

    ! inputs for Process_Mie_Observations:

    ! WorkingData%
    ! WorkingData%Mie_Group_Results(mie_group_nr)%last_Meas
    ! WorkingData%Mie_Group_Results(mie_group_nr)%first_Meas

    ! WorkingData%Meas_Level_Data(m_in_group)%&
    !     AOCS_LOS_Velocity
    !     meas_centroid_datetime
    !
    !
    ! WorkingData%L1B_File_Level_Data%
    !     Tripod_Obscur_Corr(:)
    !     Mie_Ref_Pulse_Zero_Freq
    !     Mie_Meas_Zero_Freq
    !     Ref_Pulse_Mean_Sensitivity
    !     Meas_Mean_Sensitivity
    !     frequency_to_wind_factor
    !     Mie_Slope_OffNadir
    !     Zero_Reference_Range_OffNadir
    !     mie_meas_nonlin_correct_data
    !     mie_intref_nonlin_correct_data
    !
    ! WorkingData%L1B_File_Level_Data%Mie_Core_Pars_To_Use%&
    !     start_FWHM
    !     residual_error_threshold
    !     max_iterations_Lorentz_fit
    !     FWHM_upper_threshold
    !     FWHM_lower_threshold
    !     peak_height_upper_threshold
    !     peak_height_lower_threshold
    !     peak_location_threshold
    !     nonlinear_opt_threshold
    !     max_iterations_nonlin_opt
    !     num_spectral_sub_samples
    !
    ! WorkingData%Meas_Level_Data(m_in_group)%copied_BRC_level_data%&
    !     Measurement_Length
    !     lat_of_DEM_intersection
    !     lon_of_DEM_intersection
    !     alt_of_DEM_intersect_from_geoid
    !     Geoid_Separation
    !     
    !     
    ! WorkingData%Meas_Level_Data(m_in_group)%MieMeas%&
    !     ref_pulses_spectr_count(:)
    ! WorkingData%Meas_Level_Data(m_in_group)%MieMeas%RangeGate(r)%&
    !     spectrometer_count(:)
    !     which_L2B_wind_result_id
    !     weight
    !     lat
    !     lon
    !     alt_bottom_from_geoid
    !     alt_vcog_from_geoid
    !     alt_top_from_geoid
    !     SatRange_bottom
    !     satrange_vcog
    !     SatRange_top
    !     IncAngle_Bottom
    !     IncAngle_VCOG
    !     IncAngle_Top
    !     AziAngle
    
    ! L2B_AuxPar%
    ! L2B_AuxPar%Data%WVM_Params%Mie_Algorithm_Params%&
    !     Offset_Subtr_Col20_Weight
    !     Skip_Mie_Non_Linearity_Corr
    !     Use_Ref_Pulse_Zero_Freq
    !     Use_Meas_Zero_Freq)
    !     flag_clear_Mie_results_invalid
    !     SNR_Threshold(:)%Altitude_Low
    !     SNR_Threshold(:)%Altitude_High
    !     SNR_Threshold(:)%Altitude_Reference
    !     SNR_Threshold(:)%Threshold_Value
    !
    ! L2B_AuxPar%Data%WVM_Params%RDB_Params%Do_Mie_RDB_corr
    !
    ! L2B_AuxPar%Data%WVM_Params%Line_of_Sight_Wind_Flag
    
    ! inputs for calc_mie_ground_corr_velocity
    !
    ! WorkingData%Meas_Level_Data(meas_index_cog_int_in_group)
    ! L2B_AuxPar%Data%WVM_Params%ZWC_Params
    ! in case:
    !     ZWC_Params%ZWC_scheme_Mie = ZWC_scheme_use_total_L1B_corr
    ! then the only needed input is:
    !     WD_Meas_Level_Data%copied_BRC_level_data%Mie_ch_tot_zero_wind_corr
    
    !    ErrorQuantMie_1Bweighted(WorkingData, ...)
    !    ErrorQuantMie_core(WorkingData, L2B_AuxPar, ...)
    !    ErrorQuantMie_core2(WorkingData, L2B_AuxPar, ...)
    ! use:
    !
    ! WorkingData%L1B_File_Level_Data%Error_Quantifiers%Mie_Err_Quant_K1
    ! WorkingData%L1B_File_Level_Data%Error_Quantifiers%Mie_Err_Quant_K2
    ! WorkingData%L1B_File_Level_Data%Error_Quantifiers%Mie_Err_Quant_K3
    ! WorkingData%L1B_File_Level_Data%frequency_to_wind_factor
    ! WorkingData%L1B_File_Level_Data%Mie_Radiometric_Gain
    ! and
    ! L2B_AuxPar%Data%WVM_Params%Line_of_Sight_Wind_Flag
    
    ! outputs are collected in:
    !
    ! WD_MieWindResult =>
    ! WorkingData%Mie_Group_Results(mie_group_nr)%first_wind_result
    ! WD_MieWindResult%which_range_bin
    ! WD_MieWindResult%wind_result_id
    ! WD_MieWindResult%lat_start
    ! WD_MieWindResult%lat_cog
    ! WD_MieWindResult%lat_stop
    ! WD_MieWindResult%lon_start
    ! WD_MieWindResult%lon_cog 
    ! WD_MieWindResult%lon_stop
    ! WD_MieWindResult%datetime_start
    ! WD_MieWindResult%datetime_cog
    ! WD_MieWindResult%datetime_stop
    ! WD_MieWindResult%Integration_Length
    ! WD_MieWindResult%meas_index_cog_int_in_group
    ! WD_MieWindResult%lat_of_DEM_intersection
    ! WD_MieWindResult%lon_of_DEM_intersection
    ! WD_MieWindResult%alt_of_DEM_intersect_from_geoid
    ! WD_MieWindResult%Geoid_Separation
    ! WD_MieWindResult%alt_bottom_from_geoid
    ! WD_MieWindResult%alt_vcog_from_geoid
    ! WD_MieWindResult%alt_top_from_geoid
    ! WD_MieWindResult%satrange_bottom
    ! WD_MieWindResult%satrange_vcog
    ! WD_MieWindResult%satrange_top
    ! WD_MieWindResult%ground_corr_velocity
    ! WD_MieWindResult%Fitting_Amplitude
    ! WD_MieWindResult%Fitting_Residual
    ! WD_MieWindResult%Fitting_Offset
    ! WD_MieWindResult%Fitting_FWHM
    ! WD_MieWindResult%RefPulse_Fitting_Amplitude
    ! WD_MieWindResult%RefPulse_Fitting_Residual
    ! WD_MieWindResult%RefPulse_Fitting_Offset
    ! WD_MieWindResult%RefPulse_Fitting_FWHM
    ! WD_MieWindResult%flags1
    ! WD_MieWindResult%flags2
    ! WD_MieWindResult%flags3
    ! WD_MieWindResult%hlos_cog
    ! WD_MieWindResult%hlos_error
    ! WD_MieWindResult%AziAngle
    ! WD_MieWindResult%IncAngle_Bottom
    ! WD_MieWindResult%IncAngle_VCOG
    ! WD_MieWindResult%IncAngle_Top
    ! WD_MieWindResult%LOS_Sat_Velocity
    ! WD_MieWindResult%Validity_Flag
    ! WD_MieWindResult%SNR
    ! WD_MieWindResult%SNR_threshold_to_apply

    ! clean up memory
    call DeleteWorkingData(WorkingData, error_flag)
    if (error_flag .ne. no_error) return
    
    call Delete_L2B_AuxPar(L2B_AuxPar)

    print *, 'Finished testing hlos retrieval (Mie channel)'
    
  end subroutine test_proc_mie_obs
    !  #]
  !--------------------------------------------
  subroutine test_determine_vcog(error_flag)
    !  #[ test the subroutine determine_vcog
    ! this routine normally is called from main/l2bp_module.F90
    integer, intent(out) :: error_flag
    
    ! local variables
    TYPE(WorkingDataType) :: WorkingData
    TYPE(L2B_AuxPar_Type) :: L2B_AuxPar
    TYPE(RayleighRangeGateType), pointer :: WD_Rayl_Rangegate
    TYPE(MieRangeGateType),      pointer :: WD_Mie_Rangegate
    integer :: c, m, r
    integer :: AllocStatus
    character(len=25) :: txt_m, txt_r
    !
    ! define how the measurements are organised
    
    ! (test using 1 measurement
    integer, parameter :: N_meas = 1
    integer, parameter :: N_cases = 3
    
    ! initialise the variables and data structures used by the program  
    error_flag = no_error
    call InitMolScatModule()

    call InitWorkingData(WorkingData)

    call AllocateMeasLevelData(WorkingData, N_Meas, error_flag)
    if (error_flag .ne. no_error) return

    call Init_L2B_AuxPar(L2B_AuxPar, error_flag)
    if (error_flag .ne. no_error) return
    
    allocate(L2B_AuxPar%Data,STAT=AllocStatus)
    if (AllocStatus .ne. 0) then
       print *,'Allocation error in test_determine_vcog'
       error_flag = error_allocate
       return
    end if

    call Init_L2B_AuxPar_Data(L2B_AuxPar%Data, error_flag)
    if (error_flag .ne. no_error) return

    ! we have just one Mie vcog algorithm, so no need to vary it
    print *,'Using: Mie_HghtAss_Meth_UseFixedWeight'
    print *,'with: Mie_Height_Weight_Upper = 0.5'
    L2B_AuxPar%Data%WVM_Params%&
         Mie_Algorithm_Params%Mie_Height_Assignment_Method = &
             Mie_HghtAss_Meth_UseFixedWeight
    L2B_AuxPar%Data%WVM_Params%Mie_Algorithm_Params%&
         Mie_Height_Weight_Upper = 0.5
    
    case_loop: DO c = 1, N_cases
    
       select case(c)
       case(1)
          print *,'Using: Rayl_HghtAssMeth_Calc_From_P_T'
          L2B_AuxPar%Data%WVM_Params%&
               RBC_Algorithm_Params%Rayleigh_Height_Assignm_Method = &
                   Rayl_HghtAssMeth_Calc_From_P_T
       case(2)
          print *,'Using: Rayl_HghtAssMeth_Climatological'
          L2B_AuxPar%Data%WVM_Params%&
               RBC_Algorithm_Params%Rayleigh_Height_Assignm_Method = &
                   Rayl_HghtAssMeth_Climatological
       case(3)
          print *,'Using: Rayl_HghtAssMeth_UseFixedWeight'
          print *,'with: Rayleigh_Height_Weight_Upper = 0.4'
          L2B_AuxPar%Data%WVM_Params%&
               RBC_Algorithm_Params%Rayleigh_Height_Assignm_Method = &
                   Rayl_HghtAssMeth_UseFixedWeight
          L2B_AuxPar%Data%WVM_Params%RBC_Algorithm_Params%&
               Rayleigh_Height_Weight_Upper = 0.4
       end select
          
       meas_loop: DO m=1,N_meas
          bin_loop: DO r=1,N_range_gates
             WD_Rayl_Rangegate => WorkingData%Meas_Level_Data(m)%&
                                              RayleighMeas%Rangegate(r)
             WD_Mie_Rangegate  => WorkingData%Meas_Level_Data(m)%&
                                              MieMeas%Rangegate(r)

             ! special tests:
             ! for r=1, 9 and 17 the rangegate gets a zero bin size
             ! for r=2, 10 and 18 the values of p, T are set to missing

             if ( (r .eq. 1) .or. (r .eq. 9) .or. (r .eq. 17) ) then
                ! exception (undefined rangebin, this happens for A2D data)
                WD_Rayl_Rangegate%alt_top_from_geoid    = 0._r8_
                WD_Rayl_Rangegate%alt_bottom_from_geoid = 0._r8_
                WD_Mie_Rangegate%alt_top_from_geoid     = 0._r8_
                WD_Mie_Rangegate%alt_bottom_from_geoid  = 0._r8_
             else
                ! normal situation (a well defined rangebin)
                WD_Rayl_Rangegate%alt_bottom_from_geoid = (24-r)*1.e3_r8_
                WD_Rayl_Rangegate%alt_top_from_geoid = &
                     WD_Rayl_Rangegate%alt_bottom_from_geoid + 1.e3_r8_
                WD_Mie_Rangegate%alt_bottom_from_geoid = (24-r)*1.e3_r8_
                WD_Mie_Rangegate%alt_top_from_geoid = &
                     WD_Mie_Rangegate%alt_bottom_from_geoid + 1.e3_r8_
             end if

             WD_Rayl_Rangegate%SatRange_bottom = 312.e3_r8_ + (24-r)*1.25e3_r8_
             WD_Rayl_Rangegate%SatRange_top = &
                  WD_Rayl_Rangegate%SatRange_bottom + 1.25e3_r8_
             WD_Mie_Rangegate%SatRange_bottom  = 312.e3_r8_ + (24-r)*1.25e3_r8_
             WD_Mie_Rangegate%SatRange_top =  &
                  WD_Mie_Rangegate%SatRange_bottom + 1.25e3_r8_
    
             WD_Rayl_Rangegate%IncAngle_bottom = 37.0_r8_ + (24-r)*0.1_r8_
             WD_Rayl_Rangegate%IncAngle_top = &
                  WD_Rayl_Rangegate%IncAngle_bottom + 0.1_r8_
             WD_Mie_Rangegate%IncAngle_bottom  = 37.0_r8_ + (24-r)*0.1_r8_
             WD_Mie_Rangegate%IncAngle_top = &
                  WD_Mie_Rangegate%IncAngle_bottom + 0.1_r8_

             if ( (r .eq. 2) .or. (r .eq. 10) .or. (r .eq. 18) ) then
                WD_Rayl_Rangegate%p = missing_indicator_FAdoxy
                WD_Rayl_Rangegate%T = missing_indicator_FAdoxy
             else
                WD_Rayl_Rangegate%p = 850.e2_r8_ ! [Pa]
                WD_Rayl_Rangegate%T = 273._r8_ ! [K]
             end if
          END DO bin_loop
       END DO meas_loop

       ! test the routine
       call determine_vcog(WorkingData, L2B_AuxPar, error_flag)
       if (error_flag .ne. no_error) return

       print *,'REALACC(12)'
       DO m=1,N_meas
          write(txt_m, *, err=999) m
          DO r=1,N_range_gates
             write(txt_r, *, err=999) r

             WD_Rayl_Rangegate => WorkingData%Meas_Level_Data(m)%&
                                              RayleighMeas%Rangegate(r)
             WD_Mie_Rangegate  => WorkingData%Meas_Level_Data(m)%&
                                              MieMeas%Rangegate(r)
             
             ! print the results
             print *,'vcog results for meas = '//trim(adjustl(txt_m))//&
                  ' rangebin = '//trim(adjustl(txt_r))
             print *,'Rayleigh channel:'
             print *,'    alt_vcog_from_geoid = ', &
                  WD_Rayl_Rangegate%alt_vcog_from_geoid
             print *,'    satrange_vcog       = ', &
                  WD_Rayl_Rangegate%satrange_vcog
             print *,'    IncAngle_vcog       = ', &
                  WD_Rayl_Rangegate%IncAngle_vcog
             
             print *,'Mie channel:'
             print *,'    alt_vcog_from_geoid = ', &
                  WD_Mie_Rangegate%alt_vcog_from_geoid
             print *,'    satrange_vcog       = ', &
                  WD_Mie_Rangegate%satrange_vcog
             print *,'    IncAngle_vcog       = ', &
                  WD_Mie_Rangegate%IncAngle_vcog
          END DO
       END DO
       print *,'ENDREALACC'
       
    END DO case_loop

    ! free allocated memory when done
    call DeleteWorkingData(WorkingData, error_flag)
    if (error_flag .ne. no_error) return
    
    call Delete_L2B_AuxPar(L2B_AuxPar)
    
    return

999 print *,"ERROR in test_determine_vcog:"
    print *,"Conversion from type integer to string failed "
    error_flag = error_programming
    return
    
  end subroutine test_determine_vcog
    !  #]
  !--------------------------------------------
  subroutine test_calc_rayl_gnd_corr_veloc(error_flag)
    !  #[ test the subroutine calc_rayl_ground_corr_velocity
    ! this routine normally is called from Process_Rayleigh_Observations
    integer, intent(out) :: error_flag

    ! inputs:
    ! WD_Meas_Level_Data
    ! ZWC_Params

    ! ZWC_Params%ZWC_scheme_Rayleigh
    ! can have values: ZWC_scheme_use_total_L1B_corr   [1]
    !                  ZWC_scheme_copy_L1B_settings    [2]
    !                  ZWC_scheme_use_L2B_settings     [3]
    ! 
    ! [1] WD_Meas_Level_Data%copied_BRC_Level_Data%Rayl_ch_tot_zero_wind_corr
    ! [2] not implemented (and maybe we will never do so)
    ! [3] needs:
    ! WD_Meas_Level_Data%copied_BRC_Level_Data%Rayleigh_ground_corr_velocity
    ! WD_Meas_Level_Data%copied_BRC_Level_Data%HBE_Rayl_grnd_corr_vel
    ! WD_Meas_Level_Data%copied_BRC_Level_Data%Mie_ground_corr_velocity
    ! WD_Meas_Level_Data%copied_BRC_Level_Data%HBE_Mie_grnd_corr_vel
    ! 
    ! ZWC_Params%rayleigh_ground_corr_weightin
    ! ZWC_Params%rayl_HBE_ground_corr_weighting
    ! ZWC_Params%mie_rayl_ground_corr_weighting
    ! ZWC_Params%mie_rayl_HBE_ground_corr_wghtng
    ! 
    ! result is: rayleigh_ground_corr_velocity

    ! local variables
    integer :: c
    real(r8_) :: rayleigh_ground_corr_velocity
    real(r8_), dimension(4) :: weights
    TYPE(ZWC_Params_Type) :: ZWC_Params
    TYPE(Meas_Level_Data_Type) :: WD_Meas_Level_Data

    error_flag = no_error
    weights = (/ 0.0_r8_, 0.0_r8_, 0.0_r8_, 0.0_r8_/)

    ! inputs for ZWC_scheme_use_total_L1B_corr
    WD_Meas_Level_Data%copied_BRC_Level_Data%Rayl_ch_tot_zero_wind_corr = &
         4._r8_
    
    ! inputs for ZWC_scheme_copy_L1B_settings
    ! none
    
    ! inputs for ZWC_scheme_use_L2B_settings
    WD_Meas_Level_Data%copied_BRC_Level_Data%Rayleigh_ground_corr_velocity = &
         5._r8_
    WD_Meas_Level_Data%copied_BRC_Level_Data%HBE_Rayl_grnd_corr_vel = &
         6._r8_
    WD_Meas_Level_Data%copied_BRC_Level_Data%Mie_ground_corr_velocity = &
         7._r8_
    WD_Meas_Level_Data%copied_BRC_Level_Data%HBE_Mie_grnd_corr_vel = &
         8._r8_

    print *,'REALACC(12)'
    do c=1, 8
       select case(c)
       case(1,2)
          ! weights are not used for cases 1, 2
       case(3)
          weights = (/ 1.0_r8_, 0.0_r8_, 0.0_r8_, 0.0_r8_/)
       case(4)
          weights = (/ 0.0_r8_, 1.0_r8_, 0.0_r8_, 0.0_r8_/)
       case(5)
          weights = (/ 0.0_r8_, 0.0_r8_, 1.0_r8_, 0.0_r8_/)
       case(6)
          weights = (/ 0.0_r8_, 0.0_r8_, 0.0_r8_, 1.0_r8_/)
       case(7)
          weights = (/ 0.5_r8_, 0.5_r8_, 0.0_r8_, 0.0_r8_/)
       case(8)
          weights = (/ 0.0_r8_, 0.0_r8_, 0.5_r8_, 0.5_r8_/)
       end select

       select case(c)
       case(1)
          ZWC_Params%ZWC_scheme_Rayleigh = ZWC_scheme_use_total_L1B_corr
       case(2)
          ZWC_Params%ZWC_scheme_Rayleigh = ZWC_scheme_copy_L1B_settings
       case(3, 4, 5, 6, 7, 8)
          ZWC_Params%ZWC_scheme_Rayleigh = ZWC_scheme_use_L2B_settings

          ZWC_Params%rayleigh_ground_corr_weighting  = weights(1)
          ZWC_Params%rayl_HBE_ground_corr_weighting  = weights(2)
          ZWC_Params%mie_rayl_ground_corr_weighting  = weights(3)
          ZWC_Params%mie_rayl_HBE_ground_corr_wghtng = weights(4)
       end select

       call calc_rayl_ground_corr_velocity(WD_Meas_Level_Data, &
            ZWC_Params, rayleigh_ground_corr_velocity, error_flag, &
            debug_prints = .false.)
       if (error_flag .ne. no_error) then
          print *,'An error occurred in calc_rayl_ground_corr_velocity.'
          print *,'Ignoring it for this test ...'
          error_flag = no_error
       end if

       ! print the result
       print *,'rayleigh_ground_corr_velocity = ', rayleigh_ground_corr_velocity
    end do
    print *,'ENDREALACC'
    
  end subroutine test_calc_rayl_gnd_corr_veloc
    !  #]
  subroutine test_calc_mie_gnd_corr_veloc(error_flag)
    !  #[ test the subroutine calc_mie_ground_corr_velocity
    ! this routine normally is called from Process_Rayleigh_Observations
    integer, intent(out) :: error_flag

    ! local variables
    integer :: c
    real(r8_) :: mie_ground_corr_velocity
    real(r8_), dimension(2) :: weights
    TYPE(ZWC_Params_Type) :: ZWC_Params
    TYPE(Meas_Level_Data_Type) :: WD_Meas_Level_Data

    error_flag = no_error
    weights = (/ 0.0_r8_, 0.0_r8_ /)

    ! inputs for ZWC_scheme_use_total_L1B_corr
    WD_Meas_Level_Data%copied_BRC_Level_Data%Mie_ch_tot_zero_wind_corr = &
         4._r8_
    
    ! inputs for ZWC_scheme_copy_L1B_settings
    ! none
    
    ! inputs for ZWC_scheme_use_L2B_settings
    WD_Meas_Level_Data%copied_BRC_Level_Data%Mie_ground_corr_velocity = &
         12._r8_
    WD_Meas_Level_Data%copied_BRC_Level_Data%HBE_Mie_grnd_corr_vel = &
         15._r8_

    print *,'REALACC(12)'
    do c=1, 6
       select case(c)
       case(1,2)
          ! weights are not used for cases 1, 2
       case(3)
          weights = (/ 1.0_r8_, 0.0_r8_ /)
       case(4)
          weights = (/ 0.0_r8_, 1.0_r8_ /)
       case(5)
          weights = (/ 0.25_r8_, 0.75_r8_ /)
       case(6)
          weights = (/ 0.5_r8_, 0.5_r8_ /)
       end select

       select case(c)
       case(1)
          ZWC_Params%ZWC_scheme_Mie = ZWC_scheme_use_total_L1B_corr
       case(2)
          ZWC_Params%ZWC_scheme_Mie = ZWC_scheme_copy_L1B_settings
       case(3, 4, 5, 6)
          ZWC_Params%ZWC_scheme_Mie = ZWC_scheme_use_L2B_settings

          ZWC_Params%mie_ground_corr_weighting  = weights(1)
          ZWC_Params%mie_HBE_ground_corr_weighting = weights(2)
       end select

       call calc_mie_ground_corr_velocity(WD_Meas_Level_Data, &
            ZWC_Params, mie_ground_corr_velocity, error_flag, &
            debug_prints = .false.)
       if (error_flag .ne. no_error) then
          print *,'An error occurred in calc_mie_ground_corr_velocity.'
          print *,'Ignoring it for this test ...'
          error_flag = no_error
       end if

       ! print the result
       print *,'mie_ground_corr_velocity = ', mie_ground_corr_velocity
    end do
    print *,'ENDREALACC'
    
  end subroutine test_calc_mie_gnd_corr_veloc
    !  #]
  !--------------------------------------------
end program Test_HLOS_Retrieval
