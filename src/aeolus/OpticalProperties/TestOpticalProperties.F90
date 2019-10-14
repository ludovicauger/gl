program TestOpticalProperties
  !  #[ Description:
  !     A test program for the OpticalProperties module
  !   
  !     created:     05-01-2006, by: J. de Kloe
  !
  ! Modifications:
  !  23-Jun-2006 J. de Kloe  updated to new interface of Opt.Prop. module
  !  05-Oct-2006 J. de Kloe  added use of WorkingDataType
  !  23-Oct-2006 D. Tan      Use of WorkingDataType for old L2B-working
  !  24-Apr-2007 J. de Kloe  phase out the SummaryVars code
  !  28-Aug-2007 D. Tan      Phase out obsolete init routine.
  !  03-Sep-2007 P. Poli     Modified calls to Init_L1B_ and Delete_L1B_
  !  04-Sep-2007 P. Poli     change L1B_DataType to L1B_BRC_DataType
  !  16-Jan-2008 J. de Kloe  phase out integer kind i_
  !  23-Oct-2008 J. de Kloe  adapted to changed InitWorkingdata call
  !  27-Oct-2008 J. de Kloe  adapted to use new interface of 
  !                          Init_L1B_BRC_DataStructure
  !  21-Jul-2011 J. de Kloe  adapt to changed interface in opticalproperties.F90
  !  01-Sep-2011 J. de Kloe  adapted to interface changes
  !  01-Dec-2011 J. de Kloe  adapted to changes in the workingdata structure
  !  08-Dec-2011 J. de Kloe  adapted to changes in the opticalproperties module
  !  04-Jan-2012 J. de Kloe  adapted to changes in the workingdata structure
  !  11-Jan-2012 J. de Kloe  small bugfix in filling of scatratio
  !  27-Feb-2012 J. de Kloe  remove 2 unused parameters
  !  02-Nov-2012 J. de Kloe  remove unused use imports
  !  10-Feb-2014 J. de Kloe  make method types consistent
  !  06-Nov-2015 J. de Kloe  adapt to new Opt.Prop. code (OPC) by GJM
  !  20-Jan-2016 J. de Kloe  add some REALACC statements
  !                          and adapt to small interface change
  !  06-Sep-2016 Marseille   Include latest version of OPC in recent L2B version
  !                          and reading of the AUX_CAL file
  !  15-Mar-2017 J. de Kloe  adapt to modified interface of Opt.Prop. code
  !  14-Apr-2017 J. de Kloe  remove Lite code
  !  14-Jun-2017 J. de Kloe  complete rewrite
  !  28-Jul-2017 J. de Kloe  adapt to changed interface
  !
  !  #]
  !  #[ Modules used:

  USE OpticalProperties, only: InitOpticalProperties, CloseOpticalProperties, &
       Match_Mie_And_Rayleigh_Bins, Calc_BackscatterRatio, &
       Get_expected_mol_bin_signal, Optical_Properties_Params_type, &
       Calc_Extinction, get_ray_calib_from_auxcal
       ! PrintBackscatterRatio, &
       !Feature_Detect_2D, & !Calc_Extinction_Old, &
       !Copy_Extinction_Rayl_to_Mie, &
       !Calibration_FP_On_Upper_Bin, &

  USE L2B_AuxPar_DataStructure, only: L2B_AuxPar_Type, Init_L2B_AuxPar_Data, &
       !Scat_Ratio_Undefined, &
       Scat_Ratio_from_L1B_Mie, Scat_Ratio_from_L1B_Mie_refined, &
       Scat_Ratio_One_If_No_Mie, Scat_Ratio_from_RaylOnly, &
       Scat_Ratio_Dont_Use, Get_Scat_Ratio_Method_Text, &
       PartExt_Method_Iterative, PartExt_Method_Dont_Use,&
       MolExt_Method_Parametrised, MolExt_Method_Proper, &
       MolExt_Method_Dont_Use, Get_MolExt_Method_Text, &
       Get_PartExt_Method_Text

  ! Needed for reading AUX_CAL
  USE AuxCal_DataStructure, only: AuxCal_DataType, Init_AuxCal_DataStructure, &
       Delete_AuxCal_DataStructure, Check_CAL_DS_with_Dummy_data
  USE ReadAuxCaldata, only: ReadAuxCalfile, InitReadAuxCalfileModule
  USE LUT_RayCalib_handling, only: copy_AUXCAL_data
  
  USE Working_Datastructure, only: WorkingDataType,InitWorkingData, &
       DeleteWorkingData, AllocateMeasLevelData, RayleighRangeGateType, &
       AllocateRaylGroupResults
       ! RayleighProfileType, AddRaylProfileToGroup,
       !, PrintWorkingData
  USE EE_CFI_Datatypes, only: IntAuc,  maxlen_FAdoxy_full, &
       SetFAdoFull_or_Missing
  ! IntAus, IntAul, missing_indicator_FAdoxy

  ! support modules
  USE LunManager, only: get_lun, free_lun
  USE Compiler_Features, only: iargc_aeolus,getarg_aeolus
  USE numerics, only: missing_real, r8_, missing_indicator_real
  ! ,missing_indicator_integer
  USE ErrorHandler, only: no_error, error_cmdline_options
  ! error_programming, error_opening_file, error_reading_file, error_allocate
  USE logging, only: program_abort, Init_Logging, logmsg, log_debug, &
       log_info, log_progress, log_error
  ! log_warn,  log_science_warn
  USE AeolusConstants, only: N_range_gates
  
  ! for debugging only
  USE Working_Datastructure, only: PrintWorkingData

  ! Needed for reading AUX_CAL
  USE AuxCal_DataStructure, only: AuxCal_DataType, Init_AuxCal_DataStructure, &
       Delete_AuxCal_DataStructure, Check_CAL_DS_with_Dummy_data
  USE ReadAuxCaldata, only: ReadAuxCalfile, InitReadAuxCalfileModule

  ! Needed for interpolation of AUX_CAL
  USE LUT_RayCalib_handling, only: copy_AUXCAL_data, Unload_CAL_data

  !  #]
  !  #[ Parameter/Variable/Type declarations

  implicit none

  ! variables
  integer            :: error_flag
  integer            :: nr_of_arguments, current_argument_nr
  character(len=256) :: current_argument, count_text
  character(len=256) :: scatteringratio_type1, scatteringratio_type2
  integer(IntAuc)    :: ScatRatio_Method, ScatRatio_Method2
  character(len=256) :: molext_type
  integer(IntAuc)    :: MolExt_Method
  character(len=256) :: partext_type
  integer(IntAuc)    :: PartExt_Method
  logical            :: allow_use_of_model_wind
  character(len=35)  :: internals_test
  !  #]
  !  #[ program code
  call logmsg(log_progress, "running testprogram: TestOpticalProperties")

  ! init
  error_flag = no_error

  ! change log level to debug for stdout channel
  call Init_Logging("DEBUG", "NOOP", error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag, "Init_Logging")

  error_flag = no_error
  call InitOpticalProperties()
  ! replaces: call InitMolScatModule()
  
  ! set defaults
  ScatRatio_Method  = Scat_Ratio_Dont_Use
  ScatRatio_Method2 = Scat_Ratio_Dont_Use
  MolExt_Method     = MolExt_Method_Dont_Use
  PartExt_Method    = PartExt_Method_Dont_Use
  allow_use_of_model_wind = .false.
  internals_test(:) = ' '
  
  ! read commandline arguments
  nr_of_arguments = iargc_aeolus()
  write(count_text, *, err=999) nr_of_arguments
  call logmsg(log_info, "nr_of_arguments: "//trim(adjustl(count_text)))
  current_argument_nr = 0
  DO WHILE (current_argument_nr .lt. nr_of_arguments)
     !  #[ process the given commandline arguments

     current_argument_nr = current_argument_nr+1
     call getarg_aeolus(current_argument_nr,current_argument)
     call logmsg(log_debug, 'current_argument '//trim(current_argument))
     SELECT CASE (trim(current_argument))
     CASE("-ScatteringRatio")
        !  #[
        current_argument_nr = current_argument_nr+1
        IF (current_argument_nr .gt. nr_of_arguments) THEN
           call logmsg(log_error,&
                "type is missing after -ScatteringRatio option !!!")
           error_flag = error_cmdline_options
           call program_abort(error_flag,"TestOpticalProperties")
        END IF
        call getarg_aeolus(current_argument_nr,scatteringratio_type1)
        select case (scatteringratio_type1)
        case("L1BMie")
           ScatRatio_Method = Scat_Ratio_from_L1B_Mie
        case("L1BMieRefined")
           ScatRatio_Method = Scat_Ratio_from_L1B_Mie_refined
        case("RaylOnly")
           ! this is the new Optical Properties code
           ScatRatio_Method = Scat_Ratio_from_RaylOnly
        case("AssumeOneIfNoMie")
           ScatRatio_Method = Scat_Ratio_One_If_No_Mie
        case("DontUse")
           call logmsg(log_error, &
                "ERROR: the DontUse switch is only usefull for the "//&
                "fall-back method, not for the 1st choice method !! "//&
                "Update the L2B_Proc_Settings module if you really need "//&
                "the option to switch off this calculation...")
           error_flag = error_cmdline_options
           call program_abort(error_flag,"TestOpticalProperties")
        case default
           call logmsg(log_error,"unrecognised scatteringratio type: "//&
                trim(scatteringratio_type1))
           error_flag = error_cmdline_options
           call program_abort(error_flag,"TestOpticalProperties")
        end select
        call logmsg(log_info, &
             'using scatteringratio type: '//trim(scatteringratio_type1))
        !  #]
     CASE("-ScatteringRatio2")
        !  #[
        current_argument_nr = current_argument_nr+1
        IF (current_argument_nr .gt. nr_of_arguments) THEN
           call logmsg(log_error, &
                "type is missing after -ScatteringRatio2 option !!!")
           error_flag = error_cmdline_options
           call program_abort(error_flag,"TestOpticalProperties")
        END IF
        call getarg_aeolus(current_argument_nr, scatteringratio_type2)
        IF (scatteringratio_type2 .eq. scatteringratio_type1) THEN
           call logmsg(log_error, "scattering ratio type 2 is supposed "//&
                "to be different from scattering ratio type 1, since it "//&
                "is intended as backup algorithm. However, you requested "//&
                "two times the same algorithm, which makes no sense...")
           error_flag = error_cmdline_options
           call program_abort(error_flag,"TestOpticalProperties")
        END IF

        select case (scatteringratio_type2)
        case("L1BMie")
           ScatRatio_Method2 = Scat_Ratio_from_L1B_Mie
        case("L1BMieRefined")
           ScatRatio_Method2 = Scat_Ratio_from_L1B_Mie_refined
        case("RaylOnly")
           ! this is the new Optical Properties code
           ScatRatio_Method2 = Scat_Ratio_from_RaylOnly
        case("AssumeOneIfNoMie")
           ScatRatio_Method2 = Scat_Ratio_One_If_No_Mie
        case("DontUse")
           ScatRatio_Method2 = Scat_Ratio_Dont_Use
        case default
           print *,"unrecognised scatteringratio2 type: ",&
                trim(scatteringratio_type2)
           error_flag = error_cmdline_options
           call program_abort(error_flag,"TestOpticalProperties")
        end select
        print *,'using scatteringratio2 type: ',trim(scatteringratio_type2)
        !  #]
     CASE("-MolExt")
        !  #[
        current_argument_nr = current_argument_nr+1
        IF (current_argument_nr .gt. nr_of_arguments) THEN
           call logmsg(log_error, "type is missing after -MolExt option !!!")
           error_flag = error_cmdline_options
           call program_abort(error_flag,"TestOpticalProperties")
        END IF
        call getarg_aeolus(current_argument_nr,molext_type)
        select case (molext_type)
        case("Parametrised")
           MolExt_Method = MolExt_Method_Parametrised
        case("Proper")
           MolExt_Method = MolExt_Method_Proper
        case("DontUse")
           MolExt_Method = MolExt_Method_Dont_Use
        case default
           print *,"unrecognised MolExt method: ",&
                trim(molext_type)
           error_flag = error_cmdline_options
           call program_abort(error_flag,"TestOpticalProperties")
        end select
        print *,'using MolExt method: ',trim(molext_type)
        !  #]
     CASE("-PartExt")
        !  #[
        current_argument_nr = current_argument_nr+1
        IF (current_argument_nr .gt. nr_of_arguments) THEN
           print *,"type is missing after -PartExt option !!!"
           error_flag = error_cmdline_options
           call program_abort(error_flag,"TestOpticalProperties")
        END IF
        call getarg_aeolus(current_argument_nr,partext_type)
        select case (partext_type)
!        case("Old")
!           ! this is no longer functional
!           PartExt_Method = PartExt_Method_Old
        case("Iterative")
           ! this gets the extinction from the Rayleigh channel
           ! through the new Optical Properties code
           PartExt_Method = PartExt_Method_Iterative
        case("DontUse")
           PartExt_Method = PartExt_Method_Dont_Use
        case default
           print *,"unrecognised PartExt method: ",&
                trim(partext_type)
           error_flag = error_cmdline_options
           call program_abort(error_flag,"TestOpticalProperties")
        end select
        print *,'using PartExt method: ',trim(partext_type)
        !  #]
     CASE("-AllowUseOfModelWind")
        ! switch that controls whether model wind may be used as an input
        ! for MolExt and PartExt calculations (default is .false.)
        allow_use_of_model_wind = .true.
     CASE("-Internals")
        current_argument_nr = current_argument_nr+1
        IF (current_argument_nr .gt. nr_of_arguments) THEN
           print *,"type is missing after -Internals option !!!"
           error_flag = error_cmdline_options
           call program_abort(error_flag,"TestOpticalProperties")
        END IF
        call getarg_aeolus(current_argument_nr, internals_test)
     CASE DEFAULT
        call logmsg(log_error,"commandline argument not recognised: "//&
             trim(current_argument))
        error_flag = error_cmdline_options
        call program_abort(error_flag,"TestOpticalProperties")
     END SELECT
     !  #]
  END DO

  ! subroutines to be tested (entrypoints)
  !     Calc_BackscatterRatio()
  !     Calc_Extinction()

  if (ScatRatio_Method .ne. Scat_Ratio_Dont_Use) then
     call test_calc_backscatterratio(ScatRatio_Method, ScatRatio_Method2, &
                                     error_flag)
     if (error_flag .ne. no_error) &
          call program_abort(error_flag, "TestOpticalProperties")
  end if

  if (MolExt_Method .ne. MolExt_Method_Dont_Use) then
     call test_calc_mol_extinction(MolExt_Method, &
          allow_use_of_model_wind, error_flag=error_flag)
     if (error_flag .ne. no_error) &
          call program_abort(error_flag, "TestOpticalProperties")
  end if
  
  if (PartExt_Method .ne. PartExt_Method_Dont_Use) then
     call test_calc_part_extinction(MolExt_Method, PartExt_Method, &
          allow_use_of_model_wind, &
          filename_auxcal='../../input_data/aux_cal/'//&
          'AE_TEST_AUX_CAL_L2_20101002T000000_20101002T002912_0001', &
          error_flag=error_flag)
     if (error_flag .ne. no_error) &
          call program_abort(error_flag, "TestOpticalProperties")
  end if

  if (len_trim(internals_test) .gt. 0) then
     select case (trim(internals_test))
     case("get_ray_calib_from_auxcal")
        call test_get_ray_calib_from_auxcal(error_flag, &
             allow_use_of_model_wind, &
             filename_auxcal='../../input_data/aux_cal/'//&
             'AE_TEST_AUX_CAL_L2_20101002T000000_20101002T002912_0001')
        
     case default
        call logmsg(log_error,"commandline argument not recognised: "//&
             trim(current_argument))
        error_flag = error_cmdline_options
        call program_abort(error_flag,"TestOpticalProperties")
     end select
  end if
  
  ! print results

  goto 100

999 call logmsg(log_error, "could not convert nr_of_arguments to text")
  stop
  
100 continue

  ! free allocated memory when done
  !call DeleteWorkingData(WorkingData, error_flag)
  !IF (error_flag .ne. no_error) &
  !     call program_abort(error_flag,"DeleteWorkingData"))

  call CloseOpticalProperties()

  call logmsg(log_progress, "finished testprogram: TestOpticalProperties")
  !  #]
contains
  subroutine test_calc_backscatterratio(method, fallback_method, error_flag)
    !  #[ setup the test for Calc_BackscatterRatio and run it
    integer(IntAuc), intent(in) :: method, fallback_method
    integer, intent(out) :: error_flag
    
    ! local variables
    character(len=256)    :: method_txt, fallback_method_txt
    TYPE(WorkingDataType) :: WorkingData
    integer               :: m, r
    integer, parameter    :: N_meas = 1
    real(r8_), parameter  :: Min_Altitude_for_Assuming_Rho_1 = 15.1_r8_ ! [km]
    
    error_flag = no_error
    call logmsg(log_progress, 'starting test_calc_backscatterratio')

    ! print inputs
    call Get_Scat_Ratio_Method_Text(method, method_txt, error_flag)
    if (error_flag .ne. no_error) return
    call Get_Scat_Ratio_Method_Text(fallback_method, fallback_method_txt, &
                                    error_flag)
    if (error_flag .ne. no_error) return

    call logmsg(log_info, 'scatratio method: '//trim(method_txt))
    call logmsg(log_info, 'scatratio fallback method: '//&
                trim(fallback_method_txt))

    ! setup workingdata to allow testing the scatratio algorithms
    call InitWorkingData(WorkingData)
    call AllocateMeasLevelData(WorkingData, N_Meas, error_flag)
    IF (error_flag .ne. no_error) return

    DO m=1,N_meas
       
       ! Define simple 500m Mie and 1km Rayleigh range bins
       ! This is needed to be able to test transferring scattering ratio
       ! values from Mie to Rayleigh channel.
       ! It is also needed because the Scat_Ratio_One_If_No_Mie method
       ! needs knowledge of altitude.
       DO r=1,N_range_gates
          WorkingData%Meas_Level_Data(m)%&
               MieMeas%RangeGate(r)%alt_top_from_geoid    = 500._r8_*((24-r)+1)
          WorkingData%Meas_Level_Data(m)%&
               MieMeas%RangeGate(r)%alt_bottom_from_geoid = 500._r8_*((24-r)  )

          WorkingData%Meas_Level_Data(m)%&
               RayleighMeas%RangeGate(r)%alt_top_from_geoid    = 1000._r8_*((24-r)+1)
          WorkingData%Meas_Level_Data(m)%&
               RayleighMeas%RangeGate(r)%alt_bottom_from_geoid = 1000._r8_*((24-r)  )
       END DO

       call Match_Mie_And_Rayleigh_Bins(WorkingData, m, error_flag)
       IF (error_flag .ne. no_error) return
       
       DO r=1,N_range_gates
          ! fill the scattering_ratio and refined_scattering_ratio
          ! values, that are normally copied from the L1B input product.
          ! This is all that is needed as input to the
          ! Copy_Mie_BackscRatio_from_L1B algorithm for the Mie channel
          WorkingData%Meas_Level_Data(m)%MieMeas%RangeGate(r)%&
               scattering_ratio = 1.1_r8_ + 0.1_r8_*(24-r)
          if ( (r .gt. 5) .and. (r .lt. 15) ) then
             WorkingData%Meas_Level_Data(m)%MieMeas%RangeGate(r)%&
                  refined_scattering_ratio = 1.1_r8_ + 0.111_r8_*(24-r)
          end if

          ! NOTE: by setting a few Mie bin scatratio values to missing
          ! the ability is tested to transfer only the valid scatratio
          ! Mie results to the Rayleigh channel. Remember that normally
          ! the average of the scatratios of all Mie bins that fall inside
          ! the Rayleigh bin is taken
          if (fallback_method .eq. Scat_Ratio_One_If_No_Mie) then
             ! insert some missing values to demonstrate
             ! correct functioning of this method
             if (mod(r,3) .eq. 0) then
                WorkingData%Meas_Level_Data(m)%MieMeas%RangeGate(r)%&
                     scattering_ratio = missing_indicator_real
             end if
          end if
          
     !      WorkingData%Meas_Level_Data(m)%&
     !           RayleighMeas%RangeGate(r)%calc_mol_backscatter = &
     !           get_ref_mol_scat(alt_mid)
     !
     !      if (.not. is_LIPAS) then
     !         ! fill the L1B scattering_ratio field with dummy data, to be able 
     !         ! to the test transferring data from Mie to Rayleigh channel
     !         WorkingData%Meas_Level_Data(m)%&
     !              MieMeas%RangeGate(r)%scattering_ratio = &
     !              0.01_r8_*m + 0.0001_r8_*r
     !
     !         ! fill the useful signals for the Rayleigh channel with
     !         ! dummy data, so the Calibration_FP_On_Upper_Bin routine
     !         ! calculates a result
     !         WorkingData%Meas_Level_Data(m)%&
     !              RayleighMeas%RangeGate(r)%Useful_Signal_Channel_A = &
     !              123._r8_ + 0.1234_r8_*m 
     !         WorkingData%Meas_Level_Data(m)%&
     !              RayleighMeas%RangeGate(r)%Useful_Signal_Channel_B = &
     !              123._r8_ - 0.0987_r8_*m
     !
     !         ! fill pointing data for the Rayleigh channel with
     !         ! dummy data, so the Calibration_FP_On_Upper_Bin routine
     !         ! calculates a result
     !         WorkingData%Meas_Level_Data(m)%&
     !              RayleighMeas%RangeGate(r)%satRange_bottom = &
     !              405.1e3_r8_ + 12.34_r8_*m ! [m]
     !         WorkingData%Meas_Level_Data(m)%&
     !              RayleighMeas%RangeGate(r)%IncAngle_bottom = &
     !              37.2_r8_ + 0.1122_r8_*m ! [deg]
     !         !WorkingData%Meas_Level_Data(m)%&
     !         !     RayleighMeas%RangeGate(r)%AziAngle = &
     !         !     87.3_r8_ + 0.001_r8_*m ! [deg]
     !
     !         ! fill met data for the Rayleigh channel with
     !         ! dummy data, so the Calibration_FP_On_Upper_Bin routine
     !         ! calculates a result
     !         WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)%P = &
     !              23.4_r8_  + 1.23_r8_*m! [Pa]
     !         WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)%T = &
     !              220.0_r8_ - 2.34_r8_*m! [K]
     !
     !      end if
       END DO
    END DO
    
    DO m=1,N_meas
       call Calc_BackscatterRatio(WorkingData, m, error_flag,&
            method, fallback_method, Min_Altitude_for_Assuming_Rho_1)
       IF (error_flag .ne. no_error) return
    END DO
    
    call PrintWorkingData(WorkingData, prefix="testjos", PrintAll=.true.,&
                          error_flag=error_flag)
    IF (error_flag .ne. no_error) return

    ! delete the WorkingData structure
    call DeleteWorkingData(WorkingData, error_flag)
    if (error_flag .ne. no_error) return
    
    call logmsg(log_progress, 'done with test_calc_backscatterratio')
    
  end subroutine test_calc_backscatterratio
    !  #]

  subroutine test_calc_mol_extinction(MolExt_Method, &
       allow_use_of_model_wind, filename_auxcal, error_flag)
    !  #[ setup the test for Get_expected_mol_bin_signal and run it
    integer(IntAuc), intent(in) :: MolExt_Method
    logical, intent(in)  :: allow_use_of_model_wind
    ! AUXCAL input is optional for this test. If a filename is given
    ! then it will be used, otherwise dummy or missing values are used
    character(len=*), optional, intent(in)  :: filename_auxcal
    integer, intent(out) :: error_flag ! output

    ! local variables
    ! inputs for Get_expected_mol_bin_signal
    TYPE(WorkingDataType) :: WorkingData
    integer               :: m, r
    ! outputs from Get_expected_mol_bin_signal
    real(r8_) :: FP_exp_signal_level
    real(r8_) :: tau_this_rangegate_mol
    real(r8_) :: mol_beta

    ! other local variables
    integer, parameter :: N_meas = 1
    type(RayleighRangeGateType), pointer :: RaylRangeGate
    character(len=256) :: method_Text

    error_flag = no_error
    call logmsg(log_progress, 'starting test_calc_mol_extinction')

    ! print inputs
    call Get_MolExt_Method_Text(MolExt_Method, method_text,error_flag)
    if (error_flag .ne. no_error) return
    call logmsg(log_info, 'MolExt method: '//trim(method_text))

    ! setup workingdata to allow testing the scatratio algorithms
    call InitWorkingData(WorkingData)
    call AllocateMeasLevelData(WorkingData, N_Meas, error_flag)
    IF (error_flag .ne. no_error) return

    ! fill needed input data variables and structures
    do m=1,N_meas
       do r=1,N_range_gates
          ! set a pointer for shorter notation
          RaylRangeGate => WorkingData%Meas_Level_Data(m)%&
                                       RayleighMeas%RangeGate(r)
          
          ! setup inputs
          RaylRangeGate%alt_top_from_geoid    = 1000._r8_*((24-r)+1) ! [m]
          RaylRangeGate%alt_bottom_from_geoid = 1000._r8_*((24-r)  ) ! [m]
          RaylRangeGate%satRange_bottom =  485.e3_r8_ + &
                                           1.5e3_r8_*((24-1)-1) ! [m]
          RaylRangeGate%IncAngle_bottom = 37.5_r8_ ! [deg]
          !if (MolExt_Method .eq.  MolExt_Method_Parametrised) then
             ! no additional inputs needed
          !end if

          ! the get_RayCal routine checks for these variables to be
          ! filled, even if they are not used, so fill them anyway
          ! also for MolExt_Method_Parametrised
          !if (MolExt_Method .eq. MolExt_Method_Proper) then          
             RaylRangeGate%P = 1234.56_r8_ +r*175.234_r8_*r ! [Pa]
             RaylRangeGate%T = 234.56_r8_ +2.34_r8_*r ! [K]

             if (allow_use_of_model_wind) then
                RaylRangeGate%AziAngle = 90._r8_+10._r8_*r ! [deg]
                RaylRangeGate%u =  7.5_r8_ ! [m/s] zonal wind
                RaylRangeGate%v = -5.4_r8_ ! [m/s] meridional wind
             end if
          !end if
       end do
    end do
    
    print *,"REALACC(12)"
    do m=1,N_meas
       do r=1,N_range_gates
          ! this call calculates results for one bin at a time only
          call Get_expected_mol_bin_signal( &
               WorkingData, m, r, MolExt_Method, &
               allow_use_of_model_wind, &
               FP_exp_signal_level, tau_this_rangegate_mol, mol_beta, &
               error_flag)
          print *,m, r, FP_exp_signal_level, tau_this_rangegate_mol, mol_beta
       end do
    end do
    print *,"ENDREALACC"

    ! prints no usefull results in this test
    !call PrintWorkingData(WorkingData, prefix="testjos", PrintAll=.true.,&
    !                      error_flag=error_flag)
    !IF (error_flag .ne. no_error) return

    ! delete the WorkingData structure
    call DeleteWorkingData(WorkingData, error_flag)
    if (error_flag .ne. no_error) return
    
    call logmsg(log_progress, 'done with test_calc_mol_extinction')
    
  end subroutine test_calc_mol_extinction
    !  #]

  subroutine test_calc_part_extinction(MolExt_Method, PartExt_Method, &
       allow_use_of_model_wind, filename_auxcal, error_flag)
    !  #[ setup the test for Calc_Extinction and run it
    integer(IntAuc), intent(in) :: MolExt_Method
    integer(IntAuc), intent(in) :: PartExt_Method
    logical, intent(in)  :: allow_use_of_model_wind
    ! AUXCAL input is optional for this test. If a filename is given
    ! then it will be used, otherwise dummy or missing values are used
    character(len=*), optional, intent(in)  :: filename_auxcal
    integer, intent(out) :: error_flag ! output

    ! local variables
    ! inputs for Calc_Extinction
    TYPE(WorkingDataType) :: WorkingData
    TYPE(AuxCal_DataType) :: AuxCal
    type(Optical_Properties_Params_type) :: Optical_Properties_Params
    integer :: m

    ! a struct that defines the current profile
  !   type(RayleighProfileType), pointer :: RayleighProfile

    ! other local variables
    integer, parameter :: N_meas = 1
    type(RayleighRangeGateType), pointer :: RaylRangeGate
    character(len=256) :: method_Text
    integer :: r

    error_flag = no_error
    call logmsg(log_progress, 'starting test_calc_part_extinction')

    ! print inputs
    call Get_MolExt_Method_Text(MolExt_Method, method_text,error_flag)
    if (error_flag .ne. no_error) return
    call logmsg(log_info, 'MolExt method: '//trim(method_text))

    call Get_PartExt_Method_Text(PartExt_Method, method_text,error_flag)
    if (error_flag .ne. no_error) return
    call logmsg(log_info, 'PartExt method: '//trim(method_text))

    if (present(filename_auxcal)) then
       call Init_AuxCal_DataStructure(AuxCal, error_flag)
       IF (error_flag .ne. no_error) return

       call InitReadAuxCalfileModule(error_flag=error_flag)
       IF (error_flag .ne. no_error) return

       ! read the file
       call ReadAuxCalfile(AuxCal, filename_auxcal, error_flag)
       IF (error_flag .ne. no_error) return

       ! Copy structure to multidimensional arrays
       call copy_AUXCAL_data(AuxCal, error_flag)
       IF (error_flag .ne. no_error) return

       call Delete_AuxCal_DataStructure(AuxCal)
    end if
    
    ! setup workingdata to allow testing the extinction algorithms
    call InitWorkingData(WorkingData)
    call AllocateMeasLevelData(WorkingData, N_Meas, error_flag)
    IF (error_flag .ne. no_error) return

    call AllocateRaylGroupResults(WorkingData, 1, error_flag)
    IF (error_flag .ne. no_error) return

    ! define a dummy grouping result
    WorkingData%Rayleigh_Group_Results(1)%first_Meas = 1
    WorkingData%Rayleigh_Group_Results(1)%last_Meas  = N_Meas

    ! Fill_WorkingData on Meas level
    WorkingData%Rayleigh_Group_Results(1)%calibration_and_solid_angle = 1._r8_
    do m=1,N_meas
       WorkingData%Meas_Level_Data(m)%laser_energy_per_measurement = 80._r8_ ! (mJ)
       WorkingData%Meas_Level_Data(m)%nr_of_pulses = 20

       do r=1,N_range_gates
          ! set a pointer for shorter notation
          RaylRangeGate => WorkingData%Meas_Level_Data(m)%&
                                       RayleighMeas%RangeGate(r)
          RaylRangeGate%Xtalk_detected = .false.
          RaylRangeGate%tau_aerosol_rangegate = 0._r8_
          RaylRangeGate%tau_layer_bin = 0._r8_
          RaylRangeGate%Useful_Signal_Channel_A = 0._r8_
          RaylRangeGate%Useful_Signal_Channel_B = 0._r8_
          ! altitude is used to determine lidar_ratio 
          ! (possible values: 20 if above 10km, otherwise 50)
          ! and to get rangegate_size in Get_expected_mol_bin_signal
          RaylRangeGate%alt_top_from_geoid    = 1000._r8_*((24-r)+1) ! [m]
          RaylRangeGate%alt_bottom_from_geoid = 1000._r8_*((24-r)  ) ! [m]
          RaylRangeGate%satRange_bottom =  485.e3_r8_ + &
                                           1.5e3_r8_*((24-1)-1) ! [m]
          RaylRangeGate%IncAngle_bottom = 37.5_r8_ ! [deg]

          RaylRangeGate%P = 1234.56_r8_ +r*176.543_r8_*r ! [Pa]
          RaylRangeGate%T = 234.56_r8_ +2.34_r8_*r ! [K]

          if (allow_use_of_model_wind) then
             RaylRangeGate%AziAngle = 90._r8_+10._r8_*r ! [deg]
             RaylRangeGate%u = 5._r8_ ! [m/s] 
             RaylRangeGate%v = 5._r8_ ! [m/s] 
          endif

          ! and inputs used by:
          !calc_FP_Molecules_Only( &
          !     WorkingData, error_flag, m, &
          !     Optical_Properties_Params, &
          !     calibration_and_solid_angle,&
          !     FP_Molecules_Only,MolExt_Method,Molec_BackScat)
          
          !
          ! etc.
       end do
    end do

    ! warning, this one is not yet set!!
    !    Optical_Properties_Params

    Optical_Properties_Params%calibr_from_auxcal = .true.
    Optical_Properties_Params%MolExt_Method = MolExt_Method
    Optical_Properties_Params%PartExt_Method = PartExt_Method

    m = 1
    call Calc_Extinction(WorkingData, m, &
              Optical_Properties_Params, allow_use_of_model_wind, &
              error_flag)
    IF (error_flag .ne. no_error) return
    
    ! results are given in:
    ! WorkingData%Meas_Level_Data(m)%&
    !     RayleighMeas%RangeGate(r)%extinction_iterative
    ! WorkingData%Meas_Level_Data(m)%&
    !     RayleighMeas%RangeGate(r)%scattering_ratio_iterative
    ! WorkingData%Meas_Level_Data(m)%&
    !     RayleighMeas%RangeGate(r)%Xtalk_detected
    ! WorkingData%Meas_Level_Data(m)%&
    !     RayleighMeas%RangeGate(r)%scattering_ratio_iterative
    ! WorkingData%Meas_Level_Data(m)%&
    !     RayleighMeas%RangeGate(r)%layer_top
    ! WorkingData%Meas_Level_Data(m)%&
    !     RayleighMeas%RangeGate(r)%layer_bottom
    ! WorkingData%Meas_Level_Data(m)%&
    !     RayleighMeas%RangeGate(r)%layer_nbins
    ! WorkingData%Meas_Level_Data(m)%&
    !     RayleighMeas%RangeGate(r)%layer_method 
    ! 
    
    ! prints content of WorkingData
    call PrintWorkingData(WorkingData, prefix="testjos", PrintAll=.true.,&
                          error_flag=error_flag)
    IF (error_flag .ne. no_error) return

    ! delete the WorkingData structure
    call DeleteWorkingData(WorkingData, error_flag)
    if (error_flag .ne. no_error) return

    ! delete the copied auxcal data
    call Unload_CAL_data()
    
    call logmsg(log_progress, 'done with test_calc_part_extinction')
    
  end subroutine test_calc_part_extinction
    !  #]
  subroutine test_calc_fp_molecules_only
    !  #[
      
    ! call calc_FP_Molecules_Only
    
  end subroutine test_calc_fp_molecules_only
    !  #]

  subroutine test_get_ray_calib_from_auxcal(error_flag, &
       allow_use_of_model_wind, filename_auxcal, dummy_values)
    !  #[
    integer, intent(out) :: error_flag ! output
    logical, intent(in)  :: allow_use_of_model_wind
    
    ! AUXCAL input is optional for this test. If a filename is given
    ! then it will be used, otherwise dummy or missing values are used
    character(len=*), optional, intent(in)  :: filename_auxcal
    ! if no AUXCAL file is used, dummy but (hopefully) realistic dummy
    ! values will be provided if this optional switch is set to true,
    ! otherwise missing values will be used
    logical, optional, intent(in) :: dummy_values

    ! local variables
    TYPE(AuxCal_DataType) :: AuxCal
    real(r8_) :: calibration_auxcal, FP_Xtalk_factor_auxcal
    ! type(L2B_AuxPar_Type) :: L2B_AuxPar
    TYPE(WorkingDataType) :: WorkingData
    integer :: m, r
    integer, parameter :: N_meas = 1
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy
    
    ! These are module variables loaded and saved in lut_raycalib_handling.F90:
    !     RBC_rPtab, RBC_rTtab, RBC_rFtab, rNa, rNb
    !     Kray, CAL_rPtab, CAL_rTtab, CAL_rFtab, rC2, rC1
    
    ! inputs needed for call LUT_CAL_Intpol
    error_flag = no_error
    call logmsg(log_progress, 'starting test_get_ray_calib_from_auxcal')

    ! L2B_AuxPar%Data%WVM_Params%Optical_Properties_Params%calibr_from_auxcal = .true.
    ! L2B_AuxPar%Data%WVM_Params%Optical_Properties_Params%xtalk_from_auxcal = .true.

    if (present(filename_auxcal)) then
       call Init_AuxCal_DataStructure(AuxCal, error_flag)
       IF (error_flag .ne. no_error) return

       call InitReadAuxCalfileModule(error_flag=error_flag)
       IF (error_flag .ne. no_error) return

       ! read the file
       call ReadAuxCalfile(AuxCal, filename_auxcal, error_flag)
       IF (error_flag .ne. no_error) return

       ! Copy structure to multidimensional arrays
       call copy_AUXCAL_data(AuxCal, error_flag)
       IF (error_flag .ne. no_error) return

    end if

    ! setup workingdata to allow testing
    ! the get_ray_calib_from_auxcal algorithm
    call InitWorkingData(WorkingData)
    call AllocateMeasLevelData(WorkingData, N_Meas, error_flag)
    IF (error_flag .ne. no_error) return

    ! fill needed input data variables and structures
    do m=1,N_meas
       WorkingData%Meas_Level_Data(m)%laser_energy_per_measurement = 80._r8_ ! (mJ)
       WorkingData%Meas_Level_Data(m)%nr_of_pulses = 20
       do r=1,N_range_gates
          WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)%P = 1234.56_r8_ +r*432.1_r8_*r ! [Pa]
          WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)%T = 234.56_r8_ +2.34_r8_*r ! [K]
          WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)%IncAngle_bottom = 37.5_r8_ ! [deg]
          if (allow_use_of_model_wind) then
             WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)%AziAngle = 90._r8_+10._r8_*r ! [deg]
             WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)%u = 5._r8_ ! [m/s] 
             WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)%v = 5._r8_ ! [m/s] 
          endif
       end do
    end do

    m = 1
    r = 12
    call get_ray_calib_from_auxcal(WorkingData, m, r, &
         allow_use_of_model_wind, &
         calibration_auxcal, FP_Xtalk_factor_auxcal, error_flag)
    if (error_flag .ne. no_error) return

    call SetFAdoFull_or_Missing(calibration_auxcal,&
         str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    call logmsg(log_info, "calibration_auxcal = "//trim(str_FAdoxy), &
         realacc_precision=12)
    
    call SetFAdoFull_or_Missing(FP_Xtalk_factor_auxcal,&
         str_FAdoxy, error_flag)
    if (error_flag .ne. no_error) return
    call logmsg(log_info, "FP_Xtalk_factor_auxcal = "//trim(str_FAdoxy),&
         realacc_precision=12)

    if (present(filename_auxcal)) then
       ! delete the copied auxcal data
       call Unload_CAL_data()
    end if
    
    call logmsg(log_progress, 'done with test_get_ray_calib_from_auxcal')
    
  end subroutine test_get_ray_calib_from_auxcal
    !  #]
  
  subroutine dummy
    !  #[ old code    
    print *,'inside: dummy'

!  character(len=256) :: filename,filename_auxcal
!  integer            :: nr_BRCs_available
!  integer            :: read_which_BRC
!  integer            :: N_meas, m, mc ! not used: r
!  !real(r8_)          :: alt_mid
!  logical            :: is_LIPAS
!  integer            :: nr_of_BRCs_in_file
!  integer            :: nr_of_measurements_in_file
!  integer            :: nr_of_range_gates_in_file
!
!  integer, parameter :: N_meas_max    = 30 ! max used nr of meas. per BRC
!  
!  ! a struct to hold all necessary data for the processor
!  TYPE(WorkingDataType)      :: WorkingData
!  TYPE(AuxCal_DataType)      :: AuxCal
!
!  logical   :: calibr_from_auxcal,xtalk_from_auxcal
!  real(r8_) :: calibration_and_solid_angle, calibration_value_previous
!  real(r8_) :: FP_On_Upper_Bin_stdv_previous,FP_On_Upper_Bin_mean_previous
!  real(r8_) :: FP_On_Upper_Bin_thresh_mn,FP_On_Upper_Bin_thresh_mx
!  real(r8_) :: FP_On_Upper_Bin_mean,FP_On_Upper_Bin_stdv
!  integer  ,dimension(30,24) :: Xtalk_detect_2d
!  real(r8_),dimension(30,24) :: tau_aerosol_rangegate_2d
!  real(r8_),dimension(30,24) :: tau_layer_bin_2d
!  real(r8_) :: calibration_auxcal, FP_Xtalk_factor_auxcal
!  type(L2B_AuxPar_Type) :: L2B_AuxPar
    !
!    real(r8_)          :: Min_Altitude_for_Assuming_Rho_1
!  Min_Altitude_for_Assuming_Rho_1 = 10. ! [km]
!  N_meas = N_meas_max

!   allocate(L2B_AuxPar%Data)
!   call Init_L2B_AuxPar_Data(L2B_AuxPar%Data, error_flag)
!   IF (error_flag .ne. no_error) &
!        call program_abort(error_flag,"Init_L2B_AuxPar_Data")
! 
!  ! manually fill the relevant AuxPar fields,
!  ! so we don't have to read a full AuxPar file in this test program
!  !L2B_AuxPar%Data%WVM_Params%Optical_Properties_Params%ScatRatio_Method =
!  !L2B_AuxPar%Data%WVM_Params%Optical_Properties_Params%ScatRatio_Method2 =
!  !L2B_AuxPar%Data%WVM_Params%Optical_Properties_Params%PartExt_Method =
!  !L2B_AuxPar%Data%WVM_Params%Optical_Properties_Params%MolExt_Method =
!  !L2B_AuxPar%Data%WVM_Params%Optical_Properties_Params%Min_Altitude_for_Assuming_Rho_1 =
!  L2B_AuxPar%Data%WVM_Params%Optical_Properties_Params%k_power = 0.5_r8_
!  !L2B_AuxPar%Data%WVM_Params%Optical_Properties_Params%FP_Xtalk_factor = 
!  L2B_AuxPar%Data%WVM_Params%Optical_Properties_Params%window_width_x = 5
!  L2B_AuxPar%Data%WVM_Params%Optical_Properties_Params%window_width_y = 1
!  L2B_AuxPar%Data%WVM_Params%Optical_Properties_Params%calibr_from_auxcal = .true.
!  L2B_AuxPar%Data%WVM_Params%Optical_Properties_Params%xtalk_from_auxcal = .true.
!  L2B_AuxPar%Data%WVM_Params%Optical_Properties_Params%Apply_Median_Filter = .true.
!  
!  ! initiate Fabry-Perot calibration value
!  calibration_and_solid_angle = missing_indicator_FAdoxy
!  FP_On_Upper_Bin_stdv = missing_indicator_FAdoxy
!  FP_On_Upper_Bin_mean = missing_indicator_FAdoxy
!
!  ! For calibration, the default setting is to make use of AUX_CAL.
!  ! In principle, this should be better than calculating it from the
!  ! Rayleigh channel top bin (noisy) data.
!  calibr_from_auxcal=.false.
!
!  ! For the cross-talk factor, the default setting is to make use of AUX_CAL.
!  ! In principle, this should be better than calculating it from the
!  ! optical properties code.
!  xtalk_from_auxcal=.true.
!
!  IF (calibr_from_auxcal) THEN
!     !  #[ load AUX CAL file
!     call Init_AuxCal_DataStructure(AuxCal, error_flag)
!     IF (error_flag .ne. no_error) &
!          call program_abort(error_flag,"Init_AuxCal_DataStructure")  
!
!     call InitReadAuxCalfileModule(error_flag=error_flag)
!     IF (error_flag .ne. no_error) &
!          call program_abort(error_flag,"InitReadAuxCalfileModule")
!
!     ! filename without extension. Both the .HDR and .DBL are needed
!     filename_auxcal = "auxcal"
!
!     ! check availability of AUX_CAL file and read if available
!     call ReadAuxCalfile(AuxCal, filename_auxcal, error_flag)
!     !call ReadAuxCalfile(AuxCal, filename_auxcal, error_flag, Only_DBL=.true.)
!     if ( error_flag .ne. no_error ) then
!        calibr_from_auxcal = .false.
!        xtalk_from_auxcal  = .false.
!        call logmsg(log_debug, "AUX_CAL is not available or could not be read")
!     else
!        ! Copy structure to multidimensional arrays
!        call copy_AUXCAL_data(AuxCal, error_flag)
!     endif
!     !IF (error_flag .ne. no_error) &
!     !    call program_abort(error_flag,"ReadAuxCalfile")
!     !  #]
!  ENDIF
!
!  ! filename containing LIPAS or converted L2B or L2A Rayleigh
!  ! and Mie channel data
!  filename = "backscatterdata.dat"
!
!  is_LIPAS = .false.
!  !call Check_is_LIPAS(filename, is_LIPAS, error_flag)
!  !IF (error_flag .ne. no_error) &
!  !     call program_abort(error_flag,"Check_is_LIPAS")
!  !print *,"is_LIPAS = ", is_LIPAS
!
!!  print *,"testing subroutine: get_dimensions"
!!  call get_dimensions(filename, nr_of_BRCs_in_file, &
!!       nr_of_measurements_in_file, nr_of_range_gates_in_file, error_flag)
!!  IF (error_flag .ne. no_error) &
!!       call program_abort(error_flag,"get_dimensions")
!!  print *,"nr_of_BRCs_in_file = ", nr_of_BRCs_in_file
!!  print *,"nr_of_measurements_in_file = ", nr_of_measurements_in_file
!!  print *,"nr_of_range_gates_in_file = ", nr_of_range_gates_in_file
!
!  ! GJM 6/9/2016. This is not correct Jos, N_meas is the number of measurements
!  !               per BRC.
!  !N_meas = nr_of_measurements_in_file
!
!  ! ============================================================
!  !
!  !       Read lookup table for feature detection thresholding
!  !
!  ! ============================================================
!
!  ! loop over all BRCs in the file
!  read_which_BRC = 1
!  brc_loop: DO
!
!     ! WorkingData must be initialized/deleted every BRC so that
!     ! working values from a previous BRC are not retained 
!     call InitWorkingData(WorkingData)
!
!     call AllocateMeasLevelData(WorkingData, N_Meas, error_flag)
!     IF (error_flag .ne. no_error) &
!          call program_abort(error_flag,"AllocateMeasLevelData")
!
!     !call PrintWorkingData(WorkingData,prefix="testjos",PrintAll=.false.,&
!     !                      error_flag=error_flag)
!     !IF (error_flag .ne. no_error) &
!     !     call program_abort(error_flag,"PrintWorkingData")
!
!     ! This next matching is needed to transfer Mie scattering ratio
!     ! results to the Rayleigh channel.
!     ! It also is used by the PrintBackscatterRatio print command below.
!     DO m=1,N_meas
!        call Match_Mie_And_Rayleigh_Bins(WorkingData, m, error_flag)
!        IF (error_flag .ne. no_error) &
!             call program_abort(error_flag,"Match_Mie_And_Rayleigh_Bins")
!     END DO
!     
!     ! print*,'GJM - N_meas,N_range_gates ',N_meas,N_range_gates
!
!     ! GJM 6/9/2016. Commented all lines below; no dummy values.
!     !DO m=1,N_meas
!     !   DO r=1,N_range_gates
!     !      alt_mid = &
!     !           (WorkingData%Meas_Level_Data(m)%&
!     !                RayleighMeas%RangeGate(r)%alt_bottom_from_geoid + &
!     !            WorkingData%Meas_Level_Data(m)%&
!     !                RayleighMeas%RangeGate(r)%alt_top_from_geoid     )*0.5_r8_
!     !      WorkingData%Meas_Level_Data(m)%&
!     !           RayleighMeas%RangeGate(r)%calc_mol_backscatter = &
!     !           get_ref_mol_scat(alt_mid)
!     !
!     !      if (.not. is_LIPAS) then
!     !         ! fill the L1B scattering_ratio field with dummy data, to be able 
!     !         ! to the test transferring data from Mie to Rayleigh channel
!     !         WorkingData%Meas_Level_Data(m)%&
!     !              MieMeas%RangeGate(r)%scattering_ratio = &
!     !              0.01_r8_*m + 0.0001_r8_*r
!     !
!     !         ! fill the useful signals for the Rayleigh channel with
!     !         ! dummy data, so the Calibration_FP_On_Upper_Bin routine
!     !         ! calculates a result
!     !         WorkingData%Meas_Level_Data(m)%&
!     !              RayleighMeas%RangeGate(r)%Useful_Signal_Channel_A = &
!     !              123._r8_ + 0.1234_r8_*m 
!     !         WorkingData%Meas_Level_Data(m)%&
!     !              RayleighMeas%RangeGate(r)%Useful_Signal_Channel_B = &
!     !              123._r8_ - 0.0987_r8_*m
!     !
!     !         ! fill pointing data for the Rayleigh channel with
!     !         ! dummy data, so the Calibration_FP_On_Upper_Bin routine
!     !         ! calculates a result
!     !         WorkingData%Meas_Level_Data(m)%&
!     !              RayleighMeas%RangeGate(r)%satRange_bottom = &
!     !              405.1e3_r8_ + 12.34_r8_*m ! [m]
!     !         WorkingData%Meas_Level_Data(m)%&
!     !              RayleighMeas%RangeGate(r)%IncAngle_bottom = &
!     !              37.2_r8_ + 0.1122_r8_*m ! [deg]
!     !         !WorkingData%Meas_Level_Data(m)%&
!     !         !     RayleighMeas%RangeGate(r)%AziAngle = &
!     !         !     87.3_r8_ + 0.001_r8_*m ! [deg]
!     !
!     !         ! fill met data for the Rayleigh channel with
!     !         ! dummy data, so the Calibration_FP_On_Upper_Bin routine
!     !         ! calculates a result
!     !         WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)%P = &
!     !              23.4_r8_  + 1.23_r8_*m! [Pa]
!     !         WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)%T = &
!     !              220.0_r8_ - 2.34_r8_*m! [K]
!     !
!     !      end if
!     !   END DO
!     !END DO
!     
!     !call PrintWorkingData(WorkingData,prefix="testjos",PrintAll=.false.,&
!     !                      error_flag=error_flag)
!     !IF (error_flag .ne. no_error) &
!     !     call program_abort(error_flag,"PrintWorkingData")
!
!     ! ================================================================
!     !
!     ! ====  1.  Aeolus Rayleigh channel calibration
!
!     ! initiate Fabry-Perot calibration value for current observation
!     calibration_and_solid_angle = missing_indicator_FAdoxy
!     FP_On_Upper_Bin_stdv = missing_indicator_FAdoxy
!     FP_On_Upper_Bin_mean = missing_indicator_FAdoxy
!     !
!     ! There are two options:
!     ! 1.1. obtain and use calibration values from the AUX_CAL files
!     ! 1.2. do calibration on the upper Rayleigh bin
!     !
!print *,'DEBUGJOS" A'
!
!     IF (calibr_from_auxcal) THEN
!        !  #[ get calibration from AUX CAL file
!        ! Rayleigh channel calibration
!
!        ! center measurement of observation
!        mc = N_meas/2
!        call get_ray_calib_from_auxcal(WorkingData, &
!                  mc, 1, calibration_auxcal, FP_Xtalk_factor_auxcal, &
!                  error_flag )
!
!        IF ( error_flag .eq. no_error ) THEN
!           IF ( missing_real(calibration_auxcal) ) THEN
!              calibr_from_auxcal=.false.
!              calibration_and_solid_angle = missing_indicator_FAdoxy
!           ELSE
!              calibration_and_solid_angle = calibration_auxcal
!           ENDIF
!           IF ( missing_real(FP_Xtalk_factor_auxcal) ) THEN
!              xtalk_from_auxcal=.false.
!              FP_Xtalk_factor_auxcal = missing_indicator_FAdoxy
!           ELSE
!              calibration_and_solid_angle = calibration_auxcal
!           ENDIF
!        ELSE
!           calibr_from_auxcal = .false.
!           calibration_and_solid_angle = missing_indicator_FAdoxy
!           xtalk_from_auxcal = .false.
!           FP_Xtalk_factor_auxcal = missing_indicator_FAdoxy
!        ENDIF
!
!        print*,'calibration_auxcal ',calibration_and_solid_angle
!        print*,'FP_Xtalk_factor_auxcal ',FP_Xtalk_factor_auxcal
!
!        FP_On_Upper_Bin_stdv = missing_indicator_FAdoxy
!        FP_On_Upper_Bin_mean = missing_indicator_FAdoxy
!        !  #]
!     ENDIF
!
!     IF ( missing_real(calibration_and_solid_angle) ) THEN
!        !  #[ fall-back method (calibr. on upper bin)
!        
!        calibr_from_auxcal = .false.
!        xtalk_from_auxcal  = .false.
!
!        ! ====  1.2  FP calibration on upper bin
!
!        ! Currently, the Fabry-Perot calibration factor is calculated
!        ! for each BRC, without knowledge of previous BRCs.
!        ! In future releases checks on the validity of the calculated
!        ! calibration factor is determined and previous values used if
!        ! the new value is invalid.
!        calibration_value_previous = calibration_and_solid_angle
!        FP_On_Upper_Bin_stdv_previous = FP_On_Upper_Bin_stdv
!        FP_On_Upper_Bin_mean_previous = FP_On_Upper_Bin_mean
!
!        IF (PartExt_Method .eq. PartExt_Method_Iterative)  THEN
!
!           !calibration_and_solid_angle = missing_indicator_FAdoxy
!           
!           call Calibration_FP_On_Upper_Bin( &
!                   WorkingData, 1, N_meas, &
!                   MolExt_Method_Proper, &
!                   calibration_and_solid_angle, &
!                   FP_On_Upper_Bin_mean,FP_On_Upper_Bin_stdv, &
!                   error_flag)
!           print*,'calibration_and_solid_angle ',calibration_and_solid_angle, &
!                FP_On_Upper_Bin_mean, FP_On_Upper_Bin_stdv
!
!           ! Sanity check of calculated FP calibration value
!           ! Do not use new calibration value if FP signal is too noisy or if
!           ! the value deviates too much from the previous value
!           ! (e.g. when entering a PSC).
!           ! Alternatively, use the previous value
!           IF ( ( .not. missing_real(FP_On_Upper_Bin_mean_previous)) .and. &
!                ( .not. missing_real(FP_On_Upper_Bin_stdv_previous)) ) THEN
!              FP_On_Upper_Bin_thresh_mn = &
!                   FP_On_Upper_Bin_mean_previous - 3._r8_*FP_On_Upper_Bin_stdv_previous
!              FP_On_Upper_Bin_thresh_mx = &
!                   FP_On_Upper_Bin_mean_previous + 3._r8_*FP_On_Upper_Bin_stdv_previous
!              IF ( (FP_On_Upper_Bin_stdv .gt. 1.5_r8_*FP_On_Upper_Bin_stdv_previous) .OR. &
!                   (FP_On_Upper_Bin_mean .lt. FP_On_Upper_Bin_thresh_mn) .OR. &
!                   (FP_On_Upper_Bin_mean .gt. FP_On_Upper_Bin_thresh_mx) ) THEN
!                 print*,'GJM: OPC calibration exceeds thresholds '
!                 print*,'=> FP_On_Upper_Bin_stdv          = ',FP_On_Upper_Bin_stdv
!                 print*,'=> FP_On_Upper_Bin_stdv_previous = ',FP_On_Upper_Bin_stdv_previous
!                 print*,'=> FP_On_Upper_Bin_mean          = ',FP_On_Upper_Bin_mean
!                 print*,'=> FP_On_Upper_Bin_thresh_mn     = ',FP_On_Upper_Bin_thresh_mn
!                 print*,'=> FP_On_Upper_Bin_thresh_mx     = ',FP_On_Upper_Bin_thresh_mx
!                 calibration_and_solid_angle = calibration_value_previous
!              END IF
!           END IF
!        END IF
!        !  #]
!     ENDIF
!     IF ( missing_real(calibration_and_solid_angle) ) THEN
!        ! calibration on upper bin is always feasible
!        error_flag = error_programming
!        call program_abort(error_flag,"TestOpticalProperties -> "//&
!             "could not get valid Rayleigh calibration numbers")
!     END IF
!
!     print*,'GJM - Start with 2D Feature Detection'
!
!     ! initiate by setting values to missing
!     Xtalk_detect_2d         (:,:) = missing_indicator_integer
!     tau_aerosol_rangegate_2d(:,:) = missing_indicator_real
!     tau_layer_bin_2d        (:,:) = missing_indicator_real
!     call Feature_Detect_2D(Xtalk_detect_2d, &
!          WorkingData, MolExt_Method, & 
!          N_meas, calibration_and_solid_angle, &
!          L2B_AuxPar%Data%WVM_Params%Optical_Properties_Params, &
!          error_flag)
!
!     print*,'GJM - start extinction calculation'
!     
!     DO m=1,N_meas
!        call Calc_Extinction(WorkingData, m , &
!                  MolExt_Method, PartExt_Method, error_flag, &
!                  L2B_AuxPar%Data%WVM_Params%Optical_Properties_Params)
!
!        IF (error_flag .ne. no_error) &
!             call program_abort(error_flag,"Calc_Extinction")
!
!        ! double, is already done inside Calc_Extinction
!        !call Copy_Extinction_Rayl_to_Mie(WorkingData, m)
!
!        ! GJM. I have not changed this routine
!        call Calc_BackscatterRatio(WorkingData, m, error_flag, &
!                                   Method         = ScatRatio_Method, &
!                                   FallbackMethod = ScatRatio_Method2, &
!                                   Min_Altitude_for_Assuming_Rho_1 = &
!                                   Min_Altitude_for_Assuming_Rho_1)
!        IF (error_flag .ne. no_error) &
!             call program_abort(error_flag,"Calc_BackscatterRatio")
!     END DO
!
!     ! print BackscatterRatio, and Extinction
!     ! result for a single Measurement
!     !call PrintBackscatterRatio(WorkingData,Meas_Nr=1,&
!     !                           PrintClass=.false.)
!
!     ! delete the WorkingData structure, it will be allocated again for
!     ! the next BRC after reading the next BRC from the L1B file.
!     call DeleteWorkingData(WorkingData, error_flag)
!
!     ! as test, just loop once
!     ! exit brc_loop
!
!     read_which_BRC =  read_which_BRC + 1
!     IF (read_which_BRC .gt. nr_BRCs_available) exit brc_loop
!
!  END DO brc_loop
!
!  print *,"=================================="
!  print *,"nr of processed BRC's was: ",nr_BRCs_available
!  print *,"=================================="
!
!
  end subroutine dummy
  !  #]
end program TestOpticalProperties

! functions and subroutines in opticalproperties.F90
!=====================================
! called in test_calc_backscatterratio 
!=====================================
! subroutine Match_Mie_And_Rayleigh_Bins
! subroutine Calc_BackscatterRatio ! dispatcher routine
! subroutine Copy_Mie_BackscRatio_from_L1B
! subroutine SetScatRatio_to_1_if_no_Mie
! subroutine Copy_Backsc_Ratio_Mie_to_Rayl
! ==>not yet called:
!        subroutine Copy_BS_From_Iterative_Method
!        this calls in turn: subroutine Copy_Backsc_Ratio_Rayl_to_Mie

!=====================================
! called in test_calc_mol_extinction
!=====================================
! subroutine Get_expected_mol_bin_signal ! dispatcher routine
! subroutine Get_RayCal
! subroutine calc_vert_rangegate_size

!=====================================
! subroutine get_ray_calib_from_auxcal
!=====================================


! not yet tested ...

! function near_zero
! function almost_equal
! subroutine InitOpticalProperties
! subroutine CloseOpticalProperties
! subroutine Calc_Extinction ! dispatcher routine
! subroutine Calc_Extinction_Iterative
! subroutine Calibration_FP_On_Upper_Bin
! subroutine calc_FP_Molecules_Only
! subroutine Trans_Aerosol_FP_Only
! subroutine Feature_Properties
! subroutine Feature_Detect_2D
! subroutine median_2D
! subroutine Feature_Detect_Threshold
! subroutine Layer_Properties
! subroutine brute_force
! subroutine AMT_function
! subroutine NewRaph
! subroutine Copy_Extinction_Rayl_to_Mie
! subroutine Copy_Ext_From_Iterative_Method
! subroutine Copy_Iter_Layer_Results_to_Mie

! these 5 are only used to produce test prints for
! the TestOpticalPropertiesWithLIPAS.F90 tool
!
! function ConstructRayleighLevelString
! function ConstructMieLevelString
! function GetRealStringWidthExt
! function GetRealStringWidthBsc
! subroutine PrintBackscatterRatio
