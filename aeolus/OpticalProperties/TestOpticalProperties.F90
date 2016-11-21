program TestOpticalProperties
  !  #[ Description:
  !     A test program for the OpticalProperties module
  !   
  !     created:     05-01-2006, by: J. de Kloe
  !
  ! Modifications:
  !  12-May-2006 D. Tan      Null use of ParKind1 module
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
  !  06-Nov-2015 J. de Kloe  adapt to new Opt.Prop. code by GJM
  !  20-Jan-2016 J. de Kloe  add some REALACC statements
  !                          and adapt to small interface change
  !
  !  #]
  !  #[ Modules used:
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE OpticalProperties, only: InitOpticalProperties, &
                               PrintBackscatterRatio, &
                               Match_Mie_And_Rayleigh_Bins, &
                               Calc_Extinction, Calc_BackscatterRatio,&
                               Calc_Extinction_Old, &
                               Copy_Extinction_Rayl_to_Mie, &
                               Calibration_FP_On_Upper_Bin !, &
  !                             CloseOpticalProperties

  USE L2B_AuxPar_DataStructure, only: & !Scat_Ratio_Undefined, &
       Scat_Ratio_from_L1B_Mie, Scat_Ratio_from_L1B_Mie_refined, &
       Scat_Ratio_from_MieRayl,&
       Scat_Ratio_from_RaylOnly, Scat_Ratio_Dont_Use,&
       PartExt_Method_Old, PartExt_Method_Iterative, PartExt_Method_Dont_Use,&
       MolExt_Method_Parametrised, MolExt_Method_Proper, MolExt_Method_Dont_Use

  USE LiteDataModule, only: Fill_WorkingData_With_Lite_old, &
       Fill_WorkingData_With_LIPASdata, get_dimensions, Check_is_LIPAS

  ! a routine to define the globally used L1B data struct
  USE L1B_DataStructure, only: L1B_BRC_DataType, Init_L1B_BRC_DataStructure, &
                               Delete_L1B_BRC_DataStructure
  USE L1B_PCD_ADS, only: Init_L1B_PCD_ADS, Delete_L1B_PCD_ADS
  USE Working_Datastructure, only: WorkingDataType,InitWorkingData, &
                                   DeleteWorkingData, AllocateMeasLevelData
                                   !, PrintWorkingData
  USE EE_CFI_Datatypes, only: IntAuc, & ! IntAus, IntAul, &
                              missing_indicator_FAdoxy
  USE MolScat,  only: InitMolScatModule, get_ref_mol_scat

  ! support modules
  USE LunManager, only: get_lun, free_lun
  USE Compiler_Features, only: iargc_aeolus,getarg_aeolus
  USE numerics, only: r8_, missing_real
  USE ErrorHandler, only: no_error, error_cmdline_options ! error_allocate, 
  USE logging, only: program_abort
  USE AeolusConstants, only: N_range_gates

  ! for debugging only
  USE Working_Datastructure, only: PrintWorkingData
  
  !  #]
  !  #[ Parameter/Variable/Type declarations

  implicit none

  ! variables
  character(len=256) :: filename
  integer            :: error_flag
  integer            :: nr_BRCs_available
  integer            :: read_which_BRC
  integer            :: N_meas, r, m
  integer            :: nr_of_arguments, current_argument_nr
  character(len=256) :: current_argument
  character(len=256) :: scatteringratio_type
  integer(IntAuc)    :: ScatRatio_Method, ScatRatio_Method2
  character(len=256) :: molext_type
  integer(IntAuc)    :: MolExt_Method
  character(len=256) :: partext_type
  integer(IntAuc)    :: PartExt_Method
  real(r8_)          :: alt_mid
  real(r8_)          :: Min_Altitude_for_Assuming_Rho_1
  logical            :: is_LIPAS
  integer            :: nr_of_BRCs_in_file
  integer            :: nr_of_measurements_in_file
  integer            :: nr_of_range_gates_in_file
  
  ! a struct to hold all necessary data for the processor
  TYPE(WorkingDataType)      :: WorkingData

  logical   :: calibr_on_upper_bin
  real(r8_) :: calibration_and_solid_angle,calibration_value_previous
  real(r8_) :: FP_On_Upper_Bin_stdv_previous,FP_On_Upper_Bin_mean_previous
  real(r8_) :: FP_On_Upper_Bin_thresh_mn,FP_On_Upper_Bin_thresh_mx
  real(r8_) :: FP_On_Upper_Bin_mean,FP_On_Upper_Bin_stdv

  !  #]
  !  #[ program code
  print *,"running testprogram: TestClassification"

  ! init
  error_flag = no_error
  call InitMolScatModule()

  ! initiate Fabry-Perot calibration value
  calibration_and_solid_angle = missing_indicator_FAdoxy
  FP_On_Upper_Bin_stdv = missing_indicator_FAdoxy
  FP_On_Upper_Bin_mean = missing_indicator_FAdoxy

  ! set defaults
  ScatRatio_Method  = Scat_Ratio_from_L1B_Mie
  ScatRatio_Method2 = Scat_Ratio_Dont_Use
  MolExt_Method     = MolExt_Method_Proper
  ! GJM - 1/7/2015
  !PartExt_Method    = PartExt_Method_Old
   PartExt_Method    = PartExt_Method_Iterative
  Min_Altitude_for_Assuming_Rho_1 = 10. ! [km]

  ! read commandline arguments
  nr_of_arguments = iargc_aeolus()
  print *,"nr_of_arguments: ",nr_of_arguments
  current_argument_nr = 0  
  DO WHILE (current_argument_nr .lt. nr_of_arguments)
     !  #[ process the given commandline arguments

     current_argument_nr = current_argument_nr+1
     call getarg_aeolus(current_argument_nr,current_argument)
     print*,'current_argument ',trim(current_argument)
     SELECT CASE (trim(current_argument))
     CASE("-ScatteringRatio")
        !  #[
        current_argument_nr = current_argument_nr+1
        IF (current_argument_nr .gt. nr_of_arguments) THEN
           print *,"type is missing after -ScatteringRatio option !!!"
           error_flag = error_cmdline_options
           call program_abort(error_flag,"TestOpticalProperties")
        END IF
        call getarg_aeolus(current_argument_nr,scatteringratio_type)
        select case (scatteringratio_type)
        case("L1BMie")
           ScatRatio_Method = Scat_Ratio_from_L1B_Mie
        case("L1BMieRefined")
           ScatRatio_Method = Scat_Ratio_from_L1B_Mie_refined
        case("MieRayl")
           ScatRatio_Method = Scat_Ratio_from_MieRayl
           ! this method is no longer available
           !ScatRatio_Method = Scat_Ratio_from_MieRayl
           !print *,"type -ScatteringRatio MieRayl is no longer available!"
           !error_flag = error_cmdline_options
           !call program_abort(error_flag,"TestOpticalProperties")
        case("RaylOnly")
           ! this is the new Optical Properties code
           ScatRatio_Method = Scat_Ratio_from_RaylOnly
        case("DontUse")
           print *,"ERROR: the DontUse switch is only usefull for the"
           print *,"fall-back method, not for the 1st choice method !!"
           print *,"Update the L2B_Proc_Settings module if you really need"
           print *,"the option to switch off this calculation..."
           error_flag = error_cmdline_options
           call program_abort(error_flag,"TestOpticalProperties")
        case default
           print *,"unrecognised scatteringratio type: ",&
                trim(scatteringratio_type)
           error_flag = error_cmdline_options
           call program_abort(error_flag,"TestOpticalProperties")
        end select
        print *,'using scatteringratio type: ',trim(scatteringratio_type)
        !  #]
     CASE("-ScatteringRatio2")
        !  #[
        current_argument_nr = current_argument_nr+1
        IF (current_argument_nr .gt. nr_of_arguments) THEN
           print *,"type is missing after -ScatteringRatio2 option !!!"
           error_flag = error_cmdline_options
           call program_abort(error_flag,"TestOpticalProperties")
        END IF
        call getarg_aeolus(current_argument_nr,scatteringratio_type)
        select case (scatteringratio_type)
        case("L1BMie")
           ScatRatio_Method2 = Scat_Ratio_from_L1B_Mie
        case("L1BMieRefined")
           ScatRatio_Method2 = Scat_Ratio_from_L1B_Mie_refined
        case("MieRayl")
           ScatRatio_Method2 = Scat_Ratio_from_MieRayl
           ! this method is no longer available
           !ScatRatio_Method2 = Scat_Ratio_from_MieRayl
           !print *,"type -ScatteringRatio MieRayl is no longer available!"
           !error_flag = error_cmdline_options
           !call program_abort(error_flag,"TestOpticalProperties")
        case("RaylOnly")
           ! this is the new Optical Properties code
           ScatRatio_Method2 = Scat_Ratio_from_RaylOnly
        case("DontUse")
           ScatRatio_Method2 = Scat_Ratio_Dont_Use
        case default
           print *,"unrecognised scatteringratio2 type: ",&
                trim(scatteringratio_type)
           error_flag = error_cmdline_options
           call program_abort(error_flag,"TestOpticalProperties")
        end select
        print *,'using scatteringratio2 type: ',trim(scatteringratio_type)
        !  #]
     CASE("-MolExt")
        !  #[
        current_argument_nr = current_argument_nr+1
        IF (current_argument_nr .gt. nr_of_arguments) THEN
           print *,"type is missing after -MolExt option !!!"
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
        case("Old")
           ! this is no longer functional
           PartExt_Method = PartExt_Method_Old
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
     CASE DEFAULT
        print *,"commandline argument not recognised: ",trim(current_argument)
        error_flag = error_cmdline_options
        call program_abort(error_flag,"TestOpticalProperties")
     END SELECT
     !  #]
  END DO

  ! initialise the modules used by the program
  ! not needed, only calls InitMolScatModule
  !call InitOpticalProperties() !PartExt_Method, error_flag)
  !IF (error_flag .ne. no_error) &
  !     call program_abort(error_flag,"InitOpticalProperties")

  filename = "backscatterdata.dat"

  call Check_is_LIPAS(filename, is_LIPAS, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"Check_is_LIPAS")
  print *,"is_LIPAS = ", is_LIPAS

  print *,"testing subroutine: get_dimensions"
  call get_dimensions(filename, nr_of_BRCs_in_file, &
       nr_of_measurements_in_file, nr_of_range_gates_in_file, error_flag)
  IF (error_flag .ne. no_error) &
       call program_abort(error_flag,"get_dimensions")
  print *,"nr_of_BRCs_in_file = ", nr_of_BRCs_in_file
  print *,"nr_of_measurements_in_file = ", nr_of_measurements_in_file
  print *,"nr_of_range_gates_in_file = ", nr_of_range_gates_in_file

  N_meas = nr_of_measurements_in_file
  
  ! loop over all BRCs in the file
  read_which_BRC = 1
  brc_loop: DO

     ! WorkingData must be initialized/deleted every BRC so that
     ! working values from a previous BRC are not retained 
     call InitWorkingData(WorkingData)

     call AllocateMeasLevelData(WorkingData, N_Meas, error_flag)
     IF (error_flag .ne. no_error) &
          call program_abort(error_flag,"AllocateMeasLevelData")

     !call PrintWorkingData(WorkingData,prefix="testjos",PrintAll=.false.,&
     !                      error_flag=error_flag)
     !IF (error_flag .ne. no_error) &
     !     call program_abort(error_flag,"PrintWorkingData")
     
     ! GJM, change this routine. Read L1B instead of LITE
     if (is_LIPAS) then
        call Fill_WorkingData_With_LIPASdata(WorkingData, filename, &
                          read_which_BRC, nr_BRCs_available, error_flag)
        IF (error_flag .ne. no_error) &
             call program_abort(error_flag,"Fill_WorkingData_With_LIPASdata")
        print *,"LIPAS generated Lite data was successfully read"
     else
        ! the next routine only fills the altitudes, signal levels
        ! and bin_QC flags.
        call Fill_WorkingData_With_Lite_old(WorkingData, filename, &
                          read_which_BRC, nr_BRCs_available, error_flag)
        IF (error_flag .ne. no_error) &
             call program_abort(error_flag,"Fill_WorkingData_With_Lite_old")
        print *,"Old Lite data was successfully read"
     end if

     ! This next matching is needed to transfer Mie scattering ratio
     ! results to the Rayleigh channel.
     ! It also is used by the PrintBackscatterRatio print command below.
     DO m=1,N_meas
        call Match_Mie_And_Rayleigh_Bins(WorkingData, m, error_flag)
        IF (error_flag .ne. no_error) &
             call program_abort(error_flag,"Match_Mie_And_Rayleigh_Bins")
     END DO
     
     ! print*,'GJM - N_meas,N_range_gates ',N_meas,N_range_gates

     DO m=1,N_meas
        DO r=1,N_range_gates
           alt_mid = &
                (WorkingData%Meas_Level_Data(m)%&
                     RayleighMeas%RangeGate(r)%alt_bottom_from_geoid + &
                 WorkingData%Meas_Level_Data(m)%&
                     RayleighMeas%RangeGate(r)%alt_top_from_geoid     )*0.5_r8_
           WorkingData%Meas_Level_Data(m)%&
                RayleighMeas%RangeGate(r)%calc_mol_backscatter = &
                get_ref_mol_scat(alt_mid)

           if (.not. is_LIPAS) then
              ! fill the L1B scattering_ratio field with dummy data, to be able 
              ! to the test transferring data from Mie to Rayleigh channel
              WorkingData%Meas_Level_Data(m)%&
                   MieMeas%RangeGate(r)%scattering_ratio = &
                   0.01_r8_*m + 0.0001_r8_*r

              ! fill the useful signals for the Rayleigh channel with
              ! dummy data, so the Calibration_FP_On_Upper_Bin routine
              ! calculates a result
              WorkingData%Meas_Level_Data(m)%&
                   RayleighMeas%RangeGate(r)%Useful_Signal_Channel_A = &
                   123._r8_ + 0.1234_r8_*m 
              WorkingData%Meas_Level_Data(m)%&
                   RayleighMeas%RangeGate(r)%Useful_Signal_Channel_B = &
                   123._r8_ - 0.0987_r8_*m

              ! fill pointing data for the Rayleigh channel with
              ! dummy data, so the Calibration_FP_On_Upper_Bin routine
              ! calculates a result
              WorkingData%Meas_Level_Data(m)%&
                   RayleighMeas%RangeGate(r)%satRange_bottom = &
                   405.1e3_r8_ + 12.34_r8_*m ! [m]
              WorkingData%Meas_Level_Data(m)%&
                   RayleighMeas%RangeGate(r)%IncAngle_bottom = &
                   37.2_r8_ + 0.1122_r8_*m ! [deg]
              !WorkingData%Meas_Level_Data(m)%&
              !     RayleighMeas%RangeGate(r)%AziAngle = &
              !     87.3_r8_ + 0.001_r8_*m ! [deg]

              ! fill met data for the Rayleigh channel with
              ! dummy data, so the Calibration_FP_On_Upper_Bin routine
              ! calculates a result
              WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)%P = &
                   23.4_r8_  + 1.23_r8_*m! [Pa]
              WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)%T = &
                   220.0_r8_ - 2.34_r8_*m! [K]

           end if
        END DO
     END DO

     !call PrintWorkingData(WorkingData,prefix="testjos",PrintAll=.false.,&
     !                      error_flag=error_flag)
     !IF (error_flag .ne. no_error) &
     !     call program_abort(error_flag,"PrintWorkingData")

     calibr_on_upper_bin=.false.
     if ( (ScatRatio_Method  .eq.  Scat_Ratio_from_RaylOnly) .or. &
          (ScatRatio_Method2 .eq.  Scat_Ratio_from_RaylOnly)      ) then
        calibr_on_upper_bin=.true.
     end if

     print *,"calibr_on_upper_bin = ", calibr_on_upper_bin
     
     ! ====  1.  FP calibration on upper bin

     ! Currently, the Fabry-Perot calibration factor is calculated for each
     ! BRC, without knowledge of previous BRCs. In future releases checks on
     ! the validity of the calculated calibration factor is determined and
     ! previous values used if the new value is invalid.
     calibration_value_previous = calibration_and_solid_angle
     FP_On_Upper_Bin_stdv_previous = FP_On_Upper_Bin_stdv
     FP_On_Upper_Bin_mean_previous = FP_On_Upper_Bin_mean

     IF (calibr_on_upper_bin) THEN
        IF (PartExt_Method .eq. PartExt_Method_Iterative)  THEN

           call Calibration_FP_On_Upper_Bin( &
                   WorkingData, 1, N_meas, &
                   MolExt_Method_Proper, &
                   calibration_and_solid_angle, &
                   FP_On_Upper_Bin_mean,FP_On_Upper_Bin_stdv, &
                   error_flag)
           if (error_flag .ne. no_error) &
                call program_abort(error_flag, "Calibration_FP_On_Upper_Bin")

           print *,'REALACC(12)'
           print *,'calibration_and_solid_angle = ',calibration_and_solid_angle
           print *,'FP_On_Upper_Bin_mean/stdev = ', &
                FP_On_Upper_Bin_mean, FP_On_Upper_Bin_stdv
           print *,'ENDREALACC'
           
           ! Sanity check of calculated FP calibration value
           ! Do not use new calibration value if FP signal is too noisy
           ! or if the value deviates too much from the previous value
           ! (e.g. when entering a PSC).
           ! Alternatively, use the previous value
           IF ( ( .not. missing_real(FP_On_Upper_Bin_mean_previous)) .and. &
                ( .not. missing_real(FP_On_Upper_Bin_stdv_previous)) ) THEN
              FP_On_Upper_Bin_thresh_mn = FP_On_Upper_Bin_mean_previous - &
                                          3._r8_*FP_On_Upper_Bin_stdv_previous
              FP_On_Upper_Bin_thresh_mx = FP_On_Upper_Bin_mean_previous + &
                                          3._r8_*FP_On_Upper_Bin_stdv_previous
              IF ( ( FP_On_Upper_Bin_stdv .gt. &
                     1.5_r8_*FP_On_Upper_Bin_stdv_previous) .OR. &
                   (FP_On_Upper_Bin_mean .lt. FP_On_Upper_Bin_thresh_mn) .OR. &
                   (FP_On_Upper_Bin_mean .gt. FP_On_Upper_Bin_thresh_mx) ) THEN
                 print*,'GJM: OPC calibration exceeds thresholds '
                 print*,'=> FP_On_Upper_Bin_stdv          = ', &
                      FP_On_Upper_Bin_stdv
                 print*,'=> FP_On_Upper_Bin_stdv_previous = ', &
                      FP_On_Upper_Bin_stdv_previous
                 print*,'=> FP_On_Upper_Bin_mean          = ', &
                      FP_On_Upper_Bin_mean
                 print*,'=> FP_On_Upper_Bin_thresh_mn     = ', &
                      FP_On_Upper_Bin_thresh_mn
                 print*,'=> FP_On_Upper_Bin_thresh_mx     = ', &
                      FP_On_Upper_Bin_thresh_mx
                 ! set it back to previous BRC result
                 ! if it does not meet these above threshold checks
                 calibration_and_solid_angle = calibration_value_previous
              END IF
           END IF
        END IF

        print *,"REALACC(12)"
        print *,"BRC: ", read_which_BRC, &
             "using calibration_and_solid_angle = ", calibration_and_solid_angle
        print *,"ENDREALACC"
     ELSE ! no calibration on upper bin
        ! this should be copied from the instrument calibration
        ! but set it to 1 for now
        ! NOTE: this is not very useful, so better not use this option
        calibration_and_solid_angle = 1._r8_
        !print *,"JK: calibration placeholder for: ",&
        !     "calibration_and_solid_angle"
     END IF

     IF (PartExt_Method .eq. PartExt_Method_Iterative)  THEN
        print*,'GJM - start extinction calculation'
     END IF
     
     DO m=1,N_meas
        !print *,'m=',m,'rho=',&
        !  WorkingData%Meas_Level_Data(m)%MieMeas%RangeGate(:)%scattering_ratio
        call Calc_Extinction(WorkingData, m, &
                             MolExt_Method, PartExt_Method, error_flag, &
                             calibr_on_upper_bin, &
                             calibration_and_solid_angle)

        IF (error_flag .ne. no_error) &
             call program_abort(error_flag,"Calc_Extinction")

        ! GJM. I have not changed this routine
        call Calc_BackscatterRatio(WorkingData, m, error_flag, &
                                   Method         = ScatRatio_Method, &
                                   FallbackMethod = ScatRatio_Method2, &
                                   Min_Altitude_for_Assuming_Rho_1 = &
                                   Min_Altitude_for_Assuming_Rho_1)
        IF (error_flag .ne. no_error) &
             call program_abort(error_flag,"Calc_BackscatterRatio")
     END DO

     ! print BackscatterRatio, and Extinction
     ! result for a single Measurement
     call PrintBackscatterRatio(WorkingData,Meas_Nr=1,&
                                PrintClass=.false.)

     ! delete the WorkingData structure, it will be allocated again for
     ! the next BRC after reading the next BRC from the L1B file.
     call DeleteWorkingData(WorkingData, error_flag)
     IF (error_flag .ne. no_error) &
          call program_abort(error_flag,"DeleteWorkingData")

     ! as test, just loop once
     ! exit brc_loop

     read_which_BRC =  read_which_BRC + 1
     IF (read_which_BRC .gt. nr_BRCs_available) exit brc_loop
  END DO brc_loop

  print *,"=================================="
  print *,"nr of processed BRC's was: ",nr_BRCs_available
  print *,"=================================="

  ! free allocated memory when done
  !call DeleteWorkingData(WorkingData, error_flag)
  !IF (error_flag .ne. no_error) &
  !     call program_abort(error_flag,"DeleteWorkingData"))

  !  call CloseOpticalProperties

  !  #]
end program TestOpticalProperties

