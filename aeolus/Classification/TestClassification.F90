program TestClassification
  !  #[ Description:
  !     A test program for the Classification module

! REMARKS/TODO:
! -currently this test program tests the Classification,
!  and Meas_Selection_Weighting and ConstructObservations
!  modules.
!  Should we clean this and split this in 3 programs? JK.
! -currently the Classification and ConstructObservations
!  modules are both located in the Classification directory.
! -Should we clean this and give ConstructObservations
!  its own directory? JK.

  !   
  !  created:     08-04-2005, by: J. de Kloe, KNMI
  !
  !  Modifications:
  !  12-May-2006 D. Tan     Null use of ParKind1 module
  !  23-Jun-2006 J. de Kloe adapted to interface changes in 
  !                         OpticalProperties
  !  09-Aug-2006 J. de Kloe updated to changes in the Classification module
  !  17-Aug-2006 P. Poli    removed obsolete variables
  !  06-Oct-2006 J. de Kloe added use of WorkingDataType
  !  23-Oct-2006 D. Tan     Use of WorkingDataType for old L2B-working
  !  24-Apr-2007 J. de Kloe phase out the SummaryVars code
  !  28-Aug-2007 D. Tan     Remove reference to obsolete init routine.
  !  03-Sep-2007 P. Poli    Modified calls to Init_L... and Delete_L...
  !  04-Sep-2007 P. Poli    change L2BC_DataType to L2BC_BRC_DataType,
  !                         L1B_DataType to L1B_BRC_DataType
  !  05-Oct-2007 J. de Kloe added use of the new Meas_Selection_Weighting 
  !                         module
  !  26-Oct-2007 J. de Kloe removed 2 return statements in this main program
  !  16-Jan-2008 J. de Kloe phase out integer kind i_
  !  17-Jul-2008 J. de Kloe adapted to changed interface of
  !                         select_and_weigh_measurements
  !  10-Oct-2008 J. de Kloe added a missing deallocation
  !  23-Oct-2008 J. de Kloe adapted to changed InitWorkingdata call
  !  27-Oct-2008 J. de Kloe adapted interface of Init_L1B_BRC_DataStructure
  !  29-Mar-2011 J. de Kloe adapt to changed meas_map interface
  !  21-Jul-2011 J. de Kloe add looping on measurements
  !  01-Sep-2011 J. de Kloe adapted to several interface changes
  !  13-Sep-2011 J. de Kloe adapted to several interface changes
  !  14-Nov-2011 J. de Kloe add filling of the N_Meas_in_group and
  !                         N_BRC_in_group fields
  !  24-Nov-2011 J. de Kloe adapted to l2b_pcd changes
  !  02-Dec-2011 J. de Kloe adapted to changed workingdata
  !  12-Dec-2011 J. de Kloe adapted to changed workingdata
  !  02-Feb-2012 J. de Kloe adapted to changed workingdata
  !  23-Feb-2012 J. de Kloe adapted to interface changes
  !  27-Feb-2012 J. de Kloe cleanup L2B_AuxPar usage
  !  02-Nov-2012 J. de Kloe remove unused use imports
  !  06-Nov-2015 J. de Kloe adapt to new Opt.Prop. code by GJM
  !
  !  #]
  !  #[ Modules used:
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE LiteDataModule, only: Fill_WorkingData_With_Lite_old
  USE OpticalProperties, only: InitOpticalProperties,&
                               Calc_Extinction, Calc_BackscatterRatio,&
                               Copy_Extinction_Rayl_to_Mie, &
                               Copy_Backsc_Ratio_Rayl_to_Mie, &
                               PrintBackscatterRatio, &
                               Match_Mie_And_Rayleigh_Bins
  USE Classification, only: InitClassification, &
                            Classify_Mie_Meas_No_Clouds, &
                            Classify_Rayl_Meas_No_Clouds, &
                            Classify_Mie_Meas_Backsc_Ratio, &
                            Classify_Rayl_Meas_Backsc_Ratio
  USE Select_And_Weigh_Measurements, only: Select_And_Weigh_Rayleigh_Meas,&
                                           Select_And_Weigh_Mie_Meas
  USE Construct_Obs, only:  Construct_Rayleigh_Obs, Construct_Mie_Obs, &
                            Print_Constr_Obs_Rayleigh, Print_Constr_Obs_Mie
  ! a routine to define the globally used L1B data struct
  USE L1B_DataStructure, only: L1B_BRC_DataType, Init_L1B_BRC_DataStructure, &
                               Delete_L1B_BRC_DataStructure
  USE L2B_AuxPar_DataStructure, only: L2B_AuxPar_Type, Init_L2B_AuxPar, &
                               Init_L2B_AuxPar_Data, &
  !                             Scat_Ratio_from_L1B, &
                               Scat_Ratio_Dont_Use, &
                               Scat_Ratio_from_MieRayl,&
  !                             PartExt_Method_Undefined, &
                               PartExt_Method_Old, &
  !                             PartExt_Method_Iterative, &
                               MolExt_Method_Proper
  !                             MolExt_Method_Undefined, 
  !                             MolExt_Method_Parametrised
  USE Working_DataStructure, only: WorkingDataType,InitWorkingData, &
       DeleteWorkingData, AllocateMeasLevelData, &
       AllocateMieGroupResults, AllocateRaylGroupResults, &
       AsciiWrite_WhichL2BObs_Map
  USE EE_CFI_Datatypes, only: IntAuc, IntAus, & !, IntAul
                              missing_indicator_FAdoxy
  USE MolScat,  only: get_ref_mol_scat

  ! support modules
  USE Compiler_Features, only: iargc_aeolus,getarg_aeolus
!  USE VerbosityControl, only: VerbosityError, VerbosityWarn, VerbosityReport
  USE numerics, only: r8_
  USE ErrorHandler, only: no_error, error_allocate, error_cmdline_options
  USE ProfileInterpolate, only: profile_type, init_profile, delete_profile, &
                                interp_type_linear, extrap_type_linear
  USE Logging, only: Init_Logging, program_abort, catch_error
  USE lunmanager, only: fileunit_stdout
  USE AeolusConstants, only: Mie_Channel, Rayleigh_Channel, N_range_gates

  !  #]
  !  #[ Parameter/Variable/Type declarations

  implicit none

  ! variables
  character(len=256) :: filename
!  real(r8_)          :: alt_mid
!  real(r8_)          :: Threshold_BackscatterRatio ! never used
  integer            :: error_flag
  integer            :: nr_BRCs_available
  integer            :: read_which_BRC
  integer            :: AllocStatus
  integer            :: m, r
  integer(IntAus)    :: N_meas
  integer            :: nr_of_arguments, current_argument_nr
  character(len=256) :: current_argument
  logical            :: use_noclouds
  integer(IntAuc)    :: ScatRatio_Method, ScatRatio_Method2
  real(r8_)          :: Min_Altitude_for_Assuming_Rho_1
  real(r8_)          :: alt_mid
  logical            :: is_LIPAS
  
  ! define how the measurements are organised
  ! (in 67 profiles consisting of 24 range gates each)
  integer(IntAus), parameter :: N_meas_max    = 67 ! max used nr of meas.

  ! a struct to hold all necessary data for the processor
  TYPE(L1B_BRC_DataType)     :: L1B
  TYPE(WorkingDataType)      :: WorkingData
  TYPE(profile_type)         :: BackscRatio_Thresh_Profile
  TYPE(L2B_AuxPar_Type)      :: L2B_AuxPar

  logical   :: calibr_on_upper_bin
  real(r8_) :: calibration_and_solid_angle

  !  #]
  !  #[ program code
  print *,"running testprogram: TestClassification"

  ! init
  N_meas = N_meas_max
  error_flag = no_error
  use_noclouds = .false.
  is_LIPAS = .false.
  
  call Init_Logging("DEBUG","NOOP",error_flag)
  call catch_error(error_flag,"Init_Logging")

  ! set defaults
  ScatRatio_Method  = Scat_Ratio_from_MieRayl
  ScatRatio_Method2 = Scat_Ratio_Dont_Use
  
  Min_Altitude_for_Assuming_Rho_1 = 10. ! [km]

  ! read commandline arguments
  nr_of_arguments = iargc_aeolus()
  current_argument_nr = 0  
  DO WHILE (current_argument_nr .lt. nr_of_arguments)
     !  #[ process the given commandline arguments
     current_argument_nr = current_argument_nr+1
     call getarg_aeolus(current_argument_nr,current_argument)
     SELECT CASE (trim(current_argument))
     CASE ("-30") 
        print *,"using only 30 measurements"
        N_meas = 30
     CASE ("-nocloud")
        print *,"using no_cloud (dummy) classification"
        use_noclouds = .true.
     CASE DEFAULT
        print *,"commandline argument not recognised: ",trim(current_argument)
        error_flag = error_cmdline_options
        call program_abort(error_flag,"TestClassification")
     END SELECT
     !  #]
  END DO

  ! initialise the modules used by the program

  call InitOpticalProperties() !PartExt_Method = PartExt_Method_Old, &
                               !error_flag     = error_flag)
  !call catch_error(error_flag,"InitOpticalProperties")

  ! initialise the data structures used by the program

  ! note: the L1B is only a dummy structure here.
  ! it is only used by Calc_Extinction when PartExt_Method_Iterative
  ! is selected, but here we use PartExt_Method_Old
  ! also it is only used in Calc_BackscatterRatio when Scat_Ratio_from_L1B
  ! or Scat_Ratio_from_L1B_refined is selected,
  ! but here we use Scat_Ratio_from_MieRayl
  call Init_L1B_BRC_DataStructure(L1B)
  
  call Init_L2B_AuxPar(L2B_AuxPar, error_flag)
  call catch_error(error_flag,"Init_L2B_AuxPar")

  allocate(L2B_AuxPar%Data,STAT=AllocStatus)
  if (AllocStatus .ne. 0) &
       call program_abort(error_allocate,"TestClassification")

  call Init_L2B_AuxPar_Data(L2B_AuxPar%Data, error_flag)
  call catch_error(error_flag,"Init_L2B_AuxPar_Data")

  !call InitClassification(ChoosenVerbosity=VerbosityError)

  filename = "backscatterdata.dat"

  ! define a dummy threshold profile with value 2.0 everywhere
  ! to get the same results as the old 
  ! Threshold_BackscatterRatio = 2.0 setting.
  call init_profile(BackscRatio_Thresh_Profile,&
       (/0._r8_,30.e3_r8_/),(/2._r8_,2._r8_/),2, &
       "BackscRatio_Thresh_Profile", error_flag, &
       interpolation_type      = interp_type_linear,&
       extrapolation_type_down = extrap_type_linear,&
       extrapolation_type_up   = extrap_type_linear)
  call catch_error(error_flag,"init_profile")

  ! TODO: either adapt to use grouping here as well,
  ! or make explicit that this example is simplified
  ! so we don't get confused over what happens here.

  ! loop over all BRCs in the file
  read_which_BRC = 1
  brc_loop: DO

     ! WorkingData must be initialized/deleted every BRC so that
     ! working values from a previous BRC are not retained 
     call InitWorkingData(WorkingData)

     call AllocateMeasLevelData(WorkingData, int(N_Meas), error_flag)
     call catch_error(error_flag,"AllocateMeasLevelData")

     call AllocateMieGroupResults(WorkingData, 1, error_flag)
     call catch_error(error_flag,"AllocateMieGroupResults")

     call AllocateRaylGroupResults(WorkingData, 1, error_flag)
     call catch_error(error_flag,"AllocateRaylGroupResults")

     ! define a dummy grouping result
     WorkingData%Mie_Group_Results(1)%first_Meas = 1
     WorkingData%Mie_Group_Results(1)%last_Meas  = N_Meas
     WorkingData%Rayleigh_Group_Results(1)%first_Meas = 1
     WorkingData%Rayleigh_Group_Results(1)%last_Meas  = N_Meas
     
     call Fill_WorkingData_With_Lite_old(WorkingData, filename, &
                      read_which_BRC, nr_BRCs_available, error_flag)
     call catch_error(error_flag,"Fill_WorkingData_With_Lite_old")

     DO m=1,N_meas
        call Match_Mie_And_Rayleigh_Bins(WorkingData, m, error_flag)
        call catch_error(error_flag,"Match_Mie_And_Rayleigh_Bins")
     END DO

     calibr_on_upper_bin = .true.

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

     
     ! ====  1.  FP calibration on upper bin
     calibration_and_solid_angle = missing_indicator_FAdoxy
     !IF (calibr_on_upper_bin) THEN
     !   IF (PartExt_Method .eq. PartExt_Method_Iterative)  THEN
     !      call Calibration_FP_On_Upper_Bin( &
     !              WorkingData, &
     !              MolExt_Method_Proper, &
     !              calibration_and_solid_angle, &
     !              error_flag)
     !   END IF
     !ELSE ! no calibration on upper bin
     !   ! this should be copied from the instrument calibration
     !   ! but set it to 1 for now
     !   calibration_and_solid_angle = 1._r8_
     !   !print *,"JK: calibration placeholder for: ",&
     !   !     "calibration_and_solid_angle"
     !END IF
     
     DO m=1,N_meas
        call Calc_Extinction(WorkingData, m,                             &
                             MolExt_Method       = MolExt_Method_Proper, &
                             PartExt_Method      = PartExt_Method_Old,   &
                             error_flag          = error_flag,           &
                             calibr_on_upper_bin = calibr_on_upper_bin,  &
                  calibration_and_solid_angle=calibration_and_solid_angle)
        call catch_error(error_flag,"Calc_Extinction")

        call Copy_Extinction_Rayl_to_Mie(WorkingData, m)
        
        call Calc_BackscatterRatio(WorkingData, m, error_flag,         &
                                   Method         = ScatRatio_Method,  &
                                   FallbackMethod = ScatRatio_Method2, &
                                   Min_Altitude_for_Assuming_Rho_1 =   &
                                   Min_Altitude_for_Assuming_Rho_1 )
        call catch_error(error_flag,"Calc_BackscatterRatio")
        
        call Copy_Backsc_Ratio_Rayl_to_Mie(WorkingData, m, error_flag)
        call catch_error(error_flag,"Copy_Backsc_Ratio_Rayl_to_Mie")

        IF (use_noclouds) THEN
           ! switch to no-clouds for all rangebins as test     
           call Classify_Mie_Meas_No_Clouds(WorkingData, m)
           call Classify_Rayl_Meas_No_Clouds(WorkingData, m)
        ELSE
           call Classify_Mie_Meas_Backsc_Ratio(WorkingData, m, &
                                               BackscRatio_Thresh_Profile, &
                                               error_flag)
           call catch_error(error_flag,"Classify_Meas")
           call Classify_Rayl_Meas_Backsc_Ratio(WorkingData, m, &
                                                BackscRatio_Thresh_Profile, &
                                                error_flag)
           call catch_error(error_flag,"Classify_Meas")
        END IF

        ! debug prints
        !write(fileunit_stdout,"(a,i2)",advance="no") "Mie,  m=",m
        !DO r=1,24
        !   write(fileunit_stdout,"(1x,i1)",advance="no") &
        !        WorkingData%Meas_Level_Data(m)%MieMeas%RangeGate(r)%class
        !END DO
        !print *,""
        !
        !write(fileunit_stdout,"(a,i2)",advance="no") "Rayl, m=",m
        !DO r=1,24
        !   write(fileunit_stdout,"(1x,i1)",advance="no") &
        !        WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)%class
        !END DO
        !print *,""

        call Select_And_Weigh_Rayleigh_Meas(WorkingData, m, error_flag)
        call catch_error(error_flag,"Select_And_Weigh_Rayleigh_Meas")
        
        call Select_And_Weigh_Mie_Meas(WorkingData, m, error_flag)
        call catch_error(error_flag,"Select_And_Weigh_Mie_Meas")
        
     END DO

     call Construct_Rayleigh_Obs(WorkingData, 1, error_flag)
     call catch_error(error_flag,"Construct_Rayleigh_Obs")

     call Construct_Mie_Obs(WorkingData, 1, error_flag)
     call catch_error(error_flag,"Construct_Mie_Obs")

     ! print classification counts for this BRC
     call Print_Constr_Obs_Mie(WorkingData,1,error_flag)
     call catch_error(error_flag,"Print_Constr_Obs_Mie")

     call Print_Constr_Obs_Rayleigh(WorkingData,1,error_flag)
     call catch_error(error_flag,"Print_Constr_Obs_Rayleigh")

     ! print BackscatterRatio, Extinction and classification
     ! result for a single Measurement
     call PrintBackscatterRatio(WorkingData,Meas_Nr=1,PrintClass=.true.)
!     call PrintBackscatterRatio(WorkingData,&
!                                Meas_Nr=WorkingData%nr_of_measurements,&
!                                PrintClass=.true.)

     ! print the Map describing which measurement contributed
     ! to which observation for the Rayleigh channel
     print *,"Map of Rayleigh L1B measurements used:"
     call AsciiWrite_WhichL2BObs_Map(WorkingData,fileunit_stdout,&
                                     Rayleigh_channel,log_write=.true.,&
                                     error_flag=error_flag)
     call catch_error(error_flag,"AsciiWrite_WhichL2BObs_Map")

     print *,"Map of Mie L1B measurements used:"
     call AsciiWrite_WhichL2BObs_Map(WorkingData,fileunit_stdout,&
                                     Mie_channel,log_write=.false.,&
                                     error_flag=error_flag)
     call catch_error(error_flag,"AsciiWrite_WhichL2BObs_Map")

     ! delete the WorkingData structure, it will be allocated again for
     ! the next BRC after reading the next BRC from the L1B file.
     call DeleteWorkingData(WorkingData, error_flag)
     call catch_error(error_flag,"DeleteWorkingData")
     
     ! as test, just loop once
     ! exit brc_loop

     read_which_BRC =  read_which_BRC + 1
     IF (read_which_BRC .gt. nr_BRCs_available) exit brc_loop
  END DO brc_loop

  print *,"=================================="
  print *,"nr of processed BRC's was: ",nr_BRCs_available
  print *,"=================================="

  ! free allocated memory when done
  call Delete_L1B_BRC_DataStructure(L1B)
  !call DeleteWorkingData(WorkingData, error_flag)
  !call catch_error(error_flag,"DeleteWorkingData")
  
  call delete_profile(BackscRatio_Thresh_Profile, error_flag)
  call catch_error(error_flag,"delete_profile")
  deallocate(L2B_AuxPar%Data)

  !  #]
end program TestClassification
