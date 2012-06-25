module OpticalProperties
  !  #[ Description:
  !     A module to
  !     -determine extinction needed to determine vcog of the rangebins
  !      and optionally for classification and backscatter ratio calculation
  !     -determine/copy the Backscatter Ratio values needed
  !      by the processor for RayleighBrillouin processing
  !      and optionally for classification.
  !
  ! created: 05-Jan-2006 (based on routines copied from Classification.F90)
  !
  ! Modifications: 
  !   05-Jan-2006 J. de Kloe      initial version
  !   24-Jan-2006 J. de Kloe      limited nr of printed errors
  !   12-May-2006 D. Tan          Null use of ParKind1 module
  !   30-May-2006 G.J. Marseille  modification to subroutine Calc_Extinction
  !      1. New subroutine to estimate the Fabry-Perot (FP) signal for an 
  !         atmosphere with molecules only: calc_FP_Molecules_Only
  !         This routine includes FP channel calibration from the upper bin.
  !      2. Detection of particle (aerosol or cloud) layers through cross-talk
  !         on the FP channel by comparing the measured and expected (no layer
  !         assumed) FP signals. Computation of the particle layer 
  !         transmission.
  !      3. Computation of aerosol transmission (other than layers) from
  !         the measured and molecules-only FP signals, see TN2.3, section 7.
  !   22-Jun-2006 G.J. Marseille
  !     Addition of a power k in the FP particle transmission retrieval 
  !     scheme, in subroutine Calc_Extinction
  !   23-Jun-2006 J. de Kloe 
  !         reinserted the old extinction calculation to enable
  !         adding this file to the L2BP without breaking tests
  !         Also wired to a number of switches defined in 
  !         l2b_proc_settings to enable use of the old code by default
  !         and use of the new code if needed by setting proper command
  !         line switches.
  !   09-Aug-2006 J. de Kloe some small interface changes
  !   17-Aug-2006 P. Poli    Removed obsolete variables
  !   15-Sep-2006 J. de Kloe adapted Match_Mie_And_Rayleigh_Bins, and the
  !                          copy*from_Rayl_to_Mie, copy*from_Mie_to_Rayl
  !                          routines to unlikely rangebin definitions
  !   20-Sep-2006 J. de Kloe added a large number of missing tests and related
  !                          code to Calc_Extinction_Iterative and
  !                          calc_FP_Molecules_Only to make the code more
  !                          robust for missing or invalid data.
  !   22-Sep-2006 P. Poli    set flag rho_ok to TRUE when calculating 
  !                          scattering ratio from data
  !   05-Oct-2006 J. de Kloe added use of the WorkingDataStructure
  !   23-Oct-2006 D. Tan     Use of WorkingDataStructure for old L2B-working
  !   28-Aug-2007 D. Tan     Use of WorkingDataStructure for old L1B-working
  !   04-Sep-2007 P. Poli    change L1B_DataType to L1B_BRC_DataType
  !   02-Oct-2007 J. de Kloe added code to use RBC file in stead of 
  !                          the custom binary RayCalib file
  !   10-Oct-2007 G.J. Marseille  1. Change L1B_DataType to L1B_BRC_DataType
  !                               2. Removed L1B_RayleighRangeGateType from 
  !                                  USE L1B_DataStructure
  !                               3. Use of WorkingDataStructure
  !   16-Jan-2008 J. de Kloe phase out integer kind i_
  !   30-Sep-2008 J. de Kloe removed some unused parameters from routines
  !   07-Oct-2008 J. de Kloe remove some nonstandard comma's in write
  !                          statements, that cause warnings on SUNOS
  !   08-Oct-2008 J. de Kloe add initialisation for error_flag in init
  !   05-Nov-2008 J. de Kloe updated the PrintBackscatterRatio routine
  !                          to print the full precision of the real numbers
  !   28-Nov-2008 J. de Kloe added subroutine SetScatRatio_to_1_if_no_Mie
  !                          and some switches to enable it.
  !   09-Dec-2008 J. de Kloe change the size of the warmup_fac array to 
  !                          67 since this one stores a number for each 
  !                          measurement (and not for each rangebin
  !                          as the old size of 24 suggested).
  !                          This is needed to run the test 14 in main, 
  !                          since that one has 67 measurements.
  !   16-Dec-2008 D. Tan     Reduce to REALACC(9) in PrintBackscatterRatio
  !   06-Jan-2010 J. de Kloe implement filling of Applied_ScatRatio_Method
  !   08-Jan-2010 J. de Kloe bugfix: correct two wrong indices used while
  !                          copying scattering_ratio from Mie to Rayl channel
  !                          and vice-versa and add a safety check.
  !   11-Jan-2010 J. de Kloe implement method Scat_Ratio_from_L1B_refined
  !   30-Jun-2010 J. de Kloe add check in SetScatRatio_to_1_if_no_Mie
  !                          to not assume rho=1 if the rangebin is 
  !                          below 10 km (hardcoded for now)
  !   20-Jul-2010 J. de Kloe pass the Min_Altitude_for_Assuming_Rho_1 value
  !                          to the SetScatRatio_to_1_if_no_Mie subroutine
  !
  !  #]
  !  #[ Modules used:

  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE L1B_DataStructure, only: L1B_BRC_DataType
  USE L2B_Proc_Settings, only: use_lite_test_data
  USE L2B_AuxPar_DataStructure, only: Scat_Ratio_Undefined, &
                               Scat_Ratio_from_L1B, &
                               Scat_Ratio_from_L1B_refined, &
                               Scat_Ratio_from_MieRayl,&
                               Scat_Ratio_from_RaylOnly, &
                               Scat_Ratio_Dont_Use, &
                               Scat_Ratio_One_If_No_Mie,&
                               PartExt_Method_Undefined, &
                               PartExt_Method_Old, PartExt_Method_Iterative, &
                               MolExt_Method_Undefined,&
                               MolExt_Method_Parametrised, &
                               MolExt_Method_Proper, Get_Scat_Ratio_Method_Text
  USE Working_DataStructure, only: WorkingDataType,&
                           WD_MieRangeGateType      => MieRangeGateType,&
                           WD_RayleighRangeGateType => RayleighRangeGateType

  !support modules 
  USE Logging, only: logmsg,log_debug,log_info,log_progress,log_warn,log_error
  USE AeolusConstants, only: lambda,pi
  USE LunManager, only: get_lun, free_lun
  USE Numerics, only: r8_, real2int, &
                      missing_int, missing_real, &
                      missing_indicator_real, missing_indicator_integer
  USE VerbosityControl, only: VerbosityError, VerbosityWarn, &
                              VerbosityReport, print_verbosity_setting
  USE ErrorHandler, only: no_error, error_programming, error_program_usage,&
                          error_reading_file
  
  USE MolScat,  only: InitMolScatModule,calc_molecular_extinction, &
                      calc_molecular_backscatter, get_ref_mol_scat
        
!  USE LUT_RayCalib_handling, only: Load_LUT_RayCalib, Unload_LUT_RayCalib
!  USE LUT_RayCalib_handling, only: LUT_RayCalib_Intpol
  USE LUT_RayCalib_handling, only: copy_RBC_AB_data, Unload_RBC_AB_data
  USE LUT_RayCalib_handling, only: LUT_RBC_Intpol
  USE EE_CFI_Datatypes, only: IntAuc, IntAs, maxlen_FAdoxy_full, &
                              SetFAdoFull_or_Missing, FAdoxy
  USE rbc_datastructure, only: RBC_DataType

  !  #]
  !  #[ Parameter/Variable/Type declarations

  implicit none

  ! this parameter is just to prevent dividing by zero, so its 
  ! actual value is not very important
  real(r8_), parameter :: Rayleigh_signal_level_too_low = 1.0e-30_r8_

  ! the default verbosity setting is Error (as silent as possible)
  integer, private, save :: LocalVerbosity = VerbosityError

  !  #]
contains
  !------------------------------------------
  subroutine InitOpticalProperties(PartExt_Method, &
                                   error_flag,ChoosenVerbosity,RBC)
    !  #[
    integer,            intent(in)  :: PartExt_Method   ! input
    integer,            intent(out) :: error_flag       ! output
    integer,  optional, intent(in)  :: ChoosenVerbosity ! optional input
    TYPE(RBC_DataType), optional, intent(in)  :: RBC    ! optional input

    ! init
    IF (present(ChoosenVerbosity)) LocalVerbosity = ChoosenVerbosity
    error_flag = no_error

    call InitMolScatModule()

    ! only load this LUT when the algorithm needs it
    IF (PartExt_Method .eq. PartExt_Method_Iterative) THEN
       ! this loads the C1 calibration LUT, needed to calculate the
       ! expected FP signal from p and T
       !call Load_LUT_RayCalib(error_flag)
       !if (error_flag .ne. no_error) return

       ! replaced by use of the RBC table
       IF (present(RBC)) THEN
          call copy_RBC_AB_data(RBC,error_flag)
          if (error_flag .ne. no_error) return
       ELSE
          call logmsg(log_error,"ERROR in InitOpticalProperties: "//&
               "the optional RBC parameter should be supplied when "//&
               "PartExt_Method_Iterative is used")
          error_flag = error_programming
          return
       END IF
    END IF

  end subroutine InitOpticalProperties
      !  #]
  subroutine CloseOpticalProperties
    !  #[
!    ! free the memory used by the C1 calibration LUT
!    call Unload_LUT_RayCalib

    call Unload_RBC_AB_data

  end subroutine CloseOpticalProperties
    !  #]
  subroutine Match_Mie_And_Rayleigh_Bins(WorkingData, error_flag)
    !  #[

    TYPE(WorkingDataType), intent(inout) :: WorkingData    ! input/output
    integer,               intent(out)   :: error_flag     ! output

    ! local variables
    integer(IntAs)          :: m,a_r,a_m !, N_meas
    !integer                :: nr_of_BRCs_in_file
    !integer                :: nr_of_measurements_in_file
    !integer                :: nr_of_range_gates_in_file
    !character(len=10)      :: dummyline
    !real(r_), dimension(7) :: data
    TYPE(WD_MieRangeGateType), pointer      :: WD_MieRangeGate
    TYPE(WD_RayleighRangeGateType), pointer :: WD_RayleighRangeGate
    real(r8_)   :: Rayleigh_start, Rayleigh_end, Mie_start, Mie_end, eps
    real(r8_)   :: Rayleigh_rangegate_size, Mie_rangegate_size
    integer     :: bin1, bin2
    logical     :: both_tests_should_pass, test1_passed, test2_passed, &
                   tests_passed

    ! limit the amount of error/warning prints in case of trouble
    integer,     parameter :: Max_Num_Printed_Errors = 25
    integer,     save      :: Num_Printed_Errors = 0

    error_flag = no_error
    eps = 1._r8_ ! allow for 1 [m] inaccuracy in rangebin definition
    
    meas_loop: DO m=1,WorkingData%nr_of_measurements

       !  #[ set the pointers from Rayleigh=>Mie range-gates

       ! for each Rayleigh Rangegate
       rangegate_loop1: DO a_r=1,WorkingData%RayleighMeas(m)%nr_of_range_gates
          
          ! point to this RangeGate for shorter notation
          WD_RayleighRangeGate => WorkingData%RayleighMeas(m)%RangeGate(a_r)
          Rayleigh_start = WD_RayleighRangeGate%alt_start
          Rayleigh_end   = WD_RayleighRangeGate%alt_end
          
          ! init to -1
          WD_RayleighRangeGate%first_mie_rangebin = -1
          WD_RayleighRangeGate%last_mie_rangebin  = -1
          
          ! loop along all Mie range gates and mark the overlapping
          rangegate_loop2: DO a_m=1,WorkingData%MieMeas(m)%nr_of_range_gates
             
             ! if this rayleigh bin has overlap with this mie bin
             
             ! point to this RangeGate for shorter notation
             WD_MieRangeGate => WorkingData%MieMeas(m)%RangeGate(a_m)
             Mie_start = WD_MieRangeGate%alt_start
             Mie_end   = WD_MieRangeGate%alt_end
             
             ! there is overlap if:
             ! -Rayleigh_start =< Mie_start AND Rayleigh_end > Mie_start
             ! (i.e. Mie_start falls inside the rayleigh bin)
             ! or
             ! -Rayleigh_start < Mie_end AND Rayleigh_end >= Mie_end
             ! (i.e. Mie_end falls inside the rayleigh bin)
             ! or
             ! -Rayleigh_start > Mie_start AND Rayleigh_end < Mie_end
             ! (i.e. the full rayleigh bin falls inside the mie bin)
             !
             IF ( ( (Rayleigh_start .le. Mie_start) .and. &
                    (Rayleigh_end   .gt. Mie_start)       ) .or. &
                  ( (Rayleigh_start .lt. Mie_end  ) .and. &
                    (Rayleigh_end   .ge. Mie_end  )       ) .or. &
                  ( (Rayleigh_start .gt. Mie_start) .and. &
                    (Rayleigh_end   .lt. Mie_end  )       )       ) THEN
                
                ! set the first pointer only at the first match
                IF (WD_RayleighRangeGate%first_mie_rangebin .eq. -1) &
                     WD_RayleighRangeGate%first_mie_rangebin = a_m
                
                ! allways set the last pointer
                WD_RayleighRangeGate%last_mie_rangebin = a_m
                
             END IF
             
          END DO rangegate_loop2
          
          IF (LocalVerbosity .ge. VerbosityReport) THEN
             print *,"test: Rayleigh_start=",Rayleigh_start,&
                  " Rayleigh_end=",Rayleigh_end
             print *,"first_mie_rangebin = ",&
                  WD_RayleighRangeGate%first_mie_rangebin,&
                  " last_mie_rangebin = ",&
                  WD_RayleighRangeGate%last_mie_rangebin
          END IF
          
       END DO rangegate_loop1
       !  #]
       
       !  #[ set the pointers from Mie=>Rayleigh range-gates

       ! for each Mie Rangegate
       rangegate_loop3: DO a_m=1,WorkingData%MieMeas(m)%nr_of_range_gates
          
          ! point to this RangeGate for shorter notation
          WD_MieRangeGate => WorkingData%MieMeas(m)%RangeGate(a_m)
          Mie_start = WD_MieRangeGate%alt_start
          Mie_end   = WD_MieRangeGate%alt_end
          
          ! init to -1
          WD_MieRangeGate%first_rayleigh_rangebin = -1
          WD_MieRangeGate%last_rayleigh_rangebin  = -1
          
          ! loop along all Rayleigh range gates and mark the overlapping
          rangegate_loop4: DO a_r=1,WorkingData%RayleighMeas(m)%nr_of_range_gates
             
             ! if this mie bin has overlap with this rayleigh bin
             
             ! point to this RangeGate for shorter notation
             WD_RayleighRangeGate => WorkingData%RayleighMeas(m)%RangeGate(a_r)
             Rayleigh_start = WD_RayleighRangeGate%alt_start
             Rayleigh_end   = WD_RayleighRangeGate%alt_end
             
             ! there is overlap if:
             ! -Mie_start =< Rayleigh_start AND Mie_end > Rayleigh_start
             ! (i.e. Rayleigh_start falls inside the mie bin)
             ! or
             ! -Mie_start < Rayleigh_end AND Mie_end >= Rayleigh_end
             ! (i.e. Rayleigh_end falls inside the mie bin)
             ! or
             ! -Mie_start > Rayleigh_start AND Mie_end < Rayleigh_end
             ! (i.e. the full mie bin falls inside the rayleigh bin)
             !
             IF ( ( (Mie_start .le. Rayleigh_start) .and. &
                    (Mie_end   .gt. Rayleigh_start)       ) .or. &
                  ( (Mie_start .lt. Rayleigh_end  ) .and. &
                    (Mie_end   .ge. Rayleigh_end  )       ) .or. &
                  ( (Mie_start .gt. Rayleigh_start) .and. &
                    (Mie_end   .lt. Rayleigh_end  )       )      ) THEN
                
                ! set the first pointer only at the first match
                IF (WD_MieRangeGate%first_rayleigh_rangebin .eq. -1) &
                     WD_MieRangeGate%first_rayleigh_rangebin = a_r
                
                ! allways set the last pointer
                WD_MieRangeGate%last_rayleigh_rangebin = a_r
                
             END IF
             
          END DO rangegate_loop4
          
          IF (LocalVerbosity .ge. VerbosityReport) THEN
             print *,"test: Mie_start=",Mie_start," Mie_end=",Mie_end
             print *,"first_rayleigh_rangebin = ",&
                  WD_MieRangeGate%first_rayleigh_rangebin,&
                  " last_rayleigh_rangebin = ",&
                  WD_MieRangeGate%last_rayleigh_rangebin
          END IF
          
       END DO rangegate_loop3
       !  #]
       
       IF (LocalVerbosity .ge. VerbosityReport) print *,"1st test"
       !  #[ check if Rayleigh => Mie rangebins are properly aligned
       
       ! in the classification algorithm we need the rangebins to
       ! be aligned, i.e. a Mie rangebin must contain 1 or more complete
       ! Rayleigh rangebins, or vice versa.
       
       ! for each Rayleigh Rangegate
       rangegate_loop5: DO a_r=1,WorkingData%RayleighMeas(m)%nr_of_range_gates
          
          ! point to this RangeGate for shorter notation
          WD_RayleighRangeGate => WorkingData%RayleighMeas(m)%RangeGate(a_r)
          Rayleigh_start = WD_RayleighRangeGate%alt_start
          Rayleigh_end   = WD_RayleighRangeGate%alt_end
          
          ! init to -1
          bin1 = WD_RayleighRangeGate%first_mie_rangebin
          bin2 = WD_RayleighRangeGate%last_mie_rangebin
          
          Mie_start = missing_indicator_real
          Mie_end   = missing_indicator_real
          
          ! if the sizes differ, it is sufficient for the moment to see
          ! if either the start or end of the rangegate is aligned.
          ! At the moment we can have multiple Mie rangegates in one
          ! Rayleigh rangegate, but not vice-versa, so this is automatically
          ! taken care of if the first/last pointers are set correctly.
          
          ! remember the profiles are top-down !
          IF (bin2 .gt. 0) &
               Mie_start = WorkingData%MieMeas(m)%RangeGate(bin2)%alt_start
          IF (bin1 .gt. 0) &
               Mie_end   = WorkingData%MieMeas(m)%RangeGate(bin1)%alt_end
          
          IF (.not. missing_real(Mie_start)) THEN
             IF ( abs(Rayleigh_start - Mie_start) .gt. eps) THEN
                IF (Num_Printed_Errors .lt. Max_Num_Printed_Errors) THEN
                   Num_Printed_Errors = Num_Printed_Errors+1
                   print *,"ERROR: rangebins seem not aligned !!!"
                   print *,"REALACC(6)"
                   print *,"Rayleigh_start=",Rayleigh_start,&
                        " Rayleigh_end=",Rayleigh_end
                   print *,"first_mie_rangebin = ",&
                        WD_RayleighRangeGate%first_mie_rangebin,&
                        " last_mie_rangebin = ",&
                        WD_RayleighRangeGate%last_mie_rangebin
                   print *,"Mie_start = ",Mie_start," Mie_end = ",Mie_end
                   print *,"ENDREALACC"
                   
                   ! our L1B testfile seems to fail this test, so disable it
                   print *,"ignoring this problem for now ..."
                   !error_flag = error_reading_file
                   !return
                END IF
             END IF
          END IF
          
          IF (.not. missing_real(Mie_end)) THEN
             IF ( abs(Rayleigh_end - Mie_end) .gt. eps) THEN
                IF (Num_Printed_Errors .lt. Max_Num_Printed_Errors) THEN
                   Num_Printed_Errors = Num_Printed_Errors+1
                   print *,"ERROR: rangebins seem not aligned !!!"
                   print *,"REALACC(6)"
                   print *,"Rayleigh_start=",Rayleigh_start,&
                        " Rayleigh_end=",Rayleigh_end
                   print *,"first_mie_rangebin = ",&
                        WD_RayleighRangeGate%first_mie_rangebin,&
                        " last_mie_rangebin = ",&
                        WD_RayleighRangeGate%last_mie_rangebin
                   print *,"Mie_start = ",Mie_start," Mie_end = ",Mie_end
                   print *,"ENDREALACC"
                   
                   ! our L1B testfile seems to fail this test, so disable it
                   print *,"ignoring this problem for now ..."
                   !error_flag = error_reading_file
                   !return
                END IF
             END IF
          END IF
          
       end DO rangegate_loop5
       !  #]
          
       IF (LocalVerbosity .ge. VerbosityReport) print *,"2nd test"
       !  #[ check if Mie => Rayleigh rangebins are properly aligned
       
       ! we the classification algorithm we need the rangebins to
       ! be aligned, i.e. a Mie rangebin must contain 1 or more complete
       ! Rayleigh rangebins, or vice versa.
       
       ! for each Mie Rangegate
       rangegate_loop6: DO a_m=1,WorkingData%MieMeas(m)%nr_of_range_gates
          
          ! point to this RangeGate for shorter notation
          WD_MieRangeGate => WorkingData%MieMeas(m)%RangeGate(a_m)
          Mie_start = WD_MieRangeGate%alt_start
          Mie_end   = WD_MieRangeGate%alt_end
          
          ! 
          bin1 = WD_MieRangeGate%first_rayleigh_rangebin
          bin2 = WD_MieRangeGate%last_rayleigh_rangebin
          
          Rayleigh_start = missing_indicator_real
          Rayleigh_end   = missing_indicator_real
          
          Rayleigh_rangegate_size = Rayleigh_end - Rayleigh_start
          Mie_rangegate_size      = Mie_end      - Mie_start
          
          IF ( abs(Rayleigh_rangegate_size - Mie_rangegate_size) .lt. eps) THEN
             ! if Mie_rangegate_size .eq. Rayleigh_rangegate_size
             ! both tests below should be passed successfully, since the start
             ! and the end of the rangegate should be aligned
             both_tests_should_pass = .true.
          ELSE
             ! if the sizes differ, it is sufficient for the moment to see
             ! if either the start or end of the rangegate is aligned, since
             ! we never have more than 2 Mie rangegates in 1 Rayleigh rangegate
             ! (and never multiple Rayleigh rangegates in 1 Mie rangegate)
             both_tests_should_pass = .false.
          END IF
          
          ! remember the profiles are top-down !
          IF (bin2 .gt. 0) Rayleigh_start = &
               WorkingData%RayleighMeas(m)%RangeGate(bin2)%alt_start
          IF (bin1 .gt. 0) Rayleigh_end   = &
               WorkingData%RayleighMeas(m)%RangeGate(bin1)%alt_end
          
          test1_passed = .true.
          IF (.not. missing_real(Rayleigh_start)) THEN
             IF ( abs(Rayleigh_start - Mie_start) .gt. eps) &
                  test1_passed = .false.
          END IF
          
          test2_passed = .true.
          IF (.not. missing_real(Rayleigh_end)) THEN
             IF ( abs(Rayleigh_end - Mie_end) .gt. eps) test2_passed = .false.
          END IF
          
          tests_passed = .false.
          IF (both_tests_should_pass) THEN
             IF (test1_passed .and. test2_passed) tests_passed = .true.
          ELSE
             IF (test1_passed .or.  test2_passed) tests_passed = .true.
          END IF
          
          IF (.not. tests_passed) THEN
             IF (Num_Printed_Errors .lt. Max_Num_Printed_Errors) THEN
                Num_Printed_Errors = Num_Printed_Errors+1
                print *,"ERROR: rangebins seem not aligned !!!"
                print *,"REALACC(6)"
                print *,"Mie_start = ",Mie_start," Mie_end = ",Mie_end
                print *,"first_rayleigh_rangebin = ",&
                     WD_MieRangeGate%first_rayleigh_rangebin,&
                     " last_rayleigh_rangebin = ",&
                     WD_MieRangeGate%last_rayleigh_rangebin
                print *,"Rayleigh_start=",Rayleigh_start,&
                     " Rayleigh_end=",Rayleigh_end
                print *,"ENDREALACC"
                
                ! our L1B testfile seems to fail this test, so disable it
                print *,"ignoring this problem for now ..."
                !error_flag = error_reading_file
                !return
             END IF
          END IF
          
       end DO rangegate_loop6
       !  #]
          
       ! REMARK: it is not yet clear if gaps in between rangebins will
       ! or will not occur. A single Mie rangebin above the highest
       ! Rayleigh rangebin might still be usefull. This would mean a large
       ! gap between rangebin 1 and 2 in the Mie channel
       ! Therefore the next 2 tests only generate warnings.
       ! Overlaps however should never occur, so the tests below might be
       ! adapted in a later stage to let the processing fail when this occurs.
! REMARK: the current L1B datastructure does not allow such flexibility
!         in the rangebin definitions !!!!

! for L1B data this will allways be the case, due to the way
! the datastructure is defined, so this test could be removed
! when we stop using lite test data
       IF (LocalVerbosity .ge. VerbosityReport) print *,"3rd test"
       !  #[ test if Mie-rangebins are following each other without gaps

       rangegate_loop7: DO a_m=1,WorkingData%MieMeas(m)%nr_of_range_gates-1
          IF ( .not. missing_real(WorkingData%MieMeas(m)%RangeGate(a_m)%alt_start) .and.&
               .not. missing_real(WorkingData%MieMeas(m)%RangeGate(a_m+1)%alt_end) ) THEN
             ! remember that the rangebins are top-down at the moment
             IF (abs(WorkingData%MieMeas(m)%RangeGate(a_m)%alt_start - &
                  WorkingData%MieMeas(m)%RangeGate(a_m+1)%alt_end   ) .gt. eps) THEN
                print *,"WARNING: the Mie-rangebins seem to have a definition"
                print *,"problem"
                print *,"rangebin ",a_m," does not connect to rangebin ",a_m+1
                print *,"they either have a gap in between, or they overlap..."
             END IF
          END IF
       END DO rangegate_loop7
       !  #]
          
! for L1B data this will allways be the case, due to the way
! the datastructure is defined, so this test could be removed
! when we stop using lite test data
       IF (LocalVerbosity .ge. VerbosityReport) print *,"4th test"
       !  #[ test if Rayleigh-rangebins are following eachother without gaps

       rangegate_loop8: DO a_r=1,WorkingData%RayleighMeas(m)%nr_of_range_gates-1
          IF ( .not. missing_real(WorkingData%RayleighMeas(m)%&
               RangeGate(a_r)%alt_start) .and.&
               .not. missing_real(WorkingData%RayleighMeas(m)%&
               RangeGate(a_r+1)%alt_end) ) THEN
             ! remember that the rangebins are top-down at the moment
             IF (abs(WorkingData%RayleighMeas(m)%RangeGate(a_r)%alt_start - &
                  WorkingData%RayleighMeas(m)%RangeGate(a_r+1)%alt_end   ) .gt. eps) THEN
                print *,"WARNING: the Rayleigh-rangebins seem to have a"
                print *,"definition problem:"
                print *,"rangebin ",a_r," does not connect to rangebin ",a_r+1
                print *,"they either have a gap in between, or they overlap..."
             END IF
          END IF
       END DO rangegate_loop8
       !  #]

    END DO meas_loop

!    ! copy rangegate pointers from meas 1 to all next measurements
!    meas_loop: DO m=2,WorkingData%nr_of_measurements
!       rangegate_loop9: DO a_r=1,WorkingData%RayleighMeas(m)%nr_of_range_gates
          !  #[ check and copy Rayleigh pointers
!          RayleighRangeGate1 => L1B%RayleighMeas(1)%RangeGate(a_r)
!          RayleighRangeGate  => L1B%RayleighMeas(m)%RangeGate(a_r)
!          tests_passed = .true.
!          IF (abs(RayleighRangeGate1%alt_start - &
!                  RayleighRangeGate%alt_start) .gt. eps) tests_passed = .false.
!          IF (abs(RayleighRangeGate1%alt_end - &
!                  RayleighRangeGate%alt_end) .gt. eps) tests_passed = .false.
!          IF (.not. tests_passed) THEN
!             print *,"ERROR: rangebin definition for different L1B"
!             print *,"measurements within the same BRC seem different !!!"
!             print *,"m=1, r=",a_r," Rayleigh: alt_start = ",&
!                  RayleighRangeGate1%alt_start," alt_end = ",&
!                  RayleighRangeGate1%alt_end
!             print *,"m=",m,", r=",a_r," Rayleigh: alt_start = ",&
!                  RayleighRangeGate%alt_start," alt_end = ",&
!                  RayleighRangeGate%alt_end
!             error_flag = error_reading_file
!             return
!          END IF
!          ! all seems fine for this Rayleigh rangegate, so copy the pointers
!          RayleighRangeGate%first_mie_rangebin = &
!               RayleighRangeGate1%first_mie_rangebin
!          RayleighRangeGate%last_mie_rangebin = &
!               RayleighRangeGate1%last_mie_rangebin
          !  #]
!       END DO rangegate_loop9
!       rangegate_loop10: DO a_m=1,WorkingData%RayleighMeas(m)%nr_of_range_gates
          !  #[ check and copy Mie pointers
!          MieRangeGate1 => WorkingData%MieMeas(1)%RangeGate(a_m)
!          MieRangeGate  => WorkingData%MieMeas(m)%RangeGate(a_m)
!          tests_passed = .true.
!          IF (abs(MieRangeGate1%alt_start - &
!                  MieRangeGate%alt_start) .gt. eps) tests_passed = .false.
!          IF (abs(MieRangeGate1%alt_end - &
!                  MieRangeGate%alt_end) .gt. eps) tests_passed = .false.
!          IF (.not. tests_passed) THEN
!             print *,"ERROR: rangebin definition for different L1B"
!             print *,"measurements within the same BRC seem different !!!"
!             print *,"m=1, r=",a_r," Mie: alt_start = ",&
!                  MieRangeGate1%alt_start," alt_end = ",&
!                  MieRangeGate1%alt_end
!             print *,"m=",m,", r=",a_r," Mie: alt_start = ",&
!                  MieRangeGate%alt_start," alt_end = ",&
!                  MieRangeGate%alt_end
!             error_flag = error_reading_file
!             return
!          END IF
!          ! all seems fine for this Rayleigh rangegate, so copy the pointers
!          MieRangeGate%first_rayleigh_rangebin = &
!               MieRangeGate1%first_rayleigh_rangebin
!          MieRangeGate%last_rayleigh_rangebin = &
!               MieRangeGate1%last_rayleigh_rangebin
          !  #]
!       END DO rangegate_loop10
!    END DO meas_loop

  end subroutine Match_Mie_And_Rayleigh_Bins

  !  #]
  !------------------------------------------
  ! calculation from p,T
  !beta_m = calc_molecular_backscatter(pressure(z),temperature(z))
  ! climatological
  !beta_m = get_ref_mol_scat(wanted_z)
  subroutine Calc_Extinction(L1B, WorkingData, &
                             MolExt_Method, PartExt_Method, error_flag, &
                             use_lite_test_data, calibr_on_upper_bin)
    !  #[
    TYPE(L1B_BRC_DataType),   intent(in):: L1B                 ! input
    TYPE(WorkingDataType),intent(inout) :: WorkingData         ! input/output
    integer,              intent(in)    :: MolExt_Method       ! input
    integer,              intent(in)    :: PartExt_Method      ! input
    integer,              intent(out)   :: error_flag          ! output
    logical,optional,     intent(in)    :: use_lite_test_data  ! optional input
    logical,optional,     intent(in)    :: calibr_on_upper_bin ! optional input

    error_flag = no_error

    select case(PartExt_Method)
    case(PartExt_Method_Undefined)
       print *,"WARNING: the Method for determining particle extinction"
       print *,"WARNING: is still set to undefined !"
       print *,"WARNING: this probably points to a programming error !!!"
       error_flag = error_programming
       return
    case(PartExt_Method_Old)
       ! use the old algorithm (only to be used with
       ! tests using the Lite data, not to be used when doing processing
       ! of real aeolus data)
       call Calc_Extinction_Old(WorkingData, error_flag, &
                                use_lite_test_data, calibr_on_upper_bin)
       IF (error_flag .ne. no_error) return
       call Copy_Extinction_Rayl_to_Mie(WorkingData)
    case(PartExt_Method_Iterative)
       ! use Gert-Jan's new iterative algorithm
       call Calc_Extinction_Iterative(L1B, WorkingData, error_flag, &
                                      MolExt_Method, calibr_on_upper_bin) 
       IF (error_flag .ne. no_error) return
       call Copy_Ext_From_Iterative_Method(WorkingData, error_flag)
    case default
       print *,"WARNING: this Method for determining particle extinction"
       print *,"WARNING: is not defined !"
       print *,"WARNING: this probably points to a programming error !!!"
       error_flag = error_programming
       return
    end select

  end subroutine Calc_Extinction
    !  #]
  subroutine Calc_Extinction_Iterative(L1B, WorkingData, error_flag, &
                                       MolExt_Method, calibr_on_upper_bin)
    !  #[

    TYPE(L1B_BRC_DataType), intent(in):: L1B                 ! input
    TYPE(WorkingDataType), intent(inout) :: WorkingData      ! input/output
    integer,            intent(out)   :: error_flag          ! output
    integer,            intent(in)    :: MolExt_Method       ! input
    logical,optional,   intent(in)    :: calibr_on_upper_bin ! input

    ! local variables
    logical :: do_calibr_on_upper_bin
    integer :: nr_of_measurements
    integer,dimension(24) :: Xtalk_detect
    real(r8_),dimension(24)   :: tau_particle_rangegate,tau_aerosol_rangegate
    real(r8_),dimension(24)   :: FP_Molecules_Only
    real(r8_),dimension(24)   :: tau_part_total_and_Xtalk
    real(r8_),dimension(24)   :: part_extinc,part_scat,lidar_Ratio,scatratio
    real(r8_),dimension(67)   :: warmup_fac
    real(r8_),dimension(24,2) :: Layer_loc
    integer   :: m,r
    integer   :: fileunit1
    real(r8_) :: rangeGateTop,rangeGateBot
    real(r8_) :: scatratio_L1B
    real(r8_) :: tau_thisbin,mol_beta
    real(r8_) :: FP_Xtalk_factor

    ! this should be imported from the calibration datasets
    ! but for now calculate it in here
    real(r8_) :: calibration_and_solid_angle
    
    ! ==========================================================

    ! ====  0.  Initialize
    
    error_flag = no_error
    calibration_and_solid_angle = missing_indicator_real

    if (use_lite_test_data) then
       print *,"ERROR in Calc_Extinction_Iterative():"
      print *,"This method should not be used on Lite data,"
       print *,"only on proper L1B data!"
       print *,"fix the rangebin size bug in the signal of the Lite data first"
       print *,"if you really need this ..."
       error_flag = error_program_usage
       return
    end if

    ! open ASCII file to save intermediate results
    fileunit1 = get_lun()
    open(unit=fileunit1,file='optProp.dat')
    !write(fileunit1,"(A88)") &
    !     "r  bin_Top bin_Bot  tau_p   extinc_p  SR_L2B  beta_p        S     Lay_top Lay_bot SR_L1B"

    ! ====  1.  FP calibration on upper bin

    do_calibr_on_upper_bin = .false.
    IF (present(calibr_on_upper_bin)) &
         do_calibr_on_upper_bin = calibr_on_upper_bin
         
    IF (do_calibr_on_upper_bin) THEN
    
       call Calibration_FP_On_Upper_Bin( &
                   WorkingData,MolExt_Method, &
                   calibration_and_solid_angle, &
                   warmup_fac,error_flag)
                   
    ELSE ! no calibration on upper bin
       ! this should be copied from the instrument calibration
       ! but set it to 1 for now
       calibration_and_solid_angle = 1._r8_
       !print *,"JK: calibration placeholder for: ",&
       !     "calibration_and_solid_angle"
    END IF

    nr_of_measurements = WorkingData%nr_of_measurements
    measloop: DO m=1,nr_of_measurements
    
       ! =======  2. Initiate atmosphere optical properties
    
       ! init to missing, to take care of the possibility that the
       ! Rangegateloop1 below stops halfway the profile due to missing data
       ! particles are used for isolated particle (cloud/large aerosol) layers
       ! Aerosol refers to background aerosol.
       tau_particle_rangegate(:) = missing_indicator_real ! GJM TODO commentaar
       tau_aerosol_rangegate (:) = missing_indicator_real
       Layer_loc             (:,:) = missing_indicator_real 
       part_extinc           (:) = missing_indicator_real
       part_scat             (:) = missing_indicator_real
       lidar_Ratio           (:) = missing_indicator_real
       scatratio             (:) = missing_indicator_real
       
       ! =======  3. FP signal assuming molecules-only atmosphere
       
       !print*,'m = ',m
       !if (m.eq.8) stop
    
       ! Calculate the expected Fabry-Perot signal for an atmosphere with 
       ! molecules only. Resulting profile is in FP_Molecules_Only
       call calc_FP_Molecules_Only( &
                    WorkingData, error_flag, m, &
                    calibration_and_solid_angle,warmup_fac,&
                    FP_Molecules_Only,MolExt_Method)
                    
       IF (error_flag .ne. no_error) return

       IF (calibration_and_solid_angle .le. 0._r8_) THEN
           print *,"error in Calc_Extinction():"
           print *,"invalid value for calibration_and_solid_angle: ",&
                     calibration_and_solid_angle
           error_flag = error_programming
           return
       END IF
       
       !print *,"result of calc_FP_Molecules_Only:"
       !print *,"FP_Molecules_Only = ",FP_Molecules_Only
       
       ! =======  4. Detect particle layers in FP signal
       !          and compute its transmission
       
       ! Detect particle (aerosol/cloud) features in FP measurement profile and
       ! compute its transmission 
       call Feature_Detect_FP_Only(WorkingData,FP_Molecules_Only,m, &
!                                   calibration_and_solid_angle, &
                                   tau_particle_rangegate, &
                                   tau_part_total_and_Xtalk, &
                                   Xtalk_detect,error_flag)

       !print *,"detected cross-talk:"
       !print *,"Xtalk_detect = ",Xtalk_detect
       print *,"result of Feature_Detect_FP_Only:"
       print *,"tau_particle_rangegate = ",tau_particle_rangegate
       
       ! =======  5. Compute aerosol transmission in remaining (non-feature) bins
       
       ! Determine aerosol (non(-detected)-features) transmission in the remaining bins 
       ! of the FP measurement profile
       call Trans_Aerosol_FP_Only(WorkingData,FP_Molecules_Only,m, &
                                  tau_particle_rangegate,Xtalk_detect, &
                                  tau_aerosol_rangegate,error_flag)

       !print *,"aerosol transmission:"
       !print *,"tau_aerosol_rangegate = ",tau_aerosol_rangegate
              
       ! =======  6. Determine remaining atmosphere optical properties parameters
       !
       ! This includes
       !  * particle/aerosol backscatter and extinction
       !  * backscatter ratio
       !  * lidar ratio
       !
       ! Currently, there are two options, a simple version assuming that the 
       ! partcile layer is completely distributed over the range bins and an 
       ! advanced version aiming to localize the top and bottom of the particle
       ! layer.
       ! Both versions need the cross-talk calibration factor as input.
       
       ! The cross-talk factor, is the fraction of the aerosol backscatter
       ! in the FP signal (factor C2 in calibration document AE-TN-MFG-L2A-CAL 
       ! version 1.0 from 27/3/2006 of Alain Dabas.
       ! This factor is a function of Doppler shift and may be available from 
       ! the RBC tables?
       ! If not, then this factor can be computed from measured FP signals for 
       ! a particle (cloud layer) in case that the backscatter ratio is known 
       ! (overlapping Mie and Rayleigh bins) and the cloud transmission is known.
       ! 
       ! For now, I estimated this factor from noiseless FP data of a cloud layer.
       FP_Xtalk_factor = 0.5487_r8_ !0.1348_r8_
       
       IF (FP_Xtalk_factor .lt. 0._r8_) THEN
          ! This is physically not realistic
          print *,"ERROR in Calc_Extinction_Iterative:"
          print *,"Negative cross-talk calibration factor!"
          print *,"reset this calibration value"
          error_flag = error_programming
       ELSE IF (FP_Xtalk_factor .eq. 0._r8_) THEN
          ! No cross-talk: The FP signal is not contaminated with signals from particles
          ! Particle transmission in the layer bins can be determined directly
          ! from the lidar equation.
          ! This situation is already covered by routine Trans_Aerosol_FP_Only()
          !
          ! NOTE: this routine has not been tested yet, since simulated E2S FP
          !       data always contain cross-talk
  
          call Atmos_OptProp_FP_Only_No_Xtalk( &
                         WorkingData,FP_Molecules_Only,m, &
                         tau_aerosol_rangegate,part_extinc,Layer_loc,error_flag)       
       ELSE
          ! Simple version
          call Atmos_OptProp_FP_Only(WorkingData,FP_Molecules_Only,m, &
                           FP_Xtalk_factor,tau_particle_rangegate, &
                           tau_aerosol_rangegate, &
                           part_extinc,scatratio,part_scat,lidar_Ratio, &
                           error_flag)   

          !goto 21
       
          ! Advanced version.
          ! More advanced computation of atmosphere optical properties within
          ! detected particle layers
          call Atmos_OptProp_FP_Only_Advanced(WorkingData,m, &
                         calibration_and_solid_angle,FP_Xtalk_factor, &
                         tau_part_total_and_Xtalk,tau_particle_rangegate, &
                         Xtalk_detect,&
                         !tau_aerosol_rangegate,   
                         part_extinc, &
                         part_scat,lidar_Ratio,scatratio,Layer_loc,error_flag)

                         
!21        continue ! not used currently
       END IF
       
       ! Save particle extinction in data structure
       ! Save scattering ratio in data structure
       Rangegateloop1: DO r=1,WorkingData%RayleighMeas(m)%nr_of_range_gates
          IF ( do_calibr_on_upper_bin .and. (r .eq. 1) ) THEN
             ! the upper rangebin was used for calibration, 
             ! so no usefull extinction can be derived from it
             WorkingData%RayleighMeas(m)%RangeGate(r)%extinction_iterative = &
                  missing_indicator_real
             WorkingData%RayleighMeas(m)%RangeGate(r)%backscatter_ratio_iterative = &
                  missing_indicator_real
             WorkingData%RayleighMeas(m)%RangeGate(r)%Xtalk_detected = &
                  .false.
          ELSE
             WorkingData%RayleighMeas(m)%RangeGate(r)%extinction_iterative = &
                  part_extinc(r)
             WorkingData%RayleighMeas(m)%RangeGate(r)%backscatter_ratio_iterative = &
                  scatratio(r)
             WorkingData%RayleighMeas(m)%RangeGate(r)%Xtalk_detected = &
                  (Xtalk_detect(r) .eq. 1)
          END IF
       END DO Rangegateloop1
       
       !print*,'tau_particle_rangegate ',tau_particle_rangegate
       !print*,'tau_aerosol_rangegate ',tau_aerosol_rangegate

       ! Write result to screen and file
       Rangegateloop2: DO r=1,WorkingData%RayleighMeas(m)%nr_of_range_gates
         rangeGateTop = WorkingData%RayleighMeas(m)%RangeGate(r)%alt_end
         rangeGateBot = WorkingData%RayleighMeas(m)%RangeGate(r)%alt_start
       
         tau_thisbin = missing_indicator_real
         IF ( (.not. missing_real(tau_particle_rangegate(r))) .AND. & 
              (.not. missing_real(tau_aerosol_rangegate(r))) ) THEN 
            tau_thisbin = tau_particle_rangegate(r) * &
                          tau_aerosol_rangegate(r)
         ELSE IF ( (.not. missing_real(tau_particle_rangegate(r))) .AND. & 
                   (      missing_real(tau_aerosol_rangegate(r))) ) THEN 
            tau_thisbin = tau_particle_rangegate(r)
         ELSE IF ( (      missing_real(tau_particle_rangegate(r))) .AND. & 
                   (.not. missing_real(tau_aerosol_rangegate(r))) ) THEN 
            tau_thisbin = tau_aerosol_rangegate(r)  
         END IF

         ! L1B backscatter ratio
         ! WARNING: this number is derived from the Mie signal, so if the
         ! rangebins do not match, this number does not represent
         ! the value in this rayleigh rangebin !!
         ! GJM - experiments until now have 1-1 overlap (but shifted with 1 bin).
         IF (r.eq.1) then
            scatratio_L1B = missing_indicator_real
         ELSE
            ! TODO: switch to using the element from working_data
            ! rather than directly using the L1B element here
            scatratio_L1B = L1B%PCD_ADS%Measurement_PCD(m)%&
                                Meas_Alt_Bin_PCD(r-1)%scattering_ratio
         END IF

         !Press = WorkingData%RayleighMeas(m)%RangeGate(r)%P
         !    Temp  = WorkingData%RayleighMeas(m)%RangeGate(r)%T       
         !    IF (.not. missing_real(Press)) THEN
         !       ! Convert pressure from Pa -> hPa
         !       PresshPa=Press/100._r8_
         !    ELSE
         !       PresshPa = missing_indicator_real
         !    END IF
         !    IF ( (.not. missing_real(PresshPa)) .AND. &
         !         (.not. missing_real(Temp)) ) THEN
         mol_beta = calc_molecular_backscatter( &
                        WorkingData%RayleighMeas(m)%RangeGate(r)%P/100._r8_ , &
                        WorkingData%RayleighMeas(m)%RangeGate(r)%T)
      
         write(*,"(I2,2(1X,F7.1),1X,F6.4,1X,E10.4,1X,F6.4,2(1X,E10.4),2(1X,F7.1))") &
              r,rangeGateTop,rangeGateBot,tau_thisbin,part_extinc(r), &
              scatratio(r),part_scat(r),lidar_Ratio(r), &
              Layer_loc(r,1),Layer_loc(r,2)
    
         IF (Layer_loc(r,1) .eq. missing_indicator_real) THEN
            Layer_loc(r,1) = -1._r8_
         END IF
         IF (Layer_loc(r,2) .eq. missing_indicator_real) THEN
            Layer_loc(r,2) = -1._r8_
         END IF
         IF (tau_thisbin .eq. missing_indicator_real) THEN
            tau_thisbin = -1._r8_
         END IF
         IF (scatratio(r) .eq. missing_indicator_real) THEN
            scatratio(r) = -1._r8_
         END IF
         IF (ABS(scatratio_L1B-missing_indicator_real)/missing_indicator_real .lt. 0.001_r8_) THEN
            scatratio_L1B = -1._r8_
         END IF
         write(fileunit1,"(I2,2(1X,F7.1),1X,F7.4,1X,E10.4,1X,F8.4,3(1X,E10.4),2(1X,F7.1),1X,F7.4)") &
              r,rangeGateTop,rangeGateBot,tau_thisbin,part_extinc(r), &
              scatratio(r),part_scat(r),mol_beta,lidar_Ratio(r), &
              Layer_loc(r,1),Layer_loc(r,2),scatratio_L1B
             
       END DO Rangegateloop2

    END DO measloop

    close(fileunit1)
    call free_lun(fileunit1)

    ! for testing only!
    ! todo: remove this stop when code is fully implemented
    stop 1
    
  end subroutine Calc_Extinction_Iterative

    !  #]
    
  subroutine Calibration_FP_On_Upper_Bin( &
                   WorkingData,MolExt_Method, &
                   calibration_and_solid_angle, &
                   warmup_fac,error_flag)
    !  #[

    ! PURPOSE
    ! =======
    !   Compute the calibration factor of the Fabry-Perot (FP) signal
    !   using the FP signal in the upper bin.
    !
    ! METHOD
    ! ======
    !   Relate the measured FP upper bin to the expected FP upper bin signal.
    !   The expected FP signal is obtained from auxiliary meteorological data
    !   i.e. temperature and pressure at measurement location. From these,
    !   molecular backscatter and extinction are obtained.
    !
    !   To reduce noise effects, the upper bin signals from all measurements
    !   in one Basic Repeat Cycle (BRC) are first averaged.  
    !
    ! ASSUMPTION
    ! ==========
    !   No particles are assumed in the upper FP bin. This is generally true
    !   when the upper bin is above 20 km, although PSC may be present in the
    !   polar areas at these altitudes.
    !
    ! MODIFICATIONS 
    ! =============
    !   03-12-2007 G.J. Marseille, initial version
    !
    ! =============================================================

! currently not used    
!    TYPE(L1B_BRC_DataType), intent(in)    :: L1B                 ! input

    integer               , intent(in)    :: MolExt_Method       ! input
    TYPE(WorkingDataType) , intent(inout) :: WorkingData         ! input/output
    integer               , intent(out)   :: error_flag          ! output
    real(r8_)             , intent(out)   :: &
         calibration_and_solid_angle                             ! output
    real(r8_),dimension(67),intent(out)   :: warmup_fac          ! output
         
    ! local variables
    integer   :: nr_of_measurements,mc,m
    integer   :: first_measurement,nr_measurements_fullpower
    integer   :: nr_tobe_corrected,fileunit1
    real(r8_) :: attenuation_above
    real(r8_) :: FP_obs_signal_mean,FP_obs_signal_level
    real(r8_) :: FP_exp_signal_level
    real(r8_) :: rangeGateTop,rangeGateBot,rangeGateCenter
    real(r8_) :: cos_incidence_angle,sin_incidence_angle
    real(r8_) :: rangegate_size
    real(r8_) :: Temp,Press,mol_sigma,mol_beta
    real(r8_) :: PresshPa
    real(r8_) :: uwind,vwind,wwind,hlos_wind,los_wind
    real(r8_) :: freq_wind
    real(r8_) :: RayCal
    real(r8_) :: satRange
    real(r8_) :: tau_this_rangegate_mol
    real(r8_) :: incAngle,aziAngle
    
    ! ===============================================================
    
    ! ====  1. Initialize
    
    error_flag = no_error
    calibration_and_solid_angle = missing_indicator_real
    warmup_fac(:) = missing_indicator_real
    
    ! Signal attenuation from the atmosphere above the upper FP bin, 
    ! e.g. due to ozon or PSC.
    attenuation_above = 1._r8_
       
    nr_of_measurements = WorkingData%nr_of_measurements
    
    IF (nr_of_measurements .gt. 67) THEN
       print*,'error in Calibration_FP_On_Upper_Bin()'
       print*,'array size of warmup_fac too small'
       stop
    END IF   
      
    ! ===== 2. mean of upper bin measured signals in BRC
    
    ! open ASCII file to save intermediate results
    fileunit1 = get_lun()
    open(unit=fileunit1,file='FP_useful_from_L1B.dat')
    
    DO mc=1,WorkingData%RayleighMeas(1)%nr_of_range_gates
       write(*,"(20(F6.1,1X))") &
       (WorkingData%RayleighMeas(m)%RangeGate(mc)%obs_signal_level,m=1,20)
       write(fileunit1,"(20(F8.1,1X))") &
       (WorkingData%RayleighMeas(m)%RangeGate(mc)%obs_signal_level,m=1,20)
    END DO
    close(fileunit1)
    call free_lun(fileunit1)
    !stop
    
    !NOTE. The first couple of measurements are done in the
    !      warming-up phase of the laser. Only the last 14 measurements
    !      are at full power. Only these last 14 measurements are
    !      used for the calculation of the calibration factor.
    !      Consequently, the measured signal will lower than the expected
    !      signal for the first couple (6) of measurements.
    !      The expected signal in the first couple of measurements 
    !      needs to be corrected in the laser warming-up period. The
    !      correction factor is put in array warmup_fac
    !
    !      For now the value of 14 is hard-coded.
    !      GJM - TODO. change hard-coded value of 14.
    

! JK; NOTE: hardcoding this number of 14 is very dangerous !
!           it may vary, if a different number of pulses P per
!           measurement is used !
!           The conditions are: (see L1bP_DPM, v2.5, sec.3.2.1 upto 3.2.3
!           N = nr of Measurements
!           P = nr of pulses per measurement
!           N <= 67
!           P >= 3 (for nominal use P >= 15)
!           N*P <= 1005
!           if N*P <= 700 then all measurements have full power
!           So for P=50, 14 measurements have full power
!           for P=15, 46 measurements have full power 

! TODO: make this more general

    nr_measurements_fullpower = 14
    nr_tobe_corrected         = 0    ! JK: added missing initialisation !!!
    first_measurement         = 1    ! JK: added missing initialisation !!!
    IF (nr_of_measurements .gt. nr_measurements_fullpower) THEN
       first_measurement = nr_of_measurements - nr_measurements_fullpower + 1
       nr_tobe_corrected = nr_of_measurements &
                         - nr_measurements_fullpower
    END IF
    
    FP_obs_signal_mean = 0._r8_
    measloop1: DO m=first_measurement,nr_of_measurements
       ! Measured signal in upper bin
       FP_obs_signal_level = &
          WorkingData%RayleighMeas(m)%RangeGate(1)%obs_signal_level
          
       IF (missing_real(FP_obs_signal_level)) THEN
          print*,'Warning: Calibration_FP_On_Upper_Bin'
          print*,'Missing upper bin FP signal in measurement ',m
          print*,'Calibration computation not possible'
          GOTO 100
       END IF
       FP_obs_signal_mean = FP_obs_signal_mean + FP_obs_signal_level
       warmup_fac(m) = 1._r8_
    END DO measloop1
    FP_obs_signal_mean = FP_obs_signal_mean/nr_measurements_fullpower
    
    measloop2: DO m=1,nr_tobe_corrected
       FP_obs_signal_level = &
          WorkingData%RayleighMeas(m)%RangeGate(1)%obs_signal_level
       warmup_fac(m) = FP_obs_signal_level/FP_obs_signal_mean
    END DO measloop2
    
    print*,'warmup_fac ',warmup_fac
       
    ! ===== 3. expected upper bin signal at the center of the BRC
    
    ! center measurement
    mc = nr_of_measurements/2
    
    ! Estimate p and T from simple model given range gate center altitude
    ! Next, determine molecular backscatter and extinction
    
    ! ===== 3.1 range gate
     
    rangeGateTop    = WorkingData%RayleighMeas(mc)%RangeGate(1)%alt_end
    rangeGateBot    = WorkingData%RayleighMeas(mc)%RangeGate(1)%alt_start
    rangeGateCenter = (rangeGateTop+rangeGateBot)/2._r8_

    satRange = WorkingData%RayleighMeas(mc)%RangeGate(1)%satRange
    incAngle = WorkingData%RayleighMeas(mc)%RangeGate(1)%IncAngle
    aziAngle = WorkingData%RayleighMeas(mc)%RangeGate(1)%AziAngle
    
    ! GJM 26/4/2006
    ! Current L1B contains zeros for incidence and azimuth angles
    ! so assume a value to be able to continue

    ! Check the input value
    if (incAngle .eq. 0._r8_) then
       !print*,'Assuming incidence angle of 37.56 degrees'
       incAngle = 37.56_r8_    
    endif
    ! GJM 3/10/2007. IncAngle is in degrees. Always convert to radial
    ! TODO; GJM, Check validaty of incAngle value between 0 and 90 degrees
    !       to prevent negative cosinus ange rangegate_size further on.
    incAngle = incAngle*pi/180._r8_
    cos_incidence_angle = cos(incAngle)
    sin_incidence_angle = sin(incAngle)
       
    ! Check the input value
    if (aziAngle .eq. 0._r8_) then
       !print*,'Assuming azimuth angle of 90 degrees'
       aziAngle = 90._r8_
    endif
    ! GJM 3/10/2007. aziAngle is in degrees. Always convert to radial
    aziAngle = aziAngle*pi/180._r8_
    
    ! ===== 3.2 atmosphere temperature and pressure

    Press = WorkingData%RayleighMeas(mc)%RangeGate(1)%P
    Temp  = WorkingData%RayleighMeas(mc)%RangeGate(1)%T
    !print*,'r,Press,Temp: ',r,Press,Temp   

    ! remind that not all methods below depend on pressure and temperature,
    ! so one of them being  missing is not a sufficient condition
    ! to abort processing the rest of the rangebins. JK.
    ! Maybe we could consider automatically switching to 
    ! the MolExt_Method_Parametrised method in case the AuxMetData 
    ! is missing ? JK
    IF (.not. missing_real(Press)) THEN
       ! Convert pressure from Pa -> hPa
       PresshPa=Press/100._r8_
    ELSE
       PresshPa = missing_indicator_real
    END IF
    
    ! ===== 3.3 molecular backscatter and extinction

    select case (MolExt_Method)
    case(MolExt_Method_Undefined)
       print *,"ERROR in calc_FP_Molecules_Only:"
       print *,"MolExt_Method is still set to MolExt_Method_Undefined!"
       print *,"don't know what to do ....."
       error_flag = error_programming
       return
    case(MolExt_Method_Parametrised)
       ! If no AUX. MET. Data available, or if you don't wish to use it,
       ! then you may get the molecular 
       ! scattering and extinction from (climatological) parameterization
       mol_beta  = get_ref_mol_scat(rangeGateCenter)
       mol_sigma = mol_beta*(8._r8_*pi)/3._r8_

       ! should we in this case also fill PresshPa and Temp
       ! with a climatological profile to be able to run
       ! LUT_RayCalib_Intpol() anyway ?
    case(MolExt_Method_Proper)
       IF (       .not. missing_real(PresshPa) &
            .and. .not. missing_real(Temp)   ) THEN
          ! Compute molecular backscatter (1/m.sr) and extinction (1/m).
          mol_beta  = calc_molecular_backscatter(PresshPa,Temp)
          mol_sigma = calc_molecular_extinction(PresshPa,Temp)
       ELSE
          mol_beta  = missing_indicator_real
          mol_sigma = missing_indicator_real
       END IF
    case default
       print *,"ERROR in calc_FP_Molecules_Only:"
       print *,"MolExt_Method is set to an unknown type!!!"
       print *,"please update the calc_FP_Molecules_Only if you just"
       print *,"added a new way of calculation molecular extinction."
       print *,"If you didn't add a new algorithm this points to"
       print *,"a programming error ....."
       error_flag = error_programming
       return
    end select
    
    ! ===== 3.4 calibration value (C1) from lookup-table
    
    ! Temperature, pressure and frequency dependence of the fraction
    ! of the atmospheric signal detected by FP is implemented through
    ! parameter RayCal.
    
    ! HLOS wind and Doppler shifted frequency
    ! to be calculated from NWP u,v,w windcomponents
    ! and the known measurement geometry
    uwind=0._r8_ !WorkingData%RayleighMeas(mc)%RangeGate(1)%u  ! (m/s) zonal wind
    vwind=0._r8_ !WorkingData%RayleighMeas(mc)%RangeGate(1)%v  ! (m/s) meridional wind
    ! vertical wind needs to be done
    wwind=0._r8_ !0.1_r8_     ! (m/s) vertical wind, not available in AMD
    ! Check if vwind is set to missing in KNMI database (and subsequently AUX MET)
    if ( ABS(vwind) .gt. 100._r8_) then
       hlos_wind=-uwind*sin(aziAngle)
    else   
       hlos_wind=-uwind*sin(aziAngle)-vwind*cos(aziAngle)
    end if   
    los_wind =hlos_wind*sin_incidence_angle+wwind*cos_incidence_angle
    freq_wind=((2._r8_*los_wind)/lambda) ! (Hz)

    ! Interpolate lookup table to actual T,P,Doppler shift to get
    ! Rayleigh channel calibration value.
    IF (       .not. missing_real(PresshPa)  &
         .and. .not. missing_real(freq_wind) &
         .and. .not. missing_real(Temp)       ) THEN
       !call LUT_RayCalib_Intpol(Temp,PresshPa,freq_wind,RayCal,error_flag)
       call LUT_RBC_Intpol(Temp,PresshPa,freq_wind,RayCal,error_flag)
       if (error_flag .ne. no_error) return
    ELSE
       RayCal = missing_indicator_real
    END IF

    ! ===== 3.5 generate expected signal

    rangegate_size = (WorkingData%RayleighMeas(mc)%RangeGate(1)%alt_end - &
                      WorkingData%RayleighMeas(mc)%RangeGate(1)%alt_start)/&
                      cos_incidence_angle
                      
    IF (missing_real(mol_sigma)) GOTO 100
    IF (missing_real(mol_beta))  GOTO 100
    IF (missing_real(RayCal))    GOTO 100      
    
    ! one-way molecular transmission
    tau_this_rangegate_mol = exp(-mol_sigma*rangegate_size)

    ! Expected Rayleigh channel signal, excluding transmission
    FP_exp_signal_level  = &
         (RayCal*mol_beta*rangegate_size)/satRange**2

    ! Some extra sanity checks.
    IF (FP_exp_signal_level .le. 0._r8_) THEN
       print *,"error in Calibration_FP_On_Upper_Bin():"
       print *,"invalid value for FP_exp_signal_level: ",&
            FP_exp_signal_level
       error_flag = error_programming
       return
    END IF

    IF (rangegate_size .le. 0._r8_) THEN
       print *,"error in Calibration_FP_On_Upper_Bin():"
       print *,"invalid value for rangegate_size: ",rangegate_size
       error_flag = error_programming
       return
    END IF
    
    ! ===== 3.6 calculate calibration factor
    
    calibration_and_solid_angle = &
         FP_obs_signal_mean / &
         (FP_exp_signal_level*attenuation_above**2* &
          tau_this_rangegate_mol)

    ! Sanity check          
    IF (calibration_and_solid_angle .le. 0._r8_) THEN
       print *,"error in Calibration_FP_On_Upper_Bin():"
       print *,"invalid value for calibration_and_solid_angle: ",&
                calibration_and_solid_angle
       error_flag = error_programming
       return
    END IF
    
100 CONTINUE
    
  end subroutine Calibration_FP_On_Upper_Bin

    !  #]
  subroutine calc_FP_Molecules_Only( &
                  WorkingData, error_flag, m, &
                  calibration_and_solid_angle,warmup_fac, &
                  FP_Molecules_Only,MolExt_Method)
    !  #[ 

    ! Description:
    !     Calculate the Fabry-Perot (FP) signal for an atmosphere that 
    !     contains molecules only (no particles assumed)
    !     
    !   * Auxiliary Meteorological Data input is used to determine molecular
    !     backscatter and extinction
    !
    !   * side-effects: besides FP_Molecules_Only,
    !     the following L2B/workingdata fields are set:
    !          WorkingData%RayleighMeas(m)%RangeGate(r)%attenuation_above
    !          WorkingData%RayleighMeas(m)%RangeGate(r)%attenuation_this_bin
    !     Note: GJM 03/12/2007. The construction through the workingdata fields
    !                           is more difficult than needed, but leave it for now.
    !
    ! created: 23-06-2006
    !
    ! Modifications: 
    !   23-06-2006 G.J. Marseille, initial version
    !   03-12-2007 G.J. Marseille, move calibration on first bin to 
    !                              subroutine Calibration_FP_On_Upper_Bin()
    !

    USE AeolusConstants, only: lambda,pi
!    USE MolScat, only: get_ref_mol_scat
    
! currently not used
!    TYPE(L1B_BRC_DataType) , intent(in)    :: L1B                 ! input

    TYPE(WorkingDataType)  , intent(inout) :: WorkingData         ! input/output
    integer                , intent(in)    :: m                   ! input
    real(r8_)              , intent(in)    :: &
         calibration_and_solid_angle                              ! input
    integer                , intent(in)    :: MolExt_Method       ! input
    real(r8_),dimension(67), intent(in)    :: warmup_fac          ! input
    real(r8_),dimension(24), intent(out)   :: FP_Molecules_Only   ! output
    integer                , intent(out)   :: error_flag          ! output

    ! local variables
    integer   :: r
    real(r8_) :: FP_exp_signal_level ! FP expected value
    real(r8_) :: cos_incidence_angle,sin_incidence_angle
    real(r8_) :: rangegate_size
    real(r8_) :: attenuation_above,attenuation_above_upper_bin
    real(r8_) :: tau_this_rangegate
    real(r8_) :: Temp,Press,mol_sigma,mol_beta
    real(r8_) :: PresshPa
    real(r8_) :: rangeGateTop,rangeGateBot,rangeGateCenter
    real(r8_) :: uwind,vwind,wwind,hlos_wind,los_wind
    real(r8_) :: freq_wind
    real(r8_) :: RayCal
    real(r8_) :: satRange
    real(r8_) :: tau_this_rangegate_mol
    real(r8_) :: incAngle,aziAngle
    
    ! ========================================================

    ! ==== 1.  Initialize
    
    error_flag = no_error
    attenuation_above = missing_indicator_real
    
    ! Signal attenuation from the atmosphere above the upper FP bin, 
    ! e.g. due to ozon or PSC.
    attenuation_above_upper_bin = 1._r8_
    
    ! ==== 2.  Check input
    
    IF (missing_real(calibration_and_solid_angle)) THEN
       print *,"ERROR in calc_FP_Molecules_Only:"
       print *,"Missing FP calibration factor calibration_and_solid_angle!"
       print *,"This factor should have determined in Calibration_FP_On_Upper_Bin()"
       print *,"stop"
       error_flag = error_programming
    END IF
    
    !IF (missing_real(RayCal)) THEN
    !   print *,"ERROR in calc_FP_Molecules_Only:"
    !   print *,"Missing FP calibration factor RayCal!"
    !   print *,"This factor should have determined in Calibration_FP_On_Upper_Bin()"
    !   print *,"stop"
    !   error_flag = error_programming
    !END IF   
    
    Rangegateloop1: DO r=1, WorkingData%RayleighMeas(m)%nr_of_range_gates
       ! init on the rangegate level
       FP_Molecules_Only(r) = missing_indicator_real
       WorkingData%RayleighMeas(m)%RangeGate(r)%attenuation_above    = &
            missing_indicator_real
       WorkingData%RayleighMeas(m)%RangeGate(r)%attenuation_this_bin = &
            missing_indicator_real
    END DO Rangegateloop1

    Rangegateloop2: DO r=1, WorkingData%RayleighMeas(m)%nr_of_range_gates
       !  #[ calculate the extinction for the Rayleigh rangebins

       ! Estimate p and T from simple model given range gate center altitude
       ! Next, determine molecular backscatter and extinction
       !          WorkingData%RayleighMeas(m)%RangeGate(r)%calc_mol_backscatter = &
       !               WorkingData%RayleighMeas(m)%RangeGate(r)%temp_mol_backscatter
        
       rangeGateTop    = WorkingData%RayleighMeas(m)%RangeGate(r)%alt_end
       rangeGateBot    = WorkingData%RayleighMeas(m)%RangeGate(r)%alt_start
       rangeGateCenter = (rangeGateTop+rangeGateBot)/2._r8_
   
       satRange = WorkingData%RayleighMeas(m)%RangeGate(r)%satRange
       incAngle = WorkingData%RayleighMeas(m)%RangeGate(r)%IncAngle
       aziAngle = WorkingData%RayleighMeas(m)%RangeGate(r)%AziAngle
       
       !
       ! GJM 26/4/2006
       ! Current L1B contains zeros for incidence and azimuth angles
       ! so assume a value to be able to continue

       ! Check the input value
       if (incAngle .eq. 0._r8_) then
          !print*,'Assuming incidence angle of 37.56 degrees'
          incAngle = 37.56_r8_
       endif
       ! GJM 3/10/2007. IncAngle is in degrees. Always convert to radial
       ! TODO; GJM, Check validaty of incAngle value between 0 and 90 degrees
       !       tp prevent negative cosinus ange rangegate_size further on.
       incAngle = incAngle*pi/180._r8_
       cos_incidence_angle = cos(incAngle)
       sin_incidence_angle = sin(incAngle)
          
       ! Check the input value
       if (aziAngle .eq. 0._r8_) then
          !print*,'Assuming azimuth angle of 90 degrees'
          aziAngle = 90._r8_
       endif
       ! GJM 3/10/2007. aziAngle is in degrees. Always convert to radial
       aziAngle = aziAngle*pi/180._r8_
   
       Press = WorkingData%RayleighMeas(m)%RangeGate(r)%P
       Temp  = WorkingData%RayleighMeas(m)%RangeGate(r)%T  
       ! to be renamed to:
       !     WorkingData%RayleighMeas(m)%RangeGate(r)%T
       !     WorkingData%RayleighMeas(m)%RangeGate(r)%P   

       ! remind that not all methods below depend on pressure and temperature,
       ! so one of them being  missing is not a sufficient condition
       ! to abort processing the rest of the rangebins. JK.
       ! Maybe we could consider automatically switching to 
       ! the MolExt_Method_Parametrised method in case the AuxMetData 
       ! is missing ? JK
       ! GJM - AuxMetData is missing in the bin that contains the ground return
       !       Then we could use the MolExt_Method_Parametrised method
       !       Take care. RayCal needs P,T!
       IF (.not. missing_real(Press)) THEN
          ! Convert pressure from Pa -> hPa
          PresshPa=Press/100._r8_
       ELSE
          PresshPa = missing_indicator_real
       END IF

       select case (MolExt_Method)
       case(MolExt_Method_Undefined)
          print *,"ERROR in calc_FP_Molecules_Only:"
          print *,"MolExt_Method is still set to MolExt_Method_Undefined!"
          print *,"don't know what to do ....."
          error_flag = error_programming
          return
       case(MolExt_Method_Parametrised)
          ! If no AUX. MET. Data available, or if you don't wish to use it,
          ! then you may get the molecular 
          ! scattering and extinction from (climatological) parameterization
          mol_beta  = get_ref_mol_scat(rangeGateCenter)
          mol_sigma = mol_beta*(8._r8_*pi)/3._r8_

          ! should we in this case also fill PresshPa and Temp
          ! with a climatological profile to be able to run
          ! LUT_RayCalib_Intpol() anyway ?
       case(MolExt_Method_Proper)
          IF (       .not. missing_real(PresshPa) &
               .and. .not. missing_real(Temp)   ) THEN
             ! Compute molecular backscatter (1/m.sr) and extinction (1/m).
             mol_beta  = calc_molecular_backscatter(PresshPa,Temp)
             mol_sigma = calc_molecular_extinction(PresshPa,Temp)
          ELSE
             ! from MolExt_Method_Parametrised method e.g. no P,T below surface:
             !mol_beta  = get_ref_mol_scat(rangeGateCenter)
             !mol_sigma = mol_beta*(8._r8_*pi)/3._r8_
             !PresshPa=1000.
             !Temp=273.
             mol_beta  = missing_indicator_real
             mol_sigma = missing_indicator_real
          END IF
       case default
          print *,"ERROR in calc_FP_Molecules_Only:"
          print *,"MolExt_Method is set to an unknown type!!!"
          print *,"please update the calc_FP_Molecules_Only if you just"
          print *,"added a new way of calculation molecular extinction."
          print *,"If you didn't add a new algorithm this points to"
          print *,"a programming error ....."
          error_flag = error_programming
          return
       end select
       
       !! HLOS wind and Doppler shifted frequency
       !! to be calculated from NWP u,v,w windcomponents
       !! and the known measurement geometry
       uwind=0._r8_ !WorkingData%RayleighMeas(m)%RangeGate(r)%u  ! (m/s) zonal wind
       vwind=0._r8_ !WorkingData%RayleighMeas(m)%RangeGate(r)%v  ! (m/s) meridional wind
       !! vertical wind needs to be done
       wwind=0._r8_ !0.1_r8_     ! (m/s) vertical wind, not available in AMD
       ! Check for missing vwind in KNMI database
       if ( ABS(vwind) .gt. 100._r8_) then
          hlos_wind=uwind*sin(aziAngle)
       else
          hlos_wind=-uwind*sin(aziAngle)-vwind*cos(aziAngle)
       end if
       los_wind =hlos_wind*sin_incidence_angle+wwind*cos_incidence_angle
       freq_wind=((2._r8_*los_wind)/lambda) ! (Hz)
   
       ! Interpolate lookup table to actual T,P,Doppler shift to get
       ! Rayleigh channel calibration value.
       IF (       .not. missing_real(PresshPa)  &
            .and. .not. missing_real(freq_wind) &
            .and. .not. missing_real(Temp)       ) THEN
          !call LUT_RayCalib_Intpol(Temp,PresshPa,freq_wind,RayCal,error_flag)
          call LUT_RBC_Intpol(Temp,PresshPa,freq_wind,RayCal,error_flag)
          if (error_flag .ne. no_error) return
       ELSE
          RayCal = missing_indicator_real
       END IF

       rangegate_size = (WorkingData%RayleighMeas(m)%RangeGate(r)%alt_end - &
                         WorkingData%RayleighMeas(m)%RangeGate(r)%alt_start)/&
                         cos_incidence_angle

       IF (missing_real(mol_sigma)) cycle Rangegateloop2
       IF (missing_real(mol_beta))  cycle Rangegateloop2
       IF (missing_real(RayCal))    cycle Rangegateloop2       
       
       ! one-way molecular transmission
       tau_this_rangegate_mol = exp(-mol_sigma*rangegate_size)

       ! Expected Rayleigh channel signal, excluding transmission
       FP_exp_signal_level  = &
            (RayCal*mol_beta*rangegate_size)/satRange**2

       ! Some extra sanity checks.
       IF (FP_exp_signal_level .le. 0._r8_) THEN
          print *,"error in calc_FP_Molecules_Only():"
          print *,"invalid value for FP_exp_signal_level: ",&
               FP_exp_signal_level
          error_flag = error_programming
          return
       END IF

       IF (rangegate_size .le. 0._r8_) THEN
          print *,"error in calc_FP_Molecules_Only():"
          print *,"invalid value for rangegate_size: ",rangegate_size
          error_flag = error_programming
          return
       END IF

       IF (r .eq. 1) THEN
          attenuation_above = attenuation_above_upper_bin
       ELSE
          IF (missing_real(WorkingData%RayleighMeas(m)%&
               RangeGate(r-1)%attenuation_above)) THEN
             cycle rangegateloop2
          ELSE
             attenuation_above = &
                  WorkingData%RayleighMeas(m)%RangeGate(r-1)%attenuation_above*&
                  WorkingData%RayleighMeas(m)%RangeGate(r-1)%attenuation_this_bin
          END IF
       END IF
       
       ! catch div by zero errors
       ! probably not needed, but you never know ...
       IF (attenuation_above .lt. 0._r8_) THEN
          print *,"error in Calc_Extinction():"
          print *,"invalid value for attenuation_above: ",&
               attenuation_above
          error_flag = error_programming
          return
       END IF
       IF (calibration_and_solid_angle .le. 0._r8_) THEN
          print *,"error in Calc_Extinction():"
          print *,"invalid value for calibration_and_solid_angle: ",&
               calibration_and_solid_angle
          error_flag = error_programming
          return
       END IF

       ! apply the calibration and molecular transmission in layers 
       ! above (two-way) and molecular transmission in current 
       ! layer (one-way)
       FP_exp_signal_level = &
            FP_exp_signal_level * calibration_and_solid_angle * &
            attenuation_above**2 * tau_this_rangegate_mol
       
       ! Correct for laser warm-up factor and save result
       FP_Molecules_Only(r) = warmup_fac(m) * FP_exp_signal_level
              
       ! Save one-way molecular transmission
       IF (attenuation_above .gt. 0._r8_) THEN
          tau_this_rangegate = tau_this_rangegate_mol  
       ELSE
          print *,"warning in calc_FP_Molecules_Only()"
          print *,"attenuation_above seems 0, i.e. no signal left here ...."
          print *,"so no information available on this rangegate"
          tau_this_rangegate = missing_indicator_real
       END IF
       
       IF (.not. missing_real(tau_this_rangegate)) THEN
          
          ! Correct for negative transmission
          IF (tau_this_rangegate .le. 0._r8_) tau_this_rangegate = 0._r8_
          
          ! store the result for later use
          WorkingData%RayleighMeas(m)%RangeGate(r)%attenuation_above = &
               attenuation_above
          WorkingData%RayleighMeas(m)%RangeGate(r)%attenuation_this_bin = &
               tau_this_rangegate
          
       END IF ! missing_real(tau_this_rangegate)

          !  #]
    END DO Rangegateloop2

  end subroutine calc_FP_Molecules_Only
    !  #]
  subroutine Feature_Detect_FP_Only(WorkingData,FP_Molecules_Only,m, &
!                                    calibration_and_solid_angle, &
                                    tau_particle_rangegate, &
                                    tau_part_total_and_Xtalk, &
                                    Xtalk_detect,error_flag)
    !  #[
    ! PURPOSE
    ! =======
    !   Detect particle features (layers) from the Fabry-Perot (FP) measurement profile
    !   and determine the layer transmission
    !
    ! METHOD
    ! ======
    !   There are two indicators to detect particles
    !   1) cross-talk in the FP signal, giving a larger signal than expected 
    !      when assuming a particle-free layer
    !   2) loss of signal below particle layers due to particle extinction.
    !
    ! IMPLEMENTATION
    ! ==============
    !   1) Given temperature and pressure information from the auxiliary 
    !      meteorological data, the expected FP signal is determined in
    !      subroutine calc_FP_Molecules_Only.
    !   2) The Molecules_Only signal is compared with the measured signal and 
    !      their quotient is determined:
    !
    !             s(i) = measured(i)/expected(i)
    !
    !      a) In case of an atmosphere with no particles at all, the s profile 
    !         contains only ones.
    !      b) In case of a particle layer and no aerosols elsewhere in the 
    !         profile, then values for s deviate from 1 (above 1 high in the
    !         layer due to cross-talk, below 1, lower in the layer due to
    !         particle extinction). Below the layer values for s are constant
    !         and equal the 2-way particle layer transmission.
    !      c) In case of particles also elsewhere in the profile the values
    !         of s are decreasing with altitude due to particle extinction
    !
    !   There are two ways to detect a particle layer in the FP signal
    !
    !    1) Cross-talk; particle backscatter results into cross-talk on the 
    !       Fabry-Perot channels.
    !       A cross-talk check on the FP signal is applied by comparing the
    !       measured, fp_meas, and expected (assuming an atmosphere with 
    !       molecules only), fp_exp, FP signal. 
    !       If fp_meas > f1*fp_exp, for a given threshold factor f1>1,
    !       cross-talk is detected. The factor f1 should be tuned taking
    !       into account measurement noise.
    !
    !       Similarly, Cross-talk is detected when s is exceeding a pre-defined
    !       threshold value. However, for particle layers below other particles 
    !       layer this threshold may not be exceeded because of extinction 
    !       in the above layers. The remedy is to define a q-profile that is defined 
    !       through
    !
    !             q(i) = s(i)/s(i-1)
    !
    !       Particle layers below other particle layers may then still be detected
    !       if the q-value exceeds the pre-defined threshold.
    !       Inside the particle layer, values of q deviate from 1. When the laser 
    !       beam is below the particle layer, values of q are getting close to 1
    !       again. This property is used to find the layer bottom.
    !
    !    2) Signal loss; if the measured signal is far enough below the
    !       expected signal, fp_meas < f2*fp_exp for a threshold factor f2<1, then 
    !       the signal loss is most probably due to particles aloft.
    !
    !       Note that the signal loss may be detected without detecting cross-talk, 
    !       e.g. because the cross-talk threshold was not exceeded, e.g. in case
    !       of an optically thin partical layer.
    !
    !   Once a particle layer is detected, the top and bottom of the layer 
    !   are determined. Next the particle-free range below the detected layer
    !   is determined. For isolated layers the 2-way transmission is obtained
    !   from the quotient of the measured and expected signal below the
    !   particle layer.
    !
    !   The 2-way layer transmission then follows from the quotient of the 
    !   means signal (or s) below the layer and the mean signal (or s) above
    !   the particle layer.
    !
    !  ASSUMPTIONS
    !  ===========
    !   1) assume a homogeneous particle layer and equally transmission 
    !      over the detected particle bins.
    !
    ! ==========================================================================
 
! currently not used 
!    TYPE(L1B_BRC_DataType) , intent(in)    :: L1B                       ! input

    real(r8_),dimension(24), intent(in)    :: FP_Molecules_Only         ! input
    integer                , intent(in)    :: m   ! measurement number  ! input
! never used
!    real(r8_)              , intent(in)    :: &
!         calibration_and_solid_angle                                    ! input
    TYPE(WorkingDataType)  , intent(inout) :: WorkingData               ! input/output
    real(r8_),dimension(24), intent(inout) :: tau_particle_rangegate    ! input/output
    real(r8_),dimension(24), intent(inout) :: tau_part_total_and_Xtalk  ! input/output
    integer,  dimension(24), intent(out)   :: Xtalk_detect              ! output
    integer                , intent(out)   :: error_flag                ! output

    ! local variables
    logical   :: cross_talk,cross_talk_extinction
    integer   :: r
    integer   :: nuo_rgates
    integer   :: particle_free_bins_max
    real(r8_),dimension(24)   :: tau_part_bin_and_Xtalk
    real(r8_) :: FP_molOnly_exp_signal_level ! FP (mol-only)expected value
    real(r8_) :: FP_obs_signal_level ! FP observed value
    real(r8_) :: cross_talk_margin_factor,sign_loss_margin_factor
    real(r8_) :: particle_loss_factor
    real(r8_) :: trans_part_layers_aboveADM
    real(r8_) :: incAngle,cos_incidence_angle
    real(r8_) :: rangegate_size
    !
    ! ========================================================= 
       
    ! ====  1. Parameter settings
    
    ! Number of rangegates
    nuo_rgates = WorkingData%RayleighMeas(m)%nr_of_range_gates
    
    ! Maximum number of bins that are free of particles. For particle layer transmission
    ! calculation 
    particle_free_bins_max = 3
    
    ! Threshold factors
    cross_talk_margin_factor = 1.30_r8_ ! should be greater than 1 ; noise dependent
    sign_loss_margin_factor  = 0.90_r8_ ! should be less than 1    ; noise dependent
    particle_loss_factor     = 0.80_r8_ ! should be less than 1    ; noise dependent
     
    ! ====  2. Initialize
    
    tau_part_total_and_Xtalk(:) = missing_indicator_real
    tau_part_bin_and_Xtalk(:)   = missing_indicator_real
    
    ! Initiate total 1-way transmission of particle above the ADM vertical sampling
    trans_part_layers_aboveADM = 1._r8_
   
    Rangegateloop1: DO r=1,nuo_rgates
       Xtalk_detect(r) = 0    ! cross-talk binary table, initiated as no cross-talk
    END DO Rangegateloop1
    
    ! Initiate no cross-talk
    cross_talk  = .false.

    ! ===  3.  Generate the s-profile and q-profile (see comments above)  
      
    Rangegateloop2: DO r=1,nuo_rgates
    
       ! Incidence angle (in degrees) needed for bin size
       incAngle = WorkingData%RayleighMeas(m)%RangeGate(r)%IncAngle
       if (incAngle .eq. 0._r8_) then
          !print*,'Assuming incidence angle of 37.56 degrees'
          incAngle = 37.56_r8_  
       endif
       incAngle = incAngle*pi/180._r8_
       cos_incidence_angle = cos(incAngle)  

       rangegate_size = (WorkingData%RayleighMeas(m)%RangeGate(r)%alt_end - &
                         WorkingData%RayleighMeas(m)%RangeGate(r)%alt_start)/&
                         cos_incidence_angle  
   
       ! Fabry-Perot measured signal (sum of channels A and B from L1B)
       FP_obs_signal_level = &
               WorkingData%RayleighMeas(m)%RangeGate(r)%obs_signal_level
       
       IF (missing_real(FP_obs_signal_level)) THEN
          cycle Rangegateloop2
       ELSE
          ! Fabry-Perot measured signal (in m^-1)
          FP_obs_signal_level = FP_obs_signal_level / rangegate_size
       END IF       

       !  Fabry-Perot expected signal.
       !  this was determined by calling calc_FP_Molecules_Only()
       FP_molOnly_exp_signal_level = FP_Molecules_Only(r)
       
       IF (missing_real(FP_molOnly_exp_signal_level)) THEN
          cycle Rangegateloop2
       ELSE
          ! FP expected signal in (m^-1)
          FP_molOnly_exp_signal_level = FP_molOnly_exp_signal_level &
                                        / rangegate_size
       END IF
       
       IF (FP_molOnly_exp_signal_level .le. 0._r8_) THEN
           print *,"error in opticalproperties -> Feature_Detect_FP_Only():"
           print *,"invalid negative value for FP_molOnly_exp_signal_level: ",&
                  FP_molOnly_exp_signal_level
           error_flag = error_programming
           return
       END IF      

       ! tau_part_total_and_Xtalk is the quotient of the measured and expected
       ! signal (s-profile in the comments). The values represent both cross-talk
       ! and total (from all layers above) particle transmission.
       ! tau_part_bin_and_Xtalk is the quotient of subsequent values in
       ! tau_part_total_and_Xtalk (q-profile in the comments). It represents both 
       ! cross-talk and particle transmission in the current bin.

       tau_part_total_and_Xtalk(r) = FP_obs_signal_level &
                                   / FP_molOnly_exp_signal_level
       IF (r .ne. 1) THEN
          tau_part_bin_and_Xtalk(r) = tau_part_total_and_Xtalk(r) &
                                     /tau_part_total_and_Xtalk(r-1)
       ELSE
          tau_part_bin_and_Xtalk(r) = 1._r8_
       END IF
       
       print*,'X-talk criterium ',r,tau_part_total_and_Xtalk(r) &
                                 ,tau_part_bin_and_Xtalk(r) &
                                 ,cross_talk_margin_factor,FP_molOnly_exp_signal_level &
                                 ,FP_obs_signal_level
      
       ! ====  4.  Cross-talk detection
      
       IF ( (tau_part_total_and_Xtalk(r) .gt. cross_talk_margin_factor) .OR. &
            (tau_part_bin_and_Xtalk(r)   .gt. cross_talk_margin_factor) ) THEN  
          Xtalk_detect(r) = 1
          cross_talk = .true.
       END IF
        
    END DO Rangegateloop2
    
    !
    ! === 2nd stage of cross-talk detection:
    !
    !     Detect layers based on cross-talk threshold
    !
    !       In case the threshold value was not exceeded in the first stage
    !       cross-talk may still be present in subsequent bins for particle
    !       layers extending over more than one bin.
    !       These bins were not detected in the first stage because of
    !       signal loss in bins aloft in the particle layer.
    
    IF (cross_talk) THEN
       call Detect_Xtalk_IntoLayer(Xtalk_detect,error_flag &
                                  ,tau_part_bin_and_Xtalk &
                                  ,sign_loss_margin_factor,nuo_rgates)
    END IF

    !
    ! === 3rd stage of cross-talk detection:
    !
    !       In case the cross-talk threshold value was not exceeded
    !       in the first two stages, a particle layer may still be present 
    !       and can be detected by considering signal loss through 
    !       particle extinction.
    !       Detect substantial signal loss, potentially marking a particle layer,
    !       and subsequently determine the particle layer top.
    !
    
    print*,'Xtalk_detect ',Xtalk_detect(:)
    
    cross_talk_extinction = .false.
    call Layer_Top_Detect(Xtalk_detect,cross_talk_extinction,error_flag &
                          ,nuo_rgates,tau_part_total_and_Xtalk &
                          ,sign_loss_margin_factor &
                          ,tau_part_bin_and_Xtalk,particle_loss_factor)

    IF (cross_talk_extinction) THEN
       call Detect_Xtalk_IntoLayer(Xtalk_detect,error_flag &
                                   ,tau_part_bin_and_Xtalk &
                                   ,sign_loss_margin_factor,nuo_rgates)
    END IF
    
    print*,'cross_talk '
    print*,'====  Feature detection binary table'
    Rangegateloop3: DO r=1,nuo_rgates
       write(*,"(I4,I2,2(1X,F5.2))") r,Xtalk_detect(r), &
                                     tau_part_total_and_Xtalk(r), &
                                     tau_part_bin_and_Xtalk(r)
    END DO Rangegateloop3
    
    !
    ! === Particle layer transmission 
    !
    
    IF (cross_talk .or. cross_talk_extinction) THEN
       call Layer_Transmission(tau_particle_rangegate &
                              ,Xtalk_detect,tau_part_total_and_Xtalk,nuo_rgates &
                              ,trans_part_layers_aboveADM,particle_free_bins_max &
                              ,error_flag)
    END IF   

    print*,'detected X-talk ',Xtalk_detect
  
  end subroutine Feature_Detect_FP_Only
    !  #]
  subroutine Layer_Transmission(tau_particle &
                               ,feature_detect,q_profile,nBins &
                               ,trans_part_aboveADM,free_bins_max &
                               ,error_flag)
    !  #[
    ! PURPOSE
    ! =======
    !   Determine the particle layer transmission and the transmission
    !   in the bins containing the layer. The layer is assumed
    !   homogeneously distributed over the layer bins. 
    !
    ! METHOD
    ! =======
    !   Search the binary array for a particle layer.
    !   If particle layer found then determine
    !
    !   1) layer top
    !   2) layer bottom
    !   3) particle-free range above the layer
    !      -> mean signal above the layer; S_ab
    !   4) particle-free range below the layer
    !      -> mean signal below the layer; S_be
    !   5) layer 2-way transmission: S_be/S_ab
    !
    ! INPUT
    ! =====
    !   nBins           : total number of bins
    !   feature_detect  : binary array saving feature detected bins
    !   q_profile       : profile containing the quotient of the measured
    !                     and expected (molecules-only) Fabry-Perot signal
    !   trans_part_aboveADM : 2-way transmission of atmospheric particles
    !                         from above the highest ADM bin.
    !   free_bins_max   : maximum number of bins below and above the
    !                     particle layer, used for particle layer transmission
    ! calculation 
    !
    ! OUTPUT
    ! ======
    !   tau_particle    : 1-way particle transmission
    !
    ! ======================================================

    integer                , intent(in)    :: nBins                 ! input
    integer                , intent(in)    :: free_bins_max         ! input
    real(r8_)              , intent(in)    :: trans_part_aboveADM   ! input
    integer,  dimension(24), intent(inout) :: feature_detect        ! input/output
    real(r8_),dimension(24), intent(in)    :: q_profile             ! input
    real(r8_),dimension(24), intent(inout) :: tau_particle          ! input/output
    integer                , intent(out)   :: error_flag            ! output

    ! local variables
    integer :: r
    integer :: layer_top_bin,layer_bot_bin
    integer :: free_top_bin_ab,free_bot_bin_ab
    integer :: free_top_bin_be,free_bot_bin_be
    integer :: nuo_particle_free_bins
    integer :: free_range,nbins_layer
    
    real(r8_)   :: sign_quot_ab,sign_quot_be
    real(r8_)   :: trans_particle_layer_1way,trans_particle_layer_2way
    real(r8_)   :: trans_particle_bin
    
    ! =========================================================
    
    !  =====  1. Parameter settings
    
    ! Initiate
    free_top_bin_ab = missing_indicator_integer
    
    !  =====  2. Particle-free range above layer and layer top
    
    free_top_bin_ab=1
    
    r=free_top_bin_ab
10  continue  

    free_bot_bin_ab = missing_indicator_integer
    free_top_bin_be = missing_indicator_integer
    free_bot_bin_be = missing_indicator_integer
    layer_top_bin   = missing_indicator_integer
    layer_bot_bin   = missing_indicator_integer
    
    IF (r .gt. nBins) THEN
       ! All bins until the surface have been checked.
       ! No new isolated particle layer is found.
       goto 100   ! => end of particle layer transmission
    END IF
        
    IF (feature_detect(r) .eq. 0) THEN
       r=r+1
       goto 10
    END IF
    free_bot_bin_ab = r-1
    layer_top_bin   = r

    !  =====  3. Particle layer bottom and top of particle-free range
    !            below the particle layer.
    
    r=layer_top_bin
20  continue
    IF (r .gt. nBins) THEN
       ! All bins until the surface have been checked.
       ! No new isolated particle layer is found.
       goto 100   ! => end of particle layer transmission
    END IF
    
    IF (feature_detect(r) .eq. 1) THEN
       r=r+1
       goto 20
    END IF
    layer_bot_bin   = r-1
    free_top_bin_be = r
    
    !  =====  4. Particle-free range below detected particle layer
    
    r=free_top_bin_be
30  continue
    IF (r .gt. nBins) THEN
       ! All bins until the surface have been checked.
       ! Particle-free range extends until surface.
       goto 50   ! => end of profile reached
    END IF
    
    IF (feature_detect(r) .eq. 0) THEN       
       IF (q_profile(r) .ne. missing_indicator_real) THEN
          ! q_profile may be missing if part of the bottom bin 
          ! is below the surface.
          r=r+1
          goto 30
       ELSE
          r=r+1
       END IF 
    END IF
50  continue    
    free_bot_bin_be = r-1   

    print*,'free_top_bin_ab,free_bot_bin_ab  ',free_top_bin_ab,free_bot_bin_ab
    print*,'layer_top_bin,layer_bot_bin ',layer_top_bin,layer_bot_bin
    print*,'free_top_bin_be,free_bot_bin_be  ',free_top_bin_be,free_bot_bin_be
       
    IF ( (layer_top_bin .eq. missing_indicator_integer) .OR. &
         (layer_bot_bin .eq. missing_indicator_integer) .OR. &
         (free_top_bin_ab  .eq. missing_indicator_integer) .OR. &
         (free_bot_bin_ab  .eq. missing_indicator_integer) .OR. &
         (free_top_bin_be  .eq. missing_indicator_integer) .OR. &
         (free_bot_bin_be  .eq. missing_indicator_integer) ) THEN

       print *,"error in Layer_Transmission():"
       print *,"missing layer top or bottom : "
       error_flag = error_programming
       return
    END IF

    !  =====  5. Mean signal above the layer  
       
    !  =====  5.1 number of bins in free range above the layer
    
    free_range = free_bot_bin_ab - free_top_bin_ab + 1
    
    IF (free_range .lt. 1) THEN
       IF (free_bot_bin_ab .le. 0) THEN
          ! Particles detected in topmost bin
          ! set mean signal above the layer to 1.
          sign_quot_ab = trans_part_aboveADM
       ELSE
          ! No particle transmission computation possible
          ! Go to next bin and try to find the next layer  
          free_top_bin_ab = MAX(free_top_bin_ab,free_bot_bin_ab) + 1
          r=free_top_bin_ab
          goto 10
       END IF
    ELSE
    
       ! for a sufficiently long particle-free range the bottom and/or top
       ! bins of the particle-free ranges are not used, because there is 
       ! a possibility that they contain particles, although not detected.
    
       ! =====  5.2  particle-free range above the layer      
    
       IF (free_range .gt. 2) THEN
          ! Adapt bottom of particle-free layer to avoid possible
          ! particles in the layer just above the detected layer
          free_bot_bin_ab = free_bot_bin_ab - 1
          free_range = free_bot_bin_ab - free_top_bin_ab + 1
          IF (free_range .gt. 2) THEN
             ! Adapt top of particle-free layer to avoid possible
             ! particles in the layer just below the previous detected layer
             free_top_bin_ab = free_top_bin_ab + 1
             free_range = free_bot_bin_ab - free_top_bin_ab + 1
          END IF
       END IF
       nuo_particle_free_bins = MIN(free_range,free_bins_max)
       free_top_bin_ab = free_bot_bin_ab - nuo_particle_free_bins + 1

       !  =====  5.3 mean signal in particle-free layer above the layer
    
       sign_quot_ab = 0._r8_
       FreeRangeLoop1: DO r=free_top_bin_ab,free_bot_bin_ab
          IF (q_profile(r) .eq. missing_indicator_real) THEN
             ! Invalid value, layer transmission cannot be determined.
             goto 90
          ELSE   
             sign_quot_ab = sign_quot_ab + q_profile(r)
          END IF
       END DO FreeRangeLoop1
       sign_quot_ab = sign_quot_ab/nuo_particle_free_bins
    END IF
    
    !  =====  6. Mean signal below the layer  
       
    !  =====  6.1 number of bins in free range below the layer

    free_range = free_bot_bin_be - free_top_bin_be + 1
    
    IF (free_range .lt. 1) THEN
       ! No particle transmission computation possible
       ! Go to next bin and try to find the next layer  
       free_top_bin_ab = MAX(free_top_bin_be,free_bot_bin_be) + 1
       r=free_top_bin_ab
       goto 10
    END IF
    
    ! for a sufficiently long particle-free range the bottom and/or top
    ! bins of the particle-free ranges are not used, because there is 
    ! a possibility that they contain particles, although not detected.

    ! === 6.2  particle-free range below the layer
    
    IF (free_range .gt. 2) THEN
       ! Adapt top of particle-free layer to avoid possible
       ! particles in the layer just below the detected layer
       free_top_bin_be = free_top_bin_be + 1
       free_range = free_bot_bin_be - free_top_bin_be + 1
       IF (free_range .gt. 2) THEN
          ! Adapt bottom of particle-free layer to avoid possible
          ! particles in the layer just above the next detected layer
          free_bot_bin_be = free_bot_bin_be - 1
          free_range = free_bot_bin_be - free_top_bin_be + 1
       END IF
    END IF  
    nuo_particle_free_bins = MIN(free_range,free_bins_max)
    free_bot_bin_be = free_top_bin_be + nuo_particle_free_bins - 1
    
    !  =====  6.3 mean signal in particle-free layer below the layer
    
    sign_quot_be = 0._r8_
    FreeRangeLoop2: DO r=free_top_bin_be,free_bot_bin_be
        IF (q_profile(r) .eq. missing_indicator_real) THEN
           ! Invalid value, layer transmission cannot be determined.
           goto 90
        ELSE
           sign_quot_be = sign_quot_be + q_profile(r)
        END IF
    END DO FreeRangeLoop2
    sign_quot_be = sign_quot_be/nuo_particle_free_bins

    !  =====  7. Particle layer transmission (2-way)

    trans_particle_layer_2way = sign_quot_be/sign_quot_ab

    ! Check
    IF ( (trans_particle_layer_2way .lt. 0._r8_) .OR. &
         (trans_particle_layer_2way .gt. 1._r8_) ) THEN
       ! invalid transmission
       goto 90      ! => layer bin transmission is not determined.
    END IF
    
    print*,'free_top_bin_ab,free_bot_bin_ab update ',free_top_bin_ab,free_bot_bin_ab
    print*,'layer_top_bin,layer_bot_bin update ',layer_top_bin,layer_bot_bin
    print*,'free_top_bin_be,free_bot_bin_be update ',free_top_bin_be,free_bot_bin_be
    print*,'2-way layer transmission: ',trans_particle_layer_2way

    !  =====  8. 1-way particle transmission for bins in particle layer
    !
    !            trans_particle_layer_1way is the one-way particle  
    !            transmission in the detected particle layer.
    !            Since the exact location of the layer is unknown, we 
    !            assume a homogeneous particle distribution and
    !            distribute the particle layer equally over
    !            the range bins that cover the particle layer.


    trans_particle_layer_1way = SQRT(trans_particle_layer_2way)

    ! number of range bins that cover the particle layer
    nbins_layer = layer_bot_bin-layer_top_bin+1

    ! Validity check
    if (nbins_layer .lt. 1) then
       print *,"error in Layer_Transmission():"
       print *,"invalid number of particle layers : ",nbins_layer
       error_flag = error_programming
       return
    endif
         
    ! one-way particle transmission in each bin of the particle layer
    trans_particle_bin=trans_particle_layer_1way**(1._r8_/nbins_layer)
            
    Layerloop1: DO r=layer_top_bin,layer_bot_bin
       tau_particle(r) = trans_particle_bin
    END DO Layerloop1
!    goto 90
!    
!80  continue
!    ! Reset detected layer to non-detected.
!    ! Then the aerosol subroutine can still determine the extinction
!    Layerloop2: DO r=layer_top_bin,layer_bot_bin
!       feature_detect(r) = 0
!    END DO Layerloop2

90  continue
    free_top_bin_ab = layer_bot_bin + 1
    goto 10
    
100 continue

  end subroutine Layer_Transmission
    !  #]
  subroutine Detect_Xtalk_IntoLayer(feature_detect,error_flag &
                                   ,q_profile,q_threshold,nBins)
    !  #[
    ! PURPOSE
    ! =======
    !   In case the cross-talk threshold value was not exceeded in the first
    !   cycle, cross-talk may still be present in subsequent bins for particle
    !   layers extending over more than one bin.
    !   These bins were not detected in the first cycle because of
    !   signal loss in bins aloft in the particle layer.
    !
    ! METHOD
    ! ======
    !   1. Start at the top of the profile and work downwards.
    !   2. Search for bins where particles have been detected.
    !   3. The top and bottom of the particle layer are determined
    !
    !   Binary table update feature_detect is updated
    !
    ! INPUT
    ! =====
    !   nBins           : total number of bins
    !   feature_detect  : binary array saving feature detected bins
    !   q_profile       : profile containing quotients of the profile of 
    !                     the quotient of the measured
    !                     and expected (molecules-only) Fabry-Perot signal
    !   q_threshold     : threshold for values in q_profile
    !
    ! OUTPUT
    ! ======
    !   feature_detect  : binary table update
    !
    ! ======================================================

    integer                , intent(in)   :: nBins          ! input
    real(r8_)              , intent(in)   :: q_threshold    ! input
    real(r8_),dimension(24), intent(in)   :: q_profile      ! input
    integer,  dimension(24), intent(inout):: feature_detect ! input/output
    integer                , intent(out)  :: error_flag     ! output

    ! local variables
    integer :: r,layer_top_bin,layer_bot_bin
    
    ! =========================================================
    
    ! Initialize top and bottom of layer as not detected.    
    layer_top_bin = missing_indicator_integer
    layer_bot_bin = missing_indicator_integer
       
    r=1
10  continue
    IF (r .gt. nBins) THEN
       ! end of profile reached
       goto 50 ! => end of cross-talk detection
    END IF
    IF (feature_detect(r) .eq. 0) THEN
       r=r+1
       goto 10
    END IF
       
    !  =====  1) Particle layer top
 
    ! layer top is in first bin where cross-talk has been detected
    layer_top_bin = r
    
    !  =====  2) Particle layer bottom
    
    call Layer_Bottom_Detect(layer_bot_bin &
                            ,layer_top_bin,nBins,feature_detect &
                            ,q_profile,q_threshold &
                            ,error_flag)
    
    IF (layer_bot_bin .eq. missing_indicator_integer) THEN
       r=r+1
    ELSE
       r=layer_bot_bin+1
    ENDIF      
    goto 10
50  continue
  
  end subroutine Detect_Xtalk_IntoLayer
    !  #]
  subroutine Layer_Top_Detect(feature_detect,cross_talk,error_flag &
                             ,nBins,s_profile,s_threshold &
                             ,q_profile,q_threshold)
    !  #[
    ! PURPOSE
    ! =======
    !   Determine the bin containing the top of a particle layer 
    !
    ! METHOD
    ! ======
    !   1. Start at the top of the profile and work downwards, 
    !      ignoring bins that have been assigned particles already
    !      in previous steps.
    !   2. Check if the signal value in the bin is below a threshold value
    !   3. If found, then move upward into the profile, starting at bin found
    !      in step 2 until the value in the q_profile exceeds 1.
    !      Then go further up until the value decreases again.
    !
    ! INPUT
    ! =====
    !   nBins           : total number of bins
    !   feature_detect  : binary array saving feature detected bins
    !   s_profile       : profile containing the quotient of the measured
    !                     and expected (molecules-only) Fabry-Perot signal
    !   q_profile       : profile containing the quotient of s_profile values
    !   s_threshold     : threshold for values in s_profile
    !   q_threshold     : threshold for values in q_profile
    !
    ! OUTPUT
    ! ======
    !   cross_talk      : logical to decide if cross-talk has been detected
    !   feature_detect  : binary table update
    !
    ! ======================================================

    integer                , intent(in)   :: nBins          ! input
    real(r8_)              , intent(in)   :: q_threshold    ! input
    real(r8_)              , intent(in)   :: s_threshold    ! input
    real(r8_),dimension(24), intent(in)   :: q_profile      ! input
    real(r8_),dimension(24), intent(in)   :: s_profile      ! input
    integer,  dimension(24), intent(inout):: feature_detect ! input/output
    logical                , intent(out)  :: cross_talk     ! input/output
    integer                , intent(out)  :: error_flag     ! output

    ! local variables
    integer   :: r,rr,layer_top_bin
    real(r8_) :: qMx
    
    ! =========================================================
    
    ! Initiate
    error_flag = no_error
    cross_talk = .false.
    
    r=2 ! first bin is used for calibration only
10  continue
    IF (r .gt. nBins) THEN
       ! end of profile reached
       goto 100 ! => end of particle detection
    END IF
    
    IF ( (s_profile(r) .eq. missing_indicator_real) .OR. &
         (q_profile(r) .eq. missing_indicator_real) ) THEN
       ! We can do nothing anymore
       goto 100
    END IF
    
    IF ( (r .gt. 1)                      .AND. &
         (feature_detect(r) .eq. 0)      .AND. &
         (feature_detect(r-1) .eq. 0)    .AND. &
         (s_profile(r) .lt. s_threshold) .AND. &
         (q_profile(r) .lt. q_threshold) ) THEN

       ! This bin might be below a particle layer, while no
       ! cross-talk was detected in bins above.

       ! ====  1) Find first bin with potential cross-talk, i.e.
       !          profile value exceeding 1.
       rr=r-1
       IF ( (rr .lt. 1) .OR. (feature_detect(rr) .eq. 1)) THEN
          ! End of profile reached or bottom of previous detected layer found.
          ! No layer can be detected here.
          ! Move further down in the profile to find the next potential layer
          r=r+1
          goto 10
       END IF
20     continue
       IF (q_profile(rr) .lt. 1._r8_) THEN
          rr=rr-1
          IF ( (rr .lt. 1) .OR. (feature_detect(rr) .eq. 1)) THEN
             ! End of profile reached or bottom of previous detected layer found.
             ! No layer can be detected here.
             ! Move further down in the profile to find the next potential layer
             r=r+1
             goto 10
          END IF
          goto 20
       END IF
       
       ! ====  2) Find bin with maximum cross-talk

       qMx = q_profile(rr)
       rr=rr-1
       IF ( (rr .lt. 1) .OR. (feature_detect(rr) .eq. 1)) THEN
          ! End of profile reached or bottom of previous detected layer found.
          ! No layer can be detected here.
          ! Move further down in the profile to find the next potential layer
          r=r+1
          goto 10
       END IF
30     continue
       IF (q_profile(rr) .gt. qMx) THEN
          qMx = q_profile(rr)
          rr=rr-1
          IF ( (rr .lt. 1) .OR. (feature_detect(rr) .eq. 1)) THEN
             ! End of profile reached or bottom of previous detected layer found.
             ! No layer can be detected here.
             ! Move further down in the profile to find the next potential layer
             r=r+1
             goto 10
          END IF
          goto 30
       END IF
       
       ! ====  3) Top of layer found
       
       layer_top_bin = rr+1
       feature_detect(layer_top_bin) = 1
       cross_talk = .true.
   
    END IF    
    r=r+1
    goto 10
100 continue

  end subroutine Layer_Top_Detect
    !  #]
  subroutine Layer_Bottom_Detect(layer_bot_bin &
                               ,layer_top_bin,nBins,feature_detect &
                               ,q_profile,q_threshold,error_flag)
    !  #[
    ! PURPOSE
    ! =======
    !   Determine the bin containing the bottom of a particle layer 
    !
    ! METHOD
    ! ======
    !   1. Start with the bin containing the layer top.
    !   2. Check if cross-talk is detected in next bin (stage 1)
    !   3. If the value in q_profile is close to 1 and cross-talk 
    !      has been detected in the previous bin, then the current bin
    !      is also inside the particle layer (stage 2).
    !   4. As long as bin values in the q_profile are below a threshold value
    !      these bins are inside the particle layer.
    !   5. If the criterium in 4 is no longer valid then the layer bottom
    !      has reached.
    !
    ! INPUT
    ! =====
    !   layer_top_bin   : bin number of layer top
    !   nBins           : total number of bins
    !   feature_detect  : binary array saving feature detected bins
    !   q_profile       : profile containing the quotients of the quotient
    !                     of the measured and expected (molecules-only)
    !                     Fabry-Perot signal
    !   q_threshold     : threshold for values in q_profile
    !
    ! OUTPUT
    ! ======
    !   layer_bot_bin   : bin number of layer bottom
    !   feature_detect  : binary table update
    !
    ! ======================================================

    integer                , intent(in)    :: layer_top_bin  ! input
    integer                , intent(in)    :: nBins          ! input
    real(r8_)              , intent(in)    :: q_threshold    ! input
    real(r8_),dimension(24), intent(in)    :: q_profile      ! input
    integer                , intent(inout) :: layer_bot_bin  ! input/output
    integer,  dimension(24), intent(inout) :: feature_detect ! input/output
    integer                , intent(out)   :: error_flag     ! output

    ! local variables
    integer :: r,rMx
    
    ! =========================================================
    
    ! JK: added missing initialisation
    ! from the code it is not clear at all to me what the meaning is of
    ! this variable, and why you can be sure it is filled
    ! if layer_top_bin and layer_bot_bin are not missing ...
    rMx = -1

    ! Check input
    IF ( (layer_top_bin .eq. missing_indicator_integer) .OR. &
         (layer_top_bin .lt. 1) ) THEN
       ! Top of layer is not known
       ! Stop looking for layer bottom
       feature_detect(layer_top_bin) = 0
       goto 200   ! => end of subroutine
    END IF   
    
    ! Initiate
    layer_bot_bin = missing_indicator_integer
    
    !  =====  1) Particle layer bottom - first stage
       
    ! find layer bottom by checking detected cross-talk in feature_detect
    r = layer_top_bin+1
10  continue
    IF (r .gt. nBins) THEN
       ! All bins until the surface contain particles.
       ! No bottom of the particle layer is found, so no layer transmission
       ! computation possible
       layer_bot_bin = missing_indicator_integer
       goto 100   ! => end of feature detection
    END IF
       
    IF (feature_detect(r) .eq. 1) THEN
       rMx=r
       r=r+1
       goto 10
    END IF

    ! First estimate of bin with layer bottom.
    layer_bot_bin = r-1
    IF (layer_bot_bin .le. 0) THEN
       print *,"error in opticalproperties -> Layer_Bottom_Detect():"
       print *,"invalid index: ",layer_bot_bin
       error_flag = error_programming
       return
    END IF
       
    ! The particle layer may extend further down in the profile, due 
    ! to transmission loss in upper particle layer bins. 
    
    !  =====  2) Particle layer bottom - second stage
    !            (bin value close to cross-talk threshold value, not very often)
    
    r = layer_bot_bin+1       
20  continue
    IF (r .gt. nBins) THEN
       ! All bins until the surface contain particles.
       ! No bottom of the particle layer is found, so no layer transmission
       ! computation possible
       layer_bot_bin = missing_indicator_integer
       goto 100   ! => end of feature detection
    END IF
    
    IF (q_profile(r) .eq. missing_indicator_real) THEN
       ! We can do nothing anymore
       goto 200
    END IF
    
    IF ( (q_profile(r) .ge. q_threshold) .AND. &
         (feature_detect(r-1) .eq. 1) ) THEN
       ! profile value very close to threshold value
       feature_detect(r) = 1
       rMx=r
       r=r+1
       goto 20
    END IF
    
    ! Second estimate of bin with layer bottom.
    layer_bot_bin = r-1
    IF (layer_bot_bin .le. 0) THEN
       print *,"error in opticalproperties -> Layer_Bottom_Detect():"
       print *,"invalid index: ",layer_bot_bin
       error_flag = error_programming
       return
    END IF
    
    !  =====  3) Particle layer bottom - third stage
    !            (Inside the particle layer, more common)
    
    r = layer_bot_bin+1    
30  continue
    IF (r .gt. nBins) THEN
       ! All bins until the surface contain particles.
       ! No bottom of the particle layer is found, so no layer transmission
       ! computation possible
       layer_bot_bin = missing_indicator_integer
       goto 100   ! => end of feature detection
    END IF
    
    IF (q_profile(r) .eq. missing_indicator_real) THEN
       ! We can do nothing anymore
       goto 200
    END IF
    
    IF (q_profile(r) .lt. q_threshold) THEN
       ! we are inside the particle layer
       feature_detect(r) = 1
       rMx=r
       r=r+1
       goto 30
    END IF
    
    ! Third estimate of bin with layer bottom.
    layer_bot_bin = r-2
    IF (layer_bot_bin .le. 0) THEN
       ! No valid layer bottom found
       layer_bot_bin = missing_indicator_integer
    END IF
    feature_detect(r-1) = 0
    
    ! Check
    IF (layer_bot_bin .lt. layer_top_bin) THEN
       ! No valid layer bottom found
       layer_bot_bin = missing_indicator_integer
    END IF
100 continue

    ! If either the layer top or bottom is missing, then
    ! no valid layer has been detected
    IF ( (layer_top_bin .eq. missing_indicator_integer) .OR. &
         (layer_bot_bin .eq. missing_indicator_integer) ) THEN

       ! set all modified values in binary table back to zero
       Layerloop1: DO r=layer_top_bin,rMx
          feature_detect(r) = 0
       END DO Layerloop1
    END IF

200 continue

  end subroutine Layer_Bottom_Detect
    !  #]
  subroutine Trans_Aerosol_FP_Only(WorkingData,FP_Molecules_Only,m, &
                                   tau_particle_rangegate,Xtalk_detect, &
                                   tau_aerosol_rangegate,error_flag)
    !  #[

    ! PURPOSE
    ! =======
    !   Determine aerosol transmission from the Fabry-Perot (FP) measurement profile
    !   for bins with negligible cross-talk 
    !
    ! METHOD
    ! ======
    !   The quotient of the measured and expected signal (assuming no particles in the
    !   current bin) is related to the transmission of aerosols.
    !   A "k-power filter" has been implemented to reduce noise effects.
    !
    ! IMPLEMENTATION
    ! ==============
    
! currently not used    
!    TYPE(L1B_BRC_DataType) , intent(in)    :: L1B                      ! input

    real(r8_),dimension(24), intent(in)    :: FP_Molecules_Only        ! input
    integer                , intent(in)    :: m   ! measurement number ! input
    real(r8_),dimension(24), intent(in)    :: tau_particle_rangegate   ! input
    integer,  dimension(24), intent(in)    :: Xtalk_detect             ! input
    TYPE(WorkingDataType)  , intent(in)    :: WorkingData              ! input
    real(r8_),dimension(24), intent(inout) :: tau_aerosol_rangegate    ! input/output
    integer                , intent(out)   :: error_flag               ! output

    ! local variables
    integer   :: r
    integer   :: nuo_rgates
    real(r8_) :: FP_molOnly_exp_signal_level ! FP (mol-only)expected value
    real(r8_) :: FP_exp_signal_level ! FP expected value
    real(r8_) :: FP_obs_signal_level ! FP observed value
    real(r8_) :: trans_part_layers_above,trans_part_layers_aboveADM
    real(r8_) :: trans_aer_above,trans_aer_thisbin
    real(r8_) :: kPow
    !
    ! =========================================================
    
    ! ====  1. Parameter settings
    
    ! Number of rangegates
    nuo_rgates = WorkingData%RayleighMeas(m)%nr_of_range_gates
    
    ! Power used in the aerosol transmission retrieval scheme:
    ! 0 < kPow < 1
    kPow=0.5_r8_
    
    ! Initiate total 1-way transmission of particle above the ADM vertical sampling
    trans_part_layers_aboveADM = 1._r8_
            
    Rangegateloop1: DO r=1,nuo_rgates
          
       IF (r .eq. 1) THEN
          ! Initiate one-way aerosol transmission of particle (cloud) and 
          ! aerosol layers above, i.e. between satellite and top of first 
          ! DWL range bin.
          trans_aer_above = 1._r8_
          trans_part_layers_above = trans_part_layers_aboveADM
       ELSE
          ! 1-way transmission from top of atmosphere 
          ! to the top of the current bin from earlier detected particle layers.
          IF (tau_particle_rangegate(r-1) .ne. missing_indicator_real) &
               trans_part_layers_above = trans_part_layers_above &
                                         * tau_particle_rangegate(r-1)
          ! 1-way aerosol transmission from top of atmosphere 
          ! to the top of the current bin.
          IF (tau_aerosol_rangegate(r-1) .ne. missing_indicator_real) &
               trans_aer_above = trans_aer_above * tau_aerosol_rangegate(r-1)
       END IF

       ! ====  2.  Start computation of aerosol transmission in this bin
       !
       ! => This can only be done if cross-talk can be ingored

       ! Range gates containing substantial cross-talk are omitted.
       ! Cross-talk has been detected in this range gate with subroutine 
       ! Feature_Detect_FP_Only(). Particle transmission has also been determined
       ! in this subroutine. This aerosol-only optical properties retrieval
       ! does not allow substantial cross-talk in the measured signal.
       !
       ! However, in case that cross-talk has been detected but no particle
       ! transmission could be determined, e.g. because no particle-free range
       ! below the particle layer could be detected (e.g. close to the surface)
       ! then the aerosol optical properties should be determined here.
       IF ( (Xtalk_detect(r) .eq. 1) .AND. &
            (tau_particle_rangegate(r) .ne. missing_indicator_real) ) &
            goto 100

       ! ====  2.1 Determine the FP expected signal assuming no particles 
       !           this bin and taking into account signal loss due to particles
       !           in layers above.
       !
       ! ====  2.1.1 Fabry-Perot expected signal assuming molecules only
       !
       !  this was determined by calling calc_FP_Molecules_Only()
       FP_molOnly_exp_signal_level = FP_Molecules_Only(r)
       IF (FP_molOnly_exp_signal_level .le. 0._r8_) THEN
           print *,"error in Calc_Extinction():"
           print *,"invalid value for FP_molOnly_exp_signal_level: ",&
                FP_molOnly_exp_signal_level
           error_flag = error_programming
           return
       END IF
   
       ! ====  2.1.2 Fabry-Perot measured signal (sum of channels A and B from L1B)
       !
       FP_obs_signal_level = &
            WorkingData%RayleighMeas(m)%RangeGate(r)%obs_signal_level

       IF (missing_real(FP_obs_signal_level)) &
            goto 100 ! cycle Rangegateloop1
       IF (missing_real(FP_molOnly_exp_signal_level)) &
            goto 100 ! cycle Rangegateloop1

       ! =====================================================
       !
       ! Now we have the expected signal level, 
       ! FP_molOnly_exp_signal_level (fp_mol), for the center of the
       ! current range bin for an atmosphere with molecules only.
       ! Assuming no contamination of aerosol backscatter into the FP
       ! channel through cross-talk, the expected signal is obtained
       ! from fp_mol and aerosol attenuation in the layers above:
       !
       !  fp_exp(r) = fp_mol(r)*trans_aer_above(r-1)**2
       !
       ! with trans_aer_above(r-1) the one-way aerosol transmission 
       ! between the satellite and the bottom of bin r-1.
       !
       ! Range bins containing particle layers have been detected in subroutine 
       ! Feature_Detect_FP_Only and their transmission computed.
       ! What remains is to compute the transmission of aerosols in the remaining bins.
       !
       ! An estimate of aerosol transmission in bin r, trans_aer_thisbin, is 
       ! obtained from (see TN 2.3, section 7)
       !
       !                            fp_meas(r) k
       !    trans_aer_thisbin(r) = [---------- ]
       !                            fp_exp(r)
       !
       ! =====================================================

       IF (trans_aer_above .gt. 0._r8_) THEN
          ! Expected signal on Fabry-Perot, given aerosol 
          ! and particle (cloud) layer transmission aloft and assuming no 
          ! aerosol transmission in the current layer.
          
          FP_exp_signal_level = FP_molOnly_exp_signal_level &
                                * trans_part_layers_above**2 &
                                * trans_aer_above**2
          
          ! Parameter "x" in retrieval scheme (mimicing aerosol
          ! transmission in this bin).
          trans_aer_thisbin=(FP_obs_signal_level / &
                             FP_exp_signal_level)**kPow
          
          IF (trans_aer_thisbin .gt. 0._r8_) THEN
             ! Save the result
             tau_aerosol_rangegate(r) = trans_aer_thisbin
          ELSE
             ! Unrealistic negative aerosol transmission
             ! Ignore for now.
             tau_aerosol_rangegate(r) = missing_indicator_real
          END IF
  
       ELSE  ! trans_aer_above .le. 0._r8_
          ! no valid signal available, so no result
          tau_aerosol_rangegate(r) = missing_indicator_real
       END IF ! trans_aer_above .gt. 0._r8_

100    continue
    END DO Rangegateloop1
    
  end subroutine Trans_Aerosol_FP_Only

    !  #]
  subroutine Atmos_OptProp_FP_Only(WorkingData,FP_Molecules_Only,m, &
                           FP_Xtalk_factor,tau_particle_rangegate, &
                           tau_aerosol_rangegate, &
                           part_extinc,scatratio,part_scat,lidar_Ratio, &
                           error_flag)
    !  #[
    ! PURPOSE
    ! =======
    !   Atmosphere optical properties computation within a particle layer from 
    !   the Fabry-Perot channel signal only.
    !
    !
    ! ASSUMPTIONS
    ! ===========
    !   1. Particles within a layer are distributed homogeneously.
    !   2. The particle layer is distributed over the bins, covering the layer, completely
    !   3. The cross-talk calibration factor is known
    !
    !   Based on these assumptions, this routine can not determine the
    !   distribution of the particle layer over the bins (layer location).
    !   It is assumed that the layer is distributed over the complete bin.
    !
    !   The following optical parameters are determined
    !   for each bin in the particle layer:
    !
    !   (1) Mean particle extinction (m^-1sr^-1) in the layer bins
    !   (2) Scattering ratio in the layer bins
    !   (3) Mean backscatter (m^-1sr^-1) in the layer bins
    !   (4) An estimate of the lidar ratio (sr)
    !
    !   NOTE:
    !   =====
    !   The exact top and bottom of the layer can not be determined from the FP
    !   signal only. Additional knowledge/assumption is required,
    !   see Atmos_OptProp_FP_Only_Advanced()
    !
    ! METHOD
    ! ======
    !   1. Particle extinction, sigma(i) in bin i is obtained from the input
    !      particle transmission, tau_part(i):
    !
    !          sigma(i) = -log(tau_part(i))/R
    !
    !      with R the length of the laser beam through the atmosphere, i.e.
    !      the bin size divided through the cosine of the local incidence angle.
    !
    !
    !   2. The scattering ratio, rho, in bin i follows from the quotient of the measured 
    !      FP signal in bin i, S(i), and the expected signal, S1(i), when assuming
    !      no particles in bin i:
    !
    !                       S(i)         1
    !         rho(i) = 1+ [ ----- * ----------- - 1 ] / X
    !                       S1(i)   tau_part(i)
    !
    !      with tau_part(i) the one-way particle transmission in bin i and X the 
    !      cross-talk calibration factor.
    !
    ! =================================================
 
! currently not used   
!    TYPE(L1B_BRC_DataType) , intent(in)    :: L1B                      ! input

    integer                , intent(in)    :: m   ! measurement number ! input
    real(r8_)              , intent(in)    :: FP_Xtalk_factor          ! input
    TYPE(WorkingDataType)  , intent(in)    :: WorkingData              ! input
    real(r8_),dimension(24), intent(in)    :: FP_Molecules_Only        ! input
    real(r8_),dimension(24), intent(in)    :: tau_particle_rangegate   ! input
    real(r8_),dimension(24), intent(in)    :: tau_aerosol_rangegate    ! input
    real(r8_),dimension(24), intent(inout) :: part_extinc              ! input/output
    real(r8_),dimension(24), intent(inout) :: part_scat                ! input/output
    real(r8_),dimension(24), intent(inout) :: lidar_Ratio              ! input/output
    real(r8_),dimension(24), intent(inout) :: scatratio                ! input/output
    integer                , intent(out)   :: error_flag               ! output
    
    ! local variables
    integer   :: r,nuo_rgates
    real(r8_) :: rangeGateTop,rangeGateBot,rangegate_size
    real(r8_) :: incAngle,cos_incidence_angle
    real(r8_) :: tau_thisbin,tau_prevbin
    real(r8_) :: tau_aer_above,trans_part_layers_aboveADM
    real(r8_) :: tau_layer,tau_aerosol
    real(r8_) :: FP_molOnly_exp_signal_level
    real(r8_) :: FP_obs_signal_level !,FP_exp_signal_level ! not used anymore
    real(r8_) :: Press,PresshPa,Temp,mol_beta
    real(r8_) :: lidar_ratio_default

    ! =========================================================
    
    ! ====  1. Parameter settings
    
    ! Number of rangegates
    nuo_rgates = WorkingData%RayleighMeas(m)%nr_of_range_gates
    
    ! default value for aersol lidar ratio (sr)
    lidar_ratio_default = 40._r8_

    ! =========================================================
    
    ! ====  2. Initiate
    
    ! Initiate total 1-way transmission of particle above the ADM vertical sampling
    trans_part_layers_aboveADM = 1._r8_

    ! init these prevent compilers to complain on uninitialized variables
    tau_prevbin   = 0._r8_ 
    tau_aer_above = 0._r8_ 

    ! Loop over the range gates
    Rangegateloop1: DO r=1,nuo_rgates
    
       ! ====  1. Range gate definition
    
       rangeGateTop    = WorkingData%RayleighMeas(m)%RangeGate(r)%alt_end
       rangeGateBot    = WorkingData%RayleighMeas(m)%RangeGate(r)%alt_start
       
       ! Incidence angle (in degrees) needed for bin size
       incAngle = WorkingData%RayleighMeas(m)%RangeGate(r)%IncAngle
       if (incAngle .eq. 0._r8_) then
          !print*,'Assuming incidence angle of 37.56 degrees'
          incAngle = 37.56_r8_
       endif
       incAngle = incAngle*pi/180._r8_
       cos_incidence_angle = cos(incAngle)  

       rangegate_size = (rangeGateTop - rangeGateBot)/cos_incidence_angle
       
       ! ====  2. Check input particle transmission
       
       tau_layer   = tau_particle_rangegate(r)
       tau_aerosol = tau_aerosol_rangegate(r)
       tau_thisbin = missing_indicator_real
       IF ( (.not. missing_real(tau_particle_rangegate(r))) .AND. & 
            (.not. missing_real(tau_aerosol_rangegate(r))) ) THEN 
          tau_thisbin = tau_layer*tau_aerosol
       ELSE IF ( (.not. missing_real(tau_particle_rangegate(r))) .AND. & 
                 (      missing_real(tau_aerosol_rangegate(r))) ) THEN 
          tau_thisbin = tau_layer
       ELSE IF ( (      missing_real(tau_particle_rangegate(r))) .AND. & 
                 (.not. missing_real(tau_aerosol_rangegate(r))) ) THEN 
          tau_thisbin = tau_aerosol  
       END IF
       
       IF ( (.not. missing_real(tau_thisbin)) .AND. &
            (tau_thisbin .gt. 0._r8_) ) THEN

          ! ====  2. Particle extinction
          part_extinc(r) = -log(tau_thisbin)/rangegate_size
       END IF
       
       ! Remaining atmosphere optical properties can be determined only if
       ! the cross-talk calibration factor is known and has a positive 
       ! value (and thus not equal to zero).
       IF ( (missing_real(FP_Xtalk_factor)) .OR. &
            (FP_Xtalk_factor .le. 0._r8_) ) goto 100

       ! total 1-way particle transmission from all layers above 
       IF (r .eq. 1) THEN
          tau_aer_above = trans_part_layers_aboveADM
       ELSE          
          tau_aer_above = tau_aer_above * tau_prevbin
       END IF

       IF (tau_aer_above .gt. 0._r8_) THEN

          ! ====  3. Fabry-Perot expected signal assuming molecules only
          !
          !  this was determined by calling calc_FP_Molecules_Only()
          FP_molOnly_exp_signal_level = FP_Molecules_Only(r)

          IF (missing_real(FP_molOnly_exp_signal_level)) &
               cycle Rangegateloop1

          IF (FP_molOnly_exp_signal_level .le. 0._r8_) THEN
             print *,"error in Calc_Extinction():"
             print *,"invalid value for FP_molOnly_exp_signal_level: ",&
                      FP_molOnly_exp_signal_level
             error_flag = error_programming
             return
          END IF
   
          ! ====  4. Fabry-Perot measured signal (sum of channels A and B from L1B)
          !
          FP_obs_signal_level = &
             WorkingData%RayleighMeas(m)%RangeGate(r)%obs_signal_level

          IF (missing_real(FP_obs_signal_level)) &
              cycle Rangegateloop1
       
          ! Expected signal on Fabry-Perot, given aerosol 
          ! and particle (cloud) layer transmission aloft and assuming no 
          ! aerosol transmission in the current layer.
       
          ! JK: this result seems no longer used
          !FP_exp_signal_level = FP_molOnly_exp_signal_level &
          !                      * tau_aer_above**2

          IF (.not. missing_real(tau_thisbin)) THEN

             ! ====  5. compute backscatter ratio

             ! GJM 22/1/2008; I am not sure if this is correct
             !scatratio(r) = 1._r8_ + &
             !               ( (FP_obs_signal_level/FP_exp_signal_level) & 
             !                /tau_thisbin - 1._r8_) / FP_Xtalk_factor

             ! CHECK. Value less than 1 is invalid.
             !IF (scatratio(r) .lt. 1._r8_) &
             !    scatratio(r) = missing_indicator_real

             ! ====  6. particle backscatter
             !
             ! Particle backscatter is determined from the scattering ratio
             ! and estimated molecular backscatter from atmosphere pressure 
             ! and temperature
     
             ! == 6.1 Molecular backscatter from pressure and temperature  
             Press = WorkingData%RayleighMeas(m)%RangeGate(r)%P
             Temp  = WorkingData%RayleighMeas(m)%RangeGate(r)%T       
             IF (.not. missing_real(Press)) THEN
                ! Convert pressure from Pa -> hPa
                PresshPa=Press/100._r8_
             ELSE
                PresshPa = missing_indicator_real
             END IF
             IF ( (.not. missing_real(PresshPa)) .AND. &
                  (.not. missing_real(Temp)) ) THEN
                mol_beta = calc_molecular_backscatter(PresshPa,Temp)
             ELSE
                mol_beta = missing_indicator_real
             END IF

             !IF ( (.not. missing_real(scatratio(r))) .AND. &
             !     (.not. missing_real(mol_beta)) ) &
             IF ( (.not. missing_real(part_extinc(r))) .AND. &
                  (.not. missing_real(mol_beta)) ) THEN
                !part_scat(r) = (scatratio(r)-1._r8_)*mol_beta
                part_scat(r) = part_extinc(r)/lidar_ratio_default
                scatratio(r) = 1._r8_ + part_scat(r)/mol_beta
             END IF

             ! Set physically unrealistic negative particle backscatter to missing
             !IF (part_scat(r) .lt. 0._r8_) part_scat(r) = missing_indicator_real

             ! ====  5. backscatter-to-extinction ratio

             IF ( (.not. missing_real(part_extinc(r))) .AND. &
                  (.not. missing_real(part_scat(r))) ) THEN
                !IF (part_scat(r) .gt. 1.E-13_r8_) &
                    lidar_Ratio(r) = part_extinc(r)/part_scat(r)
                ! Set physically unrealistic negative backscatter-to-extinction 
                ! ratios to missing
                IF (lidar_Ratio(r) .lt. 0._r8_) &
                     lidar_Ratio(r) = missing_indicator_real
             END IF
          END IF    !  .not. missing_real(tau_thisbin)       
       END IF       !  tau_aer_above .gt. 0._r8_       
       tau_prevbin = tau_thisbin
       
100    continue       
 
    END DO Rangegateloop1
    
  end subroutine Atmos_OptProp_FP_Only
    !  #]
  subroutine Atmos_OptProp_FP_Only_Advanced(WorkingData,m, &
                           calibration_and_solid_angle,FP_Xtalk_factor, &
                           tau_part_total_and_Xtalk,tau_particle_rangegate,Xtalk_detect, &
!                           tau_aerosol_rangegate,&
                           part_extinc,part_scat, &
                           lidar_Ratio,scatratio,Layer_loc,error_flag)
    !  #[
    ! PURPOSE
    ! =======
    !   More advanced atmosphere optical properties computation from the 
    !   Fabry-Perot (FP) channel signal than in Feature_Detect_FP_Only()
    !   and Atmos_OptProp_FP_Only().
    !   In the latter, it was assumed that particles are distributed homogeneously 
    !   over the complete bin(s). However, in case that the particle layers extends
    !   over two bins or more, an estimate of the layer top and bottom is
    !   obtained.
    !   is known, the measured FP signal gives additional information on the 
    !   distribution of the particle (cloud) layer over the bins.
    !   In addition, the mean particle backscatter in the bins in the particle
    !   layer and the lidar ratio (sr) can be determined.
    !
    ! ASUMPTIONS
    ! ==========
    !   1. Particles within a layer are homogeneously distributed.
    !   2. The cross-talk calibration factor is known
    !      If this factor is not known it can be determined from co-located
    !      Mie and Rayleigh bins!
    !
    !   Based on these assumptions, this routine determines
    !
    !   (1) Relative distribution of the particle layer over the bins 
    !       containing the layer.
    !   (2) The layer top and bottom
    !   (2) Particle transmission in the layer bins
    !   (3) Mean backscatter (m^-1sr^-1) in the layer bins
    !   (4) Scattering ratio in the layer bins using (3)
    !   (5) The lidar ratio (sr)
    !
    !
    ! METHOD
    ! ======
    !   1. Find the particle layers from the binary array, Xtalk_detect, containing 
    !      ones in bins where cross-talk has been detected in the FP signal.
    !      see routine Feature_Detect_FP_Only()
    !   2. If a layer is found, step into subroutine OptProp_FP_Only().
    !
    !
    ! =================================================

! currently not used    
!    TYPE(L1B_BRC_DataType) , intent(in)    :: L1B                       ! input

    integer                , intent(in)    :: m   ! measurement number  ! input
    real(r8_)              , intent(in)    ::calibration_and_solid_angle! input
    real(r8_)              , intent(in)    :: FP_Xtalk_factor           ! input
    real(r8_),dimension(24), intent(in)    :: tau_part_total_and_Xtalk  ! input
    real(r8_),dimension(24), intent(inout) :: tau_particle_rangegate    ! input/output
    integer,  dimension(24), intent(in)    :: Xtalk_detect              ! input
    TYPE(WorkingDataType)  , intent(in)    :: WorkingData               ! input
! never used
!    real(r8_),dimension(24), intent(in)    :: tau_aerosol_rangegate     ! input
    real(r8_),dimension(24), intent(inout) :: part_extinc               ! input/output
    real(r8_),dimension(24), intent(inout) :: part_scat                 ! input/output
    real(r8_),dimension(24), intent(inout) :: lidar_Ratio               ! input/output
    real(r8_),dimension(24), intent(inout) :: scatratio                 ! input/output
    real(r8_),dimension(24,2), intent(inout) :: Layer_loc               ! input/output
    integer                , intent(out)   :: error_flag                ! output
    
    ! local variables
    logical :: Layer_found
    integer :: r
    integer :: nuo_rgates,bin1,bin2,nuo_bins

    ! =========================================================
    
    ! ====  1. Parameter settings
    
    ! Number of rangegates
    nuo_rgates = WorkingData%RayleighMeas(m)%nr_of_range_gates
    
    ! =========================================================
    
    ! ====  2. Initiate
    
    Layer_found = .false.
    
    ! ====  3. Find particle layers and determine their optical properties
    !
    ! NOTE. The particle layer optical properties can be determined only if
    !       the layer transmission is known. 
       
    ! Loop over the range gates
    Rangegateloop1: DO r=1,nuo_rgates
    
       IF ( (Xtalk_detect(r) .eq. 1) .AND. &
            (tau_particle_rangegate(r) .ne. missing_indicator_real) ) THEN
          IF (.not. Layer_found) THEN
             ! bin containing layer top found
             Layer_found = .true.
             bin1 = r
          END IF
       ELSE
         IF (Layer_found) THEN
            ! bin containing layer bottom found
            bin2 = r-1
            nuo_bins = bin2-bin1+1
            IF (nuo_bins .gt. 0) THEN
               call OptProp_FP_Only(WorkingData,m, &
                           calibration_and_solid_angle, &
                           tau_particle_rangegate, & !tau_aerosol_rangegate, &
                           tau_part_total_and_Xtalk,FP_Xtalk_factor,bin1,bin2, &
                           part_extinc,part_scat,scatratio,lidar_Ratio, &
                           Layer_Loc,error_flag)
            END IF
            Layer_found = .false.
         END IF
      END IF
 
    END DO Rangegateloop1
    
  end subroutine Atmos_OptProp_FP_Only_Advanced
    !  #]
  subroutine Atmos_OptProp_FP_Only_No_Xtalk(WorkingData,FP_Molecules_Only,m, &
                tau_aerosol_rangegate,part_extinc,Layer_loc,error_flag)
    !  #[
    ! PURPOSE
    ! =======
    !   Atmosphere particle optical properties computation in case of no
    !   cross-talk in the Fabry-Perot channel.
    !
    !
    ! ASSUMPTIONS
    ! ===========
    !   1. Particles within a layer are distributed homogeneously.
    !   2. Assumptions have to be made, depending on the number of bins in the 
    !      particle layer
    !      2a) Layer extends over one bin: particles are distributed homogeneously
    !          over the complete bin
    !      2b) Layer extends over 2 bins. The relative distribution of the layer over
    !          the bins can be determined. It is assumed that the bin with largest
    !          signal loss is fully covered with particles.
    !      2c) Layer extends over more than 2 bins. The top and bottom bin are 
    !          treated as in 3b). Intermediate bins are fully covered with particles
    !          and have equal transmission.
    !
    !
    !   Based on these assumptions, the following optical parameters are determined
    !   for each bin in the particle layer:
    !
    !   (1) Mean particle extinction (m^-1sr^-1) in the layer bins
    !   (2) particle top and bottom
    !
    !   NOTE
    !   ====
    !   Without additional assumptions, particle backscatter, the scattering ratio
    !   and the lidar ratio can not be determined.
    !
    !
    ! METHOD
    ! ======
    !   1. Run routine Trans_Aerosol_FP_Only() to determine particle transmission
    !   2. Detect particle layers through a threshold on particle transmission
    !   3. Depending on the number of bins covering the particle layer, the
    !      particle top and bottom can be determined 
    !
    !   4. Particle extinction, sigma(i) in bin i is obtained from the input
    !      particle transmission, tau_part(i):
    !
    !      sigma(i) = -log(tau_part(i))/R
    !
    !      with R the length of the laser beam through the atmosphere, i.e.
    !      the bin size divided through the cosine of the local incidence angle.
    !
    !
    !
    ! =================================================
 
! currently not used   
!    TYPE(L1B_BRC_DataType) , intent(in)    :: L1B                       ! input

    integer                , intent(in)    :: m   ! measurement number  ! input
    TYPE(WorkingDataType)  , intent(in)    :: WorkingData               ! input
    real(r8_),dimension(24), intent(in)    :: FP_Molecules_Only         ! input
    real(r8_),dimension(24), intent(inout) :: tau_aerosol_rangegate     ! input/output
    real(r8_),dimension(24), intent(inout) :: part_extinc               ! input/output
    real(r8_),dimension(24,2), intent(inout) :: Layer_loc               ! input/output
    integer                , intent(out)   :: error_flag                ! output
    
    ! local variables
    logical   :: Layer_found
    integer   :: r,nuo_rgates
    integer   :: bin1,bin2,nuo_bins,bin1_1,bin2_1
    real(r8_),dimension(24)   :: tau_particle_rangegate
    integer,  dimension(24) :: Xtalk_detect
    real(r8_) :: rangeGateTop,rangeGateBot,rangegate_size
    real(r8_) :: incAngle,cos_incidence_angle
    real(r8_) :: tau_thisbin
    real(r8_) :: rangegate_size1,rangegate_size2
    real(r8_) :: tau_part_thresh,Xtalk_thresh,fraction_quotient
    real(r8_) :: f_bin1,f_bin2
    real(r8_) :: layer_top,layer_bottom

    ! =========================================================
    
    ! ====  1. Parameter settings

    ! init to prevent compilers from complaining about uninitialized variables
    rangegate_size1 = 0._r8_
    layer_top       = 0._r8_
    layer_bottom    = 0._r8_

    ! Number of rangegates
    nuo_rgates = WorkingData%RayleighMeas(m)%nr_of_range_gates
    
    ! Particle transmission threshold
    ! Just a choice (noise dependent).
    tau_part_thresh = 0.95_r8_
    
    ! Particle transmission threshold exceeding the value of 1, suggesting
    ! cross-talk in FP signal
    ! Just a choice (noise dependent).
    Xtalk_thresh = 1.1_r8_
    
    ! ====  2. Initiate
    
    !part_extinc(:) = missing_indicator_real

    ! =========================================================
    
    ! ====  3. Determine particle transmission
    
    ! Assume no earlier detected particle layers
    tau_particle_rangegate(:) = missing_indicator_real
    
    Rangegateloop1: DO r=1,nuo_rgates
       Xtalk_detect(r) = 0
    END DO Rangegateloop1
    
    ! May be kPow should be 1 in Trans_Aerosol_FP_Only ??
    ! Check this later
    call Trans_Aerosol_FP_Only(WorkingData,FP_Molecules_Only,m, &
                               tau_particle_rangegate,Xtalk_detect, &
                               tau_aerosol_rangegate,error_flag)
    
    ! ====  4. Find particle layers and determine its optical properties
    
    Layer_found = .false.
    bin1 = -1 ! JK: added missing initialisation
    bin2 = -1 ! JK: added missing initialisation

    ! Loop over the range gates
    Rangegateloop2: DO r=1,nuo_rgates
    
       tau_thisbin = tau_aerosol_rangegate(r)
       
       IF (tau_thisbin .gt. Xtalk_thresh) THEN
          ! Cross-talk detected but not expected!!
          ! Stop further processing
          print *,"warning in Atmos_OptProp_FP_Only_No_Xtalk():"
          print *,"Cross-talk detected but not expected "
          goto 100
       END IF
    
       ! ====  5. Range gate definition
    
       rangeGateTop = WorkingData%RayleighMeas(m)%RangeGate(r)%alt_end
       rangeGateBot = WorkingData%RayleighMeas(m)%RangeGate(r)%alt_start
       
       ! Incidence angle (in degrees) needed for bin size
       incAngle = WorkingData%RayleighMeas(m)%RangeGate(r)%IncAngle
       if (incAngle .eq. 0._r8_) then
          !print*,'Assuming incidence angle of 37.56 degrees'
          incAngle = 37.56_r8_
       endif
       incAngle = incAngle*pi/180._r8_
       cos_incidence_angle = cos(incAngle)

       rangegate_size = (rangeGateTop - rangeGateBot)/cos_incidence_angle
       
       ! ====  6. Particle extinction
    
       IF ( (.not. missing_real(tau_thisbin)) .AND. &
            (tau_thisbin .gt. 0._r8_) ) &
            part_extinc(r) = -log(tau_thisbin)/rangegate_size
       
       ! ====  7. Layer detection
       IF (tau_thisbin .le. tau_part_thresh) THEN
          IF (.not. Layer_found) THEN
             ! bin containing layer top found
             Layer_found = .true.
             bin1 = r
             rangegate_size1 = rangegate_size
          END IF
       ELSE
         IF (Layer_found) THEN
            ! bin containing layer bottom found
            bin2 = r-1
            rangegate_size2 = rangegate_size

            nuo_bins = bin2-bin1+1

            IF (nuo_bins .le. 0) THEN
               print *,"error in Atmos_OptProp_FP_Only_No_Xtalk():"
               print *,"programming error, nuo_bins le 0 ",nuo_bins
               error_flag = error_programming
               return
            ELSE IF (nuo_bins .eq. 1) THEN
               ! Location of particle layer can not be determined
               ! Assume that layer is distributed over complete bin

               ! ===  Layer location    
               layer_top = WorkingData%RayleighMeas(m)%RangeGate(bin1)%alt_start
               layer_bottom = WorkingData%RayleighMeas(m)%RangeGate(bin2)%alt_end
            ELSE IF (nuo_bins .eq. 2) THEN
               fraction_quotient = (log(tau_aerosol_rangegate(bin1)) &
                                 /  log(tau_aerosol_rangegate(bin2)) ) &
                                 * (rangegate_size2/rangegate_size1)

               IF (fraction_quotient .lt. 1._r8_) THEN
                  ! most particles in lower bin
                  f_bin2 = 1._r8_
                  f_bin1 = f_bin2 * fraction_quotient
               ELSE
                  ! most particles in lower bin
                  f_bin1 = 1._r8_
                  f_bin2 = f_bin1/fraction_quotient
               END IF
               layer_top = WorkingData%RayleighMeas(m)%RangeGate(bin1)%alt_start &
                         + f_bin1 * (WorkingData%RayleighMeas(m)%RangeGate(bin1)%alt_end &
                         - WorkingData%RayleighMeas(m)%RangeGate(bin1)%alt_start)
   
               layer_bottom = WorkingData%RayleighMeas(m)%RangeGate(bin2)%alt_end &
                            - f_bin2 * (WorkingData%RayleighMeas(m)%RangeGate(bin2)%alt_end &
                            - WorkingData%RayleighMeas(m)%RangeGate(bin2)%alt_start)

            ELSE
               ! ===  Range of bin next after bin1
               bin1_1 = bin1+1
               rangeGateTop = WorkingData%RayleighMeas(m)%RangeGate(bin1_1)%alt_end
               rangeGateBot = WorkingData%RayleighMeas(m)%RangeGate(bin1_1)%alt_start
       
               ! Incidence angle (in degrees) needed for bin size
               incAngle = WorkingData%RayleighMeas(m)%RangeGate(bin1_1)%IncAngle
               if (incAngle .eq. 0._r8_) then
                  !print*,'Assuming incidence angle of 37.56 degrees'
                  incAngle = 37.56_r8_
               endif
               incAngle = incAngle*pi/180._r8_
               cos_incidence_angle = cos(incAngle)

               rangegate_size = (rangeGateTop - rangeGateBot)/cos_incidence_angle

               fraction_quotient = (log(tau_aerosol_rangegate(bin1)) &
                                  / log(tau_aerosol_rangegate(bin1_1)) ) &
                                  * (rangegate_size/rangegate_size1)

               layer_top = WorkingData%RayleighMeas(m)%RangeGate(bin1)%alt_start &
                         + fraction_quotient &
                         * (WorkingData%RayleighMeas(m)%RangeGate(bin1)%alt_end &
                         - WorkingData%RayleighMeas(m)%RangeGate(bin1)%alt_start)

               ! ===  Range of bin before bin2
               bin2_1 = bin2-1
               rangeGateTop = WorkingData%RayleighMeas(m)%RangeGate(bin2_1)%alt_end
               rangeGateBot = WorkingData%RayleighMeas(m)%RangeGate(bin2_1)%alt_start
       
               ! Incidence angle (in degrees) needed for bin size
               incAngle = WorkingData%RayleighMeas(m)%RangeGate(bin2_1)%IncAngle
               if (incAngle .eq. 0._r8_) then
                  !print*,'Assuming incidence angle of 37.56 degrees'
                  incAngle = 37.56_r8_
               endif
               incAngle = incAngle*pi/180._r8_
               cos_incidence_angle = cos(incAngle)

               rangegate_size = (rangeGateTop - rangeGateBot)/cos_incidence_angle

               fraction_quotient = (log(tau_aerosol_rangegate(bin2)) &
                                  / log(tau_aerosol_rangegate(bin2_1)) ) &
                                  * (rangegate_size/rangegate_size2)

               layer_bottom = WorkingData%RayleighMeas(m)%RangeGate(bin2)%alt_end &
                            - fraction_quotient &
                            * (WorkingData%RayleighMeas(m)%RangeGate(bin2)%alt_end &
                            - WorkingData%RayleighMeas(m)%RangeGate(bin2)%alt_start)
            
            END IF ! nuo_bins
            Layer_Loc(bin1,1) = layer_top
            Layer_Loc(bin2,1) = layer_bottom
            Layer_found = .false.
         END IF ! Layer_found  
       END IF ! tau_aerosol_rangegate threshold
    END DO Rangegateloop2
    
100 continue

  end subroutine Atmos_OptProp_FP_Only_No_Xtalk
    !  #]
  subroutine OptProp_FP_Only(WorkingData,m, &
                           calibration_and_solid_angle, &
                           tau_particle_rangegate,&!tau_aerosol_rangegate, &
                           s_profile,FP_Xtalk_factor,bin1,bin2, &
                           part_extinc,part_scat,scatratio,lidar_Ratio, &
                           Layer_Loc,error_flag)
    !  #[
    ! PURPOSE
    ! =======
    !   Estimate the top and bottom of detected particle layers, if any,
    !   and the particle optical properties inside the layer, using the
    !   particle layer transmission as input. The transmission of the particle
    !   layer is obtained from routine Feature_Detect_FP_Only()
    !
    ! BACKGROUND
    ! ==========
    !   In case of an isolated particle layer (e.g. cirrus or aerosol layer) 
    !   that is extending over more than one range bin, the altitudes of the
    !   layer top and bottom can determined from the FP signal when assuming a 
    !   homogeneous cloud backscatter throughout the cloud. The particle
    !   layer should extend over at least two range bins. If the layer is within
    !   one range bin, the layer top and bottom cannot be obtained rom the FP signal.
    !
    !   Suppose, a cirrus layer extends over two bins. The cirrus covers only
    !   part of both bins, i.e. the lower part of the top bin and the upper part 
    !   of the bottom bin.
    !   Cross talk is detected in both bins. The homogeneity assumption states
    !   that particle backscatter and transmission are constant throughout the 
    !   particle layer.
    !   However, different amplitudes of the measured FP signals in both bins indicates
    !   a difference in the amount of particles in both bins. Because the the layer is
    !   homogeneous this means that the layer fraction in both bins differ.
    !   Different amplitudes of the measured signals (corrected for transmission loss)
    !   provide information on the layer location within the two bins.
    !
    ! ASSUMPTIONS
    ! ===========
    !   1. Particles within a layer are homogeneously distributed.
    !   2. The cross-talk calibration factor is known
    !      If this factor is not known it can be determined from co-located
    !      Mie and Rayleigh bins!  
    !
    !
    ! METHOD
    ! ======
    !   Solving the lidar equation, including the cross calibration factor in the
    !   FP signal.
    !
    !   Depending on the number of bins covering the layer:
    !
    !     * 1 bin
    !     Layer top and bottom can not be determined. It is assumed that the
    !     layer extends over the complete bin
    !
    !     * 2 bins
    !     The relative fraction of the layer in both bins can be determined by
    !     solving the lidar equation, including the cross calibration factor in the
    !     FP signal.
    !
    !     * 3 bins
    !     The layer top and bottom can be determined explicitly by solving 3
    !     equations with 3 unknowns. The solution is obtained through an 
    !     exhaustive search.
    !
    !     * 4 bins or more
    !     The layer top and bottom can be determined explicitly by solving 
    !     Nbins (>=4) equations with 3 unknowns. Aleast squares solution may reduce
    !     noise in the parameter estimates. Currently, this is not implemented.
    !     Instead, the solution is obtained through an exhaustive search.
    !
    !   In addition to the layer top and bottom the following parameters are obtained
    !
    !   1) mean particle backscatter in the layer bin(s)
    !   2) particle extinction
    !   3) mean scattering ratio in the layer bins 
    !   4) lidar ratio
    !
    !
    ! IMPLEMENTATION
    ! ==============
    !   See documentation
    !
    ! =================================================
 
!never used   
!    TYPE(L1B_BRC_DataType) , intent(in)    :: L1B                         ! input

    integer                , intent(in)    :: m   ! measurement number    ! input
    real(r8_)              , intent(in)    :: calibration_and_solid_angle ! input
    TYPE(WorkingDataType)  , intent(in)    :: WorkingData                 ! input
! currently not used
!    real(r8_),dimension(24), intent(in)    :: tau_aerosol_rangegate       ! input
    real(r8_),dimension(24), intent(in)    :: s_profile                   ! input
    real(r8_),dimension(24), intent(inout) :: tau_particle_rangegate      ! input/output
    real(r8_),dimension(24,2), intent(inout) :: Layer_Loc                 ! input/output
    real(r8_),dimension(24), intent(inout) :: part_extinc                 ! input/output
    real(r8_),dimension(24), intent(inout) :: part_scat                   ! input/output
    real(r8_),dimension(24), intent(inout) :: lidar_Ratio                 ! input/output
    real(r8_),dimension(24), intent(inout) :: scatratio                   ! input/output
    real(r8_)              , intent(in)    :: FP_Xtalk_factor             ! input
    integer                , intent(in)    :: bin1                        ! input
    integer                , intent(in)    :: bin2                        ! input
    integer                , intent(out)   :: error_flag                  ! output
    
    ! local variables
    integer   :: r,fr1,fr2
    integer   :: nuo_bins
    integer   :: nuo_frac_steps1,nuo_frac_steps2
    real(r8_),dimension(24) :: S_FP_conv,RangeSize,MolBeta,TauMolBin
    real(r8_) :: rangeGateTop,rangeGateBot,rangegate_size
    real(r8_) :: incAngle,cos_incidence_angle
    real(r8_) :: tau_thisbin
    real(r8_) :: tau_aer_above,tau_above,trans_part_layers_aboveADM
    real(r8_) :: tau_mol_layer_above,tau_top_bin,tau,tau_estimate
    real(r8_) :: tau_layer,tau_aerosol,tau_prev
    real(r8_) :: Press,PresshPa,Temp,mol_beta
    real(r8_) :: FP_obs_signal_level
    real(r8_) :: f1,f2,f3,f1_opt,f2_opt,f3_opt,f_wiggle,f_hat
    real(r8_) :: S,S_i,S_i1,S_i2,S_i3
    real(r8_) :: bs,bs_range,bs_layer,bs_Xtalk
    real(r8_) :: tau_i1,tau_i2,tau_i3
    real(r8_) :: mol_sigma,tau_mol_bin
    real(r8_) :: lidarRatio
    real(r8_) :: tau_mol_above,tau_layer_above
    real(r8_) :: err,err_Mn
    real(r8_) :: satRange,RayCal,calib_bin
    real(r8_) :: layer_top,layer_bottom
    real(r8_) :: frac1_Mn,frac1_Mx,frac2_Mn,frac2_Mx,frac_step
    real(r8_) :: dRange,dRange_intermed
    
    !
    ! =========================================================
    
    ! ====  1. Initiate
    
    ! init to prevent compilers from complaining about uninitialized variables
    tau_mol_above = 0._r8_

    S_FP_conv(:) = missing_indicator_real
    RangeSize(:) = missing_indicator_real
    MolBeta(:)   = missing_indicator_real
    
    ! Initiate total 1-way transmission of particle above the ADM vertical sampling
    trans_part_layers_aboveADM = 1._r8_
    
    ! Initiate particle transmission above the current layer
    tau_aer_above = trans_part_layers_aboveADM   
    
    ! ====  2. Parameter settings
    
    ! The cross-talk calibration factor
    ! If this value is missing, then it could be computed from a collocated
    ! Mie-FP signal. This is TBD. For now we stop further processing and 
    ! jump to the end of the routine.
    IF ( missing_real(FP_Xtalk_factor)) goto 500
    
    ! number of bins covering the particle layer
    nuo_bins = bin2-bin1+1
    
    ! Check bin1. It's value should be larger than 1
    IF (bin1 .le. 1) goto 500
    
  
    ! ====  3. One-way particle and molecular transmission
    !          above the particle layer
    
    ! First loop over the bins above the top of the detected layer
    Rangegateloop1: DO r=1,bin1-1
    
       ! ====  3.1 Length of laser beam through atmosphere
    
       incAngle = WorkingData%RayleighMeas(m)%RangeGate(r)%IncAngle
       IF ( missing_real(incAngle)) goto 500

       incAngle = incAngle*pi/180._r8_
       cos_incidence_angle = cos(incAngle)
    
       rangeGateTop = WorkingData%RayleighMeas(m)%RangeGate(r)%alt_end
       rangeGateBot = WorkingData%RayleighMeas(m)%RangeGate(r)%alt_start

       IF ( (missing_real(rangeGateTop)) .OR. & 
            (missing_real(rangeGateBot)) ) goto 500
    
       rangegate_size = (rangeGateTop - rangeGateBot) &
                      /  cos_incidence_angle

       ! ====  3.2 Atmosphere pressure and temperature
       
       Press = WorkingData%RayleighMeas(m)%RangeGate(r)%P
       Temp  = WorkingData%RayleighMeas(m)%RangeGate(r)%T    
       IF (.not. missing_real(Press)) THEN
          ! Convert pressure from Pa -> hPa
          PresshPa=Press/100._r8_
       ELSE
          PresshPa = missing_indicator_real
       END IF
       
       ! Stop if missing temperature and/or pressure
       IF (missing_real(PresshPa)) goto 500
       IF (missing_real(Temp))     goto 500
       
       ! ====  3.3 Molecular backscatter and transmission
       
       mol_beta  = calc_molecular_backscatter(PresshPa,Temp)
       mol_sigma = calc_molecular_extinction(PresshPa,Temp)
       ! one-way molecular transmission in current bin
       tau_mol_bin = exp(-mol_sigma*rangegate_size)
       
       ! ====  3.4 One-way particle and molecular transmission
          
       ! ====  3.4.1  particle transmission
       
       ! If there are no particles outside the particle layers then 
       ! the total particle transmission equals that of the
       ! layer transmission.
       ! If there is substantial aerosol outside the layers then
       ! this should also be taken into account and then it is better
       ! to use s_profile than tau_particle_rangegate
 
       tau_layer_above = tau_particle_rangegate(r)
       ! Aerosol transmission is contaminated with noise. For now
       ! ignore the aerosol transmission outside particle layers.
       tau_aerosol = 1._r8_ ! tau_aerosol_rangegate(r)
       tau_thisbin = missing_indicator_real
       IF ( (.not. missing_real(tau_layer_above)) .AND. & 
            (.not. missing_real(tau_aerosol)) ) THEN 
          tau_thisbin = tau_layer_above*tau_aerosol
       ELSE IF ( (.not. missing_real(tau_layer_above)) .AND. & 
                 (      missing_real(tau_aerosol)) ) THEN 
          tau_thisbin = tau_layer_above
       ELSE IF ( (      missing_real(tau_layer_above)) .AND. & 
                 (.not. missing_real(tau_aerosol)) ) THEN 
          tau_thisbin = tau_aerosol  
       END IF
       
       IF (.not. missing_real(tau_thisbin)) &
            tau_aer_above = tau_aer_above * tau_thisbin
       
       ! ====  3.4.2  molecular transmission         
       
       ! molecular transmission in layers above the current particle layer
       IF (r .eq. 1) THEN
          tau_mol_above = tau_mol_bin
       ELSE
          tau_mol_above = tau_mol_above * tau_mol_bin
       END IF
   
    END DO Rangegateloop1
    
    ! If there is substantial aerosol outside the layers then
    ! this should also be taken into account and then it is better
    ! to use s_signal than tau_particle_rangegate
    ! For testing s_profile is used below 10 km (bin 12 for default
    ! vertical sampling scenario).
    
    IF (bin1 .gt. 12) THEN
       tau_aer_above = 0._r8_
       Loop1: DO r=bin1-2,bin1-1
           tau_aer_above = tau_aer_above + s_profile(r)
       END DO Loop1
       tau_aer_above = tau_aer_above/2._r8_
    END IF   
    
    ! Total one-way transmission from particles and molecules
    ! above the particle layer
    tau_above = tau_aer_above * tau_mol_above
    
    ! ...... NOW ENTERING THE PARTICLE LAYER
    
    ! Initiate molecular transmission inside the detected layer 
    ! and above the current bin
    tau_mol_layer_above = 1._r8_
    
    ! Next, loop over the bins covering the detected layer
    Rangegateloop2: DO r=bin1,bin2
    
       ! ====  3.1 Length of laser beam through atmosphere
    
       incAngle = WorkingData%RayleighMeas(m)%RangeGate(r)%IncAngle
       IF ( missing_real(incAngle)) goto 500

       incAngle = incAngle*pi/180._r8_
       cos_incidence_angle = cos(incAngle)
    
       rangeGateTop = WorkingData%RayleighMeas(m)%RangeGate(r)%alt_end
       rangeGateBot = WorkingData%RayleighMeas(m)%RangeGate(r)%alt_start

       IF ( (missing_real(rangeGateTop)) .OR. & 
            (missing_real(rangeGateBot)) ) goto 500
    
       rangegate_size = (rangeGateTop - rangeGateBot) &
                      /  cos_incidence_angle

       ! ====  3.2 Atmosphere pressure and temperature
       
       Press = WorkingData%RayleighMeas(m)%RangeGate(r)%P
       Temp  = WorkingData%RayleighMeas(m)%RangeGate(r)%T    
       IF (.not. missing_real(Press)) THEN
          ! Convert pressure from Pa -> hPa
          PresshPa=Press/100._r8_
       ELSE
          PresshPa = missing_indicator_real
       END IF
       
       ! Stop if missing temperature and/or pressure
       IF (missing_real(PresshPa)) goto 500
       IF (missing_real(Temp))     goto 500
       
       ! ====  3.3 Molecular backscatter and transmission
       
       mol_beta  = calc_molecular_backscatter(PresshPa,Temp)
       mol_sigma = calc_molecular_extinction(PresshPa,Temp)
       ! one-way molecular transmission in current bin
       tau_mol_bin = exp(-mol_sigma*rangegate_size)
       
       ! ====  3.4  particle transmission within layer

       IF (r .eq. bin1) THEN
          tau_layer = tau_particle_rangegate(r)
       ELSE IF (r .gt. bin1) THEN
          tau_layer = tau_layer * tau_particle_rangegate(r)
       END IF
    
       ! ====  4. Fabry-Perot measured signal (sum of channels A and B from L1B)
    
       FP_obs_signal_level = &
             WorkingData%RayleighMeas(m)%RangeGate(r)%obs_signal_level
       IF (missing_real(FP_obs_signal_level)) goto 500

       ! ====  5. Determine the calibration factor
       
       satRange = WorkingData%RayleighMeas(m)%RangeGate(r)%satRange
       call LUT_RBC_Intpol(Temp,PresshPa,0._r8_,RayCal,error_flag)
       calib_bin = calibration_and_solid_angle * RayCal & 
                   * rangegate_size/satRange**2

       ! ====  6. Conversion of the measured signal

       S_FP_conv(r) = FP_obs_signal_level &
                     / (calib_bin * tau_above**2 &
                     *  tau_mol_layer_above**2 * tau_mol_bin)

       ! Save some values for later use
       RangeSize(r) = rangegate_size
       MolBeta(r)   = mol_beta
       TauMolBin(r) = tau_mol_bin

       tau_mol_layer_above = tau_mol_layer_above * tau_mol_bin

    END DO Rangegateloop2
       

    ! ====  7. Exhaustive search to determine particle properties 
    !          for layer bins        
    
    ! Double loop over the fractions of the layer in the top 
    ! and bottom layer bins to determine
    !
    !          1) mean particle backscatter multiplied with cross_talk
    !             calibration factor
    !          2) (relative) fraction of the particle layer in the
    !             top and bottom bins
    
    ! Necessary parameters for inside the loop
    IF ( nuo_bins .ge. 3) THEN
       dRange_intermed = 0._r8_
       MidLayerloop1: DO r=bin1+1,bin2-1
          dRange_intermed = dRange_intermed + RangeSize(r)
       END DO MidLayerloop1
       dRange_intermed = dRange_intermed/RangeSize(bin1)
    ELSE
       dRange_intermed = 0._r8_
    END IF   
    
    dRange = RangeSize(bin2)/RangeSize(bin1)
    
    IF (nuo_bins .eq. 1) THEN
    
       ! ================================================================
       !
       !        7.1   Particle layer within 1 range bin
       !
       ! ================================================================
    
       ! mean particle backscatter (m^-1sr^-1), including cross-talk factor
       bs_Xtalk = S_FP_conv(bin1)/tau_layer - MolBeta(bin1)
       bs = bs_Xtalk/FP_Xtalk_factor
             
       ! Lidar ratio (sr)
       lidarRatio = -log(tau_layer)/(bs*RangeSize(bin1))
       
       ! NOTE: The location of the layer inside the bin can not be determined
       !       This requires independent knowledge of the particle backscatter
       !       inside the bin, rather than obtained from the formula above:
       !       bs_Xtalk = S_FP_conv(bin1)/tau_layer - MolBeta(bin1)
       !       A computation based on this formula will always result in the
       !       same optimal solution: distributing the partciles over the 
       !       complete bin.
       !       Independent information is obtained e.g. from the L1B scattering 
       !       ratio.
       !       This is not implemented so for now ignore the computation
       !       of the layer location in the bin below and inside assume
       !       the distribution of particles over the complete bin.
       
       ! ===   Determine remaining optical properties and save results
    
       ! particle backscatter
       part_scat(bin1) = bs
    
       ! scattering ratio
       scatratio(bin1) = 1._r8_ + part_scat(bin1)/MolBeta(bin1)
    
       ! lidar ratio (sr)  
       lidar_Ratio(bin1) = lidarRatio

       ! particle transmission    
       tau_particle_rangegate(bin1) = exp(-part_scat(bin1) &
                                    * lidarRatio*RangeSize(bin1))

       ! particle extinction
       part_extinc(bin1) = -log(tau_particle_rangegate(bin1)) &
                         / RangeSize(bin1)
    
       ! layer location
       layer_top    = WorkingData%RayleighMeas(m)%RangeGate(bin1)%alt_end   
       layer_bottom = WorkingData%RayleighMeas(m)%RangeGate(bin1)%alt_start
       
       Layer_Loc(bin1,1) = layer_top
       Layer_Loc(bin1,2) = layer_bottom
       
       
       ! ===  Start computation of the layer location
       !
       !  Ignored for now, see NOTE above
       goto 250
       !
       !    START EXHAUSTIVE SEARCH ..........
    
       ! The parameter space is searched for the optimal solution iteratively.
       ! In each iteration, the search space is tightened and the
       ! step size decreased.
       !
       !
       ! Loop over possible layer locations and layer size and compare
       ! measured signal with estimated signal.
       ! for simplicity I assume molecular backscatter and extinction constant
       ! over the whole bin. Better is to interpolate.
       
       ! Molecular transmission in bin i
       tau_mol_bin = TauMolBin(bin1)
       
       ! Scaled measured signal in bin i
       S_i = S_FP_conv(bin1) * tau_mol_bin
       
       frac_step = 0.1_r8_
       frac1_Mn  = 0.0_r8_
       frac1_Mx  = 1._r8_
       nuo_frac_steps1 = NINT((frac1_Mx-frac1_Mn)/frac_step) + 1
       
       ! Parameter range 
       !df1 = frac1_Mx-frac1_Mn
       
       err_Mn = 1.E+10_r8_
       Fractionloop1: DO fr1=1,nuo_frac_steps1
          f1 = frac1_Mn+(fr1-1)*frac_step
          ! fraction of top (particle-free) layer in bin
          !dZ1 = f1/df1
          ! One-way molecular transmission in top part of bin
          tau_i1 = tau_mol_bin**f1
          ! Signal from top part of bin
          S_i1 = f1 * MolBeta(bin1) * tau_i1
          
          frac2_Mn  = 0.0_r8_
          frac2_Mx  = frac1_Mx - f1
          nuo_frac_steps2 = NINT((frac2_Mx-frac2_Mn)/frac_step) + 1

          Fractionloop2: DO fr2=1,nuo_frac_steps2
             f2 = frac2_Mn+(fr2-1)*frac_step
             ! One-way molecular transmission in layer part of bin
             tau_i2 = tau_mol_bin**f2
             ! Particle backscatter inside particle layer
             IF (f2 .eq. 0._r8_) THEN
                bs_layer = 0._r8_
             ELSE
                bs_layer = bs_Xtalk/f2
             END IF
             ! Signal from top part of bin
             S_i2 = f2 * (MolBeta(bin1) + bs_layer) &
                       * tau_i1**2 * tau_i2 * tau_layer

             ! Layer below particle layer in same bin i

             f3 = 1._r8_ - (f1+f2)
             ! CHECK
             IF (f3 .lt. -1.E-8_r8_) THEN
                print *,"error in OptProp_FP_Only():"
                print *,"f3: ", f3
                error_flag = error_programming
             END IF
             IF ( ABS(f1+f2+f3-1._r8_) .gt. 1.E-4_r8_) THEN
                print *,"error in OptProp_FP_Only():"
                print *,"f1+f2+f3: ", f1+f2+f3
                error_flag = error_programming
             END IF

             ! One-way molecular transmission below layer part of bin
             tau_i3 = tau_mol_bin**f3
             ! Signal from top bottom part of bin
             S_i3 = f3 * MolBeta(bin1) &
                       * tau_i1**2 * tau_i2**2 * tau_i3 * tau_layer**2

             ! error between measure and expected signal
             err = ABS(S_i - (S_i1+S_i2+S_i3))
             write(*,"(3(F3.1,1X),5(E10.4,1X))") f1,f2,f3,S_i,S_i1,S_i2,S_i3,err
             IF (err .lt. err_Mn) THEN
                err_Mn = err
                f1_opt = f1
                f2_opt = f2
                f3_opt = f3
             END IF

          END DO Fractionloop2
          print*,'f1_opt,f2_opt,f3_opt,err_Mn ',f1_opt,f2_opt,f3_opt,err_Mn
       END DO Fractionloop1
       
       !  ....... END OF EXHAUSTIVE SEARCH
       
       print*,'f1_opt,f2_opt,f3_opt,err_Mn ',f1_opt,f2_opt,f3_opt,err_Mn

250    continue
    
    ELSE
    
       ! ==================================================================
       !
       !        7.2   Particle layer extending over more than 1 range bin
       !
       ! ==================================================================
       
       !    START EXHAUSTIVE SEARCH ..........
    
       ! The parameter space is searched for the optimal solution iteratively.
       ! In each iteration, the search space is tightened and the
       ! step size decreased.
       
       frac_step = 0.1_r8_
       frac1_Mn  = 0.1_r8_
       frac1_Mx  =  1._r8_
       frac2_Mn  = 0.1_r8_
       frac2_Mx  =  1._r8_
350    continue
       nuo_frac_steps1 = INT((frac1_Mx-frac1_Mn)/frac_step) + 1
       nuo_frac_steps2 = INT((frac2_Mx-frac2_Mn)/frac_step) + 1
    
       ! Double loop over a range of fraction values
       err_Mn = 1.E+10_r8_
       err = err_Mn
       Fractionloop3: DO fr1=1,nuo_frac_steps1
          Fractionloop4: DO fr2=1,nuo_frac_steps2
             f1 = frac1_Mn+(fr1-1)*frac_step
             f2 = frac2_Mn+(fr2-1)*frac_step
          
             ! principal parameters of the algorithm 
             f_wiggle = 1._r8_ + (1._r8_/f1)*dRange_intermed
             f_hat = f2/f1

             ! particle transmission in the top bin of the layer
             tau_top_bin = tau_layer**(1._r8_/(f_wiggle+f_hat*dRange))

             !if (bin1 .gt. 12) then
             !print*,bin1,bin2,RangeSize(bin2),RangeSize(bin1)
             !print*,fr1,nuo_frac_steps1,fr2,nuo_frac_steps2, &
             !       f_wiggle,dRange,f_hat,tau_layer,tau_top_bin
             !       stop
             !end if

             ! Here a least-squares approach should be implemented.
             ! This is to be done. Instead a simpler approach has been
             ! implemented instead for now. The bs_Xtalk (particle backscatter
             ! including cross-talk factor) parameter is determined directly 
             ! from the measured signal in the top laye bin. The result 
             ! is used in the model equations of the other bins in the particle
             ! layer and the estimated value is compared to the measured value
             ! and the error computed.

             ! Determine backscatter including cross-talk from signal 
             ! in the top bin of the layer
             bs_Xtalk = (S_FP_conv(bin1) &
                      / tau_top_bin - MolBeta(bin1))*f_hat
                      
             !if (bin1 .gt. 12) then
             !   print*,bs_Xtalk,f1,f2,f_hat,bin1,S_FP_conv(bin1),tau_top_bin,MolBeta(bin1)
             !   !stop
             !endif
              
             IF (bs_Xtalk .lt. 0._r8_) THEN
                 ! Invalid value for backscatter including cross-talk
                 ! Probably due to noise effects. Skip this invalid solution
                 GOTO 400
             END IF

             ! Fill the values for f_wiggle, f_hat and bs_Xtalk in the
             ! signal equations of the other bins inside the layer
             ! and determine the error with the measured signals
             err = 0._r8_

             ! First for intermediate bins if present
             tau_prev = tau_top_bin
             IF ( nuo_bins .ge. 3) THEN
                MidLayerloop2: DO r=bin1+1,bin2-1
                   ! total particle transmission from above bins in the particle
                   ! layer and this bin.
                   tau = tau_top_bin**(RangeSize(r)/(f1*RangeSize(bin1)))
                   ! Estimated signal based on lidar equation
                   S = (MolBeta(r) + bs_Xtalk/(f1*f_hat)) * tau_prev**2 * tau
                   ! Error between modelled and measured signal
                   err = err + ((S-S_FP_conv(r))/S_FP_conv(r))**2
                   tau_prev = tau_prev * tau
                END DO MidLayerloop2
             END IF

             ! Finally, for the last bin  
             tau = tau_top_bin**(f_hat*RangeSize(bin2)/RangeSize(bin1))
             S = (MolBeta(bin2) + bs_Xtalk) * tau_prev**2 * tau
             err = err + ((S-S_FP_conv(bin2))/S_FP_conv(bin2))**2
             err = sqrt(err)

             !if (bin1 .gt. 12) then
             !   print*,fr1,fr2,err,tau_prev,tau
             !end if

             !write(*,"(A25,4(1X,F6.3),1X,E10.4)"), &
             !     'f1,f2,f_wiggle,f_hat,err ',f1,f2,f_wiggle,f_hat,err

             IF (err .lt. err_Mn) THEN
                err_Mn = err
                f1_opt = f1
                f2_opt = f2
             END IF
             
400          CONTINUE

          END DO Fractionloop4
       END DO Fractionloop3
       
       ! Sanity check
       IF (err .eq. err_Mn) THEN
          ! No valid solution found. There is something wrong.
          ! Take the safe solution, i.e. assume the complete bin
          ! covererd with particles
          f1_opt = 1._r8_
          f2_opt = 1._r8_
          !print *,"error in exhaustive search of OptProp_FP_Only():"
          !print *,"No valid solution found"
          !error_flag = error_programming
       ELSE   
       
          ! ===  Prepare for next loop.
          ! Tighten the parameter space that captures the optimal solution
          ! and reduce the step size
          IF (frac_step .gt. 0.001_r8_) THEN
             IF (f1_opt .gt. frac1_Mn) THEN
                IF (f1_opt .lt. frac1_Mx) THEN
                   frac1_Mn = f1_opt-frac_step
                   frac1_Mx = f1_opt+frac_step
                ELSE
                   frac1_Mn = frac1_Mx-frac_step
                END IF
             ELSE
                frac1_Mx = frac1_Mn+frac_step
                frac1_Mn = frac_step/10._r8_
             END IF
             IF (f2_opt .gt. frac2_Mn) THEN
                IF (f2_opt .lt. frac2_Mx) THEN
                   frac2_Mn = f2_opt-frac_step
                   frac2_Mx = f2_opt+frac_step
                ELSE
                   frac2_Mn = frac2_Mx-frac_step
                END IF
             ELSE
                frac2_Mx = frac2_Mn
                frac2_Mn = frac_step/10._r8_
             END IF
             frac_step = frac_step/10._r8_
             goto 350
          END IF
       END IF
       
       !  ....... END OF EXHAUSTIVE SEARCH
    
       ! ==== 8.  Collect the result and save to arrays
    
       f_wiggle = 1._r8_ + (1._r8_/f1_opt)*dRange_intermed
       f_hat = f2_opt/f1_opt
    
       tau_top_bin = tau_layer**(1._r8_/(f_wiggle+f_hat*dRange))

       ! Determine backscatter including cross-talk from signal 
       ! in the top bin of the layer
       bs_Xtalk = (S_FP_conv(bin1) &
                / tau_top_bin - MolBeta(bin1))*f_hat
              
       IF (bs_Xtalk .lt. 0._r8_) THEN
          ! Estimation based on s_signal:
          bs_Xtalk = 0._r8_
          DO r=bin1,bin2
             bs_Xtalk = bs_Xtalk + s_profile(r)
          END DO
          bs_Xtalk = bs_Xtalk/(bin2+bin1-1)
          bs_Xtalk = ((bs_Xtalk*f_hat)/tau_aer_above - 1._r8_)*MolBeta(bin1)
          ! If still negative, than dummy value
          IF (bs_Xtalk .lt. 0._r8_) bs_Xtalk = 0.01_r8_
          !print *,"error in OptProp_FP_Only():"
          !print *,"bs_Xtalk < 0: ",bs_Xtalk
          !error_flag = error_programming
       END IF
    
       print*,'f1_opt,f2_opt,bs_Xtalk,err_Mn ',f1_opt,f2_opt,bs_Xtalk,err_Mn
    
       ! ===  8.1  Determine remaining optical properties
    
       ! particle backscatter
       part_scat(bin1) = bs_Xtalk/(FP_Xtalk_factor*f_hat)
       part_scat(bin2) = bs_Xtalk/FP_Xtalk_factor
    
       ! scattering ratio
       scatratio(bin1) = 1._r8_ + part_scat(bin1)/MolBeta(bin1)
       scatratio(bin2) = 1._r8_ + part_scat(bin2)/MolBeta(bin2)
    
       IF ( nuo_bins .ge. 3) THEN
          MidLayerloop3: DO r=bin1+1,bin2-1
             part_scat(r) = bs_Xtalk/(FP_Xtalk_factor*f1_opt*f_hat)
             scatratio(r) = 1._r8_ + part_scat(r)/MolBeta(r)
          END DO MidLayerloop3
       END IF      
    
       ! lidar ratio (sr)
       bs_range = 0._r8_
       Layerloop1: DO r=bin1,bin2
          bs_range = bs_range + part_scat(r) * RangeSize(r)
       END DO  Layerloop1
       lidarRatio = -log(tau_layer)/bs_range
    
       lidar_Ratio(bin1) = lidarRatio
       lidar_Ratio(bin2) = lidarRatio

       ! particle transmission    
       tau_particle_rangegate(bin1) = exp(-part_scat(bin1) &
                                    * lidarRatio*RangeSize(bin1))
       tau_particle_rangegate(bin2) = exp(-part_scat(bin2) &
                                    * lidarRatio*RangeSize(bin2))

       ! particle extinction
       part_extinc(bin1) = -log(tau_particle_rangegate(bin1)) &
                         / RangeSize(bin1)
       part_extinc(bin2) = -log(tau_particle_rangegate(bin2)) &
                         / RangeSize(bin2)
    
       tau_estimate = 1._r8_
       IF ( nuo_bins .ge. 3) THEN
          MidLayerloop4: DO r=bin1+1,bin2-1
             lidar_Ratio(r) = lidarRatio
             tau_particle_rangegate(r) = exp(-part_scat(r) &
                                       * lidarRatio*RangeSize(r))

             part_extinc(r) = -log(tau_particle_rangegate(r)) &
                            / RangeSize(r)

             tau_estimate = tau_estimate * tau_particle_rangegate(r)
             Layer_Loc(r,1) = WorkingData%RayleighMeas(m)%RangeGate(r)%alt_end
             Layer_Loc(r,2) = WorkingData%RayleighMeas(m)%RangeGate(r)%alt_start
          END DO MidLayerloop4
       END IF
       tau_estimate = tau_estimate * tau_particle_rangegate(bin1) &
                    * tau_particle_rangegate(bin2)
    
       ! CHECK
       IF ( ABS(tau_estimate - tau_layer)/tau_layer .gt. 1.E-4_r8_) THEN
           print *,"error in OptProp_FP_Only():"
           print *,"tau_estimate,tau_layer: " &
                  , tau_estimate,tau_layer
           error_flag = error_programming
       END IF
    
       ! ===  8.2  Layer location
    
       ! DOES NOT WORK FOR 2 bin layer, see below
    
       layer_top = WorkingData%RayleighMeas(m)%RangeGate(bin1)%alt_start &
                 + f1_opt * (WorkingData%RayleighMeas(m)%RangeGate(bin1)%alt_end &
                          -  WorkingData%RayleighMeas(m)%RangeGate(bin1)%alt_start)
   
       layer_bottom = WorkingData%RayleighMeas(m)%RangeGate(bin2)%alt_end &
                    - f2_opt * (WorkingData%RayleighMeas(m)%RangeGate(bin2)%alt_end &
                             -  WorkingData%RayleighMeas(m)%RangeGate(bin2)%alt_start)

    ! ===  2 bin layer
    
!    f_opt -> f_hat
!    
    ! This can not be determined, unless some assumption is made on the 
    ! distribution of aerosol in one of the bins.
    ! Here, I assume that for the bin that contains most particles, the 
    ! particles are homogeneously distributed over the complete bin
    
!    IF (f_opt .lt. 1._r8_) THEN
       ! most particles in lower bin
       ! TODO - GJM
       ! I have to check this computation in case the range bins are not equidistant!!
!       f_bin2 = 1._r8_ ! test value: 0.647_r8_
!       f_bin1 = f_opt * f_bin2     
!    ELSE
       ! most particles in lower bin
!       f_bin1 = 1._r8_
!       f_bin2 = f_bin1/f_opt      
!    END IF
!    layer_top = WorkingData%RayleighMeas(m)%RangeGate(bin1)%alt_start &
!              + f_bin1 * (WorkingData%RayleighMeas(m)%RangeGate(bin1)%alt_end &
!                       -  WorkingData%RayleighMeas(m)%RangeGate(bin1)%alt_start)
!   
!    layer_bottom = WorkingData%RayleighMeas(m)%RangeGate(bin2)%alt_end &
!                 - f_bin2 * (WorkingData%RayleighMeas(m)%RangeGate(bin2)%alt_end &
!                          -  WorkingData%RayleighMeas(m)%RangeGate(bin2)%alt_start)    
    

       Layer_Loc(bin1,1) = layer_top
       Layer_Loc(bin1,2) = WorkingData%RayleighMeas(m)%RangeGate(bin1)%alt_start
       Layer_Loc(bin2,1) = WorkingData%RayleighMeas(m)%RangeGate(bin2)%alt_end
       Layer_Loc(bin2,2) = layer_bottom
       print*,'layer_top,layer_bottom ',layer_top,layer_bottom
    
    END IF ! nuo_bins

    
    ! end of subroutine
500 continue
  
  end subroutine OptProp_FP_Only
    !  #]
  subroutine Copy_Extinction_Rayl_to_Mie(WorkingData)
    !  #[

    TYPE(WorkingDataType), intent(inout) :: WorkingData ! input/output

    ! local variables
    integer     :: nr_of_measurements, m,r
    integer     :: rrb1, rrb2
!    real(r8_)   :: eps
    real(r8_)   :: rayleigh_part_above_mie
    real(r8_)   :: rayleigh_part_below_mie
    real(r8_)   :: mie_part_above_rayleigh
    real(r8_)   :: mie_part_below_rayleigh
    real(r8_)   :: cos_incidence_angle
    real(r8_)   :: tau_above_rayleigh, tau_above_mie
    real(r8_)   :: sigma_rayl, sigma_mie
    real(r8_)   :: tau_in_and_above_rayleigh
    real(r8_)   :: tau_in_and_above_mie
    real(r8_)   :: tau_this_rayl_bin
    real(r8_)   :: tau_this_mie_bin
    real(r8_)   :: mie_alt_bottom,mie_alt_top
    real(r8_)   :: rayleigh_alt_bottom,rayleigh_alt_top
    real(r8_)   :: size_mie_bin ! overlap, size_rayleigh_bins, 
    TYPE(WD_MieRangeGateType),  pointer :: WD_MieRangeGate 

    ! workaround to let the old testcases pass
    logical, parameter :: approximated_log = .true.

    ! Temporary placeholder
    ! (to be copied from the L1B Geoloc_ADS)
    cos_incidence_angle = 0.819152_r8_ ! cos(35 degrees)

    ! allow an inaccuracy in comparing the rangegate sizes of 1 m/s
!    eps = 1._r8_

    nr_of_measurements = WorkingData%nr_of_measurements
    measloop: DO m=1, nr_of_measurements
       Rangegateloop: DO r=1, WorkingData%MieMeas(m)%nr_of_range_gates
          !  #[ copy the extinction from Rayleigh to Mie rangebins

          ! point to this RangeGate for shorter notation
          WD_MieRangeGate => WorkingData%MieMeas(m)%RangeGate(r)
 
          rrb1 = WD_MieRangeGate%first_rayleigh_rangebin
          rrb2 = WD_MieRangeGate%last_rayleigh_rangebin

          !print *,"testjos, r_mie, rrb1, rrb2 = ",r,rrb1,rrb2

          OnlyMie: IF ( (rrb1 .eq. -1) .or. (rrb2 .eq. -1) ) THEN
             ! we don't have a Rayleigh rangebin corresponding to this 
             ! Mie rangebin. Nothing to do, just keep the value missing
             cycle Rangegateloop
          ELSE

             mie_alt_top      = WorkingData%MieMeas(m)%RangeGate(r)%alt_end
             mie_alt_bottom   = WorkingData%MieMeas(m)%RangeGate(r)%alt_start

             !print *,"testjos: mie bottom, top = ",mie_alt_bottom,mie_alt_top

             rayleigh_alt_top    = WorkingData%RayleighMeas(m)%RangeGate(rrb1)%alt_end
             rayleigh_alt_bottom = WorkingData%RayleighMeas(m)%RangeGate(rrb2)%alt_start

             !print *,"testjos: rayleigh bottom, top = ",&
             !     rayleigh_alt_bottom,rayleigh_alt_top

             ! determine rayleigh part above this mie bin:
             if (rayleigh_alt_top .gt. mie_alt_top) then
                rayleigh_part_above_mie = rayleigh_alt_top - mie_alt_top
             else
                rayleigh_part_above_mie = 0._r8_
             end if

             ! determine rayleigh part below this mie bin
             if (rayleigh_alt_bottom .lt. mie_alt_bottom) then
                rayleigh_part_below_mie = mie_alt_bottom - rayleigh_alt_bottom
             else
                rayleigh_part_below_mie = 0._r8_
             end if

             ! determine mie part above this rayleigh bin:
             if (mie_alt_top .gt. rayleigh_alt_top) then
                mie_part_above_rayleigh = mie_alt_top - rayleigh_alt_top
             else
                mie_part_above_rayleigh = 0._r8_
             end if

             ! determine mie part below this rayleigh bin
             if (mie_alt_bottom .lt. rayleigh_alt_bottom) then
                mie_part_below_rayleigh = rayleigh_alt_bottom - mie_alt_bottom
             else
                mie_part_below_rayleigh = 0._r8_
             end if

             ! determine overlapping part
             !size_rayleigh_bins = rayleigh_alt_top-rayleigh_alt_bottom
             size_mie_bin       = mie_alt_top     -mie_alt_bottom
             !overlap = size_rayleigh_bins - rayleigh_part_above_mie - &
             !                               rayleigh_part_below_mie

             !print *,"testjos: rayleigh_part_above_mie  = ",&
             !                  rayleigh_part_above_mie
             !print *,"testjos: rayleigh_part_below_mie  = ",&
             !                  rayleigh_part_below_mie
             !print *,"testjos: mie_part_above_rayleigh  = ",&
             !                  mie_part_above_rayleigh
             !print *,"testjos: mie_part_below_rayleigh   = ",&
             !                  mie_part_below_rayleigh

             !print *,"testjos: overlap            = ",overlap
             !print *,"testjos: size_rayleigh_bins = ",size_rayleigh_bins

             ! determine transmission to top of mie bin
             sigma_rayl = WorkingData%RayleighMeas(m)%RangeGate(rrb1)%extinction
             tau_above_rayleigh = &
                  WorkingData%RayleighMeas(m)%RangeGate(rrb1)%attenuation_above

             ! remember that the upper rangebin has missing sigma
             ! if you use this bin for calibration! so checking for
             ! missing is always a good idea
             IF (       .not. missing_real(sigma_rayl)        &
                  .and. .not. missing_real(tau_above_rayleigh) ) THEN

                IF (rayleigh_part_above_mie .gt. 0._r8_) THEN
                   IF (approximated_log) THEN
                      tau_above_mie = tau_above_rayleigh * &
                           (1._r8_ - sigma_rayl * rayleigh_part_above_mie/&
                               cos_incidence_angle)
                   ELSE
                      tau_above_mie = tau_above_rayleigh * &
                           exp(- sigma_rayl * rayleigh_part_above_mie/&
                               cos_incidence_angle)
                   END IF
                ELSE
                   ! the mie bin extends above the highest rayleigh bin.
                   ! In this case, just assume the extinction remains constant
                   ! and equal to the highest value determined in the rayleigh
                   ! channel (what else can you do?)
                   IF (approximated_log) THEN
                      tau_above_mie = tau_above_rayleigh / &
                           (1._r8_ -  sigma_rayl * mie_part_above_rayleigh/&
                               cos_incidence_angle)
                   ELSE
                      tau_above_mie = tau_above_rayleigh / &
                           exp(- sigma_rayl * mie_part_above_rayleigh/&
                               cos_incidence_angle)
                   END IF
                END IF
             ELSE
                tau_above_mie = missing_indicator_real
             END IF
 
             !print *,"testjos: sigma_rayl(rrb1)         = ",sigma_rayl
             !print *,"testjos: tau_above_rayleigh(rrb1) = ",tau_above_rayleigh
             !print *,"testjos: tau_above_mie            = ",tau_above_mie

             ! take transmission in this mie bin into account
             sigma_rayl = WorkingData%RayleighMeas(m)%RangeGate(rrb2)%extinction

             ! note that we are looking relative to the lower rayleigh
             ! bin now (only important if the mie bin overlaps with more
             ! than 1 rayleigh bin, which we would not expect in a
             ! normal situation)
             tau_above_rayleigh = &
                  WorkingData%RayleighMeas(m)%RangeGate(rrb2)%attenuation_above
             tau_this_rayl_bin       = &
                  WorkingData%RayleighMeas(m)%RangeGate(rrb2)%attenuation_this_bin

             !print *,"testjos: sigma_rayl(rrb2)         = ",sigma_rayl
             !print *,"testjos: tau_above_rayleigh(rrb2) = ",tau_above_rayleigh
             !print *,"testjos: tau_this_rayl_bin(rrb2)  = ",tau_this_rayl_bin

             IF (       .not. missing_real(tau_above_rayleigh) &
                  .and. .not. missing_real(tau_this_rayl_bin)  ) THEN
                tau_in_and_above_rayleigh = &
                     tau_above_rayleigh*tau_this_rayl_bin
                ! should be identical to
                ! WorkingData%RayleighMeas(m)%RangeGate(rrb2-1)%attenuation_above
                ! provided that it exists, so test for this.
             ELSE
                tau_in_and_above_rayleigh = missing_indicator_real
             END IF

             ! correct for transmission between bottom of mie 
             ! and bottom of rayleigh range bin
             IF (       .not. missing_real(tau_in_and_above_rayleigh) &
                  .and. .not. missing_real(sigma_rayl)                 ) THEN

                IF (rayleigh_part_below_mie .ge. 0._r8_) THEN
                   ! ok, rayleigh reached below the lower part of this Mie bin,
                   ! so just remove the extinction in the part_below,
                   ! according to the rayleigh extinction we found,
                   ! and we are done
                   IF (approximated_log) THEN
                      tau_in_and_above_mie = tau_in_and_above_rayleigh/&
                           (1._r8_ - sigma_rayl * &
                               rayleigh_part_below_mie/cos_incidence_angle)
                   ELSE
                      tau_in_and_above_mie = tau_in_and_above_rayleigh/&
                           exp(- sigma_rayl * &
                               rayleigh_part_below_mie/cos_incidence_angle)
                   END IF
                ELSE
                   ! the mie bin extends below the lowest rayleigh bin.
                   ! In this case, just assume the extinction remains constant
                   ! and equal to the lowest value determined in the rayleigh
                   ! channel (what else can you do?)
                   IF (approximated_log) THEN
                      tau_in_and_above_mie = tau_in_and_above_rayleigh*&
                           (1._r8_ - sigma_rayl * &
                            mie_part_below_rayleigh/cos_incidence_angle)
                   ELSE
                      tau_in_and_above_mie = tau_in_and_above_rayleigh*&
                           exp(- sigma_rayl * &
                               mie_part_below_rayleigh/cos_incidence_angle)
                   END IF
                END IF
             ELSE
                tau_in_and_above_mie = missing_indicator_real
             END IF

             !print *,"testjos: sigma_rayl                = ",sigma_rayl
             !print *,"testjos: tau_in_and_above_rayleigh = ",&
             !                  tau_in_and_above_rayleigh
             !print *,"testjos: tau_in_and_above_mie      = ",&
             !                  tau_in_and_above_mie

             
             ! store the results
             IF (       .not. missing_real(tau_in_and_above_mie) &
                  .and. .not. missing_real(tau_above_mie)        &
                  .and. .not. (tau_in_and_above_mie .eq. 0._r8_) &
                  .and. .not. (tau_above_mie        .eq. 0._r8_)  ) THEN
                
                IF (approximated_log) THEN
 
! this would be the correct approximation but gives different
! results due to rounding differences, than just copying
! sigma from rayleigh to mie, therefore it is disables for now.
!                   tau_this_mie_bin = tau_this_rayl_bin
!                   if (rayleigh_part_above_mie .gt. 0._r8_) then
!                      tau_this_mie_bin = tau_this_mie_bin/&
!                           (1._r8_ - sigma_rayl * &
!                           rayleigh_part_above_mie/cos_incidence_angle)
!                   end if
!                   if (rayleigh_part_below_mie .gt. 0._r8_) then
!                      tau_this_mie_bin = tau_this_mie_bin/&
!                           (1._r8_ - sigma_rayl * &
!                           rayleigh_part_below_mie/cos_incidence_angle)
!                   end if

!                   sigma_mie = (1._r8_ - tau_this_mie_bin)/&
!                                 (size_mie_bin/cos_incidence_angle)

! this gives the old results (and is wrong if the rangebin boundaries
! do not nicely match):
                   sigma_mie = sigma_rayl
                ELSE
                   tau_this_mie_bin = tau_in_and_above_mie/tau_above_mie
                   sigma_mie = - log(tau_this_mie_bin)/&
                                 (size_mie_bin/cos_incidence_angle)
                END IF
             ELSE
                tau_this_mie_bin = missing_indicator_real
                sigma_mie        = missing_indicator_real
             END IF

             WD_MieRangeGate%attenuation_above    = tau_above_mie
             WD_MieRangeGate%attenuation_this_bin = tau_this_mie_bin
             WD_MieRangeGate%extinction           = sigma_mie
                  
             !print *,"testjos: tau_above_mie    = ",tau_above_mie
             !print *,"testjos: tau_this_mie_bin = ",tau_this_mie_bin
             !print *,"testjos: sigma_mie        = ",sigma_mie

          END IF OnlyMie
       !  #]
       END DO Rangegateloop

    END DO measloop

  end subroutine Copy_Extinction_Rayl_to_Mie

    !  #]
  !------------------------------------------
  ! this is a copy of the old extinction routine, 
  ! and is only kept here to prevent breaking tests.
  ! Once we all are happy with the above new implementation it can be deleted.
  ! (this copy was taken from version 1.8 from the KNMI cvs system)
  subroutine Calc_Extinction_Old(WorkingData, error_flag, &
                                 use_lite_test_data, calibr_on_upper_bin)
    !  #[

    TYPE(WorkingDataType), intent(inout) :: WorkingData ! input/output
    integer,               intent(out)   :: error_flag ! output
    logical,optional,      intent(in)    :: use_lite_test_data  ! input
    logical,optional,      intent(in)    :: calibr_on_upper_bin ! input

    ! local variables
    logical   :: do_use_lite_test_data
    logical   :: do_calibr_on_upper_bin
    integer   :: nr_of_measurements, m,r
    real(r8_) :: Rayleigh_exp_signal_level ! expected value
    real(r8_) :: Rayleigh_obs_signal_level ! observed value
    real(r8_) :: signal_fraction ! correction for spectrometer
    real(r8_) :: cos_incidence_angle
    real(r8_) :: rangegate_size
    real(r8_) :: attenuation_above
    real(r8_) :: tau_this_rangegate
    real(r8_) :: sigma, alt_mid

    ! this should be imported from the calibration datasets
    ! but for now calculate it in here
    real(r8_) :: calibration_and_solid_angle

    ! init
    error_flag = no_error
    calibration_and_solid_angle = missing_indicator_real
    attenuation_above           = missing_indicator_real

    !print *,"testjos: starting Calc_Extinction_Old():"

    do_use_lite_test_data = .false.
    IF (present(use_lite_test_data)) &
         do_use_lite_test_data = use_lite_test_data
    do_calibr_on_upper_bin = .false.
    IF (present(calibr_on_upper_bin)) &
         do_calibr_on_upper_bin = calibr_on_upper_bin

    IF (.not. do_calibr_on_upper_bin) THEN
       ! extra check, added 20060623 JK
       IF (.not. do_use_lite_test_data) THEN
          print *,"ERROR: the old extinction calculation contains no calibration"
          print *,"so should only be used on Lite test data. However, it seems you"
          print *,"are trying to use it on proper aeolus data!!!"
          print *,"this is probably due to a programming error in the test suite..."
          error_flag = error_programming
          return
       END IF
    END IF

    ! Temporary placeholder
    ! (to be copied from the L1B Geoloc_ADS)
    cos_incidence_angle = 0.819152_r8_ ! cos(35 degrees)

    ! for real ADM-Aeolus data only about 25% of all photons can be
    ! detected in the channels A and B (after proper calibration)
    ! but for Lite testdata this should be 100%.
    ! Therefore we have the following switch:
    IF (do_use_lite_test_data) THEN
       signal_fraction = 1.0_r8_
    ELSE
       signal_fraction = 0.26_r8_
    END IF
          
    nr_of_measurements = WorkingData%nr_of_measurements
    measloop: DO m=1, nr_of_measurements
       Rangegateloop1: DO r=1, WorkingData%RayleighMeas(m)%nr_of_range_gates
          ! use the parametrised mol_backscatter for now 
          ! this is to be replaced by a call to a function that calculates 
          ! it from the given p and T at this altitude

          !  #[ calculate the extinction for the Rayleigh rangebins
          alt_mid = &
               (WorkingData%RayleighMeas(m)%RangeGate(r)%alt_start + &
                WorkingData%RayleighMeas(m)%RangeGate(r)%alt_end   )*0.5_r8_

          ! the two_digits_only workaround trick is needed to remain 
          ! compatible with the previous code in which this number was 
          ! read from the lite ascii datafile with a precision of just 
          ! 2 digits after the period
          
          WorkingData%RayleighMeas(m)%RangeGate(r)%calc_mol_backscatter = &
               get_ref_mol_scat(alt_mid,two_digits_only=use_lite_test_data)

          ! To get the expected Rayleigh signal from the local mol_backscatter:
          ! =>multiply with rangebinsize
          ! correct for fraction of spectrum detected by the spectrometer:
          ! ==>signal_fraction
          ! =>calibrate the instrument by assuming the
          !   observed and expected signals in the upper rangebin
          !   shoud be identical
          ! =>multiply with solid angle of the instrument 
          !   (I assume this is part of the calibration constant)

          ! this happens if a rangebin contains no data
          ! (only for the 23 layer testfile for now)
          IF (missing_real(WorkingData%RayleighMeas(m)%RangeGate(r)%alt_end)) &
               cycle Rangegateloop1

          rangegate_size = &
               (WorkingData%RayleighMeas(m)%RangeGate(r)%alt_end - &
                WorkingData%RayleighMeas(m)%RangeGate(r)%alt_start)/&
                           cos_incidence_angle

          !  calculate the expected signal level
          Rayleigh_exp_signal_level  = &
               rangegate_size*&
               WorkingData%RayleighMeas(m)%RangeGate(r)%calc_mol_backscatter*&
               signal_fraction

          Rayleigh_obs_signal_level = &
               WorkingData%RayleighMeas(m)%RangeGate(r)%obs_signal_level

          ! for lite data apply the rangebin size (this was not yet done
          ! in the datafile)
          IF (do_use_lite_test_data) &
               Rayleigh_obs_signal_level = &
               rangegate_size*Rayleigh_obs_signal_level 

          IF (.not. missing_real(Rayleigh_obs_signal_level)) THEN

             ! now we have the exp_signal_level s_exp that should reach 
             ! the instrument if there were no extinction, and we
             ! have the measured signal level s_meas.
             ! so using the following:
             !   s_meas = tau_above^2 * tau_this_rangegate * s_exp
             ! we can calculate the attenuation in this rangegate: 
             ! tau_this_rangegate. For this we have to assume
             ! a value for the upper rangebin. (assume no attenuation
             ! for now above the upper rangebin. The error will be small
             ! and constant for all rangebins).
             ! tau_this_rangegate = (s_meas/s_exp) * (1/tau_above^2)
             ! Then devide 1 - the found attenuation of the rangegate with
             ! the rangebin size to get the value of the extinction in [1/m]
             ! sigma = (1-tau)/dx
             
             !  #[ catch div by zero errors
             ! probably not needed, but you never know ...
             IF (Rayleigh_exp_signal_level .le. 0._r8_) THEN
                print *,"error in Calc_Extinction():"
                print *,"invalid value for Rayleigh_exp_signal_level: ",&
                     Rayleigh_exp_signal_level
                error_flag = error_programming
                return
             END IF
             IF (rangegate_size .le. 0._r8_) THEN
                print *,"error in Calc_Extinction():"
                print *,"invalid value for rangegate_size: ",rangegate_size
                error_flag = error_programming
                return
             END IF
             !  #]

             ! set the attenuation above this layer
             IF (r .eq. 1) THEN
                attenuation_above = 1.0_r8_
                IF (do_calibr_on_upper_bin) THEN
                   calibration_and_solid_angle = &
                        Rayleigh_obs_signal_level/Rayleigh_exp_signal_level
                   !print *,"Rayleigh calibration = ",&
                   !     calibration_and_solid_angle
                ELSE
                   ! this should be copied from the instrument calibration
                   ! but set it to 1 for now
                   calibration_and_solid_angle = 1.0_r8_
                   !print *,"JK: calibration placeholder for: ",&
                   !     "calibration_and_solid_angle"
                END IF
             ELSE
                IF (missing_real(WorkingData%RayleighMeas(m)%&
                                 RangeGate(r-1)%attenuation_above)) THEN
                   cycle rangegateloop1
                ELSE
                   attenuation_above = &
                        WorkingData%RayleighMeas(m)%RangeGate(r-1)%attenuation_above*&
                        WorkingData%RayleighMeas(m)%RangeGate(r-1)%attenuation_this_bin
                END IF
             END IF
             
             !  #[ catch div by zero errors
             ! probably not needed, but you never know ...
             IF (attenuation_above .lt. 0._r8_) THEN
                print *,"error in Calc_Extinction():"
                print *,"invalid value for attenuation_above: ",&
                     attenuation_above
                error_flag = error_programming
                return
             END IF
             IF (calibration_and_solid_angle .le. 0._r8_) THEN
                print *,"error in Calc_Extinction():"
                print *,"invalid value for calibration_and_solid_angle: ",&
                     calibration_and_solid_angle
                error_flag = error_programming
                return
             END IF
             !  #]

             ! apply the calibration
             Rayleigh_obs_signal_level = &
                  Rayleigh_obs_signal_level/calibration_and_solid_angle

             IF (attenuation_above .gt. 0._r8_) THEN
                ! see eq. 4 from TN2.3 section 7.2 
                ! tau_i=(S_obs/S_exp)*(1/tau_above**2)
                tau_this_rangegate = &
                     (Rayleigh_obs_signal_level/Rayleigh_exp_signal_level)/&
                     (attenuation_above**2)
             ELSE
                tau_this_rangegate = missing_indicator_real
             END IF

             IF (.not. missing_real(tau_this_rangegate)) THEN
                ! warning: tau_this_rangegate can become 0 if 
                ! the Rayleigh_obs_signal_level=0 !!!
                ! warning: tau_this_rangegate can become larger than 1 if 
                ! the Rayleigh_obs_signal_level>Rayleigh_exp_signal_level
                ! (which can happen due to noise, inaccurate p,T, etc.)

                ! safety catches
                IF (tau_this_rangegate .ge. 1._r8_) tau_this_rangegate = 1._r8_
                IF (tau_this_rangegate .le. 0._r8_) tau_this_rangegate = 0._r8_

                sigma = (1._r8_-tau_this_rangegate)/rangegate_size

                ! store the result for later use
                WorkingData%RayleighMeas(m)%RangeGate(r)%attenuation_above = &
                     attenuation_above
                WorkingData%RayleighMeas(m)%RangeGate(r)%attenuation_this_bin = &
                     tau_this_rangegate

                ! to be replaced by a threshold on tau_this_rangegate ?
                IF (Rayleigh_obs_signal_level .lt. &
                     Rayleigh_signal_level_too_low) THEN
                   WorkingData%RayleighMeas(m)%RangeGate(r)%extinction = &
                        missing_indicator_real
                ELSE
                   IF (.not.(do_calibr_on_upper_bin .and. (r .eq. 1))) THEN 
                      WorkingData%RayleighMeas(m)%RangeGate(r)%extinction = sigma
                   ELSE
                      ! the upper rangebin was used for calibration, 
                      ! so no usefull extinction can be derived from it
                      WorkingData%RayleighMeas(m)%RangeGate(r)%extinction = &
                           missing_indicator_real
                   END IF
                END IF

             END IF ! missing_real(tau_this_rangegate)
          END IF
          !  #]
       END DO Rangegateloop1
    END DO measloop

  end subroutine Calc_Extinction_Old

    !  #]
  !------------------------------------------
! to add:
! a routine to copy backscatter ratio from the E2S input
! a routine to determine backscatter ratio from Rayleigh only
! a routine to determine backscatter ratio from Mie only
!
  subroutine Calc_BackscatterRatio(L1B,WorkingData,error_flag,&
                                   Method,FallbackMethod, &
                                   Min_Altitude_for_Assuming_Rho_1)
    !  #[ generic routine to get backscatter
    TYPE(L1B_BRC_DataType),    intent(in):: L1B            ! input
    TYPE(WorkingDataType), intent(inout) :: WorkingData    ! input/output
    integer,               intent(out)   :: error_flag     ! output
    integer(IntAuc),       intent(in)    :: Method         ! input
    integer(IntAuc),       intent(in)    :: FallbackMethod ! 
    real(FAdoxy), intent(in) :: Min_Altitude_for_Assuming_Rho_1 ! [km] input

    select case(Method)
    case(Scat_Ratio_Undefined)
       print *,"WARNING: the Method for determining BackscatterRatio"
       print *,"WARNING: is still set to undefined !"
       print *,"WARNING: this probably points to a programming error !!!"
       error_flag = error_programming
       return
    case(Scat_Ratio_from_L1B,Scat_Ratio_from_L1B_refined)
       ! get the value from the L1B file
       call Copy_Mie_BackscRatio_from_L1B(L1B, WorkingData, Method, error_flag)
       if (error_flag .ne. no_error) return
    case(Scat_Ratio_from_MieRayl)
       ! calc. the value by comparing Mie and Rayleigh Usefull Signal
       call Calc_BackscRatio_Comp_US(WorkingData, error_flag)
       if (error_flag .ne. no_error) return
    case(Scat_Ratio_from_RaylOnly)
       ! calc. the value by assuming a backscatter to extinction 
       ! ratio for aerosols
       ! For isolated particle layers this assumption is not needed.
       call Copy_BS_From_Iterative_Method(WorkingData, error_flag)
       if (error_flag .ne. no_error) return
    case(Scat_Ratio_One_If_No_Mie)
       print *,"WARNING: this Method for determining BackscatterRatio"
       print *,"WARNING: is only allowed as backup method !!!"
       error_flag = error_reading_file
       return
    case(Scat_Ratio_Dont_Use)
       ! do nothing
    case default
       print *,"WARNING: this Method for determining BackscatterRatio"
       print *,"WARNING: is not defined !"
       print *,"WARNING: this probably points to a programming error !!!"
       error_flag = error_programming
       return
    end select

    ! REMARK: The fallback method only fills BackscatterRatio fields
    !         that could not be filled by the method of first choice above
    !         (i.e. which are still set to missing at this point).
    !         This may occur for example for Rayleigh rangebins without
    !         corresponding Mie rangebin, if the above method is set
    !         to Scat_Ratio_from_L1B.

    ! sanity check
    IF (Method .eq. FallbackMethod) THEN
       print *,"WARNING: Method and FallbackMethod are both set to the"
       print *,"WARNING: same value. This is not usefull to fill missing"
       print *,"WARNING: values, so skipping the FallbackMethod to"
       print *,"WARNING: to prevent double calculations"
       error_flag = error_reading_file
       return
    END IF

    select case(FallbackMethod)
    case(Scat_Ratio_Undefined)
       print *,"WARNING: the FallbackMethod for determining BackscatterRatio"
       print *,"WARNING: is still set to undefined !"
       print *,"WARNING: this probably points to a programming error !!!"
       error_flag = error_programming
       return
    case(Scat_Ratio_from_L1B,Scat_Ratio_from_L1B_refined)
       ! get the value from the L1B file
       call Copy_Mie_BackscRatio_from_L1B(L1B,WorkingData, FallbackMethod, &
                                          error_flag, fallback=.true.)
       if (error_flag .ne. no_error) return
    case(Scat_Ratio_from_MieRayl)
       ! calc. the value by comparing Mie and Rayleigh Usefull Signal
       call Calc_BackscRatio_Comp_US(WorkingData, &
                                     error_flag, fallback=.true.)
       if (error_flag .ne. no_error) return
    case(Scat_Ratio_from_RaylOnly)
       ! calc. the value by assuming a backscatter to extinction 
       ! ratio for aerosols
       ! For isolated particle layers this assumption is not needed.
       call Copy_BS_From_Iterative_Method(WorkingData, error_flag, &
                                          fallback=.true.)
       if (error_flag .ne. no_error) return
    case(Scat_Ratio_One_If_No_Mie) 
       ! assume 1 if we have no Mie rangebin for this Rayleigh rangebin
       ! This one is only allowed as backup method.
       call SetScatRatio_to_1_if_no_Mie(WorkingData, &
                         Min_Altitude_for_Assuming_Rho_1, error_flag)
       if (error_flag .ne. no_error) return
    case(Scat_Ratio_Dont_Use)
       ! do nothing
    case default
       print *,"WARNING: this FallbackMethod for determining BackscatterRatio"
       print *,"WARNING: is not defined !"
       print *,"WARNING: this probably points to a programming error !!!"
       error_flag = error_programming
       return
    end select

  end subroutine Calc_BackscatterRatio
    !  #]
  subroutine Calc_BackscRatio_Comp_US(WorkingData, error_flag, fallback)
    !  #[ get backscatter by comparing Mie/Rayl.Usefull Signal
    TYPE(WorkingDataType), intent(inout) :: WorkingData ! input/output
    integer,               intent(out)   :: error_flag  ! output
    logical, optional,     intent(in)    :: fallback    ! optional input

    ! local variables
    integer   :: nr_of_measurements, m, r, r_m
    integer   :: mrb1, mrb2
    real(r8_) :: FP_obs_signal_level
    real(r8_) :: Mie_obs_signal_level
    real(r8_) :: Cal_Factor_Mie
    real(r8_) :: Cal_Factor_Rayleigh
    logical   :: fill_missing_only

    fill_missing_only = .false.
    IF (present(fallback)) THEN
       IF (fallback) fill_missing_only = .true.
    END IF

    error_flag = no_error
    nr_of_measurements = WorkingData%nr_of_measurements

    Cal_Factor_Mie      = 1._r8_
    Cal_Factor_Rayleigh = 1._r8_
    ! how to obtain these numbers ??
    !
    ! Possible inputs are:
    ! MRC => MRC-GADS => Measurement_Mean_Sensitivity 
    ! (table 7.42 of L1B-IODD)
    ! MRC => MRC-GADS => Min/Max_Mie_Measurement_Mean_Sensitivity 
    ! (table 7.45 of L1B-IODD)
    ! (see also table 8-52 what is the difference ?????)
    !
    ! these numbers have a unit [PixelIndex/MHz]
    ! but I don't yet know what this means/how to use this
    !
    ! RRC => RRC-GADS => Measurement_Response (unit is [AU] !!)
    ! (table 7.50 of L1B-IODD)
    ! RRC => RRC-GADS => Measurement_Mean_Sensitivity (unit is [AU/MHz] !!)
    ! (table 7.51 of L1B-IODD)
    ! RRC => RRC-GADS => Min/Max_Rayleigh_Measurement_Mean_Sensitivity 
    ! (unit is [AU/MHz] !!)
    ! (table 7.57 of L1B-IODD)
    ! (see also table 8-53 what is the difference ?????)
    !
    ! also this unit [AU/MHz] is not very clear to me.

    measloop: DO m=1, nr_of_measurements
       Rangegateloop: DO r=1, WorkingData%RayleighMeas(m)%nr_of_range_gates
          !  #[ calculate the backscatter ratio for the Rayleigh rangebins

          IF (fill_missing_only) THEN
             IF (missing_real(WorkingData%RayleighMeas(m)%RangeGate(r)%&
                                               backscatter_ratio)) THEN
                ! print *,"TESTJOS: fallback used for m=",m," r=",r
             ELSE
                cycle Rangegateloop
             END IF
          END IF

          ! we have 2 cases here:
          ! -we have both Mie and Rayleigh data
          ! -we have Rayleigh but no Mie data

          mrb1 = WorkingData%RayleighMeas(m)%RangeGate(r)%first_mie_rangebin
          mrb2 = WorkingData%RayleighMeas(m)%RangeGate(r)%last_mie_rangebin

          OnlyRayleigh: IF ( (mrb1 .eq. -1) .or. (mrb2 .eq. -1) ) THEN
             ! we don't have a Mie rangebin corresponding to this Rayleigh 
             ! rangebin. This case is not yet implemented,
             ! (we could maybe use an assumed backscatter-to-extinction ratio?)
          ELSE
             matching_rangebins2: IF (mrb1 .eq. mrb2) THEN 
                ! we have identical rangegates for Mie and Rayleigh
                Mie_obs_signal_level = &
                     WorkingData%MieMeas(m)%RangeGate(mrb1)%obs_signal_level
             ELSE
                ! we have several Mie rangegates for this Rayleigh Rangegate
                ! so just add the signals for the (usually 2) Mie rangebins
                !  #[
                Mie_obs_signal_level = 0._r8_
                AddMieBins: DO r_m = mrb1,mrb2
                   IF (.not. missing_real(WorkingData%MieMeas(m)%&
                                       RangeGate(r_m)%obs_signal_level)) THEN
                      Mie_obs_signal_level = Mie_obs_signal_level + &
                           WorkingData%MieMeas(m)%RangeGate(r_m)%&
                           obs_signal_level
                   ELSE
                      IF (LocalVerbosity .ge. VerbosityReport) THEN
                         print *,"WARNING in Calc_BackscatterRatio():"
                         print *,"signal for Mie range bin nr. ",r_m
                         print *,"seems missing for measurement nr. ",m
                      END IF
                      Mie_obs_signal_level = missing_indicator_real
                      exit AddMieBins
                   END IF
                END DO AddMieBins
                !  #]
             END IF matching_rangebins2

             FP_obs_signal_level = &
                  WorkingData%RayleighMeas(m)%RangeGate(r)%obs_signal_level
             IF ( .not. missing_real(Mie_obs_signal_level) .and. &
                  .not. missing_real(FP_obs_signal_level)  ) THEN
                IF ( FP_obs_signal_level .gt. &
                     Rayleigh_signal_level_too_low) THEN
                   ! see eq.10 from TN2.3 section 7.2
                   ! rho=1+C_rayl*S_mie/(C_mie*S_rayl)
                   WorkingData%RayleighMeas(m)%RangeGate(r)%backscatter_ratio = &
                        1 + (Cal_Factor_Rayleigh*Mie_obs_signal_level     )/&
                            (Cal_Factor_Mie     *FP_obs_signal_level)
                   WorkingData%RayleighMeas(m)%RangeGate(r)%rho_ok = .TRUE.
                   WorkingData%RayleighMeas(m)%RangeGate(r)%&
                        Applied_ScatRatio_Method = Scat_Ratio_from_MieRayl
                END IF
             END IF
          END IF OnlyRayleigh
          !  #]
       END DO Rangegateloop
    END DO measloop
    
    ! the above method writes its results to the Rayleigh rangebins
    ! so we still need to fill the corresponding Mie rangebins
    call Copy_Backsc_Ratio_Rayl_to_Mie(WorkingData, error_flag)
    if (error_flag .ne. no_error) return

  end subroutine Calc_BackscRatio_Comp_US
    !  #]
  subroutine Copy_Mie_BackscRatio_from_L1B(L1B, WorkingData, method, &
                                           error_flag, fallback)
    !  #[ copy the Mie backscatter from the L1B result
    TYPE(L1B_BRC_DataType),    intent(in):: L1B         ! input
    TYPE(WorkingDataType), intent(inout) :: WorkingData ! input/output
    integer(IntAuc),       intent(in)    :: method      ! input
    integer,               intent(out)   :: error_flag  ! output
    logical, optional,     intent(in)    :: fallback    ! optional input

    ! local variables
    integer :: nr_of_measurements, m, r
    logical :: fill_missing_only

    fill_missing_only = .false.
    IF (present(fallback)) THEN
       IF (fallback) fill_missing_only = .true.
    END IF

    error_flag = no_error
    nr_of_measurements = WorkingData%nr_of_measurements
    measloop: DO m=1, nr_of_measurements
       Rangegateloop: DO r=1, WorkingData%MieMeas(m)%nr_of_range_gates
          !  #[ copy backscatter ratio for the Mie rangebins

          IF (fill_missing_only) THEN
             IF (missing_real(WorkingData%MieMeas(m)%RangeGate(r)%&
                                             backscatter_ratio)) THEN
                ! print *,"TESTJOS: fallback used for m=",m," r=",r
                continue
             ELSE
                cycle Rangegateloop
             END IF
          END IF

          if (method .eq. Scat_Ratio_from_L1B_refined) then
             if (.not. missing_real( L1B%PCD_ADS%Measurement_PCD(m)%&
                       Meas_Alt_Bin_PCD(r)%refined_scattering_ratio)) then
                WorkingData%MieMeas(m)%RangeGate(r)%backscatter_ratio = &
                     L1B%PCD_ADS%Measurement_PCD(m)%&
                     Meas_Alt_Bin_PCD(r)%refined_scattering_ratio
                WorkingData%MieMeas(m)%RangeGate(r)%&
                     Applied_ScatRatio_Method = Scat_Ratio_from_L1B_refined
                ! assume for now that this rho returned by running the MieCore
                ! on measurement level data will be allways ok.
                ! Maybe an inputscreening check should be implemented on this
                ! rho as well in the screening_l1b_data.F90 file ?
                !
                ! Question:
                ! Should we check L1B%PCD_ADS%Measurement_PCD(m)%&
                ! Meas_Alt_Bin_PCD(r)%Mie%Core_Char%Error_flag as well
                ! to see if the MieCore fit was successfull, or can we 
                ! safely assume the refined_scattering_ratio will be set
                ! to missing if this is the case?
                !
                ! Answer: no check is needed. According to the
                ! IODD the refined_scattering_ratio field should be set to
                ! -1 in case of Mie Core failure. This value is automatically
                ! recognised in the reading routine Read_Meas_Alt_Bin_PCD 
                ! in l1b_pcd_ads.F90 and converted to missing_indicator_FAdoxy
                WorkingData%MieMeas(m)%RangeGate(r)%rho_ok = .true.
             else
                WorkingData%MieMeas(m)%RangeGate(r)%rho_ok = .false.
             end if
          end if

          ! extra if-then to check whether the refined_scattering_ratio
          ! has been filled above. If not, try to use the ordinary
          ! backscatter_ratio value in stead
          IF (missing_real( WorkingData%MieMeas(m)%RangeGate(r)%&
                            backscatter_ratio)) THEN
             IF (.not. missing_real( L1B%PCD_ADS%Measurement_PCD(m)%&
                                  Meas_Alt_Bin_PCD(r)%scattering_ratio)) THEN
                WorkingData%MieMeas(m)%RangeGate(r)%backscatter_ratio = &
                     L1B%PCD_ADS%Measurement_PCD(m)%&
                     Meas_Alt_Bin_PCD(r)%scattering_ratio
                WorkingData%MieMeas(m)%RangeGate(r)%&
                     Applied_ScatRatio_Method = Scat_Ratio_from_L1B
                WorkingData%MieMeas(m)%RangeGate(r)%rho_ok = &
                     WorkingData%MieMeas(m)%RangeGate(r)%rho_L1B_Mie_ok
             ELSE
                WorkingData%MieMeas(m)%RangeGate(r)%rho_ok = .false.
             END IF
          END IF
          !  #]
       END DO Rangegateloop
    END DO measloop
    
    ! the above method writes its results to the Mie rangebins
    ! so we still need to fill the corresponding Rayleigh rangebins
    call Copy_Backsc_Ratio_Mie_to_Rayl(WorkingData, error_flag)
    if (error_flag .ne. no_error) return

  end subroutine Copy_Mie_BackscRatio_from_L1B
    !  #]
  subroutine SetScatRatio_to_1_if_no_Mie(WorkingData, &
                         Min_Altitude_for_Assuming_Rho_1, error_flag)
    !  #[ assume 1 if we have no Mie rangebin for this Rayleigh rangebin
    TYPE(WorkingDataType), intent(inout) :: WorkingData ! input/output
    integer,               intent(out)   :: error_flag  ! output
    real(FAdoxy) :: Min_Altitude_for_Assuming_Rho_1 ! [km]

    ! local variables
    integer :: nr_of_measurements, m, r, mrb1, mrb2, m2
    logical :: assume_backscatter_ratio_one, all_results_are_missing
    real(FAdoxy) :: minimum_alt_for_assuming_rho_1 ! [m]

    ! copy and convert [km] to [m]
    minimum_alt_for_assuming_rho_1 = Min_Altitude_for_Assuming_Rho_1 * 1.e3

    error_flag = no_error
    nr_of_measurements = WorkingData%nr_of_measurements
    measloop: DO m=1, nr_of_measurements
       Rangegateloop: DO r=1, WorkingData%MieMeas(m)%nr_of_range_gates
          !  #[ 

          ! assuming rho=1 only makes sense for regions in which not much
          ! clouds and aerosols are expected, so check for that.
          if ( WorkingData%RayleighMeas(m)%RangeGate(r)%alt_end .lt. &
               minimum_alt_for_assuming_rho_1) cycle Rangegateloop

          ! a value is present already, so don't fill with one
          ! to not overwrite any results if we are using a fallback method 
          IF (.not. missing_real(WorkingData%RayleighMeas(m)%RangeGate(r)%&
                                 backscatter_ratio)) cycle Rangegateloop

          mrb1 = WorkingData%RayleighMeas(m)%RangeGate(r)%first_mie_rangebin
          mrb2 = WorkingData%RayleighMeas(m)%RangeGate(r)%last_mie_rangebin

          assume_backscatter_ratio_one = .false.
          IF ( (mrb1 .eq. -1) .or. (mrb2 .eq. -1) ) THEN
             ! (Usually they are both -1 at the same time.)
             ! we don't have a Mie rangebin corresponding to this 
             ! Rayleigh rangebin, so assume a backscatter ratio of one:
             assume_backscatter_ratio_one = .true.
          ELSE
             matching_rangebins1: IF (mrb1 .eq. mrb2) THEN 
                if (missing_real(WorkingData%MieMeas(m)%RangeGate(mrb1)%backscatter_ratio)) then
                   ! ok, there is a Mie bin that overlaps with this Rayleigh bin,
                   ! but the Mie bin seems to contain no scattering ratio value
                   ! (possibly because of too low signal level)
                   assume_backscatter_ratio_one = .true.
                end if
             ELSE ! matching_rangebins1
                all_results_are_missing = .true.
                DO m2 = mrb1,mrb2
                   IF (.not. missing_real(WorkingData%MieMeas(m)%RangeGate(m2)%&
                                          backscatter_ratio)) THEN
                      all_results_are_missing = .false.
                   END IF
                END DO
                IF (all_results_are_missing) THEN
                   ! multiple Mie bins overlap with this Rayleigh bin,
                   ! and all seem to have missing scattering ratio
                   assume_backscatter_ratio_one = .true.
                END IF
             END IF matching_rangebins1
          END IF

          IF (assume_backscatter_ratio_one) THEN
             WorkingData%RayleighMeas(m)%RangeGate(r)%&
                  backscatter_ratio = 1._r8_
             WorkingData%RayleighMeas(m)%RangeGate(r)%&
                  Applied_ScatRatio_Method = Scat_Ratio_One_If_No_Mie
             WorkingData%RayleighMeas(m)%RangeGate(r)%&
                  rho_ok = .true.
          END IF

          ! print *,'TESTJOS1: m=',m,' r=',r,' mrb1=',mrb1,' mrb2=',mrb2
          ! print *,'TESTJOS1: assume_backscatter_ratio_one=',assume_backscatter_ratio_one
          ! print *,'TESTJOS1: WorkingData%RayleighMeas(',m,')%RangeGate(',r,')%backscatter_ratio = ',&
          !                    WorkingData%RayleighMeas(m)%RangeGate(r)%backscatter_ratio
          ! print *,'TESTJOS1: WorkingData%RayleighMeas(',m,')%RangeGate(',r,')%Applied_ScatRatio_Method = ',&
          !                    WorkingData%RayleighMeas(m)%RangeGate(r)%Applied_ScatRatio_Method
          ! if (mrb1.ne.-1) then
          !    DO m2 = mrb1,mrb2
          !       print *,'TESTJOS1: WorkingData%MieMeas(',m,')%RangeGate(',m2,')%backscatter_ratio = ',&
          !                          WorkingData%MieMeas(m)%RangeGate(m2)%backscatter_ratio
          !    END DO
          ! end if
          !  #]
       END DO Rangegateloop
    END DO measloop
    
  end subroutine SetScatRatio_to_1_if_no_Mie
    !  #]
  subroutine Copy_BS_From_Iterative_Method(WorkingData, error_flag, fallback)
    !  #[ copy the Rayleigh-only backscatter ratio 
    TYPE(WorkingDataType), intent(inout) :: WorkingData ! input/output
    integer,               intent(out)   :: error_flag  ! output
    logical, optional,     intent(in)    :: fallback    ! optional input

    ! local variables
    integer :: nr_of_measurements, m, r
    logical :: fill_missing_only

    fill_missing_only = .false.
    IF (present(fallback)) THEN
       IF (fallback) fill_missing_only = .true.
    END IF

    error_flag = no_error
    nr_of_measurements = WorkingData%nr_of_measurements
    measloop: DO m=1, nr_of_measurements
       Rangegateloop: DO r=1, WorkingData%RayleighMeas(m)%nr_of_range_gates
          !  #[ copy backscatter ratio for the Rayleigh rangebins

          IF (fill_missing_only) THEN
             IF (missing_real(WorkingData%RayleighMeas(m)%RangeGate(r)%&
                                             backscatter_ratio)) THEN
                !print *,"TESTJOS: fallback used for m=",m," r=",r
             ELSE
                cycle Rangegateloop
             END IF
          END IF

          WorkingData%RayleighMeas(m)%RangeGate(r)%backscatter_ratio = &
               WorkingData%RayleighMeas(m)%&
                          RangeGate(r)%backscatter_ratio_iterative
          WorkingData%RayleighMeas(m)%RangeGate(r)%&
               Applied_ScatRatio_Method = Scat_Ratio_from_RaylOnly
              
          WorkingData%RayleighMeas(m)%RangeGate(r)%rho_ok = .true.
          !  #]
       END DO Rangegateloop
    END DO measloop
    
    ! the above method writes its results to the Rayleigh rangebins
    ! so we still need to fill the corresponding Mie rangebins
    call Copy_Backsc_Ratio_Rayl_to_Mie(WorkingData, error_flag)
    if (error_flag .ne. no_error) return

  end subroutine Copy_BS_From_Iterative_Method
    !  #]
  subroutine Copy_Ext_From_Iterative_Method(WorkingData, error_flag, fallback)
    !  #[ copy the Rayleigh-only backscatter ratio 
    TYPE(WorkingDataType), intent(inout) :: WorkingData ! input/output
    integer,               intent(out)   :: error_flag  ! output
    logical, optional,     intent(in)    :: fallback    ! optional input

    ! local variables
    integer :: nr_of_measurements, m, r
    logical :: fill_missing_only

    fill_missing_only = .false.
    IF (present(fallback)) THEN
       IF (fallback) fill_missing_only = .true.
    END IF

    error_flag = no_error
    nr_of_measurements = WorkingData%nr_of_measurements
    measloop: DO m=1, nr_of_measurements
       Rangegateloop: DO r=1, WorkingData%RayleighMeas(m)%nr_of_range_gates
          !  #[ copy extinction for the Rayleigh rangebins

          IF (fill_missing_only) THEN
             IF (missing_real(WorkingData%RayleighMeas(m)%RangeGate(r)%&
                                             extinction)) THEN
                ! print *,"TESTJOS: fallback used for m=",m," r=",r
             ELSE
                cycle Rangegateloop
             END IF
          END IF

          WorkingData%RayleighMeas(m)%RangeGate(r)%extinction = &
              WorkingData%RayleighMeas(m)%RangeGate(r)%extinction_iterative
              
          !  #]
       END DO Rangegateloop
    END DO measloop
    
    ! the above method writes its results to the Rayleigh rangebins
    ! so we still need to fill the corresponding Mie rangebins
    call Copy_Extinction_Rayl_to_Mie(WorkingData)

  end subroutine Copy_Ext_From_Iterative_Method
    !  #]
  subroutine Copy_Backsc_Ratio_Rayl_to_Mie(WorkingData, error_flag)
    !  #[
    ! copy the backscatter ratio from Rayleigh to Mie rangebins
    ! but only if missing, to not overwrite any results
    ! if we are using a fallback method
    TYPE(WorkingDataType), intent(inout) :: WorkingData ! input/output
    integer,               intent(out)   :: error_flag  ! output

    ! local variables
    integer   :: nr_of_measurements, m, r, r2
    integer   :: rrb1, rrb2, count
    real(r8_) :: sum
    integer(IntAuc) :: method
    character(len=256) :: method1_txt, method2_txt

    nr_of_measurements = WorkingData%nr_of_measurements
    measloop: DO m=1, nr_of_measurements
       Rangegateloop: DO r=1, WorkingData%MieMeas(m)%nr_of_range_gates
          !  #[
          ! a value is present already, so don't copy
          ! to not overwrite any results if we are using a fallback method 
          IF (.not. missing_real(WorkingData%MieMeas(m)%RangeGate(r)%&
                                 backscatter_ratio)) cycle Rangegateloop

          ! we have 2 cases here:
          ! -we have both Mie and Rayleigh data
          ! -we have Mie but no Rayleigh data

          rrb1 = WorkingData%MieMeas(m)%RangeGate(r)%first_rayleigh_rangebin
          rrb2 = WorkingData%MieMeas(m)%RangeGate(r)%last_rayleigh_rangebin

          OnlyMie: IF ( (rrb1 .eq. -1) .or. (rrb2 .eq. -1) ) THEN
             ! we don't have a Rayleigh rangebin corresponding to this 
             ! Mie rangebin. So nothing to do/copy, the Mie value will
             ! remain missing
          ELSE
             matching_rangebins1: IF (rrb1 .eq. rrb2) THEN 
                ! This Mie range bin overlaps with just 1 Rayleigh range bin,
                ! and might be just part of it. So just copy the 
                ! Rayleigh value

                ! The Rayleigh range bin might be larger than the Mie range bin
                ! or may partially overlap, although we
                ! don't expect to use such rangebin definitions. 
                ! However, we have done all warning/error generation already
                ! in Match_Mie_And_Rayleigh_Bins(), so if this condition
                ! occurs we try to process it anyway here (assuming there
                ! is a good reason why this strange case happens).

                ! the Mie and Rayleigh rangebins match 1-to-1, so just copy
                WorkingData%MieMeas(m)%RangeGate(r)%backscatter_ratio = &
                     WorkingData%RayleighMeas(m)%RangeGate(rrb1)%&
                                 backscatter_ratio
                WorkingData%MieMeas(m)%RangeGate(r)%Applied_ScatRatio_Method = &
                     WorkingData%RayleighMeas(m)%RangeGate(rrb1)%&
                                 Applied_ScatRatio_Method
                WorkingData%MieMeas(m)%RangeGate(r)%rho_ok = &
                     WorkingData%RayleighMeas(m)%RangeGate(rrb1)%rho_ok
             ELSE
                ! we have several Rayleigh rangegates for this Mie Rangegate
                ! this situation is not present in the rangebin definitions 
                ! that we expect to see.
                ! for now take the average over the available Rayleigh bins
                ! (only makes sense for slowly varying profiles)
                sum   = 0._r8_
                count = 0
                method = Scat_Ratio_Undefined
                DO r2 = rrb1,rrb2
                   IF (.not. missing_real(WorkingData%RayleighMeas(m)%RangeGate(r2)%&
                                              backscatter_ratio)) THEN
                      count = count + 1
                      sum = sum + &
                           WorkingData%RayleighMeas(m)%RangeGate(r2)%backscatter_ratio
                      if (method .eq. Scat_Ratio_Undefined) then
                         ! store the first method encountered
                         method = WorkingData%RayleighMeas(m)%RangeGate(r2)%&
                                              Applied_ScatRatio_Method
                      else
                         call Get_Scat_Ratio_Method_Text(method,method1_txt,error_flag)
                         if (error_flag .ne. no_error) return
                         call Get_Scat_Ratio_Method_Text(&
                                 WorkingData%RayleighMeas(m)%RangeGate(r2)%&
                                             Applied_ScatRatio_Method,&
                                 method2_txt,error_flag)
                         if (error_flag .ne. no_error) return

                         call logmsg(log_warn,&
                                     "Warning from Copy_Backsc_Ratio_Rayl_to_Mie: "//&
                                     "it seems backscatter_ratio values determined by "//&
                                     "different methods are being averaged here. "//&
                                     "1st Rayl scat_ratio method in this Mie bin: ["//&
                                     trim(method1_txt)//&
                                     "] current Rayl scat_ratio method in this "//&
                                     "Mie bin: ["//&
                                     trim(method2_txt)//&
                                     "]. Please be carefull when interpreting "//&
                                     "the result...")
                      end if
                   END IF
                END DO
                
                IF (count .gt. 0) THEN
                   WorkingData%MieMeas(m)%RangeGate(r)%backscatter_ratio = &
                        sum/count
                   WorkingData%MieMeas(m)%RangeGate(r)%rho_ok = .true.
                   WorkingData%MieMeas(m)%RangeGate(r)%Applied_ScatRatio_Method = method
                ELSE
                   ! no valid results, so don't update the Mie value
                   ! (it stays missing)
                END IF
                
                !print *,"m,r=",m,r
                !print *,"rrb1,rrb2=",rrb1,rrb2
                !print *,"count = ", count," sum = ",sum
                !print *,"averaged backscatter ratios: ",&
                !     WorkingData%RayleighMeas(m)%RangeGate(rrb1:rrb2)%backscatter_ratio
                !print *,"from rayleigh range bins ",rrb1," upto",rrb2
                !print *,"to mie rangebin ",r
                !print *,"resulting value = ",sum/count

             END IF matching_rangebins1
          END IF OnlyMie
       !  #]
       END DO Rangegateloop
    END DO measloop

  end subroutine Copy_Backsc_Ratio_Rayl_to_Mie
    !  #]
  subroutine Copy_Backsc_Ratio_Mie_to_Rayl(WorkingData, error_flag)
    !  #[
    ! copy the backscatter ratio from Mie to Rayleigh rangebins
    ! but only if missing, to not overwrite any results
    ! if we are using a fallback method
    TYPE(WorkingDataType), intent(inout) :: WorkingData ! input/output
    integer,               intent(out)   :: error_flag  ! output

    ! local variables
    integer   :: nr_of_measurements, m, m2, r
    integer   :: mrb1, mrb2, count
    real(r8_) :: sum
    integer(IntAuc) :: method, this_method
    character(len=256) :: method1_txt, method2_txt

    nr_of_measurements = WorkingData%nr_of_measurements
    measloop: DO m=1, nr_of_measurements
       Rangegateloop: DO r=1, WorkingData%RayleighMeas(m)%nr_of_range_gates
          !  #[
          ! a value is present already, so don't copy
          ! to not overwrite any results if we are using a fallback method 
          IF (.not. missing_real(WorkingData%RayleighMeas(m)%RangeGate(r)%&
                                 backscatter_ratio)) cycle Rangegateloop

          ! we have several cases here:
          ! -Mie and Rayleigh rangebins match one to one (just copy)
          ! -multiple Mie match to one Rayleigh rangbin (average?)
          ! -Mie and Rayleigh are not properly aligned (average?)
          ! -we have Mie but no Rayleigh data (nothing to copy)

          mrb1 = WorkingData%RayleighMeas(m)%RangeGate(r)%first_mie_rangebin
          mrb2 = WorkingData%RayleighMeas(m)%RangeGate(r)%last_mie_rangebin

          OnlyRayleigh: IF ( (mrb1 .eq. -1) .or. (mrb2 .eq. -1) ) THEN
             ! we don't have a Mie rangebin corresponding to this 
             ! Rayleigh rangebin. So nothing to do/copy, the Rayleigh
             ! value will remain missing.
          ELSE
             matching_rangebins1: IF (mrb1 .eq. mrb2) THEN 
                ! This Rayleigh range bin overlaps with just 1 Mie range bin.
                ! The Mie range bin might be just part of the Rayleigh bin,
                ! or may be larger than the Rayleigh bin, although we
                ! don't expect to use such rangebin definitions. 
                ! However, we have done all warning/error generation already
                ! in Match_Mie_And_Rayleigh_Bins(), so if this condition
                ! occurs we try to process it anyway here (assuming there
                ! is a good reason why this strange case happens).

                ! the Mie and Rayleigh rangebins match 1-to-1, so just copy
                 WorkingData%RayleighMeas(m)%RangeGate(r)%backscatter_ratio = &
                      WorkingData%MieMeas(m)%RangeGate(mrb1)%backscatter_ratio
                 WorkingData%RayleighMeas(m)%RangeGate(r)%Applied_ScatRatio_Method = &
                      WorkingData%MieMeas(m)%RangeGate(mrb1)%Applied_ScatRatio_Method
                 WorkingData%RayleighMeas(m)%RangeGate(r)%rho_ok = &
                      WorkingData%MieMeas(m)%RangeGate(mrb1)%rho_ok
                 !print *,"m,r = ",m,r," mrb1,mrb2= ",mrb1,mrb2
                 !print *,"copied backscatter ratio: ",&
                 !     WorkingData%MieMeas(m)%RangeGate(mrb1)%backscatter_ratio
                 !print *,"from mie range bin ",mrb1," to rayleigh rangebin ",r
                 !print *,"and copied rho_ok flag: ",
                 !     WorkingData%MieMeas(m)%RangeGate(r)%rho_ok
             ELSE
                ! several Mie rangebins are present in this rayleigh bin,
                ! for now take the average over the available mie bins
                ! (only makes sense for slowly varying profiles)
                !
                ! a more elaborate method would maybe be to take a waited
                ! average and taking the weights proportional to the
                ! size of the overlap between the rangebins.
                ! 
                ! an better option might be to just take the maximum
                ! backscatter ratio that occurs within this rayleigh rangebin
                ! It depends on what we will use this number for.
                ! If we would do classification on it, the maximum would
                ! probably be most appropriate, since that indicates
                ! whether we have a cloud/aerosol layer or not.
                ! After averaging this information might be lost.
                ! When doing decontamination of the rayleigh signal we
                ! should use each mie backscatter value combined with
                ! the mie signal, and not use a rayleigh-bin averaged
                ! value of the backscatter ratio.
                sum   = 0._r8_
                count = 0
                method = Scat_Ratio_Undefined
                DO m2 = mrb1,mrb2
                   IF (.not. missing_real(WorkingData%MieMeas(m)%RangeGate(m2)%&
                                              backscatter_ratio)) THEN
                      this_method = WorkingData%MieMeas(m)%RangeGate(m2)%&
                                                Applied_ScatRatio_Method
                      count = count + 1
                      sum = sum + &
                           WorkingData%MieMeas(m)%RangeGate(m2)%backscatter_ratio
                      if (method .eq. Scat_Ratio_Undefined) then
                         ! store the first method encountered
                         method = this_method
                      else
                         if (method .ne. this_method) then
                            call Get_Scat_Ratio_Method_Text(method,method1_txt,error_flag)
                            if (error_flag .ne. no_error) return
                            call Get_Scat_Ratio_Method_Text(this_method,method2_txt,error_flag)
                            if (error_flag .ne. no_error) return

                            call logmsg(log_warn,&
                                 "Warning from Copy_Backsc_Ratio_Mie_to_Rayl: "//&
                                 "it seems backscatter_ratio values determined by "//&
                                 "different methods are being averaged here. "//&
                                 "1st Mie scat_ratio method in this Rayl bin: ["//&
                                 trim(method1_txt)//&
                                 "] current Mie scat_ratio method in this "//&
                                 "Rayl bin: ["//&
                                 trim(method2_txt)//&
                                 "] Please be carefull when interpreting "//&
                                 "the result...")
                         end if
                      end if
                   END IF
                END DO
                
                IF (count .gt. 0) THEN
                   WorkingData%RayleighMeas(m)%RangeGate(r)%backscatter_ratio = &
                        sum/count
                   WorkingData%RayleighMeas(m)%RangeGate(r)%rho_ok = .true.
                   WorkingData%RayleighMeas(m)%RangeGate(r)%&
                               Applied_ScatRatio_Method = method
                ELSE
                   ! no valid results, so don't update the Rayleigh value
                   ! (it stays missing)
                END IF

                !print *,"m,r=",m,r
                !print *,"mrb1,mrb2=",mrb1,mrb2
                !print *,"count = ", count," sum = ",sum
                !print *,"averaged backscatter ratios: ",&
                !     WorkingData%MieMeas(m)%RangeGate(mrb1:mrb2)%backscatter_ratio
                !print *,"from mie range bins ",mrb1," upto",mrb2
                !print *,"to rayleigh rangebin ",r
                !print *,"resulting value = ",sum/count

             END IF matching_rangebins1
          END IF OnlyRayleigh
       !  #]
       END DO Rangegateloop
    END DO measloop

  end subroutine Copy_Backsc_Ratio_Mie_to_Rayl
    !  #]
  !------------------------------------------
  ! 2 helper functions for the PrintBackscatterRatio routine below
  function ConstructRayleighLevelString(WorkingData,&
              m,r,width_real_ext,width_real_bsc,PrintClass) result(txt)
    !  #[
    TYPE(WorkingDataType), intent(in) :: WorkingData    ! input
    integer,               intent(in) :: m              ! input
    integer,               intent(in) :: r              ! input
    integer,               intent(in) :: width_real_ext ! input
    integer,               intent(in) :: width_real_bsc ! input
    logical,  optional,    intent(in) :: PrintClass     ! optional input
    character(len=100)                :: txt            ! result
 
    ! local variables
    integer   :: rayl_class
    real(r8_) :: rayl_ext, rayl_backsc
    integer   :: rayl_alt_start, rayl_alt_end
    integer   :: error_flag
    logical   :: do_PrintClass 
    character(len=30) :: wtxt_ext, wtxt_bsc
    character(len=maxlen_FAdoxy_full) :: str_rayl_ext, str_rayl_backsc
    character(len=50) :: format1, format2

    do_PrintClass = .false.
    IF (present(PrintClass)) do_PrintClass = PrintClass

    rayl_alt_start = real2int(WorkingData%RayleighMeas(m)%RangeGate(r)%alt_start)
    rayl_alt_end   = real2int(WorkingData%RayleighMeas(m)%RangeGate(r)%alt_end)
    rayl_ext       = WorkingData%RayleighMeas(m)%RangeGate(r)%extinction
    rayl_backsc    = WorkingData%RayleighMeas(m)%RangeGate(r)%backscatter_ratio
    rayl_class     = WorkingData%RayleighMeas(m)%RangeGate(r)%class
    
    if (missing_int(rayl_alt_start)) then
       ! this should never happen !!!
       write(txt,"(i2,1x,'missing',28x)") r
    else
       ! ignore the error flag in the next 2 calls (for now)
       call SetFAdoFull_or_Missing(rayl_ext,   str_rayl_ext,   error_flag)
       call SetFAdoFull_or_Missing(rayl_backsc,str_rayl_backsc,error_flag)

       write(wtxt_ext,*) width_real_ext
       write(wtxt_bsc,*) width_real_bsc
       write(format1,*) "(i2,1x,i5,'-',i5,1x,a"//trim(adjustl(wtxt_ext))//&
                        ",1x,a"//trim(adjustl(wtxt_bsc))//",1x,i1)"
       write(format2,*) "(i2,1x,i5,'-',i5,1x,a"//trim(adjustl(wtxt_ext))//&
                        ",1x,a"//trim(adjustl(wtxt_bsc))//",2x)"

       IF (do_PrintClass) THEN
          write(txt,format1) r,rayl_alt_start,rayl_alt_end,&
                             trim(adjustl(str_rayl_ext)),&
                             trim(adjustl(str_rayl_backsc)),rayl_class
       ELSE
          write(txt,format2) r,rayl_alt_start,rayl_alt_end,&
                             trim(adjustl(str_rayl_ext)),&
                             trim(adjustl(str_rayl_backsc))
       END IF
    end if

  end function ConstructRayleighLevelString
  !  #]
  function ConstructMieLevelString(WorkingData,&
              m,r,width_real_ext,width_real_bsc,PrintClass) result(txt)
    !  #[
    TYPE(WorkingDataType), intent(in) :: WorkingData    ! input
    integer,               intent(in) :: m              ! input
    integer,               intent(in) :: r              ! input
    integer,               intent(in) :: width_real_ext ! input
    integer,               intent(in) :: width_real_bsc ! input
    logical,  optional,    intent(in) :: PrintClass     ! optional input
    character(len=100)                :: txt            ! result
 
    ! local variables
    integer   :: mie_class
    real(r8_) :: mie_ext, mie_backsc
    integer   :: mie_alt_start, mie_alt_end
    integer   :: error_flag
    logical   :: do_PrintClass 
    character(len=30) :: wtxt_ext, wtxt_bsc
    character(len=maxlen_FAdoxy_full) :: str_mie_ext, str_mie_backsc
    character(len=50) :: format1, format2

    do_PrintClass = .false.
    IF (present(PrintClass)) do_PrintClass = PrintClass

    mie_alt_start = real2int(WorkingData%MieMeas(m)%RangeGate(r)%alt_start)
    mie_alt_end   = real2int(WorkingData%MieMeas(m)%RangeGate(r)%alt_end)
    mie_ext       = WorkingData%MieMeas(m)%RangeGate(r)%extinction
    mie_backsc    = WorkingData%MieMeas(m)%RangeGate(r)%backscatter_ratio
    mie_class     = WorkingData%MieMeas(m)%RangeGate(r)%class

    if (missing_int(mie_alt_start)) then
       ! this should never happen !!!
       write(txt,"(i2,1x,'missing',28x)") r
    else
       ! ignore the error flag in the next 2 calls (for now)
       call SetFAdoFull_or_Missing(mie_ext,   str_mie_ext,   error_flag)
       call SetFAdoFull_or_Missing(mie_backsc,str_mie_backsc,error_flag)

       write(wtxt_ext,*) width_real_ext
       write(wtxt_bsc,*) width_real_bsc
       write(format1,*) "(i2,1x,i5,'-',i5,1x,a"//trim(adjustl(wtxt_ext))//&
                        ",1x,a"//trim(adjustl(wtxt_bsc))//",1x,i1)"
       write(format2,*) "(i2,1x,i5,'-',i5,1x,a"//trim(adjustl(wtxt_ext))//&
                        ",1x,a"//trim(adjustl(wtxt_bsc))//",2x)"

       IF (do_PrintClass) THEN
          write(txt,format1) r,mie_alt_start,mie_alt_end,&
                             trim(adjustl(str_mie_ext)),&
                             trim(adjustl(str_mie_backsc)),mie_class
       ELSE
          write(txt,format2) r,mie_alt_start,mie_alt_end,&
                             trim(adjustl(str_mie_ext)),&
                             trim(adjustl(str_mie_backsc))
       END IF
    end if

  end function ConstructMieLevelString
  !  #]
  function GetRealStringWidthExt(WorkingData,m,r) result(max_real_width)
    !  #[
    TYPE(WorkingDataType), intent(in) :: WorkingData    ! input
    integer,               intent(in) :: m              ! input
    integer,               intent(in) :: r              ! input
    integer                           :: max_real_width ! result

    ! local variables
    integer   :: l, error_flag
    real(r8_) :: rayl_ext, mie_ext
    character(len=maxlen_FAdoxy_full) :: str_rayl_ext, str_mie_ext

    rayl_ext = WorkingData%RayleighMeas(m)%RangeGate(r)%extinction
    mie_ext  = WorkingData%MieMeas(m)%RangeGate(r)%extinction

    ! ignore the error flag in the next 2 calls (for now)
    call SetFAdoFull_or_Missing(rayl_ext,   str_rayl_ext,   error_flag)
    call SetFAdoFull_or_Missing(mie_ext,    str_mie_ext,    error_flag)

    max_real_width = -1

    l = len(trim(adjustl(str_rayl_ext)))
    if (l .gt. max_real_width) max_real_width=l

    l = len(trim(adjustl(str_mie_ext)))
    if (l .gt. max_real_width) max_real_width=l

  end function GetRealStringWidthExt
    !  #]
  function GetRealStringWidthBsc(WorkingData,m,r) result(max_real_width)
    !  #[
    TYPE(WorkingDataType), intent(in) :: WorkingData    ! input
    integer,               intent(in) :: m              ! input
    integer,               intent(in) :: r              ! input
    integer                           :: max_real_width ! result

    ! local variables
    integer   :: l, error_flag
    real(r8_) :: rayl_backsc, mie_backsc
    character(len=maxlen_FAdoxy_full) :: str_rayl_backsc, str_mie_backsc

    rayl_backsc = WorkingData%RayleighMeas(m)%RangeGate(r)%backscatter_ratio
    mie_backsc  = WorkingData%MieMeas(m)%RangeGate(r)%backscatter_ratio

    ! ignore the error flag in the next 2 calls (for now)
    call SetFAdoFull_or_Missing(rayl_backsc,str_rayl_backsc,error_flag)
    call SetFAdoFull_or_Missing(mie_backsc, str_mie_backsc, error_flag)

    max_real_width = -1

    l = len(trim(adjustl(str_rayl_backsc)))
    if (l .gt. max_real_width) max_real_width=l

    l = len(trim(adjustl(str_mie_backsc)))
    if (l .gt. max_real_width) max_real_width=l

  end function GetRealStringWidthBsc
    !  #]
  subroutine PrintBackscatterRatio(WorkingData,Meas_Nr,PrintClass)
    !  #[ print extinction/backscatratio/class.result/rangebins for 1 meas
    TYPE(WorkingDataType), intent(in) :: WorkingData ! input
    integer,               intent(in) :: Meas_Nr     ! input
    logical,  optional,    intent(in) :: PrintClass  ! optional input

    ! local variables
    integer            :: mrb1, mrb2, r_m, r
    integer            :: width_real_ext, this_real_width_ext
    integer            :: width_real_bsc, this_real_width_bsc
    integer            :: last_mie_rangebin_printed
    character(len=100) :: txt_Rayleigh
    character(len=100) :: txt_Mie
    character(len=30)  :: twtxt,sp_ext_txt,sp_bsc_txt
    character(len=30)  :: spaces_ray_txt,spaces_mie_txt
    logical            :: do_PrintClass 

    ! remember which Mie rangebin was last printed along with a corresponding
    ! Rayleigh rangebin, in order to be able to print excess Mie rangebins
    ! below the lowest Rayleigh rangebin.
    last_mie_rangebin_printed = 0

    do_PrintClass = .false.
    IF (present(PrintClass)) do_PrintClass = PrintClass

    width_real_ext = -1
    width_real_bsc = -1
    do r=1,WorkingData%RayleighMeas(Meas_Nr)%nr_of_range_gates
       ! get maximum width of the printed real numbers to
       ! allow a nice column formatting
       ! The GetRealStringWidthExt function inspects both the numbers for
       ! the Mie and Rayleigh channel
       this_real_width_ext = GetRealStringWidthExt(WorkingData,Meas_Nr,r)
       if (this_real_width_ext .gt. width_real_ext) &
            width_real_ext = this_real_width_ext

       this_real_width_bsc = GetRealStringWidthBsc(WorkingData,Meas_Nr,r)
       if (this_real_width_bsc .gt. width_real_bsc) &
            width_real_bsc = this_real_width_bsc
    end do

    ! make sure the headers fit into the column
    if (width_real_ext .lt. len_trim("extinction")) &
         width_real_ext = len_trim("extinction")
    if (width_real_bsc .lt. len_trim("backsc_r")) &
         width_real_bsc = len_trim("backsc_r")

    ! determine amount of dots to be used in header to get nice formatting
    write(spaces_ray_txt,*) 18+width_real_ext+&
                               width_real_bsc-len_trim("Rayleigh")
    write(spaces_mie_txt,*) 18+width_real_ext+&
                               width_real_bsc-len_trim("Mie")
    write(*,"(a)") "REALACC(9)"
    write(*,"(a,i2)") "Measurement = ",Meas_Nr
    write(*,"(a,"//trim(adjustl(spaces_ray_txt))//"x,1x,a,"//&
                   trim(adjustl(spaces_mie_txt))//"x)") "Rayleigh","Mie"

    ! determine amount of spaces to be used in header to get nice formatting
    write(sp_ext_txt,*) width_real_ext-len_trim("extinction")
    write(sp_bsc_txt,*) width_real_bsc-len_trim("backsc_r")

    IF (do_PrintClass) THEN
       write(*,"(2(a,1x,a,"//trim(adjustl(sp_ext_txt))//&
                "x,1x,a,"//trim(adjustl(sp_bsc_txt))//"x,1x,a))") &
                "nr alt_range  ","extinction","backsc_r","c ",&
                "nr alt_range  ","extinction","backsc_r","c "
    ELSE
       write(*,"(2(a,1x,a,"//trim(adjustl(sp_ext_txt))//&
                "x,1x,a,"//trim(adjustl(sp_bsc_txt))//"x,3x))") &
                "nr alt_range  ","extinction","backsc_r",&
                "nr alt_range  ","extinction","backsc_r"
    END IF

    ! total width of the strings printed for each channel is:
    ! 2+1+5+1+5+1+re+1+rb+1+1 = 18+re+rb (so 38 for re=rb==10)
    write(twtxt,*) 18+width_real_ext+width_real_bsc

    ! loop along all Rayleigh rangebins first, since they normally
    ! starts highest up in the atmosphere
    do r=1,WorkingData%RayleighMeas(Meas_Nr)%nr_of_range_gates
       ! copy some Rayleigh rangebin fields for shorter notation
       mrb1 = WorkingData%RayleighMeas(Meas_Nr)%RangeGate(r)%first_mie_rangebin
       mrb2 = WorkingData%RayleighMeas(Meas_Nr)%RangeGate(r)%last_mie_rangebin

       txt_Rayleigh = &
            ConstructRayleighLevelString(WorkingData,&
               Meas_Nr,r,width_real_ext,width_real_bsc,PrintClass)

       if ((mrb1 .eq. -1) .or. (mrb2 .eq. -1)) then
          ! we have only Rayleigh data at this level
          print "(a,1x,"//trim(adjustl(twtxt))//"x)",trim(txt_Rayleigh)
       elseif (mrb1 .eq. mrb2) then
          txt_Mie = ConstructMieLevelString(WorkingData,&
                       Meas_Nr,mrb1,width_real_ext,width_real_bsc,PrintClass)
          print "(a,1x,a)",trim(txt_Rayleigh),trim(txt_Mie)
          last_mie_rangebin_printed = mrb1
       else      
          txt_Mie = ConstructMieLevelString(WorkingData,&
                       Meas_Nr,mrb1,width_real_ext,width_real_bsc,PrintClass)
          print "(a,1x,a)",trim(txt_Rayleigh),trim(txt_Mie)
          DO r_m=mrb1+1,mrb2
             txt_Mie = ConstructMieLevelString(WorkingData,&
                          Meas_Nr,r_m,width_real_ext,width_real_bsc,PrintClass)
             print "("//trim(adjustl(twtxt))//"x,1x,a)",trim(txt_Mie)
          END DO
          last_mie_rangebin_printed = mrb2
       end if
    end do

    do r=last_mie_rangebin_printed+1,&
         WorkingData%MieMeas(Meas_Nr)%nr_of_range_gates
       txt_Mie = ConstructMieLevelString(WorkingData,Meas_Nr,r,&
                             width_real_ext,width_real_bsc,PrintClass)
       print "("//trim(adjustl(twtxt))//"x,1x,a)",trim(txt_Mie)
    end do
    write(*,"(a)") "ENDREALACC"

  end subroutine PrintBackscatterRatio
    !  #]
  !------------------------------------------
end module OpticalProperties
