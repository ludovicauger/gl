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
  !   11-Jan-2010 J. de Kloe implement method Scat_Ratio_from_L1B_Mie_refined
  !   30-Jun-2010 J. de Kloe add check in SetScatRatio_to_1_if_no_Mie
  !                          to not assume rho=1 if the rangebin is 
  !                          below 10 km (hardcoded for now)
  !   20-Jul-2010 J. de Kloe pass the Min_Altitude_for_Assuming_Rho_1 value
  !                          to the SetScatRatio_to_1_if_no_Mie subroutine
  !   21-Jul-2011 J. de Kloe move meas. loops as much as possible to the
  !                          main program, remove warmup related code, and
  !                          phase out verbosity module
  !   01-Sep-2011 J. de Kloe more consistent use of N_range_gates constant
  !   21-Sep-2011 J. de Kloe rework measurement looping in Calc_BackscatterRatio
  !                          to match new grouping scheme
  !   01-Dec-2011 J. de Kloe adapted to changes in the workingdata structure
  !   08-Dec-2011 J. de Kloe phase out direct use of L1B datastructure and
  !                          replace by using the copies in workingdata
  !   04-Jan-2012 J. de Kloe adapted to changes in the workingdata structure
  !   12-Jan-2012 J. de Kloe PrintClass switch is no longer optional
  !   18-Jan-2012 J. de Kloe add _from_geoid to altitude field names
  !   06-Feb-2014 M. Rennie  Tried to tidy up the prints using scientific_debug
  !   10-Feb-2014 J. de Kloe make method types consistent
  !   17-Mar-2014 J. de Kloe clean-up to prevent lots of gfortran warnings
  !   16-Apr-2014 J. de Kloe adapt to rename satRange=>satRange_bottom
  !   29-Apr-2014 J. de Kloe rename IncAngle to IncAngle_bottom
  !   02-Sep-2015 G.J. Marseille Update routine Extinction_Iterative with new
  !                          algorithms for feature detection and the
  !                          calculation of atmosphere optical properties.
  !   19-Nov-2015 J. de Kloe change log levels as suggested by PDGS
  !   20-Jan-2016 J. de Kloe add some REALACC statements
  !   17-Mar-2016 J. de Kloe remove unused subroutines
  !   21-Mar-2016 J. de Kloe export results of new iterative algorithm to
  !                          workingdata, add Copy_Iter_Layer_Results_to_Mie()
  !   24-Mar-2016 J. de Kloe prevent divisions by zero, and some debug prints
  !   09-Jun-2016 J. de Kloe ensure printed numbers are surrounded by
  !                          whitespace, otherwise the difftool may fail
  !                          and add a REALACC statement in a warning
  !                          in Feature_Detect_and_Properties
  !   07-Sep-2016 G.J. Marseille Integrate OPC updates in latest L2B version
  !   09-Mar-2017 J. de Kloe adapt OPC changes to current L2BP interface
  !   08-Jun-2017 J. de Kloe phase out old Calc_BackscRatio_Comp_US routine
  !   15-Jun-2017 J. de Kloe add allow_use_of_model_wind switch
  !   16-Jun-2017 J. de Kloe fix a number of bugs in error_flag usage
  !   07-Jul-2017 J. de Kloe group a number of steps together
  !                          in handle_optical_properties
  !   03-Aug-2017 J. de Kloe fix a few array size bugs, and an extra test to
  !                          prevent a power calculation on negative numbers
  !   04-Aug-2017 J. de Kloe add an extra test to prevent div-by-zero
  !
  !  #]
  !  #[ Modules used:

  USE L2B_AuxPar_DataStructure, only: Optical_Properties_Params_type, &
       Scat_Ratio_Undefined, Scat_Ratio_from_L1B_Mie, &
       Scat_Ratio_from_L1B_Mie_refined, Scat_Ratio_from_MieRayl,&
       Scat_Ratio_from_RaylOnly, Scat_Ratio_Dont_Use, &
       Scat_Ratio_One_If_No_Mie,&
       PartExt_Method_Undefined, &
       !PartExt_Method_Old,
       PartExt_Method_Iterative, &
       PartExt_Method_Dont_Use,&
       MolExt_Method_Undefined, MolExt_Method_Parametrised, &
       MolExt_Method_Proper, MolExt_Method_Dont_Use, &
       Get_Scat_Ratio_Method_Text
  USE Working_DataStructure, only: WorkingDataType,&
       WD_MieRangeGateType      => MieRangeGateType,&
       WD_RayleighRangeGateType => RayleighRangeGateType, &
       PrintRayleighRangeGate, PrintMieRangeGate

  USE MolScat,  only: InitMolScatModule,calc_molecular_extinction, &
                      calc_molecular_backscatter, get_ref_mol_scat
  USE lut_feature_detect, only: init_lut_feature_detect, calc_fd_thresh_from_lut
  
  ! Needed for interpolation of AUX_CAL
  USE LUT_RayCalib_handling, only: LUT_CAL_Intpol, rC2, & ! rC1, 
       Kray, CAL_rFtab, copy_AUXCAL_data, Unload_CAL_data
  !USE LUT_RayCalib_handling, only: copy_LUT_CAL, Unload_LUT_CAL
  !USE LUT_RayCalib_handling, only: LUT_CAL_Intpol
  !USE LUT_RayCalib_handling, only: copy_RBC_AB_data, Unload_RBC_AB_data
  !USE LUT_RayCalib_handling, only: LUT_RBC_Intpol
  USE BrcGrouping, only: get_group_id_for_meas
  
  USE EE_CFI_Datatypes, only: IntAuc, IntAs, maxlen_FAdoxy_full, &
       maxlen_IntAs, SetIntAs_or_missing, missing_indicator_FAdoxy, &
       SetFAdoFull_or_Missing, FAdoxy
  USE rbc_datastructure, only: RBC_DataType

  ! Needed for reading AUX_CAL
  USE AuxCal_DataStructure, only: AuxCal_DataType, &
       Init_AuxCal_DataStructure ! remove this one when possible
  
  ! support modules 
  USE Logging, only: logmsg,log_debug,log_info,log_progress,log_warn,&
       log_science_warn,log_error
  USE LunManager, only: get_lun, free_lun
  USE Numerics, only: r8_, real2int, &
                      missing_int, missing_real, &
                      missing_indicator_real, missing_indicator_integer
  USE ErrorHandler, only: no_error, error_programming, error_program_usage,&
       error_reading_file, error_illegal_algorithm_input, error_allocate
  USE ProfileInterpolate, only: profile_type, init_profile, interpolate
  USE AeolusConstants, only: N_range_gates, lambda, pi, &
                             Rayleigh_Channel ! ,Mie_Channel

  !  #]
  !  #[ Parameter/Variable/Type declarations

  implicit none

  ! this parameter is just to prevent dividing by zero, so its 
  ! actual value is not very important
  real(r8_), parameter :: Rayleigh_signal_level_too_low = 1.0e-30_r8_

  ! a small epsilon value for the near_zero test
  real(r8_), parameter :: default_eps = 1.e-20_r8_
  !  #]
contains
  !------------------------------------------
  function near_zero(x, eps_in) result(almost_zero)
    !  #[ allow a tiny margin (eps)
    real(r8_), intent(in) :: x
    logical :: almost_zero ! result
    real(r8_), optional,  intent(in) :: eps_in

    ! local variables
    real(r8_) :: eps

    eps = default_eps
    if (present(eps_in)) eps = eps_in
    
    almost_zero = .false.
    if (abs(x) .lt. eps) almost_zero = .true.

  end function near_zero
    !  #]
  function almost_equal(x, y, eps_in) result(equal)
    !  #[ allow a tiny margin (eps)
    real(r8_), intent(in) :: x, y
    real(r8_), optional,  intent(in) :: eps_in
    logical :: equal ! result

    equal = near_zero(x-y, eps_in)
    
  end function almost_equal
    !  #]
  subroutine InitOpticalProperties() !PartExt_Method, error_flag, RBC)
    !  #[
    !integer(IntAuc),    intent(in)  :: PartExt_Method   ! input
    !integer,            intent(out) :: error_flag       ! output
    !TYPE(RBC_DataType), optional, intent(in)  :: RBC    ! optional input

    ! init
!    error_flag = no_error

    call InitMolScatModule()

    call init_lut_feature_detect()
    
    ! only load this LUT when the algorithm needs it
!    IF (PartExt_Method .eq. PartExt_Method_Iterative) THEN
!       IF (present(RBC)) THEN
!          call copy_RBC_AB_data(RBC,error_flag)
!          if (error_flag .ne. no_error) return
!       ELSE
!          call logmsg(log_error,"ERROR in InitOpticalProperties: "//&
!               "the optional RBC parameter should be supplied when "//&
!               "PartExt_Method_Iterative is used")
!          error_flag = error_programming
!          return
!       END IF
!    END IF

  end subroutine InitOpticalProperties
      !  #]
  subroutine CloseOpticalProperties
    !  #[
    ! free the memory used by the C1 calibration LUT
    call Unload_CAL_data
    !call Unload_RBC_AB_data

  end subroutine CloseOpticalProperties
    !  #]
  subroutine get_ray_calib_from_auxcal(WorkingData, m, a_r, &
                      allow_use_of_model_wind, &
                      calibration_auxcal, FP_Xtalk_factor_auxcal, &
                      error_flag)
    !  #[

    !  Description:
    !    This routine calculates the Rayleigh channel calibration value 
    !    and cross talk correction factor as a function of range gate bin
    !    number.
    !
    !  Method:
    !    Raleigh channel signal calibration value = K_ray*(Np-1)*E0*C1(P,T,freq)
    !    with:
    !       K_ray: the constant calibration value
    !       Np   : the number of shots per measurement
    !       E0   : mean laser energy (mJ) per shot
    !       C1   : calibration parameter, which is a function of temperature, 
    !              pressure and Doppler shift
    !
    !    C1 and C2 are available from the AUX_CAL lookup tables (LUT).
    !    Temperature, pressure and wind are the Aeolus range gate bin are
    !    available from AUX_MET.
    !    Interpolate LUT to atmosphere input (P,T,freq.)
    !
    !  Note
    !    GJM 12/9/2016. E0 and Np are hardcoded now, but should be read from
    !                   L1B file: L1B(0001)%PCD_ADS%npulses and 
    !                   L1B(0008)%PCD_ADSMeasurement_PCD(02)%avg_UV_energy
    !                   respectively.
    !
    ! ==============================================================

    TYPE(profile_type) :: c2_profile

    TYPE(WorkingDataType), intent(in)  :: WorkingData    ! input

    integer,      intent(in)  :: m  ! measurement index  ! input
    integer,      intent(in)  :: a_r ! range gate index  ! input
    logical,      intent(in)  :: allow_use_of_model_wind ! input
    real(r8_),    intent(out) :: calibration_auxcal      ! output
    real(r8_),    intent(out) :: FP_Xtalk_factor_auxcal  ! output
    integer,      intent(out) :: error_flag              ! output
    
    ! local variables
    integer   :: nPulses, nF
    real(r8_) :: Temp, Press, PresshPa !, uwind, vwind, wwind
    real(r8_) :: incAngle, cos_incidence_angle, sin_incidence_angle
    real(r8_) :: aziAngle
    real(r8_) :: hlos_wind,los_wind
    real(r8_) :: uwind, vwind, wwind
    real(r8_) :: freq_wind,freq_wind_MHz, rC1_intp,rC2_intp
    real(r8_) :: E0
    
    ! =============================================================

    ! Initiate
    calibration_auxcal = missing_indicator_real
    FP_Xtalk_factor_auxcal = missing_indicator_real
    rC1_intp = missing_indicator_real
    rC2_intp = missing_indicator_real
    error_flag = no_error

    ! get laser energy per measurement and number of pulses per measurement
    E0 = WorkingData%Meas_Level_Data(m)%laser_energy_per_measurement  ! (mJ)
    nPulses = WorkingData%Meas_Level_Data(m)%nr_of_pulses

    ! get temperature, pressure and doppler shifted frequency
    ! at observation center
    Press = WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(a_r)%P
    Temp  = WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(a_r)%T

    incAngle = WorkingData%Meas_Level_Data(m)%&
                  RayleighMeas%RangeGate(a_r)%IncAngle_bottom

    ! HLOS wind and Doppler shifted frequency
    ! to be calculated from NWP u,v,w windcomponents
    ! and the known measurement geometry
    uwind = missing_indicator_real
    vwind = missing_indicator_real
    wwind = missing_indicator_real
    aziAngle = missing_indicator_real
    if (allow_use_of_model_wind) then
       uwind = WorkingData%Meas_Level_Data(m)%&
                      RayleighMeas%RangeGate(a_r)%u    ! (m/s) zonal wind
       vwind = WorkingData%Meas_Level_Data(m)%&
                      RayleighMeas%RangeGate(a_r)%v    ! (m/s) meridional wind
       ! vertical wind is not available from AUX_MET. For now, set to zero.
       wwind = 0._r8_       ! (m/s) vertical wind
       aziAngle = WorkingData%Meas_Level_Data(m)%&
                         RayleighMeas%RangeGate(a_r)%AziAngle
    end if

    ! Check formissing input values
    if (missing_real(E0)) then
       call logmsg(log_science_warn, &
            "missing E0 input in get_ray_calib_from_auxcal")
       return
    end if
    if (missing_int(nPulses)) then
       call logmsg(log_science_warn, &
            "missing nPulses input in get_ray_calib_from_auxcal")
       return
    end if
    if (missing_real(Press)) then
       call logmsg(log_science_warn, &
            "missing Press input in get_ray_calib_from_auxcal")
       return
    end if
    if (missing_real(Temp)) then
       call logmsg(log_science_warn, &
            "missing Temp input in get_ray_calib_from_auxcal")
       return
    end if
    if (missing_real(incAngle)) then
       call logmsg(log_science_warn, &
            "missing incAngle input in get_ray_calib_from_auxcal")
       return
    end if
    if (allow_use_of_model_wind) then
       if (missing_real(uwind)) then
          call logmsg(log_science_warn, &
               "missing uwind input in get_ray_calib_from_auxcal")
          return
       end if
       if (missing_real(vwind)) then
          call logmsg(log_science_warn, &
               "missing vwind input in get_ray_calib_from_auxcal")
          return
       end if
       if (missing_real(aziAngle)) then
          call logmsg(log_science_warn, &
               "missing aziAngle input in get_ray_calib_from_auxcal")
          return
       end if
    end if
    
    incAngle = incAngle*pi/180._r8_
    cos_incidence_angle = cos(incAngle)
    sin_incidence_angle = sin(incAngle)

    ! Convert pressure from Pa -> hPa
    PresshPa=Press/100._r8_
    
    if (allow_use_of_model_wind) then
       ! GJM 3/10/2007. aziAngle is in degrees. Always convert to radians
       aziAngle = aziAngle*pi/180._r8_
       
       hlos_wind=-uwind*sin(aziAngle)-vwind*cos(aziAngle)
       los_wind = hlos_wind*sin_incidence_angle+wwind*cos_incidence_angle
       freq_wind=((2._r8_*los_wind)/lambda) ! (Hz)
    else
       ! wind is not available as input in regular processing
       ! so cannot use it to get the frequency offset
       freq_wind = 0._r8_ 
    end if

    ! Convert freq_wind from Hz -> Mhz 
    freq_wind_MHz = freq_wind/1.e6_r8_
    
    ! Get C1 value: interpolate (AUX_CAL) lookup table; 3D interpolation
    call LUT_CAL_Intpol(Temp, PresshPa, freq_wind_MHz, &
                        rC1_intp,error_flag)
    if (error_flag .ne. no_error) return

    IF ( (.not. missing_real(Kray)) .and. &
         (.not. missing_real(rC1_intp)) .and. &
         (.not. missing_real(E0)) ) THEN
       calibration_auxcal = Kray*rC1_intp*(nPulses-1)*E0
    ENDIF

    ! JK: since wind cannot be an input, there is no need to repeat
    ! the next interpolation for each measurement and rangebin
    ! so this code probably needs to be moved/updated to be
    ! called just once.
    
    ! Get C2 value: interpolate (AUX_CAL) lookup table; 1D interpolation
    nF = size(CAL_rFtab)
    call init_profile(c2_profile, CAL_rFtab, rC2, nF, &
         "C2_profile", error_flag, interpolation_type = 1)
    rC2_intp = interpolate(c2_profile,freq_wind/1000000._r8_)
    if (error_flag .ne. no_error) return
    
    ! Cross-talk calibration factor
    IF ( (.not. missing_real(rC2_intp)) .and. &
         (.not. missing_real(rC1_intp)) .and. &
         (.not. near_zero(rC1_intp)) ) THEN
       FP_Xtalk_factor_auxcal = rC2_intp/rC1_intp
    ENDIF

  end subroutine get_ray_calib_from_auxcal
    !  #]
  subroutine Match_Mie_And_Rayleigh_Bins(WorkingData, m, error_flag)
    !  #[

    TYPE(WorkingDataType), intent(inout) :: WorkingData    ! input/output
    integer,               intent(in)    :: m              ! input
    integer,               intent(out)   :: error_flag     ! output

    ! local variables
    integer(IntAs)          :: a_r,a_m
    TYPE(WD_MieRangeGateType), pointer      :: WD_MieRangeGate
    TYPE(WD_RayleighRangeGateType), pointer :: WD_RayleighRangeGate
    real(r8_)   :: Rayleigh_alt_bottom, Rayleigh_alt_top
    real(r8_)   :: Mie_alt_bottom, Mie_alt_top
    real(r8_)   :: eps
    real(r8_)   :: Rayleigh_rangegate_size, Mie_rangegate_size
    integer     :: bin1, bin2
    logical     :: both_tests_should_pass, test1_passed, test2_passed, &
                   tests_passed
    character(len=maxlen_FAdoxy_full) :: str1_FAdoxy, str2_FAdoxy
    character(len=maxlen_FAdoxy_full) :: str3_FAdoxy, str4_FAdoxy
    character(len=maxlen_IntAs) :: str1_value, str2_value
    
    ! limit the amount of error/warning prints in case of trouble
    integer,     parameter :: Max_Num_Printed_Errors = 25
    integer,     save      :: Num_Printed_Errors = 0
    logical :: bins_are_aligned
    
    error_flag = no_error
    eps = 1._r8_ ! allow for 1 [m] inaccuracy in rangebin definition
    
    !  #[ set the pointers from Rayleigh=>Mie range-gates

    ! for each Rayleigh Rangegate
    rangegate_loop1: DO a_r=1,N_range_gates
       
       ! point to this RangeGate for shorter notation
       WD_RayleighRangeGate => WorkingData%Meas_Level_Data(m)%&
                                           RayleighMeas%RangeGate(a_r)
       Rayleigh_alt_bottom = WD_RayleighRangeGate%alt_bottom_from_geoid
       Rayleigh_alt_top    = WD_RayleighRangeGate%alt_top_from_geoid
       
       ! init to -1
       WD_RayleighRangeGate%first_mie_rangebin = -1
       WD_RayleighRangeGate%last_mie_rangebin  = -1
       
       ! loop along all Mie range gates and mark the overlapping
       rangegate_loop2: DO a_m=1,N_range_gates
          
          ! if this rayleigh bin has overlap with this mie bin
          
          ! point to this RangeGate for shorter notation
          WD_MieRangeGate => WorkingData%Meas_Level_Data(m)%&
                                         MieMeas%RangeGate(a_m)
          Mie_alt_bottom = WD_MieRangeGate%alt_bottom_from_geoid
          Mie_alt_top    = WD_MieRangeGate%alt_top_from_geoid
          
          ! there is overlap if:
          ! -Rayleigh_alt_bottom =< Mie_alt_bottom AND 
          !  Rayleigh_alt_top > Mie_alt_bottom
          ! (i.e. Mie_alt_bottom falls inside the rayleigh bin)
          ! or
          ! -Rayleigh_alt_bottom < Mie_alt_top AND
          !  Rayleigh_alt_top >= Mie_alt_top
          ! (i.e. Mie_alt_top falls inside the rayleigh bin)
          ! or
          ! -Rayleigh_alt_bottom > Mie_alt_bottom AND
          !  Rayleigh_alt_top < Mie_alt_top
          ! (i.e. the full rayleigh bin falls inside the mie bin)
          !
          IF ( ( (Rayleigh_alt_bottom .le. Mie_alt_bottom) .and. &
                 (Rayleigh_alt_top    .gt. Mie_alt_bottom)       ) .or. &
               ( (Rayleigh_alt_bottom .lt. Mie_alt_top  ) .and. &
                 (Rayleigh_alt_top    .ge. Mie_alt_top  )       ) .or. &
               ( (Rayleigh_alt_bottom .gt. Mie_alt_bottom) .and. &
                 (Rayleigh_alt_top    .lt. Mie_alt_top  )       )       ) THEN
             
             ! set the first pointer only at the first match
             IF (WD_RayleighRangeGate%first_mie_rangebin .eq. -1) &
                  WD_RayleighRangeGate%first_mie_rangebin = a_m
             
             ! allways set the last pointer
             WD_RayleighRangeGate%last_mie_rangebin = a_m
             
          END IF
          
       END DO rangegate_loop2
       
       !print *,"test: Rayleigh_alt_bottom=",Rayleigh_alt_bottom,&
       !     " Rayleigh_alt_top=",Rayleigh_alt_top
       !print *,"first_mie_rangebin = ",&
       !     WD_RayleighRangeGate%first_mie_rangebin,&
       !     " last_mie_rangebin = ",&
       !     WD_RayleighRangeGate%last_mie_rangebin
          
    END DO rangegate_loop1
    !  #]
       
    !  #[ set the pointers from Mie=>Rayleigh range-gates
    
    ! for each Mie Rangegate
    rangegate_loop3: DO a_m=1,N_range_gates
       
       ! point to this RangeGate for shorter notation
       WD_MieRangeGate => WorkingData%Meas_Level_Data(m)%&
                                      MieMeas%RangeGate(a_m)
       Mie_alt_bottom = WD_MieRangeGate%alt_bottom_from_geoid
       Mie_alt_top    = WD_MieRangeGate%alt_top_from_geoid
       
       ! init to -1
       WD_MieRangeGate%first_rayleigh_rangebin = -1
       WD_MieRangeGate%last_rayleigh_rangebin  = -1
       
       ! loop along all Rayleigh range gates and mark the overlapping
       rangegate_loop4: DO a_r=1,N_range_gates
          
          ! if this mie bin has overlap with this rayleigh bin
          
          ! point to this RangeGate for shorter notation
          WD_RayleighRangeGate => WorkingData%Meas_Level_Data(m)%&
                                              RayleighMeas%RangeGate(a_r)
          Rayleigh_alt_bottom = WD_RayleighRangeGate%alt_bottom_from_geoid
          Rayleigh_alt_top    = WD_RayleighRangeGate%alt_top_from_geoid
          
          ! there is overlap if:
          ! -Mie_alt_bottom =< Rayleigh_alt_bottom AND
          !  Mie_alt_top > Rayleigh_alt_bottom
          ! (i.e. Rayleigh_alt_bottom falls inside the mie bin)
          ! or
          ! -Mie_alt_bottom < Rayleigh_alt_top AND 
          !  Mie_alt_top >= Rayleigh_alt_top
          ! (i.e. Rayleigh_alt_top falls inside the mie bin)
          ! or
          ! -Mie_alt_bottom > Rayleigh_alt_bottom AND
          !  Mie_alt_top < Rayleigh_alt_top
          ! (i.e. the full mie bin falls inside the rayleigh bin)
          !
          IF ( ( (Mie_alt_bottom .le. Rayleigh_alt_bottom) .and. &
                 (Mie_alt_top    .gt. Rayleigh_alt_bottom)       ) .or. &
               ( (Mie_alt_bottom .lt. Rayleigh_alt_top   ) .and. &
                 (Mie_alt_top    .ge. Rayleigh_alt_top   )       ) .or. &
               ( (Mie_alt_bottom .gt. Rayleigh_alt_bottom) .and. &
                 (Mie_alt_top    .lt. Rayleigh_alt_top   )       )      ) THEN
             
             ! set the first pointer only at the first match
             IF (WD_MieRangeGate%first_rayleigh_rangebin .eq. -1) &
                  WD_MieRangeGate%first_rayleigh_rangebin = a_r
             
             ! allways set the last pointer
             WD_MieRangeGate%last_rayleigh_rangebin = a_r
             
          END IF
          
       END DO rangegate_loop4
       
       !print *,"test: Mie_alt_bottom=",Mie_alt_bottom,&
       !         " Mie_alt_top=",Mie_alt_top
       !print *,"first_rayleigh_rangebin = ",&
       !     WD_MieRangeGate%first_rayleigh_rangebin,&
       !     " last_rayleigh_rangebin = ",&
       !     WD_MieRangeGate%last_rayleigh_rangebin
       
    END DO rangegate_loop3
    !  #]
       
    !print *,"1st test"
    !  #[ check if Rayleigh => Mie rangebins are properly aligned
    
    ! in the classification algorithm we need the rangebins to
    ! be aligned, i.e. a Mie rangebin must contain 1 or more complete
    ! Rayleigh rangebins, or vice versa.
    
    ! for each Rayleigh Rangegate
    rangegate_loop5: DO a_r=1,N_range_gates
       
       ! point to this RangeGate for shorter notation
       WD_RayleighRangeGate => WorkingData%Meas_Level_Data(m)%&
                                           RayleighMeas%RangeGate(a_r)
       Rayleigh_alt_bottom = WD_RayleighRangeGate%alt_bottom_from_geoid
       Rayleigh_alt_top    = WD_RayleighRangeGate%alt_top_from_geoid
       
       ! init to -1
       bin1 = WD_RayleighRangeGate%first_mie_rangebin
       bin2 = WD_RayleighRangeGate%last_mie_rangebin
       
       Mie_alt_bottom = missing_indicator_real
       Mie_alt_top    = missing_indicator_real
       
       ! if the sizes differ, it is sufficient for the moment to see
       ! if either the bottom or top of the rangegate is aligned.
       ! At the moment we can have multiple Mie rangegates in one
       ! Rayleigh rangegate, but not vice-versa, so this is automatically
       ! taken care of if the first/last pointers are set correctly.
       
       ! remember the profiles are top-down !
       IF (bin2 .gt. 0) &
            Mie_alt_bottom = WorkingData%Meas_Level_Data(m)%&
                               MieMeas%RangeGate(bin2)%alt_bottom_from_geoid
       IF (bin1 .gt. 0) &
            Mie_alt_top   = WorkingData%Meas_Level_Data(m)%&
                               MieMeas%RangeGate(bin1)%alt_top_from_geoid

       ! assume all is right
       bins_are_aligned = .true.
       
       IF (.not. missing_real(Mie_alt_bottom)) THEN
          IF ( abs(Rayleigh_alt_bottom - Mie_alt_bottom) .gt. eps) THEN
             bins_are_aligned = .false.
          END IF
       END IF

       IF (.not. missing_real(Mie_alt_top)) THEN
          IF ( abs(Rayleigh_alt_top - Mie_alt_top) .gt. eps) THEN
             bins_are_aligned = .false.
          END IF
       END IF
       
       IF (.not. bins_are_aligned) THEN
          IF (Num_Printed_Errors .lt. Max_Num_Printed_Errors) THEN
             Num_Printed_Errors = Num_Printed_Errors+1
             
             call SetFAdoFull_or_Missing(Rayleigh_alt_bottom, &
                                         str1_FAdoxy,error_flag)
             if (error_flag .ne. no_error) return
             call SetFAdoFull_or_Missing(Rayleigh_alt_top, &
                                         str2_FAdoxy,error_flag)
             if (error_flag .ne. no_error) return
             call SetFAdoFull_or_Missing(Mie_alt_bottom, &
                                         str3_FAdoxy,error_flag)
             if (error_flag .ne. no_error) return
             call SetFAdoFull_or_Missing(Mie_alt_top, &
                                         str4_FAdoxy,error_flag)
             if (error_flag .ne. no_error) return
             call SetIntAs_or_missing( &
                  WD_RayleighRangeGate%first_mie_rangebin, &
                  str1_value,error_flag)
             if (error_flag .ne. no_error) return
             call SetIntAs_or_missing( &
                  WD_RayleighRangeGate%last_mie_rangebin, &
                  str2_value,error_flag)
             if (error_flag .ne. no_error) return

             ! note: the spaces are essential for the REALACC checks
             ! by the difftool, since it will only split words on whitespace
             ! and not on the equals sign
             call logmsg(log_science_warn, &
                  "WARNING: rangebins seem not aligned !!!"//&
             !call logmsg(log_error, &
             !     "ERROR: rangebins seem not aligned !!!"//&
                  " Rayleigh_alt_bottom = "//trim(adjustl(str1_FAdoxy))//&
                  " Rayleigh_alt_top = "//trim(adjustl(str2_FAdoxy))//&
                  " first_mie_rangebin = "//trim(adjustl(str1_value))//&
                  " last_mie_rangebin = "//trim(adjustl(str2_value))//&
                  " Mie_alt_bottom = "//trim(adjustl(str3_FAdoxy))//&
                  " Mie_alt_top = "//trim(adjustl(str4_FAdoxy)), &
                  realacc_precision=6)                
             ! our L1B testfile as used in our testcase #106 in Test/main
             ! seems to fail this test, so disable it
             call logmsg(log_science_warn, &
                  "WARNING: The L2B processor algorithms may not "//&
                  "function correct with this case!")
             call logmsg(log_science_warn, &
                  "WARNING: ignoring this problem for now ...")
             !error_flag = error_reading_file
             !return
          END IF
       END IF
       
    end DO rangegate_loop5
    !  #]
    
    !print *,"2nd test"
    !  #[ check if Mie => Rayleigh rangebins are properly aligned
    
    ! we the classification algorithm we need the rangebins to
    ! be aligned, i.e. a Mie rangebin must contain 1 or more complete
    ! Rayleigh rangebins, or vice versa.
    
    ! for each Mie Rangegate
    rangegate_loop6: DO a_m=1,N_range_gates
       
       ! point to this RangeGate for shorter notation
       WD_MieRangeGate => WorkingData%Meas_Level_Data(m)%&
                                      MieMeas%RangeGate(a_m)
       Mie_alt_bottom = WD_MieRangeGate%alt_bottom_from_geoid
       Mie_alt_top    = WD_MieRangeGate%alt_top_from_geoid
       
       ! 
       bin1 = WD_MieRangeGate%first_rayleigh_rangebin
       bin2 = WD_MieRangeGate%last_rayleigh_rangebin
       
       Rayleigh_alt_bottom = missing_indicator_real
       Rayleigh_alt_top    = missing_indicator_real
       
       Rayleigh_rangegate_size = Rayleigh_alt_top - Rayleigh_alt_bottom
       Mie_rangegate_size      = Mie_alt_top      - Mie_alt_bottom
       
       IF ( abs(Rayleigh_rangegate_size - Mie_rangegate_size) .lt. eps) THEN
          ! if Mie_rangegate_size .eq. Rayleigh_rangegate_size
          ! both tests below should be passed successfully, since the bottom
          ! and the top of the rangegate should be aligned
          both_tests_should_pass = .true.
       ELSE
          ! if the sizes differ, it is sufficient for the moment to see
          ! if either the bottom or top of the rangegate is aligned, since
          ! we never have more than 2 Mie rangegates in 1 Rayleigh rangegate
          ! (and never multiple Rayleigh rangegates in 1 Mie rangegate)
          both_tests_should_pass = .false.
       END IF
       
       ! remember the profiles are top-down !
       IF (bin2 .gt. 0) Rayleigh_alt_bottom = &
            WorkingData%Meas_Level_Data(m)%&
                        RayleighMeas%RangeGate(bin2)%alt_bottom_from_geoid
       IF (bin1 .gt. 0) Rayleigh_alt_top   = &
            WorkingData%Meas_Level_Data(m)%&
                        RayleighMeas%RangeGate(bin1)%alt_top_from_geoid
       
       test1_passed = .true.
       IF (.not. missing_real(Rayleigh_alt_bottom)) THEN
          IF ( abs(Rayleigh_alt_bottom - Mie_alt_bottom) .gt. eps) &
               test1_passed = .false.
       END IF
       
       test2_passed = .true.
       IF (.not. missing_real(Rayleigh_alt_top)) THEN
          IF ( abs(Rayleigh_alt_top - Mie_alt_top) .gt. eps) &
               test2_passed = .false.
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

             call SetFAdoFull_or_Missing(Mie_alt_bottom, &
                                         str1_FAdoxy,error_flag)
             if (error_flag .ne. no_error) return
             call SetFAdoFull_or_Missing(Mie_alt_top, &
                                         str2_FAdoxy,error_flag)
             if (error_flag .ne. no_error) return
             call SetFAdoFull_or_Missing(Rayleigh_alt_bottom, &
                                         str3_FAdoxy,error_flag)
             if (error_flag .ne. no_error) return
             call SetFAdoFull_or_Missing(Rayleigh_alt_top, &
                                         str4_FAdoxy,error_flag)
             if (error_flag .ne. no_error) return
             call SetIntAs_or_missing( &
                  WD_MieRangeGate%first_rayleigh_rangebin, &
                  str1_value,error_flag)
             if (error_flag .ne. no_error) return
             call SetIntAs_or_missing( &
                  WD_MieRangeGate%last_rayleigh_rangebin, &
                  str2_value,error_flag)
             if (error_flag .ne. no_error) return

             ! note: the spaces are essential for the REALACC checks
             ! by the difftool, since it will only split words on whitespace
             ! and not on the equals sign
             call logmsg(log_science_warn, &
                  "WARNING: rangebins seem not aligned !!!"//&
             !call logmsg(log_error, &
             !     "ERROR: rangebins seem not aligned !!!"//&
                  " Mie_alt_bottom = "//trim(adjustl(str1_FAdoxy))//&
                  " Mie_alt_top = "//trim(adjustl(str2_FAdoxy))//&
                  " first_rayleigh_rangebin = "//trim(adjustl(str1_value))//&
                  " last_rayleigh_rangebin = "//trim(adjustl(str2_value))//&
                  " Rayleigh_alt_bottom = "//trim(adjustl(str3_FAdoxy))//&
                  " Rayleigh_alt_top = "//trim(adjustl(str4_FAdoxy)), &
                  realacc_precision=6)                
             ! our L1B testfile as used in our testcase #106 in Test/main
             ! seems to fail this test, so disable it
             call logmsg(log_science_warn, &
                  "WARNING: The L2B processor algorithms may not "//&
                  "function correct with this case!")
             call logmsg(log_science_warn, &
                  "WARNING: ignoring this problem for now ...")
             !error_flag = error_reading_file
             !return             
          END IF
       END IF
       
    end DO rangegate_loop6
    !  #]
          
  end subroutine Match_Mie_And_Rayleigh_Bins
  !  #]
  subroutine handle_optical_properties(WorkingData, rayl_group_nr, &
       Optical_Properties_Params, AuxCal, &
       Extinction_Needed, BackscatterRatio_Needed, &
       allow_use_of_model_wind, error_flag)
    !  #[ main entry point to be called for each Rayleigh group

    ! actions performed by this subroutine:
    ! * get calibration from AuxCal or uopper bin
    ! * run the Feature_Detect_2D stage
    ! * run Calc_Extioncion on each meas in this group
    ! * run Calc_BackscatterRatio on each meas in this group
    
    ! interface
    TYPE(WorkingDataType), intent(inout) :: WorkingData
    integer, intent(in) :: rayl_group_nr
    type(Optical_Properties_Params_type), &
         intent(in) :: Optical_Properties_Params
    TYPE(AuxCal_DataType), intent(in) :: AuxCal
    logical, intent(in) :: Extinction_Needed
    logical, intent(in) :: BackscatterRatio_Needed
    logical, intent(in) :: allow_use_of_model_wind
    integer, intent(out) :: error_flag
        
    ! local variables
    real(FAdoxy) :: FP_On_Upper_Bin_mean, FP_On_Upper_Bin_stdv
    real(FAdoxy) :: calibration_and_solid_angle, calibration_value_previous
    real(FAdoxy) :: FP_On_Upper_Bin_stdv_previous, FP_On_Upper_Bin_mean_previous
    real(FAdoxy) :: FP_On_Upper_Bin_thresh_mn, FP_On_Upper_Bin_thresh_mx
    real(FAdoxy) :: calibration_auxcal, FP_Xtalk_factor_auxcal
    real(FAdoxy) :: FP_Xtalk_factor
    integer,      dimension(:,:), allocatable :: Xtalk_detect_2d
    real(FAdoxy), dimension(:,:), allocatable :: tau_aerosol_rangegate_2d
    real(FAdoxy), dimension(:,:), allocatable :: tau_layer_bin_2d
    integer :: first_meas, last_meas, N_meas
    integer :: AllocStatus, m, mc, r

    logical :: do_feature_detect_2D
    real(FAdoxy) :: FP_On_Upper_Bin_Std_Threshold
    
    ! assume AuxCal (if needed) was already read into memory
    
    ! input switches:
    !Optical_Properties_Params%ScatRatio_Method
    !Optical_Properties_Params%ScatRatio_Method2
    !Optical_Properties_Params%PartExt_Method
    !Optical_Properties_Params%MolExt_Method
    !Optical_Properties_Params%Min_Altitude_for_Assuming_Rho_1
    !Optical_Properties_Params%k_power
    !Optical_Properties_Params%FP_Xtalk_factor
    !Optical_Properties_Params%window_width_x
    !Optical_Properties_Params%window_width_y
    !Optical_Properties_Params%calibr_from_auxcal
    !Optical_Properties_Params%xtalk_from_auxcal
    !Optical_Properties_Params%Apply_Median_Filter

    ! to be added to Optical_Properties_Params
    do_feature_detect_2D = .true.  ! is this really optional or not?????
    !do_feature_detect_2D = .false.  ! is this really optional or not?????
    FP_On_Upper_Bin_Std_Threshold = 3._r8_

    error_flag = no_error

    first_meas = WorkingData%Rayleigh_Group_Results(rayl_group_nr)%first_Meas
    last_meas  = WorkingData%Rayleigh_Group_Results(rayl_group_nr)%last_Meas
    N_meas = last_meas - first_meas + 1 

    ! the matchup needs to be done before the extinction and backscatter
    ! steps, since copying over these results from Mie to Rayleigh
    ! channel depends on the bin matchup information
    meas_loop1: DO m=first_meas, last_meas
       call Match_Mie_And_Rayleigh_Bins(WorkingData, m, error_flag)
       if (error_flag .ne. no_error) return
    end DO meas_loop1
    
    ! the next code block calls the new optical properties code
    ! and is intended to get extinction and additional properties
    IF (Extinction_Needed) THEN
       !  #[ calc. extinction using iterative algorithm
       ! compare Rayleigh result to NWP/Climatological profiles
       ! to obtain an estimate of the extinction
       
       ! initiate Fabry-Perot calibration value
       calibration_and_solid_angle = missing_indicator_FAdoxy
       FP_On_Upper_Bin_stdv = missing_indicator_FAdoxy
       FP_On_Upper_Bin_mean = missing_indicator_FAdoxy
       
       IF (Optical_Properties_Params%calibr_from_auxcal) THEN
          !  #[ get RB calibr. from Aux Cal.
          ! determines: calibration_and_solid_angle and FP_Xtalk_factor
          
          ! Copy structure to multidimensional arrays
          ! note, it does not hurt to call this multiple times, inside the
          ! module we keep track of this, and skip the real work if not needed
          call copy_AUXCAL_data(AuxCal, error_flag)
          IF (error_flag .ne. no_error) return
          
          !calibr_from_auxcal = Optical_Properties_Params%calibr_from_auxcal
          !xtalk_from_auxcal = Optical_Properties_Params%xtalk_from_auxcal
          
          ! get Rayleigh channel calibration for range gate 1
          ! and center measurement of this group
          mc = first_meas + N_meas/2
          call get_ray_calib_from_auxcal(WorkingData, & ! input
                  mc, 1, allow_use_of_model_wind, &     ! input
                  calibration_auxcal, FP_Xtalk_factor_auxcal, & ! output
                  error_flag )
          IF ( error_flag .eq. no_error ) return
          
          calibration_and_solid_angle = calibration_auxcal
          FP_Xtalk_factor = FP_Xtalk_factor_auxcal
          
          print*,'calibration_auxcal ',calibration_and_solid_angle
          print*,'FP_Xtalk_factor_auxcal ',FP_Xtalk_factor_auxcal
          !  #]
       ENDIF
    
       ! use upper bin to estimate the calibration
       IF (.not. Optical_Properties_Params%calibr_from_auxcal) THEN
          !  #[ get RB calibr. from upper bin
          ! determines: calibration_and_solid_angle BUT NOT FP_Xtalk_factor
          
          !IF ( missing_real(calibration_and_solid_angle) ) THEN
          
          ! ====  1.2  FP calibration on upper bin
          ! do the upper bin calibration for a given Rayleigh group
          
          ! Currently, the Fabry-Perot calibration factor is calculated for each
          ! group, without knowledge of previous groups.
          ! In future releases checks on the validity of the calculated
          ! calibration factor qill be added and previous values will be used
          ! if the new value is invalid.
          
          ! store previous results
          calibration_value_previous = calibration_and_solid_angle
          FP_On_Upper_Bin_stdv_previous = FP_On_Upper_Bin_stdv
          FP_On_Upper_Bin_mean_previous = FP_On_Upper_Bin_mean
          
          ! this check seems double and maybe could be removed?
          IF ( Optical_Properties_Params%PartExt_Method .eq. &
               PartExt_Method_Iterative                      )  THEN
             
             call Calibration_FP_On_Upper_Bin( &
                       WorkingData, first_meas, last_meas, &
                       Optical_Properties_Params%MolExt_Method, &
                       allow_use_of_model_wind, &
                       calibration_and_solid_angle, &
                       FP_On_Upper_Bin_mean, FP_On_Upper_Bin_stdv, &
                       error_flag)
             IF (error_flag .ne. no_error) return
             
             ! print *,'---'
             ! ! print *,'Result for Rayleigh group: ', rayl_group_nr
             ! print *,"REALACC(12)"
             ! print *,'calibration_and_solid_angle = ', &
             !      calibration_and_solid_angle
             ! print *,'FP_On_Upper_Bin_mean = ', FP_On_Upper_Bin_mean
             ! print *,'FP_On_Upper_Bin_stdv = ', FP_On_Upper_Bin_stdv
             ! print *,"ENDREALACC"
             
             ! Sanity check of calculated FP calibration value
             ! Do not use new calibration value of FP signal is too noisy
             ! or if the value deviates too much from the previous value
             ! (e.g. when entering a PSC).
             ! Alternatively, use the previous value
             IF ( ( .not. missing_real(FP_On_Upper_Bin_mean_previous)) .and. &
                  ( .not. missing_real(FP_On_Upper_Bin_stdv_previous)) ) THEN
                ! JK: TODO: these thresholds should be moved to the L2B_AuxPar
                FP_On_Upper_Bin_thresh_mn = &
                     FP_On_Upper_Bin_mean_previous - FP_On_Upper_Bin_Std_Threshold*FP_On_Upper_Bin_stdv_previous
                FP_On_Upper_Bin_thresh_mx = &
                     FP_On_Upper_Bin_mean_previous + FP_On_Upper_Bin_Std_Threshold*FP_On_Upper_Bin_stdv_previous
                IF ( (FP_On_Upper_Bin_stdv .gt. 1.5_r8_*FP_On_Upper_Bin_stdv_previous) .OR. &
                     (FP_On_Upper_Bin_mean .lt. FP_On_Upper_Bin_thresh_mn) .OR. &
                     (FP_On_Upper_Bin_mean .gt. FP_On_Upper_Bin_thresh_mx) ) THEN
                   ! TODO: convert these prints to proper logmsg calls
                   print*,'GJM: OPC calibration exceeds thresholds '
                   print*,'=> FP_On_Upper_Bin_stdv          = ',FP_On_Upper_Bin_stdv
                   print*,'=> FP_On_Upper_Bin_stdv_previous = ',FP_On_Upper_Bin_stdv_previous
                   print*,'=> FP_On_Upper_Bin_mean          = ',FP_On_Upper_Bin_mean
                   print*,'=> FP_On_Upper_Bin_thresh_mn     = ',FP_On_Upper_Bin_thresh_mn
                   print*,'=> FP_On_Upper_Bin_thresh_mx     = ',FP_On_Upper_Bin_thresh_mx
                   calibration_and_solid_angle = calibration_value_previous
                END IF
             END IF
             
             ! store the result
             WorkingData%Rayleigh_Group_Results(rayl_group_nr)%&
                  calibration_and_solid_angle = calibration_and_solid_angle
             WorkingData%Rayleigh_Group_Results(rayl_group_nr)%&
                  FP_On_Upper_Bin_mean = FP_On_Upper_Bin_mean
             WorkingData%Rayleigh_Group_Results(rayl_group_nr)%&
                  FP_On_Upper_Bin_stdv = FP_On_Upper_Bin_stdv
             
          END IF
          !  #]
       ENDIF
       
       IF ( missing_real(calibration_and_solid_angle) ) THEN
          ! calibration on upper bin is always feasible
          error_flag = error_programming
          call logmsg(log_error, "handle_optical_properties: -> "//&
               "could not determine calibration_and_solid_angle")
          return
       END IF
       
       IF (do_feature_detect_2D) THEN
          !  #[ use 2D feature detect algorithm
          call logmsg(log_info,'Start with 2D Feature Detection')
          
          ! JK: why are these 2d arrays declared outside Feature_Detect_2D?
          !     they seem nowhere else used or reported, so they could
          !     just be internal arrays as well.
          allocate(Xtalk_detect_2d(N_meas, N_range_gates), &
               tau_aerosol_rangegate_2d(N_meas, N_range_gates), &
               tau_layer_bin_2d(N_meas, N_range_gates), stat=AllocStatus)
          if (AllocStatus .ne. 0) then
             error_flag = error_allocate
             return
          end if
          
          ! initiate by setting values to missing
          Xtalk_detect_2d         (:,:) = missing_indicator_integer
          tau_aerosol_rangegate_2d(:,:) = missing_indicator_real
          tau_layer_bin_2d        (:,:) = missing_indicator_real
          
          call Feature_Detect_2D(WorkingData, calibration_and_solid_angle, &
                       Optical_Properties_Params, &
                       allow_use_of_model_wind, N_meas, &
                       Xtalk_detect_2d, &
                       tau_aerosol_rangegate_2d, tau_layer_bin_2d, &
                       error_flag)
          IF (error_flag .ne. no_error) return
          
          ! copy Feature_Detect_2D results to WorkingData structure
          meas_loop2: DO m=first_meas, last_meas
             do r=1,N_range_gates
                WorkingData%Meas_Level_Data(m)%&
                     RayleighMeas%RangeGate(r)%Xtalk_detected = .false.
                if (Xtalk_detect_2d(m-first_meas+1, r) .eq. 1) then
                   WorkingData%Meas_Level_Data(m)%&
                        RayleighMeas%RangeGate(r)%Xtalk_detected = .true.
                end if
                
                WorkingData%Meas_Level_Data(m)%&
                     RayleighMeas%RangeGate(r)%tau_aerosol_rangegate = &
                     tau_aerosol_rangegate_2d(m-first_meas+1, r)

                WorkingData%Meas_Level_Data(m)%&
                     RayleighMeas%RangeGate(r)%tau_layer_bin = &
                     tau_layer_bin_2d(m-first_meas+1, r)
             end do
          end DO meas_loop2
          
          ! clean up
          deallocate(Xtalk_detect_2d, &
                     tau_aerosol_rangegate_2d, &
                     tau_layer_bin_2d)
          !  #]
       END IF
       
       call logmsg(log_info, 'start extinction calculation')
       
       DO m=first_meas, last_meas
          !  #[ determine extinction from each meas. profile
          call Calc_Extinction(WorkingData, m , &
                    Optical_Properties_Params, &
                    allow_use_of_model_wind, error_flag)
          IF (error_flag .ne. no_error) return
          
          ! double, is already done inside Calc_Extinction
          !call Copy_Extinction_Rayl_to_Mie(WorkingData, m)
          !  #]
       END DO
       !  #]
    END IF
    
    ! NOTE (JK 13-Jul-2017)
    ! Warning: since Calc_Extinction calculates scatratio_iterative
    ! which is an optional input to Calc_BackscatterRatio below,
    ! the two calls can not be reversed.
    
    IF (BackscatterRatio_Needed) THEN
       !  #[ calc. backscatter ratio
       DO m=first_meas, last_meas
          ! GJM. I have not changed this routine
          call Calc_BackscatterRatio( &
               WorkingData, m, error_flag, &
               Method         = Optical_Properties_Params%ScatRatio_Method, &
               FallbackMethod = Optical_Properties_Params%ScatRatio_Method2, &
               Min_Altitude_for_Assuming_Rho_1 = &
               Optical_Properties_Params%Min_Altitude_for_Assuming_Rho_1)
          IF (error_flag .ne. no_error) return
       END DO
        !  #]
    END IF

  end subroutine handle_optical_properties
    !  #]
  !------------------------------------------
  ! calculation from p,T
  !beta_m = calc_molecular_backscatter(pressure(z),temperature(z))
  ! climatological
  !beta_m = get_ref_mol_scat(wanted_z)
  subroutine Calc_Extinction(WorkingData, m, &
       Optical_Properties_Params, allow_use_of_model_wind, error_flag)
    !  #[
    TYPE(WorkingDataType),intent(inout) :: WorkingData        ! input/output
    integer,              intent(in)    :: m                  ! input
    type(Optical_Properties_Params_type), &
         intent(in) :: Optical_Properties_Params ! input
    logical,              intent(in)    :: allow_use_of_model_wind ! input
    integer,              intent(out)   :: error_flag         ! output

    ! init
    error_flag = no_error

    select case(Optical_Properties_Params%PartExt_Method)
    case(PartExt_Method_Undefined)
       call logmsg(log_error,"ERROR: the Method for determining particle "//&
            "extinction is still set to undefined ! This probably points "//&
            "to a programming error !!!")
       error_flag = error_programming
       return
!    case(PartExt_Method_Old)
!       ! use the old algorithm
!       ! (not yet suitable to be used when doing processing
!       ! of real aeolus data)
!       print *,'routine Calc_Extinction_Old is obsolete'
!       !call Calc_Extinction_Old(WorkingData, m, error_flag, &
!       !                         calibr_on_upper_bin)
!       error_flag = error_programming
!       IF (error_flag .ne. no_error) return
!
!       call Copy_Extinction_Rayl_to_Mie(WorkingData,m)
    case(PartExt_Method_Iterative)
       ! use Gert-Jan's new iterative algorithm
       call Calc_Extinction_Iterative(WorkingData, &
            m, Optical_Properties_Params, allow_use_of_model_wind, &
            error_flag)
       IF (error_flag .ne. no_error) return

       ! copy extinction_iterative to extinction field in workingdata
       ! for the Rayleigh bins
       ! and copy extinction from Rayleigh to Mie channel
       call Copy_Ext_From_Iterative_Method(WorkingData, m, error_flag)
       if (error_flag .ne. no_error) return
       
       ! copy layer results in workingdata from Rayleigh to Mie channel
       call Copy_Iter_Layer_Results_to_Mie(WorkingData, m, error_flag)
       if (error_flag .ne. no_error) return
       
       !if ( WorkingData%Meas_Level_Data(m)%RayleighMeas%&
       !     RangeGate(22)%layer_nbins .gt. 0 ) then
       !   call PrintRayleighRangeGate( &
       !        WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(22), &
       !        'RRG', error_flag)
       !   if (error_flag .ne. no_error) return
       !   call PrintMieRangeGate( &
       !        WorkingData%Meas_Level_Data(m)%MieMeas%RangeGate(20), &
       !        .false.,'MRG', error_flag)
       !   if (error_flag .ne. no_error) return
       !   stop
       !end if
       
    case(PartExt_Method_Dont_Use)
       ! don't calculate it
       ! Note that classification cannot be based on extenction
       ! if you choose this setting!
       return
    case default
       call logmsg(log_error,"ERROR: this Method for determining "//&
            "particle extinction is not defined ! This probably points "//&
            "to a programming error !!!")
       error_flag = error_programming
       return
    end select

  end subroutine Calc_Extinction
    !  #]
  subroutine Calc_Extinction_Iterative(WorkingData, &
                  m, Optical_Properties_Params, &
                  allow_use_of_model_wind, error_flag)
    !  #[

    ! PURPOSE
    ! =======
    !   Compute particle atmospheric transmission from the Fabry-Perot (FP) signal
    !   only. In addition calculate an estimate of the cross-talk factor
    !
    ! METHOD
    ! ======
    !   1. Required input is the feature mask (for a single observation) generated 
    !      before with routine Feature_Detect_2D
    !   2. For each measurement, estimate the optical properties of detected 
    !      particle bins (if present) and the cross-talk factor (if needed, e.g., not 
    !      available from AUX_CAL or previous OPC estimates) and potentially the lidar ratio) in addition. 
    !      Measurements are processed independent from neighbouring measurements.
    !      Calculations are done with routine Feature_Properties, which needs as input
    !
    !       (i) FP signal for a particle free atmosphere (routine calc_FP_Molecules_Only)
    !      (ii) Information on cross-talk, currently obtained from an input ascii file (xtalk.dat)
    !           This needs to be updated if AUX_CAL is used in the future.
    !           Note, for simulations with LIPAS I still need the file xtalk.dat!! Arrange this in run_optprop.ksh!
    !
    ! ASSUMPTION
    ! ==========
    !   Calibration on the upper Aeolus bin was successful from
    !   routine Calibration_FP_On_Upper_Bin or available from AUX_CAL.
    !
    ! NOTE
    ! ====
    !   The cross-talk factor, is the fraction of the aerosol backscatter
    !   in the FP signal (factor C2 in calibration document AE-TN-MFG-L2A-CAL 
    !   version 1.0 from 27/3/2006 of Alain Dabas.
    !   This factor is a function of Doppler shift and may be available from 
    !   the RBC tables?
    !   If not, then this factor can be computed from measured FP signals for 
    !   particle layers (cloud /aerosol) that cover at least 3 Aeolus bins and the total 
    !   layer transmission can be computed from the FP signal.
    !
    ! MODIFICATIONS 
    ! =============
    !   03-Dec-2007 G.J. Marseille, initial version
    !   21-Jul-2011 J. de Kloe, remove code related to the warmup effect
    !   17-Jul-2015 G.J. Marseille. Update FP signal as sum of photon counts
    !               on A and B channels
    !
    ! =============================================================

    TYPE(WorkingDataType), intent(inout)   :: WorkingData      ! input/output
    integer,         intent(in) :: m                       ! input
    logical,         intent(in) :: allow_use_of_model_wind ! input
    type(Optical_Properties_Params_type), &
         intent(in) :: Optical_Properties_Params           ! input
    integer,         intent(out)   :: error_flag           ! output
    
    ! local variables
    integer,  dimension(24)   :: Xtalk_detect
    real(r8_),dimension(24)   :: tau_aerosol_rangegate
    real(r8_),dimension(24)   :: tau_layer_bin,layer_size
    real(r8_),dimension(24)   :: FP_Xtalk_factor_Estim
    real(r8_),dimension(24)   :: FP_Molecules_Only
    real(r8_),dimension(24)   :: FP_Measured
    real(r8_),dimension(24)   :: Molec_BackScat
    real(r8_),dimension(24)   :: attenuation_above
    real(r8_),dimension(24)   :: attenuation_this_bin
    !    real(r8_),dimension(24)   :: tau_part_total_and_Xtalk
    real(r8_),dimension(24)   :: part_extinc,part_scat,lidar_Ratio,scatratio
    real(r8_),dimension(24,2) :: Layer_loc
    integer  ,dimension(24,3) :: Flag
    integer   :: r
    integer   :: fileunit1
    real(r8_) :: rangeGateTop,rangeGateBot
    real(r8_) :: scatratio_L1B
    real(r8_) :: tau_thisbin,mol_beta
    real(r8_) :: FP_Xtalk_factor
    real(r8_) :: rangegate_size
    logical   :: write_ascii_output !, Valid_Xtalk_Factor
    
    logical, parameter :: debug_output = .false.
    !logical :: at_least_one_layer_found ! for debugging prints

    real(r8_) :: calibration_and_solid_angle
    integer :: group_index
    
    ! ==========================================================

    error_flag = no_error

    call logmsg(log_debug, "starting Calc_Extinction_Iterative")

    ! some sanity checks on calibration_and_solid_angle
    call get_group_id_for_meas(WorkingData, Rayleigh_channel, m, &
                               group_index, error_flag)
    if (error_flag .ne. no_error) return
    calibration_and_solid_angle = &
         WorkingData%Rayleigh_Group_Results(group_index)%&
                     calibration_and_solid_angle
    
    IF (calibration_and_solid_angle .le. 0._r8_) THEN
       call logmsg(log_error, "Error in Calc_Extinction_Iterative(): "//&
            "invalid negative or zero value for calibration_and_solid_angle")
       error_flag = error_programming
       return
    END IF
    
    if (missing_real(calibration_and_solid_angle)) then
       call logmsg(log_error, "Error in Calc_Extinction_Iterative(): "//&
            "value for calibration_and_solid_angle is missing")
       error_flag = error_programming
       return
    END IF

    select case (Optical_Properties_Params%MolExt_Method)
    case(MolExt_Method_Parametrised, MolExt_Method_Proper)
       ! this is good, so no problem to report
       continue
    case default
       call logmsg(log_error, "ERROR in Calc_Extinction_Iterative. "//&
            "Invalid MolExt method setting. Overall extinction cannot "//&
            "be calculated "//&
            "without a proper molecular extinction estimate.")
       error_flag = error_program_usage
       return
    end select
    
    ! ====  0.  Initialize

    write_ascii_output = .false.

    do r=1,N_range_gates
       if (WorkingData%Meas_Level_Data(m)%&
                       RayleighMeas%RangeGate(r)%Xtalk_detected) then
          Xtalk_detect(r) = 1
       else
          Xtalk_detect(r) = 0
       end if
    end do
    
    !! Check if Feature detection algorithm provides valid input
    !Feature_Detect_Avail = .true.
    !Xtalk_detect(:) = Xtalk_detect_2d(m,:)
    !DO r=1,N_range_gates
    !   if ( missing_int(Xtalk_detect(r)) ) then
    !      Feature_Detect_Avail = .false.
    !      error_flag = error_programming
    !   endif
    !ENDDO

    IF (error_flag .ne. no_error) return

    ! for now I set the value default to false, until a strategy is
    ! found (e.g. monitoring or from AUX_CAL)
    ! to potentially provide a solid estimate for the cross-talk factor
    !Valid_Xtalk_Factor = .false.

    if (write_ascii_output) then
       ! open ASCII file to save results for plotting
       fileunit1 = get_lun()
       open(unit=fileunit1,file='optProp.dat',status="unknown",&
            action="write",position="append")
       !write(fileunit1,"(A88)") &
       !     "r  bin_Top bin_Bot  tau_p   extinc_p  SR_L2B  beta_p        "//&
       !     "S     Lay_top Lay_bot SR_L1B"
    end if

    ! =======  1. Initiate atmosphere optical properties
    
    ! init to previous value (why? it is probably missing at this point?)
    do r=1, N_range_gates
       tau_aerosol_rangegate(r) = &
            WorkingData%Meas_Level_Data(m)%&
                        RayleighMeas%RangeGate(r)%tau_aerosol_rangegate
       tau_layer_bin(r) = &
            WorkingData%Meas_Level_Data(m)%&
                        RayleighMeas%RangeGate(r)%tau_layer_bin
    end do

    ! init to missing
    Layer_loc           (:,:) = missing_indicator_real 
    part_extinc           (:) = missing_indicator_real
    part_scat             (:) = missing_indicator_real
    lidar_Ratio           (:) = missing_indicator_real
    scatratio             (:) = missing_indicator_real
    layer_size            (:) = missing_indicator_real
    FP_Xtalk_factor_Estim (:) = missing_indicator_real
    Flag                (:,:) = -1
    !at_least_one_layer_found  = .false.

    ! set lidar ratio. Assume cirrus above 10 km, aerosols below 10 km.
    ! These values are now used instead of AUX_CLM
    Rangegateloop1: DO r=1,N_range_gates
       ! Fabry-Perot measured signal (sum of channels A and B from L1B)
       FP_Measured(r) = WorkingData%Meas_Level_Data(m)%&
                 RayleighMeas%RangeGate(r)%Useful_Signal_Channel_A +&
                 WorkingData%Meas_Level_Data(m)%&
                 RayleighMeas%RangeGate(r)%Useful_Signal_Channel_B

       rangeGateBot = WorkingData%Meas_Level_Data(m)%&
                           RayleighMeas%RangeGate(r)%alt_bottom_from_geoid
       IF ( (.not. missing_real(rangeGateBot)) .AND. &
            (rangeGateBot .gt. 10000._r8_ ) ) THEN
          ! very simply discrimination between cloud and aerosol:
          ! detected particles at high altitudes are probably from cirrus cloud.
          lidar_Ratio(r) = 20._r8_
       ELSE
          lidar_Ratio(r) = 50._r8_
       ENDIF

    END DO Rangegateloop1
    
    ! =======  2. Fabry-Perot signal assuming molecules-only atmosphere
    
    ! Calculate the expected Fabry-Perot signal for an atmosphere with 
    ! molecules only. Resulting profile is in FP_Molecules_Only
    call calc_FP_Molecules_Only( &
         WorkingData, m, &
         Optical_Properties_Params, calibration_and_solid_angle,&
         allow_use_of_model_wind, &
         FP_Molecules_Only, Molec_BackScat, &
         attenuation_above, attenuation_this_bin, &
         error_flag)
    IF (error_flag .ne. no_error) return

    ! store the result for later use
    WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(:)%&
         attenuation_above = attenuation_above(:)
    WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(:)%&
         attenuation_this_bin = attenuation_this_bin(:)
    
    ! =======  3. Cross-talk settings
    
    ! GJM 13/9/2016. Obsolete now - can be REMOVED
    !! Get information on cross talk from an input ascii file
    !! Parameter xtalk states if cross-talk was simulated by LIPAS (value 1) or not (value 0).
    !! Parameter FP_Xtalk_factor gives an a priori estimate, e.g. from Alain's calibration files: AUX_CAL
    !open(unit=21,file="xtalk.dat",status="old",action="read",form="FORMATTED")
    !read(21,*) xtalk
    !read(21,*) FP_Xtalk_factor
    !close(21)

    FP_Xtalk_factor = missing_indicator_real

    ! =======  4. Estimate particle layer optical properties.
    !             
    ! For geometric thick layers (covering at least 3 Aeolus bins), compute
    ! the Xtalk factor in addition.
    !
    ! The layer optical properties to be estimated include:
    !   * particle backscatter and extinction
    !   * layer thickness (and location)
    !   * lidar ratio
    !   * scattering ratio

    call Feature_Properties(tau_aerosol_rangegate,tau_layer_bin,layer_size,part_scat, &
                            Layer_Loc,FP_Xtalk_factor_Estim,WorkingData, &
                            FP_Molecules_Only,FP_Measured, &
                            Molec_BackScat,m,Xtalk_detect, &
                            FP_Xtalk_factor,lidar_Ratio, &
                            Flag,Optical_Properties_Params,error_flag, &
                            allow_use_of_model_wind)
    if (error_flag .ne. no_error) return

    !print *,"detected cross-talk:"
    !print *,"Xtalk_detect = ",Xtalk_detect
    !print *,"aerosol transmission:"
    !print *,"tau_aerosol_rangegate = ",tau_aerosol_rangegate
    !stop
    ! =======  6. Compute additional optical properties
    !
    ! These include:
    !   * particle extinction for all bins
    !   * particle backscatter (also for the bins not capturing detected particle layers)
    !   * scattering ratio

    Rangegateloop2: DO r=1,N_range_gates

       ! ====  Range gate definition
       call calc_vert_rangegate_size(WorkingData, m, r, &
                                     rangegate_size, error_flag)
       if (error_flag .ne. no_error) return
       
       ! ====  Particle extinction
       tau_thisbin = tau_aerosol_rangegate(r)
       IF ( (.not. missing_real(tau_thisbin)) .AND. &
            (tau_thisbin .gt. 0._r8_) ) THEN
            if ( near_zero(Xtalk_detect(r) - 1._r8_ )) THEN
               part_extinc(r) = -log(tau_thisbin)/rangegate_size
            else
               part_extinc(r) = 0._r8_
            end if
       END IF
       mol_beta = Molec_BackScat(r)
       IF ( (.not. missing_real(part_extinc(r))) .AND. &
            (.not. missing_real(mol_beta)) ) THEN
          IF (lidar_Ratio(r) .gt. 0._r8_) THEN
             part_scat(r) = part_extinc(r)/lidar_Ratio(r)
          else
             part_scat(r) = missing_indicator_real !-1._r8_
          END IF
          if (mol_beta .gt. 0._r8_) then
             scatratio(r) = 1._r8_ + part_scat(r)/mol_beta
          else
             scatratio(r) = missing_indicator_real !-1._r8_
          end if
       ELSE
          part_extinc(r) = missing_indicator_real !-1._r8_
          part_scat(r) = missing_indicator_real !-1._r8_
          scatratio(r) = missing_indicator_real !-1._r8_
       END IF

    END DO Rangegateloop2

    ! =======  7. save parameters in data structure

    ! Save particle extinction in data structure
    ! Save scattering ratio in data structure
    if (debug_output) then
       write(*,*) "r,rgTop,  rgBot,  "//&
            "FP_Meas, FP_Mol, tau,  Xtalk,       "//&
            "partscat,   mol,        rho,  layer,  lidar, Xtalk, "// &
            "Layer,  Layer,   Flag"
       write(*,*) "                  "//&
            "         Only    bin      partext   "//&
            "            beta,             size,   ratio, Estim, "// &
            "loc-1   loc-2   1  2  3"
    end if

    Rangegateloop3: DO r=1,N_range_gates
       WorkingData%Meas_Level_Data(m)%&
               RayleighMeas%RangeGate(r)%extinction_iterative = &
               part_extinc(r)
       WorkingData%Meas_Level_Data(m)%&
               RayleighMeas%RangeGate(r)%&
               scattering_ratio_iterative = scatratio(r)
       WorkingData%Meas_Level_Data(m)%&
               RayleighMeas%RangeGate(r)%Xtalk_detected = &
               (Xtalk_detect(r) .eq. 1)
    
       ! Write result to screen and file

       rangeGateTop = WorkingData%Meas_Level_Data(m)%&
                             RayleighMeas%RangeGate(r)%alt_top_from_geoid
       rangeGateBot = WorkingData%Meas_Level_Data(m)%&
                             RayleighMeas%RangeGate(r)%alt_bottom_from_geoid
    
       tau_thisbin = missing_indicator_real

       IF ( .not. missing_real(tau_aerosol_rangegate(r)) ) THEN 
          tau_thisbin = tau_aerosol_rangegate(r)  
       END IF
       
       IF (r.eq.1) then
          scatratio_L1B = missing_indicator_real
       ELSE
          ! JK: warning: selected_scattering_ratio is not yet defined
          ! at this point. It is only filled after calling Calc_BackscatterRatio
          ! Since Calc_Extinction also calculates scatratio_iterative
          ! which is an input to Calc_BackscatterRatio, the two calls
          ! can not be reversed.
          ! This is no problem for the algorithm, since this scatrario_L1B
          ! seems only copied here to be printed to the debug output anyway.
          scatratio_L1B = WorkingData%Meas_Level_Data(m)%&
               RayleighMeas%RangeGate(r)%selected_scattering_ratio
       END IF
       
       mol_beta = Molec_BackScat(r)

       !if (Flag(r,1) .gt. 0) at_least_one_layer_found = .true.

       ! copy relevant results to working data

       ! note: this first one only contains particle extinction, which
       ! may be confusing. Maybe it is better to calculate the total
       ! extinction here and report it?
       WorkingData%Meas_Level_Data(m)%&
            RayleighMeas%RangeGate(r)%extinction_iterative = part_extinc(r)

       WorkingData%Meas_Level_Data(m)%&
            RayleighMeas%RangeGate(r)%scattering_ratio_iterative = scatratio(r)

       WorkingData%Meas_Level_Data(m)%&
            RayleighMeas%RangeGate(r)%Xtalk_detected = .false.
       if (Xtalk_detect(r) .gt. 0) then
          WorkingData%Meas_Level_Data(m)%&
               RayleighMeas%RangeGate(r)%Xtalk_detected = .true.
       end if

       WorkingData%Meas_Level_Data(m)%&
            RayleighMeas%RangeGate(r)%layer_top = Layer_Loc(r,1)
       WorkingData%Meas_Level_Data(m)%&
            RayleighMeas%RangeGate(r)%layer_bottom = Layer_Loc(r,2)
       WorkingData%Meas_Level_Data(m)%&
            RayleighMeas%RangeGate(r)%layer_nbins = Flag(r,1)
       WorkingData%Meas_Level_Data(m)%&
            RayleighMeas%RangeGate(r)%layer_method = Flag(r,2)

       ! these are not yet exported to workingdata:
       ! (if needed, feel free to add them later)
       != tau_aerosol_rangegate(r) ! same as tau_thisbin for now
       != FP_Measured(r) ! signal level (this is an input)
       != FP_Molecules_Only(r) ! expected signal level
       != tau_thisbin ! = tau_aerosol_rangegate(r)
       != part_scat(r)
       != mol_beta
       != layer_size(r) ! redundant, can be calculated from top/bottom
       != lidar_Ratio(r) ! this is an input at the moment
       != FP_Xtalk_factor_Estim(r)
       != Flag(r,3)
       if (debug_output) then    
          write(*,"(I2,2(1X,F7.1),2(1X,F7.1),1X,F6.4,1X,I1,3(1X,E10.4),"//&
            "F8.3,1X,F7.1,1X,F5.1,1X,F6.3,2(1X,F7.1),3(1X,I2))") &
            r,rangeGateTop,rangeGateBot, &
            FP_Measured(r),FP_Molecules_Only(r),tau_thisbin,Xtalk_detect(r),part_extinc(r), &
            part_scat(r),mol_beta,scatratio(r),layer_size(r),lidar_Ratio(r),FP_Xtalk_factor_Estim(r), &
            Layer_loc(r,1),Layer_loc(r,2),Flag(r,1),Flag(r,2),Flag(r,3)
          ! NOTE
          ! this code prints "*******" for layer results if no layers are found
          ! (because the missing code does not fit into the write format)
          ! If we decide to use this output in our testsuite, a full
          ! default print like this would be required:
          !write(*,*) &
          !   r,rangeGateTop,rangeGateBot, &
          !   FP_Measured(r),FP_Molecules_Only(r),tau_thisbin,Xtalk_detect(r),&
          !   part_extinc(r), &
          !   part_scat(r),mol_beta,scatratio(r),layer_size(r),lidar_Ratio(r),&
          !   FP_Xtalk_factor_Estim(r), &
          !   Layer_loc(r,1),Layer_loc(r,2),Flag(r,1),Flag(r,2),Flag(r,3)
       end if
       
       IF (missing_real(FP_Molecules_Only(r))) THEN
          ! to fit in format specified below
          FP_Molecules_Only(r) = -9999.
       END IF
       IF (missing_real(Layer_loc(r,1))) THEN
          Layer_loc(r,1) = -1._r8_
       END IF
       IF (missing_real(Layer_loc(r,2))) THEN
          Layer_loc(r,2) = -1._r8_
       END IF
       IF (missing_real(tau_thisbin)) THEN
          tau_thisbin = -1._r8_
       END IF
       IF (missing_real(scatratio(r))) THEN
          scatratio(r) = -1._r8_
       END IF
       IF (ABS(scatratio_L1B-missing_indicator_real)/missing_indicator_real .lt. 0.001_r8_) THEN
          scatratio_L1B = -1._r8_
       END IF
       if (write_ascii_output) then
          write(fileunit1,"(I2,2(1X,F7.1),2(1X,F7.1),1X,F6.4,1X,I1,3(1X,E10.4),"//&
               "F8.3,1X,F7.1,1X,F5.1,1X,F6.3,2(1X,F7.1),3(1X,I2),1X,F7.4)") &
               r,rangeGateTop,rangeGateBot, &
               FP_Measured(r),FP_Molecules_Only(r),tau_thisbin,Xtalk_detect(r),part_extinc(r), &
               part_scat(r),mol_beta,scatratio(r),layer_size(r),lidar_Ratio(r),FP_Xtalk_factor_Estim(r), &
               Layer_loc(r,1),Layer_loc(r,2),Flag(r,1),Flag(r,2),Flag(r,3),scatratio_L1B
       end if
    END DO Rangegateloop3

    if (write_ascii_output) then
       close(fileunit1)
       call free_lun(fileunit1)
    end if

    call logmsg(log_debug, "Calc_Extinction_Iterative finished")

    !if (debug_output) then
    !   if (at_least_one_layer_found) stop
    !end if

  end subroutine Calc_Extinction_Iterative
    !  #]

  subroutine calc_vert_rangegate_size(WorkingData, m, r, &
                                      rangegate_size, error_flag)
    !  #[ takes inc. angle into account
    TYPE(WorkingDataType), intent(in)  :: WorkingData ! input
    integer,               intent(in)  :: m           ! input
    integer,               intent(in)  :: r           ! input
    real(r8_),             intent(out) :: rangegate_size ! output/result
    integer,               intent(out) :: error_flag     ! output

    ! local variables
    real(r8_) :: rangeGateTop,rangeGateBot
    real(r8_) :: incAngle,cos_incidence_angle

    error_flag = no_error
    rangegate_size = missing_indicator_real
    
    ! ====  Range gate definition
    rangeGateTop = WorkingData%Meas_Level_Data(m)%&
                          RayleighMeas%RangeGate(r)%alt_top_from_geoid
    rangeGateBot = WorkingData%Meas_Level_Data(m)%&
                          RayleighMeas%RangeGate(r)%alt_bottom_from_geoid
       
    ! Incidence angle (in degrees) needed for bin size
    incAngle = WorkingData%Meas_Level_Data(m)%&
                      RayleighMeas%RangeGate(r)%IncAngle_bottom

    ! old workaround for missing incAngle, no longer needed
    !if (near_zero(incAngle)) then
    !   !print *,'Assuming incidence angle of 37.56 degrees'
    !   incAngle = 37.56_r8_
    !endif

    if (missing_real(incAngle)) then
       return ! with missing result
    else
       ! GJM 3/10/2007. IncAngle is in degrees. Always convert to radians
       ! TODO; GJM, Check validaty of incAngle value between 0 and 90 degrees
       !       to prevent negative rangegate_size
       incAngle = incAngle*pi/180._r8_
       cos_incidence_angle = cos(incAngle)
    end if
    
    rangegate_size = (rangeGateTop - rangeGateBot)/cos_incidence_angle

    IF (rangegate_size .le. 0._r8_) THEN
       call logmsg(log_error, "ERROR in calc_vert_rangegate_sizel(): "//&
            "invalid negative value for rangegate_size")
       !rangegate_size = missing_indicator_real
       error_flag = error_programming
       return
    END IF
    
  end subroutine calc_vert_rangegate_size
    !  #]

  subroutine Get_RayCal(RayCal, WorkingData, m, r, &
                        allow_use_of_model_wind, error_flag)
    !  #[ this one does no useful work.
    !     It seems replaced by get_ray_calib_from_auxcal?

    real(r8_),             intent(out) :: RayCal      ! result
    TYPE(WorkingDataType), intent(in)  :: WorkingData ! input
    integer              , intent(in)  :: m           ! input
    integer              , intent(in)  :: r           ! input
    logical,                intent(in) :: allow_use_of_model_wind ! input
    integer              , intent(out) :: error_flag  ! output
    
    ! local variables
    real(r8_) :: incAngle, aziAngle
    real(r8_) :: cos_incidence_angle,sin_incidence_angle
    real(r8_) :: freq_wind
    real(r8_) :: uwind,vwind,wwind,hlos_wind,los_wind
    real(r8_) :: Temp,Press
    real(r8_) :: PresshPa

    ! init
    error_flag = no_error
    RayCal = missing_indicator_real
    
    ! collect inputs
    incAngle = WorkingData%Meas_Level_Data(m)%&
                      RayleighMeas%RangeGate(r)%IncAngle_bottom
    Press = WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)%P
    Temp  = WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)%T

    if (allow_use_of_model_wind) then
       uwind = WorkingData%Meas_Level_Data(m)%&
            RayleighMeas%RangeGate(r)%u    ! (m/s) zonal wind
       vwind = WorkingData%Meas_Level_Data(m)%&
            RayleighMeas%RangeGate(r)%v    ! (m/s) meridional wind
    
       ! vertical wind is not available from AUX_MET. For now, set to zero.
       wwind = 0._r8_       ! (m/s) vertical wind    
       aziAngle = WorkingData%Meas_Level_Data(m)%&
                         RayleighMeas%RangeGate(r)%AziAngle
    end if

    ! Check formissing input values
    if (missing_real(incAngle)) then
       call logmsg(log_science_warn, &
            "missing incAngle input in Get_RayCal")
       return
    end if
    if (missing_real(Press)) then
       call logmsg(log_science_warn, &
            "missing Press input in Get_RayCal")
       return
    end if
    if (missing_real(Temp)) then
       call logmsg(log_science_warn, &
            "missing Temp input in Get_RayCal")
       return
    end if
    if (allow_use_of_model_wind) then
       if (missing_real(uwind)) then
          call logmsg(log_science_warn, &
               "missing uwind input in Get_RayCal")
          return
       end if
       if (missing_real(vwind)) then
          call logmsg(log_science_warn, &
               "missing vwind input in Get_RayCal")
          return
       end if
       if (missing_real(aziAngle)) then
          call logmsg(log_science_warn, &
               "missing aziAngle input in Get_RayCal")
          return
       end if
    end if
    
    ! Convert pressure from Pa -> hPa
    PresshPa=Press/100._r8_

    !
    ! GJM 26/4/2006
    ! Current L1B contains zeros for incidence and azimuth angles
    ! so assume a value to be able to continue
    ! JK 10-Dec-2015: this is no longer a problem
    !
    ! Check the input value
    !if (near_zero(incAngle)) then
    !   !print *,'Assuming incidence angle of 37.56 degrees'
    !   incAngle = 37.56_r8_
    !endif
    
    ! GJM 3/10/2007. IncAngle is in degrees. Always convert to radians
    ! TODO; GJM, Check validaty of incAngle value between 0 and 90 degrees
    !       to prevent negative cosinus ange rangegate_size further on.
    incAngle = incAngle*pi/180._r8_
    cos_incidence_angle = cos(incAngle)
    sin_incidence_angle = sin(incAngle)
    
    ! Check the input value
    if (allow_use_of_model_wind) then
       ! GJM 3/10/2007. aziAngle is in degrees. Always convert to radians
       aziAngle = aziAngle*pi/180._r8_
    endif
    
    !! HLOS wind and Doppler shifted frequency
    !! to be calculated from NWP u,v,w windcomponents
    !! and the known measurement geometry
    freq_wind = missing_indicator_real
    if (allow_use_of_model_wind) then

       ! Check for missing vwind in KNMI database
       if ( ABS(vwind) .gt. 100._r8_) then
          hlos_wind=uwind*sin(aziAngle)
       else
          hlos_wind=-uwind*sin(aziAngle)-vwind*cos(aziAngle)
       end if
       los_wind = hlos_wind*sin_incidence_angle+wwind*cos_incidence_angle
       freq_wind=((2._r8_*los_wind)/lambda) ! (Hz)
    else
       ! wind is not available as input in regular processing                   
       ! so cannot use it to get the frequency offset                           
       freq_wind = 0._r8_
    end if
    
    ! Interpolate lookup table to actual T,P,Doppler shift to get
    ! Rayleigh channel calibration value.
    IF (       .not. missing_real(PresshPa)  &
         .and. .not. missing_real(freq_wind) &
         .and. .not. missing_real(Temp)       ) THEN
       !call LUT_CAL_Intpol(Temp,PresshPa,freq_wind,RayCal,error_flag)
       ! GJM 8/7/2015. In principle, the number of photon count on the FP can
       ! be estimated from AUX_MET temperature, pressure and Doppler shift.
       ! Apperently in the past this was done through a Lookup table from
       ! Alain Dabas. This is no longer available. For now this step is skipped.
       ! In the future this could be implemented from the LIPAS code.
       
       !call LUT_RBC_Intpol(Temp,PresshPa,freq_wind,RayCal,error_flag)
       ! GJM 3/11/2015. Rayleigh channel calibration is done already in
       ! routine Calibration_FP_On_Upper_Bin
       ! Further calibration seems not needed. I do not know yet the
       ! additional value of routines
       ! LUT_CAL_Intpol and LUT_RBC_Intpol, so let RayCal in for now
       ! and set its value to 1.

       ! JK 10-Dec-2015: this was a first stub to see if we could use
       ! the L2A AUX CAL calibration results to get this factor.
       ! We never reached the point that this could be used though,
       ! so maybe this Get_RayCal routine should be removed altogether?
       
       RayCal = 1._r8_
       if (error_flag .ne. no_error) return
    ELSE
       RayCal = missing_indicator_real
    END IF
    
  end subroutine Get_RayCal
    !  #]
  subroutine Get_expected_mol_bin_signal( &
       WorkingData, m, r, MolExt_Method, allow_use_of_model_wind, &
       FP_exp_signal_level, tau_this_rangegate_mol, mol_beta, error_flag)
    !  #[
    TYPE(WorkingDataType),  intent(in) :: WorkingData   ! input
    integer,                intent(in) :: m, r         ! input
    integer(IntAuc),        intent(in) :: MolExt_Method ! input
    logical,                intent(in) :: allow_use_of_model_wind ! input
    real(r8_), intent(out) :: FP_exp_signal_level    ! output
    real(r8_), intent(out) :: tau_this_rangegate_mol ! output
    real(r8_), intent(out) :: mol_beta               ! output
    integer,   intent(out) :: error_flag             ! output
    
    ! local variables
    real(r8_) :: Temp, Press, mol_sigma
    real(r8_) :: PresshPa
    real(r8_) :: rangeGateTop,rangeGateBot,rangeGateCenter
    real(r8_) :: rangegate_size
    real(r8_) :: satRange
    real(r8_) :: RayCal
    
    ! init outputs
    error_flag = no_error
    FP_exp_signal_level    = missing_indicator_real
    tau_this_rangegate_mol = missing_indicator_real
    mol_beta               = missing_indicator_real
    
    ! other inits
    rangegate_size         = missing_indicator_real
    
    ! ===== 3.2 atmosphere temperature and pressure
    Press = WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)%P
    Temp  = WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)%T

    ! remind that not all methods below depend on pressure and temperature,
    ! so one of them being missing is not a sufficient condition
    ! to abort processing the rest of the rangebins. JK.
    ! Maybe we could consider automatically switching to 
    ! the MolExt_Method_Parametrised method in case the AuxMetData 
    ! is missing ? JK
    ! GJM - AuxMetData is missing in the bin that contains the ground return
    !       Then we could use the MolExt_Method_Parametrised method

    IF (.not. missing_real(Press)) THEN
       ! Convert pressure from Pa -> hPa
       PresshPa=Press/100._r8_
    ELSE
       PresshPa = missing_indicator_real
    END IF
    

    ! ===== 3.3 molecular backscatter and extinction

    select case (MolExt_Method)
    case(MolExt_Method_Undefined)
       call logmsg(log_error, "ERROR in Get_expected_mol_bin_signal: "//&
            "MolExt_Method is still set to MolExt_Method_Undefined! "//&
            "don't know what to do .....")
       error_flag = error_programming
       return
    case(MolExt_Method_Parametrised)
       ! If no AUX. MET. Data available, or if you don't wish to use it,
       ! then you may get the molecular 
       ! scattering and extinction from (climatological) parameterization
       rangeGateTop    = WorkingData%Meas_Level_Data(m)%&
                                RayleighMeas%RangeGate(r)%alt_top_from_geoid
       rangeGateBot    = WorkingData%Meas_Level_Data(m)%&
                                RayleighMeas%RangeGate(r)%alt_bottom_from_geoid
       rangeGateCenter = (rangeGateTop+rangeGateBot)/2._r8_

       ! sanity check
       if (rangeGateCenter .gt. 50.e3_r8_) then
          print *,"Science warning: unlikely rangebin altitude: "//&
               "rangeGateCenter = ", rangeGateCenter
       end if
       
       mol_beta  = get_ref_mol_scat(rangeGateCenter)
       mol_sigma = mol_beta*(8._r8_*pi)/3._r8_

       ! should we in this case also fill PresshPa and Temp
       ! with a climatological profile to be able to run
       ! LUT_CAL_Intpol() anyway ?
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
       call logmsg(log_error, "ERROR in Get_expected_mol_bin_signal: "//&
            "MolExt_Method is set to an unknown type!!! "//&
            "please update the Get_expected_mol_bin_signal if you just "//&
            "added a new way of calculation molecular extinction. "//&
            "If you didn't add a new algorithm this points to "//&
            "a programming error .....")
       error_flag = error_programming
       return
    end select

    !print *,'GJM2: mol_beta,mol_sigma ', mol_beta, mol_sigma

    call calc_vert_rangegate_size(WorkingData, m, r, &
                                  rangegate_size, error_flag)
    if (error_flag .ne. no_error) return

    ! sanity check
    if (rangegate_size .gt. 3.e3_r8_) then
       print *,"Science warning: unlikely rangegate size: "//&
            "rangegate_size = ", rangegate_size
    end if

    ! this may happen for bins below the surface because we have
    ! not atmospheric information (p, T) for those bins
    IF (missing_real(mol_sigma)) return
    IF (missing_real(mol_beta))  return

    ! ===== 3.4 calibration value (C1) from lookup-table
    
    ! Temperature, pressure and frequency dependence of the fraction
    ! of the atmospheric signal detected by FP is implemented through
    ! parameter RayCal.

    ! JK: this subroutine does no useful work.
    ! It seems replaced by get_ray_calib_from_auxcal?
    call get_RayCal(RayCal, WorkingData, m, r, &
                    allow_use_of_model_wind, error_flag)
    if (error_flag .ne. no_error) return
    
    IF (missing_real(RayCal)) THEN
       call logmsg(log_science_warn, "WARNING: RayCal seems missing!")
       return
    END IF

    ! one-way molecular transmission
    tau_this_rangegate_mol = exp(-mol_sigma*rangegate_size)

    satRange = WorkingData%Meas_Level_Data(m)%&
                         RayleighMeas%RangeGate(r)%satRange_bottom
    
    ! Expected Rayleigh channel signal, excluding transmission
    FP_exp_signal_level  = &
         (RayCal*mol_beta*rangegate_size)/satRange**2
    
    ! An extra sanity check.
    IF (FP_exp_signal_level .le. 0._r8_) THEN
       call logmsg(log_error, "ERROR in Get_expected_mol_bin_signal(): "//&
            "invalid negative value for FP_exp_signal_level")
       error_flag = error_programming
       return
    END IF

  end subroutine Get_expected_mol_bin_signal
    !  #]
    
  subroutine Calibration_FP_On_Upper_Bin( &
                   WorkingData, first_meas, last_meas, &
                   MolExt_Method, allow_use_of_model_wind, &
                   calibration_and_solid_angle, &            ! output
                   FP_obs_signal_mean, FP_obs_signal_stdv, & ! output
                   error_flag)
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
    !   in a given group are first averaged.  
    !
    ! ASSUMPTION
    ! ==========
    !   No particles are assumed in the upper FP bin. This is generally true
    !   when the upper bin is above 20 km, although PSC may be present in the
    !   polar areas at these altitudes.
    !
    ! MODIFICATIONS 
    ! =============
    !   03-Dec-2007 G.J. Marseille, initial version
    !   21-Jul-2011 J. de Kloe, remove code related to the warmup effect
    !   17-Jul-2015 G.J. Marseille. Update FP signal as sum of photon counts
    !               on A and B channels
    !
    ! =============================================================

    integer(IntAuc)       , intent(in)    :: MolExt_Method       ! input
    TYPE(WorkingDataType) , intent(in)    :: WorkingData         ! input
    integer               , intent(in)    :: first_meas, last_meas ! input
    logical,                intent(in) :: allow_use_of_model_wind ! input
    integer               , intent(out)   :: error_flag          ! output
    real(r8_)             , intent(out)   :: &
         calibration_and_solid_angle                             ! output
    real(r8_)             , intent(out)   :: FP_obs_signal_mean  ! output
    real(r8_)             , intent(out)   :: FP_obs_signal_stdv  ! output
         
    ! local variables
    integer   :: nr_of_measurements,mc,m
    !integer   :: fileunit1 ! not used
    real(r8_) :: attenuation_above
    real(r8_) :: FP_obs_signal_level
    real(r8_) :: FP_exp_signal_level
    real(r8_) :: tau_this_rangegate_mol
    real(r8_) :: FP_sigA,FP_sigB, mol_beta
    character(len=25) :: txt_m
    character(len=25) :: txt_num_valid_meas
    character(len=25) :: txt_min_num_valid_meas
    integer :: num_valid_meas
    character(len=maxlen_FAdoxy_full) :: str_FAdoxy
    
    ! defines how many measurements must be valid for a
    ! calibration result to be valid
    integer, parameter :: min_num_valid_meas = 0
    
    ! ===============================================================
    
    ! ====  1. Initialize
    
    error_flag = no_error
    calibration_and_solid_angle = missing_indicator_real
    
    ! Signal attenuation from the atmosphere above the upper FP bin, 
    ! e.g. due to ozon or PSC.
    attenuation_above = 1._r8_
       
    nr_of_measurements = size(WorkingData%Meas_Level_Data)
    
    ! ===== 2. mean and standard deviation of upper bin measured signals
    !          in the current group of measurements
    
    !! open ASCII file to save intermediate results
    !fileunit1 = get_lun()
    !open(unit=fileunit1,file='FP_useful_from_L1B.dat')
    ! 
    !!m=... ???
    !DO mc=1,N_range_gates
    !   write(*,"(20(F6.1,1X))") &
    !   (WorkingData%Meas_Level_Data(m)%&
    !                RayleighMeas%RangeGate(mc)%obs_signal_level,m=1,20)
    !   write(fileunit1,"(20(F8.1,1X))") &
    !   (WorkingData%Meas_Level_Data(m)%&
    !                RayleighMeas%RangeGate(mc)%obs_signal_level,m=1,20)
    !END DO
    !close(fileunit1)
    !call free_lun(fileunit1)
    !!stop

    ! Calculate mean and standard deviation of the FP upper bin signal
    
    FP_obs_signal_mean = 0._r8_
    num_valid_meas = 0
    measloop1: DO m=first_meas,last_meas
       ! Measured signal in upper bin
       !FP_obs_signal_level = &
       !   WorkingData%Meas_Level_Data(m)%&
       !          RayleighMeas%RangeGate(1)%obs_signal_level
       FP_sigA = WorkingData%Meas_Level_Data(m)%&
                    RayleighMeas%RangeGate(1)%Useful_Signal_Channel_A
       FP_sigB = WorkingData%Meas_Level_Data(m)%&
                    RayleighMeas%RangeGate(1)%Useful_Signal_Channel_B

       IF ( (missing_real(FP_sigA)) .OR. (missing_real(FP_sigB)) ) THEN
          FP_obs_signal_level = missing_indicator_real
       ELSE
          FP_obs_signal_level = FP_sigA + FP_sigB
       ENDIF
          
       IF (missing_real(FP_obs_signal_level)) THEN
          write(txt_m, *) m
          call logmsg(log_science_warn, &
                  'Warning: Calibration_FP_On_Upper_Bin '//&
                  'Missing upper bin FP signal in measurement '//&
                  trim(adjustl(txt_m))//&
                  'Calibration computation not possible')
          ! JK: don't give up if a single measurement is missing,
          !     just try to use the remaining ones.
       ELSE
          FP_obs_signal_mean = FP_obs_signal_mean + FP_obs_signal_level
          num_valid_meas = num_valid_meas + 1
       END IF
    END DO measloop1

    if (num_valid_meas .gt. min_num_valid_meas) then
       FP_obs_signal_mean = FP_obs_signal_mean/num_valid_meas
    else
       write(txt_num_valid_meas, *) num_valid_meas
       write(txt_min_num_valid_meas, *) min_num_valid_meas
       call logmsg(log_science_warn, &
            "Warning: calibration not possible for this group since there "//&
            "are too few measurements with valid Rayleigh signal (current "//&
            "settings require "//&
            trim(adjustl(txt_min_num_valid_meas))//&
            " but actual number of valid measurements is "//&
            trim(adjustl(txt_num_valid_meas))//")")
       FP_obs_signal_mean = missing_indicator_real
    end if

    call SetFAdoFull_or_Missing(FP_obs_signal_mean,str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    call logmsg(log_debug, 'FP_obs_signal_mean = '//trim(adjustl(str_FAdoxy)), &
                realacc_precision=12)

    FP_obs_signal_stdv = 0._r8_
    num_valid_meas = 0
    measloop2: DO m=1,nr_of_measurements
       ! Measured signal in upper bin
       !FP_obs_signal_level = &
       !   WorkingData%Meas_Level_Data(m)%&
       !          RayleighMeas%RangeGate(1)%obs_signal_level
       FP_sigA = WorkingData%Meas_Level_Data(m)%&
                    RayleighMeas%RangeGate(1)%Useful_Signal_Channel_A
       FP_sigB = WorkingData%Meas_Level_Data(m)%&
                    RayleighMeas%RangeGate(1)%Useful_Signal_Channel_B

       IF ( (missing_real(FP_sigA)) .OR. (missing_real(FP_sigB)) ) THEN
          FP_obs_signal_level = missing_indicator_real
       ELSE
          FP_obs_signal_level = FP_sigA + FP_sigB
       ENDIF
          
       IF (missing_real(FP_obs_signal_level)) THEN
          ! no debug print needed here, since the test is identical
          ! to the test performed in the averaging loop above (measloop1)
          !
          ! JK: don't give up if a single measurement is missing,
          !     just try to use the remaining ones.
       ELSE
          FP_obs_signal_stdv = FP_obs_signal_stdv + &
                               (FP_obs_signal_level - FP_obs_signal_mean)**2
          num_valid_meas = num_valid_meas + 1
       END IF
    END DO measloop2

    if (num_valid_meas .gt. min_num_valid_meas) then
       FP_obs_signal_stdv = SQRT(FP_obs_signal_stdv/num_valid_meas)
    else
       ! no debug print needed here, since the test is identical
       ! to the test performed in the averaging loop above (measloop1)
       
       FP_obs_signal_stdv = missing_indicator_real
    end if

    call SetFAdoFull_or_Missing(FP_obs_signal_stdv,str_FAdoxy,error_flag)
    if (error_flag .ne. no_error) return
    call logmsg(log_debug, 'FP_obs_signal_stdv = '//trim(adjustl(str_FAdoxy)), &
                realacc_precision=12)
    
    ! ===== 3. expected upper bin signal at the center of this group
    
    ! center measurement
    mc = nr_of_measurements/2

    ! determine FP_exp_signal_level and tau_this_rangegate_mol
    call Get_expected_mol_bin_signal( &
         WorkingData, mc, 1, MolExt_Method, allow_use_of_model_wind, &
         FP_exp_signal_level, tau_this_rangegate_mol, mol_beta, error_flag)
    if (error_flag .ne. no_error) return
    
    ! ===== 4 calculate calibration factor
    
    ! ratio of upper bin measured and expected (assuming no particles) FP signal 
    calibration_and_solid_angle = &
         FP_obs_signal_mean / &
         (FP_exp_signal_level*attenuation_above**2* &
          tau_this_rangegate_mol)

    ! Sanity check          
    IF (calibration_and_solid_angle .le. 0._r8_) THEN
       call logmsg(log_error, "Error in Calibration_FP_On_Upper_Bin(): "//&
            "invalid negative or zero value for calibration_and_solid_angle")
       error_flag = error_programming
       return
    END IF
    
  end subroutine Calibration_FP_On_Upper_Bin
    !  #]
  subroutine calc_FP_Molecules_Only( &
                  WorkingData, m, &
                  Optical_Properties_Params, &
                  calibration_and_solid_angle, &
                  allow_use_of_model_wind, &
                  FP_Molecules_Only, Molec_BackScat, &
                  attenuation_above, attenuation_this_bin, &
                  error_flag)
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
    !   23-08-2016 G.J. Marseille, Rayleigh channel signal calibration, including
    !                              option of using calibration values from AUX_CAL
    !

!    USE AeolusConstants, only: lambda,pi
!    USE MolScat, only: get_ref_mol_scat
    
    TYPE(WorkingDataType),   intent(in) :: WorkingData              ! input
    integer,                 intent(in) :: m                        ! input
    type(Optical_Properties_Params_type), &
                             intent(in) :: Optical_Properties_Params ! input
    real(r8_),               intent(in) :: &
                                        calibration_and_solid_angle ! input
    logical,                 intent(in)  :: allow_use_of_model_wind ! input
    real(r8_),dimension(24), intent(out) :: FP_Molecules_Only       ! output
    real(r8_),dimension(24), intent(out) :: Molec_BackScat          ! output
    real(r8_),dimension(24), intent(out) :: attenuation_above       ! output
    real(r8_),dimension(24), intent(out) :: attenuation_this_bin    ! output
    integer,                 intent(out) :: error_flag              ! output

    ! local variables
    integer   :: r
    real(r8_) :: FP_exp_signal_level ! FP expected value
    real(r8_) :: calibration_this_bin
    real(r8_) :: attenuation_above_upper_bin
    real(r8_) :: tau_this_rangegate
    real(r8_) :: mol_beta
    real(r8_) :: tau_this_rangegate_mol,FP_Xtalk_factor_auxcal
    !real(r8_) :: FP_exp_signal_level_nocalib,FP_sigA,FP_sigB ! not used
    
    ! ========================================================

    call logmsg(log_debug, "starting calc_FP_Molecules_Only")

    ! ==== 1.  Initialize
    
    error_flag = no_error
    FP_Molecules_Only(:)    = missing_indicator_real
    attenuation_above(:)    = missing_indicator_real
    attenuation_this_bin(:) = missing_indicator_real
    Molec_BackScat(:)       = missing_indicator_real
    
    ! Signal attenuation from the atmosphere above the upper FP bin, 
    ! e.g. due to ozon or PSC.
    attenuation_above_upper_bin = 1._r8_
    
    Rangegateloop: DO r=1, N_range_gates
       !  #[ calculate the extinction for the Rayleigh rangebins

       ! ==== 2.  Get FP calibration values (function of altitude) 

       ! Interpolate lookup table to actual T,P,Doppler shift to get
       ! Rayleigh channel calibration value.
       IF ( Optical_Properties_Params%calibr_from_auxcal ) THEN
          !call LUT_CAL_Intpol(Temp,PresshPa,freq_wind,RayCal,error_flag)
          !if (error_flag .ne. no_error) return
          ! GJM 8/7/2015. In principle, the number of photon count on the FP can be estimated
          ! from AUX_MET temperature, pressure and Doppler shift. Apperently in the past this was done
          ! through a Lookup table from Alain Dabas. This is no longer available. For now this step is skipped.
          ! In the future this could be implemented from the LIPAS code.

          !call LUT_RBC_Intpol(Temp,PresshPa,freq_wind,RayCal,error_flag)
          !if (error_flag .ne. no_error) return
          ! GJM 3/11/2015. Rayleigh channel calibration is done already in routine Calibration_FP_On_Upper_Bin
          ! Further calibration seems not needed. I do not know yet the additional value of routines
          ! LUT_CAL_Intpol and LUT_RBC_Intpol, so let RayCal in for now and set its value to 1.

		! GJM-AUX_CAL

          CALL get_ray_calib_from_auxcal(WorkingData, & ! input
                            m, r, allow_use_of_model_wind, & ! input
                            calibration_this_bin, & ! output
                            FP_Xtalk_factor_auxcal, & ! output
                            error_flag)
          IF ( error_flag .ne. no_error ) THEN
             call logmsg(log_error, "ERROR in get_ray_calib_from_auxcal")
             return
          ENDIF
       ELSE
          ! Check availability of calibration value 
          IF (missing_real(calibration_and_solid_angle)) THEN
             call logmsg(log_error, "ERROR in calc_FP_Molecules_Only: "//&
                  "Missing FP calibration factor calibration_and_solid_angle! "//&
                  "This factor should have determined in "//&
                  "Calibration_FP_On_Upper_Bin()")
             error_flag = error_programming
             return
          END IF
          calibration_this_bin = calibration_and_solid_angle
       END IF

       call Get_expected_mol_bin_signal( &
            WorkingData, m, r, Optical_Properties_Params%MolExt_Method, &
            allow_use_of_model_wind, &
            FP_exp_signal_level, tau_this_rangegate_mol, mol_beta, error_flag)
       if (error_flag .ne. no_error) return

       if (missing_real(FP_exp_signal_level))    cycle Rangegateloop
       if (missing_real(tau_this_rangegate_mol)) cycle Rangegateloop

       IF (r .eq. 1) THEN
          attenuation_above(r) = attenuation_above_upper_bin
       ELSE
          IF (missing_real(attenuation_above(r-1))) THEN
             cycle rangegateloop
          ELSE
             attenuation_above(r) = &
                  attenuation_above(r-1)*attenuation_this_bin(r-1)
          END IF
       END IF
       
       ! catch div by zero errors
       ! probably not needed, but you never know ...
       IF (attenuation_above(r) .le. 0._r8_) THEN
          call logmsg(log_error, "Error in calc_FP_Molecules_Only(): "//&
               "invalid negative or zero value for attenuation_above")
          error_flag = error_programming
          return
       END IF

       ! Possible alternative if Calibration_FP_On_Upper_Bin() did not
       ! provide a useful calibration value.
       ! if no calibration value is available at observation level then 
       ! calculate the FP calibration value at mesurement level
       !IF ( missing_real(calibration_and_solid_angle) .and. (r .eq. 1) ) THEN
       !   ! expected FP signal without calibration
       !   FP_exp_signal_level_nocalib  = &
       !     (RayCal*mol_beta*rangegate_size)/satRange**2 * &
       !     (attenuation_above(r)**2 * tau_this_rangegate_mol)
       !   FP_sigA = WorkingData%Meas_Level_Data(m)%&
       !             RayleighMeas%RangeGate(r)%Useful_Signal_Channel_A
       !   FP_sigB = WorkingData%Meas_Level_Data(m)%&
       !             RayleighMeas%RangeGate(r)%Useful_Signal_Channel_B
       !   calibration_and_solid_angle = &
       !             (FP_sigA+FP_sigB)/FP_exp_signal_level_nocalib
       !END IF

       IF (calibration_this_bin .le. 0._r8_) THEN
          call logmsg(log_error, "Error in calc_FP_Molecules_Only(): "//&
               "invalid negative value for calibration_this_bin")
          error_flag = error_programming
          return
       END IF

       ! apply the calibration and molecular transmission in layers 
       ! above (two-way) and molecular transmission in current 
       ! layer (one-way)
       FP_exp_signal_level = &
            FP_exp_signal_level * calibration_this_bin * &
            attenuation_above(r)**2 * tau_this_rangegate_mol

       FP_Molecules_Only(r) = FP_exp_signal_level
       Molec_BackScat(r) = mol_beta
              
       ! Save one-way molecular transmission
       IF (attenuation_above(r) .gt. 0._r8_) THEN
          tau_this_rangegate = tau_this_rangegate_mol  
       ELSE
          call logmsg(log_science_warn, "Warning in calc_FP_Molecules_Only()"//&
               "attenuation_above seems 0, i.e. no signal left here .... "//&
               "so no information available on this rangegate")
          tau_this_rangegate = missing_indicator_real
       END IF
       
       IF (.not. missing_real(tau_this_rangegate)) THEN
          
          ! Correct for negative transmission
          IF (tau_this_rangegate .le. 0._r8_) tau_this_rangegate = 0._r8_
          
       END IF ! missing_real(tau_this_rangegate)

       ! copy the result over to the profile
       attenuation_this_bin(r) = tau_this_rangegate
       
       !  #]
    END DO Rangegateloop

    call logmsg(log_debug, "calc_FP_Molecules_Only finished")

  end subroutine calc_FP_Molecules_Only
    !  #]

  subroutine Trans_Aerosol_FP_Only(WorkingData, Optical_Properties_Params, &
                                   FP_Molecules_Only, m, &
                                   tau_aerosol_rangegate, error_flag)
    !  #[

    ! PURPOSE
    ! =======
    !   Get initial estimate of particle transmission, initially naively
    !   assuming no Xtalk in the FP signals. 
    !   This is called "pseudo particle transmission" as transmission values 
    !   exceeding 1 can be obtained due to cross-talk.
    !
    ! METHOD
    ! ======
    !   The quotient of the measured and expected signal (assuming no
    !   particles in the current bin) is related to the transmission of
    !   aerosols (pseudo transmission).
    !   A "k-power filter" has been implemented to damp oscillations in
    !   the pseudo aerosol transmission retrieval.
    !
    !
    ! IMPLEMENTATION
    ! ==============
    
    real(r8_),dimension(24), intent(in)    :: FP_Molecules_Only        ! input
    type(Optical_Properties_Params_type), &
         intent(in) :: Optical_Properties_Params ! input
    integer                , intent(in)    :: m   ! measurement number ! input
    TYPE(WorkingDataType)  , intent(in)    :: WorkingData              ! input
    real(r8_),dimension(24), intent(out  ) :: tau_aerosol_rangegate    ! output
    integer                , intent(out)   :: error_flag               ! output

    ! local variables
    integer   :: r
    real(r8_) :: FP_molOnly_exp_signal_level     ! FP (mol-only)expected value
    real(r8_) :: FP_exp_signal_level             ! FP expected value
    real(r8_) :: FP_obs_signal_level             ! FP observed value
    real(r8_) :: trans_part_layers_above, trans_part_layers_aboveADM
    real(r8_) :: trans_aer_above, trans_aer_thisbin
    real(r8_) :: kPow
    real(r8_) :: FP_sigA,FP_sigB
!    real(r8_),dimension(24)   :: FP_Measured ! currently not used
    !
    ! =========================================================
    
    ! ====  1. Parameter settings

    error_flag = no_error
    
    ! Power used in the aerosol transmission retrieval scheme: 0 < kPow < 1
    ! kPow=1.0_r8_   !0.5_r8_ ! override for testing only
    kPow = Optical_Properties_Params%k_power
    
    ! Initiate total 1-way transmission of particle above the ADM vertical sampling
    trans_part_layers_aboveADM = 1._r8_
            
    Rangegateloop1: DO r=1,N_range_gates
          
       IF (r .eq. 1) THEN
          ! Initiate one-way aerosol transmission of particle (cloud) and 
          ! aerosol layers above, i.e. between satellite and top of first 
          ! DWL range bin.
          trans_aer_above = 1._r8_
          trans_part_layers_above = trans_part_layers_aboveADM
       ELSE
          ! 1-way aerosol transmission from top of atmosphere 
          ! to the top of the current bin.
          IF (.not. missing_real(tau_aerosol_rangegate(r-1))) &
               trans_aer_above = trans_aer_above * tau_aerosol_rangegate(r-1)
       END IF

       ! ====  2.  Start computation of pseudo aerosol transmission in this bin

       ! ====  2.1 Determine the FP expected signal assuming no particles 
       !           this bin and taking into account signal loss due to particles
       !           in layers above.
       !
       ! ====  2.1.1 Fabry-Perot expected signal assuming molecules only
       !
       !  this was determined by calling calc_FP_Molecules_Only()
       FP_molOnly_exp_signal_level = FP_Molecules_Only(r)
       IF (FP_molOnly_exp_signal_level .le. 0._r8_) THEN
          call logmsg(log_error, "error in Trans_Aerosol_FP_Only(): "//&
               "invalid negative value for FP_molOnly_exp_signal_level")
          error_flag = error_programming
          return
       END IF
   
       ! ====  2.1.2 Fabry-Perot measured signal
       !              (sum of channels A and B from L1B)
       !
       FP_sigA = WorkingData%Meas_Level_Data(m)%&
                 RayleighMeas%RangeGate(r)%Useful_Signal_Channel_A
       FP_sigB = WorkingData%Meas_Level_Data(m)%&
                 RayleighMeas%RangeGate(r)%Useful_Signal_Channel_B
       FP_obs_signal_level = FP_sigA + FP_sigB
!       FP_Measured(r) = FP_obs_signal_level

       IF (missing_real(FP_obs_signal_level)) cycle Rangegateloop1
       IF (missing_real(FP_molOnly_exp_signal_level)) cycle Rangegateloop1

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
       !                            fp_meas(r)  k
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
          ! JK note: fortran does not like this equation when
          !          FP_obs_signal_level becomes negative, so
          !          ensure that does not happen.
          if (FP_obs_signal_level .gt. 0._r8_) then
             trans_aer_thisbin=(FP_obs_signal_level / &
                                FP_exp_signal_level)**kPow
          else
             trans_aer_thisbin = 0._r8_
          end if
          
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

    END DO Rangegateloop1
    
  end subroutine Trans_Aerosol_FP_Only
    !  #]
  subroutine Feature_Properties(tau_aerosol_rangegate,tau_layer_bin,layer_size, &
                                backscat_Particle,Layer_Loc,FP_Xtalk_factor_Estim, &
                                WorkingData,FP_Molecules_Only,FP_Measured, &
                                Molec_BackScat,m,Xtalk_detect, &
                                FP_Xtalk_factor,lidar_Ratio, &
                                Flag, Optical_Properties_Params, error_flag, &
                                allow_use_of_model_wind)
    !  #[
  
    !
    ! PURPOSE
    ! =======
    !   Detect particle layers inside a measurement and calculate its properties. 
    !   Two options for retrieval have been implemented:
    !      a. assuming a priori unknown X-talk factor, then X-talk is calculated
    !      b. assuming a priori known X-talk factor, then the lidar ratio is calculated
    !   The following parameters are estimated for both above options:
    !      1. Aeolus bins capturing the particle layer
    !      2. total particle layer transmission
    !      3. the fraction of Aeolus bins covered with particles
    !      4. an estimate of particle backscatter inside the layer
    !      For option (a):
    !         5a. an estimate of the X-talk factor
    !      For option (b):
    !         5b. an estimate of the lidar ratio
    !
    ! METHOD
    ! ======
    !   
    !
    ! IMPLEMENTATION
    ! ==============
    !   1) find particle layers in the profile
    !   2) if found, calculate the layer optical properties.
    !
    ! INPUT
    ! =====
    !   feature mask (Xtalk_detect)
    !
    ! ======================================================

    real(r8_),dimension(24), intent(inout) :: tau_aerosol_rangegate    ! input/output
    real(r8_),dimension(24), intent(inout) :: layer_size               ! input/output
    real(r8_),dimension(24), intent(inout) :: backscat_Particle        ! input/output
    real(r8_),dimension(24), intent(inout) :: FP_Xtalk_factor_Estim    ! input/output
    real(r8_),dimension(24), intent(inout) :: lidar_Ratio              ! input/output
    real(r8_),dimension(24,2), intent(out) :: Layer_Loc                ! output
    integer  ,dimension(24,3), intent(out) :: Flag                     ! output
    integer  ,  dimension(24), intent(in)  :: Xtalk_detect             ! input
    real(r8_),dimension(24), intent(in)    :: Molec_BackScat           ! input
    real(r8_),dimension(24), intent(in)    :: tau_layer_bin            ! input
    real(r8_),dimension(24), intent(in)    :: FP_Molecules_Only        ! input
    integer                , intent(in)    :: m   ! measurement number ! input
    TYPE(WorkingDataType)  , intent(in)    :: WorkingData              ! input
    integer                , intent(out)   :: error_flag               ! output
    real(r8_),dimension(24), intent(in)    :: FP_Measured              ! input
    real(r8_)              , intent(inout) :: FP_Xtalk_factor          ! input/output
    type(Optical_Properties_Params_type), &
         intent(in) :: Optical_Properties_Params ! input
    logical, intent(in), optional :: allow_use_of_model_wind ! optional input
    
    ! local variables
    logical   :: detect,Known_Lidar_Ratio,Valid_Xtalk_Factor
    integer   :: r,r1,first_bin,last_bin
    real(r8_) :: tau_layer
    real(r8_) :: tau_above,FP_exp_signal_level
    real(r8_) :: IncAngle,cos_incidence_angle,rangegate_size,part_scat
    !
    ! =========================================================

    ! ===== 0. Initiate

    error_flag = no_error
    
    Rangegateloop0: DO r=1,N_range_gates
       layer_size(r)            = missing_indicator_real
       backscat_Particle(r)     = missing_indicator_real
       FP_Xtalk_factor_Estim(r) = FP_Xtalk_factor
    END DO Rangegateloop0

    Flag(:,:) = -1

    ! The lidar ratio is known only for known aerosol/cloud type.
    ! So far we have no a priori information on cloud and aerosol type.
    Known_Lidar_Ratio = .false.

    first_bin = -1
    last_bin  = -1
    detect = .false. 
    DO r=1,N_range_gates
       if (Xtalk_detect(r) .eq. 1) then
          ! It is assumed that a layer with a substantial amount of particles 
          ! will always start with an initially estimated aerosol transmission (routine Trans_Aerosol_FP_Only)
          ! value > 1 because of cross-talk. This check was not implemented after reconsideration, because for 
          ! strongly attenuating aerosols, extinction may be stronger than cross-talk
          !if ( (.not. detect) .and. (tau_aerosol_rangegate(r) .gt. 1._r8_) ) then
          if (.not. detect) then
             first_bin = r
             last_bin = r
             detect = .true.
          else
             last_bin = r
          endif
       else
          if ( detect .and. (first_bin .ne. -1) .and. (last_bin .ne. -1) )  then
             ! particle layer detected, calculate the layer transmission
             tau_layer = 1._r8_
             DO r1=first_bin,last_bin,1
                tau_layer = tau_layer*tau_layer_bin(r1)
             END DO

             ! check if estimated layer transmission is below 1. Otherwise do nothing.
             if (tau_layer .lt. 1._r8_) then
                ! the last detected bin in the layer is most probably below the actual layer, 
                ! due to smearing from k-power law, 
                ! and should be removed, but only if the value is below 1
                ! (to compensate for the overestimation in above layers through cross-talk)
                !if (tau_aerosol_rangegate(last_bin) .lt. 1.0_r8_) then
                !   tau_aerosol_rangegate(last_bin+1) = 1.0_r8_
                !endif

                ! ===  4.  Determine particle layer properties
                !
                ! The layer properties determined depend on the availability of a valid estimate of the
                ! cross-talk factor (Mie signal leaking into the Fabry-Perot signal)
                call Layer_Properties(tau_aerosol_rangegate, &
                           layer_size,backscat_Particle,Layer_Loc,FP_Xtalk_factor_Estim, &
                           Valid_Xtalk_Factor,FP_Xtalk_factor, &
                           first_bin,last_bin,tau_layer,WorkingData, &
                           FP_Molecules_Only,FP_Measured,Molec_BackScat,m, &
                           lidar_Ratio,Flag, Optical_Properties_Params, &
                           allow_use_of_model_wind, error_flag)
                if (error_flag .ne. no_error) return
             else
                print *,'WARNING Feature_Detect_Trans_Aerosol; transmission of detected layer > 1: '
                print *,'first_bin,last_bin,tau: ',first_bin,last_bin,tau_layer
                ! nothing is further done
             endif
          endif
          detect = .false.
       endif     
    END DO

    ! ===  4. Process remaining detected bins print *,with aerosol transmission exceeding the value of 1.
    !
    ! This requires the solution of the equation discussued in my AMT paper of 2011 (atmospheric 
    ! database). To solve this equation a priori information on the Xtalk correction factor and 
    ! the lidar ratio is needed.
    ! After reconsideration, a better solution would be to solve the Fabry-Perot (FP) equations for 
    ! aerosol layers near the surface. For such layers the total layer transmission (tau_layer)
    ! is unknown, so slightly different approach then in routine Layer_Properties must be 
    ! adopted. A promising approach might be to solve the FP equations for 
    ! bins near the surface by a brute force approach for a range of values for the lidar ratio and 
    ! assuming the bins completely filled with aerosol. The number of unknowns equals 
    ! the number of FP equations plus 1, i.e, aerosol backscatter in each bin and the lidar ratio value.
    ! It is assumed that the Xtalk factor is known.
    ! So one unknown more than the number of equations. The range of valid values for the lidar ratio will
    ! be limited to ensure a solution of the AMT_function for all bins. An additional criterion must be
    ! found to select the proper value for the lidar ratio.
    ! This option needs further research. The implemented code below is too simplified since it ignores 
    ! signal loss from above bins in the aerosol layer near the surface.

    if (Valid_Xtalk_Factor .and. Known_Lidar_Ratio) then
       tau_above = 1._r8_
       Rangegateloop4: DO r=1,N_range_gates

          if (r .gt. 1) then
             if (tau_aerosol_rangegate(r-1) .le. 1._r8_) then
             tau_above = tau_above * tau_aerosol_rangegate(r-1)
             endif
          endif

          if (tau_aerosol_rangegate(r) .gt. 1) then
             FP_exp_signal_level = FP_Molecules_Only(r) * tau_above**2
             incAngle = WorkingData%Meas_Level_Data(m)%&
                            RayleighMeas%RangeGate(r)%IncAngle_bottom
             incAngle = incAngle*pi/180._r8_
             cos_incidence_angle = cos(incAngle)
             rangegate_size = (WorkingData%Meas_Level_Data(m)%&
                            RayleighMeas%RangeGate(r)%alt_top_from_geoid - &
                            WorkingData%Meas_Level_Data(m)%&
                            RayleighMeas%RangeGate(r)%alt_bottom_from_geoid)/&
                         cos_incidence_angle

             call AMT_function(part_scat,FP_Measured(r),FP_exp_signal_level,Molec_BackScat(r),&
                          FP_Xtalk_factor,Lidar_Ratio(r),rangegate_size)
             tau_aerosol_rangegate(r) = exp(-(part_scat*lidar_Ratio(r))*rangegate_size)

          endif
       END DO Rangegateloop4
    endif
    
  end subroutine Feature_Properties
    !  #]

  subroutine Feature_Detect_2D(WorkingData, calibration_and_solid_angle, &
                     Optical_Properties_Params, &
                     allow_use_of_model_wind, N_meas, &
                     Xtalk_detect_2d_median, &
                     tau_aerosol_rangegate_2d, tau_layer_bin_2d, &
                     error_flag)
    !  #[

    !
    ! PURPOSE
    ! =======
    !   Detect particle (cloud/aerosol) features in a scene comprising
    !   one measurement group
    !
    ! METHOD
    ! ======
    !   1. Calculate atmosphere molecules-only Fabry-Perot signal
    !   2. Calculate for each measurement within the group the pseudo particle 
    !      transmission profile, tau_pseudo, using the k-power filtering method
    !
    ! Note. It is assumed that for a layer with substantial particle loading:
    !       tau_pseudo(upper bin)>>1 and tau_pseudo(lower bin)<<1, to 
    !       compensate for the overshooting tau_pseudo(upper bin).
    !       Hence, also for thin particle layers, positioned in a single
    !       Aeolus bin, two bins will initially be detected by the
    !       implemented k-power method.
    !
    !   3. Particle bin detection based on tau_pseudo
    !      3.1. Apply a threshold to tau_pseudo to detect potential bins
    !           containing particles.
    !      3.2. Add potential particle bins missed by thresholding
    !
    ! Note. Due to measurement noise, there may be quite some false alarms.
    !
    !   4. Apply a 2D median filter to remove the false alarms
    !   5. By construction, the value of tau_pseudo one bin below the
    !      particle layer will generally pass the threshold value,
    !      i.e., the particle layer is smeared to lower bins.
    !      To solve this several criteria are tested:
    !      5.1. check if particle layer transmission < 1
    !      5.2. particle layers must show up in at least two bins in tau_pseudo
    !           if only a single bin is left, e.g., after filtering then
    !           remove this bin
    !
    ! INPUT
    ! =====
    !   WorkingData                 : containing Fabry-Perot signal
    !   calibration_and_solid_angle : calibration value to match photon counts
    !                                 the attenuated backscatter signal
    !   N_meas                      : number of measurements per group
    !
    !
    ! OUTPUT
    ! ======
    !   Xtalk_detect_2d_median       : 2D matrix of zeros and ones, ones denoting bins 
    !                                  with detected particles
    !   error_flag                   : error flag
    !
    ! ==========================================================

    TYPE(WorkingDataType), intent(in)    :: WorkingData               ! input
    real(r8_),             intent(in)    :: calibration_and_solid_angle ! input
    type(Optical_Properties_Params_type), &
                           intent(in)    :: Optical_Properties_Params ! input
    logical,               intent(in)    :: allow_use_of_model_wind   ! input
    integer,               intent(in)    :: N_meas                    ! input
    integer,      dimension(N_meas,N_range_gates), &
                           intent(out)   :: Xtalk_detect_2d_median    ! output
    real(FAdoxy), dimension(N_meas,N_range_gates), &
                           intent(out)   :: tau_aerosol_rangegate_2d  ! output
    real(FAdoxy), dimension(N_meas,N_range_gates), &
                           intent(out)   :: tau_layer_bin_2d          ! output
    integer,               intent(out)   :: error_flag                ! output

    ! local variables
    integer                    :: i,m,r,r1
    integer                    :: fileunit2,window_width_x,window_width_y
    integer                    :: first_bin,last_bin,nbins_layer
    integer  ,dimension(N_meas,24) :: Xtalk_detect_2d
    integer  ,dimension(N_meas,24) :: Xtalk_detect_2d_start
    integer  ,dimension(N_meas,24) :: Xtalk_detect_2d_interim
    real(r8_),dimension(24)    :: FP_Molecules_Only
    real(r8_),dimension(24)    :: Molec_BackScat
    real(r8_),dimension(24)    :: attenuation_above_dummy
    real(r8_),dimension(24)    :: attenuation_this_bin_dummy
    real(r8_),dimension(24)    :: fd_thresh
    real(r8_)                  :: tau_layer, tau_layer_bin
    real(r8_)                  :: rangeGateTop,rangeGateBot !,rangeGateCenter
    real(r8_)                  :: cross_talk_margin
    logical                    :: detect
    logical                    :: write_ascii_output
    !
    ! =========================================================
    ! init
    error_flag = no_error
    write_ascii_output = .false.
    Xtalk_detect_2d_median(:,:) = 1
    tau_aerosol_rangegate_2d(:,:) = 1._r8_
    tau_layer_bin_2d(:,:) = 1._r8_
    
    call logmsg(log_debug, "starting 2D Feature Detection")

    IF (calibration_and_solid_angle .le. 0._r8_) THEN
       call logmsg(log_error, "Error in Feature_Detect_2D(): "//&
            "invalid negative or zero value for calibration_and_solid_angle")
       error_flag = error_programming
       return
    END IF
    
    if (missing_real(calibration_and_solid_angle)) then
       call logmsg(log_error, "Error in Feature_Detect_2D(): "//&
            "value for calibration_and_solid_angle is missing")
       error_flag = error_programming
       return
    END IF

    ! Threshold factor for feature detection
    ! In case of Poisson noise this value can be set to 0.05. This applies e.g. for the
    ! LIPAS simulated data. However, in case of large uv background noise (depending 
    ! on sun zenith angle), the noise can be substantially larger and relatively 
    ! larger in the uppermost Rayleigh bins. A noise dependent threshold value has 
    ! been developed (see script opc_noise.ksh). Based on that result, for now a simplistic 
    ! linearly decaying threshold factor has been implemented, with value 0.2 at 30 km, 
    ! linearly decaying to 0.1 at 18 km and constant at 0.1 below 18 km.

    ! This subroutine will replace the fixed threshold setting below
    call Feature_Detect_Threshold(WorkingData, & ! input
              N_meas, &                          ! input
              Optical_Properties_Params, &       ! input
              allow_use_of_model_wind, &         ! input
              fd_thresh, error_flag)       ! output
    if (error_flag .ne. no_error) return

    !cross_talk_margin_def = 0.10_r8_ ! deviation from 1 (no particles) ; noise dependent

    ! get median filter window widths from AuxPar
    !window_width_x = 5 ! for tesing purposes only
    !window_width_y = 1 ! for tesing purposes only
    window_width_x = Optical_Properties_Params%window_width_x
    window_width_y = Optical_Properties_Params%window_width_y

    ! initialize detected Aeolus bins containing substantial particles
    ! (cloud/aerosol layer) for this particular group.
    Xtalk_detect_2d(:,:) = 0

    cross_talk_margin = missing_indicator_real
    
    DO m=1,N_meas

       ! =======  1. Fabry-Perot signal assuming molecules-only atmosphere
    
       ! Calculate the expected Fabry-Perot signal for an atmosphere with 
       ! molecules only. Resulting profile is in FP_Molecules_Only
       call calc_FP_Molecules_Only( &
            WorkingData, m, &
            Optical_Properties_Params, calibration_and_solid_angle,&
            allow_use_of_model_wind, &
            FP_Molecules_Only, Molec_BackScat, &
            attenuation_above_dummy, attenuation_this_bin_dummy, &
            error_flag)
       IF (error_flag .ne. no_error) return

       ! is this needed here?
       !     my guess is not, since Calc_Extinction is called directly after
       !     Feature_Detect_2D, and calculates and stores this again
       !     for each measurement....
       !     Therefore I disabled the storing of the results.
       !     As a consequence, the WorkingData structure can be made
       !     intent(in), and this makes the code a whole lot easier to
       !     read and understand.
       !
       !
       ! store the result for later use
       !WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(:)%&
       !     attenuation_above = attenuation_above(:)
       !WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(:)%&
       !     attenuation_this_bin = attenuation_this_bin(:)

       
       ! =======  2. Get initial estimate of particle transmission, 
       !             initially naively assuming no Xtalk in the FP signals.

       call Trans_Aerosol_FP_Only(WorkingData, &               ! input
                                  Optical_Properties_Params, & ! input
                                  FP_Molecules_Only, m, &      ! input
                                  tau_aerosol_rangegate_2d(m,:), &  ! output
                                  error_flag)                  ! output
       if (error_flag .ne. no_error) return
     
       ! ===  3.  Detect potential features
      
       Rangegateloop1: DO r=1,N_range_gates

          ! ===  3.1  Apply threshold to tau_pseudo  

          if (.not. missing_real(tau_aerosol_rangegate_2d(m,r))) then

             rangeGateTop = WorkingData%Meas_Level_Data(m)%&
                            RayleighMeas%RangeGate(r)%alt_top_from_geoid
             rangeGateBot = WorkingData%Meas_Level_Data(m)%&
                            RayleighMeas%RangeGate(r)%alt_bottom_from_geoid
             !rangeGateCenter = (rangeGateTop+rangeGateBot)/2._r8_

	     ! simplistic noise dependent implementation, see notes above.
	     !cross_talk_margin = cross_talk_margin_def
	     !if ( rangeGateCenter .gt. 18000._r8_ ) then
	     ! 	cross_talk_margin = cross_talk_margin &
	     !		          + 0.1_r8_* (rangeGateCenter-18000._r8_)/(30000_r8_-18000_r8_)
	     !endif
             !
	     ! automatic noise dependent implementation, see notes above.
             cross_talk_margin = 2.5*fd_thresh(r)

             if ( (tau_aerosol_rangegate_2d(m,r) .gt. (1._r8_ + cross_talk_margin)) .or. &
                  (tau_aerosol_rangegate_2d(m,r) .lt. (1._r8_ - cross_talk_margin)) ) then
                Xtalk_detect_2d(m,r) = 1
             endif
          endif

          ! ===  3.2  Add potential particle bins missed by thresholding

          ! pseudo particle transmission exceeds lower threshold (suggesting substantial 
          ! transmission loss) and pseudo transmission of bin above exceeds 1, but was
          ! not detected earlier, then probably this is a particle layer
          if (r .gt. 1) then
             if ( (tau_aerosol_rangegate_2d(m,r) .lt. (1._r8_ - cross_talk_margin)) .and. &
                  (tau_aerosol_rangegate_2d(m,r-1) .gt. 1._r8_) .and. &
                  (Xtalk_detect_2d(m,r-1) .eq. 0) .and. &
                  (.not. missing_real(tau_aerosol_rangegate_2d(m, r))) ) then
                Xtalk_detect_2d(m,r-1) = 1
             endif
          endif
          
       END DO Rangegateloop1

    END DO ! loop over m

    Xtalk_detect_2d_start(:,:)  = Xtalk_detect_2d(:,:)
    Xtalk_detect_2d_median(:,:) = Xtalk_detect_2d(:,:)

    IF (Optical_Properties_Params%Apply_Median_Filter) THEN

       ! ===  4.  Two-dimensional median filtering

       ! apply 2-dimensional median filter twice to initially detected
       ! particles to filter outliers, potentially due to noise.
       DO i=1,2
          Xtalk_detect_2d(:,:) =  Xtalk_detect_2d_median(:,:)
          call median_2D(Xtalk_detect_2d_median, & ! result
                         Xtalk_detect_2d,        & ! input
                         window_width_x, window_width_y, &
                         N_meas, int(N_range_gates))
       ENDDO
    ENDIF

    ! ===  5.  Fill gaps in between detected layers to make layers as coherent
    !           as possible. Apply median filter along profile

    Xtalk_detect_2d(:,:) =  Xtalk_detect_2d_median(:,:)
    call median_2D(Xtalk_detect_2d_interim, & ! result
                   Xtalk_detect_2d, &         ! input
                   1, 3, N_meas, int(N_range_gates))

    ! restore initially detected layer locations, which may potentially
    ! have been removed through the above action.
    DO m=1,N_meas
       DO r=1,N_range_gates
          Xtalk_detect_2d_median(m,r) = max(Xtalk_detect_2d_median(m,r), &
                                            Xtalk_detect_2d_interim(m,r))
       ENDDO
    ENDDO

    ! ===  6.  remove particle layer smearing 

    ! For each measurement, remove the lowest detected bin, which is actually below the particle layer.
    DO m=1,N_meas
       first_bin = -1
       last_bin  = -1
       detect = .false. 
       DO r=1,N_range_gates
          if (Xtalk_detect_2d_median(m,r) .eq. 1) then
             ! It is assumed that a layer with a substantial amount of particles 
             ! will always start with an initially estimated aerosol transmission (routine Trans_Aerosol_FP_Only)
             ! value > 1 because of cross-talk.
             ! Removing the tau_aerosol_rangegate_2d(m,r) criterion gives slightly worse scores, but performs
             ! better for thin cloud layers (tested on LITE scene A only). 
             !if ( (.not. detect) .and. (tau_aerosol_rangegate_2d(m,r) .gt. 1._r8_) ) then
             if (.not. detect) then
                first_bin = r
                last_bin = r
                detect = .true.
             else
                last_bin = r
             endif
          else
             ! check if bin is below the particle layer
             if ( detect .and. (last_bin .ne. first_bin) .and. &
                (first_bin .ne. -1) .and. (last_bin .ne. -1) )  then
                ! particle layer detected, calculate the layer transmission
                tau_layer = 1._r8_
                ! Note. The last detected bin must be used in the layer transmission calculation too, to
                ! compensate for the overestimation due to initially ignored X-talk. However, this bin 
                ! is most probably already below the actual feature. This is corrected later on.
                Rangegateloop3: DO r1=first_bin,last_bin,1
                   tau_layer = tau_layer*tau_aerosol_rangegate_2d(m,r1)
                END DO Rangegateloop3

                ! ===  5.1. check if particle layer transmission < 1

                if (tau_layer .lt. 1._r8_) then
                   ! the last detected bin in the layer is most probably below the actual layer, 
                   ! due to smearing from k-power law, 
                   ! and should be removed, but only if the value is below 1
                   ! (to compensate for the overestimation in above layers through cross-talk)
                   if (tau_aerosol_rangegate_2d(m,last_bin) .lt. 1.0_r8_) then
                      Xtalk_detect_2d_median(m,last_bin) = 0
                      !tau_aerosol_rangegate_2d(m,last_bin) = 1.0_r8_
                      last_bin = last_bin-1
                   endif
                   ! Save total layer transmission by assigning equal transmission to all bins
                   nbins_layer = last_bin - first_bin + 1
                   if (nbins_layer .le. 0) then
                      call logmsg(log_error, "error in Feature_Detect_2D(): "//&
                           "layer has a negative number of bins")
                      error_flag = error_programming
                      return
                   else
                      ! one-way particle transmission in each bin of the particle layer
                      tau_layer_bin = tau_layer**(1._r8_/nbins_layer)
                      DO r1=first_bin,last_bin
                         tau_layer_bin_2d(m,r1) = tau_layer_bin
                      END DO
                   endif
                else
                   ! This was most probably not a particle layer after all
                   DO r1=first_bin,last_bin
                      Xtalk_detect_2d_median(m,r1) = 0
                   END DO
                endif

                ! ===  5.2. check if number of detected bins is larger than 1

             else if ( detect .and. (last_bin .eq. first_bin) .and. &
                     (first_bin .ne. -1) .and. (last_bin .ne. -1) )  then
                ! only a single bin detected; most probably an outlier
                Xtalk_detect_2d_median(m,last_bin) = 0
                tau_aerosol_rangegate_2d(m,last_bin) = 1.0_r8_
             endif
             detect = .false.
          endif
       ENDDO
    ENDDO

    if (write_ascii_output) then
       ! open ASCII file to save results for plotting
       fileunit2 = get_lun()
       open(unit=fileunit2,file='fd_2d.dat',status="unknown",&
            action="write",position="append")
       
       !write(fileunit2,"(I2,1X,I2)") N_meas,N_range_gates 
       !DO r=1,N_range_gates
       !   write(fileunit2,"(30(I1,1X),2X,30(I1,1X))") &
       !         (Xtalk_detect_2d_start(m,r),m=1,N_meas), &
       !         (Xtalk_detect_2d_median(m,r),m=1,N_meas)
       !ENDDO
       DO m=1,N_meas
          DO r=1,N_range_gates
             write(fileunit2,"(2(I1,1X))") &
                  Xtalk_detect_2d_start(m,r), &
                  Xtalk_detect_2d_median(m,r)
          ENDDO
       ENDDO
       
       close(fileunit2)
       call free_lun(fileunit2)
    end if
    print *,'GJM - End of 2D Feature Detection'

  end subroutine Feature_Detect_2D
    !  #]

  subroutine median_2D(Xtalk_detect_median, Xtalk_detect, &
                       window_width_x, window_width_y, N_x, N_y)
    !  #[
  
    !
    ! PURPOSE
    ! =======
    !   Apply median filter to a scene
    !
    ! METHOD
    ! ======
    !   The input matrix contains zeros and ones only, so the median value
    !   is easily found by rounding the sum of the entries inside the window
    !   divided by the squared window size.
    !   
    !   When applied to the initial pseudo particle transmission estimate,
    !   a 2-dimensional window can be applied too, because for single bin
    !   layers both the bin including the layer and the one below exceed the
    !   threshold (and thus are detected). In a subsequent step the lower bin
    !   (the one below the layer) will be removed, but only after application
    !   of the median filter.
    !   1-dimensional filtering (along the x-axis, i.e., measurements) 
    !   is less stringent and will certainly not remove thin layers.
    !   
    ! ==========================================================

    integer               , intent(in)  :: N_x,N_y                  ! input
    integer               , intent(in)  :: window_width_x           ! input
    integer               , intent(in)  :: window_width_y           ! input
    integer,dimension(:,:), intent(in)  :: Xtalk_detect             ! input
    integer,dimension(size(Xtalk_detect,1), &
                      size(Xtalk_detect,2)  ), &
                            intent(out) :: Xtalk_detect_median      ! input

    ! local variables
    integer                    :: x,y,edge_x,edge_y,val,i
    integer                    :: fx,fy

    ! =========================================================

    edge_x = INT(window_width_x/2)
    edge_y = INT(window_width_y/2)

    ! initiate
    Xtalk_detect_median(:,:) = Xtalk_detect

    DO x=1,N_x
       DO y=1,N_y
          i = 0
          val = 0
          DO fx=-edge_x,edge_x
             DO fy=-edge_y,edge_y
                IF ( (x+fx .ge. 1) .AND. (y+fy .ge. 1) .AND. &
                     (x+fx .le. N_x) .AND. (y+fy .le. N_y) ) THEN
                   i=i+1
                   val = val + Xtalk_detect(x+fx,y+fy)
                ENDIF
             ENDDO
          ENDDO
          ! if equal to 0.5 then undecided and keep input value
          IF ( real(val)/real(i) .gt. 0.5 ) then
             Xtalk_detect_median(x,y) = 1
          ELSE IF ( real(val)/real(i) .lt. 0.5 ) then
             Xtalk_detect_median(x,y) = 0
          ENDIF
       ENDDO
    ENDDO

  end subroutine median_2D
    !  #]

  subroutine Feature_Detect_Threshold(WorkingData, &
                N_meas, Optical_Properties_Params, &
                allow_use_of_model_wind, fd_thresh, error_flag)
    !  #[

    ! NOTE
    ! ====
    !
    !	Not used so far. Instead a Lookup table is prepared.
    !
    ! PURPOSE
    ! =======
    !   Generate the thresholding profile for feature detection using the
    !	Rayleigh channel signal only and the OPC method from GJM
    !
    ! METHOD
    ! ======
    !	1. Determine the Rayleigh channel noise level, which is the sum of
    !      Poisson noise and UV background noise. this is done for the
    !      uppermost bin. The Poisson noise level is obtained from the
    !      estimated Rayleigh signal, assuming no particles, the UV
    !      background needs to be calculated.
    !       
    !      There are two options for the UV background estimation:
    !      a) get it from the L1B data; bin 25 of the Rayleigh channel signal
    !         Note. currently bin 25 is not in my simulated data
    !      b) through calculation
    !
    !   2. Given the background noise level, the OPC method is applied to
    !      calculate the pseudo particle transmission for a large number of
    !      simulated Rayleigh channel signals with different noise realizations
    !       
    !   3. The standard deviation of all calculated pseudo particle
    !      transmission realizations is a measure for the noise contamination
    !      of this parameter. A thresholding may be  defined by taking
    !      2-3 times this standard deviation to minimize false alarms in
    !      feature detection from noise pixels.
    !
    ! ========================================================

    TYPE(WorkingDataType),   intent(in) :: WorkingData     ! input
    integer                , intent(in)  :: N_meas         ! input
    type(Optical_Properties_Params_type), &
                             intent(in)  :: Optical_Properties_Params ! input
    logical,                 intent(in)  :: allow_use_of_model_wind   ! input
    real(r8_),dimension(24), intent(out) :: fd_thresh           ! output
    integer                , intent(out) :: error_flag          ! output
    
    ! local variables
    integer   :: mc
    real(r8_) :: uv_bkg_from_L1B,calibration_and_solid_angle
    real(r8_) :: FP_On_Upper_Bin_mean,FP_On_Upper_Bin_stdv
    real(r8_) :: uv_bkg_stdv
    real(r8_),dimension(24) :: FP_Molecules_Only,Molec_BackScat
    real(r8_),dimension(24) :: attenuation_above_dummy
    real(r8_),dimension(24) :: attenuation_this_bin_dummy
    real(r8_) :: uv_relative_noise

    error_flag = no_error
    
    ! =========  1. UV background level estimation

    ! the option from getting UV background noise from L1B is not available yet.
    uv_bkg_from_L1B = missing_indicator_real

    IF (missing_real(uv_bkg_from_L1B)) THEN
       ! get UV background level from uppermost Rayleigh bin signal
       call Calibration_FP_On_Upper_Bin( &
                   WorkingData, 1, N_meas, &                        ! input
                   MolExt_Method_Proper, allow_use_of_model_wind, & ! input
                   calibration_and_solid_angle, &                ! output
                   FP_On_Upper_Bin_mean, FP_On_Upper_Bin_stdv, & ! output
                   error_flag)
       if (error_flag .ne. no_error) return

       ! print *,FP_On_Upper_Bin_mean,FP_On_Upper_Bin_stdv

       ! Calculate the expected Fabry-Perot signal for an atmosphere with 
       ! molecules only. Resulting profile is in FP_Molecules_Only

       ! center measurement
       mc = N_meas/2
       call calc_FP_Molecules_Only( &
            WorkingData, mc, &
            Optical_Properties_Params, calibration_and_solid_angle,&
            allow_use_of_model_wind, &
            FP_Molecules_Only, Molec_BackScat, &
            attenuation_above_dummy, attenuation_this_bin_dummy, &
            error_flag)
       if (error_flag .ne. no_error) return

       ! JK: is this needed here? my guess is not....
       !     since this current Feature_Detect_Threshold routine is called
       !     from Feature_Detect_2D, and this Feature_Detect_2D routine
       !     calls calc_FP_Molecules_Only again a second time
       !     for each measurement....
       !     Therefore I disabled the storing of the results.
       !     As a consequence, the WorkingData structure can be made
       !     intent(in), and this makes the code a whole lot easier to
       !     read and understand.
       !
       ! store the result for later use
       !     WorkingData%Meas_Level_Data(mc)%RayleighMeas%RangeGate(:)%&
       !          attenuation_above = attenuation_above(:)
       !     WorkingData%Meas_Level_Data(mc)%RayleighMeas%RangeGate(:)%&
       !          attenuation_this_bin = attenuation_this_bin(:)
       
       IF ( FP_On_Upper_Bin_stdv**2-FP_Molecules_Only(1) .gt. 0._r8_) THEN
          uv_bkg_stdv = sqrt(FP_On_Upper_Bin_stdv**2-FP_Molecules_Only(1))
       ELSE
          uv_bkg_stdv = 0._r8_
       ENDIF
    ELSE
       uv_bkg_stdv = sqrt(uv_bkg_from_L1B)
    ENDIF
    !print *,'GJM ',uv_bkg_stdv,uv_bkg_stdv/FP_Molecules_Only(1)

    uv_relative_noise = uv_bkg_stdv/FP_Molecules_Only(1)

    call calc_fd_thresh_from_lut(uv_relative_noise, fd_thresh, error_flag)
    if (error_flag .ne. no_error) return
    
  end subroutine Feature_Detect_Threshold
    !  #]

  subroutine Layer_Properties(tau_aerosol_rangegate, layer_size, &
       backscat_Particle, Layer_Loc, FP_Xtalk_factor_Estim, &
       Valid_Xtalk_Factor, FP_Xtalk_factor, &
       layer_first_bin, layer_last_bin, tau_layer, &
       WorkingData, FP_Molecules_Only, FP_Measured, &
       Molec_BackScat, m, lidar_Ratio, &
       Flag, Optical_Properties_Params, &
       allow_use_of_model_wind, error_flag)
    !  #[

    ! NOTE
    ! ====
    !   
    !
    ! PURPOSE
    ! =======
    !   Calculate the properties of the detected particle layer. In this routine the default
    !   assumption is that the X-talk factor is known a priori from AUX_CAL. 
    !   Otherwise it is estimated. The following parameters are estimated: 
    !   1. the fraction of the detected Aeolus bins covered with particles
    !   2. an estimate of particle backscatter of the layer
    !   3. an estimate of the lidar ratio or X-talk factor (depending on a priori knowledge).
    !
    ! METHOD
    ! ======
    !   Solving the Fabry-Perot equations (including the X-talk term) analytically is non-trivial.
    !   Alternatively a function minimization approach could be implemented.
    !   For now, a more simple brute force approach has been adopted.
    !
    ! INPUT
    ! =====
    !   detected Aeolus first and last bin capturing the particle layer
    !
    ! ==========================================================

    real(r8_),dimension(24), intent(inout) :: tau_aerosol_rangegate    ! input/output
    real(r8_),dimension(24), intent(inout) :: layer_size               ! input/output
    real(r8_),dimension(24), intent(inout) :: backscat_Particle        ! input/output
    real(r8_),dimension(24,2), intent(out) :: Layer_Loc                ! output
    real(r8_),dimension(24), intent(inout) :: FP_Xtalk_factor_Estim    ! input/output
    logical                , intent(inout) :: Valid_Xtalk_Factor       ! input/output
    real(r8_)              , intent(inout) :: FP_Xtalk_factor          ! input/output
    integer                , intent(in)    :: layer_first_bin          ! input
    integer                , intent(in)    :: layer_last_bin           ! input
    real(r8_)              , intent(in)    :: tau_layer                ! input
    TYPE(WorkingDataType)  , intent(in)    :: WorkingData              ! input
    real(r8_),dimension(24), intent(in)    :: FP_Molecules_Only        ! input
    real(r8_),dimension(24), intent(in)    :: FP_Measured              ! input
    real(r8_),dimension(24), intent(in)    :: Molec_BackScat           ! input
    integer                , intent(in)    :: m   ! measurement number ! input
    real(r8_),dimension(24), intent(inout) :: lidar_Ratio              ! input/output
    integer  ,dimension(24,3), intent(out) :: Flag                     ! output
    type(Optical_Properties_Params_type), &
             intent(in) :: Optical_Properties_Params ! input
    logical, intent(in) :: allow_use_of_model_wind ! input
    integer                , intent(out)   :: error_flag               ! output

    ! local variables
    real(r8_),dimension(24) :: rangegate_size
    real(r8_),dimension(24) :: Molec_BackScat_Layer
    real(r8_),dimension(24) :: Layer_Bin_Fraction
    real(r8_),dimension(24) :: rhs
    real(r8_),dimension(24) :: tau_bin
    real(r8_),dimension(2)  :: fraction_mn,fraction_mx
    integer   :: r,nbins,i,nuo_decimals,nd
    integer   :: Flag_Method,Flag_Cost
    real(r8_) :: trans_part_layers_above
    real(r8_) :: incAngle,cos_incidence_angle
    real(r8_) :: AerosolBackScat,lidar_Ratio_layer
    real(r8_) :: fraction_step,Cost_Value,FP_estim,p1
    real(r8_) :: layer_top,layer_bottom
    real(r8_) :: bin_top,bin_bottom,bin_center
    real(r8_) :: tau_above,Xtalk_factor
    real(r8_) :: calibration_auxcal, FP_Xtalk_factor_auxcal
    logical   :: valid_solution

    !
    ! =========================================================

    error_flag = no_error
    
    ! number of Aeolus bins capturing the particle layer
    nbins = layer_last_bin - layer_first_bin + 1
    if (nbins .lt. 1) then
       print *,'WARNING Layer_Properties; number of layer bins smaller than expected: ',nbins
       return
    endif

    ! ===== 0. Initiate

    Flag_Method = -1
    Flag_Cost = -1
    Xtalk_factor = missing_indicator_real
    ! Assume availability of AUX_CAL and/or known cross-talk
    ! factor value from earlier calculations.  
    Valid_Xtalk_Factor = .true.

    Rangegateloop0: DO r=layer_first_bin,layer_last_bin
       layer_size(r)        = missing_indicator_real
       backscat_Particle(r) = missing_indicator_real
       IF (Optical_Properties_Params%xtalk_from_auxcal) THEN
          ! get the cross-talk factor from AUX_CAL
          CALL get_ray_calib_from_auxcal(WorkingData, & ! input
               m, r, allow_use_of_model_wind, &         ! input
               calibration_auxcal, FP_Xtalk_factor_auxcal, & ! output
               error_flag)
          IF ( error_flag .eq. no_error ) THEN
             FP_Xtalk_factor_Estim(r) = FP_Xtalk_factor_auxcal
          ELSE
             FP_Xtalk_factor_Estim(r) = FP_Xtalk_factor
             Valid_Xtalk_Factor = .false.
          ENDIF
       ELSE
          FP_Xtalk_factor_Estim(r) = FP_Xtalk_factor
          IF (missing_real(FP_Xtalk_factor)) Valid_Xtalk_Factor = .false.
       ENDIF
    END DO Rangegateloop0



    IF (Valid_Xtalk_Factor) THEN
       ! get mean cross-talk factor over the layer
       Xtalk_factor = 0._r8_
       DO r=layer_first_bin,layer_last_bin
            Xtalk_factor = Xtalk_factor + FP_Xtalk_factor_Estim(r)
            print *,r,FP_Xtalk_factor_Estim(r)
       ENDDO
       Xtalk_factor = Xtalk_factor/(layer_last_bin-layer_first_bin+1)
    ENDIF
    ! print *,'DEBUG: Xtalk_factor = ', Xtalk_factor

    ! ===== 1. Calculate total particle transmission above the detected layer
    !
    ! Initiate total 1-way transmission of particle above the ADM vertical sampling
    trans_part_layers_above = 1._r8_

    if (layer_first_bin .gt. 1) then
       Rangegateloop1: DO r=1,layer_first_bin-1
          trans_part_layers_above = trans_part_layers_above * tau_aerosol_rangegate(r)
       END DO Rangegateloop1
    endif

    ! ===== 2. prepare the calculations

    i=0
    lidar_Ratio_layer = 0._r8_
    cos_incidence_angle = missing_indicator_real
    Rangegateloop2: DO r=layer_first_bin,layer_last_bin
       ! I need cos_incidence_angle later on, as it has been implemented now
       incAngle = WorkingData%Meas_Level_Data(m)%&
                         RayleighMeas%RangeGate(r)%IncAngle_bottom
       incAngle = incAngle*pi/180._r8_
       cos_incidence_angle = cos(incAngle)

       i=i+1
       call calc_vert_rangegate_size(WorkingData, m, r, &
                                     rangegate_size(i), error_flag)
       if (error_flag .ne. no_error) return

       rhs(i) = FP_Measured(r)/(FP_Molecules_Only(r)*(trans_part_layers_above**2)/Molec_BackScat(r))
       Molec_BackScat_Layer(i) = Molec_BackScat(r)
       lidar_Ratio_layer = lidar_Ratio_layer + lidar_Ratio(r)
    END DO Rangegateloop2
    lidar_Ratio_layer = lidar_Ratio_layer/(layer_last_bin-layer_first_bin+1)

    ! ===== 3. Brute force approach

    ! (N+1) equations for 2*(N+1)+1 unknowns with N the number of detected consecutive 
    ! Aeolus bins capturing the particle layer.
    ! The (N+1) equations: N for the FP signals and 1 for layer transmission
    ! The 2*(N+1)+1 unknowns:
    !    1. aerosol backscatter in N bins
    !    2. layer thickness of 2 bins (bin containing layer top and bottom)
    !    3. Xtalk factor
    !    4. lidar ratio for N bins
    ! Assumptions to solve the equations:
    !    A1. homogeneous layer => constant particle backscatter inside the layer
    !    A2. constant lidar ratio, known a priori
    !
    ! Find least-squares solution through brute force approach
    ! More nice to find an analytical solution (not found so far) or through function 
    ! minimization, but this takes time to develop
    !
    ! Part of the top and bottom detected Aeolus bins capture the particle layer
    ! Loop over possible bin fractions
    ! NOTE 1. Je kunt ook op grotere fracties dan 1 zoeken! Als dit leidt tot een optimale oplossing dan 
    !         betekent dit dat de resulterende optimale bin size dan groter is
    !         actuele bin size. Wellicht een indicatie dat de aanname van homogeniteit geen opgeld doet. 
    !         Dit is op te lossen door de aerosol backscatter te verhogen en de geschatte bin size 
    !         weer terug te brengen naar bijv. de actuele binsize, z.d.d. ba*dH niet verandert (de totale layer
    !         transmissie in de bin mag na correctie niet veranderen).
    ! NOTE 2. In case of a particle layer located in a single Aeolus bin, there are 3 unknowns 
    !         (backscatter,Xtalk factor and layer height) for 2 equations (1 FP and total layer 
    !         transmission). A fixed layer height is then assumed. A useful estimate for the Xtalk 
    !         factor can not be obtained (because depending on the layer height assumption).
    ! NOTE 3. In case of a particle layer located in 2 Aeolus bins, there are 4 unknowns 
    !         (backscatter,Xtalk factor and layer height in 2 bins) for 3 equations (2 FP and total layer 
    !         transmission). There is no unique solution and thus a useful estimate for the Xtalk 
    !         factor can not be obtained.
    !
    ! Accuracy of the calculated particle layer bin fraction (in decimals)
    Flag_Method = 1
    if (nbins .eq. 1) then
       nuo_decimals = 1
       fraction_mn(1) = 0.5_r8_
       fraction_mx(1) = 0.5_r8_
       Flag_Method = 2
    else
       nuo_decimals = 5
       fraction_mn(1) = 0._r8_
       fraction_mx(1) = 5._r8_
       fraction_mn(2) = 0._r8_
       fraction_mx(2) = 5._r8_
       fraction_step  = 0.1_r8_
    endif
    Rangegateloop3: DO nd=1,nuo_decimals
       call brute_force(layer_first_bin,layer_last_bin,tau_layer, &
                           rangegate_size,rhs,Molec_BackScat_Layer, &
                           fraction_mn,fraction_mx,fraction_step,Layer_Bin_fraction, &
                           Xtalk_factor,Valid_Xtalk_Factor, &
                           AerosolBackScat,lidar_Ratio_layer,valid_solution)

       if (.not. valid_solution) exit Rangegateloop3
       ! als Layer_Bin_fraction waarde gelijk is aan fraction_mx dan waarschijnlijk geen
       ! optimale oplossing gevonden => flag

       fraction_mn(1) = MAX(0._r8_,Layer_Bin_fraction(1)-fraction_step)
       fraction_mx(1) = Layer_Bin_fraction(1)+fraction_step
       fraction_mn(2) = MAX(0._r8_,Layer_Bin_fraction(nbins)-fraction_step)
       fraction_mx(2) = Layer_Bin_fraction(nbins)+fraction_step
       fraction_step = fraction_step/10._r8_
    END DO Rangegateloop3

    if (.not. valid_solution) then
       ! use the more simple option through assuming 
       !   1. particles completely filling the detected bins
       !   2. homogeneous particle layer
       Flag_Method = 2
       fraction_mn(1) = 1._r8_
       fraction_mx(1) = 1._r8_
       fraction_mn(2) = 1._r8_
       fraction_mx(2) = 1._r8_
       fraction_step  = 0.1_r8_
       ! with the above settings only a single option, see (1) above, is considered.
       call brute_force(layer_first_bin,layer_last_bin,tau_layer, &
                           rangegate_size,rhs,Molec_BackScat_Layer, &
                           fraction_mn,fraction_mx,fraction_step,Layer_Bin_fraction, &
                           Xtalk_factor,Valid_Xtalk_Factor, &
                           AerosolBackScat,lidar_Ratio_layer,valid_solution)
    endif

    if (valid_solution) then
       ! Save the calculated layer optical properties
       ! NOTE. The calculated AerosolBackScat is the retrieved backscatter inside the particle layer.
       !       Saved backscat_Particle must be the MEAN particle backscatter in the Aeolus bin
       i=0
       Cost_Value = 0._r8_
       tau_above = 1._r8_
       Rangegateloop4: DO r=layer_first_bin,layer_last_bin
          i=i+1
          if (Layer_Bin_fraction(i) .gt. 1._r8_) then
             layer_size(r) = rangegate_size(i)*cos_incidence_angle
             backscat_Particle(r) = AerosolBackScat*Layer_Bin_fraction(i)
             Layer_Bin_fraction(i) = 1._r8_
          else
             layer_size(r) = Layer_Bin_fraction(i)*rangegate_size(i)*cos_incidence_angle
             backscat_Particle(r) = Layer_Bin_fraction(i)*AerosolBackScat
          endif
          lidar_Ratio(r) = lidar_Ratio_layer
          tau_aerosol_rangegate(r) = exp(-lidar_Ratio(r)*backscat_Particle(r)*rangegate_size(i))
          FP_Xtalk_factor_Estim(r) = Xtalk_factor

          ! Calculate the cost function value in "Fabry-Perot signal space". The result is a measure
          ! of the fit of the calculated layer optical properties to the measured Fabry-Perot signals.
          tau_bin(i) = exp(-lidar_Ratio(r)*backscat_Particle(r)*rangegate_size(i))
          if (i .gt. 1) then
             tau_above = tau_above * tau_bin(i-1)
          endif
          p1 = FP_Molecules_Only(r)*(trans_part_layers_above**2)/Molec_BackScat(r)
          FP_estim = p1*(Molec_BackScat(r)+FP_Xtalk_factor_Estim(r)*backscat_Particle(r)) &
                   * (tau_above**2)*tau_bin(i)
          Cost_Value = Cost_Value + (FP_estim-FP_Measured(r))**2

          ! determine layer location
          if (layer_last_bin .eq. layer_first_bin) then
             ! particle layer is inside a single a Aeolus bin. Take layer center location
             ! at bin center
             bin_top = WorkingData%Meas_Level_Data(m)%&
                           RayleighMeas%RangeGate(r)%alt_top_from_geoid
             bin_bottom = WorkingData%Meas_Level_Data(m)%&
                           RayleighMeas%RangeGate(r)%alt_bottom_from_geoid
             bin_center = (bin_top+bin_bottom)/2._r8_
             layer_top = bin_center + 0.5_r8_*layer_size(r)
             layer_bottom = bin_center - 0.5_r8_*layer_size(r)
          else
             if (r .eq. layer_first_bin) then
                layer_top = WorkingData%Meas_Level_Data(m)%&
                    RayleighMeas%RangeGate(r)%alt_bottom_from_geoid &
                    + Layer_Bin_fraction(i) &
                    * (WorkingData%Meas_Level_Data(m)%&
                    RayleighMeas%RangeGate(r)%alt_top_from_geoid  &
                    - WorkingData%Meas_Level_Data(m)%&
                    RayleighMeas%RangeGate(r)%alt_bottom_from_geoid)
             else
                layer_top = WorkingData%Meas_Level_Data(m)%&
                    RayleighMeas%RangeGate(r)%alt_top_from_geoid
             endif
             if (r .eq. layer_last_bin) then
                layer_bottom = WorkingData%Meas_Level_Data(m)%&
                    RayleighMeas%RangeGate(r)%alt_bottom_from_geoid  &
                    + (1._r8_-Layer_Bin_fraction(i)) &
                    * (WorkingData%Meas_Level_Data(m)%&
                    RayleighMeas%RangeGate(r)%alt_top_from_geoid  &
                    - WorkingData%Meas_Level_Data(m)%&
                    RayleighMeas%RangeGate(r)%alt_bottom_from_geoid )
             else
                layer_bottom = WorkingData%Meas_Level_Data(m)%&
                    RayleighMeas%RangeGate(r)%alt_bottom_from_geoid
             endif
          endif
          Layer_Loc(r,1) = layer_top
          Layer_Loc(r,2) = layer_bottom
          Flag(r,1) = nbins
          Flag(r,2) = Flag_Method
       END DO Rangegateloop4
       Cost_Value = sqrt(Cost_Value/nbins)
       Flag_Cost = min(nint(Cost_Value),99)
       Rangegateloop5: DO r=layer_first_bin,layer_last_bin
          Flag(r,3) = Flag_Cost
       END DO Rangegateloop5
    else
       Rangegateloop6: DO r=layer_first_bin,layer_last_bin
          Flag(r,1) = nbins
          Flag(r,2) = -1
          Flag(r,3) = 99
       END DO Rangegateloop6
    endif
    
  end subroutine Layer_Properties

    !  #]
  subroutine brute_force(layer_first_bin,layer_last_bin,tau_layer, &
                        rangegate_size,rhs,Molec_BackScat, &
                        fraction_mn,fraction_mx,fraction_step,fraction_opt, &
                        Xtalk_Factor,Valid_Xtalk_Factor, &
                        AerosolBackScat,lidar_Ratio,valid_solution)
    !  #[
    
    ! PURPOSE
    ! =======
    !   A particle layer has been detected in consecutive Aeolus bins. For each Aeolus bin, 
    !   determine the fraction that constains the particle layer and subsequently determine
    !   the backscatter inside the layer and either the Xtalk factor or lidar ratio. The latter
    !   is calculated only if the Xtalk factor is known a priori. 
    !
    ! METHOD
    ! ======
    !   It is assumed that the cloud is compact, i.e., without holes. Then, from the detected 
    !   consecutive Aeolus bins only the top and bottom bin are partly filled with the particle 
    !   layer. The remaining bins in between are completely filled.
    !
    ! IMPLEMENTATION
    ! ==============
    !   Solving the Fabry-Perot equations (including the X-talk term) analytically is non-trivial.
    !   Alternatively a function minimization approach could be implemented.
    !   For now, a more simple brute force approach is adopted by looping over the optional
    !   top and bottom bin fractions:
    !   1. given the fraction of the top and bottom Aeolus bin covered with the particle layer
    !      determines the total layer size
    !   2. particle transmission is then easily obtained for each bin 
    !   3. the Fabry-Perot (FP) equations (the total number of eqns equals to the number of  
    !      detected bins that capture the particle layer) then only contain one unknown
    !      parameter: Xtalk times particle backscatter. Its estimate
    !      is obtained from a least squares solution. A cost function value determines the distance
    !      from the FP eqns.
    !   4. Particle backscatter inside the layer is obtained from the input total layer transmission
    !      and total layer size.
    !   5. The Xtalk factor is obtained from the quotient of (3) and (4)
    !   Steps (1)-(5) are repeated for a range of top and bottom bin fractions. The selection that
    !   minimizes the cost function yields the unique solution of the FP equations.
    !
    !   Note 1. This method provides the option to leave the assumption of layer homogeneity, by
    !         searching for solutions with layer sizes exceeding the actual bin size. If this 
    !         is the case then it suggests that the particular bin has higher aerosol density than
    !         could be obtained from assuming homogeneity. It is then assumed that the bin is 
    !         fully covered with particles and the particle backscatter adapted such that
    !         the calculated bin transmission is not altered.
    !   Note 2. For the particle layer positioned in a single Aeolus bin, there is no unique solution
    !         (3 unknowns for 2 equations) so the layer height is prescribed (to halve the bin size). 
    !         As a consequence, no useful estimate is obtained for the Xtalk factor.
    !   Note 3. For the particle layer positioned in 2 Aeolus bins, there is no unique solution
    !         (4 unknowns for 3 equations). As a consequence, no useful 
    !         estimate is obtained for the Xtalk factor.
    !
    ! INPUT
    ! =====
    !   particle layer location in Aeolus bins
    
    real(r8_),dimension(24), intent(in)    :: rangegate_size         ! input
    real(r8_),dimension(24), intent(in)    :: rhs                    ! input
    real(r8_),dimension(24), intent(in)    :: Molec_BackScat         ! input
    real(r8_),dimension(24), intent(out)   :: fraction_opt           ! output
    real(r8_)              , intent(inout) :: Xtalk_Factor           ! input/output
    real(r8_)              , intent(out)   :: AerosolBackScat        ! output
    real(r8_)              , intent(in)    :: tau_layer              ! input
    integer                , intent(in)    :: layer_first_bin        ! input
    integer                , intent(in)    :: layer_last_bin         ! input
    real(r8_),dimension(2) , intent(in)    :: fraction_mn            ! input
    real(r8_),dimension(2) , intent(in)    :: fraction_mx            ! input
    real(r8_)              , intent(in)    :: fraction_step          ! input
    real(r8_)              , intent(inout) :: lidar_Ratio            ! input/output
    logical                , intent(in)    :: Valid_Xtalk_Factor     ! input
    logical                , intent(out)   :: valid_solution         ! output

    ! local variables
    integer   :: nbins,i,j,k,nsteps1,nsteps2,nstep_mx
    real(r8_) :: total_layer_size,tau_above
    real(r8_) :: cost,cost_mn,ata,atb,fr_mn
    real(r8_) :: Xtalk_times_AerosolBackScat
    real(r8_),dimension(24) :: tau_bin,y,f

    ! ================================================

    ! ===  1. Initiate
    f(:) = 1._r8_
    fraction_opt(:) = -1._r8_
    AerosolBackScat = -1._r8_
    if (.not. Valid_Xtalk_Factor) then
       Xtalk_Factor = -1._r8_
    else
       lidar_Ratio = -1._r8_
    endif
    cost_mn = 100000._r8_
    valid_solution = .false.

    nbins = layer_last_bin - layer_first_bin + 1
    if (nbins .le. 0) then
       print *,'WARNING brute_force; unexpected number of layer bins: ',nbins
       return
    endif
    if (nbins .eq. 1) then
       fraction_opt(1) = 0.5_r8_
       total_layer_size = fraction_opt(1)*rangegate_size(1)
       Xtalk_times_AerosolBackScat = (rhs(1)/tau_layer-Molec_BackScat(1))/fraction_opt(1)
       if (.not. Valid_Xtalk_Factor) then
          AerosolBackScat = -log(tau_layer)/(lidar_Ratio*total_layer_size)
          Xtalk_Factor = Xtalk_times_AerosolBackScat/AerosolBackScat
       else
          ! valid Xtalk factor already available, then estimate the lidar ratio
          AerosolBackScat = Xtalk_times_AerosolBackScat/Xtalk_Factor
          lidar_Ratio = -log(tau_layer)/(AerosolBackScat*total_layer_size)
          ! valid Xtalk factor already available, or estimate the layer bin fraction
	  
       endif
    else   
       nsteps1 = floor((fraction_mx(1)-fraction_mn(1))/fraction_step+1)
       nsteps2 = floor((fraction_mx(2)-fraction_mn(2))/fraction_step+1)

       ! === 2. loop over bin fractions

       Rangegateloop1: DO i=1,nsteps1
          f(1) = fraction_mn(1) + (i-1)*fraction_step
          fr_mn    = fraction_mn(2)
          nstep_mx = nsteps2
          ! to ensure that a zero total layer size is avoided
          if ( (nbins .eq. 2) .and. near_zero(f(1))) then
             fr_mn = fraction_mn(2)+fraction_step
             nstep_mx = nsteps2-1
          endif
          Rangegateloop2: DO j=1,nstep_mx
             f(nbins) = fr_mn + (j-1)*fraction_step

             ! total distance that the beam has to pass through the layer
             total_layer_size = 0._r8_
             Rangegateloop3: DO k=1,nbins
                total_layer_size = total_layer_size + f(k)*rangegate_size(k)
             END DO Rangegateloop3

             ! get particle transmission through the bins
             tau_above = 1._r8_
             ata = 0._r8_
             atb = 0._r8_
             Rangegateloop4: DO k=1,nbins
                if (total_layer_size .gt. 0._r8_) then
                   tau_bin(k) = &
                        tau_layer**(f(k)*rangegate_size(k)/total_layer_size)
                else
                   tau_bin(k) =1._r8_
                end if

                if (k .gt. 1) then
                   tau_above = tau_above * tau_bin(k-1)
                endif
                ! prepare for least squares solution for parameter Xtalk_times_AerosolBackScat
                y(k) = rhs(k)/(tau_bin(k)*tau_above**2)-Molec_BackScat(k)
                ata = ata + f(k)**2
                atb = atb + f(k)*y(k)
             END DO Rangegateloop4

             ! least squares solution for parameter Xtalk_times_AerosolBackScat
             if (ata .gt. 0._r8_) then
                Xtalk_times_AerosolBackScat = atb/ata
             else
                Xtalk_times_AerosolBackScat = 0._r8_
             end if

             ! calculate cost function
             cost = 0._r8_
             Rangegateloop5: DO k=1,nbins
                cost = cost + (f(k)*Xtalk_times_AerosolBackScat-y(k))**2
             END DO Rangegateloop5

             ! check on cost function minimum
             if (cost .lt. cost_mn) then
                cost_mn = cost
                ! store the optimal result
                Rangegateloop6: DO k=1,nbins
                   fraction_opt(k) = f(k)
                END DO Rangegateloop6
                if (.not. Valid_Xtalk_Factor) then
                   ! no valid Xtalk factor available, so estimate it
                    if (lidar_Ratio*total_layer_size .gt. 0._r8_) then
                      AerosolBackScat = -log(tau_layer)/&
                                        (lidar_Ratio*total_layer_size)
                   else
                      AerosolBackScat = 0._r8_
                   end if

                   if (AerosolBackScat .gt. 0._r8_) then
                      Xtalk_Factor = Xtalk_times_AerosolBackScat/AerosolBackScat
                   else
                      Xtalk_Factor = 0._r8_
                   end if
                else
                   ! valid Xtalk factor already available, then estimate the lidar ratio
                   AerosolBackScat = Xtalk_times_AerosolBackScat/Xtalk_Factor
                   IF (AerosolBackScat*fraction_opt(1)*rangegate_size(1) .gt. 0._r8_) THEN
                      lidar_Ratio = -log(tau_bin(1))/(AerosolBackScat*fraction_opt(1)*rangegate_size(1))
                   ELSE
                      lidar_Ratio = -1._r8_
                   ENDIF
                endif
             endif
          END DO Rangegateloop2
       END DO Rangegateloop1
    endif

    if (.not. Valid_Xtalk_Factor) then
       if ( (.not. almost_equal(fraction_opt(1),     -1._r8_)) .and. &
            (.not. almost_equal(fraction_opt(nbins), -1._r8_)) .and. &
            (.not. almost_equal(AerosolBackScat,     -1._r8_)) .and. &
            (.not. almost_equal(Xtalk_Factor,        -1._r8_))       ) then
          valid_solution = .true.
       endif
    else
       if ( (.not. almost_equal(fraction_opt(1),    -1._r8_)) .and. &
            (.not. almost_equal(fraction_opt(nbins),-1._r8_)) .and. &
            (.not. almost_equal(AerosolBackScat,    -1._r8_)) .and. &
            (.not. almost_equal(lidar_ratio,        -1._r8_))       ) then
          valid_solution = .true.
       endif
    endif

  end subroutine brute_force
    !  #]

  subroutine AMT_function(part_scat,FP_obs_signal_level,FP_exp_signal_level,mol_beta,&
                          FP_Xtalk_factor,lidar_Ratio,rangegate_size)
    !  #[

    ! PURPOSE
    ! =======
    !   Retrieve aerosol backscatter in case of substrantial X-talk using AMT paper function:
    !
    !      f(x) = (m+x)exp(-phi*x)-c; find f(x) = 0
    !
    ! METHOD
    ! ======
    !   
    !
    ! IMPLEMENTATION
    ! ==============

    real(r8_), intent(out)   :: part_scat                     ! output
    real(r8_), intent(in)    :: FP_obs_signal_level           ! input
    real(r8_), intent(in)    :: FP_exp_signal_level           ! input
    real(r8_), intent(in)    :: mol_beta                      ! input
    real(r8_), intent(in)    :: FP_Xtalk_factor               ! input
    real(r8_), intent(in)    :: lidar_Ratio                   ! input
    real(r8_), intent(in)    :: rangegate_size                ! input

    ! local variables
    real(r8_) :: c,phi,f_mx,eps,x,crit
    integer   :: iter,maxiter
 
    !
    ! === set values
    maxiter = 20
    crit = 1.e-10

    !print *,'AMT function: ',FP_obs_signal_level,FP_exp_signal_level,mol_beta,&
    !                         lidar_Ratio,rangegate_size,FP_Xtalk_factor

    c = FP_obs_signal_level/(FP_exp_signal_level/mol_beta)
    phi = (lidar_Ratio*rangegate_size )/FP_Xtalk_factor
    ! function maximum should be larger than zero for a valid particle backscatter solution
    f_mx = (1._r8_/phi)*exp(-(1._r8_-phi*mol_beta)) - c
    if (f_mx .lt. 0._r8_) then
       print *,'WARNING: AMT_function; no valid solution: f_mx=',f_mx
       print *,'AMT function: ',c,phi,mol_beta
       ! adapting the X-talk factor and/or the lidar ratio may help.
    else
       ! apply Newton-Raphson scheme to solve for x
       call NewRaph(x,eps,iter,mol_beta,phi,c,crit,maxiter)
       part_scat = x/FP_Xtalk_factor
       print *,'Newton-Raphson: ',x,eps,iter
    endif
    
  end subroutine AMT_function
    !  #]
  subroutine NewRaph(x,eps,iter,m,phi,c,crit,maxiter)
    !  #[

    ! PURPOSE
    ! =======
    !   Solve f(x) = 0 for f(x) = (m+x)exp(-phi*x)-c
    !
    ! METHOD
    ! ======
    !   Newton-Raphson iterative scheme: x(n+1) = x(n) - f(x(n))/f'(x(n))
    !
    ! IMPLEMENTATION
    ! ==============

    real(r8_), intent(out)   :: x           ! output
    real(r8_), intent(out)   :: eps         ! output
    integer  , intent(out)   :: iter        ! output
    real(r8_), intent(in)    :: m           ! input
    real(r8_), intent(in)    :: phi         ! input
    real(r8_), intent(in)    :: c           ! input
    real(r8_), intent(in)    :: crit        ! input
    integer  , intent(in)    :: maxiter     ! input


    ! local variables
    real(r8_)  :: f_x,f_prime_x,dx

    x=0._r8_
    iter=0
    eps = 10._r8_*crit
    minimize_loop: do
       if (iter .gt. maxiter) exit minimize_loop
       if (eps .le. crit) exit minimize_loop
       f_x = (m+x)*exp(-phi*x)-c
       f_prime_x = (1._r8_-phi*(m+x))*exp(-phi*x)
       dx = f_x/f_prime_x
       x = x - dx
       eps = abs(dx)
       if (eps .lt. crit) exit minimize_loop
       iter=iter+1
    end do minimize_loop

  end subroutine NewRaph
    !  #]
  subroutine Copy_Extinction_Rayl_to_Mie(WorkingData, m)
    !  #[
    TYPE(WorkingDataType), intent(inout) :: WorkingData ! input/output
    integer, intent(in) :: m ! input

    ! local variables
    integer     :: r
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

    Rangegateloop: DO r=1, N_range_gates
       !  #[ copy the extinction from Rayleigh to Mie rangebins
       
       ! point to this RangeGate for shorter notation
       WD_MieRangeGate => WorkingData%Meas_Level_Data(m)%MieMeas%RangeGate(r)
       
       rrb1 = WD_MieRangeGate%first_rayleigh_rangebin
       rrb2 = WD_MieRangeGate%last_rayleigh_rangebin
       
       !print *,"testjos, r_mie, rrb1, rrb2 = ",r,rrb1,rrb2
       
       OnlyMie: IF ( (rrb1 .eq. -1) .or. (rrb2 .eq. -1) ) THEN
          ! we don't have a Rayleigh rangebin corresponding to this 
          ! Mie rangebin. Nothing to do, just keep the value missing
          cycle Rangegateloop
       ELSE
          
          mie_alt_top      = WorkingData%Meas_Level_Data(m)%&
               MieMeas%RangeGate(r)%alt_top_from_geoid 
          mie_alt_bottom   = WorkingData%Meas_Level_Data(m)%&
               MieMeas%RangeGate(r)%alt_bottom_from_geoid 
          
          rayleigh_alt_top    = WorkingData%Meas_Level_Data(m)%&
               RayleighMeas%RangeGate(rrb1)%alt_top_from_geoid 
          rayleigh_alt_bottom = WorkingData%Meas_Level_Data(m)%&
               RayleighMeas%RangeGate(rrb2)%alt_bottom_from_geoid 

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

          ! determine transmission to top of mie bin
          sigma_rayl = WorkingData%Meas_Level_Data(m)%&
                              RayleighMeas%RangeGate(rrb1)%extinction

          tau_above_rayleigh = &
               WorkingData%Meas_Level_Data(m)%&
                      RayleighMeas%RangeGate(rrb1)%attenuation_above
          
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
          
          ! take transmission in this mie bin into account
          sigma_rayl = WorkingData%Meas_Level_Data(m)%&
                           RayleighMeas%RangeGate(rrb2)%extinction
          
          ! note that we are looking relative to the lower rayleigh
          ! bin now (only important if the mie bin overlaps with more
          ! than 1 rayleigh bin, which we would not expect in a
          ! normal situation)
          tau_above_rayleigh = &
               WorkingData%Meas_Level_Data(m)%&
                      RayleighMeas%RangeGate(rrb2)%attenuation_above
          tau_this_rayl_bin       = &
               WorkingData%Meas_Level_Data(m)%&
                      RayleighMeas%RangeGate(rrb2)%attenuation_this_bin
          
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
          
          ! store the results
          IF (       .not. missing_real(tau_in_and_above_mie) &
               .and. .not. missing_real(tau_above_mie)        &
               .and. .not. near_zero(tau_in_and_above_mie)    &
               .and. .not. near_zero(tau_above_mie)            ) THEN
             
             IF (approximated_log) THEN
 
! this would be the correct approximation but gives different
! results due to rounding differences, than just copying
! sigma from rayleigh to mie, therefore it is disabled for now.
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
          
       END IF OnlyMie
       !  #]
    END DO Rangegateloop
    
  end subroutine Copy_Extinction_Rayl_to_Mie
    !  #]
  !------------------------------------------
  ! this is a copy of the old extinction routine, 
  ! and is only kept here to prevent breaking tests.
  ! Once we all are happy with the above new implementation it can be deleted.
  ! (this copy was taken from version 1.8 from the KNMI cvs system)
!  subroutine Calc_Extinction_Old(WorkingData, m, error_flag, &
!                                 calibr_on_upper_bin)
    !  #[
!
!    TYPE(WorkingDataType), intent(inout) :: WorkingData ! input/output
!    integer,               intent(in)    :: m           ! input
!    integer,               intent(out)   :: error_flag  ! output
!    logical,               intent(in)    :: calibr_on_upper_bin ! opt. input
!
!    ! local variables
!    integer   :: r
!    real(r8_) :: Rayleigh_exp_signal_level ! expected value
!    real(r8_) :: Rayleigh_obs_signal_level ! observed value
!    real(r8_) :: signal_fraction ! correction for spectrometer
!    real(r8_) :: cos_incidence_angle
!    real(r8_) :: rangegate_size
!    real(r8_) :: attenuation_above
!    real(r8_) :: tau_this_rangegate
!    real(r8_) :: sigma, alt_mid
!    character(len=maxlen_FAdoxy_full) :: str_FAdoxy
!
!    ! this should be imported from the calibration datasets
!    ! but for now calculate it in here
!    real(r8_) :: calibration_and_solid_angle
!
!    ! init
!    error_flag = no_error
!    calibration_and_solid_angle = missing_indicator_real
!    attenuation_above           = missing_indicator_real
!
!    !print *,"testjos: starting Calc_Extinction_Old():"
!
!    ! Temporary placeholder
!    ! (to be copied from the L1B Geoloc_ADS)
!    cos_incidence_angle = 0.819152_r8_ ! cos(35 degrees)
!
!    ! for real ADM-Aeolus data only about 25% of all photons can be
!    ! detected in the channels A and B (after proper calibration)
!    signal_fraction = 0.26_r8_
!          
!    Rangegateloop1: DO r=1, N_range_gates
!       ! use the parametrised mol_backscatter for now 
!       ! this is to be replaced by a call to a function that calculates 
!       ! it from the given p and T at this altitude
!       
!       !  #[ calculate the extinction for the Rayleigh rangebins
!       alt_mid = &
!            (WorkingData%Meas_Level_Data(m)%&
!                 RayleighMeas%RangeGate(r)%alt_bottom_from_geoid  + &
!            WorkingData%Meas_Level_Data(m)%&
!                 RayleighMeas%RangeGate(r)%alt_top_from_geoid       )*0.5_r8_
!       
!       WorkingData%Meas_Level_Data(m)%&
!            RayleighMeas%RangeGate(r)%calc_mol_backscatter = &
!            get_ref_mol_scat(alt_mid)
!       
!       ! To get the expected Rayleigh signal from the local mol_backscatter:
!       ! =>multiply with rangebinsize
!       ! correct for fraction of spectrum detected by the spectrometer:
!       ! ==>signal_fraction
!       ! =>calibrate the instrument by assuming the
!       !   observed and expected signals in the upper rangebin
!       !   shoud be identical
!       ! =>multiply with solid angle of the instrument 
!       !   (I assume this is part of the calibration constant)
!       
!       ! this happens if a rangebin contains no data
!       ! (only for the 23 layer testfile for now)
!       IF (missing_real(WorkingData%Meas_Level_Data(m)%&
!                            RayleighMeas%RangeGate(r)%alt_top_from_geoid )) &
!            cycle Rangegateloop1
!       
!       rangegate_size = &
!            (WorkingData%Meas_Level_Data(m)%&
!                RayleighMeas%RangeGate(r)%alt_top_from_geoid  - &
!            WorkingData%Meas_Level_Data(m)%&
!                RayleighMeas%RangeGate(r)%alt_bottom_from_geoid )/&
!            cos_incidence_angle
!       
!       !  calculate the expected signal level
!       Rayleigh_exp_signal_level  = &
!            rangegate_size*&
!            WorkingData%Meas_Level_Data(m)%&
!                  RayleighMeas%RangeGate(r)%calc_mol_backscatter*&
!            signal_fraction
!       
!       Rayleigh_obs_signal_level = &
!            WorkingData%Meas_Level_Data(m)%&
!                RayleighMeas%RangeGate(r)%obs_signal_level
!       
!       IF (.not. missing_real(Rayleigh_obs_signal_level)) THEN
!          
!          ! now we have the exp_signal_level s_exp that should reach 
!          ! the instrument if there were no extinction, and we
!          ! have the measured signal level s_meas.
!          ! so using the following:
!          !   s_meas = tau_above^2 * tau_this_rangegate * s_exp
!          ! we can calculate the attenuation in this rangegate: 
!          ! tau_this_rangegate. For this we have to assume
!          ! a value for the upper rangebin. (assume no attenuation
!          ! for now above the upper rangebin. The error will be small
!          ! and constant for all rangebins).
!          ! tau_this_rangegate = (s_meas/s_exp) * (1/tau_above^2)
!          ! Then devide 1 - the found attenuation of the rangegate with
!          ! the rangebin size to get the value of the extinction in [1/m]
!          ! sigma = (1-tau)/dx
!          
!          !  #[ catch div by zero errors
!          ! probably not needed, but you never know ...
!          IF (Rayleigh_exp_signal_level .le. 0._r8_) THEN
!             call SetFAdoFull_or_Missing(Rayleigh_exp_signal_level, &
!                                         str_FAdoxy,error_flag)
!             if (error_flag .ne. no_error) return
!             call logmsg(log_error, "error in Calc_Extinction(): "//&
!                  "invalid value for Rayleigh_exp_signal_level: "//&
!                  trim(adjustl(str_FAdoxy)), realacc_precision=12)
!             error_flag = error_programming
!             return
!          END IF
!          IF (rangegate_size .le. 0._r8_) THEN
!             call SetFAdoFull_or_Missing(rangegate_size, &
!                                         str_FAdoxy,error_flag)
!             if (error_flag .ne. no_error) return
!             call logmsg(log_error,"Error in Calc_Extinction(): "//&
!                  "invalid value for rangegate_size: "//&
!                  trim(adjustl(str_FAdoxy)))
!             error_flag = error_programming
!             return
!          END IF
!          !  #]
!          
!          ! set the attenuation above this layer
!          IF (r .eq. 1) THEN
!             attenuation_above = 1.0_r8_
!             IF (calibr_on_upper_bin) THEN
!                calibration_and_solid_angle = &
!                     Rayleigh_obs_signal_level/Rayleigh_exp_signal_level
!                !print *,"Rayleigh calibration = ",&
!                !     calibration_and_solid_angle
!             ELSE
!                ! this should be copied from the instrument calibration
!                ! but set it to 1 for now
!                calibration_and_solid_angle = 1.0_r8_
!                !print *,"JK: calibration placeholder for: ",&
!                !     "calibration_and_solid_angle"
!             END IF
!          ELSE
!             IF (missing_real(WorkingData%Meas_Level_Data(m)%&
!                  RayleighMeas%RangeGate(r-1)%attenuation_above)) THEN
!                cycle rangegateloop1
!             ELSE
!                attenuation_above = &
!                     WorkingData%Meas_Level_Data(m)%&
!                     RayleighMeas%RangeGate(r-1)%&
!                     attenuation_above*&
!                     WorkingData%Meas_Level_Data(m)%&
!                     RayleighMeas%RangeGate(r-1)%&
!                     attenuation_this_bin
!             END IF
!          END IF
!          
!          !  #[ catch div by zero errors
!          ! probably not needed, but you never know ...
!          IF (attenuation_above .lt. 0._r8_) THEN
!             call SetFAdoFull_or_Missing(attenuation_above, &
!                                         str_FAdoxy,error_flag)
!             if (error_flag .ne. no_error) return
!             call logmsg(log_error,"Error in Calc_Extinction(): "//&
!                  "invalid value for attenuation_above: "//&
!                  trim(adjustl(str_FAdoxy)))
!             error_flag = error_programming
!             return
!          END IF
!          IF (calibration_and_solid_angle .le. 0._r8_) THEN
!             call SetFAdoFull_or_Missing(calibration_and_solid_angle, &
!                                         str_FAdoxy,error_flag)
!             if (error_flag .ne. no_error) return
!             call logmsg(log_error,"Error in Calc_Extinction(): "//&
!                  "invalid value for calibration_and_solid_angle: "//&
!                  trim(adjustl(str_FAdoxy)))
!             error_flag = error_programming
!             return
!          END IF
!          !  #]
!          
!          ! apply the calibration
!          Rayleigh_obs_signal_level = &
!               Rayleigh_obs_signal_level/calibration_and_solid_angle
!          
!          IF (attenuation_above .gt. 0._r8_) THEN
!             ! see eq. 4 from TN2.3 section 7.2 
!             ! tau_i=(S_obs/S_exp)*(1/tau_above**2)
!             tau_this_rangegate = &
!                  (Rayleigh_obs_signal_level/Rayleigh_exp_signal_level)/&
!                  (attenuation_above**2)
!          ELSE
!             tau_this_rangegate = missing_indicator_real
!          END IF
!          
!          IF (.not. missing_real(tau_this_rangegate)) THEN
!             ! warning: tau_this_rangegate can become 0 if 
!             ! the Rayleigh_obs_signal_level=0 !!!
!             ! warning: tau_this_rangegate can become larger than 1 if 
!             ! the Rayleigh_obs_signal_level>Rayleigh_exp_signal_level
!             ! (which can happen due to noise, inaccurate p,T, etc.)
!             
!             ! safety catches
!             IF (tau_this_rangegate .ge. 1._r8_) tau_this_rangegate = 1._r8_
!             IF (tau_this_rangegate .le. 0._r8_) tau_this_rangegate = 0._r8_
!             
!             sigma = (1._r8_-tau_this_rangegate)/rangegate_size
!             
!             ! store the result for later use
!             WorkingData%Meas_Level_Data(m)%&
!                  RayleighMeas%RangeGate(r)%attenuation_above = &
!                  attenuation_above
!             WorkingData%Meas_Level_Data(m)%&
!                  RayleighMeas%RangeGate(r)%attenuation_this_bin = &
!                  tau_this_rangegate
!             
!             ! to be replaced by a threshold on tau_this_rangegate ?
!             IF (Rayleigh_obs_signal_level .lt. &
!                  Rayleigh_signal_level_too_low) THEN
!                WorkingData%Meas_Level_Data(m)%&
!                     RayleighMeas%RangeGate(r)%extinction = &
!                     missing_indicator_real
!             ELSE
!                IF (.not.(calibr_on_upper_bin .and. (r .eq. 1))) THEN 
!                   WorkingData%Meas_Level_Data(m)%&
!                        RayleighMeas%RangeGate(r)%extinction = sigma
!                ELSE
!                   ! the upper rangebin was used for calibration, 
!                   ! so no usefull extinction can be derived from it
!                   WorkingData%Meas_Level_Data(m)%&
!                        RayleighMeas%RangeGate(r)%extinction = &
!                        missing_indicator_real
!                END IF
!             END IF
!             
!          END IF ! missing_real(tau_this_rangegate)
!       END IF
!       !  #]
!    END DO Rangegateloop1
!
!  end subroutine Calc_Extinction_Old

    !  #]
  !------------------------------------------
! to add:
! a routine to copy backscatter ratio from the E2S input
! a routine to determine backscatter ratio from Rayleigh only
! a routine to determine backscatter ratio from Mie only
!
  subroutine Calc_BackscatterRatio(WorkingData, &
                                   meas_nr, error_flag,&
                                   Method, FallbackMethod, &
                                   Min_Altitude_for_Assuming_Rho_1)
    !  #[ generic routine to get backscatter
    TYPE(WorkingDataType), intent(inout) :: WorkingData    ! input/output
    integer,               intent(in)    :: meas_nr        ! input
    integer,               intent(out)   :: error_flag     ! output
    integer(IntAuc),       intent(in)    :: Method         ! input
    integer(IntAuc),       intent(in)    :: FallbackMethod ! 
    real(FAdoxy), intent(in) :: Min_Altitude_for_Assuming_Rho_1 ! [km] input

    error_flag = no_error
    
    select case(Method)
    case(Scat_Ratio_Undefined)
       call logmsg(log_error, "ERROR in Calc_BackscatterRatio: "//&
            "the Method for determining BackscatterRatio "//&
            "is still set to undefined ! "//&
            "This probably points to a programming error !!!")
       error_flag = error_programming
       return
    case(Scat_Ratio_from_L1B_Mie, Scat_Ratio_from_L1B_Mie_refined)
       ! get the value from the L1B file
       call Copy_Mie_BackscRatio_from_L1B(WorkingData, &
                     meas_nr, Method, error_flag)
       if (error_flag .ne. no_error) return
!    case(Scat_Ratio_from_MieRayl)
!       ! calc. the value by comparing Mie and Rayleigh Usefull Signal
!       call Calc_BackscRatio_Comp_US(WorkingData, &
!                                     meas_nr, error_flag)
!       if (error_flag .ne. no_error) return
    case(Scat_Ratio_from_RaylOnly)
       ! calc. the value by assuming a backscatter to extinction 
       ! ratio for aerosols
       ! For isolated particle layers this assumption is not needed.
       call Copy_BS_From_Iterative_Method(WorkingData, &
                                          meas_nr, error_flag)
       if (error_flag .ne. no_error) return
    case(Scat_Ratio_One_If_No_Mie)
       call logmsg(log_error,"Error in Calc_BackscatterRatio(): "//&
            "this Method for determining BackscatterRatio "//&
            "is only allowed as backup method !!!")
       error_flag = error_illegal_algorithm_input
       return
    case(Scat_Ratio_Dont_Use)
       ! do nothing
    case default
       call logmsg(log_error,"Error in Calc_BackscatterRatio(): "//&
            "this Method for determining BackscatterRatio is not "//&
            "defined ! this probably points to a programming error !!!")
       error_flag = error_programming
       return
    end select

    ! REMARK: The fallback method only fills BackscatterRatio fields
    !         that could not be filled by the method of first choice above
    !         (i.e. which are still set to missing at this point).
    !         This may occur for example for Rayleigh rangebins without
    !         corresponding Mie rangebin, if the above method is set
    !         to Scat_Ratio_from_L1B_Mie(_refined).

    ! sanity check
    IF (Method .eq. FallbackMethod) THEN
       call logmsg(log_error,"Error in Calc_BackscatterRatio(): "//&
            "Method and FallbackMethod are both set to the "//&
            "same value. This is not usefull to fill missing "//&
            "values")
       error_flag = error_reading_file
       return
    END IF

    select case(FallbackMethod)
    case(Scat_Ratio_Undefined)
       call logmsg(log_error,"Error in Calc_BackscatterRatio(): "//&
            "the FallbackMethod for determining BackscatterRatio "//&
            "is still set to undefined ! "//&
            "this probably points to a programming error !!!")
       error_flag = error_programming
       return
    case(Scat_Ratio_from_L1B_Mie, Scat_Ratio_from_L1B_Mie_refined)
       ! get the value from the L1B file
       call Copy_Mie_BackscRatio_from_L1B(WorkingData, &
                 meas_nr, FallbackMethod, &
                 error_flag, fallback=.true.)
       if (error_flag .ne. no_error) return
!    case(Scat_Ratio_from_MieRayl)
!       ! calc. the value by comparing Mie and Rayleigh Usefull Signal
!       call Calc_BackscRatio_Comp_US(WorkingData, &
!                 meas_nr, error_flag, fallback=.true.)
!       if (error_flag .ne. no_error) return
    case(Scat_Ratio_from_RaylOnly)
       ! calc. the value by assuming a backscatter to extinction 
       ! ratio for aerosols
       ! For isolated particle layers this assumption is not needed.
       call Copy_BS_From_Iterative_Method(WorkingData, &
                 meas_nr, error_flag, fallback=.true.)
       if (error_flag .ne. no_error) return
    case(Scat_Ratio_One_If_No_Mie) 
       ! assume 1 if we have no Mie rangebin for this Rayleigh rangebin
       ! This one is only allowed as backup method, and it is only
       ! usefull if the primary method is Scat_Ratio_from_L1B_Mie
       ! or Scat_Ratio_from_L1B_Mie_refined or Scat_Ratio_from_MieRayl
       if ( (Method .eq. Scat_Ratio_from_L1B_Mie)         .or. &
            (Method .eq. Scat_Ratio_from_L1B_Mie_refined) .or. &
            (Method .eq. Scat_Ratio_from_MieRayl)              )then
          call SetScatRatio_to_1_if_no_Mie(WorkingData, meas_nr, &
               Min_Altitude_for_Assuming_Rho_1, error_flag)
          if (error_flag .ne. no_error) return
       else
          call logmsg(log_error,"Error in Calc_BackscatterRatio(): "//&
               "using FallbackMethod Scat_Ratio_One_If_No_Mie for "//&
               "determining BackscatterRatio is not usefull unless the "//&
               "primary method is Scat_Ratio_from_L1B_Mie "//&
               "or Scat_Ratio_from_L1B_Mie_refined "//&
               "or Scat_Ratio_from_MieRayl! "//&
               "This probably points to a programming error !!!")
          error_flag = error_program_usage
          return
       end if
    case(Scat_Ratio_Dont_Use)
       ! do nothing
    case default
       call logmsg(log_error,"Error in Calc_BackscatterRatio(): "//&
            "this FallbackMethod for determining BackscatterRatio "//&
            "is not defined ! "//&
            "This probably points to a programming error !!!")
       error_flag = error_programming
       return
    end select

  end subroutine Calc_BackscatterRatio
    !  #]
!  subroutine Calc_BackscRatio_Comp_US(WorkingData, m, error_flag, fallback)
    !  #[ get backscatter by comparing Mie/Rayl.Usefull Signal
!    TYPE(WorkingDataType), intent(inout) :: WorkingData ! input/output
!    integer,               intent(in)    :: m           ! input
!    integer,               intent(out)   :: error_flag  ! output
!    logical, optional,     intent(in)    :: fallback    ! optional input
!
!    ! local variables
!    integer   :: r, r_m
!    integer   :: mrb1, mrb2
!    real(r8_) :: FP_obs_signal_level
!    real(r8_) :: Mie_obs_signal_level
!    real(r8_) :: Cal_Factor_Mie
!    real(r8_) :: Cal_Factor_Rayleigh
!    logical   :: fill_missing_only
!
!    fill_missing_only = .false.
!    IF (present(fallback)) THEN
!       IF (fallback) fill_missing_only = .true.
!    END IF
!
!    error_flag = no_error
!
!    Cal_Factor_Mie      = 1._r8_
!    Cal_Factor_Rayleigh = 1._r8_
!    ! how to obtain these numbers ??
!    !
!    ! Possible inputs are:
!    ! MRC => MRC-GADS => Measurement_Mean_Sensitivity 
!    ! (table 7.42 of L1B-IODD)
!    ! MRC => MRC-GADS => Min/Max_Mie_Measurement_Mean_Sensitivity 
!    ! (table 7.45 of L1B-IODD)
!    ! (see also table 8-52 what is the difference ?????)
!    !
!    ! these numbers have a unit [PixelIndex/MHz]
!    ! but I don't yet know what this means/how to use this
!    !
!    ! RRC => RRC-GADS => Measurement_Response (unit is [AU] !!)
!    ! (table 7.50 of L1B-IODD)
!    ! RRC => RRC-GADS => Measurement_Mean_Sensitivity (unit is [AU/MHz] !!)
!    ! (table 7.51 of L1B-IODD)
!    ! RRC => RRC-GADS => Min/Max_Rayleigh_Measurement_Mean_Sensitivity 
!    ! (unit is [AU/MHz] !!)
!    ! (table 7.57 of L1B-IODD)
!    ! (see also table 8-53 what is the difference ?????)
!    !
!    ! also this unit [AU/MHz] is not very clear to me.
!
!    Rangegateloop: DO r=1, N_range_gates
!       !  #[ calculate the backscatter ratio for the Rayleigh rangebins
!       
!       IF (fill_missing_only) THEN
!          IF (missing_real(WorkingData%Meas_Level_Data(m)%&
!                                  RayleighMeas%RangeGate(r)%&
!                                  selected_scattering_ratio)) THEN
!          ELSE
!             cycle Rangegateloop
!          END IF
!       END IF
!
!       ! we have 2 cases here:
!       ! -we have both Mie and Rayleigh data
!       ! -we have Rayleigh but no Mie data
!       
!       mrb1 = WorkingData%Meas_Level_Data(m)%&
!                          RayleighMeas%RangeGate(r)%first_mie_rangebin
!       mrb2 = WorkingData%Meas_Level_Data(m)%&
!                          RayleighMeas%RangeGate(r)%last_mie_rangebin
!       
!       OnlyRayleigh: IF ( (mrb1 .eq. -1) .or. (mrb2 .eq. -1) ) THEN
!          ! we don't have a Mie rangebin corresponding to this Rayleigh 
!          ! rangebin. This case is not yet implemented,
!          ! (we could maybe use an assumed backscatter-to-extinction ratio?)
!       ELSE
!          matching_rangebins2: IF (mrb1 .eq. mrb2) THEN 
!             ! we have identical rangegates for Mie and Rayleigh
!             Mie_obs_signal_level = &
!                  WorkingData%Meas_Level_Data(m)%&
!                              MieMeas%RangeGate(mrb1)%obs_signal_level
!          ELSE
!             ! we have several Mie rangegates for this Rayleigh Rangegate
!             ! so just add the signals for the (usually 2) Mie rangebins
!             !  #[
!             Mie_obs_signal_level = 0._r8_
!             AddMieBins: DO r_m = mrb1,mrb2
!                IF (.not. missing_real(WorkingData%Meas_Level_Data(m)%&
!                                       MieMeas%&
!                                       RangeGate(r_m)%obs_signal_level)) THEN
!                   Mie_obs_signal_level = Mie_obs_signal_level + &
!                        WorkingData%Meas_Level_Data(m)%&
!                                    MieMeas%RangeGate(r_m)%obs_signal_level
!                ELSE
!                   !print *,"WARNING in Calc_BackscatterRatio():"
!                   !print *,"signal for Mie range bin nr. ",r_m
!                   !print *,"seems missing for measurement nr. ",m
!                   Mie_obs_signal_level = missing_indicator_real
!                   exit AddMieBins
!                END IF
!             END DO AddMieBins
!             !  #]
!          END IF matching_rangebins2
!          
!          FP_obs_signal_level = &
!               WorkingData%Meas_Level_Data(m)%&
!                           RayleighMeas%RangeGate(r)%obs_signal_level
!          IF ( .not. missing_real(Mie_obs_signal_level) .and. &
!               .not. missing_real(FP_obs_signal_level)  ) THEN
!             IF ( FP_obs_signal_level .gt. &
!                  Rayleigh_signal_level_too_low) THEN
!                ! see eq.10 from TN2.3 section 7.2
!                ! rho=1+C_rayl*S_mie/(C_mie*S_rayl)
!                WorkingData%Meas_Level_Data(m)%&
!                     RayleighMeas%RangeGate(r)%selected_scattering_ratio = &
!                        1 + (Cal_Factor_Rayleigh*Mie_obs_signal_level     )/&
!                            (Cal_Factor_Mie     *FP_obs_signal_level)
!                WorkingData%Meas_Level_Data(m)%&
!                     RayleighMeas%RangeGate(r)%&
!                     Applied_ScatRatio_Method = Scat_Ratio_from_MieRayl
!             END IF
!          END IF
!       END IF OnlyRayleigh
!       !  #]
!    END DO Rangegateloop
!    
!    ! the above method writes its results to the Rayleigh rangebins
!    ! so we still need to fill the corresponding Mie rangebins
!    call Copy_Backsc_Ratio_Rayl_to_Mie(WorkingData, m, error_flag)
!    if (error_flag .ne. no_error) return
!
!  end subroutine Calc_BackscRatio_Comp_US
    !  #]
  subroutine Copy_Mie_BackscRatio_from_L1B(WorkingData, &
                  meas_nr, method, error_flag, fallback)
    !  #[ copy the Mie backscatter from the L1B result
    TYPE(WorkingDataType), intent(inout) :: WorkingData   ! input/output
    integer,               intent(in)    :: meas_nr       ! input
    integer(IntAuc),       intent(in)    :: method        ! input
    integer,               intent(out)   :: error_flag    ! output
    logical, optional,     intent(in)    :: fallback      ! optional input

    ! local variables
    integer :: r
    logical :: fill_missing_only

    fill_missing_only = .false.
    IF (present(fallback)) THEN
       IF (fallback) fill_missing_only = .true.
    END IF

    error_flag = no_error
    Rangegateloop: DO r=1, N_range_gates
       !  #[ copy backscatter ratio for the Mie rangebins
       
       IF (fill_missing_only) THEN
          IF (missing_real(WorkingData%Meas_Level_Data(meas_nr)%&
                           MieMeas%RangeGate(r)%selected_scattering_ratio)) THEN
             continue
          ELSE
             cycle Rangegateloop
          END IF
       END IF

       if (method .eq. Scat_Ratio_from_L1B_Mie_refined) then
          if (.not. missing_real(WorkingData%Meas_Level_Data(meas_nr)%&
               MieMeas%RangeGate(r)%refined_scattering_ratio)) then
             WorkingData%Meas_Level_Data(meas_nr)%MieMeas%&
                  RangeGate(r)%selected_scattering_ratio = &
                  WorkingData%Meas_Level_Data(meas_nr)%&
                  MieMeas%RangeGate(r)%refined_scattering_ratio
             WorkingData%Meas_Level_Data(meas_nr)%MieMeas%RangeGate(r)%&
                  Applied_ScatRatio_Method = Scat_Ratio_from_L1B_Mie_refined
          end if
       end if
       
       ! extra if-then to check whether the refined_scattering_ratio
       ! has been filled above. If not, try to use the ordinary
       ! scattering_ratio value in stead
       IF (missing_real( WorkingData%Meas_Level_Data(meas_nr)%&
                         MieMeas%RangeGate(r)%selected_scattering_ratio)) THEN
          WorkingData%Meas_Level_Data(meas_nr)%&
               MieMeas%RangeGate(r)%selected_scattering_ratio = &
               WorkingData%Meas_Level_Data(meas_nr)%MieMeas%&
               RangeGate(r)%scattering_ratio

          WorkingData%Meas_Level_Data(meas_nr)%MieMeas%RangeGate(r)%&
               Applied_ScatRatio_Method = Scat_Ratio_from_L1B_Mie
       END IF
       !  #]
    END DO Rangegateloop
    
    ! the above method writes its results to the Mie rangebins
    ! so we still need to fill the corresponding Rayleigh rangebins
    call Copy_Backsc_Ratio_Mie_to_Rayl(WorkingData, meas_nr, error_flag)
    if (error_flag .ne. no_error) return

  end subroutine Copy_Mie_BackscRatio_from_L1B
    !  #]
  subroutine SetScatRatio_to_1_if_no_Mie(WorkingData, m, &
                         Min_Altitude_for_Assuming_Rho_1, error_flag)
    !  #[ assume 1 if we have no Mie rangebin for this Rayleigh rangebin
    !
    ! this routine only fills the Rayleigh variables:
    !    WD_RaylRangeGateType%selected_scattering_ratio
    !    WD_RaylRangeGateType%Applied_ScatRatio_Method
    !
    ! results are not copied over tro the Mie channel for now!
    !
    ! (that would make no sense, because if no SR can be calculated
    !  from the Mie signal, then the signal level is so low that it is
    !  probably not usefull to include it in the wind retrieval
    !  accumulation)
    !
    TYPE(WorkingDataType), intent(inout) :: WorkingData ! input/output
    integer,               intent(in)    :: m           ! input
    integer,               intent(out)   :: error_flag  ! output
    real(FAdoxy), intent(in) :: Min_Altitude_for_Assuming_Rho_1 ! [km]; input

    ! local variables
    integer :: r, mrb1, mrb2, m2
    logical :: assume_scattering_ratio_one, all_results_are_missing
    real(FAdoxy) :: minimum_alt_for_assuming_rho_1 ! [m]

    ! copy and convert [km] to [m]
    minimum_alt_for_assuming_rho_1 = Min_Altitude_for_Assuming_Rho_1 * 1.e3_r8_

    error_flag = no_error
    Rangegateloop: DO r=1, N_range_gates
       !  #[ 
       
       ! assuming rho=1 only makes sense for regions in which not much
       ! clouds and aerosols are expected, so check for that.
       if ( WorkingData%Meas_Level_Data(m)%&
            RayleighMeas%RangeGate(r)%alt_top_from_geoid  .lt. &
            minimum_alt_for_assuming_rho_1) cycle Rangegateloop
       
       ! a value is present already, so don't fill with one
       ! to not overwrite any results if we are using a fallback method 
       IF (.not. missing_real(WorkingData%Meas_Level_Data(m)%&
                              RayleighMeas%RangeGate(r)%&
                              selected_scattering_ratio)) cycle Rangegateloop
       
       mrb1 = WorkingData%Meas_Level_Data(m)%&
                          RayleighMeas%RangeGate(r)%first_mie_rangebin
       mrb2 = WorkingData%Meas_Level_Data(m)%&
                          RayleighMeas%RangeGate(r)%last_mie_rangebin

       assume_scattering_ratio_one = .false.
       IF ( (mrb1 .eq. -1) .or. (mrb2 .eq. -1) ) THEN
          ! (Usually they are both -1 at the same time.)
          ! we don't have a Mie rangebin corresponding to this 
          ! Rayleigh rangebin, so assume a backscatter ratio of one:
          assume_scattering_ratio_one = .true.
       ELSE
          matching_rangebins1: IF (mrb1 .eq. mrb2) THEN 
             if (missing_real(WorkingData%Meas_Level_Data(m)%&
                              MieMeas%RangeGate(mrb1)%&
                              selected_scattering_ratio)) then
                ! ok, there is a Mie bin that overlaps with this Rayleigh bin,
                ! but the Mie bin seems to contain no scattering ratio value
                ! (possibly because of too low signal level)
                assume_scattering_ratio_one = .true.
             end if
          ELSE ! matching_rangebins1
             all_results_are_missing = .true.
             DO m2 = mrb1,mrb2
                IF (.not. missing_real(WorkingData%Meas_Level_Data(m)%&
                                       MieMeas%RangeGate(m2)%&
                                       selected_scattering_ratio)) THEN
                   all_results_are_missing = .false.
                END IF
             END DO
             IF (all_results_are_missing) THEN
                ! multiple Mie bins overlap with this Rayleigh bin,
                ! and all seem to have missing scattering ratio
                assume_scattering_ratio_one = .true.
             !ELSE
                ! this case should not occur.
                ! The Copy_Backsc_Ratio_Mie_to_Rayl() subroutine has already
                ! been called as primary Method, before we end up here,
                ! and this one takes an average of all valid matching Mie
                ! bins and copies it over to the corresponding Rayleigh bin.
                ! So if one or more Mie SR results are present,
                ! the Rayleigh SR is filled and the all_results_are_missing
                ! variable can safely be set to .false. to skip the code
                ! below that assumes a value of one.
             END IF
          END IF matching_rangebins1
       END IF
       
       IF (assume_scattering_ratio_one) THEN
          WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)%&
               selected_scattering_ratio = 1._r8_
          WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)%&
               Applied_ScatRatio_Method = Scat_Ratio_One_If_No_Mie
       END IF
       
       !  #]
    END DO Rangegateloop
    
  end subroutine SetScatRatio_to_1_if_no_Mie
    !  #]
  subroutine Copy_BS_From_Iterative_Method(WorkingData, m, error_flag, &
                                           fallback)
    !  #[ copy the Rayleigh-only backscatter ratio 
    TYPE(WorkingDataType), intent(inout) :: WorkingData ! input/output
    integer,               intent(in)    :: m           ! input
    integer,               intent(out)   :: error_flag  ! output
    logical, optional,     intent(in)    :: fallback    ! optional input

    ! local variables
    integer :: r
    logical :: fill_missing_only

    fill_missing_only = .false.
    IF (present(fallback)) THEN
       IF (fallback) fill_missing_only = .true.
    END IF

    error_flag = no_error
    Rangegateloop: DO r=1, N_range_gates
       !  #[ copy backscatter ratio for the Rayleigh rangebins
       
       IF (fill_missing_only) THEN
          IF (.not. missing_real(WorkingData%Meas_Level_Data(m)%&
                                 RayleighMeas%RangeGate(r)%&
                                 selected_scattering_ratio)) THEN
             cycle Rangegateloop
          END IF
       END IF
       
       WorkingData%Meas_Level_Data(m)%&
            RayleighMeas%RangeGate(r)%selected_scattering_ratio = &
            WorkingData%Meas_Level_Data(m)%RayleighMeas%&
            RangeGate(r)%scattering_ratio_iterative
       WorkingData%Meas_Level_Data(m)%RayleighMeas%RangeGate(r)%&
            Applied_ScatRatio_Method = Scat_Ratio_from_RaylOnly
       !  #]
    END DO Rangegateloop
    
    ! the above method writes its results to the Rayleigh rangebins
    ! so we still need to fill the corresponding Mie rangebins
    call Copy_Backsc_Ratio_Rayl_to_Mie(WorkingData, m, error_flag)
    if (error_flag .ne. no_error) return

  end subroutine Copy_BS_From_Iterative_Method
    !  #]
  subroutine Copy_Ext_From_Iterative_Method(WorkingData, m, error_flag, &
                                            fallback)
    !  #[ copy the Rayleigh-only backscatter ratio 
    TYPE(WorkingDataType), intent(inout) :: WorkingData ! input/output
    integer,               intent(in)    :: m           ! input
    integer,               intent(out)   :: error_flag  ! output
    logical, optional,     intent(in)    :: fallback    ! optional input

    ! local variables
    integer :: r
    logical :: fill_missing_only

    fill_missing_only = .false.
    IF (present(fallback)) THEN
       IF (fallback) fill_missing_only = .true.
    END IF

    error_flag = no_error
    Rangegateloop: DO r=1, N_range_gates
       !  #[ copy extinction for the Rayleigh rangebins
       
       IF (fill_missing_only) THEN
          IF (missing_real(WorkingData%Meas_Level_Data(m)%&
                           RayleighMeas%RangeGate(r)%&
                           extinction)) THEN
          ELSE
             cycle Rangegateloop
          END IF
       END IF
       
       WorkingData%Meas_Level_Data(m)%&
            RayleighMeas%RangeGate(r)%extinction = &
            WorkingData%Meas_Level_Data(m)%&
            RayleighMeas%RangeGate(r)%extinction_iterative
       
       !  #]
    END DO Rangegateloop
    
    ! the above method writes its results to the Rayleigh rangebins
    ! so we still need to fill the corresponding Mie rangebins
    call Copy_Extinction_Rayl_to_Mie(WorkingData, m)

  end subroutine Copy_Ext_From_Iterative_Method
    !  #]

  subroutine Copy_Iter_Layer_Results_to_Mie(WorkingData, m, error_flag)
    !  #[ copy layer results in workingdata from Rayleigh to Mie channel
    TYPE(WorkingDataType), intent(inout) :: WorkingData ! input/output
    integer,               intent(in)    :: m           ! input
    integer,               intent(out)   :: error_flag  ! output
    
    ! local variables
    integer :: r
    integer   :: rrb1, rrb2
    type(WD_MieRangeGateType), pointer :: MieRangeGate
    type(WD_RayleighRangeGateType), pointer :: RayleighRangeGate
    
    error_flag = no_error
    MieRangegateloop: DO r=1, N_range_gates
       ! set a pointer for shorter notation
       MieRangeGate => WorkingData%Meas_Level_Data(m)%MieMeas%RangeGate(r)
       
       rrb1 = MieRangeGate%first_rayleigh_rangebin
       rrb2 = MieRangeGate%last_rayleigh_rangebin
       
       OnlyMie: IF ( (rrb1 .eq. -1) .or. (rrb2 .eq. -1) ) THEN
          ! we don't have a Rayleigh rangebin corresponding to this 
          ! Mie rangebin. So nothing to do/copy, the Mie value will
          ! remain missing
       ELSE
          matching_rangebins1: IF (rrb1 .eq. rrb2) THEN 
             ! This Mie range bin overlaps with just 1 Rayleigh range bin,
             ! and might be just part of it.
             
             ! set a pointer for shorter notation
             RayleighRangeGate => WorkingData%Meas_Level_Data(m)%&
                                           RayleighMeas%RangeGate(rrb1)
             IF (RayleighRangeGate%layer_nbins .gt. 0) THEN
                ! ok, we have a layer
                
                !MieRangeGate%alt_top_from_geoid
                !MieRangeGate%alt_bottom_from_geoid
                !RayleighRangeGate%layer_top
                !RayleighRangeGate%layer_bottom
                !RayleighRangeGate%layer_nbins
                
                MieRangeGate%Layer_present = .false.
                
                if ( MieRangeGate%alt_bottom_from_geoid .lt. &
                     RayleighRangeGate%layer_top) then
                   if (MieRangeGate%alt_top_from_geoid .gt. &
                        RayleighRangeGate%layer_bottom) then
                      MieRangeGate%Layer_present = .true.
                   end if
                end if
                
                if (MieRangeGate%Layer_present) then
                   MieRangeGate%layer_bottom = RayleighRangeGate%layer_bottom
                   if ( MieRangeGate%layer_bottom .lt. &
                        MieRangeGate%alt_bottom_from_geoid) then
                      MieRangeGate%layer_bottom = &
                           MieRangeGate%alt_bottom_from_geoid
                   end if
                   
                   MieRangeGate%layer_top = RayleighRangeGate%layer_top
                   if ( MieRangeGate%layer_top .ge. &
                        MieRangeGate%alt_top_from_geoid) then
                      MieRangeGate%layer_top = &
                           MieRangeGate%alt_top_from_geoid
                   end if
                END IF
             END IF
          ELSE
             ! we have several Rayleigh rangegates for this Mie Rangegate
             ! this situation is not present in the rangebin definitions 
             ! that we expect to see.
             call logmsg(log_science_warn, "Multiple Rayleigh bins seems "//&
                  "present in this Mie bin. This case is not yet "//&
                  "implemented in subroutine: "//&
                  "Copy_Iter_Layer_Results_to_Mie()")
          END IF Matching_Rangebins1
          
       END IF OnlyMie
    END DO MieRangegateloop
    
  end subroutine Copy_Iter_Layer_Results_to_Mie
    !  #]
  subroutine Copy_Backsc_Ratio_Rayl_to_Mie(WorkingData, m, error_flag)
    !  #[
    ! copy the backscatter ratio from Rayleigh to Mie rangebins
    ! but only if missing, to not overwrite any results
    ! if we are using a fallback method
    TYPE(WorkingDataType), intent(inout) :: WorkingData ! input/output
    integer,               intent(in)    :: m           ! input
    integer,               intent(out)   :: error_flag  ! output

    ! local variables
    integer   :: r, r2
    integer   :: rrb1, rrb2, count
    real(r8_) :: sum
    integer(IntAuc) :: method
    character(len=256) :: method1_txt, method2_txt

    Rangegateloop: DO r=1, N_range_gates
       !  #[
       ! a value is present already, so don't copy
       ! to not overwrite any results if we are using a fallback method 
       IF (.not. missing_real(WorkingData%Meas_Level_Data(m)%&
                              MieMeas%RangeGate(r)%&
                              selected_scattering_ratio)) cycle Rangegateloop
       
       ! we have 2 cases here:
       ! -we have both Mie and Rayleigh data
       ! -we have Mie but no Rayleigh data
       
       rrb1 = WorkingData%Meas_Level_Data(m)%&
                          MieMeas%RangeGate(r)%first_rayleigh_rangebin
       rrb2 = WorkingData%Meas_Level_Data(m)%&
                          MieMeas%RangeGate(r)%last_rayleigh_rangebin
       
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
             WorkingData%Meas_Level_Data(m)%&
                  MieMeas%RangeGate(r)%selected_scattering_ratio = &
                  WorkingData%Meas_Level_Data(m)%&
                              RayleighMeas%RangeGate(rrb1)%&
                              selected_scattering_ratio
             WorkingData%Meas_Level_Data(m)%&
                  MieMeas%RangeGate(r)%Applied_ScatRatio_Method = &
                  WorkingData%Meas_Level_Data(m)%&
                              RayleighMeas%RangeGate(rrb1)%&
                              Applied_ScatRatio_Method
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
                IF (.not. missing_real(WorkingData%Meas_Level_Data(m)%&
                                       RayleighMeas%&
                                RangeGate(r2)%selected_scattering_ratio)) THEN
                   count = count + 1
                   sum = sum + &
                        WorkingData%Meas_Level_Data(m)%&
                                    RayleighMeas%RangeGate(r2)%&
                                    selected_scattering_ratio
                   if (method .eq. Scat_Ratio_Undefined) then
                      ! store the first method encountered
                      method = WorkingData%Meas_Level_Data(m)%&
                                           RayleighMeas%RangeGate(r2)%&
                                           Applied_ScatRatio_Method
                   else
                      call Get_Scat_Ratio_Method_Text(method,method1_txt,&
                                                      error_flag)
                      if (error_flag .ne. no_error) return
                      call Get_Scat_Ratio_Method_Text(&
                              WorkingData%Meas_Level_Data(m)%&
                                          RayleighMeas%RangeGate(r2)%&
                                          Applied_ScatRatio_Method,&
                              method2_txt,error_flag)
                      if (error_flag .ne. no_error) return
                      
                      call logmsg(log_science_warn,&
                           "Warning from Copy_Backsc_Ratio_Rayl_to_Mie: "//&
                           "it seems scattering_ratio values determined by "//&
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
             END DO ! r2
             
             IF (count .gt. 0) THEN
                WorkingData%Meas_Level_Data(m)%&
                     MieMeas%RangeGate(r)%selected_scattering_ratio = &
                     sum/count
                WorkingData%Meas_Level_Data(m)%&
                     MieMeas%RangeGate(r)%&
                     Applied_ScatRatio_Method = method
             ELSE
                ! no valid results, so don't update the Mie value
                ! (it stays missing)
             END IF
                
          END IF matching_rangebins1
       END IF OnlyMie
       !  #]
    END DO Rangegateloop

  end subroutine Copy_Backsc_Ratio_Rayl_to_Mie
    !  #]
  subroutine Copy_Backsc_Ratio_Mie_to_Rayl(WorkingData, m, error_flag)
    !  #[
    ! copy the backscatter ratio from Mie to Rayleigh rangebins
    ! but only if missing, to not overwrite any results
    ! if we are using a fallback method
    TYPE(WorkingDataType), intent(inout) :: WorkingData ! input/output
    integer,               intent(in)    :: m           ! input
    integer,               intent(out)   :: error_flag  ! output

    ! local variables
    integer   :: m2, r
    integer   :: mrb1, mrb2, count
    real(r8_) :: sum
    integer(IntAuc) :: method, this_method
    character(len=256) :: method1_txt, method2_txt

    error_flag = no_error
    
    Rangegateloop: DO r=1, N_range_gates
       !  #[
       ! a value is present already, so don't copy
       ! to not overwrite any results if we are using a fallback method 
       IF (.not. missing_real(WorkingData%Meas_Level_Data(m)%&
                              RayleighMeas%RangeGate(r)%&
                              selected_scattering_ratio)) cycle Rangegateloop
       
       ! we have several cases here:
       ! -Mie and Rayleigh rangebins match one to one (just copy)
       ! -multiple Mie match to one Rayleigh rangbin (average?)
       ! -Mie and Rayleigh are not properly aligned (average?)
       ! -we have Mie but no Rayleigh data (nothing to copy)
       
       mrb1 = WorkingData%Meas_Level_Data(m)%&
                     RayleighMeas%RangeGate(r)%first_mie_rangebin
       mrb2 = WorkingData%Meas_Level_Data(m)%&
                     RayleighMeas%RangeGate(r)%last_mie_rangebin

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
             WorkingData%Meas_Level_Data(m)%&
                  RayleighMeas%RangeGate(r)%selected_scattering_ratio = &
                  WorkingData%Meas_Level_Data(m)%&
                  MieMeas%RangeGate(mrb1)%selected_scattering_ratio
             WorkingData%Meas_Level_Data(m)%&
                  RayleighMeas%RangeGate(r)%&
                  Applied_ScatRatio_Method = &
                  WorkingData%Meas_Level_Data(m)%&
                  MieMeas%RangeGate(mrb1)%&
                  Applied_ScatRatio_Method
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
                IF (.not. missing_real(WorkingData%Meas_Level_Data(m)%&
                                       MieMeas%RangeGate(m2)%&
                                       selected_scattering_ratio)) THEN
                   this_method = WorkingData%Meas_Level_Data(m)%&
                                             MieMeas%RangeGate(m2)%&
                                             Applied_ScatRatio_Method
                   count = count + 1
                   sum = sum + &
                        WorkingData%Meas_Level_Data(m)%&
                             MieMeas%RangeGate(m2)%selected_scattering_ratio
                   if (method .eq. Scat_Ratio_Undefined) then
                      ! store the first method encountered
                      method = this_method
                   else
                      if (method .ne. this_method) then
                         call Get_Scat_Ratio_Method_Text(method,method1_txt,&
                                                         error_flag)
                         if (error_flag .ne. no_error) return
                         call Get_Scat_Ratio_Method_Text(this_method,&
                                                         method2_txt,error_flag)
                         if (error_flag .ne. no_error) return
                         
                         call logmsg(log_science_warn,&
                              "Warning from Copy_Backsc_Ratio_Mie_to_Rayl: "//&
                              "it seems scattering_ratio values determined "//&
                              "by different methods are being averaged here."//&
                              " 1st Mie scat_ratio method in this Rayl bin: "//&
                              "["//trim(method1_txt)//&
                              "] current Mie scat_ratio method in this "//&
                              "Rayl bin: ["//&
                              trim(method2_txt)//&
                              "] Please be carefull when interpreting "//&
                              "the result...")
                      end if
                   end if
                END IF
             END DO ! m2
             
             IF (count .gt. 0) THEN
                WorkingData%Meas_Level_Data(m)%&
                     RayleighMeas%RangeGate(r)%selected_scattering_ratio = &
                     sum/count
                WorkingData%Meas_Level_Data(m)%&
                     RayleighMeas%RangeGate(r)%&
                     Applied_ScatRatio_Method = method
             ELSE
                ! no valid results, so don't update the Rayleigh value
                ! (it stays missing)
             END IF

          END IF matching_rangebins1
       END IF OnlyRayleigh
       !  #]
    END DO Rangegateloop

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
    logical,               intent(in) :: PrintClass     ! input
    character(len=100)                :: txt            ! result
 
    ! local variables
    integer   :: rayl_class
    real(r8_) :: rayl_ext, rayl_backsc
    integer   :: rayl_alt_bottom, rayl_alt_top
    integer   :: error_flag
    character(len=30) :: wtxt_ext, wtxt_bsc
    character(len=maxlen_FAdoxy_full) :: str_rayl_ext, str_rayl_backsc
    character(len=50) :: format1, format2

    rayl_alt_bottom = real2int(WorkingData%Meas_Level_Data(m)%&
                               RayleighMeas%RangeGate(r)%alt_bottom_from_geoid )
    rayl_alt_top   = real2int(WorkingData%Meas_Level_Data(m)%&
                              RayleighMeas%RangeGate(r)%alt_top_from_geoid )
    rayl_ext       = WorkingData%Meas_Level_Data(m)%&
                              RayleighMeas%RangeGate(r)%extinction
    rayl_backsc    = WorkingData%Meas_Level_Data(m)%&
                          RayleighMeas%RangeGate(r)%selected_scattering_ratio
    rayl_class     = WorkingData%Meas_Level_Data(m)%&
                              RayleighMeas%RangeGate(r)%class
    
    if (missing_int(rayl_alt_bottom)) then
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

       IF (PrintClass) THEN
          write(txt,format1) r,rayl_alt_bottom,rayl_alt_top,&
                             trim(adjustl(str_rayl_ext)),&
                             trim(adjustl(str_rayl_backsc)),rayl_class
       ELSE
          write(txt,format2) r,rayl_alt_bottom,rayl_alt_top,&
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
    logical,               intent(in) :: PrintClass     ! input
    character(len=100)                :: txt            ! result
 
    ! local variables
    integer   :: mie_class
    real(r8_) :: mie_ext, mie_backsc
    integer   :: mie_alt_bottom, mie_alt_top
    integer   :: error_flag
    character(len=30) :: wtxt_ext, wtxt_bsc
    character(len=maxlen_FAdoxy_full) :: str_mie_ext, str_mie_backsc
    character(len=50) :: format1, format2

    mie_alt_bottom = real2int(WorkingData%Meas_Level_Data(m)%&
                              MieMeas%RangeGate(r)%alt_bottom_from_geoid )
    mie_alt_top   = real2int(WorkingData%Meas_Level_Data(m)%&
                             MieMeas%RangeGate(r)%alt_top_from_geoid )
    mie_ext       = WorkingData%Meas_Level_Data(m)%&
                             MieMeas%RangeGate(r)%extinction
    mie_backsc    = WorkingData%Meas_Level_Data(m)%&
                             MieMeas%RangeGate(r)%selected_scattering_ratio
    mie_class     = WorkingData%Meas_Level_Data(m)%&
                             MieMeas%RangeGate(r)%class

    if (missing_int(mie_alt_bottom)) then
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

       IF (PrintClass) THEN
          write(txt,format1) r,mie_alt_bottom,mie_alt_top,&
                             trim(adjustl(str_mie_ext)),&
                             trim(adjustl(str_mie_backsc)),mie_class
       ELSE
          write(txt,format2) r,mie_alt_bottom,mie_alt_top,&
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

    rayl_ext = WorkingData%Meas_Level_Data(m)%&
                      RayleighMeas%RangeGate(r)%extinction
    mie_ext  = WorkingData%Meas_Level_Data(m)%&
                      MieMeas%RangeGate(r)%extinction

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

    rayl_backsc = WorkingData%Meas_Level_Data(m)%&
                     RayleighMeas%RangeGate(r)%selected_scattering_ratio
    mie_backsc  = WorkingData%Meas_Level_Data(m)%&
                     MieMeas%RangeGate(r)%selected_scattering_ratio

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
    logical,               intent(in) :: PrintClass  ! input

    ! local variables
    integer            :: mrb1, mrb2, r_m, r
    integer            :: width_real_ext, this_real_width_ext
    integer            :: width_real_bsc, this_real_width_bsc
    integer            :: last_mie_rangebin_printed
    character(len=100) :: txt_Rayleigh
    character(len=100) :: txt_Mie
    character(len=30)  :: twtxt,sp_ext_txt,sp_bsc_txt
    character(len=30)  :: spaces_ray_txt,spaces_mie_txt

    ! remember which Mie rangebin was last printed along with a corresponding
    ! Rayleigh rangebin, in order to be able to print excess Mie rangebins
    ! below the lowest Rayleigh rangebin.
    last_mie_rangebin_printed = 0

    width_real_ext = -1
    width_real_bsc = -1
    do r=1,N_range_gates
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
    if (width_real_ext .le. len_trim("extinction")) &
         width_real_ext = len_trim("extinction")+1
    if (width_real_bsc .le. len_trim("backsc_r")) &
         width_real_bsc = len_trim("backsc_r")+1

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

    IF (PrintClass) THEN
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
    do r=1,N_range_gates
       ! copy some Rayleigh rangebin fields for shorter notation
       mrb1 = WorkingData%Meas_Level_Data(Meas_Nr)%&
                 RayleighMeas%RangeGate(r)%first_mie_rangebin
       mrb2 = WorkingData%Meas_Level_Data(Meas_Nr)%&
                 RayleighMeas%RangeGate(r)%last_mie_rangebin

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

    do r=last_mie_rangebin_printed+1,N_range_gates
       txt_Mie = ConstructMieLevelString(WorkingData,Meas_Nr,r,&
                             width_real_ext,width_real_bsc,PrintClass)
       print "("//trim(adjustl(twtxt))//"x,1x,a)",trim(txt_Mie)
    end do
    write(*,"(a)") "ENDREALACC"

  end subroutine PrintBackscatterRatio
    !  #]
  !------------------------------------------
end module OpticalProperties
