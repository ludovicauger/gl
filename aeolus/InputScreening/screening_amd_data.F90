module screening_amd_data
  !  #[ Description:
  !
  !     A module to screen all elements of the L1B product
  !     of the Aeolus instrument before actually using them.
  !
  ! created: 28-Nov-2011 by J. de Kloe
  !
  ! Modifications: 
  ! 28-Nov-2011 J. de Kloe  Initial version
  ! 13-Nov-2014 M. Rennie  Implemented checks of T and p
  !
  !  #]
  !  #[ Modules used:
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  USE AMD_DataStructure, only: AMD_HDR_DataType, &
                               AMD_BRC_DataType
  USE Working_DataStructure, only: AMD_InputScreeningType, &
       AMD_no_problem_detected, AMD_T_out_of_bounds_off_nadir, &
       AMD_T_out_of_bounds_nadir
  USE ErrorHandler, only: no_error !, error_programming
  USE L2B_Proc_Settings, only: scientific_debug
  USE screening_checks, only: CheckResultType, &
                              ThresholdCheck_IntAus, ThresholdCheck_IntAul
  USE EE_CFI_Datatypes, only: IntAus, IntAul
  USE L2B_AuxPar_DataStructure, only: L2B_AMD_Screening_Params_type
  !USE Logging, only: logmsg,log_debug,log_info,log_progress,log_warn,log_error

  !  #]
  !  #[ Parameter/Variable/Type declarations
  implicit none
  !  #]
  !  #[ Module interface
  public :: Screen_AMD_Data
  !  #]
contains
  !-----------------------------
  subroutine Screen_AMD_Data(AMD_profile, AMD_Headers, &
                            AMD_Screening_Params,AMD_InputScreening, &
                            DSR_info, error_flag)
    !  #[
    type(AMD_InputScreeningType), intent(out) :: AMD_InputScreening
    TYPE(AMD_BRC_DataType), intent(in) :: AMD_profile
    TYPE(AMD_HDR_DataType), intent(in) :: AMD_Headers
    TYPE(L2B_AMD_Screening_Params_type), intent(in)    :: AMD_Screening_Params
    integer, intent(in) :: DSR_info(:)

    integer, intent(out) :: error_flag

    !local variables
    integer                 :: i, num_levs
    type(CheckResultType)   :: CheckResult
    character(31)           :: screening_type, layer_str
    character(len=70)       :: string_param
    integer(IntAus)         :: val_IntAus, val_IntAus_lower_thr, val_IntAus_upper_thr
    integer(IntAul)         :: val_IntAul, val_IntAul_lower_thr, val_IntAul_upper_thr
    logical                 :: problem_detected_in_T_off_nadir, &
                               problem_detected_in_T_nadir, &
                               problem_detected_in_P_off_nadir, &
                               problem_detected_in_P_nadir


    ! AMD screening defaults
    error_flag = no_error
    AMD_InputScreening%valid_profile    = .true.
    AMD_InputScreening%detected_problem = AMD_no_problem_detected
    if (scientific_debug) print *,"Screening AMD"

    read( AMD_Headers%SPH%Num_of_Model_Layers, '(i10)' ) num_levs

    screening_type='AMD screening'

    ! Initialise temperature checks
    problem_detected_in_T_off_nadir=.false.
    problem_detected_in_T_nadir=.false.
    !put thresholds into a comparable unit
    val_IntAus_lower_thr = 100_IntAus*INT(AMD_Screening_Params%L2B_AMD_T_min,IntAus)
    val_IntAus_upper_thr = 100_IntAus*INT(AMD_Screening_Params%L2B_AMD_T_max,IntAus)

    ! Initialise pressure checks
    problem_detected_in_P_off_nadir=.false.
    problem_detected_in_P_nadir=.false.
    !Both threshold and stored array are in same unit (Pa)
    val_IntAul_lower_thr = INT(AMD_Screening_Params%L2B_AMD_P_min,IntAul)
    val_IntAul_upper_thr = INT(AMD_Screening_Params%L2B_AMD_P_max,IntAul)

    ! loop over model levels
    do i=1, num_levs

      write( layer_str, '(i10)' ) i

      !  #[ screen: Temperature off-nadir
      !IntAus values for temperature, unit 0.01K
      if (DSR_info(1) .le. DSR_info(2)) then
        val_IntAus     = AMD_profile%Met_MDS_off_nadir%Met_Layer(i)%T
      
        string_param  = "Off-nadir temperature value, layer="//&
                          trim(layer_str)
        CheckResult=ThresholdCheck_IntAus(val_IntAus,string_param,screening_type,&
             upper_thr=val_IntAus_upper_thr,lower_thr=val_IntAus_lower_thr)
        if (CheckResult%error_flag .ne. no_error) return
        if (.not. CheckResult%CheckOK) then
           ! the value is not OK
          problem_detected_in_T_off_nadir=.true.
        endif
    
      endif

      !  #[ screen: Temperature nadir
      !IntAus values for temperature, unit 0.01K
      if (DSR_info(1) .le. DSR_info(3)) then
        val_IntAus     = AMD_profile%Met_MDS_nadir%Met_Layer(i)%T
  
        string_param  = "Nadir temperature value, layer="//&
                          trim(layer_str)
        CheckResult=ThresholdCheck_IntAus(val_IntAus,string_param,screening_type,&
             upper_thr=val_IntAus_upper_thr,lower_thr=val_IntAus_lower_thr)
        if (CheckResult%error_flag .ne. no_error) return
        if (.not. CheckResult%CheckOK) then
           ! the value is not OK
          problem_detected_in_T_nadir=.true.
        endif

      endif

      !  #[ screen: Pressure off-nadir
      !IntAul values for pressure, unit Pa
      if (DSR_info(1) .le. DSR_info(2)) then
        val_IntAul     = AMD_profile%Met_MDS_off_nadir%Met_Layer(i)%pbase

        string_param  = "Off-nadir pressure base value, layer="//&
                          trim(layer_str)
        CheckResult=ThresholdCheck_IntAul(val_IntAul,string_param,screening_type,&
             upper_thr=val_IntAul_upper_thr,lower_thr=val_IntAul_lower_thr)
        if (CheckResult%error_flag .ne. no_error) return
        if (.not. CheckResult%CheckOK) then
           ! the value is not OK
          problem_detected_in_P_off_nadir=.true.
        endif

      endif

      !  #[ screen: Pressure nadir
      !IntAul values for pressure, unit Pa
      if (DSR_info(1) .le. DSR_info(3)) then
        val_IntAul     = AMD_profile%Met_MDS_nadir%Met_Layer(i)%pbase

        string_param  = "Nadir pressure base value, layer="//&
                          trim(layer_str)
        CheckResult=ThresholdCheck_IntAul(val_IntAul,string_param,screening_type,&
             upper_thr=val_IntAul_upper_thr,lower_thr=val_IntAul_lower_thr)
        if (CheckResult%error_flag .ne. no_error) return
        if (.not. CheckResult%CheckOK) then
           ! the value is not OK
          problem_detected_in_P_nadir=.true.
        endif

      endif

    !  #]
    
    end do

    if (problem_detected_in_T_off_nadir) then
      AMD_InputScreening%valid_profile    = .false.
      AMD_InputScreening%detected_problem = AMD_T_out_of_bounds_off_nadir
      if (scientific_debug) print *, 'AMD_InputScreening%detected_problem',AMD_InputScreening%detected_problem
    endif

    ! Nadir value of valid_profile and detected problem can 
    ! overide the off-nadir result; perhaps need to improve 
    if (problem_detected_in_T_nadir) then
      AMD_InputScreening%valid_profile    = .false.
      AMD_InputScreening%detected_problem = AMD_T_out_of_bounds_nadir
      if (scientific_debug) print *, 'AMD_InputScreening%detected_problem',AMD_InputScreening%detected_problem
    endif

  end subroutine Screen_AMD_Data
    !  #]
  !-----------------------------
end module screening_amd_data
