module screening_amd_data
  !  #[ Description:
  !
  !     A module to screen elements of the AUX_MET_12 file
  !     before actually using them.
  !
  ! created: 28-Nov-2011 by J. de Kloe
  !
  ! Modifications: 
  ! 28-Nov-2011 J. de Kloe  Initial version
  ! 13-Nov-2014 M. Rennie   Implemented checks of T and p
  ! 06-Nov-2015 J. de Kloe  introduce logmsg calls
  ! 18-Jul-2016 J. de Kloe  fill AMD_InputScreening%profile_datetime
  !                         and a few small clean-ups 
  ! 22-Aug-2016 M. Rennie   Fix on whether to screen nadir/off-nadir
  ! 21-Jun-2016 J. de Kloe  add 2 missing checks on pressure
  !
  !  #]
  !  #[ Modules used:
  USE AMD_DataStructure, only: AMD_HDR_DataType, &
                               AMD_BRC_DataType
  USE Working_DataStructure, only: AMD_InputScreeningType, &
       AMD_no_problem_detected, AMD_T_out_of_bounds_off_nadir, &
       AMD_T_out_of_bounds_nadir, AMD_P_out_of_bounds_off_nadir, &
       AMD_P_out_of_bounds_nadir
  USE ErrorHandler, only: no_error !, error_programming
  USE L2B_Proc_Settings, only: scientific_debug
  USE screening_checks, only: CheckResultType, &
                              ThresholdCheck_IntAus, ThresholdCheck_IntAul
  USE EE_CFI_Datatypes, only: IntAus, IntAul
  USE L2B_AuxPar_DataStructure, only: L2B_AMD_Screening_Params_type
  USE Logging, only: logmsg, log_debug, log_info, log_progress, log_warn, &
       log_error, log_science_warn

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
                            AMD_iBRC, DSR_info, error_flag)
    !  #[
    type(AMD_InputScreeningType), intent(out) :: AMD_InputScreening
    TYPE(AMD_BRC_DataType), intent(in) :: AMD_profile
    TYPE(AMD_HDR_DataType), intent(in) :: AMD_Headers
    TYPE(L2B_AMD_Screening_Params_type), intent(in)  :: AMD_Screening_Params
    integer, intent(in)           :: AMD_iBRC
    integer, intent(in)           :: DSR_info(:)
    integer, intent(out)          :: error_flag

    ! NOTE: the optional DSR_info array contains:
    !       information useful for AMD screening
    !       and is filled in aeolus_l2bp_import_AMD_Headers
    !       in l2bp_module.F90
    !DSR_info(1)=Num_AMD_BRC ! max of the next 2
    !DSR_info(2)=Temp_Num_AMD_BRC_DS1 ! number of off-nadir profiles
    !DSR_info(3)=Temp_Num_AMD_BRC_DS2 ! number of nadir profiles
    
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
    integer :: num_offnadir_profiles
    integer :: num_nadir_profiles

    ! init
    num_offnadir_profiles = DSR_info(2)
    num_nadir_profiles    = DSR_info(3)
    
    if (associated(AMD_profile%Geoloc_ADS_off_nadir)) then
       AMD_InputScreening%profile_datetime = &
            AMD_profile%Geoloc_ADS_off_nadir%DateTime
    else
       if (associated(AMD_profile%Geoloc_ADS_nadir)) then
          AMD_InputScreening%profile_datetime = &
               AMD_profile%Geoloc_ADS_nadir%DateTime
       end if
    end if
    
    ! AMD screening defaults
    error_flag = no_error
    AMD_InputScreening%valid_profile    = .true.  ! start with assumption that profile is valid
    AMD_InputScreening%detected_problem = AMD_no_problem_detected
    call logmsg(log_progress, "Screening AMD")

    read( AMD_Headers%SPH%Num_of_Model_Layers, '(i10)' ) num_levs

    screening_type='AMD screening'

    ! Initialise temperature checks
    problem_detected_in_T_off_nadir = .false.
    problem_detected_in_T_nadir     = .false.
    !put thresholds into a comparable unit
    val_IntAus_lower_thr = 100_IntAus*INT(AMD_Screening_Params%L2B_AMD_T_min,IntAus)
    val_IntAus_upper_thr = 100_IntAus*INT(AMD_Screening_Params%L2B_AMD_T_max,IntAus)

    ! Initialise pressure checks
    problem_detected_in_P_off_nadir = .false.
    problem_detected_in_P_nadir     = .false.
    !Both threshold and stored array are in same unit (Pa)
    val_IntAul_lower_thr = INT(AMD_Screening_Params%L2B_AMD_P_min,IntAul)
    val_IntAul_upper_thr = INT(AMD_Screening_Params%L2B_AMD_P_max,IntAul)

    ! only proceed to check if there are off-nadir results for this profile number
    if ( AMD_iBRC .le. num_offnadir_profiles ) then
      ! loop over model levels
      do i=1, num_levs
  
        write( layer_str, '(i10)' ) i

        !  #[ screen: Temperature off-nadir
        !IntAus values for temperature, unit 0.01K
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
        !  #]
        !  #[ screen: Pressure off-nadir
        !IntAul values for pressure, unit Pa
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
        !  #]
      end do  ! loop over levels
    end if  ! check that this profile is filled

    ! only proceed to check if there are nadir results for this profile number
    if ( AMD_iBRC .le. num_nadir_profiles ) then
      ! loop over model levels
      do i=1, num_levs
        !  #[ screen: Temperature nadir
        !IntAus values for temperature, unit 0.01K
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

        !  #]
        !  #[ screen: Pressure nadir
        !IntAul values for pressure, unit Pa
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

        !  #]
      end do  ! loop over levels
    end if  ! check this profile is filled


    if (problem_detected_in_T_off_nadir) then
      AMD_InputScreening%valid_profile    = .false.
      AMD_InputScreening%detected_problem = AMD_T_out_of_bounds_off_nadir
      call logmsg(log_science_warn, 'AMD_InputScreening%detected_problem: '//&
           'AMD_T_out_of_bounds_off_nadir')
    endif

    if (problem_detected_in_P_off_nadir) then
      AMD_InputScreening%valid_profile    = .false.
      AMD_InputScreening%detected_problem = AMD_P_out_of_bounds_off_nadir
      call logmsg(log_science_warn, 'AMD_InputScreening%detected_problem: '//&
           'AMD_P_out_of_bounds_off_nadir')
    endif

    ! TODO: Given that only off-nadir profiles should be used in the L2Bp
    ! then it is wise to potentially overwrite the valid_profile result for 
    ! the off-nadir with the nadir result.  Should have seperate QC for nadir/off-nadir

    if (problem_detected_in_T_nadir) then
      AMD_InputScreening%valid_profile    = .false.
      AMD_InputScreening%detected_problem = AMD_T_out_of_bounds_nadir
      call logmsg(log_science_warn, 'AMD_InputScreening%detected_problem: '//&
           'AMD_T_out_of_bounds_nadir')
    endif

    if (problem_detected_in_P_nadir) then
      AMD_InputScreening%valid_profile    = .false.
      AMD_InputScreening%detected_problem = AMD_P_out_of_bounds_nadir
      call logmsg(log_science_warn, 'AMD_InputScreening%detected_problem: '//&
           'AMD_P_out_of_bounds_nadir')
    endif

  end subroutine Screen_AMD_Data
    !  #]
  !-----------------------------
end module screening_amd_data
