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
  !
  !  #]
  !  #[ Modules used:
  USE ParKind1, only:    ! For compatability with ECMWF-IFS build.
  !USE screening_checks, only: CheckResultType, &
  !                            ThresholdCheck_IntAl, ThresholdCheck_FAdoxy
  USE AMD_DataStructure, only: AMD_BRC_DataType
  USE Working_DataStructure, only: AMD_InputScreeningType, &
       AMD_no_problem_detected
  USE ErrorHandler, only: no_error !, error_programming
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
  subroutine Screen_AMD_Data(AMD_profile, AMD_InputScreening, error_flag)
    !  #[
    type(AMD_InputScreeningType), intent(out) :: AMD_InputScreening
    TYPE(AMD_BRC_DataType), intent(in) :: AMD_profile
    integer, intent(out) :: error_flag

    ! Dummy AMD screening (not yet implemented)
    error_flag = no_error
    AMD_InputScreening%valid_profile    = .true.
    AMD_InputScreening%detected_problem = AMD_no_problem_detected
    print *,"TEST: screening AMD"

  end subroutine Screen_AMD_Data
    !  #]
  !-----------------------------
end module screening_amd_data
