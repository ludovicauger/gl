
!> Interface to call IFS_INIT from C++

! This is only temporary to get going.
! ************************************
! **** IFS_INIT should NOT EXIST *****
! ************************************

! ------------------------------------------------------------------------------

subroutine ifs_init_c(c_conf) bind(c,name='ifs_init_f90')
use iso_c_binding
use fckit_configuration_module
implicit none
type(c_ptr), intent(in) :: c_conf
character(len=:),allocatable :: expv
type(fckit_configuration) :: yconfig

yconfig = fckit_configuration(c_conf)

if(.not.yconfig%get("expver",expv)) call abor1('ifs_init_c : expver missing from configuration')

CALL IFS_INIT(expv)

end subroutine ifs_init_c

! ------------------------------------------------------------------------------
