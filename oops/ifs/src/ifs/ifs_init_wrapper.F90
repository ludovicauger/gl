
!> Interface to call IFS_INIT from C++

! This is only temporary to get going.
! ************************************
! **** IFS_INIT should NOT EXIST *****
! ************************************

! ------------------------------------------------------------------------------

subroutine ifs_init_c(c_conf) bind(c,name='ifs_init_f90')
use iso_c_binding
use config_mod
implicit none
type(c_ptr), intent(in) :: c_conf
character(len=4) :: expv

expv = config_get_string(c_conf, len(expv), "expver");

CALL IFS_INIT(expv)

return
end subroutine ifs_init_c

! ------------------------------------------------------------------------------
