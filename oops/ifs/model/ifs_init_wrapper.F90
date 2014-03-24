!
! Copyright 2011 ECMWF
! 
! This software was developed at ECMWF for evaluation
! and may be used for academic and research purposes only.
! The software is provided as is without any warranty.
! 
! This software can be used, copied and modified but not
! redistributed or sold. This notice must be reproduced
! on each copy made.
!

!> Interface to call IFS_INIT from C++

! This is only temporary to get going.
! ************************************
! **** IFS_INIT should NOT EXIST *****
! ************************************

! ------------------------------------------------------------------------------

subroutine ifs_init_c(c_conf) bind(c,name='ifs_init_f90')
use iso_c_binding
use c_config_mod
use ostats_mod, only : ostats
implicit none
type(c_ptr), intent(in) :: c_conf
character(len=4) :: expv

call ostats(61,0,CC='ifs_init_c')

expv = c_config_get_data(c_conf, len(expv), "expver");

CALL IFS_INIT(expv)

call ostats(61,1)

return
end subroutine ifs_init_c

! ------------------------------------------------------------------------------
