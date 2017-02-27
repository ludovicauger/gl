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

!> Interfaces to be called from C++ for Fortran handling of
!> observation operator trajectories.

! ------------------------------------------------------------------------------

subroutine ifs_obstraj_create_c(c_self,c_fields) bind(c,name='ifs_obstraj_create_f90')
use iso_c_binding
use obstraj_mod
use ostats_mod, only : ostats
use fields_mod, only : fields
implicit none
type(c_ptr), intent(inout) :: c_self
type(c_ptr), intent(inout) :: c_fields
type(obstraj), pointer     :: self
type(fields), pointer      :: ydfields

call c_f_pointer(c_fields, ydfields)

call ostats(67,0,CC='ifs_obstraj_create_c')
allocate(self)
call obstraj_setup(ydfields%yrsurf,self)
c_self=c_loc(self)
call ostats(67,1)

end subroutine ifs_obstraj_create_c

! ------------------------------------------------------------------------------

subroutine ifs_obstraj_delete_c(c_self) bind(c,name='ifs_obstraj_delete_f90')
use iso_c_binding
use obstraj_mod
use ostats_mod, only : ostats
implicit none
type(c_ptr), intent(inout) :: c_self
type(obstraj), pointer     :: self

call ostats(68,0,CC='ifs_obstraj_delete_c')
call c_f_pointer(c_self,self)
call obstraj_delete(self)
write(0,*) 'WARNING - COMMENTED-OUT DEALLOCATE IN obstraj_interface.F90'
!deallocate(self)
c_self = c_null_ptr
call ostats(68,1)

end subroutine ifs_obstraj_delete_c

! ------------------------------------------------------------------------------
