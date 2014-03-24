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

!> Interfaces to be called from C++ for Fortran handling of IFS variables

! ------------------------------------------------------------------------------

subroutine ifs_variables_create_c(c_self, c_config) bind(c,name='ifs_variables_create_f90')
use iso_c_binding
use variables_mod
implicit none
type(c_ptr), intent(inout) :: c_self
type(c_ptr), intent(inout) :: c_config
type(variables), pointer   :: self

allocate(self)
call variables_create(self)
c_self=c_loc(self)
write(0,'(''ifs_variables_create_f90: created c_self='',Z20)') loc(self)

end subroutine ifs_variables_create_c

! ------------------------------------------------------------------------------

subroutine ifs_variables_clone_c(c_self, c_other) bind(c,name='ifs_variables_clone_f90')
use iso_c_binding
use variables_mod
use ostats_mod, only : ostats
implicit none
type(c_ptr), intent(inout) :: c_self
type(c_ptr), intent(inout) :: c_other
type(variables), pointer   :: self
type(variables), pointer   :: other

call ostats(73,0,CC='ifs_variables_clone_c')
call c_f_pointer(c_self,self)
allocate(other)
call variables_clone(self,other)
c_other=c_loc(other)
call ostats(73,1)

end subroutine ifs_variables_clone_c

! ------------------------------------------------------------------------------

subroutine ifs_variables_delete_c(c_self) bind(c,name='ifs_variables_delete_f90')
use iso_c_binding
use variables_mod
use ostats_mod, only : ostats
implicit none
type(c_ptr), intent(inout) :: c_self
type(variables), pointer   :: self

call ostats(74,0,CC='ifs_variables_delete_c')
call c_f_pointer(c_self,self)
call variables_delete(self)
write(0,*) 'WARNING - COMMENTED-OUT DEALLOCATE IN variables_interface.F90'
!deallocate(self)
c_self = c_null_ptr
call ostats(74,1)

end subroutine ifs_variables_delete_c

! ------------------------------------------------------------------------------
