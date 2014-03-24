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

!> Interfaces to be called from C++ for Fortran handling of IFS locations

! ------------------------------------------------------------------------------

subroutine ifs_locations_delete_c(c_self) bind(c,name='ifs_locations_delete_f90')
use iso_c_binding
use locations_mod
use ostats_mod, only : ostats
implicit none
type(c_ptr), intent(inout) :: c_self
type(locations), pointer   :: self

call ostats(62,0,CC='ifs_locations_delete_c')
call c_f_pointer(c_self,self)
call locations_delete(self)
write(0,*) 'WARNING - COMMENTED-OUT DEALLOCATE IN locations_interface.F90'
!deallocate(self)
c_self = c_null_ptr
call ostats(62,1)

end subroutine ifs_locations_delete_c

! ------------------------------------------------------------------------------

subroutine ifs_locations_nobs_c(c_self,c_nobs) bind(c,name='ifs_locations_nobs_f90')
use iso_c_binding
use locations_mod
use parkind1, only : jpim
use ostats_mod, only : ostats
implicit none
type(c_ptr), intent(in)     :: c_self
integer(c_int), intent(out) :: c_nobs
type(locations), pointer   :: self
integer(kind=jpim) :: iobs

call ostats(63,0,CC='ifs_locations_nobs_c')
call c_f_pointer(c_self,self)
call locations_nobs(self,iobs)
c_nobs=iobs
call ostats(63,1)

end subroutine ifs_locations_nobs_c

! ------------------------------------------------------------------------------
