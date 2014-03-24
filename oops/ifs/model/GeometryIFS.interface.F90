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

! ------------------------------------------------------------------------------

subroutine ifs_geo_setup_c(c_self,c_config) bind(c,name='ifs_geo_setup_f90')
use iso_c_binding
use geometry_mod
use ostats_mod, only : ostats
implicit none
type(c_ptr), intent(inout) :: c_self
type(c_ptr), intent(in)    :: c_config !< XML configuration
type(geometry), pointer :: self
type(geometry), pointer, save :: TheGeometry => null()

if (.not.associated(TheGeometry)) then
  call ostats(21,0,CC='ifs_geo_setup_c')
  allocate(TheGeometry)
  call ostats(21,1)
  call geo_setup(TheGeometry)
endif
self => TheGeometry ! Erm...
c_self = c_loc(self)

end subroutine ifs_geo_setup_c

! ------------------------------------------------------------------------------

subroutine ifs_geo_delete_c(c_self) bind(c,name='ifs_geo_delete_f90')
use iso_c_binding
use geometry_mod
use ostats_mod, only : ostats
implicit none
type(c_ptr), intent(inout) :: c_self
type(geometry), pointer :: self

call ostats(23,0,CC='ifs_geo_delete_c')
call c_f_pointer(c_self,self)
call geo_delete(self)
write(0,*) 'WARNING - COMMENTED-OUT DEALLOCATE IN geometry_interface.F90'
!deallocate(self)
c_self = c_null_ptr
call ostats(23,1)

end subroutine ifs_geo_delete_c

! ------------------------------------------------------------------------------
