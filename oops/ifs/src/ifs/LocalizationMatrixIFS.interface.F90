
!> Interfaces to be called from C++ for Fortran handling of model fields

! ------------------------------------------------------------------------------

subroutine localization_setup_c(c_self, c_conf, c_geom) &
         & bind(c,name='ifs_localization_setup_f90')
use iso_c_binding
use localization_mod
use geometry_mod

implicit none
type(c_ptr), intent(inout) :: c_self
type(c_ptr), intent(in)    :: c_conf  !< Configuration
type(c_ptr), intent(in)    :: c_geom  !< Geometry

type(localization), pointer :: self
type(geometry),  pointer :: geom

call c_f_pointer(c_geom,geom)
allocate(self)

!call create_localization(self, geom, c_conf)
call create_localization(self, geom)

c_self = c_loc(self)

return
end subroutine localization_setup_c

! ------------------------------------------------------------------------------

subroutine localization_delete_c(c_self) bind(c,name='ifs_localization_delete_f90')
use iso_c_binding
use localization_mod

implicit none
type(c_ptr), intent(inout) :: c_self
type(localization), pointer :: self

call c_f_pointer(c_self, self)

call delete_localization(self)

deallocate(self)
c_self = c_null_ptr

return
end subroutine localization_delete_c

! ------------------------------------------------------------------------------

subroutine localization_mult_c(c_self, c_dx) bind(c,name='ifs_localization_mult_f90')
use iso_c_binding
use localization_mod
use fields_mod
use fields_list_mod
use pm_linked_list_mod

implicit none
type(c_ptr), intent(in)    :: c_self
integer(kind=c_int), intent(in) :: c_dx
type(localization), pointer :: self
class(*),pointer :: this_dx=>null()

call c_f_pointer(c_self, self)
call fields_list%get(c_dx, this_dx)

select type(dx => this_dx)
type is (fields)
  call localize(self, dx)
class default
  call abor1('localization_mult_c : unexpected type ')
end select

end subroutine localization_mult_c

! ------------------------------------------------------------------------------
