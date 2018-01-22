module localization_interface_mod
use iso_c_binding
use localization_mod
use pm_linked_list_mod
implicit none
save

!> Interfaces to be called from C++ for Fortran handling localizations
type(pm_linked_list) :: localization_list

private
public :: get_localization
contains
! ------------------------------------------------------------------------------

subroutine localization_setup_c(c_self, c_conf, c_geom) &
         & bind(c,name='ifs_localization_setup_f90')
use geometry_mod
use geometry_interface_mod

implicit none
integer(kind=c_int), intent(inout) :: c_self
type(c_ptr), intent(in)            :: c_conf  !< Configuration
integer(kind=c_int), intent(in)    :: c_geom  !< Geometry

type(localization) :: template
type(localization), pointer :: self
type(geometry),  pointer :: geom

geom=>get_geometry(c_geom)
call localization_list%add(c_self,template)
self=>get_localization(c_self)

call create_localization(self, geom)

end subroutine localization_setup_c

! ------------------------------------------------------------------------------

subroutine localization_delete_c(c_self) bind(c,name='ifs_localization_delete_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self
type(localization), pointer :: self

self=>get_localization(c_self)

call delete_localization(self)
call localization_list%remove(c_self)
c_self = 0

end subroutine localization_delete_c

! ------------------------------------------------------------------------------

subroutine localization_mult_c(c_self, c_dx) bind(c,name='ifs_localization_mult_f90')
use fields_mod
use fields_list_mod

implicit none
integer(kind=c_int), intent(inout) :: c_self
integer(kind=c_int), intent(in)    :: c_dx

type(localization), pointer :: self
class(*),pointer :: this_dx=>null()

self=>get_localization(c_self)
call fields_list%get(c_dx, this_dx)

select type(dx => this_dx)
type is (fields)
  call localize(self, dx)
class default
  call abor1('localization_mult_c : unexpected type ')
end select

end subroutine localization_mult_c
! ------------------------------------------------------------------------------
function  get_localization(c_self)
integer(kind=c_int), intent(in) :: c_self
type(localization),pointer ::  get_localization
class(*),pointer :: this=>null()

call localization_list%get(c_self,this)
select type(self => this)
type is (localization)
  get_localization=>self
class default
  call abor1('get_localization : unexpected type ')
end select

end function get_localization

! ------------------------------------------------------------------------------
end module localization_interface_mod
