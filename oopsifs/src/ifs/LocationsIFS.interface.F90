module locs_list_mod
use iso_c_binding
use locations_mod
use pm_linked_list_mod
implicit none
save

type(pm_linked_list) :: locs_list

private
public :: get_locs

! ------------------------------------------------------------------------------
contains
! ------------------------------------------------------------------------------


!> Interfaces to be called from C++ for Fortran handling of IFS locations

! ------------------------------------------------------------------------------

subroutine ifs_obs_locations_c(c_self, c_odb, c_t1, c_t2) bind(c,name='ifs_obs_locations_f90')
use parkind1, only : jpim
use obs_space_mod
use odb_list_mod

implicit none
integer(kind=c_int), intent(inout) :: c_self
integer(kind=c_int), intent(in)    :: c_odb
integer(kind=c_int), intent(in) :: c_t1
integer(kind=c_int), intent(in) :: c_t2

class(locations), pointer :: self
type(locations) :: template
type(obs_space), pointer :: odb
integer(kind=jpim) :: t1, t2

call locs_list%add(c_self,template)
self=>get_locs(c_self)
odb=>get_odb(c_odb)
t1 = c_t1
t2 = c_t2

call self%create(odb, t1, t2)

end subroutine ifs_obs_locations_c

! ------------------------------------------------------------------------------

subroutine ifs_locations_delete_c(c_self) bind(c,name='ifs_locations_delete_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self
class(locations), pointer :: self

self=>get_locs(c_self)
CALL self%delete()
call locs_list%remove(c_self)
c_self = 0

end subroutine ifs_locations_delete_c

! ------------------------------------------------------------------------------

subroutine ifs_locations_nobs_c(c_self,c_nobs) bind(c,name='ifs_locations_nobs_f90')
implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(out) :: c_nobs
class(locations), pointer   :: self

self=>get_locs(c_self)
c_nobs = self%nobs()

end subroutine ifs_locations_nobs_c
! ------------------------------------------------------------------------------

function  get_locs(c_self)
integer(kind=c_int), intent(in) :: c_self
type(locations),pointer ::  get_locs
class(*),pointer :: this=>null()

call locs_list%get(c_self,this)
select type(self => this)
type is (locations)
  get_locs=>self
class default
  call abor1('get_locs : unexpected type ')
end select

end function get_locs
! ------------------------------------------------------------------------------

end module locs_list_mod
