module locs_list_mod

use locations_mod

#define LISTED_TYPE locations

!> Linked list interface - defines registry_t type
#include "linkedList.intf.F90"

!> Global registry
type(registry_t) :: locs_list

public

! ------------------------------------------------------------------------------
contains
! ------------------------------------------------------------------------------

!> Linked list implementation
#include "linkedList.F90"

!> Interfaces to be called from C++ for Fortran handling of IFS locations

! ------------------------------------------------------------------------------

subroutine ifs_obs_locations_c(c_self, c_odb, c_t1, c_t2) bind(c,name='ifs_obs_locations_f90')
use iso_c_binding
use parkind1, only : jpim
use locations_mod
use obs_space_mod

implicit none
integer(kind=c_int), intent(inout) :: c_self
type(c_ptr), intent(in)    :: c_odb
integer(kind=c_int), intent(in) :: c_t1
integer(kind=c_int), intent(in) :: c_t2

class(locations), pointer :: self
type(obs_space), pointer :: odb
integer(kind=jpim) :: t1, t2

call locs_list%add(c_self)
call locs_list%get(c_self, self)

call c_f_pointer(c_odb,odb)
t1 = c_t1
t2 = c_t2

call self%create(odb, t1, t2)

end subroutine ifs_obs_locations_c

! ------------------------------------------------------------------------------

subroutine ifs_locations_delete_c(c_self) bind(c,name='ifs_locations_delete_f90')
use iso_c_binding
use locations_mod
implicit none
integer(kind=c_int), intent(inout) :: c_self
class(locations), pointer :: self

call locs_list%get(c_self, self)
CALL self%delete()
call locs_list%remove(c_self)

end subroutine ifs_locations_delete_c

! ------------------------------------------------------------------------------

subroutine ifs_locations_nobs_c(c_self,c_nobs) bind(c,name='ifs_locations_nobs_f90')
use iso_c_binding
use locations_mod
implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(out) :: c_nobs
class(locations), pointer   :: self

call locs_list%get(c_self, self)
c_nobs = self%nobs()

end subroutine ifs_locations_nobs_c

! ------------------------------------------------------------------------------

end module locs_list_mod
