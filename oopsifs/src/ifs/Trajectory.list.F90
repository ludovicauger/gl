module trajectory_list_mod

use yomtraj_oops

#define LISTED_TYPE TRAJ_TYPE_oops

!> Linked list interface - defines registry_t type
#include "linkedList.intf.F90"

!> Global registry
type(registry_t) :: traj_list

private
public :: traj_list

! ------------------------------------------------------------------------------
contains
! ------------------------------------------------------------------------------

!> Linked list implementation
#include "linkedList.F90"

end module trajectory_list_mod
