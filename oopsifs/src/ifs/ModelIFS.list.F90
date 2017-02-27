module model_list_mod

use model_mod

#define LISTED_TYPE model

!> Linked list interface - defines registry_t type
#include "linkedList.intf.F90"

!> Global registry
type(registry_t) :: models_list

private
public :: models_list

! ------------------------------------------------------------------------------
contains
! ------------------------------------------------------------------------------

!> Linked list implementation
#include "linkedList.F90"

end module model_list_mod
