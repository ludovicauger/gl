module fields_list_mod
use pm_linked_list_mod
implicit none
save


!> Global registry
type(pm_linked_list) :: fields_list

private
public :: fields_list


end module fields_list_mod
