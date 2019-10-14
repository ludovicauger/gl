module modctlvec_llist_mod
use iso_c_binding
use pm_linked_list_mod
use jb_control_vectors_mod
implicit none
save

type(pm_linked_list) :: modctlvec_list

private
public :: get_modctlvec,modctlvec_list
! ------------------------------------------------------------------------------
contains

function  get_modctlvec(c_self)
integer(kind=c_int), intent(in) :: c_self
type(jb_control_vector),pointer ::  get_modctlvec
class(*),pointer :: this=>null()

call modctlvec_list%get(c_self,this)
select type(self => this)
type is (jb_control_vector)
  get_modctlvec=>self
class default
  call abor1('get_modctlvec : unexpected type ')
end select

end function get_modctlvec



end module modctlvec_llist_mod
