module odb_list_mod
use iso_c_binding
use pm_linked_list_mod
use obs_space_mod
implicit none
save

type(pm_linked_list) :: odb_list

private
public :: get_odb,odb_list

contains
! ------------------------------------------------------------------------------
function  get_odb(c_self)
integer(kind=c_int), intent(in) :: c_self
type(obs_space),pointer ::  get_odb
class(*),pointer :: this=>null()

call odb_list%get(c_self,this)
select type(self => this)
type is (obs_space)
  get_odb=>self
class default
  call abor1('get_odb : unexpected type ')
end select

end function get_odb
! ------------------------------------------------------------------------------
end module odb_list_mod
