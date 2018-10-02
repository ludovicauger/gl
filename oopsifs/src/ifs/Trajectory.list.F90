module trajectory_list_mod
use iso_c_binding
use pm_linked_list_mod
implicit none
save

type(pm_linked_list) :: traj_list

private
public :: traj_list,get_traj

! ------------------------------------------------------------------------------
contains
! ------------------------------------------------------------------------------

function  get_traj(c_self)
use yomtraj_oops
integer(kind=c_int), intent(in) :: c_self
type(traj_type_oops),pointer ::  get_traj
class(*),pointer :: this=>null()

call traj_list%get(c_self,this)
select type(self => this)
type is (traj_type_oops)
  get_traj=>self
class default
  call abor1('get_traj : unexpected type ')
end select

end function get_traj

end module trajectory_list_mod
