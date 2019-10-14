module obsbiasllists
! Contains linked lists and access methods for obsbias (state, increment and covariance)
! obsbias maps onto VARBC in IFS (and ObsAux in OOPS)
use iso_c_binding
use parkind1, only : jpim, jprb
use pm_linked_list_mod
use varbc_class 
implicit none
save

private

type(pm_linked_list) :: obsbias_list
type(pm_linked_list) :: obsbias_increment_list
type(pm_linked_list) :: obsbias_covariance_list
public :: get_obsbias,get_obsbias_increment,get_obsbias_covariance,&
 & obsbias_list,obsbias_increment_list,obsbias_covariance_list

contains
! ------------------------------------------------------------------------------
function  get_obsbias(c_self)
integer(kind=c_int), intent(in) :: c_self
type(class_varbc),pointer ::  get_obsbias
class(*),pointer :: this=>null()

call obsbias_list%get(c_self,this)
select type(self => this)
type is (class_varbc)
  get_obsbias=>self
class default
  call abor1('get_obsbias : unexpected type ')
end select
end function get_obsbias
! ------------------------------------------------------------------------------

function  get_obsbias_increment(c_self)
integer(kind=c_int), intent(in) :: c_self
type(class_varbc),pointer ::  get_obsbias_increment
class(*),pointer :: this=>null()

call obsbias_increment_list%get(c_self,this)
select type(self => this)
type is (class_varbc)
  get_obsbias_increment=>self
class default
  call abor1('get_obsbias_increment : unexpected type ')
end select

end function get_obsbias_increment
! ------------------------------------------------------------------------------
function  get_obsbias_covariance(c_self)
integer(kind=c_int), intent(in) :: c_self
type(class_varbc),pointer ::  get_obsbias_covariance
class(*),pointer :: this=>null()

call obsbias_covariance_list%get(c_self,this)
select type(self => this)
type is (class_varbc)
  get_obsbias_covariance=>self
class default
  call abor1('get_obsbias_covariance : unexpected type ')
end select

end function get_obsbias_covariance
! ------------------------------------------------------------------------------

end module ObsBiasLLists
