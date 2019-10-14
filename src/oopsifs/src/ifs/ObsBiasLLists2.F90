module obsbias_tcvllists
! Contains linked lists and access methods for obsbias2 (state, increment and covariance)
! obsbias2 maps onto TOVCV in IFS (and ObsAux in OOPS)
use iso_c_binding
use parkind1, only : jpim, jprb
use pm_linked_list_mod
use tovscv_mod
use tovscv_bgc_mod
implicit none
save

private

type(pm_linked_list) :: obsbias_tcv_list
type(pm_linked_list) :: obsbias_tcv_increment_list
type(pm_linked_list) :: obsbias_tcv_covariance_list
public :: get_obsbias_tcv,get_obsbias_tcv_increment,get_obsbias_tcv_covariance,&
 & obsbias_tcv_list,obsbias_tcv_increment_list,obsbias_tcv_covariance_list

contains
! ------------------------------------------------------------------------------
function  get_obsbias_tcv(c_self)
integer(kind=c_int), intent(in) :: c_self
type(tovscv),pointer ::  get_obsbias_tcv
class(*),pointer :: this=>null()

call obsbias_tcv_list%get(c_self,this)
select type(self => this)
type is (tovscv)
  get_obsbias_tcv=>self
class default
  call abor1('get_obsbias_tcv : unexpected type ')
end select
end function get_obsbias_tcv
! ------------------------------------------------------------------------------

function  get_obsbias_tcv_increment(c_self)
integer(kind=c_int), intent(in) :: c_self
type(tovscv),pointer ::  get_obsbias_tcv_increment
class(*),pointer :: this=>null()

call obsbias_tcv_increment_list%get(c_self,this)
select type(self => this)
type is (tovscv)
  get_obsbias_tcv_increment=>self
class default
  call abor1('get_obsbias_tcv_increment : unexpected type ')
end select

end function get_obsbias_tcv_increment
! ------------------------------------------------------------------------------
function  get_obsbias_tcv_covariance(c_self)
integer(kind=c_int), intent(in) :: c_self
type(tovscv_bgc),pointer ::  get_obsbias_tcv_covariance
class(*),pointer :: this=>null()

call obsbias_tcv_covariance_list%get(c_self,this)
select type(self => this)
type is (tovscv_bgc)
  get_obsbias_tcv_covariance=>self
class default
  call abor1('get_obsbias_tcv_covariance : unexpected type ')
end select

end function get_obsbias_tcv_covariance
! ------------------------------------------------------------------------------

end module obsbias_tcvllists
