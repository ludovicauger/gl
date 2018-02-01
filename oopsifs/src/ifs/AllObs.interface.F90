module allobs_interface_mod
use iso_c_binding
use allobs_oper_mod
use obs_space_mod
use pm_linked_list_mod
use odb_list_mod
implicit none
save

type(pm_linked_list) :: allobs_list

private
public :: get_allobs


! ------------------------------------------------------------------------------
contains
! ------------------------------------------------------------------------------

subroutine obs_oper_setup_c(c_self,c_odb) bind(c,name='obs_oper_setup_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self
integer(kind=c_int), intent(in)    :: c_odb

type(allobs_oper) :: template
type(allobs_oper), pointer :: self
type(obs_space), pointer :: odb

odb=>get_odb(c_odb)
call allobs_list%add(c_self,template)
self=>get_allobs(c_self)
call obs_oper_setup(self, odb)

end subroutine obs_oper_setup_c

! ------------------------------------------------------------------------------

subroutine obs_oper_delete_c(c_self) bind(c,name='obs_oper_delete_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self
type(allobs_oper), pointer :: self

self=>get_allobs(c_self)
call obs_oper_delete(self)
call allobs_list%remove(c_self)
c_self = 0

end subroutine obs_oper_delete_c

! ------------------------------------------------------------------------------

subroutine obs_equiv_c(c_self,c_odb,c_gom,c_ovec,c_bias,c_tcv) bind(c,name='allobs_equiv_f90')

use obsvec_mod
use supergom_class
use model_list_mod
use obsvec_interface_mod
use varbc_class  , only : class_varbc
use gom_list_mod , only : get_gom
use yomlun       , only : nulout
use obsbiasllists, only : get_obsbias
use obsbias_tcvllists,only : get_obsbias_tcv
use tovscv_mod
implicit none

integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_odb
integer(kind=c_int), intent(in) :: c_gom
integer(kind=c_int), intent(in) :: c_ovec
integer(kind=c_int), intent(in) :: c_bias
integer(kind=c_int), intent(in) :: c_tcv

type(allobs_oper),     pointer :: self
class(class_supergom), pointer :: ygom
type(type_obsvec),     pointer :: ovec
type(class_varbc),     pointer :: bias
type(tovscv),          pointer :: ytcv

self=>get_allobs(c_self)
!odb=>get_odb(c_odb)
ygom=>get_gom(c_gom)
ovec=>get_obsvector(c_ovec)
bias=>get_obsbias(c_bias)
ytcv=>get_obsbias_tcv(c_tcv)

write(nulout,*)'OBS_EQUIV gom in'
call ygom%print_rms()

call obs_equiv(self,ovec,bias,ygom,ytcv)

call printinfo(ovec, 'OBS_EQUIV out')

end subroutine obs_equiv_c

! ------------------------------------------------------------------------------

subroutine obs_seterror_c(c_self,c_odb,c_conf) bind(c,name='allobs_seterror_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self
integer(kind=c_int), intent(in)    :: c_odb
type(c_ptr)        , intent(in)    :: c_conf

type(allobs_oper),     pointer :: self

self=>get_allobs(c_self)
call abor1_ftn("obs_seterror_c not implemented")
end subroutine obs_seterror_c

! ------------------------------------------------------------------------------
function  get_allobs(c_self)
implicit none
integer(kind=c_int), intent(in) :: c_self
type(allobs_oper),pointer :: get_allobs
class(*)         ,pointer :: this=>null()

call allobs_list%get(c_self,this)
select type(self => this)
type is (allobs_oper)
  get_allobs=>self
class default
  call abor1('get_allobs : unexpected type ')
end select

end function get_allobs

! ------------------------------------------------------------------------------
end module allobs_interface_mod
