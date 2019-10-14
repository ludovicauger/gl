module allobstlad_interface_mod
!> Interfaces to be called from C++ for Fortran handling of
!> observation operator trajectories.
use iso_c_binding
use allobs_oper_mod
use obs_space_mod
use allobs_interface_mod
!use odb_list_mod
implicit none

private
 ! NOTE Linked list of objects is shared with allobs, 

contains
! ------------------------------------------------------------------------------

subroutine obs_equiv_tl_c(c_self,c_odb,c_gom,c_ovec,c_bias,c_gom5,c_tcv,c_tcv5) bind(c,name='allobs_equiv_tl_f90')

use obsvec_mod
use varbc_class , only : class_varbc
use yomlun      , only : nulout
use gom_list_mod, only : get_gom
use supergom_class
use obsbiasllists,only : get_obsbias_increment
use obsbias_tcvllists,only : get_obsbias_tcv,get_obsbias_tcv_increment
use obsvec_interface_mod
use tovscv_mod

implicit none

integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_odb
integer(kind=c_int), intent(in) :: c_gom
integer(kind=c_int), intent(in) :: c_ovec
integer(kind=c_int), intent(in) :: c_bias
integer(kind=c_int), intent(in) :: c_gom5
integer(kind=c_int), intent(in) :: c_tcv
integer(kind=c_int), intent(in) :: c_tcv5

type(allobs_oper), pointer :: self
type(type_obsvec), pointer :: ovec
class(class_supergom), pointer :: ygom
class(class_supergom), pointer :: ygom5
type(class_varbc), pointer :: bias
type(tovscv),      pointer :: ytcv
type(tovscv),      pointer :: ytcv5

self=>get_allobs(c_self)
!odb=>get_odb(c_odb)
ygom=>get_gom(c_gom)
ovec=>get_obsvector(c_ovec)
bias=>get_obsbias_increment(c_bias)
ytcv=>get_obsbias_tcv_increment(c_tcv)
ytcv5=>get_obsbias_tcv(c_tcv5)

ygom5=>get_gom(c_gom5)
!!call models_list%get(c_model,model_obj)

write(nulout,*)'OBS_EQUIV_TL gom in'
call ygom%print_rms()
write(nulout,*)'OBS_EQUIV_TL gom5'
call ygom5%print_rms()

call obs_equiv_tl(self,ovec,bias,ygom,ygom5,ytcv,ytcv5)

call printinfo(ovec, 'OBS_EQUIV_TL out')

end subroutine obs_equiv_tl_c

! ------------------------------------------------------------------------------

subroutine obs_equiv_ad_c(c_self,c_odb,c_gom,c_ovec,c_bias,c_gom5,c_tcv,c_tcv5) bind(c,name='allobs_equiv_ad_f90')

use iso_c_binding
use allobs_oper_mod
use obsvec_mod
use varbc_class, only : class_varbc
use yommp0   , only : myproc
use yomlun   , only : nulout
use supergom_class
use gom_list_mod, only : get_gom
use obsbiasllists,only : get_obsbias_increment
use obsbias_tcvllists,only : get_obsbias_tcv,get_obsbias_tcv_increment
use obsvec_interface_mod
use tovscv_mod

implicit none

integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_odb
integer(kind=c_int), intent(in) :: c_gom
integer(kind=c_int), intent(in) :: c_ovec
integer(kind=c_int), intent(in) :: c_bias
integer(kind=c_int), intent(in) :: c_gom5
integer(kind=c_int), intent(in) :: c_tcv
integer(kind=c_int), intent(in) :: c_tcv5


type(allobs_oper), pointer :: self
type(type_obsvec), pointer :: ovec
class(class_supergom), pointer :: ygom
class(class_supergom), pointer :: ygom5
type(class_varbc), pointer :: bias
type(tovscv),      pointer :: ytcv
type(tovscv),      pointer :: ytcv5

self=>get_allobs(c_self)
!odb=>get_odb(c_odb)
ygom=>get_gom(c_gom)
ovec=>get_obsvector(c_ovec)
bias=>get_obsbias_increment(c_bias)
ygom5=>get_gom(c_gom5)
ytcv=>get_obsbias_tcv_increment(c_tcv)
ytcv5=>get_obsbias_tcv(c_tcv5)

write(nulout,*)'OBS_EQUIV_AD gom 5'
call ygom5%print_rms()

call printinfo(ovec, 'OBS_EQUIV_AD in')

call obs_equiv_ad(self,ovec,bias,ygom,ygom5,ytcv,ytcv5)

write(nulout,*)'OBS_EQUIV_AD gom out'
call ygom%print_rms()

end subroutine obs_equiv_ad_c

! ------------------------------------------------------------------------------
end module allobstlad_interface_mod
