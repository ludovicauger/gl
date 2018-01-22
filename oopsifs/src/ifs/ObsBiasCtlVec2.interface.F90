module obsbias_tcv_ctlvec_interface_mod
use iso_c_binding
use pm_linked_list_mod
use parkind1, only : jpim, jprb
use tovscv_mod
use yomlun   , only : nulout, nulerr
implicit none
save

type(pm_linked_list) :: tcv_ctlvec_list

private
public :: get_tcv_ctlvec


! ------------------------------------------------------------------------------
contains
! ------------------------------------------------------------------------------

! ------------------------------------------------------------------------------
!> Interfaces to be called from C++ for Fortran handling of model _tcv_ctlvec
! ------------------------------------------------------------------------------

subroutine obsbias_tcv_ctlvec_create_c(c_self,c_bmat) bind(c,name='obsbias_tcv_ctlvec_create_f90')
use yomvar,only : lvarbc
implicit none
integer(kind=c_int), intent(inout) :: c_self
integer(kind=c_int), intent(in)    :: c_bmat

type(tovscv) :: template
class(tovscv),pointer  :: self
!type(tovscv_bgc), pointer :: bmat

call tcv_ctlvec_list%add(c_self,template)
self=>get_tcv_ctlvec(c_self)
call self%create_tovscv
call self%zero_tovscv

end subroutine obsbias_tcv_ctlvec_create_c

! ------------------------------------------------------------------------------


subroutine obsbias_tcv_ctlvec_delete_c(c_self) bind(c,name='obsbias_tcv_ctlvec_delete_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self

class(tovscv),pointer :: self

self=>get_tcv_ctlvec(c_self)

call self%deallocate_tovscv()
call  tcv_ctlvec_list%remove(c_self)
c_self = 0

end subroutine obsbias_tcv_ctlvec_delete_c

! ------------------------------------------------------------------------------

subroutine obsbias_tcv_ctlvec_zero_c(c_self) bind(c,name='obsbias_tcv_ctlvec_zero_f90')
implicit none
integer(kind=c_int), intent(in) :: c_self

class(tovscv),pointer :: self

self=>get_tcv_ctlvec(c_self)

call self%zero_tovscv()

end subroutine obsbias_tcv_ctlvec_zero_c

! ------------------------------------------------------------------------------

subroutine obsbias_tcv_ctlvec_random_c(c_self) bind(c,name='obsbias_tcv_ctlvec_random_f90')
implicit none
integer(kind=c_int), intent(in) :: c_self

class(tovscv),pointer :: self
integer(kind=jpim) :: jj

self=>get_tcv_ctlvec(c_self)

call abor1(' obsbias_tcv_ctlvec_random_c:not implemented')

end subroutine obsbias_tcv_ctlvec_random_c

! ------------------------------------------------------------------------------

subroutine obsbias_tcv_ctlvec_clone_c(c_self,c_rhs) bind(c,name='obsbias_tcv_ctlvec_clone_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self
integer(kind=c_int), intent(in) :: c_rhs

class(tovscv),pointer :: self
class(tovscv),pointer :: rhs
type(tovscv) :: template
integer(kind=jpim) :: ilen

rhs=>get_tcv_ctlvec(c_rhs)

call  tcv_ctlvec_list%add(c_self,template)
self=>get_tcv_ctlvec(c_self)

call self%create_tovscv
call self%zero_tovscv()


end subroutine obsbias_tcv_ctlvec_clone_c

! ------------------------------------------------------------------------------

subroutine obsbias_tcv_ctlvec_copy_c(c_self,c_rhs) bind(c,name='obsbias_tcv_ctlvec_copy_f90')
implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_rhs

class(tovscv),pointer :: self
class(tovscv),pointer :: rhs

self=>get_tcv_ctlvec(c_self)
rhs=>get_tcv_ctlvec(c_rhs)

call self%copy_tovscv(rhs)

end subroutine obsbias_tcv_ctlvec_copy_c

! ------------------------------------------------------------------------------

subroutine obsbias_tcv_ctlvec_self_add_c(c_self,c_rhs) bind(c,name='obsbias_tcv_ctlvec_self_add_f90')
implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_rhs

class(tovscv),pointer :: self
class(tovscv),pointer :: rhs

self=>get_tcv_ctlvec(c_self)
rhs=>get_tcv_ctlvec(c_rhs)

call self%add_tovscv(rhs)

end subroutine obsbias_tcv_ctlvec_self_add_c

! ------------------------------------------------------------------------------

subroutine obsbias_tcv_ctlvec_self_sub_c(c_self,c_rhs) bind(c,name='obsbias_tcv_ctlvec_self_sub_f90')
implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_rhs

class(tovscv),pointer :: self
class(tovscv),pointer :: rhs

self=>get_tcv_ctlvec(c_self)
rhs=>get_tcv_ctlvec(c_rhs)

call self%sub_tovscv(rhs)

end subroutine obsbias_tcv_ctlvec_self_sub_c

! ------------------------------------------------------------------------------

subroutine obsbias_tcv_ctlvec_self_mul_c(c_self,c_zz) bind(c,name='obsbias_tcv_ctlvec_self_mul_f90')
implicit none
integer(kind=c_int), intent(in) :: c_self
real(c_double), intent(in) :: c_zz

class(tovscv),pointer :: self
real(kind=jprb) :: zz

self=>get_tcv_ctlvec(c_self)
zz = c_zz

call self%mul_tovscv(zz)

end subroutine obsbias_tcv_ctlvec_self_mul_c

! ------------------------------------------------------------------------------

subroutine obsbias_tcv_ctlvec_axpy_c(c_self,c_zz,c_rhs) bind(c,name='obsbias_tcv_ctlvec_axpy_f90')
implicit none
integer(kind=c_int), intent(in) :: c_self
real(c_double), intent(in) :: c_zz
integer(kind=c_int), intent(in) :: c_rhs

class(tovscv),pointer :: self
class(tovscv),pointer :: rhs
real(kind=jprb) :: zz
integer(kind=jpim) :: jj

self=>get_tcv_ctlvec(c_self)
rhs=>get_tcv_ctlvec(c_rhs)
zz = c_zz

call self%axpy_tovscv(rhs,zz)

end subroutine obsbias_tcv_ctlvec_axpy_c

! ------------------------------------------------------------------------------

subroutine obsbias_tcv_ctlvec_dot_prod_c(c_ctv1,c_ctv2,c_prod) bind(c,name='obsbias_tcv_ctlvec_dot_prod_f90')
use error_covariance_3d_mod, only : error_covariance_3d
implicit none
integer(kind=c_int), intent(in)  :: c_ctv1
integer(kind=c_int), intent(in)  :: c_ctv2
real(c_double)     , intent(out) :: c_prod

real(kind=jprb) :: zz
class(tovscv),pointer :: ctv1
class(tovscv),pointer :: ctv2

ctv1=>get_tcv_ctlvec(c_ctv1)
ctv2=>get_tcv_ctlvec(c_ctv2)

call ctv1%dotprod_tovscv(ctv2,zz)
c_prod = zz
write(nulout,*)  ' obsbias_tcv_ctlvec_dot_prod_c ',  zz,c_prod
end subroutine obsbias_tcv_ctlvec_dot_prod_c

! ------------------------------------------------------------------------------

subroutine obsbias_tcv_ctlvec_schur_prod_c(c_self,c_rhs) bind(c,name='obsbias_tcv_ctlvec_schur_prod_f90')
implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_rhs

class(tovscv),pointer :: self
class(tovscv),pointer :: rhs


self=>get_tcv_ctlvec(c_self)
rhs=>get_tcv_ctlvec(c_rhs)

call abor1(' obsbias_tcv_ctlvec_shur_prod_c:not implemented')

end subroutine obsbias_tcv_ctlvec_schur_prod_c

! ------------------------------------------------------------------------------



! ------------------------------------------------------------------------------
function  get_tcv_ctlvec(c_self)
integer(kind=c_int), intent(in) :: c_self
type(tovscv),pointer ::  get_tcv_ctlvec
class(*),pointer :: this=>null()

call tcv_ctlvec_list%get(c_self,this)
select type(self => this)
type is (tovscv)
  get_tcv_ctlvec=>self
class default
  call abor1('get_tcv_ctlvec : unexpected type ')
end select

end function get_tcv_ctlvec

end module obsbias_tcv_ctlvec_interface_mod
