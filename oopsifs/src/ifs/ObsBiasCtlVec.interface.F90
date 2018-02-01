module obsbiasctlvec_interface_mod
use iso_c_binding
use pm_linked_list_mod
use parkind1, only : jpim, jprb
use varbc_ctlvec_mod
implicit none
type(pm_linked_list) :: obsbiasctlvec_list
private
public :: get_obsbiasctlvec


! ------------------------------------------------------------------------------
contains
! ------------------------------------------------------------------------------

! ------------------------------------------------------------------------------
!> Interfaces to be called from C++ for Fortran handling of model obsbiasctlvec
! ------------------------------------------------------------------------------

subroutine ifs_obsbiasctlvec_create_c(c_self,c_bmat) bind(c,name='ifs_obsbiasctlvec_create_f90')
use varbc_class,only : class_varbc
use obsbiasllists,only : get_obsbias_covariance
use yomvar,only : lvarbc
implicit none
integer(kind=c_int), intent(inout) :: c_self
integer(kind=c_int), intent(in)    :: c_bmat

integer(kind=c_int) :: kparam ! should be passed to ObsBiasIncrement?
type(varbc_ctlvec) :: template
class(varbc_ctlvec),pointer  :: self
type(class_varbc), pointer :: bmat
integer(kind=jpim) :: ilen

call obsbiasctlvec_list%add(c_self,template)
self=>get_obsbiasctlvec(c_self)
if(lvarbc) then
  bmat=>get_obsbias_covariance(c_bmat)
  ilen = bmat%nobparam
  call self%setup_varbc_ctlvec(ilen)
endif

end subroutine ifs_obsbiasctlvec_create_c

! ------------------------------------------------------------------------------


subroutine ifs_obsbiasctlvec_delete_c(c_self) bind(c,name='ifs_obsbiasctlvec_delete_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self

class(varbc_ctlvec),pointer :: self

self=>get_obsbiasctlvec(c_self)

if(self%nobparam > 0) call self%deallocate_varbc_ctlvec()
call obsbiasctlvec_list%remove(c_self)
c_self = 0

end subroutine ifs_obsbiasctlvec_delete_c

! ------------------------------------------------------------------------------

subroutine ifs_obsbiasctlvec_zero_c(c_self) bind(c,name='ifs_obsbiasctlvec_zero_f90')
implicit none
integer(kind=c_int), intent(in) :: c_self

class(varbc_ctlvec),pointer :: self

self=>get_obsbiasctlvec(c_self)

if(self%nobparam > 0) call self%zero_varbc_ctlvec()

end subroutine ifs_obsbiasctlvec_zero_c

! ------------------------------------------------------------------------------

subroutine ifs_obsbiasctlvec_random_c(c_self) bind(c,name='ifs_obsbiasctlvec_random_f90')
implicit none
integer(kind=c_int), intent(in) :: c_self

class(varbc_ctlvec),pointer :: self
integer(kind=jpim) :: jj

self=>get_obsbiasctlvec(c_self)

call abor1(' ifs_obsbiasctlvec_random_c:not implemented')

end subroutine ifs_obsbiasctlvec_random_c

! ------------------------------------------------------------------------------

subroutine ifs_obsbiasctlvec_clone_c(c_self,c_rhs) bind(c,name='ifs_obsbiasctlvec_clone_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self
integer(kind=c_int), intent(in) :: c_rhs

class(varbc_ctlvec),pointer :: self
class(varbc_ctlvec),pointer :: rhs
integer(kind=jpim) :: ilen

rhs=>get_obsbiasctlvec(c_rhs)

allocate(self)
call obsbiasctlvec_list%add(c_self,self)
self=>get_obsbiasctlvec(c_self)

ilen = rhs%nobparam
if(ilen > 0) call self%setup_varbc_ctlvec(ilen)


end subroutine ifs_obsbiasctlvec_clone_c

! ------------------------------------------------------------------------------

subroutine ifs_obsbiasctlvec_copy_c(c_self,c_rhs) bind(c,name='ifs_obsbiasctlvec_copy_f90')
implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_rhs

class(varbc_ctlvec),pointer :: self
class(varbc_ctlvec),pointer :: rhs

self=>get_obsbiasctlvec(c_self)
rhs=>get_obsbiasctlvec(c_rhs)

if(self%nobparam > 0) call self%copy_varbc_ctlvec(rhs)

end subroutine ifs_obsbiasctlvec_copy_c

! ------------------------------------------------------------------------------

subroutine ifs_obsbiasctlvec_self_add_c(c_self,c_rhs) bind(c,name='ifs_obsbiasctlvec_self_add_f90')
implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_rhs

class(varbc_ctlvec),pointer :: self
class(varbc_ctlvec),pointer :: rhs

self=>get_obsbiasctlvec(c_self)
rhs=>get_obsbiasctlvec(c_rhs)

if(self%nobparam > 0) call self%add_varbc_ctlvec(rhs)

end subroutine ifs_obsbiasctlvec_self_add_c

! ------------------------------------------------------------------------------

subroutine ifs_obsbiasctlvec_self_sub_c(c_self,c_rhs) bind(c,name='ifs_obsbiasctlvec_self_sub_f90')
implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_rhs

class(varbc_ctlvec),pointer :: self
class(varbc_ctlvec),pointer :: rhs

self=>get_obsbiasctlvec(c_self)
rhs=>get_obsbiasctlvec(c_rhs)

if(self%nobparam > 0) call self%sub_varbc_ctlvec(rhs)

end subroutine ifs_obsbiasctlvec_self_sub_c

! ------------------------------------------------------------------------------

subroutine ifs_obsbiasctlvec_self_mul_c(c_self,c_zz) bind(c,name='ifs_obsbiasctlvec_self_mul_f90')
implicit none
integer(kind=c_int), intent(in) :: c_self
real(c_double), intent(in) :: c_zz

class(varbc_ctlvec),pointer :: self
real(kind=jprb) :: zz

self=>get_obsbiasctlvec(c_self)
zz = c_zz

if(self%nobparam > 0) call self%mul_varbc_ctlvec(zz)

end subroutine ifs_obsbiasctlvec_self_mul_c

! ------------------------------------------------------------------------------

subroutine ifs_obsbiasctlvec_axpy_c(c_self,c_zz,c_rhs) bind(c,name='ifs_obsbiasctlvec_axpy_f90')
implicit none
integer(kind=c_int), intent(in) :: c_self
real(c_double), intent(in) :: c_zz
integer(kind=c_int), intent(in) :: c_rhs

class(varbc_ctlvec),pointer :: self
class(varbc_ctlvec),pointer :: rhs
real(kind=jprb) :: zz
integer(kind=jpim) :: jj

self=>get_obsbiasctlvec(c_self)
rhs=>get_obsbiasctlvec(c_rhs)
zz = c_zz

if(self%nobparam > 0) call self%axpy_varbc_ctlvec(rhs,zz)

end subroutine ifs_obsbiasctlvec_axpy_c

! ------------------------------------------------------------------------------

subroutine ifs_obsbiasctlvec_dot_prod_c(c_ctv1,c_ctv2,c_prod) bind(c,name='ifs_obsbiasctlvec_dot_prod_f90')
use error_covariance_3d_mod, only : error_covariance_3d
implicit none
integer(kind=c_int), intent(in)  :: c_ctv1
integer(kind=c_int), intent(in)  :: c_ctv2
real(c_double)     , intent(out) :: c_prod

real(kind=jprb) :: zz
class(varbc_ctlvec),pointer :: ctv1
class(varbc_ctlvec),pointer :: ctv2

ctv1=>get_obsbiasctlvec(c_ctv1)
ctv2=>get_obsbiasctlvec(c_ctv2)

if(ctv1%nobparam > 0) then
  call ctv1%dotprod_varbc_ctlvec(ctv2,zz)
else
  zz=0.0
endif
c_prod = zz
    
end subroutine ifs_obsbiasctlvec_dot_prod_c

! ------------------------------------------------------------------------------

subroutine ifs_obsbiasctlvec_schur_prod_c(c_self,c_rhs) bind(c,name='ifs_obsbiasctlvec_schur_prod_f90')
implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_rhs

class(varbc_ctlvec),pointer :: self
class(varbc_ctlvec),pointer :: rhs


self=>get_obsbiasctlvec(c_self)
rhs=>get_obsbiasctlvec(c_rhs)

call abor1(' ifs_obsbiasctlvec_shur_prod_c:not implemented')

end subroutine ifs_obsbiasctlvec_schur_prod_c

! ------------------------------------------------------------------------------



! ------------------------------------------------------------------------------
function  get_obsbiasctlvec(c_self)
integer(kind=c_int), intent(in) :: c_self
type(varbc_ctlvec),pointer ::  get_obsbiasctlvec
class(*),pointer :: this=>null()

call obsbiasctlvec_list%get(c_self,this)
select type(self => this)
type is (varbc_ctlvec)
  get_obsbiasctlvec=>self
class default
  call abor1('get_obsbiasctlvec : unexpected type ')
end select

end function get_obsbiasctlvec

end module obsbiasctlvec_interface_mod
