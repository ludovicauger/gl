module obsbias_tcv_increment_interface_mod
use iso_c_binding
use parkind1, only : jpim, jprb
use tovscv_mod
use obsbias_tcvllists, only : obsbias_tcv_increment_list,get_obsbias_tcv_increment,&
 & get_obsbias_tcv
use yomlun , only :  nulout
implicit none
private

contains
! ------------------------------------------------------------------------------
subroutine obsbias_tcv_increment_setup_c(c_self, c_conf) bind(c,name='obsbias_tcv_increment_setup_f90')
use config_mod, only : config_get_string

implicit none
integer(kind=c_int), intent(inout) :: c_self
type(c_ptr), intent(in)    :: c_conf

type(tovscv), pointer :: self
type(tovscv) :: template

call obsbias_tcv_increment_list%add(c_self,template)
self=>get_obsbias_tcv_increment(c_self)

call self%create_tovscv
call self%zero_tovscv  
write(nulout,*) 'obsbias_tcv_increment_setup_c ',c_self,self%NVATOVLEN,SELF%NVATOVV

end subroutine obsbias_tcv_increment_setup_c
! ------------------------------------------------------------------------------
subroutine obsbias_tcv_increment_delete_c(c_self) bind(c,name='obsbias_tcv_increment_delete_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self
type(tovscv), pointer :: self

self=>get_obsbias_tcv_increment(c_self)
if(associated(self)) call self%deallocate_tovscv
call obsbias_tcv_increment_list%remove(c_self)
c_self = 0

end subroutine obsbias_tcv_increment_delete_c
! ------------------------------------------------------------------------------
subroutine obsbias_tcv_increment_clone_c(c_self,c_other) bind(c,name='obsbias_tcv_increment_clone_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self
integer(kind=c_int), intent(in)    :: c_other

type(tovscv), pointer :: self, other
type(tovscv) :: template


call obsbias_tcv_increment_list%add(c_self,template)
self=>get_obsbias_tcv_increment(c_self)
other=>get_obsbias_tcv_increment(c_other)
call self%create_tovscv
call self%zero_tovscv  
write(nulout,*) 'obsbias_tcv_increment_clone_c ',c_self,self%NVATOVLEN,SELF%NVATOVV,&
 & c_other,other%NVATOVLEN,other%NVATOVV

end subroutine obsbias_tcv_increment_clone_c
! ------------------------------------------------------------------------------
subroutine obsbias_tcv_increment_copy_c(c_self,c_other) bind(c,name='obsbias_tcv_increment_copy_f90')
implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_other

type(tovscv), pointer :: self, other

self=>get_obsbias_tcv_increment(c_self)
other=>get_obsbias_tcv_increment(c_other)
call self%copy_tovscv(other)
write(nulout,*) 'obsbias_tcv_increment_copy_c ',c_self,self%NVATOVLEN,SELF%NVATOVV,&
 & c_other,other%NVATOVLEN,other%NVATOVV
end subroutine obsbias_tcv_increment_copy_c
! ------------------------------------------------------------------------------
subroutine obsbias_tcv_increment_diff_c(c_self,c_x1,c_x2) bind(c,name='obsbias_tcv_increment_diff_f90')
implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_x1
integer(kind=c_int), intent(in) :: c_x2
type(tovscv), pointer :: self,x1,x2


self=>get_obsbias_tcv_increment(c_self)
x1=>get_obsbias_tcv(c_x1)
x2=>get_obsbias_tcv(c_x2)

call self%copy_tovscv(x1)
call self%sub_tovscv(x2)
write(nulout,*) 'obsbias_tcv_increment_diff_c ',c_self,self%NVATOVLEN,SELF%NVATOVV

end subroutine obsbias_tcv_increment_diff_c
! ------------------------------------------------------------------------------
subroutine obsbias_tcv_increment_zero_c(c_self) bind(c,name='obsbias_tcv_increment_zero_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self
type(tovscv), pointer :: self

self=>get_obsbias_tcv_increment(c_self)
call self%zero_tovscv
write(nulout,*) 'obsbias_tcv_increment_zero_c ',c_self,self%NVATOVLEN,SELF%NVATOVV

end subroutine obsbias_tcv_increment_zero_c
! ------------------------------------------------------------------------------

subroutine obsbias_tcv_increment_assign_c(c_self,c_other) bind(c,name='obsbias_tcv_increment_assign_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self
integer(kind=c_int), intent(in)    :: c_other
type(tovscv), pointer :: self, other

real(kind=jprb), allocatable :: params(:) 

self=>get_obsbias_tcv_increment(c_self)
other=>get_obsbias_tcv_increment(c_other)
call self%copy_tovscv(other)
write(nulout,*) 'obsbias_tcv_increment_assign_c ',c_self,self%NVATOVLEN,SELF%NVATOVV,&
 & c_other,other%NVATOVLEN,other%NVATOVV


end subroutine obsbias_tcv_increment_assign_c
! ------------------------------------------------------------------------------
subroutine obsbias_tcv_increment_add_c(c_self,c_other) bind(c,name='obsbias_tcv_increment_add_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self
integer(kind=c_int), intent(in)    :: c_other

type(tovscv), pointer :: self, other

self=>get_obsbias_tcv_increment(c_self)
other=>get_obsbias_tcv_increment(c_other)

call self%add_tovscv(other)
write(nulout,*) 'obsbias_tcv_increment_add_c ',c_self,self%NVATOVLEN,SELF%NVATOVV, &
 & c_other,other%NVATOVLEN,other%NVATOVV

end subroutine obsbias_tcv_increment_add_c
! ------------------------------------------------------------------------------
subroutine obsbias_tcv_increment_sub_c(c_self,c_other) bind(c,name='obsbias_tcv_increment_sub_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self
integer(kind=c_int), intent(in)    :: c_other
type(tovscv), pointer :: self, other

self=>get_obsbias_tcv_increment(c_self)
other=>get_obsbias_tcv_increment(c_other)

call self%sub_tovscv(other)
write(nulout,*) 'obsbias_tcv_increment_sub_c ',c_self,self%NVATOVLEN,SELF%NVATOVV,&
 & c_other,other%NVATOVLEN,other%NVATOVV

end subroutine obsbias_tcv_increment_sub_c
! ------------------------------------------------------------------------------
subroutine obsbias_tcv_increment_axpy_c(c_self,c_other, c_zz) bind(c,name='obsbias_tcv_increment_axpy_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self
integer(kind=c_int), intent(in)    :: c_other
real(c_double)     , intent(in)    :: c_zz
type(tovscv), pointer :: self, other
real(kind=jprb)            :: zz

zz = c_zz
self=>get_obsbias_tcv_increment(c_self)
other=>get_obsbias_tcv_increment(c_other)

call self%axpy_tovscv(other,zz)
write(nulout,*) 'obsbias_tcv_increment_axpy_c ',c_self,self%NVATOVLEN,SELF%NVATOVV, &
 & c_other,other%NVATOVLEN,other%NVATOVV

end subroutine obsbias_tcv_increment_axpy_c
! ------------------------------------------------------------------------------
subroutine obsbias_tcv_increment_mul_scal_c(c_self, c_zz) bind(c,name='obsbias_tcv_increment_mul_scal_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self
real(c_double)     , intent(in)    :: c_zz

type(tovscv), pointer :: self
real(kind=jprb)            :: zz

zz = c_zz
self=>get_obsbias_tcv_increment(c_self)

call self%mul_tovscv(zz)
write(nulout,*) 'obsbias_tcv_increment_mul_scal_c ',c_self,self%NVATOVLEN,SELF%NVATOVV

end subroutine obsbias_tcv_increment_mul_scal_c
! ------------------------------------------------------------------------------
subroutine obsbias_tcv_increment_dotprod_c(c_dx1,c_dx2,c_zz) bind(c,name='obsbias_tcv_increment_dotprod_f90')
implicit none
integer(kind=c_int), intent(in) :: c_dx1
integer(kind=c_int), intent(in) :: c_dx2
real(c_double)     , intent(out):: c_zz

type(tovscv), pointer :: dx1, dx2
real(kind=jprb)            :: zz

real(kind=jprb), allocatable :: dx1_params(:) 
real(kind=jprb), allocatable :: dx2_params(:) 

dx1=>get_obsbias_tcv_increment(c_dx1)
dx2=>get_obsbias_tcv_increment(c_dx2)

call dx1%dotprod_tovscv(dx2,zz)
c_zz = zz
write(nulout,*) 'obsbias_tcv_increment_dotprod_c ',c_dx1,dx1%NVATOVLEN,dx1%NVATOVV,&
 & c_dx2,dx2%NVATOVLEN,dx2%NVATOVV

end subroutine obsbias_tcv_increment_dotprod_c
! ------------------------------------------------------------------------------
subroutine obsbias_tcv_increment_norm_c(c_dx, c_zz) bind(c,name='obsbias_tcv_increment_norm_f90')
implicit none
integer(kind=c_int), intent(in) :: c_dx
real(c_double)     , intent(out):: c_zz

type(tovscv), pointer :: dx
real(kind=jprb)  :: zz

dx=>get_obsbias_tcv_increment(c_dx)

call dx%dotprod_tovscv(dx,zz)
c_zz = zz

end subroutine obsbias_tcv_increment_norm_c
! ------------------------------------------------------------------------------

subroutine obsbias_tcv_increment_print_c(c_self) bind(c,name='obsbias_tcv_increment_print_f90')
implicit none
integer(kind=c_int), intent(in) :: c_self
type(tovscv), pointer :: self

real(kind=jprb)  :: zz

self=>get_obsbias_tcv_increment(c_self)
call self%dotprod_tovscv(self,zz)

write(nulout,*) 'OBSBIAS_TCV_INCREMENT:NORM= ', zz

end subroutine obsbias_tcv_increment_print_c
! ------------------------------------------------------------------------------

end module obsbias_tcv_increment_interface_mod





