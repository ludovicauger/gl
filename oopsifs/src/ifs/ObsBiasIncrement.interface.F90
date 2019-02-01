module obsbias_increment_interface_mod
use iso_c_binding
use parkind1, only : jpim, jprb
use varbc_class 
use obsbiasllists, only : obsbias_increment_list,get_obsbias_increment,&
 & get_obsbias
implicit none
private

contains
! ------------------------------------------------------------------------------
subroutine obs_bias_increment_setup_c(c_self, c_conf) bind(c,name='ifs_obs_bias_increment_setup_f90')
use fckit_configuration_module
use yomvar,only : lvarbc
implicit none
integer(kind=c_int), intent(inout) :: c_self
type(c_ptr), intent(in)    :: c_conf

type(class_varbc), pointer :: self
type(class_varbc) :: template
integer(kind=c_int) :: kparam ! should be passed to obsbiasincrement?
real(kind=jprb), allocatable :: self_params(:) 
character(len=:),allocatable  :: clfname
type(fckit_configuration) :: yconfig

yconfig = fckit_configuration(c_conf)
call obsbias_increment_list%add(c_self,template)
self=>get_obsbias_increment(c_self)

if(lvarbc) then
  if(.not.yconfig%get("filename",clfname)) call abor1('obs_bias_increment_setup_c : filename missing')
  call self%setup_min(kparam,cdfilename=trim(clfname))
  allocate(self_params(self%nobparam))
  self_params = 0.0_jprb
  call self%param_set(self_params)
else
  self%nobparam=0
endif

end subroutine obs_bias_increment_setup_c
! ------------------------------------------------------------------------------
subroutine obs_bias_increment_delete_c(c_self) bind(c,name='ifs_obs_bias_increment_delete_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self
type(class_varbc), pointer :: self

self=>get_obsbias_increment(c_self)
if(associated(self).and.self%nobparam>0) call self%delete
call obsbias_increment_list%remove(c_self)
c_self = 0

end subroutine obs_bias_increment_delete_c
! ------------------------------------------------------------------------------
subroutine obs_bias_increment_clone_c(c_self,c_other) bind(c,name='ifs_obs_bias_increment_clone_f90')
use yomvar,only : lvarbc
implicit none
integer(kind=c_int), intent(inout) :: c_self
integer(kind=c_int), intent(in)    :: c_other

type(class_varbc), pointer :: self, other
type(class_varbc) :: template

call obsbias_increment_list%add(c_self,template)
self=>get_obsbias_increment(c_self)
other=>get_obsbias_increment(c_other)
if(lvarbc) then
  self = other
else
  self%nobparam=0
endif


end subroutine obs_bias_increment_clone_c
! ------------------------------------------------------------------------------
subroutine obs_bias_increment_diff_c(c_self,c_x1,c_x2) bind(c,name='ifs_obs_bias_increment_diff_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self
integer(kind=c_int), intent(in)    :: c_x1
integer(kind=c_int), intent(in)    :: c_x2
type(class_varbc), pointer :: self,x1,x2

real(kind=jprb), allocatable :: self_params(:) 
real(kind=jprb), allocatable :: x1_param(:) 
real(kind=jprb), allocatable :: x2_param(:) 

self=>get_obsbias_increment(c_self)
x1=>get_obsbias(c_x1)
x2=>get_obsbias(c_x2)

if(self%nobparam>0) then
  allocate(x1_param(self%nobparam))
  allocate(x2_param(self%nobparam))
  allocate(self_params(self%nobparam))

  call x1%param_get(x1_param)
  call x2%param_get(x2_param)

  self_params = x1_param - x2_param 
  call self%param_set(self_params) 
endif

end subroutine obs_bias_increment_diff_c
! ------------------------------------------------------------------------------
subroutine obs_bias_increment_zero_c(c_self) bind(c,name='ifs_obs_bias_increment_zero_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self
type(class_varbc), pointer :: self

real(kind=jprb), allocatable :: self_params(:) 

self=>get_obsbias_increment(c_self)
if(self%nobparam>0) then
  allocate(self_params(self%nobparam))

  self_params = 0.0_jprb
  call self%param_set(self_params)
endif
end subroutine obs_bias_increment_zero_c
! ------------------------------------------------------------------------------

subroutine obs_bias_increment_assign_c(c_self,c_other) bind(c,name='ifs_obs_bias_increment_assign_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self
integer(kind=c_int), intent(in)    :: c_other
type(class_varbc), pointer :: self, other

real(kind=jprb), allocatable :: params(:) 

self=>get_obsbias_increment(c_self)
other=>get_obsbias_increment(c_other)

if(self%nobparam>0) then
  allocate(params(other%nobparam))

  call other%param_get(params)
  call self%param_set(params)
endif

end subroutine obs_bias_increment_assign_c
! ------------------------------------------------------------------------------
subroutine obs_bias_increment_add_c(c_self,c_other) bind(c,name='ifs_obs_bias_increment_add_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self
integer(kind=c_int), intent(in)    :: c_other

type(class_varbc), pointer :: self, other

real(kind=jprb), allocatable :: self_params(:) 
real(kind=jprb), allocatable :: other_params(:) 

self=>get_obsbias_increment(c_self)
other=>get_obsbias_increment(c_other)

if(self%nobparam>0) then
  allocate(self_params(other%nobparam))
  allocate(other_params(other%nobparam))

  call self%param_get(self_params)
  call other%param_get(other_params)
  self_params = self_params + other_params 
  call self%param_set(self_params)
endif

end subroutine obs_bias_increment_add_c
! ------------------------------------------------------------------------------
subroutine obs_bias_increment_sub_c(c_self,c_other) bind(c,name='ifs_obs_bias_increment_sub_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self
integer(kind=c_int), intent(in)    :: c_other
type(class_varbc), pointer :: self, other

real(kind=jprb), allocatable :: self_params(:) 
real(kind=jprb), allocatable :: other_params(:) 

self=>get_obsbias_increment(c_self)
other=>get_obsbias_increment(c_other)

if(self%nobparam>0) then
  allocate(self_params(other%nobparam))
  allocate(other_params(other%nobparam))

  call self%param_get(self_params)
  call other%param_get(other_params)
  self_params = self_params - other_params 
  call self%param_set(self_params)
endif

end subroutine obs_bias_increment_sub_c
! ------------------------------------------------------------------------------
subroutine obs_bias_increment_axpy_c(c_self,c_other, c_zz) bind(c,name='ifs_obs_bias_increment_axpy_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self
integer(kind=c_int), intent(in)    :: c_other
real(c_double)     , intent(in)    :: c_zz
type(class_varbc), pointer :: self, other
real(kind=jprb)            :: zz

real(kind=jprb), allocatable :: self_params(:) 
real(kind=jprb), allocatable :: other_params(:) 

zz = c_zz
self=>get_obsbias_increment(c_self)
other=>get_obsbias_increment(c_other)

if(self%nobparam>0) then
  allocate(self_params(other%nobparam))
  allocate(other_params(other%nobparam))

  call self%param_get(self_params)
  call other%param_get(other_params)
  self_params = self_params  + zz*other_params 
  call self%param_set(self_params)
endif

end subroutine obs_bias_increment_axpy_c
! ------------------------------------------------------------------------------
subroutine obs_bias_increment_mul_scal_c(c_self, c_zz) bind(c,name='ifs_obs_bias_increment_mul_scal_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self
real(c_double)     , intent(in)    :: c_zz

type(class_varbc), pointer :: self
real(kind=jprb)            :: zz
real(kind=jprb), allocatable :: self_params(:) 

zz = c_zz
self=>get_obsbias_increment(c_self)
if(self%nobparam>0) then
  allocate(self_params(self%nobparam))

  call self%param_get(self_params)
  self_params = zz*self_params 
  call self%param_set(self_params)
endif

end subroutine obs_bias_increment_mul_scal_c
! ------------------------------------------------------------------------------
subroutine obs_bias_increment_dotprod_c(c_dx1,c_dx2,c_zz) bind(c,name='ifs_obs_bias_increment_dotprod_f90')
implicit none
integer(kind=c_int), intent(in) :: c_dx1
integer(kind=c_int), intent(in) :: c_dx2
real(c_double)     , intent(out):: c_zz

type(class_varbc), pointer :: dx1, dx2
real(kind=jprb)            :: zz

real(kind=jprb), allocatable :: dx1_params(:) 
real(kind=jprb), allocatable :: dx2_params(:) 

dx1=>get_obsbias_increment(c_dx1)
dx2=>get_obsbias_increment(c_dx2)

if(dx1%nobparam>0) then
  allocate(dx1_params(dx1%nobparam))
  allocate(dx2_params(dx2%nobparam))

  call dx1%param_get(dx1_params)
  call dx2%param_get(dx2_params)

! inner product ondx1_params dx2_params here 
  zz = dot_product(dx1_params,dx2_params)
else
  zz = 0.0
endif

c_zz = zz

end subroutine obs_bias_increment_dotprod_c
! ------------------------------------------------------------------------------
subroutine obs_bias_increment_norm_c(c_dx, c_zz) bind(c,name='ifs_obs_bias_increment_norm_f90')
implicit none
integer(kind=c_int), intent(in) :: c_dx
real(c_double)     , intent(out):: c_zz

type(class_varbc), pointer :: dx
real(kind=jprb)  :: zz
real(kind=jprb), allocatable  :: dx_params(:) 

dx=>get_obsbias_increment(c_dx)

if(dx%nobparam>0) then
  allocate(dx_params(dx%nobparam))

  call dx%param_get(dx_params)

  zz = sqrt(dot_product(dx_params, dx_params))
else
  zz = 0.0
endif
c_zz = zz

end subroutine obs_bias_increment_norm_c
! ------------------------------------------------------------------------------

subroutine obs_bias_increment_print_c(c_self) bind(c,name='ifs_obs_bias_increment_print_f90')
use yomlun,only: nulout
implicit none
integer(kind=c_int), intent(in) :: c_self
type(class_varbc), pointer :: self

real(kind=jprb), allocatable :: self_params(:) 

self=>get_obsbias_increment(c_self)
if(self%nobparam>0) then
  allocate(self_params(self%nobparam))

  call self%param_get(self_params)

  write(nulout,*) 'OBS_BIAS_INCREMENT:SUM(SELF_PARAMS)= ', sum(self_params)
endif

end subroutine obs_bias_increment_print_c
! ------------------------------------------------------------------------------

end module obsbias_increment_interface_mod





