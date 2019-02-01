module obsbias_interface_mod
use iso_c_binding
use parkind1, only : jpim, jprb
use varbc_class 
use obsbiasllists,only : obsbias_list,get_obsbias,get_obsbias_increment
implicit none
private
public :: get_obsbias

contains
! ------------------------------------------------------------------------------
subroutine obs_bias_setup_c(c_self, c_conf) bind(c,name='ifs_obs_bias_setup_f90')
use fckit_configuration_module
use yomvar,only : lvarbc
implicit none
integer(kind=c_int), intent(inout) :: c_self
type(c_ptr), intent(in)    :: c_conf

type(class_varbc), pointer :: self
type(class_varbc) :: template
integer(kind=c_int) :: kparam ! should be passed to obsbiasincrement?
character(len=:),allocatable  :: clfname
type(fckit_configuration) :: yconfig

yconfig = fckit_configuration(c_conf)
call obsbias_list%add(c_self,template)
self=>get_obsbias(c_self)
if(lvarbc) then
  if(.not.yconfig%get("filename",clfname)) call abor1('obs_bias_setup_c : filename missing')
  call self%setup_traj(cdfilename=clfname)
else
  self%nobparam=0
endif

end subroutine obs_bias_setup_c

! ------------------------------------------------------------------------------

subroutine obs_bias_delete_c(c_self) bind(c,name='ifs_obs_bias_delete_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self
type(class_varbc), pointer :: self

self=>get_obsbias(c_self)
if(associated(self).and.self%nobparam>0) call self%delete
call obsbias_list%remove(c_self)
c_self = 0

end subroutine obs_bias_delete_c
! ------------------------------------------------------------------------------

subroutine obs_bias_add_increment_c(c_self,c_other) bind(c,name='ifs_obs_bias_add_increment_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self
integer(kind=c_int), intent(in)    :: c_other
type(class_varbc), pointer :: self, other

real(kind=jprb), allocatable :: self_params(:) 
real(kind=jprb), allocatable :: other_params(:) 

self=>get_obsbias(c_self)
other=>get_obsbias_increment(c_other)
if(self%nobparam>0) then
  allocate(self_params(other%nobparam))
  allocate(other_params(other%nobparam))

!print *,'obs_bias_add_increment_c check we should set and get on param5 here'

  call self%param_get(self_params)
  call other%param_get(other_params)
  self_params = self_params + other_params 
  call self%param_set(self_params)
endif
 
end subroutine obs_bias_add_increment_c 

! ------------------------------------------------------------------------------

subroutine obs_bias_write_c(c_self, c_conf) bind(c,name='ifs_obs_bias_write_f90')
use fckit_configuration_module
use varbc_setup, only :  varbc_save
implicit none
integer(kind=c_int), intent(inout) :: c_self
type(c_ptr), intent(in)    :: c_conf
type(class_varbc), pointer :: self
character(len=:),allocatable  :: clfname
type(fckit_configuration) :: yconfig

yconfig = fckit_configuration(c_conf)

self=>get_obsbias(c_self)
if(self%nobparam>0) then
  if(.not.yconfig%get("filename",clfname)) call abor1('obs_bias_write_c : filename missing')
  call self%finalise_traj(cdfilename=clfname)
endif

end subroutine obs_bias_write_c
! ------------------------------------------------------------------------------

subroutine obs_bias_print_c(c_self) bind(c,name='ifs_obs_bias_print_f90')
use yomlun,only: nulout
implicit none
integer(kind=c_int), intent(in) :: c_self
type(class_varbc), pointer :: self

real(kind=jprb), allocatable :: self_params(:) 

self=>get_obsbias(c_self)
if(self%nobparam>0) then
  allocate(self_params(self%nobparam))

  call self%param_get(self_params)

  write(nulout,*) 'OBS_BIAS:SUM(SELF_PARAMS)= ', sum(self_params)
endif

end subroutine obs_bias_print_c
! ------------------------------------------------------------------------------
subroutine obs_bias_clone_c(c_self,c_other) bind(c,name='ifs_obs_bias_clone_f90')
use yomvar,only : lvarbc
implicit none
integer(kind=c_int), intent(inOUT) :: c_self
integer(kind=c_int), intent(in)    :: c_other

type(class_varbc), pointer :: self, other
type(class_varbc) :: template

real(kind=jprb), allocatable :: self_params(:) 
integer(kind=c_int) :: kparam

call obsbias_list%add(c_self,template)
self=>get_obsbias(c_self)
other=>get_obsbias(c_other)
if(lvarbc) then
  self = other
else
  self%nobparam=0
endif
end subroutine obs_bias_clone_c
! ------------------------------------------------------------------------------

end module obsbias_interface_mod
