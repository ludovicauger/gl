module model_interface_mod
use model_list_mod


contains

!> Interfaces to be called from C++ for Fortran handling of IFS model
! ------------------------------------------------------------------------------

subroutine ifs_setup_c(c_self, c_conf, c_geom,c_linear) bind(c,name='ifs_setup_f90')
use iso_c_binding
use model_mod
use geometry_mod
use geometry_interface_mod
use duration_mod
use fckit_log_module, only : log
use parkind1        , only : jprb
use fckit_configuration_module

implicit none
integer(kind=c_int), intent(inout) :: c_self
type(c_ptr)        , intent(in)    :: c_conf
integer(kind=c_int), intent(in)    :: c_geom
logical(c_bool), intent(in)        :: c_linear
 
class(model), pointer :: self
type(model) :: template
type(geometry), pointer :: geom
character(len=:),allocatable :: ststep
type(duration) :: dtstep
real(kind=jprb) :: zdt
integer, parameter :: max_string_length=200 ! Yuk!
character(len=max_string_length) :: record
character(len=:),allocatable :: clnamelist
logical :: llinear
type(fckit_configuration) :: yconfig
! Get configuration items

yconfig = fckit_configuration(c_conf)
geom=>get_geometry(c_geom)
llinear = c_linear
if(.not.yconfig%get("tstep",ststep)) call abor1('ifs_setup_c : tstep missing from config')
dtstep = trim(ststep)
zdt = duration_seconds(dtstep)

if(.not.yconfig%get("namelist",clnamelist)) call abor1('ifs_setup_c : namelist name missing from config')
if(llinear) then
  call log%info('ifs_setup(linear) : namelists will be read from '//clnamelist)
else
  call log%info('ifs_setup(non-linear) : namelists will be read from '//clnamelist)
endif

! Create model
call model_list%add(c_self,template)
self=>get_model(c_self)
call model_create(self, geom, zdt, clnamelist,llinear)
write(record,*)'ifs_setup return ',c_self
call log%info(trim(record))

end subroutine ifs_setup_c

! ------------------------------------------------------------------------------

subroutine ifs_delete_c(c_self) bind(c,name='ifs_delete_f90')
use iso_c_binding
use model_mod
implicit none
integer(kind=c_int), intent(inout) :: c_self
class(model), pointer       :: self

self=>get_model(c_self)

! because of the cheating above, models cannot be removed
!call model_delete(self)
!call models_list%remove(c_self)

end subroutine ifs_delete_c

! ------------------------------------------------------------------------------
subroutine ifs_check_model_c(c_self,c_str_arg, c_len) &
    & bind(c,name='ifs_check_model_f90')
use iso_c_binding
use fckit_log_module, only : log
use fckit_c_interop_module
use model_mod

implicit none
integer(kind=c_int), intent(inout) :: c_self
integer(kind=c_int), intent(in)    :: c_len
character(kind=c_char, len=1), dimension(c_len), intent(in) :: c_str_arg

class(model), pointer       :: self
integer, parameter :: max_string_length=200 ! Yuk!
character(len=max_string_length) :: record


write(record,*) c_str_to_string(c_str_arg)
!call log%info(trim(record))

self=>get_model(c_self)
write(record,*) 'checking model contents rtdt : ',self%yrml_gconf%yrrip%rtdt
!call log%info(trim(record))
write(record,*) 'checking model contents yrdyn%sidelp : ',self%yrml_dyn%yrdyn%sidelp(1:3)
!call log%info(trim(record))


end subroutine ifs_check_model_c

! ------------------------------------------------------------------------------

subroutine ifs_prepare_integration_c(c_self, c_xx, c_time) &
    & bind(c,name='ifs_prepare_integration_f90')
use iso_c_binding
use model_mod
use fields_mod
use fields_list_mod
use datetime_mod
use datetime_tmp_mod
use fckit_log_module, only : log
implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_xx
type(c_ptr)        , intent(in) :: c_time
integer, parameter :: max_string_length=200 ! Yuk!
character(len=max_string_length) ::  record
class(model), pointer      :: self
class(*),pointer :: this_xx=>null()
type(datetime) :: ftime
type(datetime_tmp) :: reftime
character(len=21) :: cldate

self=>get_model(c_self)
call fields_list%get(c_xx, this_xx)
call c_f_datetime(c_time, ftime)
call datetime_to_ifs(ftime, reftime%ndate, reftime%nsecs)
write(record,*) 'ifs_prepare_integration_c ',c_self
call log%info(trim(record))
select type(xx => this_xx)
type is (fields)
  call model_init(self, xx, reftime)
  call model_ini_phys(self, xx, reftime)
class default
  call abor1('ifs_prepare_integration_c : unexpected type ')
end select

end subroutine ifs_prepare_integration_c

! ------------------------------------------------------------------------------

subroutine ifs_propagate_c(c_self, c_xx, c_time, c_step) bind(c,name='ifs_propagate_f90')
use iso_c_binding
use parkind1, only: jpim
use model_mod
use fields_mod
use fields_list_mod
use datetime_mod
use datetime_tmp_mod
use fckit_log_module, only : log

implicit none
integer(kind=c_int)    , intent(in)    :: c_self
integer(kind=c_int)    , intent(in)    :: c_xx
type(c_ptr)            , intent(in)    :: c_time
integer(kind=c_int64_t), intent(inout) :: c_step
integer, parameter :: max_string_length=200 ! Yuk!
character(len=max_string_length) ::  record
class(model), pointer      :: self
class(*),pointer :: this_xx=>null()
type(datetime) :: ftime
type(datetime_tmp) :: reftime
integer(kind=jpim) :: istep
character(len=21) :: cldate

write(record,*) 'ifs_propagate_c ',c_self
call log%info(trim(record),flush=.true.)
write(20,*) 'ifs_propagate_c ',c_self
call flush(20)
self=>get_model(c_self)
call fields_list%get(c_xx, this_xx)
call c_f_datetime(c_time, ftime)
call datetime_to_ifs(ftime, reftime%ndate, reftime%nsecs)
istep = c_step

select type(xx => this_xx)
type is (fields)
  call model_step(self, xx, reftime, istep)
class default
  call abor1('ifs_propagate_c : unexpected type ')
end select

c_step = istep

end subroutine ifs_propagate_c

! ------------------------------------------------------------------------------

subroutine ifs_prop_traj_c(c_self, c_linmodel, c_xx, c_traj, c_time, c_step) bind(c,name='ifs_prop_traj_f90')
use iso_c_binding
use parkind1, only: jpim
use model_mod
use fields_mod
use fields_list_mod
use yomtraj_oops
use datetime_mod
use datetime_tmp_mod
use trajectory_list_mod
use fckit_log_module, only : log
implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_linmodel
integer(kind=c_int), intent(in) :: c_xx
integer(kind=c_int), intent(inout) :: c_traj
type(c_ptr), intent(in)    :: c_time
integer(kind=c_int64_t), intent(inout) :: c_step

class(model), pointer :: self, linmodel
class(traj_type_oops), pointer :: traj
type(traj_type_oops) :: traj_template
class(*),pointer :: this_xx=>null()
type(datetime) :: ftime
type(datetime_tmp) :: reftime
integer(kind=jpim) :: istep
character(len=21) :: cldate
integer, parameter :: max_string_length=200 ! Yuk!
character(len=max_string_length) ::  record

write(record,*) 'ifs_prop_traj_c',c_self
call log%info(trim(record),flush=.true.)
self=>get_model(c_self)
linmodel=>get_model(c_linmodel)
call fields_list%get(c_xx, this_xx)
call c_f_datetime(c_time, ftime)
call datetime_to_ifs(ftime, reftime%ndate, reftime%nsecs)
istep = c_step

call traj_list%add(c_traj,traj_template)
traj=>get_traj(c_traj)

select type(xx => this_xx)
type is (fields)
  call model_step_traj(self, linmodel, xx, traj, reftime, istep)
class default
  call abor1('ifs_prop_traj_c : unexpected type ')
end select

c_step = istep

end subroutine ifs_prop_traj_c

! ------------------------------------------------------------------------------

end module model_interface_mod
