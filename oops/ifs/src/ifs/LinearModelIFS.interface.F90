module linear_model_mod

use fields_base_mod
use yomlun   , only : nulout

! Because all rountines are called from their c binding, everything can be private
private

#define LISTED_TYPE fields_base

!> Linked list interface - defines registry_t type
#include "linkedList.intf.F90"

!> Global registry
type(registry_t) :: increments_list

! ------------------------------------------------------------------------------
contains
! ------------------------------------------------------------------------------

!> Linked list implementation
#include "linkedList.F90"

! ------------------------------------------------------------------------------
!> Interfaces to be called from C++ for Fortran handling of IFS TL/AD model
! ------------------------------------------------------------------------------

subroutine ifs_prepare_integration_tl_c(c_self, c_dx, c_traj, c_time) &
    & bind(c,name='ifs_prepare_integration_tl_f90')
use iso_c_binding
use model_mod
use model_list_mod
use yomtraj_oops
use trajectory_list_mod
use fields_base_mod
use fields_mod
use fields_list_mod
use datetime_mod
use datetime_tmp_mod
use pm_linked_list_mod
implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_dx
integer(kind=c_int), intent(in) :: c_traj
type(c_ptr), intent(in)    :: c_time

class(model), pointer :: self
class(*), pointer :: dx, dz
class(traj_type_oops), pointer :: traj
class(fields), pointer :: dx_tmp
class(fields_base), pointer :: dxb
type(datetime) :: ftime
type(datetime_tmp) :: reftime
character(len=21) :: cldate

! Convert type and replace so model can run
write(nulout,*) 'ifs_prepare_integration_tl',c_dx
call fields_list%get(c_dx, dx)
select type(dx)
type is (fields_base)
  dxb => dx
  call increments_list%insert(c_dx, dxb)
  allocate(dx_tmp)
  call swap_type(dx,dx_tmp) 
  dz => dx_tmp
  call fields_list%replace(c_dx, dz)
class default
  call abor1('ifs_prepare_integration_ad_c : unexpected input type')
end select

! Get inputs and run TL init
call models_list%get(c_self, self)
call fields_list%get(c_dx, dx)
call traj_list%get(c_traj, traj)
call c_f_datetime(c_time, ftime)
call datetime_to_ifs(ftime, reftime%ndate, reftime%nsecs)

select type(dx)
type is (fields)
  call model_inittl(self, dx, reftime)
  call setrip0(reftime)
class default
  call abor1('ifs_prepare_integration_tl_c : unexpected type ')
end select

end subroutine ifs_prepare_integration_tl_c

! ------------------------------------------------------------------------------

subroutine ifs_propagate_tl_c(c_self, c_dx, c_traj, c_time, c_step) bind(c,name='ifs_propagate_tl_f90')
use iso_c_binding
use model_mod
use model_list_mod
use yomtraj_oops
use trajectory_list_mod
use parkind1, only: jpim
use fields_base_mod
use fields_mod
use fields_list_mod
use datetime_mod
use datetime_tmp_mod
use pm_linked_list_mod
implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_dx
integer(kind=c_int), intent(in) :: c_traj
type(c_ptr), intent(in)    :: c_time
integer(kind=c_int64_t), intent(inout) :: c_step

class(model), pointer :: self
class(*), pointer :: dx
class(traj_type_oops), pointer :: traj
type(datetime) :: ftime
type(datetime_tmp) :: reftime
integer(kind=jpim) :: istep
character(len=21) :: cldate

call models_list%get(c_self, self)
call fields_list%get(c_dx, dx)
call traj_list%get(c_traj, traj)
call c_f_datetime(c_time, ftime)
call datetime_to_ifs(ftime, reftime%ndate, reftime%nsecs)
istep = c_step

select type(dx)
type is (fields)
  call model_steptl(self, dx, traj, reftime, istep)
type is (fields_base)
  call abor1('ifs_propagate_tl_c : unexpected fields_base')
class default
  call abor1('ifs_propagate_tl_c : unexpected type')
end select

c_step = istep

end subroutine ifs_propagate_tl_c

! ------------------------------------------------------------------------------

subroutine ifs_prepare_integration_ad_c(c_self, c_dx, c_traj, c_time, c_step) &
    & bind(c,name='ifs_prepare_integration_ad_f90')
use iso_c_binding
use model_mod
use model_list_mod
use yomtraj_oops
use trajectory_list_mod
use fields_mod
use fields_base_mod
use fields_list_mod
use datetime_mod
use datetime_tmp_mod
use pm_linked_list_mod
implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_dx
integer(kind=c_int), intent(in) :: c_traj
type(c_ptr), intent(in)    :: c_time
integer(kind=c_int64_t), intent(inout) :: c_step

class(model), pointer :: self
class(*), pointer :: dx, dz
class(fields), pointer :: dx_tmp
class(fields_base), pointer :: dxb
class(traj_type_oops), pointer :: traj
type(datetime) :: ftime
type(datetime_tmp) :: reftime
character(len=21) :: cldate
integer(kind=jpim) :: istep

! Convert type and replace so model can run
write(nulout,*) 'ifs_prepare_integration_ad_c',c_dx
call fields_list%get(c_dx, dx)
select type(dx)
type is (fields_base)
  dxb => dx
  write(0,*)'ifs_prepare_integration_ad inserting key = ',c_dx
  call increments_list%insert(c_dx, dxb)
  allocate(dx_tmp)
  call swap_type(dx,dx_tmp) 
  dz => dx_tmp
  call fields_list%replace(c_dx, dz)
class default
  call abor1('ifs_prepare_integration_ad_c : unexpected input type')
end select

! Get inputs and run AD init
call models_list%get(c_self, self)
call fields_list%get(c_dx, dx)
call traj_list%get(c_traj, traj)
call c_f_datetime(c_time, ftime)
call datetime_to_ifs(ftime, reftime%ndate, reftime%nsecs)

select type(dx)
type is (fields)
  call model_initad(self, dx, reftime,istep)
type is (fields_base)
  call abor1('ifs_prepare_integration_ad_c : unexpected fields_base')
class default
  call abor1('ifs_prepare_integration_ad_c : unexpected type')
end select
c_step=istep

end subroutine ifs_prepare_integration_ad_c

! ------------------------------------------------------------------------------

subroutine ifs_propagate_ad_c(c_self, c_dx, c_traj, c_time, c_step) bind(c,name='ifs_propagate_ad_f90')
use iso_c_binding
use model_mod
use model_list_mod
use yomtraj_oops
use trajectory_list_mod
use parkind1, only: jpim
use fields_mod
use fields_base_mod
use fields_list_mod
use datetime_mod
use datetime_tmp_mod
use pm_linked_list_mod
implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_dx
integer(kind=c_int), intent(in) :: c_traj
type(c_ptr), intent(in)    :: c_time
integer(kind=c_int64_t), intent(inout) :: c_step

class(model), pointer :: self
class(traj_type_oops), pointer :: traj
class(*), pointer :: dx
type(datetime) :: ftime
type(datetime_tmp) :: reftime
integer(kind=jpim) :: istep
character(len=21) :: cldate

call models_list%get(c_self, self)
call fields_list%get(c_dx, dx)
call traj_list%get(c_traj, traj)
call c_f_datetime(c_time, ftime)
call datetime_to_ifs(ftime, reftime%ndate, reftime%nsecs)
istep = c_step

select type(dx)
type is (fields)
  call model_stepad(self, dx, traj, reftime, istep)
type is (fields_base)
  call abor1('ifs_propagate_ad_c: unexpected fields_base')
class default
  call abor1('ifs_propagate_ad_c: unexpected type')
end select

c_step = istep

end subroutine ifs_propagate_ad_c

! ------------------------------------------------------------------------------

subroutine ifs_finalize_integration_tlm_c(c_dx) bind(c,name='ifs_finalize_integration_tlm_f90')
use iso_c_binding
use fields_base_mod
use fields_mod
use fields_list_mod
use pm_linked_list_mod
implicit none
integer(kind=c_int), intent(in) :: c_dx

class(*), pointer :: dx, dz
class(fields_base), pointer :: dx_tmp

! Convert type and replace after model run
write(nulout,*) 'ifs_finalize_integration_tlm_c',c_dx
call fields_list%get(c_dx, dx)
select type(dx)
type is (fields)
  write(nulout,*)'ifs_finalize_integration_tlm removing key = ',c_dx
  call increments_list%remove(c_dx, dx_tmp)
  call swap_type(dx,dx_tmp) 
  dz => dx_tmp
  call fields_list%replace(c_dx, dz)
class default
  call abor1('ifs_finalize_integration_tlm: unexpected input type')
end select

! Checking
call fields_list%get(c_dx, dx)
select type(dx)
type is (fields_base)
class default
  call abor1('ifs_finalize_integration_tlm: unexpected type')
end select

end subroutine ifs_finalize_integration_tlm_c

! ------------------------------------------------------------------------------

subroutine ifs_wipe_traj_c(c_traj) bind(c,name='ifs_wipe_traj_f90')
use iso_c_binding
use yomtraj_oops
use trajectory_list_mod
use trajectory_mod_oops
implicit none
integer(kind=c_int), intent(inout) :: c_traj
class(traj_type_oops), pointer :: traj

call traj_list%get(c_traj, traj)
call deallocate_trajectory_oops(traj)
call traj_list%remove(c_traj)

end subroutine ifs_wipe_traj_c

! ------------------------------------------------------------------------------

end module linear_model_mod
