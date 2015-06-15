!
! Copyright 2011 ECMWF
! 
! This software was developed at ECMWF for evaluation
! and may be used for academic and research purposes only.
! The software is provided as is without any warranty.
! 
! This software can be used, copied and modified but not
! redistributed or sold. This notice must be reproduced
! on each copy made.
!

!> Interfaces to be called from C++ for Fortran handling of IFS model

! ------------------------------------------------------------------------------

subroutine ifs_setup_c(c_conf, c_geom, c_fields,c_self) bind(c,name='ifs_setup_f90')
use iso_c_binding
use model_mod
use fields_mod, only : fields
use geometry_mod
use duration_mod
use config_mod, only : config_get_string
use logger_mod, only : logger, log_info
use parkind1, only: jprb
use ostats_mod, only : ostats
implicit none
type(c_ptr), intent(in)    :: c_conf
type(c_ptr), intent(in)    :: c_geom
type(c_ptr), intent(inout) :: c_fields
type(c_ptr), intent(inout) :: c_self
type(model), pointer :: self
type(geometry), pointer :: geom
type(fields),   pointer :: ydfields
character(len=20) :: ststep
type(duration) :: dtstep
real(kind=jprb) :: zdt
integer, parameter :: max_string_length=200 ! Yuk!
character(len=max_string_length) :: clnamelist, record

call ostats(64,0,CC='ifs_setup_c')
allocate(self)
call c_f_pointer(c_geom, geom)
call c_f_pointer(c_fields, ydfields)

ststep = config_get_string(c_conf, len(ststep), "tstep")
dtstep = trim(ststep)
zdt = duration_seconds(dtstep)

clnamelist = config_get_string(c_conf, len(clnamelist), "namelist");

write(record,*)'ifs_setup: namelists will be read from ',trim(clnamelist)
call logger(log_info, record)

call model_create(ydfields%yrsurf, self, geom, zdt, clnamelist)
c_self = c_loc(self)
call ostats(64,1)

end subroutine ifs_setup_c

! ------------------------------------------------------------------------------

subroutine ifs_delete_c(c_self) bind(c,name='ifs_delete_f90')
use iso_c_binding
use model_mod
use ostats_mod, only : ostats
implicit none
type(c_ptr), intent(inout) :: c_self
type(model), pointer       :: self

call ostats(65,0,CC='ifs_delete_c')
call c_f_pointer(c_self, self)
call model_delete(self)
write(0,*) 'WARNING - COMMENTED-OUT DEALLOCATE IN model_interface.F90'
!deallocate(self)
c_self = c_null_ptr
call ostats(65,1)

end subroutine ifs_delete_c

! ------------------------------------------------------------------------------

subroutine ifs_prepare_integration_c(c_self, c_xx) &
    & bind(c,name='ifs_prepare_integration_f90')
use iso_c_binding
use model_mod
use fields_mod
implicit none
type(c_ptr), intent(in)    :: c_self
type(c_ptr), intent(inout) :: c_xx
type(model), pointer       :: self
type(fields), pointer      :: xx

call c_f_pointer(c_self, self)
call c_f_pointer(c_xx, xx)

call model_init(self, xx)

end subroutine ifs_prepare_integration_c

! ------------------------------------------------------------------------------

subroutine ifs_propagate_c(c_self, c_fields, c_mtraj, c_xx) bind(c,name='ifs_propagate_f90')
use iso_c_binding
use model_mod
use fields_mod
use mtraj_mod, only : mtraj
implicit none
type(c_ptr), intent(in)    :: c_self
type(c_ptr), intent(inout) :: c_fields
type(c_ptr), intent(inout) :: c_mtraj
type(c_ptr), intent(inout) :: c_xx
type(model), pointer       :: self
type(fields), pointer      :: ydfields
type(mtraj ), pointer      :: ydmtraj
type(fields), pointer      :: xx

call c_f_pointer(c_self, self)
call c_f_pointer(c_fields, ydfields)
call c_f_pointer(c_mtraj,  ydmtraj )
call c_f_pointer(c_xx, xx)

call model_step(ydfields, ydmtraj, self, xx)

end subroutine ifs_propagate_c

! ------------------------------------------------------------------------------

subroutine ifs_prop_traj_c(c_self, c_xx, c_traj) bind(c,name='ifs_prop_traj_f90')
use iso_c_binding
use model_mod
use fields_mod
use mtraj_mod
implicit none
type(c_ptr), intent(in)    :: c_self
type(c_ptr), intent(inout) :: c_xx
type(c_ptr), intent(inout) :: c_traj
type(model), pointer       :: self
type(fields), pointer      :: xx
type(mtraj), pointer       :: traj

call c_f_pointer(c_self, self)
call c_f_pointer(c_xx, xx)

call model_step_traj(self, xx, traj)

c_traj = c_loc(traj)

end subroutine ifs_prop_traj_c

! ------------------------------------------------------------------------------

subroutine ifs_prepare_integration_tl_c(c_self, c_dx, c_traj) &
    & bind(c,name='ifs_prepare_integration_tl_f90')
use iso_c_binding
use model_mod
use fields_mod
use mtraj_mod
implicit none
type(c_ptr), intent(in)    :: c_self
type(c_ptr), intent(inout) :: c_dx
type(c_ptr), intent(in)    :: c_traj
type(model), pointer       :: self
type(fields), pointer      :: dx
type(mtraj), pointer       :: traj

call c_f_pointer(c_self, self)
call c_f_pointer(c_dx, dx)
call c_f_pointer(c_traj, traj)

call model_inittl(self, dx, traj)

end subroutine ifs_prepare_integration_tl_c

! ------------------------------------------------------------------------------

subroutine ifs_propagate_tl_c(c_self, c_dx, c_traj) bind(c,name='ifs_propagate_tl_f90')
use iso_c_binding
use model_mod
use fields_mod
use mtraj_mod
implicit none
type(c_ptr), intent(in)    :: c_self
type(c_ptr), intent(inout) :: c_dx
type(c_ptr), intent(in)    :: c_traj
type(model), pointer       :: self
type(fields), pointer      :: dx
type(mtraj), pointer       :: traj

call c_f_pointer(c_self, self)
call c_f_pointer(c_dx, dx)
call c_f_pointer(c_traj, traj)

call model_steptl(self, dx, traj)

end subroutine ifs_propagate_tl_c

! ------------------------------------------------------------------------------

subroutine ifs_prepare_integration_ad_c(c_self, c_dx, c_traj) &
    & bind(c,name='ifs_prepare_integration_ad_f90')
use iso_c_binding
use model_mod
use fields_mod
use mtraj_mod
implicit none
type(c_ptr), intent(in)    :: c_self
type(c_ptr), intent(inout) :: c_dx
type(c_ptr), intent(in)    :: c_traj
type(model), pointer       :: self
type(fields), pointer      :: dx
type(mtraj), pointer       :: traj

call c_f_pointer(c_self, self)
call c_f_pointer(c_dx, dx)
call c_f_pointer(c_traj, traj)

call model_initad(self, dx, traj)

end subroutine ifs_prepare_integration_ad_c

! ------------------------------------------------------------------------------

subroutine ifs_propagate_ad_c(c_self, c_dx, c_traj) bind(c,name='ifs_propagate_ad_f90')
use iso_c_binding
use model_mod
use fields_mod
use mtraj_mod
implicit none
type(c_ptr), intent(in)    :: c_self
type(c_ptr), intent(inout) :: c_dx
type(c_ptr), intent(in)    :: c_traj
type(model), pointer       :: self
type(fields), pointer      :: dx
type(mtraj), pointer       :: traj

call c_f_pointer(c_self, self)
call c_f_pointer(c_dx, dx)
call c_f_pointer(c_traj, traj)

call model_stepad(self, dx, traj)

end subroutine ifs_propagate_ad_c

! ------------------------------------------------------------------------------

subroutine ifs_wipe_traj_c(c_traj) bind(c,name='ifs_wipe_traj_f90')
use iso_c_binding
use mtraj_mod
implicit none
type(c_ptr), intent(inout) :: c_traj
type(mtraj), pointer       :: traj

call c_f_pointer(c_traj, traj)
!call traj_delete(traj)
write(0,*) 'WARNING - COMMENTED-OUT DEALLOCATE IN ifs_wipe_traj_f90'
!deallocate(traj)
c_traj = c_null_ptr

end subroutine ifs_wipe_traj_c

! ------------------------------------------------------------------------------
