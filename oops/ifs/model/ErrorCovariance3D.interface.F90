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

!> Interfaces to be called from C++ for Fortran handling of model fields

! ------------------------------------------------------------------------------

subroutine ifs_error_covariance_3d_setup_c(c_self, c_conf, c_geom, c_fields, c_mtraj) &
         & bind(c,name='ifs_error_covariance_3d_setup_f90')
use iso_c_binding
use config_mod, only : config_get_string
use error_covariance_3d_mod, only : error_covariance_3d, create
use geometry_mod, only : geometry
use logger_mod, only : logger, log_info
use ostats_mod, only : ostats
use fields_mod, only : fields
use mtraj_mod,  only : mtraj

implicit none
type(c_ptr), intent(inout) :: c_self
type(c_ptr), intent(in)    :: c_conf  !< Configuration
type(c_ptr), intent(in)    :: c_geom  !< Geometry
type(c_ptr), intent(inout) :: c_fields
type(c_ptr), intent(inout) :: c_mtraj

type(error_covariance_3d), pointer :: self
type(geometry),  pointer :: geom
type(fields), pointer    :: ydfields
type(mtraj),  pointer    :: ydmtraj

integer, parameter :: max_string_length=200 ! Yuk!
character(len=max_string_length) :: clnamelist, record

call c_f_pointer(c_geom,geom)
call c_f_pointer(c_fields,ydfields)
call c_f_pointer(c_mtraj,ydmtraj)
allocate(self)

clnamelist = config_get_string(c_conf, len(clnamelist), "namelist");

write(record,*)'ifs_error_covariance_3d_setup: namelists will be read from ', &
             & trim(clnamelist)
call logger(log_info, record)

call ostats(41,0,CC='ifs_error_covariance_3d_setup_c')
call create(ydfields, ydmtraj, self, geom, clnamelist)
call ostats(41,1)

c_self = c_loc(self)

return
end subroutine ifs_error_covariance_3d_setup_c

! ------------------------------------------------------------------------------

subroutine ifs_error_covariance_3d_delete_c(c_self) &
         & bind(c,name='ifs_error_covariance_3d_delete_f90')
use iso_c_binding
use error_covariance_3d_mod
use ostats_mod, only : ostats

implicit none
type(c_ptr), intent(inout) :: c_self
type(error_covariance_3d), pointer :: self

call ostats(42,0,CC='ifs_error_covariance_3d_delete_c')
call c_f_pointer(c_self,self)
call ostats(42,1)

call delete(self)

write(0,*) 'WARNING - COMMENTED-OUT DEALLOCATE IN error_covariance_3d_interface.F90'
!deallocate(self)
c_self = c_null_ptr

return
end subroutine ifs_error_covariance_3d_delete_c

! ------------------------------------------------------------------------------

subroutine ifs_error_covariance_3d_linearize_c(c_self, c_xb, c_resol) &
         & bind(c,name='ifs_error_covariance_3d_linearize_f90')
use iso_c_binding
use error_covariance_3d_mod
use geometry_mod
use fields_mod

implicit none
type(c_ptr), intent(in)    :: c_self
type(c_ptr), intent(in)    :: c_xb
type(c_ptr), intent(inout) :: c_resol
type(error_covariance_3d), pointer :: self
type(fields), pointer :: xb
type(geometry), pointer :: geom

call c_f_pointer(c_self, self)
call c_f_pointer(c_xb, xb)
call c_f_pointer(c_resol, geom)

call linearize(self, xb, geom)

end subroutine ifs_error_covariance_3d_linearize_c

! ------------------------------------------------------------------------------

subroutine ifs_error_covariance_3d_mult_c(c_self, c_fields, c_mtraj, c_dx1, c_dx2) &
         & bind(c,name='ifs_error_covariance_3d_mult_f90')
use iso_c_binding
use error_covariance_3d_mod
use fields_mod
use mtraj_mod, only  : mtraj
use ostats_mod, only : ostats

implicit none
type(c_ptr), intent(in)    :: c_self
type(c_ptr), intent(inout) :: c_fields
type(c_ptr), intent(inout) :: c_mtraj
type(c_ptr), intent(in)    :: c_dx1
type(c_ptr), intent(inout) :: c_dx2
type(error_covariance_3d), pointer :: self
type(fields), pointer :: ydfields
type(mtraj ), pointer :: ydmtraj
type(fields), pointer :: dx1
type(fields), pointer :: dx2

call c_f_pointer(c_self,self)
call c_f_pointer(c_fields,ydfields)
call c_f_pointer(c_mtraj, ydmtraj)
call c_f_pointer(c_dx1,dx1)
call c_f_pointer(c_dx2,dx2)

call ostats(43,0,CC='ifs_error_covariance_3d_mult_c')
call mult(ydmtraj,ydfields%yrgfl,ydfields%yrgmv,self,dx1,dx2)
call ostats(43,1)

end subroutine ifs_error_covariance_3d_mult_c

! ------------------------------------------------------------------------------

subroutine ifs_error_covariance_3d_invmult_c(c_self, c_dx1, c_dx2) &
         & bind(c,name='ifs_error_covariance_3d_invmult_f90')
use iso_c_binding
use error_covariance_3d_mod
use fields_mod
use ostats_mod, only : ostats

implicit none
type(c_ptr), intent(in)    :: c_self
type(c_ptr), intent(in)    :: c_dx1
type(c_ptr), intent(inout) :: c_dx2
type(error_covariance_3d), pointer :: self
type(fields), pointer :: dx1
type(fields), pointer :: dx2

call c_f_pointer(c_self,self)
call c_f_pointer(c_dx1,dx1)
call c_f_pointer(c_dx2,dx2)

call ostats(44,0,CC='ifs_error_covariance_3d_invmult_c')
call invmult(self,dx1,dx2)
call ostats(44,1)

end subroutine ifs_error_covariance_3d_invmult_c

! ------------------------------------------------------------------------------

subroutine ifs_error_covariance_3d_randomize_c(c_self, c_xx) &
         & bind(c,name='ifs_error_covariance_3d_randomize_f90')
use iso_c_binding
use error_covariance_3d_mod
use fields_mod

implicit none
type(c_ptr), intent(in)    :: c_self
type(c_ptr), intent(inout) :: c_xx
type(error_covariance_3d), pointer :: self
type(fields), pointer :: xx

call c_f_pointer(c_self,self)
call c_f_pointer(c_xx,xx)

call randomize(self, xx)

end subroutine ifs_error_covariance_3d_randomize_c

! ------------------------------------------------------------------------------
