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

subroutine ifs_field_create_c(c_self, c_geom, c_mtraj,  c_vars) bind(c,name='ifs_field_create_f90')
use iso_c_binding
use fields_mod
use mtraj_mod, only : mtraj
use geometry_mod
use variables_mod
use ostats_mod, only : ostats
implicit none
type(c_ptr), intent(inout) :: c_self
type(c_ptr), intent(in)    :: c_geom !< Geometry
type(c_ptr), intent(inout) :: c_mtraj
type(c_ptr), intent(in)    :: c_vars !< List of variables

type(fields), pointer :: self
type(geometry), pointer :: geom
type(mtraj),    pointer :: ydmtraj
type(variables), pointer :: vars

call c_f_pointer(c_geom,geom)
call c_f_pointer(c_vars,vars)
allocate(self)

call ostats(1,0,CC='ifs_field_create_c')
call fields_create(self, geom, vars, ydmtraj%yrgmv5)
call ostats(1,1)

c_self = c_loc(self)

end subroutine ifs_field_create_c

! ------------------------------------------------------------------------------

subroutine ifs_field_delete_c(c_self) bind(c,name='ifs_field_delete_f90')
use iso_c_binding
use fields_mod
use ostats_mod, only : ostats
implicit none
type(c_ptr), intent(inout) :: c_self
type(fields), pointer :: self

call c_f_pointer(c_self,self)

call ostats(2,0,CC='ifs_field_delete_c')
call fields_delete(self)
call ostats(2,1)

write(0,*) 'WARNING - COMMENTED-OUT DEALLOCATE IN fields_interface.F90'
!deallocate(self)
c_self = c_null_ptr

end subroutine ifs_field_delete_c

! ------------------------------------------------------------------------------

subroutine ifs_field_zero_c(c_self) bind(c,name='ifs_field_zero_f90')
use iso_c_binding
use fields_mod
use ostats_mod, only : ostats
implicit none
type(c_ptr), intent(inout) :: c_self
type(fields), pointer :: self

call c_f_pointer(c_self,self)

call ostats(3,0,CC='ifs_field_zero_c')
call fields_zeros(self)
call ostats(3,1)

end subroutine ifs_field_zero_c

! ------------------------------------------------------------------------------

subroutine ifs_field_copy_c(c_self,c_rhs) bind(c,name='ifs_field_copy_f90')
use iso_c_binding
use fields_mod
use ostats_mod, only : ostats
implicit none
type(c_ptr), intent(inout) :: c_self
type(c_ptr), intent(in)    :: c_rhs

type(fields), pointer :: self
type(fields), pointer :: rhs
call c_f_pointer(c_self,self)
call c_f_pointer(c_rhs ,rhs)

call ostats(4,0,CC='ifs_field_copy_c')
call fields_copy(self, rhs)
call ostats(4,1)

end subroutine ifs_field_copy_c

! ------------------------------------------------------------------------------

subroutine ifs_field_self_add_c(c_self,c_rhs) bind(c,name='ifs_field_self_add_f90')
use iso_c_binding
use fields_mod
use ostats_mod, only : ostats
implicit none
type(c_ptr), intent(inout) :: c_self
type(c_ptr), intent(in)    :: c_rhs

type(fields), pointer :: self
type(fields), pointer :: rhs
call c_f_pointer(c_self,self)
call c_f_pointer(c_rhs ,rhs)

call ostats(5,0,CC='ifs_field_self_add_c')
call fields_add(self,rhs)
call ostats(5,1)

end subroutine ifs_field_self_add_c

! ------------------------------------------------------------------------------

subroutine ifs_field_self_sub_c(c_self,c_rhs) bind(c,name='ifs_field_self_sub_f90')
use iso_c_binding
use fields_mod
use ostats_mod, only : ostats
implicit none
type(c_ptr), intent(inout) :: c_self
type(c_ptr), intent(in)    :: c_rhs

type(fields), pointer :: self
type(fields), pointer :: rhs
call c_f_pointer(c_self,self)
call c_f_pointer(c_rhs ,rhs)

call ostats(6,0,CC='ifs_field_self_sub_c')
call fields_sub(self,rhs)
call ostats(6,1)

end subroutine ifs_field_self_sub_c

! ------------------------------------------------------------------------------

subroutine ifs_field_self_mul_c(c_self,c_zz) bind(c,name='ifs_field_self_mul_f90')
use iso_c_binding
use fields_mod
use parkind1, only: jprb
use ostats_mod, only : ostats
implicit none
type(c_ptr), intent(inout) :: c_self
real(c_double), intent(in) :: c_zz
type(fields), pointer :: self
real(kind=jprb) :: zz

call c_f_pointer(c_self,self)
zz = c_zz

call ostats(7,0,CC='ifs_field_self_mul_c')
call fields_mul(self,zz)
call ostats(7,1)

end subroutine ifs_field_self_mul_c

! ------------------------------------------------------------------------------

subroutine ifs_field_axpy_c(c_self,c_zz,c_rhs) bind(c,name='ifs_field_axpy_f90')
use iso_c_binding
use fields_mod
use parkind1, only: jprb
use ostats_mod, only : ostats
implicit none
type(c_ptr), intent(inout) :: c_self
real(c_double), intent(in) :: c_zz
type(c_ptr), intent(in)    :: c_rhs

type(fields), pointer :: self
type(fields), pointer :: rhs
real(kind=jprb) :: zz

call c_f_pointer(c_self,self)
call c_f_pointer(c_rhs ,rhs)
zz = c_zz

call ostats(8,0,CC='ifs_field_axpy_c')
call fields_axpy(self,zz,rhs)
call ostats(8,1)

end subroutine ifs_field_axpy_c

! ------------------------------------------------------------------------------

subroutine ifs_field_dot_prod_c(c_fld1,c_fld2,c_prod) bind(c,name='ifs_field_dot_prod_f90')
use iso_c_binding
use fields_mod
use parkind1, only: jprb
use ostats_mod, only : ostats
implicit none
type(c_ptr), intent(in)     :: c_fld1, c_fld2
real(c_double), intent(out) :: c_prod
real(kind=jprb) :: zz
type(fields), pointer :: fld1, fld2

call c_f_pointer(c_fld1,fld1)
call c_f_pointer(c_fld2,fld2)

call ostats(9,0,CC='ifs_field_dot_prod_c')
call fields_dot_prod(fld1,fld2,zz)
call ostats(9,1)

c_prod = zz

end subroutine ifs_field_dot_prod_c

! ------------------------------------------------------------------------------

subroutine ifs_field_schur_prod_c(c_fld1,c_fld2) bind(c,name='ifs_field_schur_prod_f90')
use iso_c_binding
use fields_mod
implicit none
type(c_ptr), intent(inout) :: c_fld1
type(c_ptr), intent(in)    :: c_fld2
type(fields), pointer :: fld1, fld2

call c_f_pointer(c_fld1,fld1)
call c_f_pointer(c_fld2,fld2)

call fields_schur_prod(fld1,fld2)

end subroutine ifs_field_schur_prod_c

! ------------------------------------------------------------------------------

subroutine ifs_field_add_incr_c(c_self,c_rhs) bind(c,name='ifs_field_add_incr_f90')
use iso_c_binding
use fields_mod
use ostats_mod, only : ostats
implicit none
type(c_ptr), intent(inout) :: c_self
type(c_ptr), intent(in)    :: c_rhs
type(fields), pointer :: self
type(fields), pointer :: rhs

call c_f_pointer(c_self,self)
call c_f_pointer(c_rhs ,rhs)

call ostats(10,0,CC='ifs_field_add_incr_c')
call fields_add_incr(self,rhs)
call ostats(10,1)

end subroutine ifs_field_add_incr_c

! ------------------------------------------------------------------------------

subroutine ifs_field_diff_incr_c(c_lhs,c_x1,c_x2) bind(c,name='ifs_field_diff_incr_f90')
use iso_c_binding
use fields_mod
use ostats_mod, only : ostats
implicit none
type(c_ptr), intent(inout) :: c_lhs
type(c_ptr), intent(in)    :: c_x1
type(c_ptr), intent(in)    :: c_x2
type(fields), pointer :: lhs
type(fields), pointer :: x1
type(fields), pointer :: x2

call c_f_pointer(c_lhs,lhs)
call c_f_pointer(c_x1 ,x1)
call c_f_pointer(c_x2 ,x2)

call ostats(11,0,'ifs_field_diff_incr_c')
call fields_diff_incr(lhs,x1,x2)
call ostats(11,1)

end subroutine ifs_field_diff_incr_c

! ------------------------------------------------------------------------------

subroutine ifs_field_change_resol_c(c_fld,c_rhs) bind(c,name='ifs_field_change_resol_f90')
use iso_c_binding
use fields_mod
use ostats_mod, only : ostats
implicit none
type(c_ptr), intent(inout) :: c_fld
type(c_ptr), intent(in)    :: c_rhs
type(fields), pointer :: fld, rhs

call c_f_pointer(c_fld,fld)
call c_f_pointer(c_rhs,rhs)

call ostats(13,0,'ifs_field_change_resol_c')
call fields_change_resol(fld,rhs)
call ostats(13,1)

end subroutine ifs_field_change_resol_c

! ------------------------------------------------------------------------------

subroutine ifs_field_read_file_c(c_fld, c_fields, c_mtraj, c_conf, c_dt) bind(c,name='ifs_field_read_file_f90')
use iso_c_binding
use fields_mod
use mtraj_mod, only : mtraj
use ostats_mod, only : ostats
use fields_io_mod
use config_mod
use datetime_mod
use logger_mod, only : logger, log_info

implicit none
type(c_ptr), intent(inout) :: c_fld  !< Fields
type(c_ptr), intent(inout) :: c_fields
type(c_ptr), intent(inout) :: c_mtraj
type(c_ptr), intent(in)    :: c_conf !< Configuration
type(c_ptr), intent(inout) :: c_dt   !< DateTime

type(fields), pointer :: fld
type(fields), pointer :: ydfields
type(mtraj ), pointer :: ydmtraj
type(datetime) :: fdate
logical :: lexp
integer :: ifile
character(len=20) :: sdate
character(len=4) :: sexp

call ostats(14,0,'ifs_field_read_file_c')

call c_f_pointer(c_fld,fld)
call c_f_pointer(c_fields,ydfields)
call c_f_pointer(c_mtraj , ydmtraj)
call c_f_datetime(c_dt, fdate)

ifile = config_get_int(c_conf, "ifile")

lexp = config_element_exists(c_conf, "expver")
if (lexp) then
  sexp = config_get_string(c_conf, len(sexp), "expver")
  call read_file(ydfields, ydmtraj, fld, ifile, sexp)
else
  call read_file(ydfields, ydmtraj, fld, ifile)
endif

! Valid date should come from data inside file being read !
sdate = config_get_string(c_conf, len(sdate), "date")
! Valid date should come from data inside file being read !
call logger(log_info,'validity date is; '''//sdate//'''')
call datetime_set(sdate, fdate)

call ostats(14,1)

end subroutine ifs_field_read_file_c

! ------------------------------------------------------------------------------

subroutine ifs_field_write_file_c(c_fld, c_fields, c_mtraj, c_conf, c_dt) bind(c,name='ifs_field_write_file_f90')
use iso_c_binding
use fields_mod
use mtraj_mod, only : mtraj
use fields_io_mod
use ostats_mod, only : ostats
use datetime_mod

implicit none
type(c_ptr), intent(in) :: c_fld  !< Fields
type(c_ptr), intent(inout) :: c_fields
type(c_ptr), intent(inout) :: c_mtraj
type(c_ptr), intent(in) :: c_conf !< Configuration
type(c_ptr), intent(in) :: c_dt   !< DateTime

type(fields), pointer :: fld
type(fields), pointer :: ydfields
type(mtraj ), pointer :: ydmtraj
type(datetime) :: fdate

call c_f_pointer(c_fld,fld)
call c_f_pointer(c_fields,ydfields)
call c_f_pointer(c_mtraj , ydmtraj)
call c_f_datetime(c_dt, fdate)

call ostats(15,0,'ifs_field_write_file_c')
call write_file(ydfields, ydmtraj%yrgfl5, fld)
call ostats(15,1)

end subroutine ifs_field_write_file_c

! ------------------------------------------------------------------------------

subroutine ifs_field_gpnorm_c(c_fld,cglen,cgrep) bind(c,name='ifs_field_gpnorm_f90')
use iso_c_binding
use string_f_c_mod
use fields_mod
use ostats_mod, only : ostats
implicit none
type(c_ptr), intent(in) :: c_fld
integer(c_int), intent(in) :: cglen
character(kind=c_char, len=1), intent(in) :: cgrep(cglen)
type(fields), pointer :: fld
integer, parameter :: max_string_length=100 ! Yuk!
character(len=max_string_length) :: clgrep  !< Horrible

call c_f_string(cgrep,clgrep)
call c_f_pointer(c_fld,fld)

call ostats(16,0,'ifs_field_gpnorm_c')
call fields_gpnorm(fld,trim(clgrep))
call ostats(16,1)

end subroutine ifs_field_gpnorm_c

! ------------------------------------------------------------------------------

subroutine ifs_field_interp_c(c_fld, c_fields,c_locs,c_gom) bind(c,name='ifs_field_interp_f90')
use iso_c_binding
use fields_mod
use fields_interp_mod
use locations_mod
use GOM_MOD, ONLY : TYPE_GOM
use ostats_mod, only : ostats
implicit none
real*8 tt,timef
type(c_ptr), intent(in)    :: c_fld
type(c_ptr), intent(inout) :: c_fields
type(c_ptr), intent(in)    :: c_locs
type(c_ptr), intent(inout) :: c_gom
type(fields), pointer :: fld
type(fields), pointer :: ydfields
type(locations), pointer :: locs
type(TYPE_GOM), pointer :: gom

call c_f_pointer(c_fld,fld)
call c_f_pointer(c_fields,ydfields)
call c_f_pointer(c_locs,locs)
call c_f_pointer(c_gom,gom)

call ostats(17,0,'ifs_field_interp_c')
call fields_interp(ydfields%yrgmv, ydfields%yrsurf, fld, locs, gom)
call ostats(17,1)

end subroutine ifs_field_interp_c

! ------------------------------------------------------------------------------

subroutine ifs_field_interp_tl_c(c_fld, c_fields, c_mtraj,c_locs,c_gom) bind(c,name='ifs_field_interp_tl_f90')
use iso_c_binding
use fields_mod
use mtraj_mod, only : mtraj
use fields_interp_mod
use locations_mod
use GOM_MOD, ONLY : TYPE_GOM
use ostats_mod, only : ostats
implicit none
type(c_ptr), intent(in)    :: c_fld
type(c_ptr), intent(inout) :: c_fields
type(c_ptr), intent(inout) :: c_mtraj
type(c_ptr), intent(in)    :: c_locs
type(c_ptr), intent(inout) :: c_gom
type(fields), pointer :: fld
type(fields), pointer :: ydfields
type(mtraj ), pointer :: ydmtraj
type(locations), pointer :: locs
type(TYPE_GOM), pointer :: gom

call c_f_pointer(c_fld,fld)
call c_f_pointer(c_fields,ydfields)
call c_f_pointer(c_mtraj ,ydmtraj )
call c_f_pointer(c_locs,locs)
call c_f_pointer(c_gom,gom)

call ostats(18,0,'ifs_field_interp_tl_c')
call fields_interp_tl(ydmtraj, ydfields%yrgmv, ydfields%yrsurf, fld, locs, gom)
call ostats(18,1)

end subroutine ifs_field_interp_tl_c

! ------------------------------------------------------------------------------

subroutine ifs_field_interp_ad_c(c_fld, c_fields, c_mtraj,c_locs,c_gom) bind(c,name='ifs_field_interp_ad_f90')
use iso_c_binding
use fields_mod
use mtraj_mod, only : mtraj
use fields_interp_mod
use locations_mod
use GOM_MOD, ONLY : TYPE_GOM
use ostats_mod, only : ostats
implicit none
type(c_ptr), intent(inout) :: c_fld
type(c_ptr), intent(inout) :: c_fields
type(c_ptr), intent(inout) :: c_mtraj
type(c_ptr), intent(in)    :: c_locs
type(c_ptr), intent(in)    :: c_gom
type(fields), pointer :: fld
type(fields), pointer :: ydfields
type(mtraj ), pointer :: ydmtraj
type(locations), pointer :: locs
type(TYPE_GOM), pointer :: gom

call c_f_pointer(c_fld,fld)
call c_f_pointer(c_fields,ydfields)
call c_f_pointer(c_mtraj ,ydmtraj )
call c_f_pointer(c_locs,locs)
call c_f_pointer(c_gom,gom)

call ostats(19,0,'ifs_field_interp_ad_c')
call fields_interp_ad(ydmtraj, ydfields%yrgmv, ydfields%yrsurf, fld, locs, gom)
call ostats(19,1)

end subroutine ifs_field_interp_ad_c

! ------------------------------------------------------------------------------
