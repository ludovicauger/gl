module modctlvec_interface_mod
use iso_c_binding
use parkind1, only : jpim, jprb
use control_vectors_data_mix, only : ctlvec_struct, control_vector_data_struct, &
 &                                   destroy_control_vector_data_struct
use yomcva                  , only : cva_struct, scalp_struct_type, scalp_struct,&
 &                                   cva_data_type, cva_data
use jb_control_vectors_mod
use modctlvec_llist_mod
private


! ------------------------------------------------------------------------------
contains
! ------------------------------------------------------------------------------

! ------------------------------------------------------------------------------
!> Interfaces to be called from C++ for Fortran handling of model modctlvec
! ------------------------------------------------------------------------------

subroutine ifs_modctlvec_create_c(c_self,c_geom,c_bmat) bind(c,name='ifs_modctlvec_create_f90')
use geometry_mod
use geometry_interface_mod
use error_covariance_3d_mod, only : error_covariance_3d
use error_covariance_3d_interface_mod
implicit none
integer(kind=c_int), intent(inout) :: c_self
integer(kind=c_int), intent(in)    :: c_geom !< Geometry, not used
integer(kind=c_int), intent(in)    :: c_bmat

type(jb_control_vector),pointer  :: self
type(geometry)  , pointer :: geom
type(error_covariance_3d), pointer :: bmat

allocate(self)
call modctlvec_list%add(c_self,self)
self=>get_modctlvec(c_self)
geom=>get_geometry(c_geom)
bmat=>get_error_covariance_3d(c_bmat)

ctlvec_struct => bmat%cds
call allocate_jb_ctlvec(self)

end subroutine ifs_modctlvec_create_c

! ------------------------------------------------------------------------------


subroutine ifs_modctlvec_delete_c(c_self) bind(c,name='ifs_modctlvec_delete_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self

type(jb_control_vector),pointer :: self

self=>get_modctlvec(c_self)

call deallocate_jb_ctlvec(self)
call modctlvec_list%remove(c_self)
c_self = 0

end subroutine ifs_modctlvec_delete_c

! ------------------------------------------------------------------------------

subroutine ifs_modctlvec_zero_c(c_self) bind(c,name='ifs_modctlvec_zero_f90')
implicit none
integer(kind=c_int), intent(in) :: c_self

type(jb_control_vector),pointer :: self
integer(kind=jpim) :: jj

self=>get_modctlvec(c_self)

do jj=1,size(self%data)
  self%data(jj) = 0.0_jprb
enddo

end subroutine ifs_modctlvec_zero_c

! ------------------------------------------------------------------------------

subroutine ifs_modctlvec_random_c(c_self) bind(c,name='ifs_modctlvec_random_f90')
implicit none
integer(kind=c_int), intent(in) :: c_self

type(jb_control_vector),pointer :: self
integer(kind=jpim) :: jj

self=>get_modctlvec(c_self)

call abor1(' ifs_modctlvec_random_c:not implemented')

end subroutine ifs_modctlvec_random_c

! ------------------------------------------------------------------------------

subroutine ifs_modctlvec_copy_c(c_self,c_rhs) bind(c,name='ifs_modctlvec_copy_f90')
implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_rhs

type(jb_control_vector),pointer :: self
type(jb_control_vector),pointer :: rhs

self=>get_modctlvec(c_self)
rhs=>get_modctlvec(c_rhs)

self = rhs

end subroutine ifs_modctlvec_copy_c

! ------------------------------------------------------------------------------

subroutine ifs_modctlvec_self_add_c(c_self,c_rhs) bind(c,name='ifs_modctlvec_self_add_f90')
implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_rhs

type(jb_control_vector),pointer :: self
type(jb_control_vector),pointer :: rhs
integer(kind=jpim) :: jj

self=>get_modctlvec(c_self)
rhs=>get_modctlvec(c_rhs)

call self_add_jbcv(self,rhs)

end subroutine ifs_modctlvec_self_add_c

! ------------------------------------------------------------------------------

subroutine ifs_modctlvec_self_sub_c(c_self,c_rhs) bind(c,name='ifs_modctlvec_self_sub_f90')
implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_rhs

type(jb_control_vector),pointer :: self
type(jb_control_vector),pointer :: rhs
integer(kind=jpim) :: jj

self=>get_modctlvec(c_self)
rhs=>get_modctlvec(c_rhs)

do jj=1,size(self%data)
  self%data(jj) = self%data(jj)-rhs%data(jj)
enddo

end subroutine ifs_modctlvec_self_sub_c

! ------------------------------------------------------------------------------

subroutine ifs_modctlvec_self_mul_c(c_self,c_zz) bind(c,name='ifs_modctlvec_self_mul_f90')
implicit none
integer(kind=c_int), intent(in) :: c_self
real(c_double), intent(in) :: c_zz

type(jb_control_vector),pointer :: self
real(kind=jprb) :: zz
integer(kind=jpim) :: jj

zz = c_zz
self=>get_modctlvec(c_self)
do jj=1,size(self%data)
  self%data(jj) = self%data(jj)*zz
enddo

end subroutine ifs_modctlvec_self_mul_c

! ------------------------------------------------------------------------------

subroutine ifs_modctlvec_axpy_c(c_self,c_zz,c_rhs) bind(c,name='ifs_modctlvec_axpy_f90')
implicit none
integer(kind=c_int), intent(in) :: c_self
real(c_double), intent(in) :: c_zz
integer(kind=c_int), intent(in) :: c_rhs

type(jb_control_vector),pointer :: self
type(jb_control_vector),pointer :: rhs
real(kind=jprb) :: zz
integer(kind=jpim) :: jj

self=>get_modctlvec(c_self)
rhs=>get_modctlvec(c_rhs)
zz = c_zz

do jj=1,size(self%data)
  self%data(jj) = self%data(jj)+zz*rhs%data(jj)
enddo

end subroutine ifs_modctlvec_axpy_c

! ------------------------------------------------------------------------------

subroutine ifs_modctlvec_dot_prod_c(c_ctv1,c_ctv2,c_bmat,c_prod) bind(c,name='ifs_modctlvec_dot_prod_f90')
use error_covariance_3d_mod, only : error_covariance_3d
use error_covariance_3d_interface_mod
implicit none
integer(kind=c_int), intent(in)  :: c_ctv1
integer(kind=c_int), intent(in)  :: c_ctv2
integer(kind=c_int), intent(in)  :: c_bmat
real(c_double)     , intent(out) :: c_prod

real(kind=jprb) :: zz
type(jb_control_vector),pointer :: ctv1
type(jb_control_vector),pointer :: ctv2
type(error_covariance_3d), pointer :: bmat

ctv1=>get_modctlvec(c_ctv1)
ctv2=>get_modctlvec(c_ctv2)
bmat=>get_error_covariance_3d(c_bmat)

zz = dot_product(ctv1,ctv2,bmat%scs%yscalp%initcv)

c_prod = zz
    
end subroutine ifs_modctlvec_dot_prod_c

! ------------------------------------------------------------------------------

subroutine ifs_modctlvec_schur_prod_c(c_self,c_rhs) bind(c,name='ifs_modctlvec_schur_prod_f90')
implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_rhs

type(jb_control_vector),pointer :: self
type(jb_control_vector),pointer :: rhs
integer(kind=jpim) :: jj


self=>get_modctlvec(c_self)
rhs=>get_modctlvec(c_rhs)

do jj=1,size(self%data)
  self%data(jj) = self%data(jj)*rhs%data(jj)
enddo

end subroutine ifs_modctlvec_schur_prod_c

! ------------------------------------------------------------------------------


!!$subroutine ifs_modctlvec_change_resol_c(c_ctv,c_rhs) bind(c,name='ifs_modctlvec_change_resol_f90')
!!$implicit none
!!$integer(kind=c_int), intent(in) :: c_ctv
!!$integer(kind=c_int), intent(in) :: c_rhs
!!$class(*),pointer :: this_ctv=>null()
!!$class(*),pointer :: this_rhs=>null()
!!$
!!$call modctlvec_list%get(c_ctv,this_ctv)
!!$call modctlvec_list%get(c_rhs,this_rhs)
!!$
!!$select type(ctv => this_ctv)
!!$type is (jb_control_vector)
!!$  select type(rhs => this_rhs)
!!$  type is (jb_control_vector)
!!$    call modctlvec_change_resol(ctv,rhs)
!!$  class default
!!$    call abor1(' ifs_modctlvec_change_resol_c: unexpected type 1')
!!$  end select
!!$type is (modctlvec_base)
!!$  select type(rhs => this_rhs)
!!$  type is (modctlvec_base)
!!$    call ctv%modctlvec_copy(rhs)
!!$  class default
!!$    call abor1(' ifs_modctlvec_change_resol_c: unexpected type 2')
!!$  end select
!!$class default
!!$  call abor1(' ifs_modctlvec_change_resol_c: unexpected type 3')
!!$end select
!!$
!!$end subroutine ifs_modctlvec_change_resol_c

! ------------------------------------------------------------------------------

!!$subroutine ifs_modctlvec_read_file_c(c_fld,c_conf,c_dt,cstep) bind(c,name='ifs_modctlvec_read_file_f90')
!!$use parkind1, only : jpim
!!$use datetime_mod
!!$use datetime_tmp_mod
!!$use fckit_configuration_module
!!$
!!$implicit none
!!$integer(kind=c_int), intent(in) :: c_fld  !< Modctlvec
!!$type(c_ptr), intent(in)    :: c_conf !< Configuration
!!$! The DateTime pointer is intent(in) but the DateTime value can change...
!!$type(c_ptr), intent(in)    :: c_dt   !< DateTime
!!$integer(kind=c_int64_t), intent(inout) :: cstep  !< Forecast step
!!$
!!$type(datetime) :: fdate
!!$type(datetime_tmp) :: dtime
!!$class(*),pointer :: this_fld=>null()
!!$logical :: lexp
!!$integer(kind=jpim) :: ifile, istep
!!$character(len=4) :: sexp
!!$character(len=21) :: cldate
!!$type(fckit_configuration) :: yconfig
!!$
!!$call modctlvec_list%get(c_fld,this_fld)
!!$
!!$ifile = config_get_int(c_conf, "ifile")
!!$ if(.not.yconfig%get("sexp",sexp)) call abor1('ifs_modctlvec_read_file_c : experiment name missing')
!!$
!!$!call c_f_datetime(c_dt, fdate)
!!$!call datetime_to_ifs(fdate, dtime%ndate, dtime%nsecs)
!!$dtime%ndate = 0
!!$dtime%nsecs = 0
!!$
!!$select type(fld => this_fld)
!!$type is (jb_control_vector)
!!$  call read_modctlvec(fld, ifile, dtime, istep, sexp)
!!$class default
!!$  call abor1(' ifs_modctlvec_read_file_c: unexpected type ')
!!$end select
!!$
!!$call c_f_datetime(c_dt, fdate)
!!$call datetime_from_ifs(fdate, dtime%ndate, dtime%nsecs)
!!$cstep = istep
!!$
!!$end subroutine ifs_modctlvec_read_file_c

! ------------------------------------------------------------------------------

!!$subroutine ifs_modctlvec_write_file_c(c_fld,c_conf,c_dt,cstep,anoffset) bind(c,name='ifs_modctlvec_write_file_f90')
!!$use parkind1, only : jpim
!!$use datetime_mod
!!$use datetime_tmp_mod
!!$use fckit_log_module, only : log
!!$use fckit_configuration_module
!!$
!!$implicit none
!!$integer(kind=c_int), intent(in) :: c_fld  !< Modctlvec
!!$type(c_ptr), intent(in) :: c_conf !< Configuration
!!$type(c_ptr), intent(in) :: c_dt   !< DateTime
!!$integer(kind=c_int64_t), intent(in) :: cstep  !< Forecast step
!!$integer(kind=c_int64_t), intent(in) :: anoffset  !< Forecast step
!!$
!!$class(*),pointer :: this_fld=>null()
!!$type(datetime) :: fdate
!!$type(datetime_tmp) :: dtime
!!$integer(kind=jpim) :: istep
!!$integer(kind=jpim) :: i_anoffset
!!$character(len=21) :: cldate
!!$character(len=:),allocatable :: clnamelist
!!$integer(kind=jpim),save :: invocation=0
!!$character(len=32) :: clfname
!!$type(fckit_configuration) :: yconfig
!!$
!!$yconfig = fckit_configuration(c_conf)
!!$call modctlvec_list%get(c_fld,this_fld)
!!$call c_f_datetime(c_dt, fdate)
!!$call datetime_to_ifs(fdate, dtime%ndate, dtime%nsecs)
!!$
!!$select type(fld => this_fld)
!!$type is (jb_control_vector)
!!$  istep = cstep
!!$  i_anoffset = anoffset
!!$  if(.not.yconfig%get("namelist",clnamelist)) call abor1('ifs_modctlvec_write_file_c : namelist name missing')
!!$  call write_modctlvec_fp(fld, dtime, istep,clnamelist,i_anoffset)
!!$type is (modctlvec_base)
!!$  write(clfname,'(a,i2.2)') 'OOPS_increment_',invocation
!!$  call fld%modctlvec_write(cdfname=trim(clfname))
!!$  invocation=invocation+1
!!$class default
!!$  call abor1(' ifs_modctlvec_write_file_c: unexpected type ')
!!$end select
!!$
!!$end subroutine ifs_modctlvec_write_file_c

! ------------------------------------------------------------------------------

end module modctlvec_interface_mod
