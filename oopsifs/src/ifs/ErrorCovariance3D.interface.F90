module  error_covariance_3d_interface_mod
!> Interfaces to be called from C++ for Fortran handling of error covariance
use iso_c_binding
use parkind1
use pm_linked_list_mod
use error_covariance_3d_mod
implicit none
save

type(pm_linked_list) :: error_covariance_3d_list

private
public :: get_error_covariance_3d
contains
! ------------------------------------------------------------------------------

subroutine ifs_error_covariance_3d_setup_c(c_self, c_conf, c_geom) &
         & bind(c,name='ifs_error_covariance_3d_setup_f90')
use fckit_configuration_module
use fckit_log_module, only : log

implicit none
integer(kind=c_int), intent(inout) :: c_self
type(c_ptr), intent(in)            :: c_conf  !< Configuration
integer(kind=c_int), intent(in)    :: c_geom  !< Geometry not used

type(error_covariance_3d) :: template
type(error_covariance_3d), pointer :: self

character(len=:),allocatable :: clnamelist
type(fckit_configuration) :: yconfig

yconfig = fckit_configuration(c_conf)
if(.not.yconfig%get("namelist",clnamelist)) call abor1('ifs_error_covariance_3d_setup_c : namelist name missing')
call log%info('ifs_error_covariance_3d_setup: namelists will be read from '//clnamelist)

call error_covariance_3d_list%add(c_self,template)
self=>get_error_covariance_3d(c_self)

call self%create(clnamelist)

end subroutine ifs_error_covariance_3d_setup_c

! ------------------------------------------------------------------------------

subroutine ifs_error_covariance_3d_delete_c(c_self) &
         & bind(c,name='ifs_error_covariance_3d_delete_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self
type(error_covariance_3d), pointer :: self

self=>get_error_covariance_3d(c_self)
call self%delete()
call error_covariance_3d_list%remove(c_self)
c_self = 0

end subroutine ifs_error_covariance_3d_delete_c

! ------------------------------------------------------------------------------

subroutine ifs_error_covariance_3d_linearize_c(c_self, c_xb ,c_fg, c_resol, c_conf) &
         & bind(c,name='ifs_error_covariance_3d_linearize_f90')
use geometry_interface_mod
use geometry_mod
use fields_mod
use fields_list_mod
use fckit_configuration_module
use yomlun

implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_xb  !< 
integer(kind=c_int), intent(in) :: c_fg  !< First guess
integer(kind=c_int), intent(in) :: c_resol
type(c_ptr),         intent(in) :: c_conf  !< Configuration

type(error_covariance_3d), pointer :: self
type(geometry), pointer :: geom
class(*),pointer :: this_xb=>null()
class(*),pointer :: this_fg=>null()
character(len=:),allocatable :: clnamelist
type(fckit_configuration) :: yconfig
yconfig = fckit_configuration(c_conf)

if(.not.yconfig%get("namelist",clnamelist)) call abor1('ifs_error_covariance_3d_linearize_c : namelist name missing')

self=>get_error_covariance_3d(c_self)
call fields_list%get(c_xb, this_xb)
call fields_list%get(c_fg, this_fg)
geom=>get_geometry(c_resol)

select type(fg => this_fg)
class is (fields)
  select type(xb => this_xb)
  class is (fields)
    call self%linearize(geom, xb,fg,clnamelist)
  class default
    call abor1('ifs_error_covariance_3d_linearize_c : unexpected type ')
  end select
class default
  call abor1('ifs_error_covariance_3d_linearize_c : unexpected type ')
end select

end subroutine ifs_error_covariance_3d_linearize_c

! ------------------------------------------------------------------------------

subroutine ifs_error_covariance_3d_mult_c(c_self, c_dx1, c_dx2) &
         & bind(c,name='ifs_error_covariance_3d_mult_f90')
use yomlun
use fields_base_mod
use fields_list_mod

implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_dx1
integer(kind=c_int), intent(in) :: c_dx2

type(error_covariance_3d), pointer :: self
class(*),pointer :: this_dx1=>null()
class(*),pointer :: this_dx2=>null()
real(kind=jprb) :: zz

self=>get_error_covariance_3d(c_self)
call fields_list%get(c_dx1,this_dx1)
call fields_list%get(c_dx2,this_dx2)

select type(dx1 => this_dx1)
type is (fields_base)
  call dx1%fields_norm("covar:mult in base",zz)
  select type(dx2 => this_dx2)
  type is (fields_base)
    write(nulout,*) 'DEBUG IFS_ERROR_COVARIANCE_3D_MULT_C BASE BASE'
    call dx1%fields_norm("covar:mult in base",zz)
    call self%mult(dx1,dx2)
    call dx2%fields_norm("covar:mult out base",zz)
    write(nulout,*) 'DEBUG IFS_ERROR_COVARIANCE_3D_MULT_C BASE BASE OUT'
  class default
    call abor1('ifs_error_covariance_3d_mult_c : unexpected type 2')
  end select
class default
  call abor1('ifs_error_covariance_3d_mult_c : unexpected type ')
end select

end subroutine ifs_error_covariance_3d_mult_c

! ------------------------------------------------------------------------------

subroutine ifs_error_covariance_3d_invmult_c(c_self, c_dx1, c_dx2) &
         & bind(c,name='ifs_error_covariance_3d_invmult_f90')
use fields_base_mod
use fields_list_mod

implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_dx1
integer(kind=c_int), intent(in) :: c_dx2

type(error_covariance_3d), pointer :: self
class(*),pointer :: this_dx1=>null()
class(*),pointer :: this_dx2=>null()

self=>get_error_covariance_3d(c_self)
call fields_list%get(c_dx1,this_dx1)
call fields_list%get(c_dx2,this_dx2)

select type(dx1 => this_dx1)
class is (fields_base)
  select type(dx2 => this_dx2)
  class is (fields_base)
!call self%invmult(dx1,dx2)
    write(0,*)'ifs_error_covariance: inverse not implemented'
    call dx2%fields_zeros()
  class default
    call abor1('ifs_error_covariance_3d_invmult_c : unexpected type ')
  end select
class default
  call abor1('ifs_error_covariance_3d_invmult_c : unexpected type ')
end select

end subroutine ifs_error_covariance_3d_invmult_c
! ------------------------------------------------------------------------------

subroutine ifs_error_covariance_3d_mult_sqrt_c(c_self, c_dv, c_dx) &
         & bind(c,name='ifs_error_covariance_3d_mult_sqrt_f90')
use yomlun
use fields_base_mod
use fields_list_mod
use modctlvec_llist_mod, only : get_modctlvec
use jb_control_vectors_mod

implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_dv
integer(kind=c_int), intent(in) :: c_dx

type(error_covariance_3d), pointer :: self
type(jb_control_vector),pointer  :: dv
class(*),pointer :: this_dx=>null()
real(kind=jprb) :: zz

self=>get_error_covariance_3d(c_self)
dv=>get_modctlvec(c_dv)
call fields_list%get(c_dx,this_dx)

select type(dx => this_dx)
type is (fields_base)
  call self%mult_sqrt(dv,dx)
class default
  call abor1('ifs_error_covariance_3d_mult_sqrt_c : unexpected type 1')
end select


end subroutine ifs_error_covariance_3d_mult_sqrt_c
! ------------------------------------------------------------------------------

subroutine ifs_error_covariance_3d_mult_sqrt_trans_c(c_self, c_dx, c_dv) &
         & bind(c,name='ifs_error_covariance_3d_mult_sqrt_trans_f90')
use yomlun
use fields_base_mod
use fields_list_mod
use modctlvec_llist_mod,only : get_modctlvec
use jb_control_vectors_mod
implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_dv
integer(kind=c_int), intent(in) :: c_dx

type(error_covariance_3d), pointer :: self
type(jb_control_vector),pointer  :: dv
class(*),pointer :: this_dx=>null()
real(kind=jprb) :: zz

self=>get_error_covariance_3d(c_self)
call fields_list%get(c_dx,this_dx)
dv=>get_modctlvec(c_dv)

select type(dx => this_dx)
type is (fields_base)
  call self%mult_sqrt_trans(dx,dv)
class default
  call abor1('ifs_error_covariance_3d_mult_sqrt_trans_c : unexpected type 1')
end select

end subroutine ifs_error_covariance_3d_mult_sqrt_trans_c

! ------------------------------------------------------------------------------

subroutine ifs_error_covariance_3d_randomize_c(c_self, c_xx) &
         & bind(c,name='ifs_error_covariance_3d_randomize_f90')
use fields_base_mod
use fields_list_mod

implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_xx
type(error_covariance_3d), pointer :: self
class(*),pointer :: this_xx=>null()
type(fields_base), pointer :: new_dx
character(len=16) :: clfname

self=>get_error_covariance_3d(c_self)
call fields_list%get(c_xx,this_xx)

select type(xx => this_xx)
type is (fields_base)  !! incoming argument should be an increment
  call self%randomize(xx)
  clfname = 'oops_incr_random'
  call xx%fields_write(cdfname=trim(clfname), kfids=xx%vars%fieldids)
class default
  call abor1('ifs_error_covariance_3d_randomize_c : unexpected type ')
end select

end subroutine ifs_error_covariance_3d_randomize_c

! ------------------------------------------------------------------------------
function  get_error_covariance_3d(c_self)
integer(kind=c_int), intent(in) :: c_self
type(error_covariance_3d),pointer ::  get_error_covariance_3d
class(*),pointer :: this=>null()

call error_covariance_3d_list%get(c_self,this)
select type(self => this)
type is (error_covariance_3d)
  get_error_covariance_3d=>self
class default
  call abor1('get_error_covariance_3d : unexpected type ')
end select

end function get_error_covariance_3d
! ------------------------------------------------------------------------------
end module error_covariance_3d_interface_mod
