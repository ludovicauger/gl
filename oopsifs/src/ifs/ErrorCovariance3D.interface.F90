
!> Interfaces to be called from C++ for Fortran handling of model fields

! ------------------------------------------------------------------------------

subroutine ifs_error_covariance_3d_setup_c(c_self, c_conf, c_geom, c_xb) &
         & bind(c,name='ifs_error_covariance_3d_setup_f90')
use iso_c_binding
use config_mod, only : config_get_string
use error_covariance_3d_mod, only : error_covariance_3d, create
!use fckit_log_module, only : log
use fields_mod, only : fields
use pm_linked_list_mod
use fields_list_mod

implicit none
type(c_ptr), intent(inout) :: c_self
type(c_ptr), intent(in)    :: c_conf  !< Configuration
type(c_ptr), intent(in)    :: c_geom  !< Geometry
integer(kind=c_int), intent(in) :: c_xb  !< Background

type(error_covariance_3d), pointer :: self
!class(fields), pointer :: xb
class(*),pointer :: this_xb=>null()

integer, parameter :: max_string_length=200 ! Yuk!
character(len=max_string_length) :: clnamelist, record

clnamelist = config_get_string(c_conf, len(clnamelist), "namelist");
write(record,*)'ifs_error_covariance_3d_setup: namelists will be read from ', &
             & trim(clnamelist)
!call log%info(record)

call fields_list%get(c_xb, this_xb)

allocate(self)
select type(xb => this_xb)
class is (fields)
  call create(self, xb, clnamelist)
class default
  call abor1('ifs_error_covariance_3d_setup_c : unexpected type ')
end select
c_self = c_loc(self)

return
end subroutine ifs_error_covariance_3d_setup_c

! ------------------------------------------------------------------------------

subroutine ifs_error_covariance_3d_delete_c(c_self) &
         & bind(c,name='ifs_error_covariance_3d_delete_f90')
use iso_c_binding
use error_covariance_3d_mod

implicit none
type(c_ptr), intent(inout) :: c_self
type(error_covariance_3d), pointer :: self

call c_f_pointer(c_self,self)

call delete(self)

write(0,*) 'WARNING - COMMENTED-OUT DEALLOCATE IN error_covariance_3d_interface.F90'
!deallocate(self)
c_self = c_null_ptr

return
end subroutine ifs_error_covariance_3d_delete_c

! ------------------------------------------------------------------------------

subroutine ifs_error_covariance_3d_linearize_c(c_self, c_fg, c_resol, c_conf) &
         & bind(c,name='ifs_error_covariance_3d_linearize_f90')
use iso_c_binding
use config_mod, only : config_get_string
use error_covariance_3d_mod
use geometry_mod
use fields_mod
use fields_list_mod
use pm_linked_list_mod

implicit none
type(c_ptr), intent(in)    :: c_self
integer(kind=c_int), intent(in) :: c_fg  !< First guess
type(c_ptr), intent(inout) :: c_resol
type(c_ptr), intent(in)    :: c_conf  !< Configuration

type(error_covariance_3d), pointer :: self
type(geometry), pointer :: geom
!class(fields), pointer :: fg
class(*),pointer :: this_fg=>null()
integer, parameter :: max_string_length=200 ! Yuk!
character(len=max_string_length) :: clnamelist, record
clnamelist = config_get_string(c_conf, len(clnamelist), "namelist");

call c_f_pointer(c_self, self)
call fields_list%get(c_fg, this_fg)
call c_f_pointer(c_resol, geom)

select type(fg => this_fg)
class is (fields)
  call linearize(self, geom, fg,clnamelist)
class default
  call abor1('ifs_error_covariance_3d_linearize_c : unexpected type ')
end select

end subroutine ifs_error_covariance_3d_linearize_c

! ------------------------------------------------------------------------------

subroutine ifs_error_covariance_3d_mult_c(c_self, c_dx1, c_dx2) &
         & bind(c,name='ifs_error_covariance_3d_mult_f90')
use iso_c_binding
use error_covariance_3d_mod
use yomlun
use fields_mod
use fields_base_mod
use parkind1
use fields_list_mod
use pm_linked_list_mod

implicit none
type(c_ptr), intent(in)    :: c_self
integer(kind=c_int), intent(in) :: c_dx1
integer(kind=c_int), intent(in) :: c_dx2

type(error_covariance_3d), pointer :: self
class(*),pointer :: this_dx1=>null()
class(*),pointer :: this_dx2=>null()
real(kind=jprb) :: zz

call c_f_pointer(c_self,self)
call fields_list%get(c_dx1,this_dx1)
call fields_list%get(c_dx2,this_dx2)

select type(dx1 => this_dx1)
type is (fields_base)
  call dx1%fields_norm("covar:mult in base",zz)
  select type(dx2 => this_dx2)
  type is (fields_base)
    write(nulout,*) 'DEBUG IFS_ERROR_COVARIANCE_3D_MULT_C BASE BASE'
    call dx1%fields_norm("covar:mult in base",zz)
    call mult(self,dx1,dx2)
    call dx2%fields_norm("covar:mult out base",zz)
    write(nulout,*) 'DEBUG IFS_ERROR_COVARIANCE_3D_MULT_C BASE BASE OUT'
  type is (fields)
    write(nulout,*) 'DEBUG IFS_ERROR_COVARIANCE_3D_MULT_C BASE EXTENDED'
    call mult(self,dx1,dx2)
    call FIELDS_GPNORM(dx2,"covar:mult out")
  class default
    call abor1('ifs_error_covariance_3d_mult_c : unexpected type 1')
  end select
type is (fields)
  select type(dx2 => this_dx2)
  type is (fields_base)
    write(nulout,*) 'DEBUG IFS_ERROR_COVARIANCE_3D_MULT_C EXTENDED BASE'
    call FIELDS_GPNORM(dx1,"covar:mult in")
    call mult(self,dx1,dx2)
  type is (fields)
    write(nulout,*) 'DEBUG IFS_ERROR_COVARIANCE_3D_MULT_C EXTENDED EXTENDED'
    call FIELDS_GPNORM(dx1,"covar:mult in")
    call mult(self,dx1,dx2)
    call FIELDS_GPNORM(dx2,"covar:mult out")
  class default
    call abor1('ifs_error_covariance_3d_mult_c : unexpected type ')
  end select
class default
  call abor1('ifs_error_covariance_3d_mult_c : unexpected type ')
end select

end subroutine ifs_error_covariance_3d_mult_c

! ------------------------------------------------------------------------------

subroutine ifs_error_covariance_3d_invmult_c(c_self, c_dx1, c_dx2) &
         & bind(c,name='ifs_error_covariance_3d_invmult_f90')
use iso_c_binding
use error_covariance_3d_mod
use fields_base_mod
use fields_list_mod
use pm_linked_list_mod

implicit none
type(c_ptr), intent(in)    :: c_self
integer(kind=c_int), intent(in) :: c_dx1
integer(kind=c_int), intent(in) :: c_dx2

type(error_covariance_3d), pointer :: self
!class(fields), pointer :: dx1
!class(fields), pointer :: dx2
class(*),pointer :: this_dx1=>null()
class(*),pointer :: this_dx2=>null()

call c_f_pointer(c_self,self)
call fields_list%get(c_dx1,this_dx1)
call fields_list%get(c_dx2,this_dx2)

select type(dx1 => this_dx1)
class is (fields_base)
  select type(dx2 => this_dx2)
  class is (fields_base)
!call invmult(self,dx1,dx2)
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

subroutine ifs_error_covariance_3d_randomize_c(c_self, c_xx) &
         & bind(c,name='ifs_error_covariance_3d_randomize_f90')
use iso_c_binding
use error_covariance_3d_mod
use fields_mod
use fields_list_mod
use pm_linked_list_mod

implicit none
type(c_ptr), intent(in)    :: c_self
integer(kind=c_int), intent(in) :: c_xx
type(error_covariance_3d), pointer :: self
!class(fields), pointer :: xx
class(*),pointer :: this_xx=>null()

call c_f_pointer(c_self,self)
call fields_list%get(c_xx,this_xx)

select type(xx => this_xx)
type is (fields)
  call randomize(self, xx)
class default
  call abor1('ifs_error_covariance_3d_randomize_c : unexpected type ')
end select

end subroutine ifs_error_covariance_3d_randomize_c

! ------------------------------------------------------------------------------
