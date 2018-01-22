module gom_list_mod
use iso_c_binding
use parkind1
use yomlun , only : nulout
use supergom_class
use pm_linked_list_mod
implicit none
save

type(pm_linked_list) :: gom_list

private
public get_gom

! ------------------------------------------------------------------------------
contains
! ------------------------------------------------------------------------------
subroutine ifs_gom_create_c(c_self, c_odb, c_var, c_fields) bind(c,name='ifs_gom_create_f90')
use config_mod
use geometry_mod
use type_model, only : model
use obs_space_mod
use vars_list_mod, only : get_vars
use yomdimo, only : nactim
use yomlocs, only : tobslocs,obslocs_create,obslocs_destroy
use variables_mod
use model_list_mod
use fields_base_mod
use fields_list_mod
use odb_list_mod

implicit none
integer(kind=c_int), intent(inout) :: c_self
integer(kind=c_int), intent(in)    :: c_odb
integer(kind=c_int), intent(in)    :: c_var
integer(kind=c_int), intent(in)    :: c_fields


class(class_supergom), pointer :: self
type(class_supergom)           :: template
type(obs_space)      , pointer :: odb
class(variables)     , pointer :: var
class(*)             , pointer :: flds
type(geometry)       , pointer :: geom_ptr
class(model)         , pointer :: model_ptr
type(tobslocs)                 :: yobslocs
logical :: lll

call gom_list%add(c_self,template)
self=>get_gom(c_self)
odb=>get_odb(c_odb)
var=>get_vars(c_var)
call fields_list%get(c_fields, flds)  !! abstract class, so needs a select type

select type(flds)
class is (fields_base)
  geom_ptr  => flds%geom
  model_ptr => flds%state_model
class default
  call abor1(' ifs_gom_create_f90 : unexpected type for flds')
end select


lll = is_linear(var)

call obslocs_create(yobslocs, geom_ptr, nactim, odb%nobprof, odb%nobprofg, odb%nobtot)
call self%create(geom_ptr, model_ptr, yobslocs, lll)
!! set the model_obj pointer in the supergom separately from its constructor, 
!! to avoid polluting the IFS
call self%set_model_obj_ptr(model_ptr)

call obslocs_destroy(yobslocs)

end subroutine ifs_gom_create_c

! ------------------------------------------------------------------------------

subroutine ifs_gom_delete_c(c_self) bind(c,name='ifs_gom_delete_f90')

implicit none
integer(kind=c_int), intent(inout) :: c_self
class(class_supergom), pointer :: self

self=>get_gom(c_self)
call self%supergom_destroy()
call gom_list%remove(c_self)
c_self=0

end subroutine ifs_gom_delete_c

! ------------------------------------------------------------------------------

subroutine ifs_gom_zero_c(c_self) bind(c,name='ifs_gom_zero_f90')
implicit none
integer(kind=c_int), intent(in) :: c_self
class(class_supergom), pointer :: self

self=>get_gom(c_self)
call self%set_zero
Write(nulout,*) 'CALLING GOM ZERO'
end subroutine ifs_gom_zero_c

! ------------------------------------------------------------------------------
subroutine ifs_gom_random_c(c_self) bind(c,name='ifs_gom_random_f90')
implicit none
integer(kind=c_int), intent(in) :: c_self
class(class_supergom), pointer :: self

self=>get_gom(c_self)
call self%set_random
Write(nulout,*) 'CALLING GOM RANDOM '

end subroutine ifs_gom_random_c

! ------------------------------------------------------------------------------

subroutine ifs_gom_dotprod_c(c_self,c_other, c_zz) bind(c,name='ifs_gom_dotprod_f90')
implicit none
integer(kind=c_int), intent(in)  :: c_self
integer(kind=c_int), intent(in)  :: c_other
real(c_double)     , intent(out) :: c_zz
class(class_supergom), pointer :: self, other
real(kind=jprb) :: zz

self=>get_gom(c_self)
other=>get_gom(c_other)
zz=self%dotprod(other)
c_zz=zz
Write(nulout,*) 'CALLING GOM DOTPROD ',zz

end subroutine ifs_gom_dotprod_c
! ------------------------------------------------------------------------------
function  get_gom(c_self)
integer(kind=c_int), intent(in) :: c_self
type(class_supergom),pointer ::  get_gom
class(*),pointer :: this=>null()

call gom_list%get(c_self,this)
select type(self => this)
type is (class_supergom)
  get_gom=>self
class default
  call abor1('get_gom : unexpected type ')
end select

end function get_gom


! ------------------------------------------------------------------------------

end module gom_list_mod
