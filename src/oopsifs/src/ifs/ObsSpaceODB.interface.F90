module obsspaceodb_interface_mod
use iso_c_binding
use obs_space_mod
use odb_list_mod
implicit none

private

contains

! ------------------------------------------------------------------------------

subroutine odb_setup_c(c_self, c_geom, c_len, c_conf) bind(c,name='odb_setup_f90')
use parkind1, only : jpim
use geometry_mod
use geometry_interface_mod
use fckit_configuration_module
implicit none

integer(kind=c_int), intent(inout) :: c_self
integer(kind=c_int), intent(inout) :: c_geom
integer(kind=c_int), intent(in)    :: c_len  !< window length in seconds
type(c_ptr)        , intent(in)    :: c_conf !< configuration

type(obs_space), pointer :: self
type(geometry) , pointer :: geom
type(obs_space) :: template
integer(kind=jpim) :: ilen
character(len=:),allocatable  :: clnamelist
type(fckit_configuration) :: yconfig

yconfig = fckit_configuration(c_conf)
geom=>get_geometry(c_geom)
ilen = c_len
if(.not.yconfig%get("naml_obs_setup",clnamelist)) call abor1('obs_setup_c : naml_obs_setup filename missing')
call odb_list%add(c_self,template)
self=>get_odb(c_self)
call self%setup(geom, ilen,trim(clnamelist))


end subroutine odb_setup_c

! ------------------------------------------------------------------------------

subroutine odb_delete_c(c_self) bind(c,name='odb_delete_f90')
use odb_module
implicit none
integer(kind=c_int), intent(inout) :: c_self

type(obs_space), pointer   :: self
integer(kind=jpim)         :: rc

self=>get_odb(c_self)
rc = self%odb%close(save=.true.)
call odb_list%remove(c_self)

end subroutine odb_delete_c

! ------------------------------------------------------------------------------

subroutine obs_generate_c(c_self,c_conf,c_t1,c_t2) bind(c,name='obs_generate_f90')
implicit none
integer(kind=c_int), intent(in) :: c_self
type(c_ptr), intent(in) :: c_conf
type(c_ptr), intent(in) :: c_t1
type(c_ptr), intent(in) :: c_t2

!self=>get_odb(c_self)

call abor1_ftn("obs_generate not implemented")

end subroutine obs_generate_c

! ------------------------------------------------------------------------------

subroutine obs_printjo_c(c_self,c_dy,c_grad) bind(c,name='obs_printjo_f90')
use obsvec_mod
use obsvec_interface_mod

implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_dy
integer(kind=c_int), intent(in) :: c_grad

type(obs_space)  , pointer :: self
type(type_obsvec), pointer :: dy
type(type_obsvec), pointer :: grad

self=>get_odb(c_self)
dy=>get_obsvector(c_dy)
grad=>get_obsvector(c_grad)

call self%printjo(dy%val,grad%val)

end subroutine obs_printjo_c
! ------------------------------------------------------------------------------

end module obsspaceodb_interface_mod
