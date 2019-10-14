module geometry_interface_mod
use iso_c_binding
use pm_linked_list_mod
use geometry_mod, only : geometry, geometry_delete
implicit none
save

type(pm_linked_list) :: geometry_list

private
public :: get_geometry
contains
! ------------------------------------------------------------------------------

subroutine ifs_geo_setup_c(c_self, c_conf) bind(c,name='ifs_geo_setup_f90')
use parkind1, only : jpim
use geometry_setup_mod, only : geometry_setup
use fckit_log_module, only : log
use fckit_configuration_module

implicit none
integer(kind=c_int), intent(inout) :: c_self
type(c_ptr),          intent(in)   :: c_conf  ! configuration

type(geometry) :: template
type(geometry), pointer :: self
character(len=:),allocatable :: clnamelist, clorofile
type(fckit_configuration) :: yconfig
logical :: ll_alternative

yconfig = fckit_configuration(c_conf)
if(.not.yconfig%get("namelist",clnamelist)) call abor1('ifs_geo_setup_c : namelist name missing')
if(.not.yconfig%get("orogfile",clorofile)) call abor1('ifs_geo_setup_c : orogfile name missing')

call log%info('ifs_geo_setup: namelists will be read from '//clnamelist//' orog from '//clorofile)

call geometry_list%add(c_self,template)
self=>get_geometry(c_self)
ll_alternative=yconfig%has("is_alternative")
if(.not.ll_alternative) then
  call geometry_setup(self, clnamelist, clorofile)
else
  call geometry_setup(self, clnamelist, clorofile, ksupersede=0)
endif

end subroutine ifs_geo_setup_c

! ------------------------------------------------------------------------------

subroutine ifs_geo_delete_c(c_self) bind(c,name='ifs_geo_delete_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self
type(geometry), pointer :: self

self=>get_geometry(c_self)
call geometry_delete(self)
call geometry_list%remove(c_self)
c_self = 0

end subroutine ifs_geo_delete_c

! ------------------------------------------------------------------------------
function  get_geometry(c_self)
integer(kind=c_int), intent(in) :: c_self
type(geometry),pointer ::  get_geometry
class(*),pointer :: this=>null()

call geometry_list%get(c_self,this)
select type(self => this)
type is (geometry)
  get_geometry=>self
class default
  call abor1('get_geometry : unexpected type ')
end select

end function get_geometry
! ------------------------------------------------------------------------------
end module geometry_interface_mod
