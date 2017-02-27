
! ------------------------------------------------------------------------------

subroutine ifs_geo_setup_c(c_self, c_conf) bind(c,name='ifs_geo_setup_f90')
use iso_c_binding
use config_mod, only : config_get_string
use geometry_mod, only : geometry
use geometry_setup_mod, only : geometry_setup
use fckit_log_module, only : log
implicit none
type(c_ptr), intent(inout) :: c_self
type(c_ptr), intent(in)    :: c_conf  !< XML configuration
type(geometry), pointer :: self
integer, parameter :: max_string_length=200 ! Yuk!
character(len=max_string_length) :: clnamelist, clorofile, record

write(record,*)'ifs_geo_setup: getting namelist '
clnamelist = config_get_string(c_conf, len(clnamelist), "namelist");
write(record,*)'ifs_geo_setup: getting orofile '
clorofile = config_get_string(c_conf, len(clorofile), "orogfile");

write(record,*)'ifs_geo_setup: namelists will be read from ',trim(clnamelist)
call log%info(record)

allocate(self)
call geometry_setup(self, clnamelist, clorofile)
c_self = c_loc(self)

end subroutine ifs_geo_setup_c

! ------------------------------------------------------------------------------

subroutine ifs_geo_delete_c(c_self) bind(c,name='ifs_geo_delete_f90')
use iso_c_binding
use geometry_mod, only : geometry, geometry_delete
implicit none
type(c_ptr), intent(inout) :: c_self
type(geometry), pointer :: self

call c_f_pointer(c_self,self)
call geometry_delete(self)
write(0,*) 'WARNING - COMMENTED-OUT DEALLOCATE IN geometry_interface.F90'
!deallocate(self)
c_self = c_null_ptr

end subroutine ifs_geo_delete_c

! ------------------------------------------------------------------------------
