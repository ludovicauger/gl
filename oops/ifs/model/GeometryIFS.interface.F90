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

! ------------------------------------------------------------------------------

subroutine ifs_geo_setup_c(c_self, c_conf) bind(c,name='ifs_geo_setup_f90')
use iso_c_binding
use config_mod, only : config_get_string
use geometry_mod, only : geometry, geometry_setup
use ostats_mod, only : ostats
use logger_mod, only : logger, log_info
implicit none
type(c_ptr), intent(inout) :: c_self
type(c_ptr), intent(in)    :: c_conf  !< XML configuration
type(geometry), pointer :: self
type(geometry), pointer, save :: TheGeometry => null()
integer, parameter :: max_string_length=200 ! Yuk!
character(len=max_string_length) :: clnamelist, clorofile, record

clnamelist = config_get_string(c_conf, len(clnamelist), "namelist");
clorofile = config_get_string(c_conf, len(clorofile), "orogfile");

write(record,*)'ifs_geo_setup: namelists will be read from ',trim(clnamelist)
call logger(log_info, record)

if (.not.associated(TheGeometry)) then
  call ostats(21,0,CC='ifs_geo_setup_c')
  allocate(TheGeometry)
  call ostats(21,1)
  call geometry_setup(TheGeometry, clnamelist, clorofile)
endif
self => TheGeometry ! Erm...
c_self = c_loc(self)

end subroutine ifs_geo_setup_c

! ------------------------------------------------------------------------------

subroutine ifs_geo_delete_c(c_self) bind(c,name='ifs_geo_delete_f90')
use iso_c_binding
use geometry_mod, only : geometry, geometry_delete
use ostats_mod, only : ostats
implicit none
type(c_ptr), intent(inout) :: c_self
type(geometry), pointer :: self

call ostats(23,0,CC='ifs_geo_delete_c')
call c_f_pointer(c_self,self)
call geometry_delete(self)
write(0,*) 'WARNING - COMMENTED-OUT DEALLOCATE IN geometry_interface.F90'
!deallocate(self)
c_self = c_null_ptr
call ostats(23,1)

end subroutine ifs_geo_delete_c

! ------------------------------------------------------------------------------
