module obsbias_tcv_interface_mod
use iso_c_binding
use parkind1, only : jpim, jprb
use tovscv_mod
use tovscv_bgc_mod
use obsbias_tcvllists,only : obsbias_tcv_list,get_obsbias_tcv,get_obsbias_tcv_increment
implicit none
private

contains
! ------------------------------------------------------------------------------
subroutine obsbias_tcv_setup_c(c_self, c_conf) bind(c,name='obsbias_tcv_setup_f90')
use fckit_configuration_module
use yomvar,only : lvarbc
implicit none
integer(kind=c_int), intent(inout) :: c_self
type(c_ptr), intent(in)    :: c_conf

type(tovscv), pointer :: self
type(tovscv) :: template

call obsbias_tcv_list%add(c_self,template)
self=>get_obsbias_tcv(c_self)

call self%create_tovscv
!call setup_tovscv(self,yltcv_bgc)


end subroutine obsbias_tcv_setup_c

! ------------------------------------------------------------------------------

subroutine obsbias_tcv_delete_c(c_self) bind(c,name='obsbias_tcv_delete_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self
type(tovscv), pointer :: self

self=>get_obsbias_tcv(c_self)
if(associated(self)) call self%deallocate_tovscv
call obsbias_tcv_list%remove(c_self)
c_self = 0

end subroutine obsbias_tcv_delete_c
! ------------------------------------------------------------------------------

subroutine obsbias_tcv_add_increment_c(c_self,c_other) bind(c,name='obsbias_tcv_add_increment_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self
integer(kind=c_int), intent(in)    :: c_other
type(tovscv), pointer :: self, other

real(kind=jprb), allocatable :: self_params(:) 
real(kind=jprb), allocatable :: other_params(:) 

self=>get_obsbias_tcv(c_self)
other=>get_obsbias_tcv_increment(c_other)

call self%add_tovscv(other)
 
end subroutine obsbias_tcv_add_increment_c 

! ------------------------------------------------------------------------------
subroutine obsbias_tcv_copy_c(c_self,c_other) bind(c,name='obsbias_tcv_copy_f90')
implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_other
type(tovscv), pointer :: self, other


self=>get_obsbias_tcv(c_self)
other=>get_obsbias_tcv(c_other)

call self%copy_tovscv(other)
 
end subroutine obsbias_tcv_copy_c

! ------------------------------------------------------------------------------

subroutine obsbias_tcv_write_c(c_self, c_conf) bind(c,name='obsbias_tcv_write_f90')
use fckit_configuration_module
implicit none
integer(kind=c_int), intent(inout) :: c_self
type(c_ptr), intent(in)    :: c_conf
type(tovscv), pointer :: self
character(len=:),allocatable  :: clfname
type(fckit_configuration) :: yconfig

!yconfig = fckit_configuration(c_conf)

self=>get_obsbias_tcv(c_self)

end subroutine obsbias_tcv_write_c
! ------------------------------------------------------------------------------
subroutine obsbias_tcv_read_c(c_self, c_conf) bind(c,name='obsbias_tcv_read_f90')
use fckit_configuration_module
use yomvar,only : ltovscv
implicit none
integer(kind=c_int), intent(inout) :: c_self
type(c_ptr), intent(in)    :: c_conf
type(tovscv), pointer :: self
character(len=64) :: clfname

self=>get_obsbias_tcv(c_self)
if(ltovscv) then
  call self%read_tovscv
endif

end subroutine obsbias_tcv_read_c
! ------------------------------------------------------------------------------

subroutine obsbias_tcv_print_c(c_self) bind(c,name='obsbias_tcv_print_f90')
use yomlun,only: nulout
implicit none
integer(kind=c_int), intent(in) :: c_self
type(tovscv), pointer :: self

real(kind=jprb)  :: zz

self=>get_obsbias_tcv(c_self)
call self%dotprod_tovscv(self,zz)
write(nulout,*) 'OBSBIAS_TCV:NORM)= ', zz

end subroutine obsbias_tcv_print_c
! ------------------------------------------------------------------------------
subroutine obsbias_tcv_clone_c(c_self,c_other) bind(c,name='obsbias_tcv_clone_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self
integer(kind=c_int), intent(in)    :: c_other

type(tovscv), pointer :: self, other
type(tovscv) :: template

real(kind=jprb), allocatable :: self_params(:) 
integer(kind=c_int) :: kparam

call obsbias_tcv_list%add(c_self,template)
self=>get_obsbias_tcv(c_self)
other=>get_obsbias_tcv(c_other)
call self%create_tovscv

end subroutine obsbias_tcv_clone_c
! ------------------------------------------------------------------------------

end module obsbias_tcv_interface_mod
