! Field "classes" define certain kinds of behaviour. Previously, this would have
! been done by GFL attributes. This is still a bit rudimentary, and
! we need to decide whether some "classes" would be better defined via 
! attributes in the new fields too.

! AJG 23/11/2012
module field_class

use parkind1, only: jpim, jprb
use field_definitions, only : fid

implicit none

private

public type_field_class, get_field_class

type type_field_class 

  ! Thermally active fields, i.e. R and CP take these into account
  integer(kind=jpim), pointer :: thermact(:) 

  ! NFTBC - used only for demonstration purposes at the moment in field_mod_test
  integer(kind=jpim), pointer :: upper_air(:)
  integer(kind=jpim), pointer :: surface(:) 

end type

! NFTBC Awaiting a better place to put this - it should be an object passed through
! function interfaces, to enable these settings to be reconfigured on the fly
type(type_field_class), pointer :: yfield_class => null()

contains

subroutine get_field_class(field_class) 
type(type_field_class), pointer :: field_class

if (.not. associated(yfield_class)) then
  
  ! NFTBC never deallocated
  allocate(yfield_class)

  ! Define classes of fields (F4) - these are just official lists

  ! Thermally active fields, 
  ! NFTBC - what about "H", "L_RAD" and "I_RAD"? see sugfl.F90.
  ! NFTBC - During transition period, shall we build these lists automatically 
  ! from ygfl, or just hardcode them?
  allocate(yfield_class%thermact(7))
  yfield_class%thermact(:) = (/ fid%q, fid%l, fid%i, fid%a, fid%s, fid%r, fid%g /)

  ! Upper air & surface class
  ! NOT intended to be permanent, instead just for field prototyping - NFTBC
  allocate(yfield_class%upper_air(11)) 
  yfield_class%upper_air = (/fid%u, fid%v, fid%t, fid%q, fid%o3, fid%l, fid%i, fid%a, fid%s, fid%r, fid%g/)

  allocate(yfield_class%surface(1))
  yfield_class%surface = (/fid%sp/)

endif

field_class => yfield_class

end subroutine get_field_class

end module field_class
