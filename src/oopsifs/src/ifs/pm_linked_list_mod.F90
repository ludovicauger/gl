module pm_linked_list_mod
! Contains class for linked list where the links contain key-value pairs. The value
! is of abstract type (can be anything).Key is integer returned when link is added.
use pm_link_mod
implicit none
private
public :: pm_linked_list
type pm_linked_list
  private
  integer                :: count  = 0  ! Incremented when link is added to list
  integer                :: nelem  = 0  ! Current number of links in list
  type(pm_link), pointer :: head   => NULL()
  contains
  procedure :: add
  procedure :: get
  procedure :: remove
  procedure :: replace
  procedure :: finalize
  procedure :: insert
end type pm_linked_list
contains
!=========================================================================
subroutine add(self,key,object)
! Add link to linked list
class(pm_linked_list), intent(inout) :: self
integer              , intent(out)   :: key
class(*) ::  object

type(pm_link),pointer :: current

self%count = self%count+1
self%nelem = self%nelem+1
key = self%count ! Provides unique key as always incremented

allocate(current)
call current%make_link(key,object,self%head)
self%head => current
end subroutine add
!=========================================================================
subroutine get(self,key,obj_ptr)
! Return pointer to object in list given key
class(pm_linked_list), intent(inout) :: self
integer              , intent(in)    :: key
class (*),pointer                    :: obj_ptr
type(pm_link), pointer :: current

current => self%head
obj_ptr => NULL()

 !sweep the linked list to find matching key
do while(associated(current))
  if (key == current%get_key()) then
    obj_ptr => current%point_object()
    exit
  endif
  current=>current%get_next()
enddo

if (.not.associated(obj_ptr)) call abor1('pm_linked_list:get key not found')
end subroutine get
!=========================================================================
subroutine remove(self,key,ldealloc)
! Remove link with matching key from list
class(pm_linked_list), intent(inout) :: self
integer          , intent(in) :: key
logical,optional , intent(in) :: ldealloc
type(pm_link), pointer :: elem
type(pm_link), pointer :: prev
logical :: lldealloc
 
lldealloc = .true.
if(present(ldealloc)) lldealloc = ldealloc
elem => self%head
prev => null()
!sweep the linked list to find matching key, 
do while(associated(elem))
  if (key == elem%get_key()) exit
  prev => elem
  elem => elem%get_next()
enddo

if (associated(elem)) then
  call elem%delete_link(prev,self%head,lldealloc)
  if(lldealloc) deallocate(elem)
  self%nelem = self%nelem-1
endif

end subroutine remove
!=========================================================================
subroutine replace(self,key,obj_ptr)
! Replace object in list matching key
class(pm_linked_list), intent(inout) :: self
integer, intent(in) :: key
class(*), pointer, intent(in) :: obj_ptr

type(pm_link), pointer :: elem

elem => self%head
do while(associated(elem))
  if (key == elem%get_key()) exit
  elem => elem%get_next()
enddo

if (associated(elem)) then
  call elem%replace_link(obj_ptr)
else
  call abor1('pm_linked_list:replace key not found')
endif

end subroutine replace
!=========================================================================
subroutine finalize(self)
! Empty list
class(pm_linked_list), intent(inout) :: self
type(pm_link), pointer :: current


current => self%head
do while(associated(self%head))
  current => self%head
  self%head => self%head%get_next()
  call current%delete_link()
  deallocate(current)
enddo
self%nelem = 0
self%count = 0

end subroutine finalize
!=========================================================================
subroutine insert(self,key,object)
! Add link with given key to linked list
class(pm_linked_list), intent(inout) :: self
integer              , intent(in)   :: key
class(*), pointer, intent(in) ::  object

type(pm_link),pointer :: current

current => self%head
 !sweep the linked list to find matching key
do while(associated(current))
  if (key == current%get_key()) then
    call abor1('pm_linked_list:insert - key already in use')
  endif
  current=>current%get_next()
enddo
current => null()
self%count = self%count+1
self%nelem = self%nelem+1

allocate(current)
call current%insert_link(key,object,self%head)
self%head => current
end subroutine insert
!=========================================================================

end module pm_linked_list_mod
