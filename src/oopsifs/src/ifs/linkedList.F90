!
! Copyright 2016 ECMWF
! 
! This software was developed at ECMWF for evaluation
! and may be used for academic and research purposes only.
! The software is provided as is without any warranty.
! 
! This software can be used, copied and modified but not
! redistributed or sold. This notice must be reproduced
! on each copy made.
!
!> Linked list implementation
!
!> Linked list subroutines

! ------------------------------------------------------------------------------

!> Add element to the linked list (at the front of the list)
subroutine add(self,key)
USE YOMMP0   , ONLY : MYPROC
 class(registry_t), intent(inout) :: self
 integer          , intent(inout) :: key

 type(node_t), pointer :: current

 !increase global counter and assign key
 self%count = self%count+1
 key = self%count

! write(0,*)'LinkedList ',myproc,' add_, key=',key,' count=',self%count
 !allocate next element and assign key
 allocate(current)
 current%key = key
 allocate(current%element)

 !move the head to the front of the list
 current%next => self%head
 self%head => current
end subroutine add

! ------------------------------------------------------------------------------

!> Add element to the linked list with pre-defined key
subroutine insert(self,key,ptr)
USE YOMMP0   , ONLY : MYPROC
 class(registry_t), intent(inout) :: self
 integer          , intent(in) :: key
 class(LISTED_TYPE), pointer, intent(in) :: ptr

 logical :: lfound
 type(node_t), pointer :: current

! write(0,*)'LinkedList ',myproc,' insert_, key=',key,' count=',self%count

! Check key does not already exist
 lfound=.false.
 current => self%head
 do while(associated(current))
!  write(0,*)'LinkedList ',myproc,' insert_ ',key,', existing key=',current%key,' count=',self%count
  if (current%key == key) lfound=.true.
  current=>current%next
 enddo
 current=>null()
 if (lfound) call abor1('registry_t:insert key already exists')

! Increase global counter and insert element to the front of the list
 self%count = self%count+1
 allocate(current)
 current%key = key
 current%element => ptr
 current%next => self%head
 self%head => current
end subroutine insert

! ------------------------------------------------------------------------------

!> Fetch element of the linked list by key
subroutine get(self,key,ptr)
USE YOMMP0   , ONLY : MYPROC
 class(registry_t), intent(in)              :: self
 integer          , intent(in)              :: key
 class(LISTED_TYPE), pointer, intent(inout) :: ptr

 type(node_t), pointer :: current

 current => self%head
 ptr => NULL()

 !sweep the linked list to find matching key
 do while(associated(current))
  if (key == current%key) then
   ptr => current%element
   exit
  endif
  current=>current%next
 enddo
 if (.not.associated(ptr)) call abor1('registry_t:get_ key not found')
end subroutine get

! ------------------------------------------------------------------------------

!> Remove element of the linked list
subroutine remove(self,key,ptr)
USE YOMMP0   , ONLY : MYPROC
 class(registry_t), intent(inout) :: self
 integer          , intent(in)    :: key
 class(LISTED_TYPE), pointer, optional, intent(inout) :: ptr

 type(node_t), pointer :: prev
 type(node_t), pointer :: elem

! write(0,*)'LinkedList ',myproc,' remove_ key=',key
 elem => self%head
 prev => NULL()

 !sweep the linked list to find matching key, 
 do while(associated(elem))
  if (key == elem%key) exit
  prev => elem
  elem => elem%next
 enddo
 if (associated(elem)) then
  !reconnect the list
  if (associated(prev)) then
   prev%next => elem%next
  else
   self%head => elem%next
  endif
  !remove the node
  if (associated(elem%element)) then
   if (present(ptr)) then
    ptr => elem%element
    elem%element => null()
!    write(0,*)'LinkedList ',myproc,' get and remove_ key=',key
   else
    deallocate(elem%element)
   endif
  endif
  deallocate(elem)
 else
  call abor1('registry_t:remove key not found')
 endif
end subroutine remove

! ------------------------------------------------------------------------------

!> Finalize the linked list, deallocate all nodes
subroutine finalize(self)
USE YOMMP0   , ONLY : MYPROC
 class(registry_t), intent(inout) :: self
 type(node_t), pointer :: current

! write(0,*)'LinkedList ',myproc,' finalize_'
 current => self%head
 !sweep the linked list and deallocate all nodes
 do while(associated(self%head))
  current => self%head
  self%head => self%head%next
  if (associated(current%element)) deallocate(current%element)
  deallocate(current)
 enddo
end subroutine finalize

! ------------------------------------------------------------------------------
