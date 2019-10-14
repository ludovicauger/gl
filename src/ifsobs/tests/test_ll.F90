module test_mod
    use dbase_kinds_mod

    implicit none

    ! Define a user derived type to store within the linked list
    type user_type
        integer(kind=jpin) :: int_member
        character(len=5)   :: char_member
    end type user_type

    interface operator (==)
        module procedure user_type_eq
    end interface 

contains
   ! Define comparison operator for the user derived type
   function user_type_eq(a,b) result(equal)
        implicit none
        type(user_type), intent(in) :: a,b
        logical                     :: equal

        equal = ((a%int_member == b%int_member).and.(a%char_member == b%char_member))
   end function user_type_eq

end module test_mod

program main
  use test_mod
  use ll_mod
  use ifsobs_abort_mod

  implicit none

  type(ll)               :: alist
  type(ll)               :: blist
  integer(kind=jpin)     :: in_int,  out_int
  real(kind=jprl)        :: in_real, out_real
  type(user_type)        :: in_obj
  class(*), pointer      :: poly
  type(ll_node),pointer  :: this_node
  type(ll_it)            :: iterator
  integer(kind=jpin)     :: i
  logical                :: error

  write(0,*) 'Starting : Unit tests for linked list (ll)'

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !
  ! 1. Test appending nodes to the list
  !
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  write(0,*) '   Testing %append procedure:'

  ! Add real value to the list
  in_real = 3.0_JPRL
  call alist%append("foo",in_real)

  ! Add integer values to the list
  in_int = 2_JPIN
  call alist%append("bar",in_int)
  call alist%append("anna",1_JPIN)

  ! Add user defined type to the list
  in_obj%int_member = 1
  in_obj%char_member = "Hello"
  call alist%append("elsa",in_obj)

  write(0,*) '      PASSED: successfully added items of different types into the linked list'
  
  ! Check that the list length is as expected
  if(alist%n /= 4)then
    write(0,*) 'Test FAIL: Number of items in list is not as expected. Expected 3, but got : ',alist%n
    call ifsobs_abort()
  else
    write(0,*) '      PASSED: number of items in list is correct : ',alist%n
  endif

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !
  ! 2. Test "find" function: returns item value for requested key
  !
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  write(0,*) '   Testing %find() procedure:'
  ! Test "find" for REAL value
  call alist%find("foo",out_real)
  if(out_real /= in_real)then
    write(0,*) 'Test FAIL: output from "find" did not return the input <real> value. ', in_real,' /= ', out_real
    call ifsobs_abort()
  else
    write(0,*) '      PASSED: successfully retrieved a real value from the list using "find": ',in_real, ' == ',out_real
  endif
 
  ! Test "find" for INTEGER value
  call alist%find("bar",out_int)
  if(out_int /= in_int)then
    write(0,*) 'Test FAIL: output from "find" did not return the input <integer> value. ', in_int,' /= ', out_int
    call ifsobs_abort()
  else
    write(0,*) '      PASSED: succesfully retrieved an integer value from the list using "find": ',in_int, ' == ',out_int
  endif

 ! Test "find" for user defined type
 !   To used user_derived types stored within a linked list, you must pass the find function a class(*) :: output variable,
 !   this output variable can only be used within a "select type / type is (mytype)" construct.
 call alist%find_generic("elsa",poly)  ! Note: must use %FIND_GENERIC instead of %FIND if you are passing in a class(*)
 select type (poly)
   type is (user_type) 
      write(0,*) '       User derived type test:'
      write(0,*) '          in%int_member   : ',in_obj%int_member
      write(0,*) '          in%char_member  : ',in_obj%char_member
      write(0,*) '          out%int_member  : ',poly%int_member
      write(0,*) '          out%char_member : ',poly%char_member
      if(.not.(poly == in_obj))then
         write(0,*) 'Test FAIL: "find" did not return the expected output for a list item storing a user derived type.'
         call ifsobs_abort()
      else
         write(0,*) '      PASSED: successfully retrieved a user derived type from the list using "find".'
      endif
   class default
      write(0,*) 'Test FAIL: "find" did not return the expected type from a list item storing a user derived type.'
      call ifsobs_abort()
  end select

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !
  ! 3. Test "get" function: returns item value for the current list node
  !
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  write(0,*) '   Testing %get() procedure:'

  ! Manually step through the list nodes, using "get" subroutine to extract values
  this_node => alist%next

  ! Test "get" with a REAL value
  out_real = -1.0
  call this_node%get(out_real)
  if(out_real /= in_real)then
    write(0,*) 'Test FAIL: output from "get" did not return the input <real> value. ', in_real,' /= ', out_real
    call ifsobs_abort()
  else
    write(0,*) '      PASSED: successfully retrieved a real value from the list using "get" : ',in_real, ' == ',out_real
  endif

  this_node => this_node%next

  ! Test "get" with an INTEGER value
  out_int = -1
  call this_node%get(out_int)
  if(out_int /= in_int)then
    write(0,*) 'Test FAIL: output from "get" did not return the input <integer> value. ', in_int,' /= ', out_int
    call ifsobs_abort()
  else
    write(0,*) '      PASSED: successfully retrieved a integer value from the list using "get" : ',in_int, ' == ',out_int
  endif

  this_node => this_node%next ! skip forward to the node containing the user derived type
  this_node => this_node%next

  ! Test "get" with a user derived type
  call this_node%get_generic(poly)  ! Note:  must call %GET_GENERIC() not %GET if you want to use unlimited polymorphism

  select type (poly)
   type is (user_type)
      write(0,*) '      User derived type test:'
      write(0,*) '         in%int_member   : ',in_obj%int_member
      write(0,*) '         in%char_member  : ',in_obj%char_member
      write(0,*) '         out%int_member  : ',poly%int_member
      write(0,*) '         out%char_member : ',poly%char_member
      if(.not.(poly == in_obj))then
         write(0,*) 'Test FAIL: "get" did not return the expected output for a list item storing a user derived type.'
         call ifsobs_abort()
      else
         write(0,*) '      PASSED: successfully retrieved a user derived type from the list using "get".'
      endif
   class default
      write(0,*) 'Test FAIL: "get" did not return the expected type from a list item storing a user derived type.'
      call ifsobs_abort()
  end select

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !
  ! 4. Test %has_key() function
  !
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  write(0,*) '   Testing %has_key()'

  ! First check that it returns True for a key that you know exists
  if(alist%has_key("foo"))then
     write(0,*) '      PASSED : "has_key()" returned True for a key which is known to be in the list.'
  else
     write(0,*) 'Test FAIL: "has_key()" returned False for a key which is known to be in the list.'
     call ifsobs_abort()
  endif

  ! Now check that it returns False for a key that you know isn't in the list
  if(.not.alist%has_key("notthere"))then
     write(0,*) '      PASSED : "has_key()" returned False for a key which is not in the list.'
  else
     write(0,*) 'Test FAIL: "has_key()" returned True for a key which is not in the list.'
     call ifsobs_abort()
  endif


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !
  ! 5. Test iterator
  !
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  write(0,*) '   Testing iterator'

  i = 0  ! counter just for test comparison
  error = .false.

  iterator = alist%begin()
  do while(iterator%has_next())
     this_node => iterator%next()

     write(0,*) '      :: ',trim(this_node%key)
     ! Check output from iterator is as expected
     i = i + 1
     select case(i)
        case(1)
            if(trim(this_node%key) /= "foo") error  = .true.
        case(2)
            if(trim(this_node%key) /= "bar") error  = .true.
        case(3)
            if(trim(this_node%key) /= "anna") error = .true.
        case(4)
            if(trim(this_node%key) /= "elsa") error = .true.
     end select
  enddo
 
  if(i /= 4) error = .true.
 
  if(error)then
     write(0,*) 'Test FAIL: iterator did not work as expected.'
     call ifsobs_abort()
  else
     write(0,*) '      PASSED : iterator worked as expected.'
  endif
 

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !
  ! 6. Test deep copy used in overloaded assignment operator works
  !
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  write(0,*) '   Testing deep copy "=" operator' 

  blist = alist   ! using overloaded '=' operator

  ! Modify the original list
  alist%next%key      = "modified_foo"
  alist%next%next%key = "modified_bar"

  if((blist%next%key /= "foo").or.(blist%next%next%key /= "bar"))then
     write(0,*) 'Test FAIL: deep copy "=" operator did not work as expected.'
     write(0,*) '   Found key : ',trim(blist%next%key), ' Expected: "foo"'
     write(0,*) '   Found key : ',trim(blist%next%next%key), ' Expected: "bar"'
     call ifsobs_abort()
  else
     write(0,*) '      PASSED : deep copy worked as expected - ',trim(blist%next%key)
  endif 

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !
  ! 7. Test destructor
  !
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  write(0,*) '   Testing %destroy():'
  call alist%destroy()
  if((alist%n /= 0).or.(associated(alist%next)))then
     write(0,*) 'Test FAIL: something went wrong with the list destructor.'
     call ifsobs_abort()
  else
     write(0,*) '      PASSED: list destructor completed without any obvious problems.'
  endif

  call blist%destroy()

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !
  ! 8. Test list stored within a list works when original list is destroyed
  !
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
 
   write(0,*) '   Testing list stored within a list:'
   call alist%append("first_item",1_JPIN)
   call alist%append("second_item",2.0_JPRL)
   
   call blist%append("item_a",10_JPIN)
   call blist%append("list_item",alist)
 
   call alist%destroy()
 
   ! blist should contain a copy of alist, even though alist itself no longer exists
   call blist%find_generic("list_item",poly)
 
   select type (poly)
     type is (ll)
         call poly%find("first_item",out_int)
         call poly%find("second_item",out_real)
         if((out_int /= 1_JPIN).or.(out_real /= 2.0_JPRL))then
             write(0,*) 'Test FAIL: something went wrong storing list within a list.'
             write(0,*) '  The output was not as expected after the original list was destroyed.'
             write(0,*) '   Expected : 1 , returned : ',out_int
             write(0,*) '   Expected : 2.0 , returned : ',out_real
             call ifsobs_abort()
         else
             write(0,*) '      PASSED: list within a list returned correct values even after original list was destroyed.'
             write(0,*) '          ',out_int, ' == 1 ,   ',out_real, ' == 2.0'
         endif
     class default
         write(0,*) 'Test FAIL: something went wrong storing list within a list when original list is destroyed.'
         call ifsobs_abort()
   end select
 
   call blist%destroy()
 
  write(0,*) 'COMPLETE: All linked list unit tests completed successfully.'

end program main
