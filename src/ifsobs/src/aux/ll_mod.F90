module ll_mod
    use dbase_kinds_mod
    use ifsobs_abort_mod

    ! TODO:
    !   -get_key,get_value,get(key,value) : fully implement getters / setters to avoid direct manipulation of node object
    !   -add %last to allow more efficient appends. 
    
    real(kind=jprl), parameter                       :: LL_UNSET = ODB_REAL_MDI

#ifdef __PGI
#define transfer(x,y) foo(x,y)
    real(8), external :: foo
#endif

    type ll
        !! A simple implementation of a singly-linked list of ll_node objects. This (ll) is the head node and doesn't actually contain any data.
        !! 
        !! Example: 
        !! 
        !!   Head [ll]  
        !!      -next    ->   node [ll_node]
        !!                     -key
        !!                     -value
        !!                     -next             ->  node [ll_node]
        !!                                            -key
        !!                                            -value
        !!                                            -next         -> node [ll_node]
        type(ll_node), pointer, public               :: next => null()       !! Pointer to the first ll_node in the list
        integer(kind=jpin), public                   :: n = 0                !! Number of nodes currently in the list
    contains
        procedure, public                            :: append
        procedure, public                            :: find_integer
        procedure, public                            :: find_real
!        procedure, public                           :: find_character
        procedure, public                            :: find_generic
        generic, public                              :: find => find_integer, find_real!,find_character
        procedure, public                            :: has_key
        procedure, public                            :: begin
        procedure, public                            :: deep_copy
        generic, public                              :: assignment(=) => deep_copy
        procedure, public                            :: to_int_arr
        procedure, public                            :: print
        procedure, public                            :: destroy => destroy_ll
    end type ll

    type ll_node
        !! Linked list node.
        character(len=strlen), public                :: key = ""          !! Node label (character string)
        class(*), allocatable, public                :: value             !! Contents of the node (can be of any type thanks to unlimited polymorphism)
        type(ll_node), pointer, public               :: next => null()    !! Pointer to next node in the list
    contains
        procedure, public                            :: get_integer
        procedure, public                            :: get_real
        !procedure, public                           :: get_character
        procedure, public                            :: get_generic
        generic, public                              :: get => get_integer, get_real !,get_character
    end type ll_node

    interface ll_node
!        module procedure :: ll_node_constructor
        module procedure ll_node_constructor
    end interface ll_node

    type ll_it
        !! Linked list iterator.
        type(ll_node), pointer                       :: current => null() !TODO: ,private
        class(ll), pointer                           :: source_list => null()      ! TODO: ,private
    contains
        procedure, public                            :: next
        procedure, public                            :: has_next
    end type ll_it

 contains
 
     function ll_node_constructor(value) result(this)
        implicit none
        class(*), optional, intent(in)            :: value
        type(ll_node)                             :: this

        this%key = ""
        if (present(value)) allocate(this%value, source=value)

     end function ll_node_constructor

     function begin(this) result(it)
        !! Returns a linked list iterator object (ll_it).
        !! Example:
        !!       call mylist%append("label1",3)
        !!       call mylist%append("label2",3.14)
        !!       myit = mylist%begin()
        implicit none
        class(ll),target, intent(in)              :: this
        type(ll_it)                               :: it    !! List iterator starting from the first node in the list
        
        it%source_list => this

     end function begin

     function has_next(this)
        !! Checks if there are any more list nodes over which to iterate.
        !! Example:
        !!   myit = mylist%begin()
        !!   do while(myit%has_next())
        !!      next_node => myit%next()
        !!   enddo
        implicit none
        class(ll_it), intent(inout)               :: this
        logical                                   :: has_next  !! Returns False if the iterator has reached the last node in the list

        has_next = .false.
        if(associated(this%current))then
            if(associated(this%current%next))     has_next = .true.
        else ! First time
            if(associated(this%source_list%next)) has_next = .true.
        endif
     end function

     function next(this) result(next_ll_node)
         !! Advances the iterator to the next node in the list and returns a pointer to the ll_node object.
         !! Example:
         !!   myit = mylist%begin()
         !!   do while (myit%has_next())
         !!     node => myit%next()
         !!   enddo
         implicit none
         class(ll_it), intent(inout)              :: this
         type(ll_node),pointer                    :: next_ll_node   !! Pointer to the next list node object

         if(associated(this%current))then
              this%current => this%current%next
         else ! First time
              this%current => this%source_list%next
         endif

         next_ll_node => this%current

     end function next

     subroutine append(this,key,value)
         !! Add a new node to the end of the list, populated with the given key and value.
         !! Example:
         !!   call mylist%append("mylabel",myvalue)
         !!
         !!    Note: the value is unlimited polymorphic so can be of any type (intrinsic or derived)
         implicit none
         class(ll), target, intent(inout)         :: this
         character(len=*), intent(in)             :: key        !! Node key/label string
         class(*), intent(in)                     :: value      !! Node value (can be of any type)
         type(ll)                                 :: ll_value
         class(ll_node), pointer                  :: current
         integer(kind=jpin)                       :: i
 
         nullify(current)
    
         ! If first node
         if(this%n == 0) allocate(this%next)
 
         current => this%next
 
         ! Fast-forward to end of list
         if(this%n > 1)then
             do i=2,this%n
                current => current%next         
             enddo
         endif
 
         ! Append new node (not required if first node as already inserted above)
         if(this%n > 0)then
            allocate(current%next)
            current => current%next
         endif
         
         current%key   = trim(key)

         ! Copy the value into the node
         select type(value)
            type is (ll) ! Special case: if value is a linked list; deep copy (using overloaded '=')
                ll_value = value
                allocate(current%value,source=ll_value)
            class default ! All other types of value
                allocate(current%value,source=value)
         end select

         this%n = this%n + 1
 
     end subroutine append


     subroutine find_integer(this,key,value)
        !! Searches the list for a node with the given key; if found returns the value from that node.
        !!
        !! Example:
        !! Note: the generic %find() procedure automatically calls find_integer() if the supplied value was an integer.
        !!
        !!    call mylist%append("a",1)
        !!    call mylist%append("b",2)
        !!
        !!    call mylist%find("b",my_int_val)
        !!     - my_int_val is now 2
        !! 
        implicit none
        class(ll), target, intent(in)       :: this
        character(len=*), intent(in)        :: key                !! Key/label of the node that you are searching for
        integer(kind=jpin), intent(out)     :: value              !! Value returned from the requested node (if found)
        class(*), pointer                   :: myptr
        class(ll_node), pointer             :: current => null()

        if(this%n > 0)then
            current => this%next
        else
            return
        endif

        ! Loop through entries until you find a match
        do
            if(trim(current%key) == trim(key))then
                myptr=> current%value
                select type(myptr)
                    type is (integer(kind=jpin))
!                       value = transfer(current%value,value)
                        value = myptr
                    class default
                        write(0,*) 'User Error: ll_mod % find_integer'
                        write(0,*) '            An integer has been passed to the linked list  %get (ll_mod.F90)'
                        write(0,*) '            However, this node (',trim(current%key),') contains an object of a different type.'
                        write(0,*) '            Please check your code.'
                        call ifsobs_abort()
                end select
                exit
            endif
            if(associated(current%next))then
                current => current%next
            else
                value = nint(LL_UNSET) ! No match found
                exit
            endif
        enddo

    end subroutine find_integer

    subroutine find_real(this,key,value)
        !! Searches the list for a node with the given key; if found returns the value from that node.
        !!
        !! Example:
        !! Note: the generic %find() procedure automatically calls find_real() if the supplied value was a real.
        !!
        !!    call mylist%append("a",1.0)
        !!    call mylist%append("b",2.0)
        !!
        !!    call mylist%find("b",my_real_val)
        !!     ! my_int_val is now 2.0
        implicit none
        class(ll), target, intent(in)       :: this
        character(len=*), intent(in)        :: key              !! Key/label of the node that you are searching for
        real(kind=jprl), intent(out)        :: value            !! Value returned from the requested node (if found)
        class(*), pointer                   :: myptr
        class(ll_node), pointer             :: current => null()

        if(this%n > 0)then
            current => this%next
        else
            return
        endif

        ! Loop through entries until you find a match
        do
            if(trim(current%key) == trim(key))then
                myptr=> current%value
                select type(myptr)
                    type is (real(kind=jprl))
!                        value = transfer(current%value,value)
                         value = myptr
                    class default
                        write(0,*) 'User Error: ll_mod % find_real()'
                        write(0,*) '            A real has been passed to the linked list  %get (ll_mod.F90)'
                        write(0,*) '            However, this node (',trim(current%key),') contains an object of a different type.'
                        write(0,*) '            Please check your code.'
                        call ifsobs_abort()
                end select
                exit
            endif
            if(associated(current%next))then
                current => current%next
            else
                value = real(LL_UNSET,JPRL) ! No match found
                exit
            endif
        enddo

    end subroutine find_real

!     subroutine find_character(this,key,value)
!         ! DOES NOT WORK WITH GFORTRAN 4.8.x
!         implicit none
!         class(ll), target, intent(in)       :: this
!         class(ll_node), pointer             :: current => null()
!         character(len=*), intent(in)        :: key
!         character(len=strlen), intent(out)  :: value
!         class(*), pointer                   :: myptr
! 
!         if(this%n > 0)then
!             current => this%next
!         else
!             return
!         endif
! 
!         ! Loop through entries until you find a match
!         do
!             if(trim(current%key) == trim(key))then
!                 myptr=> current%value
!                 select type(myptr)
!                     type is (character(len=*))
!!                        value = transfer(current%value,value)
!                         value = myptr
!                     class default
!                         write(0,*) 'User Error: ll_mod % find_character()'
!                         write(0,*) '            A character has been passed to the linked list  %get (ll_mod.F90)'
!                         write(0,*) '            However, this node (',trim(current%key),') contains an object of a different type.'
!                         write(0,*) '            Please check your code.'
!                         call ifsobs_abort()
!                 end select
!                 exit
!             endif
!             if(associated(current%next))then
!                 current => current%next
!             else
!                 value = "" ! No match found
!                 exit
!             endif
!         enddo
! 
!     end subroutine find_character

    subroutine find_generic(this,key,value)
        !! Searches the list for a node with the given key; if found returns the value from that node as a class(*).
        !!
        !! Example:
        !! Note: this version returns a pointer to an unlimited polymorphic (class(*)) object. 
        !!
        !!    type(my_type)                 :: obj1
        !!    type(my_other_type)           :: obj2    
        !!    class(*), pointer             :: my_poly
        !!
        !!    call mylist%append("a",obj1)
        !!    call mylist%append("b",obj2)
        !!
        !!    call mylist%find_generic("b",my_poly)
        !!     ! my_poly is now a pointer to a "my_other_type" object
        !!     ! But because this is class(*) we can only use it within a "select type" clause
        !!    
        !!    select type(my_poly)
        !!       type is (my_other_type)
        !!         ! Do something useful with my_poly
        !!    end select
        !! 
        implicit none
        class(ll), target, intent(in)       :: this
        character(len=*), intent(in)        :: key               !! Key/label of the node that you are searching for
        class(*), pointer, intent(out)      :: value             !! Pointer to the value in the requested node
        class(ll_node), pointer             :: current => null()     


        if(this%n > 0)then
            current => this%next
        else
            return
        endif

        ! Loop through entries until you find a match
        do
            if(trim(current%key) == trim(key))then
                value => current%value
                exit
            endif
            if(associated(current%next))then
                current => current%next
            else
                value => null()
                exit
            endif
        enddo

    end subroutine find_generic

    subroutine get_integer(this,value)
        !! Return a copy of the value in this node.
        !!
        !! Example:
        !!   Note: get_integer() is accessed through the generic interface %get() if the supplied value was integer.
        !!
        !!   call mynode%get(out_int_value)
        !!
        implicit none
        class(ll_node), target, intent(in)    :: this
        integer(kind=jpin), intent(inout)     :: value     !! Copy of value from the node
        class(*), pointer                     :: myptr
        
        myptr=> this%value
        select type(myptr)
           type is (integer(kind=jpin))
!             value = transfer(this%value,value)
              value = myptr
           class default
              write(0,*) 'User Error: ll_mod % get_integer()'
              write(0,*) '            An integer kind ',jpin,' has been passed to the linked list  %get (ll_mod.F90)'
              write(0,*) '            However, this node (',trim(this%key),') contains an object of a different type.'
              write(0,*) '            Please check your code.'
              call ifsobs_abort()
        end select

    end subroutine get_integer

    subroutine get_real(this,value)
        !! Return a copy of the value in this node.
        !!
        !! Example:
        !!   Note: get_real() is accessed through the generic interface %get() if the supplied value was real.
        !!
        !!   call mynode%get(out_real_value)
        !!
        implicit none
        class(ll_node), target, intent(in)    :: this
        real(kind=jprl), intent(inout)        :: value     !! Copy of value from the node
        class(*), pointer                     :: myptr

        myptr=> this%value
        select type(myptr)
           type is (real(kind=jprl))
              value = myptr
           class default
              write(0,*) 'User Error: ll_mod % get_real()'
              write(0,*) '            A real kind ',jprl, ' has been passed to the linked list  %get (ll_mod.F90)'
              write(0,*) '            However, this node (',trim(this%key),') contains an object of a different type.'
              write(0,*) '            Please check your code.'
              call ifsobs_abort()
        end select
    end subroutine get_real


    subroutine get_generic(this,value)
        !! Return a pointer to the value in this node.
        !!
        !! Example:
        !!   Note: get_generic returns a pointer to the polymorphic (class(*)) value in the node.
        !!
        !!   class(*), pointer      :: poly_value
        !!   call mynode%get(poly_value)
        !!
        !!   select type(poly_value)
        !!      type is (expected_type)
        !!        ! do something useful with poly_value
        !!   end select
        !!
        implicit none
        class(ll_node), target, intent(in)  :: this
        class(*), pointer, intent(out)      :: value  !! Pointer to the node value (unlimited polymorphic)

        value => null()
        if(.not.associated(value)) allocate(value,source=this%value)  ! Note: this line seems to be needed with Cray compiler, but causes a memory leak
        value => this%value

    end subroutine get_generic

    function has_key(this,key) result(exists)
        !! Determines if any nodes in the list have the supplied key/label.
        !! 
        !! Example:
        !!   key_exists = mylist%has_key("mykey")
        !!
        implicit none
        class(ll), target, intent(in)       :: this
        logical                             :: exists               !! True if any nodes in the list have the supplied key
        class(ll_node), pointer             :: current => null()
        character(len=*), intent(in)        :: key

        exists = .false.

        if(this%n > 0)then
            current => this%next
        else
            return
        endif

        ! Loop through entries until you find a match
        do
            if(trim(current%key) == trim(key))then
                exists = .true.
                exit
            endif
            if(associated(current%next))then
                current => current%next
            else
                exit
            endif
        enddo

    end function has_key

    subroutine deep_copy(copy_to_this,source_list)
        !! Copy a linked list. Note: this procedure is used to overload the "=" assignment operator.
        !!
        !! Example:
        !!      call list_b%deep_copy(list_a)
        !!
        !!   or achieve the same thing via the overloaded assignment operator:
        !!      b_list = a_list
        implicit none
        class(ll),intent(out)              :: copy_to_this        !! This list (the one you are copying to)
        type(ll), intent(in)               :: source_list         !! List you are copying from
        type(ll_node), pointer             :: copy_of_next_node
        type(ll_node), pointer             :: next_node
        class(ll_node), pointer            :: current_node
        integer(kind=jpin)                 :: i

        ! Copy the head node
        copy_to_this%n = source_list%n
        copy_to_this%next => source_list%next

        if(source_list%n > 0)then
            next_node => copy_to_this%next

            ! Loop through nodes, copy each and changing pointer in copied list
            do i=1,copy_to_this%n

                ! Copy next node (compatible with unlimited polymorphism)
                allocate(copy_of_next_node,source = next_node)

                ! Point to the copied next node
                if(i==1)then
                    copy_to_this%next => copy_of_next_node
                else
                    current_node%next => copy_of_next_node
                endif

                ! Move onto the next node
                current_node => next_node
                next_node => next_node%next

            enddo
        endif

    end subroutine deep_copy

    subroutine to_int_arr(this,intarr)
        !! Return an allocatable integer array of values stored in the list.
        !! If the values stored in the list are not integer or real, then it aborts.
        !!
        !! Example:
        !!    call mylist%to_int_arr(myarr)
        implicit none
        class(ll), target, intent(in)                :: this
        integer(kind=jpin), allocatable, intent(out) :: intarr(:)
        class(ll_node), pointer                      :: current
        class(*), pointer                            :: myptr
        integer(kind=jpin)                           :: i

        allocate(intarr(this%n))
        i=1

        if(associated(this%next))then
            current => this%next
            do
                myptr => current%value
                select type(myptr)
                    type is (real(kind=jprl))
                        intarr(i) = nint(myptr)
                    type is (integer(kind=jpin))
                        intarr(i) = myptr
                    class default
                        write(0,*) "ERROR : ll_mod % to_int_arr()"
                        write(0,*) "        Trying to copy data values from list into an integer array,"
                        write(0,*) "        but the value stored is neither integer nor real."
                        call ifsobs_abort()
                end select
                if(associated(current%next))then
                    current => current%next
                else
                    exit
                endif
                i = i + 1
            enddo
            nullify(current)
        endif

    end subroutine to_int_arr

    subroutine print(this)
        !! Print a human-readable summary of the list. Note: All keys in the list are printed, but printing of values is currently only implemented for real and integer values.
        !! 
        !! Example:
        !!  call mylist%print()
        !!
        implicit none
        class(ll), target, intent(in)        :: this
        class(ll_node), pointer              :: current
        class(*), pointer                    :: myptr

        if(associated(this%next))then
            current => this%next
            do
                write(0,*) '--------'
                write(0,*) 'Key   : ',trim(current%key)
                myptr => current%value
                select type(myptr)
                    type is (real(kind=jprl))
                        write(0,*) 'Value : ',myptr
                    type is (integer(kind=jpin))
                        write(0,*) 'Value : ',myptr
                    class default
                        write(0,*) 'Value : Print not implemented for the type of this list item.'
                end select
                if(associated(current%next))then
                    current => current%next
                else
                    exit
                endif
            enddo
            nullify(current)
        endif

    end subroutine print

    recursive subroutine destroy_ll(this)
        !! Destructor: frees up memory used by the linked list (including all of its nodes).
        !! Example:
        !!   call mylist%destroy()
        implicit none
        class(ll), intent(inout)            :: this
        class(ll_node), pointer             :: next_node
        class(ll_node), pointer             :: current_node
        class(*),pointer                    :: poly_value
        integer(kind=jpin)                  :: i
 
        if(this%n > 0)then
            next_node => this%next

            do i=1,this%n
                current_node => next_node
                next_node => next_node%next
                poly_value => current_node%value
                select type (poly_value)
                    type is (ll)
                        call poly_value%destroy()
                end select
                deallocate(current_node%value)
                deallocate(current_node)
            enddo
        endif
        nullify(this%next)
        this%n = 0

    end subroutine destroy_ll

end module ll_mod

