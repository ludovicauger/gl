module dbase_view_parallel_mod
   use dbase_kinds_mod
   use dbase_view_mod
   use mpl_module, only : mpl_send, mpl_probe, mpl_recv, JP_BLOCKING_STANDARD, JP_NON_BLOCKING_STANDARD, mpl_myrank
   use ifsobs_abort_mod

   implicit none
   private

   integer(kind=jpin), parameter  :: IFSOBS_MAX_BUFFER_SIZE = 100000000   ! TODO: RETIRE THIS ONCE MPL_PROBE WORKING

   ! List of allocatable real arrays used to store sent messages for non-blocking message passing
   ! Note: decided not to try using ll_mod as allocatable array values in unlimited polymorphism may possibly get tricky/dangerous.
   type msg_store_node
      real(kind=jprl), allocatable   :: msg(:)
      type(msg_store_node), pointer  :: next
   end type msg_store_node
   type msg_store
      type(msg_store_node), pointer  :: next
      integer(kind=jpin)             :: n=0
   contains
      procedure, public              :: append
      procedure, public              :: finalize => finalize_msg_store
   end type msg_store

   public  msg_store_node, msg_store, view_send, view_recv, append

contains

  function view_send(view,to,tag,block,buffer) result(len_msg)
      !! Message passing send of dbase_view object to the specified task.
      !!  Example:
      !!
      !!   Blocking message passing send:
      !!       rc = view_send(myview,to=3,tag=12) 
      !!
      !!   Non-blocking message passing send
      !!       rc = view_send(myview,to=3,tag=12,block=.false.,buffer=myarr)
      !!
      class(abstract_dbase_view), intent(in)                :: view       !! View that you want to send
      integer(kind=jpin), intent(in)                        :: tag        !! Message tag
      integer(kind=jpin), intent(in)                        :: to         !! PE to which to send to the view
      logical, intent(in), optional                         :: block      !! Use blocking message passing (default = .true.)
      type(msg_store), intent(inout), optional              :: buffer     !! List storing multiple sent messages
      class(msg_store_node), pointer                        :: latest_node
      integer(kind=jpin)                                    :: len_msg    !! Length of sent message
      integer(kind=jpin)                                    :: iblock
      integer(kind=jpin)                                    :: irequest
      real(kind=jprl), allocatable                          :: msg_buffer(:)

      if(present(block))then
         select case(block)
            case(.true.)
                iblock = JP_BLOCKING_STANDARD
            case(.false.)
                iblock = JP_NON_BLOCKING_STANDARD
                if(.not.present(buffer))then
                   write(0,*) 'User Error: dbase_view_parallel_mod :: view_send'
                   write(0,*) '    Non-blocking message passing was requested,'
                   write(0,*) '    but no buffer argument was provided to store'
                   write(0,*) '    the sent messages.'
                   write(0,*) '    Please provide a buffer argument to view_send'
                   write(0,*) '    or use blocking message passing.'
                   call ifsobs_abort()
                endif
         end select
      else
        iblock =  JP_BLOCKING_STANDARD
      endif

      ! Pack the view into a message array
      msg_buffer = view%serialize()
      len_msg = size(msg_buffer,dim=1)

      ! Non-blocking message passing specific section
      if(iblock == JP_NON_BLOCKING_STANDARD)then

         ! Put the message into the storage buffer (position described by ifirst:ilast)
         latest_node => buffer%append(msg_buffer)

         ! Send the message using the storage buffer
         call mpl_send(latest_node%msg(:),kdest=to,ktag=tag,kmp_type=iblock,krequest=irequest)

      ! Blocking message passing specific section
      elseif(iblock == JP_BLOCKING_STANDARD)then
         call mpl_send(msg_buffer,kdest=to,ktag=tag,kmp_type=iblock,krequest=irequest)
      endif

      deallocate(msg_buffer)

   end function view_send


   function view_recv(view,tag,block,from) result(msg_len)
      !! Message passing receive of dbase_view object from message with the supplied tag.
      !!  Example:
      !!
      !!       rc = view_recv(myview,tag=12)
      !!
      class(abstract_dbase_view), intent(out)   :: view       !! Recieved view
      integer(kind=jpin), intent(in)            :: tag        !! Message tag
      integer(kind=jpin), intent(out), optional :: from       !! PE from which this message was received
      logical, intent(in), optional             :: block      !! Use blocking message passing (default = .true.)
      integer(kind=jpin)                        :: msg_len    !! Length of received message
      integer(kind=jpin)                        :: iblock
      integer(kind=jpin)                        :: isize
      real(kind=jprl),allocatable               :: msg_buffer(:)
      integer(kind=jpin)                        :: rc

      if(present(block))then
         select case(block)
            case(.true.)
                iblock = JP_BLOCKING_STANDARD
            case(.false.)
                iblock = JP_NON_BLOCKING_STANDARD
         end select
      else
        iblock =  JP_BLOCKING_STANDARD
      endif

      ! Detect the size of the incoming message
!      call mpl_probe(krecvtag=tag,kfrom=from,kcount=isize,ldwait=.true.)   ! TODO: once ifsobs inside IFS repo, try this line using updated MPL library
!      isize = isize / jprl
      isize=IFSOBS_MAX_BUFFER_SIZE
      allocate(msg_buffer(isize))

      ! Recieve the message
      call mpl_recv(msg_buffer,ktag=tag,kmp_type=iblock,ksource=from)

      ! Unpack the message
      rc = view%deserialize(msg_buffer)

      ! Return code
      msg_len = msg_buffer(1)

      deallocate(msg_buffer)

   end function view_recv

   function append(this,new_msg) result(current)
      ! Iterate through the list and append a new message to the end
      class(msg_store), intent(inout),target          :: this
      real(kind=jprl), allocatable, intent(in)        :: new_msg(:)
      class(msg_store_node), pointer                  :: current
      integer(kind=jpin)                              :: i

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

      ! Copy the msg to the node
      allocate(current%msg(size(new_msg,dim=1)))
      current%msg = new_msg

      this%n   = this%n+1

   end function append

   subroutine finalize_msg_store(this)
         class(msg_store), intent(inout)     :: this
         type(msg_store_node), pointer       :: current_node
         integer(kind=jpin)                  :: i

         current_node => this%next
         if(this%n > 0)then
          do i=1,this%n
            if(allocated(current_node%msg)) deallocate(current_node%msg)
             current_node => current_node%next
          enddo
         endif
         this%n = 0
   end subroutine finalize_msg_store
             
end module dbase_view_parallel_mod
