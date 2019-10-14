program main

   use dbase_kinds_mod
   use dbase_view_mod
   use dbase_view_parallel_mod
   use mpl_module

   implicit none

   type(dbase_view)                :: viewa
   type(dbase_view)                :: viewb
   integer(kind=jpin)              :: myproc
   integer(kind=jpin)              :: nproc
   integer(kind=jpin)              :: ito
   integer(kind=jpin)              :: itag_send
   integer(kind=jpin)              :: itag_recv
   logical                         :: same
!   real(kind=jprl),allocatable     :: buffer(:)
   type(msg_store)                 :: buffer
   integer(kind=jpin)              :: rc

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Basic test of message passing functionality 
   ! for dbase_view objects.
   !
   ! The test is designed to run on 2 MPI tasks.
   ! Each task generates a dbase_view object (both identical)
   ! and sends it to the other task.
   !
   ! The received task is then compared against the locally
   ! created one.
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   call mpl_init()

   myproc = mpl_myrank()
   nproc  = mpl_nproc()

   ! Check parallel configuration is correct
   if(nproc /= 2)then
      write(0,*) 'Aborting. This test is intended to be run with 2 PEs only.'
      call mpl_abort()
   endif

   if(myproc==1)then
      write(0,*) "Starting unit tests for dbase_view_parallel_mod:"
   endif

   ! Generate a view
   call generate_sample_view(viewa,zero=.false.)

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Test 1:  non-blocking send/recv
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   if(myproc==1)then
      write(0,*) "   Testing view_send() and view_recv() in non-blocking mode"
   endif


   ! Decide which messages get passed where
   select case(myproc)
      case(1)
        ito   = 2
        itag_send  = 2
        itag_recv  = 1
      case(2)
        ito   = 1
        itag_send  = 1
        itag_recv  = 2
   end select

   ! Send the view to the other process
   rc = view_send(viewa,tag=itag_send,to=ito,block=.false.,buffer=buffer)

   ! Recieve a view from the other process
   rc = view_recv(viewb,tag=itag_recv)

   ! Check that the received view is the same as the sent view
   same = (viewa == viewb)

   if(.not.same)then
        write(0,*) 'TEST FAILED: received view differs from the sent view.'
        if(myproc == 1)then
           call viewa%print_summary()
           call viewb%print_summary()
        endif
        call mpl_abort()
   else
        if(myproc == 1)then
           write(0,*) '      PASSED : received view identical to sent view'
        endif
   endif

   call mpl_barrier()
   call viewb%destroy()
   call buffer%finalize()

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Test 2:  blocking send from PE 2 / recv on PE 1
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   if(myproc==1)then
      write(0,*) "   Testing view_send() and view_recv() in blocking mode"
   endif

   if(myproc == 2)then
      rc = view_send(viewa,tag=555,to=ito,block=.true.)
   elseif(myproc == 1)then
      rc = view_recv(viewb,tag=555)

      ! Check received view is correct
      same = (viewa == viewb)
      if(.not.same)then
        write(0,*) 'TEST FAILED: received view differs from the sent view.'
        call viewa%print_summary()
        call viewb%print_summary()
        call mpl_abort()
      else
         write(0,*) '      PASSED : received view identical to sent view'
      endif 
   endif

   call mpl_barrier()
   call viewa%destroy()
   call viewb%destroy()

   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ! Test 3:  Check everything works with %data arrays allocated as 0:ncols (non-blocking send/recv)
   !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  ! Generate a view
   call generate_sample_view(viewa,zero=.true.)

   if(myproc==1)then
      write(0,*) "   Testing 0:ncols %data array view_send() and view_recv() in non-blocking mode"
   endif

   ! Send the view to the other process
   rc = view_send(viewa,tag=itag_send,to=ito,block=.false.,buffer=buffer)

   ! Recieve a view from the other process
   rc = view_recv(viewb,tag=itag_recv)

   ! Check that the received view is the same as the sent view
   same = (viewa == viewb)

   if(.not.same)then
        write(0,*) 'TEST FAILED: received view differs from the sent view.'
        if(myproc == 1)then
           call viewa%print_summary()
           call viewb%print_summary()
        endif
        call mpl_abort()
   else
        if(myproc == 1)then
           write(0,*) '      PASSED : received view identical to sent view'
        endif
   endif

   call mpl_barrier()
   call viewb%destroy()

   call buffer%finalize()

   call viewa%destroy()
   call viewb%destroy()

   call mpl_end()


contains

   subroutine generate_sample_view(myview,zero)
      use dbase_view_mod
      implicit none
      type(dbase_view), intent(inout)   :: myview
      logical, intent(in)               :: zero
      character(len=strlen)             :: colnames(5)
      integer(kind=jpin)                :: rc

      myview%view_name = "test_view"

      ! Setup some columns
      colnames(1) = "seqno@hdr"
      colnames(2) = "lat@hdr"
      colnames(3) = "lon@hdr"
      colnames(4) = "obsvalue@body"
      colnames(5) = "datum_status@body"

      rc = myview%set_colnames(colnames)
      rc = myview%set_coltypes((/ODB_TYPE_INT,ODB_TYPE_DOUBLE,ODB_TYPE_DOUBLE,ODB_TYPE_DOUBLE,ODB_TYPE_BITFIELD/))

      ! Set number of rows
      rc = myview%set_nrows(4)

      ! Generate a sample with 0:ncols instead of 1:ncols
      if(zero)then
        deallocate(myview%data)
        allocate(myview%data(myview%nrows,0:myview%ncols))
      endif

      ! Fill with missing values
      call myview%fill_mdi()

      ! Set some bitfield info

      myview%columns(5)%bitfield_meta%name = "datum_status@body"
      allocate(myview%columns(5)%bitfield_meta%members(2))
      myview%columns(5)%bitfield_meta%members(1)%bitname = "active"
      myview%columns(5)%bitfield_meta%members(1)%nbits  = 1
      myview%columns(5)%bitfield_meta%members(2)%bitname = "passive"
      myview%columns(5)%bitfield_meta%members(2)%nbits  = 1

   end subroutine generate_sample_view

end program
