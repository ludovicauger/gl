program main
#ifdef ODB_API_SUPPORT
   use odb2_dbase_mod
   use dbase_view_mod
   use dbase_view_distribute_mod
   use dbase_view_parallel_mod
   use mpl_module, only : mpl_init, mpl_end, mpl_myrank, mpl_nproc, mpl_barrier, mpl_abort   

   ! A test of the partitioning, distribution and re-merging functionality of ifsobs.
   ! Description:
   !    1.Data is loaded into view
   !    2.The view is partitioned using round robin partitioning
   !    3.subviews created for each partition
   !    4.subviews sent to destination PE
   !    5.On the destination PE:
   !        -subview received
   !        -column 1 modified (set to local proc id)
   !        -send the subviews back to PE 1
   !    6.PE 1:
   !        -receives the subviews for each partition
   !        -merges them back in place to the orginal view
   !    7.A check is then performed to see that column 1 matches the originally assigned destination PE.
   !
   ! This integration test checks the following components:
   !      view_assign_destination_round_robin()
   !      %subview()
   !      view_send()
   !      view_recv()
   !      %copy_rows_from()

   implicit none
   integer(kind=jpin)               :: myproc
   integer(kind=jpin)               :: nproc
   integer(kind=jpin), allocatable  :: destinations(:)
   type(odb2_dbase)                 :: mydb
   type(dbase_view)                 :: myview
   type(dbase_view)                 :: subview
   integer(kind=jpin)               :: rc
   character(len=strlen)            :: input_filename
   logical                          :: llfail
   integer(kind=jpin)               :: i,j
   logical, allocatable             :: mask(:)
   type(msg_store)                  :: buffer

   call mpl_init()

   myproc = mpl_myrank()
   nproc  = mpl_nproc()

   mydb%procid = myproc
   mydb%nproc  = nproc

   llfail = .false.

   if(myproc == 1)then
      write(0,*) "Starting unit tests for dbase_view_distribute_mod:"

      ! Load some data into a view
      input_filename = "gpsro_sample.odb"
      rc = mydb%open(filename=input_filename, rw="r")
      rc = mydb%export(myview)

      write(0,*) "Loaded file : ",myview%nrows, myview%ncols

      ! Round robin assignment
      allocate(destinations(myview%nrows))
      call view_assign_destination_round_robin(myview,destinations,primary_key="seqno@hdr")

      ! Do some basic sanity checks on the assigned destinations
      if((maxval(destinations) > nproc).or.(minval(destinations) < 1))then
        llfail = .true.
      endif
      if(size(destinations,dim=1) /= myview%nrows)then
        llfail = .true.
      endif

      ! Abort if failed test
      if(llfail)then
          write(0,*) "   FAILED : view_assign_destination_round_robin produced invalid destinations"
          call mpl_abort()
      endif
 
      allocate(mask(myview%nrows))

      ! Loop over destination pools
      do i=maxval(destinations),minval(destinations),-1  ! Go backwards so subview for PE 1 is left at end

         ! Create subview for all rows which are to be sent to this destination
         mask = (destinations == i)
         call myview%subset(mask,subview)
         subview%data(:,1)=real(i)

         if (i==myproc) cycle ! don't send to self

         ! Send the subview to the destination
         rc = view_send(subview,to=i,tag=i,buffer=buffer,block=.false.)
         call subview%destroy()

      enddo
      deallocate(mask)
   endif


   ! Other tasks, receive views from PE 1
   if(myproc /= 1)then
      rc = view_recv(subview,tag=myproc)
   endif

   call mpl_barrier()

   ! Safe to destroy storage buffer now all tasks have received their messages   
   if(myproc == 1) call buffer%finalize()

   ! Modify the data locally (change values in column 1 equal to processor id)
   subview%data(:,1) = myproc

   if(myproc /= 1)then
      ! Send back to source
      rc = view_send(subview,to=1,tag=myproc,buffer=buffer,block=.false.)
   else
      mask = (destinations == 1)
      rc = myview%copy_rows_from(subview,mask)
   endif
   
   write(0,*) "   MPI-task : ",myproc, " has a partition with ",subview%nrows, " rows"


   ! Source PE receives views back from all other PEs
   if(myproc==1)then
      call subview%destroy()
      do i=minval(destinations),maxval(destinations)
         if(i==myproc) cycle
         rc = view_recv(subview,tag=i)
         mask = (destinations == i)
         rc = myview%copy_rows_from(subview,mask)
         call subview%destroy()
      enddo

      ! Checks that modified values are as expected
      do i=minval(destinations),maxval(destinations)
         if(i==myproc) cycle
         do j=1,myview%nrows
            if(myview%data(j,1) /= destinations(j))then
              write(0,*) "   FAILED: after merging subviews from other processors, the modified view data was not as expected."
              write(0,*) "     Expected : ",destinations(j)
              write(0,*) "     Returned : ",myview%data(j,1)
              call mpl_abort()
            endif
         enddo
      enddo

      write(0,*) "PASSED. After distribution, local modification, return and merge - all data as expected."
      deallocate(destinations)
   endif


   call mpl_barrier()

   call buffer%finalize()
   call subview%destroy()
   call myview%destroy()
   call mpl_end()

#endif
end program main
