module partition_dbase_mod
   use dbase_kinds_mod
   use dbase_view_mod
   use dbase_view_distribute_mod
   use dbase_view_parallel_mod, only : msg_store, msg_store_node
   use dbase_mod
   use ifsobs_abort_mod
   use mpl_module, only : mpl_allreduce, mpl_barrier
   use yomhook,    only : lhook, dr_hook

   implicit none

contains

   function repartition_dbase(in_dbase,out_dbase,partition_method) result(nrows_tot)
      use dbase_view_parallel_mod
      !! Copies data from input database into output database, repartitioning as required.
      !! The number of partitions in the input and output database may be different.
      class(dbase), intent(inout)            :: in_dbase          !! Input database object (from which you want to copy the data)
      class(dbase), intent(inout)            :: out_dbase         !! Output database object (into which you want to copy the data)
      integer(kind=jpin), intent(in)         :: partition_method  !! Partitioining method (as defined in dbase_view_distribute_mod)
      integer(kind=jpin)                     :: nrows_tot         !! Number of rows put into output database from this processor
      integer(kind=jpin)                     :: nrows_in_this_pe
      integer(kind=jpin)                     :: nreports_in_this_pe
      integer(kind=jpin)                     :: nrows_out_this_pe
      integer(kind=jpin)                     :: nreports_out_this_pe
      integer(kind=jpin)                     :: nrows_in_tot
      integer(kind=jpin)                     :: nrows_out_tot
      integer(kind=jpin)                     :: nreports_in_tot
      integer(kind=jpin)                     :: nreports_out_tot
      integer(kind=jpin)                     :: rc
      type(dbase_view)                       :: view
      type(dbase_view)                       :: subview
      type(dbase_view), allocatable          :: all_subviews(:)
      type(dbase_view), allocatable          :: local_subviews(:,:)
      type(dbase_view)                       :: all_local_view
      type(dbase_view)                       :: out_view
      integer(kind=jpin)                     :: nproc, procid
      integer(kind=jpin)                     :: i,j,k
      type(msg_store)                        :: buffer
      integer(kind=jpin)                     :: poolid
      logical, allocatable                   :: mask(:)
      integer(kind=jpin), allocatable        :: destinations(:)
      integer(kind=jpin)                     :: dest_pe
      integer(kind=jpin)                     :: n_to_receive
      integer(kind=jpin)                     :: nreceived
      real(kind=jprl)                        :: zhook
 
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !
      ! Discussion about the method used here:
      !
      ! First a few facts:
      !  The input database and output database may have a different number of pools.
      !  The number of MPI tasks that are used to run this application may be different from either in_dbase%npools, or out_dbase%npools
      !  The application needs to be able to run in serial mode (compiled against mpi_serial library) and so sends to self are not allowed.
      !
      ! There are 2 main sections to this function.
      !   Section 1: 
      !       -loops through the partitions/pools in the input database owned by this processor
      !         -reads the data into a dbase_view
      !         -a partitioning algorith assigns an output partition/pool for each row in the view
      !         -a subview is created for each output pool (for the data in this input pool)
      !         -if the output pool is owned by this processor, then the subview is stored in an array for later use
      !         -otherwise, the subview is sent via a non-blocking MPI send to the processor which owns that partition.
      !
      !   Section 2:
      !       -loops through the partitions/pools in the output database owned by this processor
      !       -it receives subviews destined for this partition sent from other processors
      !       -concatenates the received subviews and the locally stored subviews (from input pools owned by this processor)
      !        into a single output view
      !       -this output view is then imported into the output database into the appropriate partition.
      !
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      call dr_hook('partition_dbase_mod % repartition_dbase',0,zhook)

      ! Pick up MPI processor info already stored in the dbase objects
      nproc = in_dbase%nproc
      procid = in_dbase%procid
 
      nrows_tot = 0
     
      nreports_in_this_pe = 0
      nrows_in_this_pe    = 0

      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      ! Section 1: Read and Send section
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      if((in_dbase%nlocal_pools > 0).and.(out_dbase%nlocal_pools > 0))then
         allocate(local_subviews(out_dbase%nlocal_pools,in_dbase%nlocal_pools))
      endif

      ! Loop over local input pools
      do i=1,in_dbase%nlocal_pools
         poolid = in_dbase%local_pool_ids(i)
     
         ! Read data from input database
         rc = in_dbase%export(view,poolno=poolid)
     
         ! Count number of rows and reports (for comparison after repartitioning)
         call view%setup_report_indices()
         nreports_in_this_pe = nreports_in_this_pe + view%nreports
         nrows_in_this_pe    = nrows_in_this_pe    + view%nrows
    
         ! For safety: reset primary key values sequentially
         !   -protect against scenarios where we have repeated values are in the primary_key which could potentially become consecutive and corrupt reports after subsetting
         call view%reset_pk()

         ! Assign partitions  ! TODO: add option to pass in function pointer so user can supply custom partitioning algorithm
         select case(partition_method)
            case(IFSOBS_PARTITION_ROUND_ROBIN)
               allocate(destinations(view%nrows))
               ! Calculate destination pools for each row
               call view_assign_destination_round_robin(view,destinations,primary_key=view%primary_key, &
                                                      & pe_min=1,pe_max=out_dbase%npools)

            case default
               write(0,*) "ERROR: Unknown partition method requested."
               call ifsobs_abort()
         end select
     
         allocate(mask(view%nrows))
     
         ! Loop over output pools
         do j=1,out_dbase%npools   ! TODO: this might involve sending empty views
     
              ! Create subview for all rows which are to be sent to this destination
              mask = (destinations == j)
              call view%subset(mask,subview)
              ! Determine which processor owns this output/destination pool
              dest_pe = out_dbase%global_pool_map(j)

              ! If the output pool is not owned by this processor then send the data to the owner pe
              if (dest_pe /= procid)then

                 ! Send the subview to the destination
                 rc = view_send(subview,to=dest_pe,tag=j,buffer=buffer,block=.false.)
                 call subview%destroy()

              ! If the output pool is owned by this processor then store the data in a storage array
              else

                 ! Find local pool id from global pool id
                 do k=1,out_dbase%nlocal_pools
                     if(out_dbase%local_pool_ids(k) == j) exit
                 enddo

                 ! Store the data in the storage array
                 local_subviews(k,i) = subview
                 call subview%destroy()
              endif
     
         enddo
         deallocate(mask)
         if(allocated(destinations)) deallocate(destinations)
         call view%destroy()
      enddo


      nreports_out_this_pe = 0 
      nrows_out_this_pe    = 0
    
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      ! Section 2 : Receive and write section
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
     
      ! Loop over local output pools
      do i=1,out_dbase%nlocal_pools
         poolid = out_dbase%local_pool_ids(i)
         n_to_receive = count(in_dbase%global_pool_map /= procid)
         allocate(all_subviews(n_to_receive+1))
         nreceived = 0
     
         ! Receive message from all other processors
         do j=1,in_dbase%npools
            if(in_dbase%global_pool_map(j) /= procid)then  ! if this input pool is not owned by this PE, then expect to receive a message

               rc = view_recv(subview,tag=poolid)

               nreceived = nreceived + 1
               all_subviews(nreceived) = subview
            endif
         enddo
 
         ! Concatenate all locally stored subviews for this output pool
         !  Explanation: there may be more than one input pool owned by this processor
         !              -each of which has data intended for this (locally owned) output pool
         if(in_dbase%nlocal_pools > 0) call all_local_view%cat(local_subviews(i,:))

         ! Add the locally stored data to the array of data received from other processors
         if(all_local_view%nrows > 0)    all_subviews(nreceived + 1) = all_local_view
         call all_local_view%destroy()
     
         ! Concatenate local and received subviews for this output partition into a single view
         call out_view%cat(all_subviews)
         call out_view%postproc_columns()
         call out_view%setup_report_indices()
 
         ! Put the view for this partition into the output database
         rc = out_dbase%import(out_view,poolno=poolid)
         nrows_tot = nrows_tot + rc
         nreports_out_this_pe = nreports_out_this_pe + out_view%nreports
         nrows_out_this_pe    = nrows_out_this_pe    + out_view%nrows
     
         call out_view%destroy()
     
         ! Destroy the array of views
         do j=1,size(all_subviews,dim=1)
           call all_subviews(j)%destroy()
         enddo
         if(allocated(all_subviews)) deallocate(all_subviews)
     
      enddo

      ! Destroy local view storage array
      if(allocated(local_subviews))then
         do i=1,size(local_subviews,dim=1)
            do j=1,size(local_subviews,dim=2)
                call local_subviews(i,j)%destroy()
            enddo
         enddo
         deallocate(local_subviews)
      endif

      call mpl_barrier()  ! Barrier needed before send buffer is destroyed

      ! Validation: check that number of rows,reports from input database matches that in output (repartitioned) database
      if(nproc > 1)then
         nreports_in_tot = nreports_in_this_pe
         call mpl_allreduce(nreports_in_tot,"SUM",ldreprod=.false.,cdstring="report_in_sum")
         nreports_out_tot = nreports_out_this_pe
         call mpl_allreduce(nreports_out_tot,"SUM",ldreprod=.false.,cdstring="report_out_sum")
         nrows_in_tot = nrows_in_this_pe
         call mpl_allreduce(nrows_in_tot,"SUM",ldreprod=.false.,cdstring="rows_in_sum")
         nrows_out_tot = nrows_out_this_pe
         call mpl_allreduce(nrows_out_tot,"SUM",ldreprod=.false.,cdstring="rows_out_sum")
      else
         nrows_in_tot     = nrows_in_this_pe
         nrows_out_tot    = nrows_out_this_pe
         nreports_in_tot  = nreports_in_this_pe
         nreports_out_tot = nreports_out_this_pe
      endif

      if(procid==1)then
            write(0,*) "Re-partitioning complete:"
            write(0,*) "  nrows_in     : ",nrows_in_tot
            write(0,*) "  nrows_out    : ",nrows_out_tot
            write(0,*) "  nreports_in  : ",nreports_in_tot
            write(0,*) "  nreports_out : ",nreports_out_tot
      endif

      if((nrows_in_tot /= nrows_out_tot).or.(nreports_in_tot /= nreports_out_tot))then
         if(procid == 1)then
            write(0,*) "ERROR: partition_dbase_mod % repartition_dbase()"
            write(0,*) "       Something has gone wrong; the output data after repartitioning was not consistent with the input data."
            call ifsobs_abort()
         endif
      endif

      ! Tidy up
      call buffer%finalize()
      call subview%destroy()

      call mpl_barrier()  ! To keep log output tidy

      call dr_hook('partition_dbase_mod % repartition_dbase',1,zhook)

   end function repartition_dbase

end module partition_dbase_mod
