module superob_dbase_mod
   use dbase_kinds_mod
   use dbase_view_mod
   use dbase_view_distribute_mod
   use dbase_view_parallel_mod, only : msg_store, msg_store_node
   use dbase_mod
   use ifsobs_abort_mod
   use mpl_module, only : mpl_barrier, mpl_send, mpl_recv, JP_NON_BLOCKING_STANDARD, JP_BLOCKING_STANDARD
   use yomhook   ,only : lhook, dr_hook

   implicit none

contains

    function superob(in_dbase,sql,columns_to_average,partition_method,local_out_view) result(nrows_tot)
      use stats_aggregator_mod
      use dbase_view_parallel_mod, only : view_send, view_recv

      !! Performs "superobbing" aka averaging for a database of selected values within each defined partition
      class(dbase), intent(inout)                  :: in_dbase                  !! Input view which is to be partitioned and redistributed
      character(len=strlen), intent(in)            :: sql                       !! Name of SQL used to subset data from in_dbase
      character(len=strlen), intent(in)            :: columns_to_average(:)     !! Output database object (into which you want to copy the data)
      integer(kind=jpin), intent(in)               :: partition_method          !! Partitioining method (as defined in dbase_view_distribute_mod)
      type(dbase_view), intent(inout)              :: local_out_view     !! Output view containing the superobbed values for the locally owned partitions
      integer(kind=jpin)                           :: nrows_tot                 !! Number of output rows in the locally owned partitions
      integer(kind=jpin)                           :: rc
      integer(kind=jpin)                           :: out_npools ! TODO: DO THIS PROPERLY PWL
      integer(kind=jpin)                           :: nlocal_partitions ! TODO: DO THIS PROPERLY PWL
      integer(kind=jpin), allocatable              :: pool_owners(:) ! TODO: DO THIS PROPERLY PWL
      integer(kind=jpin), allocatable              :: local_partition_ids(:) ! TODO: DO THIS PROPERLY PWL
      integer(kind=jpin)                           :: jlocal
      type(dbase_view)                             :: view
      type(dbase_view)                             :: subview
      type(dbase_view), allocatable                :: local_subviews(:)
      integer(kind=jpin)                           :: nproc, procid
      integer(kind=jpin)                           :: i,j,k
      integer(kind=jpin)                           :: icol, ichan
      integer(kind=jpin)                           :: idx
      integer(kind=jpin)                           :: itag
      type(msg_store)                              :: buffer
      class(msg_store_node), pointer               :: latest_node
      integer(kind=jpin)                           :: poolid
      logical, allocatable                         :: mask(:)
      integer(kind=jpin), allocatable              :: destinations(:)
      integer(kind=jpin)                           :: dest_pe
      integer(kind=jpin)                           :: n_to_receive
      integer(kind=jpin)                           :: nreceived
      integer(kind=jpin)                           :: nchans
      integer(kind=jpin)                           :: irequest
      type(stats_aggregator), allocatable          :: stats(:,:)
      type(stats_aggregator), allocatable          :: local_stats(:,:,:)
      type(stats_aggregator)                       :: this_stats
      type(stats_aggregator), allocatable          :: all_stats(:,:)
      real(kind=jprl), allocatable                 :: z(:)
      integer(kind=jpin)                           :: first_seqno_in_partition
      integer(kind=jpin)                           :: ilatest
      logical, allocatable                         :: mask_first_report(:)
      real(kind=jprl), allocatable                 :: tmp(:)
      real(kind=jprl)                              :: zhook

      call dr_hook('partition_dbase_mod % superob',0,zhook)

      ! Pick up MPI processor info already stored in the dbase objects
      nproc = in_dbase%nproc
      procid = in_dbase%procid

      nrows_tot = 0
      nchans = 0

      ! TODO: THIS HARDWIRE ONLY UNTIL YOU GET THIS AREA FIGURED OUT
      out_npools = 100 
      allocate(pool_owners(out_npools))
      nlocal_partitions = 0
      do i = procid,out_npools,nproc
         nlocal_partitions = nlocal_partitions + 1
      enddo
      allocate(local_partition_ids(nlocal_partitions))
      j=1
      jlocal=1
      do i=1,out_npools
         if(j==procid)then
            local_partition_ids(jlocal) = i
            jlocal = jlocal + 1
         endif
         pool_owners(i) = j
         j = j + 1
         if(j> nproc) j = 1
      enddo
      ! END TODO:

      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      ! Section 1: Read and Send section
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      ! Loop over local input pools
      do i=1,in_dbase%nlocal_pools
         poolid = in_dbase%local_pool_ids(i)
     
         ! Read data from input database
         rc = in_dbase%select(sql,view,poolno=poolid)

         ! Assign partitions  ! TODO: add option to pass in function pointer so user can supply custom partitioning algorithm
         select case(partition_method)
            case(IFSOBS_PARTITION_ROUND_ROBIN)
               allocate(destinations(view%nrows))
               call view_assign_destination_round_robin(view,destinations,primary_key=view%primary_key,pe_min=1,pe_max=out_npools) ! Calculate destination pools for each row
            case default
               write(0,*) "ERROR: Unknown partition method requested."
               call ifsobs_abort()
         end select
     
         allocate(mask(view%nrows))

         ! Find number of body rows per hdr row for this view
         nchans = find_nbody_rows_per_hdr(view)
         
         if(.not.allocated(stats)) allocate(stats(size(columns_to_average),nchans))
         if(.not.allocated(local_stats)) allocate(local_stats(nlocal_partitions,size(columns_to_average),nchans))
         if(.not.allocated(local_subviews)) allocate(local_subviews(nlocal_partitions))

         ! Loop over output grid boxes
         do j=minval(destinations),maxval(destinations)
     
              ! Create mask of rows which belong to this grid box / partition
              mask = (destinations == j)

              ! Create mask of first report in this partition
              idx = view%get_column_index(view%primary_key)
              first_seqno_in_partition = ODB_INT_MDI
              do k=1,view%nrows
                 if(mask(k))then
                    first_seqno_in_partition = view%data(k,idx)
                    exit
                 endif
              enddo
            
              mask_first_report = (mask .and. (view%data(:,idx) == first_seqno_in_partition))

              ! Create a subview for the first report of this partition (to be used as a template)
              call view%subset(mask_first_report,subview)
              
              ! Calculate mean values for the selected columns
              do icol=1,size(columns_to_average)
                 do ichan=1,nchans
                    idx = view%get_column_index(columns_to_average(icol))  ! TODO: consider moving to begining and storing idxs
                    tmp = pack(view%data(:,idx),mask)
                    call stats(icol,ichan)%aggregate(tmp(ichan:size(tmp):nchans))
                 enddo
              enddo

              ! Determine which processor owns this partition
              dest_pe = pool_owners(j)

              ! If the output partition is not owned by this processor then send the data to the owner pe
              if (dest_pe /= procid)then

                 ! Send the view template (which will be filled with super-obbed data later)
                 rc = view_send(subview,to=dest_pe,tag=i+procid,buffer=buffer,block=.false.)

                 ! Loop over columns that need to be superobbed
                 do icol=1,size(columns_to_average)

                     do ichan=1,nchans
                        ! Serialize and store the stats in a buffer (required for non-blocking message passing)
                        z = stats(icol,ichan)%serialize()
                        latest_node => buffer%append(z)
                        deallocate(z)
                        itag = make_tag_id(j,icol,ichan)

                        ! Send stats to the destination
                        call mpl_send(latest_node%msg(:),kdest=dest_pe,ktag=itag,kmp_type=JP_NON_BLOCKING_STANDARD,krequest=irequest)

                    enddo
                 enddo

              ! If the output pool is owned by this processor then store the data in a storage array
              else

                 ! Find local pool id from global pool id
                 do k=1,nlocal_partitions
                     if(local_partition_ids(k) == j) exit
                 enddo

                 ! Store the stats in the storage array
                 do icol=1,size(columns_to_average)
                     do ichan=1,nchans
                        call local_stats(k,icol,ichan)%aggregate(stats(icol,ichan))
                     enddo
                 enddo
                
                 ! Store local subview  !TODO: maybe just store one row array, or consider a cleaner approach
                 local_subviews(k) = subview  ! TODO: avoid automatic allocation upon copy

              endif

              ! Don't let the results from this grid box contaminate those in the next
              do icol=1,size(columns_to_average)
                 do ichan=1,nchans
                    call stats(icol,ichan)%reset()
                 enddo
              enddo

         enddo
         deallocate(mask)
         if(allocated(destinations)) deallocate(destinations)
         call view%destroy()
      enddo

      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      ! Section 2 : Receive and write section
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      ! Loop over local output pools
      do i=1,nlocal_partitions
         poolid = local_partition_ids(i)
     
         n_to_receive = count(in_dbase%global_pool_map /= procid)
     
         nreceived = 0

         ! Receive message from all other processors
         do j=1,in_dbase%npools

            if(in_dbase%global_pool_map(j) /= procid)then  ! if this input pool is not owned by this PE, then expect to receive a message

               ! Receive the small view which you want to fill with super-obbed values 
!               if(.not.allocated(local_out_view%data))then
                  call subview%destroy()
                  rc = view_recv(subview,tag=j+in_dbase%global_pool_map(j))
                  nchans = subview%nrows
!               endif

               if(.not.allocated(all_stats)) allocate(all_stats(size(columns_to_average),nchans))

               ! Receive the stats for this partition from the other PEs
               do icol=1,size(columns_to_average)
                  do ichan=1,nchans
                     allocate(z(4))
                     itag = make_tag_id(poolid,icol,ichan)
                     call mpl_recv(z,ktag=itag,kmp_type=JP_BLOCKING_STANDARD)
                     call this_stats%deserialize(z)
                     call all_stats(icol,ichan)%aggregate(this_stats)
                     deallocate(z)
                  enddo
               enddo
            endif
         enddo

         if(.not.allocated(local_out_view%data))then
            ilatest = 1
            local_out_view = subview   ! TODO: avoid automatic allocation upon copy?
            rc = local_out_view%set_nrows(nlocal_partitions*nchans)
            deallocate(local_out_view%data)
            allocate(local_out_view%data(local_out_view%nrows,0:local_out_view%ncols))
            call local_out_view%fill_mdi()
         endif

         if(.not.allocated(all_stats)) allocate(all_stats(size(columns_to_average),nchans))

         ! Add the locally stored data to the array of data received from other processors
         do icol=1,size(columns_to_average)
            do ichan=1,nchans
               if(allocated(local_stats))then
                  call all_stats(icol,ichan)%aggregate(local_stats(i,icol,ichan))
                  call subview%destroy()
                  subview = local_subviews(i)  ! TODO: avoid automatic allocation upon copy
               endif
               idx = subview%get_column_index(columns_to_average(icol))
               subview%data(ichan,idx) = all_stats(icol,ichan)%mean()
            enddo
         enddo

         local_out_view%data(ilatest:ilatest+nchans-1,:) = subview%data(1:nchans,:)
         ilatest = ilatest + nchans

         ! Tidy up
         do icol=1,size(columns_to_average)
            do ichan=1,nchans
               call all_stats(icol,ichan)%reset()
            enddo
         enddo

      enddo

      nrows_tot = out_npools
     
      call mpl_barrier()  ! Barrier needed before send buffer is destroyed

      ! Tidy up
      call buffer%finalize()
      call subview%destroy()
      deallocate(all_stats)
      deallocate(pool_owners) ! TODO: REMOVE THIS
      deallocate(local_partition_ids) ! TODO: REMOVE THIS
      if(allocated(stats)) deallocate(stats)
      if(allocated(local_stats)) deallocate(local_stats)
      if(allocated(tmp)) deallocate(tmp)

      if(allocated(local_subviews))then
         do i=1,size(local_subviews)
            call local_subviews(i)%destroy()
         enddo
         deallocate(local_subviews)
      endif
    
      call dr_hook('partition_dbase_mod % superob',1,zhook)

   end function superob

   function find_nbody_rows_per_hdr(view) result(nentries)
      implicit none
      class(abstract_dbase_view), intent(in)      :: view
      integer(kind=jpin)                :: nentries
      integer(kind=jpin)                :: j
      integer(kind=jpin)                :: idx
      integer(kind=jpin)                :: prev_pk
 
      ! Find number of body rows per hdr row for this view [TODO: ASSUMES CONSTANT THROUGHOUT VIEW]
      j = 1
      idx = view%get_column_index(view%primary_key)
      prev_pk = view%data(1,idx)
      do
         if(j+1 > view%nrows) exit ! for single report view
         if(view%data(j,idx) /= prev_pk) exit
         j = j + 1
      enddo
      nentries = j-1

      ! Check that number of body rows per hdr row is constant
      if(mod(view%nrows,nentries) /= 0)then
        write(0,*) "ERROR : partition_dbase_mod % find_nbody_rows_per_hdr"
        write(0,*) "  Cannot yet superob data with varying number of body rows per hdr row."
        write(0,*) "  Please ask Peter Lean nicely if he can do this for you."
        call ifsobs_abort()
      endif

   end function find_nbody_rows_per_hdr


   function make_tag_id(ito,icol,ichan) result(tagid)
      implicit none
      integer(kind=jpin), intent(in)     :: ito
      integer(kind=jpin), intent(in)     :: icol
      integer(kind=jpin), intent(in)     :: ichan
      integer(kind=jpin)                 :: tagid

      tagid = ito*1000000 + icol*10000 + ichan

   end function make_tag_id

end module superob_dbase_mod
