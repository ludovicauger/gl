module dbase_view_distribute_mod
   use dbase_view_mod
   use dbase_kinds_mod
   use ifsobs_abort_mod

   implicit none

   integer(kind=jpin), parameter, public      :: IFSOBS_PARTITION_ROUND_ROBIN = 1
 
contains
   
   subroutine view_assign_destination_round_robin(view,destinations,primary_key,pe_min,pe_max,pe_start)
      !! Assigns destination PE for each row in the provided view using round-robin assignment 
      !! of reports based on the provided primary key.
      !!
      !!  Example:
      !!    destPEs(:) = view_assign_destination_round_robin(view,primary_key="seqno@hdr")
      !!
      use mpl_module, only : mpl_nproc
      implicit none
      class(abstract_dbase_view), intent(inout)       :: view             !! View object that you want to distribute
      character(len=*), intent(in)                    :: primary_key      !! Name of primary key column used to delimit reports
      integer(kind=jpin), intent(in), optional        :: pe_min           !! Minimum processor id used in round robin looping
      integer(kind=jpin), intent(in), optional        :: pe_max           !! Maximum processor id used in round robin looping
      integer(kind=jpin), intent(in), optional        :: pe_start         !! Processor id assigned to first row
      integer(kind=jpin), intent(inout), allocatable  :: destinations(:)  !! Array of destination processor ids; one entry for each row in the view
      real(kind=jprl), pointer                        :: pks(:)
      real(kind=jprl)                                 :: prev_pk
      integer(kind=jpin)                              :: dest
      integer(kind=jpin)                              :: pemin
      integer(kind=jpin)                              :: pemax
      integer(kind=jpin)                              :: i

      pks => view%get_column_ptr(primary_key)

      if(present(pe_min))then
         pemin = pe_min
      else
         pemin = 1
      endif
  
      if(present(pe_max))then
         pemax = pe_max
      else
         pemax = mpl_nproc()
      endif

      dest = pemin
      if(present(pe_start)) dest = pe_start
    
      if(dest > pemax)then
         write(0,*) "ERROR: dbase_view_distribute_mod % view_assign_destination_round_robin"
         write(0,*) "       Cannot assign a destination > pe_max, please check your code."
         write(0,*) "       dest  : ",dest
         write(0,*) "       pemax : ",pemax 
         call ifsobs_abort()
      endif
      
      prev_pk = pks(1)

      ! Loop over all rows in the view
      do i = 1,view%nrows

         ! Detect new report (based on change of primary key)
         if(pks(i) /= prev_pk)then
            dest = dest + 1
            prev_pk = pks(i)
            if(dest > pemax) dest = pemin
         endif
         destinations(i) = dest
      enddo

   end subroutine view_assign_destination_round_robin

end module dbase_view_distribute_mod
