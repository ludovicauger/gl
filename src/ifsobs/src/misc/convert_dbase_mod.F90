module convert_dbase_mod

   use dbase_kinds_mod
   use dbase_view_mod
   use dbase_mod

   implicit none

contains

   function dbase_convert(in_dbase,out_dbase,root) result(nrows_tot)
      implicit none

      class(dbase), intent(inout)       :: in_dbase
      class(dbase), intent(inout)       :: out_dbase
      character(len=*),optional         :: root
      integer(kind=jpin)                :: rc
      type(dbase_view)                  :: view
      integer(kind=jpin)                :: poolid
      integer(kind=jpin)                :: i, nrows_tot

      ! Loop over pools local to this MPI task
      nrows_tot = 0
      do i=1,in_dbase%nlocal_pools
         poolid = in_dbase%local_pool_ids(i)

         ! Extract all the data from one pool of the input database into a view object
         rc = in_dbase%export(view,poolno=poolid,root=root)

         ! Import data from the view object into the output database
         rc = out_dbase%import(view,poolno=poolid)
 
         nrows_tot = nrows_tot + view%nrows
         call view%destroy()
      enddo
  
   end function dbase_convert

end module convert_dbase_mod
