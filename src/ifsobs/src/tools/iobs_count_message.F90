program main
   use dbase_kinds_mod
   use ifsobs_dbase_mod

   implicit none

   character(len=strlen)              :: filename
   type(ifsobs_dbase)                 :: db
   integer(kind=jpin)                 :: nviews
   integer(kind=jpin), allocatable    :: lens(:)

   call get_command_argument(1, filename)

   call db%index_ifsobs_file(filename,nviews,lens)

   write(0,*) "Filename : ",trim(filename)
   write(0,*) "nviews   : ",nviews
   write(0,*) "lens     : ",lens

   deallocate(lens)

end program main
