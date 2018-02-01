program main
   use dbase_kinds_mod
   use ifsobs_dbase_mod

   implicit none

   character(len=strlen)              :: filename
   type(ifsobs_dbase)                 :: db
   integer(kind=jpin)                 :: rc
   integer(kind=jpin)                 :: i

   call get_command_argument(1, filename)

   db%nproc  = 1
   db%procid = 1
   db%only_header = .true.

   rc = db%open(filename,"r")  ! TODO: enable only_header=.true. to be passed in
   write(0,*) "Npools : ",db%npools

   do i=1,db%npools
      call db%incore_views(i)%print_summary(only_header=.true.)
   enddo


end program main
