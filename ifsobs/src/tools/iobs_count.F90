program main
   use dbase_kinds_mod
   use ifsobs_dbase_mod

   implicit none

   character(len=strlen)              :: filename
   type(ifsobs_dbase)                 :: db
   integer(kind=jpin)                 :: rc
   integer(kind=jpin)                 :: i
   integer(kind=jpin)                 :: nobs
   integer(kind=jpin)                 :: nreports

   call get_command_argument(1, filename)

   db%nproc  = 1
   db%procid = 1
   db%only_header = .true.

   rc = db%open(filename,"r")  ! TODO: enable only_header=.true. to be passed in

   nobs = 0
   nreports = 0
   do i=1,db%npools
      nobs = nobs + db%incore_views(i)%nrows
   enddo

   write(0,*) nobs
 
end program main
