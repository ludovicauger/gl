      PROGRAM table_chop
      implicit none
      integer iargc
      integer j, numargs
      character(len=80) file

      numargs = iargc()

      do j=1,numargs
         call getarg(j, file)
         call ctable_chop(trim(adjustl(file))//char(0))
      enddo

      END PROGRAM table_chop
