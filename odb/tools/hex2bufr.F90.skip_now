      PROGRAM hex2bufr
      implicit none
      integer, allocatable :: msg(:)
      integer n, io, rc
      integer numargs, iargc
      character(len=256) filename, arg

      numargs = iargc()
      if (numargs /= 2) then
         write(0,*)'Usage: hex2bufr hexfile bufsize'
         call exit(1)
      endif

      CALL getarg(1, arg)
      filename = trim(adjustl(arg))

      CALL getarg(2, arg)
      read(arg,*) n

      allocate(msg(n))
      msg(:) = 0

      open(1,file=trim(filename),status='old')
      read(1,'(z8)') msg(:)
      close(1)

      call pbopen(io,trim(filename)//'.bufr','w',rc)
      call pbwrite(io, msg, n * 4, rc)
      call pbclose(io, rc)

      deallocate(msg)
      END PROGRAM hex2bufr
