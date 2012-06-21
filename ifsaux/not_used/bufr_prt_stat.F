      SUBROUTINE bufr_prt_stat(
     $     ftn_unit, bufr_unit,
     $     binno, numbins,
     $     fileno,
     $     str_open_time,  str_close_time,
     $     logical_name,   true_name,
     $     pipecmd,        cmd,
     $     read_only, 
     $     nummsg,   maxmsglen,  bufrlen,
     $     numints, numsubsets, maxmsglen_ints, 
     $     largest_subset,
     $     filesize,  filepos, blksize,
     $     bytes,     num_trans,
     $     readbuf_len, readbuf_is_alloc,
     $     writebuf_len, writebuf_is_alloc,
     $     prealloc, extent,
     $     mrfs_flag,
     $     walltime,  xfer_speed,
     $     usercpu,   syscpu)

      implicit none
      integer, intent(in)       :: ftn_unit, bufr_unit, binno, fileno
      character*(*), intent(in) :: str_open_time,  str_close_time 
      character*(*), intent(in) :: logical_name,   true_name
      character*(*), intent(in) :: pipecmd,        cmd
      integer, intent(in)       :: read_only, numbins
      integer, intent(in)       :: nummsg(2), maxmsglen(2), bufrlen(2)
      integer, intent(in)       :: numints(2), numsubsets(2)
      integer, intent(in)       :: maxmsglen_ints(2), largest_subset(2)
      integer, intent(in)       :: filesize,  filepos, blksize
      integer, intent(in)       :: bytes,     num_trans
      integer, intent(in)       :: readbuf_len,  writebuf_len
      integer, intent(in)       :: readbuf_is_alloc, writebuf_is_alloc
      integer, intent(in)       :: prealloc, extent, mrfs_flag
      real, intent(in)          :: walltime,  xfer_speed
      real, intent(in)          :: usercpu,   syscpu
! === END OF INTERFACE BLOCK ===

c-----------------------------------------------------------------------
c234567890c234567890c234567890c234567890c234567890c234567890c234567890--

      integer io
      real saving
      character(len=20), save :: alloc_msg(0:1)
      data alloc_msg/'  (NOT allocated)', '  (allocated)'/

      io = ftn_unit

      if (io >= 0) then
         if (binno == 0) then
            write(io,*) "*** STATISTICS for BUFR-file '"//
     $           logical_name//"'"
         else
            write(io,*)
         endif

         write(io,*) "Physical filename     : '"//true_name//"'"
         if (read_only == 1) then
            write(io,*) "Open mode             :  READ-ONLY"
         else
            write(io,*) "Open mode             :  WRITE-ONLY"
         endif
         write(io,*) "BUFR-index no.        : ",bufr_unit
         write(io,*) "  --- bin no.         : ",binno
         write(io,*) "No. of bins           : ",numbins
         write(io,*) "UNIX-file no.         : ",fileno
         write(io,*) "Disk blocksize        : ",blksize
         if (mrfs_flag == 1)
     $        write(io,*) "Assigned to the memory resident file system"
         write(io,*) "Opened at "//str_open_time
         write(io,*) "Closed at "//str_close_time
         
         if (read_only == 1 .and. binno == 0) then
            if (numbins > 1) 
     $           write(io,*) ">> Totals for ALL bins combined <<"
            write(io,*) "  No. of messages         : ",nummsg(1)
            write(io,*) "  Longest msg (bytes)     : ",maxmsglen(1)
            write(io,*) "              (integers)  : ",maxmsglen_ints(1)
            write(io,*) "  BUFR-length (bytes)     : ",bufrlen(1)
            write(io,*) "              (integers)  : ",numints(1)
            write(io,*) "  Total no. of subsets    : ",numsubsets(1)
            write(io,*) "  The largest subset has  : ",
     $           largest_subset(1)," message(s)"
            if (numbins > 1) 
     $           write(io,*) ">> End of totals <<"
         endif

         if (read_only == 1 .and. numbins > 1) then
            write(io,*) ">> Totals for bin#",binno," <<"
            write(io,*) "  No. of messages         : ",nummsg(2)
            write(io,*) "  Longest msg (bytes)     : ",maxmsglen(2)
            write(io,*) "              (integers)  : ",maxmsglen_ints(2)
            write(io,*) "  BUFR-length (bytes)     : ",bufrlen(2)
            write(io,*) "              (integers)  : ",numints(2)
            write(io,*) "  Total no. of subsets    : ",numsubsets(2)
            write(io,*) "  The largest subset has  : ",
     $           largest_subset(2)," message(s)"
            write(io,*) ">> End of totals <<"
         endif
         
         write(io,*) "Pipe cmd (unfiltered) : "//pipecmd
         write(io,*) "Pipe cmd (filtered)   : "//cmd
         write(io,*) "File size (in bytes)  : ",filesize
         write(io,*) "File position         : ",filepos
c         if ( filesize >  0 .and. 
c     $        filepos  >  0 .and. 
c     $        filepos  >= filesize ) then
c            saving = 100.0D0*(1.0D0 - dble(filesize)/dble(filepos))
c            write(io,1) "Space saving          : ",saving
c 1          format(1x,a,f12.2,'%');
c         endif
         write(io,*) "Bytes processed       : ",bytes
         write(io,*) "No. of transactions   : ",num_trans
         write(io,*) "I/O-buffer size: read : ",readbuf_len,
     $        alloc_msg(readbuf_is_alloc)
         write(io,*) "            --- write : ",writebuf_len,
     $        alloc_msg(writebuf_is_alloc)
         write(io,*) "Preallocation & extent: ",prealloc,extent
         write(io,1000) "I/O-times: Wall clock : ",
     $        walltime," sec",
     $        xfer_speed," MB/s"
         write(io,1000) "        --- CPU-times : ",
     $        usercpu," sec (user)",
     $        syscpu," sec (sys)"
 1000    format(1x,a,f10.3,a,f10.3,a)

         if (binno == numbins-1) then
            write(io,*) "*** END OF STATISTICS ***"
c--   Make sure it comes to the logfile (... before an abort ... ;-)
            call flush(io)
         endif

      endif

      END SUBROUTINE bufr_prt_stat
