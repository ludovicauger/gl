      SUBROUTINE write_bufr(log_io, bufrlength, BUFR_OUTPUT_ARRAY)

      USE PARCONST , ONLY : MAXFILENAME_LEN
      USE YOMSTDIN , ONLY : NULOUT   ,NUM_OUTPUT_FILES,BUFR_OUTPUT,
     &            SYNC_WRITE
      USE YOMPARALLEL, ONLY : MYPROC
      USE YOMSIZEOF, ONLY : SIZEOF_INT

      implicit none
      integer, intent(in) :: log_io, bufrlength
      integer, intent(in) :: BUFR_OUTPUT_ARRAY(:)
! === END OF INTERFACE BLOCK ===


      character(len=MAXFILENAME_LEN) filename
      integer output, error_code, iretlock
      integer j, info(0)
      logical io_error

#include "timerdefs.h"

      t1 = iusrcl()
      tbytes = 0

      if (myproc == 1) write(NULOUT,*)'=== WRITE_BUFR ==='

c-----------------------------------------------------------------------

      write(log_io,*)'WRITE_BUFR: bufrlength=',bufrlength

      io_error = .FALSE.

      do j=1,min(NUM_OUTPUT_FILES,1)

         filename = BUFR_OUTPUT(j)
         CALL oldbufr_open(output, filename, 'w', info, 0, error_code) 

         if (error_code /= 0) then
            write(log_io,*)
     $           '*** Error in opening BUFR-file "'//
     $           trim(adjustl(filename))//'" for write : rc=',
     $           error_code
            io_error = .TRUE.
            cycle               ! do j=1,min(NUM_OUTPUT_FILES,1)
         endif

c
c--   The next thing goes away once Otto gets his PBIO-hacking ready!
c
         CALL util_alloc_iobuf(output, 
     $        bufrlength * sizeof_int, error_code)
         if (error_code /= 0) then
            write(log_io,*)
     $   '*** Error in allocating I/O-buffer space for BUFR-file "'//
     $           trim(adjustl(filename))//'" for write : rc=',
     $           error_code
            io_error = .TRUE.
            cycle               ! do j=1,min(NUM_OUTPUT_FILES,1)
         endif

         if (SYNC_WRITE) call mpe_lock(0, iretlock)
         CALL oldbufr_write(output,
     $        BUFR_OUTPUT_ARRAY, bufrlength,
     $        error_code)
        if (SYNC_WRITE) call mpe_unlock(0, iretlock)

         if (error_code /= bufrlength) then
            write(log_io,*)
     $           '*** Error in writing BUFR-file "'//
     $           trim(adjustl(filename))//'" for write : rc=',
     $           error_code
            io_error = .TRUE.
            cycle               ! do j=1,min(NUM_OUTPUT_FILES,1)
         endif
         
         CALL oldbufr_close(output, error_code)

         tbytes = tbytes + sizeof_int * bufrlength
      enddo
         
      if (io_error) call ENDRUN

      t2 = iusrcl()
      if (tbytes > 0) then
         write(log_io,9100)'WRITE_BUFR', timediff(t1,t2),
     $                                   MBsecs(tbytes, t1, t2)
      else
         write(log_io,9000)'WRITE_BUFR', timediff(t1,t2)
      endif

      if (myproc == 1) then
         if (tbytes > 0) then
            write(NULOUT,9100)'=== WRITE_BUFR', timediff(t1,t2), 
     $                                          MBsecs(tbytes, t1, t2)
         else
            write(NULOUT,9000)'=== WRITE_BUFR', timediff(t1,t2)
         endif
      endif

      END SUBROUTINE write_bufr


