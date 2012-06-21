      SUBROUTINE write_cma(
     $     log_io, 
     $     ddrlength, 
     $     cmalength,
     $     CMA_DDRS, CMA_OUTPUT_ARRAY)




      USE PARCONST , ONLY : MAXFILENAME_LEN
      USE YOMSTDIN , ONLY : NULOUT   ,NUM_OUTPUT_FILES,CMA_OUTPUT
      USE YOMPARALLEL, ONLY : MYPROC
      USE YOMSIZEOF, ONLY : SIZEOF_REAL




      implicit none
      integer, intent(in) :: log_io, ddrlength, cmalength
      real,    intent(in) :: CMA_DDRS(:, 0:)
      real,    intent(in) :: CMA_OUTPUT_ARRAY(:)
! === END OF INTERFACE BLOCK ===


      INTERFACE
#include "endrun.h"
      END INTERFACE

      character(len=MAXFILENAME_LEN) filename
      integer output, error_code
      integer j, info(0)
      logical io_error

#include "timerdefs.h"

      t1 = iusrcl()
      tbytes = 0

      if (myproc == 1) write(NULOUT,*)'=== WRITE_CMA ==='

c-----------------------------------------------------------------------

      write(log_io,*)'WRITE_CMA: ddrlength, cmalength=',
     $     ddrlength, cmalength

      io_error = .FALSE.

      do j=1,min(NUM_OUTPUT_FILES,1)

         filename = CMA_OUTPUT(j)
         CALL cma_open(output, filename, 'w', info, 0, error_code) 

         if (error_code /= 0) then
            write(log_io,*)
     $           '*** Error in opening CMA-file "'//
     $           trim(adjustl(filename))//'" for write : rc=',
     $           error_code
            io_error = .TRUE.
            cycle               ! do j=1,min(NUM_OUTPUT_FILES,1)
         endif

         CALL cma_write(output, CMA_DDRS(1,j), ddrlength, 0,
     $        error_code)

         if (error_code /= ddrlength) then
            write(log_io,*)
     $           '*** Error in writing CMA-file "'//
     $           trim(adjustl(filename))//'" for DDRS-write : rc=',
     $           error_code
            io_error = .TRUE.
            cycle               ! do j=1,min(NUM_OUTPUT_FILES,1)
         endif

         if (cmalength > 0) then
            CALL cma_write(output, CMA_OUTPUT_ARRAY(1), cmalength, -1,
     $           error_code)

            if (error_code /= cmalength) then
               write(log_io,*)
     $              '*** Error in writing CMA-file "'//
     $              trim(adjustl(filename))//'" for DATA-write : rc=',
     $              error_code
               io_error = .TRUE.
               cycle            ! do j=1,min(NUM_OUTPUT_FILES,1)
            endif
         endif
         
         CALL cma_close(output, error_code)

         tbytes = tbytes + sizeof_real * (ddrlength + cmalength)
      enddo
         
      if (io_error) call ENDRUN

      t2 = iusrcl()
      if (tbytes > 0) then
         write(log_io,9100)'WRITE_CMA', timediff(t1,t2),
     $                                  MBsecs(tbytes, t1, t2)
      else
         write(log_io,9000)'WRITE_CMA', timediff(t1,t2)
      endif

      if (myproc == 1) then
         if (tbytes > 0) then
            write(NULOUT,9100)'=== WRITE_CMA', timediff(t1,t2), 
     $                                         MBsecs(tbytes, t1, t2)
         else
            write(NULOUT,9000)'=== WRITE_CMA', timediff(t1,t2)
         endif
      endif

      END SUBROUTINE write_cma


