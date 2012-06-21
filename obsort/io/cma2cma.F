      SUBROUTINE cma2cma(log_io,
     $     input, output,
     $     ddrlength,
     $     error_code)






      USE YOMPARALLEL, ONLY : MYPROC
      USE YOMSIZEOF, ONLY : SIZEOF_INT,SIZEOF_REAL
      USE YOMSTDIN , ONLY : NULOUT   ,MAX_IOBUFLEN,MAXREPLEN
      USE YOMCMDDR , ONLY : NCD1CT   ,NCD1CD   ,NCD1OD   ,NCD1TO





      implicit none

      integer, intent(in) :: log_io
      integer, intent(in) :: input, output
      integer, intent(in) :: ddrlength
      integer, intent(out):: error_code
! === END OF INTERFACE BLOCK ===



      INTERFACE
#include "endrun.h"
#include "date.h"
#include "clock.h"
#include "allocate_msg.h"
#include "memory_usage.h"
      END INTERFACE

      integer j, cmanobs, report_len, p_ddr1, iobuflen
      integer inbuflen
      real DDRS(ddrlength)
      real REPORT(maxreplen)
      integer, allocatable :: IOBUF(:)
      integer NANDAT, current_CCCC, next_CCCC
      integer analysis_YY, creation_YY
      real ZTIME, ZDATE
      integer Creation_Time, Creation_Date
      character CLTIM*8, CLTIME*6
      character CLDAT*8, CLDATE*6
      logical EOF

      if (myproc == 1) write(NULOUT,*)'=== CMA2CMA ==='

c-----------------------------------------------------------------------

      CALL cma_rewind(input, error_code)
      CALL cma_rewind(output, error_code)

      CALL cma_read(input, DDRS, ddrlength, 0, error_code)

      p_ddr1 = 0

      CALL clock(ZTIME)
      WRITE(CLTIM  ,'(A8)') ZTIME
      CLTIME            =  CLTIM  (1:2)//CLTIM  (4:5)//CLTIM  (7:8)
      READ(CLTIME ,'(I6)') Creation_Time

      CALL date(ZDATE)
      WRITE(CLDAT  ,'(A8)') ZDATE
      CLDATE            =  CLDAT  (7:8)//CLDAT  (1:2)//CLDAT  (4:5)
      READ(CLDATE ,'(I6)') Creation_Date

      NANDAT = DDRS(p_ddr1 + NCD1OD)
      current_CCCC  = (NANDAT/1000000) * 100
      next_CCCC     = (NANDAT/1000000 + 1) * 100
      analysis_YY   = mod(NANDAT/10000,100)
      creation_YY   = mod(Creation_Date/10000,100)

      if (creation_YY >= analysis_YY) then
         Creation_Date = current_CCCC*10000 + Creation_Date
      else
         Creation_Date = next_CCCC*10000 + Creation_Date
      endif

      DDRS(p_ddr1 + NCD1CT)   = Creation_Time
      DDRS(p_ddr1 + NCD1CD)   = Creation_Date

      cmanobs = DDRS(p_ddr1 + NCD1TO)

      CALL cma_write(output, DDRS, ddrlength, 0, error_code)

      if ( maxreplen * sizeof_real > MAX_IOBUFLEN .or.
     $     MAX_IOBUFLEN <= 0) then

         write(log_io,*)'CMA2CMA: Copying report-by-report'
         write(log_io,*)'         By setting the MAX_IOBUFLEN >= ',
     $        maxreplen * sizeof_real,
     $        ' would have resulted faster copying'

         do j=1,cmanobs
            
            CALL cma_read(input, REPORT, maxreplen, 1, error_code)
            
            if (error_code < 0) then
               write(log_io,*)'*** Error in CMA2CMA: Input error=',
     $              error_code
               call endrun
            endif
            
            report_len = error_code
            CALL cma_write(output, REPORT, error_code, -1, error_code)
            
            if (error_code /= report_len) then
               write(log_io,*)'*** Error in CMA2CMA: Output error=',
     $              error_code
               call endrun
            endif

         enddo

         write(log_io,*)'CMA2CMA: Copying done in ',cmanobs,' steps'

      else

         write(log_io,*)'CMA2CMA: Copying with IOBUF of ',
     $        MAX_IOBUFLEN,' bytes long'

         iobuflen = (MAX_IOBUFLEN + sizeof_int - 1)/sizeof_int

         ALLOCATE(IOBUF(iobuflen))
         call ALLOCATE_MSG(log_io,
     $        'IOBUF',sizeof_int,
     $        size(IOBUF), shape(IOBUF))

         j = 0
         EOF = .FALSE.

         do while (.not. EOF)

            CALL PBREAD2(input, IOBUF, MAX_IOBUFLEN, error_code)

            if (error_code < 0) then
               write(log_io,*)'*** Error in CMA2CMA: Input error=',
     $             error_code,' from PBREAD2'
               call endrun 
            endif

            EOF = (error_code < MAX_IOBUFLEN)

            if (error_code > 0) then
               inbuflen = error_code
               CALL PBWRITE(output, IOBUF, inbuflen, error_code)

               if (error_code < 0) then
                  write(log_io,*)'*** Error in CMA2CMA: Output error=',
     $                 error_code,' from PBWRITE'
                  call endrun
               endif

               j = j + 1
            endif

         enddo
         
         call memory_usage(log_io,'IOBUF', -size(IOBUF), sizeof_int)
         DEALLOCATE(IOBUF)

         write(log_io,*)'CMA2CMA: Copying done in ',j,' steps'

      endif

      END SUBROUTINE cma2cma
