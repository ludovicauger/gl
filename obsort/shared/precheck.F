      SUBROUTINE precheck(log_io, 
     $     DDR_IN, BUFR_IN)

      USE YOMPARALLEL, ONLY : MYPROC
      USE YOMSTDIN , ONLY : NULOUT   ,RUN_TYPE ,CMA_DATALEN,CMA_NOBS ,
     &            BUFR_DATALEN,BUFR_NOBS

      implicit none
      integer, intent(in) :: log_io
      real,    intent(in), OPTIONAL :: DDR_IN(:)
      integer, intent(in), OPTIONAL :: BUFR_IN(:)
! === END OF INTERFACE BLOCK ===


      INTERFACE
#include "precheck_cma.h"
#include "precheck_bufr.h"
#include "precheck_cma_array.h"
#include "precheck_bufr_array.h"
      END INTERFACE

      integer, parameter :: j = 0

      if (myproc == 1) write(NULOUT,*)'=== PRECHECK ==='

      CMA_DATALEN(j,1)  = 0
      CMA_NOBS(j,1)     = 0

      select case (RUN_TYPE)
      case (1:3)
         if (present(DDR_IN)) then
            CALL precheck_cma_array(log_io, DDR_IN)
         endif
         CALL precheck_cma(log_io)
      case (4)
         CALL precheck_cma(log_io)
      end select

      BUFR_DATALEN(j,1)  = 0
      BUFR_NOBS(j,1)     = 0

      select case (RUN_TYPE)
      case (0:1)
         if (present(BUFR_IN)) then
            CALL precheck_bufr_array(log_io, BUFR_IN)
         endif
         CALL precheck_bufr(log_io)
      end select
      
      END SUBROUTINE precheck


