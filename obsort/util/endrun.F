      SUBROUTINE ENDRUN

      USE YOMSTDIN , ONLY : NULOUT   ,NOUT6
      USE YOMPARALLEL, ONLY : MYPROC

      implicit none
C
C**** SUBROUTINE ENDRUN - ERROR EXIT ROUTINE
C
! === END OF INTERFACE BLOCK ===


      INTERFACE
#include "memory_usage.h"
      END INTERFACE

      call memory_usage(NOUT6,'@ENDRUN',0,0)
      write(NULOUT,*)'** ENDRUN at proc#',myproc

#ifdef CRAY
      call tracebk
#endif
#ifdef FUJITSU
      call errtra
#endif

      call flush(NOUT6)
      call mpei_abort('** ENDRUN **')

c--      CALL ABORT('ENDRUN')
      STOP
      END SUBROUTINE ENDRUN


