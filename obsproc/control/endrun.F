      SUBROUTINE ENDRUN

!**** SUBROUTINE ENDRUN - ERROR EXIT ROUTINE

!        D. VASILJEVIC   ECMWF     30/9/94

!     PURPOSE
!     -------

!        ERROR EXIT ROUTINE

!     METHOD
!     ------

!        EXECUTION IS TERMINATED BY A CALL TO ABORT.

!-----------------------------------------------------------------------

      USE YOMIOD   , ONLY : NSTDERR,NOUT

#include "implic.h"

!*       1.       TERMINATE EXECUTION
!                 -------------------

      WRITE(NSTDERR,'('' ** ENDRUN **'')')
#ifdef PARAL

!*       1.0  Stop parallel processing via aborting

#ifdef CRAY
      call tracebk
#endif
#ifdef FUJITSU
      call errtra
#endif
      call flush(NOUT)
      call mpei_abort('** ENDRUN **')
#else
!     call tracebk
      call abort
#endif
      
      STOP      
      END                                                                       
