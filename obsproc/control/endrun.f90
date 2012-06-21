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

      USE YOMIOD   , ONLY : NSTDERR,NOUT,
     &                      lnewcmaio, lnewbufrio
      USE YOMMPP   , ONLY : nonparallel

#include "implic.h"

!*       1.       TERMINATE EXECUTION
!                 -------------------

      WRITE(NSTDERR,'('' ** ENDRUN **'')')

!--   Close all possible still open CMA-files
      if (lnewcmaio) then
         call cma_wrapup(iret)
      endif
!--   Close all possible still open BUFR-files 
!     (library not available yet, thus commented out)
!      if (lnewbufrio) then
!         call bufr_wrapup(iret)
!      endif

      if (nonparallel == 0) then

!*       1.0  Stop parallel processing via aborting

#ifdef CRAY
         call tracebk
#endif

#ifdef FUJITSU
         call errtra
#endif

         call flush(NOUT)
         call mpei_abort('** ENDRUN **')

      else
         call abort
      endif
      
      STOP      
      END                                                                       
