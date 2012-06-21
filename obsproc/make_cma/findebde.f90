      SUBROUTINE FINDEBDE(CDRUN)

!**** SUBROUTINE FINDEBDE - FINISH PROCESSING DECODER DEBUG FILE

!        D. VASILJEVIC   ECMWF     15/10/93

!     PURPOSE
!     -------

!        FINISH PROCESSING BUFR DECODER DEBUG FILE

!**   INTERFACE
!     ---------

!        FINDEBDE IS CALLED BY SUBROUTINE

!     METHOD
!     ------

!        THE UNIT IS CLOSED.

!     EXTERNALS
!     ---------

!        IOREQ - IO

!-----------------------------------------------------------------------


      USE YOMCIOD  , ONLY : CBUGDE
      USE YOMIOD   , ONLY : NOUT     ,NBUGDE   ,NIORQTYP ,NFILETYP

#include "implic.h"
      CHARACTER*14 CLUNIT
      CHARACTER*(*)
     & CDRUN

!-----------------------------------------------------------------------

      REAL
     & ZREC(1)
!*
!-----------------------------------------------------------------------

!        1.             FINISH PROCESSING BUFR DECODER DEBUG FILE
!                       -----------------------------------------

      WRITE(NOUT,'(''0SUBROUTINE FINDEBDE'')')
      WRITE(NOUT,'('' FINISH OFF BUFR DECODER DEBUG FILE PROCESSING'')')

!*          1.1         CLOSE UNIT

      ILENIN = 1
      ILENOUT= ILENIN
      IUNIT  = NBUGDE
      CLUNIT = CBUGDE
      IUNITS = 0
      IORQTYP  = NIORQTYP(31)
      CLFILEN  = 'BUFR'
      IFILETYP = NFILETYP( 3)
      CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &           ZREC,ILENIN,ILENOUT,IUNITS)
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

      RETURN
      END SUBROUTINE FINDEBDE
