      SUBROUTINE FINNAM(CDRUN)

!**** SUBROUTINE FINNAM - FINISH PROCESSING NAMELIST FILE

!        D. VASILJEVIC   ECMWF     15/10/93

!     PURPOSE
!     -------

!        FINISH PROCESSING NAMELIST FILE

!**   INTERFACE
!     ---------

!        FINNAM IS CALLED BY SUBROUTINE

!     METHOD
!     ------

!        THE UNIT IS CLOSED.

!     EXTERNALS
!     ---------

!        IOREQ - IO

!-----------------------------------------------------------------------


      USE YOMCIOD  , ONLY : CNAMLIS
      USE YOMIOD   , ONLY : NOUT     ,NAMLIS   ,NIORQTYP ,NFILETYP

#include "implic.h"
      CHARACTER*14 CLUNIT
      CHARACTER*(*)
     & CDRUN

!-----------------------------------------------------------------------

      REAL
     & ZREC(1)
!*
!-----------------------------------------------------------------------

!        1.             NAMELIST FILE
!                       -------------

      WRITE(NOUT,'(''0SUBROUTINE FINNAM'')')
      WRITE(NOUT,'('' FINISH OFF NAMELIST FILE PROCESSING'')')

!*          1.1         CLOSE UNIT

      ILENIN   = 1
      ILENOUT  = ILENIN
      IUNIT    = NAMLIS
      CLUNIT   = CNAMLIS
      IUNITS   = 0
      IORQTYP  = NIORQTYP(31)
      CLFILEN  = 'NAMELIST'
      IFILETYP = NFILETYP( 1)
      CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &           ZREC,ILENIN,ILENOUT,IUNITS)
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

      RETURN
      END SUBROUTINE FINNAM
