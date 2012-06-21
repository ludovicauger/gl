      SUBROUTINE INIDEBEN(CDRUN,CDFOTYP)

!**** SUBROUTINE INIDEBEN - INITIALISE BUFR ENCODING DEBUG FILE

!        D. VASILJEVIC   ECMWF     15/10/93

!     PURPOSE
!     -------

!        FILE INITIALISATION

!**   INTERFACE
!     ---------

!        CALL INIDEBEN(CDRUN,CDFOTYP)
!     WHERE:
!           CDRUN   = RUN TYPE
!           CDFOTYP = FILE OPERATION TYPE

!        INIDEBEN IS CALLED BY SUBROUTINE

!     METHOD
!     ------

!        THE UNIT IS OPENED.

!     EXTERNALS
!     ---------

!        IOREQ - IO

!-----------------------------------------------------------------------


      USE YOMCIOD  , ONLY : CBUGEN
      USE YOMIOD   , ONLY : NOUT     ,NBUGEN   ,NIORQTYP ,NFILETYP

#include "implic.h"
      CHARACTER*14 CLUNIT
      CHARACTER*(*)
     & CDRUN,CDFOTYP

!-----------------------------------------------------------------------

      REAL
     & ZREC(1)
!*
!-----------------------------------------------------------------------

!        1.             A SIMPLE (ORDINARY) FILE
!                       ------------------------

      WRITE(NOUT,'(''0SUBROUTINE INIDEBEN'')')
      WRITE(NOUT,'('' BUFR ENCODING DEBUG FILE INITIALISIATION'')')

!*          1.1         OPEN UP FILE

      ILENIN   = 1
      ILENOUT  = ILENIN
      IUNIT    = NBUGEN
      CLUNIT   = CBUGEN
      IUNITS   = 0
      IORQTYP  = NIORQTYP( 5)
      CLFILEN  = 'ORDINARY'
      IFILETYP = NFILETYP( 2)
      IF(CDFOTYP.EQ.'READ')                    THEN
        IORQTYP = NIORQTYP( 3)
      ELSE
        IORQTYP = NIORQTYP( 4)
      ENDIF
      CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,
     &           ZREC,ILENIN,ILENOUT,IUNITS)
      NBUGEN = IUNIT
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

      RETURN
      END SUBROUTINE INIDEBEN

