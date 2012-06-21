SUBROUTINE FINDEBEN(CDRUN)

!**** SUBROUTINE FINDEBEN - FINISH PROCESSING ENCODER DEBUG FILE

!        D. VASILJEVIC   ECMWF     15/10/93

!     PURPOSE
!     -------

!        FINISH PROCESSING BUFR ENCODER DEBUG FILE

!**   INTERFACE
!     ---------

!        FINDEBEN IS CALLED BY SUBROUTINE

!     METHOD
!     ------

!        THE UNIT IS CLOSED.

!     EXTERNALS
!     ---------

!        IOREQ - IO

!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMCIOD  , ONLY : CBUGEN
USE YOMIOD   , ONLY : NOUT     ,NBUGEN   ,NIORQTYP ,NFILETYP


IMPLICIT NONE
CHARACTER*14 CLUNIT
CHARACTER*(*)CDRUN

!-----------------------------------------------------------------------

REAL(KIND=JPRB) ::ZREC(1)

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: IFILETYP, ILENIN, ILENOUT, IORQTYP, IUNIT, IUNITS

!     LOCAL CHARACTER SCALARS
CHARACTER*8 :: CLFILEN

!*
!-----------------------------------------------------------------------

!        1.             A SIMPLE (ORDINARY) FILE
!                       ------------------------

WRITE(NOUT,'(''0SUBROUTINE FINDEBEN'')')
WRITE(NOUT,'('' FINISH OFF BUFR ENCODER DEBUG FILE PROCESSING'')')

!*          1.1         CLOSE UNIT

ILENIN = 1
ILENOUT= ILENIN
IUNIT  = NBUGEN
CLUNIT = CBUGEN
IUNITS = 0
IORQTYP  = NIORQTYP(31)
CLFILEN  = 'ORDINARY'
IFILETYP = NFILETYP( 2)
CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,ZREC,ILENIN,ILENOUT,IUNITS)
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE FINDEBEN
