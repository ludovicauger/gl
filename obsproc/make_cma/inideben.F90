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


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMCIOD  , ONLY : CBUGEN
USE YOMIOD   , ONLY : NOUT     ,NBUGEN   ,NIORQTYP ,NFILETYP


IMPLICIT NONE
CHARACTER*14 CLUNIT
CHARACTER*(*)CDRUN,CDFOTYP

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
IF(CDFOTYP == 'READ')                    THEN
  IORQTYP = NIORQTYP( 3)
ELSE
  IORQTYP = NIORQTYP( 4)
ENDIF
CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,ZREC,ILENIN,ILENOUT,IUNITS)
NBUGEN = IUNIT
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE INIDEBEN


