SUBROUTINE FINOSIMF(CDRUN,KSLOT)

!**** SUBROUTINE FINOSIMF - FINISH PROCESSING OUTPUT SIM. OBS. FILE

!        D. VASILJEVIC   ECMWF     15/10/93

!     PURPOSE
!     -------

!        FINISH PROCESSING OUTPUT SIM. OBS. FILE

!**   INTERFACE
!     ---------

!        CALL FINOSIMF(CDRUN,KSLOT)
!     WHERE:
!           CDRUN  = RUN TYPE
!           KSLOT  = 6HR TIME SLOT INDEX

!        FINOSIMF IS CALLED BY SUBROUTINE

!     METHOD
!     ------

!        THE UNIT IS CLOSED.

!     EXTERNALS
!     ---------

!        IOREQ - IO

!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMCIOD  , ONLY : CSIMUIO
USE YOMIOD   , ONLY : NOUT     ,NSIMUIO  ,NIORQTYP ,NFILETYP


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KSLOT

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

!        1.             FINISH PROCESSING INPUT SIM. OBS. FILE
!                       --------------------------------------

WRITE(NOUT,'(''0SUBROUTINE FINOSIMF'')')
WRITE(NOUT,'('' FINISH OFF OUTPUT SIM. OBS. FILE PROCESSING'')')

!*          1.1         CLOSE THE UNIT

IUNIT    = NSIMUIO(KSLOT)
CLUNIT   = CSIMUIO(KSLOT)
ILENIN   = 1
ILENOUT  = ILENIN
IUNITS   = 0
IORQTYP  = NIORQTYP(31)
CLFILEN  = 'ORDINARY'
IFILETYP = NFILETYP( 2)
CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,ZREC,ILENIN,ILENOUT,IUNITS)
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE FINOSIMF
