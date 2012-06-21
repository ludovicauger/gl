SUBROUTINE ININAM(CDRUN)

!**** SUBROUTINE ININAM - INITIALISE NAMELIST FILE

!        D. VASILJEVIC   ECMWF     15/10/93

!     PURPOSE
!     -------

!        NAMELIST FILE INITIIALISATION

!**   INTERFACE
!     ---------

!        CALL ININAM(CDRUN)
!     WHERE:
!           CDRUN    = RUN TYPE

!        ININAM IS CALLED BY PROGRAM

!     METHOD
!     ------

!        THE UNIT FOR THE NAMELIST IS OPENED.

!     EXTERNALS
!     ---------

!        IOREQ - IO

!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMCIOD  , ONLY : CNAMLIS
USE YOMIOD   , ONLY : NOUT     ,NAMLIS   ,NIORQTYP ,NFILETYP


IMPLICIT NONE
CHARACTER*14 CLUNIT
CHARACTER*(*)CDRUN

!-----------------------------------------------------------------------

REAL(KIND=JPRB) ::ZREC(1)

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: IFILETYP, ILENIN, ILENOUT, IORQTYP, IUNIT, IUNITS

!     LOCAL CHARACTER SCALARS
CHARACTER*8 :: CLFILEN


!-----------------------------------------------------------------------


!        1.             NAMELIST FILE
!                       -------------

WRITE(NOUT,'(''0SUBROUTINE ININAM'')')
WRITE(NOUT,'('' NAMELIST FILE INITIALISATION'')')

!*          1.1         OPEN NAMELIST UNIT

IUNITS = 0
ILENIN = 1
ILENOUT= ILENIN
IUNIT  = NAMLIS
CLUNIT = CNAMLIS
IORQTYP  = NIORQTYP( 3)
CLFILEN  = 'NAMELIST'
IFILETYP = NFILETYP( 1)
CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,ZREC,ILENIN,ILENOUT,IUNITS)
NAMLIS = IUNIT
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE ININAM


