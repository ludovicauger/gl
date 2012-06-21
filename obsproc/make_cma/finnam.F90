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
CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,ZREC,ILENIN,ILENOUT,IUNITS)
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE FINNAM
