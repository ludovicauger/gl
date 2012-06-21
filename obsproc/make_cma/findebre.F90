SUBROUTINE FINDEBRE(CDRUN)

!**** SUBROUTINE FINDEBRE - FINISH PROCESSING DECODER DEBUG FILE

!        D. VASILJEVIC   ECMWF     15/10/93

!     PURPOSE
!     -------

!        FINISH PROCESSING BUFR DECODER DEBUG FILE

!**   INTERFACE
!     ---------

!        FINDEBRE IS CALLED BY SUBROUTINE

!     METHOD
!     ------

!        THE UNIT IS CLOSED.

!     EXTERNALS
!     ---------

!        IOREQ - IO

!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMCIOD  , ONLY : CBUGRE
USE YOMIOD   , ONLY : NOUT     ,NBUGRE   ,NIORQTYP ,NFILETYP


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

!        1.             FINISH PROCESSING BUFR DECODER DEBUG FILE
!                       -----------------------------------------

WRITE(NOUT,'(''0SUBROUTINE FINDEBRE'')')
WRITE(NOUT,'('' FINISH BUFR DECODER DEBUG FILE (FOR RANGE)'',&
             &'' PROCESSING'')')

!*          1.1         CLOSE UNIT

ILENIN = 1
ILENOUT= ILENIN
IUNIT  = NBUGRE
CLUNIT = CBUGRE
IUNITS = 0
IORQTYP  = NIORQTYP(31)
CLFILEN  = 'BUFR'
IFILETYP = NFILETYP( 3)
CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,ZREC,ILENIN,ILENOUT,IUNITS)
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE FINDEBRE
