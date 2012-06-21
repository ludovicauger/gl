SUBROUTINE FINIOCMF(CDRUN,KSLOT)

!**** SUBROUTINE FINIOCMF - FINISH PROCESSING INPUT OLD CMA FILE

!        D. VASILJEVIC   ECMWF     15/10/93

!     PURPOSE
!     -------

!        FINISH PROCESSING INPUT OLD CMA FILE

!**   INTERFACE
!     ---------

!        CALL FINIOCMF(CDRUN,KSLOT)
!     WHERE:
!           CDRUN  = RUN TYPE
!           KSLOT  = 6HR TIME SLOT INDEX

!        FINIOCMF IS CALLED BY SUBROUTINE

!     METHOD
!     ------

!        THE UNIT IS CLOSED.

!     EXTERNALS
!     ---------

!        IOREQ - IO

!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMCIOD  , ONLY : COCMAIO
USE YOMIOD   , ONLY : NOUT     ,NOCMAIO  ,NIORQTYP ,NFILETYP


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

!        1.             FINISH PROCESSING INPUT OLD CMA FILE
!                       ------------------------------------

WRITE(NOUT,'(''0SUBROUTINE FINIOCMF'')')
WRITE(NOUT,'('' FINISH OFF INPUT OLD CMA FILE PROCESSING'')')

!*          1.1         CLOSE THE UNIT

IUNIT    = NOCMAIO(KSLOT)
CLUNIT   = COCMAIO(KSLOT)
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
END SUBROUTINE FINIOCMF
