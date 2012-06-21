SUBROUTINE FINCMAIO(CDRUN,KSLOT)

!**** SUBROUTINE FINCMAIO - FINISH PROCESSING CMA FILE

!        D. VASILJEVIC   ECMWF     15/10/93

!     PURPOSE
!     -------

!        FINISH CMA FILE(S) PROCESSING

!**   INTERFACE
!     ---------

!        CALL FINCMAIO(CDRUN,KSLOT)
!     WHERE:
!           CDRUN   = RUN TYPE
!           KSLOT   = TIME SLOT INDEX

!        FINCMA IS CALLED BY SUBROUTINE

!     METHOD
!     ------

!        THE CMA UNIT IS CLOSED.

!     EXTERNALS
!     ---------

!        IOREQ - IO

!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMCIOD  , ONLY : CCMAIO
USE YOMIOD   , ONLY : NOUT     ,NCMAIO   ,NIORQTYP ,NFILETYP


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


!-----------------------------------------------------------------------

!        1.             FINISH PROCESSING CMA FILES
!                       ---------------------------

WRITE(NOUT,'(''0SUBROUTINE FINCMAIO'')')
WRITE(NOUT,'('' FINISH OFF CMA FILE PROCESSING'')')

!*          1.1         CLOSE CMA FILES

ILENIN   = 1
ILENOUT  = ILENIN
IUNIT    = NCMAIO(KSLOT)
CLUNIT   = CCMAIO(KSLOT)
IUNITS   = 0
IORQTYP  = NIORQTYP(31)
CLFILEN  = 'CMA'
IFILETYP = NFILETYP( 4)
CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,ZREC,ILENIN,ILENOUT,IUNITS)
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE FINCMAIO
