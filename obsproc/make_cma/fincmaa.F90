SUBROUTINE FINCMAA(CDRUN,KSLOT)

!**** SUBROUTINE FINCMAA - FINISH PROCESSING AUX. CMA FILE

!        D. VASILJEVIC   ECMWF     15/10/93

!     PURPOSE
!     -------

!        FINISH AUX. CMA FILE(S) PROCESSING

!**   INTERFACE
!     ---------

!        CALL FINCMAA(CDRUN,KSLOT)
!     WHERE:
!           CDRUN   = RUN TYPE
!           KSLOT   = TIME SLOT INDEX

!        FINCMAA IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        THE UNITS ARE CLOSED.

!     EXTERNALS
!     ---------

!        IOREQ - IO REQUEST

!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMCIOD  , ONLY : CACMAO
USE YOMIOD   , ONLY : NOUT     ,NACMAO   ,NIORQTYP ,NFILETYP


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KSLOT

CHARACTER*14 CLUNIT
CHARACTER*(*)CDRUN

!-----------------------------------------------------------------------

REAL(KIND=JPRB) ::ZREC(1)

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: IAUNIT, IFILETYP, ILENIN, ILENOUT, IORQTYP, IUNIT

!     LOCAL CHARACTER SCALARS
CHARACTER*8 :: CLFILEN


!-----------------------------------------------------------------------

!        1.             FINISH PROCESSING CMA FILES
!                       ---------------------------

WRITE(NOUT,'(''0SUBROUTINE FINCMAA'')')
WRITE(NOUT,'('' FINISH OFF AUXILIARY CMA FILE PROCESSING'')')

!*          1.1         CLOSE CMA FILES

ILENIN  = 1
ILENOUT = ILENIN
IAUNIT  = 0
IUNIT   = NACMAO(KSLOT)
CLUNIT  = CACMAO(KSLOT)
IORQTYP  = NIORQTYP(31)
CLFILEN  = 'CMA'
IFILETYP = NFILETYP( 4)
CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,ZREC,ILENIN,ILENOUT,IAUNIT)
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE FINCMAA


