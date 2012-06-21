SUBROUTINE INICMAA(CDRUN,CDFOTYP,KSLOT)

!**** SUBROUTINE INICMAA - INITIALISE OF AUX. CMA FILE

!        D. VASILJEVIC   ECMWF     15/10/93

!     PURPOSE
!     -------

!        AUX. CMA FILE(S) INITIIALISATION

!**   INTERFACE
!     ---------

!        CALL INICMAA(CDRUN,CDFOTYP,KSLOT)
!     WHERE:
!           CDRUN    = RUN TYPE
!           CDFOTYP  = FILE OPERATION TYPE
!           KSLOT    = TIME SLOT INDEX

!        INICMAA IS CALLED BY SUBROUTINE

!     METHOD
!     ------

!        THE UNIT FOR THE CMA FILE IS TESTED TO SEE IF A
!     FILE IS PRESENT. IF SO, SUBROUTINE DDRCMA IS CALLED.

!     EXTERNALS
!     ---------

!        DDRCMA - CHECK CMA DDR
!        IOREQ  - IO

!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMCIOD  , ONLY : CACMAO
USE YOMIOD   , ONLY : LBUFERIO ,NOUT     ,NACMAO   ,NIORQTYP ,NFILETYP


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KSLOT

CHARACTER*14 CLUNIT
CHARACTER*(*)CDRUN,CDFOTYP

!-----------------------------------------------------------------------

REAL(KIND=JPRB) ::ZREC(1)

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: IAUNIT, IFILETYP, ILENIN, ILENOUT, IORQTYP, IUNIT

!     LOCAL CHARACTER SCALARS
CHARACTER*8 :: CLFILEN


!-----------------------------------------------------------------------


!        1.             AUX. CMA FILE
!                       -------------

WRITE(NOUT,'(''0SUBROUTINE INICMAA'')')
WRITE(NOUT,'('' AUXILIARY CMA FILE INITIALISATION'')')

!*          1.1         OPEN AUX. CMA UNIT

IAUNIT   = 0
ILENIN   = 1
ILENOUT  = ILENIN
IUNIT    = NACMAO(KSLOT)
CLUNIT   = CACMAO(KSLOT)
CLFILEN  = 'CMA'
IFILETYP = NFILETYP( 4)
IORQTYP  = NIORQTYP( 5)
IF(CDFOTYP == 'READ')      THEN
  IF(LBUFERIO)       THEN
    IORQTYP  = NIORQTYP( 3)
  ELSE
    IORQTYP  = NIORQTYP( 1)
  ENDIF
ELSE
  IF(LBUFERIO)       THEN
    IORQTYP  = NIORQTYP( 4)
  ELSE
    IORQTYP  = NIORQTYP( 2)
  ENDIF
ENDIF
CALL IOREQ(IORQTYP,IFILETYP,CLFILEN,IUNIT,CLUNIT,ZREC,ILENIN,ILENOUT,IAUNIT)
NACMAO(KSLOT) = IUNIT
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE INICMAA


