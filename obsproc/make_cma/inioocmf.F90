SUBROUTINE INIOOCMF(CDRUN,KSLOT)

!**** SUBROUTINE INIOOCMF - INITIALISE OUTPUT OLD CMA FILE

!        D. VASILJEVIC   ECMWF     15/10/93

!     PURPOSE
!     -------

!        OUTPUT OLD CMA FILE(S) INITIIALISATION

!**   INTERFACE
!     ---------

!        CALL INIOOCMF(CDRUN,KSLOT)
!     WHERE:
!           CDRUN    = RUN TYPE
!           KSLOT    = TIME SLOT INDEX

!        INIOOCMF IS CALLED BY SUBROUTINE

!     METHOD
!     ------

!        THE UNIT FOR THE OLD CMA FILE IS OPENED.

!     EXTERNALS
!     ---------

!        IOREQ  - IO

!-----------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE PAROCMA  , ONLY : JPXOCMDL
USE YOMCIOD  , ONLY : COCMAIO
USE YOMIOD   , ONLY : NOUT     ,NOCMAIO  ,NIORQTYP ,NFILETYP


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KSLOT

CHARACTER*14 CLUNIT
CHARACTER*(*)CDRUN

!-----------------------------------------------------------------------

REAL(KIND=JPRB) ::ZOCMADDR(JPXOCMDL)

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM) ::IOCMADDR(JPXOCMDL),IDUMMY  (       1)


!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: IAUNIT, IFILETYP, ILENIN, ILENOUT, IORQTYP, IUNIT

!     LOCAL CHARACTER SCALARS
CHARACTER*8 :: CLFILEN


!-----------------------------------------------------------------------

#ifdef OCMA
EQUIVALENCE(ZOCMADDR(1),IOCMADDR(1))
#endif

!-----------------------------------------------------------------------


!        1.             OUTPUT OLD CMA FILE
!                       -------------------

WRITE(NOUT,'(''0SUBROUTINE INIOOCMF'')')
WRITE(NOUT,'('' OUTPUT OLD CMA OBS. FILE INITIALISATION'')')

!*          1.1         OPEN OUTPUT OLD CMA OBS. UNIT

IAUNIT   = 0
ILENIN   = 1
ILENOUT  = ILENIN
IUNIT    = NOCMAIO(KSLOT)
CLUNIT   = COCMAIO(KSLOT)
CLFILEN  = 'ORDINARY'
IFILETYP = NFILETYP( 2)
IORQTYP  = NIORQTYP( 4)
CALL IOREQ(IORQTYP ,IFILETYP,CLFILEN,IUNIT,CLUNIT,&
           &ZOCMADDR,ILENIN,ILENOUT,IAUNIT         )
NOCMAIO(KSLOT) = IUNIT
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

RETURN
END SUBROUTINE INIOOCMF


