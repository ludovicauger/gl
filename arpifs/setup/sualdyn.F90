SUBROUTINE SUALDYN(YDDIMV)

!**** *SUALDYN * - Routine to allocate space for dynamics

!     Purpose.
!     --------
!           Allocate space for the dynamics calc.
!           Not LELAM-dependent arrays.

!**   Interface.
!     ----------
!        *CALL* *SUALDYN*

!     Explicit arguments :  None
!     --------------------

!     Implicit arguments :
!     --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud *ECMWF*
!      Original : 95-11-20  From SUALLO

!     Modifications.
!     --------------
!      K. YESSAD (Feb 2005): NH in ARPEGE
!      K. Yessad (Aug 2009): remove LSITRIC option
!      K. Yessad (Jan 2010): remove useless variables.
!      M. Fisher   7-March-2012 Move SIBI out of Jb (to allow late Jb setup)
!      K. Yessad (July 2014): some reorganisation in the set-up.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOMMP0   , ONLY : NPRINTLEV
USE YOMCT0   , ONLY : LALLOPR  ,LNHDYN
USE YOMLUN   , ONLY : NULOUT
USE YOMDYNA  , ONLY : LRFRIC
USE YOMDYN   , ONLY : YRDYN
USE YOMARG   , ONLY : UTSTEP

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
INTEGER(KIND=JPIM) :: IU

LOGICAL :: LLP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUALDYN',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG)
!     ------------------------------------------------------------------

!*       1.    ALLOCATE SPACE FOR ARRAYS.
!              --------------------------

LLP = NPRINTLEV >= 1.OR. LALLOPR
IU = NULOUT

! * Semi-implicit scheme.
ALLOCATE(YRDYN%SIALPH(NFLEVG))
IF(LLP)WRITE(IU,9) 'SIALPH   ',SIZE(YRDYN%SIALPH),SHAPE(YRDYN%SIALPH)
ALLOCATE(YRDYN%SILNPR(NFLEVG))
IF(LLP)WRITE(IU,9) 'SILNPR   ',SIZE(YRDYN%SILNPR),SHAPE(YRDYN%SILNPR)
ALLOCATE(YRDYN%SIDELP(NFLEVG))
IF(LLP)WRITE(IU,9) 'SIDELP   ',SIZE(YRDYN%SIDELP),SHAPE(YRDYN%SIDELP)
ALLOCATE(YRDYN%SIRDEL(NFLEVG))
IF(LLP)WRITE(IU,9) 'SIRDEL   ',SIZE(YRDYN%SIRDEL),SHAPE(YRDYN%SIRDEL)
ALLOCATE(YRDYN%SITLAH(0:NFLEVG))
IF(LLP)WRITE(IU,9) 'SITLAH   ',SIZE(YRDYN%SITLAH),SHAPE(YRDYN%SITLAH)
ALLOCATE(YRDYN%SITLAF(NFLEVG))
IF(LLP)WRITE(IU,9) 'SITLAF   ',SIZE(YRDYN%SITLAF),SHAPE(YRDYN%SITLAF)
ALLOCATE(YRDYN%SIDPHI(NFLEVG))
IF(LLP)WRITE(IU,9) 'SIDPHI   ',SIZE(YRDYN%SIDPHI),SHAPE(YRDYN%SIDPHI)
ALLOCATE(YRDYN%SIB(NFLEVG,NFLEVG))
IF(LLP)WRITE(IU,9) 'SIB      ',SIZE(YRDYN%SIB),SHAPE(YRDYN%SIB)
ALLOCATE(YRDYN%SIMO(NFLEVG,NFLEVG))
IF(LLP)WRITE(IU,9) 'SIMO     ',SIZE(YRDYN%SIMO),SHAPE(YRDYN%SIMO)
ALLOCATE(YRDYN%SIMI(NFLEVG,NFLEVG))
IF(LLP)WRITE(IU,9) 'SIMI     ',SIZE(YRDYN%SIMI),SHAPE(YRDYN%SIMI)
ALLOCATE(YRDYN%SIVP(NFLEVG))
IF(LLP)WRITE(IU,9) 'SIVP     ',SIZE(YRDYN%SIVP),SHAPE(YRDYN%SIVP)
ALLOCATE(YRDYN%SIBI(NFLEVG,NFLEVG))
IF(LLP)WRITE(IU,9) 'SIBI     ',SIZE(YRDYN%SIBI),SHAPE(YRDYN%SIBI)

IF (LNHDYN) THEN
  ALLOCATE(YRDYN%SIFAC(NFLEVG,NFLEVG))
  IF(LLP)WRITE(IU,9) 'SIFAC    ',SIZE(YRDYN%SIFAC),SHAPE(YRDYN%SIFAC)
  ALLOCATE(YRDYN%SIFACI(NFLEVG,NFLEVG))
  IF(LLP)WRITE(IU,9) 'SIFACI   ',SIZE(YRDYN%SIFACI),SHAPE(YRDYN%SIFACI)
ENDIF

! * Intermediate arrays to change variable for T-eqn.
ALLOCATE(YRDYN%RCORDIT(NFLEVG))
IF(LLP)WRITE(IU,9) 'RCORDIT  ',SIZE(YRDYN%RCORDIT),SHAPE(YRDYN%RCORDIT)
ALLOCATE(YRDYN%RCORDIH(0:NFLEVG))
IF(LLP)WRITE(IU,9) 'RCORDIH  ',SIZE(YRDYN%RCORDIH),SHAPE(YRDYN%RCORDIH)
ALLOCATE(YRDYN%RCORDIF(NFLEVG))
IF(LLP)WRITE(IU,9) 'RCORDIF  ',SIZE(YRDYN%RCORDIF),SHAPE(YRDYN%RCORDIF)

! * Rayleigh friction.
IF(LRFRIC) THEN
  ALLOCATE(YRDYN%RKRF(NFLEVG))
  IF(LLP)WRITE(IU,9) 'RKRF   ',SIZE(YRDYN%RKRF),SHAPE(YRDYN%RKRF)
ENDIF

!     ------------------------------------------------------------------
9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUALDYN',1,ZHOOK_HANDLE)
END SUBROUTINE SUALDYN
