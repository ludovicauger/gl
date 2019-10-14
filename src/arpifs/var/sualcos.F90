SUBROUTINE SUALCOS(YDGEOMETRY,YDDIMF)

!**** *SUALCOS* - Allocate the arrays for the cost function computation.

!     Purpose.
!     -------
!           Allocation of the arrays needed to store the cost function
 
!**   Interface.
!**   ---------
!**   *CALL* * SUALCOS*
!**         The common YOMCOSJO,YOMCOSJB....are implicit outputs of SUALCOS
!**         SUALCOS is called from routine SUALLO

!     Author: Jean Pailleux
!     Date  : 89-11-27

!     Modifications
!     -------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        V. Guidard    01-Apr-2004 bugfix on FUVB + add Jk event
!        Y.Tremolet    12-Sep-2013 Split Jo part from SUALCOS
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMF  , ONLY : TDIMF
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NCONF, LALLOPR, LELAM
USE YOMMP0   , ONLY : NPRINTLEV
USE YOMCOSJC , ONLY : FJCCOST, RINCLJC
USE YOMCOSJR , ONLY : FALTSEL, FSURSEL, FSPALT, FSPSUR
USE YEMCOSJR , ONLY : FUVB, FUVBSEL
USE YEMJK    , ONLY : LEJK
USE YOMNMEV  , ONLY : NODEV1

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(IN) :: YDGEOMETRY
TYPE(TDIMF)    ,INTENT(INOUT):: YDDIMF
LOGICAL :: LLP
INTEGER(KIND=JPIM) :: IU
REAL(KIND=JPRB) :: ZHOOK_HANDLE
#ifdef __INTEL_COMPILER
INTRINSIC :: SHAPE ! Fails with Intel compiler as it thinks we use ATLAS shape function
#endif


!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUALCOS',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NUMP=>YDDIM%NUMP, &
 & NF3D=>YDDIMF%NF3D, NFD2D=>YDDIMF%NFD2D, &
 & NFLEVG=>YDDIMV%NFLEVG, NFLEVL=>YDDIMV%NFLEVL, &
 & NPSP=>YDMP%NPSP)
!     ------------------------------------------------------------------

!*       1.       ALLOCATION OF THE COST FUNCTION
!                 -------------------------------

LLP = NPRINTLEV >= 1.OR. LALLOPR
IU = NULOUT

IF (LLP) WRITE(NULOUT,'('' SUALCOS PRINTOUTS '')')

!*          1.3   ALLOCATION OF COST FUNCTION FOR SIMULATED DATA

!   --- COST FUNCTION IN GRID-POINT SPACE -----------------------

IF(NCONF/100 == 8.OR.LEJK) THEN
  ALLOCATE(FALTSEL(NFLEVG,NF3D))
  IF(LLP)WRITE(IU,9) 'FALTSEL  ',SIZE(FALTSEL  ),SHAPE(FALTSEL )
  ALLOCATE(FSURSEL(NFD2D))
  IF(LLP)WRITE(IU,9) 'FSURSEL  ',SIZE(FSURSEL  ),SHAPE(FSURSEL)
ENDIF

!   --- COST FUNCTION IN SPECTRAL SPACE -----------------------

IF(NCONF/100 == 8.OR.LEJK) THEN
  IF (LELAM) THEN
    ALLOCATE(FUVB(NFLEVG,2))
    WRITE(IU,9) 'FUVB    ',SIZE(FUVB   ),SHAPE(FUVB   )
    ALLOCATE(FUVBSEL(2))
    WRITE(IU,9) 'FUVBSEL ',SIZE(FUVBSEL),SHAPE(FUVBSEL)
  ENDIF
  ALLOCATE(FSPALT(NFLEVL,NF3D,NUMP))
  IF(LLP)WRITE(IU,9) 'FSPALT   ',SIZE(FSPALT   ),SHAPE(FSPALT )
  IF (NPSP == 1) THEN
    ALLOCATE(FSPSUR(NFD2D,NUMP))
    IF(LLP)WRITE(IU,9) 'FSPSUR   ',SIZE(FSPSUR   ),SHAPE(FSPSUR )
  ENDIF
ENDIF

!*          1.4   ALLOCATION OF CONSTRAINT COST FUNCTION

IF(NCONF/100 == 1)      THEN
  ALLOCATE(FJCCOST(NF3D+NFD2D,NUMP))
  IF(LLP)WRITE(IU,9) 'FJCCOST  ',SIZE(FJCCOST  ),SHAPE(FJCCOST)
  ALLOCATE(RINCLJC(NF3D+NFD2D))
  IF(LLP)WRITE(IU,9) 'RINCLJC  ',SIZE(RINCLJC  ),SHAPE(RINCLJC)
ENDIF

IF (LLP) WRITE(NULOUT,'('' END SUALCOS PRINTOUTS '')')
9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUALCOS',1,ZHOOK_HANDLE)
END SUBROUTINE SUALCOS
