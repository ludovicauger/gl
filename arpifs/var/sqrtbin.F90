SUBROUTINE SQRTBIN(KDIM,PCV)

!     Purpose:
!     --------
!       Apply SQRT(B) matrix to control vector.
!       SPA3 and SPA2 are only used as work space.
!
!     Author.
!     -------
!       Y. Tremolet
!
!     Modifications.
!     --------------
!       05-03-03: Original
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMJG    , ONLY : LJBENER  ,L_JBVCOORD, &
                      &RAMENER  ,BFACT1   ,BFACT2   ,BFACT, &
                      &LJB_NONLINEAR_BALANCE, LJB_OMEGA_BALANCE
USE YOMSP    , ONLY : SPA3, SPA2, SPVOR, SPDIV, SPQ, SPT, SP7VOR, SP7T
USE YOMCT0   , ONLY : LELAM
USE YEMLAP   , ONLY : NESM0
USE YOMLAP   , ONLY : NASM0
USE YOMDIM   , ONLY : NFLEVL   ,NFLSUR   ,NSMAX    ,NMSMAX   ,NSPEC2

IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KDIM
REAL_B, INTENT(INOUT) :: PCV(KDIM)

INTEGER_M :: JI, JJ
REAL_B :: ZPS
REAL_B :: ZZP(NFLSUR,NSPEC2), ZDIV(NFLEVL,NSPEC2)

!     ------------------------------------------------------------------

!     3.    Square root of correlation operator
!           -----------------------------------
CALL CVARU3I(KDIM,PCV)

!     2.5   Interpolate from Jb vertical coordinate to model levels

IF (L_JBVCOORD) CALL STEPO ('0AA00MAA0')

!     2.    P to (T,ps) and balance transforms
!           ----------------------------------

IF (.NOT.(LJBENER.OR.(RAMENER >= 0))) THEN
!         Integrated statistical balance option :
!         Infer balanced part of (T,ps) and divergence from vorticity
  IF (LELAM) THEN
    CALL EBALSTAT(NMSMAX,NESM0,NSPEC2,SPVOR,ZZP,BFACT)
    CALL EBALVERT(ZZP)
  ELSE
    IF (LJB_NONLINEAR_BALANCE) THEN
      CALL BALNONLINTL (SPVOR,SP7VOR,ZZP)
    ELSE
      CALL BALSTAT(NFLEVL,NSMAX,NASM0,NSPEC2,SPVOR,SPDIV,ZZP,BFACT1,BFACT2)
    ENDIF
    CALL BALVERT(ZZP)
    IF (LJB_OMEGA_BALANCE) THEN
      CALL BALOMEGATL (SPVOR,SPT,SP7VOR,SP7T,ZDIV)
      SPDIV(:,:) = SPDIV(:,:) + ZDIV(:,:)
    ENDIF
  ENDIF
ENDIF

CALL SPA2CV(SPA3,SPA2,KDIM,PCV,0)

RETURN
END SUBROUTINE SQRTBIN
