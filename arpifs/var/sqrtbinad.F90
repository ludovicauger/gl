SUBROUTINE SQRTBINAD(KDIM,PCV)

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

CALL CV2SPA(KDIM,PCV,SPA3,SPA2,0)

!     2.    P to (T,ps) and balance transforms
!           ----------------------------------

IF (.NOT.(LJBENER.OR.(RAMENER >= 0))) THEN

!         Integrated statistical balance option :
!         Infer balanced part of (T,ps) and divergence from vorticity
  IF (LELAM) THEN
    CALL EBALVERTAD(ZZP)
    CALL EBALSTATAD(NMSMAX,NESM0,NSPEC2,SPVOR,ZZP,BFACT)
  ELSE
    IF (LJB_OMEGA_BALANCE) THEN
      ZDIV(:,:) = SPDIV(:,:)
      CALL BALOMEGAAD (SPVOR,SPT,SP7VOR,SP7T,ZDIV)
    ENDIF
    CALL BALVERTAD(ZZP)
    IF (LJB_NONLINEAR_BALANCE) THEN
      CALL BALNONLINAD (SPVOR,SP7VOR,ZZP)
    ELSE
      CALL BALSTATAD(NFLEVL,NSMAX,NASM0,NSPEC2,SPVOR,SPDIV,ZZP,BFACT1,BFACT2)
    ENDIF
  ENDIF
ENDIF

!     2.5   Interpolate from Jb vertical coordinate to model levels

IF (L_JBVCOORD) CALL STEPOAD ('0AA00MAA0')

!     3.    Square root of correlation operator
!           -----------------------------------

CALL CVARU3IAD(KDIM,PCV)

RETURN
END SUBROUTINE SQRTBINAD
