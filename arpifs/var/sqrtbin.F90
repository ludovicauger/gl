SUBROUTINE SQRTBIN(KDIM,PCV)

!     Purpose:
!     --------
!       Apply SQRT(B) matrix to control vector.
!       SPA3 and SPA2 are only used as work space.

!     Author.
!     -------
!       Y. Tremolet

!     Modifications.
!     --------------
!       05-03-03: Original
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        R.El Ouaraini 18-Feb-2004 Beta-plane balance for Aladin
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMJG    , ONLY : LJBENER  ,L_JBVCOORD, &
 & RAMENER  ,BFACT1   ,BFACT2   ,BFACT, &
 & LJB_NONLINEAR_BALANCE, LJB_OMEGA_BALANCE, &
 & LJBBALBETA  
USE YOMSP    , ONLY : SPA3, SPA2, SPVOR, SPDIV, SPT, SP7VOR, SP7T
USE YOMCT0   , ONLY : LELAM
USE YEMLAP   , ONLY : NESM0
USE YOMLAP   , ONLY : NASM0
USE YOMDIM   , ONLY : NFLEVL   ,NFLSUR   ,NSMAX    ,NMSMAX   ,NSPEC2

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KDIM 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCV(KDIM) 
REAL(KIND=JPRB) :: ZZP(NFLSUR,NSPEC2), ZDIV(NFLEVL,NSPEC2)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "balnonlintl.intfb.h"
#include "balomegatl.intfb.h"
#include "balstat.intfb.h"
#include "balvert.intfb.h"
#include "cvaru3i.intfb.h"
#include "ebalbeta.intfb.h"
#include "ebalstat.intfb.h"
#include "ebalvert.intfb.h"
#include "spa2cv.intfb.h"
#include "stepo.intfb.h"

!     ------------------------------------------------------------------

!     3.    Square root of correlation operator
!           -----------------------------------
IF (LHOOK) CALL DR_HOOK('SQRTBIN',0,ZHOOK_HANDLE)
CALL CVARU3I(KDIM,PCV)

!     2.5   Interpolate from Jb vertical coordinate to model levels

IF (L_JBVCOORD) CALL STEPO ('0AA00MAA0')

!     2.    P to (T,ps) and balance transforms
!           ----------------------------------

IF (.NOT.(LJBENER.OR.(RAMENER >= 0))) THEN
!         Integrated statistical balance option :
!         Infer balanced part of (T,ps) and divergence from vorticity
  IF (LELAM) THEN
    IF (LJBBALBETA) THEN
      CALL EBALBETA(NMSMAX,NESM0,NSPEC2,SPVOR,ZZP)
    ELSE
      CALL EBALSTAT(NMSMAX,NESM0,NSPEC2,SPVOR,ZZP,BFACT)
    ENDIF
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

IF (LHOOK) CALL DR_HOOK('SQRTBIN',1,ZHOOK_HANDLE)
END SUBROUTINE SQRTBIN
