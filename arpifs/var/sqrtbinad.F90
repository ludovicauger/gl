SUBROUTINE SQRTBINAD(KDIM,PCV)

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

#include "balnonlinad.intfb.h"
#include "balomegaad.intfb.h"
#include "balstatad.intfb.h"
#include "balvertad.intfb.h"
#include "cv2spa.intfb.h"
#include "cvaru3iad.intfb.h"
#include "ebalbetaad.intfb.h"
#include "ebalstatad.intfb.h"
#include "ebalvertad.intfb.h"
#include "stepoad.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SQRTBINAD',0,ZHOOK_HANDLE)
CALL CV2SPA(KDIM,PCV,SPA3,SPA2,0)

!     2.    P to (T,ps) and balance transforms
!           ----------------------------------

IF (.NOT.(LJBENER.OR.(RAMENER >= 0))) THEN

!         Integrated statistical balance option :
!         Infer balanced part of (T,ps) and divergence from vorticity
  IF (LELAM) THEN
    CALL EBALVERTAD(ZZP)
    IF (LJBBALBETA) THEN
      CALL EBALBETAAD(NMSMAX,NESM0,NSPEC2,SPVOR,ZZP)
    ELSE
      CALL EBALSTATAD(NMSMAX,NESM0,NSPEC2,SPVOR,ZZP,BFACT)
    ENDIF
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

IF (LHOOK) CALL DR_HOOK('SQRTBINAD',1,ZHOOK_HANDLE)
END SUBROUTINE SQRTBINAD
