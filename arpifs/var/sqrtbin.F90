SUBROUTINE SQRTBIN(YD_PCV)

!     Purpose:
!     --------
!       Apply SQRT(B) matrix to control vector.
!       Result is returned in SPA3, SPA2, SPA1, TOVSCVX, ESTPARAM, etc.

!     Author.
!     -------
!       Y. Tremolet

!     Modifications.
!     --------------
!       05-03-03: Original
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Fisher      17-Mar-2004 Pass a control vector rather than an array
!        R.El Ouaraini 18-Feb-2004 Beta-plane balance for Aladin
!        R. el Khatib  04-08-05   simplified interface to ebalbeta
!	 G. Faure      20-Jan-2006 Non linear and omega balances
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMJG    , ONLY : LJBENER  ,L_JBVCOORD, &
 & RAMENER  ,BFACT1   ,BFACT2   ,BFACT, &
 & LJB_NONLINEAR_BALANCE, LJB_OMEGA_BALANCE, &
 & LJBBALBETA, LJB_UNIVARIATE
USE YOMSPJB  , ONLY : SPA3JB, SPA2JB, SPVORJB, SPDIVJB, SPTJB, SPA1JB, SP7VOR, SP7T
USE YOMCT0   , ONLY : LELAM
USE YEMLAP   , ONLY : NESM0
USE YOMLAP   , ONLY : NASM0
USE YOMDIM   , ONLY : NFLEVL   ,NFLSUR   ,NSMAX    ,NMSMAX   ,NSPEC2
USE CONTROL_VECTORS, ONLY : CONTROL_VECTOR

IMPLICIT NONE

TYPE(CONTROL_VECTOR),INTENT(IN)    :: YD_PCV 
REAL(KIND=JPRB) :: ZZP(NFLSUR,NSPEC2), ZDIV(NFLEVL,NSPEC2)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: ISCALE

#include "balnonlintl.intfb.h"
#include "balomegatl.intfb.h"
#include "balstat.intfb.h"
#include "balvert.intfb.h"
#include "cvaru3i.intfb.h"
#include "ebalbeta.intfb.h"
#include "ebalstat.intfb.h"
#include "ebalvert.intfb.h"
!#include "stepo.intfb.h"
#include "cvargptl.intfb.h"
#include "ebalnonlintl.intfb.h"
#include "ebalomegatl.intfb.h"
!     ------------------------------------------------------------------

!     3.    Square root of correlation operator
!           -----------------------------------
IF (LHOOK) CALL DR_HOOK('SQRTBIN',0,ZHOOK_HANDLE)
CALL CVARU3I(YD_PCV)

!     2.5   Interpolate from Jb vertical coordinate to model levels

!IF (L_JBVCOORD) CALL STEPO ('0AA00MAA0')
ISCALE=0
IF (L_JBVCOORD) CALL CVARGPTL('M',ISCALE,SPA3JB,SPA2JB,SPA1JB)

!     2.    P to (T,ps) and balance transforms
!           ----------------------------------

IF (.NOT.LJB_UNIVARIATE .AND. .NOT.(LJBENER.OR.(RAMENER >= 0))) THEN
!         Integrated statistical balance option :
!         Infer balanced part of (T,ps) and divergence from vorticity
  IF (LELAM) THEN
    IF (LJB_NONLINEAR_BALANCE) THEN
      CALL EBALNONLINTL (SPVORJB,SP7VOR,ZZP)
    ELSEIF (LJBBALBETA) THEN
      CALL EBALBETA(SPVORJB,ZZP)
    ELSE
      CALL EBALSTAT(NMSMAX,NESM0,NSPEC2,SPVORJB,ZZP,BFACT)
    ENDIF
    CALL EBALVERT(ZZP)
    IF (LJB_OMEGA_BALANCE) THEN
      CALL EBALOMEGATL (SPVORJB,SPTJB,SP7VOR,SP7T,ZDIV)
      SPDIVJB(:,:) = SPDIVJB(:,:) + ZDIV(:,:)
    ENDIF

  ELSE
    IF (LJB_NONLINEAR_BALANCE) THEN
      CALL BALNONLINTL (SPVORJB,SP7VOR,ZZP)
    ELSE
      CALL BALSTAT(NFLEVL,NSMAX,NASM0,NSPEC2,SPVORJB, &
                 & SPDIVJB,ZZP,BFACT1,BFACT2)
    ENDIF
    CALL BALVERT(ZZP)
    IF (LJB_OMEGA_BALANCE) THEN
      CALL BALOMEGATL (SPVORJB,SPTJB,SP7VOR,SP7T,ZDIV)
      SPDIVJB(:,:) = SPDIVJB(:,:) + ZDIV(:,:)
    ENDIF
  ENDIF
ENDIF

IF (LHOOK) CALL DR_HOOK('SQRTBIN',1,ZHOOK_HANDLE)
END SUBROUTINE SQRTBIN
