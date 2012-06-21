SUBROUTINE SQRTBINAD(YD_PCV)

!     Purpose:
!     --------
!       Adjoint of "Apply SQRT(B) matrix to control vector".

!     Author.
!     -------
!       Y. Tremolet

!     Modifications.
!     --------------
!       05-03-03: Original
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Fisher      17-Mar-2004 Pass a control vector rather than an array
!        R.El Ouaraini 18-Feb-2004 Beta-plane balance for Aladin
!        R. El khatib  04-08-05 Simplified interface to ebalbetaad
!	 G. Faure      20-Jan-2006 Non linear and omega balances
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMJG    , ONLY : LJBENER  ,L_JBVCOORD, &
 & RAMENER  ,BFACT1   ,BFACT2   ,BFACT, &
 & LJB_NONLINEAR_BALANCE, LJB_OMEGA_BALANCE, &
 & LJBBALBETA, LJB_UNIVARIATE
USE YOMSPJB  , ONLY : SPVORJB, SPDIVJB, SPTJB, SPA3JB, SPA2JB, SPA1JB, SP7VOR, SP7T
USE YOMCT0   , ONLY : LELAM
USE YEMLAP   , ONLY : NESM0
USE YOMLAP   , ONLY : NASM0
USE YOMDIM   , ONLY : NFLEVL   ,NFLSUR   ,NSMAX    ,NMSMAX   ,NSPEC2
USE CONTROL_VECTORS, ONLY : CONTROL_VECTOR

IMPLICIT NONE

TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YD_PCV 
REAL(KIND=JPRB) :: ZZP(NFLSUR,NSPEC2), ZDIV(NFLEVL,NSPEC2)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: ISCALE

#include "balnonlinad.intfb.h"
#include "balomegaad.intfb.h"
#include "balstatad.intfb.h"
#include "balvertad.intfb.h"
#include "cvaru3iad.intfb.h"
#include "ebalbetaad.intfb.h"
#include "ebalstatad.intfb.h"
#include "ebalvertad.intfb.h"
!#include "stepoad.intfb.h"
#include "cvargpad.intfb.h"
#include "ebalnonlinad.intfb.h"
#include "ebalomegaad.intfb.h"

!     ------------------------------------------------------------------

!     2.    P to (T,ps) and balance transforms
!           ----------------------------------

IF (LHOOK) CALL DR_HOOK('SQRTBINAD',0,ZHOOK_HANDLE)
IF (.NOT.LJB_UNIVARIATE .AND. .NOT.(LJBENER.OR.(RAMENER >= 0))) THEN

!         Integrated statistical balance option :
!         Infer balanced part of (T,ps) and divergence from vorticity

  IF (LELAM) THEN
    IF (LJB_OMEGA_BALANCE) THEN
      ZDIV(:,:) = SPDIVJB(:,:)
      CALL EBALOMEGAAD (SPVORJB,SPTJB,SP7VOR,SP7T,ZDIV)
    ENDIF
    CALL EBALVERTAD(ZZP)
    IF (LJB_NONLINEAR_BALANCE) THEN
      CALL EBALNONLINAD (SPVORJB,SP7VOR,ZZP)
    ELSEIF (LJBBALBETA) THEN
      CALL EBALBETAAD(SPVORJB,ZZP)
    ELSE
      CALL EBALSTATAD(NMSMAX,NESM0,NSPEC2,SPVORJB,ZZP,BFACT)
    ENDIF
  ELSE
    IF (LJB_OMEGA_BALANCE) THEN
      ZDIV(:,:) = SPDIVJB(:,:)
      CALL BALOMEGAAD (SPVORJB,SPTJB,SP7VOR,SP7T,ZDIV)
    ENDIF
    CALL BALVERTAD(ZZP)
    IF (LJB_NONLINEAR_BALANCE) THEN
      CALL BALNONLINAD (SPVORJB,SP7VOR,ZZP)
    ELSE
      CALL BALSTATAD(NFLEVL,NSMAX,NASM0,NSPEC2,SPVORJB,SPDIVJB, &
                   & ZZP,BFACT1,BFACT2)
    ENDIF
  ENDIF
ENDIF

!     2.5   Interpolate from Jb vertical coordinate to model levels

!IF (L_JBVCOORD) CALL STEPOAD ('0AA00MAA0')
ISCALE=0
IF (L_JBVCOORD) CALL CVARGPAD('M',ISCALE,SPA3JB,SPA2JB,SPA1JB)

!     3.    Square root of correlation operator
!           -----------------------------------

CALL CVARU3IAD(YD_PCV)

IF (LHOOK) CALL DR_HOOK('SQRTBINAD',1,ZHOOK_HANDLE)
END SUBROUTINE SQRTBINAD
