SUBROUTINE CVAR3INAD(YDCV,YDSPEC,PGP3,PGP2,KCOMP,LDJBBAL)

!     Purpose:
!     --------
!       Adjoint of "Apply SQRT(B) matrix to control vector".
!       Remark: content of this routine was in sqrtbinad.F90 until CY31.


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
!        G. Faure      20-Jan-2006 Non linear and omega balances for LELAM
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMJG    , ONLY : LJBENER  ,L_JBVCOORD, &
 & RAMENER  ,BFACT1   ,BFACT2   ,BFACT, &
 & LJB_NONLINEAR_BALANCE, LJB_OMEGA_BALANCE, &
 & LJBBALBETA, LJB_UNIVARIATE
USE YOMSPJB  , ONLY : SP7VOR, SP7T
USE YOMCT0   , ONLY : LELAM
USE YEMLAP   , ONLY : NESM0
USE YOMLAP   , ONLY : NASM0
USE YOMDIM   , ONLY : NFLEVL   ,NFLSUR   ,NSMAX    ,NMSMAX   ,NSPEC2
USE CONTROL_VECTORS
USE SPECTRAL_FIELDS_MOD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(CONTROL_VECTOR), INTENT(INOUT) :: YDCV 
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSPEC
REAL(KIND=JPRB), INTENT(INOUT) :: PGP3(:,:,:),PGP2(:,:,:)
INTEGER(KIND=JPIM), INTENT(IN) :: KCOMP
LOGICAL, OPTIONAL, INTENT(IN) :: LDJBBAL

!     ------------------------------------------------------------------

LOGICAL :: LLJBBAL
REAL(KIND=JPRB) :: ZZP(NFLSUR,NSPEC2), ZDIV(NFLEVL,NSPEC2)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: ISCALE, ii, il

!     ------------------------------------------------------------------

#include "balnonlinad.intfb.h"
#include "balomegaad.intfb.h"
#include "balstatad.intfb.h"
#include "balvertad.intfb.h"
#include "sqrtbinad.intfb.h"
#include "sqrtqinad.intfb.h"
#include "ebalbetaad.intfb.h"
#include "ebalstatad.intfb.h"
#include "ebalvertad.intfb.h"
#include "cvargpad.intfb.h"
#include "ebalnonlinad.intfb.h"
#include "ebalomegaad.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CVAR3INAD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

LLJBBAL=.true.
IF (PRESENT(LDJBBAL)) LLJBBAL=LDJBBAL

IF (LLJBBAL) THEN

!     2.    P to (T,ps) and balance transforms
!           ----------------------------------
  IF (.NOT.LJB_UNIVARIATE .AND. .NOT.(LJBENER.OR.(RAMENER >= 0))) THEN

!         Integrated statistical balance option :
!         Infer balanced part of (T,ps) and divergence from vorticity

    IF (LELAM) THEN
      IF (LJB_OMEGA_BALANCE) THEN
        ZDIV(:,:) = YDSPEC%DIV(:,:)
        CALL EBALOMEGAAD (YDSPEC%VOR,YDSPEC%TEM,SP7VOR,SP7T,ZDIV)
      ENDIF
      CALL EBALVERTAD(ZZP,YDSPEC)
      IF (LJB_NONLINEAR_BALANCE) THEN
        CALL EBALNONLINAD (YDSPEC%VOR,SP7VOR,ZZP)
      ELSEIF (LJBBALBETA) THEN
        CALL EBALBETAAD(YDSPEC%VOR,ZZP)
      ELSE
        CALL EBALSTATAD(NMSMAX,NESM0,NSPEC2,YDSPEC%VOR,ZZP,BFACT)
      ENDIF
    ELSE
      IF (LJB_OMEGA_BALANCE) THEN
        ZDIV(:,:) = YDSPEC%DIV(:,:)
        CALL BALOMEGAAD (YDSPEC%VOR,YDSPEC%TEM,SP7VOR,SP7T,ZDIV)
      ENDIF
      CALL BALVERTAD(ZZP,YDSPEC)
      IF (LJB_NONLINEAR_BALANCE) THEN
        CALL BALNONLINAD (YDSPEC%VOR,SP7VOR,ZZP)
      ELSE
        CALL BALSTATAD (NFLEVL,NSMAX,NASM0,NSPEC2,YDSPEC%VOR,YDSPEC%DIV, &
                      & ZZP,BFACT1,BFACT2)
      ENDIF
    ENDIF
  ENDIF

!     2.5   Interpolate from Jb vertical coordinate to model levels

  ISCALE=0
  IF (L_JBVCOORD) CALL CVARGPAD('M',ISCALE,YDSPEC%SP3D,YDSPEC%SP2D,YDSPEC%SP1D)
ENDIF

!     ------------------------------------------------------------------

!     3.    Square root of correlation operator
!           -----------------------------------

IF (kcomp==0) THEN
  CALL SQRTBINAD(YDCV,YDSPEC,PGP3,PGP2)
ELSE
  il=YDSPEC%nspsizel
  ii=(kcomp-1)*il
  CALL SQRTQINAD(YDSPEC)
  YDCV%MODERR(ii+1:ii+il)=YDSPEC
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CVAR3INAD',1,ZHOOK_HANDLE)
END SUBROUTINE CVAR3INAD
