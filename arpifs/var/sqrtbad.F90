SUBROUTINE SQRTBAD(YD_PCV)

!     CVAR2 : Transformation of model fields

!     Purpose: Transform from model variables
!     --------           to Jb-normalized departures w.r.t. background

!     Externals: TRJDIFS CVARU2 MLTEPS BALSTAT BALVERTI CVARU3
!     ----------

!     Author.    W. HECKLEY    *ECMWF*
!     -------

!     Modifications.
!     --------------
!        W. HECKLEY    91:09:30  Change in call to STEPO
!        Bill Heckley  06:02:92 - Provision for use of mass variable P
!        Bill Heckley  04:03:93 - Horizontal Jg correlation computation now a
!                                 part of the control variable.
!        Bill Heckley  07:06:93   separation of code into lower level routines
!        Mike Fisher   95-01-20   LSUBFG and CALL MLTEPS
!        Mike Fisher   95-09-20   LMVCHV switch
!        Mats Hamrud   95-12-15   Remove NFGM .ne. 1, cleaning
!        Mike Fisher   96-05-30   Reverse order of CVARU2 and MLTEPS
!        F. Bouttier   96-07-17   Clean comments
!        F. Bouttier   96-12-13   Implement LSTABAL option
!        Mike Fisher   97-02-21   Simplified Kalman Filter
!        M. Siroka     98-05-13   LELAM for LSTABAL option
!        Mike Fisher 2000-10-26   Jb vertical coordinate
!        Mike Fisher 2001-12-03   Omega-equation balance operator
!        Y.Tremolet  2002-08-05   Use control_vectors.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Fisher      17-Mar-2004 Pass a control vector rather than an array
!        R.El Ouaraini 18-Feb-2004 Beta-plane balance for Aladin
!        R. El Khatib  04-08-05   simplified interface to ebalbetaad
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
#include "balvertiad.intfb.h"
#include "cvaru3ad.intfb.h"
#include "ebalbetaad.intfb.h"
#include "ebalstatad.intfb.h"
#include "ebalvertiad.intfb.h"
!#include "stepoad.intfb.h"
#include "cvargpad.intfb.h"
#include "ebalnonlinad.intfb.h"
#include "ebalomegaad.intfb.h"

!     ------------------------------------------------------------------

!     3.    Square root of correlation operator
!           -----------------------------------

IF (LHOOK) CALL DR_HOOK('SQRTBAD',0,ZHOOK_HANDLE)
CALL CVARU3AD(YD_PCV)

!     2.5   Interpolate from model levels to Jb vertical coordinate

!IF (L_JBVCOORD) CALL STEPOAD('0AA00NAA0')

ISCALE=0
IF (L_JBVCOORD) CALL CVARGPAD('N',ISCALE,SPA3JB,SPA2JB,SPA1JB)


!     2.    (T,ps) to P and balance transforms
!           ----------------------------------

IF (.NOT.LJB_UNIVARIATE .AND. .NOT.(LJBENER.OR.(RAMENER >= 0))) THEN

!         Integrated inverse statistical balance option :
!         Infer unbalanced part of (T,ps) and divergence from vorticity
  IF (LELAM) THEN
    CALL EBALVERTIAD(ZZP)
    IF (LJB_NONLINEAR_BALANCE) THEN
      CALL EBALNONLINAD (SPVORJB,SP7VOR,ZZP)
    ELSEIF (LJBBALBETA) THEN
      CALL EBALBETAAD(SPVORJB,ZZP)
    ELSE
      CALL EBALSTATAD(NMSMAX,NESM0,NSPEC2,SPVORJB,ZZP,BFACT)
    ENDIF
    IF (LJB_OMEGA_BALANCE) THEN
      ZDIV(:,:) = -SPDIVJB(:,:)
      CALL EBALOMEGAAD (SPVORJB,SPTJB,SP7VOR,SP7T,ZDIV)
    ENDIF
  ELSE
    CALL BALVERTIAD(ZZP)
    IF (LJB_NONLINEAR_BALANCE) THEN
      CALL BALNONLINAD (SPVORJB,SP7VOR,ZZP)
    ELSE
      CALL BALSTATAD(NFLEVL,NSMAX,NASM0,NSPEC2,SPVORJB,SPDIVJB,ZZP,BFACT1,BFACT2)
    ENDIF
    IF (LJB_OMEGA_BALANCE) THEN
      ZDIV(:,:) = -SPDIVJB(:,:)
      CALL BALOMEGAAD (SPVORJB,SPTJB,SP7VOR,SP7T,ZDIV)
    ENDIF
  ENDIF
ENDIF

IF (LHOOK) CALL DR_HOOK('SQRTBAD',1,ZHOOK_HANDLE)
END SUBROUTINE SQRTBAD
