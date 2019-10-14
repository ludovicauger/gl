SUBROUTINE ADDFGS(YDGEOMETRY,YDGMV,YDGMV5,YDDIMF,YDSP,YDTCV,YDTCV5)

!     Purpose
!     -------
!       Add the first guess to model state

!     Author
!     ------
!       Y. Tremolet

!     Modifications
!     -------------
!       31-Oct-03: Original
!       M.Fisher 15-Feb-2013 CVA_DATA
!       F. Vana  5-Dec-2013 arguments update for GET_TRAJ_SPEC
!       O. Marsden Aug 2016 Remove use of SPA3, replaced by new YDSP argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD       , ONLY : GEOMETRY
USE YOMGMV             , ONLY : TGMV
USE PARKIND1           , ONLY : JPRB, JPIM
USE YOMHOOK            , ONLY : LHOOK, DR_HOOK
USE YOMCT0             , ONLY : LELAM
USE YOMDIMF            , ONLY : TDIMF
USE YOMSP5             , ONLY : SPA5
USE YOMVAR             , ONLY : LTOVSCV
USE YOMANCS            , ONLY : RMDI
USE TRAJECTORY_MOD     , ONLY : GET_TRAJ_SPEC
USE YOMTRAJ            , ONLY : TRAJEC
USE YOMCVA             , ONLY : CVA_DATA
USE YOMACV             , ONLY : LJB_ACV
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)
USE TOVSCV_MOD         , ONLY : TOVSCV

IMPLICIT NONE
TYPE(GEOMETRY)      , INTENT(IN)    :: YDGEOMETRY
TYPE(TGMV)          , INTENT(INOUT) :: YDGMV
TYPE(TGMV)          , INTENT(INOUT) :: YDGMV5
TYPE(TDIMF)         , INTENT(IN)    :: YDDIMF
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSP
TYPE(TOVSCV),         INTENT(INOUT) :: YDTCV
TYPE(TOVSCV),         INTENT(IN)    :: YDTCV5

INTEGER(KIND=JPIM) :: ISTEP0
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!===================================
#include "abor1.intfb.h"
!===================================

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ADDFGS',0,ZHOOK_HANDLE)

CALL GSTATS(15,0)
ISTEP0=0
CALL GET_TRAJ_SPEC(YDGEOMETRY,YDDIMF,TRAJEC(ISTEP0),YDGMV,YDGMV5,SPA5,ISTEP0)
CALL GSTATS(15,1)

YDSP%SP3D(:,:,:) = YDSP%SP3D(:,:,:) + SPA5%SP3D(:,:,:)
IF (YDGEOMETRY%YRMP%NPSP==1) THEN
  IF(LJB_ACV) THEN 
    YDSP%SP2D(:,1) = YDSP%SP2D(:,1) + SPA5%SP2D(:,1)
    YDSP%SP2D(:,3:) = YDSP%SP2D(:,3:) + SPA5%SP2D(:,3:)
  ELSE 
    YDSP%SP2D(:,1:YDDIMF%NFD2D) = YDSP%SP2D(:,1:YDDIMF%NFD2D) + SPA5%SP2D(:,1:YDDIMF%NFD2D)
  ENDIF
ENDIF

IF (YDDIMF%NS3D/=CVA_DATA%NVA3D) CALL ABOR1 ('NS3D/=CVA_DATA%NVA3D NOT YET CODED')

!     1D FIELDS (MEAN WIND)
IF (LELAM) THEN
  YDSP%SP1D(:,:) = YDSP%SP1D(:,:) + SPA5%SP1D(:,:)
ENDIF

!     TOVS CONTROL VARIABLE
IF (LTOVSCV) THEN
  WHERE (YDTCV5%TOVSCVX(:,:) /= RMDI) YDTCV%TOVSCVX(:,:)=YDTCV%TOVSCVX(:,:)+YDTCV5%TOVSCVX(:,:)
ENDIF

IF (LHOOK) CALL DR_HOOK('ADDFGS',1,ZHOOK_HANDLE)
END SUBROUTINE ADDFGS
