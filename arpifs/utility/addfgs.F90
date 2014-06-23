SUBROUTINE ADDFGS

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
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPRB, JPIM
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LELAM
USE YOMDIMF  , ONLY : YRDIMF
USE YOMMP    , ONLY : YRMP
USE YOMSP    , ONLY : SPA3
USE YOMSP5   , ONLY : SPA5
USE YOMVAR   , ONLY : LTOVSCV
USE YOMSATS  , ONLY : TOVSCVX, TOVSCVX5
USE YOMANCS  , ONLY : RMDI
USE TRAJECTORY_MOD, ONLY: GET_TRAJ_SPEC
USE YOMCVA   , ONLY : CVA_DATA
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

IMPLICIT NONE
INTEGER(KIND=JPIM) :: ISTEP0
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!===================================
#include "abor1.intfb.h"
!===================================

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ADDFGS',0,ZHOOK_HANDLE)

CALL GSTATS(15,0)
ISTEP0=0
CALL GET_TRAJ_SPEC(SPA5,ISTEP0)
CALL GSTATS(15,1)

SPA3%SP3D(:,:,:) = SPA3%SP3D(:,:,:) + SPA5%SP3D(:,:,:)
IF (YRMP%NPSP==1) THEN
  SPA3%SP2D(:,1:YRDIMF%NFD2D) = SPA3%SP2D(:,1:YRDIMF%NFD2D) + SPA5%SP2D(:,1:YRDIMF%NFD2D)
ENDIF

! If Jb fields are spectral but model state is in grid point space
! Get initial time grid point trajectory and add to delta values
IF (YRDIMF%NS3D/=CVA_DATA%NVA3D) CALL ABOR1 ('NS3D/=CVA_DATA%NVA3D NOT YET CODED')
!!IF (YRDIMF%NS3D<CVA_DATA%NVA3D .AND. (YQ%LGP.AND.YQ%LSPJB).OR.(YO3%LGP.AND.YO3%LSPJB)) THEN
!!  ALLOCATE (ZGMV5(NPROMA,NFLEVG,YT5%NDIM,NGPBLKS))
!!  ALLOCATE (ZGMV5S(NPROMA,YT5%NDIMS,NGPBLKS))
!!  ALLOCATE (ZGFL5(NPROMA,NFLEVG,YGFL%NDIM5,NGPBLKS))
!!  ISTEP0=0
!!  CALL GET_TRAJ_GRID(ZGMV5,ZGMV5S,ZGFL5,KSTEP=ISTEP0)
!!  GFL(:,:,YQ%MP,:)=GFL(:,:,YQ%MP,:)+ZGFL5(:,:,YQ%MP,:)
!!  IF (YO3%LGP) GFL(:,:,YO3%MP,:)=GFL(:,:,YO3%MP,:)+ZGFL5(:,:,YO3%MP,:)
!!  DEALLOCATE(ZGMV5)
!!  DEALLOCATE(ZGMV5S)
!!  DEALLOCATE(ZGFL5)
!!ENDIF

!     1D FIELDS (MEAN WIND)
IF (LELAM) THEN
  SPA3%SP1D(:,:) = SPA3%SP1D(:,:) + SPA5%SP1D(:,:)
ENDIF

!     TOVS CONTROL VARIABLE
IF (LTOVSCV) THEN
  WHERE (TOVSCVX5(:,:) /= RMDI) TOVSCVX(:,:)=TOVSCVX(:,:)+TOVSCVX5(:,:)
ENDIF

IF (LHOOK) CALL DR_HOOK('ADDFGS',1,ZHOOK_HANDLE)
END SUBROUTINE ADDFGS
