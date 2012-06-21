SUBROUTINE ADDFGS

!     Purpose
!     -------
!       Add the first guess to model state
!
!     Author
!     ------
!       Y. Tremolet
!
!     Modifications
!     -------------
!       31-Oct-03: Original
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPRB, JPIM
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LELAM
USE YOMDIM   , ONLY : NFD2D
USE YOMMP    , ONLY : NPSP
USE YOMSP    , ONLY : SPA3, SPA2, SP5A3, SP5A2, SPA1, SP5A1
USE YOMVAR   , ONLY : LTOVSCV, LMODERR
USE YOMTVRAD , ONLY : TOVSCVX, TOVSCVX5
USE YOMANCS  , ONLY : RMDI
USE TRAJECTORY, ONLY: get_traj_spec
USE MODEL_ERROR, ONLY: SPMODERR, GPMODERR, SPMODERRFG, GPMODERRFG
USE GRIDPOINT_FIELDS
USE SPECTRAL_FIELDS

IMPLICIT NONE
INTEGER(KIND=JPIM) :: jb,jf,jl,jj,ilen
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ADDFGS',0,ZHOOK_HANDLE)

CALL GSTATS(15,0)
CALL get_traj_spec(SP5A3,SP5A2,SP5A1)
CALL GSTATS(15,1)

SPA3(:,:,:) = SPA3(:,:,:) + SP5A3(:,:,:)
IF (NPSP==1) THEN
  SPA2(:,1:NFD2D) = SPA2(:,1:NFD2D) + SP5A2(:,1:NFD2D)
ENDIF

!     Model error
IF (LMODERR) THEN
  SPMODERR%SP3D(:,:,:) = SPMODERR%SP3D(:,:,:) + SPMODERRFG%SP3D(:,:,:)
  SPMODERR%SP2D(:,:)   = SPMODERR%SP2D(:,:)   + SPMODERRFG%SP2D(:,:)

  DO jb=1,GPMODERR%NGPBLKS
    ilen=MIN(GPMODERR%NPROMA, GPMODERR%NGPTOT-(jb-1)*GPMODERR%NPROMA)
    DO jf=1,GPMODERR%NG3D
      DO jl=1,GPMODERR%NFLEVG
        DO jj=1,ilen
          GPMODERR%GP3D(jj,jl,jf,jb) = GPMODERR  %GP3D(jj,jl,jf,jb) &
                                   & + GPMODERRFG%GP3D(jj,jl,jf,jb)
        ENDDO
      ENDDO
    ENDDO
    DO jf=1,GPMODERR%NG2D
      DO jj=1,ilen
        GPMODERR%GP2D(jj,jf,jb)   = GPMODERR  %GP2D(jj,jf,jb) &
                                & + GPMODERRFG%GP2D(jj,jf,jb)
      ENDDO
    ENDDO
  ENDDO
ENDIF

!     1D FIELDS (MEAN WIND)
IF (LELAM) THEN
  SPA1(:,:) = SPA1(:,:) + SP5A1(:,:)
ENDIF

!     TOVS CONTROL VARIABLE
IF (LTOVSCV) THEN
  WHERE (TOVSCVX5(:,:) /= RMDI) TOVSCVX(:,:)=TOVSCVX(:,:)+TOVSCVX5(:,:)
ENDIF

IF (LHOOK) CALL DR_HOOK('ADDFGS',1,ZHOOK_HANDLE)
END SUBROUTINE ADDFGS
