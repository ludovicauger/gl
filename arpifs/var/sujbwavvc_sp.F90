SUBROUTINE SUJBWAVVC_SP (KSCALE)

!      SUJBWAVVC_SP - Calculate vertical correlations for wavelet Jb
!                     for the largest scales. These scales have no
!                     geographical variation, so the matrices can be
!                     computed in spectral space.

!     Arguments :
!     -----------
!     Input:   KSCALE - wavelet scale

!     Implicit Output: VCORVO, etc. vertical correlation structures

!     Author:  M. Fisher  *ECMWF* (based on JBVCORGVC)
!     -------

!     Modifications:
!     --------------
!     ORIGINAL   2001-05-02.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0    , ONLY : NPROC
USE YOMDIM    , ONLY : NFLEVG   ,NFPASS   ,LSPO3  ,NSPEC2G  ,NS3D  , &
                     & NS2D     ,NSMAX
USE YOMDIMO   , ONLY : NOBTOVG
USE YOMCVA    , ONLY : NVATOVV
USE YOMJG     , ONLY : LNOQ
USE YOMSP     , ONLY : SPA3     ,SPA2
USE YOMVAR    , ONLY : LTOVSCV
USE YOMLAP,     ONLY : NSPINDXG
USE YOMWAVELET, ONLY : WAVELET_VCOR_STRUCT, N_WAVELET_CUTOFFS, &
                     & N_WAVELET_SCALES, &
                     & VCORVO, VCORTPS, VCORD, VCORQ, VCORO3
USE MPL_MODULE


IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KSCALE

REAL_B :: ZGSPA3(NFLEVG,NSPEC2G,NS3D), ZGSPA2(NSPEC2G,NS2D), &
          ZTPS0(NFLEVG+1,NSPEC2G)

REAL_B, ALLOCATABLE :: ZGTOVSCV(:,:)

!     ------------------------------------------------------------------

!    Gather global versions of the spectral arrays

IF(LTOVSCV) THEN
  ALLOCATE(ZGTOVSCV(NOBTOVG,NVATOVV))
ELSE
  ALLOCATE(ZGTOVSCV(0,0))
ENDIF

IF (NPROC > 1) THEN
  CALL GATHERSPA (ZGSPA3,ZGSPA2,ZGTOVSCV)
ELSE
  ZGSPA3(:,:,:) = SPA3(:,:,:)
  ZGSPA2(:,:)   = SPA2(:,:)
ENDIF

DEALLOCATE (ZGTOVSCV)

!                   Vorticity

CALL UPDM (ZGSPA3(:,:,1),NFLEVG,VCORVO(KSCALE))

!                 Divergence

CALL UPDM (ZGSPA3(:,:,2),NFLEVG,VCORD(KSCALE))

!                 Unbalanced Mass

ZTPS0(1:NFLEVG,:) = ZGSPA3(:,:,3)
ZTPS0(NFLEVG+1,:) = ZGSPA2(  :,1)

CALL UPDM (ZTPS0,NFLEVG+1,VCORTPS(KSCALE))

!                 Specific humidity

IF (.NOT.LNOQ) THEN
  CALL UPDM (ZGSPA3(:,:,4),NFLEVG,VCORQ(KSCALE))
ENDIF

!                 Ozone

IF (LSPO3) THEN
  CALL UPDM (ZGSPA3(:,:,5),NFLEVG,VCORO3(KSCALE))
ENDIF

!                 Passive Tracer

RETURN

CONTAINS
SUBROUTINE UPDM (PSPBUF,KNLEVG,PVC)

IMPLICIT NONE

REAL_B, DIMENSION(:,:), INTENT(IN) :: PSPBUF
INTEGER_M, INTENT(IN) :: KNLEVG

TYPE (WAVELET_VCOR_STRUCT), INTENT(INOUT) :: PVC

INTEGER_M :: JI,JJ,JM,JN,JMAT,INM,INPM1,INPP1
REAL_B    :: ZMET

IF (KSCALE == 1) THEN
  INPM1=NSMAX
ELSE
  INPM1=N_WAVELET_CUTOFFS(KSCALE-1)
ENDIF

IF (KSCALE >= N_WAVELET_SCALES) THEN
  INPP1=-1
ELSE
  INPP1=N_WAVELET_CUTOFFS(KSCALE+1)
ENDIF

DO JMAT=1,PVC%NPTOT
  PVC%NSAMPS(JMAT)=PVC%NSAMPS(JMAT)+1
  PVC%MATS(:,:,JMAT) =  PVC%MATS(:,:,JMAT)            &
                    &  *( REAL(PVC%NSAMPS(JMAT)-1,JPRB) &
                    &    /REAL(PVC%NSAMPS(JMAT)  ,JPRB))
    
  INM=0
  DO JN=0,INPP1
    INM = INM + 2*JN+1
  ENDDO

  DO JN=INPP1+1,INPM1
    DO JM=-JN,JN
      INM=INM+1
      ZMET = 1.0 + REAL(MIN(1,ABS(JM)),JPRB)

      DO JJ=1,KNLEVG
        DO JI=1,KNLEVG
          PVC%MATS(JI,JJ,JMAT) = PVC%MATS(JI,JJ,JMAT)                 &
           & + ZMET*PSPBUF(JI,NSPINDXG(INM))*PSPBUF(JJ,NSPINDXG(INM)) &
           &       /REAL(PVC%NSAMPS(JMAT),JPRB)
        ENDDO
      ENDDO
    ENDDO
  ENDDO
ENDDO

RETURN
END SUBROUTINE UPDM

END SUBROUTINE SUJBWAVVC_SP
