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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0    , ONLY : NPROC
USE YOMDIM    , ONLY : NFLEVG   ,NSPEC2G  ,NS3D  , &
 & NS2D     ,NSMAX  
USE YOMDIMO   , ONLY : NOBTOVG
USE YOMCVA    , ONLY : NVATOVV
USE YOMSP     , ONLY : SPA3     ,SPA2
USE YOMVAR    , ONLY : LTOVSCV
USE YOMLAP,     ONLY : NSPINDXG
USE YOMWAVELET, ONLY : WAVELET_VCOR_STRUCT, N_WAVELET_CUTOFFS, &
 & N_WAVELET_SCALES, &
 & VCORVO, VCORTPS, VCORD, VCORQ, VCORO3  
USE MPL_MODULE
USE YOM_YGFL , ONLY : YQ,YO3

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSCALE 
REAL(KIND=JPRB) :: ZGSPA3(NFLEVG,NSPEC2G,NS3D), ZGSPA2(NSPEC2G,NS2D), &
 & ZTPS0(NFLEVG+1,NSPEC2G)  

REAL(KIND=JPRB), ALLOCATABLE :: ZGTOVSCV(:,:)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "gatherspa.intfb.h"

!     ------------------------------------------------------------------

!    Gather global versions of the spectral arrays

IF (LHOOK) CALL DR_HOOK('SUJBWAVVC_SP',0,ZHOOK_HANDLE)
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

IF (YQ%LSP) THEN
  CALL UPDM (ZGSPA3(:,:,4),NFLEVG,VCORQ(KSCALE))
ENDIF

!                 Ozone

IF (YO3%LSP) THEN
  CALL UPDM (ZGSPA3(:,:,5),NFLEVG,VCORO3(KSCALE))
ENDIF

!                 Passive Tracer

IF (LHOOK) CALL DR_HOOK('SUJBWAVVC_SP',1,ZHOOK_HANDLE)

CONTAINS
SUBROUTINE UPDM (PSPBUF,KNLEVG,YD_PVC)

IMPLICIT NONE

REAL(KIND=JPRB), DIMENSION(:,:), INTENT(IN) :: PSPBUF
INTEGER(KIND=JPIM), INTENT(IN) :: KNLEVG

TYPE (WAVELET_VCOR_STRUCT), INTENT(INOUT) :: YD_PVC

INTEGER(KIND=JPIM) :: JI,JJ,JM,JN,JMAT,INM,INPM1,INPP1
REAL(KIND=JPRB)    :: ZMET
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('UPDM',0,ZHOOK_HANDLE)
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

DO JMAT=1,YD_PVC%NPTOT
  YD_PVC%NSAMPS(JMAT)=YD_PVC%NSAMPS(JMAT)+1
  YD_PVC%MATS(:,:,JMAT) =  YD_PVC%MATS(:,:,JMAT)            &
   & *( REAL(YD_PVC%NSAMPS(JMAT)-1,JPRB) &
   & /REAL(YD_PVC%NSAMPS(JMAT)  ,JPRB))  
    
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
          YD_PVC%MATS(JI,JJ,JMAT) = YD_PVC%MATS(JI,JJ,JMAT)                 &
           & + ZMET*PSPBUF(JI,NSPINDXG(INM))*PSPBUF(JJ,NSPINDXG(INM)) &
           & /REAL(YD_PVC%NSAMPS(JMAT),JPRB)  
        ENDDO
      ENDDO
    ENDDO
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('UPDM',1,ZHOOK_HANDLE)
END SUBROUTINE UPDM

END SUBROUTINE SUJBWAVVC_SP
