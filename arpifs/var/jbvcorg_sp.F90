SUBROUTINE JBVCORG_SP (CDCONF,KSCALE)

!      JBVCORG_SP - Apply vertical correlations for wavelet Jb for
!                   the largest scales. These scales have only one
!                   matrix, so the corrlations can be applied in
!                   spectral space.

!     Arguments :
!     -----------
!     Input:
!       CDCONF - configuration 'P'=> *(V**(1/2)), 'Q' =>*(V**(-1/2))
!       KSCALE - wavelet scale

!     Author:  M. Fisher  *ECMWF* (based on JGVCORG, JGVCOR and JGCOR)
!     -------

!     Modifications:
!     --------------
!     ORIGINAL 98-06-02.
!     M.Hamrud 03-08-01 GFL introduction
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!        M.Fisher      Generalize Jb for GEMS
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCT0   , ONLY : NPRTRV
USE YOMMP    , ONLY : NSPEC2V
USE YOMDIM   , ONLY : NFLEVG   ,NSPEC2
USE YOMSPJB  , ONLY : SPA3JB, SPA2JB
USE YOMCVA   , ONLY : NVA3D, NVA2D

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSCALE

REAL(KIND=JPRB), ALLOCATABLE :: ZSP3DG(:,:,:), ZSP2DG(:,:)
LOGICAL :: LLSELECT3D(NVA3D), LLSELECT2D(NVA2D)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "trmtos.intfb.h"
#include "trstom.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('JBVCORG_SP',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

IF (CDCONF /= 'P' .AND. CDCONF /= 'Q') THEN
  CALL ABOR1 ('JBVCORG_SP CALLED WITH INVALID CDCONF')
ENDIF

IF (NPRTRV > 1) THEN
!  Transpose spectral data to vertical columns

  ALLOCATE (ZSP3DG(NFLEVG,NSPEC2V,NVA3D))
  ALLOCATE (ZSP2DG(NSPEC2V,NVA2D))

  LLSELECT3D(:)=.TRUE.
  LLSELECT2D(:)=.TRUE.
  CALL TRMTOS (PSPSEL3D=SPA3JB,PSPSEL2D=SPA2JB,   &
             & PSPSEL3DG=ZSP3DG,PSPSEL2DG=ZSP2DG, &
             & LDSELECT3D=LLSELECT3D,LDSELECT2D=LLSELECT2D)

  CALL APPLY_VCOR (ZSP3DG,ZSP2DG,NSPEC2V)

!  Transpose spectral data back to level structure
  CALL TRSTOM (PSPSEL3DG=ZSP3DG,PSPSEL2DG=ZSP2DG, &
             & PSPSEL3D=SPA3JB,PSPSEL2D=SPA2JB,   &
             & LDSELECT3D=LLSELECT3D,LDSELECT2D=LLSELECT2D)

  DEALLOCATE (ZSP3DG)
  DEALLOCATE (ZSP2DG)

ELSE

  CALL APPLY_VCOR (SPA3JB,SPA2JB,NSPEC2)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('JBVCORG_SP',1,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

CONTAINS
SUBROUTINE APPLY_VCOR (PSP3DG,PSP2DG,KSPEND)

USE YOMGRB   , ONLY : NGRBT, NGRBLNSP
USE YOMJG    , ONLY : N_SPJB_VARS, SPJB_VARS_INFO
USE YOMWAVELET,ONLY : WAVELET_VCORS
 
IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KSPEND
REAL(KIND=JPRB),INTENT(INOUT) :: PSP3DG(:,:,:),PSP2DG(:,:)

INTEGER(KIND=JPIM) :: JNM, JFIELD, IPTJB, ISP
REAL(KIND=JPRB) :: ZSPG(NFLEVG), ZSPGTPS(NFLEVG+1), ZSPTPS(NFLEVG+1)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('JBVCORG_SP:APPLY_VCOR',0,ZHOOK_HANDLE)


ISP=HUGE(ISP)
DO JFIELD=1,N_SPJB_VARS
  IF (SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBLNSP) THEN
    ISP = SPJB_VARS_INFO(JFIELD)%IPTJB
  ENDIF
ENDDO

DO JFIELD=1,N_SPJB_VARS
  IPTJB=SPJB_VARS_INFO(JFIELD)%IPTJB

  IF (SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
    IF (SPJB_VARS_INFO(JFIELD)%IGRIBCODE/=NGRBLNSP) THEN
      DO JNM=1,KSPEND
        IF (CDCONF=='P') THEN
          PSP2DG(JNM,IPTJB) = WAVELET_VCORS(KSCALE,JFIELD)%MATS(1,1,1) &
                           & *PSP2DG(JNM,IPTJB)
        ELSE
          PSP2DG(JNM,IPTJB) = WAVELET_VCORS(KSCALE,JFIELD)%MATINVS(1,1,1) &
                           & *PSP2DG(JNM,IPTJB)
        ENDIF
      ENDDO
    ENDIF
  ELSE
    IF (SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBT) THEN
      IF (ISP==HUGE(ISP)) THEN
        CALL ABOR1 ('T IS IN Jb, BUT LNSP IS MISSING')
      ENDIF

      DO JNM=1,KSPEND
        ZSPTPS(1:NFLEVG) = PSP3DG(:,JNM,IPTJB)
        ZSPTPS(NFLEVG+1) = PSP2DG(JNM,ISP)

        IF (CDCONF=='P') THEN
          CALL MXVA (WAVELET_VCORS(KSCALE,JFIELD)%MATS,NFLEVG+1,1, &
                   & ZSPTPS,1,ZSPGTPS,1,NFLEVG+1,NFLEVG+1)  
        ELSE
          CALL MXVA (WAVELET_VCORS(KSCALE,JFIELD)%MATINVS,NFLEVG+1,1, &
                   & ZSPTPS,1,ZSPGTPS,1,NFLEVG+1,NFLEVG+1)  
        ENDIF

        PSP3DG(:,JNM,IPTJB) = ZSPGTPS(1:NFLEVG)
        PSP2DG(JNM,ISP)     = ZSPGTPS(NFLEVG+1)
      ENDDO
    ELSE
      DO JNM=1,KSPEND
        IF (CDCONF=='P') THEN
          CALL MXVA (WAVELET_VCORS(KSCALE,JFIELD)%MATS(1,1,1),NFLEVG,1, &
                   & PSP3DG(1,JNM,IPTJB),1,ZSPG(1),1,NFLEVG,NFLEVG)  
        ELSE
          CALL MXVA (WAVELET_VCORS(KSCALE,JFIELD)%MATINVS(1,1,1),NFLEVG,1, &
                   & PSP3DG(1,JNM,IPTJB),1,ZSPG(1),1,NFLEVG,NFLEVG)  
        ENDIF
        PSP3DG(:,JNM,IPTJB) = ZSPG(:)
      ENDDO
    ENDIF
  ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK('JBVCORG_SP:APPLY_VCOR',1,ZHOOK_HANDLE)
END SUBROUTINE APPLY_VCOR

!     ------------------------------------------------------------------
END SUBROUTINE JBVCORG_SP
