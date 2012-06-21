SUBROUTINE ETRANSINV_FP(PGP)

!**** *ETRANSINV_FP * - Inverse transforms for model

!     Purpose.  Perform inverse transform (spectral to gridpoint)
!     --------

!**   Interface.  CALL TRANSINV_FP(...)
!     ---------- 

!     Explicit arguments : 
!     --------------------
!        PGP    - gridpoint fields

!        Called by TRANSINVH


!     Externals.
!     ----------
!     INV_TRANS - inverse transform (TRANS library)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*


!     Modifications.
!     --------------
!        Original : 00-10-25
!    R. El Khatib : 01-03-28 optimisation
!    R. El Khatib : 03-04-17 Fullpos improvments
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSPEC2   ,NPROMA
USE YOMFPDIM , ONLY : NFPISCA  ,NFPIVEC  ,NFPISCAG ,NFPIVECG

IMPLICIT NONE

REAL_B :: PGP(:,:,:)

! === END OF INTERFACE BLOCK ===

REAL_B :: ZSPSCA(NFPISCA,NSPEC2)
REAL_B :: ZSPVOR(NFPIVEC,NSPEC2), ZSPDIV(NFPIVEC,NSPEC2)
REAL_B :: ZMEANU(NFPIVEC), ZMEANV(NFPIVEC)

INTEGER_M :: IVSETSC(NFPISCAG), IVSETVD(NFPIVECG)

INTERFACE
#include "einv_trans.h"
#include "fptsa_inv.h"
END INTERFACE

!     ------------------------------------------------------------------

!    1. Setups

CALL SUFPVSET_INV(IVSETSC,IVSETVD)

!    2. Transfer from the post-processing spectral arrays

CALL FPTSA_INV(PSCA=ZSPSCA(:,:),PVOR=ZSPVOR(:,:),PDIV=ZSPDIV(:,:), &
 & PUMEAN=ZMEANU(:),PVMEAN=ZMEANV(:))

!    4. Spectral transforms

IF (NFPISCAG > 0 .AND. NFPIVECG > 0) THEN
  CALL EINV_TRANS(PSPVOR=ZSPVOR(:,:),PSPDIV=ZSPDIV(:,:),PSPSCALAR=ZSPSCA(:,:),&
   &KPROMA=NPROMA,KVSETUV=IVSETVD(:),KVSETSC=IVSETSC(:),PGP=PGP(:,:,:),&
   &PMEANU=ZMEANU(:),PMEANV=ZMEANV(:))
ELSEIF (NFPIVECG > 0 .AND. NFPISCAG == 0) THEN
  CALL EINV_TRANS(PSPVOR=ZSPVOR(:,:),PSPDIV=ZSPDIV(:,:),KPROMA=NPROMA,&
   &KVSETUV=IVSETVD(:),PGP=PGP(:,:,:),PMEANU=ZMEANU(:),PMEANV=ZMEANV(:))
ELSEIF (NFPISCAG > 0 .AND. NFPIVECG == 0) THEN
  CALL EINV_TRANS(PSPSCALAR=ZSPSCA(:,:),KPROMA=NPROMA,KVSETSC=IVSETSC(:),&
   &PGP=PGP(:,:,:))
ENDIF

!     ------------------------------------------------------------------

RETURN

END SUBROUTINE ETRANSINV_FP
