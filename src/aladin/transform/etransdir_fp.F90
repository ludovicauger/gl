SUBROUTINE ETRANSDIR_FP(PGP)

!**** *ETRANSDIR_FP * - Direct transforms for Full-Pos

!     Purpose.  Perform direct transform (gridpoint to spectral)
!     --------

!**   Interface.  CALL TRANSDIR_FP(...)
!     ---------- 

!     Explicit arguments : 
!     --------------------
!        PGP    - gridpoint fields

!        Called by TRANSDIRH

!     Externals.
!     ----------
!     DIR_TRANS - inverse transform (TRANS library)

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 00-10-25
!    R. El Khatib : 01-03-28 More appropriate ordering
!    R. El Khatib : 03-04-17 Fullpos improvments
!    Y. Seity     : 03-09-29 Phasing for AL27 (add call Gstats)
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        O.Spaniel     Oct-2004 CY29 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NSPEC2   ,NPROMA
USE YOMFPDIM , ONLY : NFPSCA   ,NFPVEC   ,NFPSCAG  ,NFPVECG

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB),INTENT(IN) :: PGP(:,:,:)

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZSPSCA(NFPSCA,NSPEC2), ZSPVOR(NFPVEC,NSPEC2), ZSPDIV(NFPVEC,NSPEC2)
REAL(KIND=JPRB) :: ZMEANU(NFPVEC), ZMEANV(NFPVEC)

INTEGER(KIND=JPIM) :: IVSETSC(NFPSCAG), IVSETVD(NFPVECG)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

INTERFACE
#include "edir_trans.h"
END INTERFACE

!     ------------------------------------------------------------------

#include "fptsa_dir.intfb.h"
#include "sufpvset_dir.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ETRANSDIR_FP',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!    1. Setups

CALL SUFPVSET_DIR(IVSETSC,IVSETVD)

!    2. Spectral transforms

IF (NFPSCAG > 0 .AND. NFPVECG > 0) THEN
  CALL EDIR_TRANS(PSPVOR=ZSPVOR(:,:),PSPDIV=ZSPDIV(:,:),PSPSCALAR=ZSPSCA(:,:),&
   & KPROMA=NPROMA,KVSETUV=IVSETVD(:),KVSETSC=IVSETSC(:),PGP=PGP(:,:,:),&
   & PMEANU=ZMEANU(:),PMEANV=ZMEANV(:))  
ELSEIF (NFPSCAG > 0 ) THEN
  CALL EDIR_TRANS(PSPSCALAR=ZSPSCA(:,:),KPROMA=NPROMA,KVSETSC=IVSETSC(:),&
   & PGP=PGP(:,:,:))  
ELSEIF (NFPVECG > 0) THEN
  CALL EDIR_TRANS(PSPVOR=ZSPVOR(:,:),PSPDIV=ZSPDIV(:,:),KPROMA=NPROMA,&
   & KVSETUV=IVSETVD(:),PGP=PGP(:,:,:),PMEANU=ZMEANU(:),PMEANV=ZMEANV(:))  
ENDIF

!    3. Transfer to the post-processing spectral arrays

CALL GSTATS(1960,0)
CALL FPTSA_DIR(PSCA=ZSPSCA(:,:),PVOR=ZSPVOR(:,:),PDIV=ZSPDIV(:,:), &
 & PUMEAN=ZMEANU(:),PVMEAN=ZMEANV(:))  
CALL GSTATS(1960,1)
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ETRANSDIR_FP',1,ZHOOK_HANDLE)
END SUBROUTINE ETRANSDIR_FP
