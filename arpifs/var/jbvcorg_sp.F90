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
!        K. Yessad     08-Feb-2005 NH in ARPEGE
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCT0   , ONLY : NPRTRV
USE YOMMP    , ONLY : NSPEC2V
USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NSPEC2
USE YOMSP    , ONLY : SPVOR  ,SPDIV  ,SPT  ,SPQ  ,SPO3  ,SPSP, SPGFL
USE YOM_YGFL , ONLY : YGFL      ,YQ       ,YO3

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
INTEGER(KIND=JPIM)               :: KSCALE ! Argument NOT used

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZSPVORG(NFLEVG,NSPEC2V), ZSPDIVG(NFLEVG,NSPEC2V)
REAL(KIND=JPRB) :: ZSPTG(NFLEVG,NSPEC2V),   ZSPGFLG(NFLEVG,NSPEC2V,YGFL%NUMSPFLDS)
REAL(KIND=JPRB) :: ZSPSP(NSPEC2V)

REAL(KIND=JPRB) :: ZDUML_SPD(NFLEVL,NSPEC2)
REAL(KIND=JPRB) :: ZDUML_SVD(NFLEVL,NSPEC2)
REAL(KIND=JPRB) :: ZDUML_SVDAUX(NFLEVL,NSPEC2)
REAL(KIND=JPRB) :: ZDUMG_SPD(NFLEVG,NSPEC2V)
REAL(KIND=JPRB) :: ZDUMG_SVD(NFLEVG,NSPEC2V)
REAL(KIND=JPRB) :: ZDUMG_SVDAUX(NFLEVG,NSPEC2V)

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
  CALL TRMTOS(&
   & SPVOR,SPDIV,SPT,ZDUML_SPD,ZDUML_SVD,ZDUML_SVDAUX,SPGFL,SPSP, &
   & ZSPVORG,ZSPDIVG,ZSPTG,ZDUMG_SPD,ZDUMG_SVD,ZDUMG_SVDAUX,ZSPGFLG,ZSPSP, &
   & 1,.FALSE.)  

  CALL APPLY_VCOR (ZSPVORG,ZSPDIVG,ZSPTG,ZSPGFLG(:,:,YQ%MPSP),&
   & ZSPGFLG(:,:,YO3%MPSP),ZSPSP,NSPEC2V)  

!  Transpose spectral data back to level structure
  CALL TRSTOM(&
   & ZSPVORG,ZSPDIVG,ZSPTG,ZDUMG_SPD,ZDUMG_SVD,ZDUMG_SVDAUX,ZSPGFLG,ZSPSP,&
   & SPVOR,SPDIV,SPT,ZDUML_SPD,ZDUML_SVD,ZDUML_SVDAUX,SPGFL,SPSP,&
   & 1,.FALSE.,.FALSE.)  

ELSE
  CALL APPLY_VCOR (SPVOR,SPDIV,SPT,SPQ,SPO3,SPSP,NSPEC2)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('JBVCORG_SP',1,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

CONTAINS
SUBROUTINE APPLY_VCOR (PSPVORG,PSPDIVG,PSPTG,PSPQG,PSPO3G,PSPSPG,KSPEND)

USE YOMWAVELET,ONLY : &
 & VCORVO, VCORTPS, VCORD, VCORQ, VCORO3  
 
IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KSPEND
REAL(KIND=JPRB),INTENT(INOUT) :: PSPVORG(:,:),PSPDIVG(:,:)
REAL(KIND=JPRB),INTENT(INOUT) :: PSPTG(:,:),PSPQG(:,:),PSPO3G(:,:),PSPSPG(:)

INTEGER(KIND=JPIM) :: JNM
REAL(KIND=JPRB) :: ZSPG(NFLEVG), ZSPGTPS(NFLEVG+1), ZSPTPS(NFLEVG+1)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('APPLY_VCOR',0,ZHOOK_HANDLE)

!                           Vorticity

DO JNM=1,KSPEND
  IF (CDCONF=='P') THEN
    CALL MXVA (VCORVO(KSCALE)%MATS(1,1,1),NFLEVG,1,PSPVORG(1,JNM),1, &
     & ZSPG(1),1,NFLEVG,NFLEVG)  
  ELSE
    CALL MXVA (VCORVO(KSCALE)%MATINVS(1,1,1),NFLEVG,1,PSPVORG(1,JNM),1, &
     & ZSPG(1),1,NFLEVG,NFLEVG)  
  ENDIF
  PSPVORG(:,JNM) = ZSPG(:)
ENDDO

!                           Divergence

DO JNM=1,KSPEND
  IF (CDCONF=='P') THEN
    CALL MXVA (VCORD(KSCALE)%MATS,NFLEVG,1,PSPDIVG(1,JNM),1, &
     & ZSPG,1,NFLEVG,NFLEVG)  
  ELSE
    CALL MXVA (VCORD(KSCALE)%MATINVS,NFLEVG,1,PSPDIVG(1,JNM),1, &
     & ZSPG,1,NFLEVG,NFLEVG)  
  ENDIF
  PSPDIVG(:,JNM) = ZSPG(:)
ENDDO

!                           Temperature and lnsp

DO JNM=1,KSPEND
  ZSPTPS(1:NFLEVG) = PSPTG(:,JNM)
  ZSPTPS(NFLEVG+1) = PSPSPG(JNM)
  IF (CDCONF=='P') THEN
    CALL MXVA (VCORTPS(KSCALE)%MATS,NFLEVG+1,1,ZSPTPS,1, &
     & ZSPGTPS,1,NFLEVG+1,NFLEVG+1)  
  ELSE
    CALL MXVA (VCORTPS(KSCALE)%MATINVS,NFLEVG+1,1,ZSPTPS,1, &
     & ZSPGTPS,1,NFLEVG+1,NFLEVG+1)  
  ENDIF
  PSPTG(:,JNM) = ZSPGTPS(1:NFLEVG)
  PSPSPG(JNM)  = ZSPGTPS(NFLEVG+1)
ENDDO

!                           Specific humidity

IF (YQ%LSP) THEN
  DO JNM=1,KSPEND
    IF (CDCONF=='P') THEN
      CALL MXVA (VCORQ(KSCALE)%MATS,NFLEVG,1,PSPQG(1,JNM),1, &
       & ZSPG,1,NFLEVG,NFLEVG)  
    ELSE
      CALL MXVA (VCORQ(KSCALE)%MATINVS,NFLEVG,1,PSPQG(1,JNM),1, &
       & ZSPG,1,NFLEVG,NFLEVG)  
    ENDIF
    PSPQG(:,JNM) = ZSPG(:)
  ENDDO
ENDIF

!                           Ozone

IF (YO3%LSP) THEN
  DO JNM=1,KSPEND
    IF (CDCONF=='P') THEN
      CALL MXVA (VCORO3(KSCALE)%MATS,NFLEVG,1,PSPO3G(1,JNM),1, &
       & ZSPG,1,NFLEVG,NFLEVG)  
    ELSE
      CALL MXVA (VCORO3(KSCALE)%MATINVS,NFLEVG,1,PSPO3G(1,JNM),1, &
       & ZSPG,1,NFLEVG,NFLEVG)  
    ENDIF
    PSPO3G(:,JNM) = ZSPG(:)
  ENDDO
ENDIF

IF (LHOOK) CALL DR_HOOK('APPLY_VCOR',1,ZHOOK_HANDLE)
END SUBROUTINE APPLY_VCOR

!     ------------------------------------------------------------------
END SUBROUTINE JBVCORG_SP
