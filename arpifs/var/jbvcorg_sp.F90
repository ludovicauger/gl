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
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPRTRV
USE YOMMP    , ONLY : NSPEC2V
USE YOMDIM   , ONLY : NFLEVG   ,NFLSUR  ,NSPEC2
USE YOMSP    , ONLY : SPVOR  ,SPDIV  ,SPT  ,SPQ  ,SPO3  ,SPSP, SPGFL
USE YOM_YGFL , ONLY : YGFL      ,YQ       ,YO3


IMPLICIT NONE


CHARACTER (LEN=1),  INTENT(IN) :: CDCONF
INTEGER_M,          INTENT(IN) :: KSCALE

REAL_B :: ZSPVORG(NFLEVG,NSPEC2V), ZSPDIVG(NFLEVG,NSPEC2V)
REAL_B :: ZSPTG(NFLEVG,NSPEC2V),   ZSPGFLG(NFLEVG,NSPEC2V,YGFL%NUMSPFLDS)
REAL_B :: ZSPSP(NSPEC2V)



INTERFACE
#include "trmtos.h"
#include "trstom.h"
END INTERFACE

!     ------------------------------------------------------------------

IF (CDCONF /= 'P' .AND. CDCONF /= 'Q') THEN
  CALL ABOR1 ('JBVCORG_SP CALLED WITH INVALID CDCONF')
ENDIF

IF (NPRTRV > 1) THEN
!  Transpose spectral data to vertical columns
   CALL TRMTOS (SPVOR,SPDIV,SPT,SPGFL,SPSP, &
              & ZSPVORG,ZSPDIVG,ZSPTG,ZSPGFLG,ZSPSP, &
              & 1,.FALSE.)

   CALL APPLY_VCOR (ZSPVORG,ZSPDIVG,ZSPTG,ZSPGFLG(:,:,YQ%MPSP),&
    &ZSPGFLG(:,:,YO3%MPSP),ZSPSP,NSPEC2V)

!  Transpose spectral data back to level structure
   CALL TRSTOM(ZSPVORG,ZSPDIVG,ZSPTG,ZSPGFLG,ZSPSP,&
              &SPVOR,SPDIV,SPT,SPGFL,SPSP,&
              &1,.FALSE.,.FALSE.)

ELSE
   CALL APPLY_VCOR (SPVOR,SPDIV,SPT,SPQ,SPO3,SPSP,NSPEC2)
ENDIF

RETURN

CONTAINS
  SUBROUTINE APPLY_VCOR (PSPVORG,PSPDIVG,PSPTG,PSPQG,PSPO3G,PSPSPG,KSPEND)

  USE YOMWAVELET,ONLY : WAVELET_VCOR_STRUCT,&
                      & VCORVO, VCORTPS, VCORD, VCORQ, VCORO3
 
  IMPLICIT NONE

  INTEGER_M,INTENT(IN) :: KSPEND
  REAL_B,INTENT(INOUT) :: PSPVORG(:,:),PSPDIVG(:,:)
  REAL_B,INTENT(INOUT) :: PSPTG(:,:),PSPQG(:,:),PSPO3G(:,:),PSPSPG(:)

  INTEGER_M :: JNM
  REAL_B :: ZSPG(NFLEVG), ZSPGTPS(NFLEVG+1), ZSPTPS(NFLEVG+1)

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

  RETURN
  END SUBROUTINE APPLY_VCOR
END SUBROUTINE JBVCORG_SP
