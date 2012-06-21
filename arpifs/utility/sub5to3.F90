SUBROUTINE SUB5TO3

!**** *SUB5TO3* - ROUTINE TO SUBSTRACT SP5 TO SPA3 SPECTRAL ARRAYS

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!        *CALL* *SUB5TO3*

!        IMPLICIT ARGUMENTS :  SP5Ax and SPAx
!        --------------------

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        F. Rabier  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 96-10-10
!        E. Holm  : 97-12-01 Ozone included
!        C. Fischer:00-06-20 add mean wind for LAM


USE PARKIND1 , ONLY : JPIM ,   JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFD2D
USE YOMMP    , ONLY : NPSP
USE YOMSP    , ONLY : SPA1     ,SP5A1    ,SPA2     ,SP5A2    ,&
            &SPDIV    ,SPVOR   ,SP5VOR   ,SP5DIV  ,SPT      ,SPQ      ,&
            &SPO3     ,SP5T    ,SP5Q     ,SP5O3
USE YOMCT0   , ONLY : LELAM
USE YOM_YGFL , ONLY : YQ       ,YO3


IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*    1.    SUB SP5Ax to SPAx.
!           ------------------

IF (LHOOK) CALL DR_HOOK('SUB5TO3',0,ZHOOK_HANDLE)

SPVOR(:,:) = SPVOR(:,:) - SP5VOR(:,:)
SPDIV(:,:) = SPDIV(:,:) - SP5DIV(:,:)
SPT(:,:)   = SPT(:,:)   - SP5T(:,:)

IF ( YQ%LSP) THEN
  SPQ(:,:) = SPQ(:,:) - SP5Q(:,:)
ENDIF

IF (YO3%LSP) THEN
  SPO3(:,:)   = SPO3(:,:)   - SP5O3(:,:)
ENDIF

IF(NPSP == 1) THEN
  SPA2(:,1:NFD2D) = SPA2(:,1:NFD2D) - SP5A2(:,1:NFD2D)
ENDIF

IF (LELAM) SPA1(:,:) = SPA1(:,:) - SP5A1(:,:)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUB5TO3',1,ZHOOK_HANDLE)

RETURN
END SUBROUTINE SUB5TO3
