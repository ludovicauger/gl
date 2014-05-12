SUBROUTINE ESPIAU

! ESPIAU - IAU for purely spectral fields.

! Purpose
! -------

! Interface
! ---------
! ---------

! Method
! ------

! Reference
! ---------
!   ECMWF Research Department documentation of the IFS

! Author
! ------
!   P. Brousseau (CNRM/GMAP).
!   February 2014

! Modifications
! -------------
! End Modifications
! -----------------------------------------------------------------------------
USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMMP     , ONLY : YRMP
USE YOMMP0   , ONLY : MYSETB
USE YOMSP     , ONLY : SPVOR,SPDIV,SPT,SPQ,SPSP,SPUB,SPVB
USE YOMCT0    , ONLY : LELAM, LSPRT
USE YOMGFL   , ONLY : GFL
USE YOM_YGFL , ONLY : YGFL ,YQ
USE YOMSPIAU   , ONLY : SPIAUVOR,SPIAUDIV,SPIAUT,SPIAUQ,SPIAUSP,SPIAUU, &
& SPIAUV
 
IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE
ASSOCIATE(NPSP=>YRMP%NPSP, &
 &  NBSETSP=>YRMP%NBSETSP)


!     ------------------------------------------------------------------

!*    1.    ADD IAU increment to SPAx.
!           ------------------

IF (LHOOK) CALL DR_HOOK('ESPIAU',0,ZHOOK_HANDLE)
SPVOR(:,:) = SPVOR(:,:) + SPIAUVOR(:,:)
SPDIV(:,:) = SPDIV(:,:) + SPIAUDIV(:,:)
SPT(:,:)   = SPT(:,:)   + SPIAUT(:,:)

IF (YQ%LSP) THEN
  SPQ(:,:)   = SPQ(:,:)   + SPIAUQ(:,:)
ENDIF

IF(NPSP == 1) THEN
  IF (MYSETB  ==  NBSETSP) THEN
      SPSP(:) = SPSP(:) + SPIAUSP(:)
  ENDIF
ENDIF

IF (LELAM) THEN
      SPUB(:) = SPUB(:) + SPIAUU(:)
      SPVB(:) = SPVB(:) + SPIAUV(:)
ENDIF


!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ESPIAU',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE ESPIAU
