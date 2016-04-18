SUBROUTINE ESPIAU(YDMP,YDSP)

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
! O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
! -------------
! End Modifications
! -----------------------------------------------------------------------------
USE YOMMP    , ONLY : TMP
USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMMP0   , ONLY : MYSETB
USE YOMSP     , ONLY : SPA3
USE YOMCT0    , ONLY : LELAM
USE YOM_YGFL , ONLY : YGFL
USE YOMSPIAU   , ONLY : SPIAUVOR,SPIAUDIV,SPIAUT,SPIAUQ,SPIAUSP,SPIAUU,&
& SPIAUV
USE SPECTRAL_FIELDS_DATA, ONLY: SPECTRAL_FIELD
 
IMPLICIT NONE

TYPE(TMP)  , INTENT(INOUT) :: YDMP
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSP
REAL(KIND=JPRB) :: ZHOOK_HANDLE


!     ------------------------------------------------------------------

!*    1.    ADD IAU increment to SPAx.
!           ------------------

IF (LHOOK) CALL DR_HOOK('ESPIAU',0,ZHOOK_HANDLE)
ASSOCIATE( &
 & NPSP=>YDMP%NPSP, NBSETSP=>YDMP%NBSETSP)
SPA3%VOR(:,:) = SPA3%VOR(:,:) + SPIAUVOR(:,:)
SPA3%DIV(:,:) = SPA3%DIV(:,:) + SPIAUDIV(:,:)
SPA3%T(:,:)   = SPA3%T(:,:)   + SPIAUT(:,:)

IF (YGFL%YQ%LSP) THEN
  SPA3%Q(:,:)   = SPA3%Q(:,:)   + SPIAUQ(:,:)
ENDIF

IF(NPSP == 1) THEN
  IF (MYSETB  ==  NBSETSP) THEN
      SPA3%SP(:) = SPA3%SP(:) + SPIAUSP(:)
  ENDIF
ENDIF

IF (LELAM) THEN
      SPA3%UB(:) = SPA3%UB(:) + SPIAUU(:)
      SPA3%VB(:) = SPA3%VB(:) + SPIAUV(:)
ENDIF


!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ESPIAU',1,ZHOOK_HANDLE)
END SUBROUTINE ESPIAU
