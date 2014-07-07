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
USE YOMSP     , ONLY : SPA3
USE YOMCT0    , ONLY : LELAM
USE YOM_YGFL , ONLY : YGFL
USE YOMSPIAU   , ONLY : SPIAUVOR,SPIAUDIV,SPIAUT,SPIAUQ,SPIAUSP,SPIAUU, &
& SPIAUV
 
IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE


!     ------------------------------------------------------------------

!*    1.    ADD IAU increment to SPAx.
!           ------------------

IF (LHOOK) CALL DR_HOOK('ESPIAU',0,ZHOOK_HANDLE)
ASSOCIATE( &
 & NPSP=>YRMP%NPSP, NBSETSP=>YRMP%NBSETSP)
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
