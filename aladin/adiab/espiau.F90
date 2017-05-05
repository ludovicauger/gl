SUBROUTINE ESPIAU(YDMP,YGFL,YDSP)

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
USE YOMCT0    , ONLY : LELAM
USE YOM_YGFL , ONLY : TYPE_GFLD
USE YOMSPIAU   , ONLY : SPIAUVOR,SPIAUDIV,SPIAUT,SPIAUQ,SPIAUSP,SPIAUU,&
& SPIAUV
USE SPECTRAL_FIELDS_DATA, ONLY: SPECTRAL_FIELD
 
IMPLICIT NONE

TYPE(TMP)  , INTENT(INOUT) :: YDMP
TYPE(TYPE_GFLD),INTENT(INOUT):: YGFL
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSP
REAL(KIND=JPRB) :: ZHOOK_HANDLE


!     ------------------------------------------------------------------

!*    1.    ADD IAU increment to SPAx.
!           ------------------

IF (LHOOK) CALL DR_HOOK('ESPIAU',0,ZHOOK_HANDLE)
ASSOCIATE( &
 & NPSP=>YDMP%NPSP, NBSETSP=>YDMP%NBSETSP)
YDSP%VOR(:,:) = YDSP%VOR(:,:) + SPIAUVOR(:,:)
YDSP%DIV(:,:) = YDSP%DIV(:,:) + SPIAUDIV(:,:)
YDSP%T(:,:)   = YDSP%T(:,:)   + SPIAUT(:,:)

IF (YGFL%YQ%LSP) THEN
  YDSP%Q(:,:)   = YDSP%Q(:,:)   + SPIAUQ(:,:)
ENDIF

IF(NPSP == 1) THEN
  IF (MYSETB  ==  NBSETSP) THEN
      YDSP%SP(:) = YDSP%SP(:) + SPIAUSP(:)
  ENDIF
ENDIF

IF (LELAM) THEN
      YDSP%UB(:) = YDSP%UB(:) + SPIAUU(:)
      YDSP%VB(:) = YDSP%VB(:) + SPIAUV(:)
ENDIF


!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ESPIAU',1,ZHOOK_HANDLE)
END SUBROUTINE ESPIAU
