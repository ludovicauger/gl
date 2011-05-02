!     #######################
      SUBROUTINE PUT_ON_ALL_VEGTYPES(KNI,KLAYER,KPATCH,KVEGTYPE,PFIELD_PATCH,PFIELD_VEGTYPE)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################
!
USE MODI_VEGTYPE_TO_PATCH
!
IMPLICIT NONE
!
!
!* dummy arguments
!  ---------------
!
INTEGER, INTENT(IN) :: KNI      ! number of points
INTEGER, INTENT(IN) :: KLAYER   ! number of layers
INTEGER, INTENT(IN) :: KPATCH   ! number of patch
INTEGER, INTENT(IN) :: KVEGTYPE ! number of vegtypes
REAL, DIMENSION(KNI,KLAYER,KPATCH  ) :: PFIELD_PATCH   ! field for each patch
REAL, DIMENSION(KNI,KLAYER,KVEGTYPE) :: PFIELD_VEGTYPE ! field for each vegtype
!
!
!* local variables
!  ---------------
!
INTEGER :: IPATCH   ! patch   counter
INTEGER :: JVEGTYPE ! vegtype counter
!
!-------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('PUT_ON_ALL_VEGTYPES',0,ZHOOK_HANDLE)
IF (KVEGTYPE==1) THEN
  PFIELD_VEGTYPE(:,:,1) = PFIELD_PATCH(:,:,1)
ELSE
  DO JVEGTYPE=1,KVEGTYPE
    IPATCH = VEGTYPE_TO_PATCH(JVEGTYPE,KPATCH)
    PFIELD_VEGTYPE(:,:,JVEGTYPE) = PFIELD_PATCH(:,:,IPATCH)
  END DO
END IF
!-------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('PUT_ON_ALL_VEGTYPES',1,ZHOOK_HANDLE)
END SUBROUTINE PUT_ON_ALL_VEGTYPES
