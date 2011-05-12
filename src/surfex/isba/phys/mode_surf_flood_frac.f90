!##########################
MODULE MODE_SURF_FLOOD_FRAC
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!##########################
!
!!****  *MODE_SURF_FLOOD_FRAC* -  module for routines to compute flood fraction
!!                               for surface schemes
!!
!!    PURPOSE
!!    -------
!    
!      The purpose of this routine is to store here all routines to compute
!     flood fractions for the ISBA scheme.
!
!!
!!**  IMPLICIT ARGUMENTS
!!    ------------------
!!       NONE          
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!	B. Decharme       * Meteo France *
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    25/05/08
!--------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
!
!-------------------------------------------------------------------------------
!
CONTAINS
!-------------------------------------------------------------------------------
!
!     ######################################################
      FUNCTION FLOOD_FRAC_GROUND(PPSNG,PFFLOOD) RESULT(PFFG)
!     ######################################################
!
REAL, DIMENSION(:), INTENT(IN)  :: PPSNG   ! Snow fraction over the ground
REAL, DIMENSION(:), INTENT(IN)  :: PFFLOOD ! Effective floodplain fraction
REAL, DIMENSION(SIZE(PPSNG))    :: PFFG    ! Floodplain fraction over the ground
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODE_SURF_FLOOD_FRAC:FLOOD_FRAC_GROUND',0,ZHOOK_HANDLE)
PFFG(:) = PFFLOOD(:)
!
WHERE(PFFLOOD(:)>(1.0-PPSNG(:)))PFFG(:)=1.0-PPSNG(:)
!
IF (LHOOK) CALL DR_HOOK('MODE_SURF_FLOOD_FRAC:FLOOD_FRAC_GROUND',1,ZHOOK_HANDLE)
END FUNCTION FLOOD_FRAC_GROUND
!
!-------------------------------------------------------------------------------
!
!     ##################################################################
      FUNCTION FLOOD_FRAC_VEG(PHFLOOD,PZ0VEG,PPSNV,PFFLOOD) RESULT(PFFV)
!     ##################################################################
!
REAL, DIMENSION(:), INTENT(IN)  :: PHFLOOD ! Floodplains water depth
REAL, DIMENSION(:), INTENT(IN)  :: PZ0VEG  ! Vegetation roughness length for momentum
REAL, DIMENSION(:), INTENT(IN)  :: PPSNV   ! Snow fraction over the vegetation
REAL, DIMENSION(:), INTENT(IN)  :: PFFLOOD ! Effective floodplain fraction
REAL, DIMENSION(SIZE(PZ0VEG))   :: PFFV    ! Floodplain fraction over vegetation
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODE_SURF_FLOOD_FRAC:FLOOD_FRAC_VEG',0,ZHOOK_HANDLE)
PFFV(:) = PHFLOOD(:) / (PHFLOOD(:)+(PZ0VEG(:)/0.13))
PFFV(:) = MIN(PFFV(:),1.0)
PFFV(:) = PFFV(:) * PFFLOOD(:)
!
WHERE(PFFV(:)>(1.0-PPSNV(:)))PFFV(:)=1.0-PPSNV(:)
!
IF (LHOOK) CALL DR_HOOK('MODE_SURF_FLOOD_FRAC:FLOOD_FRAC_VEG',1,ZHOOK_HANDLE)
END FUNCTION FLOOD_FRAC_VEG
!
!-------------------------------------------------------------------------------
!
!     ############################################################
      FUNCTION FLOOD_FRAC_NAT(PVEG,PFFG,PFFV,PFFLOOD) RESULT(PFF)
!     ############################################################
!
REAL, DIMENSION(:), INTENT(IN)  :: PVEG    ! Vegetation cover fraction
REAL, DIMENSION(:), INTENT(IN)  :: PFFG    ! Floodplain fraction over the ground
REAL, DIMENSION(:), INTENT(IN)  :: PFFV    ! Floodplain fraction over vegetation
REAL, DIMENSION(:), INTENT(IN)  :: PFFLOOD ! Effective floodplain fraction
REAL, DIMENSION(SIZE(PVEG))     :: PFF     ! Floodplain fraction at the surface
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODE_SURF_FLOOD_FRAC:FLOOD_FRAC_NAT',0,ZHOOK_HANDLE)
PFF(:) = PVEG(:)*PFFV(:) + (1-PVEG(:))*PFFG(:)
!
PFF(:) = MIN(PFF(:),PFFLOOD(:))
!
IF (LHOOK) CALL DR_HOOK('MODE_SURF_FLOOD_FRAC:FLOOD_FRAC_NAT',1,ZHOOK_HANDLE)
END FUNCTION FLOOD_FRAC_NAT
!
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
!
END MODULE MODE_SURF_FLOOD_FRAC
