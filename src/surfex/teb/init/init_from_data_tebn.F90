!     #########################
      MODULE MODI_INIT_FROM_DATA_TEB_n
!     #########################
INTERFACE
!
      SUBROUTINE INIT_FROM_DATA_TEB_n(PZ0_TOWN,                           &
                                       PALB_ROOF,                          &
                                       PEMIS_ROOF,PHC_ROOF,PTC_ROOF,       &
                                       PD_ROOF,                            &
                                       PALB_ROAD,                          &
                                       PEMIS_ROAD,PHC_ROAD,PTC_ROAD,       &
                                       PD_ROAD,                            &
                                       PALB_WALL,                          &
                                       PEMIS_WALL,PHC_WALL,PTC_WALL,       &
                                       PD_WALL,                            &
                                       PBLD_HEIGHT,                        &
                                       PWALL_O_HOR,PBLD,                   &
                                       PGARDEN, PVEG_ROOF,                 &
                                       PH_TRAFFIC,  PLE_TRAFFIC,           &
                                       PH_INDUSTRY, PLE_INDUSTRY           ) 
!
REAL, DIMENSION(:),   INTENT(OUT), OPTIONAL   :: PZ0_TOWN
REAL, DIMENSION(:),   INTENT(OUT), OPTIONAL   :: PALB_ROOF
REAL, DIMENSION(:),   INTENT(OUT), OPTIONAL   :: PEMIS_ROOF
REAL, DIMENSION(:,:), INTENT(OUT), OPTIONAL   :: PHC_ROOF
REAL, DIMENSION(:,:), INTENT(OUT), OPTIONAL   :: PTC_ROOF
REAL, DIMENSION(:,:), INTENT(OUT), OPTIONAL   :: PD_ROOF
REAL, DIMENSION(:),   INTENT(OUT), OPTIONAL   :: PALB_ROAD
REAL, DIMENSION(:),   INTENT(OUT), OPTIONAL   :: PEMIS_ROAD
REAL, DIMENSION(:,:), INTENT(OUT), OPTIONAL   :: PHC_ROAD
REAL, DIMENSION(:,:), INTENT(OUT), OPTIONAL   :: PTC_ROAD
REAL, DIMENSION(:,:), INTENT(OUT), OPTIONAL   :: PD_ROAD
REAL, DIMENSION(:),   INTENT(OUT), OPTIONAL   :: PALB_WALL
REAL, DIMENSION(:),   INTENT(OUT), OPTIONAL   :: PEMIS_WALL
REAL, DIMENSION(:,:), INTENT(OUT), OPTIONAL   :: PHC_WALL
REAL, DIMENSION(:,:), INTENT(OUT), OPTIONAL   :: PTC_WALL
REAL, DIMENSION(:,:), INTENT(OUT), OPTIONAL   :: PD_WALL
REAL, DIMENSION(:),   INTENT(OUT), OPTIONAL   :: PBLD_HEIGHT
REAL, DIMENSION(:),   INTENT(OUT), OPTIONAL   :: PWALL_O_HOR
REAL, DIMENSION(:),   INTENT(OUT), OPTIONAL   :: PBLD
REAL, DIMENSION(:),   INTENT(OUT), OPTIONAL   :: PGARDEN
REAL, DIMENSION(:),   INTENT(OUT), OPTIONAL   :: PVEG_ROOF
REAL, DIMENSION(:),   INTENT(OUT), OPTIONAL   :: PH_TRAFFIC
REAL, DIMENSION(:),   INTENT(OUT), OPTIONAL   :: PLE_TRAFFIC
REAL, DIMENSION(:),   INTENT(OUT), OPTIONAL   :: PH_INDUSTRY
REAL, DIMENSION(:),   INTENT(OUT), OPTIONAL   :: PLE_INDUSTRY
!
END SUBROUTINE INIT_FROM_DATA_TEB_n
!
END INTERFACE
!
END MODULE MODI_INIT_FROM_DATA_TEB_n
!
!-------------------------------------------------------------------------------
!
!     ##############################################################
      SUBROUTINE INIT_FROM_DATA_TEB_n(PZ0_TOWN,                           &
                                       PALB_ROOF,                          &
                                       PEMIS_ROOF,PHC_ROOF,PTC_ROOF,       &
                                       PD_ROOF,                            &
                                       PALB_ROAD,                          &
                                       PEMIS_ROAD,PHC_ROAD,PTC_ROAD,       &
                                       PD_ROAD,                            &
                                       PALB_WALL,                          &
                                       PEMIS_WALL,PHC_WALL,PTC_WALL,       &
                                       PD_WALL,                            &
                                       PBLD_HEIGHT,                        &
                                       PWALL_O_HOR,PBLD,                   &
                                       PGARDEN, PVEG_ROOF,                 &
                                       PH_TRAFFIC,  PLE_TRAFFIC,           &
                                       PH_INDUSTRY, PLE_INDUSTRY           ) 
!     ##############################################################
!
!!**** *CONVERT_COVER* convert surface cover classes into secondary
!!                     physiographic variables for TEB
!!
!!    PURPOSE
!!    -------
!!
!!    METHOD
!!    ------
!!   
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!
!!    V. Masson        Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original    01/2004
!     
!----------------------------------------------------------------------------
!
!*    0.     DECLARATION
!            -----------
!
USE MODD_DATA_TEB_n, ONLY : XDATA_Z0_TOWN, XDATA_BLD,                       &
                             XDATA_GARDEN, XDATA_VEG_ROOF,                   &
                             XDATA_ALB_ROOF,                                 &
                             XDATA_EMIS_ROOF, XDATA_HC_ROOF, XDATA_TC_ROOF,  &
                             XDATA_D_ROOF, XDATA_ALB_ROAD, XDATA_EMIS_ROAD,  &
                             XDATA_HC_ROAD, XDATA_TC_ROAD, XDATA_D_ROAD,     &
                             XDATA_ALB_WALL, XDATA_EMIS_WALL, XDATA_HC_WALL, &
                             XDATA_TC_WALL, XDATA_D_WALL, XDATA_BLD_HEIGHT,  &
                             XDATA_WALL_O_HOR,                               &
                             XDATA_H_TRAFFIC, XDATA_LE_TRAFFIC,              &
                             XDATA_H_INDUSTRY, XDATA_LE_INDUSTRY 
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*    0.1    Declaration of arguments
!            ------------------------
!
REAL, DIMENSION(:),   INTENT(OUT), OPTIONAL   :: PZ0_TOWN
REAL, DIMENSION(:),   INTENT(OUT), OPTIONAL   :: PALB_ROOF
REAL, DIMENSION(:),   INTENT(OUT), OPTIONAL   :: PEMIS_ROOF
REAL, DIMENSION(:,:), INTENT(OUT), OPTIONAL   :: PHC_ROOF
REAL, DIMENSION(:,:), INTENT(OUT), OPTIONAL   :: PTC_ROOF
REAL, DIMENSION(:,:), INTENT(OUT), OPTIONAL   :: PD_ROOF
REAL, DIMENSION(:),   INTENT(OUT), OPTIONAL   :: PALB_ROAD
REAL, DIMENSION(:),   INTENT(OUT), OPTIONAL   :: PEMIS_ROAD
REAL, DIMENSION(:,:), INTENT(OUT), OPTIONAL   :: PHC_ROAD
REAL, DIMENSION(:,:), INTENT(OUT), OPTIONAL   :: PTC_ROAD
REAL, DIMENSION(:,:), INTENT(OUT), OPTIONAL   :: PD_ROAD
REAL, DIMENSION(:),   INTENT(OUT), OPTIONAL   :: PALB_WALL
REAL, DIMENSION(:),   INTENT(OUT), OPTIONAL   :: PEMIS_WALL
REAL, DIMENSION(:,:), INTENT(OUT), OPTIONAL   :: PHC_WALL
REAL, DIMENSION(:,:), INTENT(OUT), OPTIONAL   :: PTC_WALL
REAL, DIMENSION(:,:), INTENT(OUT), OPTIONAL   :: PD_WALL
REAL, DIMENSION(:),   INTENT(OUT), OPTIONAL   :: PBLD_HEIGHT
REAL, DIMENSION(:),   INTENT(OUT), OPTIONAL   :: PWALL_O_HOR
REAL, DIMENSION(:),   INTENT(OUT), OPTIONAL   :: PBLD
REAL, DIMENSION(:),   INTENT(OUT), OPTIONAL   :: PGARDEN
REAL, DIMENSION(:),   INTENT(OUT), OPTIONAL   :: PVEG_ROOF
REAL, DIMENSION(:),   INTENT(OUT), OPTIONAL   :: PH_TRAFFIC
REAL, DIMENSION(:),   INTENT(OUT), OPTIONAL   :: PLE_TRAFFIC
REAL, DIMENSION(:),   INTENT(OUT), OPTIONAL   :: PH_INDUSTRY
REAL, DIMENSION(:),   INTENT(OUT), OPTIONAL   :: PLE_INDUSTRY
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!
!*    0.2    Declaration of local variables
!            ------------------------------
!
!-------------------------------------------------------------------------------
!
!*    2.      SECONDARY VARIABLES
!             -------------------
!
!*    2.2     fields on artificial surfaces only
!             ----------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_INIT_FROM_DATA_TEB_N:INIT_FROM_DATA_TEB_N',0,ZHOOK_HANDLE)
IF (PRESENT(PZ0_TOWN    )) PZ0_TOWN    = XDATA_Z0_TOWN
IF (PRESENT(PBLD        )) PBLD        = XDATA_BLD
IF (PRESENT(PGARDEN     )) PGARDEN     = XDATA_GARDEN  
IF (PRESENT(PVEG_ROOF   )) PVEG_ROOF   = XDATA_VEG_ROOF
!
IF (PRESENT(PALB_ROOF   )) PALB_ROOF   = XDATA_ALB_ROOF
IF (PRESENT(PEMIS_ROOF  )) PEMIS_ROOF  = XDATA_EMIS_ROOF
IF (PRESENT(PHC_ROOF    )) PHC_ROOF    = XDATA_HC_ROOF
IF (PRESENT(PTC_ROOF    )) PTC_ROOF    = XDATA_TC_ROOF
IF (PRESENT(PD_ROOF     )) PD_ROOF     = XDATA_D_ROOF
!
IF (PRESENT(PALB_ROAD   )) PALB_ROAD   = XDATA_ALB_ROAD
IF (PRESENT(PEMIS_ROAD  )) PEMIS_ROAD  = XDATA_EMIS_ROAD
IF (PRESENT(PHC_ROAD    )) PHC_ROAD    = XDATA_HC_ROAD
IF (PRESENT(PTC_ROAD    )) PTC_ROAD    = XDATA_TC_ROAD
IF (PRESENT(PD_ROAD     )) PD_ROAD     = XDATA_D_ROAD
!
IF (PRESENT(PALB_WALL   )) PALB_WALL   = XDATA_ALB_WALL
IF (PRESENT(PEMIS_WALL  )) PEMIS_WALL  = XDATA_EMIS_WALL
IF (PRESENT(PHC_WALL    )) PHC_WALL    = XDATA_HC_WALL
IF (PRESENT(PTC_WALL    )) PTC_WALL    = XDATA_TC_WALL
IF (PRESENT(PD_WALL     )) PD_WALL     = XDATA_D_WALL
!
IF (PRESENT(PBLD_HEIGHT )) PBLD_HEIGHT = XDATA_BLD_HEIGHT
IF (PRESENT(PWALL_O_HOR )) PWALL_O_HOR = XDATA_WALL_O_HOR
IF (PRESENT(PH_TRAFFIC  )) PH_TRAFFIC  = XDATA_H_TRAFFIC
IF (PRESENT(PLE_TRAFFIC )) PLE_TRAFFIC = XDATA_LE_TRAFFIC
IF (PRESENT(PH_INDUSTRY )) PH_INDUSTRY = XDATA_H_INDUSTRY
IF (PRESENT(PLE_INDUSTRY)) PLE_INDUSTRY= XDATA_LE_INDUSTRY
IF (LHOOK) CALL DR_HOOK('MODI_INIT_FROM_DATA_TEB_N:INIT_FROM_DATA_TEB_N',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE INIT_FROM_DATA_TEB_n
