    MODULE MODI_ROAD_WALL_LAYER_E_BUDGET
!
!
!
INTERFACE
!
!
    SUBROUTINE ROAD_WALL_LAYER_E_BUDGET(PT_ROAD, PT_WALL, PQSAT_ROAD,          &
                                       PT_CANYON, PQ_CANYON,                    &
                                       PT_LOWCAN, PQ_LOWCAN,                    &
                                       PTS_GARDEN,                              &
                                       PTA, PQA, PPS,                           &
                                       PLW_RAD,  PTSTEP,                        &
                                       PH_TRAFFIC, PLE_TRAFFIC,                 &
                                       PBLD, PWALL_O_ROAD,                      &
                                       PEMIS_ROAD, PSVF_ROAD,                   &
                                       PHC_ROAD,PTC_ROAD,PD_ROAD,               &
                                       PEMIS_WALL, PSVF_WALL,                   &
                                       PHC_WALL,PTC_WALL,PD_WALL,               &
                                       PTI_BLD, PTI_BLDWFR, PAC_BLD,            &
                                       PDELT_ROAD, PDN_ROAD,                    &
                                       PTSNOW_ROAD, PGSNOW_ROAD,                &
                                       PRHOA, PAC_WALL,                         &
                                       PAC_ROAD, PAC_ROAD_WAT, PAC_TOP,         &
                                       PABS_SW_ROAD, PABS_SW_WALL,              &
                                       PABS_LW_ROAD, PABS_LW_WALL,              &
                                       PLW_W_TO_W,  PLW_W_TO_R,  PLW_W_TO_G,    &
                                       PLW_R_TO_W,  PLW_R_TO_R,  PLW_R_TO_G,    &
                                       PLW_G_TO_W,  PLW_G_TO_R,  PLW_G_TO_G,    &
                                       PLW_S_TO_W,  PLW_S_TO_R,  PLW_S_TO_G,    &
                                       PLW_NR_TO_W, PLW_NR_TO_R, PLW_NR_TO_G,   &
                                       PDQS_WALL, PDQS_ROAD,                    &
                                       PQF_WALL, PFLX_BLD_WALL                  ) 
!
!
!*      0.1    declarations of arguments 
!
!
REAL, DIMENSION(:,:), INTENT(INOUT) :: PT_ROAD    ! road layers temperatures
REAL, DIMENSION(:,:), INTENT(INOUT) :: PT_WALL    ! wall layers temperatures
REAL, DIMENSION(:), INTENT(INOUT) :: PQSAT_ROAD   ! q_sat(Ts)
REAL, DIMENSION(:), INTENT(IN)    :: PT_CANYON    ! air canyon temperature
REAL, DIMENSION(:), INTENT(IN)    :: PQ_CANYON    ! and specific humidity
REAL, DIMENSION(:), INTENT(IN)    :: PT_LOWCAN    ! low canyon air temperature
REAL, DIMENSION(:), INTENT(IN)    :: PQ_LOWCAN    ! and specific humidity
REAL, DIMENSION(:), INTENT(IN)    :: PTS_GARDEN   ! green area surface temperature
REAL, DIMENSION(:), INTENT(IN)    :: PTA          ! atmospheric air temperature
REAL, DIMENSION(:), INTENT(IN)    :: PQA          ! and specific humidity at roof level
REAL, DIMENSION(:), INTENT(IN)    :: PPS          ! pressure at the surface
REAL, DIMENSION(:), INTENT(IN)    :: PLW_RAD      ! atmospheric infrared radiation
REAL,               INTENT(IN)    :: PTSTEP     ! time step
REAL, DIMENSION(:), INTENT(IN)    :: PH_TRAFFIC   ! anthropogenic sensible
!                                                 ! heat fluxes due to traffic
REAL, DIMENSION(:), INTENT(IN)    :: PLE_TRAFFIC  ! anthropogenic latent
!                                                 ! heat fluxes due to traffic
REAL, DIMENSION(:), INTENT(IN)    :: PBLD         ! fraction of buildings
REAL, DIMENSION(:), INTENT(IN)    :: PWALL_O_ROAD ! wall Surf. / road Surf.
REAL, DIMENSION(:), INTENT(IN)    :: PEMIS_ROAD   ! road emissivity
REAL, DIMENSION(:,:), INTENT(IN)  :: PHC_ROAD     ! heat capacity for road layers
REAL, DIMENSION(:,:), INTENT(IN)  :: PTC_ROAD     ! thermal conductivity for road layers
REAL, DIMENSION(:,:), INTENT(IN)  :: PD_ROAD      ! depth of road layers
REAL, DIMENSION(:), INTENT(IN)    :: PSVF_ROAD    ! road sky view factor
REAL, DIMENSION(:), INTENT(IN)    :: PEMIS_WALL   ! road emissivity
REAL, DIMENSION(:,:), INTENT(IN)  :: PHC_WALL     ! heat capacity for wall layers
REAL, DIMENSION(:,:), INTENT(IN)  :: PTC_WALL     ! thermal conductivity for wall layers
REAL, DIMENSION(:,:), INTENT(IN)  :: PD_WALL      ! depth of wall layers
REAL, DIMENSION(:), INTENT(IN)    :: PSVF_WALL    ! road sky view factor
REAL, DIMENSION(:), INTENT(IN)    :: PTI_BLD      ! inside building temperature
REAL, DIMENSION(:), INTENT(IN)    :: PTI_BLDWFR   ! inside building temperature without heating
REAL, DIMENSION(:), INTENT(IN)    :: PAC_BLD      ! aerodynamical conductance
                                                  ! inside the building itself
REAL, DIMENSION(:), INTENT(IN)    :: PDELT_ROAD   ! fraction of water
REAL, DIMENSION(:), INTENT(IN)    :: PDN_ROAD     ! road snow fraction
REAL, DIMENSION(:), INTENT(IN)    :: PTSNOW_ROAD  ! road snow temperature
REAL, DIMENSION(:), INTENT(IN)    :: PGSNOW_ROAD  ! road snow conduction
!                                                 ! heat fluxes at mantel
!                                                 ! base
REAL, DIMENSION(:), INTENT(IN)    :: PRHOA        ! rho
REAL, DIMENSION(:), INTENT(IN)    :: PAC_WALL     ! aerodynamical conductance
!                                                 ! between wall and canyon
REAL, DIMENSION(:), INTENT(IN)    :: PAC_ROAD     ! aerodynamical conductance
!                                                 ! between road and canyon
REAL, DIMENSION(:), INTENT(IN)    :: PAC_ROAD_WAT ! aerodynamical conductance
!                                                 ! between road and canyon
!                                                 ! (for water)
REAL, DIMENSION(:), INTENT(IN)    :: PAC_TOP      ! aerodynamical conductance
!                                                 ! between atmosphere and
!                                                 ! canyon top
REAL, DIMENSION(:), INTENT(IN)    :: PABS_SW_ROAD ! absorbed solar radiation
REAL, DIMENSION(:), INTENT(IN)    :: PABS_SW_WALL ! absorbed solar radiation
REAL, DIMENSION(:), INTENT(OUT)   :: PABS_LW_ROAD ! absorbed infrared rad.
REAL, DIMENSION(:), INTENT(OUT)   :: PABS_LW_WALL ! absorbed infrared rad.
!
REAL, DIMENSION(:), INTENT(IN)    :: PLW_W_TO_W    ! LW interactions wall  -> wall 
REAL, DIMENSION(:), INTENT(IN)    :: PLW_W_TO_R    ! LW interactions wall  -> road 
REAL, DIMENSION(:), INTENT(IN)    :: PLW_W_TO_G    ! LW interactions wall  -> green
REAL, DIMENSION(:), INTENT(IN)    :: PLW_R_TO_W    ! LW interactions road  -> wall 
REAL, DIMENSION(:), INTENT(IN)    :: PLW_R_TO_R    ! LW interactions road  -> road 
REAL, DIMENSION(:), INTENT(IN)    :: PLW_R_TO_G    ! LW interactions road  -> green
REAL, DIMENSION(:), INTENT(IN)    :: PLW_G_TO_W    ! LW interactions green -> wall 
REAL, DIMENSION(:), INTENT(IN)    :: PLW_G_TO_R    ! LW interactions green -> road 
REAL, DIMENSION(:), INTENT(IN)    :: PLW_G_TO_G    ! LW interactions green -> green
REAL, DIMENSION(:), INTENT(IN)    :: PLW_S_TO_W    ! LW interactions sky   -> wall 
REAL, DIMENSION(:), INTENT(IN)    :: PLW_S_TO_R    ! LW interactions sky   -> road 
REAL, DIMENSION(:), INTENT(IN)    :: PLW_S_TO_G    ! LW interactions sky   -> green
REAL, DIMENSION(:), INTENT(IN)    :: PLW_NR_TO_W   ! LW interactions road(snow) -> wall 
REAL, DIMENSION(:), INTENT(IN)    :: PLW_NR_TO_R   ! LW interactions road(snow) -> road 
REAL, DIMENSION(:), INTENT(IN)    :: PLW_NR_TO_G   ! LW interactions road(snow) -> green
!
REAL, DIMENSION(:), INTENT(INOUT) :: PDQS_WALL     !heat storage inside the wall 
REAL, DIMENSION(:), INTENT(INOUT) :: PDQS_ROAD     !heat storage inside the road
REAL, DIMENSION(:), INTENT(INOUT) :: PQF_WALL      !flux from bld to wall due to space heating
REAL, DIMENSION(:), INTENT(INOUT) :: PFLX_BLD_WALL !flux from bld to wall
!
END SUBROUTINE ROAD_WALL_LAYER_E_BUDGET
!
!
! 
END INTERFACE
!
!
!
END MODULE MODI_ROAD_WALL_LAYER_E_BUDGET
!
!
!   ##########################################################################
    SUBROUTINE ROAD_WALL_LAYER_E_BUDGET(PT_ROAD, PT_WALL, PQSAT_ROAD,          &
                                       PT_CANYON, PQ_CANYON,                    &
                                       PT_LOWCAN, PQ_LOWCAN,                    &
                                       PTS_GARDEN,                              &
                                       PTA, PQA, PPS,                           &
                                       PLW_RAD,  PTSTEP,                        &
                                       PH_TRAFFIC, PLE_TRAFFIC,                 &
                                       PBLD, PWALL_O_ROAD,                      &
                                       PEMIS_ROAD, PSVF_ROAD,                   &
                                       PHC_ROAD,PTC_ROAD,PD_ROAD,               &
                                       PEMIS_WALL, PSVF_WALL,                   &
                                       PHC_WALL,PTC_WALL,PD_WALL,               &
                                       PTI_BLD, PTI_BLDWFR, PAC_BLD,            &
                                       PDELT_ROAD, PDN_ROAD,                    &
                                       PTSNOW_ROAD, PGSNOW_ROAD,                &
                                       PRHOA, PAC_WALL,                         &
                                       PAC_ROAD, PAC_ROAD_WAT, PAC_TOP,         &
                                       PABS_SW_ROAD, PABS_SW_WALL,              &
                                       PABS_LW_ROAD, PABS_LW_WALL,              &
                                       PLW_W_TO_W,  PLW_W_TO_R,  PLW_W_TO_G,    &
                                       PLW_R_TO_W,  PLW_R_TO_R,  PLW_R_TO_G,    &
                                       PLW_G_TO_W,  PLW_G_TO_R,  PLW_G_TO_G,    &
                                       PLW_S_TO_W,  PLW_S_TO_R,  PLW_S_TO_G,    &
                                       PLW_NR_TO_W, PLW_NR_TO_R, PLW_NR_TO_G,   &
                                       PDQS_WALL, PDQS_ROAD,                    &
                                       PQF_WALL, PFLX_BLD_WALL                  ) 
!   ##########################################################################
!
!!****  *ROAD_WALL_LAYER_E_BUDGET*  
!!
!!    PURPOSE
!!    -------
!
!     Computes the evoultion of roads and walls surface temperatures
!         
!     
!!**  METHOD
!     ------
!
!    6 : equations for evolution of Ts_road and Ts_wall simultaneously
!        *************************************************************
!
!     dTw_k(t) / dt = 1/(dw_k*Cw_k) * (- 2*Kw_k-1*(Tw_k-Tw_k-1)/(dw_k-1 +dw_k) 
!                                      - 2*Kw_k  *(Tw_k-Tw_k+1)/(dw_k+1 +dw_k) )
!
!     dTw_1(t) / dt = 1/(dw_1*Cw_1) * (  Rn_w - H_w - LE_w 
!                                      - 2*Kw_1*(Tw_1-Tw_2)/(dw_1 +dw_2)       )
!
!     dTr_1(t) / dt = 1/(dr_1*Cr_1) * (  Rn_r - H_r - LE_r 
!                                      - 2*Kr_1*(Tr_1-Tr_2)/(dr_1 +dr_2)       )
!
!     dTr_k(t) / dt = 1/(dr_k*Cr_k) * (- 2*Kr_k-1*(Tr_k-Tr_k-1)/(dr_k-1 +dr_k) 
!                                      - 2*Kr_k  *(Tr_k-Tr_k+1)/(dr_k+1 +dr_k) )
!
!       with
!
!   K*_k  = (d*_k+ d*_k+1)/(d*_k/k*_k+ d*_k+1/k*_k+1)
!
!   Rn_w = abs_Rg_w 
!  - sigma * emis_w                                                   * Ts_w**4 (t+dt)
!  +         emis_w                       *      SVF_w                * LWR
!  + sigma * emis_w * emis_r              *      SVF_w                * Ts_r**4 (t+dt)
!  + sigma * emis_w * emis_w              * (1-2*SVF_w)               * Ts_w**4 (t+dt)
!  +         emis_w            (1-emis_r) *      SVF_r  *      SVF_w  * LWR
!  +         emis_w            (1-emis_w) *      SVF_w  * (1-2*SVF_w) * LWR
!  + sigma * emis_w * emis_w * (1-emis_r) *      SVF_w  * (1-  SVF_r) * Ts_w**4 (t+dt)
!  + sigma * emis_w * emis_w * (1-emis_w) * (1-2*SVF_w) * (1-2*SVF_w) * Ts_w**4 (t+dt)
!  + sigma * emis_w * emis_r * (1-emis_w) *      SVF_w  * (1-2*SVF_w) * Ts_r**4 (t+dt)
!
!   Rn_r = abs_Rg_r
!  - sigma * emis_r                                                   * Ts_r**4 (t+dt)
!  +         emis_r                       *    SVF_r                  * LWR
!  + sigma * emis_r * emis_w              * (1-SVF_r)                 * Ts_w**4 (t+dt)
!  +         emis_r            (1-emis_w) * (1-SVF_r)   *      SVF_w  * LWR
!  + sigma * emis_r * emis_w * (1-emis_w) * (1-SVF_r)   * (1-2*SVF_w) * Ts_w**4 (t+dt)
!  + sigma * emis_r * emis_r * (1-emis_w) * (1-SVF_r)   *      SVF_w  * Ts_r**4 (t+dt)
!
!  H_w  = rho Cp CH V ( Ts_w (t+dt) - Ta_canyon )
!
!  LE_w = rho Lv CH V ( qs_w (t+dt) - qa_canyon )
!
!  H_r  = rho Cp CH V ( Ts_r (t+dt) - Ta_canyon )
!
!  LE_r = rho Lv CH V ( qs_r (t+dt) - qa_canyon )
!
! with again
!                AC_can * Swall/Sroad * Twall + AC_can * Troad + AC_top * Ta + H_traffic/rho/Cp/Sroad
!   Ta_canyon = -------------------------------------------------------------------------------------
!                AC_can * Swall/Sroad         + AC_can         + AC_top
!
!
!                 AC_can * delt_road * qsat(Troad) + AC_top * qa + LE_traffic/rho/Lv/Sroad
!   qa_canyon = --------------------------------------------------------------------------
!                 AC_can * delt_road               + AC_top
!
!
! where H_traffic and LE_traffic are scaled to road area.
!
!
! The system is implicited (or semi-implicited).
!
! ZIMPL=1    ---> implicit system
! ZIMPL=0.5  ---> semi-implicit system
! ZIMPL=0    ---> explicit system
!
!
!
!
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    MODD_CST
!!
!!      
!!    REFERENCE
!!    ---------
!!
!!      
!!    AUTHOR
!!    ------
!!
!!	V. Masson           * Meteo-France *
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    23/01/98 
!!                  21/11/01 (V. Masson and A. Lemonsu) bug of latent flux
!!                           for very strong evaporation (all reservoir emptied
!!                           in one time-step)
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
USE MODD_CSTS,ONLY : XCPD, XLVTT
!
USE MODE_THERMOS
!
USE MODI_URBAN_LW_COEF
USE MODI_TRIDIAG_GROUND
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
!
REAL, DIMENSION(:,:), INTENT(INOUT) :: PT_ROAD    ! road layers temperatures
REAL, DIMENSION(:,:), INTENT(INOUT) :: PT_WALL    ! wall layers temperatures
REAL, DIMENSION(:), INTENT(INOUT) :: PQSAT_ROAD   ! q_sat(Ts)
REAL, DIMENSION(:), INTENT(IN)    :: PT_CANYON    ! air canyon temperature
REAL, DIMENSION(:), INTENT(IN)    :: PQ_CANYON    ! and specific humidity
REAL, DIMENSION(:), INTENT(IN)    :: PT_LOWCAN    ! low canyon air temperature
REAL, DIMENSION(:), INTENT(IN)    :: PQ_LOWCAN    ! and specific humidity
REAL, DIMENSION(:), INTENT(IN)    :: PTS_GARDEN   ! greeb area surface temperature
REAL, DIMENSION(:), INTENT(IN)    :: PTA          ! atmospheric air temperature
REAL, DIMENSION(:), INTENT(IN)    :: PQA          ! and specific humidity at roof level
REAL, DIMENSION(:), INTENT(IN)    :: PPS          ! pressure at the surface
REAL, DIMENSION(:), INTENT(IN)    :: PLW_RAD      ! atmospheric infrared radiation
REAL,               INTENT(IN)    :: PTSTEP       ! time step
REAL, DIMENSION(:), INTENT(IN)    :: PH_TRAFFIC   ! anthropogenic sensible
!                                                 ! heat fluxes due to traffic
REAL, DIMENSION(:), INTENT(IN)    :: PLE_TRAFFIC  ! anthropogenic latent
!                                                 ! heat fluxes due to traffic
REAL, DIMENSION(:), INTENT(IN)    :: PBLD         ! fraction of buildings
REAL, DIMENSION(:), INTENT(IN)    :: PWALL_O_ROAD ! wall Surf. / road Surf.
REAL, DIMENSION(:), INTENT(IN)    :: PEMIS_ROAD   ! road emissivity
REAL, DIMENSION(:,:), INTENT(IN)  :: PHC_ROAD     ! heat capacity for road layers
REAL, DIMENSION(:,:), INTENT(IN)  :: PTC_ROAD     ! thermal conductivity for road layers
REAL, DIMENSION(:,:), INTENT(IN)  :: PD_ROAD      ! depth of road layers
REAL, DIMENSION(:), INTENT(IN)    :: PSVF_ROAD    ! road sky view factor
REAL, DIMENSION(:), INTENT(IN)    :: PEMIS_WALL   ! road emissivity
REAL, DIMENSION(:,:), INTENT(IN)  :: PHC_WALL     ! heat capacity for wall layers
REAL, DIMENSION(:,:), INTENT(IN)  :: PTC_WALL     ! thermal conductivity for wall layers
REAL, DIMENSION(:,:), INTENT(IN)  :: PD_WALL      ! depth of wall layers
REAL, DIMENSION(:), INTENT(IN)    :: PSVF_WALL    ! road sky view factor
REAL, DIMENSION(:), INTENT(IN)    :: PTI_BLD      ! inside building temperature
REAL, DIMENSION(:), INTENT(IN)    :: PTI_BLDWFR   ! inside building temperature without heating
REAL, DIMENSION(:), INTENT(IN)    :: PAC_BLD      ! aerodynamical conductance
                                                  ! inside the building itself
REAL, DIMENSION(:), INTENT(IN)    :: PDELT_ROAD   ! fraction of water
REAL, DIMENSION(:), INTENT(IN)    :: PDN_ROAD     ! road snow fraction
REAL, DIMENSION(:), INTENT(IN)    :: PTSNOW_ROAD  ! road snow temperature
REAL, DIMENSION(:), INTENT(IN)    :: PGSNOW_ROAD  ! road snow conduction
!                                                 ! heat fluxes at mantel
!                                                 ! base
REAL, DIMENSION(:), INTENT(IN)    :: PRHOA        ! rho
REAL, DIMENSION(:), INTENT(IN)    :: PAC_WALL     ! aerodynamical conductance
!                                                 ! between wall and canyon
REAL, DIMENSION(:), INTENT(IN)    :: PAC_ROAD     ! aerodynamical conductance
!                                                 ! between road and canyon
REAL, DIMENSION(:), INTENT(IN)    :: PAC_ROAD_WAT ! aerodynamical conductance
!                                                 ! between road and canyon
!                                                 ! (for water)
REAL, DIMENSION(:), INTENT(IN)    :: PAC_TOP      ! aerodynamical conductance
!                                                 ! between atmosphere and
!                                                 ! canyon top
REAL, DIMENSION(:), INTENT(IN)    :: PABS_SW_ROAD ! absorbed solar radiation
REAL, DIMENSION(:), INTENT(IN)    :: PABS_SW_WALL ! absorbed solar radiation
REAL, DIMENSION(:), INTENT(OUT)   :: PABS_LW_ROAD ! absorbed infrared rad.
REAL, DIMENSION(:), INTENT(OUT)   :: PABS_LW_WALL ! absorbed infrared rad.
!
REAL, DIMENSION(:), INTENT(IN)    :: PLW_W_TO_W    ! LW interactions wall  -> wall 
REAL, DIMENSION(:), INTENT(IN)    :: PLW_W_TO_R    ! LW interactions wall  -> road 
REAL, DIMENSION(:), INTENT(IN)    :: PLW_W_TO_G    ! LW interactions wall  -> green
REAL, DIMENSION(:), INTENT(IN)    :: PLW_R_TO_W    ! LW interactions road  -> wall 
REAL, DIMENSION(:), INTENT(IN)    :: PLW_R_TO_R    ! LW interactions road  -> road 
REAL, DIMENSION(:), INTENT(IN)    :: PLW_R_TO_G    ! LW interactions road  -> green
REAL, DIMENSION(:), INTENT(IN)    :: PLW_G_TO_W    ! LW interactions green -> wall 
REAL, DIMENSION(:), INTENT(IN)    :: PLW_G_TO_R    ! LW interactions green -> road 
REAL, DIMENSION(:), INTENT(IN)    :: PLW_G_TO_G    ! LW interactions green -> green
REAL, DIMENSION(:), INTENT(IN)    :: PLW_S_TO_W    ! LW interactions sky   -> wall 
REAL, DIMENSION(:), INTENT(IN)    :: PLW_S_TO_R    ! LW interactions sky   -> road 
REAL, DIMENSION(:), INTENT(IN)    :: PLW_S_TO_G    ! LW interactions sky   -> green
REAL, DIMENSION(:), INTENT(IN)    :: PLW_NR_TO_W   ! LW interactions road(snow) -> wall 
REAL, DIMENSION(:), INTENT(IN)    :: PLW_NR_TO_R   ! LW interactions road(snow) -> road 
REAL, DIMENSION(:), INTENT(IN)    :: PLW_NR_TO_G   ! LW interactions road(snow) -> green
!
REAL, DIMENSION(:), INTENT(INOUT) :: PDQS_WALL     !heat storage inside the wall 
REAL, DIMENSION(:), INTENT(INOUT) :: PDQS_ROAD     !heat storage inside the road
REAL, DIMENSION(:), INTENT(INOUT) :: PQF_WALL      !flux from bld to wall due
                                                   !to space heating
REAL, DIMENSION(:), INTENT(INOUT) :: PFLX_BLD_WALL !flux from bld to wall
!
!*      0.2    declarations of local variables
!
!
REAL :: ZIMPL=0.5      ! implicit coefficient
REAL :: ZEXPL=0.5      ! explicit coefficient
!
REAL, DIMENSION(SIZE(PTA),SIZE(PT_ROAD,2)+SIZE(PT_WALL,2)) ::  ZA, &! lower diag.
                                                                ZB, &! main  diag.
                                                                ZC, &! upper diag.
                                                                ZY, &! r.h.s.
                                                                ZX   ! solution 

!
REAL, DIMENSION(SIZE(PTA)) :: ZDN_ROAD    ! snow-covered surface fraction on road
REAL, DIMENSION(SIZE(PTA)) :: ZDF_ROAD    ! snow-free surface fraction on road
!
REAL, DIMENSION(SIZE(PTA)) :: ZDQSAT_ROAD ! dq_sat/dTs
REAL, DIMENSION(SIZE(PTA)) :: ZRHO_AC_W   ! rho * conductance (for walls)
REAL, DIMENSION(SIZE(PTA)) :: ZRHO_ACF_R  ! rho * conductance
!                                         !     * snow-free f.
REAL, DIMENSION(SIZE(PTA)) :: ZRHO_ACF_R_WAT ! rho * conductance for water
!                                         !     * snow-free f.
REAL, DIMENSION(SIZE(PTA),SIZE(PT_ROAD,2)) :: ZMTC_O_D_ROAD
! mean thermal conductivity over distance between 2 layers
REAL, DIMENSION(SIZE(PTA),SIZE(PT_WALL,2)) :: ZMTC_O_D_WALL
! mean thermal conductivity over distance between 2 layers
REAL, DIMENSION(SIZE(PTA),SIZE(PT_ROAD,2)) :: ZHC_D_ROAD
! thermal capacity times layer depth
REAL, DIMENSION(SIZE(PTA),SIZE(PT_WALL,2)) :: ZHC_D_WALL
! thermal capacity times layer depth
REAL, DIMENSION(SIZE(PTA)) :: ZTS_ROAD    ! road surface temperature
REAL, DIMENSION(SIZE(PTA)) :: ZTS_WALL    ! wall surface temperature
REAL, DIMENSION(SIZE(PT_WALL,1)) :: ZEI_WALL  ! internal energy of walls
REAL, DIMENSION(SIZE(PT_WALL,1)) :: ZPEI_WALL ! internal energy of walls at time t+
REAL, DIMENSION(SIZE(PT_WALL,1)) :: ZTI_WALL    !temperature of internal wall layer at time t
REAL, DIMENSION(SIZE(PT_WALL,1)) :: ZFLX_BLD_WALL_EQ !heat flux between inside of
                                                   !the building and the wall without heating
REAL, DIMENSION(SIZE(PT_ROAD,1)) :: ZEI_ROAD  ! internal energy of roads
REAL, DIMENSION(SIZE(PT_ROAD,1)) :: ZPEI_ROAD ! internal energy of roads at the
                                              ! following time step
!
INTEGER :: IROAD_LAYER           ! number of road layers
INTEGER :: IWALL_LAYER           ! number of wall layers
INTEGER :: ILAYER                ! current layer
INTEGER :: JLAYER, JJ            ! loop counter
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
!*      1.     Layer thermal properties
!              ------------------------
!
!*      1.1    Roads
!              -----
!
IF (LHOOK) CALL DR_HOOK('MODI_ROAD_WALL_LAYER_E_BUDGET:ROAD_WALL_LAYER_E_BUDGET',0,ZHOOK_HANDLE)
IROAD_LAYER = SIZE(PT_ROAD,2)
ZMTC_O_D_ROAD(:,:) = 0.
!
DO JLAYER=1,IROAD_LAYER-1
!
  DO JJ=1,SIZE(PT_ROAD,1)
!
    ZMTC_O_D_ROAD(JJ,JLAYER) = 2./(  PD_ROAD(JJ,JLAYER  )/PTC_ROAD(JJ,JLAYER  ) &
                                 + PD_ROAD(JJ,JLAYER+1)/PTC_ROAD(JJ,JLAYER+1) ) 
    ZHC_D_ROAD   (JJ,JLAYER) = PHC_ROAD(JJ,JLAYER) * PD_ROAD (JJ,JLAYER)
  ENDDO
!
END DO
!
!DO JJ=1,SIZE(PT_ROAD,1)
!  ZMTC_O_D_ROAD(JJ,IROAD_LAYER) = 2. * PTC_ROAD(JJ,IROAD_LAYER) &
!                                    / PD_ROAD (JJ,IROAD_LAYER)
!  ZHC_D_ROAD   (JJ,IROAD_LAYER) = PHC_ROAD(JJ,IROAD_LAYER) &
!                               * PD_ROAD (JJ,IROAD_LAYER)
!ENDDO
!
!*      1.2    Walls
!              -----
!
IWALL_LAYER = SIZE(PT_WALL,2)
ZMTC_O_D_WALL(:,:) = 0.
!
DO JLAYER=1,IWALL_LAYER-1
!
  DO JJ=1,SIZE(PT_WALL,1)
!
    ZMTC_O_D_WALL(JJ,JLAYER) = 2./(  PD_WALL(JJ,JLAYER  )/PTC_WALL(JJ,JLAYER  ) &
                                 + PD_WALL(JJ,JLAYER+1)/PTC_WALL(JJ,JLAYER+1) ) 
    ZHC_D_WALL   (JJ,JLAYER) = PHC_WALL(JJ,JLAYER) * PD_WALL (JJ,JLAYER)
  ENDDO
!
END DO
!
DO JJ=1,SIZE(PT_WALL,1)
  ZMTC_O_D_ROAD(JJ,IROAD_LAYER) = 2. * PTC_ROAD(JJ,IROAD_LAYER) &
                                       / PD_ROAD (JJ,IROAD_LAYER) 
  ZHC_D_ROAD   (JJ,IROAD_LAYER) = PHC_ROAD(JJ,IROAD_LAYER) &
                                * PD_ROAD (JJ,IROAD_LAYER) 
                                                                       
  ZMTC_O_D_WALL(JJ,IWALL_LAYER) = 2. * PTC_WALL(JJ,IWALL_LAYER) &
                                   / PD_WALL (JJ,IWALL_LAYER) 
  ZMTC_O_D_WALL(JJ,IWALL_LAYER) = 1./(  1./ZMTC_O_D_WALL(JJ,IWALL_LAYER)    &
                                    + 1./(XCPD*PRHOA(JJ)*PAC_BLD(JJ))      ) 
!
  ZHC_D_WALL   (JJ,IWALL_LAYER) = PHC_WALL(JJ,IWALL_LAYER) &
                              * PD_WALL (JJ,IWALL_LAYER) 
ENDDO
!
!-------------------------------------------------------------------------------
!
!*      2.    Preliminaries
!             -------------
!
!*      storage current temperature of internal wall layer
ZTI_WALL(:)=PT_WALL(:,IWALL_LAYER)
!
!
!*      2.1    snow-free surface fraction
!              --------------------------
!
ZDN_ROAD(:)=PDN_ROAD(:)
ZDF_ROAD(:)=1.-ZDN_ROAD(:)
!
!*      2.3    Surface temperatures
!              --------------------
!
ZTS_ROAD(:) = PT_ROAD(:,1)
ZTS_WALL(:) = PT_WALL(:,1)
!
DO JJ=1,SIZE(PT_WALL,1)
!*      storage current temperature of internal wall layer
!  ZTI_WALL(JJ)=PT_WALL(JJ,IWALL_LAYER)
!*      2.2    flux properties
  ZRHO_AC_W (JJ) = PRHOA(JJ) * PAC_WALL(JJ)
!*      2.3    Surface temperatures
!  ZTS_WALL(JJ) = PT_WALL(JJ,1)
!*      2.5    internal energy of walls/roads at the current time step
  ZEI_WALL(JJ)=PHC_WALL(JJ,1)*PD_WALL(JJ,1)*PT_WALL(JJ,1)
!ENDDO
!
!DO JLAYER=2,IWALL_LAYER
! DO JJ=1,SIZE(PT_WALL,1)
!   ZEI_WALL(JJ)=ZEI_WALL(JJ)+(PHC_WALL(JJ,JLAYER)*PD_WALL(JJ,JLAYER)* &
!                       PT_WALL(JJ,JLAYER))
! ENDDO
!END DO
!
!*      2.1    snow-free surface fraction
!              --------------------------
!
!DO JJ=1,SIZE(PT_ROAD,1)
!
!  ZDN_ROAD(JJ)=PDN_ROAD(JJ)
!  ZDF_ROAD(JJ)=1.-ZDN_ROAD(JJ)
!
!*      2.2    flux properties
!              ---------------
!
  ZRHO_ACF_R(JJ) = PRHOA(JJ) * PAC_ROAD(JJ) * ZDF_ROAD(JJ)
  ZRHO_ACF_R_WAT(JJ) = PRHOA(JJ) * PAC_ROAD_WAT(JJ) * ZDF_ROAD(JJ)
!
!*      2.3    Surface temperatures
!              --------------------
!
!  ZTS_ROAD(JJ) = PT_ROAD(JJ,1)
!
!*      2.5    internal energy of walls/roads at the current time step
!              -------------------------------------------------
  ZEI_ROAD(JJ)=PHC_ROAD(JJ,1)*PD_ROAD(JJ,1)*PT_ROAD(JJ,1)
!
ENDDO
!
!*      2.4    qsat, dqsat/dTs, and humidity for roads
!              ---------------------------------------
!
ZDQSAT_ROAD(:) = DQSAT(ZTS_ROAD(:),PPS(:),PQSAT_ROAD(:))
!
!
DO JLAYER=2,IROAD_LAYER
  DO JJ=1,SIZE(PT_ROAD,1)
     ZEI_ROAD(JJ)=ZEI_ROAD(JJ)+(PHC_ROAD(JJ,JLAYER)*PD_ROAD(JJ,JLAYER)* &
                         PT_ROAD(JJ,JLAYER)) 
  ENDDO
END DO

DO JLAYER=2,IWALL_LAYER
  DO JJ=1,SIZE(PT_WALL,1)
      ZEI_WALL(JJ)=ZEI_WALL(JJ)+(PHC_WALL(JJ,JLAYER)*PD_WALL(JJ,JLAYER)* &
                           PT_WALL(JJ,JLAYER)) 
   ENDDO
END DO                                
!
!-------------------------------------------------------------------------------
!
!*      4.    Inside wall layer coefficients
!             ------------------------------
!
!ILAYER=1
!
DO JJ=1,SIZE(PT_WALL,1)
!
  !first wall layer
  ZA(JJ,1) =   0.

  ZB(JJ,1) =   ZHC_D_WALL(JJ,IWALL_LAYER) / PTSTEP                     &
      + ZIMPL * (   ZMTC_O_D_WALL(JJ,IWALL_LAYER  )                     &
                  + ZMTC_O_D_WALL(JJ,IWALL_LAYER-1)                     &
                ) 

  ZC(JJ,1) =                                                           &
        ZIMPL * ( - ZMTC_O_D_WALL(JJ,IWALL_LAYER-1)                     &
                ) 
!
  ZY(JJ,1) =   ZHC_D_WALL(JJ,IWALL_LAYER) / PTSTEP                          &
                                              * PT_WALL(JJ,IWALL_LAYER)      &
                  + ZMTC_O_D_WALL(JJ,IWALL_LAYER) * PTI_BLDWFR(JJ)           &
      + ZEXPL * ( - ZMTC_O_D_WALL(JJ,IWALL_LAYER  )                          &
                        * PT_WALL(JJ,IWALL_LAYER  )                          &
                  - ZMTC_O_D_WALL(JJ,IWALL_LAYER-1)                          &
                        * PT_WALL(JJ,IWALL_LAYER  )                          &
                  + ZMTC_O_D_WALL(JJ,IWALL_LAYER-1)                          &
                        * PT_WALL(JJ,IWALL_LAYER-1)                          &
                ) 

  !last wall layer             
  ZA(JJ,IWALL_LAYER) =                                                      &
        ZIMPL * ( - ZMTC_O_D_WALL(JJ,1)                                      &
                ) 

  ZB(JJ,IWALL_LAYER) =   ZHC_D_WALL(JJ,1)/PTSTEP                            &
      + ZIMPL * ( -          4. *ZTS_WALL(JJ)**3 * PLW_W_TO_W(JJ)            &
                  + ZRHO_AC_W(JJ) * XCPD                                     &
                  + ZMTC_O_D_WALL(JJ,1)                                      &
                ) 

  ZC(JJ,IWALL_LAYER) =                                                      &
        ZIMPL * ( -          4.*ZTS_ROAD(JJ)**3 * PLW_R_TO_W(JJ)             &
                ) 

  ZY(JJ,IWALL_LAYER) =   ZHC_D_WALL(JJ,1)/PTSTEP*ZTS_WALL(JJ)                &
                  + PABS_SW_WALL(JJ)                                          &
                  + PLW_RAD     (JJ)    * PLW_S_TO_W (JJ)                     &
                  + ZTS_WALL    (JJ)**4 * PLW_W_TO_W (JJ)                     &
                  + ZTS_ROAD    (JJ)**4 * PLW_R_TO_W (JJ)                     &
                  + PTSNOW_ROAD (JJ)**4 * PLW_NR_TO_W(JJ)                     &
                  + PTS_GARDEN  (JJ)**4 * PLW_G_TO_W (JJ)                     &
                  + ZRHO_AC_W(JJ) * XCPD * PT_CANYON(JJ)                      &
      + ZIMPL * (                                                             &
                  - 4.*ZTS_WALL(JJ)**4 * PLW_W_TO_W(JJ)                       &
                  - 4.*ZTS_ROAD(JJ)**4 * PLW_R_TO_W(JJ)                       &
                )                                                             &
      + ZEXPL * (   ZMTC_O_D_WALL(JJ,1) * PT_WALL(JJ,2)                       &
                  - ZMTC_O_D_WALL(JJ,1) * PT_WALL(JJ,1)                       &
                  - ZRHO_AC_W(JJ) * XCPD *ZTS_WALL(JJ)                        &
                ) 

  !first road layer
  ZA(JJ,IWALL_LAYER+1) =                                                      &
        ZIMPL * ( - ZDF_ROAD(JJ) * 4.*ZTS_WALL(JJ)**3 * PLW_W_TO_R(JJ)       &
                ) 

  ZB(JJ,IWALL_LAYER+1) =   ZHC_D_ROAD(JJ,1)/PTSTEP                             &
      + ZIMPL * ( - ZDF_ROAD(JJ) * 4.*ZTS_ROAD(JJ)**3 * PLW_R_TO_R(JJ)            &
                  + ZRHO_ACF_R(JJ) * XCPD                                       &
                  + ZRHO_ACF_R_WAT(JJ) * XLVTT * PDELT_ROAD(JJ) * ZDQSAT_ROAD(JJ) &
                  + ZMTC_O_D_ROAD(JJ,1)                                         &
                ) 

  ZC(JJ,IWALL_LAYER+1) =                                                  &
        ZIMPL * ( - ZMTC_O_D_ROAD(JJ,1)                                    &
                  ) 

  ZY(JJ,IWALL_LAYER+1) =   ZHC_D_ROAD(JJ,1)/PTSTEP*PT_ROAD(JJ,1)           &
                  + ZDF_ROAD(JJ) * PABS_SW_ROAD(JJ)                         &
                  + ZDF_ROAD(JJ) * PLW_RAD     (JJ)    * PLW_S_TO_R (JJ)     &
                  + ZDF_ROAD(JJ) * ZTS_WALL    (JJ)**4 * PLW_W_TO_R (JJ)     &
                  + ZDF_ROAD(JJ) * ZTS_ROAD    (JJ)**4 * PLW_R_TO_R (JJ)     &
                  + ZDF_ROAD(JJ) * PTSNOW_ROAD (JJ)**4 * PLW_NR_TO_R(JJ)     &
                  + ZDF_ROAD(JJ) * PTS_GARDEN  (JJ)**4 * PLW_G_TO_R (JJ)     &
                  + ZRHO_ACF_R(JJ) * XCPD * PT_LOWCAN(JJ)                   &
                  + ZRHO_ACF_R_WAT(JJ) * XLVTT * PDELT_ROAD(JJ)             &
                          * (  PQ_LOWCAN(JJ) - PQSAT_ROAD(JJ)  )            &
                  + ZDN_ROAD(JJ) * PGSNOW_ROAD(JJ)                          &
      + ZIMPL * ( - ZDF_ROAD(JJ) * 4.*ZTS_WALL(JJ)**4 * PLW_W_TO_R(JJ)       &
                  - ZDF_ROAD(JJ) * 4.*ZTS_ROAD(JJ)**4 * PLW_R_TO_R(JJ)       &
                  + ZRHO_ACF_R_WAT(JJ) * XLVTT * PDELT_ROAD(JJ)             &
                                * ZDQSAT_ROAD(JJ) * ZTS_ROAD(JJ)            &
                )                                                         &
      + ZEXPL * ( - ZRHO_ACF_R(JJ) * XCPD * ZTS_ROAD(JJ)                    &
                  - ZMTC_O_D_ROAD(JJ,1) * PT_ROAD(JJ,1)                     &
                  + ZMTC_O_D_ROAD(JJ,1) * PT_ROAD(JJ,2)                     &
                ) 

  !last road layer  
  ZA(JJ,IWALL_LAYER+IROAD_LAYER) =                                     &
        ZIMPL * ( - ZMTC_O_D_ROAD(JJ,IROAD_LAYER-1)                     &
                  ) 

  ZB(JJ,IWALL_LAYER+IROAD_LAYER) =   ZHC_D_ROAD(JJ,IROAD_LAYER) / PTSTEP  &
      + ZIMPL * (   ZMTC_O_D_ROAD(JJ,IROAD_LAYER-1)                     &
                ) 

  ZC(JJ,IWALL_LAYER+IROAD_LAYER) =   0.
!
  ZY(JJ,IWALL_LAYER+IROAD_LAYER) =   ZHC_D_ROAD(JJ,IROAD_LAYER) / PTSTEP   &
                                              * PT_ROAD(JJ,IROAD_LAYER) &
      + ZEXPL * (   ZMTC_O_D_ROAD(JJ,IROAD_LAYER-1)                     &
                        * PT_ROAD(JJ,IROAD_LAYER-1)                     &
                  - ZMTC_O_D_ROAD(JJ,IROAD_LAYER-1)                     &
                        * PT_ROAD(JJ,IROAD_LAYER  )                     &
                ) 
     
ENDDO
!
!-------------------------------------------------------------------------------
!
!*      5.     Other wall layers coefficients
!              ------------------------------
!
DO JLAYER=2,IWALL_LAYER-1

  ILAYER=IWALL_LAYER-JLAYER+1

  DO JJ=1,SIZE(PT_WALL,1)

    ZA(JJ,ILAYER) =                                                       &
          ZIMPL * ( - ZMTC_O_D_WALL(JJ,JLAYER  )                           &
                  ) 

    ZB(JJ,ILAYER) =   ZHC_D_WALL(JJ,JLAYER)/PTSTEP                        &
        + ZIMPL * (   ZMTC_O_D_WALL(JJ,JLAYER  )                           &
                    + ZMTC_O_D_WALL(JJ,JLAYER-1)                           &
                  ) 

    ZC(JJ,ILAYER) =                                                       &
          ZIMPL * ( - ZMTC_O_D_WALL(JJ,JLAYER-1)                           &
                  ) 
!
    ZY(JJ,ILAYER) =   ZHC_D_WALL(JJ,JLAYER)/PTSTEP * PT_WALL(JJ,JLAYER)  &
         + ZEXPL * (    ZMTC_O_D_WALL(JJ,JLAYER  ) * PT_WALL(JJ,JLAYER+1) &
                      - ZMTC_O_D_WALL(JJ,JLAYER  ) * PT_WALL(JJ,JLAYER  ) &
                      - ZMTC_O_D_WALL(JJ,JLAYER-1) * PT_WALL(JJ,JLAYER  ) &
                      + ZMTC_O_D_WALL(JJ,JLAYER-1) * PT_WALL(JJ,JLAYER-1) &
                   ) 
  ENDDO
END DO
!
!-------------------------------------------------------------------------------
!
!*      8.     Other road layers coefficients
!              ------------------------------
!
DO JLAYER=2,IROAD_LAYER-1

  ILAYER=IWALL_LAYER+JLAYER

  DO JJ=1,SIZE(ZA,1)

    ZA(JJ,ILAYER) =                                                     &
          ZIMPL * ( - ZMTC_O_D_ROAD(JJ,JLAYER-1)                         &
                  ) 

    ZB(JJ,ILAYER) =   ZHC_D_ROAD(JJ,JLAYER)/PTSTEP                       &
        + ZIMPL * (   ZMTC_O_D_ROAD(JJ,JLAYER-1)                         &
                    + ZMTC_O_D_ROAD(JJ,JLAYER  )                         &
                  ) 

    ZC(JJ,ILAYER) =                                                     &
          ZIMPL * ( - ZMTC_O_D_ROAD(JJ,JLAYER  )                         &
                  ) 
!
    ZY(JJ,ILAYER) =   ZHC_D_ROAD(JJ,JLAYER)/PTSTEP*PT_ROAD(JJ,JLAYER)     &
        + ZEXPL * (   ZMTC_O_D_ROAD(JJ,JLAYER-1) * PT_ROAD(JJ,JLAYER-1)   &
                    - ZMTC_O_D_ROAD(JJ,JLAYER-1) * PT_ROAD(JJ,JLAYER  )   &
                    - ZMTC_O_D_ROAD(JJ,JLAYER  ) * PT_ROAD(JJ,JLAYER  )   &
                    + ZMTC_O_D_ROAD(JJ,JLAYER  ) * PT_ROAD(JJ,JLAYER+1)   &
                  ) 
  ENDDO
END DO
!
!-------------------------------------------------------------------------------
!
!*     10.     Tri-diagonal system resolution
!              ------------------------------
!
CALL TRIDIAG_GROUND(ZA,ZB,ZC,ZY,ZX)
!
DO JLAYER=1,IWALL_LAYER
  ILAYER=IWALL_LAYER-JLAYER+1
  PT_WALL(:,JLAYER) = ZX(:,ILAYER)
END DO  
!
DO JLAYER=1,IROAD_LAYER
  ILAYER=IWALL_LAYER+JLAYER
  PT_ROAD(:,JLAYER) = ZX(:,ILAYER)
END DO  
! 
DO JJ=1,SIZE(PT_WALL,1)

  ! computation of flux between bld and wall without heating
  ZFLX_BLD_WALL_EQ(JJ)=ZMTC_O_D_WALL(JJ,IWALL_LAYER)*(PTI_BLDWFR(JJ) &
                                   -ZIMPL*ZTI_WALL(JJ) &
                                   -ZEXPL*PT_WALL(JJ,IWALL_LAYER) &
                                          ) 
!
!*    11. computation of heat fluxes with heating
!
  ZY(JJ,1) =   ZHC_D_WALL(JJ,IWALL_LAYER) / PTSTEP                           &
                                              * PT_WALL(JJ,IWALL_LAYER)      &
                  + ZMTC_O_D_WALL(JJ,IWALL_LAYER) * PTI_BLD(JJ)               &
      + ZEXPL * ( - ZMTC_O_D_WALL(JJ,IWALL_LAYER  )                          &
                        * PT_WALL(JJ,IWALL_LAYER  )                          &
                  - ZMTC_O_D_WALL(JJ,IWALL_LAYER-1)                          &
                        * PT_WALL(JJ,IWALL_LAYER  )                          &
                  + ZMTC_O_D_WALL(JJ,IWALL_LAYER-1)                          &
                        * PT_WALL(JJ,IWALL_LAYER-1)                          &
                ) 
ENDDO
!               
CALL TRIDIAG_GROUND(ZA,ZB,ZC,ZY,ZX)
!
DO JLAYER=1,IWALL_LAYER
  ILAYER=IWALL_LAYER-JLAYER+1
  PT_WALL(:,JLAYER) = ZX(:,ILAYER)
END DO 
!
DO JJ=1,SIZE(PT_WALL,1)
  PFLX_BLD_WALL(JJ)=ZMTC_O_D_WALL(JJ,IWALL_LAYER)*(PTI_BLD(JJ)       &
                                   -ZIMPL*ZTI_WALL(JJ)            &
                                   -ZEXPL*PT_WALL(JJ,IWALL_LAYER) &
                                          ) 
!
  PQF_WALL(JJ)=PFLX_BLD_WALL(JJ)-ZFLX_BLD_WALL_EQ(JJ)
!
ENDDO
!-------------------------------------------------------------------------------
!
!*     12.    Road and wall absorbed infra-red radiation on snow-free surfaces
!             ----------------------------------------------------------------
!
!* radiative surface temperature used during the enrgy balance (linearized at t+)
!
DO JJ=1,SIZE(ZTS_WALL)
!
  ZTS_WALL(JJ) = (ZTS_WALL(JJ)**4 + 4.*ZIMPL*ZTS_WALL(JJ)**3 * (PT_WALL(JJ,1) - ZTS_WALL(JJ)))**0.25
  ZTS_ROAD(JJ) = (ZTS_ROAD(JJ)**4 + 4.*ZIMPL*ZTS_ROAD(JJ)**3 * (PT_ROAD(JJ,1) - ZTS_ROAD(JJ)))**0.25
!
!* absorbed LW
  PABS_LW_ROAD       (JJ) = PLW_S_TO_R (JJ)*PLW_RAD       (JJ)        &
                        + PLW_W_TO_R (JJ)*ZTS_WALL      (JJ)**4       &
                        + PLW_R_TO_R (JJ)*ZTS_ROAD      (JJ)**4       &
                        + PLW_G_TO_R (JJ)*PTS_GARDEN    (JJ)**4       &
                        + PLW_NR_TO_R(JJ)*PTSNOW_ROAD   (JJ)**4 

  PABS_LW_WALL       (JJ) = PLW_S_TO_W (JJ)*PLW_RAD      (JJ)         &
                        + PLW_W_TO_W (JJ)*ZTS_WALL     (JJ)**4        &
                        + PLW_R_TO_W (JJ)*ZTS_ROAD     (JJ)**4        &
                        + PLW_G_TO_W (JJ)*PTS_GARDEN   (JJ)**4        &
                        + PLW_NR_TO_W(JJ)*PTSNOW_ROAD  (JJ)**4 
!
ENDDO
!-------------------------------------------------------------------------------
!
!
!*      13     heat storage inside walls
!              -------------------------
!
!       13.1   internal energy of the walls at the next time step
!              --------------------------------------------------
!
ZPEI_WALL(:)=PHC_WALL(:,1)*PD_WALL(:,1)*PT_WALL(:,1)
DO JLAYER=2,IWALL_LAYER
    ZPEI_WALL(:)=ZPEI_WALL(:)+(PHC_WALL(:,JLAYER)*PD_WALL(:,JLAYER)* &
                         PT_WALL(:,JLAYER)) 
END DO
ZPEI_ROAD(:)=PHC_ROAD(:,1)*PD_ROAD(:,1)*PT_ROAD(:,1)
DO JLAYER=2,IROAD_LAYER
  ZPEI_ROAD(:)=ZPEI_ROAD(:)+(PHC_ROAD(:,JLAYER)*PD_ROAD(:,JLAYER)* &
                         PT_ROAD(:,JLAYER)) 
END DO
!
!       13.2   heat storage flux inside walls 
!              ------------------------------
!
PDQS_WALL(:)=(ZPEI_WALL(:)-ZEI_WALL(:))/PTSTEP
PDQS_ROAD(:)=(ZPEI_ROAD(:)-ZEI_ROAD(:))/PTSTEP
IF (LHOOK) CALL DR_HOOK('MODI_ROAD_WALL_LAYER_E_BUDGET:ROAD_WALL_LAYER_E_BUDGET',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE ROAD_WALL_LAYER_E_BUDGET
