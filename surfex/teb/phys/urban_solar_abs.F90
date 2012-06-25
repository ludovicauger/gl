    MODULE MODI_URBAN_SOLAR_ABS
!
!
!
INTERFACE
!
!
    SUBROUTINE URBAN_SOLAR_ABS(PDIR_SW, PSCA_SW, PZENITH,                    &
                                PBLD, PGARDEN, PROAD,                         &
                                PWALL_O_HOR, PCAN_HW_RATIO,                   &
                                PALB_ROOF,                                    &
                                PALB_ROAD, PSVF_ROAD, PALB_WALL, PSVF_WALL,   &
                                PALB_GARDEN, PSVF_GARDEN,                     &
                                PASNOW_ROOF, PASNOW_ROAD,                     &
                                PDN_ROOF, PDF_ROOF, PDN_ROAD, PDF_ROAD,       &
                                PABS_SW_ROOF, PABS_SW_ROAD, PABS_SW_WALL,     &
                                PABS_SW_GARDEN,                               &
                                PABS_SW_SNOW_ROOF, PABS_SW_SNOW_ROAD,         &
                                PREC_SW_ROAD,  PREC_SW_SNOW_ROAD,             &
                                PREC_SW_WALL,                                 &
                                PREC_SW_GARDEN,                               &
                                PDIR_ALB_TOWN, PSCA_ALB_TOWN,                 &
                                PSW_RAD_GARDEN                                ) 
!
!
!*      0.1    declarations of arguments 
!
!
!
REAL, DIMENSION(:), INTENT(IN)    :: PDIR_SW           ! incoming direct solar radiation
REAL, DIMENSION(:), INTENT(IN)    :: PZENITH           ! solar zenithal angle
REAL, DIMENSION(:), INTENT(IN)    :: PSCA_SW           ! scattered incoming solar rad.
REAL, DIMENSION(:), INTENT(IN)    :: PBLD              ! buildings fraction
REAL, DIMENSION(:), INTENT(IN)    :: PGARDEN           ! GARDEN area fraction
REAL, DIMENSION(:), INTENT(IN)    :: PROAD             ! road fraction
REAL, DIMENSION(:), INTENT(IN)    :: PCAN_HW_RATIO     ! canyon    h/W
REAL, DIMENSION(:), INTENT(IN)    :: PWALL_O_HOR       ! wall surf. / hor. surf
REAL, DIMENSION(:), INTENT(IN)    :: PALB_ROOF         ! roof albedo
REAL, DIMENSION(:), INTENT(IN)    :: PALB_ROAD         ! road albedo
REAL, DIMENSION(:), INTENT(IN)    :: PSVF_ROAD         ! road sky view factor
REAL, DIMENSION(:), INTENT(IN)    :: PALB_WALL         ! wall albedo
REAL, DIMENSION(:), INTENT(IN)    :: PSVF_WALL         ! wall sky view factor
REAL, DIMENSION(:), INTENT(IN)    :: PALB_GARDEN       ! GARDEN areas albedo
REAL, DIMENSION(:), INTENT(IN)    :: PSVF_GARDEN       ! GARDEN areas sky view factor
REAL, DIMENSION(:), INTENT(IN)    :: PASNOW_ROOF       ! roof snow albedo
REAL, DIMENSION(:), INTENT(IN)    :: PASNOW_ROAD       ! road snow albedo
REAL, DIMENSION(:), INTENT(IN)    :: PDN_ROOF          ! snow-covered roof fraction
REAL, DIMENSION(:), INTENT(IN)    :: PDF_ROOF          ! snow-free    roof fraction
REAL, DIMENSION(:), INTENT(IN)    :: PDN_ROAD          ! snow-covered road fraction
REAL, DIMENSION(:), INTENT(IN)    :: PDF_ROAD          ! snow-free    road fraction
!
REAL, DIMENSION(:), INTENT(OUT)   :: PABS_SW_ROOF      ! solar radiation absorbed
!                                                      ! by snow-free roofs
REAL, DIMENSION(:), INTENT(OUT)   :: PABS_SW_ROAD      ! solar radiation absorbed
!                                                      ! by snow-free roads
REAL, DIMENSION(:), INTENT(OUT)   :: PABS_SW_WALL      ! solar radiation absorbed
!                                                      ! by walls
REAL, DIMENSION(:), INTENT(OUT)   :: PABS_SW_GARDEN    ! solar radiation absorbed
!                                                      ! by GARDEN areas
REAL, DIMENSION(:), INTENT(OUT)   :: PABS_SW_SNOW_ROOF ! solar radiation absorbed
!                                                      ! by snow-covered roofs
REAL, DIMENSION(:), INTENT(OUT)   :: PABS_SW_SNOW_ROAD ! solar radiation absorbed
!                                                      ! by snow-covered roads
REAL, DIMENSION(:), INTENT(OUT)   :: PREC_SW_ROAD      ! solar radiation received
!                                                      ! by snow-free roads
REAL, DIMENSION(:), INTENT(OUT)   :: PREC_SW_WALL      ! solar radiation received
!                                                      ! by snow-free walls
REAL, DIMENSION(:), INTENT(OUT)   :: PREC_SW_GARDEN    ! solar radiation received
!                                                      ! by GARDEN areas
REAL, DIMENSION(:), INTENT(OUT)   :: PREC_SW_SNOW_ROAD ! solar radiation received
!                                                      ! by snow-covered roads
REAL, DIMENSION(:), INTENT(OUT)   :: PDIR_ALB_TOWN     ! town direct albedo
REAL, DIMENSION(:), INTENT(OUT)   :: PSCA_ALB_TOWN     ! town diffuse albedo
!
REAL, DIMENSION(:), INTENT(OUT)   :: PSW_RAD_GARDEN    ! solar radiation reaching GARDEN areas
!
END SUBROUTINE URBAN_SOLAR_ABS
!
!
! 
END INTERFACE
!
!
!
END MODULE MODI_URBAN_SOLAR_ABS
!
!
!   ##########################################################################
    SUBROUTINE URBAN_SOLAR_ABS(PDIR_SW, PSCA_SW, PZENITH,                    &
                                PBLD, PGARDEN, PROAD,                         &
                                PWALL_O_HOR, PCAN_HW_RATIO,                   &
                                PALB_ROOF,                                    &
                                PALB_ROAD, PSVF_ROAD, PALB_WALL, PSVF_WALL,   &
                                PALB_GARDEN, PSVF_GARDEN,                     &
                                PASNOW_ROOF, PASNOW_ROAD,                     &
                                PDN_ROOF, PDF_ROOF, PDN_ROAD, PDF_ROAD,       &
                                PABS_SW_ROOF, PABS_SW_ROAD, PABS_SW_WALL,     &
                                PABS_SW_GARDEN,                               &
                                PABS_SW_SNOW_ROOF, PABS_SW_SNOW_ROAD,         &
                                PREC_SW_ROAD,  PREC_SW_SNOW_ROAD,             &
                                PREC_SW_WALL,                                 &
                                PREC_SW_GARDEN,                               &
                                PDIR_ALB_TOWN, PSCA_ALB_TOWN,                 &
                                PSW_RAD_GARDEN                                ) 
!   ##########################################################################
!
!!****  *URBAN_SOLAR_ABS*  
!!
!!    PURPOSE
!!    -------
!
!     Computes the solar radiation flux absorbed by roofs, roads and walls.
!     The absorption by roofs is trivial.
!         
!     
!!**  METHOD
!     ------
!
!
!        computation of input solar radiation on each surface
!        ****************************************************
!
!    direct fluxes:
!    -------------
!
!    dir_Rg_road (Wm-2) =   S * 2*theta0/pi
!                         - S *2/tan(zen) * h/W /pi * (1-cos(theta0))
!
!    dir_Rg_wall (Wm-2) =   S / tan(zen) /pi * (1-cos(theta0))
!                         + S * W/h * (1/2 -theta0/pi)
!
!   where zen      is the zenithal angle, from horizon
!         h/W      is the aspect ratio of the canyon
!         S        is the direct solar radiation flux on a horizontal surface
!
!         theta0 = arcsin(min(W/h * tan(zen),1))
!
!   The surfaces will keep (1-a) times these fluxes, and reflect the
!   remaining
!
!    scattered fluxes:
!    ----------------
!
!   sca_Rg_road = sca_Rg * SVF_road
!
!   sca_Rg_wall = sca_Rg * SVF_wall
!
!
!    solar flux and isotropic reflections :
!    ------------------------------------
!
!  after 0 reflection, the absorbed part of the flux is:
!
!      ARg_r(0) = (1-a_r) (sca_Rg_road + dir_Rg_road)
!
!      ARg_w(0) = (1-a_w) (sca_Rg_wall + dir_Rg_wall)
!  
!    and the reflected parts are
!
!      RRg_r(0) = a_r (sca_Rg_road + dir_Rg_road)
!
!      RRg_w(0) = a_w (sca_Rg_wall + dir_Rg_wall)
!
!  after n reflection:
!
!      ARg_r(n) = ARg_r(n-1) + RRg_w(n-1) * (1-  SVF_r)(1-a_r)
!
!      ARg_w(n) = ARg_w(n-1) + RRg_r(n-1) *      SVF_w (1-a_w)
!                            + RRg_w(n-1) * (1-2*SVF_w)(1-a_w)
!
!      RRg_r(n) = (1- SVF_r) a_r RRg_w(n-1)
!
!      RRg_w(n) =     SVF_w  a_w RRg_r(n-1)
!                +(1-2SVF_w) a_w RRg_w(n-1)
!
!
!   i.e.
!                                               n-1
!      ARg_r(n) = ARg_r(0) + (1-  SVF_r)(1-a_r) SUM RRg_w(k)
!                                               k=0
!
!                                               n-1
!      ARg_w(n) = ARg_w(0) +      SVF_w (1-a_w) SUM RRg_r(k)
!                                               k=0
!                                               n-1
!                          + (1-2*SVF_w)(1-a_w) SUM RRg_w(k)
!                                               k=0
!
! with
!
!     n                             n-1
!    SUM RRg_r(k) = (1-  SVF_r) a_r SUM RRg_w(k)      +  RRg_r(0)
!    k=0                            k=0
!
!     n                             n-1
!    SUM RRg_w(k) =      SVF_w  a_w SUM RRg_r(k) 
!    k=0                            k=0
!                                   n-1
!                  +(1-2*SVF_w) a_w SUM RRg_w(k)      +  RRg_w(0)
!                                   k=0
!
!
!   Then
!
!     n                                        n-1
!    SUM RRg_w(k) =  (1-2*SVF_w)       a_w     SUM RRg_w(k)
!    k=0                                       k=0
!                                              n-2
!                  + (1-  SVF_r) SVF_w a_w a_r SUM RRg_w(k) 
!                                              k=0
!
!                  + RRg_w(0) + SVF_w a_w RRg_r(0)
!
!
!
!
!  solving this system, lead after an infinity of reflections/absorptions:
!
!    inf                      RRg_w(0) + SVF_w a_w RRg_r(0)
!    SUM RRg_w(k) = ----------------------------------------------------
!    k=0             1 - (1-2*SVF_w) a_w - (1-  SVF_r) SVF_w a_w a_r
!
!
!    inf            (1-  SVF_r) a_r ( a_w SVF_w RRg_r(0) + RRg_w(0) )
!    SUM RRg_r(k) = ------------------------------------------------------------ + RRg_r(0)
!    k=0             1 - (1-2*SVF_w) a_w - (1-  SVF_r) SVF_w a_w a_r
!
!
! ARg_r(n) and ARg_w(n) follow
!
!
! If snow is present, the albedos in all these formulae (and only these,
! not the final net radiation budget) are modified by the albedo of the
! snow-covered surface.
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
!!                  21/11/00 (V. Masson)  bug in reflections for roads
!!                     12/02 (A. Lemonsu) bug in diagnostic of albedo
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
USE MODD_CSTS,ONLY : XPI
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
!
!
REAL, DIMENSION(:), INTENT(IN)    :: PDIR_SW           ! incoming direct solar radiation
REAL, DIMENSION(:), INTENT(IN)    :: PZENITH           ! solar zenithal angle
REAL, DIMENSION(:), INTENT(IN)    :: PSCA_SW           ! scattered incoming solar rad.
REAL, DIMENSION(:), INTENT(IN)    :: PBLD              ! buildings fraction
REAL, DIMENSION(:), INTENT(IN)    :: PGARDEN           ! GARDEN area fraction
REAL, DIMENSION(:), INTENT(IN)    :: PROAD             ! road fraction
REAL, DIMENSION(:), INTENT(IN)    :: PCAN_HW_RATIO     ! canyon    h/W
REAL, DIMENSION(:), INTENT(IN)    :: PWALL_O_HOR       ! wall surf. / hor. surf
REAL, DIMENSION(:), INTENT(IN)    :: PALB_ROOF         ! roof albedo
REAL, DIMENSION(:), INTENT(IN)    :: PALB_ROAD         ! road albedo
REAL, DIMENSION(:), INTENT(IN)    :: PSVF_ROAD         ! road sky view factor
REAL, DIMENSION(:), INTENT(IN)    :: PALB_WALL         ! wall albedo
REAL, DIMENSION(:), INTENT(IN)    :: PSVF_WALL         ! wall sky view factor
REAL, DIMENSION(:), INTENT(IN)    :: PALB_GARDEN       ! GARDEN areas albedo
REAL, DIMENSION(:), INTENT(IN)    :: PSVF_GARDEN       ! GARDEN areas sky view factor
REAL, DIMENSION(:), INTENT(IN)    :: PASNOW_ROOF       ! roof snow albedo
REAL, DIMENSION(:), INTENT(IN)    :: PASNOW_ROAD       ! road snow albedo
REAL, DIMENSION(:), INTENT(IN)    :: PDN_ROOF          ! snow-covered roof fraction
REAL, DIMENSION(:), INTENT(IN)    :: PDF_ROOF          ! snow-free    roof fraction
REAL, DIMENSION(:), INTENT(IN)    :: PDN_ROAD          ! snow-covered road fraction
REAL, DIMENSION(:), INTENT(IN)    :: PDF_ROAD          ! snow-free    road fraction
!
REAL, DIMENSION(:), INTENT(OUT)   :: PABS_SW_ROOF      ! solar radiation absorbed
!                                                      ! by snow-free roofs
REAL, DIMENSION(:), INTENT(OUT)   :: PABS_SW_ROAD      ! solar radiation absorbed
!                                                      ! by snow-free roads
REAL, DIMENSION(:), INTENT(OUT)   :: PABS_SW_WALL      ! solar radiation absorbed
!                                                      ! by walls
REAL, DIMENSION(:), INTENT(OUT)   :: PABS_SW_GARDEN    ! solar radiation absorbed
!                                                      ! by GARDEN areas
REAL, DIMENSION(:), INTENT(OUT)   :: PABS_SW_SNOW_ROOF ! solar radiation absorbed
!                                                      ! by snow-covered roofs
REAL, DIMENSION(:), INTENT(OUT)   :: PABS_SW_SNOW_ROAD ! solar radiation absorbed
!                                                      ! by snow-covered roads
REAL, DIMENSION(:), INTENT(OUT)   :: PREC_SW_ROAD      ! solar radiation received
!                                                      ! by snow-free roads
REAL, DIMENSION(:), INTENT(OUT)   :: PREC_SW_WALL      ! solar radiation received
!                                                      ! by snow-free walls
REAL, DIMENSION(:), INTENT(OUT)   :: PREC_SW_GARDEN    ! solar radiation received
!                                                      ! by GARDEN areas
REAL, DIMENSION(:), INTENT(OUT)   :: PREC_SW_SNOW_ROAD ! solar radiation received
!                                                      ! by snow-covered roads
REAL, DIMENSION(:), INTENT(OUT)   :: PDIR_ALB_TOWN     ! town direct albedo
REAL, DIMENSION(:), INTENT(OUT)   :: PSCA_ALB_TOWN     ! town diffuse albedo
!
REAL, DIMENSION(:), INTENT(OUT)   :: PSW_RAD_GARDEN    ! solar radiation reaching GARDEN areas
!
!*      0.2    declarations of local variables
!
!                                                           
REAL, DIMENSION(SIZE(PDIR_SW)) :: ZDIR_SW       ! direct and diffuse incoming radiation
REAL, DIMENSION(SIZE(PDIR_SW)) :: ZSCA_SW       ! with a minimum to compute albedo
REAL, DIMENSION(SIZE(PDIR_SW)) :: ZTANZEN       ! tangente of solar zenithal angle
REAL, DIMENSION(SIZE(PDIR_SW)) :: ZTHETA0       ! canyon angle for
!                                               ! which solar
!                                               ! radiation
!                                               ! reaches the road
!
REAL, DIMENSION(SIZE(PDIR_SW)) :: ZAALB_ROAD    ! averaged albedo
REAL, DIMENSION(SIZE(PDIR_SW)) :: ZDIR_SW_ROAD  ! direct radiation reaching
REAL, DIMENSION(SIZE(PDIR_SW)) :: ZDIR_SW_WALL  ! road, wall,
REAL, DIMENSION(SIZE(PDIR_SW)) :: ZDIR_SW_GARDEN! and GARDEN areas
REAL, DIMENSION(SIZE(PDIR_SW)) :: ZSCA_SW_ROAD  ! diffuse radiation reaching
REAL, DIMENSION(SIZE(PDIR_SW)) :: ZSCA_SW_WALL  ! road, wall,
REAL, DIMENSION(SIZE(PDIR_SW)) :: ZSCA_SW_GARDEN! and GARDEN areas
!
REAL, DIMENSION(SIZE(PDIR_SW)) :: ZABS_DIR_SW_ROOF      ! solar radiation
REAL, DIMENSION(SIZE(PDIR_SW)) :: ZABS_DIR_SW_ROAD      ! absorbed by roofs,
REAL, DIMENSION(SIZE(PDIR_SW)) :: ZABS_DIR_SW_WALL      ! road, wall, 
REAL, DIMENSION(SIZE(PDIR_SW)) :: ZABS_DIR_SW_GARDEN    ! GARDEN areas, and snow
REAL, DIMENSION(SIZE(PDIR_SW)) :: ZABS_DIR_SW_SNOW_ROOF ! over roof, wall,
REAL, DIMENSION(SIZE(PDIR_SW)) :: ZABS_DIR_SW_SNOW_ROAD ! and GARDEN areas
REAL, DIMENSION(SIZE(PDIR_SW)) :: ZABS_SCA_SW_ROOF      ! solar radiation
REAL, DIMENSION(SIZE(PDIR_SW)) :: ZABS_SCA_SW_ROAD      ! absorbed by roofs,
REAL, DIMENSION(SIZE(PDIR_SW)) :: ZABS_SCA_SW_WALL      ! road, wall,
REAL, DIMENSION(SIZE(PDIR_SW)) :: ZABS_SCA_SW_GARDEN    ! GARDEN areas, and snow
REAL, DIMENSION(SIZE(PDIR_SW)) :: ZABS_SCA_SW_SNOW_ROOF ! over roof and wall,
REAL, DIMENSION(SIZE(PDIR_SW)) :: ZABS_SCA_SW_SNOW_ROAD ! coming from diffuse rad.
!
REAL, DIMENSION(SIZE(PDIR_SW)) :: ZROAD                 !
REAL, DIMENSION(SIZE(PDIR_SW)) :: ZGARDEN               !
!
INTEGER                        :: JJ, JI                    ! loop index
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_URBAN_SOLAR_ABS:URBAN_SOLAR_ABS',0,ZHOOK_HANDLE)
PABS_SW_ROOF (:) = 0.
PABS_SW_ROAD (:) = 0.
PABS_SW_WALL (:) = 0.
PABS_SW_GARDEN(:) = 0.
PABS_SW_SNOW_ROOF (:) = 0.
PABS_SW_SNOW_ROAD (:) = 0.
!
PREC_SW_ROAD (:) = 0.
PREC_SW_WALL (:) = 0.
PREC_SW_GARDEN(:) = 0.
PREC_SW_SNOW_ROAD (:) = 0.
!
ZDIR_SW = MAX(PDIR_SW,1.E-3)
ZSCA_SW = MAX(PSCA_SW,1.E-3)
!
!
DO JJ=1,SIZE(PROAD)
!
  ZROAD(JJ)   = PROAD(JJ)  / (PROAD(JJ)+PGARDEN(JJ))
  ZGARDEN(JJ) = PGARDEN(JJ)/ (PROAD(JJ)+PGARDEN(JJ))
!
!-------------------------------------------------------------------------------
!
!*      1.     SOLAR RADIATIONS FOR ROOFS
!              --------------------------
!
  ZABS_DIR_SW_ROOF     (JJ) = ZDIR_SW(JJ) * (1. - PALB_ROOF  (JJ))
  ZABS_DIR_SW_SNOW_ROOF(JJ) = ZDIR_SW(JJ) * (1. - PASNOW_ROOF(JJ))
  ZABS_SCA_SW_ROOF     (JJ) = ZSCA_SW(JJ) * (1. - PALB_ROOF  (JJ))
  ZABS_SCA_SW_SNOW_ROOF(JJ) = ZSCA_SW(JJ) * (1. - PASNOW_ROOF(JJ))
!
!-------------------------------------------------------------------------------
!
!*      2.     SOLAR RADIATIONS FOR ROADS AND WALLS
!              ------------------------------------
!
  IF (ABS(0.5*XPI-PZENITH(JJ)) <  1.E-6) THEN
    IF(0.5*XPI-PZENITH(JJ) > 0.)  ZTANZEN(JJ)=TAN(0.5*XPI-1.E-6)
    IF(0.5*XPI-PZENITH(JJ) <= 0.) ZTANZEN(JJ)=TAN(0.5*XPI+1.E-6)
  ELSEIF (ABS(PZENITH(JJ)) <  1.E-6) THEN
    ZTANZEN(JJ)=SIGN(1.,PZENITH(JJ))*TAN(1.E-6)
  ELSE
    ZTANZEN(JJ) = TAN(PZENITH(JJ))
  ENDIF
!
!
  IF (PBLD(JJ) .GT. 0.) THEN
!
!*      2.1    radiation coefficients
!              ----------------------
!
    ZTHETA0(JJ) = ASIN( MIN(ABS( 1./ZTANZEN(JJ))/PCAN_HW_RATIO(JJ), 1. ) )
!
!*      2.2    direct solar radiation received by roads and GARDEN areas
!               -------------------------------------------------------
!
    ZDIR_SW_ROAD (JJ) = (  ZDIR_SW(JJ) * 2. * ZTHETA0(JJ) / XPI                 &
                      - ZDIR_SW(JJ) * 2. * ZTANZEN(JJ) / XPI                 &
                                * PCAN_HW_RATIO(JJ) * (1.-COS(ZTHETA0(JJ)))  ) 
!
   ZDIR_SW_GARDEN(JJ) = ( ZDIR_SW(JJ) * 2. * ZTHETA0(JJ) / XPI                 &
                      - ZDIR_SW(JJ) * 2. * ZTANZEN(JJ) / XPI                 &
                                * PCAN_HW_RATIO(JJ) * (1.-COS(ZTHETA0(JJ)))  ) 
!
!*      2.3    direct solar radiation received by walls
!              ----------------------------------------
!
   ZDIR_SW_WALL(JJ) = (ZDIR_SW(JJ) - (ZDIR_SW_ROAD(JJ)*ZROAD(JJ)+ZDIR_SW_GARDEN(JJ)*ZGARDEN(JJ))) &
                     * 0.5 / PCAN_HW_RATIO(JJ) 
!
  ELSE
!
   ZDIR_SW_ROAD (JJ) = ZDIR_SW(JJ)
   ZDIR_SW_GARDEN(JJ) = ZDIR_SW(JJ)
   ZDIR_SW_WALL (JJ) = 0.
!
  ENDIF
!
!*      2.4    diffuse solar radiation received by roads and GARDEN areas
!              ---------------------------------------------------------
!
  ZSCA_SW_ROAD (JJ) = ZSCA_SW(JJ) * PSVF_ROAD(JJ)
!
  ZSCA_SW_GARDEN(JJ) = ZSCA_SW(JJ) * PSVF_GARDEN(JJ)
!
!*      2.5    diffuse solar radiation received by walls
!              -----------------------------------------
!
  ZSCA_SW_WALL(JJ) = ZSCA_SW(JJ) * PSVF_WALL(JJ)
!
!*      2.6    total solar radiation received by GARDEN areas
!              ---------------------------------------------
!
  PSW_RAD_GARDEN(JJ) = ZDIR_SW_GARDEN(JJ) + ZSCA_SW_GARDEN(JJ)
!
!*      2.7    averaged albedos when snow is present
!              -------------------------------------
!
  ZAALB_ROAD (JJ) =  PDF_ROAD (JJ) * PALB_ROAD   (JJ) &
                 + PDN_ROAD (JJ) * PASNOW_ROAD (JJ) 
!
!
ENDDO
!*      2.8    absorption of direct incoming solar radiation
!              ---------------------------------------------
!
!
CALL SOLAR_REFLECTIONS(ZDIR_SW_ROAD,ZDIR_SW_WALL, ZDIR_SW_GARDEN,      &
                        ZABS_DIR_SW_ROAD, ZABS_DIR_SW_SNOW_ROAD,                 &
                        ZABS_DIR_SW_WALL,                                        &
                        ZABS_DIR_SW_GARDEN                                       ) 
!
!*      2.9    absorption of diffuse incoming solar radiation
!              ----------------------------------------------
!
CALL SOLAR_REFLECTIONS(ZSCA_SW_ROAD,ZSCA_SW_WALL, ZSCA_SW_GARDEN,       &
                        ZABS_SCA_SW_ROAD, ZABS_SCA_SW_SNOW_ROAD,                 &
                        ZABS_SCA_SW_WALL,                                        &
                        ZABS_SCA_SW_GARDEN                                       ) 
!
!-------------------------------------------------------------------------------
!
!*      3.     Town albedo
!              -----------
!
!*      3.1    direct albedo
!              -------------
!
CALL TOWN_ALBEDO(ZDIR_SW,ZABS_DIR_SW_ROOF,ZABS_DIR_SW_SNOW_ROOF,            &
                  ZABS_DIR_SW_ROAD, ZABS_DIR_SW_SNOW_ROAD,ZABS_DIR_SW_WALL,  &
                  ZABS_DIR_SW_GARDEN,                                        &
                  PDIR_ALB_TOWN                                              ) 
!
!*      3.2    direct albedo
!              -------------
!
CALL TOWN_ALBEDO(ZSCA_SW,ZABS_SCA_SW_ROOF,ZABS_SCA_SW_SNOW_ROOF,            &
                  ZABS_SCA_SW_ROAD, ZABS_SCA_SW_SNOW_ROAD,ZABS_SCA_SW_WALL,  &
                  ZABS_SCA_SW_GARDEN,                                        &
                  PSCA_ALB_TOWN                                              ) 
!

!-------------------------------------------------------------------------------
!
!*      4.     Trivial cases
!              -------------
!
WHERE(PDIR_SW(:)==0.)
  ZABS_DIR_SW_ROOF      (:) = 0.
  ZABS_DIR_SW_ROAD      (:) = 0.
  ZABS_DIR_SW_WALL      (:) = 0.
  ZABS_DIR_SW_GARDEN    (:) = 0.
  ZABS_DIR_SW_SNOW_ROOF (:) = 0.
  ZABS_DIR_SW_SNOW_ROAD (:) = 0.
END WHERE
!
WHERE(PSCA_SW(:)==0.)
  ZABS_SCA_SW_ROOF      (:) = 0.
  ZABS_SCA_SW_ROAD      (:) = 0.
  ZABS_SCA_SW_WALL      (:) = 0.
  ZABS_SCA_SW_GARDEN    (:) = 0.
  ZABS_SCA_SW_SNOW_ROOF (:) = 0.
  ZABS_SCA_SW_SNOW_ROAD (:) = 0.
END WHERE
!
!-------------------------------------------------------------------------------
!
DO JJ=1,SIZE(PROAD)
!
!*      5.     Total solar radiation absorbed by each surface
!              ----------------------------------------------
!
! solar radiation absorbed by roofs
!
  PABS_SW_ROOF     (JJ) = ZABS_DIR_SW_ROOF     (JJ) + ZABS_SCA_SW_ROOF     (JJ)
!
! solar radiation absorbed by roads
!
  PABS_SW_ROAD     (JJ) = ZABS_DIR_SW_ROAD     (JJ) + ZABS_SCA_SW_ROAD     (JJ)
!
! solar radiation absorbed by GARDEN areas
!
  PABS_SW_GARDEN   (JJ) = ZABS_DIR_SW_GARDEN   (JJ) + ZABS_SCA_SW_GARDEN   (JJ)
!
! solar radiation absorbed by walls
!
  PABS_SW_WALL     (JJ) = ZABS_DIR_SW_WALL     (JJ) + ZABS_SCA_SW_WALL     (JJ)
!
! solar radiation absorbed by snow on roofs
!
  PABS_SW_SNOW_ROOF (JJ) = ZABS_DIR_SW_SNOW_ROOF (JJ) + ZABS_SCA_SW_SNOW_ROOF (JJ)
!
! solar radiation absorbed by snow on roads
!
  PABS_SW_SNOW_ROAD (JJ) = ZABS_DIR_SW_SNOW_ROAD (JJ) + ZABS_SCA_SW_SNOW_ROAD (JJ)
!
!-------------------------------------------------------------------------------
!
!*      6.     total solar radiation received by roads and GARDEN areas
!              -------------------------------------------------------
!
  PREC_SW_ROAD      (JJ) = PABS_SW_ROAD      (JJ)/(1.-PALB_ROAD   (JJ))
!
  PREC_SW_SNOW_ROAD (JJ) = PABS_SW_SNOW_ROAD (JJ)/(1.-PASNOW_ROAD (JJ))
!
  PREC_SW_WALL      (JJ) = PABS_SW_WALL      (JJ)/(1.-PALB_WALL   (JJ))
!
  PREC_SW_GARDEN    (JJ) = PABS_SW_GARDEN    (JJ)/(1.-PALB_GARDEN (JJ))
!
ENDDO
IF (LHOOK) CALL DR_HOOK('MODI_URBAN_SOLAR_ABS:URBAN_SOLAR_ABS',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
CONTAINS
!
!-------------------------------------------------------------------------------
SUBROUTINE SOLAR_REFLECTIONS(ZSW_ROAD,ZSW_WALL,ZSW_GARDEN,           &
                              ZABS_SW_ROAD,ZABS_SW_SNOW_ROAD,         &
                              ZABS_SW_WALL,                           &
                              ZABS_SW_GARDEN                          ) 
!
REAL, DIMENSION(:), INTENT(IN) :: ZSW_ROAD          ! solar radiation received by road,
REAL, DIMENSION(:), INTENT(IN) :: ZSW_WALL          ! wall, and GARDEN areas 
REAL, DIMENSION(:), INTENT(IN) :: ZSW_GARDEN        ! before reflection
REAL, DIMENSION(:), INTENT(OUT):: ZABS_SW_ROAD      ! solar radiation absorbed by
REAL, DIMENSION(:), INTENT(OUT):: ZABS_SW_SNOW_ROAD ! solar radiation absorbed by
REAL, DIMENSION(:), INTENT(OUT):: ZABS_SW_WALL      ! road, snow over road, and wall 
REAL, DIMENSION(:), INTENT(OUT):: ZABS_SW_GARDEN    ! solar radiation absorbed by
!
REAL, DIMENSION(SIZE(ZSW_ROAD)) :: ZREF0_SW_ROAD    ! first solar reflection
REAL, DIMENSION(SIZE(ZSW_ROAD)) :: ZREF0_SW_WALL    ! against road, wall
REAL, DIMENSION(SIZE(ZSW_ROAD)) :: ZREF0_SW_GARDEN  ! and GARDEN areas
REAL, DIMENSION(SIZE(ZSW_ROAD)) :: ZSREF_SW_ROAD    ! sum of all reflections
REAL, DIMENSION(SIZE(ZSW_ROAD)) :: ZSREF_SW_WALL    ! against road, wall,
REAL, DIMENSION(SIZE(ZSW_ROAD)) :: ZSREF_SW_GARDEN  ! and GARDEN areas
!
REAL, DIMENSION(SIZE(ZSW_ROAD)) :: ZWORK1, ZWORK2, ZDENOM
INTEGER :: JJ
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
IF (LHOOK) CALL DR_HOOK('MODI_URBAN_SOLAR_ABS:SOLAR_REFLECTIONS',0,ZHOOK_HANDLE)
DO JJ=1,SIZE(ZSW_ROAD)
!*      A.     first solar radiation reflection
!              --------------------------------
!
  ZREF0_SW_ROAD(JJ)  = ZAALB_ROAD(JJ)  * ZSW_ROAD(JJ) 
!
  ZREF0_SW_GARDEN(JJ) = PALB_GARDEN(JJ)  * ZSW_GARDEN(JJ)
!
  ZREF0_SW_WALL(JJ)  = PALB_WALL(JJ)   * ZSW_WALL(JJ) 
!
!*      B.     sum of solar radiation reflected
!              --------------------------------
!

  ZDENOM(JJ) = 1. - (1.-2.*PSVF_WALL(JJ)) * PALB_WALL(JJ) &
                - (1. - PSVF_ROAD(JJ))* &
     PSVF_WALL(JJ)*PALB_WALL(JJ)*ZAALB_ROAD(JJ)*ZROAD(JJ) &
                - (1. - PSVF_GARDEN(JJ))* &
     PSVF_WALL(JJ)*PALB_WALL(JJ)*PALB_GARDEN(JJ)*ZGARDEN(JJ) 

 ZWORK1(JJ) = PSVF_WALL(JJ) * PALB_WALL(JJ) * ZROAD(JJ)
 ZWORK2(JJ) = PSVF_WALL(JJ) * PALB_WALL(JJ) * ZGARDEN(JJ)
!
!
  ZSREF_SW_WALL(JJ)  = (  ZREF0_SW_WALL(JJ)   &
                          + ZWORK1(JJ) *ZREF0_SW_ROAD(JJ)   &
                          + ZWORK2(JJ) *ZREF0_SW_GARDEN(JJ)) &
                       / ZDENOM(JJ) 

  ZSREF_SW_ROAD(JJ)  = ( (1.-   PSVF_ROAD(JJ) ) * ZAALB_ROAD(JJ)                     &
                                               * ZREF0_SW_WALL(JJ)                  &
                        +(1.-   PSVF_ROAD(JJ) ) * ZAALB_ROAD(JJ)                     &
                                               * ZWORK1(JJ)                     &
                                               * ZREF0_SW_ROAD(JJ)                  &
                        +(1.-   PSVF_ROAD(JJ) ) * ZAALB_ROAD(JJ)                     &
                                               * ZWORK2(JJ)                        &
                                               * ZREF0_SW_GARDEN(JJ)               )&
                       / ZDENOM(JJ) &
                       + ZREF0_SW_ROAD(JJ)  

  ZSREF_SW_GARDEN(JJ) = ( (1.- PSVF_GARDEN(JJ)) * PALB_GARDEN(JJ)                    &
                                               * ZREF0_SW_WALL(JJ)                  &
                        +(1.-  PSVF_GARDEN(JJ)) * PALB_GARDEN(JJ)                    &
                                               * ZWORK1(JJ)                        &
                                               * ZREF0_SW_ROAD(JJ)                  &
                        +(1.-  PSVF_GARDEN(JJ)) * PALB_GARDEN(JJ)                    &
                                               * ZWORK2(JJ)                    &
                                               * ZREF0_SW_GARDEN(JJ)               )&
                       / ZDENOM(JJ)  &
                       + ZREF0_SW_GARDEN(JJ) 
!
!
!*      C.     total solar radiation received by roads and GARDEN areas
!              -------------------------------------------------------
!
  ZABS_SW_ROAD(JJ)       = (1.-PALB_ROAD(JJ)   )                              &
                         * (   ZSW_ROAD(JJ)                                   &
                           + ZSREF_SW_WALL(JJ)  * (1.- PSVF_ROAD(JJ) ) ) 
!
  ZABS_SW_SNOW_ROAD(JJ)  = (1.-PASNOW_ROAD(JJ) )                              &
                         * (   ZSW_ROAD(JJ)                                   &
                           + ZSREF_SW_WALL(JJ)  * (1.- PSVF_ROAD(JJ) ) ) 
!
  ZABS_SW_GARDEN(JJ)      = (1.-PALB_GARDEN(JJ))                               &
                         * (   ZSW_GARDEN(JJ)                                  &
                           + ZSREF_SW_WALL(JJ)  * (1.- PSVF_GARDEN(JJ)) ) 
!
!
!*      D.     total solar radiation received by walls
!              ---------------------------------------
!
  ZABS_SW_WALL(JJ)      = (1.-PALB_WALL(JJ))                                    &
                        * (   ZSW_WALL(JJ)                                      &
                          + ZSREF_SW_ROAD(JJ)   *        PSVF_WALL(JJ)*ZROAD(JJ)  &
                          + ZSREF_SW_GARDEN(JJ) *        PSVF_WALL(JJ)*ZGARDEN(JJ) &
                          + ZSREF_SW_WALL(JJ)   * (1.-2.*PSVF_WALL(JJ))          ) 
!
ENDDO
IF (LHOOK) CALL DR_HOOK('MODI_URBAN_SOLAR_ABS:SOLAR_REFLECTIONS',1,ZHOOK_HANDLE)
!
END SUBROUTINE SOLAR_REFLECTIONS
!
!-------------------------------------------------------------------------------
!
SUBROUTINE TOWN_ALBEDO(ZSW,ZABS_SW_ROOF,ZABS_SW_SNOW_ROOF,            &
                        ZABS_SW_ROAD, ZABS_SW_SNOW_ROAD,ZABS_SW_WALL,  &
                        ZABS_SW_GARDEN,                                &
                        ZALBEDO                                        ) 
!
REAL, DIMENSION(:), INTENT(IN) :: ZSW               ! incoming solar radiation
REAL, DIMENSION(:), INTENT(IN) :: ZABS_SW_ROOF      ! solar radiation absorbed by roofs
REAL, DIMENSION(:), INTENT(IN) :: ZABS_SW_ROAD      ! solar radiation absorbed by roads
REAL, DIMENSION(:), INTENT(IN) :: ZABS_SW_WALL      ! solar radiation absorbed by walls
REAL, DIMENSION(:), INTENT(IN) :: ZABS_SW_GARDEN     ! solar radiation absorbed by GARDEN areas
REAL, DIMENSION(:), INTENT(IN) :: ZABS_SW_SNOW_ROOF ! solar radiation absorbed by roof snow
REAL, DIMENSION(:), INTENT(IN) :: ZABS_SW_SNOW_ROAD ! solar radiation absorbed by road snow
REAL, DIMENSION(:), INTENT(OUT):: ZALBEDO           ! town averaged albedo

REAL, DIMENSION(SIZE(ZSW))     :: ZSW_UP            ! outgoing solar radiation
INTEGER :: JJ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('MODI_URBAN_SOLAR_ABS:TOWN_ALBEDO',0,ZHOOK_HANDLE)
DO JJ=1,SIZE(ZSW)

  ZSW_UP(JJ) = ZSW(JJ)                                         &
           - ( PBLD(JJ)   *PDF_ROOF(JJ) *ZABS_SW_ROOF(JJ)           &
              +PBLD(JJ)   *PDN_ROOF(JJ) *ZABS_SW_SNOW_ROOF(JJ)      &
              +PROAD(JJ)  *PDF_ROAD(JJ) *ZABS_SW_ROAD (JJ)          &
              +PROAD(JJ)  *PDN_ROAD(JJ) *ZABS_SW_SNOW_ROAD(JJ)      &
              +PGARDEN(JJ) *             ZABS_SW_GARDEN(JJ)         &
              +PWALL_O_HOR(JJ)*ZABS_SW_WALL(JJ)) 
!
  ZALBEDO(JJ)  = ZSW_UP(JJ) / ZSW(JJ)
!
ENDDO
IF (LHOOK) CALL DR_HOOK('MODI_URBAN_SOLAR_ABS:TOWN_ALBEDO',1,ZHOOK_HANDLE)
!
END SUBROUTINE TOWN_ALBEDO
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE URBAN_SOLAR_ABS
