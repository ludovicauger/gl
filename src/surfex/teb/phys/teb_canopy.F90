MODULE MODI_TEB_CANOPY

INTERFACE

SUBROUTINE TEB_CANOPY(KI,KLVL,PZ,PZF,PDZ,PDZF,PBLD,PBLD_HEIGHT,PWALL_O_HOR,PPA,PRHOA,PU,         &
                       PUW_ROAD, PDUWDU_ROAD, PUW_ROOF, PDUWDU_ROOF,                              &
                       PH_ROAD,PH_WALL,PH_ROOF,PE_ROAD,PE_ROOF,PAC_ROAD,                          &
                       PFORC_U,PDFORC_UDU,PFORC_E,PDFORC_EDE,PFORC_T,PDFORC_TDT,PFORC_Q,PDFORC_QDQ) 
!
INTEGER,                  INTENT(IN)    :: KI        ! number of points
INTEGER,                  INTENT(IN)    :: KLVL      ! number of levels in canopy
REAL, DIMENSION(KI,KLVL), INTENT(IN)    :: PZ        ! heights of canopy levels              (m)
REAL, DIMENSION(KI,KLVL), INTENT(IN)    :: PZF       ! heights of bottom of canopy levels    (m)
REAL, DIMENSION(KI,KLVL), INTENT(IN)    :: PDZ       ! depth   of canopy levels              (m)
REAL, DIMENSION(KI,KLVL), INTENT(IN)    :: PDZF      ! depth between canopy levels           (m)
REAL, DIMENSION(KI),      INTENT(IN)    :: PBLD        ! building density                    (-)
REAL, DIMENSION(KI),      INTENT(IN)    :: PBLD_HEIGHT ! building height                     (m)
REAL, DIMENSION(KI),      INTENT(IN)    :: PWALL_O_HOR ! wall surf. / hor. surf.             (-)

REAL, DIMENSION(KI,KLVL), INTENT(IN)    :: PU        ! wind for each canopy layer            (m/s)
!
!
REAL, DIMENSION(KI),      INTENT(IN)    :: PPA       ! air pressure                          (Pa)
REAL, DIMENSION(KI),      INTENT(IN)    :: PRHOA     ! air density                           (kg/m3)
!
REAL, DIMENSION(KI),      INTENT(IN)    :: PUW_ROAD  ! friction flux for road surfaces       (m2/s2)
REAL, DIMENSION(KI),      INTENT(IN)    :: PDUWDU_ROAD  ! derivative of road friction flux   (m/s)
REAL, DIMENSION(KI),      INTENT(IN)    :: PUW_ROOF  ! friction flux for roof surfaces       (m2/s2)
REAL, DIMENSION(KI),      INTENT(IN)    :: PDUWDU_ROOF  ! derivative of roof friction flux   (m/s)
REAL, DIMENSION(KI),      INTENT(IN)    :: PH_ROAD   ! flux of heat for road surfaces        (W/m2)
REAL, DIMENSION(KI),      INTENT(IN)    :: PH_WALL   ! flux of heat for wall surfaces        (W/m2)
REAL, DIMENSION(KI),      INTENT(IN)    :: PH_ROOF   ! flux of heat for roof surfaces        (W/m2)
REAL, DIMENSION(KI),      INTENT(IN)    :: PE_ROAD   ! flux of vapor for road surfaces       (kg/m2/s)
REAL, DIMENSION(KI),      INTENT(IN)    :: PE_ROOF   ! flux of vapor for roof surfaces       (kg/m2/s)
REAL, DIMENSION(KI),      INTENT(IN)    :: PAC_ROAD  ! road aerodynamical conductance        ()
!
REAL, DIMENSION(KI,KLVL), INTENT(OUT)   :: PFORC_U   ! tendency of wind due to canopy drag   (m/s2)
REAL, DIMENSION(KI,KLVL), INTENT(OUT)   :: PDFORC_UDU! formal derivative of the tendency of
!                                                    ! wind due to canopy drag               (1/s)
REAL, DIMENSION(KI,KLVL), INTENT(OUT)   :: PFORC_E   ! tendency of TKE  due to canopy drag   (m2/s3)
REAL, DIMENSION(KI,KLVL), INTENT(OUT)   :: PDFORC_EDE! formal derivative of the tendency of
!                                                    ! TKE  due to canopy drag               (1/s)
REAL, DIMENSION(KI,KLVL), INTENT(OUT)   :: PFORC_T   ! tendency of Temp due to canopy drag   (T/s)
REAL, DIMENSION(KI,KLVL), INTENT(OUT)   :: PDFORC_TDT! formal derivative of the tendency of
!                                                    ! Temp due to canopy drag               (1/s)
REAL, DIMENSION(KI,KLVL), INTENT(OUT)   :: PFORC_Q   ! tendency of Temp due to canopy drag   (kg/m3/s)
REAL, DIMENSION(KI,KLVL), INTENT(OUT)   :: PDFORC_QDQ! formal derivative of the tendency of
!                                                    ! Temp due to canopy drag               (1/s)
!
END SUBROUTINE TEB_CANOPY
!
END INTERFACE
!
END MODULE MODI_TEB_CANOPY
!
!     ###########################################################################
SUBROUTINE TEB_CANOPY(KI,KLVL,PZ,PZF,PDZ,PDZF,PBLD,PBLD_HEIGHT,PWALL_O_HOR,PPA,PRHOA,PU,         &
                       PUW_ROAD, PDUWDU_ROAD, PUW_ROOF, PDUWDU_ROOF,                              &
                       PH_ROAD,PH_WALL,PH_ROOF,PE_ROAD,PE_ROOF,PAC_ROAD,                          &
                       PFORC_U,PDFORC_UDU,PFORC_E,PDFORC_EDE,PFORC_T,PDFORC_TDT,PFORC_Q,PDFORC_QDQ) 
!     ###############################################################################
!
!!****  *TEB_CANOPY_n * - prepares forcing for canopy air model
!!
!!    PURPOSE
!!    -------
!
!!**  METHOD
!!    ------
!!
!!    REFERENCE
!!    ---------
!!      
!!
!!    AUTHOR
!!    ------
!!     V. Masson 
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    07/2006
!!---------------------------------------------------------------
!
!
USE MODD_CSTS,         ONLY : XRD, XCPD, XP00, XG
USE MODD_SURF_PAR,     ONLY : XUNDEF
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
INTEGER,                  INTENT(IN)    :: KI        ! number of points
INTEGER,                  INTENT(IN)    :: KLVL      ! number of levels in canopy
REAL, DIMENSION(KI,KLVL), INTENT(IN)    :: PZ        ! heights of canopy levels              (m)
REAL, DIMENSION(KI,KLVL), INTENT(IN)    :: PZF       ! heights of bottom of canopy levels    (m)
REAL, DIMENSION(KI,KLVL), INTENT(IN)    :: PDZ       ! depth   of canopy levels              (m)
REAL, DIMENSION(KI,KLVL), INTENT(IN)    :: PDZF      ! depth between canopy levels           (m)
REAL, DIMENSION(KI),      INTENT(IN)    :: PBLD        ! building density                    (-)
REAL, DIMENSION(KI),      INTENT(IN)    :: PBLD_HEIGHT ! building height                     (m)
REAL, DIMENSION(KI),      INTENT(IN)    :: PWALL_O_HOR ! wall surf. / hor. surf.             (-)

REAL, DIMENSION(KI,KLVL), INTENT(IN)    :: PU        ! wind for each canopy layer            (m/s)
!
REAL, DIMENSION(KI),      INTENT(IN)    :: PPA       ! air pressure                          (Pa)
REAL, DIMENSION(KI),      INTENT(IN)    :: PRHOA     ! air density                           (kg/m3)
!
REAL, DIMENSION(KI),      INTENT(IN)    :: PUW_ROAD  ! friction flux for road surfaces       (m2/s2)
REAL, DIMENSION(KI),      INTENT(IN)    :: PDUWDU_ROAD  ! derivative of road friction flux   (m/s)
REAL, DIMENSION(KI),      INTENT(IN)    :: PUW_ROOF  ! friction flux for roof surfaces       (m2/s2)
REAL, DIMENSION(KI),      INTENT(IN)    :: PDUWDU_ROOF  ! derivative of roof friction flux   (m/s)
REAL, DIMENSION(KI),      INTENT(IN)    :: PH_ROAD   ! flux of heat for road surfaces        (W/m2)
REAL, DIMENSION(KI),      INTENT(IN)    :: PH_WALL   ! flux of heat for wall surfaces        (W/m2)
REAL, DIMENSION(KI),      INTENT(IN)    :: PH_ROOF   ! flux of heat for roof surfaces        (W/m2)
REAL, DIMENSION(KI),      INTENT(IN)    :: PE_ROAD   ! flux of vapor for road surfaces       (kg/m2/s)
REAL, DIMENSION(KI),      INTENT(IN)    :: PE_ROOF   ! flux of vapor for roof surfaces       (kg/m2/s)
REAL, DIMENSION(KI),      INTENT(IN)    :: PAC_ROAD  ! road aerodynamical conductance        ()
!
REAL, DIMENSION(KI,KLVL), INTENT(OUT)   :: PFORC_U   ! tendency of wind due to canopy drag   (m/s2)
REAL, DIMENSION(KI,KLVL), INTENT(OUT)   :: PDFORC_UDU! formal derivative of the tendency of
!                                                    ! wind due to canopy drag               (1/s)
REAL, DIMENSION(KI,KLVL), INTENT(OUT)   :: PFORC_E   ! tendency of TKE  due to canopy drag   (m2/s3)
REAL, DIMENSION(KI,KLVL), INTENT(OUT)   :: PDFORC_EDE! formal derivative of the tendency of
!                                                    ! TKE  due to canopy drag               (1/s)
REAL, DIMENSION(KI,KLVL), INTENT(OUT)   :: PFORC_T   ! tendency of Temp due to canopy drag   (T/s)
REAL, DIMENSION(KI,KLVL), INTENT(OUT)   :: PDFORC_TDT! formal derivative of the tendency of
!                                                    ! Temp due to canopy drag               (1/s)
REAL, DIMENSION(KI,KLVL), INTENT(OUT)   :: PFORC_Q   ! tendency of Temp due to canopy drag   (kg/m3/s)
REAL, DIMENSION(KI,KLVL), INTENT(OUT)   :: PDFORC_QDQ! formal derivative of the tendency of
!                                                    ! Temp due to canopy drag               (1/s)
!
!*      0.2    declarations of local variables
!
INTEGER                  :: JLAYER    ! loop counter on canopy heights
!         
REAL, DIMENSION(KI,KLVL) :: ZCDRAG    ! drag coefficient in canopy
REAL, DIMENSION(KI)      :: ZHOR_DRAG ! horizontal drag force at canopy top
REAL, DIMENSION(KI,KLVL) :: ZSH       ! horizontal surface of building
                                      ! (road&roof) for each canopy level
REAL, DIMENSION(KI,KLVL) :: ZSV       ! vertical surface of building
                                      ! (walls) for each canopy level
REAL, DIMENSION(KI,KLVL) :: ZAIRVOL   ! Fraction of air for each canopy level total volume
REAL, DIMENSION(KI,KLVL) :: ZP        ! pressure              at full levels
REAL, DIMENSION(KI,KLVL) :: ZEXN      ! Exner function        at full levels
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------------
!
!*      1.     Computations of canopy grid characteristics
!              -------------------------------------------
!
!
!*      1.2    Proportion of horizontal surfaces for each canopy level
!
IF (LHOOK) CALL DR_HOOK('MODI_TEB_CANOPY:TEB_CANOPY',0,ZHOOK_HANDLE)
ZSH(:,:) = 0.
ZSH(:,1) = (1.-PBLD(:))
!
WHERE(PZF(:,2)>=PBLD_HEIGHT(:)) ZSH(:,2) = PBLD(:) ! the roofs cannot be at the same level as roads
DO JLAYER=2,KLVL-1
  WHERE(PZF(:,JLAYER)<PBLD_HEIGHT(:) .AND. PZF(:,JLAYER+1)>=PBLD_HEIGHT(:)) &
   ZSH(:,JLAYER) = PBLD(:) 
END DO
WHERE(PZF(:,KLVL)<PBLD_HEIGHT(:)) ZSH(:,KLVL) = PBLD(:)
!
!*      1.3    Proportion of vertical   surfaces for each canopy level
!
!
ZSV(:,:) = 0.
DO JLAYER=1,KLVL-1
  WHERE(PZF(:,JLAYER)<PBLD_HEIGHT(:)) &
   ZSV(:,JLAYER) = PDZ(:,JLAYER) / PBLD_HEIGHT(:) * PWALL_O_HOR(:) 
  WHERE(PZF(:,JLAYER)<PBLD_HEIGHT(:) .AND. PZF(:,JLAYER+1)>PBLD_HEIGHT(:)) &
   ZSV(:,JLAYER) = (PBLD_HEIGHT(:)-PZF(:,JLAYER)) / PBLD_HEIGHT(:) * PWALL_O_HOR(:) 
END DO
!
!*      1.4    No building volume
!
! * in order to take into account building volume, further developments must be
!   done in the atmospheric model.
!   If these changes are not done, to take into account building volume in the
!   present routine alone would not be energetically coeherent (there would be
!   too much energy release for heat and vapor or consumed for wind).
!
ZAIRVOL = 1.
!
!-------------------------------------------------------------------------------------
!
!*      2.     Computations of wind tendency due to canopy drag
!              ------------------------------------------------
!
PFORC_U    = 0.
PDFORC_UDU = 0.
!
!
! Ext = - Cdrag  * u- * u- * Sv/Vair        vertical surfaces or trees
!       - u'w'(roof)       * Sh/Vair        horizontal surfaces (except road)
!       - u'w'(road)       * Sh/Vair        horizontal surfaces (road)
!
! with Vair = Vair/Vtot * Vtot = (Vair/Vtot) * Stot * Dz
! and  Sv/Vair = (Sv/Stot) * Stot/Vair = (Sv/Stot) / (Vair/Vtot) / Dz
! and  Sh/Vair = (Sh/Stot) * Stot/Vair = (Sv/Stot) / (Vair/Vtot) / Dz
!
!* Note that for the time being, air is assumed to occupy all the space of the grid
! (buildings have no volume), so that Vair = Vtot
!
!
!*      2.1    Drag coefficient by walls
!              -------------------------
!
ZCDRAG(:,:) = 0.40 !0.10
!
!*      2.2    Drag force by wall surfaces
!              ---------------------------
!
!* drag force by vertical surfaces
!
PFORC_U(:,:) = PFORC_U    -      ZCDRAG(:,:)*PU(:,:)**2 * ZSV(:,:)/ZAIRVOL(:,:)/PDZ(:,:)
PDFORC_UDU   = PDFORC_UDU - 2. * ZCDRAG(:,:)*PU(:,:)    * ZSV(:,:)/ZAIRVOL(:,:)/PDZ(:,:)
!
!
!*      2.3    Drag force by roof surfaces
!              ---------------------------
!
!* drag force by horizontal surfaces
!
DO JLAYER=2,KLVL
  ZHOR_DRAG(:)         = PUW_ROOF(:) * ZSH(:,JLAYER)/ZAIRVOL(:,JLAYER)/PDZ(:,JLAYER)
  PFORC_U(:,JLAYER)    = PFORC_U(:,JLAYER) + ZHOR_DRAG(:)
  PDFORC_UDU(:,JLAYER) = PDFORC_UDU(:,JLAYER) + PDUWDU_ROOF(:) * ZSH(:,JLAYER)/ZAIRVOL(:,JLAYER)/PDZ(:,JLAYER)
END DO
!
!*      2.4    Drag force by road surfaces
!              ---------------------------
!
!PFORC_U(:,1)    = PUW_ROAD(:) / PDZ(:,1) * ZSH(:,1)
PFORC_U(:,1)    = PFORC_U(:,1)    + PUW_ROAD(:) / PDZ(:,1) * ZSH(:,1)
PDFORC_UDU(:,1) = PDFORC_UDU(:,1) + PDUWDU_ROAD(:) * ZSH(:,1)/PDZ(:,1)

!-------------------------------------------------------------------------------------
!
!*      3.     Computations of TKE  tendency due to canopy drag
!              ------------------------------------------------
!
!
!* Tendency due to drag for TKE
!
PFORC_E(:,:) = 0.
PDFORC_EDE(:,:) = 0.
!
!
!*      3.1    Creation of TKE by wall surfaces
!              --------------------------------
!
! Ext = + Cd * u+^3  * Sv/Vair        vertical surfaces or trees
!
! with Vair = Vair/Vtot * Vtot = (Vair/Vtot) * Stot * Dz
! and  Sv/Vair = (Sv/Stot) * Stot/Vair = (Sv/Stot) / (Vair/Vtot) / Dz
!
PFORC_E    = PFORC_E    + ZCDRAG(:,:)*PU(:,:)**3 * ZSV(:,:)/ZAIRVOL(:,:)/PDZ(:,:)
PDFORC_EDE = PDFORC_EDE + 0.
!
!-------------------------------------------------------------------------------------
!
!*      4.     Computations of potential temperature tendency due to canopy drag
!              -----------------------------------------------------------------
!
!
PFORC_T(:,:) = 0.
PDFORC_TDT(:,:) = 0.
!
!
!*      4.1    Heating from the road surface flux
!              ----------------------------------
!
!* surface flux
!
!
PFORC_T(:,1)    = PH_ROAD / XCPD / PRHOA / PDZ(:,1) * ZSH(:,1)
PDFORC_TDT(:,1) = PDFORC_TDT(:,1) - PAC_ROAD(:)
!
!
!*      4.2    Heating from the walls surface flux
!              -----------------------------------
!
DO JLAYER=1,KLVL
  PFORC_T(:,JLAYER) = PFORC_T(:,JLAYER) + PH_WALL / XCPD / PRHOA * ZSV(:,JLAYER)/ZAIRVOL(:,JLAYER)/PDZ(:,JLAYER)
  PDFORC_TDT(:,JLAYER) = PDFORC_TDT(:,JLAYER) + 0.
END DO
!
!*      4.3    Heating from the roof surface flux
!              ----------------------------------
!
DO JLAYER=2,KLVL
  PFORC_T(:,JLAYER)    = PFORC_T(:,JLAYER) + PH_ROOF / XCPD / PRHOA * ZSH(:,JLAYER)/ZAIRVOL(:,JLAYER)/PDZ(:,JLAYER)
  PDFORC_TDT(:,JLAYER) = PDFORC_TDT(:,JLAYER) + 0.
END DO
!
!-------------------------------------------------------------------------------------
!
!*      5.     Conversion into temperature tendency
!              ------------------------------------
!
DO JLAYER=1,KLVL
  ZP(:,JLAYER) = PPA(:) + XG * PRHOA(:) * (PZ(:,KLVL) - PZ(:,JLAYER))
END DO
ZEXN = (ZP/XP00)**(XRD/XCPD)
!
PFORC_T    = PFORC_T    * ZEXN
PDFORC_TDT = PDFORC_TDT * ZEXN
!
!-------------------------------------------------------------------------------------
!
!*      6.     Computations of humidity tendency due to canopy
!              -----------------------------------------------
!
!
PFORC_Q(:,:) = 0.
PDFORC_QDQ(:,:) = 0.
!
!
!*      4.1    Evaporation from the road surface flux
!              --------------------------------------
!
!* surface flux
!
!
PFORC_Q(:,1)    = PE_ROAD / PDZ(:,1) * ZSH(:,1)
PDFORC_QDQ(:,1) = PDFORC_QDQ(:,1) + 0.
!
!*      4.2    Evaporation from the roof surface flux
!              --------------------------------------
!
DO JLAYER=2,KLVL
  PFORC_Q(:,JLAYER)    = PFORC_Q(:,JLAYER) + PE_ROOF * ZSH(:,JLAYER)/ZAIRVOL(:,JLAYER)/PDZ(:,JLAYER)
  PDFORC_QDQ(:,JLAYER) = PDFORC_QDQ(:,JLAYER) + 0.
END DO
IF (LHOOK) CALL DR_HOOK('MODI_TEB_CANOPY:TEB_CANOPY',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------------
!
END SUBROUTINE TEB_CANOPY


