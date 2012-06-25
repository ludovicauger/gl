!     ######spl
      MODULE MODI_E_BUDGET
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ####################
!
!
!
INTERFACE
!
!
!
      SUBROUTINE E_BUDGET(HISBA, HSNOW_ISBA,                                   &
                          PUREF, PPEW_A_COEF, PPEW_B_COEF,                     &
                          PPET_A_COEF, PPEQ_A_COEF, PPET_B_COEF, PPEQ_B_COEF,  &
                          PVMOD, PCD,                                          &
                          PTG, PTSTEP, PSNOWALBM,                              &
                          PSW_RAD, PLW_RAD, PTA, PQA, PPS, PRHOA,              &
                          PEXNS, PEXNA, PCPS, PLVTT, PLSTT,                    &
                          PVEG, PHUG, PHUI, PHV, PEMIS, PALB, PRA,             &
                          PCT, PPSN, PPSNV, PPSNG,                             &
                          PGRNDFLUX, PSMELTFLUX, PSNOW_THRUFAL,                &
                          PD_G, PSOILCONDZ, PSOILHCAPZ,                        &
                          PALBT, PEMIST, PQSAT, PDQSAT,                        &
                          PFROZEN1, PTDEEP, PGAMMAT,                           &
                          PTA_IC, PQA_IC, PVMOD_IC,                            &
                          PSNOWFREE_ALB_VEG, PPSNV_A,PSNOWFREE_ALB_SOIL,       &
                          PFFG, PFFV, PFF, PFALB                               )
!
!
!*      0.1    declarations of arguments
!
!
!
CHARACTER(LEN=*),   INTENT(IN)   :: HISBA   ! type of soil (Force-Restore OR Diffusion)
!                                           ! '2-L'
!                                           ! '3-L'
!                                           ! 'DIF'   ISBA-DF
!
CHARACTER(LEN=*),    INTENT(IN)  :: HSNOW_ISBA ! 'DEF' = Default F-R snow scheme
!                                              !         (Douville et al. 1995)
!                                              ! '3-L' = 3-L snow scheme (option)
!                                              !         (Boone and Etchevers 2000)
!
REAL, DIMENSION(:), INTENT(IN)   :: PUREF       ! reference height of the wind
REAL, DIMENSION(:), INTENT(IN)   :: PSNOWALBM
!                                     prognostic variables at time 't-dt'
!                                     PSNOWALBM = albedo of the snow
!
!
REAL, INTENT(IN)                 :: PTSTEP
!                                   timestep of the integration
!
REAL, DIMENSION(:), INTENT (IN)  :: PSW_RAD, PLW_RAD, PPS, PRHOA, PTA, PQA, PCD, PVMOD
!                                     PSW_RAD = incoming solar radiation
!                                     PLW_RAD = atmospheric infrared radiation
!                                     PRHOA = near-ground air density
!                                     PPS = surface pressure
!                                     PTA = near-ground air temperature
!                                     PQA = near-ground air specific humidity
!                                     PCD = drag coefficient
!                                     PVMOD = wind speed
!
! implicit atmospheric coupling coefficients: (flux-form)
!
REAL, DIMENSION(:), INTENT(IN)  :: PPEW_A_COEF, PPEW_B_COEF,                   &
                                   PPET_A_COEF, PPEQ_A_COEF, PPET_B_COEF,      &
                                   PPEQ_B_COEF
!                                  PPEW_A_COEF = wind coefficient
!                                  PPEW_B_COEF = wind coefficient
!                                  PPET_A_COEF = A-air temperature coefficient
!                                  PPET_B_COEF = B-air temperature coefficient
!                                  PPEQ_A_COEF = A-air specific humidity coefficient
!                                  PPEQ_B_COEF = B-air specific humidity coefficient
!
REAL, DIMENSION(:), INTENT(IN)   :: PEXNS, PEXNA
REAL, DIMENSION(:), INTENT(IN)   :: PVEG, PHUG, PHUI, PHV
REAL, DIMENSION(:), INTENT(IN)   :: PEMIS, PALB, PCT, PPSN
REAL, DIMENSION(:), INTENT(IN)   :: PPSNV, PPSNG
!                                     PVEG = fraction of vegetation
!                                     PHUG = relative humidity of the soil
!                                     PHV = Halstead coefficient
!                                     PEMIS = emissivity
!                                     PALB = albedo
!                                     PCT = area-averaged heat capacity
!                                     PPSN = grid fraction covered by snow
!                                     PPSNV = fraction of the vegetation covered by snow
!                                     PPSNG = fraction of the ground covered by snow 
!
REAL, DIMENSION(:), INTENT(IN)     :: PFROZEN1
!                                     PFROZEN1 = ice fraction in supurficial soil
!
REAL, DIMENSION(:), INTENT(IN)     :: PTDEEP, PGAMMAT
!                                     PTDEEP   = Deep soil temperature (prescribed)
!                                                which models heating/cooling from
!                                                below the diurnal wave penetration
!                                                (surface temperature) depth.
!                                     PGAMMAT  = Deep soil heat transfer coefficient:
!                                                assuming homogeneous soil so that
!                                                this can be prescribed in units of 
!                                                (1/days): associated time scale with
!                                                PTDEEP.
!
REAL, DIMENSION(:), INTENT(IN)      :: PGRNDFLUX, PSMELTFLUX, PSNOW_THRUFAL 
!                                      PGRNDFLUX = soil/snow interface flux (W/m2) using
!                                                  ISBA-SNOW3L option
!                                      PSMELTFLUX= soil/snow interface flux (W/m2) using
!                                                  ISBA-SNOW3L option: when last traces of snow melt
!                                      PSNOW_THRUFAL  = snow runoff/melt leaving pack and available
!                                                  at the surface for runoff or infiltration
!                                                  [kg/(m2 s)]
!
REAL, DIMENSION(:,:), INTENT(IN)    :: PD_G, PSOILCONDZ, PSOILHCAPZ  
!                                      PD_G      = Depth of bottom of Soil layers (m)
!				       PSOILCONDZ= ISBA-DF Soil conductivity profile  [W/(m K)]
!				       PSOILHCAPZ=ISBA-DF Soil heat capacity profile [J/(m3 K)]

REAL, DIMENSION(:),  INTENT(IN)     :: PSNOWFREE_ALB_VEG  !snow free albedo of vegetation for EBA option
REAL, DIMENSION(:),  INTENT(IN)     :: PSNOWFREE_ALB_SOIL !snow free albedo of soil for EBA option
REAL, DIMENSION(:),  INTENT(IN)     :: PPSNV_A            !fraction of the the vegetation covered by snow for EBA scheme
!
REAL, DIMENSION(:), INTENT (OUT)   :: PQA_IC, PTA_IC, PVMOD_IC
!                                     PTA_IC = near-ground air temperature
!                                     PQA_IC = near-ground air specific humidity
!                                     PVMOD_IC = near-ground wind speed
!                                           (modified if implicit coupling with
!                                            atmosphere used)
!
REAL, DIMENSION(:), INTENT(INOUT)   :: PRA
!                                     PRA = aerodynamic surface resistance for
!                                           heat transfers
!
REAL, DIMENSION(:,:), INTENT(INOUT):: PTG
!                                     PTG    = soil temperature profile (K)
!
REAL, DIMENSION(:), INTENT(INOUT)  :: PCPS
!                                     PCPS   =  heat capacity at surface
!
REAL, DIMENSION(:), INTENT(OUT)  :: PALBT, PEMIST, PDQSAT
!                                     PALBT  = averaged albedo
!                                     PEMIST = averaged emissivity
!                                     PDQSAT = saturation vapor humidity derivative
REAL, DIMENSION(:), INTENT(IN)   :: PQSAT
!                                     PQSAT  = saturation vapor humidity
!
REAL, DIMENSION(:), INTENT(IN)   :: PFFV, PFF, PFFG, PFALB
!                                   PFFG = Floodplain fraction over ground
!                                   PFFV = Floodplain fraction over vegetation
!                                   PFF  = Floodplain fraction at the surface
!                                   PFALB = Floodplain albedo
!
REAL, DIMENSION(:), INTENT(INOUT)  :: PLSTT, PLVTT
!
END SUBROUTINE E_BUDGET
!
!
!
END INTERFACE
!
!
! 
END MODULE MODI_E_BUDGET
!     ######spl
      SUBROUTINE E_BUDGET(HISBA, HSNOW_ISBA,                                   &
                          PUREF, PPEW_A_COEF, PPEW_B_COEF,                     &
                          PPET_A_COEF, PPEQ_A_COEF, PPET_B_COEF, PPEQ_B_COEF,  &
                          PVMOD, PCD,                                          &
                          PTG, PTSTEP, PSNOWALBM,                              &
                          PSW_RAD, PLW_RAD, PTA, PQA, PPS, PRHOA,              &
                          PEXNS, PEXNA, PCPS, PLVTT, PLSTT,                    &
                          PVEG, PHUG, PHUI, PHV, PEMIS, PALB, PRA,             &
                          PCT, PPSN, PPSNV, PPSNG,                             &
                          PGRNDFLUX, PSMELTFLUX, PSNOW_THRUFAL,                &
                          PD_G, PSOILCONDZ, PSOILHCAPZ,                        &
                          PALBT, PEMIST, PQSAT, PDQSAT,                        &
                          PFROZEN1, PTDEEP, PGAMMAT,                           &
                          PTA_IC, PQA_IC, PVMOD_IC,                            &
                          PSNOWFREE_ALB_VEG, PPSNV_A,PSNOWFREE_ALB_SOIL,       &
                          PFFG, PFFV, PFF, PFALB                              )
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##########################################################################
!
!!****  *E_BUDGET*  
!!
!!    PURPOSE
!!    -------
!
!     Calculates the evolution of the surface and deep-soil temperature
!     (i.e., Ts and T2), as well as all the surface fluxes.
!         
!     
!!**  METHOD
!!    ------
!
!     1- find the grid-averaged albedo, emissivity, and roughness length
!     2- compute the za, zb, and zc terms involved in the numerical
!        resolution of the equations for Ts and T2.
!     3- find Ts(t) and T2(t).
!     4- derive the surface fluxes.
!
!!    EXTERNAL
!!    --------
!!
!!    none
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------ 
!!
!!
!!      
!!    REFERENCE
!!    ---------
!!
!!    Noilhan and Planton (1989)
!!    Belair (1995)
!!      
!!    AUTHOR
!!    ------
!!
!!	S. Belair           * Meteo-France *
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    14/03/95 
!!      (J.Stein)   15/11/95 use the wind components in the flux computation
!!      (J.Noilhan) 15/03/96 use the potential temperature instead of the
!!                           temperature for the heat flux computation 
!!      (J.Stein)   27/03/96 use only H and LE in the soil scheme
!!      (A.Boone, V.Masson)  28/08/98 splits the routine in two for C02 computations
!!      (A.Boone)   15/03/99 Soil ice tendencies calculated here: heating/cooling
!!                           affects surface and deep soil temperatures.
!!      (A. Boone, V. Masson) 01/2003 Externalization
!!      (E. Martin)          07/05 implicit coupling (coeff ZA,ZB,ZC)
!!      (P. Le Moigne)       07/05 dependence on qs for cp
!!      (B. Decharme)        05/08 Add floodplains dependencies
!!      (B. Decharme)        01/09 optional deep soil temperature as in Arpege
!!      (R. Hamdi)           01/09 Cp and L are not constants (As in ALADIN)
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
USE MODD_CSTS,       ONLY : XLVTT, XLSTT, XSTEFAN, XCPD, XPI, XDAY, &
                            XTT, XCL, XCPV, XCI
USE MODD_SURF_PAR,   ONLY : XUNDEF
USE MODD_SNOW_PAR,   ONLY : XEMISSN, XEMCRIN
USE MODD_WATER_PAR,  ONLY : XEMISWAT
!
USE MODD_ISBA_n,     ONLY : LTEMP_ARP, LFLOOD
USE MODD_SURF_ATM,   ONLY : LCPL_ARP, LQVNPLUS
!
USE MODE_THERMOS
!
USE MODI_SOIL_HEATDIF 
USE MODI_SOIL_TEMP_ARP
USE MODI_WIND_THRESHOLD
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
!
!
CHARACTER(LEN=*),   INTENT(IN)   :: HISBA   ! type of soil (Force-Restore OR Diffusion)
!                                           ! '2-L'
!                                           ! '3-L'
!                                           ! 'DIF'   ISBA-DF
!
CHARACTER(LEN=*),    INTENT(IN)  :: HSNOW_ISBA ! 'DEF' = Default F-R snow scheme
!                                              !         (Douville et al. 1995)
!                                              ! '3-L' = 3-L snow scheme (option)
!                                              !         (Boone and Etchevers 2000)
!
REAL, DIMENSION(:), INTENT(IN)   :: PUREF       ! reference height of the wind
REAL, DIMENSION(:), INTENT(IN)   :: PSNOWALBM
!                                     prognostic variables at time 't-dt'
!                                     PSNOWALBM = albedo of the snow
!
!
REAL, INTENT(IN)                 :: PTSTEP
!                                   timestep of the integration
!
REAL, DIMENSION(:), INTENT (IN)  :: PSW_RAD, PLW_RAD, PPS, PRHOA, PTA, PQA, PCD, PVMOD
!                                     PSW_RAD = incoming solar radiation
!                                     PLW_RAD = atmospheric infrared radiation
!                                     PRHOA = near-ground air density
!                                     PPS = surface pressure
!                                     PTA = near-ground air temperature
!                                     PQA = near-ground air specific humidity
!                                     PCD = drag coefficient
!                                     PVMOD = wind speed
!
! implicit atmospheric coupling coefficients:
!
REAL, DIMENSION(:), INTENT(IN)  :: PPEW_A_COEF, PPEW_B_COEF,                   &
                                   PPET_A_COEF, PPEQ_A_COEF, PPET_B_COEF,      &
                                   PPEQ_B_COEF
!                                  PPEW_A_COEF = A-wind coefficient
!                                  PPEW_B_COEF = B-wind coefficient
!                                  PPET_A_COEF = A-air temperature coefficient
!                                  PPET_B_COEF = B-air temperature coefficient
!                                  PPEQ_A_COEF = A-air specific humidity coefficient
!                                  PPEQ_B_COEF = B-air specific humidity coefficient
!
REAL, DIMENSION(:), INTENT(IN)   :: PEXNS, PEXNA
REAL, DIMENSION(:), INTENT(IN)   :: PVEG, PHUG, PHUI, PHV
REAL, DIMENSION(:), INTENT(IN)   :: PEMIS, PALB, PCT, PPSN
REAL, DIMENSION(:), INTENT(IN)   :: PPSNV, PPSNG
!                                     PVEG = fraction of vegetation
!                                     PHUG = relative humidity of the soil
!                                     PHV = Halstead coefficient
!                                     PEMIS = emissivity
!                                     PALB = albedo
!                                     PCT = area-averaged heat capacity
!                                     PPSN = grid fraction covered by snow
!                                     PPSNV = fraction of the vegetation covered by snow
!                                     PPSNG = fraction of the ground covered by snow 
!
REAL, DIMENSION(:), INTENT(IN)     :: PFROZEN1
!                                     PFROZEN1 = ice fraction in supurficial soil
!
REAL, DIMENSION(:), INTENT(IN)     :: PTDEEP, PGAMMAT
!                                     PTDEEP   = Deep soil temperature (prescribed)
!                                                which models heating/cooling from
!                                                below the diurnal wave penetration
!                                                (surface temperature) depth.
!                                     PGAMMAT  = Deep soil heat transfer coefficient:
!                                                assuming homogeneous soil so that
!                                                this can be prescribed in units of 
!                                                (1/days): associated time scale with
!                                                PTDEEP.
!
REAL, DIMENSION(:), INTENT(IN)      :: PGRNDFLUX, PSMELTFLUX, PSNOW_THRUFAL 
!                                      PGRNDFLUX = soil/snow interface flux (W/m2) using
!                                                  ISBA-SNOW3L option
!                                      PSMELTFLUX= soil/snow interface flux (W/m2) using
!                                                  ISBA-SNOW3L option: when last traces of snow melt
!                                      PSNOW_THRUFAL  = snow runoff/melt leaving pack and available
!                                                  at the surface for runoff or infiltration
!                                                  [kg/(m2 s)]
!
REAL, DIMENSION(:,:), INTENT(IN)    :: PD_G,  PSOILCONDZ, PSOILHCAPZ
!                                      PD_G      = Depth of bottom of Soil layers (m)
!				       PSOILCONDZ= ISBA-DF Soil conductivity profile  [W/(m K)]
!				       PSOILHCAPZ=ISBA-DF Soil heat capacity profile [J/(m3 K)]
!
REAL, DIMENSION(:), INTENT(IN)      :: PSNOWFREE_ALB_VEG  !snow free albedo of vegetation for EBA
REAL, DIMENSION(:), INTENT(IN)      :: PSNOWFREE_ALB_SOIL !snow free albedo of soil for EBA option
REAL, DIMENSION(:), INTENT(IN)      :: PPSNV_A !fraction of the the vegetation covered by snow for EBA scheme
!
REAL, DIMENSION(:), INTENT (OUT)   :: PQA_IC, PTA_IC, PVMOD_IC
!                                     PTA_IC = near-ground air temperature
!                                     PQA_IC = near-ground air specific humidity
!                                     PVMOD_IC = near-ground wind speed
!                                           (modified if implicit coupling with
!                                            atmosphere used)
!
REAL, DIMENSION(:), INTENT(INOUT)   :: PRA
!                                     PRA = aerodynamic surface resistance for
!                                           heat transfers
!
REAL, DIMENSION(:,:), INTENT(INOUT):: PTG
!                                     PTG    = soil temperature profile (K)
!
REAL, DIMENSION(:), INTENT(INOUT)  :: PCPS
!                                     PCPS   =  heat capacity at surface
!
REAL, DIMENSION(:), INTENT(OUT)  :: PALBT, PEMIST, PDQSAT
!                                     PALBT  = averaged albedo
!                                     PEMIST = averaged emissivity
!                                     PDQSAT = saturation vapor humidity derivative
REAL, DIMENSION(:), INTENT(IN)   :: PQSAT
!                                     PQSAT  = saturation vapor humidity
!
REAL, DIMENSION(:), INTENT(IN)   :: PFFV, PFF, PFFG, PFALB
!                                   PFFG = Floodplain fraction over ground
!                                   PFFV = Floodplain fraction over vegetation
!                                   PFF  = Floodplain fraction at the surface
!                                   PFALB = Floodplain albedo
!
REAL, DIMENSION(:), INTENT(INOUT)  :: PLSTT, PLVTT
!
!
!*      0.2    declarations of local variables
!
!
REAL, DIMENSION(SIZE(PALB)) ::   ZRORA,                        &
!                                             rhoa / ra
!
                                ZA,ZB,ZC
!                                             terms for the calculation of Ts(t)
!
! ISBA-DF:
!
REAL, DIMENSION(SIZE(PALB)) ::  ZCONDAVG, ZTERM2, ZTERM1
!
! implicit atmospheric coupling coefficients: (modified-form)
!
REAL, DIMENSION(SIZE(PALB)) :: ZPEW_A_COEF, ZPEW_B_COEF,                   &
                               ZPET_A_COEF, ZPEQ_A_COEF, ZPET_B_COEF,      &
                               ZPEQ_B_COEF, Z_CCOEF, ZHUMS, ZHUMA, ZLAVG
!                              ZPEW_A_COEF = A-wind coefficient
!                              ZPEW_B_COEF = B-wind coefficient
!                              ZPET_A_COEF = A-air temperature coefficient
!                              ZPET_B_COEF = B-air temperature coefficient
!                              ZPEQ_A_COEF = A-air specific humidity coefficient
!                              ZPEQ_B_COEF = B-air specific humidity coefficient
!                              Z_CCOEF     = C-working variable
!
REAL, DIMENSION(SIZE(PALB)) :: ZUSTAR2, ZVMOD, ZFF
!                              ZUSTAR2 = friction
!                              ZVMOD   = wind modulus
!                              ZFF     = Effective flood vraction if ISBA-ES
REAL, DIMENSION(SIZE(PALB)) :: ZXCPV_XCL_AVG, ZPTG_OLD
!
!-------------------------------------------------------------------------------
!
!*       0.     Initialization:
!               ---------------
!
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('E_BUDGET',0,ZHOOK_HANDLE)
ZCONDAVG(:)  = 0.0
ZTERM2(:)    = 0.0
ZTERM1(:)    = 0.0
ZPTG_OLD(:)  = PTG(:,1)
!
!-------------------------------------------------------------------------------
! 
!*       1.     COEFFICIENTS FOR THE TIME INTEGRATION OF  TS 
!               --------------------------------------------
!
!
!                                              function dqsat(Ts,ps)
!
PDQSAT(:) = DQSAT(PTG(:,1),PPS(:),PQSAT(:))
!                                              function zrsra
!
! Modify flux-form implicit coupling coefficients:
! - wind components:
!
ZUSTAR2(:)     = (PRHOA(:)*PCD(:)*PVMOD(:)*PPEW_B_COEF(:))/        &
              (1.0-PRHOA(:)*PCD(:)*PVMOD(:)*PPEW_A_COEF(:))
!
ZVMOD(:)    = PPEW_A_COEF(:)*ZUSTAR2(:) + PPEW_B_COEF(:)
!
ZVMOD = MAX(ZVMOD,0.)
WHERE (PPEW_A_COEF(:) /= 0.) &
ZUSTAR2(:) = MAX( ( ZVMOD(:) - PPEW_B_COEF(:) ) / PPEW_A_COEF(:), 0.)
!
! Modify the aerodynamic resistance with the new wind speed:
!
!PRA(:)      = PRA(:)*WIND_THRESHOLD(PVMOD,PUREF)/WIND_THRESHOLD(ZVMOD,PUREF)
!
ZRORA(:)    = PRHOA(:) / PRA(:)
!
!                                              terms za, zb, and zc for the
!                                              calculation of ts(t)
!
! Modify flux-form implicit coupling coefficients:
! - air temperature:
!
Z_CCOEF(:)     = (1.0 - PPET_A_COEF(:)*ZRORA(:))/PEXNA(:)
!
ZPET_A_COEF(:) = - PPET_A_COEF(:)*ZRORA(:)/PEXNS(:)/Z_CCOEF(:)
!
ZPET_B_COEF(:) = PPET_B_COEF(:)/Z_CCOEF(:) 

!
! - air specific humidity:
!
ZLAVG(:)       = XLVTT*(                                                 &
                 PFF(:) + PVEG(:)*(1.-PPSNV(:)-PFFV(:)) +                &
                 (1.-PVEG(:))*(1.-PPSNG(:)-PFFG(:))*(1.-PFROZEN1(:)) ) + &
                 XLSTT*(                                                 &
                 (1.-PVEG(:))*(1.-PPSNG(:)-PFFG(:))*PFROZEN1(:) +        &
                 PPSN(:) )
!
ZHUMA(:)       = (XLVTT/ZLAVG(:))*(                                      &
                 PFF(:) + PVEG(:)*(1.-PPSNV(:)-PFFV(:))*PHV(:) +         &
                 (1.-PVEG(:))*(1.-PPSNG(:)-PFFG(:))*(1.-PFROZEN1(:))) +  &
                 (XLSTT/ZLAVG(:))*(                                      &
                 (1.-PVEG(:))*(1.-PPSNG(:)-PFFG(:))* PFROZEN1(:) +       &
                 PPSN(:) )
!
ZHUMS(:)       = (XLVTT/ZLAVG(:))*(                                              &
                 PFF(:) + PVEG(:)*(1.-PPSNV(:)-PFFV(:))*PHV(:) +                 &
                 (1.-PVEG(:))*(1.-PPSNG(:)-PFFG(:))*(1.-PFROZEN1(:))*PHUG(:) ) + &
                 (XLSTT/ZLAVG(:))*(                                              &
                 (1.-PVEG(:))*(1.-PPSNG(:)-PFFG(:))* PFROZEN1(:)*PHUI(:) +       &
                 PPSN(:) )

!
!
IF (LCPL_ARP) THEN

ZLAVG(:)       = PLVTT(:)*(                                                      &
                 PVEG(:)*(1-PPSNV(:)) +                                          &
                 (1.-PVEG(:))*(1.-PPSNG(:))*(1.-PFROZEN1(:)) ) +                 &
                 PLSTT(:)*(                                                      &
                 (1.-PVEG(:))*(1.-PPSNG(:))* PFROZEN1(:)       +                 &
                 PPSN(:) )


ZHUMA(:)       = PVEG(:)*(1-PPSNV(:))*PHV(:) +                                   &
                 (1.-PVEG(:))*(1.-PPSNG(:))*(1.-PFROZEN1(:))           +         &
                 (1.-PVEG(:))*(1.-PPSNG(:))* PFROZEN1(:)               +         &
                 PPSN(:) 
!
ZHUMS(:)       = PVEG(:)*(1-PPSNV(:))*PHV(:) +                                   &
                 (1.-PVEG(:))*(1.-PPSNG(:))*(1.-PFROZEN1(:))*PHUG(:)   +         &
                 (1.-PVEG(:))*(1.-PPSNG(:))* PFROZEN1(:)*PHUI(:)       +         &
                 PPSN(:) 
!
ZXCPV_XCL_AVG(:)= (XCPV-XCL)*(                                                   &
                 PVEG(:)*(1-PPSNV(:)) +                                          &
                 (1.-PVEG(:))*(1.-PPSNG(:))*(1.-PFROZEN1(:)) ) +                 &
                 (XCPV-XCI)*(                                                    &
                 (1.-PVEG(:))*(1.-PPSNG(:))* PFROZEN1(:)       +                 &
                 PPSN(:) )
!
ENDIF
!
!
!
!
Z_CCOEF(:)     = 1.0 - PPEQ_A_COEF(:)*ZRORA(:)*ZHUMA(:)
!
ZPEQ_A_COEF(:) = - PPEQ_A_COEF(:)*ZRORA(:)*PDQSAT(:)*ZHUMS(:)/Z_CCOEF(:)
!
ZPEQ_B_COEF(:) = ( PPEQ_B_COEF(:) - PPEQ_A_COEF(:)*ZRORA(:)*ZHUMS(:)*(PQSAT(:) - &
                 PDQSAT(:)*PTG(:,1)) )/Z_CCOEF(:)
!
!
IF(HSNOW_ISBA == '3-L' .OR. HISBA == 'DIF')THEN
!
! NON-SNOW covered Grid averaged albedo and emissivity for explicit
! snow scheme 
!
  IF(.NOT.LFLOOD)THEN
!          
     PALBT (:) = PALB (:)
     PEMIST(:) = PEMIS(:)
!     
  ELSE
!
! Taking into account the floodplains with snow grid fractions :
!     PFF    1.-PFF-PPSN   PPSN
! |------------|----|---------------|
!
  WHERE(PPSN(:)<1.0)          
     PALBT (:) = ((1.-PFF(:)-PPSN(:))*PALB(:)  + PFF(:)*PFALB(:))/(1.-PPSN(:))
     PEMIST(:) = ((1.-PFF(:)-PPSN(:))*PEMIS(:) + PFF(:)*XEMISWAT)/(1.-PPSN(:))
  ELSEWHERE
     PALBT (:) = PALB (:)
     PEMIST(:) = PEMIS(:)
  ENDWHERE
!
  ENDIF
!
! Surface Energy Budget linearization coefficients for an explicit
! soil-flood-vegetation energy budget with an insulating fractional overlying
! layer of snow: fluxes partitioned between surface "felt" by atmosphere
! and surface in contact with base of snowpack (flux exchange between
! atmosphere and snow surface calculated in explicit snow routine)
! (Boone and Etchevers, 2001, J Hydromet.)
!
   ZA(:) = 1. / PTSTEP + PCT(:) * ((1.-PPSN(:))                      &
        * 4. * PEMIST(:) * XSTEFAN                                   &
        * (PTG(:,1)**3) +  ZRORA(:) * PDQSAT(:) *                    &
        ( XLVTT*PVEG(:)*(1.-PPSNV(:)-PFFV(:))*PHV(:)                 &
        + XLVTT*(1.-PVEG(:))*(1.-PPSNG(:)-PFFG(:))                   &
        * (1.-PFROZEN1(:))*PHUG(:)                                   &
        + XLSTT*(1.-PVEG(:))*(1.-PPSNG(:)-PFFG(:))                   &
        * PFROZEN1(:)*PHUI(:) + XLVTT*PFF(:) )                       &
        + ZRORA(:) * XCPD * (1.-PPSN(:)))                            &
        + 2. * XPI / XDAY                                            &
        + PPSN(:) * PCT(:) * XCL * PSNOW_THRUFAL(:)
!
   ZB(:) = 1. / PTSTEP + PCT(:) * ((1.-PPSN(:))                      &
        * 3. * PEMIST(:) * XSTEFAN                                   &
        * (PTG(:,1)** 3) + ZRORA(:) * PDQSAT(:) *                    &
        ( XLVTT*PVEG(:)*(1.-PPSNV(:)-PFFV(:))*PHV(:)                 &
        + XLVTT*(1.-PVEG(:))*(1.-PPSNG(:)-PFFG(:))                   &
        * (1.-PFROZEN1(:))*PHUG(:)                                   &     
        + XLSTT*(1.-PVEG(:))*(1.-PPSNG(:)-PFFG(:))                   &
        * PFROZEN1(:)*PHUI(:)+ XLVTT*PFF(:)) )                                       
!
   ZC(:) = 2. * XPI * PTG(:,2) / XDAY + PCT(:)                       &
        * ( (1.-PPSN(:))*ZRORA(:) * XCPD * PTA(:)                    &
        * PEXNS(:) / PEXNA(:) + PSW_RAD(:)                           &
        * (1. - PALBT(:))*(1.-PPSN(:))                               &
        + PEMIST(:)*PLW_RAD(:)*(1.-PPSN(:)) - ZRORA(:)               &
        * ( XLVTT*PVEG(:)*(1.-PPSNV(:)-PFFV(:))*PHV(:)               &
        * (PQSAT(:)-PQA(:))                                          &
        + XLVTT*(1.-PVEG(:))*(1.-PPSNG(:)-PFFG(:))*(1.-PFROZEN1(:))  &
        * (PHUG(:)*PQSAT(:)-PQA(:))                                  &
        + XLSTT*(1.-PVEG(:))*(1.-PPSNG(:)-PFFG(:))*    PFROZEN1(:)   &
        * (PHUI(:)*PQSAT(:)-PQA(:))                                  &
        + XLVTT*PFF(:) * (PQSAT(:)-PQA(:)) ) )                       &
        + PCT(:)*( PPSN(:)*(PGRNDFLUX(:) + XTT*XCL*PSNOW_THRUFAL(:)) &
        - PSMELTFLUX(:) )
!
ELSE
!
! Grid averaged albedo and emissivity for composite snow scheme:
!
   IF(HSNOW_ISBA=='EBA') THEN
!
      PALBT(:)  = (1-PVEG(:))*(PSNOWFREE_ALB_SOIL(:)*(1-PPSNG(:))+PSNOWALBM(:)*PPSNG(:)) + &
                  PVEG(:)*(PSNOWFREE_ALB_VEG(:)*(1-PPSNV_A(:)) +             &
                  PSNOWALBM(:)*PPSNV_A(:))
!
      PEMIST(:) = PEMIS(:)-PPSN(:)*(PEMIS(:)-XEMCRIN)
!      
   ELSE
!
      PALBT (:) = ( 1.-PPSN(:)-PFF(:))*PALB(:) + PPSN(:)*PSNOWALBM(:) + PFF(:)*PFALB(:)
!
      PEMIST(:) = ( 1.-PPSN(:)-PFF(:))*PEMIS(:) + PPSN(:)*XEMISSN + PFF(:)*XEMISWAT
!
   ENDIF
!
! Surface Energy Budget linearization coefficients for a composite 
! (soil-vegetation-flood-snow) energy budget: composite fluxes "felt" by
! atmosphere from a mixed soil,snow and vegetation surface:
! (Douville et al. 1995, J. Clim. Dyn.)
!
   ZA(:) = 1. / PTSTEP + PCT(:) * (                                        &
           4. * PEMIST(:) * XSTEFAN * (PTG(:,1)**3)                        &
           +  ZRORA(:) * PDQSAT(:) * ZLAVG (:)*ZHUMS(:)                    &
           - ZPEQ_A_COEF(:)*ZRORA(:)*ZLAVG(:)*ZHUMA(:)                     &
           + ZRORA(:) * PCPS(:) * (1.0/PEXNS(:) - ZPET_A_COEF(:)/PEXNA(:)))&
           + 2. * XPI / XDAY    
!
   ZB(:) = 1. / PTSTEP + PCT(:) * (                                        &
           3. * PEMIST(:) * XSTEFAN * (PTG(:,1)** 3)                       &
           + ZRORA(:) * PDQSAT(:) * ZLAVG (:)*ZHUMS(:) )
!
   ZC(:) = 2. * XPI * PTG(:,2) / XDAY + PCT(:)                             &
           * ( ZRORA(:) * PCPS(:) * ZPET_B_COEF(:) / PEXNA(:)              &
           + PSW_RAD(:)*(1. - PALBT(:))                                    &
           + PEMIST(:)*PLW_RAD(:)                                          &
           - ZRORA(:)*ZLAVG(:)*ZHUMS(:)*PQSAT(:)                           &
           + ZRORA(:)*ZLAVG(:)*ZHUMA(:)*ZPEQ_B_COEF(:) )
!
!
!
!
IF (LCPL_ARP.AND.(.NOT.LQVNPLUS)) THEN

   ZA(:) = 1. / PTSTEP + PCT(:) * (                                        &
           4. * PEMIST(:) * XSTEFAN * (PTG(:,1)**3)                        &
           +  ZRORA(:) * PDQSAT(:) * ZLAVG (:)*ZHUMS(:)                    &
           - ZPEQ_A_COEF(:)*ZRORA(:)*ZLAVG(:)*ZHUMA(:)                     &
           + ZRORA(:) * PCPS(:) * (1.0/PEXNS(:) - ZPET_A_COEF(:)/PEXNA(:)) &
!
!
           + ZRORA(:) * (1.0/PEXNS(:) - ZPET_A_COEF(:)/PEXNA(:))           &
           * (XCPV-XCPD) * ZHUMS(:)*PDQSAT(:) * PTG(:,1)                   &
!
!
           - ZRORA(:) * (1.0/PEXNA(:)) * ZPET_B_COEF(:) * (XCPV-XCPD)      &
           * ZHUMS(:) * PDQSAT(:)                                          &
!
!
           + ZRORA(:) * ZXCPV_XCL_AVG(:) * (ZHUMS(:)*PQSAT(:)              &
           - ZPEQ_B_COEF(:)*ZHUMA(:))                                      &
!
!
           - ZRORA(:) * ZXCPV_XCL_AVG(:) * ZPEQ_A_COEF(:) * ZHUMA(:)       &
           * PTG(:,1))                                                     &  

!   
           + 2. * XPI / XDAY 

!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   ZB(:) = 1. / PTSTEP + PCT(:) * (                                        &
           3. * PEMIST(:) * XSTEFAN * (PTG(:,1)** 3)                       &
           + ZRORA(:) * PDQSAT(:) * ZLAVG (:)*ZHUMS(:)                    &
!
!
           + ZRORA(:) * (1.0/PEXNS(:) - ZPET_A_COEF(:)/PEXNA(:))           &
           * (XCPV-XCPD) * ZHUMS(:)*PDQSAT(:) * PTG(:,1)                   &
!
!
           - ZRORA(:) * (1.0/PEXNA(:)) * ZPET_B_COEF(:) * (XCPV-XCPD)      &
           * ZHUMS(:) * PDQSAT(:)                                          &
!
!
           + ZRORA(:) * ZXCPV_XCL_AVG(:) * (ZHUMS(:)*PQSAT(:)              &
           - ZPEQ_B_COEF(:)*ZHUMA(:))                                      &
!
!
           - ZRORA(:) * ZXCPV_XCL_AVG(:) * ZPEQ_A_COEF(:) * ZHUMA(:)       &
           * PTG(:,1)) 


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!           
           
   ZC(:) = 2. * XPI * PTG(:,2) / XDAY + PCT(:)                             &
           * ( ZRORA(:) * PCPS(:) * ZPET_B_COEF(:) / PEXNA(:)              &
           + PSW_RAD(:)*(1. - PALBT(:))                                    &
           + PEMIST(:)*PLW_RAD(:)                                          &
           - ZRORA(:)*ZLAVG(:)*ZHUMS(:)*PQSAT(:)                           &
           + ZRORA(:)*ZLAVG(:)*ZHUMA(:)*ZPEQ_B_COEF(:) )

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

       
   
  ENDIF




  IF (LCPL_ARP.AND.LQVNPLUS) THEN

   ZA(:) = 1. / PTSTEP + PCT(:) * (                                        &
           4. * PEMIST(:) * XSTEFAN * (PTG(:,1)**3)                        &
           +  ZRORA(:) * PDQSAT(:) * ZLAVG (:)*ZHUMS(:)                    &
           - ZPEQ_A_COEF(:)*ZRORA(:)*ZLAVG(:)*ZHUMA(:)                     &
           + ZRORA(:) * PCPS(:) * (1.0/PEXNS(:) - ZPET_A_COEF(:)/PEXNA(:)) &
!
!
           + ZRORA(:) * (1.0/PEXNS(:) - ZPET_A_COEF(:)/PEXNA(:))           &
           * (XCPV-XCPD) * ZHUMS(:)*PDQSAT(:) * PTG(:,1)                   &
!
!
           - ZRORA(:) * (1.0/PEXNA(:)) * ZPET_B_COEF(:) * (XCPV-XCPD)      &
           * ZHUMS(:) * PDQSAT(:)                                          &
!
!
           + ZRORA(:) * ZXCPV_XCL_AVG(:) * (ZHUMS(:)*PQSAT(:)              &
           - ZPEQ_B_COEF(:)*ZHUMA(:))                                      &
!
!
           - ZRORA(:) * ZXCPV_XCL_AVG(:) * ZPEQ_A_COEF(:) * ZHUMA(:)       &
           * PTG(:,1) )                                                    &  

!   
           + 2. * XPI / XDAY                                               &
!
!
           + PCT(:) * ZRORA(:) * (XCPV-XCPD) * (1.-ZHUMA(:))               &
           * (((ZPEQ_B_COEF(:)-PQA(:)) * ((1.0/PEXNS(:))-(1.0/PEXNA(:))    &
           * ZPET_A_COEF(:)))-ZPEQ_A_COEF(:)*(1.0/PEXNA(:))                &
           * ZPET_B_COEF(:))                                               &
!
!
!
           + 2. *PCT(:) * ZRORA(:) * (XCPV-XCPD) * (1.-ZHUMA(:))           &
           * ZPEQ_A_COEF(:)*(1.0/PEXNS(:) - ZPET_A_COEF(:)/PEXNA(:))       &
           * PTG(:,1)

!!!!!!!!!!!!!!!!!!!!!!!!!!!!

   ZB(:) = 1. / PTSTEP + PCT(:) * (                                        &
           3. * PEMIST(:) * XSTEFAN * (PTG(:,1)** 3)                       &
           + ZRORA(:) * PDQSAT(:) * ZLAVG (:)*ZHUMS(:)                     &
!
!
           + ZRORA(:) * (1.0/PEXNS(:) - ZPET_A_COEF(:)/PEXNA(:))           &
           * (XCPV-XCPD) * ZHUMS(:)*PDQSAT(:) * PTG(:,1)                   &
!
!
           - ZRORA(:) * (1.0/PEXNA(:)) * ZPET_B_COEF(:) * (XCPV-XCPD)      &
           * ZHUMS(:) * PDQSAT(:)                                          &
!
!
           + ZRORA(:) * ZXCPV_XCL_AVG(:) * (ZHUMS(:)*PQSAT(:)              &
           - ZPEQ_B_COEF(:)*ZHUMA(:))                                      &
!
!
           - ZRORA(:) * ZXCPV_XCL_AVG(:) * ZPEQ_A_COEF(:) * ZHUMA(:)       &
           * PTG(:,1)                                                      &
!
!
           + ZRORA(:) *(XCPV-XCPD)*(1.-ZHUMA(:))* ZPEQ_A_COEF(:)           &
           * (1.0/PEXNS(:) - ZPET_A_COEF(:)/PEXNA(:))*PTG(:,1))


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!           
           
   ZC(:) = 2. * XPI * PTG(:,2) / XDAY + PCT(:)                             &
           * ( ZRORA(:) * PCPS(:) * ZPET_B_COEF(:) / PEXNA(:)              &
           + PSW_RAD(:)*(1. - PALBT(:))                                    &
           + PEMIST(:)*PLW_RAD(:)                                          &
           - ZRORA(:)*ZLAVG(:)*ZHUMS(:)*PQSAT(:)                           &
           + ZRORA(:)*ZLAVG(:)*ZHUMA(:)*ZPEQ_B_COEF(:) )                   &
!
!
           + PCT(:) * ZRORA(:) * (1.-ZHUMA(:)) * (XCPV-XCPD)               &
           * (ZPEQ_B_COEF(:)-PQA(:)) * (1.0/PEXNA(:)) * ZPET_B_COEF(:)
      
   
  ENDIF
!
ENDIF
!
!-------------------------------------------------------------------------------
!
!*       3.     T AT TIME 'T+DT' (before snowmelt or soil ice evolution)
!               -----------------
!
IF(HISBA == 'DIF')THEN                                                          
!
! First determine terms needed for implicit linearization of surface:
!
   ZCONDAVG(:) = (PD_G(:,1)*PSOILCONDZ(:,1) + (PD_G(:,2)-PD_G(:,1))*PSOILCONDZ(:,2))/     &
                 PD_G(:,2)
   ZA(:)       = ZA(:) - (2. * XPI / XDAY)                                    &
                 + 2.*ZCONDAVG(:)*PCT(:)/PD_G(:,2)
   ZTERM2(:)   = 2.*ZCONDAVG(:)*PCT(:)/(ZA(:)*PD_G(:,2))
   ZTERM1(:)   = (PTG(:,1)*ZB(:) + (ZC(:) -                                   &
                 (2. * XPI * PTG(:,2) / XDAY)) )/ZA(:)
!
! Determine the soil temperatures:
!
   CALL SOIL_HEATDIF(PTSTEP,PD_G,PSOILCONDZ,PSOILHCAPZ,PCT,                   &
                    ZTERM1,ZTERM2,PTDEEP,PTG                                  )
!
!
ELSE
!
   IF(LTEMP_ARP)THEN
!
      CALL SOIL_TEMP_ARP(PTSTEP,ZA,ZB,ZC,PGAMMAT,PTDEEP,PTG)
!
   ELSE
!
      PTG(:,1) = ( PTG(:,1)*ZB(:) + ZC(:) ) / ZA(:)
!
      WHERE(PTDEEP(:) /= XUNDEF .AND. PGAMMAT(:) /= XUNDEF)
            PTG(:,2) = (PTG(:,2) + (PTSTEP/XDAY)*(PTG(:,1) + PGAMMAT(:)*PTDEEP(:)))/ &
                       (1.+(PTSTEP/XDAY)*(1.0+PGAMMAT(:)))
      ELSEWHERE
            PTG(:,2) = (PTG(:,2) + (PTSTEP/XDAY)*PTG(:,1))/                          &
                       (1.+(PTSTEP/XDAY) )
      END WHERE
!
   ENDIF
!
ENDIF
!
!-------------------------------------------------------------------------------
!*       5.     TA and QA AT TIME 'T+DT' 
!               ------------------------
!               (QA and TA are only modified by these expressions
!                if the implicit atmospheric coupling is used)
!
PQA_IC(:) =  ZPEQ_A_COEF(:)*PTG(:,1)   + ZPEQ_B_COEF(:)
!
PTA_IC(:) =  ZPET_A_COEF(:)*PTG(:,1)   + ZPET_B_COEF(:)
!
PVMOD_IC(:) =  ZVMOD(:)
!
!--------------------------------------------------------------------------------------
!
IF (LCPL_ARP) THEN

  IF (.NOT.LQVNPLUS) THEN
  PCPS(:) =  PCPS(:) + (XCPV-XCPD) *ZHUMS(:)*PDQSAT(:)*(PTG(:,1)-ZPTG_OLD(:))
  ENDIF


  IF (LQVNPLUS) THEN
    PCPS(:) =  PCPS(:) + (XCPV-XCPD) *ZHUMS(:)*PDQSAT(:)*(PTG(:,1)-ZPTG_OLD(:))  &
                     + (XCPV-XCPD) *(1-ZHUMA(:))*(PQA_IC(:)-PQA(:))
  ENDIF

  PLSTT(:) = PLSTT(:) + (XCPV-XCI)*(PTG(:,1)-ZPTG_OLD(:))

  PLVTT(:) = PLVTT(:) + (XCPV-XCL)*(PTG(:,1)-ZPTG_OLD(:))


 ENDIF
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('E_BUDGET',1,ZHOOK_HANDLE)
END SUBROUTINE E_BUDGET




