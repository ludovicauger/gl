!     ######spl
      MODULE MODI_SNOWCRO
!     ##################
!
!
INTERFACE
!
!
      SUBROUTINE SNOWCRO(HSNOWRES, TPTIME, OGLACIER,                    &
               PPEW_A_COEF, PPEW_B_COEF,                                 &
               PPET_A_COEF, PPEQ_A_COEF, PPET_B_COEF, PPEQ_B_COEF,             &
               PSNOWSWE,PSNOWRHO,PSNOWHEAT,PSNOWALB,                     &
               PSNOWGRAN1,PSNOWGRAN2,PSNOWHIST,PSNOWAGE,                 &
               PTSTEP,PPS,PSR,PRR,PPSN3L,                                &
               PTA,PTG,PSW_RAD,PQA,PVMOD,PLW_RAD,PRHOA,                  &
               PUREF,PEXNS,PEXNA,PDIRCOSZW,                              &
               PZREF,PZ0,PZ0EFF,PZ0H,PALB,                               &
               PSOILCOND,PD_G,                                           &
               PSNOWLIQ,PSNOWTEMP,PSNOWDZ,                               &
               PTHRUFAL,PGRNDFLUX,PEVAPCOR,PRNSNOW,PHSNOW,PGFLUXSNOW,    &
               PHPSNOW,PLES3L,PLEL3L,PEVAP,                              &
               PEMISNOW,PCDSNOW,PUSTAR,PCHSNOW,PSNOWHMASS,               &
               PPERMSNOWFRAC,PZENITH                                     ) 
!
!
USE MODD_TYPE_DATE_SURF, ONLY: DATE_TIME
!
!*      0.1    declarations of arguments
!
REAL, INTENT(IN)                  :: PTSTEP
!                                    PTSTEP    = time step of the integration
!
CHARACTER(LEN=*),     INTENT(IN)  :: HSNOWRES
!                                    HSNOWRES  = ISBA-SNOW3L turbulant exchange option
!                                    'DEF' = Default: Louis (ISBA: Noilhan and Mahfouf 1996)
!                                    'RIL' = Limit Richarson number under very stable
!                                            conditions (currently testing)
TYPE(DATE_TIME), INTENT(IN)       :: TPTIME      ! current date and time
LOGICAL, INTENT(IN)               :: OGLACIER   ! True = Over permanent snow and ice, 
!                                                   initialise WGI=WSAT,
!                                                   Hsnow>=10m and allow 0.8<SNOALB<0.85
                                                ! False = No specific treatment
!
REAL, DIMENSION(:), INTENT(IN)    :: PPS, PTA, PSW_RAD, PQA,                       &
                                        PVMOD, PLW_RAD, PSR, PRR 
!                                      PSW_RAD = incoming solar radiation (W/m2)
!                                      PLW_RAD = atmospheric infrared radiation (W/m2)
!                                      PRR     = rain rate [kg/(m2 s)]
!                                      PSR     = snow rate (SWE) [kg/(m2 s)]
!                                      PTA     = atmospheric temperature at level za (K)
!                                      PVMOD   = modulus of the wind parallel to the orography (m/s)
!                                      PPS     = surface pressure
!                                      PQA     = atmospheric specific humidity
!                                                at level za
!
REAL, DIMENSION(:), INTENT(IN)    :: PTG, PSOILCOND, PD_G, PPSN3L
!                                      PTG       = Surface soil temperature (effective
!                                                  temperature the of layer lying below snow)
!                                      PSOILCOND = soil thermal conductivity [W/(m K)]
!                                      PD_G      = Assumed first soil layer thickness (m)
!                                                  Used to calculate ground/snow heat flux
!                                      PPSN3L    = snow fraction
!
REAL, DIMENSION(:), INTENT(IN)    :: PZREF, PUREF, PEXNS, PEXNA, PDIRCOSZW, PRHOA, PZ0, PZ0EFF, &
                                      PALB, PZ0H, PPERMSNOWFRAC 
!                                      PZ0EFF    = roughness length for momentum
!                                      PZ0       = grid box average roughness length
!                                      PZ0H      = grid box average roughness length for heat
!                                      PZREF     = reference height of the first
!                                                  atmospheric level
!                                      PUREF     = reference height of the wind
!                                      PRHOA     = air density
!                                      PEXNS     = Exner function at surface
!                                      PEXNA     = Exner function at lowest atmos level
!                                      PDIRCOSZW = Cosinus of the angle between the
!                                                  normal to the surface and the vertical
!                                      PALB      = soil/vegetation albedo
!                                      PPERMSNOWFRAC  = fraction of permanet snow/ice
!
REAL, DIMENSION(:), INTENT(IN)      :: PPEW_A_COEF, PPEW_B_COEF,                   &
                                        PPET_A_COEF, PPEQ_A_COEF, PPET_B_COEF,      &
                                        PPEQ_B_COEF  
!                                      PPEW_A_COEF = wind coefficient
!                                      PPEW_B_COEF = wind coefficient
!                                      PPET_A_COEF = A-air temperature coefficient
!                                      PPET_B_COEF = B-air temperature coefficient
!                                      PPEQ_A_COEF = A-air specific humidity coefficient
!                                      PPEQ_B_COEF = B-air specific humidity coefficient
!
REAL, DIMENSION(:), INTENT(INOUT) :: PSNOWALB
!                                      PSNOWALB = Prognostic surface snow albedo
!                                                 (does not include anything but
!                                                 the actual snow cover)
!
REAL, DIMENSION(:,:), INTENT(INOUT):: PSNOWHEAT, PSNOWRHO, PSNOWSWE
!                                      PSNOWHEAT = Snow layer(s) heat content (J/m2)
!                                      PSNOWRHO  = Snow layer(s) averaged density (kg/m3)
!                                      PSNOWSWE  = Snow layer(s) liquid Water Equivalent (SWE:kg m-2)
!
REAL,DIMENSION(:,:), INTENT(INOUT) :: PSNOWGRAN1, PSNOWGRAN2, PSNOWHIST
!                                      PSNOWGRAN1 = Snow layers grain feature 1
!                                      PSNOWGRAN2 = Snow layer grain feature 2
!                                      PSNOWHIST  = Snow layer grain historical
!                                                   parameter (only for non
!                                                   dendritic snow).
REAL, DIMENSION(:,:), INTENT(INOUT) :: PSNOWAGE  ! Snow grain age
!
REAL, DIMENSION(:,:), INTENT(OUT) :: PSNOWLIQ, PSNOWTEMP, PSNOWDZ
!                                      ZSNOWLIQ  = Snow layer(s) liquid water content (m)
!                                      ZSNOWTEMP = Snow layer(s) average temperature (K)
!                                      PSNOWDZ   = Snow layer(s) thickness (m)
!
REAL, DIMENSION(:), INTENT(OUT)   :: PTHRUFAL, PGRNDFLUX, PEVAPCOR
!                                      PTHRUFAL  = rate that liquid water leaves snow pack:
!                                                  paritioned into soil infiltration/runoff
!                                                  by ISBA [kg/(m2 s)]
!                                      PGRNDFLUX = soil/snow interface heat flux (W/m2)
!                                      PEVAPCOR  = evaporation/sublimation correction term:
!                                                  extract any evaporation exceeding the
!                                                  actual snow cover (as snow vanishes)
!                                                  and apply it as a surface soil water
!                                                  sink. [kg/(m2 s)]
!
REAL, DIMENSION(:), INTENT(OUT)   :: PRNSNOW, PHSNOW, PGFLUXSNOW, PLES3L, PLEL3L, &
                                        PHPSNOW, PCDSNOW, PUSTAR, PEVAP 
!                                      PLES3L      = evaporation heat flux from snow (W/m2)
!                                      PLEL3L      = sublimation (W/m2)
!                                      PHPSNOW     = heat release from rainfall (W/m2)
!                                      PRNSNOW     = net radiative flux from snow (W/m2)
!                                      PHSNOW      = sensible heat flux from snow (W/m2)
!                                      PGFLUXSNOW  = net heat flux from snow (W/m2)
!                                      PCDSNOW     = drag coefficient for momentum over snow
!                                      PUSTAR      = friction velocity over snow (m/s)
!                                      PEVAP       = total evaporative flux (kg/m2/s)
!
REAL, DIMENSION(:), INTENT(OUT)   :: PCHSNOW, PEMISNOW, PSNOWHMASS
!                                      PEMISNOW    = snow surface emissivity
!                                      PCHSNOW     = drag coefficient for heat over snow
!                                      PSNOWHMASS  = heat content change due to mass
!                                                    changes in snowpack (J/m2): for budget
!                                                    calculations only.
REAL, DIMENSION(:), INTENT(IN)    :: PZENITH ! solar zenith angle
!
!
END SUBROUTINE SNOWCRO
!
!
END INTERFACE
!
!
END MODULE MODI_SNOWCRO
!     ##########################################################################
      SUBROUTINE SNOWCRO(HSNOWRES, TPTIME, OGLACIER,                    &
               PPEW_A_COEF, PPEW_B_COEF,                                 &
               PPET_A_COEF, PPEQ_A_COEF, PPET_B_COEF, PPEQ_B_COEF,       &
               PSNOWSWE,PSNOWRHO,PSNOWHEAT,PSNOWALB,                     &
               PSNOWGRAN1,PSNOWGRAN2,PSNOWHIST,PSNOWAGE,                 &
               PTSTEP,PPS,PSR,PRR,PPSN3L,                                &
               PTA,PTG,PSW_RAD,PQA,PVMOD,PLW_RAD, PRHOA,                 &
               PUREF,PEXNS,PEXNA,PDIRCOSZW,                              &
               PZREF,PZ0,PZ0EFF,PZ0H,PALB,                               &
               PSOILCOND,PD_G,                                           &
               PSNOWLIQ,PSNOWTEMP,PSNOWDZ,                               &
               PTHRUFAL,PGRNDFLUX,PEVAPCOR,PRNSNOW,PHSNOW,PGFLUXSNOW,    &
               PHPSNOW,PLES3L,PLEL3L,PEVAP,                              &
               PEMISNOW,PCDSNOW,PUSTAR,PCHSNOW,PSNOWHMASS,               &
               PPERMSNOWFRAC,PZENITH                                     ) 
!     ##########################################################################
!
!!****  *SNOW3L*
!!
!!    PURPOSE
!!    -------
!
!     3-Layer snow scheme option (Boone and Etchevers 1999)
!     For shallow snow cover, Default method of Douville et al. (1995)
!     used with this option: Model "turns on" when snow sufficiently
!     deep/above some preset critical snow depth.
!
!
!!**  METHOD
!!    ------
!
!     Direct calculation
!
!!    EXTERNAL
!!    --------
!
!     None
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!
!!
!!    REFERENCE
!!    ---------
!!
!!    ISBA-ES: Boone and Etchevers (2001)
!!    ISBA: Belair (1995)
!!    ISBA: Noilhan and Planton (1989)
!!    ISBA: Noilhan and Mahfouf (1996)
!!
!!    AUTHOR
!!    ------
!!      A. Boone           * Meteo-France *
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    7/99
!!      Modified by A.Boone 05/02 (code, not physics)
!!      Modified by A.Boone 11/04 i) maximum density limit imposed (although
!!                                rarely if ever reached), ii) check to
!!                                see if upermost layer completely sublimates
!!                                during a timestep (as snowpack becomes vanishly
!!                                thin), iii) impose maximum grain size limit
!!                                in radiation transmission computation.
!!
!!      Modified by B. Decharme  (03/2009): Consistency with Arpege permanent
!!                                          snow/ice treatment (LGLACIER for alb)
!!      Modified by A. Boone     (04/2010): Implicit coupling and replace Qsat and DQsat
!!                                          by Qsati and DQsati, respectively.
!!
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!modifs_EB pour calcul bilan final
USE MODD_CSTS,     ONLY : XTT, XRHOLW, XLMTT,XLSTT,XLVTT, XCL, XCI
!
USE MODE_SNOW3L
!
USE MODD_SNOW_METAMO
!
USE MODD_TYPE_DATE_SURF, ONLY: DATE_TIME
!
USE MODI_SNOWCROUPGRID
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!
!*      0.1    declarations of arguments
!
REAL, INTENT(IN)                    :: PTSTEP
!                                      PTSTEP    = time step of the integration
TYPE(DATE_TIME), INTENT(IN)         :: TPTIME      ! current date and time
!
CHARACTER(LEN=*),     INTENT(IN)    :: HSNOWRES
!                                      HSNOWRES  = ISBA-SNOW3L turbulant exchange option
!                                      'DEF' = Default: Louis (ISBA: Noilhan and Mahfouf 1996)
!                                      'RIL' = Limit Richarson number under very stable
!                                              conditions (currently testing)
LOGICAL, INTENT(IN)                 :: OGLACIER   ! True = Over permanent snow and ice, 
!                                                     initialise WGI=WSAT,
!                                                     Hsnow>=10m and allow 0.8<SNOALB<0.85
                                                  ! False = No specific treatment
!
REAL, DIMENSION(:), INTENT(IN)    :: PPS, PTA, PSW_RAD, PQA,                       &
                                        PVMOD, PLW_RAD, PSR, PRR 
!                                      PSW_RAD = incoming solar radiation (W/m2)
!                                      PLW_RAD = atmospheric infrared radiation (W/m2)
!                                      PRR     = rain rate [kg/(m2 s)]
!                                      PSR     = snow rate (SWE) [kg/(m2 s)]
!                                      PTA     = atmospheric temperature at level za (K)
!                                      PVMOD   = modulus of the wind parallel to the orography (m/s)
!                                      PPS     = surface pressure
!                                      PQA     = atmospheric specific humidity
!                                                at level za
!
REAL, DIMENSION(:), INTENT(IN)    :: PTG, PSOILCOND, PD_G, PPSN3L
!                                      PTG       = Surface soil temperature (effective
!                                                  temperature the of layer lying below snow)
!                                      PSOILCOND = soil thermal conductivity [W/(m K)]
!                                      PD_G      = Assumed first soil layer thickness (m)
!                                                  Used to calculate ground/snow heat flux
!                                      PPSN3L    = snow fraction
!
REAL, DIMENSION(:), INTENT(IN)    :: PZREF, PUREF, PEXNS, PEXNA, PDIRCOSZW, PRHOA, PZ0, PZ0EFF, &
                                      PALB, PZ0H, PPERMSNOWFRAC 
!                                      PZ0EFF    = roughness length for momentum
!                                      PZ0       = grid box average roughness length
!                                      PZ0H      = grid box average roughness length for heat
!                                      PZREF     = reference height of the first
!                                                  atmospheric level
!                                      PUREF     = reference height of the wind
!                                      PRHOA     = air density
!                                      PEXNS     = Exner function at surface
!                                      PEXNA     = Exner function at lowest atmos level
!                                      PDIRCOSZW = Cosinus of the angle between the
!                                                  normal to the surface and the vertical
!                                      PALB      = soil/vegetation albedo
!                                      PPERMSNOWFRAC  = fraction of permanet snow/ice
!
REAL, DIMENSION(:), INTENT(IN)      :: PPEW_A_COEF, PPEW_B_COEF,                   &
                                        PPET_A_COEF, PPEQ_A_COEF, PPET_B_COEF,      &
                                        PPEQ_B_COEF  
!                                      PPEW_A_COEF = wind coefficient
!                                      PPEW_B_COEF = wind coefficient
!                                      PPET_A_COEF = A-air temperature coefficient
!                                      PPET_B_COEF = B-air temperature coefficient
!                                      PPEQ_A_COEF = A-air specific humidity coefficient
!                                      PPEQ_B_COEF = B-air specific humidity coefficient
!
REAL, DIMENSION(:), INTENT(INOUT) :: PSNOWALB
!                                      PSNOWALB = Prognostic surface snow albedo
!                                                 (does not include anything but
!                                                 the actual snow cover)
!
REAL, DIMENSION(:,:), INTENT(INOUT):: PSNOWHEAT, PSNOWRHO, PSNOWSWE
!                                      PSNOWHEAT = Snow layer(s) heat content (J/m2)
!                                      PSNOWRHO  = Snow layer(s) averaged density (kg/m3)
!                                      PSNOWSWE  = Snow layer(s) liquid Water Equivalent (SWE:kg m-2)
!
REAL, DIMENSION(:,:), INTENT(INOUT):: PSNOWGRAN1, PSNOWGRAN2, PSNOWHIST
!                                      PSNOWGRAN1 = Snow layers grain feature 1
!                                      PSNOWGRAN2 = Snow layer grain feature 2
!                                      PSNOWHIST  = Snow layer grain historical
!                                                   parameter (only for non
!                                                   dendritic snow)
REAL, DIMENSION(:,:), INTENT(INOUT) :: PSNOWAGE  ! Snow grain age
!
REAL, DIMENSION(:,:), INTENT(OUT) :: PSNOWLIQ, PSNOWTEMP, PSNOWDZ
!                                      PSNOWLIQ  = Snow layer(s) liquid water content (m)
!                                      PSNOWTEMP = Snow layer(s) temperature (m)
!                                      PSNOWDZ   = Snow layer(s) thickness (m)
!
REAL, DIMENSION(:), INTENT(OUT)   :: PTHRUFAL, PGRNDFLUX, PEVAPCOR
!                                      PTHRUFAL  = rate that liquid water leaves snow pack:
!                                                  paritioned into soil infiltration/runoff
!                                                  by ISBA [kg/(m2 s)]
!                                      PGRNDFLUX = soil/snow interface heat flux (W/m2)
!                                      PEVAPCOR  = evaporation/sublimation correction term:
!                                                  extract any evaporation exceeding the
!                                                  actual snow cover (as snow vanishes)
!                                                  and apply it as a surface soil water
!                                                  sink. [kg/(m2 s)]
!
REAL, DIMENSION(:), INTENT(OUT)   :: PRNSNOW, PHSNOW, PGFLUXSNOW, PLES3L, PLEL3L, &
                                        PHPSNOW, PCDSNOW, PUSTAR, PEVAP 
!                                      PLES3L      = evaporation heat flux from snow (W/m2)
!                                      PLEL3L      = sublimation (W/m2)
!                                      PHPSNOW     = heat release from rainfall (W/m2)
!                                      PRNSNOW     = net radiative flux from snow (W/m2)
!                                      PHSNOW      = sensible heat flux from snow (W/m2)
!                                      PGFLUXSNOW  = net heat flux from snow (W/m2)
!                                      PCDSNOW     = drag coefficient for momentum over snow
!                                      PUSTAR      = friction velocity over snow (m/s)
!                                      PEVAP       = total evaporative flux (kg/m2/s)
!
REAL, DIMENSION(:), INTENT(OUT)   :: PCHSNOW, PEMISNOW, PSNOWHMASS
!                                      PEMISNOW    = snow surface emissivity
!                                      PCHSNOW     = drag coefficient for heat over snow
!                                      PSNOWHMASS  = heat content change due to mass
!                                                    changes in snowpack (J/m2): for budget
!                                                    calculations only.
! modifs_EB pour prise en compte angle zenithal dans LRAD et LALB
REAL, DIMENSION(:), INTENT(IN)    :: PZENITH ! solar zenith angle

!
!
!*      0.2    declarations of local variables
!
INTEGER JJ,JJ1                                       ! Loop control
!
INTEGER                            :: INLVLS     ! number of snow layers
!
REAL, DIMENSION(SIZE(PSNOWRHO,1),SIZE(PSNOWRHO,2)) :: ZSNOWTEMP, ZSCAP, ZSNOWDZN, ZSCOND,    &
                                                       ZRADSINK 
!                                      ZSNOWTEMP  = Snow layer(s) averaged temperature (K)
!                                      ZSCAP      = Snow layer(s) heat capacity [J/(K m3)]
!                                      ZSNOWDZN   = Updated snow layer thicknesses (m)
!                                      ZSCOND     = Snow layer(s) thermal conducivity [W/(m K)]
!                                      ZRADSINK   = Snow solar Radiation source terms (W/m2)
!
REAL, DIMENSION(SIZE(PSNOWRHO,1),SIZE(PSNOWRHO,2)) :: ZSNOWDZBIS,ZSNOWRHOBIS,ZSNOWHEATBIS,  &
                                                       ZSNOWGRAN1BIS,ZSNOWGRAN2BIS,          &
                                                       ZSNOWHISTBIS 
REAL, DIMENSION(SIZE(PSNOWRHO,1),SIZE(PSNOWRHO,2)):: ZSNOWAGEBIS
!                                     ZSNOWDZBIS    = Snow layer thicknesses after snowfall         
!                                     ZSNOWRHOBIS   = Snow layer density after snowfall 
!                                     ZSNOWHEATBIS  = Snow layer heat after snowfall 
!                                     ZSNOWGRAN1BIS = Snow grain parameter 1 after snowfall 
!                                     ZSNOWGRAN2BIS = Snow grain parameter 2 after snowfall  
!                                     ZSNOWDAGEBIS = Snow grain age after snowfall 
!  
REAL, DIMENSION(SIZE(PTA))          :: ZSNOWBIS
!                                     ZSNOWBIS      = Total snow depth after snowfall  
!
REAL, DIMENSION(SIZE(PTA))          :: ZSNOW, ZSFCFRZ, ZTSTERM1, ZTSTERM2,                   &
                                        ZCT, ZRA, ZSNOWFLUX, ZSNOWTEMPO1 
!                                      ZSNOW      = Total snow depth (m)
!                                      ZCT        = inverse of the product of snow heat capacity
!                                                   and layer thickness [(m2 K)/J]
!                                      ZRA        = Surface aerodynamic resistance
!                                      ZTSTERM1,ZTSTERM2 = Surface energy budget coefficients
!                                      ZSNOWFLUX  = heat flux between 1st and 2nd snow layers:
!                                                   used during surface melting (W/m2)
!                                      ZSNOWTEMPO1= value of uppermost snow temperature
!                                                   before time integration (K)
!
LOGICAL, DIMENSION(SIZE(PTA))       :: GSFCMELT, GSNOWFALL,GMODIF_MAILLAGE
!                                      GSFCMELT   = FLAG if surface melt is occurring, used
!                                                   for surface albedo calculation.
!                                      GSNOWFALL  = FLAG if snowfall exceed PSNOW/10, used for 
!                                                   grid updating. 
!
REAL, DIMENSION(SIZE(PTA))          :: ZRSRA, ZDQSAT, ZQSAT, ZRADXS, ZMELTXS, ZLIQHEATXS, &
                                        ZLWUPSNOW 
!                                      ZRSRA    = air density over aerodynamic resistance
!                                      ZDQSAT   = derrivative of saturation specific humidity
!                                      ZQSAT    = saturation specific humidity
!                                      ZRADXS   = shortwave radiation absorbed by soil surface
!                                                 (for thin snow sover) (W m-2)
!                                      ZMELTXS  = excess energy for snowmelt for vanishingly
!                                                 thin snowpacks: used to heat underlying surface
!                                                 in order to maintain energy conservation (W m-2)
!                                      ZLIQHEATXS = excess snowpack heating for vanishingly thin
!                                                 snow cover: add energy to snow/ground heat
!                                                 flux (W m-2)
!                                      ZLWUPSNOW = upwelling longwave raaditive flux (W m-2)
!
REAL, DIMENSION(SIZE(PTA))          :: ZVMOD_IC, ZTA_IC, ZQA_IC,                                   &
                                        ZPET_A_COEF_T, ZPEQ_A_COEF_T, ZPET_B_COEF_T, ZPEQ_B_COEF_T  
!                                      ZVMOD_IC      = implicit lowest atmospheric level wind speed
!                                      ZTA_IC        = implicit lowest atmospheric level air temperature
!                                      ZQA_IC        = implicit lowest atmospheric level specific humidity
!                                      ZPET_A_COEF_T = transformed A-air temperature coefficient
!                                      ZPET_B_COEF_T = transformed B-air temperature coefficient
!                                      ZPEQ_A_COEF_T = transformed A-air specific humidity coefficient
!                                      ZPEQ_B_COEF_T = transformed B-air specific humidity coefficient
!
REAL, PARAMETER                     :: ZSNOWDZMIN = 0.0001 ! (m)
!                                      ZSNOWDZMIN = minimum snow layer thickness for
!                                                   thermal calculations. Used to prevent
!                                                   numerical problems as snow becomes
!                                                   vanishingly thin.
! ajout EB
!                                      variables caracteristiques de la neige
!                                      fraiche (PSNOWHMASS decrit deja le
!                                      heatcontent de la neige fraiche)
! ajout EB variables a inclure plus tard dans une namelist
LOGICAL                             :: OMODIFS_EB,OALB_GRAIN,ORAD_GRAIN,&
                OCOMPACT_GRAIN,OCOND_GRAIN,OLAYER_VAR,ODRIFT_GRAIN 
INTEGER                             :: INLVLS_MIN
REAL, DIMENSION(SIZE(PTA))          :: ZSNOWRHOF, ZSNOWDZF,ZSNOWGRAN1F,&
                                        ZSNOWGRAN2F, ZSNOWHISTF 
REAL, DIMENSION(SIZE(PTA)) :: ZSNOWAGEF
INTEGER, DIMENSION(SIZE(PTA)) :: INLVLS_USE ! decrit nbre de couches effectives 
LOGICAL, DIMENSION(SIZE(PSNOWRHO,1),SIZE(PSNOWRHO,2)) :: LAYER_USE ! decrit si
!une couche de neige est utilisée effectivement
! variables pour evaluer exces d'eau en fin de snow3l  
REAL, DIMENSION(SIZE(PSNOWRHO,1),SIZE(PSNOWRHO,2))  :: ZWHOLDMAX,ZCORLIQ 
REAL, DIMENSION(SIZE(PTA))     :: ZSUMLIQHEATXS,ZSUMMASS_INI,ZSUMMASS_FIN, &
                              ZSUMHEAT_INI,ZSUMHEAT_FIN,ZMASS_DIFF,ZHEAT_DIFF, &
                              ZSUMMASS_PROV,ZSUMHEAT_PROV    
REAL, DIMENSION(SIZE(PSNOWRHO,1),SIZE(PSNOWRHO,2))  :: ZMASS_PROV,ZHEAT_PROV, &
                                                         ZSCAP_PROV 
INTEGER                         :: I  ! pour print diagnostics
LOGICAL                         ::LP ! pour print diagnostics
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ajout EB parametres dates init pour calcul age a rentrer plus tard dans une
! namelist
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWCRO',0,ZHOOK_HANDLE)
OMODIFS_EB=.TRUE.
OALB_GRAIN=.TRUE.
ORAD_GRAIN=.TRUE.
OCOMPACT_GRAIN=.TRUE.
OCOND_GRAIN=.TRUE.
ODRIFT_GRAIN=.TRUE.
OLAYER_VAR=.TRUE.

PGRNDFLUX=0.
PSNOWHMASS=0.
PHSNOW=0.
PRNSNOW=0.
PLES3L=0.
PLEL3L=0.
PHPSNOW=0.
PEVAPCOR=0.
PTHRUFAL=0.
! pour imprimer des diagnostics sur un des points
IF(SIZE(PTA)>= 1) THEN 
        LP=.FALSE.
        I=1
ELSE
        LP=.FALSE.
        I=1
ENDIF        
! - - ---------------------------------------------------
!
!       0.     Initialization
!               --------------
! NOTE that snow layer thickness is used throughout this code: SWE
! is only used to diagnose the thickness at the beginning of this routine
! and it is updated at the end of this routine.
!
!  PSNOWDZ(:,:) = PSNOWSWE(:,:)/PSNOWRHO(:,:)
!
INLVLS       = SIZE(PSNOWSWE(:,:),2)    ! total snow layers
!
! modifs_EB layer
WHERE (PSNOWSWE(:,:)>0.) 
        LAYER_USE(:,:)=.TRUE.
        PSNOWDZ(:,:) = PSNOWSWE(:,:)/PSNOWRHO(:,:)
ELSEWHERE
        LAYER_USE(:,:)=.FALSE.
        PSNOWDZ(:,:) = 0.
ENDWHERE        
INLVLS_USE(:)=0
DO JJ=1,INLVLS
    WHERE(LAYER_USE(:,JJ)) INLVLS_USE(:)=JJ
ENDDO
!
IF(TPTIME%TIME ==0.0) THEN
!write(*,) 'debut snow3l',TPTIME%TDATE%YEAR,TPTIME%TDATE%MONTH,TPTIME%TDATE%DAY,TPTIME%TIME,'points:', SIZE(ZSNOW)
  WRITE(*,FMT="(I4,2I4,F6.2,A12,I3,A12,I4)")  &
     TPTIME%TDATE%YEAR,TPTIME%TDATE%MONTH,TPTIME%TDATE%DAY,TPTIME%TIME/3600.,&
     'nlayer(I):',INLVLS_USE(I), ' nbpoints:', SIZE(ZSNOW) 
  WRITE(*,*) 'coef AGE et Z0: 90 x 5 et MIN(4, .. pour COMPACTN) LTHRM 0.04', &
   'ROf 1.5 vent hydrosoildif_6-b + new hydro' 
! write(*,*) 'Fraction neige =',PPSN3L(1)                   
ENDIF  
!
GSNOWFALL(:)    = .FALSE.
GMODIF_MAILLAGE(:)    = .TRUE.
ZSUMMASS_INI=SUM(PSNOWSWE(:,1:INLVLS))
ZSUMHEAT_INI=SUM(PSNOWHEAT(:,1:INLVLS))
!
!*       1.     Snow total depth
!               ----------------
!
! modifs_EB layer 
ZSNOW(:) = 0.
!DO JJ=1,SIZE(PSNOWDZ,2)
!  ZSNOW(:) = ZSNOW(:) + PSNOWDZ(:,JJ)  ! m
!END DO
DO JJ=1, SIZE(ZSNOW)
   ZSNOW(JJ)=SUM(PSNOWDZ(JJ,1:INLVLS_USE(JJ)))
ENDDO
!
! modifs_EB layer 
ZSNOWBIS(:)        = ZSNOW(:)
WHERE (LAYER_USE(:,:))
ZSNOWRHOBIS(:,:)   = PSNOWRHO(:,:)
ZSNOWHEATBIS(:,:)  = PSNOWHEAT(:,:)
ZSNOWGRAN1BIS(:,:) = PSNOWGRAN1(:,:)
ZSNOWGRAN2BIS(:,:) = PSNOWGRAN2(:,:) 
ZSNOWHISTBIS(:,:)  = PSNOWHIST(:,:)
ZSNOWAGEBIS(:,:)   = PSNOWAGE(:,:)
ZSNOWDZBIS(:,:)    = PSNOWDZ(:,:)
ENDWHERE
!
IF (LP) THEN
DO JJ=1,INLVLS_USE(I)        
write(*,*) JJ,'DZ', PSNOWDZ(I,JJ)
write (*,*) 'RHO', PSNOWRHO(I,JJ)   
write (*,*) 'HEAT',PSNOWHEAT(I,JJ)  
ENDDO
ENDIF
!*       2.     Snowfall
!               --------
! Caluclate uppermost density and thickness changes due to snowfall,
! and add heat content of falling snow
!
IF (.NOT.OLAYER_VAR) THEN
!        write(*,*) 'appel 3LFALL'
  CALL SNOWCROFALL(OGLACIER, &
                   PTSTEP,PSR,PTA,PVMOD,ZSNOWBIS,ZSNOWRHOBIS,ZSNOWDZBIS,    &
                   ZSNOWHEATBIS,PSNOWHMASS,PSNOWALB, PPERMSNOWFRAC, &
                  ZSNOWGRAN1BIS,ZSNOWGRAN2BIS,&
                  ZSNOWHISTBIS,GSNOWFALL) 
ELSE
!        write(*,*) 'appel NLFALLUPGRID'
!
  CALL SNOWNLFALL_UPGRID(TPTIME, OGLACIER,  &
                  PTSTEP,PSR,PTA,PVMOD,ZSNOWBIS,ZSNOWRHOBIS,ZSNOWDZBIS, &
                  ZSNOWHEATBIS,PSNOWHMASS,PSNOWALB,PPERMSNOWFRAC, &
                  ZSNOWGRAN1BIS,ZSNOWGRAN2BIS,&
                  ZSNOWHISTBIS,ZSNOWAGEBIS,GSNOWFALL, ZSNOWDZN,&
                  ZSNOWRHOF, ZSNOWDZF,ZSNOWGRAN1F, ZSNOWGRAN2F, ZSNOWHISTF,    &
                  ZSNOWAGEF, GMODIF_MAILLAGE,INLVLS_USE,LAYER_USE) 
ENDIF                
!
!
!*       3.     Update grid/discretization
!               --------------------------
! Reset grid to conform to model specifications:
IF (.NOT.OLAYER_VAR) THEN
!
  CALL SNOWCROUPGRID(ZSNOW, PSNOWDZ, ZSNOWDZN, PSNOWRHO,                     &
                                 PSNOWHEAT,PSNOWGRAN1, PSNOWGRAN2,         &
                                 PSNOWHIST,PSNOWHMASS,                     &
                                 GSNOWFALL, ZSNOWBIS, ZSNOWDZBIS,          &
                                 ZSNOWHEATBIS,ZSNOWRHOBIS, ZSNOWGRAN1BIS,     &
                                 ZSNOWGRAN2BIS,ZSNOWHISTBIS,PTSTEP,PSR,     &
                                 PTA,PVMOD) 
!ajout EB
! il faut mettre à jour SWE au cas où les couches ont été modifiées car 
! si OSNOW_METAMO, SWE est ensuite utilisé dans le calcul des 
! métamorphoses (calcul de la TEL massique).
  PSNOWSWE(:,:)     = PSNOWDZ(:,:)*PSNOWRHO(:,:)
!
ELSE
! bascule de bis à . pour PSNOW
  ZSNOW(:)      = ZSNOWBIS(:)
!ajout EB
!projection des variables de l'ancien maillage sur le nouveau (difficile a 
! paralleliser)
  IF(LP) WRITE(*,*) 'GMODIF_MAILLAGE:',GMODIF_MAILLAGE(I),'ZSNOWDZF=',ZSNOWDZF(I)
  DO JJ=1, SIZE(ZSNOW)
    IF(GMODIF_MAILLAGE(JJ)) THEN
!      write(*,*) 'appel NLGRIDFRESH'
! write(*,*) 'GMODIF_MAILLAGE:',JJ,GMODIF_MAILLAGE(JJ),'ZSNOWDZF=',ZSNOWDZF(JJ), &
!        PZENITH(JJ)
      IF(LP) WRITE(*,*) 'DZ', (PSNOWDZ(JJ,JJ1),JJ1=1,INLVLS_USE(JJ))
      IF(LP) WRITE(*,*) 'DZN', (ZSNOWDZN(JJ,JJ1),JJ1=1,INLVLS_USE(JJ))
      IF(LP) WRITE(*,*) 'RHO', (PSNOWRHO(JJ,JJ1),JJ1=1,INLVLS_USE(JJ))   
         
      CALL  SNOWNLGRIDFRESH_1D(ZSNOW(JJ),PSNOWDZ(JJ,:),ZSNOWDZN(JJ,:),   &
            PSNOWRHO(JJ,:),PSNOWHEAT(JJ,:),PSNOWGRAN1(JJ,:),PSNOWGRAN2(JJ,:), &
           PSNOWHIST(JJ,:),PSNOWAGE(JJ,:),GSNOWFALL(JJ), &
           ZSNOWRHOF(JJ),ZSNOWDZF(JJ),PSNOWHMASS(JJ),ZSNOWGRAN1F(JJ),&
           ZSNOWGRAN2F(JJ), ZSNOWHISTF(JJ),ZSNOWAGEF(JJ),   &
           INLVLS_USE(JJ),LAYER_USE(JJ,:))                                
    ENDIF
  ENDDO                                       
!ajout EB
! il faut mettre à jour SWE au cas où les couches ont été modifiées car 
! si OSNOW_METAMO, SWE est ensuite utilisé dans le calcul des 
! métamorphoses (calcul de la TEL massique).
  IF (OLAYER_VAR) THEN
    WHERE (LAYER_USE(:,:))
      PSNOWSWE(:,:)     = PSNOWDZ(:,:)*PSNOWRHO(:,:)
    ELSEWHERE
      PSNOWSWE(:,:)=0.0
      PSNOWRHO(:,:)=999.
      PSNOWDZ(:,:)=0.
      PSNOWGRAN1(:,:)=0.
      PSNOWGRAN2(:,:)=0.
      PSNOWHIST(:,:)=0.
      PSNOWAGE(:,:)=0.
      PSNOWHEAT(:,:)=0.
      ZSNOWTEMP(:,:)=XTT
      PSNOWLIQ(:,:)=0.
    ENDWHERE
  ENDIF
END IF                                

!
!DO JJ1=1, SIZE(ZSNOW)
IF(LP)  WRITE(*,FMT="(A8,F9.4,20(1x,F7.4))") 'maillage', 100*ZSNOW(I),   &
                      (PSNOWDZ(I,JJ)*100,JJ=1,INLVLS_USE(I)) 
!ENDDO                     
!write(*,FMT="(A7,20(1x,F5.0))") 'density',   & 
!                   (PSNOWRHO(1,JJ),JJ=1,INLVLS_USE(1))
!write(*,*) 'Fraction neige =',PPSN3L(1), ZSNOW(1)                   
!
!*       4.     Liquid water content and snow temperature
!               -----------------------------------------
!
! First diagnose snow temperatures and liquid
! water portion of the snow from snow heat content:
!
WHERE (LAYER_USE(:,:))
  ZSCAP(:,:)     = SNOW3LSCAP(PSNOWRHO)
!
  ZSNOWTEMP(:,:) = XTT + ( ((PSNOWHEAT(:,:)/PSNOWDZ(:,:))                   &
                + XLMTT*PSNOWRHO(:,:))/ZSCAP(:,:) ) 
!
  PSNOWLIQ(:,:)  = MAX(0.0,ZSNOWTEMP(:,:)-XTT)*ZSCAP(:,:)*                  &
                  PSNOWDZ(:,:)/(XLMTT*XRHOLW) 
!
  ZSNOWTEMP(:,:) = MIN(XTT,ZSNOWTEMP(:,:))
ENDWHERE
!
ZSUMMASS_PROV(I)=0.
ZSUMHEAT_PROV(I)=0.
ZSCAP_PROV(:,:)  = SNOW3LSCAP(PSNOWRHO-PSNOWLIQ*XRHOLW/MAX(PSNOWDZ,ZSNOWDZMIN))
DO JJ=1, INLVLS_USE(I)
  ZMASS_PROV(I,JJ)=PSNOWDZ(I,JJ)*PSNOWRHO(I,JJ)
  ZSUMMASS_PROV(I)=ZSUMMASS_PROV(I)+ZMASS_PROV(I,JJ)
  ZHEAT_PROV(I,JJ)=PSNOWDZ(I,JJ)*( ZSCAP_PROV(I,JJ)*(ZSNOWTEMP(I,JJ)-XTT)        &
                   - XLMTT*PSNOWRHO(I,JJ) ) + XLMTT*XRHOLW*PSNOWLIQ(I,JJ) 
  ZSUMHEAT_PROV(I)=ZSUMHEAT_PROV(I)+ZHEAT_PROV(I,JJ)
ENDDO
ZMASS_DIFF(I)= ZSUMMASS_PROV(I)-ZSUMMASS_INI(I)- &
          PSR(I)*PTSTEP 
ZHEAT_DIFF(I)= ZSUMHEAT_PROV(I)-ZSUMHEAT_INI(I)- &
                 PSNOWHMASS(I) 
!write(*,FMT="(A19,10(1x,E10.3))") ' masse section 4=',ZMASS_DIFF(1), &
 !          PSR(1)*PTSTEP, PRR(1)*PTSTEP
! 
!write(*,FMT="(A19,10(1x,E10.3))") ' Flux section 4=', &
 !         ZHEAT_DIFF(1)/PTSTEP, &
 !         PGRNDFLUX(1),PSNOWHMASS(1)/PTSTEP
!write(*,*) 'DZ', (PSNOWDZ(1,JJ),JJ=1,INLVLS_USE(1))
!write (*,*) 'RHO', (PSNOWRHO(1,JJ),JJ=1,INLVLS_USE(1))   
!write (*,*) 'HEAT',(PSNOWHEAT(1,JJ),JJ=1,INLVLS_USE(1))  
!write (*,*) 'Temp',(ZSNOWTEMP(1,JJ),JJ=1,INLVLS_USE(1))  
!write (*,*) 'LWC',(PSNOWLIQ(1,JJ),JJ=1,INLVLS_USE(1))
! write(*,*) 'attention modif calcul energie initiale'
ZSUMHEAT_INI(1)=ZSUMHEAT_PROV(1)-PSNOWHMASS(1)

!        4.BIS   Snow metamorphism (depends on the flag OSNOW_METAMO)
!                ----------------- 
!        
CALL SNOWCROMETAMO(PSNOWDZ,PSNOWGRAN1,PSNOWGRAN2,PSNOWHIST,ZSNOWTEMP,         &
                       PSNOWLIQ,PTSTEP,PSNOWSWE,INLVLS_USE) 
                
!

!*       5.     Snow Compaction
!               ---------------
! Calculate snow density: compaction/aging: density increases
!
CALL SNOWCROCOMPACTN(PTSTEP,PSNOWRHO,PSNOWDZ,ZSNOWTEMP,ZSNOW,    &
            PSNOWGRAN1, PSNOWGRAN2, PSNOWHIST, PSNOWLIQ,INLVLS_USE,LAYER_USE, &
            OCOMPACT_GRAIN) 
!         write(*,*) 'apres COMPACT, PSNOW, DZ(1)', ZSNOW(1),&
!         PSNOWDZ(1,1),PSNOWHEAT(1,1),ZSNOWTEMP(1,1)
        
!*       5.1    Snow Compaction and Metamorphism due to snow drift
!               ---------------
IF (ODRIFT_GRAIN) CALL SNOWDRIFT(PTSTEP, 1.5*PVMOD, PSNOWRHO,PSNOWDZ, ZSNOW, &
                   PSNOWGRAN1,PSNOWGRAN2,PSNOWHIST,INLVLS_USE,LAYER_USE) 
!
! Update snow heat content (J/m2):
!
! modifs_EB  importante sur energie fonction de densite seche
WHERE (LAYER_USE(:,:))
  ZSCAP(:,:)     = SNOW3LSCAP(PSNOWRHO-PSNOWLIQ*XRHOLW/MAX(PSNOWDZ,ZSNOWDZMIN))
  PSNOWHEAT(:,:) = PSNOWDZ(:,:)*( ZSCAP(:,:)*(ZSNOWTEMP(:,:)-XTT)        &
                  - XLMTT*PSNOWRHO(:,:) ) + XLMTT*XRHOLW*PSNOWLIQ(:,:) 
ENDWHERE
ZSUMMASS_PROV(I)=0.
ZSUMHEAT_PROV(I)=0.
ZSCAP_PROV(:,:)  = SNOW3LSCAP(PSNOWRHO-PSNOWLIQ*XRHOLW/MAX(PSNOWDZ,ZSNOWDZMIN))
DO JJ=1, INLVLS_USE(I)
  ZMASS_PROV(I,JJ)=PSNOWDZ(I,JJ)*PSNOWRHO(I,JJ)
  ZSUMMASS_PROV(I)=ZSUMMASS_PROV(I)+ZMASS_PROV(I,JJ)
  ZHEAT_PROV(I,JJ)=PSNOWDZ(I,JJ)*( ZSCAP_PROV(I,JJ)*(ZSNOWTEMP(I,JJ)-XTT)        &
                     - XLMTT*PSNOWRHO(I,JJ) ) + XLMTT*XRHOLW*PSNOWLIQ(I,JJ) 
  ZSUMHEAT_PROV(I)=ZSUMHEAT_PROV(I)+ZHEAT_PROV(I,JJ)
ENDDO
ZMASS_DIFF(I)= ZSUMMASS_PROV(I)-ZSUMMASS_INI(I)- &
            PSR(I)*PTSTEP 
ZHEAT_DIFF(I)= ZSUMHEAT_PROV(I)-ZSUMHEAT_INI(I)- &
                   PSNOWHMASS(I) 
!write(*,FMT="(A19,10(1x,E10.3))") ' masse section 5=',ZMASS_DIFF(1), &
!           PSR(1)*PTSTEP, PRR(1)*PTSTEP
!write(*,FMT="(A6,10(1x,E10.3))")'ratio:',PEVAP(1)*PTSTEP/ZMASS_DIFF, &
!      PLES3L(1)*PTSTEP/XLSTT/ZMASS_DIFF, PLEL3L(1)*PTSTEP/XLVTT/ZMASS_DIFF, &
!       PPSN3L(1) 
!write(*,FMT="(A19,10(1x,E10.3))") ' Flux section 5=', &
 !         ZHEAT_DIFF(1)/PTSTEP, PSNOWHMASS(1)/PTSTEP

IF (LP) THEN
  WRITE(*,*) 'fin section 5'
  WRITE(*,*) 'apres LEBUD=',  PTG(I),PSOILCOND(I)
  WRITE(*,*) 'DZ', (PSNOWDZ(I,JJ),JJ=1,INLVLS_USE(I))
  WRITE(*,*) 'RHO', (PSNOWRHO(I,JJ),JJ=1,INLVLS_USE(I))   
  WRITE(*,*) 'HEAT',(PSNOWHEAT(I,JJ),JJ=1,INLVLS_USE(I))  
  WRITE(*,*) 'Temp',(ZSNOWTEMP(I,JJ),JJ=1,INLVLS_USE(I))  
  WRITE(*,*) 'LWC',(PSNOWLIQ(I,JJ),JJ=1,INLVLS_USE(I))
ENDIF 
!
!*       6.     Solar radiation transmission
!               -----------------------------
!
! Heat source (-sink) term due to shortwave
! radiation transmission within the snowpack:
!
CALL SNOWCRORAD(TPTIME,OGLACIER,&
                ZSNOWDZMIN,PSW_RAD,PSNOWALB,PSNOWDZ,PSNOWRHO,  &
                PALB,ZRADSINK,ZRADXS,                          &
                PSNOWGRAN1, PSNOWGRAN2, PSNOWAGE,PPS,ORAD_GRAIN,  &
                PZENITH, INLVLS_USE, LAYER_USE) 
!
!write(*,*) 'apres LRAD, ZRADXS=', ZRADXS(1)
!
!*       7.     Heat transfer and surface energy budget
!               ---------------------------------------
! Snow thermal conductivity:
!
CALL SNOWCROTHRM(PSNOWRHO,ZSCOND,ZSNOWTEMP,PPS,PSNOWLIQ,INLVLS_USE,OCOND_GRAIN)
!
! Precipitation heating term:
! Rainfall renders it's heat to the snow when it enters
! the snowpack:
!
PHPSNOW(:)     = PRR(:)*XCL*(MAX(XTT,PTA(:))-XTT)    ! (W/m2)
! write(*,*) 'apres LRTHRM , DZ(1)', PSNOWDZ(1,1),PSNOWHEAT(1,1),ZSNOWTEMP(1,1)
!
! Surface Energy Budget calculations using ISBA linearized form
! and standard ISBA turbulent transfer formulation
!
! write(*,*) 'avant LEBUD=',  PTG(1),PSOILCOND(1)
!write(*,*) 'PZ0, PZ0EFF,PZ0H :',PZ0(1), PZ0EFF(1),PZ0H(1)
!write(*,*) 'attention on les multiplie par xx!'
CALL SNOWCROEBUD(HSNOWRES,                                                   &
                 PPEW_A_COEF, PPEW_B_COEF,                                    &
                 PPET_A_COEF, PPEQ_A_COEF, PPET_B_COEF, PPEQ_B_COEF,          &
                 ZSNOWDZMIN,                                                  &
                 PZREF,ZSNOWTEMP(:,1),PSNOWRHO(:,1),PSNOWLIQ(:,1),ZSCAP(:,1), &
                 ZSCOND(:,1),ZSCOND(:,2),                                     &
                 PUREF,PEXNS,PEXNA,PDIRCOSZW,PVMOD,                           &
                 PLW_RAD,PSW_RAD,PTA,PQA,PPS,PTSTEP,                          &
                 PSNOWDZ(:,1),PSNOWDZ(:,2),PSNOWALB,5.*PZ0,5.*PZ0EFF,5.*PZ0H, &
                 ZSFCFRZ,ZRADSINK(:,1),PHPSNOW,                               &
                 ZCT,PEMISNOW,PRHOA,ZTSTERM1,ZTSTERM2,ZRA,PCDSNOW,PCHSNOW,    &
                 ZQSAT, ZDQSAT, ZRSRA, ZVMOD_IC,                              &
                 ZPET_A_COEF_T,ZPEQ_A_COEF_T,ZPET_B_COEF_T,ZPEQ_B_COEF_T      ) 
!
IF (LP) THEN
 WRITE(*,*) 'apres LEBUD=',  PTG(I),PSOILCOND(I)
 WRITE(*,*) 'DZ', (PSNOWDZ(I,JJ),JJ=1,INLVLS_USE(I))
 WRITE(*,*) 'RHO', (PSNOWRHO(I,JJ),JJ=1,INLVLS_USE(I))   
 WRITE(*,*) 'HEAT',(PSNOWHEAT(I,JJ),JJ=1,INLVLS_USE(I))  
 WRITE(*,*) 'Temp',(ZSNOWTEMP(I,JJ),JJ=1,INLVLS_USE(I))  
 WRITE(*,*) 'LWC',(PSNOWLIQ(I,JJ),JJ=1,INLVLS_USE(I))
ENDIF 
! Heat transfer: simple diffusion along the thermal gradient
!
ZSNOWTEMPO1(:) = ZSNOWTEMP(:,1) ! save surface snow temperature before update
!
!write(*,*) 'avant LSOLVT , DZ(1)', PSNOWDZ(1,1),PSNOWHEAT(1,1),ZSNOWTEMP(1,1)
 !write (*,*) 'avant LSOLVT',ZSCOND(1,INLVLS_USE(1)),ZSCAP(1,INLVLS_USE(1)),  &
 !PTG(1),  PSOILCOND(1),PD_G(1), ZSNOWTEMP(1,INLVLS_USE(1)) 
!write(*,*) 'avant LSOLVT'
!write(*,*) 'ZSCOND', (ZSCOND(1,JJ),JJ=1,INLVLS_USE(1))
!write(*,*) 'ZSCAP', (ZSCAP(1,JJ),JJ=1,INLVLS_USE(1))
!write(*,*) 'ZRADSINK', (ZRADSINK(1,JJ),JJ=1,INLVLS_USE(1))
!write(*,*) ZCT (1),ZTSTERM1 (1),ZTSTERM2 (1)
CALL SNOWCROSOLVT(PTSTEP,ZSNOWDZMIN,PSNOWDZ,ZSCOND,ZSCAP,PTG,                &
                  PSOILCOND,PD_G,ZRADSINK,ZCT,ZTSTERM1,ZTSTERM2,              &
                  ZPET_A_COEF_T,ZPEQ_A_COEF_T,ZPET_B_COEF_T,ZPEQ_B_COEF_T,    &
                  ZTA_IC,ZQA_IC,PGRNDFLUX, ZSNOWTEMP ,ZSNOWFLUX,              &
                  INLVLS_USE, LAYER_USE                                       ) 
!
ZSUMMASS_PROV(I)=0.
ZSUMHEAT_PROV(I)=0.
ZSCAP_PROV(:,:)  = SNOW3LSCAP(PSNOWRHO-PSNOWLIQ*XRHOLW/MAX(PSNOWDZ,ZSNOWDZMIN))
DO JJ=1, INLVLS_USE(I)
  ZMASS_PROV(I,JJ)=PSNOWDZ(I,JJ)*PSNOWRHO(I,JJ)
  ZSUMMASS_PROV(I)=ZSUMMASS_PROV(I)+ZMASS_PROV(I,JJ)
  ZHEAT_PROV(I,JJ)=PSNOWDZ(I,JJ)*( ZSCAP_PROV(I,JJ)*(ZSNOWTEMP(I,JJ)-XTT)        &
                     - XLMTT*PSNOWRHO(I,JJ) ) + XLMTT*XRHOLW*PSNOWLIQ(I,JJ) 
  ZSUMHEAT_PROV(I)=ZSUMHEAT_PROV(I)+ZHEAT_PROV(I,JJ)
ENDDO
ZMASS_DIFF(I)= ZSUMMASS_PROV(I)-ZSUMMASS_INI(I)- &
            PSR(I) 
ZHEAT_DIFF(I)= ZSUMHEAT_PROV(I)-ZSUMHEAT_INI(I)- &
            (-PGRNDFLUX(I))*PTSTEP-PSNOWHMASS(I) 
IF(LP) WRITE(*,FMT="(A19,10(1x,E10.3))") ' masse section 7=',ZMASS_DIFF(I), &
            PSR(I)*PTSTEP, PRR(I)*PTSTEP 
!IF(LP) write(*,FMT="(A6,10(1x,E10.3))")'ratio:',PEVAP(I)*PTSTEP/ZMASS_DIFF, &
!      PLES3L(I)*PTSTEP/XLSTT/ZMASS_DIFF, PLEL3L(I)*PTSTEP/XLVTT/ZMASS_DIFF, &
!       PPSN3L(I) 
IF(LP) WRITE(*,FMT="(A19,10(1x,E10.3))") ' Flux section 7=', &
           ZHEAT_DIFF(I)/PTSTEP, &
           PGRNDFLUX(I),PSNOWHMASS(I)/PTSTEP 
IF(LP) WRITE(*,*) 'apres LSOLVT Flux sol=', PGRNDFLUX(I), ZSNOW(I), &
               ZSNOWTEMP(I,INLVLS_USE(I)), PTG(I),ZSNOWTEMP(I,1) 
!
IF (LP) THEN
  WRITE(*,*) 'apres section 7'
  WRITE(*,*) 'DZ', (PSNOWDZ(I,JJ),JJ=1,INLVLS_USE(I))
  WRITE(*,*) 'RHO', (PSNOWRHO(I,JJ),JJ=1,INLVLS_USE(I))   
  WRITE(*,*) 'HEAT',(PSNOWHEAT(I,JJ),JJ=1,INLVLS_USE(I))  
  WRITE(*,*) 'Temp',(ZSNOWTEMP(I,JJ),JJ=1,INLVLS_USE(I))  
  WRITE(*,*) 'LWC',(PSNOWLIQ(I,JJ),JJ=1,INLVLS_USE(I))
ENDIF 
!
!*       8.     Surface fluxes
!               --------------
!
CALL SNOWCROFLUX(ZSNOWTEMP(:,1),PSNOWDZ(:,1),PEXNS,PEXNA,           &
                 PCDSNOW,PVMOD,ZVMOD_IC,                             &
                 PTSTEP,PSNOWALB,PSW_RAD,PEMISNOW,ZLWUPSNOW,PLW_RAD, &
                 ZTA_IC,ZSFCFRZ,ZQA_IC,PHPSNOW,                      &
                 ZSNOWTEMPO1,ZSNOWFLUX,ZCT,ZRADSINK(:,1),            &
                 ZQSAT,ZDQSAT,ZRSRA,                                 &
                 PRNSNOW,PHSNOW,PGFLUXSNOW,PLES3L,PLEL3L,PEVAP,      &
                 PUSTAR,GSFCMELT                                     ) 
!  write(*,*) 'apres LFLUX , DZ(1)', PSNOWDZ(1,1),PSNOWHEAT(1,1),ZSNOWTEMP(1,1)
ZSUMMASS_PROV(I)=0.
ZSUMHEAT_PROV(I)=0.
ZSCAP_PROV(:,:)  = SNOW3LSCAP(PSNOWRHO-PSNOWLIQ*XRHOLW/MAX(PSNOWDZ,ZSNOWDZMIN))
DO JJ=1, INLVLS_USE(I)
  ZMASS_PROV(I,JJ)=PSNOWDZ(I,JJ)*PSNOWRHO(I,JJ)
  ZSUMMASS_PROV(I)=ZSUMMASS_PROV(I)+ZMASS_PROV(I,JJ)
  ZHEAT_PROV(I,JJ)=PSNOWDZ(I,JJ)*( ZSCAP_PROV(I,JJ)*(ZSNOWTEMP(I,JJ)-XTT)        &
                     - XLMTT*PSNOWRHO(I,JJ) ) + XLMTT*XRHOLW*PSNOWLIQ(I,JJ) 
  ZSUMHEAT_PROV(I)=ZSUMHEAT_PROV(I)+ZHEAT_PROV(I,JJ)
ENDDO
ZMASS_DIFF(I)= ZSUMMASS_PROV(I)-ZSUMMASS_INI(I)- &
            PSR(I) 
ZHEAT_DIFF(I)= ZSUMHEAT_PROV(I)-ZSUMHEAT_INI(I)- &
            (-PGRNDFLUX(I)-PHSNOW(I)+PRNSNOW(I)-  &
              PLEL3L(I)-PLES3L(I)+PHPSNOW(I))*PTSTEP-PSNOWHMASS(I) 
IF(LP) WRITE(*,FMT="(A19,10(1x,E10.3))") ' masse section 8=',ZMASS_DIFF(I), &
            PSR(I)*PTSTEP 
if(LP) WRITE(*,FMT="(A19,20(1x,E10.3))") ' Flux section 8=', &
            ZHEAT_DIFF(I)/PTSTEP, &
            PGRNDFLUX(I),PSNOWHMASS(I)/PTSTEP,PHSNOW(I),PRNSNOW(I),PLES3L(I), &
            PLEL3L(I), PHPSNOW(I), ZSNOWFLUX(I) 
  !
!
!*       9.     Snow melt
!               ---------
!
! First Test to see if snow pack vanishes during this time step:
!
!  IF((PSNOWGRAN1(1,1)>80.).and.(PSNOWGRAN2(1,1)>2.E-2))then
!        write(*,*) 'pb5 psnowgran',PSNOWGRAN1(1,1),PSNOWGRAN2(1,1) &
!                    , PSNOWRHO(1,1),PSNOWDZ(1,1)
 !write(*,*) 'avant LGONE Flux sol=',PGRNDFLUX(1)
! endif
!CALL SNOW3LGONE(PTSTEP,PPSN3L,PLEL3L,PLES3L,PSNOWRHO,                     &
!                PSNOWHEAT,ZRADSINK(:,INLVLS),PEVAPCOR,PTHRUFAL,PGRNDFLUX, &
!                PGFLUXSNOW,PSNOWDZ,PSNOWLIQ,ZSNOWTEMP,ZRADXS,  )
! modifs_EB Layer Attention on passe desormais ZRADSINK(:,:) au lieu de 
! ZRADSINK(:,INLVLS)
CALL SNOWCROGONE(PTSTEP,PPSN3L,PLEL3L,PLES3L,PSNOWRHO,                     &
                 PSNOWHEAT,ZRADSINK,PEVAPCOR,PTHRUFAL,PGRNDFLUX, &
                 PGFLUXSNOW,PSNOWDZ,PSNOWLIQ,ZSNOWTEMP,ZRADXS,ZSCAP,    &
                 PRR,INLVLS_USE,LAYER_USE) 
!
 !write(*,*) 'apres LGONE Flux sol=',PGRNDFLUX(1),PTHRUFAL(1)
! Add radiation not absorbed by snow to soil/vegetation interface flux
! (for thin snowpacks):
!
PGRNDFLUX(:) = PGRNDFLUX(:) + ZRADXS(:)
 !write(*,*) 'apres LGONE et correction, Flux sol=',PGRNDFLUX(1),ZRADXS(1)

! test et agregation de couche en cas de fonte totale d'une couche

IF(OLAYER_VAR) CALL SNOWCROLAYER_GONE(PTSTEP,ZSCAP,ZSNOWTEMP,PSNOWDZ,         &
                             PSNOWRHO,PSNOWLIQ,PSNOWGRAN1,PSNOWGRAN2,   &
                             PSNOWHIST,PSNOWAGE,PLES3L, INLVLS_USE,LAYER_USE ) 
IF (LP) THEN
 WRITE(*,*) 'apres LLAYERGONE=',  PTG(I),PSOILCOND(I)
 WRITE(*,*) 'DZ', (PSNOWDZ(I,JJ),JJ=1,INLVLS_USE(I))
 WRITE(*,*) 'RHO', (PSNOWRHO(I,JJ),JJ=1,INLVLS_USE(I))   
 WRITE(*,*) 'HEAT',(PSNOWHEAT(I,JJ),JJ=1,INLVLS_USE(I))  
 WRITE(*,*) 'Temp',(ZSNOWTEMP(I,JJ),JJ=1,INLVLS_USE(I))  
 WRITE(*,*) 'LWC',(PSNOWLIQ(I,JJ),JJ=1,INLVLS_USE(I))
ENDIF                             
!
ZSUMMASS_PROV(I)=0.
ZSUMHEAT_PROV(I)=0.
ZSCAP_PROV(:,:)  = SNOW3LSCAP(PSNOWRHO-PSNOWLIQ*XRHOLW/MAX(PSNOWDZ,ZSNOWDZMIN))
DO JJ=1, INLVLS_USE(I)
  ZMASS_PROV(I,JJ)=PSNOWDZ(I,JJ)*PSNOWRHO(I,JJ)
  ZSUMMASS_PROV(I)=ZSUMMASS_PROV(I)+ZMASS_PROV(I,JJ)
  ZHEAT_PROV(I,JJ)=PSNOWDZ(I,JJ)*( ZSCAP_PROV(I,JJ)*(ZSNOWTEMP(I,JJ)-XTT)        &
                     - XLMTT*PSNOWRHO(I,JJ) ) + XLMTT*XRHOLW*PSNOWLIQ(I,JJ) 
  ZSUMHEAT_PROV(I)=ZSUMHEAT_PROV(I)+ZHEAT_PROV(I,JJ)
ENDDO
ZMASS_DIFF(I)= ZSUMMASS_PROV(I)-ZSUMMASS_INI(I)- &
            PSR(I) 
ZHEAT_DIFF(I)= ZSUMHEAT_PROV(I)-ZSUMHEAT_INI(I)- &
            (-PGRNDFLUX(I)-PHSNOW(I)+PRNSNOW(I)-  &
              PLEL3L(I)-PLES3L(I)+PHPSNOW(I))*PTSTEP-PSNOWHMASS(I) 
if(LP) WRITE(*,FMT="(A25,10(1x,E10.3))") ' masse apres LLAYER_GONE=',ZMASS_DIFF(1), &
             PSR(1)*PTSTEP, PRR(1)*PTSTEP,PTHRUFAL(1)*PTSTEP,PEVAP(1)*PTSTEP,&
             PLES3L(1)*PTSTEP/XLSTT, PLEL3L(1)*PTSTEP/XLVTT 
!if(LP)  write(*,FMT="(A6,10(1x,E10.3))")'ratio:',PEVAP(1)*PTSTEP/ZMASS_DIFF, &
!       PLES3L(1)*PTSTEP/XLSTT/ZMASS_DIFF, PLEL3L(1)*PTSTEP/XLVTT/ZMASS_DIFF, &
!        PPSN3L(1) 
if(LP) WRITE(*,FMT="(A25,20(1x,E10.3))") ' Flux apres LLAYER_GONE=', &
            ZHEAT_DIFF(1)/PTSTEP, &
            PGRNDFLUX(1),PSNOWHMASS(1)/PTSTEP,PHSNOW(1),PRNSNOW(1),PLES3L(1), &
            PLEL3L(1), PHPSNOW(1) 
!
! For "normal" melt: transform excess heat content into snow liquid:
!
CALL SNOWCROMELT(PTSTEP,ZSCAP,ZSNOWTEMP,PSNOWDZ,PSNOWRHO,  &
                 PSNOWLIQ,ZMELTXS, INLVLS_USE,LAYER_USE) 
!                
! Add any excess heat for melting to underlying surface
! (for vanishingly thin snowpacks):
!
PGRNDFLUX(:) = PGRNDFLUX(:) + ZMELTXS(:)
!
IF (LP) THEN
 WRITE(*,*) 'apres LMELT et correction meltxs Flux sol=',PGRNDFLUX(I),ZMELTXS(I)
 WRITE(*,*) 'DZ', (PSNOWDZ(I,JJ),JJ=1,INLVLS_USE(I))
 WRITE(*,*) 'RHO', (PSNOWRHO(I,JJ),JJ=1,INLVLS_USE(I))   
 WRITE(*,*) 'HEAT',(PSNOWHEAT(I,JJ),JJ=1,INLVLS_USE(I))  
 WRITE(*,*) 'Temp',(ZSNOWTEMP(I,JJ),JJ=1,INLVLS_USE(I))  
 WRITE(*,*) 'LWC',(PSNOWLIQ(I,JJ),JJ=1,INLVLS_USE(I))
ENDIF
ZSUMMASS_PROV(I)=0.
ZSUMHEAT_PROV(I)=0.
ZSCAP_PROV(:,:)  = SNOW3LSCAP(PSNOWRHO-PSNOWLIQ*XRHOLW/MAX(PSNOWDZ,ZSNOWDZMIN))
DO JJ=1, INLVLS_USE(I)
  ZMASS_PROV(I,JJ)=PSNOWDZ(I,JJ)*PSNOWRHO(I,JJ)
  ZSUMMASS_PROV(I)=ZSUMMASS_PROV(I)+ZMASS_PROV(I,JJ)
  ZHEAT_PROV(I,JJ)=PSNOWDZ(I,JJ)*( ZSCAP_PROV(I,JJ)*(ZSNOWTEMP(I,JJ)-XTT)        &
                     - XLMTT*PSNOWRHO(I,JJ) ) + XLMTT*XRHOLW*PSNOWLIQ(I,JJ) 
  ZSUMHEAT_PROV(I)=ZSUMHEAT_PROV(I)+ZHEAT_PROV(I,JJ)
ENDDO
ZMASS_DIFF(I)= ZSUMMASS_PROV(I)-ZSUMMASS_INI(I)- &
            (PSR(I)-PTHRUFAL(I))*PTSTEP 
ZHEAT_DIFF(I)= ZSUMHEAT_PROV(I)-ZSUMHEAT_INI(I)- &
            (-PGRNDFLUX(I)-PHSNOW(I)+PRNSNOW(I)-  &
              PLEL3L(I)-PLES3L(I)+PHPSNOW(I))*PTSTEP-PSNOWHMASS(I) 
IF(LP) WRITE(*,FMT="(A25,10(1x,E10.3))") ' masse apres LMELT=',ZMASS_DIFF(I), &
             PSR(I)*PTSTEP, PRR(I)*PTSTEP,PTHRUFAL(I)*PTSTEP,PEVAP(I)*PTSTEP,&
             PLES3L(I)*PTSTEP/XLSTT, PLEL3L(I)*PTSTEP/XLVTT 
!if(LP) write(*,FMT="(A6,10(1x,E10.3))")'ratio:',PEVAP(I)*PTSTEP/ZMASS_DIFF, &
!      PLES3L(I)*PTSTEP/XLSTT/ZMASS_DIFF, PLEL3L(I)*PTSTEP/XLVTT/ZMASS_DIFF, &
!       PPSN3L(I) 
IF(LP) WRITE(*,FMT="(A25,20(1x,E10.3))") ' Flux apres LMELT=', &
            ZHEAT_DIFF(I)/PTSTEP, &
            PGRNDFLUX(I),PSNOWHMASS(I)/PTSTEP,PHSNOW(I),PRNSNOW(I),PLES3L(I), &
            PLEL3L(I), PHPSNOW(I)                 
           
!
!*      10.     Snow water flow and refreezing
!               ------------------------------
! Liquid water vertical transfer and possible snowpack runoff
! And refreezing/freezing of meltwater/rainfall (ripening of the snow)
!
CALL SNOWCROREFRZ(PTSTEP,PRR,PSNOWRHO,ZSNOWTEMP,PSNOWDZ,PSNOWLIQ,PTHRUFAL, &
                  ZSCAP,PLEL3L,INLVLS_USE,LAYER_USE) 
! modifs_EB ajout d'un terme d'energie pour la pluie si la tempe de surface
!  de la neige est négative après LREFRZ -idem terme temperature de HMASS)
! PHPSNOW    = PHPSNOW(:)+ PRR(:)*XCI*(ZSNOWTEMP(:,1)-XTT)    ! (W/m2)
!
IF (LP) THEN
 write(*,*) 'apres LREFRZ=',  PTG(I),PSOILCOND(I)
 write(*,*) 'DZ', (PSNOWDZ(I,JJ),JJ=1,INLVLS_USE(I))
 write (*,*) 'RHO', (PSNOWRHO(I,JJ),JJ=1,INLVLS_USE(I))   
 write (*,*) 'HEAT',(PSNOWHEAT(I,JJ),JJ=1,INLVLS_USE(I))  
 write (*,*) 'Temp',(ZSNOWTEMP(I,JJ),JJ=1,INLVLS_USE(I))  
 write (*,*) 'LWC',(PSNOWLIQ(I,JJ),JJ=1,INLVLS_USE(I))
ENDIF 
ZSUMMASS_PROV(I)=0.
ZSUMHEAT_PROV(I)=0.
ZSCAP_PROV(:,:)  = SNOW3LSCAP(PSNOWRHO-PSNOWLIQ*XRHOLW/MAX(PSNOWDZ,ZSNOWDZMIN))
DO JJ=1, INLVLS_USE(I)
ZMASS_PROV(I,JJ)=PSNOWDZ(I,JJ)*PSNOWRHO(I,JJ)
ZSUMMASS_PROV(I)=ZSUMMASS_PROV(I)+ZMASS_PROV(I,JJ)
ZHEAT_PROV(I,JJ)=PSNOWDZ(I,JJ)*( ZSCAP_PROV(I,JJ)*(ZSNOWTEMP(I,JJ)-XTT)        &
                     - XLMTT*PSNOWRHO(I,JJ) ) + XLMTT*XRHOLW*PSNOWLIQ(I,JJ) 
ZSUMHEAT_PROV(I)=ZSUMHEAT_PROV(I)+ZHEAT_PROV(I,JJ)
ENDDO
ZMASS_DIFF(I)= ZSUMMASS_PROV(I)-ZSUMMASS_INI(I)- &
            (PSR(I)+PRR(I)-PTHRUFAL(I)-PLEL3L(I)/XLVTT)*PTSTEP 
ZHEAT_DIFF(I)= ZSUMHEAT_PROV(I)-ZSUMHEAT_INI(I)- &
            (-PGRNDFLUX(I)-PHSNOW(I)+PRNSNOW(I)-  &
              PLEL3L(I)-PLES3L(I)+PHPSNOW(I))*PTSTEP-PSNOWHMASS(I) 
IF(LP) write(*,FMT="(A25,10(1x,E10.3))") ' masse apres LREFRZ=',ZMASS_DIFF(I), &
             PSR(I)*PTSTEP, PRR(I)*PTSTEP,PTHRUFAL(I)*PTSTEP,PEVAP(I)*PTSTEP,&
             PLES3L(I)*PTSTEP/XLSTT, PLEL3L(I)*PTSTEP/XLVTT 
           
IF(LP) write(*,FMT="(A25,20(1x,E10.3))") ' Flux apres LREFRZ=', &
            ZHEAT_DIFF(I)/PTSTEP, &
            PGRNDFLUX(I),PSNOWHMASS(I)/PTSTEP,PHSNOW(I),PRNSNOW(I),PLES3L(I), &
            PLEL3L(I), PHPSNOW(I) 
!
!
        ZCORLIQ=0.
        WHERE(LAYER_USE(:,:))    
          ZWHOLDMAX(:,:) = SNOW3LHOLD(PSNOWRHO,PSNOWDZ)
          ZCORLIQ(:,:)  = PSNOWLIQ(:,:) -  ZWHOLDMAX(:,:)
        ENDWHERE
!
!*      11.     Snow Evaporation/Sublimation mass updates:
!               ------------------------------------------
!
CALL SNOWCROEVAPN(PPSN3L,PLES3L,PLEL3L,PTSTEP,ZSNOWTEMP(:,1),PSNOWRHO(:,1),  &
                  PSNOWDZ(:,1),PSNOWLIQ(:,1),PEVAPCOR,PSNOWHMASS) 
IF(LP)   write(*,*) 'apres LEVAPN , DZ(I)',PSNOWDZ(I,1),PSNOWHEAT(I,1),ZSNOWTEMP(I,1)
IF (LP) THEN
 write(*,*) 'DZ', (PSNOWDZ(I,JJ),JJ=1,INLVLS_USE(I))
 write (*,*) 'RHO', (PSNOWRHO(I,JJ),JJ=1,INLVLS_USE(I))   
 write (*,*) 'HEAT',(PSNOWHEAT(I,JJ),JJ=1,INLVLS_USE(I))  
 write (*,*) 'Temp',(ZSNOWTEMP(I,JJ),JJ=1,INLVLS_USE(I))  
 write (*,*) 'LWC',(PSNOWLIQ(I,JJ),JJ=1,INLVLS_USE(I))
ENDIF 
!
! If all snow in uppermost layer evaporates/sublimates, re-distribute
! grid (below could be evoked for vanishingly thin snowpacks):
!
CALL SNOWCROEVAPGONE(PSNOWHEAT,PSNOWDZ,PSNOWRHO,ZSNOWTEMP,PSNOWLIQ,PSNOWGRAN1,&
                     PSNOWGRAN2,PSNOWHIST,PSNOWAGE,INLVLS_USE,LAYER_USE) 
IF(LP) write(*,*) 'apres LEVAPGONE , DZ(I)',  PSNOWDZ(I,1),PSNOWHEAT(I,1),ZSNOWTEMP(I,1)
IF (LP) THEN
 write(*,*) 'DZ', (PSNOWDZ(I,JJ),JJ=1,INLVLS_USE(I))
 write (*,*) 'RHO', (PSNOWRHO(I,JJ),JJ=1,INLVLS_USE(I))   
 write (*,*) 'HEAT',(PSNOWHEAT(I,JJ),JJ=1,INLVLS_USE(I))  
 write (*,*) 'Temp',(ZSNOWTEMP(I,JJ),JJ=1,INLVLS_USE(I))  
 write (*,*) 'LWC',(PSNOWLIQ(I,JJ),JJ=1,INLVLS_USE(I))
ENDIF 
!
!*      12.     Update surface albedo:
!               ----------------------
! Snow clear sky albedo:
!
CALL SNOWCROALB(TPTIME,OGLACIER,&
                PSNOWALB,PTSTEP,PSNOWLIQ(:,1),PSNOWDZ(:,1),PSNOWRHO(:,1),   &
                GSFCMELT,PSR,PPERMSNOWFRAC,PSNOWGRAN1(:,1),PSNOWGRAN2(:,1), &
                PSNOWAGE(:,1),PSNOWGRAN1(:,2),PSNOWGRAN2(:,2),PSNOWAGE(:,2),&
                PPS, PZENITH, INLVLS_USE,OALB_GRAIN) 
!
!*      13.     Update snow heat content:
!               -------------------------
! Update the heat content (variable stored each time step)
! using current snow temperature and liquid water content:
!
! First, make check to make sure heat content not too large
! (this can result due to signifigant heating of thin snowpacks):
! add any excess heat to ground flux:
!
!2 variables pour tests
ZSUMLIQHEATXS(:) =0.0
ZCORLIQ(:,:) =0.0
IF(OMODIFS_EB)  THEN
        WHERE(LAYER_USE(:,:))    
           ZWHOLDMAX(:,:) = SNOW3LHOLD(PSNOWRHO,PSNOWDZ)
        ENDWHERE
ENDIF
!IF(.NOT.OMODIFS_EB) write(*,*) 'attention pas de prise en compte ZLIQHEATXS'             
DO JJ=1,INLVLS
     IF(.NOT.OMODIFS_EB) THEN
!modifs_EB Layer
        WHERE(JJ<=INLVLS_USE(:))
          ZLIQHEATXS(:)  = MAX(0.0, PSNOWLIQ(:,JJ)*XRHOLW - &
              0.10*PSNOWDZ(:,JJ)*PSNOWRHO(:,JJ)) *XLMTT/PTSTEP 
          ZSUMLIQHEATXS(:)=ZSUMLIQHEATXS(:)+ ZLIQHEATXS(:)                    
        ENDWHERE
     ELSE
        WHERE(JJ<=INLVLS_USE(:))
          ZLIQHEATXS(:)  = MAX(0.0, PSNOWLIQ(:,JJ)*XRHOLW - &
           ZWHOLDMAX(:,JJ)*XRHOLW) *XLMTT/PTSTEP 
          ZSUMLIQHEATXS(:)=ZSUMLIQHEATXS(:)+ ZLIQHEATXS(:)                    
        ENDWHERE
     ENDIF
     WHERE(JJ<=INLVLS_USE(:))
        PSNOWLIQ(:,JJ) = PSNOWLIQ(:,JJ) - ZLIQHEATXS(:)*PTSTEP/(XRHOLW*XLMTT)
!       ZCORLIQ(:,JJ)=MIN(0.0,PSNOWLIQ(:,JJ))
        PSNOWLIQ(:,JJ) = MAX(0.0, PSNOWLIQ(:,JJ))
        PGRNDFLUX(:)   = PGRNDFLUX(:)   + ZLIQHEATXS(:)
     ENDWHERE
!    if (jj<=inlvls_use(1).AND.ZLIQHEATXS(1)>0.01) write(*,*)  &
!    'JJ,ZCORLIQ,heatxs,liq,grndflux, temp, rho:', JJ, &
!              ZCORLIQ(1,JJ),ZLIQHEATXS(1),PSNOWLIQ(1,JJ), &
!           ZSNOWTEMP(1,JJ),PSNOWRHO(1,JJ)
ENDDO
!modifs_EB Layer
WHERE (LAYER_USE(:,:))
PSNOWTEMP(:,:)    = ZSNOWTEMP(:,:)
!
ZSCAP(:,:)        = SNOW3LSCAP(PSNOWRHO)
!
PSNOWHEAT(:,:)    = PSNOWDZ(:,:)*( ZSCAP(:,:)*(PSNOWTEMP(:,:)-XTT)        &
                     - XLMTT*PSNOWRHO(:,:) ) + XLMTT*XRHOLW*PSNOWLIQ(:,:) 
!write(*,*) 'Fin snow3l , DZ(1)',  PSNOWDZ(1,1),PSNOWHEAT(1,1)
!
PSNOWSWE(:,:)     = PSNOWDZ(:,:)*PSNOWRHO(:,:)
ELSEWHERE
PSNOWSWE(:,:)=0.
PSNOWHEAT(:,:) =0.
PSNOWRHO(:,:)=999.
PSNOWTEMP(:,:)=0.
PSNOWDZ(:,:)=0.
ENDWHERE

!
!DO JJ=1,SIZE(PSNOWDZ,2)
!write(*,*) JJ,'DZ', PSNOWDZ(1,JJ)
!write (*,*) 'RHO', PSNOWRHO(1,JJ)   
!write (*,*) 'HEAT',PSNOWHEAT(1,JJ)  
!write (*,*) 'Temp',PSNOWTEMP(1,JJ)  
!write (*,*) 'Gra1',PSNOWGRAN1(1,JJ)  
!write (*,*) 'Gra2',PSNOWGRAN2(1,JJ)  
!ENDDO
ZSUMMASS_FIN(I)=SUM(PSNOWSWE(I,1:INLVLS))
ZSUMHEAT_FIN(I)=SUM(PSNOWHEAT(I,1:INLVLS))
ZMASS_DIFF(I)= ZSUMMASS_FIN(I)-ZSUMMASS_INI(I)- &
            (PSR(I)+PRR(I)-PTHRUFAL(I)-PEVAP(I))*PTSTEP  - &
            PEVAPCOR(I)*PTSTEP 
! correction PVAPCOR dessus prise en compte seulement si manto n'a pas disparu 
ZHEAT_DIFF(I)= ZSUMHEAT_FIN(I)-ZSUMHEAT_INI(I)- &
            (-PGRNDFLUX(I)-PHSNOW(I)+PRNSNOW(I)-  &
              PLEL3L(I)-PLES3L(I)+PHPSNOW(I))*PTSTEP &
               -PSNOWHMASS(I)    &
        -PEVAPCOR(I)*PTSTEP*PSNOWDZ(I,1)/MAX(UEPSI,PSNOWDZ(I,1))*  &
         (ABS(PLEL3L(I))*XLVTT/MAX(UEPSI,ABS(PLEL3L(I)))+ &
          ABS(PLES3L(I))*XLSTT/MAX(UEPSI,ABS(PLES3L(I)))) 
! correction PVAPCOR dessus prise en compte seulement si manto n'a pas disparu 
IF (INLVLS_USE(I)>0) THEN
 write(*,FMT="(I4,2I4,F4.0,A7,F5.2,A10,F7.1,A11,F6.2,A13,F6.2)")  &
     TPTIME%TDATE%YEAR,TPTIME%TDATE%MONTH,TPTIME%TDATE%DAY,TPTIME%TIME/3600.,&
          'HTN= ',SUM(PSNOWDZ(I,1:INLVLS_USE(I))), 'FLUX Sol=', PGRNDFLUX(I),&
  'Tsurf_sol=',PTG(I)-273.16, 'Tbase_neige=',PSNOWTEMP(I,INLVLS_USE(I))-273.16 
ENDIF
DO JJ=1,SIZE(ZSNOW)
!IF(INLVLS_USE(JJ)>0) write(*,*) 'SOL:',JJ,INLVLS_USE(JJ),PGRNDFLUX(JJ),PTG(JJ),&
! PSNOWTEMP(jj,INLVLS_USE(JJ)),PSNOWTEMP(jj,1),PZENITH(JJ)           
       do jj1=1,INLVLS_USE(JJ)        
       if (PSNOWTEMP(jj,jj1) < 100.) then
           write(*,*) 'pb tempe snow :',jj,jj1,PSNOWTEMP(jj,jj1)
           write(*,*) 'pzenith =',pzenith(jj)
           write(*,*) 'INLVLS_USE(JJ):',INLVLS_USE(JJ)
           write(*,*) PSNOWDZ(JJ,1:INLVLS_USE(JJ))
           write(*,*) PSNOWRHO(JJ,1:INLVLS_USE(JJ))
           write(*,*) LAYER_USE(JJ,:)

           stop 'erreur tempe snow'
        endif
        enddo
ENDDO!
!write(*,FMT="(A19,10(1x,E10.3))") 'bilan masse: diff=',ZMASS_DIFF(1), &
!           PSR(1)*PTSTEP, PRR(1)*PTSTEP,PTHRUFAL(1)*PTSTEP,PEVAP(1)*PTSTEP,&
!           PLES3L(1)*PTSTEP/XLSTT, PLEL3L(1)*PTSTEP/XLVTT,PEVAPCOR(1)*PTSTEP,&
!           ZSUMLIQHEATXS(1)*PTSTEP/XLMTT
!write(*,FMT="(A6,10(1x,E10.3))")'ratio:',PEVAP(1)*PTSTEP/ZMASS_DIFF, &
!      PLES3L(1)*PTSTEP/XLSTT/ZMASS_DIFF, PLEL3L(1)*PTSTEP/XLVTT/ZMASS_DIFF, &
!       PPSN3L(1) 
!write(*,FMT="(A19,12(1x,E10.3))") 'bilan  Flux energie', &
!          ZHEAT_DIFF(1)/PTSTEP, &
!          PGRNDFLUX(1),PSNOWHMASS(1)/PTSTEP,PHSNOW(1),PRNSNOW(1),PLES3L(1), &
!          PLEL3L(1), PHPSNOW(1),PEVAPCOR(1)*XLVTT,PEVAPCOR(1)*XLSTT, &
!          PEVAPCOR(1)*(ABS(PLEL3L(1))*XLVTT/MAX(UEPSI,ABS(PLEL3L(1)))+ &
!            ABS(PLES3L(1))*XLSTT/MAX(UEPSI,ABS(PLES3L(1))))
!write(*,FMT="(A14,10(1x,E10.3))") ' masse/energie:', &
!           ZSUMMASS_FIN(1),ZSUMMASS_INI(1),ZSUMHEAT_FIN(1),ZSUMHEAT_INI(1)
!DO JJ1=1,SIZE(PTA)
!          write(*,FMT="(A5,20(1x,F5.0))") 'tempe',   & 
!                    (PSNOWTEMP(JJ1,JJ)-XTT,JJ=1,INLVLS_USE(JJ1))
! write(*,FMT="(A11,20(1x,F5.0))") 'dry density',   & 
!                    (PSNOWRHO(JJ1,JJ)-PSNOWLIQ(JJ1,JJ)*XRHOLW/  &
!                     MAX(PSNOWDZ(JJ1,JJ),ZSNOWDZMIN),JJ=1,INLVLS_USE(JJ1))
!ENDDO
!
if(LP)  write(*,*) PTHRUFAL(1), PGRNDFLUX(1), PEVAPCOR(1)
if(LP)  write(*,*) PRNSNOW(1), PHSNOW(1), PGFLUXSNOW(1), PLES3L(1), PLEL3L(1), &
                                          PHPSNOW(1), PCDSNOW(1), PEVAP(1) 
if(LP)  write(*,*) PCHSNOW(1), PEMISNOW(1), PSNOWHMASS(1)
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWCRO',1,ZHOOK_HANDLE)
CONTAINS
!
!
!
!####################################################################
!####################################################################
!####################################################################
SUBROUTINE SNOWCROFALL(OGLACIER,PTSTEP,PSR,PTA,PVMOD,                         &
            PSNOW,PSNOWRHO,PSNOWDZ,PSNOWHEAT,PSNOWHMASS,PSNOWALB,PPERMSNOWFRAC,&
            PSNOWGRAN1,PSNOWGRAN2,PSNOWHIST, OSNOWFALL) 
!
!!    PURPOSE
!!    -------
!     Calculate changes to snowpack resulting from snowfall.
!     Update mass, heat content and grain parameter of uppermost layer.
!
!
USE MODD_CSTS,     ONLY : XLMTT, XTT, XCI
USE MODD_SNOW_PAR, ONLY : XRHOSMIN_ES, XSNOWDMIN, XANSMAX,XAGLAMAX,XSNOWCRITD
USE MODD_SNOW_METAMO
!
USE MODE_SNOW3L
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
LOGICAL, INTENT(IN)                 :: OGLACIER   ! True = Over permanent snow and ice, 
!                                                     initialise WGI=WSAT,
!                                                     Hsnow>=10m and allow 0.8<SNOALB<0.85
                                                ! False = No specific treatment
REAL, INTENT(IN)                    :: PTSTEP
!
REAL, DIMENSION(:), INTENT(IN)      :: PSR, PTA, PVMOD, PPERMSNOWFRAC
!
REAL, DIMENSION(:), INTENT(INOUT)   :: PSNOW, PSNOWALB
!
REAL, DIMENSION(:,:), INTENT(INOUT) :: PSNOWRHO, PSNOWDZ, PSNOWHEAT
!
REAL, DIMENSION(:), INTENT(OUT)     :: PSNOWHMASS
!
REAL, DIMENSION(:,:), INTENT(INOUT) :: PSNOWGRAN1, PSNOWGRAN2, PSNOWHIST
!
LOGICAL, DIMENSION(:), INTENT(INOUT):: OSNOWFALL    
!*      0.2    declarations of local variables
!
INTEGER JJ
!
INTEGER                             :: INLVLS
!
REAL                                :: ZDELTA    
!
REAL, DIMENSION(SIZE(PTA))          :: ZSNOWFALL, ZRHOSNEW,        &
                                        ZSNOW, ZSNOWTEMP,           &
                                        ZSNOWFALL_DELTA, ZSCAP, ZANSMAX, &
                                        ZSDEN, ZSPHE, ZDIAMD,ZDIAMV,&
                                        ZDIAMN,ZSPHERD,ZSPHERV,     &
                                        ZSPHERN,ZDENT 
!
! ISBA-ES CROCUS (Pahaut 1976): snowfall density coefficients:
!
REAL, PARAMETER                      :: ZSNOWFALL_A_SN = 109.0  ! kg/m3
REAL, PARAMETER                      :: ZSNOWFALL_B_SN =   6.0  ! kg/(m3 K)
REAL, PARAMETER                      :: ZSNOWFALL_C_SN =  26.0  ! kg/(m7/2 s1/2)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
! ajout EB
!
!-------------------------------------------------------------------------------
!
! 0. Initialize:
! ------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWCROFALL',0,ZHOOK_HANDLE)
ZRHOSNEW(:)     = XRHOSMIN_ES
ZSNOWFALL(:)    = 0.0
ZSCAP(:)        = 0.0
ZSNOW(:)        = PSNOW(:)
INLVLS          = SIZE(PSNOWDZ(:,:),2)
ZSDEN(:)        = 0.0
ZSPHE(:)        = 0.0
!
PSNOWHMASS(:)   = 0.0
ZDELTA=0.0
!
ZDELTA=1.0  ! Facteur tenant compte de l'activation des métamorphoses. 
!
! 1. Incorporate snowfall into snowpack:
! --------------------------------------
!
!
! Heat content of newly fallen snow (J/m2):
! NOTE for now we assume the snowfall has
! the temperature of the snow surface upon reaching the snow.
! This is done as opposed to using the air temperature since
! this flux is quite small and has little to no impact
! on the time scales of interest. If we use the above assumption
! then, then the snowfall advective heat flux is zero.
!
ZSNOWTEMP(:)  = XTT
!
WHERE (PSR(:) > 0.0 .AND. PSNOWDZ(:,1)>0.)
  ZSCAP(:)      = SNOW3LSCAP(PSNOWRHO(:,1))
  ZSNOWTEMP(:)  = XTT + (PSNOWHEAT(:,1) +                              &
                   XLMTT*PSNOWRHO(:,1)*PSNOWDZ(:,1))/                   &
                   (ZSCAP(:)*MAX(XSNOWDMIN/INLVLS,PSNOWDZ(:,1))) 
  ZSNOWTEMP(:)  = MIN(XTT, ZSNOWTEMP(:))
END WHERE
!
WHERE (PSR(:) > 0.0 .AND. PSNOWGRAN1(:,1)<0)
!
  PSNOWHMASS(:) = PSR(:)*(XCI*(ZSNOWTEMP(:)-XTT)-XLMTT)*PTSTEP
!
! Snowfall density: Following CROCUS (Pahaut 1976)
!
  ZRHOSNEW(:) = MAX(XRHOSMIN_ES, ZSNOWFALL_A_SN + ZSNOWFALL_B_SN*(PTA(:)-XTT)+ &
                    ZSNOWFALL_C_SN*SQRT(PVMOD(:))) 
   ZSDEN(:)      = ZDELTA*MAX(MIN(XNDEN1*PVMOD(:)-XNDEN2,XNDEN3),-XGRAN)
   ZSPHE(:)      = ZDELTA*MIN(MAX(XNSPH1*PVMOD(:)+XNSPH2,XNSPH3),XNSPH4)     
!
! Augment total pack depth:
!
   ZSNOWFALL(:)  = PSR(:)*PTSTEP/ZRHOSNEW(:)    ! snowfall thickness (m)
!
   OSNOWFALL(:) = ZSNOWFALL(:)>PSNOW(:)/10 .AND. PSNOW(:)+ZSNOWFALL(:)>XSNOWCRITD
!      
!
   PSNOW(:)      = PSNOW(:) + ZSNOWFALL(:)
!
! Fresh snowfall changes the snowpack
! density, increases the total liquid water
! equivalent: in uppermost snow layer:
!

   PSNOWGRAN1(:,1) = ZDELTA*(PSNOWDZ(:,1)*PSNOWRHO(:,1)*PSNOWGRAN1(:,1) + ZSNOWFALL(:)*ZRHOSNEW(:)*ZSDEN(:))/     &
                    (PSNOWDZ(:,1)*PSNOWRHO(:,1)+ZSNOWFALL(:)*ZRHOSNEW(:)) 
   PSNOWGRAN2(:,1) = ZDELTA*(PSNOWDZ(:,1)*PSNOWRHO(:,1)*PSNOWGRAN2(:,1) + ZSNOWFALL(:)*ZRHOSNEW(:)*ZSPHE(:))/     &
                    (PSNOWDZ(:,1)*PSNOWRHO(:,1)+ZSNOWFALL(:)*ZRHOSNEW(:)) 
   PSNOWHIST(:,1)  = 0.0
!   
   PSNOWRHO(:,1)   = (PSNOWDZ(:,1)*PSNOWRHO(:,1) + ZSNOWFALL(:)*ZRHOSNEW(:))/     &
                    (PSNOWDZ(:,1)+ZSNOWFALL(:)) 
   PSNOWDZ(:,1)    = PSNOWDZ(:,1) + ZSNOWFALL(:)
!
! Add energy of snowfall to snowpack:
! Update heat content (J/m2) (therefore the snow temperature
! and liquid content):
!
   PSNOWHEAT(:,1)  = PSNOWHEAT(:,1) + PSNOWHMASS(:)
!
END WHERE
!
!
WHERE (PSR(:) > 0.0 .AND. PSNOWGRAN1(:,1)>=0)
!
  PSNOWHMASS(:) = PSR(:)*(XCI*(ZSNOWTEMP(:)-XTT)-XLMTT)*PTSTEP
!
! Snowfall density: Following CROCUS (Pahaut 1976)
!
   ZRHOSNEW(:)   = MAX(XRHOSMIN_ES, ZSNOWFALL_A_SN + ZSNOWFALL_B_SN*(PTA(:)-XTT)+         &
                    ZSNOWFALL_C_SN*SQRT(PVMOD(:))) 
!
   ZSDEN(:)      = ZDELTA*MAX(MIN(XNDEN1*PVMOD(:)-XNDEN2,XNDEN3),-XGRAN)
   ZSPHE(:)      = ZDELTA*MIN(MAX(XNSPH1*PVMOD(:)+XNSPH2,XNSPH3),XNSPH4)     
!
! Augment total pack depth:
!
   ZSNOWFALL(:)  = PSR(:)*PTSTEP/ZRHOSNEW(:)    ! snowfall thickness (m)
!
   OSNOWFALL(:) = ZSNOWFALL(:)>PSNOW(:)/10 .AND. PSNOW(:)+ZSNOWFALL(:)>XSNOWCRITD
!      
!
   PSNOW(:)      = PSNOW(:) + ZSNOWFALL(:)
!
! Fresh snowfall changes the snowpack
! density, increases the total liquid water
! equivalent: in uppermost snow layer:
!
   ZDIAMD(:)   = -ZSDEN(:)*XDIAET/XGRAN+              &
                         (1+ZSDEN(:)/XGRAN)*(ZSPHE(:) &
                         *XDIAGF/XGRAN+(1-ZSPHE(:)/XGRAN)&
                         *XDIAFP)   
   ZSPHERD(:)  = ZSPHE(:)/XGRAN                
   ZDIAMV(:)   = PSNOWGRAN2(:,1)
   ZSPHERV(:)  = PSNOWGRAN1(:,1)/XGRAN
   ZDIAMN(:)   = (ZDIAMD(:)*ZRHOSNEW(:)*ZSNOWFALL(:)+ZDIAMV(:)*PSNOWDZ(:,1)*PSNOWRHO(:,1))/ &
                 (PSNOWDZ(:,1)*PSNOWRHO(:,1)+ZSNOWFALL(:)*ZRHOSNEW(:)) 
   ZSPHERN(:)  = (ZSPHERD(:)*ZRHOSNEW(:)*ZSNOWFALL(:)+ZSPHERV(:)*PSNOWDZ(:,1)*PSNOWRHO(:,1))/ &
                   (PSNOWDZ(:,1)*PSNOWRHO(:,1)+ZSNOWFALL(:)*ZRHOSNEW(:))  
   PSNOWHIST(:,1)=0                      
!   
   PSNOWRHO(:,1)   = (PSNOWDZ(:,1)*PSNOWRHO(:,1) + ZSNOWFALL(:)*ZRHOSNEW(:))/     &
                    (PSNOWDZ(:,1)+ZSNOWFALL(:)) 
   PSNOWDZ(:,1)    = PSNOWDZ(:,1) + ZSNOWFALL(:)
!
! Add energy of snowfall to snowpack:
! Update heat content (J/m2) (therefore the snow temperature
! and liquid content):
!
   PSNOWHEAT(:,1)  = PSNOWHEAT(:,1) + PSNOWHMASS(:)
!
END WHERE
!                   
WHERE(PSR(:)>0.AND.PSNOWGRAN1(:,1)>=0)
    WHERE(ZDIAMN(:)<ZSPHERN(:)*XDIAGF+(1-ZSPHERN(:))*XDIAFP)
        ZDENT(:)=(ZDIAMN(:)-(ZSPHERN(:)*XDIAGF+(1-ZSPHERN(:))*XDIAFP))/ &
                 (XDIAET-(ZSPHERN(:)*XDIAGF+(1-ZSPHERN(:))*XDIAFP)) 
        PSNOWGRAN1(:,1) = -XGRAN*ZDENT(:)
        PSNOWGRAN2(:,1) = XGRAN*ZSPHERN(:)
    ELSEWHERE
        PSNOWGRAN1(:,1) = XGRAN*ZSPHERN(:)
        PSNOWGRAN2(:,1) = ZDIAMN(:)
    END WHERE
END WHERE 
! 2. Case of new snowfall on a previously snow-free surface:
! ----------------------------------------------------------
!
! When snow first falls on a surface devoid of snow,
! redistribute the snow mass throughout the 3 layers:
! (temperature already set in the calling routine
! for this case), also, intialize the albedo:
!
IF(OGLACIER)THEN
   ZANSMAX(:) = XAGLAMAX * PPERMSNOWFRAC(:) + XANSMAX * (1.0-PPERMSNOWFRAC(:))
ELSE
   ZANSMAX(:) = XANSMAX
ENDIF
ZSNOWFALL_DELTA(:)    = 0.0
WHERE(ZSNOW(:) == 0.0 .AND. PSR(:) > 0.0)
   ZSNOWFALL_DELTA(:) = 1.0
   PSNOWALB(:)        = ZANSMAX(:)
END WHERE
!
DO JJ=1,INLVLS

  PSNOWGRAN1(:,JJ) = ZSNOWFALL_DELTA(:)*ZSDEN(:)               + &
                   (1.0-ZSNOWFALL_DELTA(:))*PSNOWGRAN1(:,JJ)  
  PSNOWGRAN2(:,JJ) = ZSNOWFALL_DELTA(:)*ZSPHE(:)               + &
                   (1.0-ZSNOWFALL_DELTA(:))*PSNOWGRAN2(:,JJ)  
  PSNOWHIST(:,JJ)  = ZSNOWFALL_DELTA(:)*0.0                    + &
                   (1.0-ZSNOWFALL_DELTA(:))*PSNOWHIST(:,JJ) 
                       
   PSNOWDZ(:,JJ)    = ZSNOWFALL_DELTA(:)*(ZSNOWFALL(:) /INLVLS) + &
                      (1.0-ZSNOWFALL_DELTA(:))*PSNOWDZ(:,JJ) 
!
   PSNOWHEAT(:,JJ)  = ZSNOWFALL_DELTA(:)*(PSNOWHMASS(:)/INLVLS) + &
                      (1.0-ZSNOWFALL_DELTA(:))*PSNOWHEAT(:,JJ) 
!

   PSNOWRHO(:,JJ)   = ZSNOWFALL_DELTA(:)*ZRHOSNEW(:)            + &
                       (1.0-ZSNOWFALL_DELTA(:))*PSNOWRHO(:,JJ)                   
ENDDO
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWCROFALL',1,ZHOOK_HANDLE)

!
!
END SUBROUTINE SNOWCROFALL
!####################################################################
!####################################################################
!####################################################################
        SUBROUTINE SNOWCROCOMPACTN(PTSTEP,PSNOWRHO,PSNOWDZ,          &
                    PSNOWTEMP,PSNOW,PSNOWGRAN1,PSNOWGRAN2,PSNOWHIST, &
                    PSNOWLIQ,INLVLS_USE,LAYER_USE,OCOMPACT_GRAIN      ) 
!
!!    PURPOSE
!!    -------
!     Snow compaction due to overburden and settling.
!     Mass is unchanged: layer thickness is reduced
!     in proportion to density increases. Method
!     of Anderson (1976): see Loth and Graf, 1993,
!     J. of Geophys. Res., 98, 10,451-10,464.
!
!
USE MODD_CSTS,     ONLY : XTT, XG
USE MODD_SNOW_PAR, ONLY : XRHOSMAX_ES
! modifs_EB pour tassement selon Crocus
USE MODD_SNOW_METAMO
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
REAL, INTENT(IN)                    :: PTSTEP
!
REAL, DIMENSION(:,:), INTENT(IN)    :: PSNOWTEMP
!
REAL, DIMENSION(:,:), INTENT(INOUT) :: PSNOWRHO, PSNOWDZ
!
REAL, DIMENSION(:), INTENT(OUT)     :: PSNOW
!
! modifs_EB pour tassement selon Crocus
REAL, DIMENSION(:,:), INTENT(IN) :: PSNOWGRAN1, PSNOWGRAN2, &
                                              PSNOWHIST,PSNOWLIQ 
! modifs_EB layers
INTEGER, DIMENSION(:), INTENT(IN)      :: INLVLS_USE
LOGICAL, DIMENSION(:,:), INTENT(IN)    :: LAYER_USE
LOGICAL, INTENT(IN)    :: OCOMPACT_GRAIN
!
!*      0.2    declarations of local variables
!
INTEGER JJ,JJ1
!
INTEGER                             :: INLVLS
!
REAL, DIMENSION(SIZE(PSNOWRHO,1),SIZE(PSNOWRHO,2)) :: ZSNOWRHO2, ZSETTLE, &
                                                       ZVISCOCITY, ZSMASS, &
                                                       ZWSNOWDZ 
!
REAL, DIMENSION(SIZE(PSNOW))         :: ZSMASSC
!
! ISBA-ES Compaction/Settling Coefficients from Loth and Graf (1993)
! following Mellor (1964) and Anderson (1976):
! see Boone, Meteo-France/CNRM Note de Centre No. 70 (2002)
!
REAL, PARAMETER                      :: ZSNOWCMPCT_RHOD  = 150.0  ! (kg/m3)
REAL, PARAMETER                      :: ZSNOWCMPCT_ACM   = 2.8e-6 ! (1/s)
REAL, PARAMETER                      :: ZSNOWCMPCT_BCM   = 0.04   ! (1/K)
REAL, PARAMETER                      :: ZSNOWCMPCT_CCM   = 0.460  ! (m3/kg)
REAL, PARAMETER                      :: ZSNOWCMPCT_V0    = 3.7e7  ! (Pa/s)
REAL, PARAMETER                      :: ZSNOWCMPCT_VT    = 0.081  ! (1/K)
REAL, PARAMETER                      :: ZSNOWCMPCT_VR    = 0.018  ! (m3/kg)
! modifs_EB pour tassement selon Crocus
REAL, PARAMETER                      ::  VVISC1=7.62237E6
REAL, PARAMETER                      ::  VVISC3=0.023
REAL, PARAMETER                      ::  VVISC4=.1
REAL, PARAMETER                      ::  VVISC5=1.
REAL, PARAMETER                      ::  VVISC6=60.
REAL, PARAMETER                      ::  VVISC7=10.
REAL, PARAMETER                      ::  VRO11=250.
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!write(*,*) 'attention viscosités fausses a verifier dans crocus et ISBA modifs_EB'
!-------------------------------------------------------------------------------
!
! 0. Initialization:
! ------------------
!
!modifs_EB Layer
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWCROCOMPACTN',0,ZHOOK_HANDLE)
WHERE (LAYER_USE(:,:))
  ZSNOWRHO2(:,:)  = PSNOWRHO(:,:)
  ZSETTLE(:,:)    = ZSNOWCMPCT_ACM
  ZVISCOCITY(:,:) = ZSNOWCMPCT_V0
ENDWHERE
INLVLS          = SIZE(PSNOWDZ(:,:),2)
!
!
! 1. Cumulative snow mass (kg/m2):
! --------------------------------
!
!modifs_EB Layer
WHERE (LAYER_USE(:,:))
ZWSNOWDZ(:,:) = PSNOWDZ(:,:)*PSNOWRHO(:,:)
ENDWHERE
ZSMASSC(:)    = 0.0
DO JJ=1,INLVLS
!modifs_EB Layer
WHERE (JJ<=INLVLS_USE(:))
     ZSMASS(:,JJ)    = ZSMASSC(:) + ZWSNOWDZ(:,JJ)
     ZSMASSC(:)      = ZSMASSC(:) + ZWSNOWDZ(:,JJ)
ENDWHERE
ENDDO
!
!modifs_EB Layer
IF(.NOT.OCOMPACT_GRAIN) THEN
! compaction selon ISBA-ES        
! 2. Compaction/Settling
! ----------------------
! Compaction/settling if density below upper limit
! (compaction is generally quite small above ~ 500 kg m-3):
!
!WHERE(PSNOWRHO(:,:) < XRHOSMAX_ES)
!modifs_EB Layer
  WHERE(PSNOWRHO(:,:) < XRHOSMAX_ES.AND.LAYER_USE(:,:))
!
! First calculate settling due to freshly fallen snow:
!
   ZSETTLE(:,:)      = ZSNOWCMPCT_ACM*EXP(                                      &
                       -ZSNOWCMPCT_BCM*(XTT-PSNOWTEMP(:,:))                      &
                       -ZSNOWCMPCT_CCM*MAX(0.0,                                  &
                        PSNOWRHO(:,:)-ZSNOWCMPCT_RHOD)) 
!
! Snow viscocity:
!
   ZVISCOCITY(:,:)   = ZSNOWCMPCT_V0*EXP( ZSNOWCMPCT_VT*(XTT-PSNOWTEMP(:,:)) +        &
                        ZSNOWCMPCT_VR*PSNOWRHO(:,:) ) 
!
!
! Calculate snow density: compaction from weight/over-burden
! Anderson 1976 method:
!
!
   ZSNOWRHO2(:,:)      = PSNOWRHO(:,:) + PSNOWRHO(:,:)*PTSTEP*(          &
                         (XG*ZSMASS(:,:)/ZVISCOCITY(:,:))                 &
                        + ZSETTLE(:,:) ) 
  END WHERE
ELSE
DO JJ1=1, SIZE(PSNOW)
  DO JJ=1, INLVLS
!write(*,*) 'INLVLS_USE, LAYER_USE',INLVLS_USE(1), LAYER_USE(1,1)
   IF(JJ<=INLVLS_USE(JJ1)) THEN
!        write(*,*) 'dans COMPACTN', &
!        PSNOWRHO(1,JJ), PSNOWTEMP(1,JJ),VVISC3,VVISC4, VRO11 ,&
!         VVISC3*PSNOWRHO(1,JJ)+ VVISC4*ABS(XTT-PSNOWTEMP(1,JJ))
!        write(*,*) 'dans COMPACTN',VVISC1 ,EXP(VVISC3*PSNOWRHO(JJ1,JJ)+       &
!          VVISC4*ABS(XTT-PSNOWTEMP(JJ1,JJ)))
! compaction selon Crocus
     ZVISCOCITY(JJ1,JJ)=VVISC1 *EXP(VVISC3*PSNOWRHO(JJ1,JJ)+       &
            VVISC4*ABS(XTT-PSNOWTEMP(JJ1,JJ)))*PSNOWRHO(JJ1,JJ)/VRO11 
!        write(*,*) 'dans COMPACTN', ZVISCOCITY(JJ1,JJ)
  ! CHANGEMENT DE VISCOSITE SI TENEUR EN EAU LIQUIDE OU FAIBLE SPHERICITE.
  ! CHANGE OF THE VISCOSITY IF LIQUID WATER CONTENT OR LOW SPHERICITY
     IF (PSNOWLIQ(JJ1,JJ)>UEPSI) THEN
                ZVISCOCITY(JJ1,JJ)=ZVISCOCITY(JJ1,JJ)/        &
                    (VVISC5+VVISC6*PSNOWLIQ(JJ1,JJ)/PSNOWDZ(JJ1,JJ)) 
     ENDIF
     IF ((PSNOWGRAN1(JJ1,JJ)>=0..AND.PSNOWGRAN1(JJ1,JJ) < VGRAN6)  &
              .AND. PSNOWHIST(JJ1,JJ) == NVHIS1) THEN    
              ZVISCOCITY(JJ1,JJ)=ZVISCOCITY(JJ1,JJ)*   &
                    MIN(4.,EXP(MIN(VDIAM1,PSNOWGRAN2(JJ1,JJ)-VDIAM4)/VDIAM6)) 
! test ci-dessus pour limiter effet des gobelets sur le tassement 
!write(*,*) 'GR1,GR2, EXP,',PSNOWGRAN1(JJ1,JJ),PSNOWGRAN2(JJ1,JJ), &
!           EXP(MIN(VDIAM1,PSNOWGRAN2(JJ1,JJ)-VDIAM4)/VDIAM6)
!                    EXP(MIN(VDIAM1,PSNOWGRAN2(JJ1,JJ)-VDIAM4)/VDIAM6)
      ENDIF
      IF(PSNOWLIQ(JJ1,JJ)/PSNOWDZ(JJ1,JJ) <= 0.01 .AND.        &
                         PSNOWHIST(JJ1,JJ)  >= NVHIS2) THEN   
                 ZVISCOCITY(JJ1,JJ)=ZVISCOCITY(JJ1,JJ)*VVISC7
      ENDIF
   ENDIF   ! fin test JJ /INLVLS_USE
  ENDDO    ! fin boucle JJ
ENDDO      ! fin boucle JJ1
!
  WHERE (LAYER_USE(:,:))
   ZSNOWRHO2(:,:)      = PSNOWRHO(:,:) + PSNOWRHO(:,:)*PTSTEP*(          &
                         (XG*ZSMASS(:,:)/ZVISCOCITY(:,:)))                  
  END WHERE
ENDIF
DO JJ=1, INLVLS_USE(1)
!Write(*,FMT="(A5,E9.3,2F8.2,F7.2,E9.3,F5.1,F7.3)") 'visco',  ZVISCOCITY(1,JJ),&
!           PSNOWRHO(1,JJ),ZSNOWRHO2(1,JJ) , &
!PSNOWGRAN1(1,JJ),PSNOWGRAN2(1,JJ),PSNOWHIST(1,JJ),PSNOWLIQ(1,JJ)/PSNOWDZ(1,JJ)
ENDDO
!
! Conserve mass by decreasing grid thicknesses in response
! to density increases
!
  WHERE (LAYER_USE(:,:))
   PSNOWDZ(:,:)         = PSNOWDZ(:,:)*(PSNOWRHO(:,:)/ZSNOWRHO2(:,:))
  END WHERE
!
!
!
! 3. Update total snow depth and density profile:
! -----------------------------------------------
!
! Compaction/augmentation of total snowpack depth
!
!PSNOW(:) = 0.
!DO JJ=1,SIZE(PSNOWDZ,2)
!  PSNOW(:) = PSNOW(:) + PSNOWDZ(:,JJ)
!END DO
! modifs_EB layer
DO JJ=1, SIZE(PSNOWDZ,1)
   PSNOW(JJ)=SUM(PSNOWDZ(JJ,1:INLVLS_USE(JJ)))
ENDDO
!
! Update density (kg m-3):
!
!modifs_EB Layer
WHERE (LAYER_USE(:,:))
PSNOWRHO(:,:)  = ZSNOWRHO2(:,:)
END WHERE
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWCROCOMPACTN',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE SNOWCROCOMPACTN
!####################################################################
!####################################################################
!####################################################################
        SUBROUTINE SNOWCROTRANSF(PSNOW,PSNOWDZ,PSNOWDZN,   &
                                 PSNOWRHO,PSNOWHEAT        ) 
!
!!    PURPOSE
!!    -------
!     Snow mass and heat redistibution due to grid thickness
!     configuration resetting. Total mass and heat content
!     of the overall snowpack unchanged/conserved within this routine.
!
!
USE MODD_SNOW_PAR, ONLY : XSNOWCRITD
!
IMPLICIT NONE
!
!
!*      0.1    declarations of arguments
!
REAL, DIMENSION(:), INTENT(IN)      :: PSNOW
!
REAL, DIMENSION(:,:), INTENT(INOUT) :: PSNOWHEAT, PSNOWRHO, PSNOWDZ, &
                                        PSNOWDZN 
!
!*      0.2    declarations of local variables
!
INTEGER JJ
!
INTEGER                             :: INLVLS
!
REAL, DIMENSION(SIZE(PSNOW))        :: ZSUMHEAT, ZSUMSWE, ZSNOWMIX_DELTA
!
REAL, DIMENSION(SIZE(PSNOWRHO,1),SIZE(PSNOWRHO,2)) :: ZSNOWRHON,     &
                                        ZSNOWHEATN 
!
REAL, DIMENSION(SIZE(PSNOWRHO,1),SIZE(PSNOWRHO,2)-1) :: ZSNOWZO,     &
                                        ZSNOWZN, ZSNOWDDZ, ZDELTA 
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------
!
! 0. Initialization:
! ------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWCROTRANSF',0,ZHOOK_HANDLE)
INLVLS = SIZE(PSNOWDZ(:,:),2)
!
!
! 1. Calculate vertical grid depths (m):
! --------------------------------------
!
ZSNOWZO(:,1)     = PSNOWDZ(:,1)
ZSNOWZN(:,1)     = PSNOWDZN(:,1)
!
DO JJ=2,INLVLS-1
   ZSNOWZO(:,JJ) = ZSNOWZO(:,JJ-1) + PSNOWDZ(:,JJ)
   ZSNOWZN(:,JJ) = ZSNOWZN(:,JJ-1) + PSNOWDZN(:,JJ)
ENDDO
!
! 2. Calculate thickness changes (m):
! -----------------------------------
!
ZSNOWDDZ(:,:)    = ZSNOWZN(:,:) - ZSNOWZO(:,:)
!
! Calculate the delta function:
!
ZDELTA(:,:)    = 0.0
WHERE(ZSNOWDDZ(:,:) > 0.0) ZDELTA(:,:) = 1.0
!
!
! 3. Calculate mass and heat transfers due to grid adjustment/changes:
! --------------------------------------------------------------------
! Do transfers at boundaries first:
! Upper layer:
!
ZSNOWRHON(:,1)  = ( PSNOWDZ(:,1)*PSNOWRHO(:,1) + ZSNOWDDZ(:,1)*      &
                   (     ZDELTA(:,1) *PSNOWRHO(:,2) +                 &
                    (1.0-ZDELTA(:,1))*PSNOWRHO(:,1) ) )               &
                   /PSNOWDZN(:,1) 
!
ZSNOWHEATN(:,1) = PSNOWHEAT(:,1) + ZSNOWDDZ(:,1)*                    &
                   ((    ZDELTA(:,1) *PSNOWHEAT(:,2)/PSNOWDZ(:,2)) +  &
                   ((1.0-ZDELTA(:,1))*PSNOWHEAT(:,1)/PSNOWDZ(:,1)) ) 

! Lowest layer:
!
ZSNOWRHON(:,INLVLS)  = ( PSNOWDZ(:,INLVLS)*PSNOWRHO(:,INLVLS) -      &
                          ZSNOWDDZ(:,INLVLS-1)*                       &
                   (     ZDELTA(:,INLVLS-1) *PSNOWRHO(:,INLVLS) +     &
                    (1.0-ZDELTA(:,INLVLS-1))*PSNOWRHO(:,INLVLS-1) ) ) &
                   /PSNOWDZN(:,INLVLS) 
!
ZSNOWHEATN(:,INLVLS) = PSNOWHEAT(:,INLVLS) - ZSNOWDDZ(:,INLVLS-1)*   &
                   ((    ZDELTA(:,INLVLS-1) *PSNOWHEAT(:,INLVLS)/     &
                         PSNOWDZ(:,INLVLS)) +                         &
                   ((1.0-ZDELTA(:,INLVLS-1))*PSNOWHEAT(:,INLVLS-1)    &
                         /PSNOWDZ(:,INLVLS-1)) ) 
!
!
! Update interior layer mass and heat :
!
DO JJ=2,INLVLS-1
 ZSNOWRHON(:,JJ)  = ( PSNOWDZ(:,JJ)*PSNOWRHO(:,JJ)                   &
                     - ZSNOWDDZ(:,JJ-1)*                              &
                   (     ZDELTA(:,JJ-1) *PSNOWRHO(:,JJ) +             &
                    (1.0-ZDELTA(:,JJ-1))*PSNOWRHO(:,JJ-1) )           &
                     + ZSNOWDDZ(:,JJ)*                                &
                   (     ZDELTA(:,JJ)   *PSNOWRHO(:,JJ+1) +           &
                    (1.0-ZDELTA(:,JJ))  *PSNOWRHO(:,JJ) ) )           &
                   /PSNOWDZN(:,JJ) 
!
 ZSNOWHEATN(:,JJ) = PSNOWHEAT(:,JJ)                                  &
                     - ZSNOWDDZ(:,JJ-1)*                              &
                   ((    ZDELTA(:,JJ-1) *PSNOWHEAT(:,JJ)              &
                         /PSNOWDZ(:,JJ)) +                            &
                   ((1.0-ZDELTA(:,JJ-1))*PSNOWHEAT(:,JJ-1)            &
                         /PSNOWDZ(:,JJ-1)) )                          &
                     + ZSNOWDDZ(:,JJ)*                                &
                   ((    ZDELTA(:,JJ) *PSNOWHEAT(:,JJ+1)              &
                         /PSNOWDZ(:,JJ+1)) +                          &
                   ((1.0-ZDELTA(:,JJ))*PSNOWHEAT(:,JJ)                &
                         /PSNOWDZ(:,JJ)) ) 
ENDDO
!
!
! 4. Vanishing or very thin snowpack check:
! -----------------------------------------
!
! NOTE: ONLY for very shallow snowpacks, mix properties (homogeneous):
! this avoids problems related to heat and mass exchange for
! thin layers during heavy snowfall or signifigant melt: one
! new/old layer can exceed the thickness of several old/new layers.
! Therefore, mix (conservative):
!
ZSUMHEAT(:)       = 0.0
ZSUMSWE(:)        = 0.0
ZSNOWMIX_DELTA(:) = 0.0
!
DO JJ=1,SIZE(PSNOWHEAT,2)
  WHERE(PSNOW(:) < XSNOWCRITD)
    ZSUMHEAT(:)       = ZSUMHEAT(:) + PSNOWHEAT(:,JJ)
    ZSUMSWE(:)        = ZSUMSWE(:)  + PSNOWRHO (:,JJ)*PSNOWDZ(:,JJ)
    ZSNOWMIX_DELTA(:) = 1.0
  END WHERE
END DO
!
! Heat and mass are evenly distributed vertically:
! heat and mass (density and thickness) are constant
! in profile:
!
DO JJ=1,INLVLS
   ZSNOWHEATN(:,JJ) = ZSNOWMIX_DELTA(:)*(ZSUMHEAT(:)/INLVLS)  + &
                       (1.0-ZSNOWMIX_DELTA(:))*ZSNOWHEATN(:,JJ) 
!
   PSNOWDZN(:,JJ)   = ZSNOWMIX_DELTA(:)*(PSNOW(:)/INLVLS)     + &
                       (1.0-ZSNOWMIX_DELTA(:))*PSNOWDZN(:,JJ) 
!
   ZSNOWRHON(:,JJ)  = ZSNOWMIX_DELTA(:)*(ZSUMSWE(:)/PSNOW(:)) + &
                       (1.0-ZSNOWMIX_DELTA(:))*ZSNOWRHON(:,JJ) 
ENDDO
!
! 5. Update mass (density and thickness) and heat:
! ------------------------------------------------
!
PSNOWRHO(:,:)   = ZSNOWRHON(:,:)
PSNOWDZ(:,:)    = PSNOWDZN(:,:)
PSNOWHEAT(:,:)  = ZSNOWHEATN(:,:)
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWCROTRANSF',1,ZHOOK_HANDLE)
!
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE SNOWCROTRANSF
!####################################################################
!####################################################################
!####################################################################
SUBROUTINE SNOWCROMETAMO(PSNOWDZ,PSNOWGRAN1, PSNOWGRAN2, &
                               PSNOWHIST, PSNOWTEMP, PSNOWLIQ, PTSTEP, &
                                PSNOWSWE,INLVLS_USE)  
!                               

!**** *METAMO* - METAMORPHOSE DES GRAINS
!              - SNOW METAMORPHISM
!     OBJET.
!     ------
!     METAMORPHOSE DU MANTEAU NEIGEUX.
!     EVOLUTION DU TYPE DE GRAINS 
!     MISE A JOUR DES VARIABLES HISTORIQUES.
!     METAMORPHISM OF THE SNOW GRAINS,
!     HISTORICAL VARIABLES

!**   INTERFACE.
!     ----------
!     FORMALISME ADOPTE POUR LA REPRESENTATION DES GRAINS :
!     FORMALISM FOR THE REPRESENTATION OF GRAINS
!     -----------------------------------------------------


!                    1       - -1                 NEIGE FRAICHE
!                   / \      |                    -------------
!                  /   \     |  DENDRICITE        DECRITE EN TERME
!                 /     \    |  DENDRICITY        DE DENDRICITE ET
!                /       \   |                    SPHERICITE
!               2---------3  -  0                 DESCRIBED WITH
!                                                 SPHERICITY AND
!               |---------|                       DENDRICITY
!               0         1
!               SPHERICITE
!               SPHERICITY

!               4---------5  -
!               |         |  |
!               |         |  | DIAMETRE  (OU TAILLE)
!               |         |  | DIAMETER  (OR SIZE  )
!               |         |  |                 
!               |         |  |                   NEIGE NON DENDRITIQUE
!               6---------7  -                   ---------------------

!                                                SPHERICITE ET TAILLE
!                                                SPHERICITY AND SIZE 

!              LES VARIABLES DU MODELE : 
!              -------------------------
!              CAS DENDRITIQUE             CAS NON DENDRITIQUE
!  
!            SGRAN1(JST) : DENDRICITE      SGRAN1(JST) : SPHERICITE
!            SGRAN2(JST) : SPHERICITE      SGRAN2(JST) : TAILLE (EN METRE)
!                                                        SIZE

! 
!    CAS DENDRITIQUE/ DENDRITIC CASE
!    -------------------------------
!    SGRAN1(JST) VARIE DE -VGRAN1 (-99 PAR DEFAUT) (ETOILE) A 0
!  (DENDRICITY)  >D OU LA DIVISION PAR -VGRAN1 POUR OBTENIR DES VALEURS
!                 ENTRE 1 ET 0
!                 VARIES FROM -VGRAN1 (DEFAULT -99) (FRESH SNOW) TO 0
!                 DIVISION BY -VGRAN1 TO OBTAIN VALUES BETWEEN 0 AND 1

!    SGRAN2(JST) VARIE DE 0 (CAS COMPLETEMENT ANGULEUX) A VGRAN1
!  (SPHERICITY)  (99 PAR DEFAUT)
!                >D OU LA DIVISION PAR VGRAN1 POUR OBTENIR DES VALEURS
!                 ENTRE 0 ET 1
!                 VARIES FROM 0 (SPHERICITY=0) TO VGRAN1


!    CAS NON DENDRITIQUE / NON DENDRITIC CASE
!    ---------------------------------------

!    SGRAN1(JST) VARIE DE 0 (CAS COMPLETEMENT ANGULEUX) A VGRAN1
!  (SPHERICITY)  (99 PAR DEFAUT) (CAS SPHERIQUE)
!                >D OU LA DIVISION PAR VGRAN1 POUR OBTENIR DES VALEURS
!                 ENTRE 0 ET 1
!                 VARIES FROM 0 TO 99

!    SGRAN2(JST) EST SUPERIEUR A VDIAM1-SPHERICITE (3.E-4 M) ET NE FAIT QUE CROITRE
!     (SIZE)     IS GREATER THAN VDIAM1-SPHERICITE (3.E-4 M) ALWAYS INCREASE


!    EXEMPLES : POINTS CARACTERISTIQUES DE LA FIGURE
!    --------

!                 SGRAN1     SGRAN2    DENDRICITE  SPHERICITE  TAILLE
!                                      DENDRICITY  SPHERICITY  SIZE
!      --------------------------------------------------------------
!                                                               (M)
!        1        -VGRAN1    VNSPH3        1           0.5
!        2           0         0           0            0
!        3           0       VGRAN1        0            1
!        4           0       VDIAM1                     0        4.E-4 
!        5         VGRAN1    VDIAM1-VSPHE1              1        3.E-4
!        6           0         --                       0        --
!        7         VGRAN1      --                       1        --

!     PAR DEFAUT : VGRAN1 =99   VNSPH3=50 VSPHE1=1. VDIAM1=4.E-4


!     METHODE.
!     --------
!     EVOLUTION DES TYPES DE GRAINS : SELON LES LOIS DECRITES 
!     DANS BRUN ET AL (1992)
!     PLUSIEURS CAS SONT A DISTINGUER
!      1.2 NEIGE HUMIDE
!      1.3 METAMORPHOSE NEIGE SECHE
!        1.3.1 FAIBLE GRADIENT
!        1.3.2 GRADIENT MOYEN
!        1.3.3 FORT GRADIENT
!     DANS CHAQUE CAS ON SEPARE NEIGE DENDRITIQUE ET NON DENDRITIQUE
!     LE PASSAGE DENDRITIQUE => NON DENDRITIQUE SE FAIT LORSQUE 
!     SGRAN1 DEVIENT > 0
         
!     TASSEMENT : LOIS DE VISCOSITE ADAPTEE SELON LE TYPE DE GRAINS

!     VARIABLES HISTORIQUES (CAS NON DENDRITIQUE SEULEMENT)

!     MSHIST DEFAUT
!        0           CAS NORMAL
!     NVHIS1   1     GRAINS ANGULEUX
!     NVHIS2   2     GRAINS AYANT ETE EN PRESENCE D EAU LIQUIDE 
!                    MAIS N'AYANT PAS EU DE CARATERE ANGULEUX 
!     NVHIS3   3     GRAINS AYANT ETE EN PRESENCE D EAU LIQUIDE
!                    AYANT EU AUPARAVANT UN CARACTERE ANGULEUX 

!     GRAIN METAMORPHISM ACCORDING TO BRUN ET AL (1992)
!     THE DIFFERENT CASES ARE :
!     1.2 WET SNOW
!     1.3 DRY SNOW
!       1.3.1. LOW      TEMPERATURE GRADIENT
!       1.3.2. MODERATE TEMPERATURE GRADIENT
!       1.3.3. HIGH     TEMPERATURE GRADIENT
!     THE CASE OF DENTRITIC OR NON DENDRITIC SNOW IS TREATED SEPARATELY
!     THE LIMIT DENTRITIC ==> NON DENDRITIC IS REACHED WHEN SGRAN1>0

!     SNOW SETTLING : VISCOSITY DEPENDS ON THE GRAIN TYPES

!     HISTORICAL VARIABLES (NON DENDRITIC CASE)
!     MSHIST DEFAUT
!        0           CAS NORMAL
!     NVHIS1   1     FACETED CRISTAL
!     NVHIS2   2     LIQUID WATER AND NO FACETED CRISTALS BEFORE
!     NVHIS3   3     LIQUID WATER AND FACETED CRISTALS BEFORE

!     EXTERNES.
!     ---------

!     REFERENCES.
!     -----------

!     AUTEURS.
!     --------
!        ERIC BRUN ET AL. - JOURNAL OF GLACIOLOGY 1989/1992.

!     MODIFICATIONS.
!     --------------
!        08/95: YANNICK DANIELOU - CODAGE A LA NORME DOCTOR.
!        09/96: ERIC MARTIN      - CORRECTION COMMENTAIRES
!        03/06: JM Willemet      - F90 and SI units
!        08/06: JM Willemet      - new formulation for TEL (Mwat/(Mice+Mwat) instead of Mwat/Mice.
!                                  Threshold on the diameter increasing of the wet grains.
!                                  USE OF THE FIRST GROUND LAYER IF ONE SNOW LAYER AND LISBA
!                                  TO CALCULATE TEMPERATURE GRADIENT
!        01/07 : JM Willemet     - CORRECTION DES COUCHES SATUREES SUBISSANT DU TASSEMENT
!                                  CORRECTION ON THE SATURATED LAYERS WHICH ARE SETTLED
   
USE MODD_SNOW_METAMO
USE MODD_CSTS, ONLY : XTT, XPI,XRHOLW
USE MODE_SNOW3L
!
      IMPLICIT NONE 
!
!     0.1 declarations of arguments  
!      
      REAL, DIMENSION(:,:), INTENT(IN)    :: PSNOWDZ, PSNOWTEMP, &
                                              PSNOWLIQ, PSNOWSWE 
!
      REAL, DIMENSION(:,:), INTENT(INOUT) :: PSNOWGRAN1, PSNOWGRAN2, &
                                              PSNOWHIST              
!   
      REAL, INTENT(IN)                    :: PTSTEP    
! modifs_EB layers
INTEGER, DIMENSION(:), INTENT(IN)      :: INLVLS_USE      
!      
!     0.2 declaration of local variables      
!     
       REAL                              ::  ZGRADT,ZTELM, ZVDENT,      &
                                               ZDENT, ZSPHE, ZDIAM,ZVAP, &
                                               ZDANGL 
       REAL :: diam                                       
      INTEGER                           :: INLVLS
      INTEGER JST,JJ                                !Loop controls 
      REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     INITIALISATION
!     --------------

IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWCROMETAMO',0,ZHOOK_HANDLE)
INLVLS=SIZE(PSNOWGRAN1(:,:),2)  ! total snow layers

! CORRECTION FOR TEL AND GROWTH OF THE GRAIN IN WET METAMORPHISM
!LLNEWTEL = .TRUE.

!*    1. METAMORPHOSES DANS LES STRATES.
!        METAMORPHISM
!        -------------------------------
DO JJ=1,SIZE(PSNOWRHO,1)
DO JST=1,INLVLS_USE(JJ)

!     1.1 INITIALISATION: GRADIENT DE TEMPERATURE / TEMPERATURE GRADIENT

  IF(JST == INLVLS_USE(JJ))THEN
    ZGRADT=ABS(PSNOWTEMP(JJ,INLVLS_USE(JJ))-PSNOWTEMP(JJ,INLVLS_USE(JJ)-1))*2. &
              /(PSNOWDZ(JJ,INLVLS_USE(JJ))+PSNOWDZ(JJ,INLVLS_USE(JJ)-1)) 
  ELSEIF( JST == 1)THEN
    ZGRADT=ABS(PSNOWTEMP(JJ,2)-PSNOWTEMP(JJ,1))*2./(PSNOWDZ(JJ,1)+PSNOWDZ(JJ,2))
  ELSE
    ZGRADT=ABS(PSNOWTEMP(JJ,JST+1)-PSNOWTEMP(JJ,JST-1))   &
           /(PSNOWDZ(JJ,JST-1)*.5+PSNOWDZ(JJ,JST)+PSNOWDZ(JJ,JST+1)*.5) 
  ENDIF

  IF(PSNOWLIQ(JJ,JST) > UEPSI)THEN


!     1.2 METAMORPHOSE HUMIDE.
!         WET SNOW METAMORPHISM

    ! TENEUR EN EAU LIQUIDE / LIQUID WATER CONTENT

    ZTELM=UPOURC*PSNOWLIQ(JJ,JST)*XRHOLW/PSNOWSWE(JJ,JST)

!   VITESSE DE DIMINUTION DE LA DENDRICITE.
!   RATE OF THE DENDRICITY DECREASE
    ZVDENT=MAX(VDENT2*ZTELM**NVDENT1,VDENT1*EXP(VVAP1/XTT))  

    IF(PSNOWGRAN1(JJ,JST) < -UEPSI)THEN

!     1.2.1 CAS DENDRITIQUE/DENDRITIC CASE.


!     VARIABLES DESCRIPTIVES DE LA DENDRICITE ET LA SPHERICITE.
      ZDENT=-PSNOWGRAN1(JJ,JST)/VGRAN1
      ZSPHE=PSNOWGRAN2(JJ,JST)/VGRAN1
!     CALCUL NOUVELLE DENDRICITE ET SPHERICITE.
      ZDENT=ZDENT-ZVDENT*PTSTEP
      ZSPHE=ZSPHE+ZVDENT*PTSTEP
      IF(ZDENT <= UEPSI)THEN
!       EVOLUTION DE SGRAN1 ET SGRAN2 ET TEST PASSAGE
!       DENDRITIQUE > NON DENDRITIQUE.
        PSNOWGRAN1(JJ,JST)=MIN(VGRAN1,ZSPHE*VGRAN1)
        PSNOWGRAN2(JJ,JST)=VDIAM1-VDIAM5*MIN(ZSPHE,VSPHE1)
!  IF((PSNOWGRAN1(JJ,JST)>80.0).and.(PSNOWGRAN2(JJ,JST)>5.E-3))then
!        write(*,*) 'pba psnowgran',PSNOWGRAN1(1,JST),PSNOWGRAN2(1,JST) &
!                    ,ZDENT, ZSPHE, JST 
! endif
      ELSE
        PSNOWGRAN1(JJ,JST)=-ZDENT*VGRAN1
        PSNOWGRAN2(JJ,JST)=MIN(VGRAN1,ZSPHE*VGRAN1)
!  IF((PSNOWGRAN1(JJ,JST)>80.0).and.(PSNOWGRAN2(JJ,JST)>5.E-3))then
!        write(*,*) 'pbb psnowgran',PSNOWGRAN1(1,JST),PSNOWGRAN2(1,JST) &
!                    ,ZDENT, ZSPHE, JST 
! endif
      ENDIF
 
    ELSEIF(PSNOWGRAN1(JJ,JST) < VGRAN1-UEPSI)THEN

!     1.2.2 CAS NON DENDRITIQUE NON COMPLETEMENT SPHERIQUE.
!           EVOLUTION DE LA SPHERICITE SEULEMENT.
!           NON DENDRITIC AND NOT COMPLETELY SPHERIC CASE
!           EVOLUTION OF SPHERICITY ONLY (NOT SIZE)

            ZSPHE=PSNOWGRAN1(JJ,JST)/VGRAN1
            ZSPHE=ZSPHE+ZVDENT*PTSTEP
            PSNOWGRAN1(JJ,JST)=MIN(VGRAN1,ZSPHE*VGRAN1)
!  IF((PSNOWGRAN1(JJ,JST)>80.0).and.(PSNOWGRAN2(JJ,JST)>5.E-3))then
!        write(*,*) 'pbc psnowgran',PSNOWGRAN1(1,JST),PSNOWGRAN2(1,JST) &
!                    ,ZDENT, ZSPHE, JST 
! endif
    ELSE

!     1.2.3 CAS NON DENDRITIQUE ET SPHERIQUE/NON DENDRITIC AND SPHERIC.
!           EVOLUTION DE LA TAILLE SEULEMENT/EVOLUTION OF SIZE ONLY

!     threshold on the TEL in the formulation of the growth if LLNEWTEL=T
!      IF (LLNEWTEL) THEN
!        ZTELMVIT = MIN ( ZTELM, VTELMVIT) 
!      ELSE
!        ZTELMVIT = ZTELM
!      ENDIF 
      ! IF ( ZTELM > VTELMVIT) print *, 'TEL eleve', ZTELM ,'couche ', JST

      diam=PSNOWGRAN2(JJ,JST)
      PSNOWGRAN2(JJ,JST)=2.                                               &
                    *(3./(4.*XPI)*(4.*XPI/3.*(PSNOWGRAN2(JJ,JST)/2.)**3   &
                    +(VTAIL1+VTAIL2*ZTELM**NVDENT1)*PTSTEP))**(1./3.) 
!       if (JST==1) then
!               write(*,*) 'diam=', JST, diam, PSNOWGRAN2(JJ,JST), &
!               & ZTELM,psnowdz(jj,jst),PSNOWLIQ(JJ,JST),PSNOWSWE(JJ,JST)
!       endif
!  IF((PSNOWGRAN1(JJ,JST)>80.0).and.(PSNOWGRAN2(JJ,JST)>5.E-3))then
!        write(*,*) 'pbd psnowgran',PSNOWGRAN1(1,JST),PSNOWGRAN2(1,JST) &
!                    ,ZDENT, ZSPHE, JST 
! endif

    ENDIF

  ELSE

!  1.3 METAMORPHOSES SECHES/DRY METAMORPHISM.

    IF(ZGRADT < VGRAT1)THEN

!     1.3.1 CALCUL METAMORPHOSE  FAIBLE/LOW GRADIENT (0-5 DEG/M).


      ZVAP=EXP(VVAP1/PSNOWTEMP(JJ,JST))
      IF(PSNOWGRAN1(JJ,JST) < -UEPSI)THEN

!       1.3.1.1 CAS DENDRITIQUE / DENDRITIC CASE.

        ZDENT=-PSNOWGRAN1(JJ,JST)/VGRAN1
        ZSPHE=PSNOWGRAN2(JJ,JST)/VGRAN1
        ZDENT=ZDENT-VDENT1*ZVAP*PTSTEP
        ZSPHE=ZSPHE+VSPHE2*ZVAP*PTSTEP
        IF(ZDENT < UEPSI)THEN
!         EVOLUTION DE SGRAN1 ET SGRAN2 ET TEST PASSAGE
!         DENDRITIQUE > NON DENDRITIQUE.
          PSNOWGRAN1(JJ,JST)=MIN(VGRAN1,ZSPHE*VGRAN1)
          PSNOWGRAN2(JJ,JST)=VDIAM1-VDIAM5*MIN(VSPHE1,ZSPHE)
!  IF((PSNOWGRAN1(JJ,JST)>80.0).and.(PSNOWGRAN2(JJ,JST)>5.E-3))then
!        write(*,*) 'pbe psnowgran',PSNOWGRAN1(1,JST),PSNOWGRAN2(1,JST) &
!                    ,ZDENT, ZSPHE, JST 
! endif
        ELSE
          PSNOWGRAN1(JJ,JST)=-ZDENT*VGRAN1
          PSNOWGRAN2(JJ,JST)=MIN(VGRAN1,ZSPHE*VGRAN1)
!  IF((PSNOWGRAN1(JJ,JST)>80.0).and.(PSNOWGRAN2(JJ,JST)>5.E-3))then
!        write(*,*) 'pbf psnowgran',PSNOWGRAN1(1,JST),PSNOWGRAN2(1,JST) &
!                    ,ZDENT, ZSPHE, JST 
! endif
        ENDIF
      ELSE

!       1.3.1.2 CAS NON DENDRITIQUE / NON DENDRITIC CASE.

        ZSPHE=PSNOWGRAN1(JJ,JST)/VGRAN1

        IF(PSNOWHIST(JJ,JST) /= NVHIS1 .OR. PSNOWGRAN2(JJ,JST) < VDIAM2)THEN
          ZSPHE=ZSPHE+VSPHE2*ZVAP*PTSTEP
        ELSE

!         CAS HISTORIQUE=2 OU 3 ET GROS GRAINS
!         SPHERICITE LIMITEE
!         CASE HISTORY=2 OR 3 AND BIG GRAINS
!         LIMITED SPHERICITY 

          ZSPHE=ZSPHE+     &
         VSPHE2*ZVAP*PTSTEP*EXP(MIN(0.,VDIAM3-PSNOWGRAN2(JJ,JST))/VDIAM6) 
          ZSPHE=MIN(VSPHE3,ZSPHE)
        ENDIF
        PSNOWGRAN1(JJ,JST)=MIN(VGRAN1,ZSPHE*VGRAN1)
!  IF((PSNOWGRAN1(JJ,JST)>80.0).and.(PSNOWGRAN2(JJ,JST)>5.E-3))then
!        write(*,*) 'pbg psnowgran',PSNOWGRAN1(1,JST),PSNOWGRAN2(1,JST) &
!                    ,ZDENT, ZSPHE, JST 
! endif
      ENDIF
    ELSEIF (ZGRADT < VGRAT2)THEN

!     1.3.2 CALCUL METAMORPHOSE GRADIENT MOYEN/MODERATE (5-15).


      ZVAP=VDENT1*EXP(VVAP1/PSNOWTEMP(JJ,JST))*(ZGRADT)**VVAP2
      IF(PSNOWGRAN1(JJ,JST) < -UEPSI)THEN

!       1.3.2.1 CAS DENDRITIQUE / DENDRITIC CASE.

        ZDENT=-PSNOWGRAN1(JJ,JST)/VGRAN1
        ZSPHE=PSNOWGRAN2(JJ,JST)/VGRAN1
        ZDENT=ZDENT-ZVAP*PTSTEP
        ZSPHE=ZSPHE-ZVAP*PTSTEP
        IF(ZDENT < UEPSI)THEN
!         EVOLUTION DE ZSGRAN1 ET ZSGRAN2 ET TEST PASSAGE
!         DENDRITIQUE > NON DENDRITIQUE.
          PSNOWGRAN1(JJ,JST)=MAX(0.,ZSPHE*VGRAN1)
          PSNOWGRAN2(JJ,JST)=VDIAM1-VDIAM5*MAX(ZSPHE,0.)
!  IF((PSNOWGRAN1(JJ,JST)>80.0).and.(PSNOWGRAN2(JJ,JST)>5.E-3))then
!        write(*,*) 'pbh psnowgran',PSNOWGRAN1(1,JST),PSNOWGRAN2(1,JST) &
!                    ,ZDENT, ZSPHE, JST 
! endif
        ELSE
          PSNOWGRAN1(JJ,JST)=-ZDENT*VGRAN1
          PSNOWGRAN2(JJ,JST)=MAX(0.,ZSPHE*VGRAN1)
!  IF((PSNOWGRAN1(JJ,JST)>80.0).and.(PSNOWGRAN2(JJ,JST)>5.E-3))then
!        write(*,*) 'pbi psnowgran',PSNOWGRAN1(1,JST),PSNOWGRAN2(1,JST) &
!                    ,ZDENT, ZSPHE, JST 
! endif
        ENDIF
      ELSE

!       1.3.2.2 CAS NON DENDRITIQUE / NON DENDRITIC.

        ZSPHE=PSNOWGRAN1(JJ,JST)/VGRAN1
        ZSPHE=ZSPHE-ZVAP*PTSTEP
        PSNOWGRAN1(JJ,JST)=MAX(0.,ZSPHE*VGRAN1)
!  IF((PSNOWGRAN1(JJ,JST)>80.0).and.(PSNOWGRAN2(JJ,JST)>5.E-3))then
!        write(*,*) 'pbj psnowgran',PSNOWGRAN1(1,JST),PSNOWGRAN2(1,JST) &
!                    ,ZDENT, ZSPHE, JST
! endif
      ENDIF
    ELSE

!     1.3.3 CALCUL METAMORPHOSE FORT /HIGH GRADIENT


      ZVAP=VDENT1*EXP(VVAP1/PSNOWTEMP(JJ,JST))*(ZGRADT)**VVAP2
      IF(PSNOWGRAN1(JJ,JST) < -UEPSI)THEN

!       1.3.3.1 CAS DENDRITIQUE / DENDRITIC CASE.

        ZDENT=-PSNOWGRAN1(JJ,JST)/VGRAN1
        ZSPHE=PSNOWGRAN2(JJ,JST)/VGRAN1
        ZDENT=ZDENT-ZVAP*PTSTEP
!       CAS NON DENDRITIQUE ET ANGULEUX.
        ZSPHE=ZSPHE-ZVAP*PTSTEP
        IF(ZDENT < UEPSI)THEN
!         EVOLUTION DE SGRAN1 ET SGRAN2 ET TEST PASSAGE
!         DENDRITIQUE > NON DENDRITIQUE.
          PSNOWGRAN1(JJ,JST)=MAX(0.,ZSPHE*VGRAN1)
          PSNOWGRAN2(JJ,JST)=VDIAM1-VDIAM5*MAX(ZSPHE,0.)
!  IF((PSNOWGRAN1(JJ,JST)>80.0).and.(PSNOWGRAN2(JJ,JST)>5.E-3))then
!        write(*,*) 'pbk psnowgran',PSNOWGRAN1(1,JST),PSNOWGRAN2(1,JST) &
!                    ,ZDENT, ZSPHE, JST 
! endif
        ELSE
          PSNOWGRAN1(JJ,JST)=-ZDENT*VGRAN1
          PSNOWGRAN2(JJ,JST)=MAX(0.,ZSPHE*VGRAN1)
!  IF((PSNOWGRAN1(JJ,JST)>80.0).and.(PSNOWGRAN2(JJ,JST)>5.E-3))then
!        write(*,*) 'pbl psnowgran',PSNOWGRAN1(1,JST),PSNOWGRAN2(1,JST) &
!                    ,ZDENT, ZSPHE, JST 
! endif
        ENDIF
      ELSEIF(PSNOWGRAN1(JJ,JST) > UEPSI)THEN

!       1.3.3.2 CAS NON DENDRITIQUE NON COMPLETEMENT ANGULEUX.
!           NON DENDRITIC AND SPERICITY GT. 0

        ZSPHE=PSNOWGRAN1(JJ,JST)/VGRAN1
        ZSPHE=ZSPHE-ZVAP*PTSTEP
        diam=PSNOWGRAN1(JJ,JST)
        PSNOWGRAN1(JJ,JST)=MAX(0.,ZSPHE*VGRAN1)
!  IF((PSNOWGRAN1(JJ,JST)>80.0).and.(PSNOWGRAN2(JJ,JST)>5.E-3))then
!  IF(ZVAP*PTSTEP>10./99.)then
!        write(*,*) 'pbm psnowgran',PSNOWGRAN1(1,JST),PSNOWGRAN2(1,JST) &
!                    ,zgradt,ZVAP*PTSTEP*VGRAN1,PSNOWTEMP(JJ,JST),JST 
! endif
      ELSE

!       1.3.3.3 CAS NON DENDRITIQUE ET ANGULEUX/DENDRITIC AND SPERICITY=0.
        ZDANGL = SNOW3L_MARBOUTY(PSNOWRHO(JJ,JST),PSNOWTEMP(JJ,JST),ZGRADT) 
        diam=PSNOWGRAN2(JJ,JST)
        PSNOWGRAN2(JJ,JST) = PSNOWGRAN2(JJ,JST) + ZDANGL*VFI*PTSTEP
!  IF((PSNOWGRAN1(JJ,JST)>80.0).and.(PSNOWGRAN2(JJ,JST)>5.E-3))then
!        write(*,*) 'pbn psnowgran',PSNOWGRAN1(1,JST),PSNOWGRAN2(1,JST) &
!                     , ZSPHE, diam, JST , PSNOWRHO(JJ,JST),PSNOWTEMP(JJ,JST),&
!                     ZGRADT, zdangl,VFI 
! endif
      ENDIF
    ENDIF
  ENDIF
ENDDO
ENDDO      

!*    2. MISE A JOUR VARIABLES HISTORIQUES (CAS NON DENDRITIQUE).
!        UPDATE OF THE HISTORICAL VARIABLES
!        --------------------------------------------------------
DO JJ=1,SIZE(PSNOWRHO,1)
DO JST=1,INLVLS_USE(JJ)
  IF(PSNOWGRAN1(JJ,JST) >= 0.)THEN
    IF(PSNOWGRAN1(JJ,JST) < VSPHE4 .AND. PSNOWHIST(JJ,JST) == 0)THEN
      PSNOWHIST(JJ,JST)=NVHIS1
    ELSEIF(VGRAN1-PSNOWGRAN1(JJ,JST) < VSPHE4 .AND.        &
           PSNOWLIQ(JJ,JST)/(PSNOWDZ(JJ,JST)) > VTELV1)THEN 
      IF(PSNOWHIST(JJ,JST) == 0) PSNOWHIST(JJ,JST)=NVHIS2
      IF(PSNOWHIST(JJ,JST) == NVHIS1) PSNOWHIST(JJ,JST)=NVHIS3
    ELSEIF(PSNOWTEMP(JJ,JST) < XTT)THEN
      IF(PSNOWHIST(JJ,JST) == NVHIS2) PSNOWHIST(JJ,JST)=NVHIS4
      IF(PSNOWHIST(JJ,JST) == NVHIS3) PSNOWHIST(JJ,JST)=NVHIS5
    ENDIF
  ENDIF
ENDDO
ENDDO
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWCROMETAMO',1,ZHOOK_HANDLE)

END SUBROUTINE SNOWCROMETAMO  

!####################################################################
!####################################################################
!####################################################################
!  
!####################################################################
!####################################################################
!####################################################################
!
!
        SUBROUTINE SNOWCROALB(TPTIME,OGLACIER,&
                              PALBEDOSC,PTSTEP,PSNOWLIQ,PSNOWDZ,&
                              PSNOWRHO,OSFCMELT,PSR,PPERMSNOWFRAC,   &
                              PSNOWGRAN1_TOP,PSNOWGRAN2_TOP,PSNOWAGE_TOP, &
                              PSNOWGRAN1_BOT,PSNOWGRAN2_BOT,PSNOWAGE_BOT, &
                              PPS, PZENITH, INLVLS_USE,OALB_GRAIN) 
!
!!    PURPOSE
!!    -------
!     Calculate the snow surface albedo. Use the method of
!     Douville et al. 1995, Clim. Dyn., 12, 21-35. but instead
!     of using whether or not there is snowmelt to determine
!     albedo decrease rate, use a continuous formualtion in which
!     weights are calculated as a function of the degree of saturation of the
!     uppermost layer (with respect to liquid water content).
!
!
USE MODD_CSTS,     ONLY : XDAY
USE MODD_SNOW_PAR, ONLY : XWCRN, XANSMAX, XANSMIN, XANS_TODRY, &
                           XSNOWDMIN, XANS_T, XAGLAMIN, XAGLAMAX 
USE MODD_TYPE_DATE_SURF, ONLY : DATE_TIME                                                    
!
!
USE MODE_SNOW3L
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
TYPE(DATE_TIME), INTENT(IN)       :: TPTIME      ! current date and time
LOGICAL, INTENT(IN)               :: OGLACIER   ! True = Over permanent snow and ice, 
!                                                   initialise WGI=WSAT,
!                                                   Hsnow>=10m and allow 0.8<SNOALB<0.85
                                                ! False = No specific treatment
REAL, INTENT(IN)                  :: PTSTEP
!
REAL, DIMENSION(:), INTENT(IN)    :: PSNOWLIQ,PSNOWDZ,PSNOWRHO,PSR,PPERMSNOWFRAC
!
LOGICAL, DIMENSION(:), INTENT(IN) :: OSFCMELT
!
REAL, DIMENSION(:), INTENT(INOUT) :: PALBEDOSC
! ajout EB parametres  calcul age 
REAL, DIMENSION(:), INTENT(IN)  :: PSNOWGRAN1_TOP,PSNOWGRAN2_TOP,PSNOWAGE_TOP, &
                                PSNOWGRAN1_BOT,PSNOWGRAN2_BOT,PSNOWAGE_BOT, PPS 
INTEGER, DIMENSION(:), INTENT(IN)    :: INLVLS_USE                
LOGICAL,INTENT(IN)                           :: OALB_GRAIN
! modifs_EB pour prise en compte angle zenithal  tard dans LALB
REAL, DIMENSION(:), INTENT(IN)    :: PZENITH ! solar zenith angle
!
!*      0.2    declarations of local variables
!
REAL, DIMENSION(SIZE(PSNOWRHO))   :: ZPCPALB, ZALBDRY, ZANSMIN,ZANSMAX,   &
                                      ZALBWET, ZWHOLDMAX, ZFRACLIQ 
!
! ajout EB parametres  calcul albedo fct de type neige et age 
! attention test dans LALB et LRAD avec VALB2=.93 / 0.96 d'origine
! VALB5 .93/.95  VALB3 1.4 /1.58  VALB6 12 /15.4
REAL, DIMENSION(SIZE(PSNOWRHO))   :: ZDIAM_TOP,ZDIAM_BOT
REAL, DIMENSION(SIZE(PSNOWRHO),3)   :: ZALB,ZALB_TOP,ZALB_BOT
REAL, PARAMETER :: D1=1., D2=3., D3=4., X=99.,VALB2=.96, VALB3=1.58,&
                    VALB4=.94,VALB5=.95,VALB6=15.4,VALB7=346.3, VALB8=32.31,  &
                    VALB9=.88, VALB10=.175,VALB11=.7,VDIOP1=2.3E-3, &
                    VRPRE1=.5,VRPRE2=1.,  VPRES1=87000. 
INTEGER             :: NVAGE1                   
REAL                              :: ZAGE_NOW
INTEGER                           :: JJ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-------------------------------------------------------------------------------
!
! 0. Initialize:
! ------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWCROALB',0,ZHOOK_HANDLE)
ZFRACLIQ(:)  = 0.0
ZALBWET(:)   = 0.0
ZWHOLDMAX(:) = 0.0
!
IF(OGLACIER)THEN
   ZANSMIN(:) = XAGLAMIN * PPERMSNOWFRAC(:) + XANSMIN * (1.0-PPERMSNOWFRAC(:))
   ZANSMAX(:) = XAGLAMAX * PPERMSNOWFRAC(:) + XANSMAX * (1.0-PPERMSNOWFRAC(:))  
! modifs_EB
   NVAGE1=900
ELSE
   ZANSMIN(:) = XANSMIN
   ZANSMAX(:) = XANSMAX   
! modifs_EB
   NVAGE1=90
ENDIF
if(.NOT.OALB_GRAIN) THEN
!
!
! 1. Albedo change (increase) due to snowfall:
! --------------------------------------------
!
ZPCPALB(:) = (PSR(:)*PTSTEP/XWCRN)*(ZANSMAX(:) - ZANSMIN(:))
!
! 2. dry snow albedo rate of change:
! ----------------------------------
!
ZALBDRY(:) = PALBEDOSC(:) - XANS_TODRY*(PTSTEP/XDAY)
!
!
WHERE(OSFCMELT)
!
! 3. wet snow albedo rate of change:
! ----------------------------------
!
   ZALBWET(:)   = (PALBEDOSC(:) - ZANSMIN(:))*EXP(-XANS_T*PTSTEP/XDAY)  &
                   + ZANSMIN(:) 
!
! Calculate albedo rate based on liquid water
! content of the first snow layer: During melt, if liquid
! content is at the maximum, then snow albedo
! decreases the fastest:
!
   ZWHOLDMAX(:) = SNOW3LHOLD(PSNOWRHO,PSNOWDZ)
!
   ZFRACLIQ(:)  = MIN(1.0, PSNOWLIQ(:)/MAX(XSNOWDMIN,ZWHOLDMAX))
!
END WHERE
!
! 4. Updated Albedo:
! ------------------
!
PALBEDOSC(:) = ZFRACLIQ(:)*ZALBWET(:) + (1.-ZFRACLIQ(:))*ZALBDRY(:) &
                + ZPCPALB(:) 
!
PALBEDOSC(:) = MIN(ZANSMAX(:), MAX(ZANSMIN(:),PALBEDOSC(:)))
!
ELSE
!        calcul albedo fn de type de neige et age
  CALL GREGODSTRATI(TPTIME%TDATE%YEAR,TPTIME%TDATE%MONTH,TPTIME%TDATE%DAY,   &
                      TPTIME%TIME,ZAGE_NOW) 
! modifs_EB layer pour cas où il n'y a pas de neige 
 WHERE (INLVLS_USE(:)==0)
 PALBEDOSC(:) = ZANSMIN(:)
 ELSEWHERE
! on pondere sur les 2 premieres couches en affectant 0.80 de la valeur
! aux 2 premiers cm puis 0.2 de 2 à 3 cm. On considere couche 2 infinie
! calcul dimametre optique en 1/10 mmm        
! algo calcule d'abord les zalb couches 1 puis 2 et pondere a la fin
! couche 1
  WHERE (PSNOWGRAN1_TOP(:)<0.) 
         ZDIAM_TOP(:)=-PSNOWGRAN1_TOP(:)*D1/X+(1.+PSNOWGRAN1_TOP(:)/X)* &
                   (PSNOWGRAN2_TOP(:)*D2/X+(1.-PSNOWGRAN2_TOP(:)/X)*D3) 
         ZDIAM_TOP(:)=ZDIAM_TOP(:)/10000.      
  ELSE WHERE
         ZDIAM_TOP(:)=MAX(0.0003,0.5*(1.+PSNOWGRAN1_TOP(:)/X)*PSNOWGRAN2_TOP(:))      
  ENDWHERE
  ZALB_TOP(:,1)=MIN(VALB2-VALB3*SQRT(ZDIAM_TOP(:)),VALB4)
  ZALB_TOP(:,2)=MAX(0.3,VALB5-VALB6*SQRT(ZDIAM_TOP(:)))
  ZDIAM_TOP(:)=MIN(ZDIAM_TOP(:),VDIOP1)
  ZALB_TOP(:,3)=MAX(0.,VALB7*ZDIAM_TOP(:)-VALB8*SQRT(ZDIAM_TOP(:))+VALB9)

! CORRECTION FONCTION DE L AGE DE LA STRATE DE SURFACE
! POUR LE DOMAINE VISIBLE.
! AGE CORRECTION ONLY FOR VISIBLE BAND

   ZALB_TOP(:,1)=MAX(VALB11,ZALB_TOP(:,1)-MIN(MAX(PPS(:)/VPRES1,VRPRE1), &
         VRPRE2)*VALB10*(ZAGE_NOW-PSNOWAGE_TOP(:))/NVAGE1)                      

! couche 2
  WHERE (PSNOWGRAN1_BOT(:)<0.) 
         ZDIAM_BOT(:)=-PSNOWGRAN1_BOT(:)*D1/X+(1.+PSNOWGRAN1_BOT(:)/X)* &
                   (PSNOWGRAN2_BOT(:)*D2/X+(1.-PSNOWGRAN2_BOT(:)/X)*D3) 
         ZDIAM_BOT(:)=ZDIAM_BOT(:)/10000.      
  ELSE WHERE
         ZDIAM_BOT(:)=MAX(0.0003,0.5*(1.+PSNOWGRAN1_BOT(:)/X)*PSNOWGRAN2_BOT(:))      
  ENDWHERE
  ZALB_BOT(:,1)=MIN(VALB2-VALB3*SQRT(ZDIAM_BOT(:)),VALB4)
  ZALB_BOT(:,2)=MAX(0.3,VALB5-VALB6*SQRT(ZDIAM_BOT(:)))
  ZDIAM_BOT(:)=MIN(ZDIAM_BOT(:),VDIOP1)
  ZALB_BOT(:,3)=MAX(0.,VALB7*ZDIAM_BOT(:)-VALB8*SQRT(ZDIAM_BOT(:))+VALB9)

! CORRECTION FONCTION DE L AGE DE LA STRATE DE SURFACE
! POUR LE DOMAINE VISIBLE.
! AGE CORRECTION ONLY FOR VISIBLE BAND

   ZALB_BOT(:,1)=MAX(VALB11,ZALB_BOT(:,1)-MIN(MAX(PPS(:)/VPRES1,VRPRE1), &
         VRPRE2)*VALB10*MIN(365.,ZAGE_NOW-PSNOWAGE_BOT(:))/NVAGE1)                      
! calcul des albedos spectraux en ponderant la contribution relative
! des 2 couches superieures 80% pour 2 premiers cm, 20% pour couche suivante
 
     ZALB(:,1)=(0.80*min(1.,PSNOWDZ(:)/.02)+ &
                 0.20*min(1.,max(0.,(PSNOWDZ(:)-.02)/.01))) *ZALB_TOP(:,1) + &
                 (0.80*(1.-min(1.,PSNOWDZ(:)/.02))+ &
                 0.20*(1.- min(1.,max(0.,(PSNOWDZ(:)-.02)/.01))))*ZALB_BOT(:,1) 
     ZALB(:,2)=(0.80*min(1.,PSNOWDZ(:)/.02)+ &
                 0.20*min(1.,max(0.,(PSNOWDZ(:)-.02)/.01))) *ZALB_TOP(:,2) + &
                 (0.80*(1.-min(1.,PSNOWDZ(:)/.02))+ &
                 0.20*(1.- min(1.,max(0.,(PSNOWDZ(:)-.02)/.01))))*ZALB_BOT(:,2) 
     ZALB(:,3)=(0.80*min(1.,PSNOWDZ(:)/.02)+ &
                 0.20*min(1.,max(0.,(PSNOWDZ(:)-.02)/.01))) *ZALB_TOP(:,3) + &
                 (0.80*(1.-min(1.,PSNOWDZ(:)/.02))+ &
                 0.20*(1.- min(1.,max(0.,(PSNOWDZ(:)-.02)/.01))))*ZALB_BOT(:,3) 
! ponderation selon la repartition spectrale du rayt incident
! a modifier quand cette repartition sera fournie en entree
  PALBEDOSC(:)=0.71*ZALB(:,1)+0.21*ZALB(:,2)+0.08*ZALB(:,3) 

 ENDWHERE
!      write(*,FMT="(A5,F5.1,1x,E8.2,1x, F5.2,1x,F6.1,1x,4(F4.3,2x))") & 
!      'ALB_TOP :', PSNOWGRAN1_TOP(1), PSNOWGRAN2_TOP(1),ZDIAM_TOP(1)*10000,&
!ZAGE_NOW-PSNOWAGE_TOP(1),ZALB_TOP(1,1),ZALB_TOP(1,2),ZALB_TOP(1,3),PSNOWDZ(1)
!      write(*,FMT="(A5,F5.1,1x,E8.2,1x, F5.2,1x,F6.1,1x,4(F4.3,2x))") & 
!      'ALB_BOT :', PSNOWGRAN1_BOT(1), PSNOWGRAN2_BOT(1),ZDIAM_BOT(1)*10000,&
!ZAGE_NOW-PSNOWAGE_BOT(1),ZALB_BOT(1,1),ZALB_BOT(1,2),ZALB_BOT(1,3)
!      write(*,*) 'ALB = ' , PALBEDOSC(1),min(1.,PSNOWDZ(1)/.02),  &
!      min(1.,max(0.,(PSNOWDZ(1)-0.02)/0.01)), &
!      ZALB(1,1),ZALB(1,2),ZALB(1,3)
ENDIF
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWCROALB',1,ZHOOK_HANDLE)


!-------------------------------------------------------------------------------
!
END SUBROUTINE SNOWCROALB
!####################################################################
!####################################################################
!####################################################################
      SUBROUTINE SNOWCRORAD(TPTIME, OGLACIER,  &
                            PSNOWDZMIN, PSW_RAD, PSNOWALB, PSNOWDZ,  &
                            PSNOWRHO, PALB, PRADSINK, PRADXS,        &
                            PSNOWGRAN1, PSNOWGRAN2, PSNOWAGE,PPS,ORAD_GRAIN, &
                            PZENITH, INLVLS_USE, LAYER_USE) 
!
!!    PURPOSE
!!    -------
!     Calculate the transmission of shortwave (solar) radiation
!     through the snowpack (using a form of Beer's Law: exponential
!     decay of radiation with increasing snow depth).
USE MODD_TYPE_DATE_SURF, ONLY: DATE_TIME                      
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
TYPE(DATE_TIME), INTENT(IN)       :: TPTIME      ! current date and time
LOGICAL, INTENT(IN)               :: OGLACIER   ! True = Over permanent snow and ice, 
!                                                   initialise WGI=WSAT,
!                                                   Hsnow>=10m and allow 0.8<SNOALB<0.85
                                                ! False = No specific treatment
REAL, INTENT(IN)                    :: PSNOWDZMIN
!
REAL, DIMENSION(:), INTENT(IN)      :: PSW_RAD, PSNOWALB, PALB
!
REAL, DIMENSION(:,:), INTENT(IN)    :: PSNOWRHO, PSNOWDZ
!
REAL, DIMENSION(:), INTENT(OUT)     :: PRADXS
!
REAL, DIMENSION(:,:), INTENT(OUT)   :: PRADSINK
!
REAL, DIMENSION(:,:), INTENT(IN)    :: PSNOWGRAN1, PSNOWGRAN2, PSNOWAGE 
REAL, DIMENSION(:), INTENT(IN)      :: PPS 
LOGICAL, INTENT(IN)                 :: ORAD_GRAIN
! modifs_EB layers
INTEGER, DIMENSION(:), INTENT(IN)      :: INLVLS_USE
LOGICAL, DIMENSION(:,:), INTENT(IN)    :: LAYER_USE
! modifs_EB pour prise en compte angle zenithal dans LRAD et LALB
REAL, DIMENSION(:), INTENT(IN)    :: PZENITH 
!*      0.2    declarations of local variables
!
INTEGER JJ
!
INTEGER                              :: INLVLS
!
REAL, DIMENSION(SIZE(PSNOWRHO,1))    :: ZRADTOT
!
REAL, DIMENSION(SIZE(PSNOWRHO,1),SIZE(PSNOWRHO,2)) :: ZSNOW,            &
                                                       ZDSGRAIN, ZSXNU,  &
                                                       ZCOEF, ZSNOWDZ 
!
! ISBA-ES Radiation extinction coefficients: (see Loth and Graf 1993):
! see Boone, Meteo-France/CNRM Note de Centre No. 70 (2002)
!
REAL, PARAMETER                      :: ZSNOWRAD_CVEXT  = 3.8e-3   ! [(m5/2)/kg]
!  test EB pour absorption en surface
! REAL, PARAMETER                      :: ZSNOWRAD_CVEXT  = 3.8   ! [(m5/2)/kg]
REAL, PARAMETER                      :: ZSNOWRAD_AGRAIN = 1.6e-4   ! (m)
REAL, PARAMETER                      :: ZSNOWRAD_BGRAIN = 1.1e-13  ! (m13/kg4)
REAL, PARAMETER                      :: ZDSGRAIN_MAX    = 2.796e-3 ! m
!
! ajout EB parametres  calcul albedo fct de type neige et age 
REAL, DIMENSION(SIZE(PSNOWRHO,1))    :: ZALB_NEW, ZPROJLAT
REAL, DIMENSION(SIZE(PSNOWRHO,1),SIZE(PSNOWRHO,2))   :: ZDIAM
REAL, DIMENSION(SIZE(PSNOWRHO,1),SIZE(PSNOWRHO,2),3)   :: ZBETA
REAL, DIMENSION(SIZE(PSNOWRHO,1),3)   :: ZALB,ZALB_TOP,ZALB_BOT,ZOPTICALPATH
! attention test dans LALB et LRAD avec VALB2=.93 / 0.96 d'origine
! VALB5 .93/.95  VALB3 1.4 /1.58  VALB6 12 /15.4
REAL, PARAMETER :: D1=1., D2=3., D3=4., X=99.,VALB2=.96, VALB3=1.58,&
                    VALB4=.94,VALB5=.95,VALB6=15.4,VALB7=346.3, VALB8=32.31,  &
                    VALB9=.88, VALB10=.175,VALB11=.7,VDIOP1=2.3E-3, &
                    VRPRE1=.5,VRPRE2=1.,  VPRES1=87000. 
REAL, PARAMETER ::  VBETA1=1.92E-3,VBETA2=40.,VBETA3=1.098E-2,            &
                     VBETA4=100., VBETA5=2000.                    
INTEGER         :: NVAGE1=90                   
REAL                              :: ZAGE_NOW
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
! 0. Initialization:
! ------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWCRORAD',0,ZHOOK_HANDLE)
INLVLS = SIZE(PSNOWDZ(:,:),2)
!
IF(OGLACIER)THEN
! modifs_EB
   NVAGE1=900
ELSE
! modifs_EB
   NVAGE1=90
ENDIF
ZPROJLAT(:)=1./MAX(UEPSI,COS(PZENITH(:)))
!write(*,*) 'zenith,1/COS(zenith)=', PZENITH(1),ZPROJLAT(1)
! 1. Vanishingly thin snowpack check:
! -----------------------------------
!    For vanishingly thin snowpacks, much of the radiation
!    can pass through snowpack into underlying soil, making
!    a large (albeit temporary) thermal gradient: by imposing
!    a minimum thickness, this increases the radiation absorbtion
!    for vanishingly thin snowpacks.
!
! modifs_EB Layer
WHERE (LAYER_USE(:,:))
ZSNOWDZ(:,:) = MAX(PSNOWDZMIN, PSNOWDZ(:,:))
ENDWHERE
!
!
! 2. Extinction of net shortwave radiation
! ----------------------------------------
! Fn of snow depth and density (Loth and Graf 1993:
! SNOWCVEXT => from Bohren and Barkstrom 1974
! SNOWAGRAIN and SNOWBGRAIN=> from Jordan 1976)
!
! Calculate grid levels:
!
ZSNOW(:,1) = ZSNOWDZ(:,1)
DO JJ=2,INLVLS
! modifs_EB Layer
WHERE (JJ<=INLVLS_USE(:))
   ZSNOW(:,JJ) = ZSNOW(:,JJ-1) + ZSNOWDZ(:,JJ)
ENDWHERE   
ENDDO
!
if(.NOT.ORAD_GRAIN) THEN
! formule originale ISBA-ES        
! Snow grain size:
!
ZDSGRAIN(:,:) = MIN(ZDSGRAIN_MAX, ZSNOWRAD_AGRAIN + ZSNOWRAD_BGRAIN*(PSNOWRHO(:,:)**4))
!
! NOTE: as this is a "sink" term for heat, it
! as assigned a negative value.
!
    ZSXNU(:,:)   = ZSNOWRAD_CVEXT*PSNOWRHO(:,:)/SQRT(ZDSGRAIN(:,:))

    ZCOEF(:,:)   = EXP(-ZSXNU(:,:)*ZSNOW(:,:))
!
! 3. Radiation at each level: (W/m2)
! ----------------------------------
!
   DO JJ=1,INLVLS
       PRADSINK(:,JJ)  = -PSW_RAD(:)*(1.-PSNOWALB(:))*ZCOEF(:,JJ)
   ENDDO
ELSE
! formule Crocus en additionnant les absorptions sur 3 bandes
! repartition spectrale arbitraire a remplacer plus tard par flux rayt
! il faut d'abord recalculer alb(1), alb(2), alb(3) a changer plus tard
  PRADSINK(:,:)=0.
!  
  CALL GREGODSTRATI(TPTIME%TDATE%YEAR,TPTIME%TDATE%MONTH,TPTIME%TDATE%DAY,   &
                      TPTIME%TIME,ZAGE_NOW) 
! modifs_EB Layer
WHERE (LAYER_USE(:,:))
  WHERE (PSNOWGRAN1(:,:)<0.) 
         ZDIAM(:,:)=-PSNOWGRAN1(:,:)*D1/X+(1.+PSNOWGRAN1(:,:)/X)* &
                   (PSNOWGRAN2(:,:)*D2/X+(1.-PSNOWGRAN2(:,:)/X)*D3) 
         ZDIAM(:,:)=ZDIAM(:,:)/10000.      
  ELSE WHERE
         ZDIAM(:,:)=MAX(0.0003,0.5*(1.+PSNOWGRAN1(:,:)/X)*PSNOWGRAN2(:,:))      
  ENDWHERE        
ENDWHERE        
!calcul de l'albedo spectral comme dans LALB
! a changer plus tard si albedo spectral devient pronostique
!couche 1
  ZALB_TOP(:,1)=MIN(VALB2-VALB3*SQRT(ZDIAM(:,1)),VALB4)
  ZALB_TOP(:,2)=MAX(0.3,VALB5-VALB6*SQRT(ZDIAM(:,1)))
  ZALB_TOP(:,3)=MAX(0.,VALB7*(MIN(ZDIAM(:,1),VDIOP1))-    &
             VALB8*SQRT(MIN(ZDIAM(:,1),VDIOP1))+VALB9) 
  ZALB_TOP(:,1)=MAX(VALB11,ZALB_TOP(:,1)-MIN(MAX(PPS(:)/VPRES1,VRPRE1), &
         VRPRE2)*VALB10*(ZAGE_NOW-PSNOWAGE(:,1))/NVAGE1) 
!couche 2
  ZALB_BOT(:,1)=MIN(VALB2-VALB3*SQRT(ZDIAM(:,2)),VALB4)
  ZALB_BOT(:,2)=MAX(0.3,VALB5-VALB6*SQRT(ZDIAM(:,2)))
  ZALB_BOT(:,3)=MAX(0.,VALB7*(MIN(ZDIAM(:,2),VDIOP1))-    &
             VALB8*SQRT(MIN(ZDIAM(:,2),VDIOP1))+VALB9) 
  ZALB_BOT(:,1)=MAX(VALB11,ZALB_BOT(:,1)-MIN(MAX(PPS(:)/VPRES1,VRPRE1), &
         VRPRE2)*VALB10*MIN(365.,ZAGE_NOW-PSNOWAGE(:,2))/NVAGE1) 
! calcul des albedos spectraux en ponderant la contribution relative
! des 2 couches superieures 80% pour 2 premiers cm, 20% pour couche suivante
 
  ZALB(:,1)=(0.80*min(1.,PSNOWDZ(:,1)/.02)+ &
             0.20*min(1.,max(0.,(PSNOWDZ(:,1)-.02)/.01))) *ZALB_TOP(:,1) + &
             (0.80*(1.-min(1.,PSNOWDZ(:,1)/.02))+ &
             0.20*(1.- min(1.,max(0.,(PSNOWDZ(:,1)-.02)/.01))))*ZALB_BOT(:,1) 
  ZALB(:,2)=(0.80*min(1.,PSNOWDZ(:,1)/.02)+ &
             0.20*min(1.,max(0.,(PSNOWDZ(:,1)-.02)/.01))) *ZALB_TOP(:,2) + &
             (0.80*(1.-min(1.,PSNOWDZ(:,1)/.02))+ &
             0.20*(1.- min(1.,max(0.,(PSNOWDZ(:,1)-.02)/.01))))*ZALB_BOT(:,2) 
  ZALB(:,3)=(0.80*min(1.,PSNOWDZ(:,1)/.02)+ &
             0.20*min(1.,max(0.,(PSNOWDZ(:,1)-.02)/.01))) *ZALB_TOP(:,3) + &
             (0.80*(1.-min(1.,PSNOWDZ(:,1)/.02))+ &
             0.20*(1.- min(1.,max(0.,(PSNOWDZ(:,1)-.02)/.01))))*ZALB_BOT(:,3) 
! ponderation selon la repartition spectrale du rayt incident
! a modifier quand cette repartition sera fournie en entree
! variable ZALB_NEW permet de pondérer entre albedo debut et fin pas de temps
! pour garder la coherence avec ISBA_ES d'origine
  ZALB_NEW(:)=0.71*ZALB(:,1)+0.21*ZALB(:,2)+0.08*ZALB(:,3)
! calcul des coefs d'absorption        
! modifs_EB Layer
WHERE (LAYER_USE(:,:))
    ZBETA(:,:,1)=MAX(VBETA1*PSNOWRHO(:,:)/SQRT(ZDIAM(:,:)),VBETA2)
    ZBETA(:,:,2)=MAX(VBETA3*PSNOWRHO(:,:)/SQRT(ZDIAM(:,:)),VBETA4)
    ZBETA(:,:,3)=VBETA5
ENDWHERE        
    ZOPTICALPATH(:,1)=0.
    ZOPTICALPATH(:,2)=0.
    ZOPTICALPATH(:,3)=0.
! calcul du flux en bas de chaque couche et prise en compte incidence
! a refaire proprement
! modifs_EB pour evaluer effet de l'incidence qui augmente extinction en
! 1/cos (theta) a remplacer par valeur reelle de l'incidence
   DO JJ=1,INLVLS
! modifs_EB Layer
WHERE (JJ<=INLVLS_USE(:))
      ZOPTICALPATH(:,1)=ZOPTICALPATH(:,1)+ ZBETA(:,JJ,1)*ZSNOWDZ(:,JJ)
      ZOPTICALPATH(:,2)=ZOPTICALPATH(:,2)+ ZBETA(:,JJ,2)*ZSNOWDZ(:,JJ)
      ZOPTICALPATH(:,3)=ZOPTICALPATH(:,3)+ ZBETA(:,JJ,3)*ZSNOWDZ(:,JJ)
      PRADSINK(:,JJ)  = -PSW_RAD(:)*(1.-PSNOWALB(:))/(1.-ZALB_NEW(:))*    &
         ( 0.71*(1.-ZALB(:,1))*EXP(-ZOPTICALPATH(:,1)*ZPROJLAT(:))  &
        + 0.21*(1.-ZALB(:,2))*EXP(-ZOPTICALPATH(:,2)*ZPROJLAT(:))  &
        + 0.08*(1.-ZALB(:,3))*EXP(-ZOPTICALPATH(:,3)*ZPROJLAT(:)))   
ENDWHERE        
!  write(*,FMT="(A5,F5.1,1x,E8.2,1x, F5.2,1x,F6.1,1x,10(E8.3,2x))") & 
!       'BETA:', PSNOWGRAN1(1,JJ), PSNOWGRAN2(1,JJ),ZDIAM(1,JJ)*10000,&
!ZAGE_NOW-PSNOWAGE(1,JJ),ZALB(1,1),ZALB(1,2),ZALB(1,3),  &
!             ZBETA(1,jj,1),ZBETA(1,jj,2),ZBETA(1,jj,3),&
!             ZOPTICALPATH(1,1),ZOPTICALPATH(1,2),ZOPTICALPATH(1,3) 
   ENDDO
!write(*,*) 'ALBNEW , ALBOLD:',ZALB_NEW(1), PSNOWALB(1)
!write(*,*) 'PSW_RAD,PRADSINK=',PSW_RAD(1),(PRADSINK(1,JJ),JJ=1,INLVLS_USE(1))   
ENDIF    
!
! For thin snow packs, radiation might reach base of
! snowpack...so we influence this amount with sfc albedo
! and (outside of this routine) add any excess heat
! to underlying soil:
!
DO JJ=1,SIZE(PSW_RAD)
 PRADSINK(:,INLVLS_USE(JJ)) = PRADSINK(:,INLVLS_USE(JJ))*(1.0-PALB(:))
ENDDO
!
! 4. Excess radiation not absorbed by snowpack (W/m2):
! ----------------------------------------------------
!
ZRADTOT(:)    = PRADSINK(:,1)+(1.-PSNOWALB(:))*PSW_RAD(:)
DO JJ=2,INLVLS
! modifs_EB Layer
WHERE (JJ<=INLVLS_USE(:))
   ZRADTOT(:) = ZRADTOT(:) + PRADSINK(:,JJ)-PRADSINK(:,JJ-1)
ENDWHERE        
ENDDO
!
PRADXS(:)     = (1.-PSNOWALB(:))*PSW_RAD(:) - ZRADTOT(:)
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWCRORAD',1,ZHOOK_HANDLE)
! write(*,*) 'RADTOT,RADXS, HTN=',ZRADTOT(1),PRADXS(1),ZSNOW(1,INLVLS_USE(1))   
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE SNOWCRORAD
!####################################################################
!####################################################################
!####################################################################
      SUBROUTINE SNOWCROTHRM(PSNOWRHO,PSCOND,PSNOWTEMP,PPS,PSNOWLIQ,  &
                             INLVLS_USE,OCOND_GRAIN) 
!
!!    PURPOSE
!!    -------
!     Calculate snow thermal conductivity from
!     Sun et al. 1999, J. of Geophys. Res., 104, 19587-19579
!     (vapor) and Anderson, 1976, NOAA Tech. Rep. NWS 19 (snow).
!
!
USE MODD_CSTS,ONLY : XP00
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
REAL, DIMENSION(:), INTENT(IN)      :: PPS
!
REAL, DIMENSION(:,:), INTENT(IN)    :: PSNOWTEMP, PSNOWRHO, PSNOWLIQ
!
REAL, DIMENSION(:,:), INTENT(OUT)   :: PSCOND
!
INTEGER, DIMENSION(:), INTENT(IN)      ::INLVLS_USE 
!
LOGICAL, INTENT(IN)                 :: OCOND_GRAIN
!
!*      0.2    declarations of local variables
!
INTEGER JJ1,JJ
!
! ISBA-ES Thermal conductivity coefficients from Anderson (1976):
! see Boone, Meteo-France/CNRM Note de Centre No. 70 (2002)
!
REAL, PARAMETER                      :: ZSNOWTHRMCOND1 = 0.02    ! [W/(m K)]
REAL, PARAMETER                      :: ZSNOWTHRMCOND2 = 2.5E-6  ! [W m5/(kg2 K)]
!
! ISBA-ES Thermal conductivity: Implicit vapor diffn effects
! (sig only for new snow OR high altitudes)
! from Sun et al. (1999): based on data from Jordan (1991)
! see Boone, Meteo-France/CNRM Note de Centre No. 70 (2002)
!
REAL, PARAMETER                      :: ZSNOWTHRMCOND_AVAP  = -0.06023 ! [W/(m K)]
REAL, PARAMETER                      :: ZSNOWTHRMCOND_BVAP  = -2.5425  ! (W/m)
REAL, PARAMETER                      :: ZSNOWTHRMCOND_CVAP  = -289.99  ! (K)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
! 1. Snow thermal conductivity
! ----------------------------
!
!write(*,*) 'attention test sur conduction couche humide,UEPSI=', UEPSI
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWCROTHRM',0,ZHOOK_HANDLE)
DO JJ1=1,SIZE(PSNOWRHO(:,:),1)
    DO JJ=1,SIZE(PSNOWRHO(:,:),2)
!
          PSCOND(JJ1,JJ) = (ZSNOWTHRMCOND1 + ZSNOWTHRMCOND2*PSNOWRHO(JJ1,JJ)* &
                     PSNOWRHO(JJ1,JJ))  +      &
                    MAX(0.0,(ZSNOWTHRMCOND_AVAP+  &
                   (ZSNOWTHRMCOND_BVAP/(PSNOWTEMP(JJ1,JJ)+  &
                   ZSNOWTHRMCOND_CVAP)))*(XP00/PPS(JJ1))) 
! modif_EB limitation conductivity a 0.12 cf crocus
           IF(OCOND_GRAIN) THEN                  
               PSCOND(JJ1,JJ) = MAX(0.04,PSCOND(JJ1,JJ))
!modif_EB pour empecher propagation regel ou  tempe > XTT               
               IF(PSNOWLIQ(JJ1,JJ)>UEPSI) PSCOND(JJ1,JJ) =0.01*PSCOND(JJ1,JJ)  
           ENDIF
!
   ENDDO   !  fin boucle JJ
!  
ENDDO      ! fin boucle JJ1
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWCROTHRM',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE SNOWCROTHRM
!####################################################################
!####################################################################
!####################################################################
      SUBROUTINE SNOWCROEBUD(HSNOWRES,                                                  &
                             PPEW_A_COEF, PPEW_B_COEF,                                   &
                             PPET_A_COEF, PPEQ_A_COEF, PPET_B_COEF, PPEQ_B_COEF,         &
                             PSNOWDZMIN,                                                 &
                             PZREF,PTS,PSNOWRHO,PSNOWLIQ,PSCAP,PSCOND1,PSCOND2,          &
                             PUREF,PEXNS,PEXNA,PDIRCOSZW,PVMOD,                          &
                             PLW_RAD,PSW_RAD,PTA,PQA,PPS,PTSTEP,                         &
                             PSNOWDZ1,PSNOWDZ2,PALBT,PZ0,PZ0EFF,PZ0H,                    &
                             PSFCFRZ,PRADSINK,PHPSNOW,                                   &
                             PCT,PEMIST,PRHOA,PTSTERM1,PTSTERM2,PRA,PCDSNOW,PCHSNOW,     &
                             PQSAT,PDQSAT,PRSRA,PVMOD_IC,                                &
                             PPET_A_COEF_T,PPEQ_A_COEF_T,PPET_B_COEF_T,PPEQ_B_COEF_T     ) 
!
!!    PURPOSE
!!    -------
!     Calculate surface energy budget linearization (terms) and turbulent
!     exchange coefficients/resistance between surface and atmosphere.
!     (Noilhan and Planton 1989; Giordani 1993; Noilhan and Mahfouf 1996)
!
!
USE MODD_CSTS,     ONLY : XCPD, XRHOLW, XSTEFAN, XLVTT, XLSTT, XRHOLW
USE MODD_SNOW_PAR, ONLY : X_RI_MAX, XEMISSN
!
USE MODE_THERMOS
!
USE MODI_SURFACE_RI
USE MODI_SURFACE_AERO_COND
USE MODI_SURFACE_CD
!
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
REAL, INTENT(IN)                    :: PTSTEP, PSNOWDZMIN
!
CHARACTER(LEN=*),     INTENT(IN)    :: HSNOWRES ! type of sfc resistance
!                                      DEFAULT=Louis (1979), standard ISBA
!                                      method. Option to limit Ri number
!                                      for very srtable conditions
!
REAL, DIMENSION(:), INTENT(IN)      :: PPEW_A_COEF, PPEW_B_COEF,                   &
                                        PPET_A_COEF, PPEQ_A_COEF, PPET_B_COEF,      &
                                        PPEQ_B_COEF  
!                                      PPEW_A_COEF = wind coefficient
!                                      PPEW_B_COEF = wind coefficient
!                                      PPET_A_COEF = A-air temperature coefficient
!                                      PPET_B_COEF = B-air temperature coefficient
!                                      PPEQ_A_COEF = A-air specific humidity coefficient
!                                      PPEQ_B_COEF = B-air specific humidity coefficient                                    
!
REAL, DIMENSION(:), INTENT(IN)      :: PZREF, PTS, PSNOWDZ1, PSNOWDZ2,        &
                                        PRADSINK, PSNOWRHO, PSNOWLIQ, PSCAP,   &
                                        PSCOND1, PSCOND2,                      &
                                        PZ0, PHPSNOW,                          &
                                        PALBT, PZ0EFF, PZ0H 
!
REAL, DIMENSION(:), INTENT(IN)      :: PSW_RAD, PLW_RAD, PTA, PQA, PPS, PRHOA
!
REAL, DIMENSION(:), INTENT(IN)      :: PUREF, PEXNS, PEXNA, PDIRCOSZW, PVMOD
!
REAL, DIMENSION(:), INTENT(OUT)   :: PTSTERM1, PTSTERM2, PEMIST, PRA,         &
                                      PCT, PSFCFRZ, PCDSNOW, PCHSNOW,          &
                                      PQSAT, PDQSAT, PRSRA 
!
REAL, DIMENSION(:), INTENT(OUT)   :: PVMOD_IC,                        &
                                      PPET_A_COEF_T, PPEQ_A_COEF_T,    &
                                      PPET_B_COEF_T, PPEQ_B_COEF_T 
!
!
!*      0.2    declarations of local variables
!
REAL, DIMENSION(SIZE(PTS))        :: ZAC, ZRI,                        &
                                      ZSCONDA, ZA, ZB, ZC,             &
                                      ZCDN, ZSNOWDZM1, ZSNOWDZM2,      &
                                      ZVMOD, ZUSTAR2, ZTS3, ZLVT,      &
                                      Z_CCOEF 
! modifs_EB pour premiere estimation evaporation (liquide) maximum                   
REAL, DIMENSION(SIZE(PTS))       ::  ZSNOWEVAPX                                     
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------
!
! 1. New saturated specific humidity and derrivative:
! ---------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWCROEBUD',0,ZHOOK_HANDLE)
PQSAT(:)  = QSATI(PTS(:),PPS(:))
!
PDQSAT(:) = DQSATI(PTS(:),PPS(:),PQSAT(:))
!
!
! 2. Surface properties:
! ----------------------
! It might be of interest to use snow-specific roughness
! or a temperature dependence on emissivity:
! but for now, use ISBA defaults.
!
PEMIST(:) = XEMISSN
!
! 2. Computation of resistance and drag coefficient
! -------------------------------------------------
!
CALL SURFACE_RI(PTS, PQSAT, PEXNS, PEXNA, PTA, PQA,                  &
                 PZREF, PUREF, PDIRCOSZW, PVMOD, ZRI                  ) 
!
! Simple adaptation of method by Martin and Lejeune (1998)
! to apply a lower limit to turbulent transfer coef
! by defining a maximum Richarson number for stable
! conditions:
!
IF(HSNOWRES=='RIL') ZRI(:) = MIN(X_RI_MAX, ZRI(:))
! write(*,*) 'HSNOWRES=',HSNOWRES,X_RI_MAX, ZRI
!ZRI(:) = MIN(0.1, ZRI(:))
!write(*,*) 'attention modifs ZRI=', ZRI
!
! Surface aerodynamic resistance for heat transfers
!
CALL SURFACE_AERO_COND(ZRI, PZREF, PUREF, PVMOD, PZ0, PZ0H, ZAC, PRA, PCHSNOW)
!
PRSRA(:) = PRHOA(:) / PRA(:)
!
! For atmospheric model coupling:
!
CALL SURFACE_CD(ZRI, PZREF, PUREF, PZ0EFF, PZ0H, PCDSNOW, ZCDN)
!
!
! Modify flux-form implicit coupling coefficients:
! - wind components:
!
ZUSTAR2(:)     = (PRHOA(:)*PCDSNOW(:)*PVMOD(:)*PPEW_B_COEF(:))/        &
                  (1.0-PRHOA(:)*PCDSNOW(:)*PVMOD(:)*PPEW_A_COEF(:))  
!
ZVMOD(:)       = PPEW_A_COEF(:)*ZUSTAR2(:) + PPEW_B_COEF(:)
ZVMOD(:)       = MAX(ZVMOD(:),0.)
!
PVMOD_IC(:) =  ZVMOD(:) ! implicit wind speed: used to compute implicit wind stress
!
! 3. Calculate linearized surface energy budget components:
! ---------------------------------------------------------
! To prevent numerical difficulties for very thin snow
! layers, limit the grid "thinness": this is important as
! layers become vanishing thin:
!
ZSNOWDZM1(:) = MAX(PSNOWDZ1(:), PSNOWDZMIN)
ZSNOWDZM2(:) = MAX(PSNOWDZ2(:), PSNOWDZMIN)
!
! Surface thermal inertia:
!
PCT(:)      = 1.0/(PSCAP(:)*ZSNOWDZM1(:))
!
! Fraction of surface frozen (sublimation) with the remaining
! fraction being liquid (evaporation):
!
! calcul evaporation max en supposant T = XTT
!MODIFS_EB
!PSFCFRZ(:)  = 1.0 - PSNOWLIQ(:)*XRHOLW/(ZSNOWDZM1(:)*PSNOWRHO(:))
PSFCFRZ(:)  = 1.0 
WHERE (PSNOWLIQ(:)>UEPSI)
        ZSNOWEVAPX(:)  =  PRSRA(:) * (PQSAT(:) - PQA(:))*PTSTEP !(kg/m2)
        WHERE (ZSNOWEVAPX(:)>UEPSI)
! cas ou eau liquide initiale presente et on evapore
             PSFCFRZ(:)  = MAX(0.,1.- PSNOWLIQ(:)*XRHOLW/ZSNOWEVAPX(:))
        ELSEWHERE
! cas ou eau liquide initiale presente et on condense 
             PSFCFRZ(:)  = 0.
        ENDWHERE        
ENDWHERE        

! write(*,*) 'attention modifs PSFCFRZ',PSFCFRZ(1),PSNOWLIQ(1),ZSNOWEVAPX(1), &
!                         UEPSI 
!
! Thermal conductivity between uppermost and lower snow layers:
!
ZSCONDA(:)  = (ZSNOWDZM1(:)*PSCOND1(:) + ZSNOWDZM2(:)*PSCOND2(:))/           &
               (ZSNOWDZM1(:)+ZSNOWDZM2(:)) 
!
! Transform implicit coupling coefficients: 
! Note, surface humidity is 100% over snow.
!
! - specific humidity:
!
Z_CCOEF(:)       = 1.0 - PPET_A_COEF(:)*PRSRA(:)
!
PPEQ_A_COEF_T(:) = - PPEQ_A_COEF(:)*PRSRA(:)*PDQSAT(:)/Z_CCOEF(:)
!
PPEQ_B_COEF_T(:) = ( PPEQ_B_COEF(:) - PPEQ_A_COEF(:)*PRSRA(:)*(PQSAT(:) - &
                      PDQSAT(:)*PTS(:)) )/Z_CCOEF(:)  
!
! - air temperature:
!   (assumes A and B correspond to potential T):
!
Z_CCOEF(:)       = (1.0 - PPET_A_COEF(:)*PRSRA(:))/PEXNA(:)
!
PPET_A_COEF_T(:) = - PPET_A_COEF(:)*PRSRA(:)/(PEXNS(:)*Z_CCOEF(:))
!
PPET_B_COEF_T(:) = PPET_B_COEF(:)/Z_CCOEF(:)
!
!
! Energy budget solution terms:
!
ZTS3(:) = PEMIST(:) * XSTEFAN * PTS(:)**3
ZLVT(:) = (1.-PSFCFRZ(:))*XLVTT + PSFCFRZ(:)*XLSTT
!
ZA(:)   = 1. / PTSTEP + PCT(:) * (4. * ZTS3(:) +                               &
           PRSRA(:) *  ZLVT(:) * (PDQSAT(:) - PPEQ_A_COEF_T(:))                 &
           + PRSRA(:) * XCPD * ( (1./PEXNS(:))-(PPET_A_COEF_T(:)/PEXNA(:)) )    &
           + (2*ZSCONDA(:)/(ZSNOWDZM2(:)+ZSNOWDZM1(:))) )  
!
ZB(:)   = 1. / PTSTEP + PCT(:) * (3. * ZTS3(:) +                               &
           PRSRA(:) * PDQSAT(:) *  ZLVT(:) )  
!
ZC(:)   = PCT(:) * (PRSRA(:) * XCPD * PPET_B_COEF_T(:)/PEXNA(:) + PSW_RAD(:) * &
           (1. - PALBT(:)) + PEMIST(:)*PLW_RAD(:) - PRSRA(:) *                  &
           ZLVT(:) *  (PQSAT(:)-PPEQ_B_COEF_T(:))                               &
           + PHPSNOW(:) + PRADSINK(:) )  
!
!
! Coefficients needed for implicit solution
! of linearized surface energy budget:
!
PTSTERM2(:) = 2*ZSCONDA(:)*PCT(:)/(ZA(:)*(ZSNOWDZM2(:)+ZSNOWDZM1(:)))
!
PTSTERM1(:) = (PTS(:)*ZB(:) + ZC(:))/ZA(:)
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWCROEBUD',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE SNOWCROEBUD
!####################################################################
!####################################################################
!####################################################################
      SUBROUTINE SNOWCROSOLVT(PTSTEP,PSNOWDZMIN,                    &
                              PSNOWDZ,PSCOND,PSCAP,PTG,              &
                              PSOILCOND,PD_G,                        &
                              PRADSINK,PCT,PTERM1,PTERM2,            &
                              PPET_A_COEF_T,PPEQ_A_COEF_T,           &
                              PPET_B_COEF_T,PPEQ_B_COEF_T,           &
                              PTA_IC, PQA_IC,                                                     &
                              PGBAS,PSNOWTEMP,PSNOWFLUX,             &
                              INLVLS_USE, LAYER_USE                  ) 
!
!!    PURPOSE
!!    -------
!     This subroutine solves the 1-d diffusion of 'ZSNOWTEMP' using a
!     layer averaged set of equations which are time differenced
!     using the backward-difference scheme (implicit).
!     The eqs are solved rapidly by taking advantage of the
!     fact that the matrix is tridiagonal. This is a very
!     general routine and can be used for the 1-d diffusion of any
!     quantity as long as the diffusity is not a function of the
!     quantity being diffused. Aaron Boone 8-98. Soln to the eq:
!
!                 c  dQ    d  k dQ    dS
!                    -- =  --   -- -  --
!                    dt    dx   dx    dx
!
!     where k = k(x) (thermal conductivity), c = c(x) (heat capacity)
!     as an eg. for temperature/heat eq. S is a sink (-source) term.
!     Diffusivity is k/c
!
!
USE MODD_CSTS,ONLY : XTT
!
USE MODI_TRIDIAG_GROUND
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
REAL, INTENT(IN)                    :: PTSTEP, PSNOWDZMIN
!
REAL, DIMENSION(:), INTENT(IN)      :: PTG, PSOILCOND, PD_G,        &
                                        PCT, PTERM1, PTERM2 

!
REAL, DIMENSION(:,:), INTENT(IN)    :: PSNOWDZ, PSCOND, PSCAP,      &
                                        PRADSINK 
!
REAL, DIMENSION(:), INTENT(IN)      :: PPET_A_COEF_T, PPEQ_A_COEF_T, &
                                        PPET_B_COEF_T, PPEQ_B_COEF_T 
!
REAL, DIMENSION(:,:), INTENT(INOUT) :: PSNOWTEMP
!
REAL, DIMENSION(:), INTENT(OUT)     :: PGBAS, PSNOWFLUX, PTA_IC, PQA_IC
!
! modifs_EB layers
INTEGER, DIMENSION(:), INTENT(IN)      :: INLVLS_USE
LOGICAL, DIMENSION(:,:), INTENT(IN)    :: LAYER_USE
!
!*      0.2    declarations of local variables
!
!
INTEGER JJ
!
INTEGER                             :: INLVLS
!
REAL, DIMENSION(SIZE(PTG))                     :: ZGBAS, ZSNOWTEMP_DELTA
!
REAL, DIMENSION(SIZE(PSNOWDZ,1),SIZE(PSNOWDZ,2)) :: ZSNOWTEMP, ZDTERM, ZCTERM, &
                                                     ZFRCV, ZAMTRX, ZBMTRX,     &
                                                     ZCMTRX 
!
REAL, DIMENSION(SIZE(PSNOWDZ,1),SIZE(PSNOWDZ,2)) :: ZWORK1, ZWORK2, ZDZDIF,    &
                                                     ZSNOWDZM 
!
REAL, DIMENSION(SIZE(PSNOWDZ,1),SIZE(PSNOWDZ,2)-1) :: ZSNOWTEMP_M,             &
                                                     ZFRCV_M, ZAMTRX_M,         &
                                                     ZBMTRX_M, ZCMTRX_M 
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
! 0. Initialize:
! ------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWCROSOLVT',0,ZHOOK_HANDLE)
ZSNOWTEMP(:,:)  = PSNOWTEMP(:,:)
INLVLS          = SIZE(PSNOWDZ(:,:),2)
!
!
! 1. Calculate tri-diagnoal matrix coefficients:
! ----------------------------------------------
! For heat transfer, assume a minimum grid
! thickness (to prevent numerical
! problems for very thin snow cover):
!
!ZSNOWDZM(:,:)  = MAX(PSNOWDZ(:,:), PSNOWDZMIN)
! modifs_EB Layer
WHERE (LAYER_USE(:,:))
ZSNOWDZM(:,:)  = MAX(PSNOWDZ(:,:), PSNOWDZMIN)
ENDWHERE
!
!write(*,*) 'debut LSOLVT'
!write(*,*) PTG(1), PSOILCOND(1), PD_G(1),PCT(1), PTERM1(1), PTERM2(1)

!DO JJ=1,SIZE(PSNOWDZ,2)
!write(*,*) JJ,'DZM', ZSNOWDZM(1,JJ)
!write (*,*) 'PSCOND', PSCOND(1,JJ)   
!write (*,*) 'PSCAP',PSCAP(1,JJ)  
!write (*,*) 'PRADSINK',PRADSINK(1,JJ)  
!ENDDO
!DO JJ=1,INLVLS-1
!   ZDZDIF(:,JJ)  = ZSNOWDZM(:,JJ) + ZSNOWDZM(:,JJ+1)
!ENDDO
!ZDZDIF(:,INLVLS) = ZSNOWDZM(:,INLVLS) + PD_G(:)
! modifs_EB layers
DO JJ=1,INLVLS-1
WHERE (JJ<=INLVLS_USE(:)-1)
   ZDZDIF(:,JJ)  = ZSNOWDZM(:,JJ) + ZSNOWDZM(:,JJ+1)
ENDWHERE   
END DO
DO JJ=1, SIZE(PTG)
   ZDZDIF(JJ,INLVLS_USE(JJ)) = ZSNOWDZM(JJ,INLVLS_USE(JJ)) + PD_G(JJ)
END DO
!
! ZWORK1(:,:)      = ZSNOWDZM(:,:)*PSCOND(:,:)
! modifs_EB Layer
WHERE (LAYER_USE(:,:))
ZWORK1(:,:)      = ZSNOWDZM(:,:)*PSCOND(:,:)
ENDWHERE   
!DO JJ=1,INLVLS-1
!   ZWORK2(:,JJ)  = ZSNOWDZM(:,JJ+1)*PSCOND(:,JJ+1)
!ENDDO
!ZWORK2(:,INLVLS) = PD_G(:)*PSOILCOND(:)
! modifs_EB layers
DO JJ=1,INLVLS-1
WHERE (JJ<=INLVLS_USE(:)-1)
   ZWORK2(:,JJ)  = ZSNOWDZM(:,JJ+1)*PSCOND(:,JJ+1)
ENDWHERE   
ENDDO
DO JJ=1, SIZE(PTG)
   ZWORK2(JJ,INLVLS_USE(JJ)) = PD_G(JJ)*PSOILCOND(JJ)
END DO
!
! modifs_EB Layer
WHERE (LAYER_USE(:,:))
ZDTERM(:,:)      = 2.0*(ZWORK1(:,:)+ZWORK2(:,:))/(ZDZDIF(:,:)*ZDZDIF(:,:))
!
ZCTERM(:,:)      = PSCAP(:,:)*ZSNOWDZM(:,:)/PTSTEP
ENDWHERE   
! modifs_EB layers
!
! 2. Set up tri-diagonal matrix
! -----------------------------
!
! Upper BC
!
ZAMTRX(:,1) =  0.0
ZBMTRX(:,1) =  1./(PCT(:)*PTSTEP)
ZCMTRX(:,1) = -PTERM2(:)*ZBMTRX(:,1)
ZFRCV(:,1)  =  PTERM1(:)*ZBMTRX(:,1)
!
!
! Interior Grid
!
!DO JJ=2,INLVLS-1
!   ZAMTRX(:,JJ) = -ZDTERM(:,JJ-1)
!   ZBMTRX(:,JJ) =  ZCTERM(:,JJ) + ZDTERM(:,JJ-1) + ZDTERM(:,JJ)
!   ZCMTRX(:,JJ) = -ZDTERM(:,JJ)
!   ZFRCV(:,JJ)  =  ZCTERM(:,JJ)*PSNOWTEMP(:,JJ) -                             &
!                   (PRADSINK(:,JJ-1)-PRADSINK(:,JJ))
!ENDDO
!
! modifs_EB layers
DO JJ=2,INLVLS-1
WHERE (JJ<=INLVLS_USE(:)-1)
   ZAMTRX(:,JJ) = -ZDTERM(:,JJ-1)
   ZBMTRX(:,JJ) =  ZCTERM(:,JJ) + ZDTERM(:,JJ-1) + ZDTERM(:,JJ)
   ZCMTRX(:,JJ) = -ZDTERM(:,JJ)
   ZFRCV(:,JJ)  =  ZCTERM(:,JJ)*PSNOWTEMP(:,JJ) -                             &
                    (PRADSINK(:,JJ-1)-PRADSINK(:,JJ)) 
ENDWHERE                   
ENDDO
!Lower BC
!
!ZAMTRX(:,INLVLS) = -ZDTERM(:,INLVLS-1)
!ZBMTRX(:,INLVLS) =  ZCTERM(:,INLVLS) + ZDTERM(:,INLVLS-1) +                   &
!                    ZDTERM(:,INLVLS)
!ZCMTRX(:,INLVLS) =  0.0
!ZFRCV(:,INLVLS)  =  ZCTERM(:,INLVLS)*PSNOWTEMP(:,INLVLS) +                    &
!                    ZDTERM(:,INLVLS)*PTG(:)                                   &
!                    - (PRADSINK(:,INLVLS-1)-PRADSINK(:,INLVLS))
! modifs_EB layer                    
DO JJ=1, SIZE(PTG)
ZAMTRX(JJ,INLVLS_USE(JJ)) = -ZDTERM(JJ,INLVLS_USE(JJ)-1)
ZBMTRX(JJ,INLVLS_USE(JJ)) =  ZCTERM(JJ,INLVLS_USE(JJ)) +    &
                         ZDTERM(JJ,INLVLS_USE(JJ)-1) +ZDTERM(JJ,INLVLS_USE(JJ)) 
ZCMTRX(JJ,INLVLS_USE(JJ)) =  0.0
ZFRCV(JJ,INLVLS_USE(JJ))  =  ZCTERM(JJ,INLVLS_USE(JJ))*     &
          PSNOWTEMP(JJ,INLVLS_USE(JJ)) +  ZDTERM(JJ,INLVLS_USE(JJ))*PTG(JJ)   &
           - (PRADSINK(JJ,INLVLS_USE(JJ)-1)-PRADSINK(JJ,INLVLS_USE(JJ))) 
ENDDO
!
! - - -------------------------------------------------
!
! 4. Compute solution vector
! --------------------------
!
!CALL TRIDIAG_GROUND(ZAMTRX,ZBMTRX,ZCMTRX,ZFRCV,ZSNOWTEMP)
! modifs_EB layers
!write(*,*) 'avant 1er TRIDIAG'
!write(*,*) 'ZAMTRX', (ZAMTRX(1,JJ),JJ=1,INLVLS_USE(1))
!write(*,*) 'ZBMTRX', (ZBMTRX(1,JJ),JJ=1,INLVLS_USE(1))
!write(*,*) 'ZCMTRX', (ZCMTRX(1,JJ),JJ=1,INLVLS_USE(1))
!write(*,*) 'ZFRCV', (ZFRCV(1,JJ),JJ=1,INLVLS_USE(1))
CALL TRIDIAG_GROUND_SNOW(ZAMTRX,ZBMTRX,ZCMTRX,ZFRCV,ZSNOWTEMP,   &
            INLVLS_USE,LAYER_USE) 
!write(*,*) 'apres 1er TRIDIAG'
!write (*,*) 'ZSNOWTemp',(ZSNOWTEMP(1,JJ),JJ=1,INLVLS_USE(1))
!
! Heat flux between surface and 2nd snow layers: (W/m2)
!
PSNOWFLUX(:)      = ZDTERM(:,1)*(ZSNOWTEMP(:,1) - ZSNOWTEMP(:,2))
!
!
! 5. Snow melt case
! -----------------
! If melting in uppermost layer, assume surface layer
! temperature at freezing point and re-evaluate lower
! snowpack temperatures. This is done as it is most likely
! most signigant melting will occur within a time step in surface layer.
! Surface energy budget (and fluxes) will
! be re-calculated (outside of this routine):
!
ZAMTRX_M(:,1)  =  0.0
ZBMTRX_M(:,1)  =  ZCTERM(:,2) + ZDTERM(:,1) + ZDTERM(:,2)
ZCMTRX_M(:,1)  = -ZDTERM(:,2)
ZFRCV_M(:,1)   =  ZCTERM(:,2)*PSNOWTEMP(:,2) + XTT*ZDTERM(:,1)  -  &
                   (PRADSINK(:,1)-PRADSINK(:,2)) 
!
!DO JJ=2,INLVLS-1
!   ZAMTRX_M(:,JJ)    = ZAMTRX(:,JJ+1)
!   ZBMTRX_M(:,JJ)    = ZBMTRX(:,JJ+1)
!   ZCMTRX_M(:,JJ)    = ZCMTRX(:,JJ+1)
!   ZFRCV_M(:,JJ)     = ZFRCV(:,JJ+1)
!   ZSNOWTEMP_M(:,JJ) = PSNOWTEMP(:,JJ+1)
!ENDDO
! modifs_EB layers
DO JJ=2,INLVLS-1
WHERE (JJ<=INLVLS_USE(:)-1)
   ZAMTRX_M(:,JJ)    = ZAMTRX(:,JJ+1)
   ZBMTRX_M(:,JJ)    = ZBMTRX(:,JJ+1)
   ZCMTRX_M(:,JJ)    = ZCMTRX(:,JJ+1)
   ZFRCV_M(:,JJ)     = ZFRCV(:,JJ+1)
   ZSNOWTEMP_M(:,JJ) = PSNOWTEMP(:,JJ+1)
ENDWHERE                   
ENDDO
!
!CALL TRIDIAG_GROUND(ZAMTRX_M,ZBMTRX_M,ZCMTRX_M,ZFRCV_M,ZSNOWTEMP_M)
! modifs_EB layers
!write(*,*) 'avant 2nd TRIDIAG'
!write(*,*) 'ZAMTRX_M', (ZAMTRX_M(1,JJ),JJ=1,INLVLS_USE(1)-1)
!write(*,*) 'ZBMTRX_M', (ZBMTRX_M(1,JJ),JJ=1,INLVLS_USE(1)-1)
!write(*,*) 'ZCMTRX_M', (ZCMTRX_M(1,JJ),JJ=1,INLVLS_USE(1)-1)
!write(*,*) 'ZFRCV_M', (ZFRCV_M(1,JJ),JJ=1,INLVLS_USE(1)-1)
CALL TRIDIAG_GROUND_SNOW(ZAMTRX_M,ZBMTRX_M,ZCMTRX_M,ZFRCV_M,ZSNOWTEMP_M,   &
                    INLVLS_USE,LAYER_USE) 
!write(*,*) 'apres 2nd TRIDIAG'
!write (*,*) 'ZSNOWTemp',(ZSNOWTEMP_M(1,JJ),JJ=1,INLVLS_USE(1)-1)
!
! If melting for 2 consecuative time steps, then replace current T-profile
! with one assuming T=Tf in surface layer:
!
ZSNOWTEMP_DELTA(:)    = 0.0
!write (*,*) 'attention test LSOVT traitement XTT supprime!'
!
WHERE(ZSNOWTEMP(:,1) > XTT .AND. PSNOWTEMP(:,1) == XTT)
   PSNOWFLUX(:)       = ZDTERM(:,1)*(XTT - ZSNOWTEMP_M(:,1))
   ZSNOWTEMP_DELTA(:) = 1.0
END WHERE
!
!DO JJ=2,INLVLS
!   ZSNOWTEMP(:,JJ) = ZSNOWTEMP_DELTA(:)*ZSNOWTEMP_M(:,JJ-1)   + &
!                     (1.0-ZSNOWTEMP_DELTA(:))*ZSNOWTEMP(:,JJ)
!ENDDO
! modifs_EB layers
DO JJ=2,INLVLS
WHERE (JJ<=INLVLS_USE(:))
   ZSNOWTEMP(:,JJ) = ZSNOWTEMP_DELTA(:)*ZSNOWTEMP_M(:,JJ-1)   + &
                      (1.0-ZSNOWTEMP_DELTA(:))*ZSNOWTEMP(:,JJ) 
ENDWHERE
ENDDO
!
!
! 6. Lower boundary flux:
! -----------------------
! NOTE: evaluate this term assuming the snow layer
! can't exceed the freezing point as this adjustment
! is made in melting routine. Then must adjust temperature
! to conserve energy:
!
!ZGBAS(:)            = ZDTERM(:,INLVLS)*(ZSNOWTEMP(:,INLVLS)         -PTG(:))
!PGBAS(:)            = ZDTERM(:,INLVLS)*(MIN(XTT,ZSNOWTEMP(:,INLVLS))-PTG(:))
! modifs_EB layers
DO JJ=1, SIZE(PTG)
 ZGBAS(JJ)            = ZDTERM(JJ,INLVLS_USE(JJ))*    &
                          (ZSNOWTEMP(JJ,INLVLS_USE(JJ))         -PTG(JJ)) 
 PGBAS(JJ)            = ZDTERM(JJ,INLVLS_USE(JJ))*    &
                          (MIN(XTT,ZSNOWTEMP(JJ,INLVLS_USE(JJ)))-PTG(JJ)) 
 ZSNOWTEMP(JJ,INLVLS_USE(JJ)) = ZSNOWTEMP(JJ,INLVLS_USE(JJ)) + &
                       (ZGBAS(JJ)-PGBAS(JJ))/ZCTERM(JJ,INLVLS_USE(JJ))      
! test calcul du flux sol/neige centre dans le temps
!ZGBAS(JJ)            = ZDTERM(JJ,INLVLS_USE(JJ))*    &
!  (0.5*(ZSNOWTEMP(JJ,INLVLS_USE(JJ))+PSNOWTEMP(JJ,INLVLS_USE(JJ))) -PTG(JJ))
!PGBAS(JJ)            = ZDTERM(JJ,INLVLS_USE(JJ))*    &
! (MIN(XTT,0.5*(ZSNOWTEMP(JJ,INLVLS_USE(JJ))+PSNOWTEMP(JJ,INLVLS_USE(JJ))))- &
!         PTG(JJ))
!ZSNOWTEMP(JJ,INLVLS_USE(JJ)) = ZSNOWTEMP(JJ,INLVLS_USE(JJ)) + &
!                     (ZGBAS(JJ)-PGBAS(JJ))/ZCTERM(JJ,INLVLS_USE(JJ))            !           
    
ENDDO
!

!
! 7. Update temperatute profile in time:
! --------------------------------------
!
WHERE (LAYER_USE(:,:))
PSNOWTEMP(:,:)      = ZSNOWTEMP(:,:)
ENDWHERE
!
!
! 8. Compute new (implicit) air T and specific humidity
! -----------------------------------------------------
!
PTA_IC(:) = PPET_B_COEF_T(:) + PPET_A_COEF_T(:)* PSNOWTEMP(:,1)
!
PQA_IC(:) = PPEQ_B_COEF_T(:) + PPEQ_A_COEF_T(:)* PSNOWTEMP(:,1)
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWCROSOLVT',1,ZHOOK_HANDLE)
!
!
END SUBROUTINE SNOWCROSOLVT
!####################################################################
!####################################################################
!####################################################################
      SUBROUTINE SNOWCROMELT(PTSTEP,PSCAP,PSNOWTEMP,PSNOWDZ,         &
                             PSNOWRHO,PSNOWLIQ,PMELTXS,     &
                                INLVLS_USE,LAYER_USE               ) 
!
!
!!    PURPOSE
!!    -------
!     Calculate snow melt (resulting from surface fluxes, ground fluxes,
!     or internal shortwave radiation absorbtion). It is used to
!     augment liquid water content, maintain temperatures
!     at or below freezing, and possibly reduce the mass
!     or compact the layer(s).
!
!
USE MODD_CSTS,ONLY : XTT, XLMTT, XRHOLW, XRHOLI
!
USE MODE_SNOW3L
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
REAL, INTENT(IN)                    :: PTSTEP
!
REAL, DIMENSION(:,:), INTENT(IN)    :: PSCAP
!
REAL, DIMENSION(:,:), INTENT(INOUT) :: PSNOWDZ, PSNOWTEMP, PSNOWRHO,   &
                                          PSNOWLIQ 
!
REAL, DIMENSION(:), INTENT(OUT)     :: PMELTXS
!
!modifs_EB layer
INTEGER,    DIMENSION(:), INTENT(IN)  :: INLVLS_USE ! nbre couches utilisees
LOGICAL,    DIMENSION(:,:), INTENT(IN)  :: LAYER_USE ! masque couches utilisees
!
!*      0.2    declarations of local variables
!
REAL, DIMENSION(SIZE(PSNOWRHO,1),SIZE(PSNOWRHO,2)) :: ZPHASE, ZCMPRSFACT,   &
                                                       ZSNOWLWE, ZWHOLDMAX,  &
                                                       ZSNOWMELT, ZSNOWTEMP, &
                                                       ZMELTXS 
!
INTEGER :: JJ, JJ1, JWRK ! loop counter
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
! 0. Initialize:
! ---------------------------
!
!modifs_EB Layer
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWCROMELT',0,ZHOOK_HANDLE)
WHERE (LAYER_USE(:,:))
ZPHASE(:,:)     = 0.0
ZCMPRSFACT(:,:) = 0.0
ZSNOWLWE(:,:)   = 0.0
ZWHOLDMAX(:,:)  = 0.0
ZSNOWMELT(:,:)  = 0.0
ZSNOWTEMP(:,:)  = 0.0
ZMELTXS(:,:)    = 0.0
ENDWHERE
!
! 1. Determine amount of melt in each layer:
! ------------------------------------------
!
!WHERE(PSNOWDZ > 0.0)
!modifs_EB Layer
WHERE(LAYER_USE(:,:))
!
! Total Liquid equivalent water content of snow (m):
!
   ZSNOWLWE(:,:) = PSNOWRHO(:,:)*PSNOWDZ(:,:)/XRHOLW
!
! Melt snow if excess energy and snow available:
! Phase change (J/m2)
!
   ZPHASE(:,:)  = MIN(PSCAP(:,:)*MAX(0.0, PSNOWTEMP(:,:) - XTT)*      &
                   PSNOWDZ(:,:),                                       &
                   MAX(0.0,ZSNOWLWE(:,:)-PSNOWLIQ(:,:))*XLMTT*XRHOLW) 
!
!
! Update snow liq water content and temperature if melting:
! liquid water available for next layer from melting of snow
! which is assumed to be leaving the current layer (m):
!
   ZSNOWMELT(:,:) = ZPHASE(:,:)/(XLMTT*XRHOLW)
!
! Cool off snow layer temperature due to melt:
!
   ZSNOWTEMP(:,:) = PSNOWTEMP(:,:) - ZPHASE(:,:)/(PSCAP(:,:)*PSNOWDZ(:,:))
!
   PSNOWTEMP(:,:) = MIN(XTT, ZSNOWTEMP(:,:))
!
   ZMELTXS(:,:)   = (ZSNOWTEMP(:,:)-PSNOWTEMP(:,:))*PSCAP(:,:)*PSNOWDZ(:,:)
! pour verifs:
END WHERE
DO JJ=1, INLVLS_USE(1)
!IF (ZMELTXS(1,JJ)>0.) write(*,*) 'JJ, ZMELTXS=', JJ,ZMELTXS(1,JJ), &
!           ZSNOWTEMP(1,JJ),PSNOWTEMP(1,JJ)
ENDDO
! alerte pour test dans boucle WHERE ci-dessous
!write(*,*) 'attention test dans LMELT sur epaisseur et densité des cocuches'
WHERE(LAYER_USE(:,:))
! fin verif        
!
! Loss of snowpack depth: (m) and liquid equiv (m):
! Compression factor for melt loss: this decreases
! layer thickness and increases density thereby leaving
! total SWE constant. NOTE: All melt water
! in excess of the holding capacity is NOT used
! for compression, rather it decreases the layer
! thickness ONLY, causing a loss of SWE (outside
! of this routine).
!
   ZWHOLDMAX(:,:)  = SNOW3LHOLD(PSNOWRHO,PSNOWDZ)
ENDWHERE   
DO JJ1 = 1, SIZE(PMELTXS)
   DO JJ=1, INLVLS_USE(JJ1)
!
ZCMPRSFACT(JJ1,JJ) = (ZSNOWLWE(JJ1,JJ)-MIN(PSNOWLIQ(JJ1,JJ)+ZSNOWMELT(JJ1,JJ), &
  ZWHOLDMAX(JJ1,JJ)))/ (ZSNOWLWE(JJ1,JJ)-MIN(PSNOWLIQ(JJ1,JJ),ZWHOLDMAX(JJ1,JJ))) 
! pour test 
ZCMPRSFACT(JJ1,JJ) = (ZSNOWLWE(JJ1,JJ)-(PSNOWLIQ(JJ1,JJ)+ZSNOWMELT(JJ1,JJ))) / &
  (ZSNOWLWE(JJ1,JJ)-PSNOWLIQ(JJ1,JJ)) 
   PSNOWDZ(JJ1,JJ)    = PSNOWDZ(JJ1,JJ)*ZCMPRSFACT(JJ1,JJ)
   PSNOWRHO(JJ1,JJ)   = ZSNOWLWE(JJ1,JJ)*XRHOLW/PSNOWDZ(JJ1,JJ)
!
! Make sure maximum density is not surpassed! If it is, lower the density
! and increase the snow thickness accordingly:
!
! pour test on supprime les controles de densite apriori inutiles
! avant la percolation
!  ZCMPRSFACT(JJ1,JJ) = MAX(XRHOLI, PSNOWRHO(JJ1,JJ))/XRHOLI
!  PSNOWDZ(JJ1,JJ)    = PSNOWDZ(JJ1,JJ)*ZCMPRSFACT(JJ1,JJ)
!  PSNOWRHO(JJ1,JJ)   = ZSNOWLWE(JJ1,JJ)*XRHOLW/PSNOWDZ(JJ1,JJ)
!
!
! 2. Add snow melt to current snow liquid water content:
! ------------------------------------------------------
!
   PSNOWLIQ(JJ1,JJ)   = PSNOWLIQ(JJ1,JJ) + ZSNOWMELT(JJ1,JJ)
!
   ENDDO   ! fin boucle JJ
ENDDO   ! fin boucle JJ1
!
! 3. Excess heat from melting
! ---------------------------
! use it to warm underlying ground/vegetation layer to conserve energy
!
PMELTXS(:) = 0.
DO JWRK = 1, SIZE(ZMELTXS,2)
WHERE (JWRK<=INLVLS_USE(:))
  PMELTXS(:) = PMELTXS(:) + ZMELTXS(:,JWRK)
END WHERE
END DO
PMELTXS(:) = PMELTXS(:) / PTSTEP   ! (W/m2)
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWCROMELT',1,ZHOOK_HANDLE)
!
!
!
END SUBROUTINE SNOWCROMELT
!####################################################################
!####################################################################
!####################################################################
      SUBROUTINE SNOWCROREFRZ(PTSTEP,PRR,                            &
                              PSNOWRHO,PSNOWTEMP,PSNOWDZ,PSNOWLIQ,   &
                              PTHRUFAL, PSCAP, PLEL3L,INLVLS_USE, LAYER_USE ) 
!
!
!!    PURPOSE
!!    -------
!     Calculate any freezing/refreezing of liquid water in the snowpack.
!     Also, calculate liquid water transmission and snow runoff.
!     Water flow causes layer thickness reduction and can cause
!     rapid densification of a layer.
!
!
USE MODD_CSTS,     ONLY : XTT, XLMTT, XRHOLW, XCI,XRHOLI
USE MODD_SNOW_PAR, ONLY : XSNOWDMIN
!
USE MODE_SNOW3L
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
REAL, INTENT(IN)                      :: PTSTEP
!
REAL, DIMENSION(:), INTENT(IN)        :: PRR
!
REAL, DIMENSION(:,:), INTENT(INOUT)   :: PSNOWDZ, PSNOWTEMP, PSNOWLIQ, PSNOWRHO
!
REAL, DIMENSION(:), INTENT(INOUT)     :: PTHRUFAL
!
!
! modifs_EB layers
INTEGER, DIMENSION(:), INTENT(IN)      :: INLVLS_USE
LOGICAL, DIMENSION(:,:), INTENT(IN)    :: LAYER_USE
REAL, DIMENSION(:,:), INTENT(IN)       :: PSCAP
REAL, DIMENSION(:), INTENT(IN)         :: PLEL3L

!
!*      0.2    declarations of local variables
!
INTEGER                               :: JJ
!
INTEGER                               :: INLVLS
!
!
REAL, DIMENSION(SIZE(PSNOWRHO,1),SIZE(PSNOWRHO,2)) :: ZPHASE,     &
                                                       ZSNOWLIQ, ZSNOWRHO,  &
                                                       ZWHOLDMAX, ZSNOWDZ,  &
                                                       ZSNOWTEMP, ZSCAP 
REAL,DIMENSION(SIZE(PSNOWRHO,1),SIZE(PSNOWRHO,2))::ZSNOWHEAT_INI,ZSNOWHEAT_FIN
!
REAL, DIMENSION(SIZE(PSNOWRHO,1),0:SIZE(PSNOWRHO,2)) :: ZFLOWLIQ
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------
!
! 0. Initialize:
! --------------
!
! modifs_EB Layer
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWCROREFRZ',0,ZHOOK_HANDLE)
WHERE (LAYER_USE(:,:))
ZSNOWRHO(:,:)  = PSNOWRHO(:,:)
ZSNOWTEMP(:,:) = PSNOWTEMP(:,:)
ZSCAP(:,:)     = PSCAP(:,:)    ! variable locale a supprimer si OK
ZSNOWLIQ(:,:) =PSNOWLIQ(:,:) !a supprimer si _USE change dans LGONE
! pour verif bilan
 ZSNOWHEAT_INI(:,:) = PSNOWDZ(:,:)*(PSCAP(:,:)*(PSNOWTEMP(:,:)-XTT) &
                      - XLMTT*PSNOWRHO(:,:) ) + XLMTT*XRHOLW*PSNOWLIQ(:,:) 
ZWHOLDMAX(:,:) = SNOW3LHOLD(PSNOWRHO,PSNOWDZ)
ENDWHERE
INLVLS         = SIZE(PSNOWDZ(:,:),2)
!write(*,*) 'debut LREFRZ DZ',PSNOWDZ(1,1:INLVLS_USE(1))
!write(*,*) 'debut LREFRZ Temp',PSNOWTEMP(1,1:INLVLS_USE(1))
!write(*,*) 'debut LREFRZ RHO',PSNOWRHO(1,1:INLVLS_USE(1))
!write(*,*) 'debut LREFRZ LIQ',PSNOWLIQ(1,1:INLVLS_USE(1))
!
!
! modifs_EB pour prise en compte dès ce stade de la pluie et de 
! l'eau liquide evaporée ou condensée suf si fait dans LGONE (test DZ(:,1))
!  Rainfall (m) initialises the liquid flow whih feeds the top layer 
WHERE (INLVLS_USE(:)>0)
          ZFLOWLIQ(:,0)= PRR(:)*PTSTEP/XRHOLW 
          ZFLOWLIQ(:,0)= ZFLOWLIQ(:,0)- PLEL3L(:)*PTSTEP/(XLVTT*XRHOLW) 
ELSEWHERE
          ZFLOWLIQ(:,0)=0.
ENDWHERE

! pour test
IF (PSNOWLIQ(1,1) + ZFLOWLIQ(1,0)<-UEPSI) THEN
        write(*,*) 'attention pb LIQ <0',PSNOWLIQ(1,1), &
                  PLEL3L(:)*PTSTEP/(XLVTT*XRHOLW) 
ENDIF
!
DO JJ=1,INLVLS
  WHERE (JJ<=INLVLS_USE(:))
! 1. Increases Liquid Water from the upper layers flow or rain
!    -----------------------------

      PSNOWLIQ(:,JJ)  = PSNOWLIQ(:,JJ) + ZFLOWLIQ(:,JJ-1)
!                        
! 2. Freezes liquid water in any cold layers
!    ---------------------------------------
!                        
!
! modifs_EB pour garder meme CAP que celui utilise dans LMELT        
! si OK il faudra supprimer ZSCAP et utiliser directement PSCAP
! ZSCAP(:,:)     = SNOW3LSCAP(ZSNOWRHO)
ZPHASE(:,JJ)    = MIN(ZSCAP(:,JJ)*                                          &
                  MAX(0.0, XTT - ZSNOWTEMP(:,JJ))*PSNOWDZ(:,JJ),             &
                  PSNOWLIQ(:,JJ)*XLMTT*XRHOLW) 
!
ZSNOWLIQ(:,JJ)  = PSNOWLIQ(:,JJ) - ZPHASE(:,JJ)/(XLMTT*XRHOLW)       
!
! Warm layer and reduce liquid if freezing occurs:
!
ZSNOWDZ(:,JJ)   = MAX(XSNOWDMIN/INLVLS, PSNOWDZ(:,JJ))
!
!PSNOWTEMP(:,JJ) = ZSNOWTEMP(:,JJ) + ZPHASE(:,JJ)/(ZSCAP(:,JJ)*ZSNOWDZ(:,JJ))
!
! Reduce liquid content if freezing occurs:
!
!ZSNOWLIQ(:,JJ)  = PSNOWLIQ(:,JJ) - ( (PSNOWTEMP(:,JJ)-ZSNOWTEMP(:,JJ))*       &
!                 ZSCAP(:,JJ)*ZSNOWDZ(:,JJ)/(XLMTT*XRHOLW) )
!
! correction pour tenir compte du refroidissement eventuel d'eau
! liquide regelée
PSNOWTEMP(:,JJ)=XTT+(ZSNOWTEMP(:,JJ)-XTT)* &
     (ZSNOWRHO(:,JJ)*ZSNOWDZ(:,JJ)-(PSNOWLIQ(:,JJ)-ZFLOWLIQ(:,JJ-1))*XRHOLW)/ &
     (ZSNOWRHO(:,JJ)*ZSNOWDZ(:,JJ)-(ZSNOWLIQ(:,JJ)-ZFLOWLIQ(:,JJ-1))*XRHOLW) &
     + ZPHASE(:,JJ)/(XCI*(ZSNOWRHO(:,JJ)*ZSNOWDZ(:,JJ)-  &
       (ZSNOWLIQ(:,JJ)-ZFLOWLIQ(:,JJ-1))*XRHOLW)) 
     
!PSNOWTEMP(:,JJ)=XTT+(PSNOWTEMP(:,JJ)-XTT)*  &
!   (ZSNOWRHO(:,JJ)*ZSNOWDZ(:,JJ)-PSNOWLIQ(:,JJ)*XRHOLW)/ &
!   (ZSNOWRHO(:,JJ)*ZSNOWDZ(:,JJ)-ZSNOWLIQ(:,JJ)*XRHOLW)
!
! 2. Calculate flow from the excess of holding capacity
!    --------------------------------------------------------------
! Any water in excess of the maximum holding space for liquid water
! amount is drained into next layer down.
! Density is adjusted to conserve the mass
!
ZFLOWLIQ(:,JJ)  = MAX(0.,ZSNOWLIQ(:,JJ)-ZWHOLDMAX(:,JJ))
!
ZSNOWLIQ(:,JJ)  = ZSNOWLIQ(:,JJ) - ZFLOWLIQ(:,JJ)
!
! mass conservation (but not energy conservation at this stage)
ZSNOWRHO(:,JJ)  = (ZSNOWRHO(:,JJ)*PSNOWDZ(:,JJ)  &
                  -(ZFLOWLIQ(:,JJ)-ZFLOWLIQ(:,JJ-1)) *XRHOLW)/ZSNOWDZ(:,JJ) 
! test pour limiter a la densite de la glace
WHERE(ZSNOWRHO(:,JJ)> XRHOLI)
 PSNOWDZ(:,JJ)=PSNOWDZ(:,JJ)*ZSNOWRHO(:,JJ)/XRHOLI
 ZSNOWRHO(:,JJ)=XRHOLI
ENDWHERE
!
ENDWHERE
!
ENDDO
! pour test
WHERE (LAYER_USE)
 ZSCAP(:,:)= XCI*(ZSNOWRHO(:,:)-ZSNOWLIQ(:,:)*XRHOLW/ZSNOWDZ(:,:))
 ZSNOWHEAT_FIN(:,:) = ZSNOWDZ(:,:)*(ZSCAP(:,:)*(PSNOWTEMP(:,:)-XTT) &
                      - XLMTT*ZSNOWRHO(:,:) ) + XLMTT*XRHOLW*ZSNOWLIQ(:,:) 
ENDWHERE

!
!
! Any remaining throughflow after freezing is available to
! the soil for infiltration or surface runoff (m).
! I.E. This is the amount of water leaving the snowpack:
! Rate water leaves the snowpack [kg/(m2 s)]:
! modifs_EB pour corriger unités (a faire egalement dans version originale 3-L)
! modifs_EB egalement pour limiter aux cas ou non LGONE
DO JJ=1, SIZE(PTHRUFAL)
  IF(INLVLS_USE(JJ)>0) THEN
      PTHRUFAL(JJ)  = PTHRUFAL(JJ) + ZFLOWLIQ(JJ,INLVLS_USE(JJ))*XRHOLW/PTSTEP
  ENDIF
ENDDO
!
!
! 4. Update thickness and density and any freezing:
!    ----------------------------------------------
!
! modifs_EB Layer
! PSNOWDZ=ZSNOWDZ a ete supprime car DZ n'est plus modifié et pour eviter
! pb si LGONE
WHERE (LAYER_USE(:,:))
PSNOWRHO(:,:) = ZSNOWRHO(:,:)
PSNOWLIQ(:,:) = ZSNOWLIQ(:,:)
ENDWHERE
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWCROREFRZ',1,ZHOOK_HANDLE)
!
!write(*,*) 'fin LREFRZ DZ',PSNOWDZ(1,1:INLVLS_USE(1))
!write(*,*) 'fin LREFRZ Temp',PSNOWTEMP(1,1:INLVLS_USE(1))
!write(*,*) 'fin LREFRZ RHO',PSNOWRHO(1,1:INLVLS_USE(1))
!write(*,*) 'fin LREFRZ LIQ',PSNOWLIQ(1,1:INLVLS_USE(1))
!write(*,*) 'fin LREFRZ FLO',ZFLOWLIQ(1,1:INLVLS_USE(1))
!write(*,*) 'fin LREFRZ DIFF HEAT',ZSNOWHEAT_FIN(1,1:INLVLS_USE(1)) - &
!                     ZSNOWHEAT_INI(1,1:INLVLS_USE(1)) 

!-------------------------------------------------------------------------------
!
END SUBROUTINE SNOWCROREFRZ
!####################################################################
!####################################################################
!####################################################################
      SUBROUTINE SNOWCROFLUX(PSNOWTEMP,PSNOWDZ,PEXNS,PEXNA,         &
                             PCD,PVMOD,PVMOD_IC,                           &
                             PTSTEP,PALBT,PSW_RAD,PEMIST,PLWUPSNOW,  &
                             PLW_RAD,PTA,PSFCFRZ,PQA,PHPSNOW,        &
                             PSNOWTEMPO1,PSNOWFLUX,PCT,PRADSINK,     &
                             PQSAT,PDQSAT,PRSRA,                     &
                             PRN,PH,PGFLUX,PLES3L,PLEL3L,PEVAP,      &
                             PUSTAR,OSFCMELT                         ) 
!
!
!!    PURPOSE
!!    -------
!     Calculate the surface fluxes (atmospheric/surface).
!     (Noilhan and Planton 1989; Noilhan and Mahfouf 1996)
!
!
USE MODD_CSTS,ONLY : XSTEFAN, XCPD, XLSTT, XLVTT, XTT
!
USE MODE_THERMOS
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
REAL, INTENT(IN)                    :: PTSTEP
!
REAL, DIMENSION(:), INTENT(IN)      :: PSNOWDZ, PSNOWTEMPO1, PSNOWFLUX, PCT, &
                                        PRADSINK, PEXNS, PEXNA 
!
REAL, DIMENSION(:), INTENT(IN)      :: PALBT, PSW_RAD, PEMIST, PLW_RAD,      &
                                        PTA, PSFCFRZ, PQA,                    &
                                        PHPSNOW, PQSAT, PDQSAT, PRSRA,        &
                                        PCD, PVMOD, PVMOD_IC 
!
REAL, DIMENSION(:), INTENT(INOUT)   :: PSNOWTEMP
!
REAL, DIMENSION(:), INTENT(OUT)     :: PRN, PH, PGFLUX, PLES3L, PLEL3L,      &
                                        PEVAP, PLWUPSNOW, PUSTAR 
!
LOGICAL, DIMENSION(:), INTENT(OUT)  :: OSFCMELT
!
!
!*      0.2    declarations of local variables
!
REAL, DIMENSION(SIZE(PSNOWDZ))      :: ZEVAPC, ZLE, ZSNOWTEMP, ZSMSNOW, ZGFLUX,  &
                                        ZDELTAT, ZSNOWTO3 
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------
!
! 0. Initialize:
! --------------
!
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWCROFLUX',0,ZHOOK_HANDLE)
ZSNOWTEMP(:)  = PSNOWTEMP(:)
ZLE(:)        = 0.0
ZSMSNOW(:)    = 0.0
ZGFLUX(:)     = 0.0
!
OSFCMELT(:)   = .FALSE.
!
ZSNOWTO3(:)   = PSNOWTEMPO1(:) ** 3  ! to save some CPU time, store this
!
! 1. Flux calculations when melt not occuring at surface (W/m2):
! --------------------------------------------------------------
!
!
ZDELTAT(:)   = PSNOWTEMP(:) - PSNOWTEMPO1(:)   ! surface T time change:
!
PLWUPSNOW(:) = PEMIST(:) * XSTEFAN * ZSNOWTO3(:)*( PSNOWTEMPO1(:) + 4.* ZDELTAT(:) )
!
PRN(:)       = (1. - PALBT(:)) * PSW_RAD(:) + PEMIST(:) * PLW_RAD(:) - PLWUPSNOW(:)
!
PH(:)        = PRSRA(:) * XCPD * (PSNOWTEMP(:)/PEXNS(:) - PTA(:)/PEXNA(:))
!
ZEVAPC(:)    = PRSRA(:) * ( (PQSAT(:) - PQA(:)) + PDQSAT(:)*ZDELTAT(:) )
!
PLES3L(:)    = PSFCFRZ(:)     * XLSTT * ZEVAPC(:)
!
PLEL3L(:)    = (1.-PSFCFRZ(:))* XLVTT * ZEVAPC(:)
!
ZLE(:)       = PLES3L(:) + PLEL3L(:)
!
PGFLUX(:)    = PRN(:) - PH(:) - ZLE(:) + PHPSNOW(:)
!
!
! 2. Initial melt adjustment
! --------------------------
! If energy avalabile to melt snow, then recalculate fluxes
! at the freezing point and add residual heat to layer
! average heat.
!
! A) If temperature change is > 0 and passes freezing point this timestep,
!    then recalculate fluxes at freezing point and excess energy
!    will be used outside of this routine to change snow heat content:
!
!write (*,*) 'attention test LFLUX traitement XTT supprime!'
WHERE (PSNOWTEMP > XTT .AND. PSNOWTEMPO1 < XTT)
!
   OSFCMELT(:)= .TRUE.
!
   ZDELTAT(:) = XTT - PSNOWTEMPO1(:)
!
   PLWUPSNOW(:) = XSTEFAN * ZSNOWTO3(:)*( PSNOWTEMPO1(:) + 4.* ZDELTAT(:) )    
!
   PRN(:)       = (1. - PALBT(:)) * PSW_RAD(:) + PEMIST(:) * PLW_RAD(:) - PLWUPSNOW(:)  
!
   PH(:)        = PRSRA(:) * XCPD * (XTT/PEXNS(:) - PTA(:)/PEXNA(:))
!
   ZEVAPC(:)    = PRSRA(:) * ( (PQSAT(:) - PQA(:)) + PDQSAT(:)*ZDELTAT(:) )
!
   PLES3L(:)    = PSFCFRZ(:)     * XLSTT * ZEVAPC(:)
!
   PLEL3L(:)    = (1.-PSFCFRZ(:))* XLVTT * ZEVAPC(:)
!
   ZLE(:)       = PLES3L(:) + PLEL3L(:)
!
   ZGFLUX(:)    = PRN(:) - PH(:) - ZLE(:) + PHPSNOW(:)
!
   ZSMSNOW(:)   = PGFLUX(:) - ZGFLUX(:)
!
   PGFLUX(:)    = ZGFLUX(:)
!
! This will be used to change heat content of snow:
!
   ZSNOWTEMP(:) = PSNOWTEMP(:) - ZSMSNOW(:)*PTSTEP*PCT(:)
!
END WHERE
!
! pour verifs 
!IF (PSNOWTEMP(1) > XTT .AND. PSNOWTEMPO1(1) < XTT) THEN 
!        write(*,*)'cas devient XTT', ZSMSNOW(1)
!ENDIF        

! 3. Ongoing melt adjustment: explicit solution
! ---------------------------------------------
!    If temperature change is 0 and at freezing point this timestep,
!    then recalculate fluxes and surface temperature *explicitly*
!    as this is *exact* for snow at freezing point (Brun, Martin)
!
WHERE(PSNOWTEMP(:) > XTT .AND. PSNOWTEMPO1(:) == XTT)
!
   OSFCMELT(:)  = .TRUE.
!
   PLWUPSNOW(:) = XSTEFAN * (XTT ** 4)    
!
   PRN(:)       = (1. - PALBT(:)) * PSW_RAD(:) + PEMIST(:) * PLW_RAD(:) - PLWUPSNOW(:)  
!
   PH(:)        = PRSRA(:) * XCPD * (XTT/PEXNS(:) - PTA(:)/PEXNA(:))
!
   ZEVAPC(:)    = PRSRA(:) * (PQSAT(:) - PQA(:))
!
   PLES3L(:)    = PSFCFRZ(:)     * XLSTT * ZEVAPC(:)
!
   PLEL3L(:)    = (1.-PSFCFRZ(:))* XLVTT * ZEVAPC(:)
!
   ZLE(:)       = PLES3L(:) + PLEL3L(:)
!
   PGFLUX(:)    = PRN(:) - PH(:) - ZLE(:) + PHPSNOW(:)
!
   ZSNOWTEMP(:) = XTT + PTSTEP*PCT(:)*(PGFLUX(:) + PRADSINK(:) - PSNOWFLUX(:))
!
END WHERE
! pour verifs 
!IF (PSNOWTEMP(1) > XTT .AND. PSNOWTEMPO1(1) == XTT) THEN 
!        write(*,*)'cas reste XTT', ZSMSNOW(1)
!ENDIF        
!
! 4. Update surface temperature:
! ------------------------------
!
PSNOWTEMP(:) = ZSNOWTEMP(:)
!
! 5. Final evaporative flux (kg/m2/s)
!
PEVAP(:)     = ZEVAPC(:)
 !write(*,*) 'Flux surface:',PGFLUX(1),PRN(1),PH(1), ZLE(1), PHPSNOW(1)
!
! 5. Friction velocity
! --------------------
!
PUSTAR(:) = SQRT( PCD(:) * PVMOD(:) * PVMOD_IC(:)) 
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWCROFLUX',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE SNOWCROFLUX
!####################################################################
!####################################################################
!####################################################################
      SUBROUTINE SNOWCROEVAPN(PPSN3L,PLES3L,PLEL3L,PTSTEP,PSNOWTEMP, &
                              PSNOWRHO,PSNOWDZ,PSNOWLIQ,PEVAPCOR,    &
                              PSNOWHMASS ) 
!
!
!!    PURPOSE
!!    -------
!     Remove mass from uppermost snow layer in response to
!     evaporation (liquid) and sublimation.
!
!
USE MODD_CSTS,     ONLY : XLVTT, XRHOLW, XLSTT, XLMTT, XCI, XTT
USE MODD_SNOW_PAR, ONLY : XRHOSMIN_ES
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
REAL, INTENT(IN)                    :: PTSTEP
!
REAL, DIMENSION(:), INTENT(IN)      :: PPSN3L, PSNOWTEMP
!
REAL, DIMENSION(:), INTENT(IN)      :: PLES3L, PLEL3L   ! (W/m2)
!
REAL, DIMENSION(:), INTENT(INOUT)   :: PSNOWRHO, PSNOWDZ, PSNOWLIQ, PSNOWHMASS, &
                                        PEVAPCOR 
!
!*      0.2    declarations of local variables
!
REAL, DIMENSION(SIZE(PLES3L))       :: ZSNOWEVAPS, ZSNOWEVAP, ZSNOWEVAPX,          &
                                        ZSNOWDZ, ZEVAPCOR 
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!                                      ZEVAPCOR = for vanishingy thin snow cover,
!                                                 allow any excess evaporation
!                                                 to be extracted from the soil
!                                                 to maintain an accurate water
!                                                 balance [kg/(m2 s)]
!
!
!-------------------------------------------------------------------------------
!
! 0. Initialize:
! --------------
!
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWCROEVAPN',0,ZHOOK_HANDLE)
ZEVAPCOR(:)    = 0.0
ZSNOWEVAPS(:)  = 0.0
ZSNOWEVAP(:)   = 0.0
ZSNOWEVAPX(:)  = 0.0
ZSNOWDZ(:)     = 0.0
!
!
!
WHERE(PSNOWDZ > 0.0)
!
! 1. Evaporation of snow liquid water
! -----------------------------------
!     Evaporation reduces liq water equivalent content
!     of snow pack either by reducing the snow density
!     (evaporation) or the layer thickness (sublimation).
!     Condensation does the reverse.
!
!     Multiply evaporation components by snow fraction
!     to be consistent with fluxes from the snow covered
!     fraction of grid box
!
! Evaporation:
! Reduce density and liquid water content:
!
! modifs_EB pour conservation energie
!  ZSNOWEVAP(:)   = PPSN3L(:)*PLEL3L(:)*PTSTEP/(XLVTT*XRHOLW)
!  ZSNOWEVAP(:)   = PLEL3L(:)*PTSTEP/(XLVTT*XRHOLW)
!  ZSNOWEVAPX(:)  = MIN(ZSNOWEVAP(:),PSNOWLIQ(:))
!
!
!  PSNOWRHO(:)    = PSNOWRHO(:) - ZSNOWEVAPX(:)*XRHOLW/PSNOWDZ(:)
!  PSNOWLIQ(:)    = PSNOWLIQ(:) - ZSNOWEVAPX(:)
!
!
! Budget check: If density drops below minimum, then extract the
! corresponding water mass from soil (for vanishingly thin snow covers):
!
!  ZEVAPCOR(:)    = MAX(0.0,XRHOSMIN_ES-PSNOWRHO(:))*PSNOWDZ(:)/PTSTEP
!  PSNOWRHO(:)    = MAX(XRHOSMIN_ES,PSNOWRHO(:))
!
!
! Budget check: as last traces of liquid in snow evaporates, it is possible
! evaporation could exceed liquid present in snow. If this is the case,
! remove residual mass from solid snow in order to maintain high
! accuracy water balance:
!
!  ZSNOWEVAPX(:)  = MAX(0.0, ZSNOWEVAP(:) - ZSNOWEVAPX(:))
!  ZSNOWDZ(:)     = PSNOWDZ(:) - ZSNOWEVAPX(:)*XRHOLW/PSNOWRHO(:)
!  PSNOWDZ(:)     = MAX(0.0, ZSNOWDZ(:))
!  ZEVAPCOR(:)    = ZEVAPCOR(:) + MAX(0.0,-ZSNOWDZ(:))*PSNOWRHO(:)/PTSTEP
!
!modifs_EB pour cas ou une partie evaporation se fait par sublimation
!s'il manque de l'eau liquide
!  PSNOWHMASS(:)  = PSNOWHMASS(:) -ZSNOWEVAPX(:)*XRHOLW *     &
!                   ( XCI*(PSNOWTEMP(:)-XTT)- XLMTT)
!
!! 2. Sublimation of snow ice
! ---------------------------
! Reduce layer thickness and total snow depth
! if sublimation: add to correction term if potential
! sublimation exceeds available snow cover.
!
! modifs_EB pour conservation energie
!  ZSNOWEVAPS(:)  = PPSN3L(:)*PLES3L(:)*PTSTEP/(XLSTT*PSNOWRHO(:))
   ZSNOWEVAPS(:)  = PLES3L(:)*PTSTEP/(XLSTT*PSNOWRHO(:))
   ZSNOWDZ(:)     = PSNOWDZ(:) - ZSNOWEVAPS(:)
   PSNOWDZ(:)     = MAX(0.0, ZSNOWDZ(:))
   ZEVAPCOR(:)    = ZEVAPCOR(:) + MAX(0.0,-ZSNOWDZ(:))*PSNOWRHO(:)/PTSTEP
!
! Total heat content change due to snowfall and sublimation (added here):
! (for budget calculations):
!
! modifs_EB pour conservation energie
!  PSNOWHMASS(:)  = PSNOWHMASS(:) - PPSN3L(:)*PLES3L(:)*(PTSTEP/XLSTT)*     &
!                   ( XCI*(PSNOWTEMP(:)-XTT)- XLMTT)
   PSNOWHMASS(:)  = PSNOWHMASS(:) - PLES3L(:)*(PTSTEP/XLSTT)*     &
                     ( XCI*(PSNOWTEMP(:)-XTT)- XLMTT) 
END WHERE
!
! 3. Update evaporation correction term:
! --------------------------------------
!
PEVAPCOR(:) = PEVAPCOR(:) + ZEVAPCOR(:)
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWCROEVAPN',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE SNOWCROEVAPN
!####################################################################
!####################################################################
!####################################################################
SUBROUTINE SNOWCROGONE(PTSTEP,PPSN3L,PLEL3L,PLES3L,PSNOWRHO,         &
                  PSNOWHEAT,PRADSINK_2D,PEVAPCOR,PTHRUFAL,PGRNDFLUX,    &
                  PGFLUXSNOW,PSNOWDZ,PSNOWLIQ,PSNOWTEMP,PRADXS,PSCAP,   &
                  PRR,INLVLS_USE,LAYER_USE) 
!
!
!
!!    PURPOSE
!!    -------
!     Account for the case when the last trace of snow melts
!     during a time step: ensure mass and heat balance of
!     snow AND underlying surface.
!
!
USE MODD_CSTS,ONLY : XTT, XLSTT, XLVTT
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
REAL, INTENT(IN)                    :: PTSTEP
!
! modifs_EB  pour prendre en compte la pluie dans l'ecoulement en cas de fonte
 REAL, DIMENSION(:), INTENT(IN)      :: PPSN3L, PLEL3L, PLES3L, PGFLUXSNOW,PRR
! modifs_EB pour calcul energie en fonction de tempe 
REAL, DIMENSION(:,:), INTENT(INOUT)    :: PSCAP 
! modifs_EB layers car on passe desormais en argument le champ 2D complet
REAL, DIMENSION(:,:), INTENT(IN)    :: PRADSINK_2D
!
REAL, DIMENSION(:,:), INTENT(IN)    :: PSNOWRHO, PSNOWHEAT
!
REAL, DIMENSION(:), INTENT(INOUT)   :: PGRNDFLUX, PRADXS
!
REAL, DIMENSION(:,:), INTENT(INOUT) :: PSNOWDZ, PSNOWLIQ, PSNOWTEMP
!
REAL, DIMENSION(:), INTENT(OUT)     :: PTHRUFAL   ! melt water [kg/(m2 s)]
!
REAL, DIMENSION(:), INTENT(OUT)     :: PEVAPCOR   ! [kg/(m2 s)]
!                                      PEVAPCOR = for vanishingy thin snow cover,
!                                                 allow any excess evaporation
!                                                 to be extracted from the soil
!                                                 to maintain an accurate water
!                                                 balance.
!
! modifs_EB layers
INTEGER, DIMENSION(:), INTENT(INOUT)      :: INLVLS_USE
LOGICAL, DIMENSION(:,:), INTENT(INOUT)    :: LAYER_USE
!*      0.2    declarations of local variables
!
! modifs_EB layers
REAL, DIMENSION(SIZE(PLES3L))       :: PRADSINK
!
INTEGER                             :: JJ
!
INTEGER                             :: INLVLS
!
! modifs_EB pour que SNOWGONE_DELTA soit un entier et eviter erreurs arrondies
REAL, DIMENSION(SIZE(PLES3L))       :: ZSNOWHEATC
INTEGER, DIMENSION(SIZE(PLES3L))       :: ISNOWGONE_DELTA
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------
!
! 0. Initialize:
! --------------
!
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWCROGONE',0,ZHOOK_HANDLE)
PEVAPCOR(:)           = 0.0
PTHRUFAL(:)           = 0.0
INLVLS                = SIZE(PSNOWDZ(:,:),2)
ZSNOWHEATC(:)         = 0.
!modifs_EB layer pour determiner pradsink qui etait passe avant en argument
DO JJ=1, SIZE(PRADSINK)
PRADSINK(JJ) = PRADSINK_2D(JJ,INLVLS_USE(JJ)) 
END DO
DO JJ=1,INLVLS
!modifs_EB layer + test dz(:,1) pour cas LGONE
  WHERE (JJ<=INLVLS_USE(:))
  ZSNOWHEATC(:) = ZSNOWHEATC(:) + PSNOWHEAT(:,JJ) ! total heat content (J m-2) 
  ENDWHERE
END DO
ISNOWGONE_DELTA(:)    = 1
!
! 1. Simple test to see if snow vanishes:
! ---------------------------------------
! If so, set thicknesses (and therefore mass and heat) and liquid content
! to zero, and adjust fluxes of water, evaporation and heat into underlying
! surface.
!
!write(*,*) 'dans LGONE PGFLUXSNOW,PRADSINK,ZSNOWHEATC :', &
!            PGFLUXSNOW(1),PRADSINK(1),ZSNOWHEATC(1)
! WHERE(PGFLUXSNOW(:) + PRADSINK(:) >= (-ZSNOWHEATC(:)/PTSTEP) )
!write(*,*)' attention 3 modifs LGONE : flux sol,sublim et division par RHO!'
! prise en compte de la quantite de chaleur pour fondre  masse
! due a eventuel sublimation 
 ZSNOWHEATC(:) = ZSNOWHEATC(:)+MAX(0.,PLES3L(:)*PTSTEP/XLSTT)* &
                  XLMTT 
!write(*,*) 'ZSNOWHEATC(1), ...=',ZSNOWHEATC(1),PLES3L(:)*PTSTEP/XLSTT*XLMTT
WHERE(PGFLUXSNOW(:) + PRADSINK(:) - PGRNDFLUX(:)  >= (-ZSNOWHEATC(:)/PTSTEP) )
   PGRNDFLUX(:)       = PGFLUXSNOW(:) + (ZSNOWHEATC(:)/PTSTEP)
!   PEVAPCOR(:)        = PPSN3L(:)*((PLEL3L(:)/XLVTT) + (PLES3L(:)/(XLSTT*PSNOWRHO(:,1))))
! modifs_EB pour conservation masse pour les cas de sublimation congelation
! cas liquides traites ci-dessous et energie deja prise en compte dans LEBUD
!  PEVAPCOR(:)        = PPSN3L(:)*((PLEL3L(:)/XLVTT) + (PLES3L(:)/XLSTT))
   PEVAPCOR(:)        = PLES3L(:)/XLSTT
   PRADXS(:)          = 0.0
   ISNOWGONE_DELTA(:) = 0          ! FLAG...if=0 then snow vanishes, else=1
END WHERE
!if (ISNOWGONE_DELTA(1) == 0) write(*,*) 'Manto disparaît dans LGONE'
!
PTHRUFAL(:) = 0.
DO JJ=1,INLVLS
  WHERE(ISNOWGONE_DELTA(:) == 0 .AND.JJ<=INLVLS_USE(:)  )
! modifs_EB Layer ci-dessus         
    PTHRUFAL(:) = PTHRUFAL(:) + PSNOWRHO(:,JJ)*PSNOWDZ(:,JJ)/PTSTEP
  END WHERE
END DO
! ajout EB pour prise en compte de la pluie et condensation/evaporation
! dans PTHRUFAL des ce stade si le manto disparait car ce n'est plus fait
! dans LREFRZ et LEVAPN
WHERE(ISNOWGONE_DELTA(:) == 0)
        PTHRUFAL(:)= PTHRUFAL(:) + PRR(:)-PLEL3L(:)/XLVTT
END WHERE
IF(PTHRUFAL(1)<0.0) write(*,*) 'attention PTHRUFAL<0 dans LGONE:',PTHRUFAL(1)
!
!
! 2. Final update of snow state
! -----------------------------
! (either still present or not):
!
DO JJ=1,INLVLS
!modifs_EB layer
  WHERE (JJ<=INLVLS_USE(:))
   PSNOWDZ(:,JJ)   =      PSNOWDZ(:,JJ)  *ISNOWGONE_DELTA(:)
   PSNOWLIQ(:,JJ)  =      PSNOWLIQ(:,JJ) *ISNOWGONE_DELTA(:)
   PSNOWTEMP(:,JJ) = (1-ISNOWGONE_DELTA(:))*XTT +   &
                    PSNOWTEMP(:,JJ)*ISNOWGONE_DELTA(:) 
   ENDWHERE
ENDDO
! modifs_EB pour mise à jour LAYER_USE et INLVLS_USE
WHERE(ISNOWGONE_DELTA(:) == 0)
      INLVLS_USE(:)=0
ENDWHERE   
DO JJ=1, SIZE(PTHRUFAL)
    IF (ISNOWGONE_DELTA(JJ) == 0) LAYER_USE(JJ,1:INLVLS)=.FALSE.
ENDDO
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWCROGONE',1,ZHOOK_HANDLE)
!
!
END SUBROUTINE SNOWCROGONE
!####################################################################
!####################################################################
!####################################################################
        SUBROUTINE SNOWCROEVAPGONE(PSNOWHEAT,PSNOWDZ,PSNOWRHO,PSNOWTEMP,PSNOWLIQ,&
                   PSNOWGRAN1,PSNOWGRAN2,PSNOWHIST,PSNOWAGE,  &
                          INLVLS_USE, LAYER_USE) 
!
!!    PURPOSE
!!    -------
!
!     If all snow in uppermost layer evaporates/sublimates, re-distribute
!     grid (below assumes very thin snowpacks so layer-thicknesses are
!     constant).
!
!
USE MODD_CSTS,     ONLY : XTT, XRHOLW, XLMTT
USE MODD_SNOW_PAR, ONLY : XRHOSMIN_ES, XSNOWDMIN, XRHOSMAX_ES
USE MODE_SNOW3L
USE MODD_SNOW_METAMO
!ajout EB pour gestion de l'age des couches de neige
USE MODD_TYPE_DATE_SURF
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
REAL, DIMENSION(:,:), INTENT(INOUT)   :: PSNOWRHO   ! snow density profile                (kg/m3)
REAL, DIMENSION(:,:), INTENT(INOUT)   :: PSNOWDZ    ! snow layer thickness profile        (m)
REAL, DIMENSION(:,:), INTENT(INOUT)   :: PSNOWHEAT  ! snow heat content/enthalpy          (J/m2)
REAL, DIMENSION(:,:), INTENT(INOUT)   :: PSNOWGRAN1 ! snow grain parameter 1              (-)
REAL, DIMENSION(:,:), INTENT(INOUT)   :: PSNOWGRAN2 ! snow grain parameter 2              (-)
REAL, DIMENSION(:,:), INTENT(INOUT)   :: PSNOWHIST  ! snow grain historical variable      (-)
REAL, DIMENSION(:,:), INTENT(INOUT) :: PSNOWAGE  ! Snow grain age
! modifs_EB ci-dessous pour remplacer PSNOWHEAT initial par tempe, LIQ final
! si OK il faudra supprimer PSNOWHEAT des arguments de la routine
REAL, DIMENSION(:,:), INTENT(INOUT)     :: PSNOWTEMP  ! snow temperature profile            (K)
REAL, DIMENSION(:,:), INTENT(INOUT)     :: PSNOWLIQ   ! snow liquid water profile           (m)
! modifs_EB layers
INTEGER, DIMENSION(:), INTENT(IN)      :: INLVLS_USE
LOGICAL, DIMENSION(:,:), INTENT(IN)    :: LAYER_USE
!
!*      0.2    declarations of local variables
!
INTEGER                               :: JJ,JJ1          ! loop control
INTEGER                               :: JNLVLS
!
REAL, DIMENSION(SIZE(PSNOWDZ,1))      :: ZSNOWHEAT_1D ! total heat content                (J/m2)
REAL, DIMENSION(SIZE(PSNOWDZ,1))      :: ZSNOWRHO_1D  ! total snowpack average density    (kg/m3)
REAL, DIMENSION(SIZE(PSNOWDZ,1))      :: ZSNOW        ! total snow depth                  (m)
REAL, DIMENSION(SIZE(PSNOWDZ,1))      :: ZSCAP        ! Snow layer heat capacity          (J/K/m3)
REAL, DIMENSION(SIZE(PSNOWDZ,1))      :: ZNDENT       ! Number of dendritic layers        (-)
REAL, DIMENSION(SIZE(PSNOWDZ,1))      :: ZNVIEU       ! Number of non dendritic layers    (-)
! ajout EB
REAL, DIMENSION(SIZE(PSNOWDZ,1))      :: ZSNOWAGE_1D  ! total snowpack average 
!age (days)
REAL, DIMENSION(SIZE(PSNOWRHO,1),SIZE(PSNOWRHO,2)) ::ZSNOWGRAN1N,   &
                                 ZSNOWGRAN2N,ZSNOWHISTN, ZCAP_PROV 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!
!-------------------------------------------------------------------------------
!
! Initialize:
!
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWCROEVAPGONE',0,ZHOOK_HANDLE)
JNLVLS          = SIZE(PSNOWDZ,2)
ZSNOWHEAT_1D(:) = 0.0; ZSNOWRHO_1D(:) = 0.0; ZSNOW(:) = 0.0; ZSCAP(:) = 0.0
!
! First, determine where uppermost snow layer has completely
! evaporated/sublimated (as it becomes thin):
!
ZSNOWHEAT_1D(:) = 0.
ZSNOW(:)        = 0.
ZSNOWRHO_1D(:)  = 0.
ZNDENT(:)       = 0.
ZNVIEU(:)       = 0.  
ZSNOWAGE_1D(:)  = 0.
! modifs_EB pour tenir compte des changements d'energie depuis debut          
! il faudrait 1 appel (JJ1,JJ) mais LSCAP ne marche pas en 1D ????
          ZSCAP_PROV(:,:)     = SNOW3LSCAP(PSNOWRHO(:,:))
DO JJ1=1,size(PSNOWRHO,1)
        IF(PSNOWDZ(JJ1,1) == 0.0)THEN   
          DO JJ=2,INLVLS_USE(JJ1)
! modifs_EB pour tenir compte des changements d'energie depuis debut          
!             ZSNOWHEAT_1D(JJ1) = ZSNOWHEAT_1D(JJ1) + PSNOWHEAT(JJ1,JJ)
              ZSNOWHEAT_1D(JJ1) = ZSNOWHEAT_1D(JJ1) +  &
                   PSNOWDZ(JJ1,JJ)*( ZSCAP_PROV(JJ1,JJ)*(ZSNOWTEMP(JJ1,JJ)-XTT) &
                 - XLMTT*PSNOWRHO(JJ1,JJ) ) + XLMTT*XRHOLW*PSNOWLIQ(JJ1,JJ) 
              ZSNOW       (JJ1) = ZSNOW       (JJ1) + PSNOWDZ  (JJ1,JJ)
              ZSNOWRHO_1D (JJ1) = ZSNOWRHO_1D (JJ1) + &
                           PSNOWDZ  (JJ1,JJ)*PSNOWRHO(JJ1,JJ)     
              ZSNOWAGE_1D (JJ1) = ZSNOWAGE_1D (JJ1) + &
                           PSNOWDZ  (JJ1,JJ)*PSNOWRHO(JJ1,JJ)*PSNOWAGE(JJ1,JJ)   

              IF(PSNOWGRAN1(JJ1,JJ)<-XEPSI)THEN   ! Dendritic snow
                ZNDENT(JJ1) = ZNDENT(JJ1)+ 1.0
              ELSE                                 ! Non dendritic snow
                ZNVIEU(JJ1) = ZNVIEU(JJ1)+1.0
              ENDIF

         ENDDO
!write(*,*) 'fonte surf/redistribution ',JJ1, (PSNOWDZ(JJ1,JJ),JJ=1,INLVLS_USE(JJ1))         
       ENDIF
END DO
ZSNOWRHO_1D (:) = ZSNOWRHO_1D (:) / MAX(XSNOWDMIN,ZSNOW(:))
!modifs_EB
ZSNOWAGE_1D (:)= ZSNOWAGE_1D (:)/ MAX(XSNOWDMIN,ZSNOW(:)*ZSNOWRHO_1D (:))
ZSNOWRHO_1D (:) = MAX(XRHOSMIN_ES,MIN(XRHOSMAX_ES,ZSNOWRHO_1D(:)))
!
! Where uppermost snow layer has vanished, redistribute vertical
! snow mass and heat profiles (and associated quantities):
!
!ajout EB: modifs des arguments mais dans ce cas zsnowgran1N, etc ... ne servent
!pas 
CALL SNOW3LAVGRAIN(PSNOWGRAN1, PSNOWGRAN2, PSNOWHIST, &
                 ZSNOWGRAN1N, ZSNOWGRAN2N, ZSNOWHISTN,ZNDENT, ZNVIEU)         
!
DO JJ=1,JNLVLS
! modifs_EB Layer  
   WHERE(ZSNOW(:) /= 0.0.AND.JJ<=INLVLS_USE(:))
      PSNOWDZ(:,JJ)   = ZSNOW(:)/INLVLS_USE(:)
      PSNOWHEAT(:,JJ) = ZSNOWHEAT_1D(:)/INLVLS_USE(:)
      PSNOWRHO(:,JJ)  = ZSNOWRHO_1D(:)
!
      ZSCAP(:)        = SNOW3LSCAP(PSNOWRHO(:,JJ))
      PSNOWTEMP(:,JJ) = XTT + ( ((PSNOWHEAT(:,JJ)/PSNOWDZ(:,JJ))        &
                         + XLMTT*PSNOWRHO(:,JJ))/ZSCAP(:) ) 
      PSNOWLIQ(:,JJ)  = MAX(0.0,PSNOWTEMP(:,JJ)-XTT)*ZSCAP(:)*       &
                         PSNOWDZ(:,JJ)/(XLMTT*XRHOLW) 
      PSNOWTEMP(:,JJ) = MIN(XTT,PSNOWTEMP(:,JJ))
   END WHERE
ENDDO
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWCROEVAPGONE',1,ZHOOK_HANDLE)

!
END SUBROUTINE SNOWCROEVAPGONE
!
!
!

!####################################################################
!####################################################################
!####################################################################

SUBROUTINE SNOWNLFALL_UPGRID(TPTIME, OGLACIER,                 &
            PTSTEP,PSR,PTA,PVMOD,                               &
            PSNOW,PSNOWRHO,PSNOWDZ,PSNOWHEAT,PSNOWHMASS,PSNOWALB,PPERMSNOWFRAC, &
            PSNOWGRAN1,PSNOWGRAN2,PSNOWHIST, PSNOWAGE, GSNOWFALL,PSNOWDZN, &
            PSNOWRHOF,PSNOWDZF,PSNOWGRAN1F,PSNOWGRAN2F,PSNOWHISTF,PSNOWAGEF, &
            OMODIF_MAILLAGE,INLVLS_USE,LAYER_USE) 
!
!!    PURPOSE
!!    -------

!
! modifs EB pour que cette routine calcule en même temps le nouveau maillage
!vertical (equivalent LFALL + LGRID de ISBA-ES)
!
USE MODD_CSTS,     ONLY : XLMTT, XTT, XCI
USE MODD_SNOW_PAR, ONLY : XRHOSMIN_ES, XSNOWDMIN, XANSMAX,XAGLAMAX,XSNOWCRITD
USE MODD_SNOW_METAMO
!
USE MODE_SNOW3L
!ajout EB pour gestion de l'age des couches de neige
USE MODD_TYPE_DATE_SURF,  ONLY: DATE_TIME
USE MODD_SURF_ATM_GRID_n, ONLY: XLAT,XLON
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
TYPE(DATE_TIME), INTENT(IN)       :: TPTIME      ! current date and time
LOGICAL, INTENT(IN)               :: OGLACIER   ! True = Over permanent snow and ice, 
!                                                   initialise WGI=WSAT,
!                                                   Hsnow>=10m and allow 0.8<SNOALB<0.85
                                                ! False = No specific treatment
!
REAL, INTENT(IN)                    :: PTSTEP
!
REAL, DIMENSION(:), INTENT(IN)      :: PSR, PTA, PVMOD, PPERMSNOWFRAC
!
REAL, DIMENSION(:), INTENT(INOUT)   :: PSNOW, PSNOWALB
! mofifs EB INOUT ==> IN
REAL, DIMENSION(:,:), INTENT(IN) :: PSNOWRHO, PSNOWDZ, PSNOWHEAT
!
REAL, DIMENSION(:), INTENT(OUT)     :: PSNOWHMASS
!
! mofifs EB INOUT ==> OUT
REAL, DIMENSION(:,:), INTENT(IN) :: PSNOWGRAN1, PSNOWGRAN2, PSNOWHIST
REAL, DIMENSION(:,:), INTENT(IN) :: PSNOWAGE  ! Snow grain age
!
LOGICAL, DIMENSION(:), INTENT(INOUT):: GSNOWFALL   
!
! ajout EB 
REAL, DIMENSION(:), INTENT(OUT) :: PSNOWRHOF, PSNOWDZF 
REAL, DIMENSION(:), INTENT(OUT) :: PSNOWGRAN1F, PSNOWGRAN2F, PSNOWHISTF 
REAL, DIMENSION(:), INTENT(OUT) :: PSNOWAGEF  ! Fresh Snow grain age
REAL, DIMENSION(:,:), INTENT(OUT)     :: PSNOWDZN
! modifs EB Layer
INTEGER, DIMENSION(:), INTENT(INOUT)     :: INLVLS_USE
LOGICAL, DIMENSION(:,:), INTENT(INOUT)     :: LAYER_USE


!*      0.2    declarations of local variables
!
INTEGER JJ
!
INTEGER                             :: INLVLSMIN,INLVLSMAX
LOGICAL, DIMENSION(SIZE(PTA))       :: OAGREG_SURF,OAGREG_BASE,OMODIF_MAILLAGE 
!
REAL, DIMENSION(SIZE(PTA))          :: ZSNOWFALL,         &
                                        ZSNOW, ZSNOWTEMP,           &
                                        ZSNOWFALL_DELTA, ZSCAP,ZANSMAX,     &
                                        ZSDEN, ZSPHE, ZDIAMD,ZDIAMV,&
                                        ZDIAMN,ZSPHERD,ZSPHERV,     &
                                        ZSPHERN,ZDENT 
!
! ISBA-ES CROCUS (Pahaut 1976): snowfall density coefficients:
!
REAL, PARAMETER                      :: ZSNOWFALL_A_SN = 109.0  ! kg/m3
REAL, PARAMETER                      :: ZSNOWFALL_B_SN =   6.0  ! kg/(m3 K)
REAL, PARAMETER                      :: ZSNOWFALL_C_SN =  26.0  ! kg/(m7/2 s1/2)

! ajout EB tableau qui décrit le maillage optimal 
REAL, DIMENSION(SIZE(PSNOWRHO,1),SIZE(PSNOWRHO,2)) ::ZDZOPT 

REAL        :: ZPENALTY, ZDIFTYPE_INF,ZDIFTYPE_SUP,ZCRITSIZE, &
                     ZCRITSIZE_INF, ZCRITSIZE_SUP 
!        
INTEGER JJ1,JJ2,JJ3, JJ_A_AGREG_SUP, JJ_A_AGREG_INF,JJ_A_DEDOUB
!ajout EB pour gestion de l'age des couches de neige
REAL        :: ZAGE_NOW
REAL(KIND=JPRB) :: ZHOOK_HANDLE
! --------------------------------------
!
!
!
! Heat content of newly fallen snow (J/m2):
! NOTE for now we assume the snowfall has
! the temperature of the snow surface upon reaching the snow.
! This is done as opposed to using the air temperature since
! this flux is quite small and has little to no impact
! on the time scales of interest. If we use the above assumption
! then, then the snowfall advective heat flux is zero.
!
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWNLFALL_UPGRID',0,ZHOOK_HANDLE)
INLVLSMAX      = SIZE (PSNOWRHO(:,:),2)
INLVLSMIN      = 3 
ZSNOWTEMP(:)   = XTT
GSNOWFALL(:)   =.FALSE. 
PSNOWHMASS(:)  = 0.0 
PSNOWRHOF(:)   = 0.0 
PSNOWDZF(:)    = 0.0 
PSNOWGRAN1F(:) = 0.0 
PSNOWGRAN2F(:) = 0.0      
PSNOWHISTF(:)  = 0.0
PSNOWDZN(:,:)  = PSNOWDZ(:,:)
OAGREG_SURF(:)=.FALSE.
OAGREG_BASE(:)=.FALSE.
OMODIF_MAILLAGE(:)=.FALSE.
!
DO JJ1=1, SIZE(PSNOW(:))
   ZDZOPT(JJ1,1) = MIN(0.01,PSNOW(JJ1)/MAX(INLVLSMIN,INLVLS_USE(JJ1))) 
   ZDZOPT(JJ1,2) = MIN(0.0125,PSNOW(JJ1)/MAX(INLVLSMIN,INLVLS_USE(JJ1))) 
   ZDZOPT(JJ1,3) = MIN(0.015,PSNOW(JJ1)/MAX(INLVLSMIN,INLVLS_USE(JJ1))) 
   IF (INLVLS_USE(JJ1)>3)  ZDZOPT(JJ1,3) = MIN(0.03,PSNOW(JJ1)/INLVLS_USE(JJ1))
   IF (INLVLS_USE(JJ1)>4)  ZDZOPT(JJ1,4) = MIN(0.04,PSNOW(JJ1)/INLVLS_USE(JJ1))
   IF (INLVLS_USE(JJ1)>5)  ZDZOPT(JJ1,5) = MIN(0.05,PSNOW(JJ1)/INLVLS_USE(JJ1))
!  IF (INLVLS_USE(JJ1)>0) ZDZOPT(JJ1,INLVLS_USE(JJ1))=   &
!            MIN(0.05*PSNOW(JJ1),PSNOW(JJ1)/MAX(INLVLSMIN,INLVLS_USE(JJ1))) 
   IF (INLVLS_USE(JJ1)>0) ZDZOPT(JJ1,INLVLS_USE(JJ1))=   &
              MIN(0.02,PSNOW(JJ1)/MAX(INLVLSMIN,INLVLS_USE(JJ1)))  
   DO JJ=6,INLVLS_USE(JJ1)-1,1
       ZDZOPT(JJ1,JJ) = MAX(0.07,(PSNOW(JJ1) - SUM(ZDZOPT(JJ1,1:5))-    &
                    ZDZOPT(JJ1,INLVLS_USE(JJ1))) /(INLVLS_USE(JJ1)-6)) 
   END DO
END DO
!write(*,*) 'ZDZOPT:',ZDZOPT(1,1:INLVLS_USE(1))
  CALL GREGODSTRATI(TPTIME%TDATE%YEAR,TPTIME%TDATE%MONTH,TPTIME%TDATE%DAY,   &
                      TPTIME%TIME,ZAGE_NOW) 
DO JJ1=1, SIZE(PSNOW(:))
IF (PSR(JJ1) > UEPSI ) THEN
!IF (TPTIME%TDATE%DAY==26.AND.TPTIME%TIME/3600. >=20.) THEN
!   write(*,*) 'JJ1,LAT/LON',JJ1,XLAT(JJ1), XLON(JJ1)
!ENDIF
! Calcul des caractéristiques de la neige fraîche:
  IF (INLVLS_USE(JJ1)>0) THEN
!IF (TPTIME%TDATE%DAY==26.AND.TPTIME%TIME/3600. >=20.) THEN
!   write(*,*) 'JJ1/ro(jj1,1),',JJ1,PSNOWRHO(JJ1,1)
!ENDIF
    ZSCAP(JJ1)      = XCI*PSNOWRHO(JJ1,1)
    ZSNOWTEMP(JJ1)  = XTT + (PSNOWHEAT(JJ1,1) +                              &
                   XLMTT*PSNOWRHO(JJ1,1)*PSNOWDZ(JJ1,1))/                   &
                   (ZSCAP(JJ1)*MAX(XSNOWDMIN/INLVLS,PSNOWDZ(JJ1,1))) 
  ELSE
    ZSNOWTEMP(JJ1)=PTA(JJ1)
  ENDIF
  ZSNOWTEMP(JJ1)  = MIN(XTT, ZSNOWTEMP(JJ1))
!
  PSNOWHMASS(JJ1) = PSR(JJ1)*(XCI*(ZSNOWTEMP(JJ1)-XTT)-XLMTT)*PTSTEP
  PSNOWRHOF(JJ1)   = MAX(XRHOSMIN_ES, ZSNOWFALL_A_SN + &
                    ZSNOWFALL_B_SN*(PTA(JJ1)-XTT)+ &
                    ZSNOWFALL_C_SN*MIN(PVMOD(JJ1),SQRT(PVMOD(JJ1)))) 
  ZSNOWFALL(JJ1)  = PSR(JJ1)*PTSTEP/PSNOWRHOF(JJ1)    ! snowfall thickness (m)
  PSNOW(JJ1)      = PSNOW(JJ1) + ZSNOWFALL(JJ1)
  PSNOWDZF(JJ1)    = ZSNOWFALL(JJ1)
  PSNOWGRAN1F(JJ1) = MAX(MIN(XNDEN1*PVMOD(JJ1)-XNDEN2,XNDEN3),-XGRAN)
  PSNOWGRAN2F(JJ1) = MIN(MAX(XNSPH1*PVMOD(JJ1)+XNSPH2,XNSPH3),XNSPH4)     
  PSNOWHISTF(JJ1)  = 0.0
  GSNOWFALL(JJ1) =.TRUE. 
  OMODIF_MAILLAGE(JJ1)=.TRUE.
  PSNOWAGEF(JJ1)= ZAGE_NOW
!      
ENDIF
ENDDO
!IF(GSNOWFALL(1))  write(*,*) 'Densite neige fraiche /TA /Vent:', &
!                 PSNOWRHOF(1), PTA(1),PVMOD(1)             
!write(*,*) 'GSNOWFALL:', GSNOWFALL(1),PSNOW(1), PSNOWDZF(1),PSNOWHMASS(1), &
!PSNOWRHOF(1), PSNOWGRAN1F(1), PSNOWGRAN2F(1), PSNOWHISTF(1)


!                   

! 2. Case of new snowfall on a previously snow-free surface:
! ----------------------------------------------------------
!
!  only intialize the albedo:
!  penser a changer 0.000001 par UEPSI
IF(OGLACIER)THEN
   ZANSMAX(:) = XAGLAMAX * PPERMSNOWFRAC(:) + XANSMAX * (1.0-PPERMSNOWFRAC(:))
ELSE
   ZANSMAX(:) = XANSMAX
ENDIF
WHERE(GSNOWFALL(:) .AND. ABS(PSNOW(:)-ZSNOWFALL(:))< 0.000001)
   PSNOWALB(:) = ZANSMAX(:)
END WHERE
!
! calcul du nouveau maillage
! on commence par cas où il neige ou manteau peu epais:  
! on traite en 1D en bouclant sur les points du maillage

DO JJ1=1,SIZE(PSNOW(:))
IF((.NOT.GSNOWFALL(JJ1)).AND.PSNOW(JJ1)>=XSNOWCRITD.AND. &
                       INLVLS_USE(JJ1)>=INLVLSMIN) THEN 
! pas de neige fraiche et manteau epais: on ne modifie pas le maillage precedent
ELSEIF(PSNOW(JJ1)<XSNOWCRITD.OR.PSNOW(JJ1)==ZSNOWFALL(JJ1).OR. &
                              INLVLS_USE(JJ1)<INLVLSMIN  ) THEN 
! cas ou manteau  peu epais avec ou sans neige fraiche ==> couches identiques
! ou cas ou neige fraiche epaisse ou non sur sol nu
  OMODIF_MAILLAGE(JJ1)=.TRUE.
! on fixe les couches identiques au minimum ou nbre inf de cm de neige 
  INLVLS_USE(JJ1)= MAX(INLVLSMIN,MIN(INLVLSMAX,INT(PSNOW(JJ1)*100)))
  PSNOWDZN(JJ1,1:INLVLS_USE(JJ1))=PSNOW(JJ1)/INLVLS_USE(JJ1)
  LAYER_USE(JJ1,1:INLVLS_USE(JJ1))=.TRUE.
  LAYER_USE(JJ1,INLVLS_USE(JJ1)+1:INLVLSMAX)=.FALSE.
!write(*,*) 'manteau peu epais==> toutes les couches  ont meme epaisseur'
!write(*,*) INLVLS_USE(JJ1), PSNOWDZN
ELSE
! cas ou il y a une couche de neige fraiche sur manteau precedent
  OMODIF_MAILLAGE(JJ1)=.TRUE.
!
! on commence par regarder si on ne peut pas se limiter à la surface
   ZDIFTYPE_SUP= SNOW3LDIFTYP(PSNOWGRAN1(JJ1,1),PSNOWGRAN1F(JJ1),&
                        PSNOWGRAN2(JJ1,1),PSNOWGRAN2F(JJ1)) 
!write(*,*) 'diftype_surf', ZDIFTYPE_SUP, PSNOWGRAN1(JJ1,1),&
!                  PSNOWGRAN1F(JJ1), PSNOWGRAN2(JJ1,1),PSNOWGRAN2F(JJ1)     
   IF (ZDIFTYPE_SUP<20.AND.PSNOWDZ(JJ1,1)< ZDZOPT(JJ1,1)) THEN
! on agrege la neige fraiche a la couche surface peu differente et pas trop
! epaisse
       PSNOWDZN(JJ1,1)=PSNOWDZ(JJ1,1)+PSNOWDZF(JJ1)
       DO JJ2=  INLVLS_USE(JJ1), 2,-1
          PSNOWDZN(JJ1, JJ2)=PSNOWDZ(JJ1,JJ2)
       ENDDO
! modifs_EB layer pour le cas ou on peut ajouter une couche de plus
! car neige fraiche differente de couche de surface et on n'est pas au max
   ELSEIF(INLVLS_USE(JJ1)<INLVLSMAX) THEN
       INLVLS_USE(JJ1)=INLVLS_USE(JJ1)+1
       LAYER_USE(JJ1,INLVLS_USE(JJ1))=.TRUE.
       PSNOWDZN(JJ1,1)=PSNOWDZF(JJ1)
       DO JJ2=  INLVLS_USE(JJ1), 2,-1
          PSNOWDZN(JJ1, JJ2)=PSNOWDZ(JJ1,JJ2-1)
       ENDDO
!write (*,*) 'on a ajoute une couche de neige fraiche ==>',INLVLS_USE(JJ1)  
   ELSE
!write( *,*) 'On ajoute couche  neige fraiche et on cherche couches a agreger'
! on cherche la couche a agreger car on a atteint le nbre max de couches        
   JJ_A_AGREG_SUP=1
   JJ_A_AGREG_INF=2
   ZDIFTYPE_INF= SNOW3LDIFTYP(PSNOWGRAN1(JJ1,1),PSNOWGRAN1F(JJ1),&
                        PSNOWGRAN2(JJ1,1),PSNOWGRAN2F(JJ1)) 
   ZCRITSIZE_INF= 25*(PSNOWDZ(JJ1,1)/ZDZOPT(JJ1,1)+ &
                     PSNOWDZ(JJ1,2)/ZDZOPT(JJ1,2)) 
   ZPENALTY=ZDIFTYPE_INF+ZCRITSIZE_INF
   DO JJ2=2, INLVLS_USE(JJ1)-1
   ZDIFTYPE_SUP= SNOW3LDIFTYP(PSNOWGRAN1(JJ1,JJ2-1),PSNOWGRAN1(JJ1, JJ2),&
                        PSNOWGRAN2(JJ1,JJ2-1),PSNOWGRAN2(JJ1, JJ2)) 
   ZDIFTYPE_INF= SNOW3LDIFTYP(PSNOWGRAN1(JJ1,JJ2+1),PSNOWGRAN1(JJ1, JJ2),&
                        PSNOWGRAN2(JJ1,JJ2+1),PSNOWGRAN2(JJ1, JJ2)) 
   ZCRITSIZE_SUP= 25*(PSNOWDZ(JJ1,JJ2)/ZDZOPT(JJ1,JJ2)+ &
                        PSNOWDZ(JJ1,JJ2-1)/ZDZOPT(JJ1,JJ2-1))  
   ZCRITSIZE_INF= 25*(PSNOWDZ(JJ1,JJ2)/ZDZOPT(JJ1,JJ2)+ &
                        PSNOWDZ(JJ1,JJ2+1)/ZDZOPT(JJ1,JJ2+1))  
!write(*,*) 'Grains Sup',JJ2-1,PSNOWGRAN1(JJ1,JJ2-1),PSNOWGRAN2(JJ1, JJ2-1)
!write(*,*) 'Grains Mil',JJ2,PSNOWGRAN1(JJ1,JJ2),PSNOWGRAN2(JJ1, JJ2)
!write(*,*) 'Grains inf',JJ2+1,PSNOWGRAN1(JJ1,JJ2+1),PSNOWGRAN2(JJ1, JJ2+1)
!write(*,*) 'Type/Size',ZDIFTYPE_SUP,ZDIFTYPE_INF,ZCRITSIZE_SUP,ZCRITSIZE_INF   
   IF(ZDIFTYPE_SUP+ZCRITSIZE_SUP < ZPENALTY) THEN
     ZPENALTY=ZDIFTYPE_SUP+ZCRITSIZE_SUP
     JJ_A_AGREG_SUP=JJ2-1
     JJ_A_AGREG_INF=JJ2
   ENDIF
   IF(ZDIFTYPE_INF+ZCRITSIZE_INF < ZPENALTY) THEN
     ZPENALTY=ZDIFTYPE_INF+ZCRITSIZE_INF
     JJ_A_AGREG_SUP=JJ2
     JJ_A_AGREG_INF=JJ2+1
   ENDIF
   ENDDO
   ZDIFTYPE_SUP= SNOW3LDIFTYP(PSNOWGRAN1(JJ1,INLVLS_USE(JJ1)-1),   &
        PSNOWGRAN1(JJ1,INLVLS_USE(JJ1)), PSNOWGRAN2(JJ1,INLVLS_USE(JJ1)-1),  &
        PSNOWGRAN2(JJ1, INLVLS_USE(JJ1))) 
   ZCRITSIZE_SUP=25*(PSNOWDZ(JJ1,INLVLS_USE(JJ1))/ZDZOPT(JJ1,INLVLS_USE(JJ1))+ &
                  PSNOWDZ(JJ1,INLVLS_USE(JJ1)-1)/ZDZOPT(JJ1,INLVLS_USE(JJ1)-1))  
   IF(ZDIFTYPE_SUP+ZCRITSIZE_SUP < ZPENALTY) THEN
      JJ_A_AGREG_SUP=INLVLS_USE(JJ1)-1
      JJ_A_AGREG_INF=INLVLS_USE(JJ1)
   ENDIF
! les 2 couches a agreger sont definies: on les merge puis on decale
   PSNOWDZN(JJ1,JJ_A_AGREG_INF)=PSNOWDZ(JJ1,JJ_A_AGREG_INF) + &
                  PSNOWDZ(JJ1,JJ_A_AGREG_SUP) 
!write( *,*) 'couches',JJ_A_AGREG_INF,'et',JJ_A_AGREG_SUP,' agregees'       
   DO JJ2=  JJ_A_AGREG_SUP, 2,-1
     PSNOWDZN(JJ1, JJ2)=PSNOWDZ(JJ1,JJ2-1)
   ENDDO
     PSNOWDZN(JJ1,1)=PSNOWDZF(JJ1)
   ENDIF
ENDIF
ENDDO
!! cas specifiques ou INLSVSMIN = INLVLSMAX  (INLVLS)
IF(INLVLSMIN==INLVLSMAX) THEN
! on cherche si couche surf tres petite que l'on agrege avec la plus proche puis
! on determine quelle couche dedoubler
DO JJ1=1,SIZE(PSNOW(:))
IF(.NOT.OMODIF_MAILLAGE(JJ1)) THEN 
   IF(PSNOWDZ(JJ1,1)< 0.01) THEN
  OMODIF_MAILLAGE(JJ1)=.TRUE.
! on agrege avec couche en dessous et on dedouble la couche la plus eloignee
! de son maillage type
     OAGREG_SURF(JJ1)=.TRUE.
     ZPENALTY=PSNOWDZ(JJ1,2)/ZDZOPT(JJ1,2)
       if(PSNOWDZ(JJ1,2)<0.01) ZPENALTY=0.
     JJ_A_DEDOUB=2
     DO JJ2=3, INLVLS
       ZCRITSIZE=PSNOWDZ(JJ1,JJ2)/ZDZOPT(JJ1,JJ2)
       if(JJ2==INLVLS.AND.PSNOWDZ(JJ1,JJ2)<0.02) ZCRITSIZE=0.
       IF (ZCRITSIZE > ZPENALTY) THEN
         ZPENALTY=ZCRITSIZE
         JJ_A_DEDOUB=JJ2
       ENDIF
     ENDDO
     IF(JJ_A_DEDOUB == 2) THEN
       PSNOWDZN(JJ1,1)=0.5*(PSNOWDZ(JJ1,1)+PSNOWDZ(JJ1,2))
       PSNOWDZN(JJ1,2)=0.5*(PSNOWDZ(JJ1,1)+PSNOWDZ(JJ1,2))
! write( *,*) 'couches 1 et 2 agregees pour creer 2 couches identiques'       
     ELSE
! write( *,*) 'couches 1 et 2 agregees et on dedouble ',JJ_A_DEDOUB       
       PSNOWDZN(JJ1,1)=(PSNOWDZ(JJ1,1)+PSNOWDZ(JJ1,2))
       DO JJ2=2, JJ_A_DEDOUB-2
          PSNOWDZN(JJ1,JJ2)=PSNOWDZ(JJ1,JJ2+1)
       ENDDO
       PSNOWDZN(JJ1,JJ_A_DEDOUB-1)=0.5*PSNOWDZ(JJ1,JJ_A_DEDOUB)
       PSNOWDZN(JJ1,JJ_A_DEDOUB)=0.5*PSNOWDZ(JJ1,JJ_A_DEDOUB)
     ENDIF
   ENDIF
ENDIF   
ENDDO
! on cherche si couche basale  tres petite que l'on agrege avec dessus
! on determine quelle couche dedoubler
DO JJ1=1,SIZE(PSNOW(:))
IF(.NOT.OMODIF_MAILLAGE(JJ1)) THEN 
   IF(PSNOWDZ(JJ1,INLVLS)< 0.01) THEN
      OMODIF_MAILLAGE(JJ1)=.TRUE.
      OAGREG_BASE(JJ1)=.TRUE.     
! on agrege avec couche  au-dessus et on dedouble la couche la plus eloignee
! de son maillage type
     ZPENALTY=PSNOWDZ(JJ1,INLVLS-2)/ZDZOPT(JJ1,INLVLS-2)
     JJ_A_DEDOUB=INLVLS-2
     DO JJ2= MAX(1,INLVLS-3),1,-1
       ZCRITSIZE=PSNOWDZ(JJ1,JJ2)/ZDZOPT(JJ1,JJ2)
       if(JJ2==1.AND.PSNOWDZ(JJ1,JJ2)<0.02) ZCRITSIZE=0.
       IF (ZCRITSIZE > ZPENALTY) THEN
         ZPENALTY=ZCRITSIZE
         JJ_A_DEDOUB=JJ2
       ENDIF
     ENDDO
     IF(JJ_A_DEDOUB == INLVLS-1) THEN
       PSNOWDZN(JJ1,INLVLS)=0.5*(PSNOWDZ(JJ1,INLVLS)+PSNOWDZ(JJ1,INLVLS-1))
       PSNOWDZN(JJ1,INLVLS-1)=0.5*(PSNOWDZ(JJ1,INLVLS)+PSNOWDZ(JJ1,INLVLS-1))
! write( *,*) '2 couches basales agregees pour creer 2 couches identiques'       
     ELSE
! write( *,*) 'couches basales agregees et on dedouble ',JJ_A_DEDOUB       
       PSNOWDZN(JJ1,INLVLS)=(PSNOWDZ(JJ1,INLVLS)+PSNOWDZ(JJ1,INLVLS-1))
       DO JJ2=INLVLS-1, JJ_A_DEDOUB+1,-1
          PSNOWDZN(JJ1,JJ2)=PSNOWDZ(JJ1,JJ2-1)
       ENDDO
       PSNOWDZN(JJ1,JJ_A_DEDOUB)=0.5*PSNOWDZ(JJ1,JJ_A_DEDOUB)
       PSNOWDZN(JJ1,JJ_A_DEDOUB+1)=0.5*PSNOWDZ(JJ1,JJ_A_DEDOUB)
     ENDIF
   ENDIF
ENDIF   
ENDDO
ENDIF  ! fin  cas specifique MIN=MAX

! cas ou il ne neige pas et manteau assez epais et couches > MIN
! on cherche si couche surf tres petite que l'on agrege avec  couche dessous 
! si on a atteint le nbre min de couches on cherche quelle couche dedoubler
DO JJ1=1,SIZE(PSNOW(:))
IF((.NOT.GSNOWFALL(JJ1)).AND.PSNOW(JJ1)> XSNOWCRITD.AND. &
  (.NOT.OMODIF_MAILLAGE(JJ1)).AND. INLVLS_USE(JJ1)>INLVLSMIN) THEN  
   IF(PSNOWDZ(JJ1,1)< 0.005) THEN
! modifs_EB layer pour cas ou on peut diminuer le nbre de couches
! on se contente d'agreger les 2 couches superieures et decaler les autres
  IF(INLVLS_USE(JJ1)>INLVLSMIN) THEN
     OMODIF_MAILLAGE(JJ1)=.TRUE.
     OAGREG_SURF(JJ1)=.TRUE.
     LAYER_USE(JJ1,INLVLS_USE(JJ1))=.FALSE.
     INLVLS_USE(JJ1)=INLVLS_USE(JJ1)-1
     PSNOWDZN(JJ1,1)=PSNOWDZ(JJ1,1)+PSNOWDZ(JJ1,2)
     DO JJ2=2,INLVLS_USE(JJ1) 
          PSNOWDZN(JJ1,JJ2)=PSNOWDZ(JJ1,JJ2+1)
     ENDDO
!write (*,*) 'on a agrege 1 et 2 et diniminue nbre couches ==>',INLVLS_USE(JJ1)  
  ELSE          
  OMODIF_MAILLAGE(JJ1)=.TRUE.
! on agrege avec couche en dessous et on dedouble la couche la plus eloignee
! de son maillage type car on est deja au nbre minimum
     OAGREG_SURF(JJ1)=.TRUE.
     ZPENALTY=PSNOWDZ(JJ1,2)/ZDZOPT(JJ1,2)
     IF(PSNOWDZ(JJ1,2)<0.01) ZPENALTY=0.
     JJ_A_DEDOUB=2
     DO JJ2=3, INLVLS_USE(JJ1)
       ZCRITSIZE=PSNOWDZ(JJ1,JJ2)/ZDZOPT(JJ1,JJ2)
       if(JJ2==INLVLS_USE(JJ1).AND.PSNOWDZ(JJ1,JJ2)<0.02) ZCRITSIZE=0.
       IF (ZCRITSIZE > ZPENALTY) THEN
         ZPENALTY=ZCRITSIZE
         JJ_A_DEDOUB=JJ2
       ENDIF
     ENDDO
     IF(JJ_A_DEDOUB == 2) THEN
       PSNOWDZN(JJ1,1)=0.5*(PSNOWDZ(JJ1,1)+PSNOWDZ(JJ1,2))
       PSNOWDZN(JJ1,2)=0.5*(PSNOWDZ(JJ1,1)+PSNOWDZ(JJ1,2))
! write( *,*) 'couches 1 et 2 agregees pour creer 2 couches identiques'       
     ELSE
! write( *,*) 'couches 1 et 2 agregees et on dedouble ',JJ_A_DEDOUB       
       PSNOWDZN(JJ1,1)=PSNOWDZ(JJ1,1)+PSNOWDZ(JJ1,2)
       DO JJ2=2, JJ_A_DEDOUB-2
          PSNOWDZN(JJ1,JJ2)=PSNOWDZ(JJ1,JJ2+1)
       ENDDO
       PSNOWDZN(JJ1,JJ_A_DEDOUB-1)=0.5*PSNOWDZ(JJ1,JJ_A_DEDOUB)
       PSNOWDZN(JJ1,JJ_A_DEDOUB)=0.5*PSNOWDZ(JJ1,JJ_A_DEDOUB)
     ENDIF
   ENDIF
   ENDIF
ENDIF   
ENDDO
! cas ou pas de neige fraiche, manteau epais et pas de
! couche de surface agregee 
! on cherche si couche basale  tres petite que l'on agrege avec dessus
! on determine quelle couche dedoubler
DO JJ1=1,SIZE(PSNOW(:))
IF((.NOT.GSNOWFALL(JJ1)).AND.(.NOT.OAGREG_SURF(JJ1)).AND.  &
        (.NOT.OMODIF_MAILLAGE(JJ1)).AND. &
        PSNOW(JJ1)> XSNOWCRITD.AND.INLVLS_USE(JJ1)>INLVLSMIN) THEN  
   IF(PSNOWDZ(JJ1,INLVLS_USE(JJ1))< 0.01) THEN
      OMODIF_MAILLAGE(JJ1)=.TRUE.
      OAGREG_BASE(JJ1)=.TRUE.     
! modifs_EB layer pour cas ou on peut diminuer le nbre de couches
! on se contente d'agreger les 2 couches inferieures 
     IF(INLVLS_USE(JJ1)>INLVLSMIN) THEN
        OMODIF_MAILLAGE(JJ1)=.TRUE.
        LAYER_USE(JJ1,INLVLS_USE(JJ1))=.FALSE.
        INLVLS_USE(JJ1)=INLVLS_USE(JJ1)-1
        PSNOWDZN(JJ1,INLVLS_USE(JJ1))=PSNOWDZ(JJ1,INLVLS_USE(JJ1))+  &
                  PSNOWDZ(JJ1,INLVLS_USE(JJ1)+1) 
!write (*,*) 'on agrege 2 couches inf et diniminue nbre  ==>',INLVLS_USE(JJ1)  
     ELSE
! on agrege avec couche  au-dessus et on dedouble la couche la plus eloignee
! de son maillage type
     ZPENALTY=PSNOWDZ(JJ1,INLVLS_USE(JJ1)-2)/ZDZOPT(JJ1,INLVLS_USE(JJ1)-2)
     JJ_A_DEDOUB=INLVLS_USE(JJ1)-2
     DO JJ2= MAX(1,INLVLS_USE(JJ1)-3),1,-1
       ZCRITSIZE=PSNOWDZ(JJ1,JJ2)/ZDZOPT(JJ1,JJ2)
       IF(JJ2==1.AND.PSNOWDZ(JJ1,JJ2)<0.02) ZCRITSIZE=0.
       IF (ZCRITSIZE > ZPENALTY) THEN
         ZPENALTY=ZCRITSIZE
         JJ_A_DEDOUB=JJ2
       ENDIF
     ENDDO
     IF(JJ_A_DEDOUB == INLVLS_USE(JJ1)-1) THEN
       PSNOWDZN(JJ1,INLVLS_USE(JJ1))=0.5*(PSNOWDZ(JJ1,INLVLS_USE(JJ1))+   &
                 PSNOWDZ(JJ1,INLVLS_USE(JJ1)-1)) 
       PSNOWDZN(JJ1,INLVLS_USE(JJ1)-1)=0.5*(PSNOWDZ(JJ1,INLVLS_USE(JJ1))+ &
                 PSNOWDZ(JJ1,INLVLS_USE(JJ1)-1)) 
! write( *,*) '2 couches basales agregees pour creer 2 couches identiques'       
     ELSE
! write( *,*) 'couches basales agregees et on dedouble ',JJ_A_DEDOUB       
       PSNOWDZN(JJ1,INLVLS_USE(JJ1))=(PSNOWDZ(JJ1,INLVLS_USE(JJ1))+    &
                 PSNOWDZ(JJ1,INLVLS_USE(JJ1)-1)) 
       DO JJ2=INLVLS_USE(JJ1)-1, JJ_A_DEDOUB+1,-1
          PSNOWDZN(JJ1,JJ2)=PSNOWDZ(JJ1,JJ2-1)
       ENDDO
       PSNOWDZN(JJ1,JJ_A_DEDOUB)=0.5*PSNOWDZ(JJ1,JJ_A_DEDOUB)
       PSNOWDZN(JJ1,JJ_A_DEDOUB+1)=0.5*PSNOWDZ(JJ1,JJ_A_DEDOUB)
     ENDIF
   ENDIF
   ENDIF
ENDIF   
ENDDO
!
!  cas ou aucune modif de maillage n'a ete faite 
! on cherche une couche a dedoubler depuis le haut selon les criteres:
! INLVLS_USE< INLVLS-3,PSNOWDZ>DZOPT*(3-(INLVS-INLVSL_USE)/(INLVLS-INLVLSMIN))
DO JJ1=1,SIZE(PSNOW(:))
IF (.NOT.OMODIF_MAILLAGE(JJ1))THEN
        DO JJ2=1,INLVLS-3
        IF (JJ2<=INLVLS_USE(JJ1).AND.INLVLS_USE(JJ1)<INLVLS-3.AND. &
            (.NOT.OMODIF_MAILLAGE(JJ1))) THEN 
                IF(PSNOWDZ(JJ1,JJ2)>(8.-FLOAT(INLVLS-INLVLS_USE(JJ1))/&
                  MAX(1.,FLOAT(INLVLS-INLVLSMIN)))*ZDZOPT(JJ1,JJ2)) THEN 
!write( *,*) ' on dedouble ',JJ2, 'DZ, DZOPT:',PSNOWDZ(JJ1,JJ2),ZDZOPT(JJ1,JJ2)
                    DO JJ3=INLVLS_USE(JJ1)+1, JJ2+2,-1
                        PSNOWDZN(JJ1,JJ3)=PSNOWDZ(JJ1,JJ3-1)
                        ZDZOPT(JJ1,JJ3)=ZDZOPT(JJ1,JJ3-1)
                    ENDDO
                    PSNOWDZN(JJ1,JJ2+1)=0.5*PSNOWDZ(JJ1,JJ2)
                    PSNOWDZN(JJ1,JJ2)=0.5*PSNOWDZ(JJ1,JJ2)
                    INLVLS_USE(JJ1)=INLVLS_USE(JJ1)+1
                    LAYER_USE(JJ1,INLVLS_USE(JJ1))=.TRUE.
                    OMODIF_MAILLAGE(JJ1)=.TRUE.
                ENDIF

        ENDIF
        ENDDO
ENDIF   
ENDDO
!
!  cas ou aucune modif de maillage n'a ete faite 
! on cherche 1 couche interne a agreger avec couche inf  selon les criteres:
! INLVLS_USE> INLVLS_MIN+2, PSNOWDZ <fn(diftype) *DZOPT 
! et DZ nouvelle couche < 2.5 *DZOPT
DO JJ1=1,SIZE(PSNOW(:))
IF (.NOT.OMODIF_MAILLAGE(JJ1))THEN
        DO JJ2=2,INLVLS
        IF (JJ2<=INLVLS_USE(JJ1)-1.AND.INLVLS_USE(JJ1)>INLVLSMIN+2.AND. &
            (.NOT.OMODIF_MAILLAGE(JJ1))) THEN 
   ZDIFTYPE_INF= SNOW3LDIFTYP(PSNOWGRAN1(JJ1,JJ2+1),PSNOWGRAN1(JJ1, JJ2),&
                        PSNOWGRAN2(JJ1,JJ2+1),PSNOWGRAN2(JJ1, JJ2)) 
                ZDIFTYPE_INF=MAX(20.,MIN(200.,ZDIFTYPE_INF))
                IF(PSNOWDZ(JJ1,JJ2)<ZDZOPT(JJ1,JJ2)*5./ZDIFTYPE_INF.AND. &
                    PSNOWDZ(JJ1,JJ2)+PSNOWDZ(JJ1,JJ2+1)<4.5*&
                    MAX(ZDZOPT(JJ1,JJ2),ZDZOPT(JJ1,JJ2+1))) THEN 
!write( *,*) ' on agrege',JJ2, 'DZ,DZ_INF, ZDZOPT:',PSNOWDZ(JJ1,JJ2),  &
!                       PSNOWDZ(JJ1,JJ2+1),ZDZOPT(JJ1,JJ2)
                    PSNOWDZN(JJ1,JJ2)= PSNOWDZ(JJ1,JJ2)+PSNOWDZ(JJ1,JJ2+1)
                    ZDZOPT(JJ1,JJ2)=ZDZOPT(JJ1,JJ2+1)
                    DO JJ3=JJ2+1,INLVLS_USE(JJ1)-1
                        PSNOWDZN(JJ1,JJ3)=PSNOWDZ(JJ1,JJ3+1)
                        ZDZOPT(JJ1,JJ3)=ZDZOPT(JJ1,JJ3+1)
                    ENDDO
                    LAYER_USE(JJ1,INLVLS_USE(JJ1))=.FALSE.
                    INLVLS_USE(JJ1)=INLVLS_USE(JJ1)-1
                    OMODIF_MAILLAGE(JJ1)=.TRUE.
                ENDIF

        ENDIF
        ENDDO
ENDIF   
ENDDO
!
!test final pour verifier que le nouveau maillage est conforme

DO JJ1=1,SIZE(PSNOW(:))
   IF(ABS(SUM(PSNOWDZN(JJ1,1:INLVLS_USE(JJ1)))-PSNOW(JJ1)) > UEPSI) THEN
write( *,*) 'erreur maillage',JJ1, SUM(PSNOWDZN(JJ1,1:INLVLS_USE(JJ1))), &
               PSNOW(JJ1),INLVLS_USE(JJ1) 
write( *,*) 'PSNOWDZ:',     PSNOWDZ
write( *,*) 'PSNOWDZN:',     PSNOWDZN
         STOP 'erreur maillage'
   ENDIF       
ENDDO
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWNLFALL_UPGRID',1,ZHOOK_HANDLE)
!
END SUBROUTINE SNOWNLFALL_UPGRID
!###############################################################################
!###############################################################################
!################################################################################
!################################################################################
!
!
SUBROUTINE SNOWNLGRIDFRESH_1D (PSNOW,PSNOWDZ,PSNOWDZN, &
                                PSNOWRHO,PSNOWHEAT,PSNOWGRAN1,PSNOWGRAN2,   &
                                  PSNOWHIST,PSNOWAGE,GSNOWFALL, &
                                  PSNOWRHOF, PSNOWDZF,PSNOWHEATF,PSNOWGRAN1F,&
                                      PSNOWGRAN2F, PSNOWHISTF,PSNOWAGEF,     &
                                      INLVLS_USE,LAYER_USE) 
!
!!    PURPOSE
!!    -------
!     Snow mass and heat redistibution due to grid thickness
!     configuration resetting. Total mass and heat content
!     of the overall snowpack unchanged/conserved within this routine.
!
! transforme manteau initial avec maillage PSNOWDZ en maillage PSNOWDZN
! qui integre l'eventuelle neige fraiche . Le manteau initial peut etre nul.
! variable GSNOWFALL en argument pas forcement necessaire, sinon il faudra
! lui mettre dimension de PSNOW ==> a voir plus tard

USE MODD_SNOW_PAR, ONLY : XSNOWCRITD
USE MODD_SNOW_METAMO
USE MODE_SNOW3L
!
!
IMPLICIT NONE
!
!
!*      0.1    declarations of arguments
!
REAL, INTENT(IN)                  :: PSNOW
!
REAL, DIMENSION(:), INTENT(INOUT) :: PSNOWHEAT, PSNOWRHO, PSNOWDZ, &
                                        PSNOWDZN, PSNOWGRAN1, PSNOWGRAN2, &
                                        PSNOWHIST 
REAL, DIMENSION(:), INTENT(INOUT) :: PSNOWAGE  ! Snow grain age
REAL,  INTENT(IN)    :: PSNOWRHOF, PSNOWDZF,PSNOWHEATF,&
                                      PSNOWGRAN1F,PSNOWGRAN2F, PSNOWHISTF 
REAL, INTENT(IN) :: PSNOWAGEF  ! Fresh Snow grain age
!                                      variables caracteristiques de la neige
!                                      fraiche (PSNOWHMASS decrit deja le
!                                      heatcontent de la neige fraiche)                                      
! modifs_EB Layer
INTEGER, INTENT(IN)            :: INLVLS_USE
LOGICAL, DIMENSION(:), INTENT(IN) :: LAYER_USE
!
LOGICAL, INTENT(IN)                 :: GSNOWFALL
!
!*      0.2    declarations of local variables
!
INTEGER JJ2 
!
INTEGER                             :: INLVLS_OLD, INLVLS_NEW
!
REAL                            :: ZSUMHEAT, ZSUMSWE, ZSNOWMIX_DELTA
!
REAL, DIMENSION(SIZE(PSNOWRHO,1)) :: ZSNOWRHON,ZSNOWGRAN1N,ZSNOWGRAN2N,     &
                                        ZSNOWHEATN,ZSNOWHISTN &
           , ZSNOWZTOP_NEW, ZSNOWZBOT_NEW                                       
REAL,DIMENSION(SIZE(PSNOWRHO,1)) ::ZSNOWAGEN          
REAL, DIMENSION(SIZE(PSNOWRHO,1)+1) :: ZSNOWRHOO,ZSNOWGRAN1O,ZSNOWGRAN2O,     &
                                        ZSNOWHEATO,ZSNOWHISTO,ZSNOWDZO &
           , ZSNOWZTOP_OLD,  ZSNOWZBOT_OLD                                        
REAL,DIMENSION(SIZE(PSNOWRHO,1)+1) ::ZSNOWAGEO          
!
                                       
REAL, PARAMETER :: D1=1., D2=3., D3=4., X=99., VALB5= .95, VALB6=15.4                                      
INTEGER :: JJ_OLD,JJ_NEW
REAL :: ZDENTMOYN ,ZSPHERMOYN, ZALBMOYN, ZMASTOTN,ZMASTOTO, ZSNOWHEAN, &
          ZSNOWHEAO,ZPROPOR,ZMASDZ_OLD, ZDIAM,ZHISTMOYN 
REAL :: ZAGEMOYN
REAL :: ZPSNOW_OLD, ZPSNOW_NEW
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-------------------------------------------------------------------------------
!
! 0. Initialization:
! ------------------
!
! modifs_EB layer
! on commence par rechercher INLVLS_OLD qui peut être:
! on le fait en comparant les HTN en commencant par HTN nouveau maillage
! qui inclut deja la neige fraiche, ce qui n'est pas le cas de l'ancien
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWNLGRIDFRESH_1D',0,ZHOOK_HANDLE)
INLVLS_NEW     = INLVLS_USE 
INLVLS_OLD = -1
ZPSNOW_NEW=0.
ZPSNOW_OLD=0.
DO JJ_NEW=1,INLVLS_NEW
ZPSNOW_NEW=ZPSNOW_NEW+PSNOWDZN(JJ_NEW)
ENDDO
IF (ABS(ZPSNOW_NEW-PSNOWDZF)<UEPSI) THEN
        INLVLS_OLD=0
ELSE
   DO JJ_OLD=1,SIZE(PSNOWRHO)
     IF(PSNOWDZ(JJ_OLD)>=UEPSI) THEN
        ZPSNOW_OLD=ZPSNOW_OLD+PSNOWDZ(JJ_OLD)
        IF (ABS(ZPSNOW_NEW-PSNOWDZF-ZPSNOW_OLD)<UEPSI) THEN
           INLVLS_OLD=JJ_OLD
     ENDIF
     ENDIF
   ENDDO
   IF (INLVLS_OLD==-1) THEN
       write(*,*)'pb INLVLS_OLD INLVLS_NEW=',INLVLS_NEW
       write(*,*)'pb INLVLS_OLD',PSNOWDZF
       write(*,*)'pb INLVLS_OLD',PSNOWDZN
       write(*,*)'pb INLVLS_OLD',PSNOWDZ
       STOP 'erreur INLVLS_OLD'
   ENDIF
ENDIF
!write(*,*)'OK INLVLS_OLD / INLVLS_NEW=',INLVLS_OLD,INLVLS_NEW
!write(*,*)'INLVLS_OLD=',INLVLS_OLD,INLVLS_USE
!if (ABS(ZPSNOW_OLD-ZPSNOW_NEW)> 0.000001) write(*,*) 'DIF_HTN:', &
!                           ZPSNOW_OLD, ZPSNOW_NEW
IF (GSNOWFALL) INLVLS_OLD=INLVLS_OLD+1
! pour eviter erreurs arrondi
ZPSNOW_OLD=PSNOW
ZPSNOW_NEW=ZPSNOW_OLD

! init des variables locales decrivant ancien manteau + neige fraiche

IF(GSNOWFALL) THEN
        DO JJ_OLD=2, INLVLS_OLD
            ZSNOWDZO(JJ_OLD) =PSNOWDZ(JJ_OLD-1)
            ZSNOWRHOO(JJ_OLD) =PSNOWRHO(JJ_OLD-1)
            ZSNOWHEATO(JJ_OLD) = PSNOWHEAT(JJ_OLD-1)
            ZSNOWGRAN1O(JJ_OLD) = PSNOWGRAN1(JJ_OLD-1)
            ZSNOWGRAN2O(JJ_OLD) = PSNOWGRAN2(JJ_OLD-1)
            ZSNOWHISTO(JJ_OLD) = PSNOWHIST(JJ_OLD-1)
            ZSNOWAGEO(JJ_OLD) = PSNOWAGE(JJ_OLD-1)
        ENDDO
            ZSNOWDZO(1) =PSNOWDZF
            ZSNOWRHOO(1) =PSNOWRHOF
            ZSNOWHEATO(1) = PSNOWHEATF
            ZSNOWGRAN1O(1) = PSNOWGRAN1F
            ZSNOWGRAN2O(1) = PSNOWGRAN2F
            ZSNOWHISTO(1) = PSNOWHISTF
            ZSNOWAGEO(1) = PSNOWAGEF
ELSE
        DO JJ_OLD=1, INLVLS_OLD
            ZSNOWDZO(JJ_OLD) =PSNOWDZ(JJ_OLD)
            ZSNOWRHOO(JJ_OLD) =PSNOWRHO(JJ_OLD)
            ZSNOWHEATO(JJ_OLD) = PSNOWHEAT(JJ_OLD)
            ZSNOWGRAN1O(JJ_OLD) = PSNOWGRAN1(JJ_OLD)
            ZSNOWGRAN2O(JJ_OLD) = PSNOWGRAN2(JJ_OLD)
            ZSNOWHISTO(JJ_OLD) = PSNOWHIST(JJ_OLD)
            ZSNOWAGEO(JJ_OLD) = PSNOWAGE(JJ_OLD)
        ENDDO
ENDIF        

            

!
! 1. Calculate vertical grid limits (m):
! --------------------------------------
!
ZSNOWZTOP_OLD(1) = ZPSNOW_OLD
ZSNOWZTOP_NEW(1) = ZPSNOW_NEW
ZSNOWZBOT_OLD(1) = ZSNOWZTOP_OLD(1)-ZSNOWDZO(1)
ZSNOWZBOT_NEW(1) = ZSNOWZTOP_NEW(1)-PSNOWDZN(1)
!write(*,*) 'Top 2 profils:', ZSNOWZTOP_OLD(1),ZSNOWZTOP_NEW(1)

!
DO JJ_OLD=2,INLVLS_OLD
   ZSNOWZTOP_OLD(JJ_OLD) = ZSNOWZBOT_OLD(JJ_OLD-1)
   ZSNOWZBOT_OLD(JJ_OLD) = ZSNOWZTOP_OLD(JJ_OLD)-ZSNOWDZO(JJ_OLD)
!write(*,*) 'Top /Bas  profil OLD:',ZSNOWZTOP_OLD(JJ_OLD),ZSNOWZBOT_OLD(JJ_OLD)&
!, ZSNOWZTOP_OLD(JJ_OLD)-ZSNOWZBOT_OLD(JJ_OLD)
ENDDO
! pour eviter erreurs arrondi
if (ABS(ZSNOWZBOT_OLD(INLVLS_OLD)) > 0.00001) write (*,*) 'err plancher OLD'
ZSNOWZBOT_OLD(INLVLS_OLD)=0.

DO JJ_NEW=2,INLVLS_NEW
   ZSNOWZTOP_NEW(JJ_NEW) = ZSNOWZBOT_NEW(JJ_NEW-1)
   ZSNOWZBOT_NEW(JJ_NEW) = ZSNOWZTOP_NEW(JJ_NEW)-PSNOWDZN(JJ_NEW)
!write(*,*) 'Top/ Bas  profil NEW:',ZSNOWZTOP_NEW(JJ_NEW),ZSNOWZBOT_NEW(JJ_NEW)&
!,ZSNOWZTOP_NEW(JJ_NEW)-ZSNOWZBOT_NEW(JJ_NEW)
ENDDO
! pour eviter erreurs arrondi
if (ABS(ZSNOWZBOT_NEW(INLVLS_NEW)) > 0.00001) write (*,*) 'err plancher NEW'
ZSNOWZBOT_NEW(INLVLS_NEW)=0.
!
! 3. Calculate mass and heat transfers due to grid adjustment/changes:
! --------------------------------------------------------------------
!

! on boucle sur les couches de la nouvelle grille et pour chaque couche
! on somme ou on moyenne les quantités des couches totales ou partielles
! des couches anciennes qui la constituent

DO JJ_NEW=1,INLVLS_NEW
    ZSNOWHEAN=0.
    ZMASTOTN=0.
    ZDENTMOYN=0.
    ZSPHERMOYN=0.
    ZALBMOYN=0.
    ZDIAM=0.
    ZHISTMOYN=0.
    ZAGEMOYN=0.

    ! on balaye les couches anciennes pour identifier celles qui constituent les
! nouvelles et on somme leurs contribs à la nouvelle couche JJ_NEW
    DO JJ_OLD=1, INLVLS_OLD
        IF( ZSNOWZTOP_OLD(JJ_OLD) <= ZSNOWZBOT_NEW(JJ_NEW)) THEN
                ! haut de JJ_O plus bas que bas de JJ_N ==> pas contrib
        ELSEIF ( ZSNOWZBOT_OLD(JJ_OLD) >= ZSNOWZTOP_NEW(JJ_NEW)) THEN
                ! bas de JJ_O plus haut que bas de JJ_N ==> pas contrib
        ELSE
                ! ancienne couche à cheval ou englobant nouvelle
          ZPROPOR= (MIN(ZSNOWZTOP_OLD(JJ_OLD), ZSNOWZTOP_NEW(JJ_NEW))&
                 - MAX(ZSNOWZBOT_OLD(JJ_OLD), ZSNOWZBOT_NEW(JJ_NEW))) &
                 / ZSNOWDZO(JJ_OLD) 
          ZMASDZ_OLD= ZPROPOR*ZSNOWRHOO(JJ_OLD)*ZSNOWDZO(JJ_OLD)   
          ZMASTOTN=ZMASTOTN + ZMASDZ_OLD
          ZSNOWHEAN=ZSNOWHEAN+ZPROPOR*ZSNOWHEATO(JJ_OLD)

          IF(ZSNOWGRAN1O(JJ_OLD)<0.) THEN
            ! calcul dimametre optique en 1/10 mmm        
            ZDIAM=-ZSNOWGRAN1O(JJ_OLD)*D1/X+(1.+ZSNOWGRAN1O(JJ_OLD)/X)* &
                  (ZSNOWGRAN2O(JJ_OLD)*D2/X+(1.-ZSNOWGRAN2O(JJ_OLD)/X)*D3) 
            ZDIAM=ZDIAM/10000.      
            ZDENTMOYN= ZDENTMOYN-ZMASDZ_OLD*ZSNOWGRAN1O(JJ_OLD)/X
            ZSPHERMOYN=ZSPHERMOYN+ZMASDZ_OLD*ZSNOWGRAN2O(JJ_OLD)/X
          ELSE
            ZDIAM=ZSNOWGRAN2O(JJ_OLD)
            ZDENTMOYN= ZDENTMOYN+ZMASDZ_OLD*0.
            ZSPHERMOYN=ZSPHERMOYN+ZMASDZ_OLD*ZSNOWGRAN1O(JJ_OLD)/X
          ENDIF
          ZALBMOYN=ZALBMOYN+MAX(0.,ZMASDZ_OLD*(VALB5-VALB6*SQRT(ZDIAM)))
          ZHISTMOYN=ZHISTMOYN+ZMASDZ_OLD*ZSNOWHISTO(JJ_OLD)
          ZAGEMOYN=ZAGEMOYN+ZMASDZ_OLD*ZSNOWAGEO(JJ_OLD)
        ENDIF
    ENDDO 
! on affecte à la nouvelle couche ses propriétés moyennes

     ZSNOWHEATN(JJ_NEW)= ZSNOWHEAN
     ZSNOWRHON(JJ_NEW)= ZMASTOTN/PSNOWDZN(JJ_NEW)

     ZALBMOYN=ZALBMOYN/ZMASTOTN
     ZSPHERMOYN=MAX(0.,ZSPHERMOYN/ZMASTOTN)
     ZDENTMOYN=MAX(0.,ZDENTMOYN/ZMASTOTN)
     ZDIAM=((VALB5-ZALBMOYN)/VALB6)**2
!write(*,*) 'zdiam=', zdiam, JJ_NEW,zalbmoyn, zdentmoyn, zsphermoyn
!       ZDIAM=MAX(1.E-4, ZDIAM)
     IF (ZDIAM <3.E-4-0.0000001) THEN
!      on préserve dendricite  puis on calcule sphericite               
         ZSNOWGRAN1N(JJ_NEW)=-X*ZDENTMOYN
               IF(ABS(ZSNOWGRAN1N(JJ_NEW)+X)< 0.01) THEN
                 ZSNOWGRAN2N(JJ_NEW)=X*ZSPHERMOYN                  
               ELSEIF  (ABS(ZSNOWGRAN1N(JJ_NEW))< 0.0001) THEN
! cas ou on ne peut rester dendritique               
!              write(*,*) 'pb av1aa',ZDIAM,ZDENTMOYN,ZSPHERMOYN 
                ZSNOWGRAN1N(JJ_NEW)=X*ZSPHERMOYN
                ZSNOWGRAN2N(JJ_NEW)=ZDIAM 
               ELSE
                ZSNOWGRAN2N(JJ_NEW)=X*((ZDIAM*10000.+ZSNOWGRAN1N(JJ_NEW)*D1/X) &
                  / (1.+ZSNOWGRAN1N(JJ_NEW)/X)-D3)/(D2-D3) 
                 IF (ZSNOWGRAN2N(JJ_NEW)<0.) THEN
                   ZSNOWGRAN2N(JJ_NEW)=0.
                 ENDIF  
                 IF (ZSNOWGRAN2N(JJ_NEW)>  X + 0.0000001) THEN
                   ZSNOWGRAN2N(JJ_NEW)=X
                 ENDIF  
               ENDIF
     ELSEIF  (ZDIAM >4.E-4) THEN
                ZSNOWGRAN1N(JJ_NEW)=X*ZSPHERMOYN
                ZSNOWGRAN2N(JJ_NEW)=ZDIAM 
     ELSEIF(ZDENTMOYN<= 0.+0.0000001) THEN
! taille entre 3.E-4 et 4E-4 et dendricite nulle        
               ZSNOWGRAN1N(JJ_NEW)=X*ZSPHERMOYN
               ZSNOWGRAN2N(JJ_NEW)=ZDIAM
     ELSE
! taille entre 3.E-4 et 4E-4 et dendricite  <0   
! on preserve d'abord sphericite. Si impossible on met dendit a 0 et on 
! preserve sphericite
               ZSNOWGRAN1N(JJ_NEW)=-X*ZDENTMOYN
               ZSNOWGRAN2N(JJ_NEW)=X*((ZDIAM*10000.+ZSNOWGRAN1N(JJ_NEW)*D1/X) &
                / (1.+ZSNOWGRAN1N(JJ_NEW)/X)-D3)/(D2-D3) 
               IF ( ZSNOWGRAN2N(JJ_NEW)<0..OR. ZSNOWGRAN2N(JJ_NEW)> X) THEN
! incompatible avec ZDIAM on met dendicite a 0 et on preserve sphericite 
                  ZSNOWGRAN1N(JJ_NEW)=X*ZSPHERMOYN
                  ZSNOWGRAN2N(JJ_NEW)=ZDIAM
               ENDIF
     ENDIF
        ZSNOWHISTN(JJ_NEW)=NINT(ZHISTMOYN/ZMASTOTN)
        ZSNOWAGEN(JJ_NEW)=NINT(ZAGEMOYN/ZMASTOTN)
!              ZSNOWGRAN2N(JJ_NEW)=X*ZSPHERMOYN
!              ZSNOWGRAN1N(JJ_NEW)=X*(ZDIAM*10000.-(ZSNOWGRAN2N(JJ_NEW)*D2/X+&
!              (1.-ZSNOWGRAN2N(JJ_NEW)/X)*D3))/&
!              (ZSNOWGRAN2N(JJ_NEW)*D2/X+(1.-ZSNOWGRAN2N(JJ_NEW)/X)*D3)
ENDDO        
!
!verifs
!write (*,*) 'verifs chgt grille INLVLS OLD/NEW=',INLVLS_OLD, INLVLS_NEW
!if(gsnowfall) write(*,*) 'Neig Fraich.:',PSNOWDZF,PSNOWRHOF, PSNOWGRAN1F,&
!                                     PSNOWGRAN2F, PSNOWHISTF 
    ZSNOWHEAN=0.
    ZMASTOTN=0.
    ZSNOWHEAO=0.
    ZMASTOTO=0.    
    ZPSNOW_NEW=0.
    ZPSNOW_OLD=0.

DO JJ2=1,INLVLS_NEW
ZSNOWHEAN=ZSNOWHEAN+ZSNOWHEATN(JJ2)
ZMASTOTN=ZMASTOTN+ZSNOWRHON(JJ2)*PSNOWDZN(JJ2)
ZPSNOW_NEW=ZPSNOW_NEW +PSNOWDZN(JJ2)
ENDDO
DO JJ2=1,INLVLS_OLD
ZSNOWHEAO=ZSNOWHEAO+ZSNOWHEATO(JJ2)
ZMASTOTO=ZMASTOTO+ZSNOWRHOO(JJ2)*ZSNOWDZO(JJ2)
ZPSNOW_OLD=ZPSNOW_OLD +ZSNOWDZO(JJ2)
ENDDO
    if (abs(ZSNOWHEAN-ZSNOWHEAO)>0.0001.OR.ABS(ZMASTOTN-ZMASTOTO)>0.0001 &
     .OR. ABS(ZPSNOW_NEW-ZPSNOW_OLD)> 0.0001) THEN 
write(*,*) 'diff', ZSNOWHEAN-ZSNOWHEAO,ZMASTOTN-ZMASTOTO,ZPSNOW_NEW-ZPSNOW_OLD
ENDIF


!
! 5. Update mass (density and thickness) and heat:
! ------------------------------------------------
!
PSNOWDZ(:)    = PSNOWDZN(:)
PSNOWRHO(:)   = ZSNOWRHON(:)
PSNOWHEAT(:)  = ZSNOWHEATN(:)
PSNOWGRAN1(:) = ZSNOWGRAN1N(:)
PSNOWGRAN2(:) = ZSNOWGRAN2N(:)
PSNOWHIST(:)  =  ZSNOWHISTN(:)
PSNOWAGE(:)  =  ZSNOWAGEN(:)
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWNLGRIDFRESH_1D',1,ZHOOK_HANDLE)
!
!
!--------------------------------------------------------------------------------
!
        END SUBROUTINE SNOWNLGRIDFRESH_1D
!####################################################################
!###################################################################
        SUBROUTINE SNOWDRIFT(PTSTEP, PVMOD, PSNOWRHO,PSNOWDZ,PSNOW,    &
                    PSNOWGRAN1, PSNOWGRAN2,PSNOWHIST,INLVLS_USE,LAYER_USE) 
!
!!    PURPOSE
!!    -------
!     Snow compaction  and metamorphism due to drift
!     Mass is unchanged: layer thickness is reduced
!     in proportion to density increases. Method
!     of Brun et al. (1997) and Guyomarch
!
!
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
REAL, INTENT(IN)                    :: PTSTEP
!
REAL, DIMENSION(:), INTENT(IN)      :: PVMOD
!
!
REAL, DIMENSION(:,:), INTENT(INOUT) :: PSNOWRHO, PSNOWDZ,PSNOWGRAN1,    &
                                        PSNOWGRAN2,PSNOWHIST 
REAL, DIMENSION(:), INTENT(OUT)      :: PSNOW
!
! modifs_EB layers
INTEGER, DIMENSION(:), INTENT(IN)      :: INLVLS_USE
LOGICAL, DIMENSION(:,:), INTENT(IN)    :: LAYER_USE
!
!*      0.2    declarations of local variables
!
INTEGER JJ,JLAYER
!
INTEGER                             :: INLVLS
!
REAL, DIMENSION(SIZE(PSNOWRHO,1),SIZE(PSNOWRHO,2)) :: ZSNOWRHO2, ZSETTLE, &
                                                       ZVISCOCITY, ZSMASS, &
                                                       ZWSNOWDZ 
!
REAL, DIMENSION(SIZE(PSNOW))         :: ZSMASSC
REAL, DIMENSION(SIZE(PSNOW))         :: ZPROFEQU, ZRMOB, ZRDRIFT, ZRT, ZDRO, &
                                         ZDGR1, ZDGR2 
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------
!
! 0. Initialization:
! ------------------
!
!modifs_EB Layer
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWDRIFT',0,ZHOOK_HANDLE)
WHERE (LAYER_USE(:,:))
ZSNOWRHO2(:,:)  = PSNOWRHO(:,:)
ENDWHERE
INLVLS          = SIZE(PSNOWDZ(:,:),2)
!
      zprofequ(:)=0.
!     write(*,*) 'DRIFT /Vent =', PVMOD(1)
DO JLAYER=1,INLVLS
!     calcul de l'indice de mobilite de la couche I
!   write(*,*) 'deb drift,J, Vent,RHO,GR1,GR2:',JLAYER,PVMOD(1),&
!              PSNOWRHO(1,JLAYER), &
!                PSNOWGRAN1(1,JLAYER), PSNOWGRAN2(1,JLAYER), PSNOWHIST(1,JLAYER)
!                         
! modifs_EB Layer pour limiter les calculs aux couches de neige presentes
  WHERE (JLAYER<=INLVLS_USE(:))
      WHERE (PSNOWGRAN1(:,JLAYER).lt.0.) 
          zrmob(:)=0.34*(0.5+0.75*(-PSNOWGRAN1(:,JLAYER)/99.)-0.5*  &
           PSNOWGRAN2(:,JLAYER)/99.)+   &
           0.66*(1.25-1.25*(max(PSNOWRHO(:,JLAYER)/1000,0.05)-0.05)/0.295)  
      ELSE WHERE
          zrmob(:)=0.34*(0.833-0.833*PSNOWGRAN1(:,JLAYER)/99.-0.583*  &
           PSNOWGRAN2(:,JLAYER)*10000./100.)+    &
           0.66*(1.25-1.25*(max(PSNOWRHO(:,JLAYER)/1000,0.05)-0.05)/0.295) 
      END WHERE
      WHERE (PSNOWHIST(:,JLAYER).ge.2) 
              zrmob(:)=min(zrmob(:),-0.0583)
      END WHERE
      zrdrift(:)=zrmob(:)-(2.868*exp(-0.085*PVMOD(:))-1.)
      zprofequ(:)=zprofequ(:)+0.5*PSNOWDZ(:,JLAYER)*0.1*(3.25-zrdrift(:))
      zrt(:)=max(0.,zrdrift(:)*exp(-zprofequ(:)*100))
      WHERE (PSNOWRHO(:,JLAYER).lt.350.) 
          zdro(:)=(350.-PSNOWRHO(:,JLAYER))*PTSTEP/48./3600.*zrt(:)
          PSNOWRHO(:,JLAYER)=min(350.,PSNOWRHO(:,JLAYER)+zdro(:))
          PSNOWDZ(:,JLAYER)=PSNOWDZ(:,JLAYER)*ZSNOWRHO2(:,JLAYER)/   &
                             PSNOWRHO(:,JLAYER) 
      ENDWHERE 
      WHERE (PSNOWGRAN1(:,JLAYER).lt.0.) 
          zdgr1(:)=-PSNOWGRAN1(:,JLAYER)*PTSTEP/48./3600.*zrt(:)*0.5
          zdgr1(:)=min(zdgr1(:),-0.99*PSNOWGRAN1(:,JLAYER))
          PSNOWGRAN1(:,JLAYER)=PSNOWGRAN1(:,JLAYER)+zdgr1(:)
      ELSEWHERE    
          zdgr1(:)=PTSTEP/48./3600.*zrt(:)*(99.-PSNOWGRAN1(:,JLAYER))
          zdgr2(:)=PTSTEP/48./3600.*zrt(:)*5./10000.
          PSNOWGRAN1(:,JLAYER)=MIN(99.,PSNOWGRAN1(:,JLAYER)+zdgr1(:))
          PSNOWGRAN2(:,JLAYER)=MAX(0.0003,PSNOWGRAN2(:,JLAYER)-zdgr2(:))
      ENDWHERE
!   write(*,*) 'rmob,rdrift,profequ,rt,dro, dgr1,dgr2',zrmob(1),zrdrift(1), &
!             zprofequ(1),zrt(1), zdro(1),zdgr1(1),zdgr2(1)   
!   write(*,*) 'fin drift,J, Vent,RHO,GR1,GR2:',JLAYER,PVMOD(1),&
!                PSNOWRHO(1,JLAYER), &
!                PSNOWGRAN1(1,JLAYER), PSNOWGRAN2(1,JLAYER)

      zprofequ(:)=zprofequ(:)+0.5*PSNOWDZ(:,JLAYER)*0.1*(3.25-zrdrift(:))
   ENDWHERE   
ENDDO
!
! 3. Update total snow depth and density profile:
! -----------------------------------------------
!
! Compaction/augmentation of total snowpack depth
!
! modifs_EB layer
DO JJ=1, SIZE(PSNOWDZ,1)
   PSNOW(JJ)=SUM(PSNOWDZ(JJ,1:INLVLS_USE(JJ)))
ENDDO
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWDRIFT',1,ZHOOK_HANDLE)

!
        END SUBROUTINE SNOWDRIFT
!####################################################################
!###################################################################
!modifs_EB layer
       SUBROUTINE TRIDIAG_GROUND_SNOW(PA,PB,PC,PY,PX,INLVLS_USE,LAYER_USE)
!      #########################################
!
!
!!****   *TRIDIAG_GROUND* - routine to solve a time implicit scheme
!!
!!
!!     PURPOSE
!!     -------
!        The purpose of this routine is to resolve the linear system:
!
!       A.X = Y
!
!      where A is a tridiagonal matrix, and X and Y two vertical vectors.
!     However, the computations are performed at the same time for all
!     the verticals where an inversion of the system is necessary.
!     This explain the dimansion of the input variables.
!
!!**   METHOD
!!     ------
!!                      
!!        Then, the classical tridiagonal algorithm is used to invert the 
!!     implicit operator. Its matrix is given by:
!!
!!     (  b(1)      c(1)      0        0        0         0        0        0  )
!!     (  a(2)      b(2)     c(2)      0  ...    0        0        0        0  ) 
!!     (   0        a(3)     b(3)     c(3)       0        0        0        0  ) 
!!      .......................................................................
!!     (   0   ...   0      a(k)      b(k)     c(k)       0   ...  0        0  ) 
!!      .......................................................................
!!     (   0         0        0        0        0 ...  a(n-1)   b(n-1)   c(n-1))
!!     (   0         0        0        0        0 ...     0      a(n)     b(n) )
!!
!!
!!       All these computations are purely vertical and vectorizations are 
!!     easely achieved by processing all the verticals in parallel.
!!
!!     EXTERNAL
!!     --------
!!
!!       NONE
!!
!!     IMPLICIT ARGUMENTS
!!     ------------------
!!
!!     REFERENCE
!!     ---------
!!
!!     AUTHOR
!!     ------
!!       V. Masson
!! 
!!     MODIFICATIONS
!!     -------------
!!       Original        May 13, 1998
!! ---------------------------------------------------------------------
!
!*       0. DECLARATIONS
!
IMPLICIT NONE
!
!
!*       0.1 declarations of arguments
!
REAL,    DIMENSION(:,:), INTENT(IN)  :: PA  ! lower diag. elements of A matrix
REAL,    DIMENSION(:,:), INTENT(IN)  :: PB  ! main  diag. elements of A matrix
REAL,    DIMENSION(:,:), INTENT(IN)  :: PC  ! upper diag. elements of A matrix
REAL,    DIMENSION(:,:), INTENT(IN)  :: PY  ! r.h.s. term   
!
REAL,    DIMENSION(:,:), INTENT(OUT) :: PX  ! solution of A.X = Y 
!modifs_EB layer
INTEGER,    DIMENSION(:), INTENT(IN)  :: INLVLS_USE ! nbre couches utilisees
LOGICAL,    DIMENSION(:,:), INTENT(IN)  :: LAYER_USE ! masque couches utilisees
!
!*       0.2 declarations of local variables
!
INTEGER           :: JK             ! vertical loop control
INTEGER           :: IN             ! number of vertical levels
! lors du 2nd appel a TRIDIAG, nbre niveau vertical = nbre niveau vertical -1 
INTEGER           :: IDIFLOOP
!
REAL, DIMENSION(SIZE(PA,1)           ) :: ZDET ! work array
REAL, DIMENSION(SIZE(PA,1),SIZE(PA,2)) :: ZW   ! work array
REAL(KIND=JPRB) :: ZHOOK_HANDLE
! ---------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:TRIDIAG_GROUND_SNOW',0,ZHOOK_HANDLE)
IN=SIZE(PX,2)

! modifs_EB
! on commence par calculer si on est dans 1er ou 2nd appel de TRIDIAG
! car la taille de la matrice a inverser est plus petite (-1) dans le 2nd cas
! et il faut en tenir compte dans les limites de boucles
IDIFLOOP= SIZE(LAYER_USE,2)-IN
!write(*,*) 'IDIFLOOP=', IDIFLOOP
!
!*       1.  levels going up
!            ---------------
!
!*       1.1 first level
!            -----------
!
ZDET(:)   = PB(:,1)

PX  (:,1) = PY(:,1) / ZDET(:)
!
!*       1.2 other levels
!            ------------
!
!DO JK=2,IN
!  ZW(:,JK)    = PC(:,JK-1)/ZDET(:)
!  ZDET(:)       = PB(:,JK  ) - PA(:,JK)*ZW(:,JK)
!
!  PX  (:,JK)    = ( PY(:,JK) - PA(:,JK)*PX(:,JK-1) ) / ZDET(:)
!END DO
!modifs_EB layer
DO JK=2,IN
WHERE (JK<=INLVLS_USE(:)-IDIFLOOP)
  ZW(:,JK)    = PC(:,JK-1)/ZDET(:)
  ZDET(:)       = PB(:,JK  ) - PA(:,JK)*ZW(:,JK)

  PX  (:,JK)    = ( PY(:,JK) - PA(:,JK)*PX(:,JK-1) ) / ZDET(:)
ENDWHERE
END DO
!
!-------------------------------------------------------------------------------
!
!*       2.  levels going down
!            -----------------
!
!modifs_EB layer
!DO JK=IN-1,1,-1
!  PX  (:,JK) = PX(:,JK) - ZW(:,JK+1)*PX(:,JK+1)
!END DO
DO JK=IN-1,1,-1
WHERE (JK<=INLVLS_USE(:)-1-IDIFLOOP)
  PX  (:,JK) = PX(:,JK) - ZW(:,JK+1)*PX(:,JK+1)
ENDWHERE
END DO
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:TRIDIAG_GROUND_SNOW',1,ZHOOK_HANDLE)
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE TRIDIAG_GROUND_SNOW


!####################################################################
!####################################################################
!####################################################################
      SUBROUTINE SNOWCROLAYER_GONE(PTSTEP,PSCAP,PSNOWTEMP,PSNOWDZ,         &
                             PSNOWRHO,PSNOWLIQ,PSNOWGRAN1,PSNOWGRAN2,   &
                             PSNOWHIST,PSNOWAGE,PLES3L, INLVLS_USE,LAYER_USE ) 
!
!
!!    PURPOSE
!!    -------
!  Identifie si une couche fond totalement. Si oui, elle est agrégée à celle
!   en dessous sauf la couche basale agrégée au-dessus.
!
USE MODD_CSTS,ONLY : XTT, XLMTT, XRHOLW, XRHOLI, XLVTT
!
USE MODE_SNOW3L
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
REAL, INTENT(IN)                    :: PTSTEP
!
REAL, DIMENSION(:,:), INTENT(INOUT)    :: PSCAP
!
REAL, DIMENSION(:,:), INTENT(INOUT) :: PSNOWDZ, PSNOWTEMP, PSNOWRHO,   &
                                          PSNOWLIQ 
REAL, DIMENSION(:,:), INTENT(INOUT) :: PSNOWGRAN1,PSNOWGRAN2,PSNOWHIST,PSNOWAGE
!
!
!modifs_EB layer
INTEGER,    DIMENSION(:), INTENT(INOUT)  :: INLVLS_USE ! 
LOGICAL,    DIMENSION(:,:), INTENT(INOUT)  :: LAYER_USE ! !
REAL, DIMENSION(:), INTENT(IN) :: PLES3L
!*      0.2    declarations of local variables
!
REAL, PARAMETER                     :: ZSNOWDZMIN = 0.0001 ! (m)
!                                      ZSNOWDZMIN = minimum snow layer thickness
REAL, DIMENSION(SIZE(PSNOWRHO,1),SIZE(PSNOWRHO,2)) :: ZSCAP_WORK  
REAL                                :: ZHEAT, ZMASS, ZDZ, ZLIQ, ZSUMHEAT_INI, &
                                       ZSUMHEAT_FIN,ZSNOWLWE 
REAL,DIMENSION(SIZE(PSNOWRHO,1),SIZE(PSNOWRHO,2))::ZSNOWHEAT_INI,ZSNOWHEAT_FIN ! pour test
!
INTEGER :: JJ,JJ1,JJ2, JLAYER,JMAX,IDIFF_LAYER ! loop counter
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-------------------------------------------------------------------------------
!
! 0. Initialize:
! ---------------------------
!
!modifs_EB Layer
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWCROLAYER_GONE',0,ZHOOK_HANDLE)
WHERE (LAYER_USE(:,:))
ZSCAP_WORK(:,:)  = 0.0
ENDWHERE
!
! 1.a Boucle sur points de grille puis couches :
! ------------------------------------------
!
!
DO JJ1=1,SIZE(PSNOWRHO,1)

     JMAX= INLVLS_USE(JJ1)
! calcul energie totale pour verification 
ZSUMHEAT_INI=0.
     DO JJ=1, JMAX 
ZSNOWHEAT_INI(JJ1,JJ) = PSNOWDZ(JJ1,JJ)*(PSCAP(JJ1,JJ)*(PSNOWTEMP(JJ1,JJ)-XTT) &
                     - XLMTT*PSNOWRHO(JJ1,JJ) ) + XLMTT*XRHOLW*PSNOWLIQ(JJ1,JJ) 
ZSUMHEAT_INI=ZSUMHEAT_INI + ZSNOWHEAT_INI(JJ1,JJ)                  
     ENDDO
! boucle sur 2 fois le nombre de couches en partant du sol car il faut
! traiter les cas ou apres agregation la couche disparait encore
! IDIFF_LAYER permet de gérer le décalage dans l'indice de boucle
     IDIFF_LAYER=0
     DO JJ2=JMAX,1-JMAX,-1
       JJ= JJ2+IDIFF_LAYER     
! Test sur le fait qu'il reste au moins 2 couches  (cf  tolerance UEPSI)       
       IF(JJ>=1.AND.INLVLS_USE(JJ1)>1) THEN 
! Test sur fonte totale de la couche JJ
! Total Liquid equivalent water content of snow (m):
       ZSNOWLWE = PSNOWRHO(JJ1,JJ)*PSNOWDZ(JJ1,JJ)/XRHOLW
! Anticipation de la sublimation eventuelle pour eviter LEVAPGONE       
       IF(JJ==1) ZSNOWLWE = ZSNOWLWE- MAX(0.,PLES3L(JJ1)*PTSTEP/XLSTT)
!
! Melt snow if excess energy and snow available avec marge UEPSI:
! Phase change (J/m2)
!
       IF (PSCAP(JJ1,JJ)*MAX(0.0, PSNOWTEMP(JJ1,JJ) - XTT)* PSNOWDZ(JJ1,JJ)>=  &
                   (ZSNOWLWE-PSNOWLIQ(JJ1,JJ))*XLMTT*XRHOLW-UEPSI) THEN 
        IF(JJ==INLVLS_USE(JJ1)) THEN
! traitement couche basale
! on agrege masse, energie , LIQ  basale et sup qui existe forcement (cf test
! LGONE! fait precedemment et on garde grain, histo, AGE de sup
! write(*,*) ' couche basale ',JJ,  'fond totalement. Au debut JJ et JJ-1: ' 
! write(*,*)  'DZ', PSNOWDZ(JJ1,JJ), PSNOWDZ(JJ1,JJ-1)
! write (*,*) 'RHO', PSNOWRHO(JJ1,JJ) , PSNOWRHO(JJ1,JJ-1)  
! write (*,*) 'LIQ',PSNOWLIQ(JJ1,JJ) ,PSNOWLIQ(JJ1,JJ-1) 
! write (*,*) 'Temp',PSNOWTEMP(JJ1,JJ) ,ZSNOWTEMP(JJ1,JJ-1) 
! write (*,*) 'CAP',PSCAP(JJ1,JJ),PSCAP(JJ1,JJ-1)
           ZHEAT= PSNOWDZ(JJ1,JJ)*(PSCAP(JJ1,JJ)*(PSNOWTEMP(JJ1,JJ)-XTT)  &
                 - XLMTT*PSNOWRHO(JJ1,JJ) ) + XLMTT*XRHOLW*PSNOWLIQ(JJ1,JJ) &
                 + PSNOWDZ(JJ1,JJ-1)*(PSCAP(JJ1,JJ-1)*(PSNOWTEMP(JJ1,JJ-1)-XTT)&
                 - XLMTT*PSNOWRHO(JJ1,JJ-1) ) + XLMTT*XRHOLW*PSNOWLIQ(JJ1,JJ-1) 
           ZMASS= PSNOWDZ(JJ1,JJ)*PSNOWRHO(JJ1,JJ)   &
                 + PSNOWDZ(JJ1,JJ-1)*PSNOWRHO(JJ1,JJ-1)    
           ZDZ  = PSNOWDZ(JJ1,JJ) + PSNOWDZ(JJ1,JJ-1)   
           ZLIQ = PSNOWLIQ(JJ1,JJ)+PSNOWLIQ(JJ1,JJ-1)
           PSNOWDZ(JJ1,JJ-1)=ZDZ
           PSNOWRHO(JJ1,JJ-1)=ZMASS/ZDZ
           PSNOWLIQ(JJ1,JJ-1)=ZLIQ
! on en deduit tempe qui peut etre > point de fusion comme c'est deja le
! cas en sortie de LSOLVT Mais il faut supprimer l'effet de l'eau liquide
         ZSCAP_WORK=SNOW3LSCAP(PSNOWRHO-PSNOWLIQ*XRHOLW/MAX(PSNOWDZ,ZSNOWDZMIN))
           PSCAP(JJ1,JJ-1)= ZSCAP_WORK(JJ1,JJ-1)
           PSNOWTEMP(JJ1,JJ-1)=XTT +((((ZHEAT-XLMTT*XRHOLW*PSNOWLIQ(JJ1,JJ-1)) &
               /PSNOWDZ(JJ1,JJ-1)) + XLMTT*PSNOWRHO(JJ1,JJ-1))/PSCAP(JJ1,JJ-1) ) 
           LAYER_USE(JJ1,INLVLS_USE(JJ1))=.FALSE.           
           INLVLS_USE(JJ1)=INLVLS_USE(JJ1)-1           
 !write(*,*) ' A  la fin :'
 !write(*,*)  'DZ', PSNOWDZ(JJ1,JJ-1)
 !write (*,*) 'RHO' , PSNOWRHO(JJ1,JJ-1)  
 !write (*,*) 'LIQ' ,PSNOWLIQ(JJ1,JJ-1) 
 !write (*,*) 'Temp' ,PSNOWTEMP(JJ1,JJ-1) 
 !write (*,*) 'CAP',PSCAP(JJ1,JJ-1)
        ELSE                
!    cas ou une couche de JJ1 a fondu totalement
!    traitement pour couches hors couche basale           
! on agrege masse, energie , LIQ  JJ et JJ+1 sans changer PSNOWHEAT  
! et on garde grain, histo, AGE de JJ+1
! write(*,*) ' couche',JJ,  'fond totalement. Au debut JJ et JJ+1: ' 
 !write(*,*)  'DZ', PSNOWDZ(JJ1,JJ), PSNOWDZ(JJ1,JJ+1)
 !write (*,*) 'RHO', PSNOWRHO(JJ1,JJ) , PSNOWRHO(JJ1,JJ+1)  
 !write (*,*) 'LIQ',PSNOWLIQ(JJ1,JJ) ,PSNOWLIQ(JJ1,JJ+1) 
 !write (*,*) 'Temp',PSNOWTEMP(JJ1,JJ) ,PSNOWTEMP(JJ1,JJ+1) 
 !write (*,*) 'CAP',PSCAP(JJ1,JJ),PSCAP(JJ1,JJ+1)
! 
           ZHEAT= PSNOWDZ(JJ1,JJ)*(PSCAP(JJ1,JJ)*(PSNOWTEMP(JJ1,JJ)-XTT)  &
                 - XLMTT*PSNOWRHO(JJ1,JJ) ) + XLMTT*XRHOLW*PSNOWLIQ(JJ1,JJ) &
                 + PSNOWDZ(JJ1,JJ+1)*(PSCAP(JJ1,JJ+1)*(PSNOWTEMP(JJ1,JJ+1)-XTT)&
                 - XLMTT*PSNOWRHO(JJ1,JJ+1) ) + XLMTT*XRHOLW*PSNOWLIQ(JJ1,JJ+1) 
           ZMASS= PSNOWDZ(JJ1,JJ)*PSNOWRHO(JJ1,JJ)   &
                 + PSNOWDZ(JJ1,JJ+1)*PSNOWRHO(JJ1,JJ+1)    
           ZDZ  = PSNOWDZ(JJ1,JJ) + PSNOWDZ(JJ1,JJ+1)   
           ZLIQ = PSNOWLIQ(JJ1,JJ)+PSNOWLIQ(JJ1,JJ+1)
           PSNOWDZ(JJ1,JJ)=ZDZ
           PSNOWRHO(JJ1,JJ)=ZMASS/ZDZ
           PSNOWLIQ(JJ1,JJ)=ZLIQ
           PSNOWGRAN1(JJ1,JJ)=PSNOWGRAN1(JJ1,JJ+1)
           PSNOWGRAN2(JJ1,JJ)=PSNOWGRAN2(JJ1,JJ+1)
           PSNOWHIST(JJ1,JJ)=PSNOWHIST(JJ1,JJ+1)
           PSNOWAGE(JJ1,JJ)=PSNOWAGE(JJ1,JJ+1)
! on en deduit tempe qui peut etre > point de fusion comme c'est deja le
! cas en sortie de LSOLVT. Mais il faut supprimer l'effet de l'eau liquide
         ZSCAP_WORK=SNOW3LSCAP(PSNOWRHO-PSNOWLIQ*XRHOLW/MAX(PSNOWDZ,ZSNOWDZMIN))
           PSCAP(JJ1,JJ)= ZSCAP_WORK(JJ1,JJ)
           PSNOWTEMP(JJ1,JJ) = XTT + ( (((ZHEAT-XLMTT*XRHOLW*PSNOWLIQ(JJ1,JJ)) &
                   /PSNOWDZ(JJ1,JJ)) + XLMTT*PSNOWRHO(JJ1,JJ))/PSCAP(JJ1,JJ) ) 
 !write(*,*) '  A la fin: ' 
 !write(*,*)  'DZ', PSNOWDZ(JJ1,JJ)
 !!write (*,*) 'RHO', PSNOWRHO(JJ1,JJ)   
 !write (*,*) 'LIQ',PSNOWLIQ(JJ1,JJ)  
 !write (*,*) 'Temp',PSNOWTEMP(JJ1,JJ)  
 !write (*,*) 'CAP',PSCAP(JJ1,JJ)
! on decale les couches inferieures et on met a jour LAYER_USE et INLVLS_USE                             
           DO JLAYER=JJ+1,INLVLS_USE(JJ1)-1
              PSNOWTEMP(JJ1,JLAYER)=PSNOWTEMP(JJ1,JLAYER+1)
              PSCAP(JJ1,JLAYER)=PSCAP(JJ1,JLAYER+1)
              PSNOWDZ(JJ1,JLAYER)=PSNOWDZ(JJ1,JLAYER+1)
              PSNOWRHO(JJ1,JLAYER)=PSNOWRHO(JJ1,JLAYER+1)
              PSNOWLIQ(JJ1,JLAYER)=PSNOWLIQ(JJ1,JLAYER+1)
              PSNOWGRAN1(JJ1,JLAYER)=PSNOWGRAN1(JJ1,JLAYER+1)
              PSNOWGRAN2(JJ1,JLAYER)=PSNOWGRAN2(JJ1,JLAYER+1)
              PSNOWHIST(JJ1,JLAYER)=PSNOWHIST(JJ1,JLAYER+1)
              PSNOWAGE(JJ1,JLAYER)=PSNOWAGE(JJ1,JLAYER+1)
           ENDDO
           LAYER_USE(JJ1,INLVLS_USE(JJ1))=.FALSE.           
           INLVLS_USE(JJ1)=INLVLS_USE(JJ1)-1           
! pour refaire le test sur cette nouvelle couche on incremente IDIFF_LAYER
           IDIFF_LAYER=IDIFF_LAYER+1
        ENDIF ! fin test sur couche fondue basale ou non       
       ENDIF ! fin test sur couche fondue ou non       
      ENDIF ! fin test sur indice JJ >=1       
     ENDDO ! fin de boucle JJ2
! test en fin de boucle JJ1 sur conservation energie       
ZSUMHEAT_FIN=0.
     DO JJ=1, JMAX 
        IF(JJ<=INLVLS_USE(JJ1)) THEN
ZSNOWHEAT_FIN(JJ1,JJ) = PSNOWDZ(JJ1,JJ)*(PSCAP(JJ1,JJ)*(PSNOWTEMP(JJ1,JJ)-XTT) &
                     - XLMTT*PSNOWRHO(JJ1,JJ) ) + XLMTT*XRHOLW*PSNOWLIQ(JJ1,JJ) 
ZSUMHEAT_FIN=ZSUMHEAT_FIN + ZSNOWHEAT_FIN(JJ1,JJ)                  
        ENDIF
     ENDDO
IF ( ABS(ZSUMHEAT_FIN-ZSUMHEAT_INI) > UEPSI) THEN
write(*,*) 'diff HEAT,INLVLS_USE=',JJ1, ZSUMHEAT_FIN-ZSUMHEAT_INI,ZSUMHEAT_FIN, &
           ZSUMHEAT_INI,INLVLS_USE(JJ1)  
ENDIF
ENDDO ! fin de boucle JJ1
IF (LHOOK) CALL DR_HOOK('MODI_SNOWCRO:SNOWCROLAYER_GONE',1,ZHOOK_HANDLE)
!
END SUBROUTINE SNOWCROLAYER_GONE
!####################################################################
!###################################################################


!
END SUBROUTINE SNOWCRO
