!     ######spl
      MODULE MODI_ISBA_FLUXES
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################
!
!
!
INTERFACE
!
!
!
      SUBROUTINE ISBA_FLUXES(HISBA, HSNOW_ISBA, HSOILFRZ, PTSTEP,              &
                          PCD, PVMOD, PSW_RAD, PLW_RAD, PTA, PQA,              &
                          PVMODP, PRHOA, PEXNS, PEXNA, PCPS, PLVTT, PLSTT,     &
                          PLAI, PVEG, PHUG, PHUI, PHV, PDELTA, PRA,            &
                          PRS, PCS, PCG, PCT, PSNOWSWE, PT2M, PTSM,            &
                          PPSN, PPSNV, PPSNG, PFROZEN1,                        &
                          PTAUICE,                                             &
                          PALBT, PEMIST, PQSAT, PDQSAT, PSNOW_THRUFAL,         &
                          PRN, PH, PLE, PLEG, PLEGI, PLEV,                     &
                          PLES, PLER, PLETR, PEVAP,                            &
                          PGFLUX, PMELTADV, PMELT, PRESTORE,                   &
                          PUSTAR,                                              &
                          PDWGI1, PDWGI2,                                      &
                          PSOILCONDZ, PSOILHCAPZ, PWSATZ, PMPOTSATZ,           &
                          PBCOEFZ, PD_G, PTG, PWGI, PWG, PSNOW, PPSNV_A,       &
                          PFFG, PFFV, PFF, PLE_FLOOD                           )
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=*),   INTENT(IN)   :: HISBA   ! type of soil (Force-Restore OR Diffusion)
!                                           ! '2-L'
!                                           ! '3-L'
!                                           ! 'DIF'   ISBA-DF
!
CHARACTER(LEN=*), INTENT(IN)  :: HSNOW_ISBA ! 'DEF' = Default F-R snow scheme
!                                           !         (Douville et al. 1995)
!                                           ! '3-L' = 3-L snow scheme (option)
!                                           !         (Boone and Etchevers 2001)
!
CHARACTER(LEN=*),   INTENT(IN) :: HSOILFRZ  ! soil freezing-physics option
!                                           ! 'DEF'   Default (Boone et al. 2000; Giard and Bazile 2000)
!                                           ! 'LWT'   phase changes as above, but relation between unfrozen 
!                                                     water and temperature considered
!
REAL, INTENT (IN)                :: PTSTEP ! model time step (s)
!
REAL, DIMENSION(:), INTENT (IN)  :: PSW_RAD, PLW_RAD, PTA, PQA, PVMODP, PRHOA
!                                     PSW_RAD = incoming solar radiation
!                                     PLW_RAD = atmospheric infrared radiation
!                                     PTA = near-ground air temperature
!                                     PQA = near-ground air specific humidity
!                                     PVMODP = near-ground wind speed
!                                     PRHOA = near-ground air density
!
REAL, DIMENSION(:), INTENT(IN)   :: PEXNS, PEXNA
REAL, DIMENSION(:), INTENT(IN)   :: PVEG, PLAI
REAL, DIMENSION(:), INTENT(IN)   :: PHUG, PHUI, PHV, PDELTA, PRA, PRS
REAL, DIMENSION(:), INTENT(IN)   :: PPSN, PPSNV, PPSNG, PFROZEN1, PTAUICE
REAL, DIMENSION(:), INTENT(IN)   :: PALBT, PEMIST
REAL, DIMENSION(:), INTENT(IN)   :: PQSAT, PDQSAT
!                                     PVEG = fraction of vegetation
!                                     PHUG = relative humidity of the soil
!                                     PHV = Halstead coefficient
!                                     PDELTA = fraction of the foliage covered
!                                              by intercepted water
!                                     PRA = aerodynamic surface resistance for
!                                           heat transfers
!                                     PRS = surface stomatal resistance
!                                     PPSN = grid fraction covered by snow
!                                     PPSNV = fraction of the vegetation covered
!                                             by snow
!                                     PPSNG = fraction of the ground covered by
!                                             snow 
!                                     PFROZEN1 = fraction of ice in near-surface
!                                                ground
!                                     PALBT = area averaged albedo
!                                     PEMIST = area averaged emissivity
!                                     PQSAT = stauration vapor humidity at 't'
!                                     PDQSAT= stauration vapor humidity derivative at 't'
!                                     PLAI  = Leaf Area Index (m2 m-2)
!                                     PTAUICE = characteristic time scale for soil water
!                                               phase changes (s)
!
REAL, DIMENSION(:), INTENT (IN)  :: PCS, PCG, PCT, PT2M, PTSM, PSNOWSWE
!                                     PCT    = area-averaged heat capacity (K m2 J-1)
!                                     PCS    = heat capacity of the snow (K m2 J-1)
!                                     PCG    = heat capacity of the soil (K m2 J-1)
!                                     PT2M   = mean surface (or restore) temperature at start 
!                                              of time step (K)
!                                     PTSM   = surface temperature at start 
!                                              of time step (K)
!                                     PSNOWSWE = equivalent water content of
!                                              the snow reservoir (kg m-2)
!
REAL, DIMENSION(:), INTENT(IN)   :: PCD, PVMOD
!                                     PCD = drag coefficient for momentum
!                                     PVMOD = module of the surface tangential
!                                             wind
!
REAL, DIMENSION(:), INTENT(IN)   :: PSNOW_THRUFAL
!                                     PSNOW_THRUFAL = rate that liquid water leaves snow pack: 
!                                                ISBA-ES [kg/(m2 s)]
REAL, DIMENSION(:), INTENT(IN)   :: PSNOW 
!                                     PSNOW = snow precipitation rate for EBA scheme
REAL, DIMENSION(:), INTENT(IN)   :: PPSNV_A
!                                     PPSNV_A = vegetation covered by snow EBA scheme
!
REAL, DIMENSION(:), INTENT(OUT)  :: PRN, PH, PLE, PLEG, PLEV, PLES
REAL, DIMENSION(:), INTENT(OUT)  :: PLER, PLETR, PEVAP, PGFLUX, PMELTADV, PMELT, PRESTORE
!                                     PRN = net radiation at the surface
!                                     PH = sensible heat flux
!                                     PLE = latent heat flux
!                                     PLEG = latent heat flux from the soil surface
!                                     PLEV = latent heat flux from the vegetation
!                                     PLES = latent heat flux from the snow
!                                     PLER = direct evaporation from the fraction
!                                            delta of the foliage
!                                     PLETR = transpiration of the remaining
!                                             part of the leaves
!                                     PEVAP = total evaporative flux (kg/m2/s)
!                                     PGFLUX = ground flux
!                                     PMELTADV = heat advection by melting snow
!                                                (acts to restore temperature to
!                                                 melting point) (W/m2)
!                                     PMELT = melting rate of snow (kg m-2 s-1)
!                                     PRESTORE = surface restore flux (W m-2)
!
REAL, DIMENSION(:), INTENT(OUT)  :: PLEGI
!                                     PLEGI = sublimation component of the 
!                                             latent heat flux from the soil surface
!
REAL, DIMENSION(:), INTENT(OUT)  :: PUSTAR
!                                     Friction velocity
!
REAL, DIMENSION(:), INTENT(OUT) ::    PDWGI1, PDWGI2
!                                     PDWGI1   = near-surface liquid water equivalent
!                                                volumetric ice content tendency
!                                     PDWGI2   = deep ground liquid water equivalent
!                                                volumetric ice content tendency
!
REAL, DIMENSION(:,:), INTENT(IN)    :: PD_G, PWSATZ, PSOILHCAPZ, &  
                                       PMPOTSATZ, PBCOEFZ, PSOILCONDZ
!                                      PD_G   = Depth of bottom of Soil layers (m)
!                                      PWSATZ    = porosity (m3/m3)
!                                      PMPOTSATZ = matric potential at saturation (m)
!                                      PBCOEFZ   = slope of the water retention curve (-)
!                                      PSOILHCAPZ=ISBA-DF Soil heat capacity profile [J/(m3 K)]
!                                      PSOILCONDZ= ISBA-DF Soil conductivity profile  [W/(m K)]
!
REAL, DIMENSION(:), INTENT(IN)      :: PCPS
!                                      PCPS  = specific heat at surface
REAL, DIMENSION(:), INTENT(IN)      :: PLVTT, PLSTT
!
REAL, DIMENSION(:,:), INTENT(INOUT):: PWG, PWGI, PTG 
!                                     PWGI   = soil frozen volumetric water content (m3/m3)
!                                     PWG    = soil liquid volumetric water content (m3/m3)
!                                     PTG    = soil temperature profile (K)
!
REAL, DIMENSION(:), INTENT(IN)   :: PFFV      !Floodplain fraction over vegetation
REAL, DIMENSION(:), INTENT(IN)   :: PFF       !Floodplain fraction at the surface
REAL, DIMENSION(:), INTENT(IN)   :: PFFG   !Efective floodplain fraction
REAL, DIMENSION(:), INTENT(OUT)  :: PLE_FLOOD !Floodplains latent heat flux           [W/m²]
!
END SUBROUTINE ISBA_FLUXES
!
END INTERFACE
!
END MODULE MODI_ISBA_FLUXES
!     ######spl
      SUBROUTINE ISBA_FLUXES(HISBA,HSNOW_ISBA,HSOILFRZ,PTSTEP,                 &
                          PCD, PVMOD, PSW_RAD, PLW_RAD, PTA, PQA,              &
                          PVMODP, PRHOA, PEXNS, PEXNA, PCPS, PLVTT, PLSTT,     &
                          PLAI, PVEG, PHUG, PHUI, PHV, PDELTA, PRA,            &
                          PRS, PCS, PCG, PCT, PSNOWSWE, PT2M, PTSM,            &
                          PPSN, PPSNV, PPSNG, PFROZEN1,                        &
                          PTAUICE,                                             &
                          PALBT, PEMIST, PQSAT, PDQSAT, PSNOW_THRUFAL,         &
                          PRN, PH, PLE, PLEG, PLEGI, PLEV,                     &
                          PLES, PLER, PLETR, PEVAP,                            &
                          PGFLUX, PMELTADV, PMELT, PRESTORE,                   &
                          PUSTAR,                                              &
                          PDWGI1, PDWGI2,                                      &
                          PSOILCONDZ, PSOILHCAPZ, PWSATZ, PMPOTSATZ,           &
                          PBCOEFZ, PD_G, PTG, PWGI, PWG, PSNOW, PPSNV_A,       &
                          PFFG, PFFV, PFF, PLE_FLOOD                           )
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##########################################################################
!
!!****  *ISBA_FLUXES*  
!!
!!    PURPOSE
!!    -------
!
!     Calculates the 
!     1.) evolution of the surface and deep-soil temperature
!     (i.e., Ts and T2) due to snow melt (DEF option) and soil ice phase changes, 
!     2.) the surface fluxes.
!         
!     
!!**  METHOD
!!    ------
!
!     1- snow melt latent heat, liquid rate (DEF option)
!     2- latent heating from soil ice phase changes
!     3- derive the surface fluxes.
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
!!    REFERENCE
!!    ---------
!!
!!    Noilhan and Planton (1989)
!!    Belair (1995)
!!    Douville et al. (1995)
!!    Boone et al. (2000)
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
!!      (A.Boone V.Masson) 05/10/98 splits e_budget in two for CO2
!!      (A.Boone)   03/10/99 explicit latent heat of sublimation calculated 
!!      (A.Boone)   08/11/00 snow melt and soil ice phase changes herein
!!      (A.Boone)   06/05/02 Updates, ordering. Addition of 'HSOILFRZ' option
!!                           and introduction of snow melt timescale to 'DEF' snow option
!!      (P.LeMoigne) 01/07/05 expression of latent heat flux as a function of
!!                            w'theta' instead of w'T' (divison by surface exner)
!!      (P.LeMoigne) 28/07/05 dependence on qs for cp
!!      (A. Dziedzic and PLM) 10/2006 EBA snow option
!!      (B. Decharme)01/2009  Floodplains
!!      (B. Decharme)03/2009  BUG : effect of insolation due to vegetation cover
!!                                  at 1 for bare soil
!!      (R. Hamdi)   01/09    Cp and L are not constants (As in ALADIN)
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
USE MODD_CSTS,       ONLY : XSTEFAN, XCPD, XLSTT, XLVTT, XCL, XTT, XPI, XDAY, &
                            XCI, XRHOLI, XLMTT, XRHOLW, XG, XCL, XCONDI
USE MODD_SURF_PAR,   ONLY : XUNDEF
USE MODD_ISBA_PAR,   ONLY : XWGMIN, XSPHSOIL, XDRYWGHT
!
USE MODE_THERMOS
!
USE MODE_SOIL ,      ONLY : WSAT_FUNC
!
USE MODI_ICE_SOILDIF              
!
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=*),   INTENT(IN)   :: HISBA   ! type of soil (Force-Restore OR Diffusion)
!                                           ! '2-L'
!                                           ! '3-L'
!                                           ! 'DIF'   ISBA-DF
!
CHARACTER(LEN=*), INTENT(IN)  :: HSNOW_ISBA ! 'DEF' = Default F-R snow scheme
!                                           !         (Douville et al. 1995)
!                                           ! '3-L' = 3-L snow scheme (option)
!                                           !         (Boone and Etchevers 2001)
!
CHARACTER(LEN=*),   INTENT(IN) :: HSOILFRZ  ! soil freezing-physics option
!                                           ! 'DEF'   Default (Boone et al. 2000; Giard and Bazile 2000)
!                                           ! 'LWT'   phase changes as above, but relation between unfrozen 
!                                                     water and temperature considered
!
REAL, INTENT (IN)                :: PTSTEP ! model time step (s)
!
REAL, DIMENSION(:), INTENT (IN)  :: PSW_RAD, PLW_RAD, PTA, PQA, PVMODP, PRHOA
!                                     PSW_RAD = incoming solar radiation
!                                     PLW_RAD = atmospheric infrared radiation
!                                     PTA = near-ground air temperature
!                                     PQA = near-ground air specific humidity
!                                     PVMODP = near-ground wind speed
!                                     PRHOA = near-ground air density
!
REAL, DIMENSION(:), INTENT(IN)   :: PEXNS, PEXNA
REAL, DIMENSION(:), INTENT(IN)   :: PVEG, PLAI
REAL, DIMENSION(:), INTENT(IN)   :: PHUG, PHUI, PHV, PDELTA, PRA, PRS
REAL, DIMENSION(:), INTENT(IN)   :: PPSN, PPSNV, PPSNG, PFROZEN1, PTAUICE
REAL, DIMENSION(:), INTENT(IN)   :: PALBT, PEMIST
REAL, DIMENSION(:), INTENT(IN)   :: PQSAT, PDQSAT
!                                     PVEG = fraction of vegetation
!                                     PHUG = relative humidity of the soil
!                                     PHV = Halstead coefficient
!                                     PDELTA = fraction of the foliage covered
!                                              by intercepted water
!                                     PRA = aerodynamic surface resistance for
!                                           heat transfers
!                                     PRS = surface stomatal resistance
!                                     PPSN = grid fraction covered by snow
!                                     PPSNV = fraction of the vegetation covered
!                                             by snow
!                                     PPSNG = fraction of the ground covered by
!                                             snow 
!                                     PFROZEN1 = fraction of ice in near-surface
!                                                ground
!                                     PALBT = area averaged albedo
!                                     PEMIST = area averaged emissivity
!                                     PQSAT = stauration vapor humidity at 't'
!                                     PDQSAT= stauration vapor humidity derivative at 't'
!                                     PLAI  = Leaf Area Index (m2 m-2)
!                                     PTAUICE = characteristic time scale for soil water
!                                               phase changes (s)
!
REAL, DIMENSION(:), INTENT (IN)  :: PCS, PCG, PCT, PT2M, PTSM, PSNOWSWE
!                                     PCT    = area-averaged heat capacity (K m2 J-1)
!                                     PCS    = heat capacity of the snow (K m2 J-1)
!                                     PCG    = heat capacity of the soil (K m2 J-1)
!                                     PT2M   = mean surface (or restore) temperature at start 
!                                              of time step (K)
!                                     PTSM   = surface temperature at start 
!                                              of time step (K)
!                                     PSNOWSWE = equivalent water content of
!                                              the snow reservoir (kg m-2)
!
REAL, DIMENSION(:), INTENT(IN)   :: PCD, PVMOD
!                                     PCD = drag coefficient for momentum
!                                     PVMOD = module of the surface tangential
!                                             wind
!
REAL, DIMENSION(:), INTENT(IN)   :: PSNOW_THRUFAL
!                                     PSNOW_THRUFAL = rate that liquid water leaves snow pack: 
!                                                ISBA-ES [kg/(m2 s)]
REAL, DIMENSION(:), INTENT(IN)   :: PSNOW 
!                                     PSNOW = snow precipitation rate for EBA scheme
REAL, DIMENSION(:), INTENT(IN)   :: PPSNV_A
!                                     PPSNV_A = vegetation covered by snow EBA scheme
!
REAL, DIMENSION(:), INTENT(OUT)  :: PRN, PH, PLE, PLEG, PLEV, PLES
REAL, DIMENSION(:), INTENT(OUT)  :: PLER, PLETR, PEVAP, PGFLUX, PMELTADV, PMELT, PRESTORE
!                                     PRN = net radiation at the surface
!                                     PH = sensible heat flux
!                                     PLE = latent heat flux
!                                     PLEG = latent heat flux from the soil surface
!                                     PLEV = latent heat flux from the vegetation
!                                     PLES = latent heat flux from the snow
!                                     PLER = direct evaporation from the fraction
!                                            delta of the foliage
!                                     PLETR = transpiration of the remaining
!                                             part of the leaves
!                                     PEVAP = total evaporative flux (kg/m2/s)
!                                     PGFLUX = ground flux
!                                     PMELTADV = heat advection by melting snow
!                                                (acts to restore temperature to
!                                                 melting point) (W/m2)
!                                     PMELT = melting rate of snow (kg m-2 s-1)
!                                     PRESTORE = surface restore flux (W m-2)
!
REAL, DIMENSION(:), INTENT(OUT)  :: PLEGI
!                                     PLEGI = sublimation component of the 
!                                             latent heat flux from the soil surface
!
REAL, DIMENSION(:), INTENT(OUT)  :: PUSTAR
!                                     friction velocity
!
REAL, DIMENSION(:), INTENT(OUT) ::    PDWGI1, PDWGI2
!                                     PDWGI1   = near-surface liquid water equivalent
!                                                volumetric ice content tendency
!                                     PDWGI2   = deep ground liquid water equivalent
!                                                volumetric ice content tendency
!
REAL, DIMENSION(:,:), INTENT(IN)    :: PD_G, PWSATZ, PSOILHCAPZ, &  
                                       PMPOTSATZ, PBCOEFZ, PSOILCONDZ
!                                      PD_G   = Depth of bottom of Soil layers (m)
!                                      PWSATZ    = porosity (m3/m3)
!                                      PMPOTSATZ = matric potential at saturation (m)
!                                      PBCOEFZ   = slope of the water retention curve (-)
!                                      PSOILHCAPZ=ISBA-DF Soil heat capacity profile [J/(m3 K)]
!                                      PSOILCONDZ= ISBA-DF Soil conductivity profile  [W/(m K)]
!
REAL, DIMENSION(:), INTENT(IN)      :: PCPS, PLVTT, PLSTT
!                                      PCPS  = heat capacity at surface
!
REAL, DIMENSION(:,:), INTENT(INOUT):: PWG, PWGI, PTG 
!                                     PWGI   = soil frozen volumetric water content (m3/m3)
!                                     PWG    = soil liquid volumetric water content (m3/m3)
!                                     PTG    = soil temperature profile (K)
!
REAL, DIMENSION(:), INTENT(IN)   :: PFFV      !Floodplain fraction over vegetation
REAL, DIMENSION(:), INTENT(IN)   :: PFF       !Floodplain fraction at the surface
REAL, DIMENSION(:), INTENT(IN)   :: PFFG   !Efective floodplain fraction
REAL, DIMENSION(:), INTENT(OUT)  :: PLE_FLOOD !Floodplains latent heat flux           [W/m²]
!
!*      0.2    declarations of local variables
!
REAL                        ::   ZKSOIL     ! coefficient for soil freeze/thaw
!
REAL, DIMENSION(SIZE(PLAI)) :: ZZHV,                  &
!                                             for the calculation of the latent
!                                             heat of evapotranspiration
!
                               ZTN
!                                             average temperature used in 
!                                             the calculation of the 
!                                             melting effect
!
REAL, DIMENSION(SIZE(PLAI)) ::   ZKSFC_FRZ, ZFREEZING, ZICE_MELT, ZWIM,       &
                                 ZWIT, ZWGI1, ZWGI2, ZWM, ZSOILHEATCAP,       &
                                 ZTDIURN, ZICEEFF, ZEFFIC, ZDT, ZKSFC_IVEG,   &
                                 ZWGMIN, ZTGMAX, ZMATPOT
!                                ZKSFC_FRZ    = surface insolation coefficient (kg m-2 K-1)
!                                ZKSFC_IVEG   = non-dimensional vegetation insolation coefficient
!                                ZFREEZING    = rate for freezing soil water (kg m-2)
!                                ZICE_MELT    = rate for melting soil ice (kg m-2)
!                                ZWIM,ZWIT    = available ice content (m3 m-3)
!                                ZWGI1,ZWGI2  = volumetric ice contents (m3 m-3)
!                                ZWM          = available liquid water content (m3 m-3)
!                                ZSOILHEATCAP = soil heat capacity (J  m-3 K-1)
!                                ZTDIURN      = penetration depth for restore (m)
!                                ZICEEFF      = effective soil ice penetration depth (m)
!                                ZEFFIC       = phase change efficiency
!                                ZDT          = initial temperature change over time step (K)
!                                ZMATPOT      = soil matric potential (m)
!                                ZWGMIN       = volumetric water content above which soil water can
!                                               be unfrozen (if energy and mass available)(m3 m-3)
!                                ZTGMAX       = temperature below which liquid water 
!                                               can be frozen (if energy and mass available)(K)
!
REAL, DIMENSION(SIZE(PLAI)) ::  ZPSN, ZPSNV, ZPSNG
!                               ZPSN, ZPSNV, ZPSNG = snow fractions corresponding to
!                                                    dummy arguments PPSN, PPSNG, PPSNV
!                                                    if HSNOW_ISBA = 'DEF' (composite
!                                                    or Force-Restore snow scheme), else
!                                                    they are zero for explicit snow case
!                                                    as snow fluxes calculated outside of
!                                                    this routine using the 
!                                                    HSNOW_ISBA = '3-L' option.
!
REAL, DIMENSION(SIZE(PLAI)) ::  ZCONDAVG, ZWSAT_AVGZ
!                               ZCONDAVG   = average thermal conductivity of surface
!                                            and sub-surface layers (W m-1 K-1)
!                               ZWSAT_AVGZ = soil column average porosity (m3 m-3)
!
!
!*      0.2    local arrays for EBA scheme
!
REAL, ALLOCATABLE           :: ZNSP(:)
!
REAL                        :: ZEPS1
!
!*      0.3    declarations of local parameters
!
REAL, PARAMETER             :: ZINSOLFRZ_VEG = 0.20  ! (-)       Vegetation insolation coefficient
!
REAL, PARAMETER             :: ZINSOLFRZ_LAI = 30.0  ! (m2 m-2)  Vegetation insolation coefficient
!
REAL, PARAMETER             :: ZTAU_SNOWMELT = 300.  ! (s)       Snow Melt timescale: needed to
!                                                                prevent time step dependence of melt
!                                                                when snow fraction < unity. 
!
!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------
!
!*       0.     Initialization
!               --------------
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('ISBA_FLUXES',0,ZHOOK_HANDLE)
IF (HSNOW_ISBA == 'EBA') THEN
 ALLOCATE(ZNSP(SIZE(PLAI)))
 ZEPS1=1.0E-8
ENDIF
!
PMELT(:)        = 0.0
!
ZTN(:)          = 0.0
!
ZFREEZING(:)    = 0.0
ZKSFC_FRZ(:)    = 0.0
ZKSFC_IVEG(:)   = 0.0
ZEFFIC(:)       = 0.0
ZICE_MELT(:)    = 0.0
ZWGI1(:)        = 0.0
ZWIM(:)         = 0.0
ZSOILHEATCAP(:) = 0.0
ZTDIURN(:)      = 0.0
ZWIT(:)         = 0.0
ZWGI2(:)        = 0.0
ZCONDAVG(:)     = 0.0
ZTGMAX(:)       = 0.0
ZWGMIN(:)       = 0.0
ZMATPOT(:)      = 0.0
ZWSAT_AVGZ(:)   = XUNDEF
!
! If ISBA-ES option in use, then snow covered surface
! fluxes calculated outside of this routine, so set
! the local snow fractions here to zero:
! 
IF(HSNOW_ISBA == '3-L' .OR. HISBA == 'DIF')THEN
   ZPSN(:)      = 0.0
   ZPSNG(:)     = 0.0
   ZPSNV(:)     = 0.0
ELSE
   ZPSN(:)      = PPSN(:)
   ZPSNG(:)     = PPSNG(:)+PFFG(:)
   ZPSNV(:)     = PPSNV(:)+PFFV(:)
ENDIF
!
!
!-------------------------------------------------------------------------------
!*       1.     FLUX CALCULATIONS
!               -----------------
!                                            temperature change
ZDT(:)      = PTG(:,1) - PTSM(:)
!
!                                            net radiation
!
PRN(:)      = (1. - PALBT(:)) * PSW_RAD(:) + PEMIST(:) *      &
              (PLW_RAD(:) - XSTEFAN * (PTSM(:)** 3)*(4.*PTG(:,1) - 3.*PTSM(:)))
!
!                                            sensible heat flux
!
PH(:)       = PRHOA(:) * PCPS(:) * (PTG(:,1) - PTA(:)*PEXNS(:)/PEXNA(:)) &
              / PRA(:) / PEXNS(:)
!
!                                            latent heat of sublimation from
!                                            the ground
!
PLEGI(:)    = PRHOA(:) * PLSTT(:) * (1.-PVEG(:))*(1.-ZPSNG(:))           &
             * (PHUI(:)*PQSAT(:) - PQA(:) + PHUI(:)*PDQSAT(:)*ZDT(:)) / PRA(:) * PFROZEN1(:)
!
!                                            total latent heat of evaporation from
!                                            the ground
!
PLEG(:)     = PRHOA(:) * PLVTT(:) * (1.-PVEG(:))*(1.-ZPSNG(:))              &
              * (PHUG(:)* PQSAT(:) - PQA(:) + PHUG(:)*PDQSAT(:)*ZDT(:)) / PRA(:) * (1.-PFROZEN1(:))
!
!                                            latent heat of evaporation from 
!                                            the snow canopy
!
PLES(:)     = PRHOA(:) * PLSTT(:) * ZPSN(:) * (PQSAT(:) - PQA(:) + PDQSAT(:)*ZDT(:)) / PRA(:)
!
!                                            latent heat of evaporation from
!                                            evaporation
!
PLEV(:)     = PRHOA(:) * PLVTT(:) * PVEG(:)*(1.-ZPSNV(:))                        &
              * PHV(:) * (PQSAT(:) - PQA(:) + PDQSAT(:)*ZDT(:)) / PRA(:)
!
!                                            latent heat of evapotranspiration
!                                            
ZZHV(:)     = MAX(0., SIGN(1.,PQSAT(:) - PQA(:)))
PLETR(:)    = ZZHV(:) * (1. - PDELTA(:)) * PRHOA(:)                          &
              * PLVTT(:) * PVEG(:)*(1-ZPSNV(:))                    &
              * (PQSAT(:)  - PQA(:) + PDQSAT(:)*ZDT(:)) / (PRA(:) + PRS(:))
!
PLER(:)     = PLEV(:) - PLETR(:)
!
!                                            latent heat of free water (floodplains)
!
PLE_FLOOD(:)= PRHOA(:) * PLVTT(:) * PFF(:) * (PQSAT(:) - PQA(:) + PDQSAT(:)*ZDT(:)) / PRA(:)
!
!                                            total latent heat of evaporation
!                                            without flood
!
PLE(:)      = PLEG(:) + PLEV(:) + PLES(:) + PLEGI(:)
!
!                                            heat flux into the ground
!                                            without flood
!
PGFLUX(:)   = PRN(:) - PH(:) - PLE(:)
!
!                                            heat flux due to snow melt
!                                            (ISBA-ES/SNOW3L)
!
PMELTADV(:) = PSNOW_THRUFAL(:)*XCL*(XTT - PTG(:,1))
!
!                                            restore heat flux in FR mode,
!                                            or surface to sub-surface heat
!                                            flux using the DIF mode.
!
!
PEVAP(:)    = ((PLEV(:) + PLEG(:))/PLVTT(:)) + ((PLEGI(:) + PLES(:))/PLSTT(:))
!                                            total evaporative flux (kg/m2/s)
!                                            without flood
IF(HSNOW_ISBA == 'D95')THEN
  PLE    (:)  = PLE    (:) + PLE_FLOOD(:)
  PGFLUX (:)  = PGFLUX (:) - PLE_FLOOD(:)
  PEVAP  (:)  = PEVAP  (:) + PLE_FLOOD(:)/PLVTT(:)
ENDIF
!
IF (HISBA /= 'DIF') THEN
!
! "Restore" flux between surface and deep layer:
!
   PRESTORE(:) = 2.*XPI*(PTG(:,1)-PT2M(:))/(PCT(:)*XDAY)  
!
ELSE
!
! "Restore" flux here is actually the heat flux between the surface
! and sub-surface layers:
!
   ZCONDAVG(:) = (PD_G(:,1)*PSOILCONDZ(:,1) + (PD_G(:,2)-PD_G(:,1))*PSOILCONDZ(:,2))/     &
                 PD_G(:,2)
!
   PRESTORE(:) = 2.*ZCONDAVG(:)*(PTG(:,1)-PT2M(:))/PD_G(:,2)
!
ENDIF
!
!-------------------------------------------------------------------------------
!
!*       2.     FRICTION VELOCITY
!               -----------------
!
!
PUSTAR(:) = SQRT( PCD(:) * PVMOD(:) * PVMODP(:) )
!
!-------------------------------------------------------------------------------
!
!*       3.     SNOWMELT LATENT HEATING EFFECTS ('DEF' option)
!               ----------------------------------------------
!
IF( (HSNOW_ISBA == 'D95' .OR. HSNOW_ISBA == 'EBA') .AND. HISBA /= 'DIF' )THEN
!                                            temperature tn
!
   IF (HSNOW_ISBA == 'D95') THEN
      ZTN(:) = (1.-PVEG(:))*PTG(:,1) + PVEG(:)*PT2M(:)
!
!
!                                            melting rate
!                                            there is melting only if T > T0 and
!                                            of course when SNOWSWE > 0.
!
      WHERE ( ZTN(:) > XTT .AND. PSNOWSWE(:) > 0.0 )
        PMELT(:) = ZPSN(:)*(ZTN(:)-XTT) / (PCS(:)*XLMTT*ZTAU_SNOWMELT)
      END WHERE
   ENDIF
!
   IF (HSNOW_ISBA == 'EBA') THEN
      ZNSP(:)= PSNOWSWE(:)/PTSTEP + PSNOW(:) - PLES(:)/PLSTT(:)
      PMELT(:)=MIN( ZNSP(:) , MAX(0.0,(PTG(:,1)-XTT))  / MAX(ZEPS1,PCT*PTSTEP) / XLMTT )
   ENDIF
!
!                                            new temperature Ts(t) after melting
!                                            (cooling due to the melting of the
!                                            snow)
!
   PTG(:,1) = PTG(:,1) - PCT(:)*XLMTT*PMELT(:)*PTSTEP
!
ENDIF
!
!-------------------------------------------------------------------------------
!
!*       4.     EFFECT OF THE MELTING/FREEZING 
!               ON THE SOIL HEAT AND ICE CONTENTS
!               ('DIF' soil option)
!               ---------------------------------
!
! The values for the two coefficients (multiplied by VEG and LAI) 
! in the expression below are from 
! Giard and Bazile (2000), Mon. Wea. Rev.: they model the effect of insolation due to
! vegetation cover. This used by both 'DEF' (code blocks 3.-4.) and 'DIF' options.
!
WHERE(PLAI(:)/=XUNDEF)
      ZKSFC_IVEG(:) = (1.0-ZINSOLFRZ_VEG*PVEG(:)) * (1.0-(PLAI(:)/ZINSOLFRZ_LAI))
ELSEWHERE
      ZKSFC_IVEG(:) = 1.0 ! No vegetation
ENDWHERE
!
!
IF (HISBA == 'DIF') THEN
!
! Determine soil phase changes and ice evolution:
!
!
   CALL ICE_SOILDIF(PTSTEP, PTAUICE, ZKSFC_IVEG,                &
                 PSOILHCAPZ, PWSATZ, PMPOTSATZ, PBCOEFZ,        &
                 PTG, PWGI, PWG                                 )
!
!
 ELSE
!
!-------------------------------------------------------------------------------
!*       5.     EFFECT OF THE MELTING/FREEZING 
!               ON THE SURFACE-SOIL HEAT AND ICE CONTENTS
!               ('DEF' or Force-Restore soil option)
!               -----------------------------------------
!
!        5.0    Average soil-column porosity
!               ----------------------------
!               if Force-Restore option in use, then vertical
!               profiles of soil hydrological parameters are constant,
!               so use the values in uppermost element (arbitrary)
!
   ZWSAT_AVGZ(:) = PWSATZ(:,1)
!
!*       5.1    Melting/freezing normalized coefficient
!               ---------------------------------------
!
   ZKSOIL       = (0.5 * SQRT(XCONDI*XCI*XRHOLI*XDAY/XPI))/XLMTT
!
!               Influence of vegetation insolation on surface:
!
   ZKSFC_FRZ(:) = ZKSOIL * ZKSFC_IVEG(:)
!
!*       5.2    Water freezing
!               --------------
!
   IF(HSOILFRZ == 'LWT')THEN
!
! use option to control phase changes based on a relationship
! between the unfrozen liquid water content and temperature.
! Uses the Clapp and Hornberger model for water potential.
! The energy-limit method used by Boone et al. 2000 and
! Giard and Bazile (2000) is the default. 
!
      ZMATPOT(:)   = MIN(PMPOTSATZ(:,1), XLMTT*(PTG(:,1)-XTT)/(XG*PTG(:,1)) )
      ZWGMIN(:)    = ZWSAT_AVGZ(:)*( (ZMATPOT(:)/PMPOTSATZ(:,1))**(-1./PBCOEFZ(:,1)) )

      ZMATPOT(:)   = PMPOTSATZ(:,1)*( (PWG(:,1)/ZWSAT_AVGZ(:))**(-PBCOEFZ(:,1)) )
      ZTGMAX(:)    = XLMTT*XTT/(XLMTT - XG* ZMATPOT(:))
   ELSE
      ZWGMIN(:)    = XWGMIN
      ZTGMAX(:)    = XTT
   ENDIF
!
   ZEFFIC(:)    = (PWG(:,1)-XWGMIN)/ZWSAT_AVGZ(:)
   ZFREEZING(:) = MIN( MAX(0.0,PWG(:,1)-ZWGMIN(:))*XRHOLW*PD_G(:,1),    &  
                  ZKSFC_FRZ(:)*ZEFFIC(:)*MAX( ZTGMAX(:) - PTG(:,1) , 0.) )
!
!*       5.3    Ground Ice melt
!               ---------------
!
   ZEFFIC(:)    = PWGI(:,1)/(ZWSAT_AVGZ(:)-XWGMIN)
   ZICE_MELT(:) = MIN( PWGI(:,1)*XRHOLW*PD_G(:,1),                      &
                  ZKSFC_FRZ(:)*ZEFFIC(:)*MAX( PTG(:,1) - ZTGMAX(:) , 0. ) )
!
!*       5.4    Ice reservoir evolution
!               -----------------------
!
! Melting of ice/freezing of water:
!
   ZWGI1(:) = PWGI(:,1) + (PTSTEP/PTAUICE(:))*(1.0-ZPSNG(:))*        &
              (ZFREEZING(:) - ZICE_MELT(:))/(XRHOLW*PD_G(:,1)) 
!
!
   ZWGI1(:)  = MAX( ZWGI1(:) , 0.             )
   ZWGI1(:)  = MIN( ZWGI1(:) , ZWSAT_AVGZ(:)-XWGMIN)
!
! Time tendency:
!
   PDWGI1(:) = ZWGI1(:) - PWGI(:,1)
!
!
!*       5.5    Effect on temperature
!               ---------------------
!
   PTG(:,1)   = PTG(:,1) + PDWGI1(:)*XLMTT*PCT(:)*XRHOLW*PD_G(:,1)
!
!-------------------------------------------------------------------------------
!
!*       6.     EFFECT OF THE MELTING/FREEZING 
!               ON THE DEEP-SOIL HEAT AND ICE CONTENTS
!               ('DEF' or Force-Restore soil option)
!               --------------------------------------
!
!*       6.1  Available Deep ice content
!             --------------------------
!
   ZWIM(:) = ( PWGI(:,2) - (PD_G(:,1)/PD_G(:,2)) * PWGI(:,1) )             &
        / (     1.   - (PD_G(:,1)/PD_G(:,2))            )
!
   ZWIM(:) = MAX(0.,ZWIM(:))  ! Just in case of round-off errors
!
!*       6.2  Deep liquid water content
!             -------------------------
!
   ZWM(:)  = ( PWG(:,2) - (PD_G(:,1)/PD_G(:,2)) * PWG(:,1) )                &
        / (     1.  - (PD_G(:,1)/PD_G(:,2))           )
!
!*       6.3    Water freezing
!               --------------
!
! Total soil volumetric heat capacity [J/(m3 K)]:
!
   ZSOILHEATCAP(:) = XCL*XRHOLW*PWG(:,2)  +                           &
                     XCI*XRHOLI*PWGI(:,2) +                           &
                     XSPHSOIL*XDRYWGHT*(1.0-ZWSAT_AVGZ(:))*(1.0-ZWSAT_AVGZ(:))
!
! Soil thickness which corresponds to T2 (m): 2 times the diurnal
! surface temperature wave penetration depth as T2 is the average
! temperature for this layer:
!
   ZTDIURN(:)   = MIN(PD_G(:,2), 4./(ZSOILHEATCAP(:)*PCG(:)))
!
! Effective soil ice penetration depth (m):
!
   ZICEEFF(:)   = (PWGI(:,2)/(PWGI(:,2)+PWG(:,2)))*PD_G(:,2)
!
   IF(HSOILFRZ == 'LWT')THEN
!
! as for the surface layer (above): 
! Note also that if the 'DIF'
! soil option is not in force, then the soil parameters are assumed
! to be homogeneous (in the vertical: thus we use 1st element of 2nd dimension
! of the 2D-soil parameter arrays).
!
      ZMATPOT(:)   = MIN(PMPOTSATZ(:,1), XLMTT*(PTG(:,2)-XTT)/(XG*PTG(:,2)) )
      ZWGMIN(:)    = ZWSAT_AVGZ(:)*( (ZMATPOT(:)/PMPOTSATZ(:,1))**(-1./PBCOEFZ(:,1)) )

      ZMATPOT(:)   = PMPOTSATZ(:,1)*( (PWG(:,2)/ZWSAT_AVGZ(:))**(-PBCOEFZ(:,1)) )
      ZTGMAX(:)    = XLMTT*XTT/(XLMTT - XG* ZMATPOT(:))
   ELSE
      ZWGMIN(:)    = XWGMIN
      ZTGMAX(:)    = XTT
   ENDIF

! Allow freezing by T2 up to a certain depth so that
! T2 energy can not be used to freeze soil water
! at levels sufficiently deep in the soil.
!
   ZFREEZING(:) = 0.0
   WHERE(ZICEEFF <= ZTDIURN)
!
      ZEFFIC(:)    = MAX(0.0,ZWM(:) - XWGMIN)/ZWSAT_AVGZ(:)
      ZFREEZING(:) = MIN( MAX(0.0, ZWM(:) - ZWGMIN(:))*               &
                     (PD_G(:,2)-PD_G(:,1))*XRHOLW,                         &
                     ZKSOIL*ZEFFIC(:)*MAX( ZTGMAX(:) - PTG(:,2) , 0. ) )
   END WHERE
!
!
!*       6.4    Ground Ice melt
!               ---------------
!
   ZEFFIC(:)    = ZWIM(:)/(ZWSAT_AVGZ(:)-XWGMIN)   
   ZICE_MELT(:) = MIN( ZWIM(:)*(PD_G(:,2)-PD_G(:,1))*XRHOLW,             &
                  ZKSOIL*ZEFFIC(:)*MAX( PTG(:,2) - ZTGMAX(:) , 0. ) )
!
!
!*       6.5    Deep-part of deep-soil Ice reservoir evolution
!               ----------------------------------------------
!
   ZWIT(:)   = ZWIM(:) + (PTSTEP/PTAUICE(:))*(1.0-ZPSNG(:))*        &
               ((ZFREEZING(:) - ZICE_MELT(:))/                      &
               (XRHOLW *(PD_G(:,2)-PD_G(:,1))))
!
   ZWIT(:)   = MAX( ZWIT(:) , 0.             )
   ZWIT(:)   = MIN( ZWIT(:) , ZWSAT_AVGZ(:)-XWGMIN)
!
!
!*       6.6    Effect on temperature
!               ---------------------
!
   PTG(:,2) = PTG(:,2) + (ZWIT(:)-ZWIM(:))*XLMTT*PCG(:)*XRHOLW*(PD_G(:,2)-PD_G(:,1))
!
!*       6.7    Add reservoir evolution from surface freezing (WI2 contains WI1)
!               ----------------------------------------------------------------
!
   ZWGI2(:)  = (1.-(PD_G(:,1)/PD_G(:,2)))*ZWIT(:) +  (PD_G(:,1)/PD_G(:,2))*ZWGI1(:)
!
   PDWGI2(:) = ZWGI2(:) - PWGI(:,2)
ENDIF
!
IF (HSNOW_ISBA == 'EBA') THEN
   DEALLOCATE(ZNSP)
ENDIF
!
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ISBA_FLUXES',1,ZHOOK_HANDLE)
END SUBROUTINE ISBA_FLUXES











