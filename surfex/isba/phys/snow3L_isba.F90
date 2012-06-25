!     #######################
      MODULE MODI_SNOW3L_ISBA
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################
!
!
INTERFACE
!
!
SUBROUTINE SNOW3L_ISBA(HISBA, HSNOW_ISBA, HSNOWRES, PTSTEP, PVEGTYPE,                      &
                       PSNOWSWE, PSNOWHEAT, PSNOWRHO, PSNOWALB,                            &
                       PTG, PCG, PCT, PSOILCONDZ,                                          &
                       PPS, PTA, PSW_RAD, PQA, PVMOD, PLW_RAD, PRR, PSR,                   &
                       PRHOA, PUREF, PEXNS, PDIRCOSZW,                                     &
                       PZREF, PZ0NAT, PZ0EFF, PZ0HNAT, PALB, PD_G1,                        &  
                       PTHRUFAL, PGRNDFLUX, PEVAPCOR,                                      &
                       PRNSNOW, PHSNOW, PGFLUXSNOW, PHPSNOW, PLES3L, PLEL3L, PEVAP,        &
                       PUSTARSNOW,                                                         &
                       PPSN, PSRSFC, PRRSFC, PSMELTFLUX,                                   &
                       PEMISNOW, PCDSNOW, PCHSNOW, PSNOWTEMP, PSNOWLIQ, PSNOWDZ, PSNOWHMASS)
!
!*      0.1    declarations of arguments
!
REAL, INTENT(IN)                    :: PTSTEP
!                                      PTSTEP    = time step of the integration
!
REAL, DIMENSION(:,:), INTENT(IN)    :: PVEGTYPE ! fraction of each vegetation
!
CHARACTER(LEN=*),     INTENT(IN)    :: HISBA
!                                      HISBA     = FLAG to use Force-Restore or DIFfusion
!                                      soil heat and mass transfer method
!
CHARACTER(LEN=*),     INTENT(IN)    :: HSNOW_ISBA
!                                      HSNOW_ISBA = FLAG to use SNOW3L or not 
!                                      (or default FR method)
!
CHARACTER(LEN=*),     INTENT(IN)    :: HSNOWRES
!                                      HSNOWRES  = ISBA-SNOW3L turbulant exchange option
!                                      'DEF' = Default: Louis (ISBA: Noilhan and Mahfouf 1996)
!                                      'RIL' = Limit Richarson number under very stable 
!                                              conditions (currently testing)
!
REAL, DIMENSION(:), INTENT(IN)      :: PTG, PD_G1, PCG, PCT, &
                                       PSOILCONDZ
!                                      PTG       = Surface soil temperature (effective 
!                                                  temperature the of layer lying below snow)
!                                      PD_G1     = Assumed first soil layer thickness (m)
!                                                  Used to calculate ground/snow heat flux
!                                      PCG       = area-averaged soil heat capacity [(K m2)/J]
!                                      PCT       = area-averaged surface heat capacity [(K m2)/J]
!                                      PSOILCONDZ= soil thermal conductivity (W m-1 K-1)
!
REAL, DIMENSION(:), INTENT(IN)      :: PPS, PTA, PSW_RAD, PQA,                       &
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
REAL, DIMENSION(:), INTENT(IN)      :: PZREF, PUREF, PEXNS, PDIRCOSZW, PRHOA, PZ0NAT, PZ0EFF, PZ0HNAT, PALB
!                                      PZ0EFF    = roughness length for momentum 
!                                      PZ0NAT    = grid box average roughness length
!                                      PZ0HNAT   = grid box average roughness length for heat
!                                      PZREF     = reference height of the first
!                                                  atmospheric level
!                                      PUREF     = reference height of the wind
!                                      PRHOA     = air density
!                                      PEXNS     = Exner function
!                                      PDIRCOSZW = Cosinus of the angle between the 
!                                                  normal to the surface and the vertical
!                                      PALB      = soil/vegetation albedo
!
REAL, DIMENSION(:), INTENT(IN)      :: PPSN
!                                      PPSN  = Snow cover fraction (total) 
!
REAL, DIMENSION(:), INTENT(INOUT)   :: PSNOWALB
!                                      PSNOWALB = Prognostic surface snow albedo
!                                                 (does not include anything but
!                                                 the actual snow cover)
!
REAL, DIMENSION(:,:), INTENT(INOUT) :: PSNOWHEAT, PSNOWRHO, PSNOWSWE
!                                      PSNOWHEAT = Snow layer(s) heat content (J/m3)
!                                      PSNOWRHO  = Snow layer(s) averaged density (kg/m3)
!                                      PSNOWSWE  = Snow layer(s) liquid Water Equivalent (SWE:kg m-2)
!
!
REAL, DIMENSION(:), INTENT(OUT)     :: PTHRUFAL, PGRNDFLUX, PEVAPCOR, PSNOWHMASS
!                                      PTHRUFAL  = rate that liquid water leaves snow pack: 
!                                                  paritioned into soil infiltration/runoff 
!                                                  by ISBA [kg/(m2 s)]
!                                      PGRNDFLUX = soil/snow interface heat flux (W/m2)
!                                      PEVAPCOR  = evaporation/sublimation correction term:
!                                                  extract any evaporation exceeding the
!                                                  actual snow cover (as snow vanishes)
!                                                  and apply it as a surface soil water
!                                                  sink. [kg/(m2 s)]
!                                      PSNOWHMASS = heat content change due to mass
!                                                   changes in snowpack (J/m2): for budget
!                                                   calculations only.
!
REAL, DIMENSION(:), INTENT(OUT)     :: PRNSNOW, PHSNOW, PGFLUXSNOW, PLES3L, PLEL3L,     &
                                       PHPSNOW, PUSTARSNOW, PEMISNOW, PCDSNOW,          &
                                       PCHSNOW, PEVAP
!                                      PLES3L      = evaporation heat flux from snow (W/m2)
!                                      PLEL3L      = sublimation (W/m2)
!                                      PHPSNOW     = heat release from rainfall (W/m2)
!                                      PRNSNOW     = net radiative flux from snow (W/m2)
!                                      PHSNOW      = sensible heat flux from snow (W/m2)
!                                      PGFLUXSNOW  = net heat flux from snow (W/m2)
!                                      PUSTARSNOW  = friction velocity (m/s)
!                                      PEMISNOW    = snow surface emissivity
!                                      PCDSNOW     = drag coefficient for momentum over snow
!                                      PCHSNOW     = drag coefficient for heat over snow
!                                      PEVAP       = total evaporative flux from snow (kg/m2/s)
!
REAL, DIMENSION(:), INTENT(OUT)     :: PSRSFC, PRRSFC, PSMELTFLUX
!                                      PSRSFC = snow rate on soil/veg surface when SNOW3L in use
!                                      PRRSFC = rain rate on soil/veg surface when SNOW3L in use
!                                      PSMELTFLUX = heat flux from soil/vegetation surface
!                                               to melt thin snow cover when it vanishes (W m-2)
!
REAL, DIMENSION(:,:), INTENT(OUT)   :: PSNOWLIQ, PSNOWTEMP, PSNOWDZ
!                                      PSNOWLIQ  = Snow layer(s) liquid water content (m)
!                                      PSNOWTEMP = Snow layer(s) temperature (m)
!                                      PSNOWDZ   = Snow layer(s) thickness (m)
!
END SUBROUTINE SNOW3L_ISBA
!
!
END INTERFACE
!
!
END MODULE MODI_SNOW3L_ISBA
!     ######spl
SUBROUTINE SNOW3L_ISBA(HISBA, HSNOW_ISBA, HSNOWRES, PTSTEP, PVEGTYPE,                      &
                       PSNOWSWE, PSNOWHEAT, PSNOWRHO, PSNOWALB,                            &
                       PTG, PCG, PCT, PSOILCONDZ,                                          &
                       PPS, PTA, PSW_RAD, PQA, PVMOD, PLW_RAD, PRR, PSR,                   &
                       PRHOA, PUREF, PEXNS, PDIRCOSZW,                                     &
                       PZREF, PZ0NAT, PZ0EFF, PZ0HNAT, PALB, PD_G1,                        &  
                       PTHRUFAL, PGRNDFLUX, PEVAPCOR,                                      &
                       PRNSNOW, PHSNOW, PGFLUXSNOW, PHPSNOW, PLES3L, PLEL3L, PEVAP,        &
                       PUSTARSNOW,                                                         &
                       PPSN, PSRSFC, PRRSFC, PSMELTFLUX,                                   &
                       PEMISNOW, PCDSNOW, PCHSNOW, PSNOWTEMP, PSNOWLIQ, PSNOWDZ, PSNOWHMASS)
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ######################################################################################
!
!!****  *SNOW3L_ISBA*  
!!
!!    PURPOSE
!!    -------
!
!     3-Layer snow scheme option (Boone and Etchevers 1999)
!     This routine is NOT called as snow depth goes below
!     a critical threshold which is vanishingly small.
!     This routine acts as an interface between SNOW3L and ISBA.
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
!!    REFERENCE
!!    ---------
!!
!!    Boone and Etchevers (1999)
!!    Belair (1995)
!!    Noilhan and Planton (1989)
!!    Noilhan and Mahfouf (1996)
!!      
!!    AUTHOR
!!    ------
!!	A. Boone           * Meteo-France *
!!
!!    MODIFICATIONS
!!    -------------
!!      Original        7/99  Boone
!!      Packing added   4/00  Masson & Boone
!!      z0h and snow    2/06  LeMoigne
!!
!!      Modified by B. Decharme  (03/2009): Consistency with Arpege permanent
!!                                          snow/ice treatment
!-------------------------------------------------------------------------------
!
USE MODD_CSTS,       ONLY : XTT, XPI, XDAY, XLMTT
USE MODD_SNOW_PAR,   ONLY : XRHOSMAX_ES, XSNOWDMIN, XRHOSMIN_ES
USE MODD_SURF_PAR,   ONLY : XUNDEF
!
USE MODD_DATA_COVER_PAR, ONLY : NVT_SNOW
!
USE MODI_SNOW3L
!
IMPLICIT NONE
!
!
!
!*      0.1    declarations of arguments
!
REAL, INTENT(IN)                    :: PTSTEP
!                                      PTSTEP    = time step of the integration
!
REAL, DIMENSION(:,:), INTENT(IN)    :: PVEGTYPE ! fraction of each vegetation
!
CHARACTER(LEN=*),     INTENT(IN)    :: HISBA
!                                      HISBA     = FLAG to use Force-Restore or DIFfusion
!                                      soil heat and mass transfer method
!
CHARACTER(LEN=*),     INTENT(IN)    :: HSNOW_ISBA
!                                      HSNOW_ISBA = FLAG to use SNOW3L or not 
!                                      (or default FR method)
!
CHARACTER(LEN=*),     INTENT(IN)    :: HSNOWRES
!                                      HSNOWRES  = ISBA-SNOW3L turbulant exchange option
!                                      'DEF' = Default: Louis (ISBA: Noilhan and Mahfouf 1996)
!                                      'RIL' = Limit Richarson number under very stable 
!                                              conditions (currently testing)
!
REAL, DIMENSION(:), INTENT(IN)      :: PTG, PD_G1, PCG, PCT, &
                                       PSOILCONDZ
!                                      PTG       = Surface soil temperature (effective 
!                                                  temperature the of layer lying below snow)
!                                      PD_G1     = Assumed first soil layer thickness (m)
!                                                  Used to calculate ground/snow heat flux
!                                      PCG       = area-averaged soil heat capacity [(K m2)/J]
!                                      PCT       = area-averaged surface heat capacity [(K m2)/J]
!                                      PSOILCONDZ= soil thermal conductivity (W m-1 K-1)
!
REAL, DIMENSION(:), INTENT(IN)      :: PPS, PTA, PSW_RAD, PQA,                       &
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
REAL, DIMENSION(:), INTENT(IN)      :: PZREF, PUREF, PEXNS, PDIRCOSZW, PRHOA, PZ0NAT, PZ0EFF, PZ0HNAT, PALB
!                                      PZ0EFF    = roughness length for momentum 
!                                      PZ0NAT    = grid box average roughness length
!                                      PZ0HNAT   = grid box average roughness length
!                                      PZREF     = reference height of the first
!                                                  atmospheric level
!                                      PUREF     = reference height of the wind
!                                      PRHOA     = air density
!                                      PEXNS     = Exner function
!                                      PDIRCOSZW = Cosinus of the angle between the 
!                                                  normal to the surface and the vertical
!                                      PALB      = soil/vegetation albedo
!
REAL, DIMENSION(:), INTENT(IN)      :: PPSN
!                                      PPSN  = Snow cover fraction (total) 
!
REAL, DIMENSION(:), INTENT(INOUT)   :: PSNOWALB
!                                      PSNOWALB = Prognostic surface snow albedo
!                                                 (does not include anything but
!                                                 the actual snow cover)
!
REAL, DIMENSION(:,:), INTENT(INOUT) :: PSNOWHEAT, PSNOWRHO, PSNOWSWE
!                                      PSNOWHEAT = Snow layer(s) heat content (J/m3)
!                                      PSNOWRHO  = Snow layer(s) averaged density (kg/m3)
!                                      PSNOWSWE  = Snow layer(s) liquid Water Equivalent (SWE:kg m-2)
!
!
REAL, DIMENSION(:), INTENT(OUT)     :: PTHRUFAL, PGRNDFLUX, PEVAPCOR, PSNOWHMASS
!                                      PTHRUFAL  = rate that liquid water leaves snow pack: 
!                                                  paritioned into soil infiltration/runoff 
!                                                  by ISBA [kg/(m2 s)]
!                                      PGRNDFLUX = soil/snow interface heat flux (W/m2)
!                                      PEVAPCOR  = evaporation/sublimation correction term:
!                                                  extract any evaporation exceeding the
!                                                  actual snow cover (as snow vanishes)
!                                                  and apply it as a surface soil water
!                                                  sink. [kg/(m2 s)]
!                                      PSNOWHMASS = heat content change due to mass
!                                                   changes in snowpack (J/m2): for budget
!                                                   calculations only.
!
REAL, DIMENSION(:), INTENT(OUT)     :: PRNSNOW, PHSNOW, PGFLUXSNOW, PLES3L, PLEL3L,     &
                                       PHPSNOW, PUSTARSNOW, PEMISNOW, PCDSNOW,          &
                                       PCHSNOW, PEVAP
!                                      PLES3L      = evaporation heat flux from snow (W/m2)
!                                      PLEL3L      = sublimation (W/m2)
!                                      PHPSNOW     = heat release from rainfall (W/m2)
!                                      PRNSNOW     = net radiative flux from snow (W/m2)
!                                      PHSNOW      = sensible heat flux from snow (W/m2)
!                                      PGFLUXSNOW  = net heat flux from snow (W/m2)
!                                      PUSTARSNOW  = friciton velocity (m/s)
!                                      PEMISNOW    = snow surface emissivity
!                                      PCDSNOW     = drag coefficient for momentum over snow
!                                      PCHSNOW     = drag coefficient for heat over snow
!                                      PEVAP       = total evaporative flux from snow (kg/m2/s)
!
REAL, DIMENSION(:), INTENT(OUT)     :: PSRSFC, PRRSFC, PSMELTFLUX
!                                      PSRSFC = snow rate on soil/veg surface when SNOW3L in use
!                                      PRRSFC = rain rate on soil/veg surface when SNOW3L in use
!                                      PSMELTFLUX = heat flux from soil/vegetation surface
!                                               to melt thin snow cover when it vanishes (W m-2)
!
REAL, DIMENSION(:,:), INTENT(OUT)   :: PSNOWLIQ, PSNOWTEMP, PSNOWDZ
!                                      PSNOWLIQ  = Snow layer(s) liquid water content (m)
!                                      PSNOWTEMP = Snow layer(s) temperature (m)
!                                      PSNOWDZ   = Snow layer(s) thickness (m)
!
!*      0.2    declarations of local variables
!
INTEGER JWRK                         ! Loop control
!
INTEGER                             :: INLVLS  ! maximum number of snow layers
!
REAL, DIMENSION(SIZE(PTA))          :: ZSRSNOW, ZRRSNOW, ZSOILCOND, ZSNOW, ZSNOWFALL, &
                                       ZSNOWABLAT_DELTA, ZSNOWSWE_1D, ZSNOWD
!                                      ZSOILCOND    = soil thermal conductivity [W/(m K)]
!                                      ZRRSNOW      = rain rate over snow [kg/(m2 s)]
!                                      ZSRSNOW      = snow rate over snow [kg/(m2 s)]
!                                      ZSNOW        = snow depth (m) 
!                                      ZSNOWFALL    = minimum equivalent snow depth
!                                                     for snow falling during the
!                                                     current time step (m)
!                                      ZSNOWABLAT_DELTA = FLAG =1 if snow ablates completely
!                                                     during current time step, else=0
!                                      ZSNOWSWE_1D  = TOTAL snowpack SWE (kg m-2)
!                                      ZSNOWD       = snow depth
!
!*      0.3    declarations of packed  variables
!
INTEGER                            :: ISIZE_SNOW ! number of points where computations are done
LOGICAL, DIMENSION(SIZE(PTA))      :: LMASK      ! indices correspondance between arrays
!
REAL, DIMENSION(SIZE(PSNOWSWE,1),SIZE(PSNOWSWE,2)) ::ZP_SNOWSWE
REAL, DIMENSION(SIZE(PSNOWSWE,1),SIZE(PSNOWSWE,2)) ::ZP_SNOWDZ
REAL, DIMENSION(SIZE(PSNOWSWE,1),SIZE(PSNOWSWE,2)) ::ZP_SNOWRHO
REAL, DIMENSION(SIZE(PSNOWSWE,1),SIZE(PSNOWSWE,2)) ::ZP_SNOWHEAT
REAL, DIMENSION(SIZE(PSNOWSWE,1),SIZE(PSNOWSWE,2)) ::ZP_SNOWTEMP
REAL, DIMENSION(SIZE(PSNOWSWE,1),SIZE(PSNOWSWE,2)) ::ZP_SNOWLIQ
REAL, DIMENSION(SIZE(PTA))                         ::ZP_SNOWALB
REAL, DIMENSION(SIZE(PTA))                         ::ZP_PS
REAL, DIMENSION(SIZE(PTA))                         ::ZP_SRSNOW
REAL, DIMENSION(SIZE(PTA))                         ::ZP_RRSNOW
REAL, DIMENSION(SIZE(PTA))                         ::ZP_PSN3L
REAL, DIMENSION(SIZE(PTA))                         ::ZP_TA
REAL, DIMENSION(SIZE(PTA))                         ::ZP_TG
REAL, DIMENSION(SIZE(PTA))                         ::ZP_SW_RAD
REAL, DIMENSION(SIZE(PTA))                         ::ZP_QA
REAL, DIMENSION(SIZE(PTA))                         ::ZP_VMOD
REAL, DIMENSION(SIZE(PTA))                         ::ZP_LW_RAD
REAL, DIMENSION(SIZE(PTA))                         ::ZP_RHOA
REAL, DIMENSION(SIZE(PTA))                         ::ZP_UREF
REAL, DIMENSION(SIZE(PTA))                         ::ZP_EXNS
REAL, DIMENSION(SIZE(PTA))                         ::ZP_DIRCOSZW
REAL, DIMENSION(SIZE(PTA))                         ::ZP_ZREF
REAL, DIMENSION(SIZE(PTA))                         ::ZP_Z0NAT
REAL, DIMENSION(SIZE(PTA))                         ::ZP_Z0HNAT
REAL, DIMENSION(SIZE(PTA))                         ::ZP_Z0EFF
REAL, DIMENSION(SIZE(PTA))                         ::ZP_ALB
REAL, DIMENSION(SIZE(PTA))                         ::ZP_SOILCOND
REAL, DIMENSION(SIZE(PTA))                         ::ZP_D_G
REAL, DIMENSION(SIZE(PTA))                         ::ZP_THRUFAL
REAL, DIMENSION(SIZE(PTA))                         ::ZP_GRNDFLUX
REAL, DIMENSION(SIZE(PTA))                         ::ZP_EVAPCOR
REAL, DIMENSION(SIZE(PTA))                         ::ZP_RNSNOW
REAL, DIMENSION(SIZE(PTA))                         ::ZP_HSNOW
REAL, DIMENSION(SIZE(PTA))                         ::ZP_GFLUXSNOW
REAL, DIMENSION(SIZE(PTA))                         ::ZP_HPSNOW
REAL, DIMENSION(SIZE(PTA))                         ::ZP_LES3L
REAL, DIMENSION(SIZE(PTA))                         ::ZP_LEL3L
REAL, DIMENSION(SIZE(PTA))                         ::ZP_EVAP
REAL, DIMENSION(SIZE(PTA))                         ::ZP_EMISNOW
REAL, DIMENSION(SIZE(PTA))                         ::ZP_CDSNOW
REAL, DIMENSION(SIZE(PTA))                         ::ZP_CHSNOW
REAL, DIMENSION(SIZE(PTA))                         ::ZP_SNOWHMASS
REAL, DIMENSION(SIZE(PTA))                         ::ZP_VEGTYPE

! - - ---------------------------------------------------
!
!*       0.     Initialize variables:
!               ---------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('SNOW3L_ISBA',0,ZHOOK_HANDLE)
PGRNDFLUX(:)   = 0.0
PTHRUFAL(:)    = 0.0
PEVAPCOR(:)    = 0.0
PLES3L(:)      = 0.0
PLEL3L(:)      = 0.0
PEVAP(:)       = 0.0
PRNSNOW(:)     = 0.0
PHSNOW(:)      = 0.0
PGFLUXSNOW(:)  = 0.0
PHPSNOW(:)     = 0.0
PSNOWHMASS(:)  = 0.0
PUSTARSNOW(:)  = 0.0
PSRSFC(:)      = PSR(:)         ! these are snow and rain rates passed to ISBA,
PRRSFC(:)      = PRR(:)         ! so initialize here if SNOW3L not used:
PSNOWTEMP(:,:) = XTT
PSNOWLIQ(:,:)  = 0.0
PSNOWDZ(:,:)   = 0.0
PEMISNOW(:)    = 1.0
PSMELTFLUX(:)  = 0.0
PCDSNOW(:)     = 0.0
!
ZSNOWSWE_1D(:) = 0.0
ZSOILCOND(:)   = 0.0
ZSRSNOW(:)     = 0.0
ZRRSNOW(:)     = 0.0
ZSNOW(:)       = 0.0
ZSNOWFALL(:)   = 0.0
ZSNOWABLAT_DELTA(:) = 0.0
!
INLVLS         = SIZE(PSNOWSWE(:,:),2)                         
!
!
! Use ISBA-SNOW3L or NOT: NOTE that if explicit soil diffusion method in use,
! then *must* use explicit snow model:
!
IF(HSNOW_ISBA=='3-L' .OR. HISBA == 'DIF')THEN
!
! - Snow and rain falling onto the 3-L grid space:
!
   ZSRSNOW(:)        = PSR(:)
   ZRRSNOW(:)        = PPSN(:)*PRR(:)
   PSRSFC(:)         = 0.0
   PRRSFC(:)         = PRR(:) - ZRRSNOW(:)
!
   ZSNOWFALL(:)      = ZSRSNOW(:)*PTSTEP/XRHOSMAX_ES    ! maximum possible snowfall depth (m)
!
   IF(HISBA == 'DIF')THEN
      ZSOILCOND(:)   = PSOILCONDZ(:)
   ELSE
!
! - Soil thermal conductivity
!   is implicit in Force-Restore soil method, so it
!   must be backed-out of surface thermal coefficients
!   (Etchevers and Martin 1997):
!
      ZSOILCOND(:)    = 4.*XPI/( PCG(:)*PCG(:)*XDAY/(PD_G1(:)*PCT(:)) )

   ENDIF
!
! Calculate preliminary snow depth (m)
!
   ZSNOW(:)       = 0.
   ZSNOWSWE_1D(:) = 0.
   DO JWRK=1,SIZE(PSNOWSWE,2)
     ZSNOW(:)           = ZSNOW(:)       + PSNOWSWE(:,JWRK)/PSNOWRHO(:,JWRK)
     ZSNOWSWE_1D(:)     = ZSNOWSWE_1D(:) + PSNOWSWE(:,JWRK)
   END DO
!
! ===============================================================
! === Packing: Only call snow model when there is snow on the surface
!              exceeding a minimum threshold OR if the equivalent
!              snow depth falling during the current time step exceeds 
!              this limit.
!
!
! counts the number of points where the computations will be made
!
!

LMASK(:)=.FALSE.
WHERE( (ZSNOW(:)     >= XSNOWDMIN) .OR.  (ZSNOWFALL(:) >= XSNOWDMIN) )
  LMASK(:)=.TRUE.
END WHERE
ISIZE_SNOW = COUNT( LMASK)


IF (ISIZE_SNOW>0)  THEN
!
!
! pack the variables
!
  DO JWRK=1,INLVLS
    ZP_SNOWSWE (:,JWRK)=PACK_REAL(PSNOWSWE (:,JWRK),LMASK)
    ZP_SNOWRHO (:,JWRK)=PACK_REAL(PSNOWRHO (:,JWRK),LMASK)
    ZP_SNOWHEAT(:,JWRK)=PACK_REAL(PSNOWHEAT(:,JWRK),LMASK)
    ZP_SNOWTEMP(:,JWRK)=PACK_REAL(PSNOWTEMP(:,JWRK),LMASK)
    ZP_SNOWLIQ (:,JWRK)=PACK_REAL(PSNOWLIQ (:,JWRK),LMASK)
    ZP_SNOWDZ  (:,JWRK)=PACK_REAL(PSNOWDZ  (:,JWRK),LMASK)
  ENDDO
  ZP_SNOWALB (:)=PACK_REAL(PSNOWALB (:),LMASK)
  ZP_PS      (:)=PACK_REAL(PPS      (:),LMASK)
  ZP_SRSNOW  (:)=PACK_REAL(ZSRSNOW  (:),LMASK)
  ZP_RRSNOW  (:)=PACK_REAL(ZRRSNOW  (:),LMASK)
  ZP_PSN3L   (:)=PACK_REAL(PPSN     (:),LMASK)
  ZP_TA      (:)=PACK_REAL(PTA      (:),LMASK)
  ZP_TG      (:)=PACK_REAL(PTG      (:),LMASK)
  ZP_SW_RAD  (:)=PACK_REAL(PSW_RAD  (:),LMASK)
  ZP_QA      (:)=PACK_REAL(PQA      (:),LMASK)
  ZP_VMOD    (:)=PACK_REAL(PVMOD    (:),LMASK)
  ZP_LW_RAD  (:)=PACK_REAL(PLW_RAD  (:),LMASK)
  ZP_RHOA    (:)=PACK_REAL(PRHOA    (:),LMASK)
  ZP_UREF    (:)=PACK_REAL(PUREF    (:),LMASK)
  ZP_EXNS    (:)=PACK_REAL(PEXNS    (:),LMASK)
  ZP_DIRCOSZW(:)=PACK_REAL(PDIRCOSZW(:),LMASK)
  ZP_ZREF    (:)=PACK_REAL(PZREF    (:),LMASK)
  ZP_Z0NAT   (:)=PACK_REAL(PZ0NAT   (:),LMASK)
  ZP_Z0HNAT  (:)=PACK_REAL(PZ0HNAT  (:),LMASK)
  ZP_Z0EFF   (:)=PACK_REAL(PZ0EFF   (:),LMASK)
  ZP_ALB     (:)=PACK_REAL(PALB     (:),LMASK)
  ZP_SOILCOND(:)=PACK_REAL(ZSOILCOND(:),LMASK)
  ZP_D_G     (:)=PACK_REAL(PD_G1    (:),LMASK)
!  
  ZP_VEGTYPE (:)=PACK_REAL(PVEGTYPE (:,NVT_SNOW),LMASK)

! ===
! ===============================================================
! conversion of snow heat from J/m3 into J/m2
  WHERE(ZP_SNOWSWE(1:ISIZE_SNOW,1:INLVLS)>0.)                             &
  ZP_SNOWHEAT(1:ISIZE_SNOW,1:INLVLS) = ZP_SNOWHEAT(1:ISIZE_SNOW,1:INLVLS) &
                                     / ZP_SNOWRHO (1:ISIZE_SNOW,1:INLVLS) &
                                     * ZP_SNOWSWE (1:ISIZE_SNOW,1:INLVLS)
! ===============================================================
!
!
!
! Call ISBA-SNOW3L model:  
!   
   CALL SNOW3L(HSNOWRES,                                                        &
           ZP_SNOWSWE(1:ISIZE_SNOW,1:INLVLS),ZP_SNOWRHO(1:ISIZE_SNOW,1:INLVLS), &
           ZP_SNOWHEAT(1:ISIZE_SNOW,1:INLVLS),ZP_SNOWALB(1:ISIZE_SNOW),         & 
           PTSTEP,ZP_PS(1:ISIZE_SNOW),ZP_SRSNOW(1:ISIZE_SNOW),                  &
           ZP_RRSNOW(1:ISIZE_SNOW),ZP_PSN3L(1:ISIZE_SNOW),                      &   
           ZP_TA(1:ISIZE_SNOW),ZP_TG(1:ISIZE_SNOW),                             &
           ZP_SW_RAD(1:ISIZE_SNOW),ZP_QA(1:ISIZE_SNOW),                         &
           ZP_VMOD(1:ISIZE_SNOW),ZP_LW_RAD(1:ISIZE_SNOW),                       &
           ZP_RHOA(1:ISIZE_SNOW), ZP_UREF(1:ISIZE_SNOW),                        &
           ZP_EXNS(1:ISIZE_SNOW),ZP_DIRCOSZW(1:ISIZE_SNOW),                     &  
           ZP_ZREF(1:ISIZE_SNOW),ZP_Z0NAT(1:ISIZE_SNOW),                        &
           ZP_Z0EFF(1:ISIZE_SNOW),ZP_Z0HNAT(1:ISIZE_SNOW),                      &
           ZP_ALB(1:ISIZE_SNOW), ZP_SOILCOND(1:ISIZE_SNOW),                     &
           ZP_D_G(1:ISIZE_SNOW), ZP_SNOWLIQ(1:ISIZE_SNOW,1:INLVLS),             &
           ZP_SNOWTEMP(1:ISIZE_SNOW,1:INLVLS), ZP_SNOWDZ(1:ISIZE_SNOW,1:INLVLS),&
           ZP_THRUFAL(1:ISIZE_SNOW),                                            &
           ZP_GRNDFLUX(1:ISIZE_SNOW),ZP_EVAPCOR(1:ISIZE_SNOW),                  &  
           ZP_RNSNOW(1:ISIZE_SNOW),ZP_HSNOW(1:ISIZE_SNOW),                      &
           ZP_GFLUXSNOW(1:ISIZE_SNOW), ZP_HPSNOW(1:ISIZE_SNOW),                 &
           ZP_LES3L(1:ISIZE_SNOW),                                              &
           ZP_LEL3L(1:ISIZE_SNOW), ZP_EVAP(1:ISIZE_SNOW),                       &
           ZP_EMISNOW(1:ISIZE_SNOW),                                            &
           ZP_CDSNOW(1:ISIZE_SNOW),ZP_CHSNOW(1:ISIZE_SNOW),                     &
           ZP_SNOWHMASS(1:ISIZE_SNOW),ZP_VEGTYPE (1:ISIZE_SNOW)                 )  

!
! ===============================================================
! conversion of snow heat from J/m2 into J/m3
  WHERE(ZP_SNOWSWE(1:ISIZE_SNOW,1:INLVLS)>0.)                             &
  ZP_SNOWHEAT(1:ISIZE_SNOW,1:INLVLS) = ZP_SNOWHEAT(1:ISIZE_SNOW,1:INLVLS) &
                                     * ZP_SNOWRHO (1:ISIZE_SNOW,1:INLVLS) &
                                     / ZP_SNOWSWE (1:ISIZE_SNOW,1:INLVLS)
! ===============================================================
! === Packing:
!
! unpack variables
!
  DO JWRK=1,INLVLS
    PSNOWSWE  (:,JWRK) = UNPACK_REAL(ZP_SNOWSWE  (:,JWRK),LMASK,PSNOWSWE  (:,JWRK))
    PSNOWRHO  (:,JWRK) = UNPACK_REAL(ZP_SNOWRHO  (:,JWRK),LMASK,PSNOWRHO  (:,JWRK))
    PSNOWHEAT (:,JWRK) = UNPACK_REAL(ZP_SNOWHEAT (:,JWRK),LMASK,PSNOWHEAT (:,JWRK))
    PSNOWTEMP (:,JWRK) = UNPACK_REAL(ZP_SNOWTEMP (:,JWRK),LMASK,PSNOWTEMP (:,JWRK))
    PSNOWLIQ  (:,JWRK) = UNPACK_REAL(ZP_SNOWLIQ  (:,JWRK),LMASK,PSNOWLIQ  (:,JWRK))
    PSNOWDZ   (:,JWRK) = UNPACK_REAL(ZP_SNOWDZ   (:,JWRK),LMASK,PSNOWDZ   (:,JWRK))
  ENDDO

  PSNOWALB  (:)   = UNPACK_REAL(ZP_SNOWALB  (:),LMASK,PSNOWALB  )
  PTHRUFAL  (:)   = UNPACK_REAL(ZP_THRUFAL  (:),LMASK,PTHRUFAL  )
  PGRNDFLUX (:)   = UNPACK_REAL(ZP_GRNDFLUX (:),LMASK,PGRNDFLUX )
  PEVAPCOR  (:)   = UNPACK_REAL(ZP_EVAPCOR  (:),LMASK,PEVAPCOR  )
  PRNSNOW   (:)   = UNPACK_REAL(ZP_RNSNOW   (:),LMASK,PRNSNOW   )
  PHSNOW    (:)   = UNPACK_REAL(ZP_HSNOW    (:),LMASK,PHSNOW    )
  PGFLUXSNOW(:)   = UNPACK_REAL(ZP_GFLUXSNOW(:),LMASK,PGFLUXSNOW)
  PHPSNOW   (:)   = UNPACK_REAL(ZP_HPSNOW   (:),LMASK,PHPSNOW   )
  PLES3L    (:)   = UNPACK_REAL(ZP_LES3L    (:),LMASK,PLES3L    )
  PLEL3L    (:)   = UNPACK_REAL(ZP_LEL3L    (:),LMASK,PLEL3L    )
  PEVAP     (:)   = UNPACK_REAL(ZP_EVAP     (:),LMASK,PEVAP     )
  PEMISNOW  (:)   = UNPACK_REAL(ZP_EMISNOW  (:),LMASK,PEMISNOW  )
  PCDSNOW   (:)   = UNPACK_REAL(ZP_CDSNOW   (:),LMASK,PCDSNOW   )
  PCHSNOW   (:)   = UNPACK_REAL(ZP_CHSNOW   (:),LMASK,PCHSNOW   )
  PSNOWHMASS(:)   = UNPACK_REAL(ZP_SNOWHMASS(:),LMASK,PSNOWHMASS)

ENDIF
!
! ===
! ===============================================================
!
!
!
! Output conversions/diagnostics:
!
   PUSTARSNOW(:)     = SQRT(PCDSNOW(:)*PVMOD(:)**2)
!
!
! - Remove trace amounts of snow and reinitialize snow prognostic variables
!   if snow cover is ablated:
!
   ZSNOWABLAT_DELTA(:)    = 0.0
   ZSNOWD(:) = 0.
   DO JWRK=1,SIZE(PSNOWSWE,2)
     ZSNOWD(:) = ZSNOWD(:) + PSNOWSWE(:,JWRK)/PSNOWRHO(:,JWRK)
   END DO
   WHERE(ZSNOWD(:) < XSNOWDMIN*1.1)
      PTHRUFAL(:)         = ZSNOWSWE_1D(:)/PTSTEP + PSR(:) ! kg m-2 s-1   Conserve mass
      PSMELTFLUX(:)       = -PTHRUFAL(:)*XLMTT             ! W m-2        Conserve Energy
      PLEL3L(:)           = 0.0
      PLES3L(:)           = 0.0
      PEVAP(:)            = 0.0
      PSRSFC(:)           = 0.0
      PRRSFC(:)           = PRR(:)
      ZSRSNOW(:)          = 0.0 
      ZRRSNOW(:)          = 0.0
      ZSNOWABLAT_DELTA(:) = 1.0
      PSNOWALB(:)         = XUNDEF
   END WHERE

   DO JWRK=1,INLVLS
      PSNOWSWE(:,JWRK)  = (1.0-ZSNOWABLAT_DELTA(:))*PSNOWSWE(:,JWRK)

      PSNOWHEAT(:,JWRK) = (1.0-ZSNOWABLAT_DELTA(:))*PSNOWHEAT(:,JWRK)

      PSNOWRHO(:,JWRK)  = (1.0-ZSNOWABLAT_DELTA(:))*PSNOWRHO(:,JWRK)  + &
                          ZSNOWABLAT_DELTA(:)*XRHOSMIN_ES

      PSNOWTEMP(:,JWRK) = (1.0-ZSNOWABLAT_DELTA(:))*PSNOWTEMP(:,JWRK) + &
                          ZSNOWABLAT_DELTA(:)*XTT

      PSNOWLIQ(:,JWRK)  = (1.0-ZSNOWABLAT_DELTA(:))*PSNOWLIQ(:,JWRK)

      PSNOWDZ(:,JWRK)   = (1.0-ZSNOWABLAT_DELTA(:))*PSNOWDZ(:,JWRK)
   ENDDO
!
! ===
! ===============================================================
!
!
ENDIF
!
!---------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SNOW3L_ISBA',1,ZHOOK_HANDLE)
CONTAINS
!---------------------------------------------------------------
!  ##########################################################
   FUNCTION PACK_REAL(PTAB,GMASK)
   !-------------------------------------------------------------------------------
   !
   REAL,    DIMENSION(:),         INTENT(IN)     :: PTAB ! Input array to pack
   LOGICAL, DIMENSION(:),         INTENT(IN)     :: GMASK! Mask used to pack
   REAL, DIMENSION(SIZE(PTAB))                   :: PACK_REAL ! Output array (packed)
   !
   INTEGER JWRK,ICOMPT
   !----------------------------------------------------------------------------------------------
   !
   !
   ! initialize output array
   REAL(KIND=JPRB) :: ZHOOK_HANDLE
   IF (LHOOK) CALL DR_HOOK('SNOW3L_ISBA:PACK_REAL',0,ZHOOK_HANDLE)
   PACK_REAL(:)=0.
   ICOMPT=0
   !
   DO JWRK=1,SIZE(PTAB)
       IF (GMASK(JWRK)) THEN
             ICOMPT           =ICOMPT+1
             PACK_REAL(ICOMPT)=PTAB(JWRK)
        ENDIF
   END DO
   !
   IF (LHOOK) CALL DR_HOOK('SNOW3L_ISBA:PACK_REAL',1,ZHOOK_HANDLE)
   END FUNCTION PACK_REAL
!
!  ##########################################################
   FUNCTION UNPACK_REAL(PTAB,GMASK,PFIELD)
   !
   REAL,    DIMENSION(:),         INTENT(IN)     :: PTAB   ! Input array to unpack
   REAL,    DIMENSION(:),         INTENT(IN)     :: PFIELD ! Default Array used to fill it up
   LOGICAL, DIMENSION(:),         INTENT(IN)     :: GMASK! Mask used to unpack
   REAL, DIMENSION(SIZE(PTAB))                   :: UNPACK_REAL ! Output array (unpacked)
   !
   INTEGER JWRK,ICOMPT
   !----------------------------------------------------------------------------------------------
   !
   ! initialize output array
   REAL(KIND=JPRB) :: ZHOOK_HANDLE
   IF (LHOOK) CALL DR_HOOK('SNOW3L_ISBA:UNPACK_REAL',0,ZHOOK_HANDLE)
   UNPACK_REAL(:)=PFIELD(:)
   ICOMPT=0
   !
   DO JWRK=1,SIZE(PTAB)
       IF (GMASK(JWRK)) THEN
             ICOMPT             =ICOMPT+1
             UNPACK_REAL(JWRK)=PTAB(ICOMPT)
        ENDIF
   END DO
   !
   !----------------------------------------------------------------------------------------------
   !
   IF (LHOOK) CALL DR_HOOK('SNOW3L_ISBA:UNPACK_REAL',1,ZHOOK_HANDLE)
   END FUNCTION UNPACK_REAL
!
!---------------------------------------------------------------
!
END SUBROUTINE SNOW3L_ISBA












