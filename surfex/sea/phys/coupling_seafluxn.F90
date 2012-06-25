!     ###############################################################################
SUBROUTINE COUPLING_SEAFLUX_n(HPROGRAM, HCOUPLING,                                         &
               PTSTEP, KYEAR, KMONTH, KDAY, PTIME, KI, KSV, KSW, PTSUN, PZENITH, PAZIM,    &
               PZREF, PUREF, PZS, PU, PV, PQA, PTA, PRHOA, PSV, PCO2, HSV,                 &
               PRAIN, PSNOW, PLW, PDIR_SW, PSCA_SW, PSW_BANDS, PPS, PPA,                   &
               PSFTQ, PSFTH, PSFTS, PSFCO2, PSFU, PSFV,                                    &
               PTRAD, PDIR_ALB, PSCA_ALB, PEMIS,                                           &
               PPEW_A_COEF, PPEW_B_COEF,                                                   &
               PPET_A_COEF, PPEQ_A_COEF, PPET_B_COEF, PPEQ_B_COEF,                         &
               HTEST                                                                       )
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ###############################################################################
!
!!****  *COUPLING_SEAFLUX_n * - Driver of the WATER_FLUX scheme for sea   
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
!!      Original    01/2004
!!      Modified    01/2006 : sea flux parameterization.
!!      Modified    09/2006 : P. Tulet Introduce Sea salt aerosol Emission/Deposition
!!      Modified    03/2009 : B. Decharme SST could change during a run => ALB and EMIS 
!!---------------------------------------------------------------------
!
USE MODD_CSTS,       ONLY : XRD, XCPD, XP00, XLVTT
USE MODD_SURF_PAR,   ONLY : XUNDEF
USE MODD_WATER_PAR,  ONLY : XALBWAT, XEMISWAT, XALBSCA_WAT
USE MODD_SNOW_PAR,   ONLY : XANSMAX, XEMISSN
!
USE MODD_DATA_SEAFLUX_n,  ONLY : LSST_DATA
USE MODD_SEAFLUX_n,  ONLY : XSST, XZ0, XDIR_ALB, XSCA_ALB, XEMIS, TTIME, &
                            CSEA_ALB, CSEA_FLUX, LPWG, LPRECIP, LPWEBB
USE MODD_OCEAN_n, ONLY : LMERCATOR                            
USE MODD_CH_SEAFLUX_n, ONLY : CSV, CCH_DRY_DEP, XDEP, NBEQ, NSV_CHSBEG, NSV_CHSEND,&
                              NSV_DSTBEG, NSV_DSTEND, NAEREQ, NDSTEQ, NSLTEQ, &
                              NSV_AERBEG, NSV_AEREND, NSV_SLTBEG, NSV_SLTEND
!
USE MODE_DST_SURF
USE MODD_DST_SURF, ONLY : JORDER, XEMISSIG_INI, XEMISRADIUS_INI, NDSTMDE
!
USE MODI_WATER_FLUX
USE MODI_MR98
USE MODI_UNITFP_SEAFLUX
USE MODI_COARE30_SEAFLUX
USE MODI_ADD_FORECAST_TO_DATE_SURF
USE MODI_MOD1D_n
USE MODI_DIAG_INLINE_SEAFLUX_n
USE MODI_ALBEDO_TA96
USE MODI_CH_AER_DEP
USE MODI_CH_DEP_WATER
USE MODI_DST_DEP
USE MODI_SLT_DEP
USE MODI_SST_UPDATE
USE MODE_DST_SURF
USE MODE_SLT_SURF
USE MODD_DST_SURF, ONLY : JORDER, XEMISSIG_INI, XEMISRADIUS_INI, NDSTMDE
USE MODD_SLT_SURF, ONLY : JORDER_SLT, XEMISSIG_INI_SLT, XEMISRADIUS_INI_SLT, NSLTMDE
USE MODD_DST_n,    ONLY: XEMISRADIUS,XEMISSIG
USE MODD_SLT_n,    ONLY: XEMISRADIUS_SLT,XEMISSIG_SLT
! 
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
CHARACTER(LEN=6),    INTENT(IN)  :: HPROGRAM  ! program calling surf. schemes
CHARACTER(LEN=1),    INTENT(IN)  :: HCOUPLING ! type of coupling
                                              ! 'E' : explicit
                                              ! 'I' : implicit
INTEGER,             INTENT(IN)  :: KYEAR     ! current year (UTC)
INTEGER,             INTENT(IN)  :: KMONTH    ! current month (UTC)
INTEGER,             INTENT(IN)  :: KDAY      ! current day (UTC)
REAL,                INTENT(IN)  :: PTIME     ! current time since midnight (UTC, s)
INTEGER,             INTENT(IN)  :: KI        ! number of points
INTEGER,             INTENT(IN)  :: KSV       ! number of scalars
INTEGER,             INTENT(IN)  :: KSW       ! number of short-wave spectral bands
REAL, DIMENSION(KI), INTENT(IN)  :: PTSUN     ! solar time                    (s from midnight)
REAL,                INTENT(IN)  :: PTSTEP    ! atmospheric time-step                 (s)
REAL, DIMENSION(KI), INTENT(INOUT)  :: PZREF     ! height of T,q forcing                 (m)
REAL, DIMENSION(KI), INTENT(INOUT)  :: PUREF     ! height of wind forcing                (m)
!
REAL, DIMENSION(KI), INTENT(INOUT)  :: PTA       ! air temperature forcing               (K)
REAL, DIMENSION(KI), INTENT(IN)  :: PQA       ! air humidity forcing                  (kg/m3)
REAL, DIMENSION(KI), INTENT(INOUT)  :: PRHOA     ! air density                           (kg/m3)
REAL, DIMENSION(KI,KSV),INTENT(IN) :: PSV     ! scalar variables
!                                             ! chemistry:   first char. in HSV: '#'  (molecule/m3)
!                                             !
CHARACTER(LEN=6), DIMENSION(KSV),INTENT(IN):: HSV  ! name of all scalar variables
REAL, DIMENSION(KI), INTENT(IN)  :: PU        ! zonal wind                            (m/s)
REAL, DIMENSION(KI), INTENT(IN)  :: PV        ! meridian wind                         (m/s)
REAL, DIMENSION(KI,KSW),INTENT(IN) :: PDIR_SW ! direct  solar radiation (on horizontal surf.)
!                                             !                                       (W/m2)
REAL, DIMENSION(KI,KSW),INTENT(IN) :: PSCA_SW ! diffuse solar radiation (on horizontal surf.)
!                                             !                                       (W/m2)
REAL, DIMENSION(KSW),INTENT(IN)  :: PSW_BANDS ! mean wavelength of each shortwave band (m)
REAL, DIMENSION(KI), INTENT(IN)  :: PZENITH   ! zenithal angle       (radian from the vertical)
REAL, DIMENSION(KI), INTENT(IN)  :: PAZIM     ! azimuthal angle      (radian from North, clockwise)
REAL, DIMENSION(KI), INTENT(IN)  :: PLW       ! longwave radiation (on horizontal surf.)
!                                             !                                       (W/m2)
REAL, DIMENSION(KI), INTENT(INOUT)  :: PPS       ! pressure at atmospheric model surface (Pa)
REAL, DIMENSION(KI), INTENT(IN)  :: PPA       ! pressure at forcing level             (Pa)
REAL, DIMENSION(KI), INTENT(IN)  :: PZS       ! atmospheric model orography           (m)
REAL, DIMENSION(KI), INTENT(IN)  :: PCO2      ! CO2 concentration in the air          (kg/m3)
REAL, DIMENSION(KI), INTENT(INOUT)  :: PSNOW     ! snow precipitation                    (kg/m2/s)
REAL, DIMENSION(KI), INTENT(INOUT)  :: PRAIN     ! liquid precipitation                  (kg/m2/s)
!
!
REAL, DIMENSION(KI), INTENT(OUT) :: PSFTH     ! flux of heat                          (W/m2)
REAL, DIMENSION(KI), INTENT(OUT) :: PSFTQ     ! flux of water vapor                   (kg/m2/s)
REAL, DIMENSION(KI), INTENT(OUT) :: PSFU      ! zonal momentum flux                   (Pa)
REAL, DIMENSION(KI), INTENT(OUT) :: PSFV      ! meridian momentum flux                (Pa)
REAL, DIMENSION(KI), INTENT(OUT) :: PSFCO2    ! flux of CO2                           (kg/m2/s)
REAL, DIMENSION(KI,KSV),INTENT(OUT):: PSFTS   ! flux of scalar var.                   (kg/m2/s)
!
REAL, DIMENSION(KI), INTENT(OUT) :: PTRAD     ! radiative temperature                 (K)
REAL, DIMENSION(KI,KSW),INTENT(OUT):: PDIR_ALB! direct albedo for each spectral band  (-)
REAL, DIMENSION(KI,KSW),INTENT(OUT):: PSCA_ALB! diffuse albedo for each spectral band (-)
REAL, DIMENSION(KI), INTENT(OUT) :: PEMIS     ! emissivity                            (-)
!
REAL, DIMENSION(KI), INTENT(IN) :: PPEW_A_COEF! implicit coefficients
REAL, DIMENSION(KI), INTENT(IN) :: PPEW_B_COEF! needed if HCOUPLING='I'
REAL, DIMENSION(KI), INTENT(IN) :: PPET_A_COEF
REAL, DIMENSION(KI), INTENT(IN) :: PPEQ_A_COEF
REAL, DIMENSION(KI), INTENT(IN) :: PPET_B_COEF
REAL, DIMENSION(KI), INTENT(IN) :: PPEQ_B_COEF
CHARACTER(LEN=2),    INTENT(IN) :: HTEST ! must be equal to 'OK'
!
!*      0.2    declarations of local variables
!
INTEGER                     :: ISWB   ! number of shortwave spectral bands
INTEGER                     :: JSWB   ! loop counter on shortwave spectral bands
!         
REAL, DIMENSION(SIZE(PTA))  :: ZEXNA  ! Exner function at forcing level
REAL, DIMENSION(SIZE(PTA))  :: ZEXNS  ! Exner function at surface level
REAL, DIMENSION(SIZE(PTA))  :: ZWIND  ! Wind
!
REAL, DIMENSION(SIZE(PTA))  :: ZCD    ! Drag coefficient
REAL, DIMENSION(SIZE(PTA))  :: ZCDN   ! Neutral Drag coefficient
REAL, DIMENSION(SIZE(PTA))  :: ZCH    ! Heat transfer coefficient
REAL, DIMENSION(SIZE(PTA))  :: ZCE    ! Vaporization heat transfer coefficient
REAL, DIMENSION(SIZE(PTA))  :: ZRI    ! Richardson number
REAL, DIMENSION(SIZE(PTA))  :: ZHU    ! Near surface relative humidity
REAL, DIMENSION(SIZE(PTA))  :: ZRESA_SEA  ! aerodynamical resistance
REAL, DIMENSION(SIZE(PTA))  :: ZUSTAR ! friction velocity (m/s)
REAL, DIMENSION(SIZE(PTA))  :: ZZ0H   ! heat roughness length over sea
REAL, DIMENSION(SIZE(PTA))  :: ZQSAT  ! humidity at saturation
REAL, DIMENSION(SIZE(PTA))  :: ZQA    ! specific humidity (kg/kg)

INTEGER                     :: ISLT   ! number of sea salt variable
REAL, DIMENSION(NDSTMDE)    :: ZEMISRADIUS   ! Dust emission radius (um)
REAL, DIMENSION(NDSTMDE)    :: ZEMISSIG      ! Dust emission standard deviation
INTEGER                     :: JMODE_IDX, JMODE ! loop index
!-------------------------------------------------------------------------------------
! Preliminaries:
!-------------------------------------------------------------------------------------
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('COUPLING_SEAFLUX_N',0,ZHOOK_HANDLE)
IF (HTEST/='OK') THEN
  CALL ABOR1_SFX('COUPLING_SEAFLUXN: FATAL ERROR DURING ARGUMENT TRANSFER')        
END IF
!-------------------------------------------------------------------------------------
ZCD (:) = XUNDEF    
ZCDN(:) = XUNDEF
ZCH (:) = XUNDEF
ZCE (:) = XUNDEF
ZRI (:) = XUNDEF
!-------------------------------------------------------------------------------------
!
ZEXNS(:)     = (PPS(:)/XP00)**(XRD/XCPD)
ZEXNA(:)     = (PPA(:)/XP00)**(XRD/XCPD)
!
ZWIND(:) = SQRT(PU(:)**2+PV(:)**2)
!
PSFTS(:,:) = 0.
!
ZHU = 1.
!
ZQA(:) = PQA(:) / PRHOA(:)
!
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! update sea surface temperature
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
!
IF (LSST_DATA) CALL SST_UPDATE(XSST, TTIME)
!
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! Time evolution
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
!
TTIME%TIME = TTIME%TIME + PTSTEP
CALL ADD_FORECAST_TO_DATE_SURF(TTIME%TDATE%YEAR,TTIME%TDATE%MONTH,TTIME%TDATE%DAY,TTIME%TIME)
!
!--------------------------------------------------------------------------------------
! Fluxes over water according to Charnock formulae
!--------------------------------------------------------------------------------------
!
!
SELECT CASE (CSEA_FLUX)
  CASE ('DIRECT')
    CALL WATER_FLUX(XZ0,                                            &
                    PTA, ZEXNA, PRHOA, XSST, ZEXNS, ZQA, PRAIN,     &
                    PSNOW,                                          &
                    ZWIND, PZREF, PUREF,                            &
                    PPS, ZQSAT,                                     &
                    PSFTH, PSFTQ, ZUSTAR,                           &
                    ZCD, ZCDN, ZCH, ZRI, ZRESA_SEA, ZZ0H            )
  CASE ('ITERAT')
    CALL MR98      (XZ0,                                            &
                    PTA, ZEXNA, PRHOA, XSST, ZEXNS, ZQA,            &
                    ZWIND, PZREF, PUREF,                            &
                    PPS, ZQSAT,                                     &
                    PSFTH, PSFTQ, ZUSTAR,                           &
                    ZCD, ZCDN, ZCH, ZRI, ZRESA_SEA, ZZ0H            )

  CASE ('ECUME ')
    CALL UNITFP_SEAFLUX     (XZ0,                                   &
                    PTA, ZEXNA ,PRHOA, XSST, ZEXNS, ZQA,            &
                    ZWIND, PZREF, PUREF,                            &
                    PPS, ZQSAT,                                     &
                    PSFTH, PSFTQ, ZUSTAR,                           &
                    ZCD, ZCDN, ZCH, ZCE, ZRI, ZRESA_SEA, PRAIN,     &
                    PSNOW, ZZ0H)

  CASE ('COARE3')
    CALL COARE30_SEAFLUX    (XZ0,                                   &
                    PTA, ZEXNA ,PRHOA, XSST, ZEXNS, ZQA,            &
                    ZWIND, PZREF, PUREF,                            &
                    PPS, ZQSAT,                                     &
                    PSFTH, PSFTQ, ZUSTAR,                           &
                    ZCD, ZCDN, ZCH, ZCE, ZRI, ZRESA_SEA, PRAIN,     &
                    PSNOW, ZZ0H)
END SELECT
!                
!-------------------------------------------------------------------------------------
! Outputs:
!-------------------------------------------------------------------------------------
!
! Momentum fluxes
!
PSFU = 0.
PSFV = 0.
WHERE (ZWIND(:)>0.)
  PSFU(:) = - PRHOA(:) * ZUSTAR(:)**2 * PU(:) / ZWIND(:)
  PSFV(:) = - PRHOA(:) * ZUSTAR(:)**2 * PV(:) / ZWIND(:)
END WHERE
!
! CO2 flux
!
PSFCO2(:)       =  0.0    !! Assumes no emission over oceans !!!!!
!
!radiative properties
!
ISWB = SIZE(PSW_BANDS)
!
IF (CSEA_ALB=='UNIF') THEN
!* uniform albedo
  WHERE (XSST(:)>XTT-2.)
  !* open water
    XDIR_ALB  (:) = XALBWAT
    XSCA_ALB  (:) = XALBWAT
    XEMIS     (:) = XEMISWAT
  ELSEWHERE
  !* sea ice
    XDIR_ALB(:) = XANSMAX
    XSCA_ALB(:) = XANSMAX
    XEMIS   (:) = XEMISSN
  END WHERE
!
ELSE IF (CSEA_ALB=='TA96') THEN
!* Taylor et al 1996
  WHERE (XSST(:)>XTT-2.)
  !* open water
    XDIR_ALB  (:) = ALBEDO_TA96(PZENITH(:))
    XSCA_ALB  (:) = XALBSCA_WAT
    XEMIS     (:) = XEMISWAT
  ELSEWHERE
  !* sea ice
    XDIR_ALB(:) = XANSMAX
    XSCA_ALB(:) = XANSMAX
    XEMIS   (:) = XEMISSN
  END WHERE
END IF
!
DO JSWB=1,ISWB
  PDIR_ALB(:,JSWB) = XDIR_ALB(:)
  PSCA_ALB(:,JSWB) = XSCA_ALB(:)
END DO
!
PEMIS  = XEMIS
PTRAD  = XSST
!
!-------------------------------------------------------------------------------------
! Scalar fluxes:
!-------------------------------------------------------------------------------------
!
!
IF (NBEQ>0) THEN
  IF (CCH_DRY_DEP == "WES89") THEN

    CALL CH_DEP_WATER  (ZRESA_SEA, ZUSTAR, PTA, PTRAD,      &
                        PSV(:,NSV_CHSBEG:NSV_CHSEND),       &
                        CSV(NSV_CHSBEG:NSV_CHSEND),         &
                        XDEP(:,1:NBEQ) )

   PSFTS(:,NSV_CHSBEG:NSV_CHSEND) = - PSV(:,NSV_CHSBEG:NSV_CHSEND)  &
                                             * XDEP(:,1:NBEQ)
     IF (NAEREQ > 0 ) THEN
        CALL CH_AER_DEP(PSV(:,NSV_AERBEG:NSV_AEREND),&
                        PSFTS(:,NSV_AERBEG:NSV_AEREND),&
                        ZUSTAR,ZRESA_SEA,PTA,PRHOA)   
      END IF

  ELSE
    PSFTS(:,NSV_CHSBEG:NSV_CHSEND) =0.
    if (NSV_AEREND.GT.NSV_AERBEG)     PSFTS(:,NSV_AERBEG:NSV_AEREND) =0.
  ENDIF
ENDIF
IF (NDSTEQ>0) THEN
     CALL DST_DEP(PSV(:,NSV_DSTBEG:NSV_DSTEND),&
                  PSFTS(:,NSV_DSTBEG:NSV_DSTEND),&
                  ZUSTAR,ZRESA_SEA,PTA,PRHOA)   
     CALL MASSFLUX2MOMENTFLUX(          &
          PSFTS(:,NSV_DSTBEG:NSV_DSTEND)& !I/O ![kg/m2/sec] In: flux of only mass, out: flux of moments
          ,PRHOA                        & !I [kg/m3] air density
          ,XEMISRADIUS                  & !I [um] emitted radius for the modes (max 3)
          ,XEMISSIG                     & !I [-] emitted sigma for the different modes (max 3)
          )
ENDIF

IF (NSLTEQ>0) THEN
     ISLT = NSV_SLTEND - NSV_SLTBEG + 1

     CALL COUPLING_SLT_n(        &
          SIZE(ZUSTAR,1)         &   !I [nbr] number of sea point
          ,ISLT                  &   !I [nbr] number of sea salt variables
          ,ZWIND                 &   !I [m/s] wind velocity
          ,PSFTS(:,NSV_SLTBEG:NSV_SLTEND) ) 

     CALL SLT_DEP(PSV(:,NSV_SLTBEG:NSV_SLTEND),&
                  PSFTS(:,NSV_SLTBEG:NSV_SLTEND),&
                  ZUSTAR,ZRESA_SEA,PTA,PRHOA)   


     CALL MASSFLUX2MOMENTFLUX_SLT(      &
          PSFTS(:,NSV_SLTBEG:NSV_SLTEND)& !I/O ![kg/m2/sec] In: flux of only mass, out: flux of moments
          ,PRHOA                        & !I [kg/m3] air density
          ,XEMISRADIUS_SLT              & !I [um] emitted radius for the modes (max 3)
          ,XEMISSIG_SLT                 & !I [-] emitted sigma for the different modes (max 3)
          )
ENDIF

!
!
!-------------------------------------------------------------------------------
! OCEANIC COUPLING
!-------------------------------------------------------------------------------
  IF (LMERCATOR) THEN
    CALL MOD1D_n(PTIME,PLW(:),PSCA_SW(:,1:KSW),PDIR_SW(:,1:KSW),PSFTH(:),&
                 PSFTQ(:),PSFU(:),PSFV(:),PRAIN(:),XSST(:))
  ENDIF
!
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
! Inline diagnostics
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
!
CALL DIAG_INLINE_SEAFLUX_n(PTA, XSST, ZQA, PPA, PPS, PRHOA, PU, PV, PZREF, PUREF, &
                           ZCD, ZCDN, ZCH, ZCE, ZRI, ZHU, XZ0, ZZ0H, ZQSAT,       &
                           PSFTH, PSFTQ, PSFU, PSFV,                              &
                           PDIR_SW, PSCA_SW, PLW,                                 &
                           PDIR_ALB, PSCA_ALB, PEMIS, PTRAD                       )
!
!-------------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('COUPLING_SEAFLUX_N',1,ZHOOK_HANDLE)
END SUBROUTINE COUPLING_SEAFLUX_n
