!     ###############################################################################
SUBROUTINE COUPLING_WATFLUX_SBL_n(HPROGRAM, HCOUPLING,                                     &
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
!!****  *COUPLING_WATFLUX_SBL_n * - Adds a SBL into WATFLUX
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
!!      Original    09/2007
!!      S. Riette   06/2009 Initialisation of XT, XQ, XU and XTKE on canopy levels
!!      S. Riette   10/2009 Iterative computation of XZ0
!!      S. Riette   01/2010 Use of interpol_sbl to compute 10m wind diagnostic
!----------------------------------------------------------------
!
USE MODE_THERMOS
USE MODD_SURF_PAR,         ONLY : XUNDEF
USE MODD_CSTS,             ONLY : XCPD, XRD, XP00, XLVTT, XG
USE MODD_SURF_ATM,         ONLY : XWINDMIN
USE MODD_WATFLUX_n,        ONLY : LSBL, XTS, XZ0
USE MODD_WATFLUX_SBL_n,    ONLY : XZ, XU, NLVL, XTKE, XT, XQ, XLMO, XZF, XDZ, XDZF, XP
USE MODD_DIAG_WATFLUX_n,   ONLY : N2M, XT2M, XQ2M, XHU2M, XZON10M, XMER10M
USE MODD_CTURBS,           ONLY : XALPSBL
!
USE MODI_CLS_WIND
USE MODI_CLS_TQ
USE MODI_WATER_FLUX
USE MODI_INTERPOL_SBL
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
REAL, DIMENSION(KI), INTENT(IN)  :: PZREF     ! height of T,q forcing                 (m)
REAL, DIMENSION(KI), INTENT(IN)  :: PUREF     ! height of wind forcing                (m)
!
REAL, DIMENSION(KI), INTENT(IN)  :: PTA       ! air temperature forcing               (K)
REAL, DIMENSION(KI), INTENT(IN)  :: PQA       ! air humidity forcing                  (kg/m3)
REAL, DIMENSION(KI), INTENT(IN)  :: PRHOA     ! air density                           (kg/m3)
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
REAL, DIMENSION(KI), INTENT(IN)  :: PPS       ! pressure at atmospheric model surface (Pa)
REAL, DIMENSION(KI), INTENT(IN)  :: PPA       ! pressure at forcing level             (Pa)
REAL, DIMENSION(KI), INTENT(IN)  :: PZS       ! atmospheric model CANOPY           (m)
REAL, DIMENSION(KI), INTENT(IN)  :: PCO2      ! CO2 concentration in the air          (kg/m3)
REAL, DIMENSION(KI), INTENT(IN)  :: PSNOW     ! snow precipitation                    (kg/m2/s)
REAL, DIMENSION(KI), INTENT(IN)  :: PRAIN     ! liquid precipitation                  (kg/m2/s)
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
!* forcing variables
!
REAL, DIMENSION(SIZE(PTA))     :: ZWIND    ! lowest atmospheric level wind speed           (m/s)
REAL, DIMENSION(SIZE(PTA))     :: ZEXNA    ! Exner function at lowest SBL scheme level     (-)
REAL, DIMENSION(SIZE(PTA))     :: ZTA      ! temperature                                   (K)
REAL, DIMENSION(SIZE(PTA))     :: ZPA      ! pressure                                      (Pa)
REAL, DIMENSION(SIZE(PTA))     :: ZZREF    ! temperature forcing level                     (m)
REAL, DIMENSION(SIZE(PTA))     :: ZUREF    ! wind        forcing level                     (m)
REAL, DIMENSION(SIZE(PTA))     :: ZU       ! zonal wind                                    (m/s)
REAL, DIMENSION(SIZE(PTA))     :: ZV       ! meridian wind                                 (m/s)
REAL, DIMENSION(SIZE(PTA))     :: ZQA      ! specific humidity                             (kg/m3)
REAL, DIMENSION(SIZE(PTA))     :: ZPEQ_A_COEF ! specific humidity implicit
REAL, DIMENSION(SIZE(PTA))     :: ZPEQ_B_COEF ! coefficients (hum. in kg/kg)
!
!
! SBL turbulence scheme
!
REAL, DIMENSION(SIZE(PTA))        :: ZSFLUX_U  ! Surface flux u'w' (m2/s2)
REAL, DIMENSION(SIZE(PTA))        :: ZSFLUX_T  ! Surface flux w'T' (mK/s)
REAL, DIMENSION(SIZE(PTA))        :: ZSFLUX_Q  ! Surface flux w'q' (kgm2/s)
REAL, DIMENSION(:,:), ALLOCATABLE :: ZFORC_U   ! tendency due to drag force for wind
REAL, DIMENSION(:,:), ALLOCATABLE :: ZDFORC_UDU! formal derivative of
!                                              ! tendency due to drag force for wind
REAL, DIMENSION(:,:), ALLOCATABLE :: ZFORC_E   ! tendency due to drag force for TKE
REAL, DIMENSION(:,:), ALLOCATABLE :: ZDFORC_EDE! formal derivative of
!                                              ! tendency due to drag force for TKE
REAL, DIMENSION(:,:), ALLOCATABLE :: ZFORC_T   ! tendency due to drag force for Temp
REAL, DIMENSION(:,:), ALLOCATABLE :: ZDFORC_TDT! formal derivative of
!                                              ! tendency due to drag force for Temp
REAL, DIMENSION(:,:), ALLOCATABLE :: ZFORC_Q   ! tendency due to drag force for Temp
REAL, DIMENSION(:,:), ALLOCATABLE :: ZDFORC_QDQ! formal derivative of
!                                              ! tendency due to drag force for hum.
REAL, DIMENSION(SIZE(PTA))     :: ZH           ! canopy height (m)
REAL, DIMENSION(SIZE(PTA))     :: ZUSTAR       ! friction velocity (m/s)
!
REAL, DIMENSION(SIZE(PTA))     :: ZPET_A_COEF ! temperature implicit
REAL, DIMENSION(SIZE(PTA))     :: ZPET_B_COEF ! coefficients (K)
REAL, DIMENSION(SIZE(PTA))     :: ZPEW_A_COEF ! wind implicit
REAL, DIMENSION(SIZE(PTA))     :: ZPEW_B_COEF ! coefficients (m/s)

REAL, DIMENSION(SIZE(PTA))   :: ZALFAU   ! V+(1) = - alfa rho u'w'(1) + beta
REAL, DIMENSION(SIZE(PTA))   :: ZBETAU   ! V+(1) = - alfa rho u'w'(1) + beta
REAL, DIMENSION(SIZE(PTA))   :: ZALFATH  ! Th+(1) = - alfa rho w'th'(1) + beta
REAL, DIMENSION(SIZE(PTA))   :: ZBETATH  ! Th+(1) = - alfa rho w'th'(1) + beta
REAL, DIMENSION(SIZE(PTA))   :: ZALFAQ   ! Q+(1) = - alfa rho w'q'(1) + beta
REAL, DIMENSION(SIZE(PTA))   :: ZBETAQ   ! Q+(1) = - alfa rho w'q'(1) + beta

REAL, DIMENSION(SIZE(PTA))   :: ZEXNS
REAL, DIMENSION(SIZE(PTA))   :: ZQSAT
REAL, DIMENSION(SIZE(PTA))   :: ZCD
REAL, DIMENSION(SIZE(PTA))   :: ZCDN
REAL, DIMENSION(SIZE(PTA))   :: ZCH
REAL, DIMENSION(SIZE(PTA))   :: ZRI
REAL, DIMENSION(SIZE(PTA))   :: ZRESA_SEA
REAL, DIMENSION(SIZE(PTA))   :: ZZ0H
REAL, DIMENSION(SIZE(PTA))   :: ZCLS_WIND_ZON
REAL, DIMENSION(SIZE(PTA))   :: ZCLS_WIND_MER
REAL, DIMENSION(SIZE(PTA))   :: ZTNM
REAL, DIMENSION(SIZE(PTA))   :: ZQNM
REAL, DIMENSION(SIZE(PTA))   :: ZHUNM
REAL, DIMENSION(SIZE(PTA))   :: ZHU
REAL, DIMENSION(SIZE(PTA))   :: ZTEMPO
INTEGER                      :: J
INTEGER                      :: JLAYER

INTEGER                      :: JJ
REAL, DIMENSION(SIZE(PTA))   :: ZU10

CHARACTER(LEN=1) :: GCOUPLING
!-------------------------------------------------------------------------------------
!
!
!*      1.     Preliminary computations of the SBL scheme
!              ------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('COUPLING_WATFLUX_SBL_N',0,ZHOOK_HANDLE)
IF (LSBL) THEN
!
!*      1.1    Updates SBL vertical grid as a function of forcing height
!              ---------------------------------------------------------
!
!* determines where is the forcing level and modifies the upper levels of the canopy grid
!
  ZH = 0.
  CALL CANOPY_GRID_UPDATE(KI,NLVL,ZH,PUREF,XZ,XZF,XDZ,XDZF)
!
!
!*     1.2     Initialisation at first time step
!              ---------------------------------
!
  IF(ANY(XT(:,:) == XUNDEF)) THEN
    ZEXNA(:)=(PPA(:)/XP00)**(XRD/XCPD)
    ZEXNS(:)=(PPS(:)/XP00)**(XRD/XCPD)
    ZQA(:) = PQA(:) / PRHOA(:)
    ZWIND = SQRT(PU**2+PV**2)
    !Iterative computation of XZ0 / CD, CDN, CH, ZH0
    J=0
    DO
      J=J+1
      ZTEMPO=XZ0
      CALL WATER_FLUX(XZ0,                                            &
                      PTA, ZEXNA, PRHOA, XTS, ZEXNS, ZQA, PRAIN,      &
                      PSNOW,                                          &
                      ZWIND, PZREF, PUREF,                            &
                      PPS, ZQSAT,                                     &
                      PSFTH, PSFTQ, ZUSTAR,                           &
                      ZCD, ZCDN, ZCH, ZRI, ZRESA_SEA, ZZ0H            )
      IF(J > 4 .OR. ALL(ABS(XZ0-ZTEMPO) < XZ0/10.)) EXIT
    ENDDO
    !Initialisation of T, Q, Wind and TKE on all canopy levels
    ZHU(:)=1.
    DO JLAYER=1,NLVL
      CALL CLS_TQ(PTA, ZQA, PPA, PPS, PZREF, ZCD, ZCH, ZRI, XTS, ZHU, ZZ0H, &
                  XZ(:,JLAYER), ZTNM, ZQNM, ZHUNM                           )
      XT(:,JLAYER)=ZTNM
      XQ(:,JLAYER)=ZQNM
      CALL CLS_WIND(PU, PV, PUREF, ZCD, ZCDN, ZRI, XZ(:,JLAYER), &
                    ZCLS_WIND_ZON, ZCLS_WIND_MER                 )
      XU(:,JLAYER)=SQRT(ZCLS_WIND_ZON(:)**2+ZCLS_WIND_MER(:)**2)
      XTKE(:,JLAYER)=XALPSBL * ZCD(:) * (PU(:)**2+PV(:)**2)
      XP(:,JLAYER)=PPA(:) + XG * PRHOA(:) * (XZ(:,NLVL) - XZ(:,JLAYER))
    ENDDO
  ENDIF
!
!
!*     1.3     Goes from atmospheric forcing to canopy forcing height
!              ------------------------------------------------------
!
  GCOUPLING ='E'
  ZTA = XT(:,1)
  ZQA = XQ(:,1)
  ZU  = PU / MAX(SQRT(PU**2+PV**2),XWINDMIN) * XU(:,1)
  ZV  = PV / MAX(SQRT(PU**2+PV**2),XWINDMIN) * XU(:,1)  
  ZZREF = XZ(:,1)
  ZUREF = XZ(:,1)
  ZPA   = XP(:,1)
  ZEXNA(:)   = (XP(:,1)/XP00)**(XRD/XCPD)
  WHERE (XP(:,1)==XUNDEF) !* security at first time-step
    ZEXNA=(PPA/XP00)**(XRD/XCPD)
    ZPA=PPA
  END WHERE
!* ALMA conventions for implicit coefficients:
! U+  = - rho A u'w'  + B
! Th+ = - rho A w'th' + B
! q+  = - rho A w'q'  + B
!
  ZPEW_A_COEF = 0.
  ZPEW_B_COEF = SQRT(ZU**2+ZV**2)
  ZPET_A_COEF = 0.
  ZPET_B_COEF = ZTA(:) / ZEXNA(:)
  ZPEQ_A_COEF = 0.
  ZPEQ_B_COEF = ZQA(:)
!
!-------------------------------------------------------------------------------------
ELSE
!-------------------------------------------------------------------------------------
!
!*      2.     If no SBL scheme is used, forcing is not modified
!              -------------------------------------------------
!
  GCOUPLING = HCOUPLING
  ZTA = PTA
  ZQA = PQA
  ZU  = PU
  ZV  = PV
  ZUREF=PUREF
  ZZREF=PZREF
  ZPA = PPA
  ZPEQ_A_COEF(:) = PPEQ_A_COEF(:)
  ZPEQ_B_COEF(:) = PPEQ_B_COEF(:)
  ZPET_A_COEF(:) = PPET_A_COEF(:)
  ZPET_B_COEF(:) = PPET_B_COEF(:)
  ZPEW_A_COEF(:) = PPEW_A_COEF(:)
  ZPEW_B_COEF(:) = PPEW_B_COEF(:)
END IF
!
!-------------------------------------------------------------------------------------
!
!*      2.     Call of WATFLUX
!              ------------
!
CALL COUPLING_WATFLUX_n(HPROGRAM, GCOUPLING,                                               &
             PTSTEP, KYEAR, KMONTH, KDAY, PTIME,                                           &
             KI, KSV, KSW,                                                                 &
             PTSUN, PZENITH, PAZIM,                                                        &
             ZZREF, ZUREF, PZS, ZU, ZV, ZQA, ZTA, PRHOA, PSV, PCO2, HSV,                   &
             PRAIN, PSNOW, PLW, PDIR_SW, PSCA_SW, PSW_BANDS, PPS, ZPA,                     &
             PSFTQ, PSFTH, PSFTS, PSFCO2, PSFU, PSFV,                                      &
             PTRAD, PDIR_ALB, PSCA_ALB, PEMIS,                                             &
             ZPEW_A_COEF, ZPEW_B_COEF,                                                     &
             ZPET_A_COEF, ZPEQ_A_COEF, ZPET_B_COEF, ZPEQ_B_COEF,                           &
             'OK'                                                                          )
!
!-------------------------------------------------------------------------------------
!
!*      3.     End if no SBL is used
!              ---------------------
!
IF (.NOT. LSBL)  THEN 
  IF (LHOOK) CALL DR_HOOK('COUPLING_WATFLUX_SBL_N',1,ZHOOK_HANDLE)
  RETURN
ENDIF
!
!-------------------------------------------------------------------------------------
!
!*      4.     Computes the impact of canopy and surfaces on air
!              -------------------------------------------------
!!
!*      1.2    Allocations
!              -----------
!
!
ALLOCATE(ZFORC_U   (SIZE(PTA),NLVL)) ! tendency due to drag force for wind
ALLOCATE(ZDFORC_UDU(SIZE(PTA),NLVL)) ! formal derivative of
                                     ! tendency due to drag force for wind
ALLOCATE(ZFORC_E   (SIZE(PTA),NLVL)) ! tendency due to drag force for TKE
ALLOCATE(ZDFORC_EDE(SIZE(PTA),NLVL)) ! formal derivative of
                                     ! tendency due to drag force for TKE
ALLOCATE(ZFORC_T   (SIZE(PTA),NLVL)) ! tendency due to drag force for Temp
ALLOCATE(ZDFORC_TDT(SIZE(PTA),NLVL)) ! formal derivative of
                                     ! tendency due to drag force for Temp
ALLOCATE(ZFORC_Q   (SIZE(PTA),NLVL)) ! tendency due to drag force for Humidity
ALLOCATE(ZDFORC_QDQ(SIZE(PTA),NLVL)) ! formal derivative of
                                     ! tendency due to drag force for Humidity
!
ZFORC_U    = 0.
ZDFORC_UDU = 0.
!
ZFORC_E(:,:) = 0.
ZDFORC_EDE(:,:) = 0.
!
ZFORC_T(:,:) = 0.
ZDFORC_TDT(:,:) = 0.
!
ZFORC_Q(:,:) = 0.
ZDFORC_QDQ(:,:) = 0.
!
ZSFLUX_U = 0.
ZSFLUX_T = 0.
ZSFLUX_Q = 0.
!
!
ZFORC_U    = 0.
ZDFORC_UDU = 0.
ZSFLUX_U = - SQRT(PSFU(:)**2+PSFV(:)**2) / PRHOA(:)
!
ZFORC_E(:,:) = 0.
ZDFORC_EDE(:,:) = 0.
!
ZFORC_T(:,:) = 0.
ZDFORC_TDT(:,:) = 0.
ZSFLUX_T(:) = PSFTH(:) / XCPD * ZEXNA(:) / PRHOA(:)
!
ZFORC_Q(:,:) = 0.
ZDFORC_QDQ(:,:) = 0.
ZSFLUX_Q(:) = PSFTQ(:) / PRHOA(:)
!-------------------------------------------------------------------------------------
!
!*      6.    Evolution of canopy air due to these impacts
!             --------------------------------------------
!
ZWIND = SQRT(PU**2+PV**2)
CALL CANOPY_EVOL(KI,NLVL,PTSTEP,2,ZWIND,PTA,PQA,PPA,PRHOA,                    &
                 ZSFLUX_U,ZSFLUX_T,ZSFLUX_Q,                                  &
                 ZFORC_U,ZDFORC_UDU,ZFORC_E,ZDFORC_EDE,                       &
                 ZFORC_T,ZDFORC_TDT,ZFORC_Q,ZDFORC_QDQ,                       &
                 XZ,XZF,XDZ,XDZF,XU,XTKE,XT,XQ,XLMO,XP,ZH,ZUSTAR,             & 
                 ZALFAU,ZBETAU,ZALFATH,ZBETATH,ZALFAQ,ZBETAQ                  )
!
DEALLOCATE(ZFORC_U   )
DEALLOCATE(ZDFORC_UDU)
DEALLOCATE(ZFORC_E   )
DEALLOCATE(ZDFORC_EDE)
DEALLOCATE(ZFORC_T   )
DEALLOCATE(ZDFORC_TDT)
DEALLOCATE(ZFORC_Q   )
DEALLOCATE(ZDFORC_QDQ)
!
!-------------------------------------------------------------------------------------
!
!*      7.    2m and 10m diagnostics if canopy is used
!             ----------------------------------------
!
!
IF (LSBL .AND. N2M>=1) THEN
  XT2M(:) = XT(:,2)
  XQ2M(:) = XQ(:,2) / PRHOA(:)
  XHU2M(:)= MIN( XQ2M(:) / QSAT(XT2M(:),XP(:,2)) , 1.)
  CALL INTERPOL_SBL(XZ(:,:),XU(:,:),10.,ZU10(:))
  DO JJ=1,SIZE(PTA)
    IF (ZU10(JJ)/=XUNDEF) THEN
      IF (ZWIND(JJ)>0.) THEN
        XZON10M(JJ) = ZU10(JJ) * PU(JJ)/ZWIND(JJ)
        XMER10M(JJ) = ZU10(JJ) * PV(JJ)/ZWIND(JJ)
      ELSE
        XZON10M(JJ) = 0.
        XMER10M(JJ) = 0.
      END IF
    ELSE
      XZON10M(JJ) = XUNDEF
      XMER10M(JJ) = XUNDEF
    END IF
  END DO
END IF
!
!-------------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('COUPLING_WATFLUX_SBL_N',1,ZHOOK_HANDLE)
END SUBROUTINE COUPLING_WATFLUX_SBL_n
