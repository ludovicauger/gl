!     #########################################
      SUBROUTINE CANOPY_EVOL(KI,KLVL,PTSTEP,KIMPL,PWIND,PTA,PQA,PPA,PRHOA,             &
                             PSFLUX_U,PSFLUX_T,PSFLUX_Q,                               &
                             PFORC_U,PDFORC_UDU,PFORC_E,PDFORC_EDE,PFORC_T,PDFORC_TDT, &
                             PFORC_Q,PDFORC_QDQ,                                       &
                             PZ,PZF,PDZ,PDZF,PU,PTKE,PT,PQ,PLMO,PP,PH,PUSTAR,          &
                             PALFAU,PBETAU,PALFATH,PBETATH,PALFAQ,PBETAQ               )
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #########################################
!
!!****  *CANOPY_EVOL* - evolution of canopy
!!                        
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!	V. Masson   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    07/2006 
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_CSTS,        ONLY : XG, XRD, XCPD, XP00
USE MODD_SURF_PAR,    ONLY : XUNDEF
USE MODD_CANOPY_TURB, ONLY : XCMFS, XCSHF
!
USE MODI_RMC01_SURF
USE MODI_CANOPY_EVOL_WIND
USE MODI_CANOPY_EVOL_TKE
USE MODI_CANOPY_EVOL_TEMP
!
USE MODE_SBLS
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
INTEGER,                  INTENT(IN)    :: KI        ! number of horizontal points
INTEGER,                  INTENT(IN)    :: KLVL      ! number of levels in canopy
REAL,                     INTENT(IN)    :: PTSTEP    ! atmospheric time-step                 (s)
INTEGER,                  INTENT(IN)    :: KIMPL     ! implicitation code: 
!                                                    ! 1 : computes only alfa and beta coupling
!                                                    !     coefficients for all variables
!                                                    ! 2 : computes temporal evolution of the
!                                                    !     variables
REAL, DIMENSION(KI),      INTENT(IN)    :: PWIND     ! wind speed                            (m/s)
REAL, DIMENSION(KI),      INTENT(IN)    :: PTA       ! Air temperature                       (K)
REAL, DIMENSION(KI),      INTENT(IN)    :: PQA       ! Air humidity                          (kg/m3)
REAL, DIMENSION(KI),      INTENT(IN)    :: PPA       ! Pressure at forcing level             (Pa)
REAL, DIMENSION(KI),      INTENT(IN)    :: PRHOA     ! Air density at forcing level          (kg/m3)
REAL, DIMENSION(KI),      INTENT(IN)    :: PSFLUX_U  ! surface flux u'w'                     (m2/s2)
REAL, DIMENSION(KI),      INTENT(IN)    :: PSFLUX_T  ! surface flux w'T'                     (Km/s)
REAL, DIMENSION(KI),      INTENT(IN)    :: PSFLUX_Q  ! surface flux w'q'                     (kg/m2/s)
REAL, DIMENSION(KI,KLVL), INTENT(IN)    :: PFORC_U   ! tendency of wind due to canopy drag   (m/s2)
REAL, DIMENSION(KI,KLVL), INTENT(IN)    :: PDFORC_UDU! formal derivative of the tendency of
!                                                    ! wind due to canopy drag               (1/s)
REAL, DIMENSION(KI,KLVL), INTENT(IN)    :: PFORC_E   ! tendency of TKE  due to canopy drag   (m2/s3)
REAL, DIMENSION(KI,KLVL), INTENT(IN)    :: PDFORC_EDE! formal derivative of the tendency of
!                                                    ! TKE  due to canopy drag               (1/s)
REAL, DIMENSION(KI,KLVL), INTENT(IN)    :: PFORC_T   ! tendency of Temp due to canopy drag   (T/s)
REAL, DIMENSION(KI,KLVL), INTENT(IN)    :: PDFORC_TDT! formal derivative of the tendency of
!                                                    ! Temp due to canopy drag               (1/s)
REAL, DIMENSION(KI,KLVL), INTENT(IN)    :: PFORC_Q   ! tendency of Hum. due to canopy drag   (kg/m3/s)
REAL, DIMENSION(KI,KLVL), INTENT(IN)    :: PDFORC_QDQ! formal derivative of the tendency of
!                                                    ! Hum. due to canopy drag               (1/s)
!
REAL, DIMENSION(KI,KLVL), INTENT(INOUT) :: PZ        ! heights of canopy levels              (m)
REAL, DIMENSION(KI,KLVL), INTENT(IN)    :: PZF       ! heights of bottom of canopy levels    (m)
REAL, DIMENSION(KI,KLVL), INTENT(IN)    :: PDZ       ! depth   of canopy levels              (m)
REAL, DIMENSION(KI,KLVL), INTENT(IN)    :: PDZF      ! depth between canopy levels           (m)
REAL, DIMENSION(KI,KLVL), INTENT(INOUT) :: PU        ! wind speed at canopy levels           (m/s)
REAL, DIMENSION(KI,KLVL), INTENT(INOUT) :: PTKE      ! TKE at canopy levels                  (m2/s2)
REAL, DIMENSION(KI,KLVL), INTENT(INOUT) :: PT        ! Temperature at canopy levels          (K)
REAL, DIMENSION(KI,KLVL), INTENT(INOUT) :: PQ        ! Humidity    at canopy levels          (kg/m3)
REAL, DIMENSION(KI),      INTENT(INOUT) :: PLMO      ! Monin-Obhukov length                  (m)
REAL, DIMENSION(KI,KLVL), INTENT(INOUT) :: PP        ! Pressure    at canopy levels          (Pa)
REAL, DIMENSION(KI),      INTENT(IN)    :: PH        ! Canopy maximum height                 (m)
REAL, DIMENSION(KI),      INTENT(OUT)   :: PUSTAR    ! friction velocity at forcing level    (m/s)
!
REAL, DIMENSION(KI),      INTENT(OUT)   :: PALFAU   ! V+(1) = alfa u'w'(1) + beta
REAL, DIMENSION(KI),      INTENT(OUT)   :: PBETAU   ! V+(1) = alfa u'w'(1) + beta
REAL, DIMENSION(KI),      INTENT(OUT)   :: PALFATH  ! Th+(1) = alfa w'th'(1) + beta
REAL, DIMENSION(KI),      INTENT(OUT)   :: PBETATH  ! Th+(1) = alfa w'th'(1) + beta
REAL, DIMENSION(KI),      INTENT(OUT)   :: PALFAQ   ! Q+(1) = alfa w'q'(1) + beta
REAL, DIMENSION(KI),      INTENT(OUT)   :: PBETAQ   ! Q+(1) = alfa w'q'(1) + beta
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER :: JLAYER                 ! loop counter on layers
INTEGER :: JI                     ! loop counter
!
REAL, DIMENSION(KI,KLVL) :: ZK       ! mixing coefficient
REAL, DIMENSION(KI,KLVL) :: ZDKDDVDZ ! formal derivative of mixing coefficient according to variable vertical gradient
REAL, DIMENSION(KI,KLVL) :: ZTH      ! potential temperature at full levels
REAL, DIMENSION(KI)      :: ZTHA     ! potential temperature at forcing level
REAL, DIMENSION(KI,KLVL) :: ZEXN     ! Exner function        at full levels
REAL, DIMENSION(KI,KLVL) :: ZUW      ! friction at mid levels
REAL, DIMENSION(KI)      :: ZSFLUX_TH   ! Surface flux w'Th'                    (mK/s)
REAL, DIMENSION(KI,KLVL) :: ZFORC_TH    ! tendency of Temp due to canopy drag   (T/s)
REAL, DIMENSION(KI,KLVL) :: ZDFORC_THDTH! formal derivative of the tendency of
!                                       ! Temp due to canopy drag               (1/s)
REAL, DIMENSION(KI,KLVL) :: ZWTH     ! w'Th' at mid levels
REAL, DIMENSION(KI,KLVL) :: ZWQ      ! w'q'  at mid levels
REAL, DIMENSION(KI,KLVL) :: ZLEPS    ! Dissipative length at full levels
REAL, DIMENSION(KI,KLVL) :: ZLM      ! Mixing      length at mid levels
REAL, DIMENSION(KI)      :: ZUSTAR   ! friction velocity (estimated from
!                                    ! fluxes at atmospheric forcing level)
REAL, DIMENSION(KI)      :: ZSFTH    ! heat flux at atmospheric forcing level
REAL, DIMENSION(KI)      :: ZSFRV    ! vapor flux at atmospheric forcing level
!
REAL                     :: ZZ0      ! a value of z0 just for first time-step init.
!-------------------------------------------------------------------------------
!
!*    1. First time step initialization
!        ------------------------------
!
!* first time step (i.e. wind profile is initially zero) : 
!  set a neutral wind profile in relation with forcing wind
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('CANOPY_EVOL',0,ZHOOK_HANDLE)
DO JI=1,KI
  IF(PWIND(JI)>0. .AND. PU(JI,KLVL-1)==0.) THEN
    ZZ0 = PZ(JI,1)/2.
    PU(JI,:) = PWIND(JI) * LOG (PZ(JI,:)/ZZ0) / LOG (PZ(JI,KLVL)/ZZ0)
  END IF
END DO
!-------------------------------------------------------------------------------
!
!*    5. mixing and dissipative lengths (at full levels)
!        ------------------------------
!
CALL RMC01_SURF(PZ,PLMO,ZLM,ZLEPS)
!
!*    5. Modification of mixing and dissipative lengths due to canopy height
!        -------------------------------------------------------------------
!
DO JLAYER=1,KLVL
  WHERE (PZ(:,JLAYER)<=PH(:))
    ZLM  (:,JLAYER) = PH(:)
    ZLEPS(:,JLAYER) = PH(:)
  ENDWHERE
END DO
!
!-------------------------------------------------------------------------------
!
!*    6. time evolution of wind in canopy
!        --------------------------------
!
!*    6.1 mixing coefficient for wind at mid layers (at half levels)
!         ---------------------------
!
ZK = -999.
DO JLAYER=2,KLVL
  ZK(:,JLAYER) = 0.5 * XCMFS * ZLM(:,JLAYER)   * SQRT(PTKE(:,JLAYER)  ) &
               + 0.5 * XCMFS * ZLM(:,JLAYER-1) * SQRT(PTKE(:,JLAYER-1)) 
END DO
!
!
!*    6.2 mixing coefficient vertical derivative at mid layers (at half levels)
!         --------------------------------------
!
!* there is no formal dependency on wind
ZDKDDVDZ = 0.
!
!
!*    6.3  time evolution of wind in canopy
!          --------------------------------
!
CALL CANOPY_EVOL_WIND(KI,KLVL,PTSTEP,KIMPL,PWIND,ZK,ZDKDDVDZ,PSFLUX_U,PFORC_U,PDFORC_UDU,PDZ,PDZF,PU,ZUW,PALFAU,PBETAU)
!
!*    6.4  Friction velocity at top of SBL layers
!          --------------------------------------
!
PUSTAR = SQRT(ABS(ZUW(:,KLVL)))
!
!-------------------------------------------------------------------------------
!
!*    7. time evolution of temperature in canopy
!        ---------------------------------------
!
!
!*    7.1 mixing coefficient for wind at mid layers (at half levels)
!         ---------------------------
!
ZK = -999.
DO JLAYER=2,KLVL
  ZK(:,JLAYER) = 0.5 * XCSHF * ZLM(:,JLAYER)   * SQRT(PTKE(:,JLAYER)  ) &
               + 0.5 * XCSHF * ZLM(:,JLAYER-1) * SQRT(PTKE(:,JLAYER-1)) 
END DO
!
!*    7.2 mixing coefficient vertical derivative at mid layers (at half levels)
!         --------------------------------------
!
!* there is no formal dependency on temperature
ZDKDDVDZ = 0.
!
!*    7.3 convertion into potential temperature (at half levels)
!         -------------------------------------
!
DO JLAYER=1,KLVL
  PP(:,JLAYER) = PPA(:) + XG * PRHOA(:) * (PZ(:,KLVL) - PZ(:,JLAYER))
END DO
ZEXN = (PP/XP00)**(XRD/XCPD)
ZTH = XUNDEF
WHERE(PT/=XUNDEF) ZTH(:,:) = PT(:,:) / ZEXN(:,:)
!
ZTHA = PTA / ZEXN(:,KLVL)
!
!*    7.4  conversion of canopy tendency into potential temperature tendency
!          -----------------------------------------------------------------
!
ZSFLUX_TH    = PSFLUX_T   / ZEXN(:,1)
ZFORC_TH     = PFORC_T    / ZEXN
ZDFORC_THDTH = PDFORC_TDT
!
!*    7.5  time evolution of temperature in canopy
!          ---------------------------------------
!
CALL CANOPY_EVOL_TEMP(KI,KLVL,PTSTEP,KIMPL,ZTHA,ZK,ZDKDDVDZ,ZSFLUX_TH,ZFORC_TH,ZDFORC_THDTH,PDZ,PDZF,ZTH,ZWTH,PALFATH,PBETATH)
!
!*    7.6  convertion into absolute temperature
!          ------------------------------------
!
WHERE(PT/=XUNDEF) PT(:,:) = ZTH(:,:) * ZEXN(:,:)
!
!-------------------------------------------------------------------------------
!
!*    8. time evolution of Humidity in canopy
!        ------------------------------------
!
CALL CANOPY_EVOL_TEMP(KI,KLVL,PTSTEP,KIMPL,PQA,ZK,ZDKDDVDZ,PSFLUX_Q,PFORC_Q,PDFORC_QDQ,PDZ,PDZF,PQ,ZWQ,PALFAQ,PBETAQ)
!
!-------------------------------------------------------------------------------
IF (KIMPL==1)  THEN 
  IF (LHOOK) CALL DR_HOOK('CANOPY_EVOL',1,ZHOOK_HANDLE)
  RETURN
ENDIF
!-------------------------------------------------------------------------------
!
!*    9. time evolution of TKE in canopy
!        -------------------------------
!
CALL CANOPY_EVOL_TKE(KI,KLVL,PTSTEP,PRHOA,PZ,PZF,PDZ,PDZF,PFORC_E,PDFORC_EDE, &
                     PU,ZTH,ZUW,ZWTH,ZWQ,ZLEPS,PTKE                           )
!
!-------------------------------------------------------------------------------
!
!*   10. Monin-Obuhkov length
!        --------------------
!
!* MO length is estimated using the heat and vapor turbulent fluxes at atmospheric level
!  (it avoids the problems of vertical variation of the fluxes in the canopy)
!  However, friction flux MUST be taken as the maximum flux on the
!  profile, in order to avoid unrealistically small MO length when using
!  small time-steps
!
ZUSTAR = MAXVAL(SQRT(ABS(ZUW(:,:))),DIM=2)
ZSFTH  = ZWTH(:,KLVL)
ZSFRV  = ZWQ(:,KLVL)  / PRHOA(:)

PLMO(:) = LMO(ZUSTAR(:),PT(:,KLVL),PQ(:,KLVL),ZSFTH,ZSFRV)
!
WHERE (PLMO(:)>0.) PLMO(:) = MAX(PLMO(:),PZ(:,KLVL))
WHERE (PLMO(:)<0.) PLMO(:) = MIN(PLMO(:),-PZ(:,KLVL))
!-------------------------------------------------------------------------------
!
!*   11. Security at atmospheric forcing level
!        -------------------------------------
!
PU(:,KLVL) = PWIND(:)
!
PT(:,KLVL) = PTA(:)
!
PQ(:,KLVL) = PQA(:)
!
!-------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CANOPY_EVOL',1,ZHOOK_HANDLE)
END SUBROUTINE CANOPY_EVOL
