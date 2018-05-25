SUBROUTINE ASSIM_NATURE_ISBA_OI (I, &
                                 HPROGRAM, KI,                     &
                                PRRCL,    PRRSL,  PRRCN,   PRRSN, &
                                PATMNEB,  PITM,   PEVAPTR, PEVAP, &
                                PSNC,     PTSC,                   &
                                PTS_O,    PT2M_O, PHU2M_O,        &
                                HTEST )

! ------------------------------------------------------------------------------------------
!  *****************************************************************************************
!
!  Routine to perform OI within SURFEX 
!  a soil analysis for water content and temperature 
!  using the Meteo-France optimum interpolation technique of Giard and Bazile (2000)
!
!  Derived from CANARI subroutines externalized by Lora Taseva (Dec. 2007)
!
!  Author : Jean-Francois Mahfouf (01/2008)
!
!  Modifications : 
!   (05/2008)  : The I/O of this version follow the newly available LFI format in SURFEX  
!   (01/2009)  : Read directly atmospheric FA files using XRD library instead of using "edf"
!   (06/2009)  : Modifications to allow the assimilation of ASCAT superficial soil moisture
!   (09/2010)  : More parameters to goto_surfex
!   (03/2011)  : Initialization of ZEVAPTR (F.Bouyssel)
!   (07/2011)  : Read pgd+prep (B. Decharme)
!   (04/2012)  : Made as a subroutine (T. Aspelien)
!   (06/2013)  : Separating IO (T. Aspelien)
! ******************************************************************************************
! ------------------------------------------------------------------------------------------
!
USE MODD_ISBA_n, ONLY : ISBA_t
!
USE MODD_CSTS,            ONLY : XDAY, XPI, XRHOLW, XLVTT, NDAYSEC
USE MODD_SURF_PAR,        ONLY : XUNDEF 
USE MODD_ISBA_n,          ONLY : XTG,XWG,XWGI,XSAND,XCLAY,XZS,TSNOW,XRSMIN,XDG,XLAI,XVEG,TTIME,NPATCH,LCANOPY
USE MODD_DIAG_ISBA_n,     ONLY : XT2M,XHU2M,XAVG_T2M,XAVG_HU2M
USE MODD_ASSIM,           ONLY : LOBSWG,ITRAD,NPRINTLEV,NECHGU,RD1,RSCALDW,&
                                 RTHR_QC,SIGWGB,SIGWGO,SIGWGO_MAX,XAT2M_ISBA,&
                                 XAHU2M_ISBA,XAZON10M_ISBA,XAMER10M_ISBA
USE MODD_SURF_ATM_n,      ONLY : NR_NATURE,XNATURE
USE MODD_SURF_ATM_GRID_n, ONLY : XLAT, XLON
USE YOMHOOK,              ONLY : LHOOK,   DR_HOOK
USE PARKIND1,             ONLY : JPRB
#ifdef ARO
 USE MODD_IO_SURF_ARO,    ONLY : MYPROC
#else
 USE MODD_SURFEX_MPI,     ONLY : MYPROC
#endif

USE MODI_ABOR1_SFX
USE MODI_OI_BC_SOIL_MOISTURE
USE MODI_OI_CACSTS
!
IMPLICIT NONE
!
TYPE(ISBA_t), INTENT(INOUT) :: I
!
CHARACTER(LEN=6),    INTENT(IN) :: HPROGRAM  ! program calling surf. schemes
INTEGER,             INTENT(IN) :: KI
REAL, DIMENSION(KI), INTENT(IN) :: PRRCL
REAL, DIMENSION(KI), INTENT(IN) :: PRRSL
REAL, DIMENSION(KI), INTENT(IN) :: PRRCN
REAL, DIMENSION(KI), INTENT(IN) :: PRRSN
REAL, DIMENSION(KI), INTENT(IN) :: PATMNEB
REAL, DIMENSION(KI), INTENT(IN) :: PITM
REAL, DIMENSION(KI), INTENT(IN) :: PEVAPTR
REAL, DIMENSION(KI), INTENT(IN) :: PEVAP
REAL, DIMENSION(KI), INTENT(IN) :: PSNC
REAL, DIMENSION(KI), INTENT(IN) :: PTSC
REAL, DIMENSION(KI), INTENT(IN) :: PUCLS
REAL, DIMENSION(KI), INTENT(IN) :: PVCLS
REAL, DIMENSION(KI), INTENT(IN) :: PTS_O
REAL, DIMENSION(KI), INTENT(IN) :: PT2M_O
REAL, DIMENSION(KI), INTENT(IN) :: PHU2M_O
CHARACTER(LEN=2),    INTENT(IN) :: HTEST ! must be equal to 'OK'
LOGICAL,  DIMENSION (KI) ::  OD_MASKEXT
REAL(KIND=JPRB), DIMENSION (:), INTENT(IN) ::  PLON_IN
REAL(KIND=JPRB), DIMENSION (:), INTENT(IN) ::  PLAT_IN

!    Declarations of local variables
INTEGER                                  :: IDAT
CHARACTER(LEN=2)                         :: CMONTH
INTEGER                                  :: IYEAR                      ! current year (UTC)
INTEGER                                  :: IMONTH                     ! current month (UTC)
INTEGER                                  :: IDAY                       ! current day (UTC)
INTEGER                                  :: NSSSSS                     ! current time since start of the run (s)
INTEGER                                  :: IOBS_T2M
INTEGER                                  :: IOBS_RH2M
!
! Arrays for soil OI analysis
!
 
REAL, DIMENSION (KI) :: PWS, PWP, PTS, PTP, PTL, PLAI, PVEG, PRSMIN, PD2, PSAB, PARG,        &
                        PTSUN, PZENITH, PAZIMSOL, PTCLS, PHCLS, PRAIN, PSNOW,                &
                        PWIND, PSWD, PSWS, PUCLS, PVCLS, ZSNS,                               &
                        ZT2INC, ZH2INC, ZWS, ZWP, ZTL, ZTS, ZTP, ZTCLS, ZHCLS, ZUCLS,        &
                        ZVCLS, PSSTC, PWPINC1, PWPINC2, PWPINC3, PT2MBIAS, PH2MBIAS,         &
                        PALBF, PEMISF, PZ0F, PIVEG, PZ0H,                                    &
                        PTPC, PWSC, PWPC, ZEVAP, ZEVAPTR, PGELAT, PGELAM, PGEMU,             &
                        ZWSINC, ZWPINC, ZTSINC, ZTPINC, ZTLINC,               &
                        PSM_O,  PSIG_SMO, PLSM_O, PWS_O,  ZWGINC

INTEGER              :: JMYPROC
CHARACTER(LEN=7)     :: CMYPROC 
CHARACTER(LEN=2)     :: CPATCH 
REAL,DIMENSION(KI)   :: PLON,  PLAT
INTEGER              :: JI,JPATCH,NLAYER
INTEGER              :: INOBS   ! number of observations
REAL                 :: ZTHRES
REAL(KIND=JPRB)      :: ZHOOK_HANDLE
!
! ----------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('ASSIM_NATURE_ISBA_OI',0,ZHOOK_HANDLE)

IF (HTEST/='OK') THEN
  CALL ABOR1_SFX('ASSIM_NATURE_ISBA_OI: FATAL ERROR DURING ARGUMENT TRANSFER')
END IF

IF ( NPRINTLEV > 0 ) THEN 
  WRITE(*,*) '--------------------------------------------------------------------------'
  WRITE(*,*) '|                                                                        |'
  WRITE(*,*) '|                             ENTER OI_ASSIM                             |'
  WRITE(*,*) '|                                                                        |'
  WRITE(*,*) '--------------------------------------------------------------------------'
ENDIF
!
!   Update some constants dependant from NACVEG
!
!  scaling of soil moisture increments when assimilation window is different
!  from 6 hours
XRSCALDW = REAL(NECHGU)/6.0
!  half assimilation window in sec
ITRAD   = NECHGU*1800

!   Time initializations 
!
IYEAR  = I%TTIME%TDATE%YEAR
IMONTH = I%TTIME%TDATE%MONTH
IDAY   = I%TTIME%TDATE%DAY
ISSSSS = I%TTIME%TIME
IF ( ISSSSS>NDAYSEC ) ISSSSS = ISSSSS - NDAYSEC
IDAT = IYEAR*10000. + IMONTH*100. + IDAY
!
!
DO JI=1,KI     
  ZGELAM(JI) = PLON_IN(JI)  
  ZGELAT(JI) = PLAT_IN(JI)
ENDDO
!
DO JI=1,KI
  ZGEMU (JI) = SIN(ZGELAT(JI)*XPI/180.)
ENDDO
!
!
JP = 1
JL = 1
!
!
ZSAB  (:) = I%XSAND(:,JP)*100.
ZARG  (:) = I%XCLAY(:,JP)*100.
!
ZTS0  (:) = I%XTG  (:,1,JP)
ZTP0  (:) = I%XTG  (:,2,JP)
!
ZWS0  (:) = I%XWG  (:,1,JP)
ZWP0  (:) = I%XWG  (:,2,JP)
ZTL0  (:) = I%XWGI (:,2,JP)
!
ZSNS0(:) = I%TSNOW%WSNOW(:,JL,JP)
ZSNS (:) = ZSNS0(:)
!
ZTCLS (:) = XAT2M_ISBA   (:,JP)
ZHCLS (:) = XAHU2M_ISBA  (:,JP)
!
ZD2   (:) = I%XDG   (:,2,JP)
ZRSMIN(:) = I%XRSMIN(:,JP)
ZLAI  (:) = I%XLAI  (:,JP)
ZVEG  (:) = I%XVEG  (:,JP)
!
ZUCLS(:) = PUCLS(:)
ZVCLS(:) = PVCLS(:)
!
ZWPINC1 (:) = XUNDEF
ZWPINC2 (:) = XUNDEF
ZWPINC3 (:) = XUNDEF
ZT2MBIAS(:) = XUNDEF
ZH2MBIAS(:) = XUNDEF
!
! Sea-ice surface properties
ZALBF (:) = XUNDEF
ZEMISF(:) = XUNDEF
ZZ0F  (:) = XUNDEF
ZZ0H  (:) = XUNDEF
!
! Climatological arrays set to missing values
ZWSC(:) = XUNDEF
ZWPC(:) = XUNDEF
ZTPC(:) = XUNDEF
!
!
!  Read ASCAT SM observations (in percent)
!  Is processor dependenr and should be moved out of this routine.
!

INOBS = 0
#ifdef ARO
IF ( MYPROC > 0 ) THEN
  JMYPROC=MYPROC
ELSE
  JMYPROC=1
ENDIF
#else
JMYPROC=1
#endif
WRITE(CMYPROC(1:7),'(I7.7)') JMYPROC

IF (LOBSWG) THEN
  OPEN(UNIT=111,FILE='ASCAT_SM_'//CMYPROC//'.DAT')
  DO JI=1,KI
    READ(111,*) PSM_O(JI),PSIG_SMO(JI),PLSM_O(JI)
    IF (PLSM_O(JI) < 1.0)          PSM_O(JI) = 999.0 ! data rejection if not on land
    IF (PSIG_SMO(JI) > SIGWGO_MAX) PSM_O(JI) = 999.0 ! data rejection of error too large
    IF (PSM_O(JI) /= 999.0) INOBS = INOBS + 1
  ENDDO
  CLOSE(UNIT=111)
  IF ( NPRINTLEV > 0 ) WRITE(*,*) 'READ ASCAT SM OK'
ELSE
  ZSM_O   (:) = 999.0
  ZSIG_SMO(:) = 999.0
  ZLSM_O  (:) = 0.0
ENDIF
IF ( NPRINTLEV > 0 ) WRITE(*,*) ' NUMBER OF ASCAT OBSERVATIONS AFTER INITIAL CHECKS  :: ',INOBS
INOBS = 0

!Set longitudes/latitudes
DO JI=1,KI
  PLON(JI)=XLON(NR_NATURE(JI))
  PLAT(JI)=XLAT(NR_NATURE(JI))
ENDDO

PGELAT(:)   = PLAT(:)  
PGELAM(:)   = PLON(:)  
PGEMU(:)    = SIN(PLAT(:)*XPI/180.)

! Number of snow layers
NLAYER=TSNOW%NLAYER

! First guess
IF ( LCANOPY) THEN
  PTCLS(:)=XAT2M_ISBA(:,1)
  PHCLS(:)=XAHU2M_ISBA(:,1)
  PUCLS(:)=XAZON10M_ISBA(:,1)
  PVCLS(:)=XAMER10M_ISBA(:,1)
ELSE
  IF ( NPATCH > 2 ) THEN
    CALL ABOR1_SFX('ABORT: NPATCH > 2 NEED TO DEFINE WHICH PATCH(ES) ARE REPRESENTATIVE FOR OBSERVED T2M')
  ELSE
    PTCLS(:)=XAT2M_ISBA(:,1)
    WHERE(PTCLS(:)==XUNDEF)
      PTCLS(:)=XAT2M_ISBA(:,2)
    ENDWHERE
    PHCLS(:)=XAHU2M_ISBA(:,1)
    WHERE(PHCLS(:)==XUNDEF)
      PHCLS(:)=XAHU2M_ISBA(:,2)
    ENDWHERE
    PUCLS(:)=XAZON10M_ISBA(:,1)
    WHERE(PUCLS(:)==XUNDEF)
      PUCLS(:)=XAZON10M_ISBA(:,2)
    ENDWHERE
    PVCLS(:)=XAMER10M_ISBA(:,1)
    WHERE(PVCLS(:)==XUNDEF)
      PVCLS(:)=XAMER10M_ISBA(:,2)
    ENDWHERE
  ENDIF
ENDIF

! Screen-level innovations
IOBS_T2M=0
ZT2INC=0.
DO JI=1,KI
  IF ( PT2M_O(JI) .NE. 999. ) THEN
    ZT2INC(JI) = PT2M_O(JI) - PTCLS(JI)
    IOBS_T2M=IOBS_T2M+1
  ENDIF
ENDDO
ZH2INC=0.
IOBS_RH2M=0
DO JI=1,KI
  IF ( PHU2M_O(JI) .NE. 999. ) THEN
    ZH2INC(JI) = PHU2M_O(JI) - MAX(0.,MIN(1.0,PHCLS(JI)))
    IOBS_RH2M=IOBS_RH2M+1
  ENDIF
ENDDO
IF ( NPRINTLEV > 0 ) THEN
  IF ( IOBS_T2M > 0 ) THEN
    WRITE(*,*) 'Mean T2m increments ',SUM(ZT2INC,MASK=(PT2M_O.NE.999.))/IOBS_T2M,' Obs: ',IOBS_T2M,' patch=',JPATCH
  ELSE
    WRITE(*,*) 'No T2M observations'
  ENDIF
  IF ( IOBS_RH2M > 0 ) THEN
    WRITE(*,*) 'Mean HU2m increments',SUM(ZH2INC,MASK=(PHU2M_O.NE.999.))/IOBS_RH2M,' Obs: ',IOBS_RH2M,'patch=',JPATCH
  ELSE
    WRITE(*,*) 'No RH2M observations'
  ENDIF
ENDIF

! Loop patches
DO JPATCH=1,NPATCH

  WRITE(CPATCH(1:2),'(I2.2)') JPATCH

  ! Set patch depending variables
  PSAB(:)=XSAND(:,JPATCH)
  PARG(:)=XCLAY(:,JPATCH)

  PWS(:)=XWG(:,1,JPATCH)
  PWP(:)=XWG(:,2,JPATCH)
  PTS(:)=XTG(:,1,JPATCH)
  PTP(:)=XTG(:,2,JPATCH)
  PTL(:)=XWGI(:,2,JPATCH)
  ZSNS(:)=TSNOW%WSNOW(:,1,JPATCH) ! Only possibly used for relaxation valid for one layer
  PRSMIN(:)=XRSMIN(:,JPATCH)
  PD2(:)=XDG(:,2,JPATCH)
  PLAI(:)=XLAI(:,JPATCH)
  PVEG(:)=XVEG(:,JPATCH)

  ! Set PIVEG (SURFIND.VEG.DOMI) since it is not available
  PIVEG = 0.0

  !
  ! PRINT 
  !
  IF ( NPRINTLEV > 1 ) THEN
    WRITE(*,*) 'value in PREP file => WG1       ',JPATCH,SUM(PWS)/KI
    WRITE(*,*) 'value in PREP file => WG2       ',JPATCH,SUM(PWP)/KI
    WRITE(*,*) 'value in PREP file => TG1       ',JPATCH,SUM(PTS)/KI
    WRITE(*,*) 'value in PREP file => TG2       ',JPATCH,SUM(PTP)/KI
    WRITE(*,*) 'value in PREP file => WGI2      ',JPATCH,SUM(PTL)/KI
    WRITE(*,*) 'value in PREP file => WSNOW_VEG1',JPATCH,SUM(ZSNS)/KI
    WRITE(*,*) 'value in PREP file => LAI       ',JPATCH,SUM(PLAI)/KI
    WRITE(*,*) 'value in PREP file => VEG       ',JPATCH,SUM(PVEG)/KI
    WRITE(*,*) 'value in PREP file => RSMIN     ',JPATCH,SUM(PRSMIN)/KI
    WRITE(*,*) 'value in PREP file => DATA_DG2  ',JPATCH,SUM(PD2)/KI
    WRITE(*,*) 'value in PREP file => SAND      ',JPATCH,SUM(PSAB)/KI
    WRITE(*,*) 'value in PREP file => CLAY      ',JPATCH,SUM(PARG)/KI
  ENDIF

  ! ============================================
  !         ASCAT SOIL MOISTURE
  ! ============================================
  ! Perform bias correction of SM observations
  CALL OI_BC_SOIL_MOISTURE(KI,PSM_O,PSAB,PWS_O)

  ZTHRES=RTHR_QC*SQRT(SIGWGO**2 + SIGWGB**2)
  ! Superficial soil moisture innovations in (m3/m3)
  DO JI=1,KI
    IF (PWS_O(JI) /= 999.0) THEN
      ZWGINC(JI) = PWS_O(JI) - PWS(JI)
      IF (ABS(ZWGINC(JI)) > ZTHRES) THEN
        ZWGINC(JI) = 0.0 ! background check
      ELSE
        INOBS = INOBS + 1
      ENDIF
    ELSE
      ZWGINC(JI) = 0.0
    ENDIF
  ENDDO
  IF ( NPRINTLEV > 0 ) WRITE(*,*) ' NUMBER OF ASCAT OBSERVATIONS AFTER BACKGROUND CHECK  :: ',INOBS,' patch:',JPATCH
  !=============================================

  ! Interface (define arrays and perform unit conversions)

  PARG(:)     = PARG(:)*100.0
  PSAB(:)     = PSAB(:)*100.0

  
  ZWS(:)      = XUNDEF
  WHERE(PWS(:)/=XUNDEF)
    ZWS(:)      = PWS(:)*RD1*XRHOLW     ! conversion of m3/m3 -> mm
  ENDWHERE
  ZWP(:)      = XUNDEF
  WHERE(PWP(:)/=XUNDEF)
    ZWP(:)      = PWP(:)*PD2(:)*XRHOLW  ! conversion of m3/m3 -> mm
  ENDWHERE
  ZTL(:)      = XUNDEF
  WHERE(PTL(:)/=XUNDEF)
    ZTL(:)      = PTL(:)*PD2(:)*XRHOLW  ! conversion of m3/m3 -> mm
  ENDWHERE
  ZTCLS(:)    = PTCLS(:)
  ZHCLS(:)    = PHCLS(:)
  ZUCLS(:)    = PUCLS(:)
  ZVCLS(:)    = PVCLS(:)

  ! SST not used in cacsts
  PSSTC(:)    = 0.

  PWPINC1(:)  = XUNDEF
  PWPINC2(:)  = XUNDEF
  PWPINC3(:)  = XUNDEF
  PT2MBIAS(:) = XUNDEF
  PH2MBIAS(:) = XUNDEF


  ! Sea-ice surface properties

  PALBF(:)    = XUNDEF
  PEMISF(:)   = XUNDEF
  PZ0F(:)     = XUNDEF
  PZ0H(:)     = XUNDEF

  ! Climatological arrays set to missing values

  PWSC(:)     =  XUNDEF
  PWPC(:)     =  XUNDEF
  PTPC(:)     =  XUNDEF
 
  PGELAT(:)   = PLAT(:) 
  PGELAM(:)   = PLON(:) 
  PGEMU(:)    = SIN(PLAT(:)*XPI/180.)

  ZEVAP(:)   =  (PEVAP(:)/XLVTT*XDAY)/(NECHGU*3600.) ! conversion W/m2 -> mm/day
  ZEVAPTR(:) =  PEVAPTR(:)*XDAY 

  ZTS(:)=PTS(:)
  ZTP(:)=PTP(:)

  !  Soil analysis based on optimal interpolation
  write(*,*) 'PERFORMING OI SOIL ANALYSIS FOR PATCH ',JPATCH
  CALL OI_CACSTS(KI,ZT2INC,ZH2INC,ZWGINC,PWS_O,                       &
               IDAT,NSSSSS,                                           &
               ZTP,ZWP,ZTL,ZSNS,ZTS,ZWS,                              &
               ZTCLS,ZHCLS,ZUCLS,ZVCLS,PSSTC,PWPINC1,PWPINC2,PWPINC3, &
               PT2MBIAS,PH2MBIAS,                                     &
               PRRCL,PRRSL,PRRCN,PRRSN,PATMNEB,ZEVAP,ZEVAPTR,         &
               PITM,PVEG,PALBF,PEMISF,PZ0F,                           &
               PIVEG,PARG,PD2,PSAB,PLAI,PRSMIN,PZ0H,                  &
               PTSC,PTPC,PWSC,PWPC,PSNC,                              &
               PGELAT,PGELAM,PGEMU)  

  !  Perform soil moisture analyses
  ZWSINC(:) = 0.0
  ZWPINC(:) = 0.0
  ZTLINC(:) = 0.0
  WHERE(PWS(:)/=XUNDEF)
     ZWSINC(:) = ZWS(:) - PWS(:)*(RD1*XRHOLW)    
     PWS(:)    = ZWS(:)/(RD1*XRHOLW)
  ENDWHERE
  WHERE(PWP(:)/=XUNDEF)
     ZWPINC(:) = ZWP(:) - PWP(:)*(PD2(:)*XRHOLW) 
     PWP(:)    = ZWP(:)/(PD2(:)*XRHOLW)
  ENDWHERE
  WHERE(PTL(:)/=XUNDEF)
     ZTLINC(:) = ZTL(:) - PTL(:)*(PD2(:)*XRHOLW) 
     PTL(:)    = ZTL(:)/(PD2(:)*XRHOLW)
  ENDWHERE

  !  Perform temperature analyses
  ZTSINC(:) = 0.0
  ZTPINC(:) = 0.0
  ZTSINC(:) = ZTS(:) - PTS(:)
  ZTPINC(:) = ZTP(:) - PTP(:)
  PTS(:)    = ZTS(:)
  PTP(:)    = ZTP(:)



  ! PRINT statistics of the soil analysis

  WRITE(*,*) '---------------------------------------------------------------'
  WRITE(*,*) 'Mean WS increments over NATURE ',JPATCH,SUM(ZWSINC)/KI
  WRITE(*,*) 'Mean WP increments over NATURE ',JPATCH,SUM(ZWPINC)/KI
  WRITE(*,*) 'Mean TS increments over NATURE ',JPATCH,SUM(ZTSINC)/KI
  WRITE(*,*) 'Mean TP increments over NATURE ',JPATCH,SUM(ZTPINC)/KI
  WRITE(*,*) 'Mean TL increments over NATURE ',JPATCH,SUM(ZTLINC)/KI
  WRITE(*,*) '---------------------------------------------------------------'

  ! Update modified variables
  XWG(:,1,JPATCH)=PWS(:)
  XWG(:,2,JPATCH)=PWP(:)
  XTG(:,1,JPATCH)=PTS(:)
  XTG(:,2,JPATCH)=PTP(:)
  XWGI(:,2,JPATCH)=PTL(:)
  ! Add diagnostic variables
  WHERE ( PT2M_O(:) .NE. 999. ) 
    XT2M(:,JPATCH)  = PT2M_O(:)
  ENDWHERE
  WHERE ( PHU2M_O(:) .NE. 999. )
    XHU2M(:,JPATCH) = PHU2M_O(:)
  ENDWHERE
  IF(JPATCH==1)THEN
    WHERE ( PT2M_O(:) .NE. 999. )
      XAVG_T2M(:)  = PT2M_O(:)
    ENDWHERE
    WHERE ( PHU2M_O(:) .NE. 999. )
      XAVG_HU2M(:) = PHU2M_O(:)
    ENDWHERE
  ENDIF
ENDDO
!
! -------------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ASSIM_NATURE_ISBA_OI',1,ZHOOK_HANDLE)
END SUBROUTINE ASSIM_NATURE_ISBA_OI
