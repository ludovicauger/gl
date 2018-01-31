! -------------------------------------------------
PROGRAM OFFLINE
!
! -------------------------------------------------
! Driver structure
! ----------------
! 1. Initializations
! 2. Temporal loops
!   2.a Read forcing
!   2.b Interpolate forcing in time
!   2.c Run surface
!   2.d Write prognostics and diagnostics variables
!
! Modifications :
! P.Marguinaud : 11-0Ã9-2012 : Add orography control threshold

! -------------------------------------------------
USE MODD_FORC_ATM,  ONLY: CSV         ,&! name of all scalar variables
                           XDIR_ALB    ,&! direct albedo for each band
                           XSCA_ALB    ,&! diffuse albedo for each band
                           XEMIS       ,&! emissivity
                           XTSRAD      ,&! radiative temperature
                           XTSUN       ,&! solar time                    (s from midnight)
                           XZS         ,&! orography                             (m)
                           XZREF       ,&! height of T,q forcing                 (m)
                           XUREF       ,&! height of wind forcing                (m)
                           XTA         ,&! air temperature forcing               (K)
                           XQA         ,&! air humidity forcing                  (kg/m3)
                           XSV         ,&! scalar variables
                           XU          ,&! zonal wind                            (m/s)
                           XV          ,&! meridian wind                         (m/s)
                           XDIR_SW     ,&! direct  solar radiation (on horizontal surf.)
                           XSCA_SW     ,&! diffuse solar radiation (on horizontal surf.)
                           XSW_BANDS   ,&! mean wavelength of each shortwave band (m)
                           XZENITH     ,&! zenithal angle       (radian from the vertical)
                           XZENITH2    ,&! zenithal angle       (radian from the vertical)
                           XAZIM       ,&! azimuthal angle      (radian from North, clockwise)
                           XLW         ,&! longwave radiation (on horizontal surf.)
                           XPS         ,&! pressure at atmospheric model surface (Pa)
                           XPA         ,&! pressure at forcing level             (Pa)
                           XRHOA       ,&! density at forcing level              (kg/m3)
                           XCO2        ,&! CO2 concentration in the air          (kg/m3)
                           XSNOW       ,&! snow precipitation                    (kg/m2/s)
                           XRAIN       ,&! liquid precipitation                  (kg/m2/s)
                           XSFTH       ,&! flux of heat                          (W/m2)
                           XSFTQ       ,&! flux of water vapor                   (kg/m2/s)
                           XSFU        ,&! zonal momentum flux                   (m/s)
                           XSFV        ,&! meridian momentum flux                (m/s)
                           XSFCO2      ,&! flux of CO2                           (kg/m2/s)
                           XSFTS       ,&! flux of scalar var.                   (kg/m2/s)
                           XPEW_A_COEF ,&! implicit coefficients
                           XPEW_B_COEF ,&! needed if HCOUPLING='I'
                           XPET_A_COEF ,&
                           XPEQ_A_COEF ,&
                           XPET_B_COEF ,&
                           XPEQ_B_COEF 
!
USE MODI_READ_SURF
USE MODI_OL_READ_ATM_CONF
USE MODI_COMPARE_OROGRAPHY
USE MODI_OL_READ_ATM
USE MODI_OL_ALLOC_ATM
USE MODI_OL_TIME_INTERP_ATM
USE MODI_SUNPOS
USE MODI_OPEN_NAMELIST
USE MODI_CLOSE_NAMELIST
USE MODI_READ_ALL_NAMELISTS
USE MODI_TEST_NAM_VAR_SURF
USE MODI_GET_SURF_VAR_N
USE MODI_FLAG_UPDATE
USE MODI_CLOSE_FILEOUT_OL
USE MODI_OPEN_FILEIN_OL
USE MODI_CLOSE_FILEIN_OL
USE MODI_ADD_FORECAST_TO_DATE_SURF
USE MODI_ALLOC_SURFEX
USE MODI_DEALLOC_SURFEX
USE MODI_DIAG_SURF_ATM_N
USE MODI_GET_LUOUT
USE MODI_COUPLING_SURF_ATM_N
USE MODI_COUPLING_SURF_TRIP_N
USE MODI_GOTO_TRIP
USE MODI_INIT_SURF_ATM_N
USE MODI_INIT_SURF_TRIP_N
USE MODI_IO_BUFF_CLEAN_N
USE MODI_OPEN_CLOSE_BIN_ASC_FORC
USE MODI_WRITE_DIAG_SURF_ATM_N
USE MODI_WRITE_HEADER_MNH
USE MODI_WRITE_SURF_ATM_N
USE MODI_INIT_SURF_LANDUSE_N
USE MODI_FLAG_DIAG_UPDATE
!

USE MODD_SURFEX_ARO, ONLY : YSURFEX_ARO_ALL, YSURFEX_ARO_CUR
!
USE MODD_SURF_CONF,  ONLY : CPROGNAME
USE MODD_CSTS,       ONLY : XPI, XDAY, XRV, XRD, XG
USE MODD_IO_SURF_ASC,ONLY : CFILEIN, CFILEIN_SAVE,CFILEOUT,CFILEPGD
USE MODD_SURF_PAR
USE MODD_IO_SURF_FA, ONLY :  CFILEIN_FA, CFILEIN_FA_SAVE,CFILEOUT_FA,&
                              NUNIT_FA, CDNOMC,&
                              IVERBFA, LFANOCOMPACT, CFILEPGD_FA
USE MODD_IO_SURF_LFI,ONLY : CLUOUT_LFI, CFILEIN_LFI_SAVE, CFILEIN_LFI, CFILEOUT_LFI, &
                             LMNH_COMPATIBLE,CFILEPGD_LFI 
USE MODD_IO_SURF_OL, ONLY : XSTART, XCOUNT, XSTRIDE,           &
                             LDEFINED_NATURE, LDEFINED_SEA,    &
                             LDEFINED_WATER,  LDEFINED_TOWN,   &
                             LDEFINED_SURF_ATM, LPARTW,        &
                             XSTARTW, XCOUNTW, LTIME_WRITTEN,  &
                             NSTEP_OUTPUT 
!
USE MODD_WRITE_BIN,  ONLY : NWRITE
!
USE MODE_POS_SURF
!
USE MODN_IO_OFFLINE
USE MODD_FROMMPA
!
! --------------------------------------------------------------------------------------
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*      0.    declarations of local variables
!
CHARACTER(LEN=3), PARAMETER       :: YINIT     = 'ALL'
!
CHARACTER(LEN=28)                 :: YLUOUT    = 'LISTING_OFFLINE             '
CHARACTER(LEN=28)                 :: CSFXPREP
CHARACTER(LEN=28)                 :: CSFXPGD
!
INTEGER                           :: IYEAR               ! current year (UTC)
INTEGER                           :: IMONTH              ! current month (UTC)
INTEGER                           :: IDAY                ! current day (UTC)
REAL                              :: ZTIME               ! current time since start of the run (s)
REAL                              :: ZTIMEC              ! current duration since start of the run (s)
!
INTEGER                           :: IYEAR_OUT           ! output year name
INTEGER                           :: IMONTH_OUT          ! output month name
INTEGER                           :: IDAY_OUT            ! output day name
REAL                              :: ZTIME_OUT           ! output time since start of the run (s)
INTEGER, DIMENSION(11)            :: IDATEF
!
CHARACTER(LEN=28), PARAMETER      :: YATMFILE     = '                            '
CHARACTER(LEN=6),  PARAMETER      :: YATMFILETYPE = '      '
CHARACTER(LEN=2),  PARAMETER      :: YTEST        = 'OK'          ! must be equal to 'OK'
!
REAL, DIMENSION(:), POINTER       :: ZLAT                ! latitude                         (rad)
REAL, DIMENSION(:), POINTER       :: ZLON                ! longitude                        (rad)
REAL, DIMENSION(:), POINTER       :: ZZS_FORC            ! orography                        (m)  
REAL, DIMENSION(:), POINTER       :: ZZREF               ! Forcing level for T
REAL, DIMENSION(:), POINTER       :: ZUREF               ! Forcing level for U
!
REAL                              :: ZTSTEP              ! atmospheric time-step            (s)
!
INTEGER                           :: INI                 ! grid dimension
INTEGER                           :: JLOOP               ! loop counter
INTEGER                           :: ISCAL               ! Number of scalar species
INTEGER                           :: IBANDS              ! Number of radiative bands 
INTEGER                           :: INB_STEP_ATM        ! Number of atmospheric time-steps
INTEGER                           :: INB_ATM             ! Number of Isba time-steps 
                                                         ! within a forcing time-step
INTEGER                           :: ID_FORC             ! indice of forcing in the file
INTEGER                           :: INB_LINES           ! nb of lines to read in the forcing file
INTEGER                           :: IDMAX               ! nb of lines to read in the forcing file at last 
INTEGER                           :: JFORC_STEP          ! atmospheric loop index
INTEGER                           :: JSURF_STEP          ! isba loop index
INTEGER                           :: ICOUNT              ! day counter 
INTEGER                           :: ITRIP_COUNT         ! day counter
INTEGER                           :: ITRIP_MONTH
REAL                              :: ZDURATION           ! duration of run                     (s)
!
REAL, DIMENSION(:,:), ALLOCATABLE :: ZTA                 ! air temperature forcing               (K)
REAL, DIMENSION(:,:), ALLOCATABLE :: ZQA                 ! air humidity forcing                  (kg/m3)
REAL, DIMENSION(:,:), ALLOCATABLE :: ZWIND               ! wind speed                            (m/s)
REAL, DIMENSION(:,:), ALLOCATABLE :: ZSCA_SW             ! diffuse solar radiation (on horizontal surf.)
REAL, DIMENSION(:,:), ALLOCATABLE :: ZDIR_SW             ! direct  solar radiation (on horizontal surf.)
REAL, DIMENSION(:,:), ALLOCATABLE :: ZLW                 ! longwave radiation (on horizontal surf.)
REAL, DIMENSION(:,:), ALLOCATABLE :: ZSNOW               ! snow precipitation                    (kg/m2/s)
REAL, DIMENSION(:,:), ALLOCATABLE :: ZRAIN               ! liquid precipitation                  (kg/m2/s)
REAL, DIMENSION(:,:), ALLOCATABLE :: ZPS                 ! pressure at forcing level             (Pa)
REAL, DIMENSION(:,:), ALLOCATABLE :: ZCO2                ! CO2 concentration in the air          (kg/m3)
REAL, DIMENSION(:,:), ALLOCATABLE :: ZDIR                ! wind direction
INTEGER                           :: ILUOUT              ! ascii output unit number
INTEGER                           :: ILUNAM              ! namelist unit number
INTEGER                           :: IRET                ! error return code
INTEGER                           :: INB 
CHARACTER(LEN=14)                 :: YTAG                
LOGICAL                           :: GFOUND              ! return logical when reading namelist
REAL, DIMENSION(:),   ALLOCATABLE :: ZSW                 ! total solar radiation (on horizontal surf.)
!
! Inquiry mode arrays:
!
REAL, DIMENSION(:), ALLOCATABLE   :: ZSEA, ZWATER, ZNATURE, ZTOWN
REAL, DIMENSION(:), ALLOCATABLE   :: ZT2M, ZQ2M
REAL, DIMENSION(:), ALLOCATABLE   :: ZZ0, ZZ0H
REAL, DIMENSION(:), ALLOCATABLE   :: ZQS_SEA, ZQS_WATER, ZQS_NATURE, ZQS_TOWN
REAL, DIMENSION(:), ALLOCATABLE   :: ZPSNG, ZPSNV
REAL, DIMENSION(:), ALLOCATABLE   :: ZZ0EFF
REAL, DIMENSION(:), ALLOCATABLE   :: ZZS

REAL, DIMENSION(:), ALLOCATABLE   :: ZDUMMY
!
! omp driver
!
INTEGER, DIMENSION(:,:),ALLOCATABLE ::NSTA,NONL
INTEGER, DIMENSION(:),ALLOCATABLE ::NLOENG
INTEGER, DIMENSION(:),ALLOCATABLE ::INI1
INTEGER                           ::NSTEP,NSTOP,JJ 
REAL, DIMENSION(:),   ALLOCATABLE ::ZEMIS,ZVTS,ZITM,ZINDX,ZINDY,&
                                  & ZLWNET,ZSWNET,ZQSURF,ZGZ0,ZGZ0H,ZZT2M 
REAL,DIMENSION(:,:),  ALLOCATABLE ::ZALBDIR,ZALBSCA 
INTEGER                           ::NPROC,NPROC_NS, NPROC_EW
INTEGER                           ::NRR,NINDAT,IBL,ICEND,IEND,JKGLO
INTEGER, DIMENSION(:),ALLOCATABLE ::IREGIONS, IPTRFRSTLAT,IFRSTLAT ,ILSTLAT,&
                          & IPRCIDS 
REAL, DIMENSION(:),ALLOCATABLE ::ZCFBQ,ZCFBU,ZCFBV
REAL, DIMENSION(:),ALLOCATABLE ::ZINPRG, ZZCO2, ZQVM
LOGICAL :: LLMSE_DIAG
REAL, PARAMETER :: ZZSEPS = 1.E-2
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "aroini_surfa.h"
#include "aroini_surfb.h"
#include "aroini_surfc.h"
#include "aro_ground_param.h"
#include "aro_ground_diag.h"
#include "aro_surf_diag.h"
#include "abor1.intfb.h"
! --------------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('OFFLINE',0,ZHOOK_HANDLE)
CALL ALLOC_SURFEX(1)
!
!
!*      0.    Open ascii file for writing
!
CLUOUT_LFI =  ADJUSTL(ADJUSTR(YLUOUT)//'.txt')
CALL GET_LUOUT('ASCII ',ILUOUT)
OPEN(UNIT=ILUOUT,FILE=ADJUSTL(ADJUSTR(YLUOUT)//'.txt'),FORM='FORMATTED',ACTION='WRITE')
!
!*      0.01  Initialisations
!
!modd_frommpa variables
LCARTESIAN_MSE=.FALSE.
CPROGRAM_MSE='AROME '
LUSECHEM_MSE=.FALSE.
LCH_SURFACE_FLUX_MSE=.FALSE.


!initialisation
NI=12
NJ=8
NPROMA=96
NPROC=1
NPROC_NS=1
NPROC_EW=1
LLMSE_DIAG=.TRUE.
ALLOCATE (INI1(1))
INI1=INI
!
!*      0.1   Open namelist
!
CNAMELIST='EXSEG1.nam'
CALL OPEN_NAMELIST('ASCII ',ILUNAM,CNAMELIST)
!
CALL POSNAM(ILUNAM,'NAM_IO_OFFLINE',GFOUND,ILUOUT)
IF (GFOUND) READ (UNIT=ILUNAM,NML=NAM_IO_OFFLINE)
!
CALL TEST_NAM_VAR_SURF(ILUOUT,'CSURF_FILETYPE',CSURF_FILETYPE,'ASCII ','LFI   ','FA    ')
CALL TEST_NAM_VAR_SURF(ILUOUT,'CTIMESERIES_FILETYPE',CTIMESERIES_FILETYPE,'NETCDF','TEXTE ','BINARY',&
                                                                           'ASCII ','LFI   ','FA    ',&
                                                                           'NONE  ','OFFLIN') 
CALL TEST_NAM_VAR_SURF(ILUOUT,'CFORCING_FILETYPE',CFORCING_FILETYPE,'NETCDF','ASCII ','BINARY')
IF (CTIMESERIES_FILETYPE=='NETCDF') CTIMESERIES_FILETYPE='OFFLIN'
!
CFILEPGD     = ADJUSTL(ADJUSTR(CPGDFILE)//'.txt')
CFILEPGD_LFI = CPGDFILE
CFILEPGD_FA  = ADJUSTL(ADJUSTR(CPGDFILE)//'.fa')

CFILEIN     = ADJUSTL(ADJUSTR(CPREPFILE)//'.txt')
CFILEIN_LFI = CPREPFILE
CFILEIN_FA  = ADJUSTL(ADJUSTR(CPREPFILE)//'.fa')
!
CFILEIN_SAVE     = CFILEIN
CFILEIN_LFI_SAVE = CFILEIN_LFI
CFILEIN_FA_SAVE  = CFILEIN_FA

CALL CLOSE_NAMELIST('ASCII ',ILUNAM)
!
CALL READ_ALL_NAMELISTS(YSURFEX_ARO_CUR,CSURF_FILETYPE,'ALL',.FALSE.)
PRINT*,'NPROMA=',NPROMA
YSURFEX_ARO_CUR => YSURFEX_ARO_ALL (1)
CALL GOTO_TRIP(1,.TRUE.)
!
!
!*      0.2   Assume FA filetype consistency 
!
CPROGNAME = CSURF_FILETYPE
!
!
! --------------------------------------------------------------------------------------
!
!*      1.    Initializations
!
!      modd_frommpa variables
LCARTESIAN_MSE=.FALSE.
CPROGRAM_MSE='AROME '
LUSECHEM_MSE=.FALSE.
LCH_SURFACE_FLUX_MSE=.FALSE.
!
!       netcdf file handling
!
XSTART            = NUNDEF
XSTRIDE           = NUNDEF
XCOUNT            = NUNDEF
XSTARTW           = 0
XCOUNTW           = 1
LPARTW            = .TRUE.
LDEFINED_SURF_ATM = .FALSE.
LDEFINED_NATURE   = .FALSE.
LDEFINED_TOWN     = .FALSE.
LDEFINED_WATER    = .FALSE.
LDEFINED_SEA      = .FALSE.
!
!       ascii or FA file handling
!
!
IF (CFORCING_FILETYPE=='ASCII ' .OR. CFORCING_FILETYPE=='BINARY') CALL OPEN_CLOSE_BIN_ASC_FORC('CONF ',CFORCING_FILETYPE,'R')
IF (CFORCING_FILETYPE=='NETCDF') CALL OPEN_FILEIN_OL
!
!       configuration of run
!
CALL OL_READ_ATM_CONF(YSURFEX_ARO_CUR, CSURF_FILETYPE, CFORCING_FILETYPE, &
                      ZDURATION, ZTSTEP, INI, IYEAR, IMONTH, IDAY,        &
                      ZTIME, ZLAT, ZLON, ZZS_FORC, ZZREF, ZUREF     ) 
!
!*     time steps coherence check 
!
IF ( (MOD(XTSTEP_OUTPUT,ZTSTEP)*MOD(ZTSTEP,XTSTEP_OUTPUT) /= 0) .OR. (MOD(ZTSTEP,XTSTEP_SURF) /= 0) ) THEN
   WRITE(ILUOUT,*)' FORCING  AND OUTPUT/SURFACE TIME STEP SHOULD BE MULTIPLE', &
    NINT(ZTSTEP),NINT(XTSTEP_OUTPUT),NINT(XTSTEP_SURF)   
   CALL ABOR1('OFFLINE: FORCING  AND OUTPUT/SURFACE TIME STEP SHOULD BE MULTIPLE')
ENDIF
!
IF ( ZTIME /= 0. .AND. MOD(ZTIME,XTSTEP_SURF) /= 0  ) THEN
   WRITE(ILUOUT,*)' INITIAL AND SURFACE TIME STEP SHOULD BE MULTIPLE', &
   NINT(ZTIME),NINT(XTSTEP_SURF)  
   CALL ABOR1('OFFLINE: INITIAL AND SURFACE TIME STEP SHOULD BE MULTIPLE')
ENDIF
!
INB_STEP_ATM  = INT(ZDURATION / ZTSTEP)
INB_ATM       = INT(ZTSTEP / XTSTEP_SURF)
NSTEP_OUTPUT  = INT(ZDURATION / XTSTEP_OUTPUT)
!
!* opens forcing files (if ASCII or BINARY)
!
IF (CFORCING_FILETYPE=='ASCII ' .OR. CFORCING_FILETYPE=='BINARY') CALL OPEN_CLOSE_BIN_ASC_FORC('OPEN ',CFORCING_FILETYPE,'R')
!
!
!       allocation of variables
!
IBANDS = 1
ISCAL  = 0
!
CALL OL_ALLOC_ATM(INI,IBANDS,ISCAL)
!
SELECT CASE (IBANDS)
  CASE (1)
    XSW_BANDS(1)=999.
  CASE (2)
    XSW_BANDS(1)=0.47_JPRB
    XSW_BANDS(2)=2.345_JPRB
    XSW_BANDS=XSW_BANDS*0.000001_JPRB
  CASE (4)
    XSW_BANDS(1)=0.47_JPRB
    XSW_BANDS(2)=0.94_JPRB
    XSW_BANDS(3)=1.785_JPRB
    XSW_BANDS(4)=3.19_JPRB
    XSW_BANDS=XSW_BANDS*0.000001_JPRB
  CASE (6)
    XSW_BANDS(1)=0.215_JPRB
    XSW_BANDS(2)=0.345_JPRB
    XSW_BANDS(3)=0.565_JPRB
    XSW_BANDS(4)=0.94_JPRB
    XSW_BANDS(5)=1.785_JPRB
    XSW_BANDS(6)=3.19_JPRB
    XSW_BANDS=XSW_BANDS*0.000001_JPRB
ENDSELECT

XZS   = ZZS_FORC
XZREF = ZZREF
XUREF = ZUREF
!
!       compare orography
!
CALL COMPARE_OROGRAPHY (YSURFEX_ARO_CUR, CSURF_FILETYPE, LSET_FORC_ZS, 200.)
!
!       miscellaneous initialization
!
ICOUNT = 0
ZTIMEC = 0.
!
CALL SUNPOS(INI1,IYEAR, IMONTH, IDAY, ZTIME, ZLON, ZLAT, XTSUN, XZENITH, XAZIM)

!number of lines read in forcing files
INB_LINES=1
IF (NB_READ_FORC.EQ.1) THEN
  INB_LINES=INB_STEP_ATM
ELSEIF (NB_READ_FORC.NE.0) THEN
  !to be sure the number of readings will be NB_READ_FORC as a maximum
  INB_LINES=CEILING(1.*(INB_STEP_ATM+1)/NB_READ_FORC)
ENDIF
!number of lines to be read effectively
IDMAX=INB_LINES+1
!effective number of readings of the forcing files
NB_READ_FORC=CEILING(1.*(INB_STEP_ATM+1)/INB_LINES)

!
!       allocate local atmospheric variables
!
!
IF (.NOT.ALLOCATED(ZTA)) ALLOCATE(ZTA    (INB_LINES+1,INI)) 
IF (.NOT.ALLOCATED(ZQA))ALLOCATE(ZQA    (INB_LINES+1,INI))
IF (.NOT.ALLOCATED(ZWIND))ALLOCATE(ZWIND  (INB_LINES+1,INI))
IF (.NOT.ALLOCATED(ZDIR_SW))ALLOCATE(ZDIR_SW(INB_LINES+1,INI))
IF (.NOT.ALLOCATED(ZSCA_SW))ALLOCATE(ZSCA_SW(INB_LINES+1,INI))
IF (.NOT.ALLOCATED(ZLW))ALLOCATE(ZLW    (INB_LINES+1,INI))
IF (.NOT.ALLOCATED(ZSNOW))ALLOCATE(ZSNOW  (INB_LINES+1,INI))
IF (.NOT.ALLOCATED(ZRAIN))ALLOCATE(ZRAIN  (INB_LINES+1,INI))
IF (.NOT.ALLOCATED(ZPS))ALLOCATE(ZPS    (INB_LINES+1,INI))
IF (.NOT.ALLOCATED(ZCO2))ALLOCATE(ZCO2   (INB_LINES+1,INI))
IF (.NOT.ALLOCATED(ZDIR))ALLOCATE(ZDIR   (INB_LINES+1,INI))

IF (.NOT.ALLOCATED(ZSW))ALLOCATE(ZSW    (INI))
!
!      computes initial air co2 concentration and  density
!
CALL OL_READ_ATM(CSURF_FILETYPE, CFORCING_FILETYPE, 1,             &
                  ZTA,ZQA,ZWIND,ZDIR_SW,ZSCA_SW,ZLW,ZSNOW,ZRAIN,ZPS,&
                  ZCO2,ZDIR,LLIMIT_QAIR                             ) 
!                 
XCO2(:)  = ZCO2(1,:)
XRHOA (:) = ZPS(1,:) / (XRD * ZTA(1,:) * ( 1.+((XRV/XRD)-1.)*ZQA(1,:) ) + XG * XZREF )
!                 

!                 
!       surface Initialisation     
!
CALL IO_BUFF_CLEAN_N
CALL DEALLOC_SURFEX

ALLOCATE(NSTA(NJ,1))
NSTA=1
ALLOCATE(NONL(NJ,1))
NONL=1
ALLOCATE(NLOENG(NJ))
NLOENG=1
ALLOCATE(ZALBDIR(INI,IBANDS))
ALLOCATE(ZALBSCA(INI,IBANDS))
ALLOCATE(ZEMIS(INI))
ALLOCATE(ZVTS(INI))
ALLOCATE(ZITM(INI))
ALLOCATE(ZDUMMY(INI))
ALLOCATE(ZINDX(INI))
ALLOCATE(ZINDY(INI))
ALLOCATE(ZLWNET(INI))
ALLOCATE(ZSWNET(INI))
ALLOCATE(ZQSURF(INI))
ALLOCATE(ZGZ0(INI))
ALLOCATE(ZGZ0H(INI))
ALLOCATE(ZZT2M(INI))
ZLWNET(:)=0.
ZSWNET(:)=0.
ZQSURF(:)=2.E-4
ALLOCATE(IREGIONS(NPROC))
IREGIONS(:)=1
ALLOCATE(IPTRFRSTLAT(NPROC_NS))
IPTRFRSTLAT(:)=1
ALLOCATE(IFRSTLAT(NPROC_NS))
IFRSTLAT(:)=1
ALLOCATE(ILSTLAT(NPROC_NS))
ILSTLAT(:)=NJ
ALLOCATE(IPRCIDS(NPROC))
IPRCIDS(:)=1
ALLOCATE(ZCFBQ(INI))
ZCFBQ(:)=XPET_B_COEF(:)/XRHOA(:)
ALLOCATE(ZCFBU(INI))
ZCFBU(:)=XPEW_B_COEF(:)/SQRT(2.)
ALLOCATE(ZCFBV(INI))
ZCFBV(:)=XPEW_B_COEF(:)/SQRT(2.)
ALLOCATE(ZINPRG(INI))
ZINPRG(:)=0.
ALLOCATE(ZZCO2(NPROMA))
ALLOCATE(ZQVM(NPROMA))
ZDUMMY(:)=0.
!initialisation of INDX and INDY in order not to enter E-zone tests in mse
ZINDX(:)=NJ-1
ZINDY(:)=NI-1
NRR=3
NINDAT=IYEAR*10000+IMONTH*100+IDAY
CSFXPREP='PREP'
CSFXPGD='PGD'
CALL AROINI_SURFA (&
     & KULOUT=0,&
     & KGPTOT=INI,KGPTOT_CAP=INI,KPROMA=NPROMA,&
     &                                       KPROC=NPROC,&
     & KYPROC=1,KGPTOTG=INI)
     
CALL AROINI_SURFB (KYEAR=IYEAR, KMONTH=IMONTH, KDAY=IDAY, KSSSSS=INT(ZTIME))

CALL AROINI_SURFC (KSV=ISCAL, KSWB=IBANDS, PCO2=XCO2(1), PMU0=COS(XZENITH),&
   PDIR_ALB=XDIR_ALB, PSCA_ALB=XSCA_ALB,      &
   PEMIS=XEMIS,PTSRAD=XTSRAD,PSW_BANDS=XSW_BANDS,OMCC03=.FALSE.,PITM=ZITM &
    )
!
! --------------------------------------------------------------------------------------
NWRITE = 0
!
!*      2.    Temporal loops
!

NSTOP=INB_STEP_ATM*INB_ATM
NSTEP=0
DO JFORC_STEP=1,INB_STEP_ATM
   PRINT*,'JFORC_STEP = ',JFORC_STEP,'/',INB_STEP_ATM
   !
   ! read Forcing
   !
   !indice of forcing line in forcing arrays
   ID_FORC=JFORC_STEP-INT(JFORC_STEP/INB_LINES)*INB_LINES
   IF (ID_FORC==0) ID_FORC=INB_LINES
   !new forcings to read
   IF (ID_FORC==1 .AND. JFORC_STEP.NE.1) THEN
     !if last part of forcing, the last point has to be adjusted on the end of
     !files
     IF (JFORC_STEP/INB_LINES==NB_READ_FORC-1) THEN 
       IDMAX=INB_STEP_ATM-JFORC_STEP+1+1
       !for ascii and binary forcing files
       ZTA(IDMAX,:)=ZTA(SIZE(ZTA,1),:)
       ZQA(IDMAX,:)=ZQA(SIZE(ZTA,1),:)
       ZWIND(IDMAX,:)=ZWIND(SIZE(ZTA,1),:)
       ZDIR_SW(IDMAX,:)=ZDIR_SW(SIZE(ZTA,1),:)
       ZSCA_SW(IDMAX,:)=ZSCA_SW(SIZE(ZTA,1),:)
       ZLW(IDMAX,:)=ZLW(SIZE(ZTA,1),:)
       ZSNOW(IDMAX,:)=ZSNOW(SIZE(ZTA,1),:)
       ZRAIN(IDMAX,:)=ZRAIN(SIZE(ZTA,1),:)
       ZPS(IDMAX,:)=ZPS(SIZE(ZTA,1),:)
       ZCO2(IDMAX,:)=ZCO2(SIZE(ZTA,1),:)
       ZDIR(IDMAX,:)=ZDIR(SIZE(ZTA,1),:)
     ENDIF
     CALL OL_READ_ATM(CSURF_FILETYPE, CFORCING_FILETYPE, JFORC_STEP,    &
                      ZTA(1:IDMAX,:),ZQA(1:IDMAX,:),ZWIND(1:IDMAX,:), &
                      ZDIR_SW(1:IDMAX,:),ZSCA_SW(1:IDMAX,:),ZLW(1:IDMAX,:), &
                      ZSNOW(1:IDMAX,:),ZRAIN(1:IDMAX,:),ZPS(1:IDMAX,:),&
                      ZCO2(1:IDMAX,:),ZDIR(1:IDMAX,:),LLIMIT_QAIR         )
   ENDIF  

   !  
   DO JSURF_STEP=1,INB_ATM
   
   PRINT*,'JSURF_STEP = ',JSURF_STEP,'/',INB_ATM
       !
       ! time interpolation of the forcing
       !
       CALL SUNPOS(INI1,IYEAR, IMONTH, IDAY, ZTIME, ZLON, ZLAT, XTSUN, XZENITH, XAZIM)
       CALL SUNPOS(INI1,IYEAR, IMONTH, IDAY, ZTIME+XTSTEP_SURF, ZLON, ZLAT, XTSUN, XZENITH2, XAZIM)
       CALL OL_TIME_INTERP_ATM(JSURF_STEP,INB_ATM,INI1,                  &
                            ZTA(:,ID_FORC),ZTA(:,ID_FORC+1),         &
                            ZQA(:,ID_FORC),ZQA(:,ID_FORC+1),         &
                            ZWIND(:,ID_FORC),ZWIND(:,ID_FORC+1),     &
                            ZDIR_SW(:,ID_FORC),ZDIR_SW(:,ID_FORC+1), &
                            ZSCA_SW(:,ID_FORC),ZSCA_SW(:,ID_FORC+1), &
                            ZLW(:,ID_FORC),ZLW(:,ID_FORC+1),         &
                            ZSNOW(:,ID_FORC+1),ZRAIN(:,ID_FORC+1),   &
                            ZPS(:,ID_FORC),ZPS(:,ID_FORC+1),         &
                            ZCO2(:,ID_FORC), ZCO2(:,ID_FORC+1),      &
                            ZDIR(:,ID_FORC) ,ZDIR(:,ID_FORC+1)       )

 
       !
       ! coherence between solar zenithal angle and radiation
       !
       ZSW(:) = 0.
       DO JLOOP=1,SIZE(XDIR_SW,2)
         ZSW(:) = ZSW(:) + XDIR_SW(:,JLOOP) + XSCA_SW(:,JLOOP)
       END DO
       WHERE (ZSW(:)>0.)
         XZENITH  = MIN (XZENITH ,XPI/2.-0.01)
         XZENITH2 = MIN (XZENITH2,XPI/2.-0.01)
       ELSEWHERE
         XZENITH  = MAX (XZENITH ,XPI/2.)
         XZENITH2 = MAX (XZENITH2,XPI/2.)
       END WHERE
       ! updates time
       ZTIMEC= ZTIMEC+ XTSTEP_SURF

       !
       ! run Surface
       !
       CALL IO_BUFF_CLEAN_N

!$OMP PARALLEL DO SCHEDULE(DYNAMIC,1) &  
!$OMP& PRIVATE (JKGLO,IBL,ICEND,IEND,ZZCO2,ZQVM) 
 
  DO JKGLO=1,INI,NPROMA    

    IBL=(JKGLO-1)/NPROMA+1
    ICEND=MIN(NPROMA,INI-JKGLO+1)
    IEND=JKGLO+ICEND-1
    PRINT*,'IBL JKGLLO INI IEND ICEND NPROMA = ',IBL,JKGLO,INI,IEND,ICEND,NPROMA

    DO JJ=1,ICEND
      ZZCO2(JJ)=XCO2(JKGLO+JJ-1)/XRHOA(JKGLO+JJ-1)
      ZQVM(JJ)=XQA(JKGLO+JJ-1)/XRHOA(JKGLO+JJ-1)
    ENDDO

    CALL ARO_GROUND_PARAM( KBL=IBL,KGPCOMP=INI,&
     & KLON=ICEND,KST=1,KEND=ICEND, KSTEP=NSTEP,  &
     & KRR=NRR,KSW=IBANDS,KSV=ISCAL,KDGUNG=1, KDGUXG=NI,KDLUNG= 1,KDLUXG= NJ,LD_SURFEX_KFROM=.FALSE.,&
     & LD_MPA=.TRUE.,CCOUPLING='E',LDXFUMSE=.FALSE.,&
     & KINDAT=NINDAT,PRHGMT=ZTIME,PTIMEC=ZTIMEC,PSOVR=ZTIME, PCOSDEL=0., PSINDEL=1.,  &
     & PINDX=ZINDX(JKGLO:IEND),PINDY=ZINDY(JKGLO:IEND), &
     & PUM=XU(JKGLO:IEND), &
     & PVM=XV(JKGLO:IEND), &
     & PTM=XTA(JKGLO:IEND),PQVM=ZQVM(1:ICEND),&
     & PSVM=XSV(JKGLO:IEND,:), &
     & PCCO2=ZZCO2(1),PRHODREF=XRHOA(JKGLO:IEND), &
     & PPABSM=XPA(JKGLO:IEND), PSURF=XPS(JKGLO:IEND), &
     & PTSTEP=XTSTEP_SURF,PZZ=XZREF(JKGLO:IEND),PZS=XZS(JKGLO:IEND), PZSEPS=ZZSEPS, &
     & PMU0=COS(XZENITH(JKGLO:IEND)),PMU0N=COS(XZENITH2(JKGLO:IEND)),&
     & PLON=ZLON(JKGLO:IEND),&
     & PGEMU=SIN(ZLAT(JKGLO:IEND)),PSW_BANDS=XSW_BANDS,&
     & PINPRR=XRAIN(JKGLO:IEND),PINPRS=XSNOW(JKGLO:IEND), &
     & PINPRG=ZINPRG(JKGLO:IEND), &
     & PFRTHDS=XLW(JKGLO:IEND),PFRSOSCDS=XSCA_SW(JKGLO:IEND,1:IBANDS), &
     & PFRSODIDS=XDIR_SW(JKGLO:IEND,1:IBANDS),&
     & PCFAQ= XPEQ_A_COEF(JKGLO:IEND),PCFATH=XPET_A_COEF(JKGLO:IEND),&
     & PCFAU=XPEW_A_COEF(JKGLO:IEND), &
     & PCFBQ=ZCFBQ(JKGLO:IEND),PCFBTH=XPET_B_COEF(JKGLO:IEND),&
     & PCFBU=ZCFBU(JKGLO:IEND), &
     & PCFBV=ZCFBV(JKGLO:IEND),&
     & PSFTH=XSFTH(JKGLO:IEND),PSFRV=XSFTQ(JKGLO:IEND), &
     & PSFSV=XSFTS(JKGLO:IEND,:),PSFCO2=XSFCO2(JKGLO:IEND), &
     & PSFU=XSFU(JKGLO:IEND),PSFV=XSFV(JKGLO:IEND), &
     & PDIR_ALB=XDIR_ALB(JKGLO:IEND,1:IBANDS),PSCA_ALB=XSCA_ALB(JKGLO:IEND,1:IBANDS), &
     & PTSRAD=XTSRAD(JKGLO:IEND),PEMIS=XEMIS(JKGLO:IEND),LWNETF=ZLWNET(JKGLO:IEND))

    IF (LLMSE_DIAG) &
    CALL ARO_GROUND_DIAG( KBL=IBL,KGPCOMP= INI, &
     & KLON=ICEND,KST=1,KEND=ICEND,KLEV=1,KORDER= 1,  &
     & KDGUNG=1, KDGUXG=NI, KDLUNG=1,KDLUXG= NJ,OSURFEX_KFROM= .FALSE.,&
     & PZS=XZS(JKGLO:IEND),PFEV=XSFTQ(JKGLO:IEND), &
     & PUM=XU(JKGLO:IEND), &
     & PVM=XV(JKGLO:IEND), &
     & PHEIGHT=XZREF(JKGLO:IEND), &
     & PLWNET=ZLWNET(JKGLO:IEND),PSWNET=ZSWNET,&
     & PINDX=ZINDX(JKGLO:IEND),PINDY=ZINDY(JKGLO:IEND), &
     & PQS=ZQSURF(JKGLO:IEND),PGZ0=ZGZ0(JKGLO:IEND),PGZ0H=ZGZ0H(JKGLO:IEND), &
     & PT2M=ZZT2M(JKGLO:IEND),PQ2M=ZDUMMY(JKGLO:IEND),PRH2M=ZDUMMY(JKGLO:IEND), &
     & PU10M=ZDUMMY(JKGLO:IEND),PV10M=ZDUMMY(JKGLO:IEND), &
     & PU10N=ZDUMMY(JKGLO:IEND),PV10N=ZDUMMY(JKGLO:IEND), &
     & PFCLL=ZDUMMY(JKGLO:IEND),PFCLN=ZDUMMY(JKGLO:IEND), &
     & PFEVL=ZDUMMY(JKGLO:IEND),PFEVN=ZDUMMY(JKGLO:IEND), &
     & PSSO_STDEV=ZDUMMY(JKGLO:IEND),PTWSNOW=ZDUMMY(JKGLO:IEND), &
     & PBUDLW=ZDUMMY(JKGLO:IEND),PBUDSW=ZDUMMY(JKGLO:IEND), &
     & PLE=ZDUMMY(JKGLO:IEND),PTOWN=ZDUMMY(JKGLO:IEND), &
		 & PCD=ZDUMMY(JKGLO:IEND),PCH=ZDUMMY(JKGLO:IEND))
                                           
  ENDDO 
!$OMP END PARALLEL DO


       ! updates time
       ZTIME = ZTIME + XTSTEP_SURF
       CALL ADD_FORECAST_TO_DATE_SURF(IYEAR, IMONTH, IDAY, ZTIME)
       !
       ! ecrit Surface
       !
       !
       IF (MOD(ZTIMEC,XTSTEP_OUTPUT) == 0. .AND. CTIMESERIES_FILETYPE/='NONE  ') THEN
         PRINT*,'ECRITURE FICHIER', ZTIME,XTSTEP_OUTPUT,NSTEP,NSTOP     
          !* name of the file
          IF (CTIMESERIES_FILETYPE=="ASCII " .OR. &
               CTIMESERIES_FILETYPE=="LFI   " .OR. &
               CTIMESERIES_FILETYPE=="FA    "      ) THEN 
            !
            ZTIME_OUT  = ZTIME
            IDAY_OUT   = IDAY
            IMONTH_OUT = IMONTH
            IYEAR_OUT  = IYEAR
            !
            IF(LOUT_TIMENAME)THEN
              ! if true, change the name of output file at the end of a day
              ! (ex: 19860502_00h00 -> 19860501_24h00)                     
               IF(ZTIME==0.0)THEN
                  ZTIME_OUT = 86400.
                  IDAY_OUT   = IDAY-1
                  IF(IDAY_OUT==0)THEN
                     IMONTH_OUT = IMONTH - 1
                     IF(IMONTH_OUT==0)THEN
                        IMONTH_OUT=12
                        IYEAR_OUT = IYEAR - 1
                     ENDIF
                     SELECT CASE (IMONTH_OUT)
                            CASE(4,6,9,11)
                                IDAY_OUT=30
                            CASE(1,3,5,7:8,10,12)
                                IDAY_OUT=31
                            CASE(2)
                                IF( ((MOD(IYEAR_OUT,4)==0).AND.(MOD(IYEAR_OUT,100)/=0)) .OR. (MOD(IYEAR_OUT,400)==0))THEN 
                                   IDAY_OUT=29
                                ELSE
                                   IDAY_OUT=28
                                ENDIF
                     END SELECT
                  ENDIF
               ENDIF
               !
            ENDIF
            !
            WRITE(YTAG,FMT='(I4.4,I2.2,I2.2,A1,I2.2,A1,I2.2)') IYEAR_OUT,IMONTH_OUT,IDAY_OUT,&
                   '_',INT(ZTIME_OUT/3600.),'h',NINT(ZTIME_OUT)/60-60*INT(ZTIME_OUT/3600.)  
            CFILEOUT    = ADJUSTL(ADJUSTR(CSURFFILE)//'.'//YTAG//'.txt')
            CFILEOUT_LFI= ADJUSTL(ADJUSTR(CSURFFILE)//'.'//YTAG)
            CFILEOUT_FA = ADJUSTL(ADJUSTR(CSURFFILE)//'.'//YTAG//'.fa')

            IF (CTIMESERIES_FILETYPE=='FA    ') THEN
              IDATEF(1)=IYEAR
              IDATEF(2)=IMONTH
              IDATEF(3)=IDAY
              IDATEF(4)=NINT(ZTIME/3600.) 
              IDATEF(5)=NINT(ZTIME/60.) - IDATEF(4) * 60 
              IDATEF(6)=1 
              IDATEF(7:11)=0                      
              CALL FAITOU(IRET,NUNIT_FA,.TRUE.,CFILEOUT_FA,'NEW',.TRUE.,.FALSE.,IVERBFA,0,INB,CDNOMC) 
              CALL FANDAR(IRET,NUNIT_FA,IDATEF)

            END IF
          END IF
          !
          XSTARTW = XSTARTW + 1
          NWRITE  = NWRITE  + 1
          LTIME_WRITTEN(:)=.FALSE.          
          CALL IO_BUFF_CLEAN_N
!         Attention codÃ© pour NPROC=1 uniquement
!          CALL ARO_SURF_DIAG(.TRUE.,NSTOP,NSTEP,NSTEP+1,1)
          !
          IF (CTIMESERIES_FILETYPE=='FA    ') THEN
            CALL FAIRME(IRET,NUNIT_FA,'UNKNOWN')
          END IF
          !* add informations in the file
          IF (CTIMESERIES_FILETYPE=='LFI   ' .AND. LMNH_COMPATIBLE) CALL WRITE_HEADER_MNH
       ENDIF
       NSTEP=NSTEP+1
       !
   END DO
   !
   IF (LPRINT) THEN
      IF (MOD(ZTIMEC,XDAY) == 0.) THEN
         ICOUNT = ICOUNT + 1
         WRITE(*,'(A7,I4,A2,I4)')'  DAY :',ICOUNT,' /',INT(ZDURATION/XDAY)
      ENDIF
   ENDIF
   !
END DO
  PRINT*,'fin run XTSRAD=',XTSRAD
  PRINT*,'fin run XEMIS=',XEMIS
  PRINT*,'fin run XDIR_ALB=',XDIR_ALB
  PRINT*,'fin run XSCA_ALB=',XSCA_ALB
!
! --------------------------------------------------------------------------------------
!
!*    3.     write restart file
!            ------------------
!
IF ( LRESTART ) THEN
  !* name of the file
  CFILEOUT    = ADJUSTL(ADJUSTR(CSURFFILE)//'.txt')
  CFILEOUT_LFI= CSURFFILE
  CFILEOUT_FA = ADJUSTL(ADJUSTR(CSURFFILE)//'.fa')

  !* opens the file
  IF (CSURF_FILETYPE=='FA    ') THEN
    LFANOCOMPACT = .TRUE.
    IDATEF(1)=IYEAR
    IDATEF(2)=IMONTH
    IDATEF(3)=IDAY
    IDATEF(4)=NINT(ZTIME/3600.) 
    IDATEF(5)=NINT(ZTIME/60.) - IDATEF(4) * 60 
    IDATEF(6)=1 
    IDATEF(7:11)=0  
    CALL FAITOU(IRET,NUNIT_FA,.TRUE.,CFILEOUT_FA,'NEW',.TRUE.,.FALSE.,IVERBFA,0,INB,CDNOMC)
    CALL FANDAR(IRET,NUNIT_FA,IDATEF)
  END IF

  !
  CALL FLAG_UPDATE(YSURFEX_ARO_CUR%IM%DGI, &
                  &YSURFEX_ARO_CUR%DGU,    &
                  &.FALSE.,.TRUE.,.FALSE.,.FALSE.)
  !
  !* writes into the file
  CALL IO_BUFF_CLEAN_N
  CALL WRITE_SURF_ATM_N(YSURFEX_ARO_CUR,CSURF_FILETYPE,'ALL',LLAND_USE)
  IF(CSURF_FILETYPE/='FA    ')THEN
     CALL FLAG_DIAG_UPDATE(&
                           YSURFEX_ARO_CUR%FM%CHF,&
                           YSURFEX_ARO_CUR%IM%CHI,&
                           YSURFEX_ARO_CUR%SM%CHS,&
                           YSURFEX_ARO_CUR%TM%CHT,&
                           YSURFEX_ARO_CUR%WM%CHW,&
                           YSURFEX_ARO_CUR%IM%DGEI,&
                           YSURFEX_ARO_CUR%FM%DGF,&
                           YSURFEX_ARO_CUR%IM%DGI,&
                           YSURFEX_ARO_CUR%FM%DGMF,&
                           YSURFEX_ARO_CUR%IM%DGMI,&
                           YSURFEX_ARO_CUR%TM%DGMTO,&
                           YSURFEX_ARO_CUR%SM%DGO,&
                           YSURFEX_ARO_CUR%SM%DGS,&
                           YSURFEX_ARO_CUR%SM%DGSI,&
                           YSURFEX_ARO_CUR%DGU,&
                           YSURFEX_ARO_CUR%TM%DGT,&
                           YSURFEX_ARO_CUR%WM%DGW,&
                           YSURFEX_ARO_CUR%IM%I,&
                           YSURFEX_ARO_CUR%U,&
                           .FALSE.,.TRUE.,0,.FALSE.,.FALSE.,.FALSE.,&
                           .FALSE.,0,0,.FALSE.,.FALSE.,.FALSE.,&
                           .FALSE.,.FALSE.,.FALSE.,.FALSE.,.FALSE.,&
                           .FALSE.,.FALSE.)
     CALL WRITE_DIAG_SURF_ATM_N(YSURFEX_ARO_CUR,CSURF_FILETYPE,'ALL')
  ENDIF
  !* closes the file
  IF (CSURF_FILETYPE=='FA    ') THEN
    CALL FAIRME(IRET,NUNIT_FA,'UNKNOWN')
  END IF
  !* add informations in the file
  IF (CSURF_FILETYPE=='LFI   ' .AND. LMNH_COMPATIBLE) CALL WRITE_HEADER_MNH

END IF
!
! --------------------------------------------------------------------------------------
!
!*    4.     inquiry mode
!            ------------
!
IF ( LINQUIRE ) THEN
!
   ALLOCATE( ZSEA       ( INI ) )
   ALLOCATE( ZWATER     ( INI ) )
   ALLOCATE( ZNATURE    ( INI ) )
   ALLOCATE( ZTOWN      ( INI ) )
   ALLOCATE( ZT2M       ( INI ) )
   ALLOCATE( ZQ2M       ( INI ) )
   ALLOCATE( ZZ0        ( INI ) )
   ALLOCATE( ZZ0H       ( INI ) )
   ALLOCATE( ZQS_SEA    ( INI ) )
   ALLOCATE( ZQS_WATER  ( INI ) )
   ALLOCATE( ZQS_NATURE ( INI ) )
   ALLOCATE( ZQS_TOWN   ( INI ) )
   ALLOCATE( ZPSNG      ( INI ) )
   ALLOCATE( ZPSNV      ( INI ) )
   ALLOCATE( ZZ0EFF     ( INI ) )
   ALLOCATE( ZZS        ( INI ) )
   !
  ! CALL GET_SURF_VAR_n(CSURF_FILETYPE,INI,PSEA=ZSEA,PWATER=ZWATER,PNATURE=ZNATURE,PTOWN=ZTOWN, &
  !                      PT2M=ZT2M,PQ2M=ZQ2M,PZ0=ZZ0,PZ0H=ZZ0H,PZ0EFF=ZZ0EFF,PQS_SEA=ZQS_SEA,    &
  !                      PQS_WATER=ZQS_WATER,PQS_NATURE=ZQS_NATURE,PQS_TOWN=ZQS_TOWN,            &
  !                      PPSNG=ZPSNG,PPSNV=ZPSNV,PZS=ZZS                                         ) 
   !
   WRITE(*,'(A32,I4,A3,I4)') ' GRID BOXES CONTAINING SEA    : ',COUNT( ZSEA    (:) > 0. ),' / ',INI
   WRITE(*,'(A32,I4,A3,I4)') ' GRID BOXES CONTAINING WATER  : ',COUNT( ZWATER  (:) > 0. ),' / ',INI
   WRITE(*,'(A32,I4,A3,I4)') ' GRID BOXES CONTAINING NATURE : ',COUNT( ZNATURE (:) > 0. ),' / ',INI
   WRITE(*,'(A32,I4,A3,I4)') ' GRID BOXES CONTAINING TOWN   : ',COUNT( ZTOWN   (:) > 0. ),' / ',INI
   WRITE(*,*)'ZZ0    = ',ZZ0
   WRITE(*,*)'ZZ0EFF = ',ZZ0EFF
   WRITE(*,*)'ZZS = ',ZZS
   WRITE(*,*)'MINVAL(ZZS) = ',MINVAL(ZZS),' MAXVAL(ZZS) = ',MAXVAL(ZZS)
   !
ENDIF   
!
! --------------------------------------------------------------------------------------
IF (CFORCING_FILETYPE=='ASCII ' .OR. CFORCING_FILETYPE=='BINARY') CALL OPEN_CLOSE_BIN_ASC_FORC('CLOSE',CFORCING_FILETYPE,'R')

IF (CFORCING_FILETYPE=='NETCDF') CALL CLOSE_FILEIN_OL
IF (CTIMESERIES_FILETYPE=='OFFLIN') CALL CLOSE_FILEOUT_OL
!
!
!*    5.     Close parallelized I/O
!            ----------------------
!
CLOSE(ILUOUT)
!
WRITE(*,*) ' '
WRITE(*,*) '    --------------------------'
WRITE(*,*) '    | OFFLINE ENDS CORRECTLY |'
WRITE(*,*) '    --------------------------'
WRITE(*,*) ' '
!
DEALLOCATE(NSTA)
DEALLOCATE(NONL)
DEALLOCATE(NLOENG)
DEALLOCATE(ZALBDIR)
DEALLOCATE(ZALBSCA)
DEALLOCATE(ZEMIS)
DEALLOCATE(ZVTS)
DEALLOCATE(ZITM)
DEALLOCATE(ZDUMMY)
CALL DEALLOC_SURFEX
IF (LHOOK) CALL DR_HOOK('OFFLINE',1,ZHOOK_HANDLE)
! --------------------------------------------------------------------------------------
!
END PROGRAM OFFLINE
