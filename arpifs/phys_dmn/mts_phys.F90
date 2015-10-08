SUBROUTINE MTS_PHYS(YDDIMV,KIDIA,KFDIA,KLON,KLEV,PGEMU,PGELAM,POROG,PAPRS,PAPRSF,&
     &            PLNPR,PALPH,PU,PV,PT,PQ,PQO3,PQLI,PQICE,PNEB,PTS,PITM,&
     &            PUCLS,PVCLS,PTCLS,PQCLS,&
     &            PTBMSAT7,PTBMSAT8,PTBMSAT9,PTBGOES11,PTBGOES12,PTBMTSAT1)

  !**** *MTS_PHYS*

  !     PURPOSE
  !     -------
  !**   INTERFACE
  !     ---------
  !     *CALL* *MTS_PHYS*
  
  ! - INPUT .
  !   ------
  ! KIDIA, KFDIA : START/END OF HORIZONTAL LOOP  (IST,ILONLOC IN *CPG*).
  ! KLON         : HORIZONTAL DIMENSION          (NPROMA IN *CPG*).
  ! KLEV         : END OF VERTICAL LOOP AND VERTICAL DIMENSION(NFLEVG IN *CPG*).
  ! PGEMU        : SINE OF GEOGRAPHICAL LATITUDE.
  ! PGELAM       : GEOGRAPHICAL LONGITUDE.
  ! POROG        : SURFACE OROGRAPHY .
  ! PAPRS        : PRESSURE ON HALF-LEVELS.
  ! PAPRSF       : PRESSURE ON FULL LEVELS.
  ! PLNPR        : LOG(PAPRS(JLEV)/PAPRS(JLEV-1)) (FOR HYDROSTATICS).
  ! PALPH        : LOG(PAPRS(JLEV)/PAPRSF(JLEV)) (FOR HYDROSTATICS).
  ! PU           : X-COMPONENT OF WIND.
  ! PV           : Y-COMPONENT OF WIND.
  ! PT           : TEMPERATURE.
  ! PQ           : SPECIFIC HUMIDITY OF WATER VAPOUR.
  ! PQO3         : OZONE MIXING RATIO (MASS).
  ! PQLI         : SPECIFIC HUMIDITY OF LIQUID WATER FOR RADIATION.
  ! PQICE        : SPECIFIC HUMIDITY OF SOLID WATER FOR RADIATION.
  ! PNEB         : FRACTIONAL CLOUDINESS FOR RADIATION.
  ! PTS          : SURFACE LAYER TEMPERATURE.
  ! PITM         : LAND/SEA MASK.
  ! PUCLS        : U-COMPONENT OF WIND AT 10 METERS (DIAGNOSTIC).
  ! PVCLS        : V-COMPONENT OF WIND AT 10 METERS (DIAGNOSTIC).
  ! PTCLS        : TEMPERATURE AT 2 METERS (DIAGNOSTIC).
  ! PQCLS        : SPECIFIC HUMIDITY AT 2 METERS (DIAGNOSTIC).
  
  ! - OUTPUT .
  !   ------
  ! PTBMSATn     : SIMULATED BRIGHTNESS TEMPERATURE (K) FOR MeteoSat-n
  ! PTBGOESnn    : SIMULATED BRIGHTNESS TEMPERATURE (K) FOR Goes-nn
  ! PTBMTSATn    : SIMULATED BRIGHTNESS TEMPERATURE (K) FOR MTSat-n
  
  ! - AUTHORS .
  !   ------
  ! ???

  ! - MODIFICATIONS .
  !   ------
  !   18-Apr-2014   LF. Meunier   Spring cleaning & avoiding useless allocates
  !   18-Arp-2014   LF. Meunier   Support for LRTTOV_INTERPOL=.T.
  !   K. Yessad (July 2014): Move some variables.
  !   12-Sep-2014   V. Guidard    Add GOES-13 & 15 & MTSAT-2 + bugfix
  !   C. Lupu (Nov 2014) : Error checking (no more hardcoding)
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

  !-------------------------------------------------
  
  
USE YOMDIMV    , ONLY : TDIMV
  USE PARKIND1  ,ONLY : JPIM     ,JPRB
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  USE YOMLUN   , ONLY : NULOUT 
  USE YOMCST   , ONLY : RPI,RA
  USE YOMMP0   , ONLY : NPRINTLEV
  USE YOMDIMF  , ONLY : YRDIMF
  USE YOMMTS   , ONLY : NTYPE, LUBIQUITAIRE, LISP_HYBRID
  USE YOMSATS  , ONLY : NJPPF, RADPRE, NVALCHAN_MTS, O3CLRT, O3CLRT_N, SATGRP_TABLE
  USE SATS_MIX , ONLY : NLSAT
  USE YOMRIP   , ONLY : YRRIP
  USE RTTOV_EC_MOD, ONLY : RTTOV_EC_OPTS
  USE RTTOV_CONST, ONLY : ERRORSTATUS_SUCCESS 
 
!---------------------------------------------------------------------------------

  IMPLICIT NONE
  
  !-------------------------------------------------
  ! DUMMY VARIABLES.
  !-------------------------------------------------

TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
  INTEGER(KIND=JPIM), INTENT(IN) :: KIDIA
  INTEGER(KIND=JPIM), INTENT(IN) :: KFDIA
  INTEGER(KIND=JPIM), INTENT(IN) :: KLON
  INTEGER(KIND=JPIM), INTENT(IN) :: KLEV

  REAL(KIND=JPRB) ,INTENT(IN) :: PGEMU(KLON)
  REAL(KIND=JPRB) ,INTENT(IN) :: PGELAM(KLON)
  REAL(KIND=JPRB) ,INTENT(IN) :: POROG(KLON)
  REAL(KIND=JPRB) ,INTENT(IN) :: PTS(KLON)
  REAL(KIND=JPRB) ,INTENT(IN) :: PITM(KLON)
  REAL(KIND=JPRB) ,INTENT(IN) :: PTCLS(KLON)
  REAL(KIND=JPRB) ,INTENT(IN) :: PQCLS(KLON)
  REAL(KIND=JPRB) ,INTENT(IN) :: PUCLS(KLON)
  REAL(KIND=JPRB) ,INTENT(IN) :: PVCLS(KLON)

  REAL(KIND=JPRB) ,INTENT(IN) :: PAPRS(KLON,0:YDDIMV%NFLEVG)
  REAL(KIND=JPRB) ,INTENT(IN) :: PQO3(KLON,0:YDDIMV%NFLEVG)

  REAL(KIND=JPRB) ,INTENT(IN) :: PAPRSF(KLON,YDDIMV%NFLEVG)
  REAL(KIND=JPRB) ,INTENT(IN) :: PLNPR(KLON,YDDIMV%NFLEVG)
  REAL(KIND=JPRB) ,INTENT(IN) :: PALPH(KLON,YDDIMV%NFLEVG)
  REAL(KIND=JPRB) ,INTENT(IN) :: PU(KLON,YDDIMV%NFLEVG)
  REAL(KIND=JPRB) ,INTENT(IN) :: PV(KLON,YDDIMV%NFLEVG)
  REAL(KIND=JPRB) ,INTENT(IN) :: PT(KLON,YDDIMV%NFLEVG)
  REAL(KIND=JPRB) ,INTENT(IN) :: PQ(KLON,YDDIMV%NFLEVG)
  REAL(KIND=JPRB) ,INTENT(IN) :: PQLI(KLON,YDDIMV%NFLEVG)
  REAL(KIND=JPRB) ,INTENT(IN) :: PQICE(KLON,YDDIMV%NFLEVG)
  REAL(KIND=JPRB) ,INTENT(IN) :: PNEB(KLON,YDDIMV%NFLEVG)

  REAL(KIND=JPRB) ,INTENT(OUT), TARGET :: PTBMSAT7(KLON,2), PTBMSAT8(KLON,8)
  REAL(KIND=JPRB) ,INTENT(OUT), TARGET :: PTBMSAT9(KLON,8)
  REAL(KIND=JPRB) ,INTENT(OUT), TARGET :: PTBGOES11(KLON,4), PTBGOES12(KLON,4)
  REAL(KIND=JPRB) ,INTENT(OUT), TARGET :: PTBMTSAT1(KLON,4)

!---------------------------------------------------------------------------------

  !-------------------------------------------------
  ! LOCAL VARIABLES.
  !-------------------------------------------------

  ! Array for post-processed variables
  REAL(KIND=JPRB), ALLOCATABLE :: ZPRES(:, :)
  REAL(KIND=JPRB), ALLOCATABLE :: ZTQOPP5(:, :, :)

  ! Temporary array for LL_LINTERP=.F.
  CHARACTER(LEN=3) :: CLPP
  INTEGER(KIND=JPIM) :: IPMOTOV
  INTEGER(KIND=JPIM) :: ICOUNT(KLON)
  ! ZTSTAR5      : Surface temperature (see CTSTAR).
  REAL(KIND=JPRB), ALLOCATABLE :: ZTSTAR5(:)
  ! ZT05         : Surface temperature (see CTSTAR).
  REAL(KIND=JPRB), ALLOCATABLE :: ZT05(:)
  ! ZPXP5,ZPXPD5 : Intermediate variables (see PPINIT)
  REAL(KIND=JPRB), ALLOCATABLE :: ZPXP5(:,:,:)
  REAL(KIND=JPRB), ALLOCATABLE :: ZPXPD5(:,:,:)
  REAL(KIND=JPRB), ALLOCATABLE :: ZHPPH(:, :, :)
  REAL(KIND=JPRB), ALLOCATABLE :: ZROFIN(:,:)
  REAL(KIND=JPRB), ALLOCATABLE :: ZROFOUT(:,:)
  REAL(KIND=JPRB) :: ZU1(KLON,0:YDDIMV%NFLEVG)
  REAL(KIND=JPRB) :: ZV1(KLON,0:YDDIMV%NFLEVG)
  REAL(KIND=JPRB) :: ZT1(KLON,0:YDDIMV%NFLEVG)
  REAL(KIND=JPRB) :: ZQO31(KLON,0:YDDIMV%NFLEVG)
  REAL(KIND=JPRB) :: ZQ1(KLON,0:YDDIMV%NFLEVG)
  REAL(KIND=JPRB) :: ZQLI1(KLON,0:YDDIMV%NFLEVG)
  REAL(KIND=JPRB) :: ZQICE1(KLON,0:YDDIMV%NFLEVG)
  REAL(KIND=JPRB) :: ZNEB1(KLON,0:YDDIMV%NFLEVG)
  ! Variables for bulky extrapolation to 0.5 Pa
  REAL(KIND=JPRB), DIMENSION(83) :: ZPRED1, ZPRED2, ZTTOP
  INTEGER(KIND=JPIM) :: JPROF, JDIFFMIN
  REAL(KIND=JPRB) :: ZDIFFMIN, ZDIFF_1, ZDIFF_2

  ! Temporary arrays to handle packets of data
  INTEGER(KIND=JPIM) :: ILON, IPACK, ILONFIN, IDONE, JJPACK
  INTEGER(KIND=JPIM) :: ICHPF, IMXCHPF
  INTEGER(KIND=JPIM) :: ISURF(NJPPF)
  REAL(KIND=JPRB) :: ZTS(NJPPF)
  REAL(KIND=JPRB) :: ZTCLS(NJPPF)
  REAL(KIND=JPRB) :: ZQCLS(NJPPF)
  REAL(KIND=JPRB) :: ZAPRS(NJPPF)
  REAL(KIND=JPRB) :: ZUCLS(NJPPF)
  REAL(KIND=JPRB) :: ZVCLS(NJPPF)
  REAL(KIND=JPRB) :: ZCTP(NJPPF)
  REAL(KIND=JPRB) :: ZCAMT(NJPPF)
  REAL(KIND=JPRB) :: ZZLAT(NJPPF)
  REAL(KIND=JPRB) :: ZZLON(NJPPF)
  REAL(KIND=JPRB) :: ZOROG(NJPPF)
    ! ZANGL        : Satellite local zenith angle (deg) .
    ! ZANGA        : Satellite local azimuth angle (deg)
    ! ZANGS        : Solar zenith angle at surface (deg)
    ! ZANGSA       : Relative sat. solar azimuth angle.
  REAL(KIND=JPRB) :: ZANGL(NJPPF)
  REAL(KIND=JPRB) :: ZANGS(NJPPF)
  REAL(KIND=JPRB) :: ZANGA(NJPPF)
  REAL(KIND=JPRB) :: ZANGSA(NJPPF)
    ! Depends on the number of channels ...
  INTEGER(KIND=JPIM), ALLOCATABLE :: ICHID(:), IPFID(:)
  REAL(KIND=JPRB), ALLOCATABLE    :: ZTAUSFC(:),ZEMIS(:)
  REAL(KIND=JPRB), ALLOCATABLE    :: ZTBCLR(:)
  REAL(KIND=JPRB), ALLOCATABLE    :: ZRADCLR(:)
  REAL(KIND=JPRB), ALLOCATABLE    :: ZTBTOT(:)
  REAL(KIND=JPRB), ALLOCATABLE    :: ZRADTOT(:)
  REAL(KIND=JPRB), ALLOCATABLE    :: ZRADCLD(:)
  REAL(KIND=JPRB), ALLOCATABLE    :: ZRADCLDLEV(:,:)
  REAL(KIND=JPRB), ALLOCATABLE    :: ZOBS(:)
  REAL(KIND=JPRB), ALLOCATABLE    :: ZVAROUT(:,:)
  REAL(KIND=JPRB), ALLOCATABLE    :: ZTAU(:,:)
    ! Depends on the number of levels
  REAL(KIND=JPRB), ALLOCATABLE    :: ZAV(:,:,:)
  REAL(KIND=JPRB), ALLOCATABLE    :: ZPPRES(:,:)

  ! Output brightness temperatures (temporary)
  REAL(KIND=JPRB), POINTER        :: ZTBCLD_INT(:, :)

  INTEGER(KIND=JPIM) :: IFAIL
  INTEGER(KIND=JPIM) :: JLEV
  INTEGER(KIND=JPIM) :: JSERIES,ILONLOC,JCH,JFIELD,INLAMTOP,JLON
  INTEGER(KIND=JPIM) :: INAV, ICHANMAX(SIZE(SATGRP_TABLE)), IC, IERR
  INTEGER(KIND=JPIM) :: JTOPLEVELS, IRT_LEVELS
  REAL(KIND=JPRB) :: ZDG2RAD, ZRAD2DG
  REAL(KIND=JPRB) :: ZLAT,ZLON,ZLONSAT,ZGAMMA,ZCOSGAMMA,ZHSAT,ZANGLRAD
  REAL(KIND=JPRB) :: ZANGSRAD,ZMU0
  REAL(KIND=JPRB) :: ZMASK(KLON)

  LOGICAL :: LL_RETR_EMIS_TSKIN

  TYPE(RTTOV_EC_OPTS) :: EC_OPTS

  REAL(KIND=JPRB) :: ZHOOK_HANDLE

!---------------------------------------------------------------------------------

#include "getcparam.h"

#include "abor1.intfb.h"
#include "ppinit.intfb.h"
#include "ctstar.intfb.h"
#include "ppobsa.intfb.h"
#include "rttov_ec.h"
#include "rttov_ec_alloc.h"
#include "extrap.intfb.h"
#include "hradp_ml_o3clrt.intfb.h"
!---------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MTS_PHYS',0,ZHOOK_HANDLE)
ASSOCIATE(NPPM=>YRDIMF%NPPM, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & RCODEC=>YRRIP%RCODEC, RCOVSR=>YRRIP%RCOVSR, RSIDEC=>YRRIP%RSIDEC, &
 & RSIVSR=>YRRIP%RSIVSR)
!---------------------------------------------------------------------------------

  IF (KFDIA > KLON) CALL ABOR1('MTS_PHYS: KFDIA > KLON')
  IF (KIDIA /= 1) THEN

     !-------------------------------------------------
     ! The physics is designed to be run in the horizontal from KIDIA to KFDIA.
     ! The RTTOV code is designed to be run in the horizontal from 1 to KNPF.
     ! If it happens on some architecture that the physics is run with KIDIA /= 1,
     ! some code will have to be added here to shift the arrays coming from physics.
     !-------------------------------------------------

     CALL ABOR1('MTS_PHYS/ABOR1: KIDIA /= 1. ARRAYS FROM PHYSICS NEED TO BE SHIFTED!')
  ENDIF

  !-------------------------------------------------
  ! Default initialization.
  !-------------------------------------------------

  IERR=0
  CALL GETCPARAM(KNAV=INAV)
  ZDG2RAD=RPI/180._JPRB
  ZRAD2DG=180._JPRB/RPI
  ZHSAT=35800000._JPRB

  PTBMSAT7(:,:)=0._JPRB
  PTBMSAT8(:,:)=0._JPRB
  PTBMSAT9(:,:)=0._JPRB
  PTBGOES11(:,:)=0._JPRB
  PTBGOES12(:,:)=0._JPRB
  PTBMTSAT1(:,:)=0._JPRB

  EC_OPTS%LCLOUD = .TRUE.
  EC_OPTS%LTRACER = .FALSE.
  IF (EC_OPTS%LINTERP) THEN
    IRT_LEVELS = NFLEVG+1
  ELSE
    IRT_LEVELS = NLSAT
  ENDIF

  ILON=KFDIA-KIDIA+1

  !                 1. PREPARATION OF INTERPOLATION
  !                 -------------------------------

  ALLOCATE(ZPRES(KLON,IRT_LEVELS)) 
  ALLOCATE(ZTQOPP5(KLON,IRT_LEVELS,INAV+2)) 

  IF (EC_OPTS%LINTERP) THEN

    !               2. Postprocess T, q and O3 to model levels
    !               -------------------------------------------------

    ! Pressure
    ZPRES(KIDIA:KFDIA,1:NFLEVG)=PAPRSF(KIDIA:KFDIA,1:NFLEVG)*0.01_JPRB
    ! Last level is the surface
    ZPRES(KIDIA:KFDIA,NFLEVG+1)=PAPRS(KIDIA:KFDIA,NFLEVG)*0.01_JPRB

    ! Ozone
    CALL HRADP_ML_O3CLRT(ILON, NFLEVG, PAPRSF(KIDIA:KFDIA,1:NFLEVG), &
                                     & ZTQOPP5(KIDIA:KFDIA,1:NFLEVG,3))

    DO JLEV=1,NFLEVG
      DO JLON=KIDIA,KFDIA
        ! Temperature
        ZTQOPP5(JLON,JLEV,1)=PT(JLON,JLEV)
        ! specific humidity
        ZTQOPP5(JLON,JLEV,2)=MAX(PQ(JLON,JLEV),1.E-10_JPRB )
        ! Cloud liquid water
        ZTQOPP5(JLON,JLEV,4)=MAX(0.0_JPRB, PQLI(JLON,JLEV))
        IF (PNEB(JLON,JLEV) > 0.01_JPRB) THEN
          ZTQOPP5(JLON,JLEV,4)=ZTQOPP5(JLON,JLEV,4) / PNEB(JLON,JLEV)
        ELSE
          ZTQOPP5(JLON,JLEV,4)=0.0_JPRB
        ENDIF
        ! Cloud ice water
        ZTQOPP5(JLON,JLEV,5)=MAX(0.0_JPRB, PQICE(JLON,JLEV))
        IF (PNEB(JLON,JLEV) > 0.01_JPRB) THEN
          ZTQOPP5(JLON,JLEV,5)=ZTQOPP5(JLON,JLEV,5) / PNEB(JLON,JLEV)
          ZTQOPP5(JLON,JLEV,5)=MIN(0.005_JPRB, ZTQOPP5(JLON,JLEV,5))
        ELSE
          ZTQOPP5(JLON,JLEV,5)=0.0_JPRB
        ENDIF
        ! Cloud content
        ZTQOPP5(JLON,JLEV,6)=PNEB(JLON,JLEV)
      ENDDO
    ENDDO

    ! Juste take value of the lowest level for the surface... (LFM: same thing in radtr_ml, don't know why...)
    DO JFIELD=1,INAV+2
      DO JLON=KIDIA,KFDIA
        ZTQOPP5(JLON,NFLEVG+1,JFIELD)=ZTQOPP5(JLON,NFLEVG,JFIELD)
      ENDDO
    ENDDO

  ELSE !EC_OPTS%LINTERP


    !               2. Postprocess T, q and O3 to fix pressure levels
    !               -------------------------------------------------

    !*             Switches

    !*              Types of TOVS/RAD1C/SSMI/REO3 processing
    !                 LLTOVCC=Cloud cleared radiances, with 1D-Var
    !                 LLRAD1C=Calibrated 'raw' radiances, no 1D-Var
    !                 LLREO3=Retrieved ozone layers
    !                 SSMI is LLTOVCC. METEOSAT is LLRAD1C

    ALLOCATE(ZTSTAR5(KLON))
    ALLOCATE(ZT05(KLON))
    ALLOCATE(ZPXP5(KLON,0:NFLEVG,NPPM))
    ALLOCATE(ZPXPD5(KLON,0:NFLEVG,NPPM))
    ALLOCATE(ZHPPH(KLON,NLSAT,INAV+2))

    ! Safety check for the climatological ozone profile
    IF (O3CLRT_N /= NLSAT) THEN
      CALL ABOR1('HRADPTL: O3CLRT_N /= NLSAT something is wrong')
    ENDIF

    !*              COMPUTE ADITIONAL FIELDS

    CALL PPINIT (KLON,KIDIA,KFDIA,NFLEVG,NPPM,PAPRS(1:KLON,0:NFLEVG),&
                 & PAPRSF(1:KLON,1:NFLEVG),                     &
                 & ZPXP5(1:KLON,0:NFLEVG,1:NPPM),               &
                 & ZPXPD5(1:KLON,0:NFLEVG,1:NPPM))

    !*              COMPUTE T* AND T0

    CALL CTSTAR(KLON,KIDIA,KFDIA,                            &
         &           PT(KIDIA:KFDIA,NFLEVG),PAPRS(KIDIA:KFDIA,NFLEVG),&
         &           PAPRSF(KIDIA:KFDIA,NFLEVG),POROG,ZTSTAR5,ZT05)

    ICOUNT(:)=NLSAT
    DO JLEV=1,NLSAT
       ZPRES(KIDIA:KFDIA,JLEV)=RADPRE(JLEV)
    ENDDO

    !-------------------------------------------------
    ! Copy NFLEVG arrays on (NFLEVG+1) arrays.
    !-------------------------------------------------

    DO JLEV=1,NFLEVG
       DO JLON=KIDIA,KFDIA
          ZU1(JLON,JLEV)=PU(JLON,JLEV)
          ZV1(JLON,JLEV)=PV(JLON,JLEV)
          ZT1(JLON,JLEV)=PT(JLON,JLEV)
          ZQ1(JLON,JLEV)=PQ(JLON,JLEV)
          ZQO31(JLON,JLEV)=PQO3(JLON,JLEV)
          ZQLI1(JLON,JLEV)= PQLI(JLON,JLEV)
          ZQICE1(JLON,JLEV)=PQICE(JLON,JLEV)
          ZNEB1(JLON,JLEV)=PNEB(JLON,JLEV)
       ENDDO
    ENDDO
    DO JLON=KIDIA,KFDIA
       ZU1(JLON,0)=ZU1(JLON,1)
       ZV1(JLON,0)=ZV1(JLON,1)
       ZT1(JLON,0)=ZT1(JLON,1)
       ZQ1(JLON,0)=ZQ1(JLON,1)
       ZQO31(JLON,0)=ZQO31(JLON,1)
       ZQLI1(JLON,0)=ZQLI1(JLON,1)
       ZQICE1(JLON,0)=ZQICE1(JLON,1)
       ZNEB1(JLON,0)=ZNEB1(JLON,1)
    ENDDO

    !-------------------------------------------------
    ! Interpolate from the (NFLEVG+1) levels to the RTTOV NLSAT ad hoc levels.
    ! In input: individual arrays: ZU1,ZV1,ZT1,ZQ1,ZQO3,...
    ! In output: the array ZHPPH.
    !-------------------------------------------------

    CLPP='TVC'
    CALL PPOBSA(KLON,ILON,NLSAT,CLPP,NTYPE,ICOUNT(1:KLON),NFLEVG,NPPM, &
         &  ZPRES(1:KLON,1:NLSAT),POROG(1:KLON),PAPRS(1:KLON,0:NFLEVG),&
         &  PAPRSF(1:KLON,1:NFLEVG),ZPXP5(1:KLON,0:NFLEVG,1:NPPM),     &
         &  ZPXPD5(1:KLON,0:NFLEVG,1:NPPM),ZU1(1:KLON,0:NFLEVG),       &
         &  ZV1(1:KLON,0:NFLEVG),ZT1(1:KLON,0:NFLEVG),ZQ1(1:KLON,0:NFLEVG),&
         &  ZQO31(1:KLON,0:NFLEVG),ZQLI1(1:KLON,0:NFLEVG),&
         &  ZQICE1(1:KLON,0:NFLEVG),ZNEB1(1:KLON,0:NFLEVG),       &
         &  ZTSTAR5(1:KLON),ZT05(1:KLON),PLNPR(1:KLON,1:NFLEVG),PALPH(1:KLON,1:NFLEVG), &
         &  INAV+2,ZHPPH(1:KLON,1:NLSAT,1:INAV+2))

    ZPRES(KIDIA:KFDIA,1:NLSAT)=ZPRES(KIDIA:KFDIA,1:NLSAT)*0.01_JPRB

    DO JLEV=1,NLSAT
      DO JLON=KIDIA,KFDIA
        ! Temperature
        ZTQOPP5(JLON,JLEV,1)=ZHPPH(JLON,JLEV,1)
        ! specific humidity
        ZTQOPP5(JLON,JLEV,2)=MAX(ZHPPH(JLON,JLEV,2),1.E-10_JPRB )
        ! Ozone: output from PPOBSA not used,
        ! amelioration temporaire pour l'O3 en prenant la climato fournie par RTTOV
        ! stockee dans le module YOMSATS
        ZTQOPP5(JLON,JLEV,3)=O3CLRT(JLEV)
        ! Cloud liquid water
        ZTQOPP5(JLON,JLEV,4)=MAX(0.0_JPRB, ZHPPH(JLON,JLEV,5))
        IF (ZHPPH(JLON,JLEV,4) > 0.01_JPRB) THEN
          ZTQOPP5(JLON,JLEV,4)=ZTQOPP5(JLON,JLEV,4) /ZHPPH(JLON,JLEV,4)
        ELSE
          ZTQOPP5(JLON,JLEV,4)=0.0_JPRB
        ENDIF
        ! Cloud ice water
        ZTQOPP5(JLON,JLEV,5)=MAX(0.0_JPRB, ZHPPH(JLON,JLEV,6))
        IF (ZHPPH(JLON,JLEV,4) > 0.01_JPRB) THEN
          ZTQOPP5(JLON,JLEV,5)=ZTQOPP5(JLON,JLEV,5) /ZHPPH(JLON,JLEV,4)
          ZTQOPP5(JLON,JLEV,5)=MIN(0.005_JPRB, ZTQOPP5(JLON,JLEV,5))
        ELSE
          ZTQOPP5(JLON,JLEV,5)=0.0_JPRB
        ENDIF
        ! Cloud content
        ZTQOPP5(JLON,JLEV,6)=ZHPPH(JLON,JLEV,4)
      ENDDO
    ENDDO

    !-------------------------------------------------
    ! Extrapolate temperature above model's top.
    !-------------------------------------------------

    INLAMTOP=0
    DO JLEV=1,NLSAT
      DO JLON=KIDIA,KFDIA
        IF( NINT(RADPRE(JLEV)) < NINT(PAPRSF(JLON,1)) ) INLAMTOP=JLEV
      ENDDO
    ENDDO

    IF (INLAMTOP == 0) THEN
      IF (NPRINTLEV >= 2) THEN
        WRITE(NULOUT,*) 'HRADP: No need to extrapolate'
      ENDIF
    ELSE
      IF (INLAMTOP > 1) THEN
        IF (NPRINTLEV >= 2) THEN
          WRITE(NULOUT,*) 'MTS_PHYS:',INLAMTOP,' levels to extrapolate. First, call EXTRAP'
        ENDIF
        IPMOTOV=(NLSAT-1)-INLAMTOP
        ALLOCATE(ZROFIN(KLON,IPMOTOV))
        ALLOCATE(ZROFOUT(KLON,NLSAT-1))
        ZROFIN(KIDIA:KFDIA,1:IPMOTOV)=ZHPPH(KIDIA:KFDIA,INLAMTOP+1:NLSAT-1, 1)
        CALL EXTRAP(ZROFIN(KIDIA:KFDIA,:),ZROFOUT(KIDIA:KFDIA,:),ILON)
        DO JLEV=2,INLAMTOP
          ZTQOPP5(KIDIA:KFDIA,JLEV,1)=ZROFOUT(KIDIA:KFDIA,JLEV-1)
        ENDDO
        DEALLOCATE(ZROFIN,ZROFOUT)
      ENDIF
      IF (NPRINTLEV >= 2) THEN
        WRITE(NULOUT,*) 'MTS_PHYS: extrapolate one level up to 0.5 Pa'
      ENDIF
      ZTTOP(1:83) = (/ 202.7030 ,176.4000 ,173.9660 ,179.3860 ,207.1270 ,214.7100 ,192.2810 ,172.3100 ,191.3460 ,203.2410 ,&
                      &193.1580 ,187.7400 ,201.3120 ,189.8240 ,181.4150 ,212.2700 ,189.3360 ,181.6790 ,195.7930 ,172.7570 ,&
                      &207.5560 ,187.2180 ,197.5560 ,179.3240 ,179.2950 ,196.1830 ,189.2650 ,192.2860 ,206.6300 ,194.1560 ,&
                      &193.4880 ,190.1890 ,202.4960 ,182.0610 ,184.4490 ,208.8760 ,187.2890 ,172.7770 ,179.2380 ,201.7560 ,&
                      &189.4390 ,178.1040 ,190.9620 ,180.0230 ,207.4650 ,211.5590 ,192.1730 ,189.3160 ,191.2930 ,176.7200 ,&
                      &179.3220 ,204.8190 ,182.2670 ,187.5710 ,212.2630 ,194.9290 ,186.0080 ,175.8330 ,180.9790 ,196.1650 ,&
                      &182.5790 ,205.6600 ,178.5490 ,179.8370 ,184.5970 ,180.5930 ,200.9330 ,181.1190 ,207.9790 ,196.8110 ,&
                      &211.3160 ,187.2540 ,182.6510 ,199.9620 ,167.6200 ,185.4520 ,197.4780 ,209.3460 ,213.5340 ,193.1020 ,&
                      &159.6160 ,223.5940 ,191.3130 /)
      ZPRED1(1:83) = (/ 240.6695 ,225.8650 ,232.3345 ,234.2210 ,243.2945 ,249.0885 ,225.1950 ,233.5330 ,221.5320 ,240.9365 ,&
                       &225.4080 ,229.0710 ,239.0620 ,230.2680 ,225.7345 ,254.6835 ,228.5045 ,220.5875 ,237.8340 ,238.6425 ,&
                       &252.5790 ,225.2905 ,248.9000 ,228.2810 ,226.6295 ,228.8615 ,235.1585 ,240.7995 ,241.2835 ,231.7500 ,&
                       &242.2305 ,239.7345 ,235.0135 ,228.6795 ,227.8125 ,256.0970 ,237.5790 ,239.1935 ,226.6450 ,237.8210 ,&
                       &228.9940 ,227.8190 ,238.5620 ,224.2975 ,244.2075 ,250.0070 ,232.3640 ,231.7870 ,229.7300 ,225.5275 ,&
                       &228.2780 ,249.7050 ,220.8850 ,238.1190 ,246.7635 ,241.2380 ,230.8350 ,241.3450 ,227.6035 ,242.7370 ,&
                       &226.0710 ,250.5640 ,223.9475 ,228.4740 ,220.9040 ,228.4565 ,242.7830 ,224.6920 ,249.2935 ,240.8595 ,&
                       &257.5725 ,241.7585 ,241.4165 ,243.8925 ,231.9915 ,221.3555 ,236.0420 ,254.1745 ,247.8035 ,249.5670 ,&
                       &210.6215 ,266.3070 ,235.9285 /)
      ZPRED2(1:83) = (/ 254.5255 ,250.8515 ,261.1530 ,262.2565 ,257.6870 ,257.4200 ,251.0820 ,264.2585 ,252.7535 ,267.0105 ,&
                       &239.0535 ,257.3815 ,243.6780 ,245.8415 ,249.7615 ,262.6250 ,261.7185 ,249.8385 ,260.1185 ,266.0455 ,&
                       &261.0005 ,254.4635 ,262.5900 ,250.3860 ,252.4505 ,253.6920 ,256.0985 ,269.1740 ,267.9095 ,250.3500 ,&
                       &267.8705 ,260.8250 ,264.2440 ,252.8815 ,256.6445 ,267.2175 ,255.7875 ,267.2975 ,252.3920 ,248.5575 ,&
                       &256.5170 ,255.7665 ,253.0890 ,249.2860 ,254.5450 ,254.4190 ,258.4210 ,246.5355 ,257.4255 ,256.8010 ,&
                       &250.3020 ,269.0030 ,252.1125 ,266.4655 ,260.4835 ,258.0755 ,261.2085 ,265.4190 ,254.6665 ,265.6240 ,&
                       &249.1360 ,260.6410 ,254.4180 ,253.8130 ,251.1980 ,253.3725 ,280.4645 ,255.8310 ,259.1615 ,263.2200 ,&
                       &292.9500 ,274.1670 ,269.9870 ,284.4255 ,259.8285 ,238.3495 ,239.5515 ,268.9025 ,253.5280 ,273.2605 ,&
                       &230.6445 ,295.7265 ,258.4835 /)
      DO JLON=KIDIA,KFDIA
        ZDIFFMIN=99999_JPRB
        DO JPROF=1, 83
          ZDIFF_1 = (ZTQOPP5(JLON,2,1) - ZPRED1(JPROF))**2
          ZDIFF_2 = (ZTQOPP5(JLON,3,1) - ZPRED2(JPROF))**2
          IF (ZDIFF_1 + ZDIFF_2 < ZDIFFMIN) THEN
            ZDIFFMIN = ZDIFF_1 + ZDIFF_2
            JDIFFMIN = JPROF
          ENDIF
        ENDDO
        ZTQOPP5(JLON,1,1) = ZTTOP(JDIFFMIN)
      ENDDO
    ENDIF

    DEALLOCATE(ZTSTAR5)
    DEALLOCATE(ZT05)
    DEALLOCATE(ZPXP5)
    DEALLOCATE(ZPXPD5)
    DEALLOCATE(ZHPPH)

  ENDIF !LL_LINTERP

  !              Cloudy radiance computation
  !              ------------------------------

  !-------------------------------------------------
  ! Deal with horizontal dimensionning: the physics has horizontal dimension ILON.
  ! The RTTOV code has  has horizontal dimension NJPPF.
  ! One casts the ILON arrays into packets of NJPPF.
  !-------------------------------------------------

  ! Setup the number of packets
  IPACK=ILON/NJPPF+1
  ILONFIN=MOD(ILON,NJPPF)
  IF(ILONFIN == 0) THEN
     IPACK=IPACK-1
     ILONFIN=NJPPF
  ENDIF

  ! For each satellite, find the number of channels
  DO JSERIES=1, SIZE(SATGRP_TABLE) ! Loop over satellites
     ICHANMAX(JSERIES)=0
     DO IC=1,SIZE(NVALCHAN_MTS,1)
        IF ( NVALCHAN_MTS(IC,JSERIES) /= 0) ICHANMAX(JSERIES)=ICHANMAX(JSERIES)+1
     ENDDO
  ENDDO

  ! Allocate temporary arrays for packets processing...
    ! Maximum number of profile-channel pairs
  IMXCHPF=NJPPF*MAXVAL(ICHANMAX)
    ! Inputs
  ALLOCATE (ICHID(IMXCHPF))
  ALLOCATE (IPFID(IMXCHPF))
  ALLOCATE (ZEMIS(IMXCHPF))
  ALLOCATE (ZAV(IRT_LEVELS,INAV+2,NJPPF)) 
  ALLOCATE (ZPPRES(IRT_LEVELS,NJPPF))
    ! Outputs
  ALLOCATE (ZTAU(IRT_LEVELS,IMXCHPF))
  ALLOCATE (ZTAUSFC(IMXCHPF))
  ALLOCATE (ZTBCLR(IMXCHPF))
  ALLOCATE (ZTBTOT(IMXCHPF))
  ALLOCATE (ZRADCLR(IMXCHPF))
  ALLOCATE (ZRADTOT(IMXCHPF))
  ALLOCATE (ZRADCLD(IMXCHPF))
  ALLOCATE (ZRADCLDLEV(IRT_LEVELS,IMXCHPF))
  ALLOCATE (ZOBS(IMXCHPF))
  ALLOCATE (ZVAROUT(4,IMXCHPF))

  DO JSERIES=1, SIZE(SATGRP_TABLE) ! Loop over satellites

    ! Work only on known satellites
    IF (   SATGRP_TABLE(JSERIES)%RTSERIES==3 .OR. &
         & SATGRP_TABLE(JSERIES)%RTSERIES==4 .OR. &
         & SATGRP_TABLE(JSERIES)%RTSERIES==15 ) THEN

      ! Satellite longitude and output arrays
      SELECT CASE(SATGRP_TABLE(JSERIES)%RTSERIES)
      CASE(3)
         SELECT CASE(SATGRP_TABLE(JSERIES)%RTID)
         CASE(7)
            ZLONSAT=57.5
            ZTBCLD_INT => PTBMSAT7
         CASE(8)
            ZLONSAT=3.4
            ZTBCLD_INT => PTBMSAT8
         CASE(9)
            ZLONSAT=0.
            ZTBCLD_INT => PTBMSAT9
         END SELECT
      CASE(4)
         SELECT CASE(SATGRP_TABLE(JSERIES)%RTID)
         CASE(11,15)
            ZLONSAT=-135.
            ZTBCLD_INT => PTBGOES11
         CASE(12,13)
            ZLONSAT=-75.
            ZTBCLD_INT => PTBGOES12
         END SELECT
      CASE(15)
         SELECT CASE(SATGRP_TABLE(JSERIES)%RTID)
         CASE(2,140)
            ZLONSAT=145.
            ZTBCLD_INT => PTBMTSAT1
         END SELECT
      END SELECT

      ! Number of levels to add above the model top
      IF (EC_OPTS%LINTERP) THEN
        JTOPLEVELS = SATGRP_TABLE(JSERIES)%NTOPLEVELS
      ELSE
        ! (because it was already dealt with before)
        JTOPLEVELS = 0
      ENDIF

      ! *      mask initialisation for each satellite
      ! *       -------------------------------------
      ZMASK=1._JPRB

      ! *       Make packets, Call RT-code.
      ! *       --------------------------------

      IDONE=0
      DO JJPACK=1,IPACK
        !-------------------------------------------------
        ! The width of the current packet is ILONLOC.
        !-------------------------------------------------

        IF(JJPACK == IPACK) THEN
           ILONLOC=ILONFIN
        ELSE
           ILONLOC=NJPPF
        ENDIF

        ! *      Set indices of TOVS channels and Setup emissivity
        ! *      ----------------------------------

        ICHPF=0
        DO JLON=1,ILONLOC
           DO JCH=1,ICHANMAX(JSERIES)
              ICHPF=ICHPF+1
              ICHID(ICHPF)=NVALCHAN_MTS(JCH,JSERIES)
              IPFID(ICHPF)=JLON
              ZEMIS(ICHPF)=1._JPRB
           ENDDO
        ENDDO

        IMXCHPF=ICHANMAX(JSERIES)*ILONLOC
        CALL RTTOV_EC_ALLOC(IFAIL, JSERIES, IMXCHPF, ILONLOC, IRT_LEVELS + JTOPLEVELS, &
         &    EC_OPTS, 1_JPIM)
        IF (IFAIL /= 0) CALL ABOR1('MTS_PHYS: PROBLEM IN RTTOV_EC_ALLOC 1')


        ! *    Temperature, WV and O3 and cloud properties
        ! *    ------------------------------------------

        DO JFIELD=1,INAV+2
          DO JLON=1,ILONLOC
            ZAV(1:IRT_LEVELS,JFIELD,JLON)=ZTQOPP5(IDONE+JLON,1:IRT_LEVELS,JFIELD)
          ENDDO
        ENDDO

        DO JLON=1,ILONLOC

          !-------------------------------------------------
          ! First half level pressure.
          !-------------------------------------------------

          ZPPRES(1:IRT_LEVELS,JLON) = ZPRES(JLON+IDONE,1:IRT_LEVELS)


          !-------------------------------------------------
          ! 2m and 10m values.
          !-------------------------------------------------

          ZTS(JLON)=PTS(JLON+IDONE)
          ZTCLS(JLON)=PTCLS(JLON+IDONE)
          ZQCLS(JLON)=MAX(1.E-07_JPRB,PQCLS(JLON+IDONE))
          ZAPRS(JLON)=PAPRS(JLON+IDONE,NFLEVG) * 0.01_JPRB
          ZUCLS(JLON)=PUCLS(JLON+IDONE)
          ZVCLS(JLON)=PVCLS(JLON+IDONE)

          !-------------------------------------------------
          ! Surface properties.
          !-------------------------------------------------

          ISURF(JLON)=1-NINT(PITM(JLON+IDONE)) ! Surface type (0=land, 1=sea, 2=ice/snow)

          ZOROG(JLON)=POROG(JLON+IDONE)
          ZLAT=ASIN(PGEMU(JLON+IDONE))
          ZLON=PGELAM(JLON+IDONE)

          ZZLAT(JLON)=ZLAT * ZRAD2DG
          ZZLON(JLON)=ZLON * ZRAD2DG

          ZCOSGAMMA=COS(ZLAT)*COS(ZLON-ZLONSAT*ZDG2RAD)
          ZGAMMA=ACOS(ZCOSGAMMA)
          ZANGLRAD=ZGAMMA+ATAN(RA*SIN(ZGAMMA)/(RA+ZHSAT-RA*ZCOSGAMMA))
          ZANGL(JLON)=ZANGLRAD * ZRAD2DG
          ! the maximum value for the zenital angle allowed for RTTOV is 75 degrees
          ! elimination de cette contrainte pour avoir un satellite ubiquitaire
          ! toujours au dessus du point courant
          IF (LUBIQUITAIRE) THEN
            ZANGL(JLON)=0._JPRB
          ELSE
            IF( ZANGL(JLON) >= 74._JPRB) THEN
              ZMASK(JLON+IDONE)=0._JPRB
              ZANGL(JLON)=0._JPRB
            ENDIF
          ENDIF

          ! calcul de l'angle zenithal solaire
          ZMU0=MAX( RSIDEC*PGEMU(JLON+IDONE)&
               &  -RCODEC*RCOVSR*SQRT(1.0_JPRB-PGEMU(JLON+IDONE)**2)*COS(ZLON)&
               &  +RCODEC*RSIVSR*SQRT(1.0_JPRB-PGEMU(JLON+IDONE)**2)*SIN(ZLON)&
               &  ,0.0_JPRB)
          ZANGSRAD=ACOS(ZMU0)
          ZANGS(JLON)=ZANGSRAD * ZRAD2DG

          ZANGA(JLON)=0._JPRB
          ZANGSA(JLON)=0._JPRB

        ENDDO

        IF (LISP_HYBRID) ZMASK(:) = 1._JPRB

        ! *   Perform radiative transfer calculations
        ! *    ---------------------------------------------

        ! WARNING ! Preliminary version of code using RTTOV 9
        ! Not yet validated - Vincent Guidard

        LL_RETR_EMIS_TSKIN = .FALSE.
        
        ZCTP(:)=500.0_JPRB
        ZCAMT(:)=0.0_JPRB

        IF (NPRINTLEV >= 2) THEN
          DO JLON=1,ILONLOC
            DO JLEV=1,IRT_LEVELS
              WRITE (NULOUT,*) 'MTS_PHYS: ZAV(JLEV,1:INAV+2,JLON)=',ZAV(JLEV,1:INAV+2,JLON)
            ENDDO
          ENDDO
        
          WRITE (NULOUT,*) 'SHAPE(ICHID)=',SHAPE(ICHID)
          WRITE (NULOUT,*) 'SHAPE(IPFID)=',SHAPE(IPFID)
          WRITE (NULOUT,*) 'SHAPE(ZPPRES)=',SHAPE(ZPPRES)
          WRITE (NULOUT,*) 'SHAPE(ZAV)=',SHAPE(ZAV)
          WRITE (NULOUT,*) 'SHAPE(ISURF)=',SHAPE(ISURF)
          WRITE (NULOUT,*) 'SHAPE(ZEMIS)=',SHAPE(ZEMIS)
          WRITE (NULOUT,*) 'SHAPE(ZANGL)=',SHAPE(ZANGL)
          WRITE (NULOUT,*) 'SHAPE(ZANGA)=',SHAPE(ZANGA)
          WRITE (NULOUT,*) 'SHAPE(ZANGS)=',SHAPE(ZANGS)
          WRITE (NULOUT,*) 'SHAPE(ZANGSA)=',SHAPE(ZANGSA)
          WRITE (NULOUT,*) 'SHAPE(ZZLAT)=',SHAPE(ZZLAT)
          WRITE (NULOUT,*) 'SHAPE(ZOROG)=',SHAPE(ZOROG)
          WRITE (NULOUT,*) 'SHAPE(ZTBCLR)=',SHAPE(ZTBCLR)
          WRITE (NULOUT,*) 'SHAPE(ZRADCLR)=',SHAPE(ZRADCLR)
          WRITE (NULOUT,*) 'SHAPE(ZTBTOT)=',SHAPE(ZTBTOT)
          WRITE (NULOUT,*) 'SHAPE(ZRADTOT)=',SHAPE(ZRADTOT)
          WRITE (NULOUT,*) 'SHAPE(ZRADCLD)=',SHAPE(ZRADCLD)
          WRITE (NULOUT,*) 'SHAPE(ZRADCLDLEV)=',SHAPE(ZRADCLDLEV)
          WRITE (NULOUT,*) 'SHAPE(ZTAU)=',SHAPE(ZTAU)
          WRITE (NULOUT,*) 'SHAPE(ZTAUSFC)=',SHAPE(ZTAUSFC)
          WRITE (NULOUT,*) 'SHAPE(ZOBS)=',SHAPE(ZOBS)
          WRITE (NULOUT,*) 'SHAPE(ZVAROUT)=',SHAPE(ZVAROUT)
          WRITE (NULOUT,*) 'ILONLOC,IMXCHPF,IRT_LEVELS,INAV+2',&
           & ILONLOC,IMXCHPF,IRT_LEVELS,INAV+2
        ENDIF

        CALL RTTOV_EC(IFAIL, JSERIES, IMXCHPF, ILONLOC, IRT_LEVELS, JTOPLEVELS, &
             &    INAV+2, ICHID(1:IMXCHPF), IPFID(1:IMXCHPF),                   &
             &    ZPPRES(1:IRT_LEVELS,1:ILONLOC),                               &
             &    ZAV(1:IRT_LEVELS,1:INAV+2,1:ILONLOC),                         &
             &    ZTCLS(1:ILONLOC),ZQCLS(1:ILONLOC),ZAPRS(1:ILONLOC),           &
             &    ZUCLS(1:ILONLOC),ZVCLS(1:ILONLOC),                            &
             &    ZCTP(1:ILONLOC),ZCAMT(1:ILONLOC),ZTS(1:ILONLOC),              &
             &    ISURF(1:ILONLOC), ZEMIS(1:IMXCHPF),                           &
             &    ZANGL(1:ILONLOC), ZANGA(1:ILONLOC), ZANGS(1:ILONLOC),         &
             &    ZANGSA(1:ILONLOC), ZZLAT(1:ILONLOC), ZZLON(1:ILONLOC),        &
             &    ZOROG(1:ILONLOC), EC_OPTS,                                    &
             &    ZTBCLR(1:IMXCHPF), ZRADCLR(1:IMXCHPF), ZTBTOT(1:IMXCHPF),     &
             &    ZRADTOT(1:IMXCHPF), ZRADCLD(1:IMXCHPF),                       &
             &    ZRADCLDLEV(1:IRT_LEVELS,1:IMXCHPF),                           &
             &    ZTAU(1:IRT_LEVELS,1:IMXCHPF), ZTAUSFC(1:IMXCHPF),             &
             &    LL_RETR_EMIS_TSKIN, ZOBS(1:IMXCHPF), ZVAROUT(1:4,1:IMXCHPF))

        IF(IFAIL /= ERRORSTATUS_SUCCESS) THEN
          WRITE (NULOUT,*) 'MTS_PHYS/ATTENTION PROBLEME DE RTTOV : IFAIL=', IFAIL
          CALL ABOR1('MTS_PHYS/ABOR1: le tableau IFAIL est non nul')
        ENDIF

        ! *    Construct output array containing model brigthness temperatures
        ! *    --------------------------------------------------------------------

        ICHPF=0
        DO JLON=1,ILONLOC
           DO  JCH=1,ICHANMAX(JSERIES)
              ICHPF=ICHPF+1
              ZTBCLD_INT(JLON+IDONE,NVALCHAN_MTS(JCH,JSERIES))=&
               & ZTBTOT(ICHPF) * ZMASK(JLON+IDONE)
           ENDDO
        ENDDO

        ! *    Deallocate arrays
        ! *    ----------------------
        CALL RTTOV_EC_ALLOC(IFAIL, JSERIES, IMXCHPF, ILONLOC, IRT_LEVELS + JTOPLEVELS, &
          &    EC_OPTS, 0_JPIM)
        IF (IFAIL /= 0) CALL ABOR1('MTS_PHYS: PROBLEM IN RTTOV_EC_ALLOC 0')

        IDONE=IDONE+ILONLOC

     ENDDO ! DO JJPACK

    ENDIF ! Work only on know satellites

  ENDDO ! Loop over satellites

  DEALLOCATE (ICHID)
  DEALLOCATE (IPFID)
  DEALLOCATE (ZEMIS)
  DEALLOCATE (ZAV)
  DEALLOCATE (ZPPRES)
  DEALLOCATE (ZTAU)
  DEALLOCATE (ZTAUSFC)
  DEALLOCATE (ZTBCLR)
  DEALLOCATE (ZTBTOT)
  DEALLOCATE (ZRADCLR)
  DEALLOCATE (ZRADTOT)
  DEALLOCATE (ZRADCLD)
  DEALLOCATE (ZRADCLDLEV)
  DEALLOCATE (ZOBS)
  DEALLOCATE (ZVAROUT)

  DEALLOCATE (ZTQOPP5) 
  DEALLOCATE (ZPRES)

!---------------------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('MTS_PHYS',1,ZHOOK_HANDLE)
END SUBROUTINE MTS_PHYS

