SUBROUTINE MTS_PHYS(KIDIA,KFDIA,KLON,KLEV,PGEMU,PGELAM,POROG,PAPRS,PAPRSF,&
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
  ! PTB          : BRIGHTNESS TEMPERATURE (K)
  ! PTBCLD       : CLOUD-AFFECTED BRIGHTNES TEMPERATURE (K)

!   Original:
!   ---------
!    ???

!   Modifications:
!   --------------
!      K. Yessad (July 2014): Move some variables.
!      C. Lupu (Nov 2014) : Error checking (no more hardcoding)
!---------------------------------------------------------------------------------
  
  USE PARKIND1  ,ONLY : JPIM     ,JPRB
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  USE YOMLUN   , ONLY : NULOUT 
  USE YOMCST   , ONLY : RPI,RA
  USE YOMMP0   , ONLY : NPRINTLEV
  USE YOMDIMV  , ONLY : YRDIMV
  USE YOMDIMF  , ONLY : YRDIMF
  USE YOMMTS   , ONLY : NSAT   ,NTYPE, LUBIQUITAIRE, LISP_HYBRID
  USE YOMDIMO  , ONLY : NMXTCHU
  
  USE YOMSATS  , ONLY : NJPPF   ,RADPRE  &
       &                    ,NVALCHAN_MTS,O3CLRT &
       &                    ,SATGRP_TABLE
  USE SATS_MIX , ONLY : LRTTOV_INTERPOL, NLSAT
  USE YOMRIP   , ONLY : YRRIP
  USE CPARAM   , ONLY : JPNAV 
  USE RTTOV_EC_MOD, ONLY : RTTOV_EC_OPTS
  USE RTTOV_CONST, ONLY : ERRORSTATUS_SUCCESS 
 
!---------------------------------------------------------------------------------

  IMPLICIT NONE
  
  !-------------------------------------------------
  ! DUMMY VARIABLES.
  !-------------------------------------------------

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

  REAL(KIND=JPRB) ,INTENT(IN) :: PAPRS(KLON,0:YRDIMV%NFLEVG)
  REAL(KIND=JPRB) ,INTENT(IN) :: PQO3(KLON,0:YRDIMV%NFLEVG)

  REAL(KIND=JPRB) ,INTENT(IN) :: PAPRSF(KLON,YRDIMV%NFLEVG)
  REAL(KIND=JPRB) ,INTENT(IN) :: PLNPR(KLON,YRDIMV%NFLEVG)
  REAL(KIND=JPRB) ,INTENT(IN) :: PALPH(KLON,YRDIMV%NFLEVG)
  REAL(KIND=JPRB) ,INTENT(IN) :: PU(KLON,YRDIMV%NFLEVG)
  REAL(KIND=JPRB) ,INTENT(IN) :: PV(KLON,YRDIMV%NFLEVG)
  REAL(KIND=JPRB) ,INTENT(IN) :: PT(KLON,YRDIMV%NFLEVG)
  REAL(KIND=JPRB) ,INTENT(IN) :: PQ(KLON,YRDIMV%NFLEVG)
  REAL(KIND=JPRB) ,INTENT(IN) :: PQLI(KLON,YRDIMV%NFLEVG)
  REAL(KIND=JPRB) ,INTENT(IN) :: PQICE(KLON,YRDIMV%NFLEVG)
  REAL(KIND=JPRB) ,INTENT(IN) :: PNEB(KLON,YRDIMV%NFLEVG)

  REAL(KIND=JPRB) ,INTENT(OUT) :: PTBMSAT7(KLON,2), PTBMSAT8(KLON,8), PTBMSAT9(KLON,8)
  REAL(KIND=JPRB) ,INTENT(OUT) :: PTBGOES11(KLON,4), PTBGOES12(KLON,4), PTBMTSAT1(KLON,4)

!---------------------------------------------------------------------------------

  !-------------------------------------------------
  ! LOCAL VARIABLES.
  !-------------------------------------------------

  ! ZTSTAR5      : Surface temperature (see CTSTAR).
  ! ZT05         : Surface temperature (see CTSTAR).
  ! ZPXP5,ZPXPD5 : Intermediate variables (see PPINIT)
  REAL(KIND=JPRB) :: ZTSTAR5(KLON)
  REAL(KIND=JPRB) :: ZT05(KLON)
  REAL(KIND=JPRB) :: ZPXP5(KLON,0:YRDIMV%NFLEVG,YRDIMF%NPPM)
  REAL(KIND=JPRB) :: ZPXPD5(KLON,0:YRDIMV%NFLEVG,YRDIMF%NPPM)


  ! ZANGL        : Satellite local zenith angle (deg) .
  ! ZANGA        : Satellite local azimuth angle (deg)
  ! ZANGS        : Solar zenith angle at surface (deg)
  ! ZANGSA       : Relative sat. solar azimuth angle.
  ! ISAT         : Satellite index
  REAL(KIND=JPRB) :: ZANGL(NJPPF)
  REAL(KIND=JPRB) :: ZANGS(NJPPF)
  REAL(KIND=JPRB) :: ZANGA(NJPPF)
  REAL(KIND=JPRB) :: ZANGSA(NJPPF)

  CHARACTER(LEN=3) :: CLPP
  INTEGER(KIND=JPIM) :: ICOUNT(KLON)
  REAL(KIND=JPRB) :: ZPRES(KLON,NLSAT)

  REAL(KIND=JPRB) :: ZTQOPP5(KLON,NLSAT,JPNAV+2)
  REAL(KIND=JPRB) :: ZHPPH(KLON,NLSAT,JPNAV+2)
  REAL(KIND=JPRB), ALLOCATABLE :: ZROFIN(:,:)
  REAL(KIND=JPRB), ALLOCATABLE :: ZROFOUT(:,:)

  REAL(KIND=JPRB) :: ZU1(KLON,0:YRDIMV%NFLEVG)
  REAL(KIND=JPRB) :: ZV1(KLON,0:YRDIMV%NFLEVG)
  REAL(KIND=JPRB) :: ZT1(KLON,0:YRDIMV%NFLEVG)
  REAL(KIND=JPRB) :: ZQO31(KLON,0:YRDIMV%NFLEVG)
  REAL(KIND=JPRB) :: ZQ1(KLON,0:YRDIMV%NFLEVG)
  REAL(KIND=JPRB) :: ZQLI1(KLON,0:YRDIMV%NFLEVG)
  REAL(KIND=JPRB) :: ZQICE1(KLON,0:YRDIMV%NFLEVG)
  REAL(KIND=JPRB) :: ZNEB1(KLON,0:YRDIMV%NFLEVG)

  INTEGER(KIND=JPIM)   :: IPMOTOV
  INTEGER(KIND=JPIM)   :: JLEV

  INTEGER(KIND=JPIM) :: ILON,IPACK,ILONFIN,IDONE,JJPACK
  INTEGER(KIND=JPIM) :: ISAT,ICHPF
  INTEGER(KIND=JPIM) :: ISURF(NJPPF)
  REAL(KIND=JPRB) :: ZTS(NJPPF)
  REAL(KIND=JPRB) :: ZTCLS(NJPPF)
  REAL(KIND=JPRB) :: ZQCLS(NJPPF)
  REAL(KIND=JPRB) :: ZAPRS(NJPPF)
  REAL(KIND=JPRB) :: ZUCLS(NJPPF)
  REAL(KIND=JPRB) :: ZVCLS(NJPPF)
  REAL(KIND=JPRB) :: ZCTP(NJPPF)
  REAL(KIND=JPRB) :: ZCAMT(NJPPF)

  REAL(KIND=JPRB), ALLOCATABLE    :: ZTAUSFC(:),ZEMIS(:)
  INTEGER(KIND=JPIM), ALLOCATABLE :: ICHID(:), IPFID(:) ! (NJPPF*NMXTCHU)

  REAL(KIND=JPRB)                              :: ZTBCLD_INT(KLON,NMXTCHU)

  INTEGER(KIND=JPIM)                           :: IFAIL
  REAL(KIND=JPRB), ALLOCATABLE                 :: ZTBCLR(:)
  REAL(KIND=JPRB), ALLOCATABLE                 :: ZRADCLR(:)
  REAL(KIND=JPRB), ALLOCATABLE                 :: ZTBTOT(:)
  REAL(KIND=JPRB), ALLOCATABLE                 :: ZRADTOT(:)
  REAL(KIND=JPRB), ALLOCATABLE                 :: ZRADCLD(:)
  REAL(KIND=JPRB), ALLOCATABLE                 :: ZRADCLDLEV(:,:)
  REAL(KIND=JPRB), ALLOCATABLE                 :: ZOBS(:)
  REAL(KIND=JPRB), ALLOCATABLE                 :: ZVAROUT(:,:)
  REAL(KIND=JPRB), ALLOCATABLE                 :: ZTAU(:,:)
  REAL(KIND=JPRB) :: ZAV(NLSAT,JPNAV+2,NJPPF)
  REAL(KIND=JPRB), ALLOCATABLE                 :: ZPPRES(:,:)
  REAL(KIND=JPRB), ALLOCATABLE                 :: ZZLAT(:)
  REAL(KIND=JPRB), ALLOCATABLE                 :: ZZLON(:)
  REAL(KIND=JPRB), ALLOCATABLE                 :: ZOROG(:)

  INTEGER(KIND=JPIM) :: JSERIES,ILONLOC,JCH,JFIELD,INLAMTOP,JLON
  INTEGER(KIND=JPIM) :: INAV, ICHANMAX, IC, IJPNSAT,IMXCHPF,IERR
  INTEGER(KIND=JPIM) :: JTOPLEVELS
  REAL(KIND=JPRB) :: ZDG2RAD
  REAL(KIND=JPRB) :: ZLAT,ZLON,ZLONSAT,ZGAMMA,ZCOSGAMMA,ZHSAT,ZANGLRAD
  REAL(KIND=JPRB) :: ZANGSRAD,ZMU0
  REAL(KIND=JPRB) :: ZMASK(KLON)

  LOGICAL :: LL_RETR_EMIS_TSKIN

  TYPE(RTTOV_EC_OPTS) :: EC_OPTS

! Variables for bulky extrapolation to 0.5 Pa
  REAL(KIND=JPRB), DIMENSION(83) :: ZPRED1,ZPRED2,ZTTOP
  INTEGER(KIND=JPIM) :: JPROF,JDIFFMIN
  REAL(KIND=JPRB) :: ZDIFFMIN,ZDIFF_1,ZDIFF_2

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

!---------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MTS_PHYS',0,ZHOOK_HANDLE)
ASSOCIATE(NPPM=>YRDIMF%NPPM, &
 & NFLEVG=>YRDIMV%NFLEVG, &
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

  EC_OPTS%LINTERP        = .FALSE.
  EC_OPTS%LCLOUD         = .TRUE.

  IERR=0
  CALL GETCPARAM(KNAV=INAV,KJPNSAT=IJPNSAT)
  ZDG2RAD=RPI/180._JPRB
  ZHSAT=35800000._JPRB

  PTBMSAT7(:,:)=0._JPRB
  PTBMSAT8(:,:)=0._JPRB
  PTBMSAT9(:,:)=0._JPRB
  PTBGOES11(:,:)=0._JPRB
  PTBGOES12(:,:)=0._JPRB
  PTBMTSAT1(:,:)=0._JPRB

  !                 1. PREPARATION OF INTERPOLATION
  !                 -------------------------------

  CALL PPINIT (KLON,KIDIA,KFDIA,NFLEVG,NPPM,PAPRS(1:KLON,0:NFLEVG),&
               & PAPRSF(1:KLON,1:NFLEVG),                     &
               & ZPXP5(1:KLON,0:NFLEVG,1:NPPM),               &
               & ZPXPD5(1:KLON,0:NFLEVG,1:NPPM))

  !*                  COMPUTE T* AND T0

  CALL CTSTAR(KLON,KIDIA,KFDIA,                            &
       &           PT(KIDIA:KFDIA,NFLEVG),PAPRS(KIDIA:KFDIA,NFLEVG),&
       &           PAPRSF(KIDIA:KFDIA,NFLEVG),POROG,ZTSTAR5,ZT05)

  !               2. Postprocess T, q and O3 to fix pressure levels
  !               -------------------------------------------------

  !*             Switches

  !*              Types of TOVS/RAD1C/SSMI/REO3 processing
  !                 LLTOVCC=Cloud cleared radiances, with 1D-Var
  !                 LLRAD1C=Calibrated 'raw' radiances, no 1D-Var
  !                 LLREO3=Retrieved ozone layers
  !                 SSMI is LLTOVCC. METEOSAT is LLRAD1C

!  ALLOCATE(ZAV(NLSAT,INAV+2,NJPPF)) 
!  ALLOCATE(ZPRES(KLON,NLSAT)) 
!  ALLOCATE(ZHPPH(KLON,NLSAT,INAV+2)) 
!  ALLOCATE(ZTQOPP5(KLON,NLSAT,INAV+2)) 

  ICOUNT(:)=NLSAT
  DO JLEV=1,NLSAT
     ZPRES(KIDIA:KFDIA,JLEV)=RADPRE(JLEV)
  ENDDO

  ILON=KFDIA-KIDIA+1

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
      ZTQOPP5(JLON,JLEV,2)=MAX(ZHPPH(JLON,JLEV,2),1.e-10_JPRB )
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
  !              Cloudy radiance computation
  !              ------------------------------

  ISAT=NSAT

  !-------------------------------------------------
  ! Deal with horizontal dimensionning: the physics has horizontal dimension ILON.
  ! The RTTOV code has  has horizontal dimension NJPPF.
  ! One casts the ILON arrays into packets of NJPPF.
  !-------------------------------------------------

  IPACK=ILON/NJPPF+1
  ILONFIN=MOD(ILON,NJPPF)
  IF(ILONFIN == 0) THEN
     IPACK=IPACK-1
     ILONFIN=NJPPF
  ENDIF

  DO JSERIES=1,SIZE(SATGRP_TABLE) ! Loop over satellites
     ! compute the number of channels
     ICHANMAX=0
     DO IC=1,SIZE(NVALCHAN_MTS,1)
        IF ( NVALCHAN_MTS(IC,JSERIES) /= 0) ICHANMAX=ICHANMAX+1
     ENDDO

     ZTBCLD_INT=0._JPRB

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

        ALLOCATE(ICHID(ILONLOC*ICHANMAX)) 
        ALLOCATE(IPFID(ILONLOC*ICHANMAX))
        ALLOCATE(ZTAUSFC(ILONLOC*ICHANMAX))
        ALLOCATE(ZEMIS(ILONLOC*ICHANMAX))

        ! *      Set indices of TOVS channels.
        ! *      ----------------------------------

        ICHPF=0
        DO JLON=1,ILONLOC
           DO JCH=1,ICHANMAX
              ICHPF=ICHPF+1
              ICHID(ICHPF)=NVALCHAN_MTS(JCH,JSERIES)
              IPFID(ICHPF)=JLON
              ZEMIS(ICHPF)=1._JPRB
           ENDDO
        ENDDO

        !-------------------------------------------------
        ! Allocate arrays.
        !-------------------------------------------------

        ALLOCATE (ZTAU(NLSAT,ICHPF))
        ALLOCATE (ZZLAT(ILONLOC))
        ALLOCATE (ZZLON(ILONLOC))
        ALLOCATE (ZOROG(ILONLOC))
        ALLOCATE (ZPPRES(NLSAT,ILONLOC))
        ALLOCATE (ZTBCLR(ICHPF))
        ALLOCATE (ZTBTOT(ICHPF))
        ALLOCATE (ZRADCLR(ICHPF))
        ALLOCATE (ZRADTOT(ICHPF))
        ALLOCATE (ZRADCLD(ICHPF))
        ALLOCATE (ZRADCLDLEV(NLSAT,ICHPF))
        ALLOCATE (ZOBS(ICHPF))
        ALLOCATE (ZVAROUT(4,ICHPF))

        IMXCHPF=ICHANMAX*ILONLOC
        CALL RTTOV_EC_ALLOC(IFAIL, ISAT, IMXCHPF, ILONLOC, NLSAT, &
         &    EC_OPTS, 1_JPIM)
        IF (IFAIL /= 0) CALL ABOR1('MTS_PHYS: PROBLEM IN RTTOV_EC_ALLOC 1')


        ! *    Temperature, WV and O3 - RTTOV levels
        ! *    ------------------------------------------

        DO JFIELD=1,INAV+2
          DO JLON=1,ILONLOC
            ZAV(1:NLSAT,JFIELD,JLON)=ZTQOPP5(IDONE+JLON,1:NLSAT,JFIELD)
          ENDDO
        ENDDO

        DO JLON=1,ILONLOC

           ZPPRES(1:NLSAT,JLON) = ZPRES(JLON+IDONE,1:NLSAT)
           !-------------------------------------------------
           ! First half level pressure.
           !-------------------------------------------------


           !-------------------------------------------------
           ! 2m and 10m values.
           !-------------------------------------------------

           ZTS(JLON)=PTS(JLON+IDONE)
           ZTCLS(JLON)=PTCLS(JLON+IDONE)
           ZQCLS(JLON)=MAX(1.E-07_JPRB,PQCLS(JLON+IDONE))
           ZAPRS(JLON)=PAPRS(JLON+IDONE,NFLEVG)/100._JPRB
           ZUCLS(JLON)=PUCLS(JLON+IDONE)
           ZVCLS(JLON)=PVCLS(JLON+IDONE)

           !-------------------------------------------------
           ! Surface properties.
           !-------------------------------------------------

           ISURF(JLON)=1-NINT(PITM(JLON+IDONE)) ! Surface type (0=land, 1=sea, 2=ice/snow)

           ZOROG(JLON)=POROG(JLON+IDONE)
           ZZLAT(JLON)=ASIN(PGEMU(JLON+IDONE))
           ZZLON(JLON)=PGELAM(JLON+IDONE)

           !-------------------------------------------------------------
           ! choice of the satellite and computation ofthe zenithal angle
           !-------------------------------------------------------------
           IF(     SATGRP_TABLE(ISAT)%rtseries==3 .OR. SATGRP_TABLE(ISAT)%rtseries==4 &
                & .OR. SATGRP_TABLE(ISAT)%rtseries==15 ) THEN


              SELECT CASE(SATGRP_TABLE(JSERIES)%rtseries)
              CASE(3)
                 SELECT CASE(SATGRP_TABLE(JSERIES)%rtid)
                 CASE(7)
                    ZLONSAT=57.5
                 CASE(8)
                    ZLONSAT=3.4
                 CASE(9)
                    ZLONSAT=0.
                 END SELECT
              CASE(4)
                 SELECT CASE(SATGRP_TABLE(JSERIES)%rtid)
                 CASE(11)
                    ZLONSAT=-135.
                 CASE(12)
                    ZLONSAT=-75.
                 END SELECT
              CASE(15)
                 SELECT CASE(SATGRP_TABLE(JSERIES)%rtid)
                 CASE(140)
                    ZLONSAT=140.
                 END SELECT
              END SELECT

              ZLAT=ASIN(PGEMU(JLON+IDONE))
              ZLON=PGELAM(JLON+IDONE)

              ZCOSGAMMA=COS(ZLAT)*COS(ZLON-ZLONSAT)
              ZGAMMA=ACOS(ZCOSGAMMA)
              ZANGLRAD=ZGAMMA+ATAN(RA*SIN(ZGAMMA)/(RA+ZHSAT-RA*ZCOSGAMMA))
              ZANGL(JLON)=ZANGLRAD/ZDG2RAD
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
           ELSE
              ZANGL(JLON)=0._JPRB
           ENDIF

           ! calcul de l'angle zenithal solaire
           ZMU0=MAX( RSIDEC*PGEMU(JLON+IDONE)&
                &  -RCODEC*RCOVSR*SQRT(1.0_JPRB-PGEMU(JLON+IDONE)**2)*COS(ZLON)&
                &  +RCODEC*RSIVSR*SQRT(1.0_JPRB-PGEMU(JLON+IDONE)**2)*SIN(ZLON)&
                &  ,0.0_JPRB)
           ZANGSRAD=ACOS(ZMU0)
           ZANGS(JLON)=ZANGSRAD/ZDG2RAD

           ZANGA(JLON)=0._JPRB
           ZANGSA(JLON)=0._JPRB
        ENDDO
        IF (LISP_HYBRID) ZMASK(:) = 1._JPRB
        ! *   Perform radiative transfer calculations
        ! *    ---------------------------------------------

        IF( LRTTOV_INTERPOL )THEN
           ! WARNING ! NOT PHASED YET !
           CALL ABOR1('LRTTOV_INTERPOL NOT SUPPORTED YET IN MTS_PHYS')
        ELSE

           ! WARNING ! Preliminary version of code using RTTOV 9
           ! Not yet validated - Vincent Guidard

           LL_RETR_EMIS_TSKIN = .FALSE.
           
           ZCTP(:)=500.0_JPRB
           ZCAMT(:)=0.0_JPRB

           IF (NPRINTLEV >= 2) THEN
             DO JLON=1,ILONLOC
               DO JLEV=1,NLSAT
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
             WRITE (NULOUT,*) 'ILONLOC,ICHPF,NLSAT,INAV+2',&
              & ILONLOC,ICHPF,NLSAT,INAV+2

           ENDIF

           JTOPLEVELS = 0
           CALL RTTOV_EC(IFAIL, ISAT, ICHPF, ILONLOC, NLSAT, JTOPLEVELS, INAV+2,  &
                &    ICHID(1:ICHPF), IPFID(1:ICHPF),                       &
                &    ZPPRES(1:NLSAT,1:ILONLOC),                            &
                &    ZAV(1:NLSAT,1:INAV+2,1:ILONLOC),                      &
                &    ZTCLS(1:ILONLOC),ZQCLS(1:ILONLOC),ZAPRS(1:ILONLOC),   &
                &    ZUCLS(1:ILONLOC),ZVCLS(1:ILONLOC),                    &
                &    ZCTP(1:ILONLOC),ZCAMT(1:ILONLOC),ZTS(1:ILONLOC),      &
                &    ISURF(1:ILONLOC), ZEMIS(1:ICHPF),                     &
                &    ZANGL(1:ILONLOC), ZANGA(1:ILONLOC), ZANGS(1:ILONLOC), &
                &    ZANGSA(1:ILONLOC), ZZLAT(1:ILONLOC), ZZLON(1:ILONLOC),&
                &    ZOROG(1:ILONLOC),                                     &
                &    EC_OPTS,                       &
                &    ZTBCLR(1:ICHPF), ZRADCLR(1:ICHPF), ZTBTOT(1:ICHPF),   &
                &    ZRADTOT(1:ICHPF), ZRADCLD(1:ICHPF),                   &
                &    ZRADCLDLEV(1:NLSAT,1:ICHPF),                          &
                &    ZTAU(1:NLSAT,1:ICHPF), ZTAUSFC(1:ICHPF),              &
                &    LL_RETR_EMIS_TSKIN, ZOBS(1:ICHPF), ZVAROUT(1:4,1:ICHPF))
        ENDIF

        IF(IFAIL /= ERRORSTATUS_SUCCESS) THEN
          WRITE (NULOUT,*) 'MTS_PHYS/ATTENTION PROBLEME DE RTTOV : IFAIL=', IFAIL
          CALL ABOR1('MTS_PHYS/ABOR1: le tableau IFAIL est non nul')
        ENDIF


        ! *    Construct output array containing model brigthness temperatures
        ! *    --------------------------------------------------------------------

        ICHPF=0
        DO JLON=1,ILONLOC
           DO  JCH=1,ICHANMAX
              ICHPF=ICHPF+1
              ZTBCLD_INT(JLON+IDONE,NVALCHAN_MTS(JCH,JSERIES))=&
               & ZTBTOT(ICHPF) * ZMASK(JLON+IDONE)
           ENDDO
        ENDDO

        ! *    Deallocate arrays
        ! *    ----------------------
        CALL RTTOV_EC_ALLOC(IFAIL, ISAT, IMXCHPF, ILONLOC, NLSAT, &
          &    EC_OPTS, 0_JPIM)
        IF (IFAIL /= 0) CALL ABOR1('MTS_PHYS: PROBLEM IN RTTOV_EC_ALLOC 0')

        DEALLOCATE (ZTAU)
        DEALLOCATE (ZZLAT)
        DEALLOCATE (ZZLON)
        DEALLOCATE (ZOROG)
        DEALLOCATE (ZPPRES)
        DEALLOCATE (ZTBCLR)
        DEALLOCATE (ZTBTOT)
        DEALLOCATE (ZRADCLR)
        DEALLOCATE (ZRADTOT)
        DEALLOCATE (ZRADCLD)
        DEALLOCATE (ZRADCLDLEV)
        DEALLOCATE (ZOBS)
        DEALLOCATE (ZVAROUT)
        DEALLOCATE (ICHID)
        DEALLOCATE (IPFID)
        DEALLOCATE (ZEMIS)
        DEALLOCATE (ZTAUSFC)

        IDONE=IDONE+ILONLOC

     ENDDO ! DO JJPACK

     SELECT CASE(SATGRP_TABLE(JSERIES)%rtseries)
     CASE(3)
        SELECT CASE(SATGRP_TABLE(JSERIES)%rtid)
        CASE(7)
           DO JCH=1,ICHANMAX
              SELECT CASE (NVALCHAN_MTS(JCH,JSERIES))
              CASE(1)
                 PTBMSAT7(:,1)=ZTBCLD_INT(:,1)
              CASE(2)
                 PTBMSAT7(:,2)=ZTBCLD_INT(:,2)
              END SELECT
           ENDDO
        CASE(8)
           DO JCH=1,ICHANMAX
              SELECT CASE (NVALCHAN_MTS(JCH,JSERIES))
              CASE(1)
                 PTBMSAT8(:,1)=ZTBCLD_INT(:,1)
              CASE(2)
                 PTBMSAT8(:,2)=ZTBCLD_INT(:,2)
              CASE(3)
                 PTBMSAT8(:,3)=ZTBCLD_INT(:,3)
              CASE(4)
                 PTBMSAT8(:,4)=ZTBCLD_INT(:,4)
              CASE(5)
                 PTBMSAT8(:,5)=ZTBCLD_INT(:,5)
              CASE(6)
                 PTBMSAT8(:,6)=ZTBCLD_INT(:,6)
              CASE(7)
                 PTBMSAT8(:,7)=ZTBCLD_INT(:,7)
              CASE(8)
                 PTBMSAT8(:,8)=ZTBCLD_INT(:,8)
              END SELECT
           ENDDO
        CASE(9)
           DO JCH=1,ICHANMAX
              SELECT CASE (NVALCHAN_MTS(JCH,JSERIES))
              CASE(1)
                 PTBMSAT9(:,1)=ZTBCLD_INT(:,1)
              CASE(2)
                 PTBMSAT9(:,2)=ZTBCLD_INT(:,2)
              CASE(3)
                 PTBMSAT9(:,3)=ZTBCLD_INT(:,3)
              CASE(4)
                 PTBMSAT9(:,4)=ZTBCLD_INT(:,4)
              CASE(5)
                 PTBMSAT9(:,5)=ZTBCLD_INT(:,5)
              CASE(6)
                 PTBMSAT9(:,6)=ZTBCLD_INT(:,6)
              CASE(7)
                 PTBMSAT9(:,7)=ZTBCLD_INT(:,7)
              CASE(8)
                 PTBMSAT9(:,8)=ZTBCLD_INT(:,8)
              END SELECT
           ENDDO
        END SELECT
     CASE(4)
        SELECT CASE(SATGRP_TABLE(JSERIES)%rtid)
        CASE(11)
           DO JCH=1,ICHANMAX
              SELECT CASE (NVALCHAN_MTS(JCH,JSERIES))
              CASE(1)
                 PTBGOES11(:,1)=ZTBCLD_INT(:,1)
              CASE(2)
                 PTBGOES11(:,2)=ZTBCLD_INT(:,2)
              CASE(3)
                 PTBGOES11(:,3)=ZTBCLD_INT(:,3)
              CASE(4)
                 PTBGOES11(:,4)=ZTBCLD_INT(:,4)
              END SELECT
           ENDDO
        CASE(12)
           DO JCH=1,ICHANMAX
              SELECT CASE (NVALCHAN_MTS(JCH,JSERIES))
              CASE(1)
                 PTBGOES12(:,1)=ZTBCLD_INT(:,1)
              CASE(2)
                 PTBGOES12(:,2)=ZTBCLD_INT(:,2)
              CASE(3)
                 PTBGOES12(:,3)=ZTBCLD_INT(:,3)
              CASE(4)
                 PTBGOES12(:,4)=ZTBCLD_INT(:,4)
              END SELECT
           ENDDO
        END SELECT
     CASE(15)
        SELECT CASE(SATGRP_TABLE(JSERIES)%rtid)
        CASE(140)
           DO JCH=1,ICHANMAX
              SELECT CASE (NVALCHAN_MTS(JCH,JSERIES))
              CASE(1)
                 PTBMTSAT1(:,1)=ZTBCLD_INT(:,1)
              CASE(2)
                 PTBMTSAT1(:,2)=ZTBCLD_INT(:,2)
              CASE(3)
                 PTBMTSAT1(:,3)=ZTBCLD_INT(:,3)
              CASE(4)
                 PTBMTSAT1(:,4)=ZTBCLD_INT(:,4)
              END SELECT
           ENDDO
        END SELECT
     END SELECT

  ENDDO

!  DEALLOCATE (ZHPPH) 
!  DEALLOCATE (ZTQOPP5) 
!  DEALLOCATE (ZPRES)
!  DEALLOCATE (ZAV) 

!---------------------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('MTS_PHYS',1,ZHOOK_HANDLE)
END SUBROUTINE MTS_PHYS

