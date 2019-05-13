SUBROUTINE MTS_PHYS(YDDIMV,YDRIP,KIDIA,KFDIA,KLON,KLEV,PGEMU,PGELAM,POROG,PAPRS,PAPRSF,&
     &            PLNPR,PALPH,PU,PV,PT,PQ,PQO3,PQLI,PQICE,PNEB,PTS,PITM,&
     &            PUCLS,PVCLS,PTCLS,PQCLS,&
     &            PTBMSAT7,PTBMSAT8,PTBMSAT9,PTBMSAT10,PTBMSAT11,&
     &            PTBGOES11,PTBGOES12,PTBGOES15,PTBGOES16,PTBGOES17,&
     &            PTBMTSAT1,PTBHIMA8)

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
  !   R. El Khatib 12-Aug-2016 optimization
  !   V. Guidard   13-May-2019 Update + add new sensors-satellites
  !-------------------------------------------------
  
  
USE YOMDIMV    , ONLY : TDIMV
  USE PARKIND1  ,ONLY : JPIM     ,JPRB
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  USE YOMLUN   , ONLY : NULOUT 
  USE YOMCST   , ONLY : RPI,RA,RG
  USE YOMMP0   , ONLY : NPRINTLEV
  USE YOMMTS   , ONLY : LUBIQUITAIRE, LISP_HYBRID
  USE YOMSATS  , ONLY : NJPPF, NVALCHAN_MTS, SATGRP_TABLE
  USE YOMRIP   , ONLY : TRIP
  USE RTTOV_EC_MOD, ONLY : RTTOV_EC_OPTS
  USE RTTOV_CONST, ONLY : ERRORSTATUS_SUCCESS 
 
!---------------------------------------------------------------------------------

  IMPLICIT NONE
  
  !-------------------------------------------------
  ! DUMMY VARIABLES.
  !-------------------------------------------------

  TYPE(TDIMV)       , INTENT(IN) :: YDDIMV
  TYPE(TRIP)        , INTENT(IN) :: YDRIP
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
  REAL(KIND=JPRB) ,INTENT(OUT), TARGET :: PTBMSAT9(KLON,8), PTBMSAT10(KLON,8)
  REAL(KIND=JPRB) ,INTENT(OUT), TARGET :: PTBMSAT11(KLON,8)
  REAL(KIND=JPRB) ,INTENT(OUT), TARGET :: PTBGOES11(KLON,4), PTBGOES12(KLON,4)
  REAL(KIND=JPRB) ,INTENT(OUT), TARGET :: PTBGOES15(KLON,4)
  REAL(KIND=JPRB) ,INTENT(OUT), TARGET :: PTBGOES16(KLON,10), PTBGOES17(KLON,10)
  REAL(KIND=JPRB) ,INTENT(OUT), TARGET :: PTBMTSAT1(KLON,4), PTBHIMA8(KLON,10)

!---------------------------------------------------------------------------------

  !-------------------------------------------------
  ! LOCAL VARIABLES.
  !-------------------------------------------------

  ! Array for post-processed variables
  REAL(KIND=JPRB), ALLOCATABLE :: ZPRES(:, :)
  REAL(KIND=JPRB), ALLOCATABLE :: ZTQOPP5(:, :, :)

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
  INTEGER(KIND=JPIM) :: JSERIES,ILONLOC,JCH,JFIELD,JLON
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
#include "rttov_ec.h"
#include "rttov_ec_alloc.h"
#include "hradp_ml_o3clrt.intfb.h"
!---------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MTS_PHYS',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG, &
 & RCODEC=>YDRIP%RCODEC, RCOVSR=>YDRIP%RCOVSR, RSIDEC=>YDRIP%RSIDEC, &
 & RSIVSR=>YDRIP%RSIVSR)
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
  PTBMSAT10(:,:)=0._JPRB 
  PTBMSAT11(:,:)=0._JPRB
  PTBGOES11(:,:)=0._JPRB
  PTBGOES12(:,:)=0._JPRB
  PTBGOES15(:,:)=0._JPRB
  PTBGOES16(:,:)=0._JPRB
  PTBGOES17(:,:)=0._JPRB
  PTBMTSAT1(:,:)=0._JPRB
  PTBHIMA8(:,:)=0._JPRB

  EC_OPTS%LCLOUD = .TRUE.
  EC_OPTS%LTRACER = .FALSE.
  IF (EC_OPTS%LINTERP) THEN
    IRT_LEVELS = NFLEVG+1
  ELSE
!    IRT_LEVELS = NLSAT
    CALL ABOR1('MTS_PHYS: RTTOV external interpolation (EC_OPTS%LINTERP=.F.) is no longer supported, cy42 onwards')
  ENDIF

  ILON=KFDIA-KIDIA+1

  !                 1. PREPARATION OF INTERPOLATION
  !                 -------------------------------

  ALLOCATE(ZPRES(KLON,IRT_LEVELS)) 
  ALLOCATE(ZTQOPP5(KLON,IRT_LEVELS,INAV+2)) 

!  IF (EC_OPTS%LINTERP) THEN

  !               2. Postprocess T, q and O3 to model levels
  !               -------------------------------------------------

  ! Pressure
  ZPRES(KIDIA:KFDIA,1:NFLEVG)=PAPRSF(KIDIA:KFDIA,1:NFLEVG)*0.01_JPRB
  ! Last level is the surface
  ZPRES(KIDIA:KFDIA,NFLEVG+1)=PAPRS(KIDIA:KFDIA,NFLEVG)*0.01_JPRB

  ! Ozone
  DO JLON=KIDIA,KFDIA
    CALL HRADP_ML_O3CLRT(NFLEVG, PAPRSF(JLON,1:NFLEVG), ZTQOPP5(JLON,1:NFLEVG,3))
  ENDDO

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

!  ENDIF !LL_LINTERP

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
    IF (   SATGRP_TABLE(JSERIES)%RTSERIES==3 .OR.&
         & SATGRP_TABLE(JSERIES)%RTSERIES==4 .OR.&
         & SATGRP_TABLE(JSERIES)%RTSERIES==15.OR.&
         & SATGRP_TABLE(JSERIES)%RTSERIES==31) THEN

      ! Satellite longitude and output arrays
      SELECT CASE(SATGRP_TABLE(JSERIES)%RTSERIES)
      CASE(3)
         SELECT CASE(SATGRP_TABLE(JSERIES)%RTID)
         CASE(7)
            ZLONSAT=57.5
            ZTBCLD_INT => PTBMSAT7
         CASE(8)
            ZLONSAT=41.5 ! since juy 2016
            ZTBCLD_INT => PTBMSAT8
         CASE(9)
            ZLONSAT=3.5
            ZTBCLD_INT => PTBMSAT9
         CASE(10)
            ZLONSAT=9.5
            ZTBCLD_INT => PTBMSAT9
         CASE(11)
            ZLONSAT=0.0
            ZTBCLD_INT => PTBMSAT11
         END SELECT
      CASE(4)
         SELECT CASE(SATGRP_TABLE(JSERIES)%RTID)
         CASE(11,15)
            ZLONSAT=-135.
            ZTBCLD_INT => PTBGOES15
         CASE(12,13)
            ZLONSAT=-75.
            ZTBCLD_INT => PTBGOES12
         CASE(16)
            ZLONSAT=-75.2
            ZTBCLD_INT => PTBGOES16
         CASE(17)
            ZLONSAT=-137
            ZTBCLD_INT => PTBGOES17
         END SELECT
      CASE(15)
         SELECT CASE(SATGRP_TABLE(JSERIES)%RTID)
         CASE(2,140)
            ZLONSAT=145.
            ZTBCLD_INT => PTBMTSAT1
         END SELECT
      CASE(31)
         SELECT CASE(SATGRP_TABLE(JSERIES)%RTID)
         CASE(8)
            ZLONSAT=140.68
            ZTBCLD_INT => PTBHIMA8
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
        IF (JJPACK == 1 .OR.(JJPACK == IPACK .AND. ILONFIN /= NJPPF)) THEN
        CALL RTTOV_EC_ALLOC(IFAIL, JSERIES, IMXCHPF, ILONLOC, IRT_LEVELS + JTOPLEVELS,&
         &    EC_OPTS, 1_JPIM)
        IF (IFAIL /= 0) CALL ABOR1('MTS_PHYS: PROBLEM IN RTTOV_EC_ALLOC 1')
        ENDIF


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

          ZOROG(JLON)=POROG(JLON+IDONE)/RG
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
 
        CALL RTTOV_EC(IFAIL, JSERIES, IMXCHPF, ILONLOC, IRT_LEVELS, JTOPLEVELS,&
             &    INAV+2, ICHID(1:IMXCHPF), IPFID(1:IMXCHPF),&
             &    ZPPRES(1:IRT_LEVELS,1:ILONLOC),&
             &    ZAV(1:IRT_LEVELS,1:INAV+2,1:ILONLOC),&
             &    ZTCLS(1:ILONLOC),ZQCLS(1:ILONLOC),ZAPRS(1:ILONLOC),&
             &    ZUCLS(1:ILONLOC),ZVCLS(1:ILONLOC),&
             &    ZCTP(1:ILONLOC),ZCAMT(1:ILONLOC),ZTS(1:ILONLOC),&
             &    ISURF(1:ILONLOC), ZEMIS(1:IMXCHPF),&
             &    ZANGL(1:ILONLOC), ZANGA(1:ILONLOC), ZANGS(1:ILONLOC),&
             &    ZANGSA(1:ILONLOC), ZZLAT(1:ILONLOC), ZZLON(1:ILONLOC),&
             &    ZOROG(1:ILONLOC), EC_OPTS,&
             &    ZTBCLR(1:IMXCHPF), ZRADCLR(1:IMXCHPF), ZTBTOT(1:IMXCHPF),&
             &    ZRADTOT(1:IMXCHPF), ZRADCLD(1:IMXCHPF),&
             &    ZRADCLDLEV(1:IRT_LEVELS,1:IMXCHPF),&
             &    ZTAU(1:IRT_LEVELS,1:IMXCHPF), ZTAUSFC(1:IMXCHPF),&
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

        IF (JJPACK == IPACK .OR.(JJPACK == IPACK-1 .AND. ILONFIN /= NJPPF)) THEN
        CALL RTTOV_EC_ALLOC(IFAIL, JSERIES, IMXCHPF, ILONLOC, IRT_LEVELS + JTOPLEVELS,&
          &    EC_OPTS, 0_JPIM)
        IF (IFAIL /= 0) CALL ABOR1('MTS_PHYS: PROBLEM IN RTTOV_EC_ALLOC 0')
        ENDIF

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

