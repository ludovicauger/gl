SUBROUTINE RADLSW &
 &( KIDIA, KFDIA , KLON , KTDIA, KLEV  , KMODE, KAER &
 &, PRII0 &
 &, PAER , PALBD , PALBP, PAPH , PAP &
 &, PCCO2, PCLFR , PDP  , PEMIS, PEMIW , PLSM , PMU0, POZON &
 &, PQ   , PQIWP , PQLWP, PQS  , PQRAIN, PRAINT &
 &, PTH  , PT    , PTS  , PNBAS, PNTOP &

 &, PEMIT, PFCT  , PFLT , PFCS , PFLS  , PFRSOD, PSUDU  &
 &)

!**** *RADLSW* - INTERFACE TO ECMWF LW AND SW RADIATION SCHEMES

!     PURPOSE.
!     --------
!           CONTROLS RADIATION COMPUTATIONS

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------
! PAER   : (KLON,KLEV,6)     ; OPTICAL THICKNESS OF THE AEROSOLS
! PALBD  : (KLON,NSW)        ; SURF. SW ALBEDO FOR DIFFUSE RADIATION
! PALBP  : (KLON,NSW)        ; SURF. SW ALBEDO FOR PARALLEL RADIATION
! PAPH   : (KLON,KLEV+1)     ; HALF LEVEL PRESSURE
! PAP    : (KLON,KLEV)       ; FULL LEVEL PRESSURE
! PCCO2  :                   ; CONCENTRATION IN CO2 (PA/PA)
! PCLFR  : (KLON,KLEV)       ; CLOUD FRACTIONAL COVER
! PDP    : (KLON,KLEV)       ; LAYER PRESSURE THICKNESS
! PEMIS  : (KLON)            ; SURFACE LW EMISSIVITY
! PEMIW  : (KLON)            ; SURFACE LW WINDOW EMISSIVITY
! PLSM   : (KLON)            ; LAND-SEA MASK
! PMU0   : (KLON)            ; SOLAR ANGLE
! PNBAS  : (KLON)            ; INDEX OF BASE OF CONVECTIVE LAYER
! PNTOP  : (KLON)            ; INDEX OF TOP OF CONVECTIVE LAYER
! POZON  : (KLON,KLEV)       ; CONCENTRATION IN OZONE (PA/PA)
! PQ     : (KLON,KLEV)       ; SPECIFIC HUMIDITY PA/PA
! PQIWP  : (KLON,KLEV)       ; SOLID  WATER KG/KG
! PQLWP  : (KLON,KLEV)       ; LIQUID WATER KG/KG
! PQS    : (KLON,KLEV)       ; SATURATION WATER VAPOR  KG/KG
! PQRAIN : (KLON,KLEV)       ; RAIN WATER KG/KG
! PRAINT : (KLON,KLEV)       ; RAIN RATE (m/s)
! PTH    : (KLON,KLEV+1)     ; HALF LEVEL TEMPERATURE
! PT     : (KLON,KLEV)       ; FULL LEVEL TEMPERATURE
! PTS    : (KLON)            ; SURFACE TEMPERATURE
!     ==== OUTPUTS ===
! PFCT   : (KLON,KLEV+1)     ; CLEAR-SKY LW NET FLUXES
! PFLT   : (KLON,KLEV+1)     ; TOTAL LW NET FLUXES
! PFCS   : (KLON,KLEV+1)     ; CLEAR-SKY SW NET FLUXES
! PFLS   : (KLON,KLEV+1)     ; TOTAL SW NET FLUXES
! PFRSOD : (KLON)            ; TOTAL-SKY SURFACE SW DOWNWARD FLUX
! PEMIT  : (KLON)            ; SURFACE TOTAL LONGWAVE EMISSIVITY
! PSUDU  : (KLON)            ; SOLAR RADIANCE IN SUN'S DIRECTION

!        IMPLICIT ARGUMENTS :   NONE
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHORS.
!     --------
!        J.-J. MORCRETTE         *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 88-02-04
!        J.-J. MORCRETTE 94-11-15 DIRECT/DIFFUSE SURFACE ALBEDO
!        08/96: J.-J. Morcrette/Ph. Dandin: tests of eff. radius param.
!        9909 : JJMorcrette effect.radius + inhomogeneity factors
!        JJMorcrette 990128 : sunshine duration
!        JJMorcrette : 990831 RRTM-140gp
!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT3   , ONLY : NSTEP
USE YOMCST   , ONLY : RG       ,RD       ,RTT      ,RPI
USE YOERAD   , ONLY : NSW      ,LRRTM    ,LINHOM   ,LRADIP   ,LRADLP ,&
            &LOIFUEC, LTEMPDS, LOWASYF, LOWHSSS
USE YOELW    , ONLY : NSIL     ,NTRA     ,NUA      ,TSTAND   ,XP
USE YOESW    , ONLY : RYFWCA   ,RYFWCB   ,RYFWCC   ,RYFWCD   ,&
            &RYFWCE   ,RYFWCF   ,REBCUA   ,REBCUB   ,REBCUC   ,&
            &REBCUD   ,REBCUE   ,REBCUF   ,REBCUI   ,REBCUJ   ,&
            &REBCUG   ,REBCUH   ,RHSAVI   ,RFULIO   ,RFLAA0   ,&
            &RFLAA1   ,RFLBB0   ,RFLBB1   ,RFLBB2   ,RFLBB3   ,&
            &RFLCC0   ,RFLCC1   ,RFLCC2   ,RFLCC3   ,RFLDD0   ,&
            &RFLDD1   ,RFLDD2   ,RFLDD3   ,RASWCA   ,RASWCB   ,&
            &RASWCC   ,RASWCD   ,RASWCE   ,RASWCF
USE YOERDU   , ONLY : NUAER    ,NTRAER   ,REPLOG   ,REPSC    ,DIFF
USE YOERDI   , ONLY : REPCLC
USE YOETHF   , ONLY : RTICE
USE YOEPHLI  , ONLY : LPHYLIN


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KAER
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KMODE
INTEGER_M :: KTDIA

!     DUMMY REAL SCALARS
REAL_B :: PRII0



!     -----------------------------------------------------------------

!*       0.1   ARGUMENTS.
!              ----------
REAL_B :: PALBD(KLON,NSW) , PALBP(KLON,NSW)
REAL_B :: PEMIS(KLON)     , PEMIW(KLON)
REAL_B :: PLSM(KLON)      , PMU0(KLON)
REAL_B :: PCCO2           , POZON(KLON,KLEV)
REAL_B :: PTS(KLON)       , PNBAS(KLON)     , PNTOP(KLON)
REAL_B :: PT (KLON,KLEV)  , PAP (KLON,KLEV)
REAL_B :: PTH(KLON,KLEV+1), PAPH(KLON,KLEV+1)
REAL_B :: PDP(KLON,KLEV)
REAL_B :: PQ (KLON,KLEV)  , PQS(KLON,KLEV)
REAL_B :: PQIWP(KLON,KLEV), PQLWP(KLON,KLEV), PQRAIN(KLON,KLEV)
REAL_B :: PRAINT(KLON,KLEV)
REAL_B :: PCLFR(KLON,KLEV)
REAL_B :: PAER (KLON,KLEV,6)

!     ==== COMPUTED IN RADLSW ===
REAL_B :: PFCS(KLON,KLEV+1), PFCT(KLON,KLEV+1)
REAL_B :: PFLS(KLON,KLEV+1), PFLT(KLON,KLEV+1)
REAL_B :: PFRSOD(KLON)     , PEMIT(KLON)
REAL_B :: PSUDU(KLON)

!     -----------------------------------------------------------------

!*       0.2   LOCAL ARRAYS.
!              -------------
!     -----------------------------------------------------------------

!-- ARRAYS FOR LOCAL VARIABLES -----------------------------------------

INTEGER_M :: IBAS(KLON)     , ITOP(KLON)

REAL_B ::&
    &ZALBD(KLON,NSW)    , ZALBP(KLON,NSW)&
  &, ZCG(KLON,NSW,KLEV) , ZOMEGA(KLON,NSW,KLEV)&
  &, ZTAU (KLON,NSW,KLEV) &
  &, ZTAUCLD(KLON,KLEV,16), ZTCLEAR(KLON)
REAL_B ::&
    &ZCLDLD(KLON,KLEV)  , ZCLDLU(KLON,KLEV)&
  &, ZCLDSW(KLON,KLEV)  , ZCLD0(KLON,KLEV)&
  &, ZDT0(KLON)        &
  &, ZEMIS(KLON)        , ZEMIW(KLON)&
  &, ZFLUX (KLON,2,KLEV+1)                 , ZFLUC(KLON,2,KLEV+1)&
  &, ZFIWP(KLON)        , ZFLWP(KLON)      , ZFRWP(KLON)&
  &, ZIWC(KLON)         , ZLWC(KLON)&
!cc            , ZRWC(KLON)
  &, ZMU0(KLON)         , ZOZ(KLON,KLEV)   , ZOZN(KLON,KLEV)&
  &, ZPMB(KLON,KLEV+1)  , ZPSOL(KLON)&
  &, ZTAVE (KLON,KLEV)  , ZTL(KLON,KLEV+1)&
  &, ZVIEW(KLON)
REAL_B ::&
    &ZFCDWN(KLON,KLEV+1), ZFCUP(KLON,KLEV+1)&
  &, ZFSDWN(KLON,KLEV+1), ZFSUP(KLON,KLEV+1)&
  &, ZFSUPN(KLON)       , ZFSUPV(KLON)&
  &, ZFCUPN(KLON)       , ZFCUPV(KLON)&
  &, ZFSDNN(KLON)       , ZFSDNV(KLON)&
  &, ZFCDNN(KLON)       , ZFCDNV(KLON)&
  &, ZCOOLR(KLON,KLEV)  , ZCOOLC(KLON,KLEV)&
  &, ZHEATR(KLON,KLEV)  , ZHEATC(KLON,KLEV)
REAL_B ::&
    &ZALFICE(KLON)      , ZGAMICE(KLON)     , ZBICE(KLON)&
  &, ZRADIP(KLON)       , ZRADLP(KLON)      , ZCFUDG(KLON)&
!cc           , ZRADRD(KLON)
  &, ZRAINT(KLON)       , ZRES(KLON)&
  &, ZTICE(KLON)        , ZEMIT(KLON)
REAL_B :: ZSUDU(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IKL, JK, JKL, JKLP1, JKP1, JL, JNU, JRTM, JSW

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLINTRP

!     LOCAL REAL SCALARS
REAL_B :: ZASYMX, ZDIFFD, ZGI, ZGL, ZGR, ZIWGKG, ZLWGKG,&
          &ZMSAID, ZMSAIU, ZMSALD, ZMSALU, ZMTCONV, &
          &ZMTFUDG, ZLWFUDG, ZSWFUDG, ZMULTL, ZOI, ZOL, ZOMGMX, ZOR, &
          &ZRMUZ, ZRWGKG, ZTAUD, ZTAUMX, ZTEMPC, &
          &ZTOI, ZTOL, ZTOR, ZZFIWP, ZZFLWP, ZDPOG, ZPODT
REAL_B :: ZALND, ZASEA, ZD, ZDEN, ZNTOT, ZNUM, ZRATIO, ZCOEFF, Z1RADI,&
          &ZBETAI, ZOMGI, ZOMGP, ZFDEL


!     -----------------------------------------------------------------

!*         1.     SET-UP INPUT QUANTITIES FOR RADIATION
!                 -------------------------------------

IF (LINHOM) THEN
  ZMTFUDG=0.7_JPRB
  ZMTCONV=0.4_JPRB
  ZSWFUDG=0.7_JPRB
  ZLWFUDG=0.4_JPRB
ELSE
  ZMTFUDG=0.7_JPRB
  ZMTCONV=0.7_JPRB
  ZSWFUDG=0.7_JPRB
  ZLWFUDG=0.7_JPRB
ENDIF    

DO JL = KIDIA,KFDIA
  ZFCUP(JL,KLEV+1) = _ZERO_
  ZFCDWN(JL,KLEV+1) = REPLOG
  ZFSUP(JL,KLEV+1) = _ZERO_
  ZFSDWN(JL,KLEV+1) = REPLOG
  ZFLUX(JL,1,KLEV+1) = _ZERO_
  ZFLUX(JL,2,KLEV+1) = _ZERO_
  ZFLUC(JL,1,KLEV+1) = _ZERO_
  ZFLUC(JL,2,KLEV+1) = _ZERO_
  ZFSDNN(JL) = _ZERO_
  ZFSDNV(JL) = _ZERO_
  ZFCDNN(JL) = _ZERO_
  ZFCDNV(JL) = _ZERO_
  ZFSUPN(JL) = _ZERO_
  ZFSUPV(JL) = _ZERO_
  ZFCUPN(JL) = _ZERO_
  ZFCUPV(JL) = _ZERO_
  ZPSOL(JL) = PAPH(JL,KLEV+1)
  ZPMB(JL,1) = ZPSOL(JL) / 100._JPRB
  ZDT0(JL) = PTS(JL) - PTH(JL,KLEV+1)
  PSUDU(JL) = _ZERO_
  PSUDU(JL) = _ZERO_
  IBAS(JL) = INT ( 0.01_JPRB + PNBAS(JL) )
  ITOP(JL) = INT ( 0.01_JPRB + PNTOP(JL) )
ENDDO


!*         1.1    INITIALIZE VARIOUS FIELDS
!                 -------------------------


DO JSW=1,NSW
  DO JL = KIDIA,KFDIA
    ZALBD(JL,JSW)=PALBD(JL,JSW)
    ZALBP(JL,JSW)=PALBP(JL,JSW)
  ENDDO
ENDDO
DO JL = KIDIA,KFDIA
  ZEMIS(JL)  =PEMIS(JL)
  ZEMIW(JL)  =PEMIW(JL)
  ZMU0(JL)   =PMU0(JL)
ENDDO

DO JK = 1 , KLEV
  JKP1 = JK + 1
  JKL = KLEV+ 1 - JK
  JKLP1 = JKL + 1
  DO JL = KIDIA,KFDIA
    ZPMB(JL,JK+1)=PAPH(JL,JKL)/100._JPRB
    ZOZ(JL,JK)   = POZON(JL,JKL) * 46.6968_JPRB / RG
    ZCLD0(JL,JK) = _ZERO_
    ZFCUP(JL,JK) = _ZERO_
    ZFCDWN(JL,JK) = _ZERO_
    ZFSUP(JL,JK) = _ZERO_
    ZFSDWN(JL,JK) = _ZERO_
    ZFLUX(JL,1,JK) = _ZERO_
    ZFLUX(JL,2,JK) = _ZERO_
    ZFLUC(JL,1,JK) = _ZERO_
    ZFLUC(JL,2,JK) = _ZERO_
  ENDDO
ENDDO


!** INPUTS ARE FULL LEVEL TEMPERATURES + SURFACE TEMPERATURE
!        INTERPOLATION TO GET HALF-LEVEL TEMPERATURES FOLLOWS
!        WHAT IS DONE IN *RADINT* AND *RADHEAT*

!* LLINTRP=.T.  Half-level temperatures on the coarse grid are
!               vertically interpolated linearly with horizontal
!               sampled pressure from the full-level temperatures
!               of the sampled grid.

!* LLINTRP=.F.  Half-level temperatures are those horizontally
!               sampled on the coarse grid

LLINTRP=.FALSE.
IF (LLINTRP) THEN
  DO JK=2,KLEV
    DO JL=KIDIA,KFDIA
      PTH(JL,JK)=(PT  (JL,JK-1)*PAP  (JL,JK-1)&
       &*(PAP  (JL,JK)-PAPH  (JL,JK))&
       &+PT  (JL,JK)*PAP  (JL,JK)*(PAPH  (JL,JK)-PAP  (JL,JK-1)))&
       &*(_ONE_/(PAPH  (JL,JK)*(PAP  (JL,JK)-PAP  (JL,JK-1))))
    ENDDO
  ENDDO
  IF (LTEMPDS) THEN
    DO JL=KIDIA,KFDIA
      PTH(JL,1)= PT  (JL,1)-PAP  (JL,1)*(PT  (JL,1)-PTH(JL,2))&
        &/(PAP  (JL,1)-PAPH  (JL,2)) 
      PTH(JL,KLEV+1)=PT(JL,KLEV)&
        &            +(PAPH(JL,KLEV+1)-PAP(JL,KLEV))&
        &            *(PT(JL,KLEV)-PTH(JL,KLEV))&
        &            /(PAP(JL,KLEV)-PAPH(JL,KLEV))
    ENDDO
  ELSE      
    DO JL=KIDIA,KFDIA
      PTH(JL,1)= PT  (JL,1)-PAP  (JL,1)*(PT  (JL,1)-PTH(JL,2))&
        &/(PAP  (JL,1)-PAPH  (JL,2)) 
      PTH(JL,KLEV+1)= PTS(JL)
    ENDDO
  ENDIF    
ENDIF

DO JK=1,KLEV
  JKL=KLEV+1-JK
  JKLP1=JKL+1
  DO JL=KIDIA,KFDIA
    ZTL(JL,JK)=PTH(JL,JKLP1)
    ZTAVE(JL,JK)=PT(JL,JKL)
  ENDDO
ENDDO
DO JL=KIDIA,KFDIA
  ZTL(JL,KLEV+1)= PTH(JL,1)
  ZPMB(JL,KLEV+1) = PAPH(JL,1)/100._JPRB
ENDDO
!***

!     ------------------------------------------------------------------

!*         2.     CLOUD AND AEROSOL PARAMETERS
!                 ----------------------------


DO JK = 1 , KLEV
  IKL = KLEV + 1 - JK

!          2.1    INITIALIZE OPTICAL PROPERTIES TO CLEAR SKY VALUES
!                 -------------------------------------------------

  DO JSW = 1,NSW
    DO JL = KIDIA,KFDIA
      ZTAU(JL,JSW,JK)  = _ZERO_
      ZOMEGA(JL,JSW,JK)= _ONE_
      ZCG(JL,JSW,JK)   = _ZERO_
    ENDDO
  ENDDO
  DO JL = KIDIA,KFDIA
    ZCLDSW(JL,JK)  = _ZERO_
    ZCLDLD(JL,JK)  = _ZERO_
    ZCLDLU(JL,JK)  = _ZERO_
  ENDDO


!          2.2    CLOUD ICE AND LIQUID CONTENT AND PATH
!                 -------------------------------------

  DO JL = KIDIA,KFDIA
    PCLFR(JL,IKL)=MAX(REPSC,MIN(PCLFR(JL,IKL),_ONE_-REPSC))

! --- LIQUID WATER CONTENT (g.m-3) AND LIQUID WATER PATH (g.m-2)
    ZLWGKG=MAX(PQLWP(JL,IKL)*1000._JPRB,_ZERO_)
    ZIWGKG=MAX(PQIWP(JL,IKL)*1000._JPRB,_ZERO_)
    IF (PCLFR(JL,IKL) > (_TWO_*REPCLC)) THEN
      ZLWGKG=ZLWGKG/PCLFR(JL,IKL)
      ZIWGKG=ZIWGKG/PCLFR(JL,IKL)
    ELSE
      ZLWGKG=_ZERO_
      ZIWGKG=_ZERO_
    ENDIF

! --- RAIN LIQUID WATER CONTENT (g.m-3) AND LIQUID WATER PATH (g.m-2)
!    IF (PRAINT(JL,IKL).GT.(2.*REPCLC)) THEN
!      ZRWGKG=MAX(PQRAIN(JL,IKL)*1000., 0.0)
!      ZRAINT(JL)=PRAINT(JL,IKL)*3600.*1000.
!- no radiative effect of rain (for the moment)
!      ZRWGKG=0.
!      ZRAINT(JL)=0.
! ===========================================================

! Modifications Martin et al.
!    ELSE
    ZRWGKG=_ZERO_
    ZRAINT(JL)=_ZERO_
!    END IF

    IF (IBAS(JL) /= 1.AND. ITOP(JL) /= 1 ) THEN
      ZCFUDG(JL)=ZMTCONV
    ELSE
      ZCFUDG(JL)=ZMTFUDG
    ENDIF

    ZDPOG=PDP(JL,IKL)/RG
    ZFLWP(JL)= ZLWGKG*ZDPOG
    ZFIWP(JL)= ZIWGKG*ZDPOG
    ZFRWP(JL)= ZRWGKG*ZDPOG
    ZPODT=PAP(JL,IKL)/(RD*PT(JL,IKL))
    ZLWC(JL)=ZLWGKG*ZPODT
    ZIWC(JL)=ZIWGKG*ZPODT
!    ZRWC(JL)=ZRWGKG*ZPODT

! --- EFFECTIVE RADIUS FOR WATER, ICE AND RAIN PARTICLES

! very old parametrization as f(pressure)

!    ZRADLP(JL)=10._JPRB + (100000._JPRB-PAP(JL,IKL))*3.5_JPRB

! old simple distinction between land (10) and ocean (13)
! could be based on Martin et al., 1994, JAS

    IF (LRADLP) THEN
      IF (PLSM(JL) < _HALF_) THEN
        ZASEA=150._JPRB
        ZD=0.33_JPRB
        ZNTOT=-1.15E-03_JPRB*ZASEA*ZASEA+0.963_JPRB*ZASEA+5.30_JPRB
      ELSE
        ZALND=900._JPRB
        ZD=0.43_JPRB
        ZNTOT=-2.10E-04_JPRB*ZALND*ZALND+0.568_JPRB*ZALND-27.9_JPRB
      ENDIF
      ZNUM=3._JPRB*ZLWC(JL)*(1._JPRB+3._JPRB*ZD*ZD)**2
      ZDEN=4._JPRB*RPI*ZNTOT*(1._JPRB+ZD*ZD)**3
      ZRADLP(JL)=1000.*(ZNUM/ZDEN)**0.333_JPRB
      ZRADLP(JL)=MAX(ZRADLP(JL), 4._JPRB)
      ZRADLP(JL)=MIN(ZRADLP(JL),16._JPRB)
    ELSE
      IF (PLSM(JL) < _HALF_) THEN
        ZRADLP(JL)=13._JPRB
      ELSE
        ZRADLP(JL)=10._JPRB
      ENDIF
    END IF  

! ===========================================================
! ___________________________________________________________

! rain drop from          : unused as ZRAINT is 0.
!    ZRADRD(JL)=500._JPRB*ZRAINT(JL)**0.22_JPRB
!    IF (ZFLWP(JL).GT.0.) THEN
!      ZRADRD(JL)=ZRADLP(JL)+ZRADRD(JL)
!    END IF   

!- ice particle effective radius =f(T) from Liou and Ou (1994)
 
    IF (PT(JL,IKL) < RTICE) THEN
      ZTEMPC=PT(JL,IKL)-RTT
    ELSE
      ZTEMPC=RTICE-RTT
    ENDIF
    
    ZRADIP(JL)=326.3_JPRB+ZTEMPC*(12.42_JPRB + ZTEMPC*(0.197_JPRB + ZTEMPC*&
     &0.0012_JPRB))
    IF (LRADIP) THEN
      ZRADIP(JL)=MAX(ZRADIP(JL),30._JPRB)
      ZRADIP(JL)=MIN(ZRADIP(JL),60._JPRB)
    ELSE
      ZRADIP(JL)=MAX(ZRADIP(JL),40._JPRB)
    ENDIF  
  ENDDO



!          2.3    CLOUD SHORTWAVE OPTICAL PROPERTIES
!                 ----------------------------------

!   -------------------------
! --+ SW OPTICAL PARAMETERS +  Water clouds after Fouquart (1987)
!   -------------------------  Ice clouds (Ebert, Curry, 1992)

  DO JSW=1,NSW
    DO JL = KIDIA,KFDIA
      ZTOL=_ZERO_
      ZGL =_ZERO_
      ZOL =_ZERO_
      ZTOI=_ZERO_
      ZGI =_ZERO_
      ZOI =_ZERO_
      ZTOR=_ZERO_
      ZGR =_ZERO_
      ZOR =_ZERO_
      IF (ZFLWP(JL)+ZFIWP(JL)+ZFRWP(JL)  /= _ZERO_) THEN
        IF (ZFLWP(JL)  /=  _ZERO_) THEN
          IF (LOWASYF) THEN
!-- SW: Slingo, 1989
            ZTOL = ZSWFUDG * ZFLWP(JL)*(RASWCA(JSW)+RASWCB(JSW)/ZRADLP(JL))
            ZGL  = RASWCE(JSW)+RASWCF(JSW)*ZRADLP(JL)
            ZOL  = 1. - RASWCC(JSW)-RASWCD(JSW)*ZRADLP(JL)
          ELSE          
!-- SW: Fouquart, 1991
            ZTOL = ZSWFUDG * ZFLWP(JL)*(RYFWCA(JSW)+RYFWCB(JSW)/ZRADLP(JL))
            ZGL  = RYFWCF(JSW)
            ZOL  = RYFWCC(JSW)-RYFWCD(JSW)*EXP(-RYFWCE(JSW)*ZTOL)
          ENDIF 
        ENDIF

        IF (ZFIWP(JL)  /=  _ZERO_) THEN
          IF (LOIFUEC) THEN
!-- SW: Fu-Liou
            Z1RADI = 1./ ZRADIP(JL)
            ZBETAI = RFLAA0(JSW)+Z1RADI* RFLAA1(JSW)
            ZTOI = ZSWFUDG * ZFIWP(JL) * ZBETAI
            ZOMGI= RFLBB0(JSW)+ZRADIP(JL)*(RFLBB1(JSW) + ZRADIP(JL) &
             &   *(RFLBB2(JSW)+ZRADIP(JL)* RFLBB3(JSW) ))            
            ZOI  = _ONE_ - ZOMGI
            ZOMGP= RFLCC0(JSW)+ZRADIP(JL)*(RFLCC1(JSW) + ZRADIP(JL) &
             &   *(RFLCC2(JSW)+ZRADIP(JL)* RFLCC3(JSW) )) 
            ZFDEL= RFLDD0(JSW)+ZRADIP(JL)*(RFLDD1(JSW) + ZRADIP(JL) &
             &   *(RFLDD2(JSW)+ZRADIP(JL)* RFLDD3(JSW) )) 
            ZGI  = ((1.-ZFDEL)*ZOMGP + ZFDEL*3.) / 3.            
          ELSE
!-- SW: Ebert-Curry          
            ZTOI = ZSWFUDG * ZFIWP(JL)*(REBCUA(JSW)+REBCUB(JSW)/ZRADIP(JL))
            ZGI  = REBCUE(JSW)+REBCUF(JSW)*ZRADIP(JL)
            ZOI  = _ONE_ - REBCUC(JSW)-REBCUD(JSW)*ZRADIP(JL)
          ENDIF
        ENDIF

!        IF (ZFRWP(JL) .NE. 0.) THEN
!          ZTOR=ZSWFUDG * ZFRWP(JL)*0.003*_JPRBZRAINT(JL)**(-0.22_JPRB)         
!          ZOR = 1._JPRB - RROMA(JSW)*ZRAINT(JL)**RROMB(JSW)
!          ZGR = RRASY(JSW)
!        END IF   

!  - MIX of WATER and ICE CLOUDS
        ZTAUMX= ZTOL + ZTOI + ZTOR
        ZOMGMX= ZTOL*ZOL + ZTOI*ZOI + ZTOR*ZOR
        ZASYMX= ZTOL*ZOL*ZGL + ZTOI*ZOI*ZGI + ZTOR*ZOR*ZGR

        ZASYMX= ZASYMX/ZOMGMX
        ZOMGMX= ZOMGMX/ZTAUMX

! --- SW FINAL CLOUD OPTICAL PARAMETERS

        ZCLDSW(JL,JK)  = PCLFR(JL,IKL)
        ZTAU(JL,JSW,JK)  = ZTAUMX
        ZOMEGA(JL,JSW,JK)= ZOMGMX
        ZCG(JL,JSW,JK)   = ZASYMX
      ENDIF
    ENDDO
  ENDDO



!          2.4    CLOUD LONGWAVE OPTICAL PROPERTIES FOR EC-OPE
!                 --------------------------------------------

!   -------------------------
! --+ LW OPTICAL PARAMETERS +  Water (and Ice) from Smith and Shi (1992)
!   -------------------------  Ice clouds (Ebert, Curry, 1992)

  IF (.NOT.LRRTM) THEN

    DO JL = KIDIA,KFDIA
      ZALFICE(JL)=_ZERO_
      ZGAMICE(JL)=_ZERO_
      ZBICE(JL)=_ZERO_
      ZTICE(JL)=(PT(JL,IKL)-TSTAND)/TSTAND
    ENDDO
    DO JNU= 1,NSIL
      DO JL = KIDIA,KFDIA
        ZRES(JL)  = XP(1,JNU)+ZTICE(JL)*(XP(2,JNU)+ZTICE(JL)*(XP(3,&
         &JNU)&
         &+ZTICE(JL)*(XP(4,JNU)+ZTICE(JL)*(XP(5,JNU)+ZTICE(JL)*(XP(6,&
         &JNU)&
         &)))))
        ZBICE(JL) = ZBICE(JL) + ZRES(JL)
        ZGAMICE(JL) = ZGAMICE(JL) + REBCUI(JNU)*ZRES(JL)
        ZALFICE(JL) = ZALFICE(JL) + REBCUJ(JNU)*ZRES(JL)
      ENDDO
    ENDDO
    DO JL = KIDIA,KFDIA
      ZGAMICE(JL) = ZGAMICE(JL) / ZBICE(JL)
      ZALFICE(JL) = ZALFICE(JL) / ZBICE(JL)
      IF (ZFLWP(JL)+ZFIWP(JL) /= _ZERO_) THEN
! water cloud emissivity a la Savijarvi 
!        ZCOEFK= ZRADLP(JL)
!        ZMSALU= 0.2441_JPRB-0.0105_JPRB*ZRADLP(JL)
!        ZMSALD= 1.2154_JPRB*ZMSALU
! water cloud emissivity a la Smith-Shi
        ZMULTL=1.2_JPRB-0.006_JPRB*ZRADLP(JL)
        ZMSALD= 0.158_JPRB*ZMULTL
        ZMSALU= 0.130_JPRB*ZMULTL
! ice cloud emissivity a la Smith-Shi
!        ZMULTI=1.2_JPRB-0.006_JPRB*ZRADIP(JL)
!        ZMSAID= 0.113_JPRB*ZMULTI
!        ZMSAIU= 0.093_JPRB*ZMULTI
! ice cloud emissivity a la Ebert-Curry
        ZMSAID= 1.66_JPRB*(ZALFICE(JL)+ZGAMICE(JL)/ZRADIP(JL))
        ZMSAIU= ZMSAID
! introduce inhomogeneity factor also in LW         
!        ZZFLWP= ZFLWP(JL) * ZLWFUDG
!        ZZFIWP= ZFIWP(JL) * ZLWFUDG
        ZZFLWP= ZFLWP(JL)
        ZZFIWP= ZFIWP(JL)
! effective cloudiness accounting for condensed water
        ZCLDLD(JL,JK) = PCLFR(JL,IKL)*(_ONE_-EXP(-ZMSALD*ZZFLWP-ZMSAID* &
         &ZZFIWP))
        ZCLDLU(JL,JK) = PCLFR(JL,IKL)*(_ONE_-EXP(-ZMSALU*ZZFLWP-ZMSAIU* &
         &ZZFIWP))
      ENDIF
    ENDDO


  ELSE

!          2.5    CLOUD LONGWAVE OPTICAL PROPERTIES FOR RRTM
!                 ------------------------------------------

!   -------------------------
! --+ LW OPTICAL PARAMETERS +  Water (and Ice) from Savijarvi (1998)
!   -------------------------  Ice clouds (Ebert, Curry, 1992)

! No need for a fixed diffusivity factor, accounted for spectrally below
! The detailed spectral structure does not require defining upward and
! downward effective optical properties

    DO JRTM=1,16
      DO JL = KIDIA,KFDIA
        ZTAUCLD(JL,JK,JRTM) = _ZERO_
        ZMSALD = _ZERO_
        ZMSAID = _ZERO_
        
        IF (ZFLWP(JL)+ZFIWP(JL) /= _ZERO_) THEN
    
          IF (LOWHSSS) THEN    
! water cloud spectral emissivity a la Savijarvi (1997)
            ZMSALD= RHSAVI(JRTM,1) + ZRADLP(JL)&
             &*(RHSAVI(JRTM,2) + ZRADLP(JL)*RHSAVI(JRTM,3))
          ELSE 
           
! water cloud total emissivity a la Smith and Shi (1992)
            ZMULTL=1.2_JPRB-0.006_JPRB*ZRADLP(JL)
            ZMSALD= 0.158_JPRB*ZMULTL / 1.66
          END IF  
         
          IF (LOIFUEC) THEN    
! ice cloud spectral emissivity a la Fu & Liou (1993)
            ZRATIO= 0.5 / ZRADIP(JL)
            ZMSAID = RFULIO(JRTM,1) + ZRATIO&
             &*(RFULIO(JRTM,2) + ZRATIO*RFULIO(JRTM,3))
          ELSE     
          
! ice cloud spectral emissivity a la Ebert-Curry (1992)
            ZMSAID= REBCUH(JRTM)+REBCUG(JRTM)/ZRADIP(JL)
          END IF    

          ZTAUD = ZMSALD*ZFLWP(JL)+ZMSAID*ZFIWP(JL)

! Diffusivity correction within clouds a la Savijarvi
!          ZDIFFD=MIN(MAX(1.517_JPRB-0.156_JPRB*LOG(ZTAUD) , _ONE_) , _TWO_)

          ZDIFFD=1.66_JPRB
          ZTAUCLD(JL,JK,JRTM) = ZTAUD*ZDIFFD*ZLWFUDG
        ENDIF
        
      ENDDO
    ENDDO

  ENDIF

ENDDO

NUAER = NUA
NTRAER = NTRA

!     ------------------------------------------------------------------

!*         2.6    DIFFUSIVITY FACTOR OR SATELLITE VIEWING ANGLE
!                 ---------------------------------------------


DO JL = KIDIA,KFDIA
  ZVIEW(JL) = DIFF
ENDDO

!     ------------------------------------------------------------------

!*         3.     CALL LONGWAVE RADIATION CODE
!                 ----------------------------


!*         3.1    FULL LONGWAVE RADIATION COMPUTATIONS
!                 ------------------------------------

IF (.NOT.LPHYLIN) THEN
  IF ( .NOT. LRRTM) THEN

    CALL LW &
     &( KIDIA , KFDIA , KLON  , KLEV , KMODE &
     &, PCCO2 , ZCLDLD, ZCLDLU &
     &, PDP   , ZDT0  , ZEMIS , ZEMIW &
     &, ZPMB  , POZON , ZTL &
     &, PAER  , ZTAVE , ZVIEW , PQ &
     &, ZCOOLR, ZCOOLC, ZEMIT , ZFLUX, ZFLUC &
     &)

  ELSE


!*         3.2    FULL LONGWAVE RADIATION COMPUTATIONS - RRTM
!                 ------------------------------------   ----

!  i)  pass POZN (ozone mmr concentration) to RRTM; remove pressure
!      weighting applied to POZON in driverMC (below)
!  ii) pass ZEMIS and ZEMIW to RRTM; return ZEMIT from RRTM
!  iii)pass ZTAUCLD, cloud optical depths (water+ice) to RRTM, 
!      computed from equations above
!  iv) pass ECRT arrays to RRTM arrays in interface routine ECRTATM
!      in module rrtm_ecrt.f

    DO JL = KIDIA,KFDIA
      DO JK = 1, KLEV
        ZOZN(JL,JK) = POZON(JL,JK)/PDP(JL,JK)
      ENDDO
    ENDDO

    CALL RRTM_RRTM_140GP &
     &( KIDIA , KFDIA , KLON  , KLEV &
     &, PAER  , PAPH  , PAP   &
     &, PTS   , PTH   , PT     &
     &, ZEMIS , ZEMIW &
     &, PQ    , PCCO2 , ZOZN  , ZCLDSW  , ZTAUCLD &
     &, ZEMIT , ZFLUX , ZFLUC , ZTCLEAR &
     &)

  ENDIF
ELSE
  ZCOOLR(:,:) = _ZERO_
  ZCOOLC(:,:) = _ZERO_
  ZEMIT (:)   = _ZERO_
  ZFLUX(:,:,:)= _ZERO_
  ZFLUC(:,:,:)= _ZERO_
ENDIF

!     ------------------------------------------------------------------

!*         4.     CALL SHORTWAVE RADIATION CODE
!                 -----------------------------


ZRMUZ=_ZERO_
DO JL = KIDIA,KFDIA
  ZRMUZ = MAX (ZRMUZ, ZMU0(JL))
ENDDO

IF (ZRMUZ > _ZERO_) THEN

  CALL SW &
   &( KIDIA , KFDIA , KLON  , KLEV  , KAER &
   &, PRII0 , PCCO2 , ZPSOL , ZALBD , ZALBP , PQ   , PQS &
   &, ZMU0  , ZCG   , ZCLDSW, PDP   , ZOMEGA, ZOZ  , ZPMB &
   &, ZTAU  , ZTAVE , PAER &
   &, ZHEATR, ZFSDWN, ZFSUP , ZHEATC, ZFCDWN, ZFCUP &
   &, ZFSDNN, ZFSDNV, ZFSUPN, ZFSUPV &
   &, ZFCDNN, ZFCDNV, ZFCUPN, ZFCUPV &
   &, ZSUDU &
   &)

ENDIF

!     ------------------------------------------------------------------

!*         5.     FILL UP THE MODEL NET LW AND SW RADIATIVE FLUXES
!                 ------------------------------------------------


DO JKL = 1 , KLEV+1
  JK = KLEV+1 + 1 - JKL
  DO JL = KIDIA,KFDIA
    PFLS(JL,JKL) = ZFSDWN(JL,JK) - ZFSUP(JL,JK)
    PFLT(JL,JKL) = - ZFLUX(JL,1,JK) - ZFLUX(JL,2,JK)
    PFCS(JL,JKL) = ZFCDWN(JL,JK) - ZFCUP(JL,JK)
    PFCT(JL,JKL) = - ZFLUC(JL,1,JK) - ZFLUC(JL,2,JK)
  ENDDO
ENDDO

DO JL = KIDIA,KFDIA
  PFRSOD(JL)=ZFSDWN(JL,1)
  PEMIT (JL)=ZEMIT (JL)
  PSUDU (JL)=ZSUDU (JL)
ENDDO

!     --------------------------------------------------------------

RETURN
END SUBROUTINE RADLSW
