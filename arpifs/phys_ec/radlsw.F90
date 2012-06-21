SUBROUTINE RADLSW &
 &( KIDIA, KFDIA , KLON , KTDIA, KLEV  , KMODE, KAER &
 &, PRII0 &
 &, PAER , PALBD , PALBP, PAPH , PAP &
 &, PCCO2, PCLFR , PDP  , PEMIS, PEMIW , PLSM , PMU0, POZON &
 &, PQ   , PQIWP , PQLWP, PQS  , PQRAIN, PRAINT &
 &, PTH  , PT    , PTS &

 &, PEMIT, PFCT  , PFLT , PFCS , PFLS  , PFRSOD &
 &)

!**** *RADLSW* - INTERFACE TO ECMWF LW AND SW RADIATION SCHEMES

!     PURPOSE.
!     --------
!           CONTROLS RADIATION COMPUTATIONS

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------
! PAER   : (KLON,KLEV,5)     ; OPTICAL THICKNESS OF THE AEROSOLS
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
!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCST   , ONLY : RG       ,RD       ,RTT
USE YOERAD   , ONLY : NSW
USE YOELW    , ONLY : NINT     ,NTRA     ,NUA      ,TSTAND   ,XP
USE YOESW    , ONLY : RYFWCA   ,RYFWCB   ,RYFWCC   ,RYFWCD   ,&
            &RYFWCE   ,RYFWCF   ,REBCUA   ,REBCUB   ,REBCUC   ,&
            &REBCUD   ,REBCUE   ,REBCUF   ,REBCUI   ,REBCUJ
USE YOERDU   , ONLY : NUAER    ,NTRAER   ,REPLOG   ,REPSC    ,DIFF
USE YOERDI   , ONLY : REPCLC
USE YOETHF   , ONLY : RTICE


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
REAL_B :: PTS(KLON)
REAL_B :: PT (KLON,KLEV)  , PAP (KLON,KLEV)
REAL_B :: PTH(KLON,KLEV+1), PAPH(KLON,KLEV+1)
REAL_B :: PDP(KLON,KLEV)
REAL_B :: PQ (KLON,KLEV)  , PQS(KLON,KLEV)
REAL_B :: PQIWP(KLON,KLEV), PQLWP(KLON,KLEV), PQRAIN(KLON,KLEV)
REAL_B :: PRAINT(KLON,KLEV)
REAL_B :: PCLFR(KLON,KLEV)
REAL_B :: PAER (KLON,KLEV,5)

!     ==== COMPUTED IN RADLSW ===
REAL_B :: PFCS(KLON,KLEV+1), PFCT(KLON,KLEV+1)
REAL_B :: PFLS(KLON,KLEV+1), PFLT(KLON,KLEV+1)
REAL_B :: PFRSOD(KLON)     , PEMIT(KLON)

!     -----------------------------------------------------------------

!*       0.2   LOCAL ARRAYS.
!              -------------
!     -----------------------------------------------------------------

!-- ARRAYS FOR LOCAL VARIABLES -----------------------------------------

REAL_B ::&
    &ZALBD(KLON,NSW)    , ZALBP(KLON,NSW)&
  &, ZCG(KLON,NSW,KLEV) , ZOMEGA(KLON,NSW,KLEV)&
  &, ZTAU (KLON,NSW,KLEV) 
REAL_B ::&
    &ZCLDLD(KLON,KLEV)  , ZCLDLU(KLON,KLEV)&
  &, ZCLDSW(KLON,KLEV)  , ZCLD0(KLON,KLEV)&
  &, ZDT0(KLON)        &
  &, ZEMIS(KLON)        , ZEMIW(KLON)&
  &, ZFLUX (KLON,2,KLEV+1)                 , ZFLUC(KLON,2,KLEV+1)&
  &, ZFA(KLON)          &
  &, ZFIWP(KLON)        , ZFLWP(KLON)      , ZFRWP(KLON)&
  &, ZIWC(KLON)         , ZLWC(KLON)&
!cc            , ZRWC(KLON)
  &, ZMU0(KLON)         , ZOZ(KLON,KLEV)&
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
  &, ZRADIP(KLON)       , ZRADLP(KLON)&
!cc           , ZRADRD(KLON)
  &, ZRAINT(KLON)       , ZRES(KLON)&
  &, ZTICE(KLON)        , ZEMIT(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IKL, JK, JKL, JKLP1, JKP1, JL, JNU, JSW

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLINTRP

!     LOCAL REAL SCALARS
REAL_B :: ZASYMX, ZGI, ZGL, ZGR, ZIWGKG, ZLWGKG, ZMSAID,&
          &ZMSAIU, ZMSALD, ZMSALU, ZMTFUDG, ZMULTL, &
          &ZOI, ZOL, ZOMGMX, ZOR, ZPMBM, ZRMUZ, ZRWGKG, &
          &ZTAUMX, ZTC, ZTEMPC, ZTOI, ZTOL, ZTOR, ZZFIWP, &
          &ZZFLWP


!     -----------------------------------------------------------------

!*         1.     SET-UP INPUT QUANTITIES FOR RADIATION
!                 -------------------------------------

!      print *,' Enter RADLSW '

ZMTFUDG=0.7_JPRB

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
  DO JL=KIDIA,KFDIA
    PTH(JL,1)= PT  (JL,1)-PAP  (JL,1)*(PT  (JL,1)-PTH(JL,2))&
     &/(PAP  (JL,1)-PAPH  (JL,2))
    PTH(JL,KLEV+1)= PTS(JL)
  ENDDO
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
    ZPMBM=_HALF_*(ZPMB(JL,JK)+ZPMB(JL,JK+1))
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
!      IF (PRAINT(JL,IKL).GT.(2.*REPCLC)) THEN
!         ZRWGKG=MAX(PQRAIN(JL,IKL)*1000., 0.0)
!         ZRAINT(JL)=PRAINT(JL,IKL)*3600.*1000.
!- no radiative effect of rain (for the moment)
!         ZRWGKG=0.
!         ZRAINT(JL)=0.
! ===========================================================

! Modifications Martin et al.
!      ELSE
    ZRWGKG=_ZERO_
    ZRAINT(JL)=_ZERO_
!      END IF

    ZFLWP(JL)= ZMTFUDG*ZLWGKG*PDP(JL,IKL)/RG
    ZFIWP(JL)= ZMTFUDG*ZIWGKG*PDP(JL,IKL)/RG
    ZFRWP(JL)= ZMTFUDG*ZRWGKG*PDP(JL,IKL)/RG
    ZLWC(JL)=ZLWGKG*100._JPRB*ZPMBM/(RD*ZTAVE(JL,JK))
    ZIWC(JL)=ZIWGKG*100._JPRB*ZPMBM/(RD*ZTAVE(JL,JK))
!      ZRWC(JL)=ZRWGKG*100.*ZPMBM/(RD*ZTAVE(JL,JK))

! --- EFFECTIVE RADIUS FOR WATER, ICE AND RAIN PARTICLES

! simple distinction between land (10) and ocean (13)
! could be based on Martin et al., 1994, JAS

!     ZRADLP(JL)=10. + (1000.-ZPMBM)*0.035
    IF (PLSM(JL) < _HALF_) THEN
!         ZASEA=150.
!         ZD=0.33
!         ZNTOT=-1.15E-03*ZASEA*ZASEA+0.963*ZASEA+5.30
      ZRADLP(JL)=13._JPRB
    ELSE
!         ZALND=900.
!         ZD=0.43
!         ZNTOT=-2.10E-04*ZALND*ZALND+0.568*ZALND-27.9
      ZRADLP(JL)=10._JPRB
    ENDIF
!      ZNUM=3.*ZLWC(JL)*(1.+3.*ZD*ZD)**2
!      ZDEN=4*RPI*ZNTOT*(1.+ZD*ZD)**3
!      ZRADLP(JL)=(ZNUM/ZDEN)**0.333

! ===========================================================
! ___________________________________________________________

! Modifications de la parametrisation des rayons effectifs :
! Dandin Ph., C. Pontikis, and E. Hicks, 1996: Sensitivity of a
! GCM to changes in the droplet effective radius parameterization.
! Subm. to Geoph. Res. Letters.
! d'apres :
! Pontikis C., 1995: Contribution to the droplet effective radius
! parameterization of warm convective clouds: Clear air entrainment
! effects. Geoph. Res. Letters, 22, 795-798.
!c il peut etre utile dans surdi.F de faire :
!                           s/REPCLC=1.E-12/REPCLC=1.E-3/
!     IF(PLSM(JL).LT.0.5) THEN
! On est sur Mer
!        ZERCST = 15.23
!     ELSE
! On est sur Terre
!        ZERCST = 8.93
!     ENDIF

!     IF(ZLWGKG.NE.0.) THEN
!        ZRADLP(JL) = ZERCST * (ZLWGKG ** (1./3.))
!     ELSE
!        ZRADLP(JL) = 0.
!     ENDIF
! ___________________________________________________________



!      ZRADIP(JL)=REFFIA + REFFIB * ZIWC(JL)

! rain drop from          : unused as ZRAINT is 0.
!      ZRADRD(JL)=500.*ZRAINT(JL)**0.22
!      IF (ZFLWP(JL).GT.0.) THEN
!         ZRADRD(JL)=ZRADLP(JL)+ZRADRD(JL)
!      END IF   

    ZTC=ZTAVE(JL,JK)-RTT
    ZFA(JL)=1.047_JPRB+ZTC*(-0.913E-04_JPRB+ZTC*(0.203E-03_JPRB+ZTC*(-0.106E-&
     &04)))

!- ice particle effective radius =f(T) from Liou and Ou (1994)
    IF (ZTAVE(JL,JK) < RTICE) THEN
      ZTEMPC=ZTAVE(JL,JK)-RTT
    ELSE
      ZTEMPC=RTICE-RTT
    ENDIF
    ZRADIP(JL)=326.3_JPRB+ZTEMPC*(12.42_JPRB + ZTEMPC*(0.197_JPRB + ZTEMPC*&
     &0.0012_JPRB))
    ZRADIP(JL)=MAX(ZRADIP(JL),30._JPRB)
    ZRADIP(JL)=MIN(ZRADIP(JL),60._JPRB)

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
!      IF (ZFLWP(JL)+ZFIWP(JL)+ZFRWP(JL) .NE.0.) THEN
      IF (ZFLWP(JL)+ZFIWP(JL)            /= _ZERO_) THEN
        IF (ZFLWP(JL)  /=  _ZERO_) THEN
!            IF (LOWCYF) THEN
          ZTOL =ZFLWP(JL)*(RYFWCA(JSW)+RYFWCB(JSW)/ZRADLP(JL))
          ZGL  = RYFWCF(JSW)
          ZOL  = RYFWCC(JSW)-RYFWCD(JSW)*EXP(-RYFWCE(JSW)*ZTOL)
!            ELSE IF (LOWCAS) THEN
!               ZTOL = ZFLWP(JL)*(RASWCA(JSW)+RASWCB(JSW)/ZRADLP(JL))
!               ZGL  = RASWCE(JSW)+RASWCF(JSW)*ZRADLP(JL)
!               ZOL  = 1. - RASWCC(JSW)-RASWCD(JSW)*ZRADLP(JL)
!            END IF   
        ENDIF

        IF (ZFIWP(JL)  /=  _ZERO_) THEN
!            IF (LOIEBCU) THEN 
          ZTOI = ZFIWP(JL)*(REBCUA(JSW)+REBCUB(JSW)/ZRADIP(JL))
          ZGI  = REBCUE(JSW)+REBCUF(JSW)*ZRADIP(JL)
          ZOI  = _ONE_ - REBCUC(JSW)-REBCUD(JSW)*ZRADIP(JL)
!            ELSE IF (LOISUSH) THEN    
!               ZBETAF = ZFA(JL) / (1.E+3*(0.0306+0.2548*ZIWC(JL)))
!               ZTOI=ZBETAF*ZFIWP(JL)  
!               ZGI= RSUSHH(JSW) * ZIWC(JL) ** RSUSHK(JSW)
!               ZFG = 1. - RSUSHG(JSW) * (ZFA(JL)-1.)/ZFA(JL)
!               ZGI=ZGI*ZFG
!               ZOI = 1. - RSUSHE(JSW) * ZIWC(JL) ** RSUSHF(JSW)
!bug???        ZFO = 1. - RSUSHA(JSW) * (ZFA(JL)-1.)/ZFA(JL)
!               ZFO = 1. + RSUSHA(JSW) * (ZFA(JL)-1.)/ZFA(JL)
!               ZOI=ZOI*ZFO
!            ELSE IF (LOIOULI) THEN    
!               ZTOI = ZFIWP(JL)*(REBCUA(JSW)+REBCUB(JSW)/ZRADIP(JL))
!               ZGI  = REBCUE(JSW)+REBCUF(JSW)*ZRADIP(JL)
!               ZOI  = 1. - REBCUC(JSW)-REBCUD(JSW)*ZRADIP(JL)
!               STOP ' Ou-Liou not properly defined yet '
!            END IF   
        ENDIF

!         IF (ZFRWP(JL) .NE. 0.) THEN
!            ZTOR=ZFRWP(JL)*0.003*ZRAINT(JL)**(-0.22)         
!            ZOR = 1. - RROMA(JSW)*ZRAINT(JL)**RROMB(JSW)
!            ZGR = RRASY(JSW)
!         END IF   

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



!          2.4    CLOUD LONGWAVE OPTICAL PROPERTIES
!                 ---------------------------------

!   -------------------------
! --+ LW OPTICAL PARAMETERS +  Water (and Ice) from Smith and Shi (1992)
!   -------------------------  Ice clouds (Ebert, Curry, 1992)

  DO JL = KIDIA,KFDIA
    ZALFICE(JL)=_ZERO_
    ZGAMICE(JL)=_ZERO_
    ZBICE(JL)=_ZERO_
    ZTICE(JL)=(ZTAVE(JL,JK)-TSTAND)/TSTAND
  ENDDO
  DO JNU= 1,NINT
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
!         ZCOEFK= ZRADLP(JL)
!         ZMSALU= 0.2441-0.0105*ZRADLP(JL)
!         ZMSALD= 1.2154*ZMSALU
! water cloud emissivity a la Smith-Shi
      ZMULTL=1.2_JPRB-0.006_JPRB*ZRADLP(JL)
      ZMSALD= 0.158_JPRB*ZMULTL
      ZMSALU= 0.130_JPRB*ZMULTL
! ice cloud emissivity a la Smith-Shi
!        ZMULTI=1.2-0.006*ZRADIP(JL)
!        ZMSAID= 0.113*ZMULTI
!        ZMSAIU= 0.093*ZMULTI
! ice cloud emissivity a la Ebert-Curry
      ZMSAID= 1.66_JPRB*(ZALFICE(JL)+ZGAMICE(JL)/ZRADIP(JL))
      ZMSAIU= ZMSAID
      ZZFLWP= ZFLWP(JL)/ZMTFUDG
      ZZFIWP= ZFIWP(JL)/ZMTFUDG
! introduce inhomogeneity factor also in LW         
!         ZZFLWP= ZFLWP(JL)
!         ZZFIWP= ZFIWP(JL)
! effective cloudiness accounting for condensed water
      ZCLDLD(JL,JK) = PCLFR(JL,IKL)*(_ONE_-EXP(-ZMSALD*ZZFLWP-ZMSAID*ZZFIWP))
      ZCLDLU(JL,JK) = PCLFR(JL,IKL)*(_ONE_-EXP(-ZMSALU*ZZFLWP-ZMSAIU*ZZFIWP))
    ENDIF
  ENDDO

ENDDO

NUAER = NUA
NTRAER = NTRA

!     ------------------------------------------------------------------

!*         2.5    DIFFUSIVITY FACTOR OR SATELLITE VIEWING ANGLE
!                 ---------------------------------------------


DO JL = KIDIA,KFDIA
  ZVIEW(JL) = DIFF
ENDDO

!     ------------------------------------------------------------------

!*         3.     CALL LONGWAVE RADIATION CODE
!                 ----------------------------

!       print *,' Inputs to LW and SW radiation'
!       JL=KIDIA
!       print 9311,PCCO2,ZDT0(JL),ZEMIS(JL),ZEMIW(JL),ZTL(JL,1)
! 9311  FORMAT(1X,'CO2: ',E12.5,' DT0 EMS EMW ',3F8.4,' TL: ',F8.4) 
!       print 9312,PRII0,ZPSOL(JL),(ZALBD(JL,JS),ZALBP(JL,JS),JS=1,NSW)
! 9312  FORMAT(1X,'I0: ',E12.5,' Psol:',F10.2,' Alb ',8F8.4)       
!       print 9313
! 9313  format(1X,'Quantities on levels P T Q OZ CL_LW')
!       DO JK=1,KLEV
!       print 9314,JK,ZPMB(JL,JK),PDP(JL,JK),ZTAVE(JL,JK),PQ(JL,JK)
!     &   ,POZON(JL,JK),ZOZ(JL,JK),ZCLDLD(JL,JK),ZCLDLU(JL,JK)
! 9314  format(1x,I3,2F10.4,F7.3,3E12.5,2F8.4)
!       ENDDO     
!       print 9315
! 9315  format(1X,'Quantities on levels AER CL_SW')
!       DO JK=1,KLEV
!       print 9316,JK,ZCLDSW(JL,JK),(PAER(JL,JK,JA),JA=1,5)
!     &   ,(ZTAU(JL,JS,JK),ZOMEGA(JL,JS,JK),ZCG(JL,JS,JK),JS=1,NSW)
! 9316  format(1x,I3,F8.4,5E12.5,4(3F9.6))
!       ENDDO     



!*         3.1    FULL LONGWAVE RADIATION COMPUTATIONS
!                 ------------------------------------


!      print *,' RADLSW before LW'
CALL LW &
  &( KIDIA , KFDIA , KLON  , KLEV , KMODE &
  &, PCCO2 , ZCLDLD, ZCLDLU &
  &, PDP   , ZDT0  , ZEMIS , ZEMIW &
  &, ZPMB  , POZON , ZTL &
  &, PAER  , ZTAVE , ZVIEW , PQ &
  &, ZCOOLR, ZCOOLC, ZEMIT , ZFLUX, ZFLUC &
  &)
!      print *,' RADLSW just out of LW'


!     ------------------------------------------------------------------

!*         4.     CALL SHORTWAVE RADIATION CODE
!                 -----------------------------


ZRMUZ=_ZERO_
DO JL = KIDIA,KFDIA
  ZRMUZ = MAX (ZRMUZ, ZMU0(JL))
ENDDO

IF (ZRMUZ > _ZERO_) THEN

!         print *,' RADLSW before SW'
  CALL SW &
   &( KIDIA , KFDIA , KLON  , KLEV  , KAER &
   &, PRII0 , PCCO2 , ZPSOL , ZALBD , ZALBP , PQ   , PQS &
   &, ZMU0  , ZCG   , ZCLDSW, PDP   , ZOMEGA, ZOZ  , ZPMB &
   &, ZTAU  , ZTAVE , PAER &
   &, ZHEATR, ZFSDWN, ZFSUP , ZHEATC, ZFCDWN, ZFCUP &
   &, ZFSDNN, ZFSDNV, ZFSUPN, ZFSUPV &
   &, ZFCDNN, ZFCDNV, ZFCUPN, ZFCUPV     &
   &)
!         print *,' RADLSW just out of SW'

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
ENDDO

!     --------------------------------------------------------------

RETURN
END SUBROUTINE RADLSW
