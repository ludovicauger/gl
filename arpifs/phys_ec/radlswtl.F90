SUBROUTINE RADLSWTL &
 &(  KIDIA , KFDIA  , KLON  , KTDIA , KLEV   , KMODE, KAER &
  &, PRII05 &
  &, PAER5 , PALBD5 , PALBP5, PAPH5 , PAP5 &
  &, PCCNL5, PCCNO5 &
  &, PCCO25, PCLFR5 , PDP5  , PEMIR5, PEMIW5 , POZON5 &
  &, PLSM5 , PMU05 &
  &, PQ5   , PQIWP5 , PQLWP5, PQS5  , PQRAIN5, PRAINT5 &
  &, PTH5  , PT5    , PTS5  &

  &, PEMIT5, PFCT5 , PFLT5  , PFCS5 , PFLS5  , PFRSOD5           &

  &, PAER  , PALBD  , PALBP , PAPH  , PAP &
  &, PCCNL , PCCNO &
  &, PCCO2 , PCLFR  , PDP   , PEMIR , PEMIW  , POZON &
  &, PQ    , PQIWP  , PQLWP , PQS   , PQRAIN , PRAINT &

  &, PTH   , PT     , PTS &

  &, PEMIT , PFCT  ,  PFLT  , PFCS  , PFLS   , PFRSOD    &
      &)

!**** *RADLSWTL* - INTERFACE TO ECMWF LW AND SW RADIATION SCHEMES
!                  (Tangent-linear)

!     PURPOSE.
!     --------
!           CONTROLS RADIATION COMPUTATIONS

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------

! PAER   : (KLON,6,KLEV)     ; OPTICAL THICKNESS OF THE AEROSOLS
! PALBD  : (KLON,NSW)        ; SURF. SW ALBEDO FOR DIFFUSE RADIATION
! PALBP  : (KLON,NSW)        ; SURF. SW ALBEDO FOR PARALLEL RADIATION
! PAPH   : (KLON,KLEV+1)     ; HALF LEVEL PRESSURE
! PAP    : (KLON,KLEV)       ; FULL LEVEL PRESSURE
! PCCNL  : (KLON)            ; CCN CONCENTRATION OVER LAND
! PCCNO  : (KLON)            ; CCN CONCENTRATION OVER OCEAN
! PCCO2  :                   ; CONCENTRATION IN CO2 (KG/KG)
! PCLFR  : (KLON,KLEV)       ; CLOUD FRACTIONAL COVER
! PDP    : (KLON,KLEV)       ; LAYER PRESSURE THICKNESS
! PEMIR  : (KLON)            ; SURFACE EMISSIVITY OUTSIDE LW WINDOW
! PEMIW  : (KLON)            ; SURFACE LW WINDOW EMISSIVITY
! PLSM5  : (KLON)            ; LAND-SEA MASK
! PMU05   : (KLON)           ; SOLAR ANGLE
! POZON  : (KLON,KLEV)       ; OZONE AMOUNT IN LAYER (KG/KG*PA)
! PQ     : (KLON,KLEV)       ; SPECIFIC HUMIDITY KG/KG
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
!        J.-F. MAHFOUF          *ECMWF*

!        adapted from 

!        J.-J. MORCRETTE        *ECMWF*

!     MODIFICATIONS.
!     --------------

!        ORIGINAL       : 97-07-01
!        CY18r3 version : 97-12-16         

!        Modified: 2000-02-25 M.Janiskova - adoption for modifications
!                                    for effect.radius, inhomogenity 
!                                    factors and RRTM-140gp
!                  JJMorcrette 011029 CCNs
!
!                  2002-05-08 M. Janiskova - nearly completely re-written
!                                    due to all modifications of JJM      
!                                          - call for linearized LW   
!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCST   , ONLY : RG       ,RD       ,RTT      ,RPI
USE YOERAD   , ONLY : NSW      ,LRRTM    ,LINHOM   ,LRADIP   ,LRADLP ,&
            &LOIFUEC, LOWASYF, LOWHSSS, LCCNL  , LCCNO  ,&
            &NRADIP , NRADLP , NICEOPT, NLIQOPT, RCCNLND, RCCNSEA
USE YOELW    , ONLY : NSIL     ,NTRA     ,NUA      ,TSTAND   ,XP
USE YOESW    , ONLY : RYFWCA   ,RYFWCB   ,RYFWCC   ,RYFWCD   ,&
            &RYFWCE   ,RYFWCF   ,REBCUA   ,REBCUB  ,REBCUC   ,&
            &REBCUD   ,REBCUE   ,REBCUF   ,REBCUI  ,REBCUJ   ,&
            &REBCUG   ,REBCUH   ,RHSAVI   ,RFULIO   ,RFLAA0   ,&
            &RFLAA1   ,RFLBB0   ,RFLBB1   ,RFLBB2   ,RFLBB3   ,&
            &RFLCC0   ,RFLCC1   ,RFLCC2   ,RFLCC3   ,RFLDD0   ,&
            &RFLDD1   ,RFLDD2   ,RFLDD3   ,RFUAA0   ,RFUAA1   ,&
            &RFUBB0   ,RFUBB1   ,RFUBB2   ,RFUBB3   ,RFUCC0   ,&
            &RFUCC1   ,RFUCC2   ,RFUCC3   ,RFUETA   ,RASWCA   ,&
            &RASWCB   ,RASWCC   ,RASWCD   ,RASWCE   ,RASWCF   ,&
            &RLINLI
USE YOERDU   , ONLY : NUAER    ,NTRAER   ,REPLOG   ,REPSC    ,REPSCW   ,DIFF
USE YOERDI   , ONLY : REPCLC
USE YOETHF   , ONLY : RTICE
USE YOPHNC   , ONLY : LERADN2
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
REAL_B :: PRII05


!-----------------------------------------------------------------------

!     -----------------------------------------------------------------

!*       0.1   ARGUMENTS.
!              ----------
REAL_B :: PALBD5(KLON,NSW) , PALBP5(KLON,NSW)
REAL_B :: PCCNL5(KLON)     , PCCNO5(KLON)
REAL_B :: PEMIR5(KLON)     , PEMIW5(KLON)
REAL_B :: PCCO25           , POZON5(KLON,KLEV)
REAL_B :: PTS5(KLON)       
REAL_B :: PT5 (KLON,KLEV)  , PAP5 (KLON,KLEV)
REAL_B :: PTH5(KLON,KLEV+1), PAPH5(KLON,KLEV+1)
REAL_B :: PDP5(KLON,KLEV)
REAL_B :: PQ5 (KLON,KLEV)  , PQS5(KLON,KLEV)
REAL_B :: PQIWP5(KLON,KLEV), PQLWP5(KLON,KLEV), PQRAIN5(KLON,KLEV)
REAL_B :: PRAINT5(KLON,KLEV)
REAL_B :: PCLFR5(KLON,KLEV)
REAL_B :: PAER5 (KLON,6,KLEV)

REAL_B :: PALBD(KLON,NSW) , PALBP(KLON,NSW)
REAL_B :: PCCNL(KLON)     , PCCNO(KLON)
REAL_B :: PEMIR(KLON)     , PEMIW(KLON)
REAL_B :: PLSM5(KLON)     , PMU05(KLON)
REAL_B :: PCCO2           , POZON(KLON,KLEV)
REAL_B :: PTS(KLON)
REAL_B :: PT (KLON,KLEV)  , PAP (KLON,KLEV)
REAL_B :: PTH(KLON,KLEV+1), PAPH(KLON,KLEV+1)
REAL_B :: PDP(KLON,KLEV)
REAL_B :: PQ (KLON,KLEV)  , PQS(KLON,KLEV)
REAL_B :: PQIWP(KLON,KLEV), PQLWP(KLON,KLEV), PQRAIN(KLON,KLEV)
REAL_B :: PRAINT(KLON,KLEV)
REAL_B :: PCLFR(KLON,KLEV)
REAL_B :: PAER (KLON,6,KLEV)

!     ==== COMPUTED IN RADLSW ===
REAL_B :: PFCS5(KLON,KLEV+1), PFCT5(KLON,KLEV+1)
REAL_B :: PFLS5(KLON,KLEV+1), PFLT5(KLON,KLEV+1)
REAL_B :: PFRSOD5(KLON)     , PEMIT5(KLON)

REAL_B :: PFCS(KLON,KLEV+1) , PFCT(KLON,KLEV+1)
REAL_B :: PFLS(KLON,KLEV+1) , PFLT(KLON,KLEV+1)
REAL_B :: PFRSOD(KLON)      , PEMIT(KLON)

!     -----------------------------------------------------------------

!*       0.2   LOCAL ARRAYS.
!              -------------
!     -----------------------------------------------------------------

!-- ARRAYS FOR LOCAL VARIABLES -----------------------------------------

!   1.0  Trajectory arrays 

REAL_B ::&
    &ZALBD5(KLON,NSW)    , ZALBP5(KLON,NSW)&
  &, ZCG5(KLON,NSW,KLEV) , ZOMEGA5(KLON,NSW,KLEV)&
  &, ZTAU5 (KLON,NSW,KLEV) &
  &, ZTAUCLD5(KLON,KLEV,16), ZTCLEAR5(KLON) 
REAL_B ::&
    &ZCLDLD5(KLON,KLEV)  , ZCLDLU5(KLON,KLEV)&
  &, ZCLDSW5(KLON,KLEV)  , ZCLD05(KLON,KLEV)&
  &, ZDT05(KLON)        &
  &, ZEMIR5(KLON)        , ZEMIW5(KLON)&
  &, ZFLUX5 (KLON,2,KLEV+1)                 , ZFLUC5(KLON,2,KLEV+1)&
  &, ZFA5(KLON)          &
  &, ZFIWP5(KLON)        , ZFLWP5(KLON)      , ZFRWP5(KLON)&
  &, ZIWC5(KLON)         , ZLWC5(KLON)&
!cc            , ZRWC5(KLON)
  &, ZMU05(KLON)         , ZOZ5(KLON,KLEV)  , ZOZN5(KLON,KLEV)&
  &, ZPMB5(KLON,KLEV+1)  , ZPSOL5(KLON)&
  &, ZTAVE5 (KLON,KLEV)  , ZTL5(KLON,KLEV+1)&
  &, ZVIEW5(KLON)
REAL_B ::&
    &ZFCDWN5(KLON,KLEV+1), ZFCUP5(KLON,KLEV+1)&
  &, ZFSDWN5(KLON,KLEV+1), ZFSUP5(KLON,KLEV+1)&
  &, ZFSUPN5(KLON)       , ZFSUPV5(KLON)&
  &, ZFCUPN5(KLON)       , ZFCUPV5(KLON)&
  &, ZFSDNN5(KLON)       , ZFSDNV5(KLON)&
  &, ZFCDNN5(KLON)       , ZFCDNV5(KLON)
REAL_B ::&
  &  ZALFICE5(KLON)      , ZGAMICE5(KLON)     , ZBICE5(KLON)&
  &, ZDESR5(KLON)        , ZRADIP5(KLON)      , ZRADLP5(KLON)& 
!cc           , ZRADRD5(KLON)
  &, ZRAINT5(KLON)       , ZRES5(KLON)&
  &, ZTICE5(KLON)        , ZEMIT5(KLON)

!   2.0 Perturbation arrays

REAL_B ::&
    &ZALBD(KLON,NSW)    , ZALBP(KLON,NSW)&
  &, ZCG(KLON,NSW,KLEV) , ZOMEGA(KLON,NSW,KLEV)&
  &, ZTAU (KLON,NSW,KLEV) &
  &, ZTAUCLD(KLON,KLEV,16), ZTCLEAR(KLON) 
REAL_B ::&
    &ZCLDLD(KLON,KLEV)  , ZCLDLU(KLON,KLEV)&
  &, ZCLDSW(KLON,KLEV)  , ZCLD0(KLON,KLEV)&
  &, ZDT0(KLON)        &
  &, ZEMIR(KLON)        , ZEMIW(KLON)&
  &, ZFLUX (KLON,2,KLEV+1)                 , ZFLUC(KLON,2,KLEV+1)&
  &, ZFA(KLON)          &
  &, ZFIWP(KLON)        , ZFLWP(KLON)      , ZFRWP(KLON)&
  &, ZIWC(KLON)         , ZLWC(KLON)&
!cc            , ZRWC(KLON)
  &, ZMU0(KLON)         , ZOZ(KLON,KLEV)   , ZOZN(KLON,KLEV)&
  &, ZPMB(KLON,KLEV+1)  , ZPSOL(KLON)&
  &, ZTAVE (KLON,KLEV)  , ZTL(KLON,KLEV+1)&
  &, ZVIEW(KLON)
REAL_B ::&
  &  ZFCDWN(KLON,KLEV+1), ZFCUP(KLON,KLEV+1)&
  &, ZFSDWN(KLON,KLEV+1), ZFSUP(KLON,KLEV+1)&
  &, ZFSUPN(KLON)       , ZFSUPV(KLON)&
  &, ZFCUPN(KLON)       , ZFCUPV(KLON)&
  &, ZFSDNN(KLON)       , ZFSDNV(KLON)&
  &, ZFCDNN(KLON)       , ZFCDNV(KLON)
REAL_B ::&
  &  ZALFICE(KLON)      , ZGAMICE(KLON)     , ZBICE(KLON)&
  &, ZDESR(KLON)        , ZRADIP(KLON)      , ZRADLP(KLON)&
!cc           , ZRADRD(KLON)
  &, ZRAINT(KLON)       , ZRES(KLON)&
  &, ZTICE(KLON)        , ZEMIT(KLON)
!     LOCAL INTEGER SCALARS
INTEGER_M :: IKL, JK, JKL, JKLP1, JKP1, JL, JNU, JSW,JRTM, INDLAY

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLINTRP

!     LOCAL REAL SCALARS
REAL_B :: Z1S, Z1S5, Z2S, Z2S5, Z3S, Z3S5, ZRII0, & 
          &ZASYMX, ZASYMX5, ZDIFFD, ZDIFFD5, &
          &ZCOLC, ZCOLC5, ZCOLR, ZCOLR5, ZGI, &
          &ZGI5, ZGL, ZGL5, ZGR, ZGR5, ZIWGKG, ZIWGKG5, &
          &ZLWGKG, ZLWGKG5, ZMSAID, ZMSAID5, ZMSAIU, &
          &ZMSAIU5, ZMSALD, ZMSALD5, ZMSALU, ZMSALU5, &
          &ZMTCONV,ZMTFUDG, ZLWFUDG, ZSWFUDG, ZMULTL, ZMULTL5, &
          &ZOI, ZOI5, ZOL, ZOL5, ZOMGMX, ZOMGMX5, ZOR, ZOR5, &
          &ZRMUZ, ZRWGKG, ZRWGKG5, ZTAUD, ZTAUD5, ZTAUMX, &
          &ZTAUMX5, ZTC, ZTC5, ZTEMPC, ZTEMPC5, ZTOI, &
          &ZTOI5, ZTOL, ZTOL5, ZTOR, ZTOR5, ZZFIWP, &
          &ZZFIWP5, ZZFLWP, ZZFLWP5, ZDPOG, ZDPOG5, &
          &ZPODT, ZPODT5
REAL_B :: ZALND, ZASEA, ZD, ZDEN, ZNTOT, ZNUM, ZRATIO, ZCOEFF,&
          &ZBETAI, ZOMGI, ZOMGP, ZFDEL
REAL_B :: ZNUM5, ZRATIO5, ZCOEFF5, &
          &ZBETAI5, ZOMGI5, ZOMGP5, ZFDEL5
REAL_B :: ZAIWC , ZBIWC , ZFSR , ZTCELS, Z1RADI, Z1RADL, ZMULTI
REAL_B :: ZAIWC5, ZBIWC5, ZFSR5, ZTCELS5, Z1RADI5, Z1RADL5, ZMULTI5


!     -----------------------------------------------------------------

!*         1.     SET-UP INPUT QUANTITIES FOR RADIATION
!                 -------------------------------------


ZRII0 = _ZERO_

IF (LINHOM) THEN
  ZMTFUDG=0.7_JPRB
  ZMTCONV=0.7_JPRB
  ZSWFUDG=0.7_JPRB
  ZLWFUDG=0.7_JPRB
ELSE
  ZMTFUDG=1.0_JPRB
  ZMTCONV=1.0_JPRB
  ZSWFUDG=1.0_JPRB
  ZLWFUDG=1.0_JPRB
ENDIF

DO JL = KIDIA,KFDIA
  ZFCUP (JL,KLEV+1) = _ZERO_
  ZFCUP5(JL,KLEV+1) = _ZERO_
  ZFCDWN (JL,KLEV+1) = _ZERO_
  ZFCDWN5(JL,KLEV+1) = REPLOG
  ZFSUP (JL,KLEV+1) = _ZERO_
  ZFSUP5(JL,KLEV+1) = _ZERO_
  ZFSDWN (JL,KLEV+1) = _ZERO_
  ZFSDWN5(JL,KLEV+1) = REPLOG
  ZFLUX (JL,1,KLEV+1) = _ZERO_
  ZFLUX5(JL,1,KLEV+1) = _ZERO_
  ZFLUX (JL,2,KLEV+1) = _ZERO_
  ZFLUX5(JL,2,KLEV+1) = _ZERO_
  ZFLUC (JL,1,KLEV+1) = _ZERO_
  ZFLUC5(JL,1,KLEV+1) = _ZERO_
  ZFLUC (JL,2,KLEV+1) = _ZERO_
  ZFLUC5(JL,2,KLEV+1) = _ZERO_
  ZFSDNN (JL) = _ZERO_
  ZFSDNN5(JL) = _ZERO_
  ZFSDNV (JL) = _ZERO_
  ZFSDNV5(JL) = _ZERO_
  ZFCDNN (JL) = _ZERO_
  ZFCDNN5(JL) = _ZERO_
  ZFCDNV (JL) = _ZERO_
  ZFCDNV5(JL) = _ZERO_
  ZFSUPN (JL) = _ZERO_
  ZFSUPN5(JL) = _ZERO_
  ZFSUPV (JL) = _ZERO_
  ZFSUPV5(JL) = _ZERO_
  ZFCUPN (JL) = _ZERO_
  ZFCUPN5(JL) = _ZERO_
  ZFCUPV (JL) = _ZERO_
  ZFCUPV5(JL) = _ZERO_
  ZPSOL (JL) = PAPH (JL,KLEV+1)
  ZPSOL5(JL) = PAPH5(JL,KLEV+1)
  ZPMB (JL,1) = ZPSOL (JL) / 100._JPRB
  ZPMB5(JL,1) = ZPSOL5(JL) / 100._JPRB
  ZDT0 (JL) = PTS (JL) - PTH (JL,KLEV+1)
  ZDT05(JL) = PTS5(JL) - PTH5(JL,KLEV+1)
ENDDO

!*         1.1    INITIALIZE VARIOUS FIELDS
!                 -------------------------


DO JSW=1,NSW
  DO JL = KIDIA,KFDIA
    ZALBD (JL,JSW)=PALBD (JL,JSW)
    ZALBD5(JL,JSW)=PALBD5(JL,JSW)
    ZALBP (JL,JSW)=PALBP (JL,JSW)
    ZALBP5(JL,JSW)=PALBP5(JL,JSW)
  ENDDO
ENDDO
DO JL = KIDIA,KFDIA
  ZEMIR (JL)  =PEMIR (JL)
  ZEMIR5(JL)  =PEMIR5(JL)
  ZEMIW (JL)  =PEMIW (JL)
  ZEMIW5(JL)  =PEMIW5(JL)
  ZMU0 (JL)   =_ZERO_
  ZMU05(JL)   =PMU05(JL)
ENDDO

DO JK = 1 , KLEV
  JKP1 = JK + 1
  JKL = KLEV+ 1 - JK
  JKLP1 = JKL + 1
  DO JL = KIDIA,KFDIA
    ZPMB (JL,JK+1)=PAPH (JL,JKL)/100._JPRB
    ZPMB5(JL,JK+1)=PAPH5(JL,JKL)/100._JPRB
!-- ZOZ in cm.atm for SW scheme
    ZOZ (JL,JK)   = POZON (JL,JKL) * 46.6968_JPRB / RG
    ZOZ5(JL,JK)   = POZON5(JL,JKL) * 46.6968_JPRB / RG
!
    ZCLD0 (JL,JK) = _ZERO_
    ZCLD05(JL,JK) = _ZERO_
    ZFCUP (JL,JK) = _ZERO_
    ZFCUP5(JL,JK) = _ZERO_
    ZFCDWN (JL,JK) = _ZERO_
    ZFCDWN5(JL,JK) = _ZERO_
    ZFSUP (JL,JK) = _ZERO_
    ZFSUP5(JL,JK) = _ZERO_
    ZFSDWN (JL,JK) = _ZERO_
    ZFSDWN5(JL,JK) = _ZERO_
    ZFLUX (JL,1,JK) = _ZERO_
    ZFLUX5(JL,1,JK) = _ZERO_
    ZFLUX (JL,2,JK) = _ZERO_
    ZFLUX5(JL,2,JK) = _ZERO_
    ZFLUC (JL,1,JK) = _ZERO_
    ZFLUC5(JL,1,JK) = _ZERO_
    ZFLUC (JL,2,JK) = _ZERO_
    ZFLUC5(JL,2,JK) = _ZERO_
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
      Z1S  = PAP (JL,JK-1)*(PAP5(JL,JK)-PAPH5(JL,JK)) +&
       &PAP5(JL,JK-1)*(PAP (JL,JK)-PAPH (JL,JK))
      Z1S5 = PAP5(JL,JK-1)*(PAP5(JL,JK)-PAPH5(JL,JK))
      Z2S  = PAP (JL,JK)*(PAPH5(JL,JK)-PAP5(JL,JK-1)) +&
       &PAP5(JL,JK)*(PAPH (JL,JK)-PAP (JL,JK-1))
      Z2S5 = PAP5(JL,JK)*(PAPH5(JL,JK)-PAP5(JL,JK-1))
      Z3S  = PAPH (JL,JK)*(PAP5(JL,JK)-PAP5(JL,JK-1)) +&
       &PAPH5(JL,JK)*(PAP (JL,JK)-PAP (JL,JK-1))
      Z3S5 = PAPH5(JL,JK)*(PAP5(JL,JK)-PAP5(JL,JK-1))
      PTH (JL,JK)=(PT (JL,JK-1)*Z1S5+PT (JL,JK)*Z2S5 +&
       &PT5(JL,JK-1)*Z1S +PT5(JL,JK)*Z2S )/Z3S5 -&
       &(PT5(JL,JK-1)*Z1S5+PT5(JL,JK)*Z2S5)*Z3S /&
       &Z3S5**2
      PTH5(JL,JK)=(PT5(JL,JK-1)*Z1S5+PT5(JL,JK)*Z2S5)/Z3S5
    ENDDO
  ENDDO
  DO JL=KIDIA,KFDIA
    PTH (JL,1)=PT(JL,1)-PAP (JL,1)*(PT5(JL,1)-PTH5(JL,2))/&
     &(PAP5(JL,1)-PAPH5(JL,2)) -&
     &PAP5(JL,1)*(PT (JL,1)-PTH (JL,2))/&
     &(PAP5(JL,1)-PAPH5(JL,2)) +&
     &PAP5(JL,1)*(PT5(JL,1)-PTH5(JL,2))*&
     &(PAP (JL,1)-PAPH (JL,2))/&
     &(PAP5(JL,1)-PAPH5(JL,2))**2
    PTH5(JL,1)=PT5(JL,1)-PAP5(JL,1)*(PT5(JL,1)-PTH5(JL,2))&
     &/(PAP5(JL,1)-PAPH5(JL,2))
     
    PTH (JL,KLEV+1)= PTS (JL)
    PTH5(JL,KLEV+1)= PTS5(JL)
  ENDDO
ENDIF

DO JK=1,KLEV
  JKL=KLEV+1-JK
  JKLP1=JKL+1
  DO JL=KIDIA,KFDIA
    ZTL (JL,JK)=PTH (JL,JKLP1)
    ZTL5(JL,JK)=PTH5(JL,JKLP1)
    ZTAVE (JL,JK)=PT (JL,JKL)
    ZTAVE5(JL,JK)=PT5(JL,JKL)
  ENDDO
ENDDO
DO JL=KIDIA,KFDIA
  ZTL (JL,KLEV+1)= PTH (JL,1)
  ZTL5(JL,KLEV+1)= PTH5(JL,1)
  ZPMB (JL,KLEV+1) = PAPH (JL,1)/100._JPRB
  ZPMB5(JL,KLEV+1) = PAPH5(JL,1)/100._JPRB
ENDDO
!***
!
!     ------------------------------------------------------------------

!*         2.     CLOUD AND AEROSOL PARAMETERS
!                 ----------------------------


DO JK = 1 , KLEV
  IKL = KLEV + 1 - JK

!          2.1    INITIALIZE OPTICAL PROPERTIES TO CLEAR SKY VALUES
!                 -------------------------------------------------

  DO JSW = 1,NSW
    DO JL = KIDIA,KFDIA
      ZTAU (JL,JSW,JK)  = _ZERO_
      ZTAU5(JL,JSW,JK)  = _ZERO_
      ZOMEGA (JL,JSW,JK)= _ZERO_
      ZOMEGA5(JL,JSW,JK)= _ONE_
      ZCG (JL,JSW,JK)   = _ZERO_
      ZCG5(JL,JSW,JK)   = _ZERO_
    ENDDO
  ENDDO
  DO JL = KIDIA,KFDIA
    ZCLDSW (JL,JK)  = _ZERO_
    ZCLDSW5(JL,JK)  = _ZERO_
    ZCLDLD (JL,JK)  = _ZERO_
    ZCLDLD5(JL,JK)  = _ZERO_
    ZCLDLU (JL,JK)  = _ZERO_
    ZCLDLU5(JL,JK)  = _ZERO_
  ENDDO

!          2.2    CLOUD ICE AND LIQUID CONTENT AND PATH
!                 -------------------------------------

  DO JL = KIDIA,KFDIA

! --- LIQUID WATER CONTENT (g.m-3) AND LIQUID WATER PATH (g.m-2)
    IF (PCLFR5(JL,IKL) > REPSC ) THEN

      IF (PQLWP5(JL,IKL)*1000._JPRB  >= _ZERO_) THEN
        ZLWGKG = PQLWP (JL,IKL)*1000._JPRB
        ZLWGKG5= PQLWP5(JL,IKL)*1000._JPRB
      ELSE
        ZLWGKG = _ZERO_
        ZLWGKG5= _ZERO_
      ENDIF
      IF (PQIWP5(JL,IKL)*1000._JPRB  >= _ZERO_) THEN
        ZIWGKG = PQIWP (JL,IKL)*1000._JPRB
        ZIWGKG5= PQIWP5(JL,IKL)*1000._JPRB
      ELSE
        ZIWGKG = _ZERO_
        ZIWGKG5= _ZERO_
      ENDIF
      
      ZLWGKG =ZLWGKG /PCLFR5(JL,IKL) -&
       &ZLWGKG5*PCLFR (JL,IKL)/PCLFR5(JL,IKL)**2
      ZLWGKG5=ZLWGKG5/PCLFR5(JL,IKL)
      ZIWGKG =ZIWGKG /PCLFR5(JL,IKL) -&
       &ZIWGKG5*PCLFR (JL,IKL)/PCLFR5(JL,IKL)**2
      ZIWGKG5=ZIWGKG5/PCLFR5(JL,IKL)
    ELSE
      ZLWGKG =_ZERO_
      ZLWGKG5=_ZERO_
      ZIWGKG =_ZERO_
      ZIWGKG5=_ZERO_
    ENDIF
    ZRWGKG = _ZERO_
    ZRWGKG5= _ZERO_
    ZRAINT(JL) = _ZERO_
    ZRAINT5(JL)= _ZERO_

! --- RAIN LIQUID WATER CONTENT (g.m-3) AND LIQUID WATER PATH (g.m-2)
!      IF (PRAINT5(JL,IKL) >= REPSCW ) THEN
!         ZRWGKG5=MAX(PQRAIN5(JL,IKL)*1000., 0.0)
!         ZRAINT5(JL)=PRAINT5(JL,IKL)*3600.*1000.
!- no radiative effect of rain (for the moment)
!         ZRWGKG5=0.
!         ZRAINT5(JL)=0.
! ===========================================================

! Modifications Martin et al.
!      ELSE
!      END IF

    ZDPOG =PDP(JL,IKL)/RG
    ZDPOG5=PDP5(JL,IKL)/RG
    ZFLWP(JL) = ZLWGKG5*ZDPOG + ZDPOG5*ZLWGKG
    ZFLWP5(JL)= ZLWGKG5*ZDPOG5
    ZFIWP(JL) = ZIWGKG5*ZDPOG + ZDPOG5*ZIWGKG 
    ZFIWP5(JL)= ZIWGKG5*ZDPOG5
    ZFRWP(JL) = ZRWGKG5*ZDPOG + ZDPOG5*ZRWGKG
    ZFRWP5(JL)= ZRWGKG5*ZDPOG5
    ZPODT = PAP(JL,IKL)/(RD*PT5(JL,IKL))&
     &    - PAP5(JL,IKL)*PT(JL,IKL)/(RD*PT5(JL,IKL)**2) 
    ZPODT5= PAP5(JL,IKL)/(RD*PT5(JL,IKL))
    ZLWC(JL) = ZLWGKG5*ZPODT + ZPODT5*ZLWGKG 
    ZLWC5(JL)= ZLWGKG5*ZPODT5
    ZIWC(JL) = ZIWGKG5*ZPODT + ZPODT5*ZIWGKG 
    ZIWC5(JL)= ZIWGKG5*ZPODT5
  ENDDO
  
  DO JL = KIDIA,KFDIA


! --- EFFECTIVE RADIUS FOR WATER AND ICE PARTICLES

! very old parametrization as f(pressure)

    IF (NRADLP.EQ.0) THEN 
      ZRADLP(JL) = -PAP(JL,IKL)*3.5_JPRB
      ZRADLP5(JL)= 10._JPRB + (100000._JPRB-PAP5(JL,IKL))*3.5_JPRB

    ELSE IF (NRADLP.EQ.1) THEN
! old simple distinction between land (10) and ocean (13)
      IF (PLSM5(JL) < _HALF_) THEN 
        ZRADLP (JL)=_ZERO_
        ZRADLP5(JL)=13._JPRB
      ELSE
        ZRADLP (JL)=_ZERO_
        ZRADLP5(JL)=10._JPRB
      ENDIF
      
    ELSE IF (NRADLP.EQ.2) THEN
!--  based on Martin et al., 1994, JAS
      IF (PLSM5(JL) < _HALF_) THEN
        IF (LCCNO) THEN
          ZASEA=PCCNO5(JL)
        ELSE  
          ZASEA=RCCNSEA
        END IF  
        ZD=0.33_JPRB
        ZNTOT=-1.15E-03_JPRB*ZASEA*ZASEA+0.963_JPRB*ZASEA+5.30_JPRB
      ELSE
        IF (LCCNL) THEN 
          ZALND=PCCNL5(JL)
        ELSE  
          ZALND=RCCNLND
        END IF  
        ZD=0.43_JPRB
        ZNTOT=-2.10E-04_JPRB*ZALND*ZALND+0.568_JPRB*ZALND-27.9_JPRB
      ENDIF
      ZNUM = 3._JPRB*ZLWC(JL)*(1._JPRB+3._JPRB*ZD*ZD)**2
      ZNUM5= 3._JPRB*ZLWC5(JL)*(1._JPRB+3._JPRB*ZD*ZD)**2
      ZDEN=4._JPRB*RPI*ZNTOT*(1._JPRB+ZD*ZD)**3
      IF ((ZNUM5/ZDEN).GT.REPLOG) THEN
        ZRADLP5(JL)=100.*EXP(0.333*LOG(ZNUM5/ZDEN))
        ZRADLP(JL) = (0.333*ZRADLP5(JL)/ZNUM5) * ZNUM
        IF (ZRADLP5(JL) < 4._JPRB) THEN
          ZRADLP(JL) = _ZERO_
          ZRADLP5(JL)= 4._JPRB
        ENDIF  
        IF (ZRADLP5(JL) > 16._JPRB) THEN
          ZRADLP(JL) = _ZERO_
          ZRADLP5(JL)= 16._JPRB
        ENDIF
      ELSE
        ZRADLP(JL) = _ZERO_
        ZRADLP5(JL)= 4._JPRB
      ENDIF
    ENDIF

! ===========================================================
! ___________________________________________________________

! rain drop from          : unused as ZRAINT is 0.
!      ZRADRD5(JL)=500._JPRB*ZRAINT5(JL)**0.22_JPRB
!      IF (ZFLWP5(JL).GT.0.) THEN
!         ZRADRD5(JL)=ZRADLP5(JL)+ZRADRD5(JL)
!      END IF   

  ENDDO
  
  DO JL = KIDIA,KFDIA
  
! diagnosing the ice particle effective radius/diameter

!- ice particle effective radius =f(T) from Liou and Ou (1994)
 
    IF (PT5(JL,IKL) < RTICE) THEN
      ZTEMPC =PT (JL,IKL)
      ZTEMPC5=PT5(JL,IKL)-RTT
    ELSE
      ZTEMPC =_ZERO_
      ZTEMPC5=RTICE-RTT
    ENDIF

    ZRADIP (JL)=      ZTEMPC *(12.42_JPRB + ZTEMPC5*(_TWO_*0.197_JPRB +&
     &3._JPRB*ZTEMPC5*0.0012_JPRB))
    ZRADIP5(JL)=326.3_JPRB+ZTEMPC5*(12.42_JPRB + ZTEMPC5*(   0.197_JPRB +&
     &ZTEMPC5*0.0012_JPRB))
      
    IF (NRADIP.EQ. 0) THEN
!-- fixed 40 micron effective radius
      ZRADIP(JL)= _ZERO_
      ZDESR(JL)=2._JPRB*ZRADIP(JL)
      ZRADIP5(JL)= 40._JPRB
      ZDESR5(JL)=2._JPRB*ZRADIP5(JL)
      
    ELSE IF (NRADIP.EQ. 1) THEN 
!-- old formulation based on Liou & Ou (1994) temperature (40-130microns)         
      IF (ZRADIP5(JL) < 40._JPRB) THEN
        ZRADIP (JL)=_ZERO_
        ZRADIP5(JL)=40._JPRB
      ENDIF
      ZDESR(JL)=2._JPRB*ZRADIP(JL)
      ZDESR5(JL)=2._JPRB*ZRADIP5(JL)
      
    ELSE IF (NRADIP.EQ. 2) THEN  
!-- formulation following Jakob, Klein modifications to ice content    
      IF (ZRADIP5(JL) < 30._JPRB) THEN
        ZRADIP (JL)=_ZERO_
        ZRADIP5(JL)=30._JPRB
      ENDIF
      IF (ZRADIP5(JL) > 60._JPRB) THEN
        ZRADIP (JL)=_ZERO_
        ZRADIP5(JL)=60._JPRB
      ENDIF
      ZDESR(JL)=2._JPRB*ZRADIP(JL)
      ZDESR5(JL)=2._JPRB*ZRADIP5(JL)
      
     
    ELSE IF (NRADIP.EQ. 3 .AND. ZIWC5(JL) > _ZERO_ ) THEN
!- ice particle effective radius =f(T,IWC) from Sun and Rikus (1999)
! revised by Sun (2001)
       ZTEMPC  = PT (JL,IKL)
       ZTEMPC5 = PT5(JL,IKL)-83.15_JPRB
       ZTCELS  = PT (JL,IKL)
       ZTCELS5 = PT5(JL,IKL)-RTT
       ZFSR  = 0.0105_JPRB * ZTCELS
       ZFSR5 = 1.2351_JPRB +0.0105_JPRB * ZTCELS5
! Sun, 2001
       ZAIWC  = 0.2214_JPRB* &
        &  (45.8966_JPRB * ZIWC5(JL)**(0.2214_JPRB-_ONE_))*ZIWC(JL)
       ZAIWC5 = 45.8966_JPRB * ZIWC5(JL)**0.2214_JPRB
        
       ZBIWC  = 0.2535_JPRB* &
        &  (0.7957_JPRB * ZIWC5(JL)**(0.2535_JPRB-_ONE_))*ZIWC(JL)
       ZBIWC5 = 0.7957_JPRB * ZIWC5(JL)**0.2535_JPRB
       ZDESR(JL) = ZFSR *  (ZAIWC5 + ZBIWC5*ZTEMPC5) &
        &        + ZFSR5 * (ZAIWC + ZBIWC*ZTEMPC5+ZBIWC5*ZTEMPC)
       ZDESR5(JL) = ZFSR5 * (ZAIWC5 + ZBIWC5*ZTEMPC5)
       IF (ZDESR5(JL) < 45._JPRB) THEN
         ZDESR(JL) = _ZERO_
         ZDESR5(JL)=45._JPRB
       END IF
       IF (ZDESR5(JL) > 350._JPRB) THEN
         ZDESR(JL) = _ZERO_
         ZDESR5(JL)=350._JPRB
       END IF
       ZRADIP(JL)= 0.5 * ZDESR(JL)
       ZRADIP5(JL)= 0.5 * ZDESR5(JL)
      
    ELSE IF (NRADIP.EQ. 3 .AND. ZIWC5(JL) <= _ZERO_ ) THEN
      ZDESR(JL) = _ZERO_
      ZRADIP(JL)= 0.5 * ZDESR(JL)
      ZDESR5(JL) = 80._JPRB
      ZRADIP5(JL)= 0.5 * ZDESR5(JL)
    END IF  
    
  ENDDO

!          2.3    CLOUD SHORTWAVE OPTICAL PROPERTIES
!                 ----------------------------------

!   -------------------------
! --+ SW OPTICAL PARAMETERS +  Water clouds after Fouquart (1987)
!   -------------------------  Ice clouds (Ebert, Curry, 1992)

  DO JSW=1,NSW
    DO JL = KIDIA,KFDIA
      ZTOL =_ZERO_
      ZTOL5=_ZERO_
      ZGL  =_ZERO_
      ZGL5 =_ZERO_
      ZOL  =_ZERO_
      ZOL5 =_ZERO_
      ZTOI =_ZERO_
      ZTOI5=_ZERO_
      ZGI  =_ZERO_
      ZGI5 =_ZERO_
      ZOI  =_ZERO_
      ZOI5 =_ZERO_
      ZTOR =_ZERO_
      ZTOR5=_ZERO_
      ZGR  =_ZERO_
      ZGR5 =_ZERO_
      ZOR  =_ZERO_
      ZOR5 =_ZERO_
      IF (ZFLWP5(JL)+ZFIWP5(JL)+ZFRWP5(JL) >= REPSCW ) THEN
        IF (ZFLWP5(JL)  >= REPSCW ) THEN
          IF (NLIQOPT.NE.0 ) THEN
!-- SW: Slingo, 1989
            ZTOL  = ZSWFUDG*ZFLWP(JL)&
             &    * (RASWCA(JSW)+RASWCB(JSW)/ZRADLP5(JL))&
             &    - ZSWFUDG*RASWCB(JSW)*ZFLWP5(JL)*ZRADLP(JL)&
             &    / ZRADLP5(JL)**2 
            ZTOL5 = ZSWFUDG*ZFLWP5(JL)&
             &    *(RASWCA(JSW)+RASWCB(JSW)/ZRADLP5(JL))
            ZGL   = RASWCF(JSW)*ZRADLP(JL) 
            ZGL5  = RASWCE(JSW)+RASWCF(JSW)*ZRADLP5(JL)
            ZOL   = - RASWCD(JSW)*ZRADLP(JL)
            ZOL5  = _ONE_ - RASWCC(JSW)-RASWCD(JSW)*ZRADLP5(JL)
          ELSE
!-- SW: Fouquart, 1991
            ZTOL  = ZSWFUDG*ZFLWP(JL)&
             &    * (RYFWCA(JSW)+RYFWCB(JSW)/ZRADLP5(JL))&
             &    - ZSWFUDG*RYFWCB(JSW)*ZFLWP5(JL)*ZRADLP(JL)&
             &    / ZRADLP5(JL)**2
            ZTOL5 = ZSWFUDG * ZFLWP5(JL)&
             &    * (RYFWCA(JSW)+RYFWCB(JSW)/ZRADLP5(JL))
            ZGL   = _ZERO_
            ZGL5  = RYFWCF(JSW)
            ZOL   = ZTOL*RYFWCE(JSW)*RYFWCD(JSW)*EXP(-RYFWCE(JSW)*ZTOL5)
            ZOL5  = RYFWCC(JSW)-RYFWCD(JSW)*EXP(-RYFWCE(JSW)*ZTOL5)
          ENDIF
        ENDIF

        IF (ZFIWP5(JL)  >=  REPSCW ) THEN
          IF (NICEOPT.LE.1) THEN
!-- SW: Ebert-Curry
            ZTOI  = ZSWFUDG*ZFIWP (JL)&
             &    *(REBCUA(JSW)+REBCUB(JSW)/ZRADIP5(JL))&
             &    -ZSWFUDG*ZFIWP5(JL)*ZRADIP(JL)*REBCUB(JSW)&
             &    /ZRADIP5(JL)**2
            ZTOI5 = ZSWFUDG * ZFIWP5(JL)&
             &    *(REBCUA(JSW)+REBCUB(JSW)/ZRADIP5(JL))
            ZGI   =             REBCUF(JSW)*ZRADIP (JL)
            ZGI5  = REBCUE(JSW)+REBCUF(JSW)*ZRADIP5(JL)
            ZOI  =                 -REBCUD(JSW)*ZRADIP (JL)
! modification to avoid noise in TL
            IF (JSW == 4) THEN
              ZOI5 = _ONE_ - REBCUC(JSW)/10._JPRB-REBCUD(JSW)*ZRADIP5(JL)
            ELSE
              ZOI5 = _ONE_ - REBCUC(JSW)-REBCUD(JSW)*ZRADIP5(JL)
            ENDIF
! end modif

          ELSE IF (NICEOPT.EQ.2) THEN  
!-- SW: Fu-Liou
            Z1RADI  = _HALF_*(-ZRADIP(JL)/ZRADIP5(JL)**2)
            Z1RADI5 = _HALF_/ZRADIP5(JL)
            ZBETAI  = Z1RADI * RFLAA1(JSW)
            ZBETAI5 = RFLAA0(JSW)+Z1RADI5* RFLAA1(JSW)
            ZTOI  = ZSWFUDG * ZFIWP5(JL) * ZBETAI &
             &    + ZSWFUDG * ZBETAI5 * ZFIWP(JL) 
            ZTOI5 = ZSWFUDG * ZFIWP5(JL) * ZBETAI5
            ZOMGI = (RFLBB1(JSW)+_TWO_*RFLBB2(JSW)*ZRADIP5(JL)&
             &    + 3._JPRB*RFLBB3(JSW)*ZRADIP5(JL)**2)*ZRADIP(JL) 
            ZOMGI5= RFLBB0(JSW)+ZRADIP5(JL)*(RFLBB1(JSW)+ZRADIP5(JL)&
             &    *(RFLBB2(JSW)+ZRADIP5(JL)* RFLBB3(JSW) ))
            ZOI   = - ZOMGI
            ZOI5  = _ONE_ - ZOMGI5
            ZOMGP = (RFLCC1(JSW)+_TWO_*RFLCC2(JSW)*ZRADIP5(JL)&
             &    + 3._JPRB*RFLCC3(JSW)*ZRADIP5(JL)**2)*ZRADIP(JL)
            ZOMGP5= RFLCC0(JSW)+ZRADIP5(JL)*(RFLCC1(JSW)+ZRADIP5(JL)&
             &    *(RFLCC2(JSW)+ZRADIP5(JL)* RFLCC3(JSW) ))
            ZFDEL = (RFLDD1(JSW)+_TWO_*RFLDD2(JSW)*ZRADIP5(JL)&
             &    + 3._JPRB*RFLDD3(JSW)*ZRADIP5(JL)**2)*ZRADIP(JL)
            ZFDEL5= RFLDD0(JSW)+ZRADIP5(JL)*(RFLDD1(JSW)+ZRADIP5(JL)&
             &    *(RFLDD2(JSW)+ZRADIP5(JL)* RFLDD3(JSW) ))
            ZGI  = (3._JPRB-ZOMGP5)*ZFDEL/3._JPRB &
             &   + (_ONE_-ZFDEL5)*ZOMGP/3._JPRB
            ZGI5  = ((_ONE_-ZFDEL5)*ZOMGP5 + ZFDEL5*3._JPRB)/3._JPRB
            
!          ELSE IF (NICEOPT.EQ.3) THEN
!-- SW: Fu 1996
!            Z1RADI  = _ONE_*(-ZDESR(JL)/ZDESR5(JL)**2)
!            Z1RADI5 = _ONE_ / ZDESR5(JL)
!            ZBETAI  =             Z1RADI * RFUAA1(JSW)
!            ZBETAI5 = RFUAA0(JSW)+Z1RADI5* RFUAA1(JSW)
!            ZTOI  = ZSWFUDG * ZFIWP (JL) * ZBETAI5 &
!              &   + ZSWFUDG * ZFIWP5(JL) * ZBETAI
!            ZTOI5 = ZSWFUDG * ZFIWP5(JL) * ZBETAI5
!            ZOMGI = ZDESR(JL)*(                    RFUBB1(JSW) &
!              &                + _TWO_ *ZDESR5(JL)*RFUBB2(JSW) &
!              &                +3._JPRB*ZDESR5(JL)*RFUBB3(JSW))   
!            ZOMGI5= RFUBB0(JSW)+ZDESR5(JL)*(RFUBB1(JSW) + ZDESR5(JL) &
!             &    *(RFUBB2(JSW)+ZDESR5(JL)* RFUBB3(JSW) ))            
!            ZOI   =       - ZOMGI
!            ZOI5  = _ONE_ - ZOMGI5
!            ZGI   = ZDESR(JL)*(                    RFUCC1(JSW) &
!              &                + _TWO_ *ZDESR5(JL)*RFUCC2(JSW) &
!              &                +3._JPRB*ZDESR5(JL)*RFUCC3(JSW)) 
!            ZGI5  = RFUCC0(JSW)+ZDESR5(JL)*(RFUCC1(JSW) + ZDESR5(JL) &
!             &    *(RFUCC2(JSW)+ZDESR5(JL)* RFUCC3(JSW) )) 
          ENDIF
        ENDIF

!  - MIX of WATER and ICE CLOUDS
        ZTAUMX = ZTOL  + ZTOI  + ZTOR
        ZTAUMX5= ZTOL5 + ZTOI5 + ZTOR5
        ZOMGMX = ZTOL5*ZOL  + ZTOI5*ZOI  + ZTOR5*ZOR +&
         &ZTOL *ZOL5 + ZTOI *ZOI5 + ZTOR *ZOR5
        ZOMGMX5= ZTOL5*ZOL5 + ZTOI5*ZOI5 + ZTOR5*ZOR5
        ZASYMX = ZTOL5*ZOL5*ZGL   + ZTOI5*ZOI5*ZGI   +&
         &ZTOR5*ZOR5*ZGR   +&
         &ZTOL *ZOL5*ZGL5  + ZTOI *ZOI5*ZGI5  + &
         &ZTOR *ZOR5*ZGR5  +&
         &ZTOL5*ZOL *ZGL5  + ZTOI5*ZOI *ZGI5  + &
         &ZTOR5*ZOR *ZGR5   
        ZASYMX5= ZTOL5*ZOL5*ZGL5 + ZTOI5*ZOI5*ZGI5 + ZTOR5*ZOR5*ZGR5

        ZASYMX = ZASYMX /ZOMGMX5 - ZASYMX5*ZOMGMX/ZOMGMX5**2
        ZASYMX5= ZASYMX5/ZOMGMX5
        ZOMGMX = ZOMGMX /ZTAUMX5 - ZOMGMX5*ZTAUMX/ZTAUMX5**2
        ZOMGMX5= ZOMGMX5/ZTAUMX5

! --- SW FINAL CLOUD OPTICAL PARAMETERS

        ZCLDSW (JL,JK)  = PCLFR (JL,IKL)
        ZCLDSW5(JL,JK)  = PCLFR5(JL,IKL)
        ZTAU (JL,JSW,JK)  = ZTAUMX
        ZTAU5(JL,JSW,JK)  = ZTAUMX5
        ZOMEGA (JL,JSW,JK)= ZOMGMX
        ZOMEGA5(JL,JSW,JK)= ZOMGMX5
        ZCG (JL,JSW,JK)   = ZASYMX
        ZCG5(JL,JSW,JK)   = ZASYMX5
      ENDIF
    ENDDO
  ENDDO

!          2.4    CLOUD LONGWAVE OPTICAL PROPERTIES FOR EC-OPE
!                 --------------------------------------------

!   -------------------------
! --+ LW OPTICAL PARAMETERS +  Water and Ice from Smith and Shi (1992)
!   -------------------------

  IF (LERADN2) THEN
    IF (.NOT.LRRTM .OR. LPHYLIN) THEN
      DO JL = KIDIA,KFDIA
        ZALFICE (JL)=_ZERO_
        ZALFICE5(JL)=_ZERO_
        ZGAMICE (JL)=_ZERO_
        ZGAMICE5(JL)=_ZERO_
        ZBICE (JL)=_ZERO_
        ZBICE5(JL)=_ZERO_
        ZTICE (JL)= ZTAVE (JL,JK)/TSTAND
        ZTICE5(JL)=(ZTAVE5(JL,JK)-TSTAND)/TSTAND
      ENDDO
      
      DO JNU= 1,NSIL
        DO JL = KIDIA,KFDIA
          ZRES (JL)  = ZTICE (JL)*&
           &(   XP(2,JNU)+ZTICE5(JL)*&
           &(_TWO_*XP(3,JNU)+ZTICE5(JL)*&
           &(3._JPRB*XP(4,JNU)+ZTICE5(JL)*&
           &(4._JPRB*XP(5,JNU)+ZTICE5(JL)*(5._JPRB*XP(6,JNU))))))
          ZRES5(JL)  = XP(1,JNU)+ZTICE5(JL)*(XP(2,JNU)+ZTICE5(JL)*&
           &(XP(3,JNU)+ZTICE5(JL)*(XP(4,JNU)+ZTICE5(JL)*&
           &(XP(5,JNU)+ZTICE5(JL)*(XP(6,JNU))))))
          ZBICE (JL) = ZBICE (JL) + ZRES (JL)
          ZBICE5(JL) = ZBICE5(JL) + ZRES5(JL)
          ZGAMICE (JL) = ZGAMICE (JL) + REBCUI(JNU)*ZRES (JL)
          ZGAMICE5(JL) = ZGAMICE5(JL) + REBCUI(JNU)*ZRES5(JL)
          ZALFICE (JL) = ZALFICE (JL) + REBCUJ(JNU)*ZRES (JL)
          ZALFICE5(JL) = ZALFICE5(JL) + REBCUJ(JNU)*ZRES5(JL)
        ENDDO
      ENDDO
      
      DO JL = KIDIA,KFDIA
        ZGAMICE (JL) = ZGAMICE (JL) / ZBICE5(JL) -&
         &ZGAMICE5(JL) * ZBICE (JL) / ZBICE5(JL)**2
        ZGAMICE5(JL) = ZGAMICE5(JL) / ZBICE5(JL)
        ZALFICE (JL) = ZALFICE (JL) / ZBICE5(JL) -&
         &ZALFICE5(JL) * ZBICE (JL) / ZBICE5(JL)**2
        ZALFICE5(JL) = ZALFICE5(JL) / ZBICE5(JL)
                
        IF (ZFLWP5(JL)+ZFIWP5(JL) >=  REPSCW ) THEN
          
          IF (NLIQOPT.EQ.0) THEN
! water cloud emissivity a la Smith-Shi
            ZMULTL =   -0.006_JPRB*ZRADLP (JL)
            ZMULTL5=1.2_JPRB-0.006_JPRB*ZRADLP5(JL)
            ZMSALD = 0.158_JPRB*ZMULTL
            ZMSALD5= 0.158_JPRB*ZMULTL5
            ZMSALU = 0.130_JPRB*ZMULTL
            ZMSALU5= 0.130_JPRB*ZMULTL5
          ELSE
! water cloud emissivity a la Savijarvi (1997)
            ZMSALU = -0.0105_JPRB*ZRADLP(JL)
            ZMSALU5= 0.2441_JPRB-0.0105_JPRB*ZRADLP5(JL)
            ZMSALD = 1.2154_JPRB*ZMSALU
            ZMSALD5= 1.2154_JPRB*ZMSALU5
          ENDIF

          IF (NICEOPT.EQ.0) THEN
! ice cloud emissivity a la Smith & Shi (1992)
            ZMULTI = -0.006_JPRB*ZRADIP(JL)
            ZMULTI5=1.2_JPRB-0.006_JPRB*ZRADIP5(JL)
            ZMSAID = 0.113_JPRB*ZMULTI
            ZMSAID5= 0.113_JPRB*ZMULTI5
            ZMSAIU = 0.093_JPRB*ZMULTI
            ZMSAIU5= 0.093_JPRB*ZMULTI5
          ELSE IF (NICEOPT.EQ.1) THEN
! ice cloud emissivity a la Ebert & Curry (1992)
            ZMSAID = 1.66_JPRB*(ZALFICE (JL)+ZGAMICE (JL)/ZRADIP5(JL))-&
             &1.66_JPRB* ZGAMICE5(JL)*ZRADIP(JL)/ZRADIP5(JL)**2   
            ZMSAID5= 1.66_JPRB*(ZALFICE5(JL)+ZGAMICE5(JL)/ZRADIP5(JL))
            ZMSAIU = ZMSAID
            ZMSAIU5= ZMSAID5
          ELSE IF (NICEOPT.EQ.2 .OR. NICEOPT.EQ.3) THEN
            CALL ABOR1('TL model cannot be used with NICEOPT=2 or 3')
          ENDIF
          
! introduce inhomogeneity factor also in LW
          ZZFLWP = ZFLWP (JL) * ZLWFUDG
          ZZFLWP5= ZFLWP5(JL) * ZLWFUDG
          ZZFIWP = ZFIWP (JL) * ZLWFUDG
          ZZFIWP5= ZFIWP5(JL) * ZLWFUDG
! effective cloudiness accounting for condensed water
          ZCLDLD (JL,JK) = PCLFR (JL,IKL)*(_ONE_-EXP(-ZMSALD5*ZZFLWP5 &
           &-ZMSAID5*ZZFIWP5)) +&
           &PCLFR5(JL,IKL)*(ZMSALD *ZZFLWP5 +&
           &ZMSALD5*ZZFLWP  +&
           &ZMSAID *ZZFIWP5 +&
           &ZMSAID5*ZZFIWP    )*&
           &EXP(-ZMSALD5*ZZFLWP5-ZMSAID5*ZZFIWP5)
          ZCLDLD5(JL,JK) = PCLFR5(JL,IKL)*(_ONE_-EXP(-ZMSALD5*ZZFLWP5 &
           &-ZMSAID5*ZZFIWP5))
          ZCLDLU (JL,JK) = PCLFR (JL,IKL)*(_ONE_-EXP(-ZMSALU5*ZZFLWP5 &
           &-ZMSAIU5*ZZFIWP5))+&
           &PCLFR5(JL,IKL)*(ZMSALU *ZZFLWP5 +&
           &ZMSALU5*ZZFLWP  +&
           &ZMSAIU *ZZFIWP5 +&
           &ZMSAIU5*ZZFIWP    )*&
           &EXP(-ZMSALU5*ZZFLWP5-ZMSAIU5*ZZFIWP5)
          ZCLDLU5(JL,JK) = PCLFR5(JL,IKL)*(_ONE_-EXP(-ZMSALU5*ZZFLWP5 &
           &-ZMSAIU5*ZZFIWP5))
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
          ZTAUCLD(JL,JK,JRTM)  = _ZERO_
          ZTAUCLD5(JL,JK,JRTM) = _ZERO_
          ZMSALD  = _ZERO_
          ZMSALD5 = _ZERO_
          ZMSAID  = _ZERO_
          ZMSAID5 = _ZERO_

          IF (ZFLWP5(JL)+ZFIWP5(JL) >= REPSCW ) THEN

            IF (NLIQOPT.EQ.0) THEN
! water cloud total emissivity a la Smith and Shi (1992)
              ZMULTL  = -0.006_JPRB*ZRADLP(JL)
              ZMULTL5 = 1.2_JPRB-0.006_JPRB*ZRADLP5(JL)
              ZMSALD  = 0.144_JPRB*ZMULTL / 1.66
              ZMSALD5 = 0.144_JPRB*ZMULTL5 / 1.66
            ELSE IF (NLIQOPT.EQ.1) THEN            
! water cloud spectral emissivity a la Savijarvi (1997)
              ZMSALD = (RHSAVI(JRTM,2)+_TWO_*RHSAVI(JRTM,3)&
               &     *ZRADLP5(JL))* ZRADLP(JL)
              ZMSALD5= RHSAVI(JRTM,1) + ZRADLP5(JL)&
               &     *(RHSAVI(JRTM,2) + ZRADLP5(JL)*RHSAVI(JRTM,3))
            ELSE IF (NLIQOPT.EQ.2) THEN
! water cloud spectral emissivity a la Lindner and Li (2000)
              Z1RADL = - ZRADLP(JL)/ZRADLP5(JL)**2
              Z1RADL5 = _ONE_ / ZRADLP5(JL)
              ZMSALD = RLINLI(JRTM,2)*ZRADLP(JL) &
               & + (RLINLI(JRTM,3)+ _TWO_*RLINLI(JRTM,4)*Z1RADL5 &
               & + 3._JPRB*RLINLI(JRTM,5)*Z1RADL5**2)*Z1RADL
              ZMSALD5 = RLINLI(JRTM,1)+ZRADLP5(JL)*RLINLI(JRTM,2)&
               & + Z1RADL5*(RLINLI(JRTM,3) + Z1RADL5*(RLINLI(JRTM,4)&
               & + Z1RADL5* RLINLI(JRTM,5) ))
            END IF

            IF (NICEOPT.EQ.0) THEN
! ice cloud spectral emissivity a la Smith & Shi (1992)
              ZMULTI = -0.006_JPRB*ZRADIP(JL)
              ZMULTI5= 1.2_JPRB-0.006_JPRB*ZRADIP5(JL)
              ZMSAID = 0.103_JPRB*ZMULTI / 1.66_JPRB
              ZMSAID5= 0.103_JPRB*ZMULTI5 / 1.66_JPRB  
            ELSE IF (NICEOPT.EQ.1) THEN
! ice cloud spectral emissivity a la Ebert-Curry (1992)
              ZMSAID  = -REBCUG(JRTM)*ZRADIP(JL)/ZRADIP5(JL)**2
              ZMSAID5 = REBCUH(JRTM)+REBCUG(JRTM)/ZRADIP5(JL)

            ELSE IF (NICEOPT.EQ.2) THEN                         
! ice cloud spectral emissivity a la Fu & Liou (1993)
              ZRATIO  = -0.5*ZRADIP(JL)/ZRADIP5(JL)**2 
              ZRATIO5 = 0.5 / ZRADIP5(JL)
              ZMSAID  = (RFULIO(JRTM,2)+_TWO_*RFULIO(JRTM,3)*ZRATIO5)&
               &      * ZRATIO 
              ZMSAID5 = RFULIO(JRTM,1) + ZRATIO5&
               &*(RFULIO(JRTM,2) + ZRATIO5*RFULIO(JRTM,3))
!          ELSE IF (NICEOPT.EQ.3) THEN
! ice cloud spectral emissivity a la Fu et al (1998)
!            Z1RADI  = - ZDESR(JL)/ZDESR5(JL)**2
!            Z1RADI5 = _ONE_ / ZDESR5(JL)
!            ZMSAID  = (RFUETA(JRTM,2)+_TWO_*RFUETA(JRTM,3)*Z1RADI5)&
!             &      * Z1RADI
!            ZMSAID5 = RFUETA(JRTM,1) + Z1RADI5&
!             &*(RFUETA(JRTM,2) + Z1RADI5*RFUETA(JRTM,3))

            END IF

            ZTAUD  = ZMSALD5*ZFLWP(JL)+ZFLWP5(JL)*ZMSALD&
             &     + ZMSAID5*ZFIWP(JL)+ZFIWP5(JL)*ZMSAID
            ZTAUD5 = ZMSALD5*ZFLWP5(JL)+ZMSAID5*ZFIWP5(JL)

! Diffusivity correction within clouds a la Savijarvi
!            ZDIFFD=MIN(MAX(1.517_JPRB-0.156_JPRB*LOG(ZTAUD) , _ONE_) , _TWO_)

            ZDIFFD=1.66_JPRB
            ZTAUCLD(JL,JK,JRTM)  = ZDIFFD*ZLWFUDG*ZTAUD
            ZTAUCLD5(JL,JK,JRTM) = ZTAUD5*ZDIFFD*ZLWFUDG
          ENDIF

        ENDDO
      ENDDO

    ENDIF
  ENDIF
 
ENDDO

NUAER = NUA
NTRAER = NTRA

!     ------------------------------------------------------------------

!*         2.6    DIFFUSIVITY FACTOR OR SATELLITE VIEWING ANGLE
!                 ---------------------------------------------


DO JL = KIDIA,KFDIA
  ZVIEW (JL) = _ZERO_
  ZVIEW5(JL) = DIFF
ENDDO

!     ------------------------------------------------------------------

!*         3.     CALL LONGWAVE RADIATION CODE
!                 ----------------------------


!*         3.1    FULL LONGWAVE RADIATION COMPUTATIONS
!                 ------------------------------------

! Initialization of output variables from longwave radiation
! computation

ZEMIT5(:)=_ZERO_
ZEMIT (:)=_ZERO_
ZFLUX5(:,:,:)=_ZERO_
ZFLUX (:,:,:)=_ZERO_
ZFLUC5(:,:,:)=_ZERO_
ZFLUC (:,:,:)=_ZERO_

IF (LERADN2) THEN
  CALL LWPTL &
  &( KIDIA , KFDIA  , KLON  , KLEV , KMODE &

  &, PCCO25, ZCLDLD5, ZCLDLU5, PCLFR5 &
  &, PDP5  , ZDT05  , ZEMIR5 , ZEMIW5 &
  &, ZPMB5 , POZON5 , ZTL5 &
  &, PAER5 , ZTAVE5 , ZVIEW5 , PQ5 &
  &, ZEMIT5 , ZFLUX5, ZFLUC5 &

  &, PCCO2 , ZCLDLD , ZCLDLU , PCLFR &
  &, PDP   , ZDT0   , ZEMIR  , ZEMIW &
  &, ZPMB  , POZON  , ZTL &
  &, PAER  , ZTAVE  , ZVIEW  , PQ &
  &, ZEMIT  , ZFLUX , ZFLUC &
  &)
ENDIF

! ******

!     ------------------------------------------------------------------

!*         4.     CALL SHORTWAVE RADIATION CODE
!                 -----------------------------


ZRMUZ=_ZERO_
DO JL = KIDIA,KFDIA
  ZRMUZ = MAX (ZRMUZ, ZMU05(JL))
ENDDO

IF (ZRMUZ > _ZERO_) THEN

  CALL SWTL &
   &( KIDIA  , KFDIA  , KLON  , KTDIA , KLEV  , KAER &

   &, PRII05 , PCCO25 , ZPSOL5 , ZALBD5 , ZALBP5 , PQ5   , PQS5 &
   &, ZMU05  , ZCG5   , ZCLDSW5, PDP5   , ZOMEGA5, ZOZ5  , ZPMB5 &
   &, ZTAU5  , ZTAVE5 , PAER5 &
   &, ZFSDWN5, ZFSUP5  &
   &, ZFCDWN5, ZFCUP5 &
   &, ZFSDNN5, ZFSDNV5, ZFSUPN5, ZFSUPV5 &
   &, ZFCDNN5, ZFCDNV5, ZFCUPN5, ZFCUPV5 &

   &, ZRII0  , PCCO2  , ZPSOL  , ZALBD  , ZALBP  , PQ    , PQS &
   &, ZMU0   , ZCG    , ZCLDSW , PDP    , ZOMEGA , ZOZ   , ZPMB &
   &, ZTAU   , ZTAVE  , PAER &
   &, ZFSDWN , ZFSUP   &
   &, ZFCDWN , ZFCUP &
   &, ZFSDNN , ZFSDNV , ZFSUPN , ZFSUPV &
   &, ZFCDNN , ZFCDNV , ZFCUPN , ZFCUPV      &
   &)

END IF

!     ------------------------------------------------------------------

!*         5.     FILL UP THE MODEL NET LW AND SW RADIATIVE FLUXES
!                 ------------------------------------------------


DO JKL = 1 , KLEV+1
  JK = KLEV+1 + 1 - JKL
  DO JL = KIDIA,KFDIA
    PFLS (JL,JKL) = ZFSDWN (JL,JK) - ZFSUP (JL,JK)
    PFLS5(JL,JKL) = ZFSDWN5(JL,JK) - ZFSUP5(JL,JK)
    PFLT (JL,JKL) = - ZFLUX (JL,1,JK) - ZFLUX (JL,2,JK)
    PFLT5(JL,JKL) = - ZFLUX5(JL,1,JK) - ZFLUX5(JL,2,JK)
    PFCS (JL,JKL) = ZFCDWN (JL,JK) - ZFCUP (JL,JK)
    PFCS5(JL,JKL) = ZFCDWN5(JL,JK) - ZFCUP5(JL,JK)
    PFCT (JL,JKL) = - ZFLUC (JL,1,JK) - ZFLUC (JL,2,JK)
    PFCT5(JL,JKL) = - ZFLUC5(JL,1,JK) - ZFLUC5(JL,2,JK)
  ENDDO
ENDDO

DO JL = KIDIA,KFDIA
  PFRSOD (JL)=ZFSDWN (JL,1)
  PFRSOD5(JL)=ZFSDWN5(JL,1)
ENDDO

!     --------------------------------------------------------------

RETURN
END SUBROUTINE RADLSWTL
