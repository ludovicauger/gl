SUBROUTINE RADLSWAD &
 &(  KIDIA , KFDIA  , KLON  , KTDIA , KLEV   , KMODE, KAER &
  &, PRII05 &
  &, PAER5 , PALBD5 , PALBP5, PAPH5 , PAP5 &
  &, PCCO25, PCLFR5 , PDP5  , PEMIR5, PEMIW5 , POZON5 &
  &, PLSM5 , PMU05 &
  &, PQ5   , PQIWP5 , PQLWP5, PQS5  , PQRAIN5, PRAINT5 &
  &, PTH5  , PT5    , PTS5 &

  &, PFCT5 , PFLT5  , PFCS5 , PFLS5  , PFRSOD5           &

  &, PAER  , PALBD  , PALBP , PAPH  , PAP &
  &, PCCO2 , PCLFR  , PDP   , PEMIR , PEMIW  , POZON &
  &, PQ    , PQIWP  , PQLWP , PQS   , PQRAIN , PRAINT &

  &, PTH   , PT     , PTS &

  &, PFCT  ,  PFLT  , PFCS  , PFLS   , PFRSOD    &
      &)

!**** *RADLSWAD* - INTERFACE TO ECMWF LW AND SW RADIATION SCHEMES
!                  (Adjoint)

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
! PEMIR  : (KLON)            ; SURFACE EMISSIVITY OUTSIDE LW WINDOW
! PEMIW  : (KLON)            ; SURFACE LW WINDOW EMISSIVITY
! PLSM5  : (KLON)            ; LAND-SEA MASK
! PMU05   : (KLON)           ; SOLAR ANGLE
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
!        M. JANISKOVA           *ECMWF*

!        adapted from RADLSW and RADLSWTL 

!        J.-J. MORCRETTE        *ECMWF*
!        J.-F. MAHFOUF          *ECMWF*

!     MODIFICATIONS.
!     --------------

!        ORIGINAL: 99-04-16
!        Modified: 2000-02-28 M.Janiskova - adoption for modifications
!                             for effect.radius, inhomogenity factors
!                             and RRTM-140gp

!-----------------------------------------------------------------------

#include "tsmbkind.h"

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
REAL_B :: PAER5 (KLON,KLEV,6)

REAL_B :: PALBD(KLON,NSW) , PALBP(KLON,NSW)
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
REAL_B :: PAER (KLON,KLEV,6)

!     ==== COMPUTED IN RADLSW ===
REAL_B :: PFCS5(KLON,KLEV+1), PFCT5(KLON,KLEV+1)
REAL_B :: PFLS5(KLON,KLEV+1), PFLT5(KLON,KLEV+1)
REAL_B :: PFRSOD5(KLON)

REAL_B :: PFCS(KLON,KLEV+1) , PFCT(KLON,KLEV+1)
REAL_B :: PFLS(KLON,KLEV+1) , PFLT(KLON,KLEV+1)
REAL_B :: PFRSOD(KLON)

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
  &, ZTAUCLD5(KLON,KLEV,16)  
REAL_B ::&
    &ZCLDLD5(KLON,KLEV)  , ZCLDLU5(KLON,KLEV)&
  &, ZCLDSW5(KLON,KLEV) &
  &, ZDT05(KLON)        &
  &, ZEMIR5(KLON)        , ZEMIW5(KLON)&
  &, ZFLUX5 (KLON,2,KLEV+1)                 , ZFLUC5(KLON,2,KLEV+1)&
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
  &, ZFCDNN5(KLON)       , ZFCDNV5(KLON)&
  &, ZCOOLR5(KLON,KLEV)  , ZCOOLC5(KLON,KLEV)&
  &, ZHEATR5(KLON,KLEV)  , ZHEATC5(KLON,KLEV)
REAL_B ::ZEMIT5(KLON)
!cc           , ZRADRD5(KLON)

!   2.0 Perturbation arrays

REAL_B ::&
    &ZALBD(KLON,NSW)    , ZALBP(KLON,NSW)&
  &, ZCG(KLON,NSW,KLEV) , ZOMEGA(KLON,NSW,KLEV)&
  &, ZTAU (KLON,NSW,KLEV) &
  &, ZTAUCLD(KLON,KLEV,16) 
REAL_B ::&
    &ZCLDLD(KLON,KLEV)  , ZCLDLU(KLON,KLEV)&
  &, ZCLDSW(KLON,KLEV) &
  &, ZDT0(KLON)        &
  &, ZEMIR(KLON)        , ZEMIW(KLON)&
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
  &, ZRADIP(KLON)       , ZRADLP(KLON)      , ZRES(KLON)&
!cc           , ZRADRD(KLON)
  &, ZTICE(KLON)        , ZEMIT(KLON)

!     ==== EXTRA STORAGE FOR TRAJECTORY ===
!*
!          new arrays

REAL_B :: Z1S5(KLON,KLEV)   , Z2S5(KLON,KLEV)   , Z3S5(KLON,KLEV)&
   &, ZPMBM5(KLON,KLEV) , ZLWGKG5(KLON,KLEV), ZIWGKG5(KLON,KLEV)&
   &, ZRWGKG5(KLON,KLEV), ZLWGKG15(KLON,KLEV),ZIWGKG15(KLON,KLEV)&
   &, ZTC5(KLON,KLEV)   , ZTEMPC5(KLON,KLEV), ZRADIP15(KLON,KLEV)&
   &, ZGAMICE15(KLON,KLEV), ZALFICE15(KLON,KLEV)&
   &, ZMULTL5(KLON,KLEV), ZMSALD5(KLON,KLEV), ZMSALU5(KLON,KLEV)&
   &, ZMSAID5(KLON,KLEV), ZMSAIU5(KLON,KLEV), ZZFLWP5(KLON,KLEV)&
   &, ZZFIWP5(KLON,KLEV)
REAL_B :: ZRAINT5(KLON,KLEV), ZDPOG5(KLON,KLEV), ZPODT5(KLON,KLEV)&
   &, ZNUM5(KLON,KLEV), ZRADLP15(KLON,KLEV), Z1RADI5(KLON,KLEV)&
   &, ZMULT5(KLON,KLEV), ZRATIO5(KLON,KLEV) 
REAL_B :: ZTOL5(KLON,NSW,KLEV)   , ZGL5(KLON,NSW,KLEV)&
   &, ZOL5(KLON,NSW,KLEV)    , ZTOI5(KLON,NSW,KLEV)&
   &, ZGI5(KLON,NSW,KLEV)    , ZOI5(KLON,NSW,KLEV)&
   &, ZTOR5(KLON,NSW,KLEV)   , ZGR5(KLON,NSW,KLEV)&
   &, ZOR5(KLON,NSW,KLEV)    , ZTAUMX5(KLON,NSW,KLEV)&
   &, ZOMGMX5(KLON,NSW,KLEV) , ZASYMX5(KLON,NSW,KLEV)&
   &, ZOMGMX15(KLON,NSW,KLEV), ZASYMX15(KLON,NSW,KLEV) 
REAL_B :: ZBETAI5(KLON,NSW,KLEV),  ZOMGP5(KLON,NSW,KLEV)&
   &, ZFDEL5(KLON,NSW,KLEV)
REAL_B :: ZMSALD15(KLON,KLEV,16), ZMSAID15(KLON,KLEV,16)&
   &, ZTAUD5(KLON,KLEV,16)

!          arrays with changed dimensions

REAL_B :: ZFLWP5(KLON,KLEV) , ZFIWP5(KLON,KLEV)&
   &, ZFRWP5(KLON,KLEV)  , ZLWC5(KLON,KLEV)  &
   &, ZIWC5(KLON,KLEV)   , ZRADLP5(KLON,KLEV)&
   &, ZRADIP5(KLON,KLEV) , ZTICE5(KLON,KLEV) &
   &, ZALFICE5(KLON,KLEV), ZGAMICE5(KLON,KLEV)&
   &, ZBICE5(KLON,KLEV)  , ZRES5(KLON,KLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IKL, JK, JKL, JKLP1, JKP1, JL, JNU, JSW, JRTM

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLINTRP, LLRADLW2

!     LOCAL REAL SCALARS
REAL_B :: Z1S, Z2S, Z3S, ZASYMX, ZDIFFD, ZGI, ZGL, ZGR, ZINTER1,&
          &ZINTER2, ZIWGKG, ZLWGKG, ZMSAID, ZMSAIU, &
          &ZMSALD, ZMSALU, ZMTCONV, ZLWFUDG, ZSWFUDG, ZMTFUDG, &
          &ZMULTL, ZOI, ZOL, ZRAINT,&
          &ZOMGMX, ZOR, ZPMBM, ZRII0, ZRMUZ, ZRWGKG, ZTAUD,&
          &ZTAUMX, ZTC, ZTEMPC, ZTOI, ZTOL, ZTOR, ZZFIWP, &
          &ZZFLWP, ZDPOG, ZPODT
REAL_B :: ZALND, ZASEA, ZD, ZDEN, ZNTOT, ZNUM, ZRATIO, ZCOEFF, Z1RADI,&
          &ZBETAI, ZOMGI, ZOMGP, ZFDEL


!     -----------------------------------------------------------------

!*         1.     SET-UP INPUT QUANTITIES FOR RADIATION
!                 -------------------------------------

! longwave radiation not called in TL for the time being
! -----------------
LLRADLW2=.FALSE.
! -----------------

ZRII0 = _ZERO_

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

!     ------------------------------------------------------------------

!                 ----- TRAJECTORY COMPUTATIONS ------

!     ------------------------------------------------------------------

DO JL = KIDIA,KFDIA
  ZFCUP5(JL,KLEV+1) = _ZERO_
  ZFCDWN5(JL,KLEV+1) = REPLOG
  ZFSUP5(JL,KLEV+1) = _ZERO_
  ZFSDWN5(JL,KLEV+1) = REPLOG
  ZFLUX5(JL,1,KLEV+1) = _ZERO_
  ZFLUX5(JL,2,KLEV+1) = _ZERO_
  ZFLUC5(JL,1,KLEV+1) = _ZERO_
  ZFLUC5(JL,2,KLEV+1) = _ZERO_
  ZFSDNN5(JL) = _ZERO_
  ZFSDNV5(JL) = _ZERO_
  ZFCDNN5(JL) = _ZERO_
  ZFCDNV5(JL) = _ZERO_
  ZFSUPN5(JL) = _ZERO_
  ZFSUPV5(JL) = _ZERO_
  ZFCUPN5(JL) = _ZERO_
  ZFCUPV5(JL) = _ZERO_
  ZPSOL5(JL) = PAPH5(JL,KLEV+1)
  ZPMB5(JL,1) = ZPSOL5(JL) / 100._JPRB
  ZDT05(JL) = PTS5(JL) - PTH5(JL,KLEV+1)
ENDDO

!*         1.1    INITIALIZE VARIOUS FIELDS
!                 -------------------------

DO JSW=1,NSW
  DO JL = KIDIA,KFDIA
    ZALBD5(JL,JSW)=PALBD5(JL,JSW)
    ZALBP5(JL,JSW)=PALBP5(JL,JSW)
  ENDDO
ENDDO
DO JL = KIDIA,KFDIA
  ZEMIR5(JL)  =PEMIR5(JL)
  ZEMIW5(JL)  =PEMIW5(JL)
  ZMU05(JL)   =PMU05(JL)
ENDDO

DO JK = 1 , KLEV
  JKP1 = JK + 1
  JKL = KLEV+ 1 - JK
  JKLP1 = JKL + 1
  DO JL = KIDIA,KFDIA
    ZPMB5(JL,JK+1)=PAPH5(JL,JKL)/100._JPRB
    ZOZ5(JL,JK)   = POZON5(JL,JKL) * 46.6968_JPRB / RG
    ZFCUP5(JL,JK) = _ZERO_
    ZFCDWN5(JL,JK) = _ZERO_
    ZFSUP5(JL,JK) = _ZERO_
    ZFSDWN5(JL,JK) = _ZERO_
    ZFLUX5(JL,1,JK) = _ZERO_
    ZFLUX5(JL,2,JK) = _ZERO_
    ZFLUC5(JL,1,JK) = _ZERO_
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
      Z1S5(JL,JK) = PAP5(JL,JK-1)*(PAP5(JL,JK)-PAPH5(JL,JK))
      Z2S5(JL,JK) = PAP5(JL,JK)*(PAPH5(JL,JK)-PAP5(JL,JK-1))
      Z3S5(JL,JK) = PAPH5(JL,JK)*(PAP5(JL,JK)-PAP5(JL,JK-1))
      PTH5(JL,JK)=(PT5(JL,JK-1)*Z1S5(JL,JK)&
       &+PT5(JL,JK)*Z2S5(JL,JK))/Z3S5(JL,JK)
    ENDDO
  ENDDO
  DO JL=KIDIA,KFDIA
    PTH5(JL,1)=PT5(JL,1)-PAP5(JL,1)*(PT5(JL,1)-PTH5(JL,2))&
     &/(PAP5(JL,1)-PAPH5(JL,2))
  ENDDO
  IF (LTEMPDS) THEN
    DO JL=KIDIA,KFDIA
      PTH5(JL,KLEV+1)= PT5(JL,KLEV)&
       &             +(PAPH5(JL,KLEV+1)-PAP5(JL,KLEV))&
       &             *(PT5(JL,KLEV)-PTH5(JL,KLEV))&
       &             /(PAP5(JL,KLEV)-PAPH5(JL,KLEV))
    ENDDO
  ELSE
    DO JL=KIDIA,KFDIA
      PTH5(JL,KLEV+1)= PTS5(JL)
    ENDDO
  ENDIF
ENDIF
DO JK=1,KLEV
  JKL=KLEV+1-JK
  JKLP1=JKL+1
  DO JL=KIDIA,KFDIA
    ZTL5(JL,JK)=PTH5(JL,JKLP1)
    ZTAVE5(JL,JK)=PT5(JL,JKL)
  ENDDO
ENDDO
DO JL=KIDIA,KFDIA
  ZTL5(JL,KLEV+1)= PTH5(JL,1)
  ZPMB5(JL,KLEV+1) = PAPH5(JL,1)/100._JPRB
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
      ZTAU5(JL,JSW,JK)  = _ZERO_
      ZOMEGA5(JL,JSW,JK)= _ONE_
      ZCG5(JL,JSW,JK)   = _ZERO_
    ENDDO
  ENDDO
  DO JL = KIDIA,KFDIA
    ZCLDSW5(JL,JK)  = _ZERO_
    ZCLDLD5(JL,JK)  = _ZERO_
    ZCLDLU5(JL,JK)  = _ZERO_
  ENDDO

!          2.2    CLOUD ICE AND LIQUID CONTENT AND PATH
!                 -------------------------------------

  DO JL = KIDIA,KFDIA
    IF (PCLFR5(JL,IKL) <= REPSC) THEN
      PCLFR5(JL,IKL) = REPSC
    ENDIF
    IF (PCLFR5(JL,IKL) >= _ONE_-REPSC) THEN
      PCLFR5(JL,IKL) = _ONE_-REPSC
    ENDIF

! --- LIQUID WATER CONTENT (g.m-3) AND LIQUID WATER PATH (g.m-2)
    IF (PQLWP5(JL,IKL)*1000._JPRB  >= _ZERO_) THEN
      ZLWGKG15(JL,JK)= PQLWP5(JL,IKL)*1000._JPRB
    ELSE
      ZLWGKG15(JL,JK)= _ZERO_
    ENDIF
    IF (PQIWP5(JL,IKL)*1000._JPRB  >= _ZERO_) THEN
      ZIWGKG15(JL,JK)= PQIWP5(JL,IKL)*1000._JPRB
    ELSE
      ZIWGKG15(JL,JK)= _ZERO_
    ENDIF
    IF (PCLFR5(JL,IKL) > (_TWO_*REPCLC)) THEN
      ZLWGKG5(JL,JK)=ZLWGKG15(JL,JK)/PCLFR5(JL,IKL)
      ZIWGKG5(JL,JK)=ZIWGKG15(JL,JK)/PCLFR5(JL,IKL)
    ELSE
      ZLWGKG5(JL,JK)=_ZERO_
      ZIWGKG5(JL,JK)=_ZERO_
    ENDIF

! --- RAIN LIQUID WATER CONTENT (g.m-3) AND LIQUID WATER PATH (g.m-2)
!      IF (PRAINT5(JL,IKL).GT.(2.*REPCLC)) THEN
!         ZRWGKG5=MAX(PQRAIN5(JL,IKL)*1000., 0.0)
!         ZRAINT5(JL)=PRAINT5(JL,IKL)*3600.*1000.
!- no radiative effect of rain (for the moment)
!         ZRWGKG5=0.
!         ZRAINT5(JL)=0.
! ===========================================================

! Modifications Martin et al.
!      ELSE
    ZRWGKG5(JL,JK)=_ZERO_
    ZRAINT5(JL,JK)=_ZERO_
!      END IF

    ZDPOG5(JL,IKL) = PDP5(JL,IKL)/RG
    ZFLWP5(JL,JK)=ZLWGKG5(JL,JK)*ZDPOG5(JL,IKL)
    ZFIWP5(JL,JK)=ZIWGKG5(JL,JK)*ZDPOG5(JL,IKL)
    ZFRWP5(JL,JK)=ZRWGKG5(JL,JK)*ZDPOG5(JL,IKL)
    ZPODT5(JL,IKL) = PAP5(JL,IKL)/(RD*PT5(JL,IKL))
    ZLWC5(JL,JK)=ZLWGKG5(JL,JK)*ZPODT5(JL,IKL)
    ZIWC5(JL,JK)=ZIWGKG5(JL,JK)*ZPODT5(JL,IKL)

! --- EFFECTIVE RADIUS FOR WATER AND ICE PARTICLES

! very old parametrization as f(pressure)

!    ZRADLP5(JL,JK)=10._JPRB + (100000._JPRB-PAP5(JL,IKL))*3.5_JPRB 

! old simple distinction between land (10) and ocean (13)
! could be based on Martin et al., 1994, JAS

    IF (LRADLP) THEN
      IF (PLSM5(JL) < _HALF_) THEN
        ZASEA=150._JPRB
        ZD=0.33_JPRB
        ZNTOT=-1.15E-03_JPRB*ZASEA*ZASEA+0.963_JPRB*ZASEA+5.30_JPRB
      ELSE
        ZALND=900._JPRB
        ZD=0.43_JPRB
        ZNTOT=-2.10E-04_JPRB*ZALND*ZALND+0.568_JPRB*ZALND-27.9_JPRB
      ENDIF
      ZDEN=4._JPRB*RPI*ZNTOT*(1._JPRB+ZD*ZD)**3

      ZNUM5(JL,JK) = 3._JPRB*ZLWC5(JL,JK) &
       &           *(1._JPRB+3._JPRB*ZD*ZD)**2
      ZRADLP15(JL,JK) = 1000.*(ZNUM5(JL,JK)/ZDEN)**0.333_JPRB
      ZRADLP5 (JL,JK) = ZRADLP15(JL,JK)
      IF (ZRADLP15(JL,JK) < 4._JPRB) THEN
        ZRADLP5 (JL,JK) = 4._JPRB
      ENDIF
      IF (ZRADLP15(JL,JK) > 16._JPRB) THEN
        ZRADLP5 (JL,JK) = 16._JPRB
      ENDIF
    ELSE
      IF (PLSM5(JL) < _HALF_) THEN
        ZRADLP5 (JL,JK) = 13._JPRB
      ELSE
        ZRADLP5 (JL,JK) = 10._JPRB
      ENDIF
    ENDIF

! ===========================================================
! ___________________________________________________________

! rain drop from          : unused as ZRAINT is 0.
!      ZRADRD5(JL)=500._JPRB*ZRAINT5(JL)**0.22_JPRB
!      IF (ZFLWP5(JL).GT.0.) THEN
!         ZRADRD5(JL)=ZRADLP5(JL)+ZRADRD5(JL)
!      END IF   

!- ice particle effective radius =f(T) from Liou and Ou (1994)
    IF (PT5(JL,IKL) < RTICE) THEN
      ZTEMPC5(JL,JK)=PT5(JL,IKL)-RTT
    ELSE
      ZTEMPC5(JL,JK)=RTICE-RTT
    ENDIF

    ZRADIP15(JL,JK)=326.3_JPRB+ZTEMPC5(JL,JK)&
     &*(12.42_JPRB + ZTEMPC5(JL,JK)*(   0.197_JPRB + &
     &ZTEMPC5(JL,JK)*0.0012_JPRB))
    ZRADIP5(JL,JK)=ZRADIP15(JL,JK)
    IF (LRADIP) THEN
      IF (ZRADIP15(JL,JK) < 30._JPRB) THEN
        ZRADIP5(JL,JK)=30._JPRB
       ENDIF
      IF (ZRADIP15(JL,JK) > 60._JPRB) THEN
        ZRADIP5(JL,JK)=60._JPRB
      ENDIF
    ELSE
      IF (ZRADIP15(JL,JK) < 40._JPRB) THEN
        ZRADIP5(JL,JK)=40._JPRB
      ENDIF
    ENDIF 
  ENDDO

!          2.3    CLOUD SHORTWAVE OPTICAL PROPERTIES
!                 ----------------------------------

!   -------------------------
! --+ SW OPTICAL PARAMETERS +  Water clouds after Fouquart (1987)
!   -------------------------  Ice clouds (Ebert, Curry, 1992)

  DO JSW=1,NSW
    DO JL = KIDIA,KFDIA
      ZTOL5(JL,JSW,JK)=_ZERO_
      ZGL5(JL,JSW,JK) =_ZERO_
      ZOL5 (JL,JSW,JK)=_ZERO_
      ZTOI5(JL,JSW,JK)=_ZERO_
      ZGI5(JL,JSW,JK) =_ZERO_
      ZOI5(JL,JSW,JK) =_ZERO_
      ZTOR5(JL,JSW,JK)=_ZERO_
      ZGR5(JL,JSW,JK) =_ZERO_
      ZOR5(JL,JSW,JK) =_ZERO_
      IF (ZFLWP5(JL,JK)+ZFIWP5(JL,JK)+ZFRWP5(JL,JK)  /= _ZERO_) THEN
        IF (ZFLWP5(JL,JK)  /=  _ZERO_) THEN
          IF (LOWASYF) THEN
!-- SW: Slingo, 1989
            ZTOL5(JL,JSW,JK)=ZSWFUDG*ZFLWP5(JL,JK)&
             &       *(RASWCA(JSW)+RASWCB(JSW)/ZRADLP5(JL,JK))
            ZGL5(JL,JSW,JK)=RASWCE(JSW)+RASWCF(JSW)*ZRADLP5(JL,JK)
            ZOL5(JL,JSW,JK)=_ONE_-RASWCC(JSW)-RASWCD(JSW)*ZRADLP5(JL,JK)
          ELSE
!-- SW: Fouquart, 1991
            ZTOL5(JL,JSW,JK)=ZSWFUDG*ZFLWP5(JL,JK)&
             &       *(RYFWCA(JSW)+RYFWCB(JSW)/ZRADLP5(JL,JK))
            ZGL5(JL,JSW,JK)=RYFWCF(JSW)
            ZOL5(JL,JSW,JK)=RYFWCC(JSW)-RYFWCD(JSW)&
             &       *EXP(-RYFWCE(JSW)*ZTOL5(JL,JSW,JK))
          ENDIF
        ENDIF

        IF (ZFIWP5(JL,JK)  /=  _ZERO_) THEN
          IF (LOIFUEC) THEN
!-- SW: Fu-Liou
            Z1RADI5(JL,JK)=_ONE_/ZRADIP5(JL,JK)      
            ZBETAI5(JL,JSW,JK)=RFLAA0(JSW)+Z1RADI5(JL,JK)&
             &                * RFLAA1(JSW)
            ZTOI5(JL,JSW,JK)=ZSWFUDG * ZFIWP5(JL,JK) &
             &                * ZBETAI5(JL,JSW,JK)
            ZOI5(JL,JSW,JK)=_ONE_ &
             &       -(RFLBB0(JSW)+ZRADIP5(JL,JK)&
             &       *(RFLBB1(JSW)+ZRADIP5(JL,JK)&
             &       *(RFLBB2(JSW)+ZRADIP5(JL,JK)* RFLBB3(JSW) )))
            ZOMGP5(JL,JSW,JK)=RFLCC0(JSW)+ZRADIP5(JL,JK)&
             &       *(RFLCC1(JSW)+ZRADIP5(JL,JK)&
             &       *(RFLCC2(JSW)+ZRADIP5(JL,JK)* RFLCC3(JSW) ))
            ZFDEL5(JL,JSW,JK)=RFLDD0(JSW)+ZRADIP5(JL,JK)&
             &       *(RFLDD1(JSW)+ZRADIP5(JL,JK)&
             &       *(RFLDD2(JSW)+ZRADIP5(JL,JK)* RFLDD3(JSW) ))
            ZGI5(JL,JSW,JK)=((_ONE_-ZFDEL5(JL,JSW,JK))&
             &       *ZOMGP5(JL,JSW,JK) + ZFDEL5(JL,JSW,JK)&
             &       *3._JPRB)/3._JPRB
          ELSE
!-- SW: Ebert-Curry
            ZTOI5(JL,JSW,JK)=ZSWFUDG *ZFIWP5(JL,JK)&
             &      *(REBCUA(JSW)+REBCUB(JSW)/ZRADIP5(JL,JK))
            ZGI5(JL,JSW,JK)=REBCUE(JSW)+REBCUF(JSW)*ZRADIP5(JL,JK)
            ZOI5(JL,JSW,JK)=_ONE_ - REBCUC(JSW)-REBCUD(JSW)&
             &             *ZRADIP5(JL,JK)
          ENDIF
        ENDIF

!  - MIX of WATER and ICE CLOUDS
        ZTAUMX5(JL,JSW,JK)=ZTOL5(JL,JSW,JK)+ZTOI5(JL,JSW,JK)+ZTOR5(JL,JSW,JK)
        ZOMGMX15(JL,JSW,JK)=ZTOL5(JL,JSW,JK)*ZOL5(JL,JSW,JK)&
         &+ ZTOI5(JL,JSW,JK)*ZOI5(JL,JSW,JK) &
         &+ ZTOR5(JL,JSW,JK)*ZOR5(JL,JSW,JK)
        ZASYMX15(JL,JSW,JK)=ZTOL5(JL,JSW,JK)*ZOL5(JL,JSW,JK)&
         &*ZGL5(JL,JSW,JK) &
         &+ ZTOI5(JL,JSW,JK)*ZOI5(JL,JSW,JK)*ZGI5(JL,JSW,JK) &
         &+ ZTOR5(JL,JSW,JK)*ZOR5(JL,JSW,JK)*ZGR5(JL,JSW,JK)

        ZASYMX5(JL,JSW,JK)= ZASYMX15(JL,JSW,JK)/ZOMGMX15(JL,JSW,JK)
        ZOMGMX5(JL,JSW,JK)= ZOMGMX15(JL,JSW,JK)/ZTAUMX5(JL,JSW,JK)

! --- SW FINAL CLOUD OPTICAL PARAMETERS

        ZCLDSW5(JL,JK)  = PCLFR5(JL,IKL)
        ZTAU5(JL,JSW,JK)  = ZTAUMX5(JL,JSW,JK)
        ZOMEGA5(JL,JSW,JK)= ZOMGMX5(JL,JSW,JK)
        ZCG5(JL,JSW,JK)   = ZASYMX5(JL,JSW,JK)
      ENDIF
    ENDDO
  ENDDO

!          2.4    CLOUD LONGWAVE OPTICAL PROPERTIES FOR EC-OPE
!                 --------------------------------------------

!   -------------------------
! --+ LW OPTICAL PARAMETERS +  Water and Ice from Smith and Shi (1992)
!   -------------------------

  IF (.NOT.LLRADLW2) THEN
    IF (.NOT.LRRTM) THEN
      DO JL = KIDIA,KFDIA
        ZALFICE15(JL,JK)=_ZERO_
        ZGAMICE15(JL,JK)=_ZERO_
        ZBICE5(JL,JK)=_ZERO_
        ZTICE5(JL,JK)=(ZTAVE5(JL,JK)-TSTAND)/TSTAND
      ENDDO
      DO JNU= 1,NSIL
        DO JL = KIDIA,KFDIA
          ZRES5(JL,JK)=XP(1,JNU)&
           &+ZTICE5(JL,JK)*(XP(2,JNU)+ZTICE5(JL,JK)&
           &*(XP(3,JNU)+ZTICE5(JL,JK)*(XP(4,JNU)+ZTICE5(JL,JK)&
           &*(XP(5,JNU)+ZTICE5(JL,JK)*(XP(6,JNU))))))
          ZBICE5(JL,JK) = ZBICE5(JL,JK)+ZRES5(JL,JK)
          ZGAMICE15(JL,JK) = ZGAMICE15(JL,JK) + REBCUI(JNU)&
           &*ZRES5(JL,JK)
          ZALFICE15(JL,JK) = ZALFICE15(JL,JK) + REBCUJ(JNU)&
           &*ZRES5(JL,JK)
        ENDDO
      ENDDO
      DO JL = KIDIA,KFDIA
        ZGAMICE5(JL,JK) = ZGAMICE15(JL,JK) / ZBICE5(JL,JK)
        ZALFICE5(JL,JK) = ZALFICE15(JL,JK) / ZBICE5(JL,JK)

        IF (ZFLWP5(JL,JK)+ZFIWP5(JL,JK) /= _ZERO_) THEN
! water cloud emissivity a la Smith-Shi
          ZMULTL5(JL,JK)=1.2_JPRB-0.006_JPRB*ZRADLP5(JL,JK)
          ZMSALD5(JL,JK)= 0.158_JPRB*ZMULTL5(JL,JK)
          ZMSALU5(JL,JK)= 0.130_JPRB*ZMULTL5(JL,JK)
! ice cloud emissivity a la Ebert-Curry
          ZMSAID5(JL,JK)= 1.66_JPRB*(ZALFICE5(JL,JK)&
           &+ZGAMICE5(JL,JK)/ZRADIP5(JL,JK))
          ZMSAIU5(JL,JK)= ZMSAID5(JL,JK)
! introduce inhomogeneity factor also in LW
          ZZFLWP5(JL,JK)= ZFLWP5(JL,JK)
          ZZFIWP5(JL,JK)= ZFIWP5(JL,JK)
! effective cloudiness accounting for condensed water
          ZCLDLD5(JL,JK) = PCLFR5(JL,IKL)&
           &*(_ONE_-EXP(-ZMSALD5(JL,JK)*ZZFLWP5(JL,JK)&
           &-ZMSAID5(JL,JK)*ZZFIWP5(JL,JK)))
          ZCLDLU5(JL,JK) = PCLFR5(JL,IKL)&
           &*(_ONE_-EXP(-ZMSALU5(JL,JK)*ZZFLWP5(JL,JK)&
           &-ZMSAIU5(JL,JK)*ZZFIWP5(JL,JK)))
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
          ZTAUCLD5(JL,JK,JRTM) = _ZERO_
          ZMSALD15(JL,JK,JRTM) = _ZERO_
          ZMSAID15(JL,JK,JRTM) = _ZERO_

          IF (ZFLWP5(JL,JK)+ZFIWP5(JL,JK) /= _ZERO_) THEN
            IF (LOWHSSS) THEN
! water cloud spectral emissivity a la Savijarvi (1997)
              ZMSALD15(JL,JK,JRTM)= RHSAVI(JRTM,1)+ZRADLP5(JL,JK)&
               &     *(RHSAVI(JRTM,2)+ZRADLP5(JL,JK)*RHSAVI(JRTM,3))
            ELSE

! water cloud total emissivity a la Smith and Shi (1992)
              ZMULTL5(JL,JK) = 1.2_JPRB-0.006_JPRB*ZRADLP5(JL,JK)
              ZMSALD15(JL,JK,JRTM) = 0.158_JPRB*ZMULTL5(JL,JK)/1.66
            END IF

            IF (LOIFUEC) THEN
! ice cloud spectral emissivity a la Fu & Liou (1993)
              ZRATIO5(JL,JK) = 0.5 / ZRADIP5(JL,JK)
              ZMSAID15(JL,JK,JRTM) = RFULIO(JRTM,1)+ZRATIO5(JL,JK)&
               &    *(RFULIO(JRTM,2)+ZRATIO5(JL,JK)*RFULIO(JRTM,3))
            ELSE

! ice cloud spectral emissivity a la Ebert-Curry (1992)
              ZMSAID15(JL,JK,JRTM) = REBCUH(JRTM)+REBCUG(JRTM)&
               &                  /ZRADIP5(JL,JK)
            END IF

            ZTAUD5(JL,JK,JRTM) = ZMSALD15(JL,JK,JRTM)*ZFLWP5(JL,JK)&
             &    +ZMSAID15(JL,JK,JRTM)*ZFIWP5(JL,JK)

! Diffusivity correction within clouds a la Savijarvi
!            ZDIFFD=MIN(MAX(1.517_JPRB-0.156_JPRB*LOG(ZTAUD),_ONE_),_TWO_)

            ZDIFFD=1.66_JPRB
            ZTAUCLD5(JL,JK,JRTM) = ZTAUD5(JL,JK,JRTM)*ZDIFFD*ZLWFUDG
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
  ZVIEW5(JL) = DIFF
ENDDO

!     ------------------------------------------------------------------

!*         3.     CALL LONGWAVE RADIATION CODE
!                 ----------------------------


!*         3.1    FULL LONGWAVE RADIATION COMPUTATIONS
!                 ------------------------------------

! Initialization of output variables from longwave radiation
! computation

ZCOOLR5(:,:)=_ZERO_
ZCOOLC5(:,:)=_ZERO_
ZEMIT5(:)=_ZERO_
ZFLUX5(:,:,:)=_ZERO_
ZFLUC5(:,:,:)=_ZERO_

!     ------------------------------------------------------------------

!*         4.     CALL SHORTWAVE RADIATION CODE
!                 -----------------------------

!IF (ZRMUZ.GT.0.) THEN
!  CALL SW 
!END IF

! Comments: since intermediatte trajectory outputs from SW and LW 
! are not needed at the level of this routine, they are only 
! computed afterwards from SWAD and LW_PAD to be used in RADINAAD
! See computation:
! 5.     FILL UP THE MODEL NET LW AND SW RADIATIVE FLUXES
! at the end of this routine


!     ------------------------------------------------------------------

!                 ----- ADJOINT COMPUTATION ------

!     ------------------------------------------------------------------

!*                        INITIALIZATIONS
!                         ---------------

!     arrays with the dimensions (KLON,KLEV+1)

ZPMB(:,:)=_ZERO_
ZFCUP(:,:)=_ZERO_
ZFCDWN(:,:)=_ZERO_
ZFSUP(:,:)=_ZERO_
ZFSDWN(:,:)=_ZERO_
ZTL(:,:)=_ZERO_

!     arrays with the dimensions (KLON,2,KLEV+1)

ZFLUX(:,:,:)=_ZERO_
ZFLUC(:,:,:)=_ZERO_

!     arrays with the dimensions (KLON,NSW,KLEV)

ZTAU(:,:,:)=_ZERO_
ZOMEGA(:,:,:)=_ZERO_
ZCG(:,:,:)=_ZERO_
 
!     arrays with the dimensions (KLON,KLEV,16)

ZTAUCLD(:,:,:)=_ZERO_

!     arrays with the dimensions (KLON,KLEV)

ZOZ(:,:)=_ZERO_
ZTAVE(:,:)=_ZERO_
ZCLDSW(:,:)=_ZERO_
ZCLDLD(:,:)=_ZERO_
ZCLDLU(:,:)=_ZERO_
ZCOOLR(:,:)=_ZERO_
ZCOOLC(:,:)=_ZERO_
ZHEATR(:,:)=_ZERO_
ZHEATC(:,:)=_ZERO_
ZOZN(:,:)=_ZERO_

!     arrays with the dimensions (KLON,NSW)

ZALBD(:,:)=_ZERO_
ZALBP(:,:)=_ZERO_

!     arrays with the dimension (KLON)

ZFSDNN(:)=_ZERO_
ZFSDNV(:)=_ZERO_
ZFCDNN(:)=_ZERO_
ZFCDNV(:)=_ZERO_
ZFSUPN(:)=_ZERO_
ZFSUPV(:)=_ZERO_
ZFCUPN(:)=_ZERO_
ZFCUPV(:)=_ZERO_
ZPSOL(:)=_ZERO_
ZDT0(:)=_ZERO_
ZEMIR(:)=_ZERO_
ZEMIW(:)=_ZERO_
ZMU0(:)=_ZERO_
ZFLWP(:)=_ZERO_
ZFIWP(:)=_ZERO_
ZFRWP(:)=_ZERO_
ZLWC(:)=_ZERO_
ZIWC(:)=_ZERO_
ZRADLP(:)=_ZERO_
ZRADIP(:)=_ZERO_
ZALFICE(:)=_ZERO_
ZGAMICE(:)=_ZERO_
ZBICE(:)=_ZERO_
ZTICE(:)=_ZERO_
ZRES(:)=_ZERO_
ZVIEW(:)=_ZERO_
ZEMIT(:)=_ZERO_

!     ------------------------------------------------------------

!     ------------------------------------------------------------------

!*         5.     FILL UP THE MODEL NET LW AND SW RADIATIVE FLUXES
!                 ------------------------------------------------

DO JL = KIDIA,KFDIA
  ZFSDWN(JL,1)=ZFSDWN(JL,1)+PFRSOD(JL)
  PFRSOD(JL)=_ZERO_
ENDDO

DO JKL = KLEV+1,1,-1
  JK = KLEV+1 + 1 - JKL
  DO JL = KIDIA,KFDIA
    ZFLUC (JL,1,JK)=ZFLUC (JL,1,JK)-PFCT (JL,JKL)
    ZFLUC (JL,2,JK)=ZFLUC (JL,2,JK)-PFCT (JL,JKL)
    PFCT (JL,JKL)=_ZERO_

    ZFCDWN (JL,JK)=ZFCDWN (JL,JK)+PFCS (JL,JKL)
    ZFCUP (JL,JK)=ZFCUP (JL,JK)-PFCS (JL,JKL)
    PFCS (JL,JKL)=_ZERO_

    ZFLUX (JL,1,JK)=ZFLUX (JL,1,JK)-PFLT (JL,JKL)
    ZFLUX (JL,2,JK)=ZFLUX (JL,2,JK)-PFLT (JL,JKL)
    PFLT (JL,JKL)=_ZERO_

    ZFSDWN (JL,JK)=ZFSDWN (JL,JK)+PFLS (JL,JKL)
    ZFSUP (JL,JK)=ZFSUP (JL,JK)-PFLS (JL,JKL)
    PFLS (JL,JKL)=_ZERO_
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*         4.     CALL SHORTWAVE RADIATION CODE
!                 -----------------------------

ZRMUZ=_ZERO_
DO JL = KIDIA,KFDIA
  ZRMUZ = MAX (ZRMUZ, ZMU05(JL))
ENDDO

IF (ZRMUZ > _ZERO_) THEN

  CALL SWAD &
   &( KIDIA  , KFDIA  , KLON  , KTDIA , KLEV  , KAER &

   &, PRII05 , PCCO25 , ZPSOL5 , ZALBD5 , ZALBP5 , PQ5   , PQS5 &
   &, ZMU05  , ZCG5   , ZCLDSW5, PDP5   , ZOMEGA5, ZOZ5  , ZPMB5 &
   &, ZTAU5  , ZTAVE5 , PAER5 &
   &, ZHEATR5, ZFSDWN5, ZFSUP5  &
   &, ZHEATC5, ZFCDWN5, ZFCUP5 &
   &, ZFSDNN5, ZFSDNV5, ZFSUPN5, ZFSUPV5 &
   &, ZFCDNN5, ZFCDNV5, ZFCUPN5, ZFCUPV5 &

   &, ZRII0  , PCCO2  , ZPSOL  , ZALBD  , ZALBP  , PQ    , PQS &
   &, ZMU0   , ZCG    , ZCLDSW , PDP    , ZOMEGA , ZOZ   , ZPMB &
   &, ZTAU   , ZTAVE  , PAER &
   &, ZHEATR , ZFSDWN , ZFSUP   &
   &, ZHEATC , ZFCDWN , ZFCUP &
   &, ZFSDNN , ZFSDNV , ZFSUPN , ZFSUPV &
   &, ZFCDNN , ZFCDNV , ZFCUPN , ZFCUPV      &
   &)     
ENDIF

!     ------------------------------------------------------------------

!*         3.     CALL LONGWAVE RADIATION CODE
!                 ----------------------------


!*         3.1    FULL LONGWAVE RADIATION COMPUTATIONS
!                 ------------------------------------

!     Set-up all outputs from longwave radiaton to zero
!     in order to initialize them since LW is not called
!     for the time being

ZEMIT (:)=_ZERO_
ZFLUX (:,:,:)=_ZERO_
ZFLUC (:,:,:)=_ZERO_

!     CALL LW
!    &  ( KIDIA , KFDIA  , KLON  , KLEV , KMODE
!    &  , PCCO25, ZCLDLD5, ZCLDLU5
!    &  , PDP5  , ZDT05  , ZEMIR5 , ZEMIW5
!    &  , ZPMB5 , POZON5 , ZTL5 
!    &  , PAER5 , ZTAVE5 , ZVIEW5 , PQ5
!    &  , ZCOOLR5, ZCOOLC5, ZEMIT5 , ZFLUX5, ZFLUC5
!    &  )

!     ------------------------------------------------------------------

!*         2.6    DIFFUSIVITY FACTOR OR SATELLITE VIEWING ANGLE
!                 ---------------------------------------------

DO JL = KIDIA,KFDIA
  ZVIEW (JL) = _ZERO_
ENDDO

!***

!     ------------------------------------------------------------------

!*         2.     CLOUD AND AEROSOL PARAMETERS
!                 ----------------------------

DO JK = KLEV, 1, -1
  IKL = KLEV + 1 - JK

!          2.4    CLOUD LONGWAVE OPTICAL PROPERTIES FOR EC-OPE 
!                 --------------------------------------------

!   -------------------------
! --+ LW OPTICAL PARAMETERS +  Water and Ice from Smith and Shi (1992)
!   -------------------------

  IF (.NOT.LLRADLW2) THEN
    IF (.NOT.LRRTM) THEN
      DO JL = KIDIA,KFDIA
        ZMSALU=_ZERO_
        ZZFLWP=_ZERO_
        ZMSAIU=_ZERO_
        ZZFIWP=_ZERO_
        ZMSALD=_ZERO_
        ZMSAID=_ZERO_
        ZMULTL=_ZERO_

        IF (ZFLWP5(JL,JK)+ZFIWP5(JL,JK) /= _ZERO_) THEN

! effective cloudiness accounting for condensed water 

          ZINTER1=EXP(-ZMSALU5(JL,JK)*ZZFLWP5(JL,JK)&
           &-ZMSAIU5(JL,JK)*ZZFIWP5(JL,JK))
          PCLFR (JL,IKL)=PCLFR (JL,IKL)+ZCLDLU (JL,JK)*(_ONE_-ZINTER1)
          ZMSALU=ZMSALU+ZCLDLU (JL,JK)*PCLFR5(JL,IKL)*ZZFLWP5(JL,JK)&
           &    *ZINTER1
          ZZFLWP=ZZFLWP+ZCLDLU (JL,JK)*PCLFR5(JL,IKL)*ZMSALU5(JL,JK)&
           &    *ZINTER1
          ZMSAIU=ZMSAIU+ZCLDLU (JL,JK)*PCLFR5(JL,IKL)*ZZFIWP5(JL,JK)&
           &    *ZINTER1
          ZZFIWP=ZZFIWP+ZCLDLU (JL,JK)*PCLFR5(JL,IKL)*ZMSAIU5(JL,JK)&
           &    *ZINTER1
          ZCLDLU (JL,JK)=_ZERO_

          ZINTER2=EXP(-ZMSALD5(JL,JK)*ZZFLWP5(JL,JK)&
           &     -ZMSAID5(JL,JK)*ZZFIWP5(JL,JK))
          PCLFR (JL,IKL)=PCLFR (JL,IKL)+ZCLDLD (JL,JK)*(_ONE_-ZINTER2)
          ZMSALD=ZMSALD+ZCLDLD (JL,JK)*PCLFR5(JL,IKL)*ZZFLWP5(JL,JK)&
           &    *ZINTER2
          ZZFLWP=ZZFLWP+ZCLDLD (JL,JK)*PCLFR5(JL,IKL)*ZMSALD5(JL,JK)&
           &    *ZINTER2
          ZMSAID=ZMSAID+ZCLDLD (JL,JK)*PCLFR5(JL,IKL)*ZZFIWP5(JL,JK)&
           &    *ZINTER2
          ZZFIWP=ZZFIWP+ZCLDLD (JL,JK)*PCLFR5(JL,IKL)*ZMSAID5(JL,JK)&
           &    *ZINTER2
          ZCLDLD (JL,JK)=_ZERO_

! introduce inhomogeneity factor also in LW

          ZFIWP (JL)=ZFIWP (JL)+ZZFIWP
          ZFLWP (JL)=ZFLWP (JL)+ZZFLWP

! ice cloud emissivity a la Ebert-Curry
          ZMSAID=ZMSAID+ZMSAIU

          ZALFICE (JL)=ZALFICE (JL)+1.66_JPRB*ZMSAID
          ZGAMICE (JL)=ZGAMICE (JL)+1.66_JPRB*ZMSAID/ZRADIP5(JL,JK)
          ZRADIP(JL)=ZRADIP(JL)-1.66_JPRB*ZMSAID*ZGAMICE5(JL,JK)&
           &/ZRADIP5(JL,JK)**2

! water cloud emissivity a la Smith-Shi

          ZMULTL=ZMULTL+0.130_JPRB*ZMSALU
          ZMULTL=ZMULTL+0.158_JPRB*ZMSALD
          ZRADLP (JL)=ZRADLP (JL)-0.006_JPRB*ZMULTL
        ENDIF

        ZBICE (JL)=ZBICE (JL)-ZALFICE (JL)*ZALFICE15(JL,JK)&
         &        /ZBICE5(JL,JK)**2
        ZALFICE (JL)=ZALFICE (JL)/ZBICE5(JL,JK)

        ZBICE (JL)=ZBICE (JL)-ZGAMICE (JL)*ZGAMICE15(JL,JK)&
         &        /ZBICE5(JL,JK)**2
        ZGAMICE (JL)=ZGAMICE (JL)/ZBICE5(JL,JK)
      ENDDO

      DO JNU=NSIL,1,-1
        DO JL = KIDIA,KFDIA
          ZRES (JL)=ZRES (JL)+REBCUJ(JNU)*ZALFICE (JL)
          ZRES (JL)=ZRES (JL)+REBCUI(JNU)*ZGAMICE (JL)
          ZRES (JL)=ZRES (JL)+ZBICE (JL)

          ZTICE (JL)=ZTICE (JL)+ZRES (JL)&
           &*(XP(2,JNU)+ZTICE5(JL,JK)*(_TWO_*XP(3,JNU)+ZTICE5(JL,JK)&
           &*(3._JPRB*XP(4,JNU)+ZTICE5(JL,JK)&
           &*(4._JPRB*XP(5,JNU)+ZTICE5(JL,JK)*(5._JPRB*XP(6,JNU))))))
          ZRES (JL)=_ZERO_
        ENDDO
      ENDDO

      DO JL = KIDIA,KFDIA
        ZTAVE (JL,JK)=ZTAVE (JL,JK)+ZTICE (JL)/TSTAND
        ZTICE (JL)=_ZERO_

        ZBICE (JL)=_ZERO_
        ZGAMICE (JL)=_ZERO_
        ZALFICE (JL)=_ZERO_
      ENDDO

    ELSE

!          2.5    CLOUD LONGWAVE OPTICAL PROPERTIES FOR RRTM
!                 ------------------------------------------

!   -------------------------
! --+ LW OPTICAL PARAMETERS +  Water (and Ice) from Savijarvi (1998)
!   -------------------------  Ice clouds (Ebert, Curry, 1992)

      DO JRTM=1,16
        DO JL = KIDIA,KFDIA
          ZRATIO=_ZERO_
          ZTAUD =_ZERO_
          ZMSALD=_ZERO_
          ZMSAID=_ZERO_
          ZMULTL=_ZERO_

          IF (ZFLWP5(JL,JK)+ZFIWP5(JL,JK) /= _ZERO_) THEN

! Diffusivity correction within clouds a la Savijarvi
!            ZDIFFD=MIN(MAX(1.517_JPRB-0.156_JPRB*LOG(ZTAUD),_ONE_),_TWO_)

            ZDIFFD=1.66_JPRB
            ZTAUD=ZTAUD+ZDIFFD*ZLWFUDG*ZTAUCLD(JL,JK,JRTM)
            ZTAUCLD(JL,JK,JRTM)=_ZERO_
  
            ZFLWP(JL)=ZFLWP(JL)+ZMSALD15(JL,JK,JRTM)*ZTAUD
            ZMSALD   =ZMSALD+ZFLWP5(JL,JK)*ZTAUD
            ZFIWP(JL)=ZFIWP(JL)+ZMSAID15(JL,JK,JRTM)*ZTAUD
            ZMSAID   =ZMSAID+ZFIWP5(JL,JK)*ZTAUD

            IF (LOIFUEC) THEN
! ice cloud spectral emissivity a la Fu & Liou (1993)
              ZRATIO=ZRATIO+(RFULIO(JRTM,2)+_TWO_*RFULIO(JRTM,3)&
                    &*ZRATIO5(JK,JL))*ZMSAID
              ZRADIP(JL)=ZRADIP(JL)-0.5*ZRATIO/ZRADIP5(JL,JK)**2
            ELSE

! ice cloud spectral emissivity a la Ebert-Curry (1992)
              ZRADIP(JL)=ZRADIP(JL)-REBCUG(JRTM)*ZMSAID&
               &        /ZRADIP5(JL,JK)**2
            ENDIF

            IF (LOWHSSS) THEN
! water cloud spectral emissivity a la Savijarvi (1997)
              ZRADLP(JL)=ZRADLP(JL)+(RHSAVI(JRTM,2)&
               &        +_TWO_*RHSAVI(JRTM,3)&
               &        *ZRADLP5(JL,JK))*ZMSALD
            ELSE

! water cloud total emissivity a la Smith and Shi (1992)
              ZMULTL=ZMULTL+0.158_JPRB*ZMSALD/1.66
              ZRADLP(JL)=ZRADLP(JL)-0.006_JPRB*ZMULTL
            ENDIF
          ENDIF

          ZMSAID  = _ZERO_
          ZMSALD  = _ZERO_
          ZTAUCLD(JL,JK,JRTM)  = _ZERO_
        ENDDO
      ENDDO

    ENDIF
  ENDIF

!          2.3    CLOUD SHORTWAVE OPTICAL PROPERTIES
!                 ----------------------------------

!   -------------------------
! --+ SW OPTICAL PARAMETERS +  Water clouds after Fouquart (1987)
!   -------------------------  Ice clouds (Ebert, Curry, 1992)

  DO JSW=NSW,1,-1
    DO JL = KIDIA,KFDIA

      ZASYMX=_ZERO_
      ZOMGMX=_ZERO_
      ZTAUMX=_ZERO_
      ZGL=_ZERO_
      ZGI=_ZERO_
      ZGR=_ZERO_
      ZTOL=_ZERO_
      ZTOI=_ZERO_
      ZTOR=_ZERO_
      ZOL=_ZERO_
      ZOI=_ZERO_
      ZOR=_ZERO_
      Z1RADI=_ZERO_
      ZBETAI=_ZERO_
      ZOMGI=_ZERO_
      ZOMGP=_ZERO_
      ZFDEL=_ZERO_

      IF (ZFLWP5(JL,JK)+ZFIWP5(JL,JK)+ZFRWP5(JL,JK) /= _ZERO_) THEN

! --- SW FINAL CLOUD OPTICAL PARAMETERS

        ZASYMX=ZASYMX+ZCG (JL,JSW,JK)
        ZCG (JL,JSW,JK)=_ZERO_

        ZOMGMX=ZOMGMX+ZOMEGA (JL,JSW,JK)
        ZOMEGA (JL,JSW,JK)=_ZERO_

        ZTAUMX=ZTAUMX+ZTAU (JL,JSW,JK)
        ZTAU (JL,JSW,JK)=_ZERO_

        PCLFR (JL,IKL)=PCLFR (JL,IKL)+ZCLDSW (JL,JK)
        ZCLDSW (JL,JK)=_ZERO_

!  - MIX of WATER and ICE CLOUDS

        ZTAUMX=ZTAUMX-ZOMGMX*ZOMGMX15(JL,JSW,JK)/ZTAUMX5(JL,JSW,JK)**2
        ZOMGMX=ZOMGMX/ZTAUMX5(JL,JSW,JK)

        ZOMGMX=ZOMGMX-ZASYMX*ZASYMX15(JL,JSW,JK)&
         &/ZOMGMX15(JL,JSW,JK)**2
        ZASYMX=ZASYMX/ZOMGMX15(JL,JSW,JK)

        ZGL=ZGL+ZTOL5(JL,JSW,JK)*ZOL5(JL,JSW,JK)*ZASYMX
        ZGI=ZGI+ZTOI5(JL,JSW,JK)*ZOI5(JL,JSW,JK)*ZASYMX
        ZGR=ZGR+ZTOR5(JL,JSW,JK)*ZOR5(JL,JSW,JK)*ZASYMX
        ZTOL=ZTOL+ZOL5(JL,JSW,JK)*ZGL5(JL,JSW,JK)*ZASYMX
        ZTOI=ZTOI+ZOI5(JL,JSW,JK)*ZGI5(JL,JSW,JK)*ZASYMX
        ZTOR=ZTOR+ZOR5(JL,JSW,JK)*ZGR5(JL,JSW,JK)*ZASYMX
        ZOL=ZOL+ZTOL5(JL,JSW,JK)*ZGL5(JL,JSW,JK)*ZASYMX
        ZOI=ZOI+ZTOI5(JL,JSW,JK)*ZGI5(JL,JSW,JK)*ZASYMX
        ZOR=ZOR+ZTOR5(JL,JSW,JK)*ZGR5(JL,JSW,JK)*ZASYMX

        ZOL=ZOL+ZTOL5(JL,JSW,JK)*ZOMGMX
        ZOI=ZOI+ZTOI5(JL,JSW,JK)*ZOMGMX
        ZOR=ZOR+ZTOR5(JL,JSW,JK)*ZOMGMX
        ZTOL=ZTOL+ZOL5(JL,JSW,JK)*ZOMGMX
        ZTOI=ZTOI+ZOI5(JL,JSW,JK)*ZOMGMX
        ZTOR=ZTOR+ZOR5(JL,JSW,JK)*ZOMGMX

        ZTOL=ZTOL+ZTAUMX
        ZTOI=ZTOI+ZTAUMX
        ZTOR=ZTOR+ZTAUMX

        IF (ZFIWP5(JL,JK)  /=  _ZERO_) THEN
          IF (LOIFUEC) THEN
!-- SW: Fu-Liou
            ZFDEL=ZFDEL+(3._JPRB-ZOMGP5(JL,JSW,JK))*ZGI/3._JPRB
            ZOMGP=ZOMGP+(_ONE_-ZFDEL5(JL,JSW,JK))*ZGI/3._JPRB

            ZRADIP(JL)=ZRADIP(JL)+(RFLDD1(JSW)+_TWO_*RFLDD2(JSW)&
             &        *ZRADIP5(JL,JK)&
             &        +3._JPRB*RFLDD3(JSW)*ZRADIP5(JL,JK)**2)*ZFDEL
            
            ZRADIP(JL)=ZRADIP(JL)+(RFLCC1(JSW)+_TWO_*RFLCC2(JSW)&
             &        *ZRADIP5(JL,JK)&
             &        +3._JPRB*RFLCC3(JSW)*ZRADIP5(JL,JK)**2)*ZOMGP

            ZOMGI=ZOMGI-ZOI
            ZRADIP(JL)=ZRADIP(JL)+(RFLBB1(JSW)+_TWO_*RFLBB2(JSW)&
             &        *ZRADIP5(JL,JK)&
             &        +3._JPRB*RFLBB3(JSW)*ZRADIP5(JL,JK)**2)*ZOMGI
    
            ZBETAI=ZBETAI+ZSWFUDG*ZFIWP5(JL,JK)*ZTOI
            ZFIWP(JL)=ZFIWP(JL)+ZSWFUDG* ZBETAI5(JL,JSW,JK)*ZTOI

            Z1RADI=Z1RADI+RFLAA1(JSW)*ZBETAI
            ZRADIP(JL)=ZRADIP(JL)-Z1RADI/ZRADIP5(JL,JK)**2
          ELSE

!-- SW: Ebert-Curry
            ZRADIP (JL)=ZRADIP (JL)-REBCUD(JSW)*ZOI
            ZRADIP (JL)=ZRADIP (JL)+REBCUF(JSW)*ZGI

            ZFIWP (JL)=ZFIWP (JL)+ZSWFUDG*ZTOI*(REBCUA(JSW)&
             &        +REBCUB(JSW)/ZRADIP5(JL,JK))
            ZRADIP(JL)=ZRADIP(JL)-ZSWFUDG*ZTOI*ZFIWP5(JL,JK)&
             &*REBCUB(JSW)/ZRADIP5(JL,JK)**2
          ENDIF
        ENDIF

        IF (ZFLWP5(JL,JK)  /=  _ZERO_) THEN
          IF (LOWASYF) THEN

!-- SW: Slingo, 1989
            ZRADLP(JL)=ZRADLP(JL)-RASWCD(JSW)*ZOL
            ZRADLP(JL)=ZRADLP(JL)+RASWCF(JSW)*ZGL

            ZFLWP(JL)=ZFLWP(JL)+ZSWFUDG*ZTOL&
             &       *(RASWCA(JSW)+RASWCB(JSW)/ZRADLP5(JL,JK))            
            ZRADLP(JL)=ZRADLP(JL)-ZSWFUDG*ZTOL*RASWCB(JSW)&
             &        *ZFLWP5(JL,JK)/ZRADLP5(JL,JK)**2 
          ELSE

!-- SW: Fouquart, 1991
            ZTOL=ZTOL+ZOL*RYFWCE(JSW)*RYFWCD(JSW)&
             &*EXP(-RYFWCE(JSW)*ZTOL5(JL,JSW,JK))

            ZGL = _ZERO_

            ZFLWP (JL)=ZFLWP (JL)+ZSWFUDG*ZTOL*(RYFWCA(JSW)&
             &        +RYFWCB(JSW)/ZRADLP5(JL,JK))
            ZRADLP(JL)=ZRADLP(JL)-ZSWFUDG*ZTOL*ZFLWP5(JL,JK)&
             &*RYFWCB(JSW)/ZRADLP5(JL,JK)**2
          ENDIF
        ENDIF
      ENDIF

      ZOR  =_ZERO_
      ZGR  =_ZERO_
      ZTOR =_ZERO_
      ZOI  =_ZERO_
      ZGI  =_ZERO_
      ZTOI =_ZERO_
      ZOL  =_ZERO_
      ZGL  =_ZERO_
      ZTOL =_ZERO_
    ENDDO
  ENDDO

!          2.2    CLOUD ICE AND LIQUID CONTENT AND PATH
!                 -------------------------------------

  DO JL = KIDIA,KFDIA
    ZTEMPC=_ZERO_
    ZTC=_ZERO_
    ZIWGKG=_ZERO_
    ZPMBM=_ZERO_
    ZLWGKG=_ZERO_
    ZRWGKG=_ZERO_
    ZDPOG=_ZERO_
    ZNUM=_ZERO_
    ZPODT=_ZERO_

! --- EFFECTIVE RADIUS FOR WATER AND ICE PARTICLES

!- ice particle effective radius =f(T) from Liou and Ou (1994)

    IF (LRADIP) THEN
      IF (ZRADIP15(JL,JK) > 60._JPRB) THEN
        ZRADIP (JL)=_ZERO_
      ENDIF
      IF (ZRADIP15(JL,JK) < 30._JPRB) THEN
        ZRADIP (JL)=_ZERO_
      ENDIF
    ELSE
      IF (ZRADIP15(JL,JK) < 40._JPRB) THEN
        ZRADIP (JL)=_ZERO_
      ENDIF
    ENDIF

    ZTEMPC=ZTEMPC+ZRADIP (JL)*(12.42_JPRB + ZTEMPC5(JL,JK)&
     &*(_TWO_*0.197_JPRB + 3._JPRB*ZTEMPC5(JL,JK)*0.0012_JPRB))
    ZRADIP (JL)=_ZERO_

    IF (PT5(JL,IKL) < RTICE) THEN
      PT (JL,IKL)=PT (JL,IKL)+ZTEMPC
    ELSE
      ZTEMPC=_ZERO_
    ENDIF

! old simple distinction between land (10) and ocean (13)
! could be based on Martin et al., 1994, JAS

    IF (LRADLP) THEN
      IF (PLSM5(JL) < _HALF_) THEN
        ZASEA=150._JPRB
        ZD=0.33_JPRB
        ZNTOT=-1.15E-03_JPRB*ZASEA*ZASEA+0.963_JPRB*ZASEA+5.30_JPRB
      ELSE
        ZALND=900._JPRB
        ZD=0.43_JPRB
        ZNTOT=-2.10E-04_JPRB*ZALND*ZALND+0.568_JPRB*ZALND-27.9_JPRB
      ENDIF
      ZDEN=4._JPRB*RPI*ZNTOT*(1._JPRB+ZD*ZD)**3

      IF (ZRADLP15(JL,JK) > 16._JPRB) THEN
        ZRADLP(JL) = _ZERO_
      ENDIF
      IF (ZRADLP15(JL,JK) < 4._JPRB) THEN
        ZRADLP(JL) = _ZERO_
      ENDIF

      ZNUM = ZNUM+1000.*(ZRADLP(JL)/ZDEN)**0.333_JPRB
      ZRADLP(JL) = _ZERO_

      ZLWC(JL)=ZLWC(JL)+3._JPRB*ZNUM*(1._JPRB+3._JPRB*ZD*ZD)**2

    ELSE
      ZRADLP(JL) = _ZERO_
    ENDIF

! --- RAIN LIQUID WATER CONTENT (g.m-3) AND LIQUID WATER PATH (g.m-2)

    ZPODT=ZPODT+ZIWGKG5(JL,JK)*ZIWC(JL)
    ZIWGKG=ZIWGKG+ZPODT5(JL,IKL)*ZIWC(JL)
    ZIWC (JL)=_ZERO_ 

    ZPODT=ZPODT+ZLWGKG5(JL,JK)*ZLWC(JL)
    ZLWGKG=ZLWGKG+ZPODT5(JL,IKL)*ZLWC(JL)
    ZLWC(JL)=_ZERO_

    PAP(JL,IKL)=PAP(JL,IKL)+ZPODT/(RD*PT5(JL,IKL))
    PT(JL,IKL)=PT(JL,IKL)-PAP5(JL,IKL)*ZPODT&
     &        /(RD*PT5(JL,IKL)**2) 

    ZRWGKG=ZRWGKG+ZDPOG5(JL,IKL)*ZFRWP (JL)
    ZDPOG =ZDPOG+ZRWGKG5(JL,JK)*ZFRWP (JL)
    ZFRWP (JL)=_ZERO_

    ZIWGKG=ZIWGKG+ZDPOG5(JL,IKL)*ZFIWP (JL)
    ZDPOG =ZDPOG+ZIWGKG5(JL,JK)*ZFIWP (JL)
    ZFIWP (JL)=_ZERO_

    ZLWGKG=ZLWGKG+ZDPOG5(JL,IKL)*ZFLWP (JL)
    ZDPOG =ZDPOG+ZLWGKG5(JL,JK)*ZFLWP (JL)
    ZFLWP (JL)=_ZERO_

    PDP(JL,IKL)=PDP(JL,IKL)+ZDPOG/RG 

    ZRWGKG =_ZERO_
    ZRAINT =_ZERO_

! --- LIQUID WATER CONTENT (g.m-3) AND LIQUID WATER PATH (g.m-2)

    IF (PCLFR5(JL,IKL) > (_TWO_*REPCLC)) THEN
      PCLFR (JL,IKL)=PCLFR (JL,IKL)-ZIWGKG*ZIWGKG15(JL,JK)/PCLFR5(JL,IKL)**2
      ZIWGKG =ZIWGKG /PCLFR5(JL,IKL)

      PCLFR (JL,IKL)=PCLFR (JL,IKL)-ZLWGKG*ZLWGKG15(JL,JK)/PCLFR5(JL,IKL)**2
      ZLWGKG =ZLWGKG /PCLFR5(JL,IKL)
    ELSE
      ZIWGKG =_ZERO_
      ZLWGKG =_ZERO_
    ENDIF

    IF (PQIWP5(JL,IKL)*1000._JPRB  >= _ZERO_) THEN
      PQIWP (JL,IKL)=PQIWP (JL,IKL)+ZIWGKG*1000._JPRB
    ELSE
      ZIWGKG = _ZERO_
    ENDIF

    IF (PQLWP5(JL,IKL)*1000._JPRB  >= _ZERO_) THEN
      PQLWP (JL,IKL)=PQLWP (JL,IKL)+ZLWGKG*1000._JPRB
    ELSE
      ZLWGKG = _ZERO_
    ENDIF

!***
    IF (PCLFR5(JL,IKL) >= _ONE_-REPSC) THEN
      PCLFR (JL,IKL) = _ZERO_
    ENDIF

    IF (PCLFR5(JL,IKL) <= REPSC) THEN
      PCLFR (JL,IKL) = _ZERO_
    ENDIF

  ENDDO

!          2.1    INITIALIZE OPTICAL PROPERTIES TO CLEAR SKY VALUES
!                 -------------------------------------------------

  DO JL = KIDIA,KFDIA
    ZCLDLU (JL,JK)  = _ZERO_
    ZCLDLD (JL,JK)  = _ZERO_
    ZCLDSW (JL,JK)  = _ZERO_
  ENDDO

  DO JSW = 1,NSW
    DO JL = KIDIA,KFDIA
      ZCG (JL,JSW,JK)   = _ZERO_
      ZOMEGA (JL,JSW,JK)= _ZERO_
      ZTAU (JL,JSW,JK)  = _ZERO_
    ENDDO
  ENDDO
ENDDO

!*         1.1    INITIALIZE VARIOUS FIELDS
!                 -------------------------

DO JL=KIDIA,KFDIA
  PAPH (JL,1)=PAPH (JL,1)+ZPMB (JL,KLEV+1)/100._JPRB
  ZPMB (JL,KLEV+1)=_ZERO_

  PTH (JL,1)=PTH (JL,1)+ZTL (JL,KLEV+1)
  ZTL (JL,KLEV+1)=_ZERO_
ENDDO

DO JK=KLEV,1,-1
  JKL=KLEV+1-JK
  JKLP1=JKL+1
  DO JL=KIDIA,KFDIA
    PT (JL,JKL)=PT (JL,JKL)+ZTAVE (JL,JK)
    ZTAVE (JL,JK)=_ZERO_

    PTH (JL,JKLP1)=PTH (JL,JKLP1)+ZTL (JL,JK)
    ZTL (JL,JK)=_ZERO_
  ENDDO
ENDDO


!** INPUTS ARE FULL LEVEL TEMPERATURES + SURFACE TEMPERATURE
!        INTERPOLATION TO GET HALF-LEVEL TEMPERATURES FOLLOWS
!        WHAT IS DONE IN *RADINT* AND *RADHEAT*

LLINTRP=.FALSE.
IF (LLINTRP) THEN
  IF (LTEMPDS) THEN
    DO JL=KIDIA,KFDIA
      PT(JL,KLEV)=PT(JL,KLEV)+PTH (JL,KLEV+1)
      PAPH (JL,KLEV+1)=PAPH (JL,KLEV+1)&
       &   +PTH (JL,KLEV+1)*(PT5(JL,KLEV)-PTH5(JL,KLEV))&
       &   /(PAP5(JL,KLEV)-PAPH5(JL,KLEV))
      PAP (JL,KLEV)=PAP (JL,KLEV)&
       &   -PTH (JL,KLEV+1)*(PT5(JL,KLEV)-PTH5(JL,KLEV))&
       &   /(PAP5(JL,KLEV)-PAPH5(JL,KLEV))
      PT (JL,KLEV)=PT (JL,KLEV)+PTH (JL,KLEV+1)&
       &   *(PAPH5(JL,KLEV+1)-PAP5(JL,KLEV))&
       &   /(PAP5(JL,KLEV)-PAPH5(JL,KLEV))
      PTH (JL,KLEV)=PTH (JL,KLEV)-PTH (JL,KLEV+1)&
       &   *(PAPH5(JL,KLEV+1)-PAP5(JL,KLEV))&
       &   /(PAP5(JL,KLEV)-PAPH5(JL,KLEV))
      PAP (JL,KLEV)=PAP (JL,KLEV)-PTH (JL,KLEV+1)&
       &   *(PAPH5(JL,KLEV+1)-PAP5(JL,KLEV))&
       &   *(PT5(JL,KLEV)-PTH5(JL,KLEV))&
       &   /((PAP5(JL,KLEV)-PAPH5(JL,KLEV))**2)
      PAPH (JL,KLEV)=PAPH (JL,KLEV)+PTH (JL,KLEV+1)&
       &   *(PAPH5(JL,KLEV+1)-PAP5(JL,KLEV))&
       &   *(PT5(JL,KLEV)-PTH5(JL,KLEV))&
       &   /((PAP5(JL,KLEV)-PAPH5(JL,KLEV))**2)
       PTH (JL,KLEV+1)=0.
    ENDDO
  ELSE
    DO JL=KIDIA,KFDIA
      PTS (JL)=PTS (JL)+PTH (JL,KLEV+1)
      PTH (JL,KLEV+1)=_ZERO_
    ENDDO
  ENDIF

  DO JL=KIDIA,KFDIA
    PT (JL,1)=PT (JL,1)+PTH (JL,1)
    PAP(JL,1)=PAP (JL,1)&
     &-PTH (JL,1)*(PT5(JL,1)-PTH5(JL,2))&
     &/(PAP5(JL,1)-PAPH5(JL,2))
    PT (JL,1)=PT (JL,1)-PTH (JL,1)*PAP5(JL,1)/(PAP5(JL,1)-PAPH5(JL,2))
    PTH (JL,2)=PTH (JL,2)+PTH (JL,1)*PAP5(JL,1)/(PAP5(JL,1)-PAPH5(JL,2))
    PAP (JL,1)=PAP (JL,1)+PTH (JL,1)&
     &*PAP5(JL,1)*(PT5(JL,1)-PTH5(JL,2))&
     &/((PAP5(JL,1)-PAPH5(JL,2))**2)
    PAPH (JL,2)=PAPH (JL,2)-PTH (JL,1)&
     &*PAP5(JL,1)*(PT5(JL,1)-PTH5(JL,2))&
     &/((PAP5(JL,1)-PAPH5(JL,2))**2)
    PTH (JL,1)=_ZERO_
  ENDDO

  DO JK=KLEV,2,-1
    DO JL=KIDIA,KFDIA
      Z1S=_ZERO_
      Z2S=_ZERO_
      Z3S=_ZERO_

      PT (JL,JK-1)=PT (JL,JK-1)+PTH (JL,JK)*Z1S5(JL,JK)/Z3S5(JL,JK)
      PT (JL,JK)=PT (JL,JK)+PTH (JL,JK)*Z2S5(JL,JK)/Z3S5(JL,JK)
      Z1S=Z1S+PTH (JL,JK)*PT5(JL,JK-1)/Z3S5(JL,JK)
      Z2S=Z2S+PTH (JL,JK)*PT5(JL,JK)/Z3S5(JL,JK)
      Z3S=Z3S-PTH (JL,JK)*(PT5(JL,JK-1)*Z1S5(JL,JK)&
       &+PT5(JL,JK)*Z2S5(JL,JK))/Z3S5(JL,JK)**2
      PTH (JL,JK)=_ZERO_

      PAPH (JL,JK)=PAPH (JL,JK)+Z3S*(PAP5(JL,JK)-PAP5(JL,JK-1))
      PAP (JL,JK)=PAP (JL,JK)+Z3S*PAPH5(JL,JK)
      PAP (JL,JK-1)=PAP (JL,JK-1)-Z3S*PAPH5(JL,JK)

      PAP (JL,JK)=PAP (JL,JK)+Z2S*(PAPH5(JL,JK)-PAP5(JL,JK-1))
      PAPH (JL,JK)=PAPH (JL,JK)+Z2S*PAP5(JL,JK)
      PAP (JL,JK-1)=PAP (JL,JK-1)-Z2S*PAP5(JL,JK)

      PAP (JL,JK-1)=PAP (JL,JK-1)+Z1S*(PAP5(JL,JK)-PAPH5(JL,JK))
      PAP (JL,JK)=PAP (JL,JK)+Z1S*PAP5(JL,JK-1)
      PAPH (JL,JK)=PAPH (JL,JK)-Z1S*PAP5(JL,JK-1)
    ENDDO
  ENDDO
ENDIF

DO JK = KLEV, 1, -1
  JKP1 = JK + 1
  JKL = KLEV+ 1 - JK
  JKLP1 = JKL + 1
  DO JL = KIDIA,KFDIA
    ZFLUC (JL,2,JK) = _ZERO_
    ZFLUC (JL,1,JK) = _ZERO_
    ZFLUX (JL,2,JK) = _ZERO_
    ZFLUX (JL,1,JK) = _ZERO_
    ZFSDWN (JL,JK) = _ZERO_
    ZFSUP (JL,JK) = _ZERO_
    ZFCDWN (JL,JK) = _ZERO_
    ZFCUP (JL,JK) = _ZERO_
    POZON (JL,JKL)=POZON (JL,JKL)+ZOZ (JL,JK)*46.6968_JPRB/RG
    ZOZ (JL,JK)=_ZERO_
    PAPH (JL,JKL)=PAPH (JL,JKL)+ZPMB (JL,JK+1)/100._JPRB
    ZPMB (JL,JK+1)=_ZERO_
  ENDDO
ENDDO

DO JL = KIDIA,KFDIA
  ZMU0 (JL)   =_ZERO_
  PEMIW (JL)=PEMIW (JL)+ZEMIW (JL)
  ZEMIW (JL)=_ZERO_
  PEMIR (JL)=PEMIR (JL)+ZEMIR (JL)
  ZEMIR (JL)=_ZERO_
ENDDO

DO JSW=1,NSW
  DO JL = KIDIA,KFDIA
    PALBP (JL,JSW)=PALBP (JL,JSW)+ZALBP (JL,JSW)
    ZALBP (JL,JSW)=_ZERO_

    PALBD (JL,JSW)=PALBD (JL,JSW)+ZALBD (JL,JSW)
    ZALBD (JL,JSW)=_ZERO_
  ENDDO
ENDDO


!*         1.     SET-UP INPUT QUANTITIES FOR RADIATION
!                 -------------------------------------

DO JL = KIDIA,KFDIA
  PTS (JL)=PTS (JL)+ZDT0 (JL)
  PTH (JL,KLEV+1)=PTH (JL,KLEV+1)-ZDT0 (JL)
  ZDT0 (JL)=_ZERO_

  ZPSOL (JL)=ZPSOL (JL)+ZPMB (JL,1)/100._JPRB
  ZPMB (JL,1)=_ZERO_

  PAPH (JL,KLEV+1)=PAPH (JL,KLEV+1)+ZPSOL (JL)
  ZPSOL (JL)=_ZERO_

  ZFCUPV (JL) = _ZERO_
  ZFCUPN (JL) = _ZERO_
  ZFSUPV (JL) = _ZERO_
  ZFSUPN (JL) = _ZERO_
  ZFCDNV (JL) = _ZERO_
  ZFCDNN (JL) = _ZERO_
  ZFSDNV (JL) = _ZERO_
  ZFSDNN (JL) = _ZERO_
  ZFLUC (JL,2,KLEV+1) = _ZERO_
  ZFLUC (JL,1,KLEV+1) = _ZERO_
  ZFLUX (JL,2,KLEV+1) = _ZERO_
  ZFLUX (JL,1,KLEV+1) = _ZERO_
  ZFSDWN (JL,KLEV+1) = _ZERO_
  ZFSUP (JL,KLEV+1) = _ZERO_
  ZFCDWN (JL,KLEV+1) = _ZERO_
  ZFCUP (JL,KLEV+1) = _ZERO_
ENDDO

!     ------------------------------------------------------------------

!*         5.     FILL UP THE MODEL NET LW AND SW RADIATIVE FLUXES
!                 ------------------------------------------------

DO JKL = 1 , KLEV+1
  JK = KLEV+1 + 1 - JKL
  DO JL = KIDIA,KFDIA
    PFLS5(JL,JKL) = ZFSDWN5(JL,JK) - ZFSUP5(JL,JK)
    PFLT5(JL,JKL) = - ZFLUX5(JL,1,JK) - ZFLUX5(JL,2,JK)
    PFCS5(JL,JKL) = ZFCDWN5(JL,JK) - ZFCUP5(JL,JK)
    PFCT5(JL,JKL) = - ZFLUC5(JL,1,JK) - ZFLUC5(JL,2,JK)
  ENDDO
ENDDO

DO JL = KIDIA,KFDIA
  PFRSOD5(JL)=ZFSDWN5(JL,1)
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE RADLSWAD
