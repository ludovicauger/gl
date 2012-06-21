!OPTIONS XOPT(HSFUN)
SUBROUTINE CLOUDSC &
!---input
     &(CDCONF, LDFULLIMP,&
     &KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
     &PTSPHY,&
     &PTORIG, PQORIG, PT, PQ, PTENT, PTENQ,&
     &PDTDIAB,  PHRSW,    PHRLW,&
     &PU,       PV,       PTENU,    PTENV,&
     &PVERVEL,  PAP,      PAPH,     PGEO,&
     &PGEOH,    LDCUM,    KCBOT,    KCTOP,   KTYPE,&
     &PLU,      PLUDE,    PMFU,     PMFD,&
     &LDLAND,   LDSLPHY,&
     &LDSC,     KBOTSC,   PQFLDIA,  PSFLDIA,&
!---prognostic fields
     &PLORIG,   PIORIG,   PAORIG,&
     &PL,       PI,       PA,&
     &PTENL,    PTENI,    PTENA,&
     &PLIOLD,   PLINEW,   PSUPSAT,&
!---diagnostic output
     &pcovptot,&
!---resulting fluxes
     &PFSQLF,   PFSQIF ,  PFCQNNG,  PFCQLNG,&
     &PFPLSL,   PFPLSN,   PFHPSL,   PFHPSN )

!**** *CLOUDSC* -  ROUTINE FOR PARAMATERIZATION OF CLOUD PROCESSES
!                  FOR PROGNOSTIC CLOUD SCHEME

!     M.TIEDTKE      E.C.M.W.F.     8/1988, 2/1990
!     CH. JAKOB      E.C.M.W.F.     2/1994 IMPLEMENTATION INTO IFS

!     PURPOSE
!     -------

!          THIS ROUTINE UPDATES THE CONV/STRAT CLOUD FIELDS.
!          THE FOLLOWING PROCESSES ARE CONSIDERED:

!      (1) DETRAINMENT OF CLOUD WATER FROM CONVECTIVE UPDRAFTS
!      (2) FORMATION OF CLOUDS AT TOP OF CONVECTIVE BOUNDARY LAYERS
!      (3) EVAPORATION/CONDENSATION OF CLOUD WATER IN CONNECTION
!          WITH HEATING/COOLING SUCH AS BY SUBSIDENCE/ASCENT
!      (4) EROSION OF CLOUDS BY TURBULENT MIXING OF CLOUD AIR
!          WITH UNSATURATED ENVIRONMENTAL AIR
!      (5) TURBULENT TRANSPORTS OF S,Q,U,V AT CLOUD TOPS DUE TO
!          BUOYANCY FLUXES AND LW RADIATIVE COOLING
!      (6) CONVERSION OF CLOUD WATER INTO PRECIPITATION
!      (7) EVAPORATION OF RAIN
!      (8) MELTING OF SNOW

!**   INTERFACE.
!     ----------

!          *CLOUDSC* IS CALLED FROM *CALLPAR*
!     THE ROUTINE TAKES ITS INPUT FROM THE LONG-TERM STORAGE:
!     T,Q,L,PHI AND DETRAINMENT OF CLOUD WATER FROM THE
!     CONVECTIVE CLOUDS (MASSFLUX CONVECTION SCHEME), BOUNDARY
!     LAYER TURBULENT FLUXES OF HEAT AND MOISTURE, RADIATIVE FLUXES,
!     OMEGA.
!     IT RETURNS ITS OUTPUT TO:
!      1.MODIFIED TENDENCIES OF MODEL VARIABLES T AND Q
!        AS WELL AS CLOUD VARIABLES L AND C
!      2.GENERATES PRECIPITATION FLUXES FROM STRATIFORM CLOUDS


!     EXTERNALS.
!     ----------

!          NONE

!     MODIFICATIONS.
!     -------------
!        01-05-22 : Safety modifications   D.Salmond
!        15-10-01 : FULLIMP mods D.Salmond 


!     SWITCHES.
!     --------

!          LCLOUD=.TRUE.   PREDICTION OF CONV/STRAT CLOUD-FIELDS


!     MODEL PARAMETERS
!     ----------------

!     RCLDIFF:    PARAMETER FOR EROSION OF CLOUDS
!     RCLCRIT:    THRESHOLD VALUE FOR AUTOCONVERSION
!     RKCONV:    PARAMETER FOR AUTOCONVERSION OF CLOUDS (KESSLER)
!     RCLDMAX:    MAXIMUM POSSIBLE CLW CONTENT (MASON,1971)

!     REFERENCE.
!     ----------

!          TIEDTKE (1993)


#include "tsmbkind.h"

USE YOMCST   , ONLY : RG       ,RD       ,RCPD     ,RETV     ,&
            &RLVTT    ,RLSTT    ,RLMLT    ,RTT
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
            &R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,&
            &RALVDCP  ,RALSDCP  ,RALFDCP  ,RTWAT    ,RTBER    ,&
            &RTICE    ,RTICECU
USE YOECLDP  , ONLY : RAMID    ,RCLDIFF  ,RCLCRIT  ,RKCONV   ,&
            &RPRC1    ,RPRC2    ,RCLDMAX  ,RPECONS  ,RTAUMEL  ,&
            &RENTRTU  ,RENTRRA  ,RAMIN    ,RLMIN    ,RASMICE  ,&
            &RBSMICE
USE YOMSLPHY , ONLY : RSLWX

IMPLICIT NONE

CHARACTER*1 CDCONF
LOGICAL LDFULLIMP

!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KTDIA

!     DUMMY REAL SCALARS
REAL_B :: PTSPHY

LOGICAL LLO1,LLO2,LLO3,LLO4
LOGICAL LOH,LOM,LOL

!---input variables
REAL_B ::     PT(KLON,KLEV),          PQ(KLON,KLEV),&
         &PAP(KLON,KLEV),         PAPH(KLON,KLEV+1),&
         &PGEO(KLON,KLEV),        PGEOH(KLON,KLEV+1),&
         &PTENT(KLON,KLEV),       PTENQ(KLON,KLEV),&
         &PTENU(KLON,KLEV),       PTENV(KLON,KLEV),&
         &PU(KLON,KLEV),          PV(KLON,KLEV),&
         &PVERVEL(KLON,KLEV)
REAL_B ::     PTORIG(KLON,KLEV), PQORIG(KLON,KLEV)
REAL_B ::     PDTDIAB(KLON,KLEV),PHRSW(KLON,KLEV),       PHRLW(KLON,KLEV)
REAL_B ::     PLU(KLON,KLEV),         PLUDE(KLON,KLEV),&
         &PMFU(KLON,KLEV),        PMFD(KLON,KLEV)
LOGICAL  LDLAND(KLON)
LOGICAL  LDSLPHY
REAL_B ::     PQFLDIA(KLON,KLEV+1),   PSFLDIA(KLON,KLEV+1)
INTEGER_M ::  KCBOT(KLON),            KCTOP(KLON)
INTEGER_M ::  KBOTSC(KLON),           KTYPE(KLON)
LOGICAL  LDCUM(KLON),            LDSC(KLON)

!---prognostic variables 
REAL_B ::     PL(KLON,KLEV),        PA(KLON,KLEV),&
         &PI(KLON,KLEV), &
         &PLORIG(KLON,KLEV),    PAORIG(KLON,KLEV),&
         &PIORIG(KLON,KLEV), &
         &PTENL(KLON,KLEV),     PTENA(KLON,KLEV),&
         &PTENI(KLON,KLEV),&
         &PLIOLD(KLON,KLEV),    PLINEW(KLON,KLEV),&
         &PSUPSAT(KLON,KLEV)
         

!---diagnostic output
REAL_B ::     pcovptot(klon)

!---source terms for budget
REAL_B ::     ZLCOND1(KLON,KLEV),     ZLCOND2(KLON,KLEV),&
         &ZLEVAP(KLON,KLEV),      ZLEROS(KLON,KLEV),&
         &ZLADJ(KLON,KLEV),       ZLSCGE(KLON,KLEV),&
         &ZDLFLEN(KLON,KLEV),     ZLCVPR(KLON,KLEV),&
         &ZLCVPS(KLON,KLEV),      PLSEDIM(KLON,KLEV)
!---fluxes for budget
REAL_B ::     PFHPSL(KLON,KLEV+1),    PFHPSN(KLON,KLEV+1),&
         &PFPLSL(KLON,KLEV+1),    PFPLSN(KLON,KLEV+1),&
         &PFSQLF(KLON,KLEV+1),    PFSQIF(KLON,KLEV+1),&
         &PFCQLNG(KLON,KLEV+1),   PFCQNNG(KLON,KLEV+1)
!---local fields
REAL_B ::     ZQS(KLON,KLEV),         ZLCLD(KLON),&
         &ZAMEAN(KLON,KLEV),      ZACOND(KLON),&
         &ZAEVAP(KLON),&
         &ZAEROS(KLON),&
         &ZADETR(KLON),&
         &ZASCGE(KLON),&
         &ZREVAP(KLON),           ZSEVAP(KLON),&
         &ZDPREC(KLON),           ZSMELT(KLON),&
         &ZPRCADJ(KLON),          ZDQSDT(KLON),&
         &ZTOLD(KLON),            ZQOLD(KLON),&
         &ZQMDL(KLON),            ZPP(KLON),&
         &ZDTGDP(KLON),           ZTRPAUS(KLON),&
         &ZCOVPCLR(KLON),         ZCOVPCLD(KLON),&
         &ZPRECLR(KLON),          ZPRECLD(KLON),&
         &ztcc(klon),             zsedflx(klon)
REAL_B ::     ZDTFORC(KLON),          ZDTDIAB(KLON)
REAL_B ::     ZTP1(KLON,KLEV),        ZQP1(KLON,KLEV)
REAL_B ::     ZBUOINT(KLON),          ZWENTR(KLON),&
         &ZSFLEN(KLON),           zldefr(klon),&
         &ZLFLEN(KLON),&
         &ZLUSC(KLON),            ZSUMDP(KLON)
REAL_B ::     ZALUDEM(KLON),          ZACONDM(KLON),&
         &ZASCGEM(KLON),          ZAEVAPM(KLON),&
         &ZAEROSM(KLON),          ZLDIFDT(KLON,KLEV),&
         &ZDET(KLON),             ZDTGDPF(KLON),&
         &ZMFLXDP(KLON),          ZLCUST(KLON),&
         &ZACUST(KLON)

!---for flux calculation
REAL_B ::     ZQTORIG(KLON,KLEV),      ZTTORIG(KLON,KLEV),&
         &ZUTORIG(KLON,KLEV),      ZVTORIG(KLON,KLEV)
REAL_B ::     ZDL(KLON,KLEV),          ZDA(KLON,KLEV)
REAL_B ::     ZL(KLON,KLEV),           ZA(KLON,KLEV)
REAL_B ::     ZLNEG(KLON,KLEV)
REAL_B ::     ZAORIG(KLON,KLEV), ZLORIG(KLON,KLEV)
LOGICAL  LLFLAG(KLON)
LOGICAL  LCT

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICALL, IK, JK, JL

!     LOCAL REAL SCALARS
REAL_B :: Z1D1PA, Z1D1PB, ZAA, ZACPDT,&
          &ZADT, ZALFA, ZALFA1, zalfacu, zalfals, zalfasmice, &
          &ZALFAW, ZANEW, zaovlp, ZB, zbeta, ZBETA1, &
          &ZBOTT, ZC, ZCBF, ZCDMAX, ZCFPR, ZCKCODT, &
          &ZCLDNEW, ZCLDOLD, ZCLDSTAR, ZCOND, ZCONS1, ZCONS1A, &
          &ZCONS2, ZCONS3, ZCOR, zcorqs, ZCPDG, zd, &
          &ZD1, zd2, ZDACLDCLR, ZDACLRCLD, ZDACOND, &
          &zdenom, ZDLSUM, ZDLTOP, ZDPEVAP, ZDPMXDT, &
          &ZDPR, ZDPRECLDCLR, ZDPRECLRCLD, zdprlim, &
          &ZDPRSFL, ZDPSSFL, ZDQ, ZDQBASE, zdqlim, zdqsdtemp, &
          &ZDSV, ZDT, zdtcc, ZDTDP, ZDTFLEN, ZE, ZEPSEC, &
          &zesdp, ZFAC, zfaci, zfacw, ZGDCP, ZGDPDN, &
          &ZGDPH, ZGDPUP, zicegm3, ZINEW, ZINT, ZLCRIT, &
          &ZLINEW, ZLNEW, ZLSEDIM, ZMFDN, ZMFLBAS, &
          &ZPFPTOT, ZPR, ZPRCGEN, ZPRECIP, ZPRNEW, ZPROLD, &
          &ZQADIAB, ZQCP, ZQCPDT, ZQDNEW, ZQE, ZQK, &
          &ZQKLEV, ZQPH, ZQSAT, ZQTMST, ZQUNEW, ZRDCP, &
          &ZRHC, ZRHO, ZSD, ZSDNEW, ZSIG, ZSIGK, zsmicegm3, &
          &ZSNMLT, ZSU, ZSUNEW, ZTADIAB, ztccm1, ZTNEW, &
          &ZUDNEW, ZUUNEW, ZVDNEW, ZVICE, ZVUNEW, ZWTOT, &
          &ZXAB, ZZCO, ZZDL, ZZRH, ZZZDT, ZTEMP, ZQAD


!DIR$ VFUNCTION EXPHF
#include "fcttre.h"
!----------------------------------------------------------------------


!        0.    SAVE TENDENCIES FOR FLUX CALCULATIONS,
!              INITIALIZE SOURCE TERMS AND CHECK A AND L
!              FOR MINIMUM LIMITS

LCT=LDFULLIMP.AND.CDCONF=='T'

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    IF ( LDSLPHY ) THEN
      ZL(JL,JK)=PLIOLD(JL,JK)
      ZLORIG(JL,JK)=PLIOLD(JL,JK)
      ZA(JL,JK)=PA(JL,JK)
      ZAORIG(JL,JK)=PA(JL,JK)
      ZTP1(JL,JK)=PT(JL,JK)
      ZQP1(JL,JK)=PQ(JL,JK)
      ZQP1(JL,JK)=MAX(ZQP1(JL,JK),_ZERO_)
    ELSE IF(LCT)THEN ! STAR OR DEPARTURE POINT VALUES
      ZL(JL,JK)=PL(JL,JK)+PI(JL,JK)
      ZLORIG(JL,JK)=PLORIG(JL,JK)+PIORIG(JL,JK)+&
        &PTSPHY*(PTENL(JL,JK)+PTENI(JL,JK))
      ZA(JL,JK)=PA(JL,JK)
      ZAORIG(JL,JK)=PAORIG(JL,JK)+PTSPHY*PTENA(JL,JK)
      ZTP1(JL,JK)=PT(JL,JK)
      ZQP1(JL,JK)=PQ(JL,JK)
      ZQP1(JL,JK)=MAX(ZQP1(JL,JK),_ZERO_)
    ELSE IF(LDFULLIMP)THEN ! T VALUES 
      ZL(JL,JK)=PL(JL,JK)+PI(JL,JK)
      ZLORIG(JL,JK)=ZL(JL,JK)
      ZA(JL,JK)=PA(JL,JK)
      ZAORIG(JL,JK)=ZA(JL,JK)
      ZTP1(JL,JK)=PT(JL,JK)
      ZQP1(JL,JK)=PQ(JL,JK)
      ZQP1(JL,JK)=MAX(ZQP1(JL,JK),_ZERO_)
    ELSE
      ZL(JL,JK)=PL(JL,JK)+PI(JL,JK)+PTSPHY*(PTENL(JL,JK)+PTENI(JL,JK))
      ZLORIG(JL,JK)=PL(JL,JK)+PI(JL,JK)+PTSPHY*(PTENL(JL,JK)+PTENI(JL,JK))
      ZA(JL,JK)=PA(JL,JK)+PTSPHY*PTENA(JL,JK)
      ZAORIG(JL,JK)=PA(JL,JK)+PTSPHY*PTENA(JL,JK)
      ZTP1(JL,JK)=PT(JL,JK)+PTSPHY*PTENT(JL,JK)
      ZQP1(JL,JK)=PQ(JL,JK)+PTSPHY*PTENQ(JL,JK)
      ZQP1(JL,JK)=MAX(ZQP1(JL,JK),_ZERO_)
    ENDIF
    ZTTORIG(JL,JK)=PTENT(JL,JK)
    ZQTORIG(JL,JK)=PTENQ(JL,JK)
    ZUTORIG(JL,JK)=PTENU(JL,JK)
    ZVTORIG(JL,JK)=PTENV(JL,JK)
    ZDL(JL,JK)=_ZERO_
    ZDA(JL,JK)=_ZERO_
    ZLCOND1(JL,JK)=_ZERO_
    ZLCOND2(JL,JK)=_ZERO_
    ZLEVAP(JL,JK)=_ZERO_
    ZLEROS(JL,JK)=_ZERO_
    ZLADJ(JL,JK)=_ZERO_
    ZLSCGE(JL,JK)=_ZERO_
    ZDLFLEN(JL,JK)=_ZERO_
    ZLCVPR(JL,JK)=_ZERO_
    ZLCVPS(JL,JK)=_ZERO_
    PLSEDIM(JL,JK)=_ZERO_
    IF(.NOT.LDCUM(JL)) THEN
      PLUDE(JL,JK)=_ZERO_
      PMFU(JL,JK)=_ZERO_
      PMFD(JL,JK)=_ZERO_
    ENDIF
    IF(ZA(JL,JK) < RAMIN.OR.ZL(JL,JK) < RLMIN) THEN
      ZDL(JL,JK)=-ZL(JL,JK)
      ZDA(JL,JK)=-ZA(JL,JK)
      ZA(JL,JK)=_ZERO_
      ZL(JL,JK)=_ZERO_
    ENDIF
    IF(ZA(JL,JK) > _ONE_) THEN
      ZDA(JL,JK)=_ONE_-ZA(JL,JK)
      ZA(JL,JK)=_ONE_
    ENDIF
    ZLNEG(JL,JK)=_ZERO_
    ZAMEAN(JL,JK)=_ZERO_
  ENDDO
ENDDO


!----------------------------------------------------------------------



!        1.       CONSTANTS AND PARAMETERS
!                 CALCULATE L IN UPDRAFTS OF BL-CLOUDS
!                 SPECIFY QS, P/PS FOR TROPOPAUSE (FOR C2)
!                 AND INITIALIZE VARIABLES
!                 -----------------------------------




ZQTMST=_ONE_/PTSPHY
ZCPDG=RCPD/RG
ZQCP=_ONE_/RCPD
ZQCPDT=_ONE_/(RCPD*PTSPHY)
ZGDCP=RG/RCPD
ZRDCP=RD/RCPD
ZCONS1A=RCPD/(RLMLT*RG*RTAUMEL)
ZCONS2=_ONE_/(RG*PTSPHY)
ZCONS3=_HALF_*RCPD*RETV
ZEPSEC=1.E-10_JPRB
ZCKCODT=RKCONV*PTSPHY

DO JL=KIDIA,KFDIA
  IF(LDCUM(JL)) LDSC(JL)=.FALSE.
  IF(LDSC(JL)) THEN
    IK=KBOTSC(JL)-1
    ZQPH=_ONE_/PAP(JL,IK)
    ZQADIAB=ZQP1(JL,KLEV)
    ZTADIAB=(RCPD*ZTP1(JL,KLEV)+PGEO(JL,KLEV)-PGEO(JL,IK))*ZQCP
    ZQSAT=FOEEWM(ZTADIAB)*ZQPH
    ZCOR=_ONE_/(_ONE_-RETV*ZQSAT)
    ZQSAT=ZQSAT*ZCOR
    ZCOND=(ZQADIAB-ZQSAT)/(_ONE_+ZQSAT*ZCOR*FOEDEM(ZTADIAB))
    ZTNEW=ZTADIAB+FOELDCPM(ZTADIAB)*ZCOND
    ZQSAT=FOEEWM(ZTNEW)*ZQPH
    ZCOR=_ONE_/(_ONE_-RETV*ZQSAT)
    ZQSAT=ZQSAT*ZCOR
    ZLUSC(JL)=ZQADIAB-ZQSAT
    IF(ZLUSC(JL) <= 1.E-10_JPRB) LDSC(JL)=.FALSE.
  ENDIF
ENDDO

DO JL=KIDIA,KFDIA
  ZTRPAUS(JL)=0.1_JPRB
ENDDO
DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    ZLDIFDT(JL,JK)=RCLDIFF*PTSPHY
    IF(KTYPE(JL) == _TWO_.AND.PLUDE(JL,JK) > _ZERO_)&
     &ZLDIFDT(JL,JK)=10._JPRB*ZLDIFDT(JL,JK)
    ZQS(JL,JK)=FOEEWM(ZTP1(JL,JK))/PAP(JL,JK)
    ZQS(JL,JK)=MIN(_HALF_,ZQS(JL,JK))
    ZQS(JL,JK)=ZQS(JL,JK)/(_ONE_-RETV*ZQS(JL,JK))
  ENDDO
ENDDO
DO JK=1,KLEV-1
  DO JL=KIDIA,KFDIA
    ZSIG=PAP(JL,JK)/PAPH(JL,KLEV+1)
    LLO1=ZSIG > 0.1_JPRB.AND.ZSIG < 0.4_JPRB.AND.ZTP1(JL,JK) > ZTP1(JL,JK+1)
    IF(LLO1) THEN
      ZTRPAUS(JL)=ZSIG
    ENDIF
  ENDDO
ENDDO

DO JL=KIDIA,KFDIA
  ZPRECLR(JL)=_ZERO_
  ZPRECLD(JL)=_ZERO_
  ZALUDEM(JL)=_ZERO_
  ZACONDM(JL)=_ZERO_
  ZASCGEM(JL)=_ZERO_
  ZAEVAPM(JL)=_ZERO_
  ZAEROSM(JL)=_ZERO_
  ZCOVPCLR(JL)=_ZERO_
  ZCOVPCLD(JL)=_ZERO_
  IF(.NOT.LDSC(JL)) ZLUSC(JL)=_ZERO_
  PFPLSL(JL,1)=_ZERO_
  PFPLSN(JL,1)=_ZERO_
  ZTCC(JL)=_ZERO_
ENDDO

!----------------------------------------------------------------------



!        2.       CALCULATE VERTICAL INTEGRATED BUOYANCY FLUXES IN
!                 CONVECTIVE BOUNDARY LAYER FOR TOP ENTRAINMENT IN SC
!                 ---------------------------------------------------



DO JL=KIDIA,KFDIA
  ZBUOINT(JL)=-(PAPH(JL,KLEV+1)-PAP(JL,KLEV))*&
   &(PSFLDIA(JL,KLEV+1)+RCPD*ZTP1(JL,KLEV)*RETV*PQFLDIA(JL,KLEV+1))
  ZSUMDP(JL)=PAPH(JL,KLEV+1)-PAP(JL,KLEV)
ENDDO
DO JK=KLEV,2,-1
  DO JL=KIDIA,KFDIA
    LLO1=LDSC(JL).AND.JK >= KBOTSC(JL)
    IF(LLO1) THEN
      ZBUOINT(JL)=ZBUOINT(JL)-(PAP(JL,JK)-PAP(JL,JK-1))*&
       &(PSFLDIA(JL,JK)+RCPD*_HALF_*(ZTP1(JL,JK)+ZTP1(JL,JK-1))*&
       &RETV*PQFLDIA(JL,JK))
      ZSUMDP(JL)=ZSUMDP(JL)+PAP(JL,JK)-PAP(JL,JK-1)
    ENDIF
  ENDDO
ENDDO
DO JL=KIDIA,KFDIA
  ZBUOINT(JL)=ZBUOINT(JL)/ZSUMDP(JL)
ENDDO
!----------------------------------------------------------------------



!        3.       START CLOUD CALCULATIONS WITH OUTER LOOP OVER LEVELS
!                 ----------------------------------------------------




DO JK=1,KLEV


!       INITIALIZE VARIABLES
!       --------------------


  DO JL=KIDIA,KFDIA
    PFPLSL(JL,JK+1)=PFPLSL(JL,JK)
    PFPLSN(JL,JK+1)=PFPLSN(JL,JK)
    ZLCLD(JL)=_ZERO_
    ZPRCADJ(JL)=_ZERO_
    ZREVAP(JL)=_ZERO_
    ZSEVAP(JL)=_ZERO_
    ZACOND(JL)=_ZERO_
    ZAEROS(JL)=_ZERO_
    ZAEVAP(JL)=_ZERO_
    ZADETR(JL)=_ZERO_
    ZASCGE(JL)=_ZERO_
    ZDPREC(JL)=_ZERO_
    ZSMELT(JL)=_ZERO_
    ZWENTR(JL)=_ZERO_
    ZSFLEN(JL)=_ZERO_
    ZLFLEN(JL)=_ZERO_
    ZDTFORC(JL)=_ZERO_
    ZDTDIAB(JL)=_ZERO_
    ZMFLXDP(JL)=_ZERO_
    ZLCUST(JL)=_ZERO_
    ZACUST(JL)=_ZERO_
    ZDET(JL)=_ZERO_
    if(jk > 1) then
      ZDTGDPF(JL)=PTSPHY*RG/(PAP(JL,JK)-PAP(JL,JK-1))
    end if
    ZDTGDP(JL)=PTSPHY*RG/(PAPH(JL,JK+1)-PAPH(JL,JK))
    ZLCLD(JL)=ZL(JL,JK)/MAX(ZA(JL,JK),ZEPSEC)
  ENDDO
!----------------------------------------------------------------------


!        3.1      SOURCE TERMS FROM CONVECTION
!                 ----------------------------


  IF(JK < KLEV) THEN
    DO JL=KIDIA,KFDIA

!        DETRAINMENT

      PLUDE(JL,JK)=PLUDE(JL,JK)*ZDTGDP(JL)
      LLO1=LDCUM(JL).AND.PLUDE(JL,JK) > RLMIN.AND.PLU(JL,JK+1)> ZEPSEC
      IF(LLO1) THEN
        ZADETR(JL)=PLUDE(JL,JK)/PLU(JL,JK+1)
        ZDET(JL)=ZADETR(JL)*ZL(JL,JK)
      ELSE
        PLUDE(JL,JK)=_ZERO_
        ZDET(JL)=_ZERO_
      ENDIF

!        SUBSIDENCE

      IF((PMFU(JL,JK)+PMFD(JL,JK)) > _ZERO_.AND.JK > 1) THEN
        ZMFLXDP(JL)=(PMFU(JL,JK)+PMFD(JL,JK))*ZDTGDPF(JL)
        ZLCUST(JL)=ZMFLXDP(JL)*(ZL(JL,JK-1)-ZL(JL,JK))
        ZACUST(JL)=ZMFLXDP(JL)*(ZA(JL,JK-1)-ZA(JL,JK))
      ENDIF


!     freezing of detrained water because of different
!     mixed phase in convection

      zalfacu=foealfcu(ztp1(jl,jk))
      zalfals=foealfa(ztp1(jl,jk))
      zldefr(jl)=max((zalfacu-zalfals),_ZERO_)*plude(jl,jk)

!     update temperature and qs

      IF (.NOT.LDFULLIMP) THEN
        if(zldefr(jl) > rlmin) then
          ztp1(jl,jk)=ztp1(jl,jk)+ralfdcp*zldefr(jl)
          ZQS(JL,JK)=FOEEWM(ZTP1(JL,JK))/PAP(JL,JK)
          ZQS(JL,JK)=MIN(_HALF_,ZQS(JL,JK))
          ZQS(JL,JK)=ZQS(JL,JK)/(_ONE_-RETV*ZQS(JL,JK))
        endif
      ENDIF

    ENDDO
  ENDIF
!----------------------------------------------------------------------


!        3.2      ENTRAINMENT VELOCITY DUE TO LW-RADIATIVE COOLING
!                 ------------------------------------------------


  IF(JK > 1) THEN
    DO JL=KIDIA,KFDIA
      LLO1=ZA(JL,JK) > _ZERO_.AND.ZA(JL,JK-1) == _ZERO_
      IF(LLO1) THEN
        ZWENTR(JL)=-RENTRRA*PHRLW(JL,JK)&
         &*(PGEOH(JL,JK)-PGEOH(JL,JK+1))*ZCPDG
        ZWENTR(JL)=MAX(_ZERO_,ZWENTR(JL))
      ENDIF
    ENDDO
  ENDIF
!----------------------------------------------------------------------


!        3.3    GENERATION OF CLOUDS AT TOP OF CONVECTIVE BOUNDARY LAYER
!               --------------------------------------------------------


  IF(JK < KLEV) THEN
    DO JL=KIDIA,KFDIA
      IK=KBOTSC(JL)-1
      LLFLAG(JL)=LDSC(JL).AND.JK == IK
      IF(LLFLAG(JL)) THEN
        ZQK=MIN(ZQP1(JL,JK),ZQS(JL,JK))
        ZQKLEV=MIN(ZQP1(JL,KLEV),ZQS(JL,KLEV))
        ZDQBASE=ZQKLEV-&
         &((_ONE_-ZA(JL,JK))*ZQK+ZA(JL,JK)*(ZQS(JL,JK)+ZLCLD(JL)))
        LLO2=ZDQBASE > 1.E-6_JPRB.AND.PQFLDIA(JL,JK+1) < _ZERO_ &
         &.AND.ZQK > 0.2_JPRB*ZQS(JL,JK)
        IF(LLO2) THEN
          ZMFLBAS=-PQFLDIA(JL,JK+1)/ZDQBASE
          ZLSCGE(JL,JK)=ZMFLBAS*ZDTGDP(JL)
          ZASCGE(JL)=ZMFLBAS*ZDTGDP(JL)
          ZLSCGE(JL,JK)=MIN(ZLSCGE(JL,JK),&
           &_HALF_*ZQP1(JL,IK)/MAX(ZLUSC(JL),ZEPSEC))
          ZASCGE(JL)=MIN(ZASCGE(JL),_ONE_)
        ENDIF
        LLO1=ZA(JL,JK) > _ZERO_.AND.ZA(JL,JK-1) == _ZERO_
        IF(LLO1) THEN
          ZWENTR(JL)=ZWENTR(JL)+RENTRTU*ZBUOINT(JL)
          ZWENTR(JL)=MAX(_ZERO_,ZWENTR(JL))
        ENDIF
      ENDIF
    ENDDO
  ENDIF
  DO JL=KIDIA,KFDIA
    LLO1=ZWENTR(JL) > _ZERO_
    IF(LLO1) THEN
      ZSD=RCPD*ZTP1(JL,JK)+PGEO(JL,JK)
      ZSU=RCPD*ZTP1(JL,JK-1)+PGEO(JL,JK-1)
      ZDSV=ZSU-ZSD+ZCONS3*(ZTP1(JL,JK-1)+ZTP1(JL,JK))*&
       &(ZQP1(JL,JK-1)-ZQP1(JL,JK))
      LLO2=ZDSV > ZEPSEC.AND.ZQP1(JL,JK-1) < 0.9_JPRB*ZQS(JL,JK-1)
      IF(LLO2) THEN
        ZWENTR(JL)=ZWENTR(JL)/ZDSV
        ZWENTR(JL)=MIN(_ONE_,ZWENTR(JL))
        ZRHO=PAP(JL,JK)/(RD*ZTP1(JL,JK))
        ZWENTR(JL)=ZRHO*ZWENTR(JL)
        ZSFLEN(JL)=-ZWENTR(JL)*MAX(_ZERO_,ZSU-ZSD)
        ZLFLEN(JL)= ZWENTR(JL)*ZL(JL,JK)
        ZDLFLEN(JL,JK)=ZLFLEN(JL)*ZDTGDP(JL)
      ELSE
        ZWENTR(JL)=_ZERO_
      ENDIF
    ENDIF
  ENDDO
!----------------------------------------------------------------------


!        3.4      EROSION OF CLOUDS BY TURBULENT MIXING:
!                 NOTE: THIS PROCESS DECREASES THE CLOUD AREA BUT
!                       LEAVES THE SPECIFIC CLOUD WATER CONTENT
!                       WITHIN CLOUDS UNCHANGED
!                 ---------------------------------------------


  DO JL=KIDIA,KFDIA
    IF(ZLCLD(JL) > ZEPSEC) THEN
      ZE=ZLDIFDT(JL,JK)*MAX(ZQS(JL,JK)-ZQP1(JL,JK),_ZERO_)
      ZLEROS(JL,JK)=MIN(ZE,ZLCLD(JL))
      ZAEROS(JL)=ZE/ZLCLD(JL)
    ENDIF
  ENDDO
!----------------------------------------------------------------------


!        3.5      CONDENSATION/EVAPORATION DUE TO DQSAT/DT
!                 ----------------------------------------



!                 CALCULATE FIRST DQS/DT
!                 ----------------------

  DO JL=KIDIA,KFDIA
    ZDTDP=ZRDCP*ZTP1(JL,JK)/PAP(JL,JK)
    ZDPMXDT=(PAPH(JL,JK+1)-PAPH(JL,JK))*ZQTMST
    ZMFDN=_ZERO_
    IF(JK < KLEV) ZMFDN=PMFU(JL,JK+1)+PMFD(JL,JK+1)
    ZWTOT=PVERVEL(JL,JK)+_HALF_*RG*(PMFU(JL,JK)+PMFD(JL,JK)+ZMFDN)
    ZWTOT=MIN(ZDPMXDT,MAX(-ZDPMXDT,ZWTOT))
    ZDTFLEN=-ZSFLEN(JL)*ZDTGDP(JL)
    ZZZDT=PDTDIAB(JL,JK)+PHRSW(JL,JK)+PHRLW(JL,JK)
    ZDTDIAB(JL)=MIN(ZDPMXDT*ZDTDP,MAX(-ZDPMXDT*ZDTDP,ZZZDT))&
     &*PTSPHY+ZDTFLEN*ZQCP+RALFDCP*ZLDEFR(JL)
    ZDTFORC(JL)=ZDTDP*ZWTOT*PTSPHY+ZDTDIAB(JL)
    ZQOLD(JL)=ZQS(JL,JK)
    ZTOLD(JL)=ZTP1(JL,JK)
    ZTP1(JL,JK)=ZTP1(JL,JK)+ZDTFORC(JL)
    ZPP(JL)=PAP(JL,JK)
    LLFLAG(JL)=.TRUE.
  ENDDO

  IK=JK
  ICALL=4
  CALL CUADJTQ &
   &(KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,     &
   &IK,&
   &ZPP,      ZTP1,       ZQS,      LLFLAG,   ICALL)

  DO JL=KIDIA,KFDIA
    ZDQSDT(JL)=ZQS(JL,JK)-ZQOLD(JL)
    ZQS(JL,JK)=ZQOLD(JL)
    ZTP1(JL,JK)=ZTOLD(JL)
  ENDDO

!                 ZDQSDT(JL) > 0:  EVAPORATION OF CLOUDS


  DO JL=KIDIA,KFDIA
    ZLEVAP(JL,JK)=MAX(ZDQSDT(JL),_ZERO_)
    ZLEVAP(JL,JK)=MIN(ZLEVAP(JL,JK),ZLCLD(JL))
  ENDDO

!                 ZDQSDT(JL) < 0: FORMATION OF CLOUDS
!                 (1) INCREASE OF LWC IN EXISTING CLOUDS
!                 --------------------------------------

  DO JL=KIDIA,KFDIA
    LLO1=ZA(JL,JK) > ZEPSEC.AND.ZDQSDT(JL) <= -RLMIN
    IF(LLO1) THEN
      ZLCOND1(JL,JK)=-ZDQSDT(JL)
      IF(ZA(JL,JK) > 0.99_JPRB) THEN
        ZCOR=_ONE_/(_ONE_-RETV*ZQS(JL,JK))
        ZCDMAX=(ZQP1(JL,JK)-ZQS(JL,JK))/&
         &(_ONE_+ZCOR*ZQS(JL,JK)*FOEDEM(ZTP1(JL,JK)))
      ELSE
        ZCDMAX=(ZQP1(JL,JK)-ZA(JL,JK)*ZQS(JL,JK))/ZA(JL,JK)
      ENDIF
      ZLCOND1(JL,JK)=MAX(MIN(ZLCOND1(JL,JK),ZCDMAX),_ZERO_)
    ENDIF
  ENDDO

!                 ZDQSDT(JL) < 0: FORMATION OF CLOUDS
!                 (2) GENERATION OF NEW CLOUDS (DA/DT>0)
!                 --------------------------------------

  DO JL=KIDIA,KFDIA
    LLO2=ZDQSDT(JL) <= -RLMIN.AND.JK <= KBOTSC(JL)-1
    IF(LLO2) THEN
      ZRHC=RAMID
      ZSIGK=PAP(JL,JK)/PAPH(JL,KLEV+1)
      IF(ZSIGK > 0.8_JPRB) THEN
        ZRHC=RAMID+(_ONE_-RAMID)*((ZSIGK-0.8_JPRB)/0.2_JPRB)**2
      ENDIF
      ZBOTT=ZTRPAUS(JL)+0.2_JPRB
      IF(ZSIGK < ZBOTT) THEN
        ZRHC=RAMID+(_ONE_-RAMID)*MIN(((ZBOTT-ZSIGK)/0.2_JPRB)**2,_ONE_)
      ENDIF
      LLO3=ZQP1(JL,JK) >= ZRHC*ZQS(JL,JK)
      IF(LLO3) THEN
        ZACOND(JL)=-(_ONE_-ZA(JL,JK))*ZDQSDT(JL)/&
         &MAX(_TWO_*(ZQS(JL,JK)-ZQP1(JL,JK)),ZEPSEC)
        ZACOND(JL)=MIN(ZACOND(JL),_ONE_)
        ZLCOND2(JL,JK)=-ZDQSDT(JL)
        ZLCOND2(JL,JK)=MIN(ZLCOND2(JL,JK),&
         &(ZQP1(JL,JK)-ZA(JL,JK)*ZQS(JL,JK))/&
         &MAX(ZACOND(JL),ZEPSEC))
        ZLCOND2(JL,JK)=MAX(ZLCOND2(JL,JK),_ZERO_)
        IF(ZLCOND2(JL,JK) == _ZERO_) ZACOND(JL)=_ZERO_
      ENDIF
    ENDIF
  ENDDO
!----------------------------------------------------------------------


!        3.6      INTEGRATE ANALYTICALLY TENDENCY EQUATION FOR
!                 CLOUD COVER A AND SPECIFY TERMS IN TENDENCY
!                 EQUATION OF CLOUD WATER L ACCORDINGLY.
!                 ------------------------------------------------


  DO JL=KIDIA,KFDIA
    ZAA=ZADETR(JL)+ZASCGE(JL)+ZACOND(JL)
    ZB=ZAEROS(JL)
    ZC=ZACUST(JL)
    ZINT=EXP(-(ZAA+ZB))
    IF (LDFULLIMP) THEN
      ZANEW=MIN(_ONE_,(ZAA+ZC)/MAX(ZAA+ZB,ZEPSEC))*(_ONE_-ZINT)+&
  &ZAORIG(JL,JK)*ZINT
      ZANEW=MIN(_ONE_,MAX(_ZERO_,ZANEW))
      ZDA(JL,JK)=ZANEW-ZAORIG(JL,JK)
      ZAMEAN(JL,JK)=ZA(JL,JK)
    ELSE
      ZANEW=MIN(_ONE_,(ZAA+ZC)/MAX(ZAA+ZB,ZEPSEC))*(_ONE_-ZINT)+&
  &ZA(JL,JK)*ZINT
      ZANEW=MIN(_ONE_,MAX(_ZERO_,ZANEW))
      ZDA(JL,JK)=ZANEW-ZA(JL,JK)
      ZAMEAN(JL,JK)=_HALF_*(ZANEW+ZA(JL,JK))
    ENDIF
  ENDDO
  DO JL=KIDIA,KFDIA
    ZADETR(JL)=(_ONE_-ZAMEAN(JL,JK))*ZADETR(JL)
    ZASCGE(JL)=(_ONE_-ZAMEAN(JL,JK))*ZASCGE(JL)
    ZACOND(JL)=(_ONE_-ZAMEAN(JL,JK))*ZACOND(JL)
    ZAEROS(JL)=ZAMEAN(JL,JK)*ZAEROS(JL)
    ZALUDEM(JL)=MAX(ZALUDEM(JL),ZADETR(JL))
    ZASCGEM(JL)=MAX(ZASCGEM(JL),ZASCGE(JL))
    ZACONDM(JL)=MAX(ZACONDM(JL),ZACOND(JL))
    ZAEROSM(JL)=MAX(ZAEROSM(JL),ZAEROS(JL))
  ENDDO
  DO JL=KIDIA,KFDIA
    ZLSCGE(JL,JK)=ZLSCGE(JL,JK)*(ZLUSC(JL)-ZA(JL,JK)*ZLCLD(JL))
    IF(ZLSCGE(JL,JK) < RLMIN) ZLSCGE(JL,JK)=_ZERO_
    ZLCOND1(JL,JK)=ZA(JL,JK)*ZLCOND1(JL,JK)
    IF(ZLCOND1(JL,JK) < RLMIN) ZLCOND1(JL,JK)=_ZERO_
    ZDACOND=(_ONE_-(_ONE_-ZA(JL,JK))*EXP(-ZACOND(JL)))-ZA(JL,JK)
    ZLCOND2(JL,JK)=_HALF_*ZDACOND*ZLCOND2(JL,JK)
    IF(ZLCOND2(JL,JK) < RLMIN) ZLCOND2(JL,JK)=_ZERO_
    ZDLFLEN(JL,JK)=MIN(ZDLFLEN(JL,JK),ZL(JL,JK))
    ZLEROS(JL,JK)=MIN(ZA(JL,JK)*ZLEROS(JL,JK),ZL(JL,JK)-ZDLFLEN(JL,JK))
    ZLEVAP(JL,JK)=MIN(ZA(JL,JK)*ZLEVAP(JL,JK),&
     &ZL(JL,JK)-ZDLFLEN(JL,JK)-ZLEROS(JL,JK))
    ZDL(JL,JK)=ZDL(JL,JK)+PLUDE(JL,JK)+ZLSCGE(JL,JK)&
     &+ZLCOND1(JL,JK)+ZLCOND2(JL,JK)-ZLEVAP(JL,JK)&
     &-ZLEROS(JL,JK)-ZDLFLEN(JL,JK)+ZLCUST(JL)-ZDET(JL)
    LLO1=ZL(JL,JK)+ZDL(JL,JK) <= RLMIN
    IF(LLO1) THEN
      ZDL(JL,JK)=-ZL(JL,JK)
      IF (LDFULLIMP) THEN
        ZAEVAP(JL)=MAX(_ZERO_,ZA(JL,JK))
      ELSE
        ZAEVAP(JL)=MAX(_ZERO_,ZA(JL,JK)+ZDA(JL,JK))
      ENDIF
      ZAEVAPM(JL)=MAX(ZAEVAPM(JL),ZAEVAP(JL))
      ZDA(JL,JK)=-ZA(JL,JK)
    ENDIF
  ENDDO
!----------------------------------------------------------------------


!        3.7      FORMATION OF GRID SCALE CLOUD (A=1) IF Q > QS
!                 CHECK FOR SUPERSATURATION AND ADJUST T AND Q.
!                 NOTE THAT THIS ADJUSTMENT IS ONLY TO AVOID
!                 SUPERSATURATED STATES WHICH ARE NOT DUE TO
!                 ADIABATIC AND DIABATIC PROCESSES BUT DUE TO
!                 NUMERICAL PROBLEMS.
!                 ---------------------------------------------


IF( .NOT. LDSLPHY ) THEN
  DO JL=KIDIA,KFDIA
    ZZDL=(ZLSCGE(JL,JK)+ZLCOND1(JL,JK)+ZLCOND2(JL,JK)&
     &-ZLEVAP(JL,JK)-ZLEROS(JL,JK))
    ZQOLD(JL)=ZQP1(JL,JK)
    ZTOLD(JL)=ZTP1(JL,JK)
    IF(LCT)THEN
      ZQMDL(JL)=PQ(JL,JK)
      ZQP1(JL,JK)=PQ(JL,JK)
      ZTP1(JL,JK)=PT(JL,JK)
    ELSE IF (LDFULLIMP) THEN
      ZQMDL(JL)=PQORIG(JL,JK)
      ZQP1(JL,JK)=PQORIG(JL,JK)
      ZTP1(JL,JK)=PTORIG(JL,JK)
    ELSE
      ZQMDL(JL)=PQORIG(JL,JK)+PTENQ(JL,JK)-ZZDL
      ZQP1(JL,JK)=PQORIG(JL,JK)+PTENQ(JL,JK)-ZZDL
      ZTEMP=PTORIG(JL,JK)+PTENT(JL,JK)
      ZTP1(JL,JK)=ZTEMP+FOELDCPM(ZTEMP)*ZZDL
    ENDIF
    ZPP(JL)=PAP(JL,JK)
    LLFLAG(JL)=.TRUE.
  ENDDO
  
  IK=JK
  ICALL=4
  CALL CUADJTQ &
   &(KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,     &
   &IK,&
   &ZPP,      ZTP1,       ZQP1,       LLFLAG,   ICALL)
  
  DO JL=KIDIA,KFDIA
    ZQAD=MAX(ZQMDL(JL)-ZQP1(JL,JK),_ZERO_)
    ZQP1(JL,JK)=ZQOLD(JL)
    ZTP1(JL,JK)=ZTOLD(JL)
    ZPRCADJ(JL)=ZQAD
    ZLCOND1(JL,JK)=ZLCOND1(JL,JK)+ZPRCADJ(JL)
  ENDDO

ELSE
  DO JL=KIDIA,KFDIA
    ZPRCADJ(JL)=PSUPSAT(JL,JK)
  ENDDO
ENDIF

!----------------------------------------------------------------------


!        3.8      CONVERSION OF CLOUD WATER INTO PRECIPITATION.
!                 CLOUD PHYSICS FOLLOWING H.SUNDQUIST (1988)
!                 FOR WARM CLOUDS AND MIXED WATER/ICE CLOUDS
!                 AND HEYMSFIELD AND DONNER(1990) FOR ICE CLOUDS.
!                 NOTE THAT WE DISTINGUISH ACTUAL CLOUD COVER
!                 AND FRACTIONAL COVER OF PRECIPITATION AREA.
!                 WE ASSUME THAT AT LOWEST MODEL LEVEL ALL CONDENSED
!                 CLOUD WATER IS CONVERTED INTO PRECIPITATION
!                 --------------------------------------------


!                 ACCOUNT FOR TRANSFER OF PRECIPITATION
!                 FROM CLOUDY TO CLEAR REGIONS AND VICE VERSA,
!                 CORRECT PRECIP FLUX AND ADL FOR ICE SEDIMENTATION
!                 AND SET LLFLAG
!                 -------------------------------------------------


  DO JL=KIDIA,KFDIA
    IF (LDFULLIMP) THEN
      LLFLAG(JL)=ZL(JL,JK) > RLMIN .AND.ZAMEAN(JL,JK) > ZEPSEC
    ELSE
      LLFLAG(JL)=ZL(JL,JK)+ZDL(JL,JK) > RLMIN .AND.ZAMEAN(JL,JK) > ZEPSEC
    ENDIF

!     calculate total cloud cover for use in cloud/precip overlap


    if (JK  >  1) then
      ztccm1=ztcc(jl)
      ZTCC(JL) = _ONE_ - (  (_ONE_-ZTCC(JL))*&
       &(_ONE_ - max(ZAMEAN(JL,JK),ZAMEAN(JL,JK-1)))/&
       &(_ONE_ - min(ZAMEAN(JL,JK-1),_ONE_-1.E-06_JPRB)) )
      zdtcc=ztcc(jl)-ztccm1
    else
      ZTCC(JL) = ZAMEAN(JL,JK)
      zdtcc=_ZERO_
    end if

!     calculate correction for ice sedimentation in overlapping cloud
!     affects both precip flux and precip area in cloudy sky and
!     ice tendency in current level

    IF (JK > 1) THEN

      if(zamean(jl,jk) > zepsec.and.zsedflx(jl) > _ZERO_.and.&
       &ztp1(jl,jk) <= rtice) then
        zaovlp=MIN(ZAMEAN(JL,jk)-zdtcc,ZAMEAN(JL,JK-1))
        zdl(jl,jk)=zdl(jl,jk)+zaovlp*zsedflx(jl)*ZDTGDP(JL)
        pfplsn(jl,jk)=pfplsn(jl,jk)-zaovlp*zsedflx(jl)
        pfplsn(jl,jk+1)=pfplsn(jl,jk)
      else
        zaovlp=_ZERO_
      endif

!      calculate clear-cloudy and cloudy-clear transitions of precip
!      following the overlap assumptions

      ZDACLDCLR=ZCOVPCLD(JL)-MIN(ZAMEAN(JL,JK)-zdtcc,ZCOVPCLD(JL))
      ZDPRECLDCLR=ZPRECLD(JL)*ZDACLDCLR/MAX(ZCOVPCLD(JL),ZEPSEC)
      ZDACLRCLD=MAX(_ZERO_,&
       &MIN(ZCOVPCLR(JL),ZAMEAN(JL,JK)-zdtcc-ZAMEAN(JL,JK-1)))
      ZDPRECLRCLD=ZPRECLR(JL)*ZDACLRCLD/MAX(ZCOVPCLR(JL),ZEPSEC)
      ZCOVPCLR(JL)=ZCOVPCLR(JL)+ZDACLDCLR-ZDACLRCLD
      ZCOVPCLD(JL)=ZCOVPCLD(JL)-ZDACLDCLR+ZDACLRCLD
      ZPRECLR(JL)=ZPRECLR(JL)+ZDPRECLDCLR-ZDPRECLRCLD
      ZPRECLD(JL)=ZPRECLD(JL)-ZDPRECLDCLR+ZDPRECLRCLD-zaovlp*zsedflx(jl)
      if(zprecld(jl) < zepsec) ZCOVPCLD(JL)=_ZERO_
    ENDIF
  enddo


!                 ADD IN ADJUSTMENT TERM
!                 ---------------------------------------------

  DO JL=KIDIA,KFDIA
    IF (ZPRCADJ(JL) > ZEPSEC) THEN
      ZDPR=ZPRCADJ(JL)/ZDTGDP(JL)
      ZPRECLD(JL)=ZPRECLD(JL)+ZAMEAN(JL,JK)*ZDPR
      ZPRECLR(JL)=ZPRECLR(JL)+(_ONE_-ZAMEAN(JL,JK))*ZDPR
      ZCOVPCLD(JL)=ZAMEAN(JL,JK)
      ZCOVPCLR(JL)=_ONE_-ZAMEAN(JL,JK)
      ZALFAW=FOEALFA(ZTP1(JL,JK))
      ZLCVPS(JL,JK)=ZLCVPS(JL,JK)+(_ONE_-ZALFAW)*ZPRCADJ(JL)
      ZLCVPR(JL,JK)=ZLCVPR(JL,JK)+ZALFAW*ZPRCADJ(JL)
      PFPLSN(JL,JK+1)=PFPLSN(JL,JK+1)+(_ONE_-ZALFAW)*ZDPR
      PFPLSL(JL,JK+1)=PFPLSL(JL,JK+1)+ZALFAW*ZDPR
    ENDIF
  enddo

!     1)         ICE CLOUDS: SEDIMENTATION OF ICE
!                --------------------------------

  DO JL=KIDIA,KFDIA
    IF (LDFULLIMP) THEN
      LLFLAG(JL)=ZL(JL,JK) > RLMIN .AND.ZAMEAN(JL,JK) > ZEPSEC
    ELSE
      LLFLAG(JL)=ZL(JL,JK)+ZDL(JL,JK) > RLMIN .AND.ZAMEAN(JL,JK) > ZEPSEC
    ENDIF
  ENDDO

  DO JL=KIDIA,KFDIA
    zsedflx(JL)=_ZERO_
    IF(ZTP1(JL,JK) <= RTICE) THEN
      ZPRCGEN=_ZERO_
      IF(LLFLAG(JL)) THEN

!  diagnose amount of small ice crystals 
!  (McFarquhar and Heymsfield, JAS  1 September 1997)
 
        IF (LDFULLIMP) THEN
          ZCLDOLD=ZLORIG(JL,JK)/MAX(ZAMEAN(JL,JK),ZEPSEC)
          ZC=ZDL(JL,JK)/MAX(ZAMEAN(JL,JK),ZEPSEC)
          ZRHO=PAP(JL,JK)/(RD*ZTP1(JL,JK))
          ZCLDSTAR=ZL(JL,JK)/MAX(ZAMEAN(JL,JK),ZEPSEC)
          zicegm3=1000._JPRB*ZRHO*ZCLDSTAR
        ELSE
          ZCLDOLD=ZL(JL,JK)/MAX(ZAMEAN(JL,JK),ZEPSEC)
          ZC=ZDL(JL,JK)/MAX(ZAMEAN(JL,JK),ZEPSEC)
          ZRHO=PAP(JL,JK)/(RD*ZTP1(JL,JK))
          zicegm3=1000._JPRB*ZRHO*(ZCLDOLD+ZC)
        ENDIF
        zsmicegm3=min(zicegm3,rasmice*(zicegm3**rbsmice))
        zalfasmice=zsmicegm3/zicegm3

!  calculate fall speed assuming small particles 
!  fall with formulation of Heymsfield and Donner (1990)

        ZVICE=3.29_JPRB*(zsmicegm3/1000._JPRB)**0.16_JPRB

!  large ice particles are removed as precip within 1 time-step
!  (note that because of numerical treatment only 1-1/e parts are
!  removed) and small ones follow the HD90 formulation


        ZD1=ZRHO*ZVICE*ZDTGDP(JL)
        zd2=_ONE_
        zd=zalfasmice*zd1+(_ONE_-zalfasmice)*zd2
        ZINT=EXP(-ZD)
        ZCLDNEW=ZCLDOLD*ZINT+ZC/ZD*(_ONE_-ZINT)
        ZCLDNEW=MAX(_ZERO_,ZCLDNEW)
        ZCLDNEW=MIN(RCLDMAX,ZCLDNEW)
        ZLSEDIM=MAX(_ZERO_,ZCLDOLD+ZC-ZCLDNEW)
        ZDL(JL,JK)=ZDL(JL,JK)-ZLSEDIM*ZAMEAN(JL,JK)
        PLSEDIM(JL,JK)=-ZLSEDIM*ZAMEAN(JL,JK)
        zsedflx(jl)=zalfasmice*ZLSEDIM/ZDTGDP(JL)
        ZPRCGEN=ZLSEDIM*ZAMEAN(JL,JK)
      ENDIF
      ZDPR=ZPRCGEN/ZDTGDP(JL)
      ZPRECLD(JL)=ZPRECLD(JL)+ZDPR
      IF(ZDPR > ZEPSEC.AND.ZCOVPCLD(JL) < ZAMEAN(JL,JK)) THEN
        ZCOVPCLD(JL)=ZAMEAN(JL,JK)
        if(ZCOVPCLD(JL)+ZCOVPCLR(JL) > _ONE_) then
          ZCOVPCLR(JL)=_ONE_-ZCOVPCLD(JL)
        endif
      endif
      ZLCVPS(JL,JK)=ZLCVPS(JL,JK)+ZPRCGEN
      PFPLSN(JL,JK+1)=PFPLSN(JL,JK+1)+ZDPR
    ENDIF
  ENDDO




!     2)          WARM CLOUDS AND MIXED WATER/ICE CLOUDS
!                 --------------------------------------

  DO JL=KIDIA,KFDIA
    IF(ZTP1(JL,JK) > RTICE) THEN
      ZPRCGEN=_ZERO_

      IF(LLFLAG(JL)) THEN

!           A) PARAMETERS FOR BERGERON-FINDEISEN PROCESS ( T < -5C )

        ZDT=MIN(RTBER-RTICE,MAX(RTBER-ZTP1(JL,JK),_ZERO_))
        ZCBF=_ONE_+RPRC2*SQRT(ZDT)
        ZZCO=ZCKCODT*ZCBF
        ZLCRIT=RCLCRIT/ZCBF

!           B) PARAMETERS FOR CLOUD COLLECTION BY RAIN DROPS

        ZPRECIP=ZPRECLD(JL)/MAX(ZEPSEC,ZCOVPCLD(JL))
        ZCFPR=_ONE_+RPRC1*SQRT(MAX(ZPRECIP,_ZERO_))*&
         &ZCOVPCLD(JL)/ZAMEAN(JL,JK) 
        ZZCO=ZZCO*ZCFPR
        ZLCRIT=ZLCRIT/ZCFPR

!           C) ANALYTIC INTEGRATION OF EQUATION FOR L

        IF (LDFULLIMP) THEN
          ZCLDOLD=ZLORIG(JL,JK)/MAX(ZAMEAN(JL,JK),ZEPSEC)
          ZC=ZDL(JL,JK)/MAX(ZAMEAN(JL,JK),ZEPSEC)
          ZCLDSTAR=ZL(JL,JK)/MAX(ZAMEAN(JL,JK),ZEPSEC)
          ZD=ZZCO*(_ONE_-EXP(-((ZCLDSTAR)/ZLCRIT)**2))
        ELSE
          ZCLDOLD=ZL(JL,JK)/MAX(ZAMEAN(JL,JK),ZEPSEC)
          ZC=ZDL(JL,JK)/MAX(ZAMEAN(JL,JK),ZEPSEC)
          ZD=ZZCO*(_ONE_-EXP(-((ZCLDOLD+ZC)/ZLCRIT)**2))
        ENDIF
        ZINT=EXP(-ZD)
        ZCLDNEW=ZCLDOLD*ZINT+ZC/ZD*(_ONE_-ZINT)
        ZCLDNEW=MAX(_ZERO_,ZCLDNEW)
        ZCLDNEW=MIN(RCLDMAX,ZCLDNEW)

!           D) CALCULATE PRECIPITATION RATES

        ZPR=(ZCLDOLD+ZC-ZCLDNEW)*ZAMEAN(JL,JK)
        IF(LDFULLIMP)THEN
          ZPR=MIN(ZPR,ZL(JL,JK))
        ELSE
          ZPR=MIN(ZPR,ZL(JL,JK)+ZDL(JL,JK))
        ENDIF
        ZPR=MAX(ZPR,_ZERO_)
        ZDL(JL,JK)=ZDL(JL,JK)-ZPR
        ZPRCGEN=ZPR
      ENDIF
      ZDPR=ZPRCGEN/ZDTGDP(JL)
      ZPRECLD(JL)=ZPRECLD(JL)+ZDPR
      IF(ZDPR > ZEPSEC.AND.ZCOVPCLD(JL) < ZAMEAN(JL,JK)) THEN
        ZCOVPCLD(JL)=ZAMEAN(JL,JK)
        if(ZCOVPCLD(JL)+ZCOVPCLR(JL) > _ONE_) then
          ZCOVPCLR(JL)=_ONE_-ZCOVPCLD(JL)
        endif
      endif
      ZALFAW=FOEALFA(ZTP1(JL,JK))
      ZLCVPR(JL,JK)=ZLCVPR(JL,JK)+ZALFAW*ZPRCGEN
      ZLCVPS(JL,JK)=ZLCVPS(JL,JK)+(_ONE_-ZALFAW)*ZPRCGEN
      PFPLSN(JL,JK+1)=PFPLSN(JL,JK+1)+(_ONE_-ZALFAW)*ZDPR
      PFPLSL(JL,JK+1)=PFPLSL(JL,JK+1)+ZALFAW*ZDPR
    ENDIF
  ENDDO

!----------------------------------------------------------------------


!        3.9      MELTING OF SNOW AND
!                 EVAPORATION OF RAIN/SNOW
!                 NOTE THAT QSAT CHANGES DUE TO MELTING
!                 -------------------------------------


  DO JL=KIDIA,KFDIA
    LLO1=PFPLSN(JL,JK+1) > _ZERO_.AND.ZTP1(JL,JK) > RTT
    IF(LLO1) THEN
      ZCONS1=ZCONS1A*(_ONE_+_HALF_*(ZTP1(JL,JK)-RTT))
      ZFAC=ZCONS1*(PAPH(JL,JK+1)-PAPH(JL,JK))*(ZCOVPCLD(JL)+ZCOVPCLR(JL))
      ZSNMLT=MIN(PFPLSN(JL,JK+1),ZFAC*(ZTP1(JL,JK)-RTT))
      ZSMELT(JL)=ZSNMLT*ZDTGDP(JL)
      PFPLSN(JL,JK+1)=PFPLSN(JL,JK+1)-ZSNMLT
      PFPLSL(JL,JK+1)=PFPLSL(JL,JK+1)+ZSNMLT
      PFPLSL(JL,JK+1)=MAX(_ZERO_,PFPLSL(JL,JK+1))
      PFPLSN(JL,JK+1)=MAX(_ZERO_,PFPLSN(JL,JK+1))
      IF(.NOT.LDFULLIMP)THEN
        ZTP1(JL,JK)=ZTP1(JL,JK)-RALFDCP*ZSMELT(JL)
        ZQS(JL,JK)=FOEEWM(ZTP1(JL,JK))/PAP(JL,JK)
        ZQS(JL,JK)=MIN(_HALF_,ZQS(JL,JK))
        ZQS(JL,JK)=ZQS(JL,JK)/(_ONE_-RETV*ZQS(JL,JK))
      ENDIF
    ENDIF
  ENDDO
  DO JL=KIDIA,KFDIA
    ZZRH=0.7_JPRB+0.3_JPRB*zcovpclr(jl)/MAX(ZEPSEC,_ONE_-ZAMEAN(JL,JK))
    zzrh=min(max(zzrh,_ZERO_),_ONE_)
    ZQE=(ZQP1(JL,JK)-ZAMEAN(JL,JK)*ZQS(JL,JK))/&
     &MAX(ZEPSEC,_ONE_-ZAMEAN(JL,JK))
    ZQE=MAX(_ZERO_,MIN(ZQE,ZQS(JL,JK)))
    LLO1=ZPRECLR(JL) > ZEPSEC.AND.ZQE < ZZRH*ZQS(JL,JK)
    IF(LLO1) THEN
      ZPROLD=ZPRECLR(JL)

!     calculate dqs/dT correction factor

      zalfaw=foealfa(ztp1(jl,jk))
      zfacw=r5les/((ztp1(jl,jk)-r4les)**2)
      zfaci=r5ies/((ztp1(jl,jk)-r4ies)**2)
      zfac=zalfaw*zfacw+(_ONE_-zalfaw)*zfaci
      zesdp=foeewm(ztp1(jl,jk))/pap(jl,jk)
      zcor=_ONE_/_ONE_-retv*zesdp
      zdqsdtemp=zfac*zcor*zqs(jl,jk)
      zcorqs=_ONE_+foeldcpm(ztp1(jl,jk))*zdqsdtemp

!     actual microphysics formula in zbeta

      zbeta=rg*rpecons*(SQRT(PAP(JL,JK)/&
       &PAPH(JL,KLEV+1))/5.09E-3_JPRB*zprold/&
       &MAX(ZCOVPCLR(JL),ZEPSEC))**0.5777_JPRB

!     implicit solution for evaporation

      zdenom=1+zbeta*ptsphy*zcorqs
      zdpr=zbeta*MAX(_ZERO_,ZQS(JL,JK)-ZQE)/zdenom*&
       &(PAPH(JL,JK+1)-PAPH(JL,JK))/rg

!     calculate limiter (only necessary if critical RH < 1. is applied)

      zcorqs=_ONE_+zzrh*foeldcpm(ztp1(jl,jk))*zdqsdtemp
      zdqlim=max(_ZERO_,(zzrh*zqs(jl,jk)-zqe)/zcorqs)
      zdprlim=zdqlim/zdtgdp(jl)

      ZDPR=MIN(ZDPR,zdprlim)
      ZDPR=ZCOVPCLR(JL)*ZDPR
      ZDPEVAP=MIN(ZDPR,ZPROLD)
      ZPRNEW=ZPRECLR(JL)-ZDPEVAP
      ZPFPTOT=PFPLSL(JL,JK+1)+PFPLSN(JL,JK+1)
      ZDPRSFL=ZDPEVAP*PFPLSL(JL,JK+1)*(_ONE_/ZPFPTOT)
      PFPLSL(JL,JK+1)=PFPLSL(JL,JK+1)-ZDPRSFL
      ZREVAP(JL)=ZDPRSFL*ZDTGDP(JL)
      ZDPSSFL=ZDPEVAP*PFPLSN(JL,JK+1)*(_ONE_/ZPFPTOT)
      PFPLSN(JL,JK+1)=PFPLSN(JL,JK+1)-ZDPSSFL
      ZSEVAP(JL)=ZDPSSFL*ZDTGDP(JL)
      ZPRECLR(JL)=ZPRNEW
      IF (ZPRECLR(JL) == _ZERO_) ZCOVPCLR(JL)=_ZERO_
    ENDIF
  ENDDO
!----------------------------------------------------------------------



!        4.0      UPDATE FIELDS OF L,A AND TENDENCIES OF T AND Q
!                 1. DUE TO CLOUD PROCESSES AND
!                 2. ENTRAINMENT PROCESSES (BUOYANCY + RADIATION)
!                        (NOTE IMPLICIT CALCUCLATION)
!                 -------------------------------------------------



  DO JL=KIDIA,KFDIA
    ZLNEW=ZLORIG(JL,JK)+ZDL(JL,JK)
    ZANEW=ZAORIG(JL,JK)+ZDA(JL,JK)
    LLO1=ZLNEW <= RLMIN.OR.ZANEW <= RAMIN.OR.&
     &(ZANEW > _ZERO_.AND.ZLNEW/MAX(ZANEW,RAMIN) > RCLDMAX)
    IF(LLO1) THEN
      ZLNEG(JL,JK)=-ZLNEW
      ZDA(JL,JK)=-ZAORIG(JL,JK)
      ZDL(JL,JK)=-ZLORIG(JL,JK)
      ZLADJ(JL,JK)=ZLNEW
    ENDIF
    IF(ZANEW > _ONE_) THEN
      ZDA(JL,JK)=_ONE_-ZAORIG(JL,JK)
    ENDIF
    ZDLSUM=ZLSCGE(JL,JK)+ZLCOND1(JL,JK)+ZLCOND2(JL,JK)&
     &-ZLEVAP(JL,JK)-ZLEROS(JL,JK)
    ZDQ=ZDLSUM-ZLADJ(JL,JK)-ZREVAP(JL)-ZSEVAP(JL)
    PTENQ(JL,JK)=PTENQ(JL,JK)-ZDQ*ZQTMST
    ZDT=FOELDCPM(ZTP1(JL,JK))*(ZDLSUM-ZLADJ(JL,JK))&
     &-RALVDCP*ZREVAP(JL)-RALSDCP*ZSEVAP(JL)-RALFDCP*ZSMELT(JL)&
     &+RALFDCP*ZLDEFR(JL)
    PTENT(JL,JK)=PTENT(JL,JK)+ZDT*ZQTMST
    PTENA(JL,JK)=PTENA(JL,JK)+ZDA(JL,JK)*ZQTMST
    ZALFAW=FOEALFA(ZTP1(JL,JK))

!     IF((PL(JL,JK)+PI(JL,JK)).GT.ZEPSEC) THEN
!        ZALFAOLD=PL(JL,JK)/(PL(JL,JK)+PI(JL,JK))
!     ELSE
!        ZALFAOLD=0.0
!     ENDIF
!     ZPHFLUX=(ZALFAW-ZALFAOLD)*(PL(JL,JK)+PI(JL,JK))
!     PTENL(JL,JK)=PTENL(JL,JK)+ZALFAW     *ZDL(JL,JK)*ZQTMST+
!    S             ZPHFLUX*ZQTMST
!     PTENI(JL,JK)=PTENI(JL,JK)+(1.-ZALFAW)*ZDL(JL,JK)*ZQTMST-
!    S             ZPHFLUX*ZQTMST

    IF( LDSLPHY ) THEN
      PLINEW(JL,JK)=ZLORIG(JL,JK)+ZDL(JL,JK)
      ZLNEW=    ZALFAW *(RSLWX*PLINEW(JL,JK)+(_ONE_-RSLWX)*PLIOLD(JL,JK))
      ZINEW=(_ONE_-ZALFAW)*(RSLWX*PLINEW(JL,JK)+(_ONE_-RSLWX)*PLIOLD(JL,JK))
    ELSE
      ZLINEW=ZLORIG(JL,JK)+ZDL(JL,JK)
      ZLNEW=    ZALFAW*ZLINEW
      ZINEW=(_ONE_-ZALFAW)*ZLINEW
    ENDIF
    IF(LCT) THEN
      PTENL(JL,JK)=(ZLNEW-PLORIG(JL,JK))*ZQTMST
      PTENI(JL,JK)=(ZINEW-PIORIG(JL,JK))*ZQTMST
    ELSEIF(LDFULLIMP)THEN
      PTENL(JL,JK)=PTENL(JL,JK)+(ZLNEW-PLORIG(JL,JK))*ZQTMST
      PTENI(JL,JK)=PTENI(JL,JK)+(ZINEW-PIORIG(JL,JK))*ZQTMST
    ELSE
      PTENL(JL,JK)=(ZLNEW-PL(JL,JK))*ZQTMST
      PTENI(JL,JK)=(ZINEW-PI(JL,JK))*ZQTMST
    ENDIF

  ENDDO

  DO JL=KIDIA,KFDIA
    IF(ZWENTR(JL) > _ZERO_) THEN
      ZSD=RCPD*ZTP1(JL,JK)+PGEO(JL,JK)
      ZSU=RCPD*ZTP1(JL,JK-1)+PGEO(JL,JK-1)
      LLO1=ZSU > ZSD+1.E3_JPRB.AND.ZQP1(JL,JK-1) < ZQP1(JL,JK)
      IF(LLO1) THEN

!        TRANSPORT OF CLOUD WATER

        ZGDPUP=RG/(PAPH(JL,JK)-PAPH(JL,JK-1))
        ZGDPDN=RG/(PAPH(JL,JK+1)-PAPH(JL,JK))
        ZDLTOP=ZLFLEN(JL)*ZGDPUP
        PTENQ(JL,JK-1)=PTENQ(JL,JK-1)+ZDLTOP
        PTENT(JL,JK-1)=PTENT(JL,JK-1)-FOELDCPM(ZTP1(JL,JK-1))*ZDLTOP

!        TRANSPORT OF S, Q, U AND V

        ZALFA=PTSPHY*ZWENTR(JL)*ZGDPUP
        ZBETA=PTSPHY*ZWENTR(JL)*ZGDPDN
        ZALFA1=ZALFA/(_ONE_+ZALFA)
        ZBETA1=ZBETA/(_ONE_+ZBETA)
        ZXAB=_ONE_/(_ONE_-ZALFA1*ZBETA1)
        Z1D1PA=ZXAB/(_ONE_+ZALFA)
        Z1D1PB=ZXAB/(_ONE_+ZBETA)
        ZSUNEW=ZSU*Z1D1PA+ZSD*ZALFA1*Z1D1PB
        ZSDNEW=ZSD*Z1D1PB+ZSU*ZBETA1*Z1D1PA
        ZQUNEW=ZQP1(JL,JK-1)*Z1D1PA+ZQS(JL,JK)*ZALFA1*Z1D1PB
        ZQDNEW=ZQS(JL,JK)*Z1D1PB+ZQP1(JL,JK-1)*ZBETA1*Z1D1PA
        ZUUNEW=PU(JL,JK-1)*Z1D1PA+PU(JL,JK)*ZALFA1*Z1D1PB
        ZUDNEW=PU(JL,JK)*Z1D1PB+PU(JL,JK-1)*ZBETA1*Z1D1PA
        ZVUNEW=PV(JL,JK-1)*Z1D1PA+PV(JL,JK)*ZALFA1*Z1D1PB
        ZVDNEW=PV(JL,JK)*Z1D1PB+PV(JL,JK-1)*ZBETA1*Z1D1PA
        ZACPDT=ZAMEAN(JL,JK)*ZQCPDT
        ZADT=ZAMEAN(JL,JK)*ZQTMST
        PTENT(JL,JK)=PTENT(JL,JK)+ZACPDT*(ZSDNEW-ZSD)
        PTENT(JL,JK-1)=PTENT(JL,JK-1)+ZACPDT*(ZSUNEW-ZSU)
        PTENQ(JL,JK)=PTENQ(JL,JK)+ZADT*(ZQDNEW-ZQS(JL,JK))
        PTENQ(JL,JK-1)=PTENQ(JL,JK-1)+ZADT*(ZQUNEW-ZQP1(JL,JK-1))
        PTENU(JL,JK)=PTENU(JL,JK)+ZADT*(ZUDNEW-PU(JL,JK))
        PTENU(JL,JK-1)=PTENU(JL,JK-1)+ZADT*(ZUUNEW-PU(JL,JK-1))
        PTENV(JL,JK)=PTENV(JL,JK)+ZADT*(ZVDNEW-PV(JL,JK))
        PTENV(JL,JK-1)=PTENV(JL,JK-1)+ZADT*(ZVUNEW-PV(JL,JK-1))
      ENDIF
    ENDIF
  ENDDO
!****************************************************************

!               END OF VERTICAL LOOP

!****************************************************************
ENDDO


! postprocessing of precipitation fraction

do jl=kidia,kfdia
  pcovptot(jl)=zcovpcld(jl)+zcovpclr(jl)
enddo

!----------------------------------------------------------------------

!        6.       FLUX COMPUTATIONS



DO JL=KIDIA,KFDIA
  PFSQLF(JL,1) =_ZERO_
  PFSQIF(JL,1) =_ZERO_
  PFCQLNG(JL,1)=_ZERO_
  PFCQNNG(JL,1)=_ZERO_
ENDDO

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA

    ZGDPH=-RG/(PAPH(JL,JK+1)-PAPH(JL,JK))*PTSPHY
    ZALFAW=FOEALFA(ZTP1(JL,JK))
    PFSQLF(JL,JK+1)=ZALFAW*(ZDL(JL,JK)-PLUDE(JL,JK))/ZGDPH+PFSQLF(JL,JK)
    PFSQIF(JL,JK+1)=(_ONE_-ZALFAW)*(ZDL(JL,JK)-PLUDE(JL,JK))/ZGDPH+&
     &PFSQIF(JL,JK)
    PFCQLNG(JL,JK+1)=ZALFAW*ZLNEG(JL,JK)/ZGDPH+PFCQLNG(JL,JK)
    PFCQNNG(JL,JK+1)=(_ONE_-ZALFAW)*ZLNEG(JL,JK)/ZGDPH+PFCQNNG(JL,JK)

  ENDDO
ENDDO

!---enthalpy flux due to precipitation

DO JK=1,KLEV+1
  DO JL=KIDIA,KFDIA
    PFHPSL(JL,JK)=-RLVTT*PFPLSL(JL,JK)
    PFHPSN(JL,JK)=-RLSTT*PFPLSN(JL,JK)
  ENDDO
ENDDO


!----------------------------------------------------------------------

RETURN
END SUBROUTINE CLOUDSC
