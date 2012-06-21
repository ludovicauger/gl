!OPTIONS XOPT(HSFUN)
      SUBROUTINE CLOUDSC
!---input
     &    (KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,
     &     PTSPHY,
     &     PT,       PQ,       PTENT,    PTENQ,
     &     PDTDIAB,  PHRSW,    PHRLW,
     &     PU,       PV,       PTENU,    PTENV,
     &     PVERVEL,  PAP,      PAPH,     PGEO,
     &     PGEOH,    LDCUM,    KCBOT,    KCTOP,   KTYPE,
     &     PLU,      PLUDE,    PMFU,     PMFD,
     &     LDLAND,       
     &     LDSC,     KBOTSC,   PQFLDIA,  PSFLDIA,
!---prognostoc fields
     &     PL,       PI,       PA,
     &     PTENL,    PTENI,    PTENA,
!---resulting fluxes
     &     PFSQLF,   PFSQIF ,  PFCQNNG,  PFCQLNG,
     &     PFPLSL,   PFPLSN,   PFHPSL,   PFHPSN )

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


      USE YOMCST   , ONLY : RG       ,RD       ,RCPD     ,RETV     ,
     &            RLVTT    ,RLSTT    ,RLMLT    ,RTT
      USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,
     &            RALVDCP  ,RALSDCP  ,RALFDCP  ,RTWAT    ,RTBER    ,
     &            RTICE    ,RTICECU
      USE YOECLDP  , ONLY : RAMID    ,RCLDIFF  ,RCLCRIT  ,RKCONV   ,
     &            RPRC1    ,RPRC2    ,RCLDMAX  ,RPECONS  ,RTAUMEL  ,
     &            RENTRTU  ,RENTRRA  ,RAMIN    ,RLMIN


      LOGICAL LLO1,LLO2,LLO3,LLO4
      LOGICAL LOH,LOM,LOL


!---input variables
      REAL     PT(KLON,KLEV),          PQ(KLON,KLEV),
     &         PAP(KLON,KLEV),         PAPH(KLON,KLEV+1),
     &         PGEO(KLON,KLEV),        PGEOH(KLON,KLEV+1),
     &         PTENT(KLON,KLEV),       PTENQ(KLON,KLEV),
     &         PU(KLON,KLEV),          PV(KLON,KLEV),
     &         PTENU(KLON,KLEV),       PTENV(KLON,KLEV),
     &         PVERVEL(KLON,KLEV)
      REAL     PDTDIAB(KLON,KLEV),
     &         PHRSW(KLON,KLEV),       PHRLW(KLON,KLEV)
      REAL     PLU(KLON,KLEV),         PLUDE(KLON,KLEV),
     &         PMFU(KLON,KLEV),        PMFD(KLON,KLEV)
      LOGICAL  LDLAND(KLON)
      REAL     PQFLDIA(KLON,KLEV+1),   PSFLDIA(KLON,KLEV+1)
      INTEGER  KCBOT(KLON),            KCTOP(KLON)
      INTEGER  KBOTSC(KLON),           KTYPE(KLON)
      LOGICAL  LDCUM(KLON),            LDSC(KLON)

!---prognostic variables 
      REAL     PL(KLON,KLEV),        PA(KLON,KLEV),
     &         PI(KLON,KLEV), 
     &         PTENL(KLON,KLEV),     PTENA(KLON,KLEV),
     &         PTENI(KLON,KLEV)

!---source terms for budget
      REAL     ZLCOND1(KLON,KLEV),     ZLCOND2(KLON,KLEV),
     &         ZLEVAP(KLON,KLEV),      ZLEROS(KLON,KLEV),
     &         ZLADJ(KLON,KLEV),       ZLSCGE(KLON,KLEV),
     &         ZDLFLEN(KLON,KLEV),     ZLCVPR(KLON,KLEV),
     &         ZLCVPS(KLON,KLEV),      PLSEDIM(KLON,KLEV)
!---fluxes for budget
      REAL     PFHPSL(KLON,KLEV+1),    PFHPSN(KLON,KLEV+1),
     &         PFPLSL(KLON,KLEV+1),    PFPLSN(KLON,KLEV+1),
     &         PFSQLF(KLON,KLEV+1),    PFSQIF(KLON,KLEV+1),
     &         PFCQLNG(KLON,KLEV+1),   PFCQNNG(KLON,KLEV+1)

!---local fields
      REAL     ZQS(KLON,KLEV),         ZLCLD(KLON),
     &         ZAMEAN(KLON),           ZACOND(KLON),
     &         ZAEVAP(KLON),
     &         ZAEROS(KLON),
     &         ZADETR(KLON),
     &         ZASCGE(KLON),
     &         ZREVAP(KLON),           ZSEVAP(KLON),
     &         ZDPREC(KLON),           ZSMELT(KLON),
     &         ZPREC(KLON),            ZPRCADJ(KLON),
     &         ZCOVPC(KLON),           ZDQSDT(KLON),
     &         ZTOLD(KLON),            ZQOLD(KLON),
     &         ZQMDL(KLON),            ZPP(KLON),
     &         ZDTGDP(KLON),           ZTRPAUS(KLON)
      REAL     ZDTFORC(KLON),          ZDTDIAB(KLON)
      REAL     ZTP1(KLON,KLEV),        ZQP1(KLON,KLEV)
      REAL     ZBUOINT(KLON),          ZWENTR(KLON),
     &         ZSFLEN(KLON),           zldefr(klon),
     &         ZLFLEN(KLON),           
     &         ZLUSC(KLON),            ZSUMDP(KLON)
      REAL     ZALUDEM(KLON),          ZACONDM(KLON),
     &         ZASCGEM(KLON),          ZAEVAPM(KLON),
     &         ZAEROSM(KLON),          ZLDIFDT(KLON,KLEV)
!---for flux calculation
      REAL     ZQTORIG(KLON,KLEV),      ZTTORIG(KLON,KLEV),
     &         ZUTORIG(KLON,KLEV),      ZVTORIG(KLON,KLEV)
      REAL     ZDL(KLON,KLEV),          ZDA(KLON,KLEV)
      REAL     ZL(KLON,KLEV),           ZA(KLON,KLEV)
      REAL     ZLNEG(KLON,KLEV)
      LOGICAL  LLFLAG(KLON)

!DIR$ VFUNCTION EXPHF
#include "fcttre.h"
!----------------------------------------------------------------------


!        0.    SAVE TENDENCIES FOR FLUX CALCULATIONS,
!              INITIALIZE SOURCE TERMS AND CHECK A AND L
!              FOR MINIMUM LIMITS


      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          ZL(JL,JK)=PL(JL,JK)+PI(JL,JK)+PTSPHY*(PTENL(JL,JK)+PTENI(JL,
     &     JK))
          ZA(JL,JK)=PA(JL,JK)+PTSPHY*PTENA(JL,JK)
          ZTP1(JL,JK)=PT(JL,JK)+PTSPHY*PTENT(JL,JK)
          ZQP1(JL,JK)=PQ(JL,JK)+PTSPHY*PTENQ(JL,JK)
          ZQP1(JL,JK)=MAX(ZQP1(JL,JK),0.)
          ZTTORIG(JL,JK)=PTENT(JL,JK)
          ZQTORIG(JL,JK)=PTENQ(JL,JK)
          ZUTORIG(JL,JK)=PTENU(JL,JK)
          ZVTORIG(JL,JK)=PTENV(JL,JK)
          ZDL(JL,JK)=0.
          ZDA(JL,JK)=0.
          ZLCOND1(JL,JK)=0.
          ZLCOND2(JL,JK)=0.
          ZLEVAP(JL,JK)=0.
          ZLEROS(JL,JK)=0.
          ZLADJ(JL,JK)=0.
          ZLSCGE(JL,JK)=0.
          ZDLFLEN(JL,JK)=0.
          ZLCVPR(JL,JK)=0.
          ZLCVPS(JL,JK)=0.
          PLSEDIM(JL,JK)=0.
          IF(.NOT.LDCUM(JL)) THEN
            PLUDE(JL,JK)=0.
            PMFU(JL,JK)=0.
            PMFD(JL,JK)=0.
          ENDIF
          IF(ZA(JL,JK).LT.RAMIN.OR.ZL(JL,JK).LT.RLMIN) THEN
            ZDL(JL,JK)=-ZL(JL,JK)
            ZDA(JL,JK)=-ZA(JL,JK)
            ZA(JL,JK)=0.
            ZL(JL,JK)=0.
          ENDIF
          IF(ZA(JL,JK).GT.1.) THEN
            ZDA(JL,JK)=1.-ZA(JL,JK)
            ZA(JL,JK)=1.
          ENDIF
          ZLNEG(JL,JK)=0.0
        ENDDO
      ENDDO


!----------------------------------------------------------------------



!        1.       CONSTANTS AND PARAMETERS
!                 CALCULATE L IN UPDRAFTS OF BL-CLOUDS
!                 SPECIFY QS, P/PS FOR TROPOPAUSE (FOR C2)
!                 AND INITIALIZE VARIABLES
!                 -----------------------------------




      ZQTMST=1./PTSPHY
      ZCPDG=RCPD/RG
      ZQCP=1./RCPD
      ZQCPDT=1./(RCPD*PTSPHY)
      ZGDCP=RG/RCPD
      ZRDCP=RD/RCPD
      ZCONS1A=RCPD/(RLMLT*RG*RTAUMEL)
      ZCONS2=1./(RG*PTSPHY)
      ZCONS3=0.5*RCPD*RETV
      ZEPSEC=1.E-10
      ZCKCODT=RKCONV*PTSPHY
!--weighting factor for LW heating rate      
!      ZMAGIC=0.5
      ZMAGIC=1.

      DO JL=KIDIA,KFDIA
        IF(LDCUM(JL)) LDSC(JL)=.FALSE.
        IF(LDSC(JL)) THEN
          IK=KBOTSC(JL)-1
          ZQPH=1./PAP(JL,IK)
          ZQADIAB=ZQP1(JL,KLEV)
          ZTADIAB=(RCPD*ZTP1(JL,KLEV)+PGEO(JL,KLEV)-PGEO(JL,IK))*ZQCP
          ZQSAT=FOEEWM(ZTADIAB)*ZQPH
          ZCOR=1./(1.-RETV*ZQSAT)
          ZQSAT=ZQSAT*ZCOR
          ZCOND=(ZQADIAB-ZQSAT)/(1.+ZQSAT*ZCOR*FOEDEM(ZTADIAB))
          ZTNEW=ZTADIAB+FOELDCPM(ZTADIAB)*ZCOND
          ZQSAT=FOEEWM(ZTNEW)*ZQPH
          ZCOR=1./(1.-RETV*ZQSAT)
          ZQSAT=ZQSAT*ZCOR
          ZLUSC(JL)=ZQADIAB-ZQSAT
          IF(ZLUSC(JL).LE.1.E-10) LDSC(JL)=.FALSE.
        ENDIF
      ENDDO

      DO JL=KIDIA,KFDIA
        ZTRPAUS(JL)=0.1
      ENDDO
      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          ZLDIFDT(JL,JK)=RCLDIFF*PTSPHY
          IF(KTYPE(JL).EQ.2..AND.PLUDE(JL,JK).GT.0.)
     &     ZLDIFDT(JL,JK)=5.*ZLDIFDT(JL,JK)
          ZQS(JL,JK)=FOEEWM(ZTP1(JL,JK))/PAP(JL,JK)
          ZQS(JL,JK)=MIN(0.5,ZQS(JL,JK))
          ZQS(JL,JK)=ZQS(JL,JK)/(1.-RETV*ZQS(JL,JK))
        ENDDO
      ENDDO
      DO JK=1,KLEV-1
        DO JL=KIDIA,KFDIA
          ZSIG=PAP(JL,JK)/PAPH(JL,KLEV+1)
          LLO1=ZSIG.GT.0.1.AND.ZSIG.LT.0.4.AND.
     &     ZTP1(JL,JK).GT.ZTP1(JL,JK+1)
          IF(LLO1) THEN
            ZTRPAUS(JL)=ZSIG
          ENDIF
        ENDDO
      ENDDO

      DO JL=KIDIA,KFDIA
        ZPREC(JL)=0.
        ZCOVPC(JL)=0.
        ZALUDEM(JL)=0.
        ZACONDM(JL)=0.
        ZASCGEM(JL)=0.
        ZAEVAPM(JL)=0.
        ZAEROSM(JL)=0.
        IF(.NOT.LDSC(JL)) ZLUSC(JL)=0.
        PFPLSL(JL,1)=0.
        PFPLSN(JL,1)=0.
      ENDDO

!----------------------------------------------------------------------



!        2.       CALCULATE VERTICAL INTEGRATED BUOYANCY FLUXES IN
!                 CONVECTIVE BOUNDARY LAYER FOR TOP ENTRAINMENT IN SC
!                 ---------------------------------------------------



      DO JL=KIDIA,KFDIA
        ZBUOINT(JL)=-(PAPH(JL,KLEV+1)-PAP(JL,KLEV))*
     &   (PSFLDIA(JL,KLEV+1)+RCPD*ZTP1(JL,KLEV)*RETV*PQFLDIA(JL,KLEV+1))
        ZSUMDP(JL)=PAPH(JL,KLEV+1)-PAP(JL,KLEV)
      ENDDO
      DO JK=KLEV,2,-1
        DO JL=KIDIA,KFDIA
          LLO1=LDSC(JL).AND.JK.GE.KBOTSC(JL)
          IF(LLO1) THEN
            ZBUOINT(JL)=ZBUOINT(JL)-(PAP(JL,JK)-PAP(JL,JK-1))*
     &       (PSFLDIA(JL,JK)+RCPD*0.5*(ZTP1(JL,JK)+ZTP1(JL,JK-1))*
     &       RETV*PQFLDIA(JL,JK))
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
          ZLCLD(JL)=0.
          ZPRCADJ(JL)=0.
          ZREVAP(JL)=0.
          ZSEVAP(JL)=0.
          ZACOND(JL)=0.
          ZAEROS(JL)=0.
          ZAEVAP(JL)=0.
          ZADETR(JL)=0.
          ZASCGE(JL)=0.
          ZDPREC(JL)=0.
          ZSMELT(JL)=0.
          ZSMELT(JL)=0.
          ZAMEAN(JL)=0.
          ZWENTR(JL)=0.
          ZSFLEN(JL)=0.
          ZLFLEN(JL)=0.
          ZDTFORC(JL)=0.
          ZDTDIAB(JL)=0.
          ZDTGDP(JL)=PTSPHY*RG/(PAPH(JL,JK+1)-PAPH(JL,JK))
          ZLCLD(JL)=ZL(JL,JK)/MAX(ZA(JL,JK),ZEPSEC)
        ENDDO
!----------------------------------------------------------------------


!        3.1      DETRAINMENT OF CLOUD AIR FROM CONVECTIVE UPDRAFTS
!                 -------------------------------------------------


        IF(JK.LT.KLEV) THEN
          DO JL=KIDIA,KFDIA
            PLUDE(JL,JK)=PLUDE(JL,JK)*ZDTGDP(JL)
            LLO1=LDCUM(JL).AND.PLUDE(JL,JK).GT.RLMIN.AND.PLU(JL,JK+1)
     &       .GT.ZEPSEC
            IF(LLO1) THEN
              ZADETR(JL)=PLUDE(JL,JK)/PLU(JL,JK+1)
            ELSE
              PLUDE(JL,JK)=0.
            ENDIF

!     freezing of detrained water because of different
!     mixed phase in convection

            zalfacu=foealfcu(ztp1(jl,jk))
            zalfals=foealfa(ztp1(jl,jk))
            zldefr(jl)=max((zalfacu-zalfals),0.)*plude(jl,jk)

!     update temperature and qs

            if(zldefr(jl).gt.rlmin) then
              ztp1(jl,jk)=ztp1(jl,jk)+ralfdcp*zldefr(jl)
              ZQS(JL,JK)=FOEEWM(ZTP1(JL,JK))/PAP(JL,JK)
              ZQS(JL,JK)=MIN(0.5,ZQS(JL,JK))
              ZQS(JL,JK)=ZQS(JL,JK)/(1.-RETV*ZQS(JL,JK))
            endif

          ENDDO
        ENDIF
!----------------------------------------------------------------------


!        3.2      ENTRAINMENT VELOCITY DUE TO LW-RADIATIVE COOLING
!                 ------------------------------------------------


        IF(JK.GT.1) THEN
          DO JL=KIDIA,KFDIA
            LLO1=ZA(JL,JK).GT.0..AND.ZA(JL,JK-1).EQ.0.
            IF(LLO1) THEN
              ZWENTR(JL)=-RENTRRA*ZMAGIC*PHRLW(JL,JK)
     &         *(PGEOH(JL,JK)-PGEOH(JL,JK+1))*ZCPDG
              ZWENTR(JL)=MAX(0.,ZWENTR(JL))
            ENDIF
          ENDDO
        ENDIF
!----------------------------------------------------------------------


!        3.3    GENERATION OF CLOUDS AT TOP OF CONVECTIVE BOUNDARY LAYER
!               --------------------------------------------------------


        IF(JK.LT.KLEV) THEN
          DO JL=KIDIA,KFDIA
            IK=KBOTSC(JL)-1
            LLFLAG(JL)=LDSC(JL).AND.JK.EQ.IK
            IF(LLFLAG(JL)) THEN
              ZQK=MIN(ZQP1(JL,JK),ZQS(JL,JK))
              ZQKLEV=MIN(ZQP1(JL,KLEV),ZQS(JL,KLEV))
              ZDQBASE=ZQKLEV-
     &         ((1.-ZA(JL,JK))*ZQK+ZA(JL,JK)*(ZQS(JL,JK)+ZLCLD(JL)))
              LLO2=ZDQBASE.GT.1.E-6.AND.PQFLDIA(JL,JK+1).LT.0.
     &         .AND.ZQK.GT.0.2*ZQS(JL,JK)
              IF(LLO2) THEN
                ZMFLBAS=-PQFLDIA(JL,JK+1)/ZDQBASE
                ZLSCGE(JL,JK)=ZMFLBAS*ZDTGDP(JL)
                ZASCGE(JL)=ZMFLBAS*ZDTGDP(JL)
                ZLSCGE(JL,JK)=MIN(ZLSCGE(JL,JK),
     &           0.5*ZQP1(JL,IK)/MAX(ZLUSC(JL),ZEPSEC))
                ZASCGE(JL)=MIN(ZASCGE(JL),1.)
              ENDIF
              LLO1=ZA(JL,JK).GT.0..AND.ZA(JL,JK-1).EQ.0.
              IF(LLO1) THEN
                ZWENTR(JL)=ZWENTR(JL)+RENTRTU*ZBUOINT(JL)
                ZWENTR(JL)=MAX(0.,ZWENTR(JL))
              ENDIF
            ENDIF
          ENDDO
        ENDIF
        DO JL=KIDIA,KFDIA
          LLO1=ZWENTR(JL).GT.0.
          IF(LLO1) THEN
            ZSD=RCPD*ZTP1(JL,JK)+PGEO(JL,JK)
            ZSU=RCPD*ZTP1(JL,JK-1)+PGEO(JL,JK-1)
            ZDSV=ZSU-ZSD+ZCONS3*(ZTP1(JL,JK-1)+ZTP1(JL,JK))*
     &                           (ZQP1(JL,JK-1)-ZQP1(JL,JK))
            LLO2=ZDSV.GT.ZEPSEC.AND.ZQP1(JL,JK-1).LT.0.9*ZQS(JL,JK-1)
            IF(LLO2) THEN
              ZWENTR(JL)=ZWENTR(JL)/ZDSV
              ZWENTR(JL)=MIN(1.,ZWENTR(JL))
              ZRHO=PAP(JL,JK)/(RD*ZTP1(JL,JK))
              ZWENTR(JL)=ZRHO*ZWENTR(JL)
              ZSFLEN(JL)=-ZWENTR(JL)*MAX(0.,ZSU-ZSD)
              ZLFLEN(JL)= ZWENTR(JL)*ZL(JL,JK)
              ZDLFLEN(JL,JK)=ZLFLEN(JL)*ZDTGDP(JL)
            ELSE
              ZWENTR(JL)=0.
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
          IF(ZLCLD(JL).GT.ZEPSEC) THEN
            ZE=ZLDIFDT(JL,JK)*MAX(ZQS(JL,JK)-ZQP1(JL,JK),0.)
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
          ZMFDN=0.
          IF(JK.LT.KLEV) ZMFDN=PMFU(JL,JK+1)+PMFD(JL,JK+1)
          ZWTOT=PVERVEL(JL,JK)+0.5*RG*(PMFU(JL,JK)+PMFD(JL,JK)+ZMFDN)
          IF(PMFU(JL,JK).GT.0..AND.ZWTOT.LT.0.) ZWTOT=0.
          ZWTOT=MIN(ZDPMXDT,MAX(-ZDPMXDT,ZWTOT))
          ZDTFLEN=-ZSFLEN(JL)*ZDTGDP(JL)
          ZZZDT=PDTDIAB(JL,JK)+PHRSW(JL,JK)+ZMAGIC*PHRLW(JL,JK)
          ZDTDIAB(JL)=MIN(ZDPMXDT*ZDTDP,MAX(-ZDPMXDT*ZDTDP,ZZZDT))
     &     *PTSPHY+ZDTFLEN*ZQCP+RALFDCP*ZLDEFR(JL)
          ZDTFORC(JL)=ZDTDP*ZWTOT*PTSPHY+ZDTDIAB(JL)
          ZQOLD(JL)=ZQS(JL,JK)
          ZTOLD(JL)=ZTP1(JL,JK)
          ZTP1(JL,JK)=ZTP1(JL,JK)+ZDTFORC(JL)
          ZPP(JL)=PAP(JL,JK)
          LLFLAG(JL)=.TRUE.
        ENDDO

        IK=JK
        ICALL=4
        CALL CUADJTQ
     &   (KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,     
     &   IK,
     &   ZPP,      ZTP1,       ZQS,      LLFLAG,   ICALL)

        DO JL=KIDIA,KFDIA
          ZDQSDT(JL)=ZQS(JL,JK)-ZQOLD(JL)
          ZQS(JL,JK)=ZQOLD(JL)
          ZTP1(JL,JK)=ZTOLD(JL)
        ENDDO

!                 ZDQSDT(JL) > 0:  EVAPORATION OF CLOUDS
!                 NOTE: THIS PROCESS DECREASES CLW CONTENT
!                       BUT LEAVES CLOUD AREA UNCHANGED
!                 ----------------------------------------

        DO JL=KIDIA,KFDIA
          ZLEVAP(JL,JK)=MAX(ZDQSDT(JL),0.)
          ZLEVAP(JL,JK)=MIN(ZLEVAP(JL,JK),ZLCLD(JL))
        ENDDO

!                 ZDQSDT(JL) < 0: FORMATION OF CLOUDS
!                 (1) INCREASE OF LWC IN EXISTING CLOUDS
!                 --------------------------------------

        DO JL=KIDIA,KFDIA
          LLO1=ZA(JL,JK).GT.ZEPSEC.AND.ZDQSDT(JL).LE.-RLMIN
          IF(LLO1) THEN
            ZLCOND1(JL,JK)=-ZDQSDT(JL)
            IF(ZA(JL,JK).GT.0.99) THEN
              ZCOR=1./(1.-RETV*ZQS(JL,JK))
              ZCDMAX=(ZQP1(JL,JK)-ZQS(JL,JK))/
     &         (1.+ZCOR*ZQS(JL,JK)*FOEDEM(ZTP1(JL,JK)))
            ELSE
              ZCDMAX=(ZQP1(JL,JK)-ZA(JL,JK)*ZQS(JL,JK))/ZA(JL,JK)
            ENDIF
            ZLCOND1(JL,JK)=MAX(MIN(ZLCOND1(JL,JK),ZCDMAX),0.)
          ENDIF
        ENDDO

!                 ZDQSDT(JL) < 0: FORMATION OF CLOUDS
!                 (2) GENERATION OF NEW CLOUDS (DA/DT>0)
!                 --------------------------------------

        DO JL=KIDIA,KFDIA
          LLO2=ZDQSDT(JL).LE.-RLMIN.AND.JK.LE.KBOTSC(JL)-1
          IF(LLO2) THEN
            ZRHC=RAMID
            ZSIGK=PAP(JL,JK)/PAPH(JL,KLEV+1)
            IF(ZSIGK.GT.0.8) THEN
              ZRHC=RAMID+(1.-RAMID)*((ZSIGK-0.8)/0.2)**2
            ENDIF
            ZBOTT=ZTRPAUS(JL)+0.2
            IF(ZSIGK.LT.ZBOTT) THEN
              ZRHC=RAMID+(1.-RAMID)*MIN(((ZBOTT-ZSIGK)/0.2)**2,1.)
            ENDIF
            LLO3=ZQP1(JL,JK).GE.ZRHC*ZQS(JL,JK)
            IF(LLO3) THEN
              ZACOND(JL)=-ZDQSDT(JL)/
     &         MAX(ZQS(JL,JK)-ZQP1(JL,JK),ZEPSEC)
              ZACOND(JL)=MIN(ZACOND(JL),1.)
              ZLCOND2(JL,JK)=-ZDQSDT(JL)
              ZLCOND2(JL,JK)=MIN(ZLCOND2(JL,JK),
     &         (ZQP1(JL,JK)-ZA(JL,JK)*ZQS(JL,JK))/
     &         MAX(ZACOND(JL),ZEPSEC))
              ZLCOND2(JL,JK)=MAX(ZLCOND2(JL,JK),0.)
              IF(ZLCOND2(JL,JK).EQ.0.) ZACOND(JL)=0.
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
          ZINT=EXP(-(ZAA+ZB))
          ZANEW=MIN(1.,ZAA/MAX(ZAA+ZB,ZEPSEC))*(1.-ZINT)+ZA(JL,JK)*ZINT
          ZANEW=MIN(1.,MAX(0.,ZANEW))
          ZDA(JL,JK)=ZANEW-ZA(JL,JK)
          ZAMEAN(JL)=0.5*(ZANEW+ZA(JL,JK))
        ENDDO
        DO JL=KIDIA,KFDIA
          ZADETR(JL)=(1.-ZAMEAN(JL))*ZADETR(JL)
          ZASCGE(JL)=(1.-ZAMEAN(JL))*ZASCGE(JL)
          ZACOND(JL)=(1.-ZAMEAN(JL))*ZACOND(JL)
          ZAEROS(JL)=ZAMEAN(JL)*ZAEROS(JL)
          ZALUDEM(JL)=MAX(ZALUDEM(JL),ZADETR(JL))
          ZASCGEM(JL)=MAX(ZASCGEM(JL),ZASCGE(JL))
          ZACONDM(JL)=MAX(ZACONDM(JL),ZACOND(JL))
          ZAEROSM(JL)=MAX(ZAEROSM(JL),ZAEROS(JL))
        ENDDO
        DO JL=KIDIA,KFDIA
          ZLSCGE(JL,JK)=ZLSCGE(JL,JK)*(ZLUSC(JL)-ZA(JL,JK)*ZLCLD(JL))
          IF(ZLSCGE(JL,JK).LT.RLMIN) ZLSCGE(JL,JK)=0.
          ZLCOND1(JL,JK)=ZA(JL,JK)*ZLCOND1(JL,JK)
          IF(ZLCOND1(JL,JK).LT.RLMIN) ZLCOND1(JL,JK)=0.
          ZDACOND=(1.-(1.-ZA(JL,JK))*EXP(-ZACOND(JL)))-ZA(JL,JK)
          ZLCOND2(JL,JK)=ZDACOND*ZLCOND2(JL,JK)
          IF(ZLCOND2(JL,JK).LT.RLMIN) ZLCOND2(JL,JK)=0.
          ZDLFLEN(JL,JK)=MIN(ZDLFLEN(JL,JK),ZL(JL,JK))
          ZLEROS(JL,JK)=MIN(ZA(JL,JK)*ZLEROS(JL,JK),ZL(JL,JK)
     &     -ZDLFLEN(JL,JK))
          ZLEVAP(JL,JK)=MIN(ZA(JL,JK)*ZLEVAP(JL,JK),ZL(JL,JK)
     &     -ZDLFLEN(JL,JK)-ZLEROS(JL,JK))
          ZDL(JL,JK)=ZDL(JL,JK)+PLUDE(JL,JK)+ZLSCGE(JL,JK)
     &     +ZLCOND1(JL,JK)+ZLCOND2(JL,JK)-ZLEVAP(JL,JK)
     &     -ZLEROS(JL,JK)-ZDLFLEN(JL,JK)
          LLO1=ZL(JL,JK)+ZDL(JL,JK).LE.RLMIN
          IF(LLO1) THEN
            ZDL(JL,JK)=-ZL(JL,JK)
            ZAEVAP(JL)=MAX(0.,ZA(JL,JK)+ZDA(JL,JK))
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


        DO JL=KIDIA,KFDIA
          ZZDL=(ZLSCGE(JL,JK)+ZLCOND1(JL,JK)+ZLCOND2(JL,JK)
     &     -ZLEVAP(JL,JK)-ZLEROS(JL,JK))
          ZQOLD(JL)=ZQP1(JL,JK)
          ZTOLD(JL)=ZTP1(JL,JK)
          ZQMDL(JL)=ZQP1(JL,JK)-ZZDL
          ZQP1(JL,JK)=ZQP1(JL,JK)-ZZDL
          ZTP1(JL,JK)=ZTP1(JL,JK)+FOELDCPM(ZTP1(JL,JK))*ZZDL
          ZPP(JL)=PAP(JL,JK)
          LLFLAG(JL)=.TRUE.
        ENDDO

        IK=JK
        ICALL=4
        CALL CUADJTQ
     &   (KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,     
     &   IK,
     &   ZPP,      ZTP1,       ZQP1,       LLFLAG,   ICALL)

        DO JL=KIDIA,KFDIA
          ZZDQAD=MAX(ZQMDL(JL)-ZQP1(JL,JK),0.)
          ZQP1(JL,JK)=ZQOLD(JL)
          ZTP1(JL,JK)=ZTOLD(JL)
          ZPRCADJ(JL)=ZZDQAD
          ZLCOND1(JL,JK)=ZLCOND1(JL,JK)+ZPRCADJ(JL)
        ENDDO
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



!                 SET FRACTIONAL COVER FOR PRECIPITATING CLOUDS
!                 ---------------------------------------------

        DO JL=KIDIA,KFDIA
          LLFLAG(JL)=ZL(JL,JK)+ZDL(JL,JK).GT.0..AND.ZAMEAN(JL).GT.ZEPSEC
          LLO1=LLFLAG(JL).AND.ZCOVPC(JL).EQ.0.
          IF(LLO1) THEN
            ZCOVPC(JL)=ZAMEAN(JL)
          ENDIF
        ENDDO


!     1)         ICE CLOUDS: SEDIMENTATION OF ICE
!                --------------------------------


        DO JL=KIDIA,KFDIA
          IF(ZTP1(JL,JK).LE.RTICE) THEN
            ZPRCGEN=0.
            IF(LLFLAG(JL)) THEN
              ZCLDOLD=ZL(JL,JK)/MAX(ZAMEAN(JL),ZEPSEC)
              ZC=ZDL(JL,JK)/MAX(ZAMEAN(JL),ZEPSEC)
              ZRHO=PAP(JL,JK)/(RD*ZTP1(JL,JK))
              ZVICE=3.29*(ZRHO*(ZCLDOLD+ZC))**0.16
              ZD=ZRHO*ZVICE*ZDTGDP(JL)
              ZINT=EXP(-ZD)
              ZCLDNEW=ZCLDOLD*ZINT+ZC/ZD*(1.-ZINT)
              ZCLDNEW=MAX(0.,ZCLDNEW)
              ZCLDNEW=MIN(RCLDMAX,ZCLDNEW)
              ZLSEDIM=MAX(0.,ZCLDOLD+ZC-ZCLDNEW)
              ZDL(JL,JK)=ZDL(JL,JK)-ZLSEDIM*ZAMEAN(JL)
              PLSEDIM(JL,JK)=-ZLSEDIM*ZAMEAN(JL)
              IF(JK.LT.KLEV) THEN
                IF(ZL(JL,JK+1).GT.0.) THEN
                  ZDCLLD=ZLSEDIM*MIN(ZAMEAN(JL),ZA(JL,JK+1))
                  ZDL(JL,JK+1)=ZDCLLD*
     &             (PAPH(JL,JK+1)-PAPH(JL,JK))/(PAPH(JL,JK+2)-
     &             PAPH(JL,JK+1))
                  ZPRCGEN=ZLSEDIM*MAX(0.,ZAMEAN(JL)-ZA(JL,JK+1))
                ELSE
                  ZPRCGEN=ZLSEDIM*ZAMEAN(JL)
                ENDIF
              ELSE
                ZPRCGEN=ZLSEDIM*ZAMEAN(JL)
              ENDIF
            ENDIF
            ZDPREC(JL)=(ZPRCGEN+ZPRCADJ(JL))/ZDTGDP(JL)
            ZPREC(JL)=ZPREC(JL)+ZDPREC(JL)
            ZLCVPS(JL,JK)=ZPRCGEN+ZPRCADJ(JL)
            PFPLSN(JL,JK+1)=PFPLSN(JL,JK+1)+ZDPREC(JL)
          ENDIF
        ENDDO




!     2)          WARM CLOUDS AND MIXED WATER/ICE CLOUDS
!                 --------------------------------------

        DO JL=KIDIA,KFDIA
          IF(ZTP1(JL,JK).GT.RTICE) THEN
            ZPRCGEN=0.
            LLO1=LLFLAG(JL).AND.ZCOVPC(JL).GT.ZEPSEC
            IF(LLO1) THEN

!           A) PARAMETERS FOR BERGERON-FINDEISEN PROCESS ( T < -5C )

              ZDT=MIN(RTBER-RTICE,MAX(RTBER-ZTP1(JL,JK),0.))
              ZCBF=1.+RPRC2*SQRT(ZDT)
              ZZCO=ZCKCODT*ZCBF
              ZLCRIT=RCLCRIT/ZCBF

!           B) PARAMETERS FOR CLOUD COLLECTION BY RAIN DROPS

              ZPRECIP=(PFPLSL(JL,JK+1)+PFPLSN(JL,JK+1))/ZCOVPC(JL)
              ZCFPR=1.+RPRC1*SQRT(MAX(ZPRECIP,0.))
              ZZCO=ZZCO*ZCFPR
              ZLCRIT=ZLCRIT/ZCFPR

!           C) ANALYTIC INTEGRATION OF EQUATION FOR L

              ZCLDOLD=ZL(JL,JK)/MAX(ZAMEAN(JL),ZEPSEC)
              ZC=ZDL(JL,JK)/MAX(ZAMEAN(JL),ZEPSEC)
              ZD=ZZCO*(1.-EXP(-((ZCLDOLD+ZC)/ZLCRIT)**2))
              ZINT=EXP(-ZD)
              ZCLDNEW=ZCLDOLD*ZINT+ZC/ZD*(1.-ZINT)
              ZCLDNEW=MAX(0.,ZCLDNEW)
              ZCLDNEW=MIN(RCLDMAX,ZCLDNEW)

!           D) CALCULATE PRECIPITATION RATES

              ZPR=(ZCLDOLD+ZC-ZCLDNEW)*ZAMEAN(JL)
              ZPR=MIN(ZPR,ZL(JL,JK)+ZDL(JL,JK))
              ZPR=MAX(ZPR,0.)
              ZDL(JL,JK)=ZDL(JL,JK)-ZPR
              ZPRCGEN=ZPR
            ENDIF
            ZDPREC(JL)=(ZPRCGEN+ZPRCADJ(JL))/ZDTGDP(JL)
            ZPREC(JL)=ZPREC(JL)+ZDPREC(JL)
            ZALFAW=FOEALFA(ZTP1(JL,JK))
            ZALFAI=1.-ZALFAW
            ZLCVPR(JL,JK)=ZALFAW*(ZPRCGEN+ZPRCADJ(JL))
            ZLCVPS(JL,JK)=(1.-ZALFAW)*(ZPRCGEN+ZPRCADJ(JL))
            ZDPR=ZALFAW*ZDPREC(JL)
            ZDPS=(1.-ZALFAW)*ZDPREC(JL)
            PFPLSL(JL,JK+1)=PFPLSL(JL,JK+1)+ZDPR
            PFPLSN(JL,JK+1)=PFPLSN(JL,JK+1)+ZDPS
          ENDIF
        ENDDO

!                 UPDATE FRACTIONAL COVER FOR PRECIPITATING CLOUDS
!                 ------------------------------------------------

        DO JL=KIDIA,KFDIA
          IF(ZPREC(JL).GT.ZEPSEC) THEN
            ZDPRADJ=ZPRCADJ(JL)/ZDTGDP(JL)
            ZCOVPC(JL)=ZCOVPC(JL)+
     &       MAX(0.,(ZAMEAN(JL)*ZDPREC(JL)+ZDPRADJ*(1.-ZAMEAN(JL))-
     &       ZCOVPC(JL)*ZDPREC(JL))/ZPREC(JL))
            ZCOVPC(JL)=MIN(1.,ZCOVPC(JL))
          ENDIF
        ENDDO
!----------------------------------------------------------------------


!        3.9      MELTING OF SNOW AND
!                 EVAPORATION OF RAIN/SNOW
!                 NOTE THAT QSAT CHANGES DUE TO MELTING
!                 -------------------------------------


        DO JL=KIDIA,KFDIA
          LLO1=PFPLSN(JL,JK+1).GT.0..AND.ZTP1(JL,JK).GT.RTT
          IF(LLO1) THEN
            ZCONS1=ZCONS1A*(1.+0.5*(ZTP1(JL,JK)-RTT))
            ZFAC=ZCONS1*(PAPH(JL,JK+1)-PAPH(JL,JK))
            ZSNMLT=MIN(PFPLSN(JL,JK+1),ZFAC*(ZTP1(JL,JK)-RTT))
            ZSMELT(JL)=ZSNMLT*ZDTGDP(JL)
            PFPLSN(JL,JK+1)=PFPLSN(JL,JK+1)-ZSNMLT
            PFPLSL(JL,JK+1)=PFPLSL(JL,JK+1)+ZSNMLT
            PFPLSL(JL,JK+1)=MAX(0.,PFPLSL(JL,JK+1))
            PFPLSN(JL,JK+1)=MAX(0.,PFPLSN(JL,JK+1))
            ZTP1(JL,JK)=ZTP1(JL,JK)-ZSNMLT/ZFAC
            ZQS(JL,JK)=FOEEWM(ZTP1(JL,JK))/PAP(JL,JK)
          ENDIF
        ENDDO
        DO JL=KIDIA,KFDIA
          ZZRH=0.8
          IF(LDCUM(JL)) ZZRH=0.7
          LLO1=ZPREC(JL).GT.ZEPSEC.AND.ZCOVPC(JL).GT.ZAMEAN(JL).AND.
     &     ZQP1(JL,JK).LT.ZZRH*ZQS(JL,JK)
          IF(LLO1) THEN
            ZPROLD=ZPREC(JL)
            ZDPR=RPECONS*MAX(0.,ZQS(JL,JK)-ZQP1(JL,JK))*ZCOVPC(JL)*
     &       (SQRT(PAP(JL,JK)/PAPH(JL,KLEV+1))/5.09E-3*
     &       ZPROLD/MAX(ZCOVPC(JL),ZEPSEC))**0.5777*
     &       (PAPH(JL,JK+1)-PAPH(JL,JK))
            ZDPR=MIN(ZDPR,MAX(0.,ZZRH*ZQS(JL,JK)-ZQP1(JL,JK))
     &       *ZCOVPC(JL)*ZCONS2*(PAPH(JL,JK+1)-PAPH(JL,JK)))
            ZDPR=MIN(ZDPR,ZPROLD)
            ZDPEVAP=MAX(0.,ZDPR*
     &       MAX((ZCOVPC(JL)-ZAMEAN(JL))/MAX(ZCOVPC(JL),ZEPSEC),0.))
            ZPRNEW=ZPREC(JL)-ZDPEVAP
            ZDPRSFL=ZDPEVAP*PFPLSL(JL,JK+1)*(1./ZPROLD)
            PFPLSL(JL,JK+1)=PFPLSL(JL,JK+1)-ZDPRSFL
            ZREVAP(JL)=ZDPRSFL*ZDTGDP(JL)
            ZDPSSFL=ZDPEVAP*PFPLSN(JL,JK+1)*(1./ZPROLD)
            PFPLSN(JL,JK+1)=PFPLSN(JL,JK+1)-ZDPSSFL
            ZSEVAP(JL)=ZDPSSFL*ZDTGDP(JL)
            ZPREC(JL)=ZPRNEW
          ENDIF
        ENDDO
        DO JL=KIDIA,KFDIA
          IF(ZPREC(JL).EQ.0.) ZCOVPC(JL)=0.
        ENDDO
!----------------------------------------------------------------------



!        4.0      UPDATE FIELDS OF L,A AND TENDENCIES OF T AND Q
!                 1. DUE TO CLOUD PROCESSES AND
!                 2. ENTRAINMENT PROCESSES (BUOYANCY + RADIATION)
!                        (NOTE IMPLICIT CALCUCLATION)
!                 -------------------------------------------------



        DO JL=KIDIA,KFDIA
          ZLNEW=(PL(JL,JK)+PI(JL,JK))+ZDL(JL,JK)+(PTENL(JL,JK)+
     &     PTENI(JL,JK))*PTSPHY
          ZANEW=PA(JL,JK)+ZDA(JL,JK)+PTENA(JL,JK)*PTSPHY
          LLO1=ZLNEW.LE.RLMIN.OR.ZANEW.LE.RAMIN.OR.
     &     (ZANEW.GT.0..AND.ZLNEW/MAX(ZANEW,RAMIN).GT.RCLDMAX)
          IF(LLO1) THEN
            ZLNEG(JL,JK)=-ZLNEW
            ZDA(JL,JK)=-PA(JL,JK)-PTENA(JL,JK)*PTSPHY
            ZDL(JL,JK)=-(PL(JL,JK)+PI(JL,JK))-(PTENL(JL,JK)+
     &       PTENI(JL,JK))*PTSPHY
            ZLADJ(JL,JK)=ZLNEW
          ENDIF
          IF(ZANEW.GT.1.) THEN
            ZDA(JL,JK)=1.-PA(JL,JK)-PTENA(JL,JK)*PTSPHY
          ENDIF
          ZDLSUM=ZLSCGE(JL,JK)+ZLCOND1(JL,JK)+ZLCOND2(JL,JK)
     &     -ZLEVAP(JL,JK)-ZLEROS(JL,JK)
          ZDQ=ZDLSUM-ZLADJ(JL,JK)-ZREVAP(JL)-ZSEVAP(JL)
          PTENQ(JL,JK)=PTENQ(JL,JK)-ZDQ*ZQTMST
          ZDT=FOELDCPM(ZTP1(JL,JK))*(ZDLSUM-ZLADJ(JL,JK))
     &     -RALVDCP*ZREVAP(JL)-RALSDCP*ZSEVAP(JL)-RALFDCP*ZSMELT(JL)
     &     +RALFDCP*ZLDEFR(JL)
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
          ZLINEW=(PL(JL,JK)+PI(JL,JK))+ZDL(JL,JK)+(PTENL(JL,JK)+
     &     PTENI(JL,JK))*PTSPHY
          ZLNEW=    ZALFAW *ZLINEW
          ZINEW=(1.-ZALFAW)*ZLINEW      
          PTENL(JL,JK)=(ZLNEW-PL(JL,JK))*ZQTMST
          PTENI(JL,JK)=(ZINEW-PI(JL,JK))*ZQTMST
        ENDDO

        DO JL=KIDIA,KFDIA
          IF(ZWENTR(JL).GT.0.) THEN
            ZSD=RCPD*ZTP1(JL,JK)+PGEO(JL,JK)
            ZSU=RCPD*ZTP1(JL,JK-1)+PGEO(JL,JK-1)
            LLO1=ZSU.GT.ZSD+1.E3.AND.ZQP1(JL,JK-1).LT.ZQP1(JL,JK)
            IF(LLO1) THEN

!        TRANSPORT OF CLOUD WATER

              ZGDPUP=RG/(PAPH(JL,JK)-PAPH(JL,JK-1))
              ZGDPDN=RG/(PAPH(JL,JK+1)-PAPH(JL,JK))
              ZDLTOP=ZLFLEN(JL)*ZGDPUP
              PTENQ(JL,JK-1)=PTENQ(JL,JK-1)+ZDLTOP
              PTENT(JL,JK-1)=PTENT(JL,JK-1)-FOELDCPM(ZTP1(JL,JK-1))*
     &         ZDLTOP

!        TRANSPORT OF S, Q, U AND V

              ZALFA=PTSPHY*ZWENTR(JL)*ZGDPUP
              ZBETA=PTSPHY*ZWENTR(JL)*ZGDPDN
              ZALFA1=ZALFA/(1.+ZALFA)
              ZBETA1=ZBETA/(1.+ZBETA)
              ZXAB=1./(1.-ZALFA1*ZBETA1)
              Z1D1PA=ZXAB/(1.+ZALFA)
              Z1D1PB=ZXAB/(1.+ZBETA)
              ZSUNEW=ZSU*Z1D1PA+ZSD*ZALFA1*Z1D1PB
              ZSDNEW=ZSD*Z1D1PB+ZSU*ZBETA1*Z1D1PA
              ZQUNEW=ZQP1(JL,JK-1)*Z1D1PA+ZQS(JL,JK)*ZALFA1*Z1D1PB
              ZQDNEW=ZQS(JL,JK)*Z1D1PB+ZQP1(JL,JK-1)*ZBETA1*Z1D1PA
              ZUUNEW=PU(JL,JK-1)*Z1D1PA+PU(JL,JK)*ZALFA1*Z1D1PB
              ZUDNEW=PU(JL,JK)*Z1D1PB+PU(JL,JK-1)*ZBETA1*Z1D1PA
              ZVUNEW=PV(JL,JK-1)*Z1D1PA+PV(JL,JK)*ZALFA1*Z1D1PB
              ZVDNEW=PV(JL,JK)*Z1D1PB+PV(JL,JK-1)*ZBETA1*Z1D1PA
              ZACPDT=ZAMEAN(JL)*ZQCPDT
              ZADT=ZAMEAN(JL)*ZQTMST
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

!----------------------------------------------------------------------

!        6.       FLUX COMPUTATIONS



      DO JL=KIDIA,KFDIA
        PFSQLF(JL,1) =0.
        PFSQIF(JL,1) =0.
        PFCQLNG(JL,1)=0.
        PFCQNNG(JL,1)=0.
      ENDDO

      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA

          ZGDPH=-RG/(PAPH(JL,JK+1)-PAPH(JL,JK))*PTSPHY
          ZALFAW=FOEALFA(ZTP1(JL,JK))
          PFSQLF(JL,JK+1)=ZALFAW*(ZDL(JL,JK)-PLUDE(JL,JK))/ZGDPH+
     &     PFSQLF(JL,JK)
          PFSQIF(JL,JK+1)=(1.-ZALFAW)*(ZDL(JL,JK)-PLUDE(JL,JK))/ZGDPH+
     &     PFSQIF(JL,JK)
          PFCQLNG(JL,JK+1)=ZALFAW*ZLNEG(JL,JK)/ZGDPH+
     &     PFCQLNG(JL,JK)
          PFCQNNG(JL,JK+1)=(1.-ZALFAW)*ZLNEG(JL,JK)/ZGDPH+
     &     PFCQNNG(JL,JK)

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
