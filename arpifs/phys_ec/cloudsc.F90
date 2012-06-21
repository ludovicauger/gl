!OPTIONS XOPT(HSFUN)
SUBROUTINE CLOUDSC &
 !---input
 & (CDCONF,&
 & KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & PTSPHY,&
 & PTORIG, PQORIG, PT, PQ, PTENT, PTENQ,&
 & PDTDIAB,  PHRSW,    PHRLW,&
 & PU,       PV,       PTENU,    PTENV,&
 & PVERVEL,  PAP,      PAPH,     PGEO,&
 & PGEOH,    LDCUM,    KCBOT,    KCTOP,   KTYPE,&
 & PLU,      PLUDE,    PMFU,     PMFD,&
 & LDLAND,   LDSLPHY,&
 & LDSC,     KBOTSC,   PQFLDIA,  PSFLDIA,&
 !---prognostic fields
 & PLORIG,   PIORIG,   PAORIG,&
 & PL,       PI,       PA,&
 & PTENL,    PTENI,    PTENA,&
 & PLIOLD,   PLINEW,   PSUPSAT,&
 !---diagnostic output
 & PCOVPTOT,&
 !---resulting fluxes
 & PFSQLF,   PFSQIF ,  PFCQNNG,  PFCQLNG,&
 & PFPLSL,   PFPLSN,   PFHPSL,   PFHPSN)  

!**** *CLOUDSC* -  ROUTINE FOR PARAMATERIZATION OF CLOUD PROCESSES
!                  FOR PROGNOSTIC CLOUD SCHEME

!     M.TIEDTKE      E.C.M.W.F.     8/1988, 2/1990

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
!     CH. JAKOB      E.C.M.W.F.     2/1994 IMPLEMENTATION INTO IFS
!        01-05-22 : Safety modifications   D.Salmond
!     A.TOMPKINS     E.C.M.W.F.     2002   NEW NUMERICS
!        02-05-29 : Optimisation           D.Salmond
!        03-01-13 : MASS Vector Functions  J.Hague
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     A.Tompkins & M.Ko"hler  03-Dec-2004 update to moist advection-
!                                         diffusion PBL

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

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RG       ,RD       ,RCPD     ,RETV     ,&
 & RLVTT    ,RLSTT    ,RLMLT    ,RTT  
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
 & R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,&
 & RALVDCP  ,RALSDCP  ,RALFDCP  ,RTWAT    ,RTBER    ,&
 & RTICE    ,RTICECU ,&
 & RTWAT_RTICE_R      ,RTWAT_RTICECU_R  
USE YOECLDP  , ONLY : RAMID    ,RCLDIFF  ,RCLCRIT  ,RKCONV   ,&
 & RPRC1    ,RPRC2    ,RCLDMAX  ,RPECONS  ,RTAUMEL  ,&
 & RENTRTU  ,RENTRRA  ,RAMIN    ,RLMIN    ,RASMICE  ,&
 & RBSMICE  
USE YOMJFH   , ONLY : N_VMASS

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
CHARACTER(LEN=1)                 :: CDCONF ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM)               :: KTDIA ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSPHY 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTORIG(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQORIG(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQ(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTENT(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTENQ(KLON,KLEV) 
REAL(KIND=JPRB)                  :: PDTDIAB(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHRSW(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHRLW(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PV(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTENU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTENV(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVERVEL(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAP(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPH(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEO(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEOH(KLON,KLEV+1) 
LOGICAL           ,INTENT(IN)    :: LDCUM(KLON) 
INTEGER(KIND=JPIM)               :: KCBOT(KLON) ! Argument NOT used
INTEGER(KIND=JPIM)               :: KCTOP(KLON) ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KTYPE(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLUDE(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMFU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMFD(KLON,KLEV) 
LOGICAL                          :: LDLAND(KLON) ! Argument NOT used
LOGICAL           ,INTENT(IN)    :: LDSLPHY 
LOGICAL           ,INTENT(INOUT) :: LDSC(KLON) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: KBOTSC(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQFLDIA(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSFLDIA(KLON,KLEV+1) 
REAL(KIND=JPRB)                  :: PLORIG(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PIORIG(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAORIG(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PL(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PI(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PA(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTENL(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTENI(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTENA(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLIOLD(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLINEW(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSUPSAT(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCOVPTOT(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFSQLF(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFSQIF(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFCQNNG(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFCQLNG(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFPLSL(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFPLSN(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFHPSL(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFHPSN(KLON,KLEV+1) 
LOGICAL :: LLO1,LLO2,LLO3

!---input variables
!---prognostic variables 
!---diagnostic output
!---source terms for budget
REAL(KIND=JPRB) ::     ZLCOND1,     ZLCOND2,&
 & ZLEVAP,      ZLEROS,&
 & ZLADJ(KLON,KLEV),       ZLSCGE,&
 & ZPRICE,           ZPRWARM(KLON)  
!---fluxes for budget
!         & zsuper1(klon,klev), & !*AMT*
!         & zsuper2(klon,klev) !*AMT*

!---local fields
REAL(KIND=JPRB) ::     ZQS(KLON,KLEV),         ZLCLD(KLON),&
 & ZACOND(KLON),           ZAPR(KLON,KLEV), &
 & ZAEVAP(KLON), &
 & ZAEROS,           ZCLDPR(KLON), &
 & ZADETR(KLON),&
 & ZASCGE,&
 & ZREVAP(KLON),           ZSEVAP(KLON),&
 & ZDPREC(KLON),           ZSMELT(KLON),&
 & ZPRCADJ(KLON),          ZDQSDT(KLON),&
 & ZTOLD(KLON),            ZQOLD(KLON),            ZPP(KLON),&
 & ZDTGDP(KLON),           ZTRPAUS(KLON),&
 & ZCOVPCLR(KLON),         ZCOVPCLD(KLON),&
 & ZPRECLR(KLON),          ZPRECLD(KLON),&
 & ztcc(klon),             zsedflx(klon)  
REAL(KIND=JPRB) ::     ZDTFORC(KLON),          ZDTDIAB(KLON)
REAL(KIND=JPRB) ::     ZTP1(KLON,KLEV),        ZQP1(KLON,KLEV)
REAL(KIND=JPRB) ::     ZBUOINT(KLON),          ZWENTR(KLON),&
 & ZSFLEN(KLON),           zldefr(klon),&
 & ZLFLEN(KLON),&
 & ZLUSC(KLON),            ZSUMDP(KLON)  
REAL(KIND=JPRB) ::  &
 & ZLDIFDT(KLON,KLEV),&
 & ZDET(KLON),             ZDTGDPF(KLON),&
 & ZMFLXDP(KLON),          ZLCUST(KLON,KLEV),&
 & ZACUST(KLON),           ZDTGDPM1(KLON)  

!  accumulators of A,B,and C factors for cloud equations *AMT*
REAL(KIND=JPRB) :: ZSOLAA(KLON),     &! +ve implicit CC
 & ZSOLAB(KLON),     &! -ve implicit CC
 & ZSOLAC(KLON),     &! linear CC
 & ZSOLLB(KLON),     &! -ve implicit L
 & ZSOLLQ(KLON),     &! linear L -> Q
 & ZSOLLS(KLON,KLEV)  ! linear Source from above  

REAL(KIND=JPRB) :: ZDTLZ(KLON),            ZLIMIT(KLON),&
 & ZGDP(KLON),             ZGDPM1(KLON),&
 & ZQDTGDP(KLON),&
 & ZSU(KLON),              ZSD(KLON),&
 & ZCORQS(KLON),           ZDQSDTEMP(KLON), &
 & ZLFLENLIM(KLON),        ZEVAPLIM(KLON), ZEVAPLIMM1(KLON)  

REAL(KIND=JPRB) :: ZALFASMICE(KLON),       ZCLDNEW(KLON),  ZPRCGEN(KLON)

!---for flux calculation
REAL(KIND=JPRB) ::     ZDL(KLON),          ZDA(KLON,KLEV)
REAL(KIND=JPRB) ::     ZL(KLON,KLEV),           ZA(KLON,KLEV)
REAL(KIND=JPRB) ::     ZLNEG(KLON,KLEV),        ZFOEEWMT(KLON,KLEV)
REAL(KIND=JPRB) ::     ZAORIG(KLON,KLEV), ZLORIG(KLON,KLEV)
LOGICAL ::  LLFLAG(KLON)

INTEGER(KIND=JPIM) :: ICALL, IK, JK, JL, JLEN

REAL(KIND=JPRB) :: Z1D1PA, Z1D1PB, &
 & ZALFA, ZALFA1, zalfacu, zalfals, &
 & ZALFAW, ZANEW, zaovlp, ZB, zbeta, ZBETA1, &
 & ZBOTT, ZC, ZCBF, ZCFPR, ZCKCODT, &
 & ZCONS2, ZCONS3, ZCOR, ZCPDG, ZCORQS1,&
 & ZDACLDCLR, ZDACLRCLD, ZLCONDLIM, &
 & zdenom, ZDPEVAP, ZDPMXDT, &
 & ZDPR, ZDPRECLDCLR, ZDPRECLRCLD, zdprlim, &
 & ZDPRSFL, ZDPSSFL, ZDQ, ZDQBASE, zdqlim, &
 & ZDSV, ZDT, zdtcc, ZDTDP, ZDTFLEN, ZE, ZEPSEC, &
 & zesdp, ZFAC, zfaci, zfacw, ZGDCP, zicegm3, ZINEW, ZINT, ZLCRIT, &
 & ZLINEW, ZLNEW, ZLSEDIM, ZMFDN, ZMFUP, ZMFLBAS, &
 & ZPFPTOT, ZPRECIP, ZPRNEW, ZPROLD, &
 & ZQADIAB, ZQCP, ZQCPDT, ZQE, ZQK, &
 & ZQKLEV, ZQPH, ZQSAT, ZQTMST, ZRDCP, &
 & ZRHC, ZRHO, ZSIG, ZSIGK, zsmicegm3, zlgicegm3,&
 & ZSNMLT, ZTADIAB, ztccm1, ZTNEW, &
 & ZVICE, ZVICESM, ZVICELG, ZWTOT, &
 & ZXAB, ZZCO, ZZDL, ZZRH, ZZZDT, ZQAD,ZLCUSTM1, &
 & ZQTUNEW, ZQTDNEW, ZQTUP, ZQTDN, &
 & ZMENTR, ZLFINAL, ZCDMAX, ZDACOND, &
 & ZACPDT,ZADT,ZUUNEW,ZUDNEW,ZVUNEW,ZVDNEW,ZSUNEW,ZSDNEW, &
 & ZRG_R,ZGDPH_R,ZCONS1,ZCOND,ZCONS1A  

REAL(KIND=JPRB) :: Z_TMP1(KFDIA-KIDIA+1+N_VMASS)
REAL(KIND=JPRB) :: Z_TMP2(KFDIA-KIDIA+1+N_VMASS)
REAL(KIND=JPRB) :: Z_TMP3(KFDIA-KIDIA+1+N_VMASS)
REAL(KIND=JPRB) :: Z_TMP4(KFDIA-KIDIA+1+N_VMASS)
REAL(KIND=JPRB) :: Z_TMP5(KFDIA-KIDIA+1+N_VMASS)
REAL(KIND=JPRB) :: Z_TMP6(KFDIA-KIDIA+1+N_VMASS)
REAL(KIND=JPRB) :: Z_TMP7(KFDIA-KIDIA+1+N_VMASS)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cuadjtq.intfb.h"

!DIR$ VFUNCTION EXPHF
#include "fcttre.h"

!######################################################################
!             1.  *** INITIAL VALUES FOR VARIABLES ***
!######################################################################
! Save tendencies for flux calculations,
! initialize source terms and check a and l for minimum limits

IF (LHOOK) CALL DR_HOOK('CLOUDSC',0,ZHOOK_HANDLE)
IF(N_VMASS > 1) THEN
  JLEN=KFDIA-KIDIA+N_VMASS-MOD(KFDIA-KIDIA,N_VMASS)
ENDIF

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    IF ( LDSLPHY ) THEN
      ZL(JL,JK)=PLIOLD(JL,JK)
      ZLORIG(JL,JK)=PLIOLD(JL,JK)
      ZA(JL,JK)=PA(JL,JK)
      ZAORIG(JL,JK)=PA(JL,JK)
      ZTP1(JL,JK)=PT(JL,JK)
      ZQP1(JL,JK)=PQ(JL,JK)
      ZQP1(JL,JK)=MAX(ZQP1(JL,JK),0.0_JPRB)
    ELSE
      ZL(JL,JK)=PL(JL,JK)+PI(JL,JK)+PTSPHY*(PTENL(JL,JK)+PTENI(JL,JK))
      ZLORIG(JL,JK)=PL(JL,JK)+PI(JL,JK)+PTSPHY*(PTENL(JL,JK)+PTENI(JL,JK))
      ZA(JL,JK)=PA(JL,JK)+PTSPHY*PTENA(JL,JK)
      ZAORIG(JL,JK)=PA(JL,JK)+PTSPHY*PTENA(JL,JK)
      ZTP1(JL,JK)=PT(JL,JK)+PTSPHY*PTENT(JL,JK)
      ZQP1(JL,JK)=PQ(JL,JK)+PTSPHY*PTENQ(JL,JK)
      ZQP1(JL,JK)=MAX(ZQP1(JL,JK),0.0_JPRB)
    ENDIF
    ZDA(JL,JK)=0.0_JPRB
    ZLCUST(JL,JK)=0.0_JPRB
    ZLADJ(JL,JK)=0.0_JPRB

    ZSOLLS(JL,JK)=0.0_JPRB
    ZAPR(JL,JK)=0.0_JPRB
 
    IF(.NOT.LDCUM(JL)) THEN
      PLUDE(JL,JK)=0.0_JPRB
      PMFU(JL,JK)=0.0_JPRB
      PMFD(JL,JK)=0.0_JPRB
    ENDIF
    ZLNEG(JL,JK)=0.0_JPRB
  ENDDO
ENDDO

!######################################################################
!        2.       *** CONSTANTS AND PARAMETERS ***
!######################################################################
!  Calculate L in updrafts of bl-clouds
!  Specify QS, P/PS for tropopause (for c2)
!  And initialize variables

ZQTMST=1.0_JPRB/PTSPHY
ZCPDG=RCPD/RG
ZQCP=1.0_JPRB/RCPD
ZQCPDT=1.0_JPRB/(RCPD*PTSPHY)
ZGDCP=RG/RCPD
ZRDCP=RD/RCPD
ZCONS1A=RCPD/(RLMLT*RG*RTAUMEL)
ZCONS2=1.0_JPRB/(RG*PTSPHY)
ZCONS3=0.5_JPRB*RCPD*RETV
ZEPSEC=1.E-10_JPRB
ZCKCODT=RKCONV*PTSPHY

DO JL=KIDIA,KFDIA
  IF(LDCUM(JL)) LDSC(JL)=.FALSE.
  if(.not.ldcum(jl).and..not.ldsc(jl)) kbotsc(jl)=klev+1
  IF(LDCUM(JL).and.ktype(jl) == 3) kbotsc(jl)=klev+1
  IF(LDSC(JL)) THEN
    IK=KBOTSC(JL)-1
    ZQPH=1.0_JPRB/PAP(JL,IK)
    ZQADIAB=ZQP1(JL,KLEV)
    ZTADIAB=(RCPD*ZTP1(JL,KLEV)+PGEO(JL,KLEV)-PGEO(JL,IK))*ZQCP
    ZQSAT=FOEEWM(ZTADIAB)*ZQPH
    ZCOR=1.0_JPRB/(1.0_JPRB-RETV*ZQSAT)
    ZQSAT=ZQSAT*ZCOR
    ZCOND=(ZQADIAB-ZQSAT)/(1.0_JPRB+ZQSAT*ZCOR*FOEDEM(ZTADIAB))
    ZTNEW=ZTADIAB+FOELDCPM(ZTADIAB)*ZCOND
    ZQSAT=FOEEWM(ZTNEW)*ZQPH
    ZCOR=1.0_JPRB/(1.0_JPRB-RETV*ZQSAT)
    ZQSAT=ZQSAT*ZCOR
    ZLUSC(JL)=ZQADIAB-ZQSAT
    IF(ZLUSC(JL) <= 1.E-10_JPRB) LDSC(JL)=.FALSE.
  ENDIF
ENDDO

DO JL=KIDIA,KFDIA
  ZTRPAUS(JL)=0.1_JPRB
ENDDO

!------------------------
! Saturation Mixing Ratio
!------------------------

IF(N_VMASS > 0) THEN
  IF(KFDIA-KIDIA+1 /= JLEN) THEN
    Z_TMP1(KFDIA-KIDIA+2:JLEN)=1.0_JPRB
    Z_TMP2(KFDIA-KIDIA+2:JLEN)=1.0_JPRB
    Z_TMP3(KFDIA-KIDIA+2:JLEN)=1.0_JPRB
    Z_TMP4(KFDIA-KIDIA+2:JLEN)=1.0_JPRB
    Z_TMP5(KFDIA-KIDIA+2:JLEN)=1.0_JPRB
  ENDIF
ENDIF

DO JK=1,KLEV

  IF(N_VMASS > 0) THEN ! Using Vector VMASS
    DO JL=KIDIA,KFDIA
      Z_TMP1(JL-KIDIA+1)=R3LES*(ZTP1(JL,JK)-RTT)
      Z_TMP2(JL-KIDIA+1)=R3IES*(ZTP1(JL,JK)-RTT)
      Z_TMP3(JL-KIDIA+1)=ZTP1(JL,JK)-R4LES
      Z_TMP4(JL-KIDIA+1)=ZTP1(JL,JK)-R4IES
      Z_TMP5(JL-KIDIA+1)=PAP(JL,JK)
    ENDDO
    CALL VDIV(Z_TMP6,Z_TMP1,Z_TMP3,JLEN)
    CALL VDIV(Z_TMP7,Z_TMP2,Z_TMP4,JLEN)
    CALL VEXP(Z_TMP1,Z_TMP6,JLEN)
    CALL VEXP(Z_TMP2,Z_TMP7,JLEN)
    CALL VREC(Z_TMP3,Z_TMP5,JLEN)

    DO JL=KIDIA,KFDIA
      ZLDIFDT(JL,JK)=RCLDIFF*PTSPHY !original version
      IF(KTYPE(JL) == 2.0_JPRB.AND.PLUDE(JL,JK) > 0.0_JPRB)&
       & ZLDIFDT(JL,JK)=10._JPRB*ZLDIFDT(JL,JK)  
!     ZFOEEWMT(JL,JK)=FOEEWM(ZTP1(JL,JK))/PAP(JL,JK)
!       FOEEWM ( PTARE ) = R2ES *&
!         &(FOEALFA(PTARE)*EXP(R3LES*(PTARE-RTT)/(PTARE-R4LES))+&
!         &(_ONE_-FOEALFA(PTARE))*EXP(R3IES*(PTARE-RTT)/(PTARE-R4IES)))
      ZFOEEWMT(JL,JK)=R2ES*(FOEALFA(ZTP1(JL,JK))*Z_TMP1(JL-KIDIA+1)+&
       & (1.0_JPRB-FOEALFA(ZTP1(JL,JK)))*Z_TMP2(JL-KIDIA+1))*Z_TMP3(JL-KIDIA+1)  
      ZQS(JL,JK)=ZFOEEWMT(JL,JK)
      ZQS(JL,JK)=MIN(0.5_JPRB,ZQS(JL,JK))
      ZQS(JL,JK)=ZQS(JL,JK)/(1.0_JPRB-RETV*ZQS(JL,JK))
    ENDDO
  ELSE
    DO JL=KIDIA,KFDIA
      ZLDIFDT(JL,JK)=RCLDIFF*PTSPHY !original version
      IF(KTYPE(JL) == 2.0_JPRB.AND.PLUDE(JL,JK) > 0.0_JPRB)&
       & ZLDIFDT(JL,JK)=10._JPRB*ZLDIFDT(JL,JK)  
!     ZQS(JL,JK)=FOEEWM(ZTP1(JL,JK))/PAP(JL,JK)
      ZFOEEWMT(JL,JK)=FOEEWM(ZTP1(JL,JK))/PAP(JL,JK)
      ZQS(JL,JK)=ZFOEEWMT(JL,JK)
      ZQS(JL,JK)=MIN(0.5_JPRB,ZQS(JL,JK))
      ZQS(JL,JK)=ZQS(JL,JK)/(1.0_JPRB-RETV*ZQS(JL,JK))
    ENDDO
  ENDIF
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
  ZPRECLR(JL)=0.0_JPRB
  ZPRECLD(JL)=0.0_JPRB
  ZDL(JL)=0.0_JPRB

  ZCOVPCLR(JL)=0.0_JPRB
  ZCOVPCLD(JL)=0.0_JPRB  
  ZEVAPLIMM1(JL)=0.0_JPRB

  IF(.NOT.LDSC(JL)) ZLUSC(JL)=0.0_JPRB
  PFPLSL(JL,1)=0.0_JPRB
  PFPLSN(JL,1)=0.0_JPRB
  ZTCC(JL)=0.0_JPRB
ENDDO

!----------------------------------------------------------------------
! calculate vertical integrated buoyancy fluxes in
! convective boundary layer for top entrainment in SC
!----------------------------------------------------------------------
DO JL=KIDIA,KFDIA
  ZBUOINT(JL)=-(PAPH(JL,KLEV+1)-PAP(JL,KLEV))*&
   & (PSFLDIA(JL,KLEV+1)+RCPD*ZTP1(JL,KLEV)*RETV*PQFLDIA(JL,KLEV+1))  
  ZSUMDP(JL)=PAPH(JL,KLEV+1)-PAP(JL,KLEV)
ENDDO
DO JK=KLEV,2,-1
  DO JL=KIDIA,KFDIA
    LLO1=LDSC(JL).AND.JK >= KBOTSC(JL)
    IF(LLO1) THEN
      ZBUOINT(JL)=ZBUOINT(JL)-(PAP(JL,JK)-PAP(JL,JK-1))*&
       & (PSFLDIA(JL,JK)+RCPD*0.5_JPRB*(ZTP1(JL,JK)+ZTP1(JL,JK-1))*&
       & RETV*PQFLDIA(JL,JK))  
      ZSUMDP(JL)=ZSUMDP(JL)+PAP(JL,JK)-PAP(JL,JK-1)
    ENDIF
  ENDDO
ENDDO
DO JL=KIDIA,KFDIA
  ZBUOINT(JL)=ZBUOINT(JL)/ZSUMDP(JL)
ENDDO

!######################################################################
!        3.       *** PHYSICS ***
!######################################################################

! Large loop over levels:
DO JK=1,KLEV

!----------------------------------------------------------------------
! 3.0 INITIALIZE VARIABLES
!----------------------------------------------------------------------
  DO JL=KIDIA,KFDIA
    PFPLSL(JL,JK+1)=PFPLSL(JL,JK)
    PFPLSN(JL,JK+1)=PFPLSN(JL,JK)
    ZLCLD(JL)=0.0_JPRB
    ZPRCADJ(JL)=0.0_JPRB
    ZREVAP(JL)=0.0_JPRB
    ZSEVAP(JL)=0.0_JPRB
    ZACOND(JL)=0.0_JPRB
    ZAEVAP(JL)=0.0_JPRB
    ZADETR(JL)=0.0_JPRB
    ZDPREC(JL)=0.0_JPRB
    ZSMELT(JL)=0.0_JPRB
    ZWENTR(JL)=0.0_JPRB
    ZSFLEN(JL)=0.0_JPRB
    ZLFLEN(JL)=0.0_JPRB
    ZLFLENLIM(JL)=0.0_JPRB
    ZDTFORC(JL)=0.0_JPRB
    ZDTDIAB(JL)=0.0_JPRB
    ZMFLXDP(JL)=0.0_JPRB
    ZACUST(JL)=0.0_JPRB
    ZDET(JL)=0.0_JPRB

    ZSOLAA(JL)=0.0_JPRB
    ZSOLAB(JL)=0.0_JPRB
    ZSOLAC(JL)=0.0_JPRB

    ZSOLLB(JL)=0.0_JPRB
    ZSOLLQ(JL)=0.0_JPRB
    ZLIMIT(JL)=1.0_JPRB 

!-------------------------
! derived variables needed
!-------------------------
    ZGDP(JL)=RG/(PAPH(JL,JK+1)-PAPH(JL,JK))
    ZDTGDP(JL)=PTSPHY*ZGDP(JL)
    IF (JK > 1) THEN
      ZDTGDPF(JL)=PTSPHY*RG/(PAP(JL,JK)-PAP(JL,JK-1))
      ZGDPM1(JL)=RG/(PAPH(JL,JK)-PAPH(JL,JK-1))
      ZDTGDPM1(JL)=PTSPHY*ZGDPM1(JL)
    ENDIF

!-----------------------------------
! calculate dqs/dT correction factor
!-----------------------------------
    ZALFAW=FOEALFA(ZTP1(JL,JK))
    ZFACW=R5LES/((ZTP1(JL,JK)-R4LES)**2)
    ZFACI=R5IES/((ZTP1(JL,JK)-R4IES)**2)
    ZFAC=ZALFAW*ZFACW+(1.0_JPRB-ZALFAW)*ZFACI
!   ZESDP=FOEEWM(ZTP1(JL,JK))/PAP(JL,JK)
    ZESDP=ZFOEEWMT(JL,JK)
    ZCOR=1.0_JPRB/(1.0_JPRB-RETV*ZESDP) !*AMT* CORRECT BRACKETS

    ZDQSDTEMP(JL)=ZFAC*ZCOR*ZQS(JL,JK)
    ZCORQS(JL)=1.0_JPRB+FOELDCPM(ZTP1(JL,JK))*ZDQSDTEMP(JL)
    ZEVAPLIM(JL)=MAX((ZQS(JL,JK)-ZQP1(JL,JK))/ZCORQS(JL),0.0_JPRB)

!----------------
!   limiter tests
!----------------
    ZA(JL,JK)=MAX(0.0_JPRB,MIN(1.0_JPRB,ZA(JL,JK)))

    IF(ZL(JL,JK) < RLMIN .OR. ZA(JL,JK) < RAMIN) THEN
      ZLADJ(JL,JK)=ZL(JL,JK)
      ZA(JL,JK)=0.0_JPRB
      ZL(JL,JK)=0.0_JPRB
    ENDIF

!------------------------
! supersat test on input
!------------------------
    IF(ZQS(JL,JK)<ZQP1(JL,JK)) THEN
      ZQAD=(ZQP1(JL,JK)-ZQS(JL,JK))/ZCORQS(JL)
      ZSOLLQ(JL)=ZSOLLQ(JL)+ZQAD
      ZSOLAC(JL)=ZSOLAC(JL)+1.0_JPRB-ZA(JL,JK)
    ENDIF

    ZLCLD(JL)=ZL(JL,JK)/MAX(ZA(JL,JK),ZEPSEC)
  ENDDO

!---------------------------------------------------
! supersaturation adjustment from previous timestep
!---------------------------------------------------
  IF( LDSLPHY ) THEN
    DO JL=KIDIA,KFDIA
      IF (PSUPSAT(JL,JK)>ZEPSEC) THEN
!        ZSOLAC(JL)=ZSOLAC(JL)+_ONE_-ZAORIG(JL,JK)   !cloud frac->1
!        ZSOLLS(JL,JK)=ZSOLLS(JL,JK)+PSUPSAT(JL,JK)  !liquid in sacred term!
        ZPRCADJ(JL)=PSUPSAT(JL,JK) !supersat to rain
      ENDIF
    ENDDO
  ENDIF

!----------------------------------------------------------------------
!  3.1      SOURCE TERMS FROM CONVECTION
!----------------------------------------------------------------------
  IF(JK < KLEV) THEN
    DO JL=KIDIA,KFDIA
!--------------
!   Detrainment
!--------------
      PLUDE(JL,JK)=PLUDE(JL,JK)*ZDTGDP(JL)
      LLO1=LDCUM(JL).AND.PLUDE(JL,JK) > RLMIN.AND.PLU(JL,JK+1)> ZEPSEC
      IF(LLO1) THEN
        ZADETR(JL)=PLUDE(JL,JK)/PLU(JL,JK+1)
      ELSE
        PLUDE(JL,JK)=0.0_JPRB
        ZDET(JL)=0.0_JPRB
      ENDIF
!----------------------------------------------------
! Detrainment term is IMPLICIT in A and EXPLICIT in L
!----------------------------------------------------
      ZSOLAA(JL)=ZSOLAA(JL)+ZADETR(JL)
      ZSOLLS(JL,JK)=ZSOLLS(JL,JK)+PLUDE(JL,JK)-ZDET(JL)

!---------------------------------------------------------------------------
! freezing of detrained water because of different mixed phase in convection
!---------------------------------------------------------------------------
      ZALFACU=FOEALFCU(ZTP1(JL,JK))
      ZALFALS=FOEALFA(ZTP1(JL,JK))
      ZLDEFR(JL)=MAX((ZALFACU-ZALFALS),0.0_JPRB)*PLUDE(JL,JK)
    ENDDO
  ENDIF !jk=klev-1

!-----------------------------------
!   Subsidence: now a nonlinear term
!-----------------------------------
  DO JL=KIDIA,KFDIA
    IF(JK<KLEV.AND.JK>1.AND.ZA(JL,JK)>RAMIN) THEN
      ZMFDN=MAX(0.0_JPRB,(PMFU(JL,JK+1)+PMFD(JL,JK+1))*ZDTGDP(JL))
      IF (ZMFDN>0.0_JPRB) THEN
        ZLCUST(JL,JK)=ZMFDN
        ZACUST(JL)=ZACUST(JL)-MIN(ZA(JL,JK),ZMFDN*ZA(JL,JK))
        ZSOLLB(JL)=ZSOLLB(JL)+ZLCUST(JL,JK)
      ENDIF
    ENDIF
  ENDDO

  IF (JK>1)THEN
    DO JL=KIDIA,KFDIA
      ZDTFORC(JL)=0.0_JPRB
      IF (ZLCUST(JL,JK-1) /= 0.0_JPRB) THEN 
        ZDTDP=ZRDCP*0.5_JPRB*(ZTP1(JL,JK-1)+ZTP1(JL,JK))/PAPH(JL,JK)
        ZDTFORC(JL)=ZDTDP*(PAP(JL,JK)-PAP(JL,JK-1))
      ENDIF
      ZQOLD(JL)=ZQS(JL,JK)
      ZTOLD(JL)=ZTP1(JL,JK)
      ZTP1(JL,JK)=ZTP1(JL,JK)+ZDTFORC(JL)
      ZPP(JL)=PAP(JL,JK)
      LLFLAG(JL)=.TRUE.
    ENDDO

    IK=JK
    ICALL=4
    ICALL=5
    CALL CUADJTQ &
     & (KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,     &
     & IK,&
     & ZPP,      ZTP1,       ZQS,      LLFLAG,   ICALL)  

    DO JL=KIDIA,KFDIA
      ZDQSDT(JL)=ZA(JL,JK-1)*(ZQS(JL,JK)-ZQOLD(JL))
      ZQS(JL,JK)=ZQOLD(JL)
      ZTP1(JL,JK)=ZTOLD(JL)
      ZLCUSTM1=ZLCUST(JL,JK-1)*ZDTGDP(JL)
      ZLFINAL=MAX(0.0_JPRB,ZLCUSTM1-ZDQSDT(JL)) !lim to zero

      ZQTDNEW=MIN((ZLCUSTM1-ZLFINAL),ZEVAPLIM(JL)) !no supersat
      ZLFINAL=ZLCUSTM1-ZQTDNEW 
      ZQTDNEW=ZQTDNEW*ZQTMST

      IF (ZLFINAL>ZEPSEC) THEN
        ZMFUP=MAX(0.0_JPRB,(PMFU(JL,JK)+PMFD(JL,JK))*ZDTGDPM1(JL))
        ZACUST(JL)=ZACUST(JL)+MIN(ZA(JL,JK-1),ZMFUP*ZA(JL,JK-1))
      ENDIF

      ZSOLAC(JL)=ZSOLAC(JL)+ZACUST(JL)
      ZSOLLS(JL,JK)=ZSOLLS(JL,JK)+ZLFINAL
      PTENQ(JL,JK)=PTENQ(JL,JK)+ZQTDNEW
      PTENT(JL,JK)=PTENT(JL,JK)-FOELDCPM(ZTP1(JL,JK))*ZQTDNEW
    ENDDO
  ENDIF

!----------------------------------------------------------------------
! 3.2      ENTRAINMENT VELOCITY DUE TO LW-RADIATIVE COOLING
!----------------------------------------------------------------------
  IF(JK > 1) THEN
    DO JL=KIDIA,KFDIA
      LLO1=ZA(JL,JK) > 0.0_JPRB.AND.ZA(JL,JK-1) == 0.0_JPRB
!amk
      LLO1=.FALSE.
!xxx
      IF(LLO1) THEN
        ZWENTR(JL)=-RENTRRA*PHRLW(JL,JK)&
         & *(PGEOH(JL,JK)-PGEOH(JL,JK+1))*ZCPDG  
        ZWENTR(JL)=MAX(0.0_JPRB,ZWENTR(JL))
      ENDIF
    ENDDO
  ENDIF

!----------------------------------------------------------------------
! 3.3    GENERATION OF CLOUDS AT TOP OF CONVECTIVE BOUNDARY LAYER
!----------------------------------------------------------------------
!xmk IF(JK>1 .AND. JK < KLEV) THEN
  IF (.FALSE.) THEN !amk

    DO JL=KIDIA,KFDIA
      ZLSCGE=0.0_JPRB
      ZASCGE=0.0_JPRB
      IK=KBOTSC(JL)-1
      LLFLAG(JL)=LDSC(JL).AND.JK == IK
      IF(LLFLAG(JL)) THEN
        ZQK=MIN(ZQP1(JL,JK),ZQS(JL,JK))
        ZQKLEV=MIN(ZQP1(JL,KLEV),ZQS(JL,KLEV))
        ZDQBASE=ZQKLEV-&
         & ((1.0_JPRB-ZA(JL,JK))*ZQK+ZA(JL,JK)*(ZQS(JL,JK)+ZLCLD(JL)))  
        LLO2=ZDQBASE > 1.E-6_JPRB.AND.PQFLDIA(JL,JK+1) < 0.0_JPRB &
         & .AND.ZQK > 0.2_JPRB*ZQS(JL,JK)  
        IF(LLO2) THEN
          ZMFLBAS=-PQFLDIA(JL,JK+1)/ZDQBASE
          ZLSCGE=ZMFLBAS*ZDTGDP(JL)
          ZASCGE=ZMFLBAS*ZDTGDP(JL)
          ZLSCGE=MIN(ZLSCGE,&
           & 0.5_JPRB*ZQP1(JL,IK)/MAX(ZLUSC(JL),ZEPSEC))  
          ZASCGE=MIN(ZASCGE,1.0_JPRB)
        ENDIF
        LLO1=ZA(JL,JK) > 0.0_JPRB.AND.ZA(JL,JK-1) == 0.0_JPRB
        IF(LLO1) THEN
          ZWENTR(JL)=ZWENTR(JL)+RENTRTU*ZBUOINT(JL)
          ZWENTR(JL)=MAX(0.0_JPRB,ZWENTR(JL))
        ENDIF
        ZLSCGE=ZLSCGE*(ZLUSC(JL)-ZL(JL,JK))
        IF(ZLSCGE < RLMIN) ZLSCGE=0.0_JPRB
      ENDIF
! Convective BL generation is IMPLICIT in A and LINEAR in L
      ZSOLAA(JL)=ZSOLAA(JL)+ZASCGE
      ZSOLLQ(JL)=ZSOLLQ(JL)+ZLSCGE
    ENDDO !JL
  ENDIF

!----------------------------------------------------------------------
! 3.4     CLOUD TOP ENTRAINMENT
!----------------------------------------------------------------------
! Now mix total water and static energy
! Now have implicit solution for both parts and 
! requirement for switches (e.g. 90% RH) removed

  IF (JK>1) THEN
    DO JL=KIDIA,KFDIA

!amk
      ZWENTR(JL)=0.0_JPRB
!xxx

      LLO1=ZWENTR(JL) > ZEPSEC
      IF(LLO1) THEN
        ZSD(JL)=RCPD*ZTP1(JL,JK)+PGEO(JL,JK)
        ZSU(JL)=RCPD*ZTP1(JL,JK-1)+PGEO(JL,JK-1)
        ZDSV=ZSU(JL)-ZSD(JL)+ZCONS3*(ZTP1(JL,JK-1)+ZTP1(JL,JK))*&
         & (ZQP1(JL,JK-1)-ZQP1(JL,JK))  

        LLO2=ZDSV > ZEPSEC .AND. ZQP1(JL,JK-1)<ZQP1(JL,JK)
        IF(LLO2) THEN
          ZWENTR(JL)=ZWENTR(JL)/ZDSV
          ZWENTR(JL)=MIN(1.0_JPRB,ZWENTR(JL))
          ZRHO=PAP(JL,JK)/(RD*ZTP1(JL,JK))
          ZWENTR(JL)=ZRHO*ZWENTR(JL)
          ZWENTR(JL)=MIN(ZWENTR(JL),1.0_JPRB/ZDTGDP(JL)) !mass limiter
!-----------------
!  Mix total water 
!-----------------
          ZQTUP=ZQP1(JL,JK-1)
          ZQTDN=ZLCLD(JL)+ZQS(JL,JK)
!---------------------
! implicit calculation
!---------------------
          ZALFA=PTSPHY*ZWENTR(JL)*ZGDPM1(JL)
          ZBETA=PTSPHY*ZWENTR(JL)*ZGDP(JL)
          ZALFA1=ZALFA/(1.0_JPRB+ZALFA)
          ZBETA1=ZBETA/(1.0_JPRB+ZBETA)
          ZXAB=1.0_JPRB/(1.0_JPRB-ZALFA1*ZBETA1)
          Z1D1PA=ZXAB/(1.0_JPRB+ZALFA)
          Z1D1PB=ZXAB/(1.0_JPRB+ZBETA)
          ZQTUNEW=ZQTUP*Z1D1PA+ZQTDN*ZALFA1*Z1D1PB
          ZQTDNEW=ZQTDN*Z1D1PB+ZQTUP*ZBETA1*Z1D1PA
          ZQTUP=0.5_JPRB*(ZQTUP+ZQTUNEW)
          ZQTDN=0.5_JPRB*(ZQTDN+ZQTDNEW)
!----------------------------------------------------------------------
! Instead of calculating implicit solution (backwards in time), 
! work out rate of change and treat as implicit in L solver (like rain)
! entrainment of S is currently neglected in dqsat/dt term
!----------------------------------------------------------------------
          ZQDTGDP(JL)=(ZQTDN-ZQTUP)*ZDTGDP(JL)
          ZLFLEN(JL)=ZWENTR(JL)*ZQDTGDP(JL)/MAX(ZEPSEC,ZLCLD(JL))
          ZLFLENLIM(JL)=MAX(ZA(JL,JK)*ZEVAPLIMM1(JL)*ZGDP(JL)/ZGDPM1(JL),0.0_JPRB)
! calculate limiter 
          IF (ZLFLENLIM(JL)<ZLCLD(JL)) THEN
            ZLFLENLIM(JL)=-LOG(1.0_JPRB-ZLFLENLIM(JL)/ZLCLD(JL))
            ZLFLEN(JL)=MIN(ZLFLEN(JL),ZLFLENLIM(JL))
          ENDIF
          ZLFLEN(JL)=MAX(ZLFLEN(JL),0.0_JPRB)
!dmk    ZSOLLB(JL)=ZSOLLB(JL)+ZLFLEN(JL) !nonlinear
        ENDIF
      ENDIF
    ENDDO
  ENDIF !JK>1

!----------------------------------------------------------------------
! 3.5   EROSION OF CLOUDS BY TURBULENT MIXING
!----------------------------------------------------------------------
! NOTE: In default tiedtke scheme this process decreases the cloud 
!       area but leaves the specific cloud water content
!       within clouds unchanged

  DO JL=KIDIA,KFDIA
    IF(ZLCLD(JL) > ZEPSEC) THEN
      ZE=ZLDIFDT(JL,JK)*MAX(ZQS(JL,JK)-ZQP1(JL,JK),0.0_JPRB)
      ZLEROS=ZA(JL,JK)*ZE
      ZLEROS=MIN(ZLEROS,ZL(JL,JK))
      ZLEROS=MIN(ZLEROS,ZEVAPLIM(JL))

!      ZAEROS=ZLEROS/ZLCLD(JL)  !if linear term
      ZAEROS=ZE/ZLCLD(JL)              !if nonlinear term

! Erosion is -ve IMPLICIT in A and LINEAR in L

!      ZSOLAC(JL)=ZSOLAC(JL)-ZAEROS !linear
      ZSOLAB(JL)=ZSOLAB(JL)+ZAEROS  !if nonlinear
      ZSOLLQ(JL)=ZSOLLQ(JL)-ZLEROS
    ENDIF
  ENDDO

!----------------------------------------------------------------------
! 3.6   CONDENSATION/EVAPORATION DUE TO DQSAT/DT
!----------------------------------------------------------------------
!  calculate first dqs/dt

  DO JL=KIDIA,KFDIA
    ZDTDP=ZRDCP*ZTP1(JL,JK)/PAP(JL,JK)
    ZDPMXDT=(PAPH(JL,JK+1)-PAPH(JL,JK))*ZQTMST
    ZMFDN=0.0_JPRB
    IF(JK < KLEV) ZMFDN=PMFU(JL,JK+1)+PMFD(JL,JK+1)
    ZWTOT=PVERVEL(JL,JK)+0.5_JPRB*RG*(PMFU(JL,JK)+PMFD(JL,JK)+ZMFDN)
    ZWTOT=MIN(ZDPMXDT,MAX(-ZDPMXDT,ZWTOT))
    ZDTFLEN=0.0_JPRB
    ZZZDT=PHRSW(JL,JK)+PHRLW(JL,JK)
    ZDTDIAB(JL)=MIN(ZDPMXDT*ZDTDP,MAX(-ZDPMXDT*ZDTDP,ZZZDT))&
     & *PTSPHY+ZDTFLEN*ZQCP+RALFDCP*ZLDEFR(JL)  
    ZDTFORC(JL)=ZDTDP*ZWTOT*PTSPHY+ZDTDIAB(JL)
    ZQOLD(JL)=ZQS(JL,JK)
    ZTOLD(JL)=ZTP1(JL,JK)
    ZTP1(JL,JK)=ZTP1(JL,JK)+ZDTFORC(JL)
    ZPP(JL)=PAP(JL,JK)
    LLFLAG(JL)=.TRUE.
  ENDDO

  IK=JK
  ICALL=4
  ICALL=5
  CALL CUADJTQ &
   & (KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,     &
   & IK,&
   & ZPP,      ZTP1,       ZQS,      LLFLAG,   ICALL)  

  DO JL=KIDIA,KFDIA
    ZDQSDT(JL)=ZQS(JL,JK)-ZQOLD(JL)
    ZQS(JL,JK)=ZQOLD(JL)
    ZTP1(JL,JK)=ZTOLD(JL)
  ENDDO

!----------------------------------------------------------------------
! 3.6a  ZDQSDT(JL) > 0:  EVAPORATION OF CLOUDS
!----------------------------------------------------------------------
! Erosion term is LINEAR in L
! Changed to be uniform idistribution in cloud region

  DO JL=KIDIA,KFDIA

! Previous function based on DELTA DISTRIBUTION in cloud:
    ZLEVAP=MAX(ZDQSDT(JL),0.0_JPRB)
    ZLEVAP=ZA(JL,JK)*MIN(ZLEVAP,ZLCLD(JL))
    ZLEVAP=MIN(ZLEVAP,ZEVAPLIM(JL))
    ZLEVAP=MIN(ZLEVAP,MAX(ZQS(JL,JK)-ZQP1(JL,JK),0.0_JPRB))
    ZSOLLQ(JL)=ZSOLLQ(JL)-ZLEVAP
  ENDDO

!----------------------------------------------------------------------
! 3.6b ZDQSDT(JL) < 0: FORMATION OF CLOUDS
!----------------------------------------------------------------------
! (1) Increase of lwc in existing clouds

  DO JL=KIDIA,KFDIA
    LLO1=ZA(JL,JK) > ZEPSEC.AND.ZDQSDT(JL) <= -RLMIN
    IF(LLO1) THEN
      ZLCOND1=-ZDQSDT(JL)
!      ZLCOND1=MAX(ZLCOND1,_ZERO_) !new limiter

!old limiter:
      IF(ZA(JL,JK) > 0.99_JPRB) THEN
        ZCOR=1.0_JPRB/(1.0_JPRB-RETV*ZQS(JL,JK))
        ZCDMAX=(ZQP1(JL,JK)-ZQS(JL,JK))/&
         & (1.0_JPRB+ZCOR*ZQS(JL,JK)*FOEDEM(ZTP1(JL,JK)))  
      ELSE
        ZCDMAX=(ZQP1(JL,JK)-ZA(JL,JK)*ZQS(JL,JK))/ZA(JL,JK)
      ENDIF
      ZLCOND1=MAX(MIN(ZLCOND1,ZCDMAX),0.0_JPRB)

! moved to complete term in one place
      ZLCOND1=ZA(JL,JK)*ZLCOND1
      IF(ZLCOND1 < RLMIN) ZLCOND1=0.0_JPRB
      ZSOLLQ(JL)=ZSOLLQ(JL)+ZLCOND1
    ENDIF
  ENDDO

! (2) Generation of new clouds (da/dt>0)

  DO JL=KIDIA,KFDIA
    LLO2=ZDQSDT(JL) <= -RLMIN .AND. ZA(JL,JK)<1.0_JPRB .AND.JK <= KBOTSC(JL)-1
    IF(LLO2) THEN
!---------------------------
! critical relative humidity
!---------------------------
      ZRHC=RAMID
      ZSIGK=PAP(JL,JK)/PAPH(JL,KLEV+1)
      IF(ZSIGK > 0.8_JPRB) THEN
        ZRHC=RAMID+(1.0_JPRB-RAMID)*((ZSIGK-0.8_JPRB)/0.2_JPRB)**2
      ENDIF
      ZBOTT=ZTRPAUS(JL)+0.2_JPRB
      IF(ZSIGK < ZBOTT) THEN
        ZRHC=RAMID+(1.0_JPRB-RAMID)*MIN(((ZBOTT-ZSIGK)/0.2_JPRB)**2,1.0_JPRB)
      ENDIF
      LLO3=ZQP1(JL,JK) >= ZRHC*ZQS(JL,JK) .AND. ZQP1(JL,JK)<ZQS(JL,JK)
      IF(LLO3) THEN
! Linear term:
!        ZACOND(JL)=-(_ONE_-ZA(JL,JK))**2.*ZDQSDT(JL)/&
!         &MAX(_TWO_*(ZQS(JL,JK)-ZQP1(JL,JK)),ZEPSEC)

! Nonlinear term:
        ZACOND(JL)=-(1.0_JPRB-ZA(JL,JK))*ZDQSDT(JL)/&
         & MAX(2.0_JPRB*(ZQS(JL,JK)-ZQP1(JL,JK)),ZEPSEC)  

        ZACOND(JL)=MIN(ZACOND(JL),1.0_JPRB)  !PUT THE LIMITER BACK

! Linear term:
!        ZLCOND2=-ZDQSDT(JL)*_HALF_*ZACOND(JL) !mine linear

! Nonlinear term:
        ZDACOND=(1.0_JPRB-(1.0_JPRB-ZA(JL,JK))*EXP(-ZACOND(JL)))-ZA(JL,JK)
        ZLCOND2=-ZDQSDT(JL)*0.5_JPRB*ZDACOND

! new limiter formulation
        ZZDL=2.0_JPRB*(ZQS(JL,JK)-ZQP1(JL,JK))/MAX(ZEPSEC,1.0_JPRB-ZA(JL,JK))
        IF (ZDQSDT(JL)<-ZZDL) THEN
          ZLCONDLIM=(ZA(JL,JK)-1.0_JPRB)*ZDQSDT(JL)-ZQS(JL,JK)+ZQP1(JL,JK)
          ZLCOND2=MIN(ZLCOND2,ZLCONDLIM)
        ENDIF
        ZLCOND2=MAX(ZLCOND2,0.0_JPRB)

        IF(ZLCOND2 < RLMIN .OR. (1.0_JPRB-ZA(JL,JK))<ZEPSEC ) THEN
          ZLCOND2=0.0_JPRB
          ZACOND(JL)=0.0_JPRB
        ENDIF
        IF(ZLCOND2 == 0.0_JPRB) ZACOND(JL)=0.0_JPRB

! large-scale generation is LINEAR in A and LINEAR in L
!        ZSOLAC(JL)=ZSOLAC(JL)+ZACOND(JL) !linear
        ZSOLAA(JL)=ZSOLAA(JL)+ZACOND(JL)  !nonlinear
        ZSOLLQ(JL)=ZSOLLQ(JL)+ZLCOND2
      ENDIF
    ENDIF
  ENDDO

!######################################################################
!              4  *** PRECIPITATION PROCESSES ***
!######################################################################
!    Conversion of cloud water into precipitation.
!    cloud physics following h.sundquist (1988)
!    for warm clouds and mixed water/ice clouds
!    and heymsfield and donner(1990) for ice clouds.
!    note that we distinguish actual cloud cover
!    and fractional cover of precipitation area.
!    we assume that at lowest model level all condensed
!    cloud water is converted into precipitation
!    --------------------------------------------
!    Account for transfer of precipitation
!    from cloudy to clear regions and vice versa,
!    correct precip flux and adl for ice sedimentation
!----------------------------------------------------------------------

!-----------------------------------------------------------------------
! 4.0 LIQUID FOR PRECIP CALCULATION - SET LLFLAG
!----------------------------------------------------------------------
  DO JL=KIDIA,KFDIA
!    ZAPR(JL,JK)=ZA(JL,JK)+(_ONE_-ZA(JL,JK))*(_ONE_-EXP(-ZADETR(JL)))
!    ZCLDPR(JL)=(ZL(JL,JK)+PLUDE(JL,JK))/MAX(ZAPR(JL,JK),ZEPSEC)
    ZAPR(JL,JK)=ZA(JL,JK)
    ZCLDPR(JL) =ZL(JL,JK)/MAX(ZAPR(JL,JK),ZEPSEC)
    LLFLAG(JL)=ZCLDPR(JL) > RLMIN .AND. ZAPR(JL,JK) > ZEPSEC
  ENDDO

  DO JL=KIDIA,KFDIA

!----------------------------------------------------------------------
! 4.1 CLOUD/PRECIP OVERLAP
!----------------------------------------------------------------------
!  calculate total cloud cover for use in cloud/precip overlap
!  Note: it is crucially important that this overlap calculation
!  always uses self-consistent cloud cover profiles. (Either ZA or 
!  ZAPR), otherwise fractions > 1 can occur.

    IF(JK>1)THEN
      ZTCCM1=ZTCC(JL)
      ZTCC(JL) = 1.0_JPRB - (  (1.0_JPRB-ZTCC(JL))*&
       & (1.0_JPRB - MAX(ZAPR(JL,JK),ZAPR(JL,JK-1)))/&
       & (1.0_JPRB - MIN(ZAPR(JL,JK-1),1.0_JPRB-1.E-06_JPRB)) )  
      ZDTCC=ZTCC(JL)-ZTCCM1
    ELSE
      ZTCC(JL) = ZAPR(JL,JK)
      ZDTCC=0.0_JPRB
    ENDIF

!-----------------------------------------------------------------
!  calculate correction for ice sedimentation in overlapping cloud
!  affects both precip flux and precip area in cloudy sky and
!  ice tendency in current level
!-----------------------------------------------------------------
    IF (JK > 1) THEN
      IF(ZAPR(JL,JK) > ZEPSEC.AND.ZSEDFLX(JL) > 0.0_JPRB.AND.&
         & ZTP1(JL,JK) <= RTICE) THEN  
        ZAOVLP=MIN(ZAPR(JL,JK)-ZDTCC,ZAPR(JL,JK-1))
        ZSOLLS(JL,JK)=ZSOLLS(JL,JK)+ZAOVLP*ZSEDFLX(JL)*ZDTGDP(JL)
        PFPLSN(JL,JK)=PFPLSN(JL,JK)-ZAOVLP*ZSEDFLX(JL)
        PFPLSN(JL,JK+1)=PFPLSN(JL,JK+1)-ZAOVLP*ZSEDFLX(JL)
      ELSE
        ZAOVLP=0.0_JPRB
      ENDIF

!-------------------------------------------------------------
! calculate clear-cloudy and cloudy-clear transitions of precip
! following the overlap assumptions
!-------------------------------------------------------------
      ZDACLDCLR=ZCOVPCLD(JL)-MIN(ZAPR(JL,JK)-zdtcc,ZCOVPCLD(JL))
      ZDPRECLDCLR=ZPRECLD(JL)*ZDACLDCLR/MAX(ZCOVPCLD(JL),ZEPSEC)
      ZDACLRCLD=MAX(0.0_JPRB,&
       & MIN(ZCOVPCLR(JL),ZAPR(JL,JK)-zdtcc-ZAPR(JL,JK-1)))  
      ZDPRECLRCLD=ZPRECLR(JL)*ZDACLRCLD/MAX(ZCOVPCLR(JL),ZEPSEC)
      ZCOVPCLR(JL)=ZCOVPCLR(JL)+ZDACLDCLR-ZDACLRCLD
      ZCOVPCLD(JL)=ZCOVPCLD(JL)-ZDACLDCLR+ZDACLRCLD
      ZPRECLR(JL)=ZPRECLR(JL)+ZDPRECLDCLR-ZDPRECLRCLD
      ZPRECLD(JL)=ZPRECLD(JL)-ZDPRECLDCLR+ZDPRECLRCLD-zaovlp*zsedflx(jl)
      if(zprecld(jl) < zepsec) ZCOVPCLD(JL)=0.0_JPRB
    ENDIF
  ENDDO

!--------------------------------------------------------------
! If Supersaturation is converted to rain, do it here after the 
! precip overlap calculation
!--------------------------------------------------------------
  DO JL=KIDIA,KFDIA
    IF (ZPRCADJ(JL) > ZEPSEC) THEN
      ZDPR=ZPRCADJ(JL)/ZDTGDP(JL)
      ZPRECLD(JL)=ZPRECLD(JL)+ZAPR(JL,JK)*ZDPR
      ZPRECLR(JL)=ZPRECLR(JL)+(1.0_JPRB-ZAPR(JL,JK))*ZDPR
      ZCOVPCLD(JL)=ZAPR(JL,JK)
      ZCOVPCLR(JL)=1.0_JPRB-ZAPR(JL,JK)
      ZALFAW=FOEALFA(ZTP1(JL,JK))
      PFPLSN(JL,JK+1)=PFPLSN(JL,JK+1)+(1.0_JPRB-ZALFAW)*ZDPR
      PFPLSL(JL,JK+1)=PFPLSL(JL,JK+1)+ZALFAW*ZDPR
    ENDIF
  ENDDO

!----------------------------------------------------------------------
! 4.2 ICE CLOUDS: SEDIMENTATION OF ICE
!----------------------------------------------------------------------
  DO JL=KIDIA,KFDIA
    ZSEDFLX(JL)=0.0_JPRB
    IF(ZTP1(JL,JK) <= RTICE) THEN
      IF(LLFLAG(JL)) THEN
        ZRHO=PAP(JL,JK)/(RD*ZTP1(JL,JK))

!----------------------------------------------------
!  diagnose amount of small ice crystals 
!  (McFarquhar and Heymsfield, JAS  1 September 1997)
!----------------------------------------------------
        ZICEGM3=1000._JPRB*ZRHO*(ZCLDPR(JL))
        ZSMICEGM3=MIN(ZICEGM3,RASMICE*(ZICEGM3**RBSMICE))
        ZALFASMICE(JL)=ZSMICEGM3/ZICEGM3
        ZLGICEGM3=MAX(0.0_JPRB,ZICEGM3-ZSMICEGM3)

!-------------------------------------------------------
!  calculate fall speed assuming large particles 
!  fall with formulation of Heymsfield and Donner (1990)
!-------------------------------------------------------
        ZVICELG=2.3_JPRB*(ZLGICEGM3/1000._JPRB)**0.16_JPRB
        ZVICESM=0.15_JPRB

        ZVICE=ZVICESM*ZALFASMICE(JL)+ZVICELG*(1.0_JPRB-ZALFASMICE(JL))
        ZPRICE=ZRHO*ZDTGDP(JL)*ZVICE
        ZALFASMICE(JL)=ZALFASMICE(JL)*ZVICESM/MAX(ZEPSEC,ZVICE)

        ZSOLLB(JL)=ZSOLLB(JL)+ZPRICE
      ENDIF !llflag
    ENDIF
  ENDDO

!----------------------------------------------------------------------
! 4.3 WARM CLOUDS AND MIXED WATER/ICE CLOUDS
!----------------------------------------------------------------------
  DO JL=KIDIA,KFDIA
    IF(ZTP1(JL,JK) > RTICE) THEN
      IF(LLFLAG(JL)) THEN

!------------------------------------------------------
! Parameters for Bergeron-Findeisen process ( T < -5C )
!------------------------------------------------------
        ZDT=MIN(RTBER-RTICE,MAX(RTBER-ZTP1(JL,JK),0.0_JPRB))
        ZCBF=1.0_JPRB+RPRC2*SQRT(ZDT)
        ZZCO=ZCKCODT*ZCBF
        ZLCRIT=RCLCRIT/ZCBF
!----------------------------------------------
! parameters for cloud collection by rain drops
!----------------------------------------------
        ZPRECIP=ZPRECLD(JL)/MAX(ZEPSEC,ZCOVPCLD(JL))
        ZCFPR=1.0_JPRB+RPRC1*SQRT(MAX(ZPRECIP,0.0_JPRB))*&
         & ZCOVPCLD(JL)/ZAPR(JL,JK)  
        ZZCO=ZZCO*ZCFPR
        ZLCRIT=ZLCRIT/MAX(ZCFPR,ZEPSEC)
        ZALFAW=FOEALFA(ZTP1(JL,JK))
        ZALFAW=1.0_JPRB
        ZPRWARM(JL)=ZALFAW*ZZCO*(1.0_JPRB-EXP(-(ZCLDPR(JL)/ZLCRIT)**2))

! calculate coeff for nonlinear precip term
        ZSOLLB(JL)=ZSOLLB(JL)+ZPRWARM(JL)
      ENDIF !llflag
    ENDIF
  ENDDO

!######################################################################
!              5  *** SOLVERS FOR A AND L ***
!######################################################################

!----------------------------------------------------------------------
!  5.0 SOLVER FOR A
!----------------------------------------------------------------------
  DO JL=KIDIA,KFDIA
    IF (ZSOLAA(JL)+ZSOLAB(JL)>ZEPSEC) THEN
      ZINT=EXP(-(ZSOLAA(JL)+ZSOLAB(JL)))
      ZANEW=(ZSOLAA(JL)+ZSOLAC(JL))/(ZSOLAA(JL)+ZSOLAB(JL))&
       & *(1.0_JPRB-ZINT)+ZA(JL,JK)*ZINT  
    ELSE 
      ZANEW=ZA(JL,JK)+ZSOLAC(JL)
    ENDIF
    ZANEW=MIN(1.0_JPRB,MAX(0.0_JPRB,ZANEW))
    ZDA(JL,JK)=ZANEW-ZAORIG(JL,JK)
  ENDDO

!----------------------------------------------------------------------
!  5.1 SOLVER FOR L
!----------------------------------------------------------------------
  DO JL=KIDIA,KFDIA
    ZPRCGEN(JL)=0.0_JPRB
    ZC=ZSOLLQ(JL)+ZSOLLS(JL,JK)
    ZB=ZSOLLB(JL)
    IF (ZB>0.0_JPRB) THEN
      ZINT=EXP(-ZB)
      ZCLDNEW(JL)=ZL(JL,JK)*ZINT+ZC/ZB*(1.0_JPRB-ZINT)
    ELSE
      ZCLDNEW(JL)=ZL(JL,JK)+ZC
    ENDIF

!--------------------------------------------------------
! new limiter:
! While L is non zero, all terms are unlimited
! For the part of the timestep where L is zero, the 
! negative explicit terms are capped to equal exactly 
! the source (sacred) transport terms in ZSOLLS
!--------------------------------------------------------
    IF (ZCLDNEW(JL)<0.0_JPRB) THEN
!----------------------
! calculate when L=ZERO
!----------------------
      IF (ZB>0.0_JPRB) THEN
        ZDTLZ(JL)=-LOG(ZC/(ZC-ZB*ZL(JL,JK)))/ZB
      ELSE
        ZDTLZ(JL)=ZL(JL,JK)/MAX((ZL(JL,JK)-ZCLDNEW(JL)),ZEPSEC)
      ENDIF
      ZDTLZ(JL)=MIN(MAX(0.0_JPRB,ZDTLZ(JL)),1.0_JPRB)
      ZSOLLQ(JL)=ZDTLZ(JL)*ZSOLLQ(JL)-(1.0_JPRB-ZDTLZ(JL))*ZSOLLS(JL,JK)
      ZCLDNEW(JL)=0.0_JPRB
    ENDIF
  ENDDO

!------------------------------
! calculate precipitation rates
!------------------------------
  DO JL=KIDIA,KFDIA    
    ZPRCGEN(JL)=ZL(JL,JK)+ZSOLLQ(JL)+ZSOLLS(JL,JK)-ZCLDNEW(JL)
    ZPRCGEN(JL)=MAX(0.0_JPRB,ZPRCGEN(JL))
    ZDL(JL)=ZCLDNEW(JL)-ZLORIG(JL,JK)

!------------------------------------------------------
! Now ZPRGEN contains terms:
!   (a) Precip generation (including falling ice)
!   (b) Cloud top entrainment
!   (c) transport to layer below (if treated implicitly)

! The IMPLICIT term is split proportionally:
!------------------------------------------------------
    IF (ZSOLLB(JL)>0.0_JPRB) THEN
!     scale the precip flux:
      ZLFLEN(JL)=ZPRCGEN(JL)*ZLFLEN(JL)/ZSOLLB(JL)
      ZLCUST(JL,JK)=ZPRCGEN(JL)*ZLCUST(JL,JK)/ZSOLLB(JL) !if lcust nonlin

!     Remove other terms from precip:
      ZPRCGEN(JL)=ZPRCGEN(JL)-ZLFLEN(JL)
      ZPRCGEN(JL)=ZPRCGEN(JL)-ZLCUST(JL,JK)  ! remove from rainfall
      ZLCUST(JL,JK)=ZLCUST(JL,JK)/ZDTGDP(JL) ! scale for next level
    ENDIF
  ENDDO

!--------------------------------
! calculate the sedimention flux:
!--------------------------------
  DO JL=KIDIA,KFDIA    
    ZLSEDIM=0.0_JPRB
    IF (ZAPR(JL,JK)>0.0_JPRB)ZLSEDIM=ZPRCGEN(JL)/ZAPR(JL,JK)
    IF(ZTP1(JL,JK)<=RTICE .AND. LLFLAG(JL)) &
     & ZSEDFLX(JL)=ZALFASMICE(JL)*ZLSEDIM/ZDTGDP(JL)  
  ENDDO

!-------------------------------
! Safety Check on precip overlap
!-------------------------------
  DO JL=KIDIA,KFDIA    
    ZDPR=ZPRCGEN(JL)/ZDTGDP(JL)
    ZPRECLD(JL)=ZPRECLD(JL)+ZDPR
    IF(ZPRECLD(JL) > 0.0_JPRB.AND.ZCOVPCLD(JL) < ZAPR(JL,JK))THEN
      ZCOVPCLD(JL)=ZAPR(JL,JK)
      IF(ZCOVPCLD(JL)+ZCOVPCLR(JL) > 1.0_JPRB) THEN
        ZCOVPCLR(JL)=1.0_JPRB-ZCOVPCLD(JL)
      ENDIF
    ENDIF
!-------------------
! Add to precip flux
!-------------------
    ZALFAW=FOEALFA(ZTP1(JL,JK))
    PFPLSL(JL,JK+1)=PFPLSL(JL,JK+1)+ZALFAW*ZDPR
    PFPLSN(JL,JK+1)=PFPLSN(JL,JK+1)+(1.0_JPRB-ZALFAW)*ZDPR
  ENDDO

!######################################################################
!              6  *** SOLVER DEPENDENT PHYSICS ***
!######################################################################

!----------------------------------------------------------------------
! 6.0 CLOUD TOP ENTRAINMENT
!----------------------------------------------------------------------
! Now back out entrainment flux, and calculate mixing of other 
! Quantities using this implied flux implicitly.
!-------------------------------------------------------------
  DO JL=KIDIA,KFDIA
    IF (ZLFLEN(JL)>0.0_JPRB .AND. JK>1) THEN
      ZQTUP=ZLFLEN(JL)*ZQTMST*ZGDPM1(JL)/ZGDP(JL)
      PTENQ(JL,JK-1)=PTENQ(JL,JK-1)+ZQTUP
      PTENT(JL,JK-1)=PTENT(JL,JK-1)-FOELDCPM(ZTP1(JL,JK-1))*ZQTUP

!------------------------------------------------------------
! Calculate implied mass-flux exchange for U,V, and S mixing:
!------------------------------------------------------------
      ZMENTR=ZLFLEN(JL)/ZQDTGDP(JL)

!---------------------------------------------------
! implicit calculation for S,U and V based on ZMENTR
!---------------------------------------------------
      ZALFA=PTSPHY*ZMENTR*ZGDPM1(JL)
      ZBETA=PTSPHY*ZMENTR*ZGDP(JL)
      ZALFA1=ZALFA/(1.0_JPRB+ZALFA)
      ZBETA1=ZBETA/(1.0_JPRB+ZBETA)
      ZXAB=1.0_JPRB/(1.0_JPRB-ZALFA1*ZBETA1)
      Z1D1PA=ZXAB/(1.0_JPRB+ZALFA)
      Z1D1PB=ZXAB/(1.0_JPRB+ZBETA)
      ZACPDT=ZA(JL,JK)*ZQCPDT
      ZADT=ZA(JL,JK)*ZQTMST
!---
! U
!---
      ZUUNEW=PU(JL,JK-1)*Z1D1PA+PU(JL,JK)*ZALFA1*Z1D1PB
      ZUDNEW=PU(JL,JK)*Z1D1PB+PU(JL,JK-1)*ZBETA1*Z1D1PA
      PTENU(JL,JK)=PTENU(JL,JK)+ZADT*(ZUDNEW-PU(JL,JK))
      PTENU(JL,JK-1)=PTENU(JL,JK-1)+ZADT*(ZUUNEW-PU(JL,JK-1))
!---
! V
!---
      ZVUNEW=PV(JL,JK-1)*Z1D1PA+PV(JL,JK)*ZALFA1*Z1D1PB
      ZVDNEW=PV(JL,JK)*Z1D1PB+PV(JL,JK-1)*ZBETA1*Z1D1PA
      PTENV(JL,JK)=PTENV(JL,JK)+ZADT*(ZVDNEW-PV(JL,JK))
      PTENV(JL,JK-1)=PTENV(JL,JK-1)+ZADT*(ZVUNEW-PV(JL,JK-1))

!------------------------------------------------------------------
! S - Note unlike original scheme, does not affect cloud via ZLCOND
!------------------------------------------------------------------
      ZSUNEW=ZSU(JL)*Z1D1PA+ZSD(JL)*ZALFA1*Z1D1PB
      ZSDNEW=ZSD(JL)*Z1D1PB+ZSU(JL)*ZBETA1*Z1D1PA
      PTENT(JL,JK)=PTENT(JL,JK)+ZACPDT*(ZSDNEW-ZSD(JL))
      PTENT(JL,JK-1)=PTENT(JL,JK-1)+ZACPDT*(ZSUNEW-ZSU(JL))
    ENDIF
  ENDDO !JL

!----------------------------------------------------------------------
! 6.1   MELTING OF SNOW 
!----------------------------------------------------------------------
  DO JL=KIDIA,KFDIA
    LLO1=PFPLSN(JL,JK+1) > 0.0_JPRB.AND.ZTP1(JL,JK) > RTT
    IF(LLO1) THEN
      ZCONS1=ZCONS1A*(1.0_JPRB+0.5_JPRB*(ZTP1(JL,JK)-RTT))
      ZFAC=ZCONS1*(PAPH(JL,JK+1)-PAPH(JL,JK))*(ZCOVPCLD(JL)+ZCOVPCLR(JL))
      ZSNMLT=MIN(PFPLSN(JL,JK+1),ZFAC*(ZTP1(JL,JK)-RTT))
      ZSMELT(JL)=ZSNMLT*ZDTGDP(JL)
      PFPLSN(JL,JK+1)=PFPLSN(JL,JK+1)-ZSNMLT
      PFPLSL(JL,JK+1)=PFPLSL(JL,JK+1)+ZSNMLT
    ENDIF
  ENDDO

!----------------------------------------------------------------------
! 6.2   EVAPORATION OF RAIN/SNOW
!----------------------------------------------------------------------
  DO JL=KIDIA,KFDIA
    ZZRH=0.7_JPRB+0.3_JPRB*ZCOVPCLR(JL)/MAX(ZEPSEC,1.0_JPRB-ZA(JL,JK))
    ZZRH=MIN(MAX(ZZRH,0.0_JPRB),1.0_JPRB)
    ZQE=(ZQP1(JL,JK)-ZA(JL,JK)*ZQS(JL,JK))/&
     & MAX(ZEPSEC,1.0_JPRB-ZA(JL,JK))  
    ZQE=MAX(0.0_JPRB,MIN(ZQE,ZQS(JL,JK)))
    ZPFPTOT=PFPLSL(JL,JK+1)+PFPLSN(JL,JK+1)
    LLO1=ZPRECLR(JL) > ZEPSEC.AND.ZQE < ZZRH*ZQS(JL,JK) &
     & .AND.ZPFPTOT > ZEPSEC  
    IF(LLO1) THEN
      ZPROLD=ZPRECLR(JL)

!--------------------------------------
! actual microphysics formula in zbeta
!--------------------------------------
      ZBETA=RG*RPECONS*(SQRT(PAP(JL,JK)/&
       & PAPH(JL,KLEV+1))/5.09E-3_JPRB*ZPROLD/&
       & MAX(ZCOVPCLR(JL),ZEPSEC))**0.5777_JPRB  

!-----------------------------------
! implicit solution for evaporation
!-----------------------------------
      ZDENOM=1+ZBETA*PTSPHY*ZCORQS(JL)
      ZDPR=ZBETA*MAX(0.0_JPRB,ZQS(JL,JK)-ZQE)/ZDENOM*&
       & (PAPH(JL,JK+1)-PAPH(JL,JK))/RG  

!------------------
! calculate limiter
!------------------
      ZCORQS1=1.0_JPRB+ZZRH*FOELDCPM(ZTP1(JL,JK))*ZDQSDTEMP(JL)
      ZDQLIM=MAX(0.0_JPRB,(ZZRH*ZQS(JL,JK)-ZQE)/ZCORQS1)
      ZDPRLIM=ZDQLIM/ZDTGDP(JL)

      ZDPR=MIN(ZDPR,zdprlim)
      ZDPR=ZCOVPCLR(JL)*ZDPR
      ZDPEVAP=MIN(ZDPR,ZPROLD)
      ZPRNEW=ZPRECLR(JL)-ZDPEVAP
      ZDPRSFL=ZDPEVAP*PFPLSL(JL,JK+1)*(1.0_JPRB/ZPFPTOT)
      PFPLSL(JL,JK+1)=PFPLSL(JL,JK+1)-ZDPRSFL
      ZREVAP(JL)=ZDPRSFL*ZDTGDP(JL)
      ZDPSSFL=ZDPEVAP*PFPLSN(JL,JK+1)*(1.0_JPRB/ZPFPTOT)
      PFPLSN(JL,JK+1)=PFPLSN(JL,JK+1)-ZDPSSFL
      ZSEVAP(JL)=ZDPSSFL*ZDTGDP(JL)

      ZPRECLR(JL)=ZPRNEW
      IF (ZPRECLR(JL) == 0.0_JPRB) ZCOVPCLR(JL)=0.0_JPRB
    ENDIF
  ENDDO

!######################################################################
!              7  *** UPDATE TENDANCIES ***
!######################################################################
  DO JL=KIDIA,KFDIA
    ZLNEW=ZLORIG(JL,JK)+ZDL(JL)
    ZANEW=ZAORIG(JL,JK)+ZDA(JL,JK)
!-------------------------------------
!   safety checks:
!   1. Small cloud or cloud fraction:
!   2. Clouds too thick:
!   3. Cloud fraction too large
!-------------------------------------
    LLO1=ZLNEW <= RLMIN
    IF(LLO1) THEN
      ZLNEG(JL,JK)=-ZLNEW
      ZDA(JL,JK)=-ZAORIG(JL,JK)
      ZDL(JL)=-ZLORIG(JL,JK)
      ZLADJ(JL,JK)=ZLADJ(JL,JK)+ZLNEW
      ZLNEW=0.0_JPRB
    ENDIF
    LLO1=(ZLNEW/MAX(ZANEW,RAMIN) > RCLDMAX)
    IF(LLO1) THEN
      ZANEW=MIN(1.0_JPRB,MAX(0.0_JPRB,ZLNEW/RCLDMAX))
      ZDA(JL,JK)=ZANEW-ZAORIG(JL,JK)
    ENDIF
    IF(ZANEW > 1.0_JPRB) THEN
      ZDA(JL,JK)=1.0_JPRB-ZAORIG(JL,JK)
    ENDIF

!--------------------------------
! Evaporation condensation terms
!--------------------------------
    ZDQ=ZSOLLQ(JL)-ZLADJ(JL,JK)-ZREVAP(JL)-ZSEVAP(JL)
    ZDT=FOELDCPM(ZTP1(JL,JK))*(ZSOLLQ(JL)-ZLADJ(JL,JK))&
     & -RALVDCP*ZREVAP(JL)-RALSDCP*ZSEVAP(JL)-RALFDCP*ZSMELT(JL)&
     & +RALFDCP*ZLDEFR(JL)  

!------------------
! Update tendancies
!------------------
    PTENQ(JL,JK)=PTENQ(JL,JK)-ZDQ*ZQTMST
    PTENT(JL,JK)=PTENT(JL,JK)+ZDT*ZQTMST
    PTENA(JL,JK)=PTENA(JL,JK)+ZDA(JL,JK)*ZQTMST

!------------------------------------------------------------------
! check for supersaturation when Semi-Langrangian advection is off
!------------------------------------------------------------------
    IF( .NOT. LDSLPHY ) THEN
      ZQTUP=PQORIG(JL,JK)+PTSPHY*PTENQ(JL,JK)
      ZQTDN=PTORIG(JL,JK)+PTSPHY*PTENT(JL,JK)
      ZQSAT=FOEEWM(ZQTDN)/PAP(JL,JK)
      ZQSAT=MIN(0.5_JPRB,ZQSAT)
      ZQSAT=ZQSAT/(1.0_JPRB-RETV*ZQSAT)
!xmk  IF (ZQTUP>ZQSAT) THEN 
      IF (ZQTUP/ZQSAT>1.00001_JPRB) THEN   ! safety for qsat accuracy 
        ZCOND=ZQTUP-ZQSAT
        ZCOND=ZCOND/PTSPHY
        PTENA(JL,JK)=(1.0_JPRB-PAORIG(JL,JK))/PTSPHY
        PTENQ(JL,JK)=PTENQ(JL,JK)-ZCOND
        PTENT(JL,JK)=PTENT(JL,JK)+FOELDCPM(ZTP1(JL,JK))*ZCOND
        ZDL(JL)=ZDL(JL)+ZCOND*PTSPHY
      ENDIF
    ENDIF

!-------------------------------------------------------
! calculate tendancy for cloud (will be moved to SLTEND)
!-------------------------------------------------------
    ZALFAW=FOEALFA(ZTP1(JL,JK))
    IF( LDSLPHY ) THEN
      PLINEW(JL,JK) = ZLORIG(JL,JK) + ZDL(JL)
      ZLNEW =       ZALFAW  * PLINEW(JL,JK)
      ZINEW =(1.0_JPRB-ZALFAW) * PLINEW(JL,JK)
      PTENL(JL,JK) = PTENL(JL,JK) + (ZLNEW-PL(JL,JK)) * ZQTMST
      PTENI(JL,JK) = PTENI(JL,JK) + (ZINEW-PI(JL,JK)) * ZQTMST
    ELSE
      ZLINEW = ZLORIG(JL,JK) + ZDL(JL)
      ZLNEW  =       ZALFAW  * ZLINEW
      ZINEW  =(1.0_JPRB-ZALFAW) * ZLINEW
      PTENL(JL,JK) = (ZLNEW-PL(JL,JK)) * ZQTMST
      PTENI(JL,JK) = (ZINEW-PI(JL,JK)) * ZQTMST
    ENDIF

  ENDDO

!----------------------------------------------------------------------
! variables needed for next level
!----------------------------------------------------------------------
  DO JL=KIDIA,KFDIA
    ZEVAPLIMM1(JL)=ZEVAPLIM(JL)
  ENDDO

!----------------------------------------------------------------------
!                       END OF VERTICAL LOOP
!----------------------------------------------------------------------
ENDDO

!######################################################################
!              8  *** FLUX/DIAGNOSTICS COMPUTATIONS ***
!######################################################################

!-----------------------------------------
! postprocessing of precipitation fraction
!-----------------------------------------
DO JL=KIDIA,KFDIA
  PCOVPTOT(JL)=ZCOVPCLD(JL)+ZCOVPCLR(JL)
ENDDO

!--------
! Fluxes:
!--------
DO JL=KIDIA,KFDIA
  PFSQLF(JL,1) =0.0_JPRB
  PFSQIF(JL,1) =0.0_JPRB
  PFCQLNG(JL,1)=0.0_JPRB
  PFCQNNG(JL,1)=0.0_JPRB
ENDDO

ZRG_R=1.0_JPRB/RG
DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
!   ZGDPH=-RG/(PAPH(JL,JK+1)-PAPH(JL,JK))*PTSPHY
    ZGDPH_R=-ZRG_R*(PAPH(JL,JK+1)-PAPH(JL,JK))*ZQTMST
    ZALFAW=FOEALFA(ZTP1(JL,JK))
    PFSQLF(JL,JK+1)=ZALFAW*(ZDL(JL)-PLUDE(JL,JK))*ZGDPH_R+PFSQLF(JL,JK)
    PFSQIF(JL,JK+1)=(1.0_JPRB-ZALFAW)*(ZDL(JL)-PLUDE(JL,JK))*ZGDPH_R+&
     & PFSQIF(JL,JK)  
    PFCQLNG(JL,JK+1)=ZALFAW*ZLNEG(JL,JK)*ZGDPH_R+PFCQLNG(JL,JK)
    PFCQNNG(JL,JK+1)=(1.0_JPRB-ZALFAW)*ZLNEG(JL,JK)*ZGDPH_R+PFCQNNG(JL,JK)
  ENDDO
ENDDO

!-----------------------------------
! enthalpy flux due to precipitation
!-----------------------------------
DO JK=1,KLEV+1
  DO JL=KIDIA,KFDIA
    PFHPSL(JL,JK)=-RLVTT*PFPLSL(JL,JK)
    PFHPSN(JL,JK)=-RLSTT*PFPLSN(JL,JK)
  ENDDO
ENDDO

!----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CLOUDSC',1,ZHOOK_HANDLE)
END SUBROUTINE CLOUDSC
