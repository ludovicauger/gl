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
!-- arrays for aerosol-cloud interactions
!!! & PQAER,    KAER, &
 & PLCRIT_AER,PICRIT_AER,&
 & PRE_LIQ,  PRE_ICE,&
 & PCCN,     PNICE,&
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

!     A.TOMPKINS     E.C.M.W.F.     2002   NEW NUMERICS
!        01-05-22 : D.Salmond   Safety modifications
!        02-05-29 : D.Salmond   Optimisation
!        03-01-13 : J.Hague     MASS Vector Functions  J.Hague
!        03-10-01 : M.Hamrud    Cleaning
!        04-12-14 : A.Tompkins  New implicit solver and physics changes
!        04-12-03 : A.Tompkins & M.Ko"hler  moist PBL
!        19-01-09 : P.Bechtold  Changed increased RCLDIFF value for KTYPE=2

!     G.Mozdzynski  09-Jan-2006  EXP security fix

!     SWITCHES.
!     --------

!          LCLOUD=.TRUE.   PREDICTION OF CONV/STRAT CLOUD-FIELDS

!     MODEL PARAMETERS
!     ----------------

!     RCLDIFF:    PARAMETER FOR EROSION OF CLOUDS
!     RCLCRIT:    THRESHOLD VALUE FOR RAIN AUTOCONVERSION
!     RLCRITSNOW:    THRESHOLD VALUE FOR SNOW AUTOCONVERSION
!     RKCONV:     PARAMETER FOR AUTOCONVERSION OF CLOUDS (KESSLER)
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
 & RTICE    ,RTICECU  ,&
 & RTWAT_RTICE_R      ,RTWAT_RTICECU_R,&
 & RKOOP1   ,RKOOP2
USE YOECLDP  , ONLY : RAMID     ,RCLDIFF  ,RKCONV   ,&
 & RPRC1    ,RPRC2    ,RCLDMAX  ,RPECONS  ,RTAUMEL  ,&
 & RAMIN    ,RLMIN    ,&
 & RLCRITSNOW         ,RCLCRIT  ,RSNOWLIN1,RSNOWLIN2,&
 & RKOOPTAU ,NSSOPT   ,RVICE    ,RCLDTOPP ,&
 & RNICE    ,RCCN     ,&
 & LAERLIQAUTOLSP, LAERLIQCOLL, LAERICESED, LAERICEAUTO    
USE YOMJFH   , ONLY : N_VMASS

IMPLICIT NONE

! -   INPUT ARGUMENTS.
!     -------------------
! PLCRIT_AER : critical liquid mmr for rain autoconversion process
! PICRIT_AER : critical liquid mmr for snow autoconversion process
! PRE_LIQ : liq Re
! PRE_ICE : ice Re
! PCCN    : liquid cloud condensation nuclei
! PNICE   : ice number concentration (cf. CCN)

REAL(KIND=JPRB)   ,INTENT(IN)    :: PLCRIT_AER(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PICRIT_AER(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRE_LIQ(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRE_ICE(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCCN(KLON,KLEV)     ! liquid cloud condensation nuclei
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNICE(KLON,KLEV)    ! ice number concentration (cf. CCN)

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
REAL(KIND=JPRB) :: &
!  convection terms
!  large scale terms
 & ZLCOND1,     ZLCOND2,&
 & ZLEVAP,      ZLEROS,&
! autoconversion terms
 & ZRAINAUT(KLON), ZSNOWAUT(KLON), &
 & ZLIQCLD(KLON),  ZICECLD(KLON), &
! clean up terms
 & ZLADJ(KLON,KLEV)

!---local fields
REAL(KIND=JPRB) ::     ZQS(KLON,KLEV),         ZLCLD(KLON),&
 & ZACOND, &
 & ZAEROS, &
 & ZREVAP(KLON),           ZSEVAP(KLON),&
 & ZSMELT(KLON),           ZRFREEZE(KLON),&
 & ZPRCADJ(KLON),          ZDQSDT(KLON),&
 & ZTOLD(KLON),            ZQOLD(KLON),            ZPP(KLON),&
 & ZDTGDP(KLON),           ZTRPAUS(KLON),&
 & ZCOVPCLR(KLON),         ZCOVPCLD(KLON),&
 & ZPRECLR(KLON),          ZPRECLD(KLON),&
 & ZTCC(KLON),             ZSEDFLX(KLON)  
REAL(KIND=JPRB) ::     ZDTFORC(KLON),          ZDTDIAB(KLON)
REAL(KIND=JPRB) ::     ZTP1(KLON,KLEV),        ZQP1(KLON,KLEV)
REAL(KIND=JPRB) ::     ZLDEFR(KLON)
REAL(KIND=JPRB) ::     ZLDIFDT(KLON,KLEV),&
 & ZDTGDPF(KLON),&
 & ZMFLXDP(KLON),          ZLCUST(KLON),&
 & ZACUST(KLON)

REAL(KIND=JPRB) ::     ZTMP1(KLON),ZTMP2(KLON),ZTMP3(KLON)
REAL(KIND=JPRB) ::     ZTMP4(KLON),ZTMP5(KLON),ZTMP6(KLON)
REAL(KIND=JPRB) ::     ZALFAWM(KLON), ZFOELDCPMA(KLON)

!  accumulators of A,B,and C factors for cloud equations *AMT*
REAL(KIND=JPRB) :: ZSOLAB(KLON), & ! -ve implicit CC
         &ZSOLAC(KLON), & ! linear CC
         &ZSOLLB(KLON), & ! -ve implicit ql terms 
         &ZSOLLQ(KLON), & ! linear source/sink (with latent heat L<->Q)
         &ZSOLLS(KLON), & ! Linear source/sink (with no latent heating,no clip)
         &ZLNEW,ZLNEWM1(KLON) , &
         &ZANEW,ZANEWM1(KLON) 

REAL(KIND=JPRB) :: &
 & ZGDP(KLON), &
 & ZCORQS(KLON),           ZDQSDTEMP(KLON), &
 & ZEVAPLIM(KLON)

REAL(KIND=JPRB) :: ZPRCGEN(KLON)

!---for flux calculation
REAL(KIND=JPRB) ::     ZDL(KLON,KLEV),          ZDA(KLON)
REAL(KIND=JPRB) ::     ZL(KLON,KLEV),           ZA(KLON,KLEV)
REAL(KIND=JPRB) ::     ZLNEG(KLON,KLEV),        ZFOEEWMT(KLON,KLEV)
REAL(KIND=JPRB) ::     ZAORIG(KLON,KLEV), ZLORIG(KLON,KLEV)
LOGICAL ::  LLFLAG(KLON)

INTEGER(KIND=JPIM) :: ICALL, IK, JK, JL, JLEN, ICLDTOP

REAL(KIND=JPRB) ::  &
 & ZALFA, ZALFACU, ZALFALS, &
 & ZALFAW, ZBETA, &
 & ZBOTT, ZCBF, ZCFPR, &
 & ZCOR,&
 & ZDACLDCLR, ZDACLRCLD, ZLCONDLIM, &
 & ZDENOM, ZDPEVAP, ZDPMXDT, &
 & ZDPR, ZDPRECLDCLR, ZDPRECLRCLD, ZDPRLIM, &
 & ZDPRSFL, ZDPSSFL, ZDQ, ZDQLIM, &
 & ZDT, ZDTCC, ZDTDP, ZE, ZEPSEC, &
 & ZESDP, ZFAC, ZFACI, ZFACW, ZGDCP, ZINEW, ZLCRIT, &
 & ZLINEW, ZMFDN, ZMFUP, &
 & ZPFPTOT, ZPRECIP, ZPRNEW, ZPROLD, &
 & ZQE, &
 & ZQSAT, ZQTMST, ZRDCP, &
 & ZRHC, ZRHO, ZSIG, ZSIGK, &
 & ZSNMLT, ZTCCM1, &
 & ZVICE, ZWTOT, &
 & ZZCO, ZZDL, ZZRH, ZZZDT, ZQAD, &
 & ZQNEW, ZTNEW, &
 & ZRG_R,ZGDPH_R,ZCONS1,ZCOND,ZCONS1A, &
 & ZCDMAX, ZLFINAL, ZQTDNEW, &
 & ZRE_ICE

REAL(KIND=JPRB) :: Z_TMP1(KFDIA-KIDIA+1)
REAL(KIND=JPRB) :: Z_TMP2(KFDIA-KIDIA+1)
REAL(KIND=JPRB) :: Z_TMP3(KFDIA-KIDIA+1)
REAL(KIND=JPRB) :: Z_TMP4(KFDIA-KIDIA+1)
REAL(KIND=JPRB) :: Z_TMP6(KFDIA-KIDIA+1)
REAL(KIND=JPRB) :: Z_TMP7(KFDIA-KIDIA+1)
REAL(KIND=JPRB) :: ZCON1,ZCON2
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! Numerical fit to wet bulb temperature
REAL(KIND=JPRB),PARAMETER :: ZTW1 = 1329.31_JPRB
REAL(KIND=JPRB),PARAMETER :: ZTW2 = 0.0074615_JPRB
REAL(KIND=JPRB),PARAMETER :: ZTW3 = 0.85E5_JPRB
REAL(KIND=JPRB),PARAMETER :: ZTW4 = 40.637_JPRB
REAL(KIND=JPRB),PARAMETER :: ZTW5 = 275.0_JPRB

REAL(KIND=JPRB) :: ZSUBSAT  ! Subsaturation for snow melting term         
REAL(KIND=JPRB) :: ZTDMTW0  ! Diff between dry-bulb temperature and 
                            ! temperature when wet-bulb = 0degC 

#include "cuadjtq.intfb.h"

!DIR$ VFUNCTION EXPHF
#include "fcttre.h"
#include "fccld.h"

!######################################################################
!             1.  *** INITIAL VALUES FOR VARIABLES ***
!######################################################################
! Save tendencies for flux calculations,
! initialize source terms and check a and l for minimum limits

IF (LHOOK) CALL DR_HOOK('CLOUDSC',0,ZHOOK_HANDLE)

ZCON1=1.0_JPRB/30000._JPRB
ZCON2=1.0_JPRB/233._JPRB
ZRG_R=1.0_JPRB/RG

IF(N_VMASS > 1) THEN
  JLEN=KFDIA-KIDIA+1
ENDIF

ICLDTOP=1
DO JK=1,KLEV
  IF (PAP(KIDIA,JK)<RCLDTOPP) ICLDTOP=JK 
ENDDO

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

    ZLADJ(JL,JK)=0.0_JPRB
    PFPLSL(JL,JK)=0.0_JPRB
    PFPLSN(JL,JK)=0.0_JPRB
    ZDL(JL,JK)=0.0_JPRB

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
ZGDCP=RG/RCPD
ZRDCP=RD/RCPD
ZCONS1A=RCPD/(RLMLT*RG*RTAUMEL)
ZEPSEC=1.E-10_JPRB

!------------------------
! Saturation Mixing Ratio
!------------------------

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    ZLDIFDT(JL,JK)=RCLDIFF*PTSPHY !original version
    IF(KTYPE(JL) == 2.AND.PLUDE(JL,JK) > ZEPSEC)&
       & ZLDIFDT(JL,JK)=5._JPRB*ZLDIFDT(JL,JK)  
  ENDDO
  IF(N_VMASS > 0) THEN ! Using Vector VMASS
    DO JL=KIDIA,KFDIA
      Z_TMP1(JL-KIDIA+1)=R3LES*(ZTP1(JL,JK)-RTT)
      Z_TMP2(JL-KIDIA+1)=R3IES*(ZTP1(JL,JK)-RTT)
      Z_TMP3(JL-KIDIA+1)=ZTP1(JL,JK)-R4LES
      Z_TMP4(JL-KIDIA+1)=ZTP1(JL,JK)-R4IES
    ENDDO
    CALL VDIV(Z_TMP6,Z_TMP1,Z_TMP3,JLEN)
    CALL VDIV(Z_TMP7,Z_TMP2,Z_TMP4,JLEN)
    CALL VEXP(Z_TMP1,Z_TMP6,JLEN)
    CALL VEXP(Z_TMP2,Z_TMP7,JLEN)
    CALL VREC(Z_TMP3,PAP(KIDIA,JK),JLEN)

    DO JL=KIDIA,KFDIA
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
!     ZQS(JL,JK)=FOEEWM(ZTP1(JL,JK))/PAP(JL,JK)
      ZFOEEWMT(JL,JK)=MIN(FOEEWM(ZTP1(JL,JK))/PAP(JL,JK),0.5_JPRB)
      ZQS(JL,JK)=ZFOEEWMT(JL,JK)
      ZQS(JL,JK)=ZQS(JL,JK)/(1.0_JPRB-RETV*ZQS(JL,JK))
    ENDDO
  ENDIF
ENDDO

DO JL=KIDIA,KFDIA
  ZTRPAUS(JL)=0.1_JPRB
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

! reset single level variables
DO JL=KIDIA,KFDIA
  ZPRECLR(JL)=0.0_JPRB
  ZPRECLD(JL)=0.0_JPRB
  ZSEDFLX(JL)=0.0_JPRB
  ZLNEWM1(JL)=0.0_JPRB
  ZANEWM1(JL)=0.0_JPRB
  ZDA(JL)=0.0_JPRB
  ZCOVPCLR(JL)=0.0_JPRB
  ZCOVPCLD(JL)=0.0_JPRB  

  ZTCC(JL)=0.0_JPRB
ENDDO

!######################################################################
!        3.       *** PHYSICS ***
!######################################################################

DO JK=1,ICLDTOP-1
  DO JL=KIDIA,KFDIA
    ZALFAW=FOEALFA(ZTP1(JL,JK))
    IF( LDSLPHY ) THEN
      PLINEW(JL,JK) = ZLORIG(JL,JK)
    ELSE
      ZLINEW = ZLORIG(JL,JK) + ZDL(JL,JK)
      ZLNEW  =       ZALFAW  * ZLINEW
      ZINEW  =(1.0_JPRB-ZALFAW) * ZLINEW
      PTENL(JL,JK) = (ZLNEW-PL(JL,JK)) * ZQTMST
      PTENI(JL,JK) = (ZINEW-PI(JL,JK)) * ZQTMST
    ENDIF
  ENDDO
ENDDO

IF( N_VMASS > 0 )THEN
  DO JL=KIDIA,KFDIA
    ZTMP1(JL-KIDIA+1)=(-0.178)
    ZTMP2(JL-KIDIA+1)=(-0.394)
  ENDDO
ENDIF

! Large loop over levels:
DO JK=ICLDTOP,KLEV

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
    ZSNOWAUT(JL)=0.0_JPRB
    ZRAINAUT(JL)=0.0_JPRB

    ZSMELT(JL)=0.0_JPRB
    ZRFREEZE(JL)=0.0_JPRB
    ZLDEFR(JL)=0.0_JPRB
    ZLCUST(JL)=0.0_JPRB

    ZDTFORC(JL)=0.0_JPRB
    ZDTDIAB(JL)=0.0_JPRB
    ZMFLXDP(JL)=0.0_JPRB
    ZACUST(JL)=0.0_JPRB

    ZSOLAB(JL)=0.0_JPRB
    ZSOLAC(JL)=0.0_JPRB

    ZSOLLS(JL)=0.0_JPRB
    ZSOLLB(JL)=0.0_JPRB
    ZSOLLQ(JL)=0.0_JPRB

!-------------------------
! derived variables needed
!-------------------------
    ZGDP(JL)=RG/(PAPH(JL,JK+1)-PAPH(JL,JK))
    ZDTGDP(JL)=PTSPHY*ZGDP(JL)
    IF (JK>1) ZDTGDPF(JL)=PTSPHY*RG/(PAP(JL,JK)-PAP(JL,JK-1))


!-----------------------------------
! calculate dqs/dT correction factor
!-----------------------------------
    ZALFAW=FOEALFA(ZTP1(JL,JK))
    ZALFAWM(JL)=ZALFAW
    ZFACW=R5LES/((ZTP1(JL,JK)-R4LES)**2)
    ZFACI=R5IES/((ZTP1(JL,JK)-R4IES)**2)
    ZFAC=ZALFAW*ZFACW+(1.0_JPRB-ZALFAW)*ZFACI
!   ZESDP=FOEEWM(ZTP1(JL,JK))/PAP(JL,JK)
    ZESDP=ZFOEEWMT(JL,JK)
    ZCOR=1.0_JPRB/(1.0_JPRB-RETV*ZESDP) !*AMT* CORRECT BRACKETS

    ZDQSDTEMP(JL)=ZFAC*ZCOR*ZQS(JL,JK)
    ZFOELDCPMA(JL)=ZALFAW*RALVDCP+(1.0_JPRB-ZALFAW)*RALSDCP
!   ZCORQS(JL)=1.0_JPRB+FOELDCPM(ZTP1(JL,JK))*ZDQSDTEMP(JL)
    ZCORQS(JL)=1.0_JPRB+ZFOELDCPMA(JL)*ZDQSDTEMP(JL)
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

    !----------------------------
    ! supersaturation adjustments
    !----------------------------
    IF (ZTP1(JL,JK)>=RTICE .OR. NSSOPT==0) THEN
      ZFAC=1.0_JPRB
      ZFACI=PTSPHY
    ELSE
      ZFAC=ZA(JL,JK)+FOKOOP(ZTP1(JL,JK))*(1.0_JPRB-ZA(JL,JK))
      ZFACI=RKOOPTAU
    ENDIF

    !------------------------
    ! supersat test on input
    !------------------------
    IF(ZFAC*ZQS(JL,JK)<ZQP1(JL,JK)) THEN
      ZQAD=(ZQP1(JL,JK)-ZFAC*ZQS(JL,JK))/ZCORQS(JL)
      ZSOLLQ(JL)=ZSOLLQ(JL)+ZQAD
      ZSOLAC(JL)=(1.0_JPRB-ZA(JL,JK))*PTSPHY/ZFACI
    ENDIF

    !--------------------------------
    ! supersat from previous timestep
    !--------------------------------
    IF( LDSLPHY ) THEN
      IF (PSUPSAT(JL,JK)>ZEPSEC) THEN
        ZSOLLS(JL)=ZSOLLS(JL)+PSUPSAT(JL,JK)   !liquid in sacred term
        ZSOLAC(JL)=(1.0_JPRB-ZA(JL,JK))*PTSPHY/ZFACI !resets tendency
!       ZPRCADJ(JL)=PSUPSAT(JL,JK) !supersat to rain
      ENDIF
    ENDIF

    !--------------------------------
    ! in-cloud consensate amount
    !--------------------------------
    ZLCLD(JL)=ZL(JL,JK)/MAX(ZA(JL,JK),ZEPSEC)
  ENDDO

!----------------------------------------------------------------------
!  3.1      SOURCE TERMS FROM CONVECTION
!----------------------------------------------------------------------
  IF(JK < KLEV .AND. JK>=ICLDTOP) THEN
    DO JL=KIDIA,KFDIA
!--------------
!   Detrainment
!--------------
      PLUDE(JL,JK)=PLUDE(JL,JK)*ZDTGDP(JL)
      LLO1=LDCUM(JL).AND.PLUDE(JL,JK) > RLMIN.AND.PLU(JL,JK+1)> ZEPSEC
      IF(LLO1) THEN
        ZSOLAC(JL)=ZSOLAC(JL)+PLUDE(JL,JK)/PLU(JL,JK+1)
        ZSOLLS(JL)=ZSOLLS(JL)+PLUDE(JL,JK)
      !---------------------------------------------------------------------------
      ! freezing of detrained water because of different mixed phase in convection
      !---------------------------------------------------------------------------
        ZALFACU=FOEALFCU(ZTP1(JL,JK))
        ZALFALS=FOEALFA(ZTP1(JL,JK))
        ZLDEFR(JL)=MAX((ZALFACU-ZALFALS),0.0_JPRB)*PLUDE(JL,JK)
      ELSE
        PLUDE(JL,JK)=0.0_JPRB
      ENDIF
    ENDDO
  ENDIF !jk<klev


!-------------------------------------------------------------------
!   Subsidence source: uses implicit solution
!-------------------------------------------------------------------
  IF (JK>ICLDTOP)THEN
    DO JL=KIDIA,KFDIA
      ZMFUP=MAX(0.0_JPRB,(PMFU(JL,JK)+PMFD(JL,JK))*ZDTGDP(JL))
      ZLCUST(JL)=ZMFUP*ZLNEWM1(JL)
      ZACUST(JL)=ZMFUP*ZANEWM1(JL)
    ENDDO
  ENDIF

  IF (JK>ICLDTOP)THEN
    DO JL=KIDIA,KFDIA
      ZDTFORC(JL)=0.0_JPRB
      IF (ZLCUST(JL)>ZEPSEC) THEN 
        ZDTDP=ZRDCP*0.5_JPRB*(ZTP1(JL,JK-1)+ZTP1(JL,JK))/PAPH(JL,JK)
        ZDTFORC(JL)=ZDTDP*(PAP(JL,JK)-PAP(JL,JK-1))
      ENDIF
      ZQOLD(JL)=ZQS(JL,JK)
      ZTOLD(JL)=ZTP1(JL,JK)
      ZTP1(JL,JK)=ZTP1(JL,JK)+ZDTFORC(JL)
      ZTP1(JL,JK)=MAX(ZTP1(JL,JK),160.0_JPRB)
      ZPP(JL)=PAP(JL,JK)
      LLFLAG(JL)=.TRUE.
    ENDDO

    IK=JK
    ICALL=5
    CALL CUADJTQ &
     & (KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,     &
     & IK,&
     & ZPP,      ZTP1,       ZQS,      LLFLAG,   ICALL)  

    DO JL=KIDIA,KFDIA
      ZDQSDT(JL)=ZANEWM1(JL)*(ZQS(JL,JK)-ZQOLD(JL))
      ZQS(JL,JK)=ZQOLD(JL)
      ZTP1(JL,JK)=ZTOLD(JL)
      ZLFINAL=MAX(0.0_JPRB,ZLCUST(JL)-ZDQSDT(JL)) !lim to zero
      ZQTDNEW=MIN((ZLCUST(JL)-ZLFINAL),ZEVAPLIM(JL)) !no supersat
      ZLFINAL=ZLCUST(JL)-ZQTDNEW 
      ZQTDNEW=ZQTDNEW*ZQTMST
      IF (ZLFINAL<ZEPSEC) ZACUST(JL)=0.0_JPRB
      ZSOLAC(JL)=ZSOLAC(JL)+ZACUST(JL)
      ZSOLLS(JL)=ZSOLLS(JL)+ZLFINAL
      PTENQ(JL,JK)=PTENQ(JL,JK)+ZQTDNEW
!     PTENT(JL,JK)=PTENT(JL,JK)-FOELDCPM(ZTP1(JL,JK))*ZQTDNEW
      PTENT(JL,JK)=PTENT(JL,JK)-ZFOELDCPMA(JL)*ZQTDNEW
    ENDDO
  ENDIF

!-------------------------------------------------------------------
!   Subsidence sink: implicit - no CFL limit on convective mass flux
!-------------------------------------------------------------------
  DO JL=KIDIA,KFDIA
    IF(JK<KLEV) THEN
      ZMFDN=MAX(0.0_JPRB,(PMFU(JL,JK+1)+PMFD(JL,JK+1))*ZDTGDP(JL))
      ZLCUST(JL)=ZMFDN
      ZSOLAB(JL)=ZSOLAB(JL)+ZMFDN
      ZSOLLB(JL)=ZSOLLB(JL)+ZMFDN
    ENDIF
  ENDDO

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
      ZAEROS=ZLEROS/ZLCLD(JL)  !if linear term

! Erosion is -ve LINEAR in L,A

      ZSOLAC(JL)=ZSOLAC(JL)-ZAEROS !linear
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
    ZZZDT=PHRSW(JL,JK)+PHRLW(JL,JK)
    ZDTDIAB(JL)=MIN(ZDPMXDT*ZDTDP,MAX(-ZDPMXDT*ZDTDP,ZZZDT))&
     & *PTSPHY+RALFDCP*ZLDEFR(JL)  
    ZDTFORC(JL)=ZDTDP*ZWTOT*PTSPHY+ZDTDIAB(JL)
    ZQOLD(JL)=ZQS(JL,JK)
    ZTOLD(JL)=ZTP1(JL,JK)
    ZTP1(JL,JK)=ZTP1(JL,JK)+ZDTFORC(JL)
    ZTP1(JL,JK)=MAX(ZTP1(JL,JK),160.0_JPRB)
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
      ZLCOND1=MAX(-ZDQSDT(JL),0.0_JPRB) !new limiter
!old limiter:
      IF(ZA(JL,JK) > 0.99_JPRB) THEN
        ZCOR=1.0_JPRB/(1.0_JPRB-RETV*ZQS(JL,JK))
        ZCDMAX=(ZQP1(JL,JK)-ZQS(JL,JK))/&
         & (1.0_JPRB+ZCOR*ZQS(JL,JK)*FOEDEM(ZTP1(JL,JK)))  
      ELSE
        ZCDMAX=(ZQP1(JL,JK)-ZA(JL,JK)*ZQS(JL,JK))/ZA(JL,JK)
      ENDIF
      ZLCOND1=MAX(MIN(ZLCOND1,ZCDMAX),0.0_JPRB)
! end old limiter

      ZLCOND1=ZA(JL,JK)*ZLCOND1
      IF(ZLCOND1 < RLMIN) ZLCOND1=0.0_JPRB
      ZSOLLQ(JL)=ZSOLLQ(JL)+ZLCOND1
    ENDIF
  ENDDO

! (2) Generation of new clouds (da/dt>0)

  DO JL=KIDIA,KFDIA
    LLO2=ZDQSDT(JL) <= -RLMIN .AND. ZA(JL,JK)<1.0_JPRB-ZEPSEC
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

      IF (NSSOPT==0) THEN 
!       No scheme
        ZQE=(ZQP1(JL,JK)-ZA(JL,JK)*ZQS(JL,JK))/&
            & MAX(ZEPSEC,1.0_JPRB-ZA(JL,JK))  
        ZQE=MAX(0.0_JPRB,ZQE)
      ELSEIF (NSSOPT==1) THEN 
!       Tompkins 
        ZQE=(ZQP1(JL,JK)-ZA(JL,JK)*ZQS(JL,JK))/&
            & MAX(ZEPSEC,1.0_JPRB-ZA(JL,JK))  
        ZQE=MAX(0.0_JPRB,ZQE)
      ELSEIF (NSSOPT==2) THEN 
!       Lohmann and Karcher
        ZQE=ZQP1(JL,JK)  
      ELSEIF (NSSOPT==3) THEN 
!       Gierens
        ZQE=ZQP1(JL,JK)+ZL(JL,JK)
      ENDIF

      IF (ZTP1(JL,JK)>=RTICE .OR. NSSOPT==0) THEN !AMT - ISS
        ZFAC=1.0_JPRB        
      ELSE
        ZFAC=FOKOOP(ZTP1(JL,JK))
      ENDIF

      LLO3=ZQE >= ZRHC*ZQS(JL,JK)*ZFAC  .AND.ZQE<ZQS(JL,JK)*ZFAC
!      LLO3=ZQP1(JL,JK) >= ZRHC*ZQS(JL,JK)*ZFAC.AND.ZQP1(JL,JK)<ZQS(JL,JK)*ZFAC

      IF(LLO3) THEN
! Linear term:
!        ZACOND=-(1.0_JPRB-ZA(JL,JK))**2.*ZDQSDT(JL)/&
!         &MAX(2.0_JPRB*(ZQS(JL,JK)-ZQP1(JL,JK)),ZEPSEC)

! note: not **2 on 1-a term if ZQE is used. 
        ZACOND=-(1.0_JPRB-ZA(JL,JK))*ZDQSDT(JL)/&
         &MAX(2.0_JPRB*(ZFAC*ZQS(JL,JK)-ZQE),ZEPSEC)

        ZACOND=MIN(ZACOND,1.0_JPRB-ZA(JL,JK))  !PUT THE LIMITER BACK

! Linear term:
        ZLCOND2=-ZDQSDT(JL)*0.5_JPRB*ZACOND !mine linear

! new limiter formulation
        ZZDL=2.0_JPRB*(ZFAC*ZQS(JL,JK)-ZQE)/MAX(ZEPSEC,1.0_JPRB-ZA(JL,JK))
        IF (ZDQSDT(JL)<-ZZDL) THEN
!          ZLCONDLIM=(ZA(JL,JK)-1.0_JPRB)*ZDQSDT(JL)-ZQS(JL,JK)+ZQP1(JL,JK)
          ZLCONDLIM=(ZA(JL,JK)-1.0_JPRB)*ZDQSDT(JL)-ZFAC*ZQS(JL,JK)+ZQP1(JL,JK)
          ZLCOND2=MIN(ZLCOND2,ZLCONDLIM)
        ENDIF
        ZLCOND2=MAX(ZLCOND2,0.0_JPRB)

        IF(ZLCOND2 < RLMIN .OR. (1.0_JPRB-ZA(JL,JK))<ZEPSEC ) THEN
          ZLCOND2=0.0_JPRB
          ZACOND=0.0_JPRB
        ENDIF
        IF(ZLCOND2 == 0.0_JPRB) ZACOND=0.0_JPRB

! large-scale generation is LINEAR in A and LINEAR in L
        ZSOLAC(JL)=ZSOLAC(JL)+ZACOND !linear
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
!   ZALFAW=FOEALFA(ZTP1(JL,JK))
    ZALFAW=ZALFAWM(JL)
    ZLIQCLD(JL) =(ZL(JL,JK)*ZALFAW)/MAX(ZA(JL,JK),ZEPSEC)
    ZICECLD(JL) =(ZL(JL,JK)*(1.0_JPRB-ZALFAW))/MAX(ZA(JL,JK),ZEPSEC)
    LLFLAG(JL)=(ZLIQCLD(JL)+ZICECLD(JL))>RLMIN .AND. ZA(JL,JK) > ZEPSEC
  ENDDO

  DO JL=KIDIA,KFDIA

!----------------------------------------------------------------------
! 4.1 CLOUD/PRECIP OVERLAP
!----------------------------------------------------------------------
!  calculate total cloud cover for use in cloud/precip overlap
!  Note: it is crucially important that this overlap calculation
!  always uses self-consistent cloud cover profiles, 
!  otherwise fractions > 1 can occur.

    IF(JK>ICLDTOP)THEN
      ZTCCM1=ZTCC(JL)
      ZTCC(JL) = 1.0_JPRB - (  (1.0_JPRB-ZTCC(JL))*&
       & (1.0_JPRB - MAX(ZA(JL,JK),ZA(JL,JK-1)))/&
       & (1.0_JPRB - MIN(ZA(JL,JK-1),1.0_JPRB-1.E-06_JPRB)) )  
      ZDTCC=ZTCC(JL)-ZTCCM1
!-------------------------------------------------------------
! calculate clear-cloudy and cloudy-clear transitions of precip
! following the overlap assumptions
!-------------------------------------------------------------
      ZDACLDCLR=ZCOVPCLD(JL)-MIN(ZA(JL,JK)-ZDTCC,ZCOVPCLD(JL))
      ZDPRECLDCLR=ZPRECLD(JL)*ZDACLDCLR/MAX(ZCOVPCLD(JL),ZEPSEC)
      ZDACLRCLD=MAX(0.0_JPRB,&
       & MIN(ZCOVPCLR(JL),ZA(JL,JK)-ZDTCC-ZA(JL,JK-1)))  
      ZDPRECLRCLD=ZPRECLR(JL)*ZDACLRCLD/MAX(ZCOVPCLR(JL),ZEPSEC)
      ZCOVPCLR(JL)=ZCOVPCLR(JL)+ZDACLDCLR-ZDACLRCLD
      ZCOVPCLD(JL)=ZCOVPCLD(JL)-ZDACLDCLR+ZDACLRCLD
      ZPRECLR(JL)=ZPRECLR(JL)+ZDPRECLDCLR-ZDPRECLRCLD
      ZPRECLD(JL)=ZPRECLD(JL)-ZDPRECLDCLR+ZDPRECLRCLD
      IF(ZPRECLD(JL) < ZEPSEC) ZCOVPCLD(JL)=0.0_JPRB
    ELSE
      ZTCC(JL)=ZA(JL,JK)
      ZDTCC=0.0_JPRB
    ENDIF
  ENDDO

!--------------------------------------------------------------
! If Supersaturation is converted to rain, do it here after the 
! precip overlap calculation
!--------------------------------------------------------------
  DO JL=KIDIA,KFDIA
    IF (ZPRCADJ(JL) > ZEPSEC) THEN
      ZDPR=ZPRCADJ(JL)/ZDTGDP(JL)
      ZPRECLD(JL)=ZPRECLD(JL)+ZA(JL,JK)*ZDPR
      ZPRECLR(JL)=ZPRECLR(JL)+(1.0_JPRB-ZA(JL,JK))*ZDPR
      ZCOVPCLD(JL)=ZA(JL,JK)
      ZCOVPCLR(JL)=1.0_JPRB-ZA(JL,JK)
!     ZALFAW=FOEALFA(ZTP1(JL,JK))
      ZALFAW=ZALFAWM(JL)
      PFPLSN(JL,JK+1)=PFPLSN(JL,JK+1)+(1.0_JPRB-ZALFAW)*ZDPR
      PFPLSL(JL,JK+1)=PFPLSL(JL,JK+1)+ZALFAW*ZDPR
    ENDIF
  ENDDO

  IF( N_VMASS > 0 )THEN
    DO JL=KIDIA,KFDIA
      ZTMP3(JL-KIDIA+1)=PAP(JL,JK)*ZCON1
      ZTMP4(JL-KIDIA+1)=ZTP1(JL,JK)*ZCON2
    ENDDO
    CALL VPOW(ZTMP5,ZTMP3,ZTMP1,KFDIA-KIDIA+1)
    CALL VPOW(ZTMP6,ZTMP4,ZTMP2,KFDIA-KIDIA+1)
  ENDIF

!----------------------------------------------------------------------
! 4.2 ICE CLOUDS: SEDIMENTATION OF ICE
!----------------------------------------------------------------------
  DO JL=KIDIA,KFDIA
    IF (JK>ICLDTOP) THEN
!------------------
! source from above
!------------------
      ZSEDFLX(JL)=ZSEDFLX(JL)*ZLNEWM1(JL)   ! contribution to i
      ZSOLLS(JL)=ZSOLLS(JL)+ZSEDFLX(JL)*ZDTGDP(JL) 

!-------------------------------------------------------------
! must include latent heat when advection works in mixed phase
!-------------------------------------------------------------
      ZALFA=FOEALFA(ZTP1(JL,JK-1))
!     ZALFAW=FOEALFA(ZTP1(JL,JK))
      ZALFAW=ZALFAWM(JL)
      ZSMELT(JL)=ZSMELT(JL)+(ZALFAW-ZALFA)*ZSEDFLX(JL)*ZDTGDP(JL)
    ENDIF

!-------------------
! sink to next layer
!-------------------
    ZSEDFLX(JL)=0.0_JPRB
    ZRHO=PAP(JL,JK)/(RD*ZTP1(JL,JK))

!   if aerosol effect then override 
!   note that for T>233K this is the same as above.
    IF (LAERICESED) THEN
      ZRE_ICE=PRE_ICE(JL,JK) 
!     The exponent value is from 
!     Morrison et al. JAS 2005 Appendix
      ZVICE=0.002*ZRE_ICE**1.0_JPRB
    ELSE 
!-------------------------------
!  constant fall speed of RVICE
!-------------------------------
      ZVICE=RVICE
    ENDIF

!----------------------------------------------
!  modified by Heymsfield and Iaquinta JAS 2000
!----------------------------------------------
    IF( N_VMASS > 0 )THEN
      ZVICE=ZVICE*ZTMP5(JL-KIDIA+1)*ZTMP6(JL-KIDIA+1)
    ELSE
      ZVICE=ZVICE*((PAP(JL,JK)*ZCON1)**(-0.178)) &
                &*((ZTP1(JL,JK)*ZCON2)**(-0.394))
    ENDIF

    ZALFAW=1.0_JPRB-FOEALFA(ZTP1(JL,JK)+23.0_JPRB) !note 1- 
    ZSEDFLX(JL)=ZALFAW*ZVICE*ZRHO
    ZSOLLB(JL)=ZSOLLB(JL)+ZDTGDP(JL)*ZSEDFLX(JL)
  ENDDO

!----------------------------------------------------------------------
! 4.3a AUTOCONVERSION TO SNOW
!----------------------------------------------------------------------
  DO JL=KIDIA,KFDIA

    IF(ZTP1(JL,JK) <= RTICE) THEN
!------------------------------------------------
! Snow Autoconversion rate follow Lin et al. 1983
!------------------------------------------------
      IF (ZICECLD(JL)>ZEPSEC) THEN
        ZZCO=PTSPHY*RSNOWLIN1*EXP(RSNOWLIN2*(ZTP1(JL,JK)-RTT))

        IF (LAERICEAUTO) THEN
          ZLCRIT=PICRIT_AER(JL,JK)
          ! 0.3 = N**0.333 with N=0.027 
          ZZCO=ZZCO*(RNICE/PNICE(JL,JK))**0.333_JPRB
        ELSE
          ZLCRIT=RLCRITSNOW
        ENDIF

        ZSNOWAUT(JL)=ZZCO*(1.0_JPRB-EXP(-(ZICECLD(JL)/ZLCRIT)**2))
        ZSOLLB(JL)=ZSOLLB(JL)+ZSNOWAUT(JL)
      ENDIF

!----------------------------------------------------------------------
! 4.3b AUTOCONVERSION WARM CLOUDS AND MIXED WATER/ICE CLOUDS
!----------------------------------------------------------------------
    ELSE 
!------------------------------------------------
! Rain Autoconversion rate follow Sundqvist 1989
!------------------------------------------------
      IF (ZLCLD(JL)>ZEPSEC) THEN
        ZZCO=RKCONV*PTSPHY
        ZLCRIT=RCLCRIT

        IF (LAERLIQAUTOLSP) THEN
          ZLCRIT=PLCRIT_AER(JL,JK)
          ! 0.3 = N**0.333 with N=125 cm-3 
          ZZCO=ZZCO*(RCCN/PCCN(JL,JK))**0.333_JPRB
        ELSE
          ZLCRIT=RCLCRIT
        ENDIF

!-------------------------------------------------------
! parameters for cloud collection by rain and snow drops
!-------------------------------------------------------
        ZPRECIP=ZPRECLD(JL)/MAX(ZEPSEC,ZCOVPCLD(JL))
        ZCFPR=1.0_JPRB+RPRC1*SQRT(MAX(ZPRECIP,0.0_JPRB))*&
         &ZCOVPCLD(JL)/(MAX(ZA(JL,JK),ZEPSEC))

        IF (LAERLIQCOLL) THEN 
          ! 5.0 = N**0.333 with N=125 cm-3 
          ZCFPR=ZCFPR*(RCCN/PCCN(JL,JK))**0.333_JPRB
        ENDIF

        ZZCO=ZZCO*ZCFPR
        ZLCRIT=ZLCRIT/MAX(ZCFPR,ZEPSEC)
!------------------------------------------------------
! Parameters for Bergeron-Findeisen process ( T < -5C )
!------------------------------------------------------
        ZDT=MIN(RTBER-RTICE,MAX(RTBER-ZTP1(JL,JK),0.0_JPRB))
        ZCBF=1.0_JPRB+RPRC2*SQRT(ZDT)

        ZZCO=ZZCO*ZCBF
        ZLCRIT=ZLCRIT/ZCBF
!                                        note total
        IF( (ZLCLD(JL)/ZLCRIT)**2 < 500.0_JPRB )THEN ! Security for exp for some compilers
          ZRAINAUT(JL)=ZZCO*(1.0_JPRB-EXP(-(ZLCLD(JL)/ZLCRIT)**2))
        ELSE
          ZRAINAUT(JL)=ZZCO
        ENDIF
        ZSOLLB(JL)=ZSOLLB(JL)+ZRAINAUT(JL)
      ENDIF ! llflag
    ENDIF 
  ENDDO

!######################################################################
!              5  *** SOLVERS FOR A AND L ***
! now use an implicit solution rather than exact solution
! solver is forward in time, upstream difference for advection
!######################################################################

  DO JL=KIDIA,KFDIA
    !-------------
    ! solver for a
    !-------------
    ZANEW=(ZA(JL,JK)+ZSOLAC(JL))/(1.0_JPRB+ZSOLAB(JL))
    ZANEW=MIN(ZANEW,1.0_JPRB)
    !-------------
    ! solver for l
    !-------------
    ZLNEW=(ZL(JL,JK)+ZSOLLQ(JL)+ZSOLLS(JL))/(1.0_JPRB+ZSOLLB(JL))

    IF (ZLNEW<RLMIN.OR.ZANEW<RAMIN) THEN
      ZSOLLQ(JL)=-ZL(JL,JK)-ZSOLLS(JL)
      ZLNEW=0.0_JPRB
      ZANEW=0.0_JPRB
    ENDIF

!------------------------------
! calculate precipitation rates
!------------------------------
    ZPRCGEN(JL)=ZLNEW*(ZRAINAUT(JL)+ZSNOWAUT(JL))

    ! final delta functions
    ZDL(JL,JK)=ZLNEW-ZLORIG(JL,JK)
    ZDA(JL)=ZANEW-ZAORIG(JL,JK)
  ENDDO

!-------------------------------
! Safety Check on precip overlap
!-------------------------------
  DO JL=KIDIA,KFDIA    
    ZDPR=ZPRCGEN(JL)/ZDTGDP(JL)
    ZPRECLD(JL)=ZPRECLD(JL)+ZDPR
    IF(ZPRECLD(JL) > 0.0_JPRB.AND.ZCOVPCLD(JL) < ZA(JL,JK))THEN
      ZCOVPCLD(JL)=ZA(JL,JK)
      IF(ZCOVPCLD(JL)+ZCOVPCLR(JL) > 1.0_JPRB) THEN
        ZCOVPCLR(JL)=1.0_JPRB-ZCOVPCLD(JL)
      ENDIF
    ENDIF
!-------------------
! Add to precip flux
!-------------------
!   ZALFAW=FOEALFA(ZTP1(JL,JK))
    ZALFAW=ZALFAWM(JL)
    PFPLSL(JL,JK+1)=PFPLSL(JL,JK+1)+ZALFAW*ZDPR
    PFPLSN(JL,JK+1)=PFPLSN(JL,JK+1)+(1.0_JPRB-ZALFAW)*ZDPR
  ENDDO

!######################################################################
!              6  *** SOLVER DEPENDENT PHYSICS ***
!######################################################################

!----------------------------------------------------------------------
! 6.1a   FREEZING OF RAIN 
!----------------------------------------------------------------------
  DO JL=KIDIA,KFDIA
    LLO1=PFPLSL(JL,JK+1) > 0.0_JPRB .AND. ZTP1(JL,JK) < RTT
    IF(LLO1) THEN
      ZRFREEZE(JL)=PFPLSL(JL,JK+1)*ZDTGDP(JL)
      PFPLSN(JL,JK+1)=PFPLSN(JL,JK+1)+PFPLSL(JL,JK+1)
      PFPLSL(JL,JK+1)=0.0_JPRB
    ENDIF
  ENDDO

!----------------------------------------------------------------------
! 6.1b   MELTING OF SNOW 
!----------------------------------------------------------------------
  DO JL=KIDIA,KFDIA
    ! If there is snow precip, and dry-bulb temperature > 0degC  
    LLO1=PFPLSN(JL,JK+1) > 0.0_JPRB.AND.ZTP1(JL,JK) > RTT
    IF(LLO1) THEN
      ! Calculate subsaturation
      ZSUBSAT = MAX(ZQS(JL,JK)-ZQP1(JL,JK),0.0_JPRB)
      
      ! Calculate difference between dry-bulb (ZTP1) and the temperature 
      ! at which the wet-bulb = 0degC (RTT-ZSUBSAT*....) using an approx.
      ZTDMTW0  = ZTP1(JL,JK)-RTT-ZSUBSAT* &
                & (ZTW1+ZTW2*(PAP(JL,JK)-ZTW3)-ZTW4*(ZTP1(JL,JK)-ZTW5))
      
      ! If the above difference is positive, then warming of ice particle
      ! due to melting > cooling due to evaporation and melting begins.
      LLO2=ZTDMTW0 > 0.0_JPRB
      IF(LLO2) THEN
       ZCONS1=ZCONS1A*(1.0_JPRB+0.5_JPRB*(ZTDMTW0))
       ZFAC=ZCONS1*(PAPH(JL,JK+1)-PAPH(JL,JK))*(ZCOVPCLD(JL)+ZCOVPCLR(JL))
       ZSNMLT=MIN(PFPLSN(JL,JK+1),ZFAC*(ZTDMTW0))
       ZSMELT(JL)=ZSMELT(JL)+ZSNMLT*ZDTGDP(JL)
       PFPLSN(JL,JK+1)=PFPLSN(JL,JK+1)-ZSNMLT
       PFPLSL(JL,JK+1)=PFPLSL(JL,JK+1)+ZSNMLT
      ENDIF
    ENDIF
!    Version using dry-bulb temperature for onset of snow melt
!    IF(LLO1) THEN
!      ZCONS1=ZCONS1A*(1.0_JPRB+0.5_JPRB*(ZTP1(JL,JK)-RTT))
!      ZFAC=ZCONS1*(PAPH(JL,JK+1)-PAPH(JL,JK))*(ZCOVPCLD(JL)+ZCOVPCLR(JL))
!      ZSNMLT=MIN(PFPLSN(JL,JK+1),ZFAC*(ZTP1(JL,JK)-RTT))
!      ZSMELT(JL)=ZSMELT(JL)+ZSNMLT*ZDTGDP(JL)
!      PFPLSN(JL,JK+1)=PFPLSN(JL,JK+1)-ZSNMLT
!      PFPLSL(JL,JK+1)=PFPLSL(JL,JK+1)+ZSNMLT
!    ENDIF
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
       & (PAPH(JL,JK+1)-PAPH(JL,JK))*ZRG_R

!------------------
! calculate limiter
!------------------
!     ZCOR=1.0_JPRB+ZZRH*FOELDCPM(ZTP1(JL,JK))*ZDQSDTEMP(JL)
      ZCOR=1.0_JPRB+ZZRH*ZFOELDCPMA(JL)*ZDQSDTEMP(JL)
      ZDQLIM=MAX(0.0_JPRB,(ZZRH*ZQS(JL,JK)-ZQE)/ZCOR)
      ZDPRLIM=ZDQLIM/ZDTGDP(JL)

      ZDPR=MIN(ZDPR,ZDPRLIM)
      ZDPR=ZCOVPCLR(JL)*ZDPR
      ZDPEVAP=MIN(ZDPR,ZPROLD)
      ZPRNEW=ZPRECLR(JL)-ZDPEVAP
      ZDPRSFL=ZDPEVAP*PFPLSL(JL,JK+1)*(1.0_JPRB/ZPFPTOT)
      ! Limit applied to avoid -ve precip due to numerical rounding errors
      PFPLSL(JL,JK+1)=MAX(0.0_JPRB, PFPLSL(JL,JK+1)-ZDPRSFL)
      ZREVAP(JL)=ZDPRSFL*ZDTGDP(JL)
      ZDPSSFL=ZDPEVAP*PFPLSN(JL,JK+1)*(1.0_JPRB/ZPFPTOT)
      ! Limit applied to avoid -ve precip due to numerical rounding errors
      PFPLSN(JL,JK+1)=MAX(0.0_JPRB, PFPLSN(JL,JK+1)-ZDPSSFL)
      ZSEVAP(JL)=ZDPSSFL*ZDTGDP(JL)

      ZPRECLR(JL)=ZPRNEW
      IF (ZPRECLR(JL) == 0.0_JPRB) ZCOVPCLR(JL)=0.0_JPRB
    ENDIF
  ENDDO

!######################################################################
!              7  *** UPDATE TENDANCIES ***
!######################################################################
  DO JL=KIDIA,KFDIA
    ZLNEW=ZLORIG(JL,JK)+ZDL(JL,JK)
    ZANEW=ZAORIG(JL,JK)+ZDA(JL)
!-------------------------------------
!   safety checks:
!   1. Small cloud or cloud fraction:
!   2. Clouds too thick:
!   3. Cloud fraction too large
!-------------------------------------
    LLO1=ZLNEW <= RLMIN .OR. ZANEW<RAMIN
    IF(LLO1) THEN
      ZLNEG(JL,JK)=-ZLNEW
      ZDA(JL)=-ZAORIG(JL,JK)
      ZDL(JL,JK)=-ZLORIG(JL,JK)
      ZLADJ(JL,JK)=ZLADJ(JL,JK)+ZLNEW
      ZLNEW=0.0_JPRB
    ENDIF
    LLO1=(ZLNEW/MAX(ZANEW,RAMIN) > RCLDMAX)
    IF(LLO1) THEN
      ZANEW=MIN(1.0_JPRB,MAX(0.0_JPRB,ZLNEW/RCLDMAX))
      ZDA(JL)=ZANEW-ZAORIG(JL,JK)
    ENDIF
    IF(ZANEW > 1.0_JPRB) THEN
      ZDA(JL)=1.0_JPRB-ZAORIG(JL,JK)
    ENDIF

!----------------------------------------------------------------------
! variables needed for next level
!----------------------------------------------------------------------
    ZLNEWM1(JL)=ZLNEW
    ZANEWM1(JL)=ZANEW

!--------------------------------
! Evaporation condensation terms
!--------------------------------
    ZDQ=ZSOLLQ(JL)-ZLADJ(JL,JK)-ZREVAP(JL)-ZSEVAP(JL)
!   ZDT=FOELDCPM(ZTP1(JL,JK))*(ZSOLLQ(JL)-ZLADJ(JL,JK))&
    ZDT=ZFOELDCPMA(JL)*(ZSOLLQ(JL)-ZLADJ(JL,JK))&
     & -RALVDCP*ZREVAP(JL)-RALSDCP*ZSEVAP(JL)-RALFDCP*ZSMELT(JL)&
     & +RALFDCP*ZRFREEZE(JL)&
     & +RALFDCP*ZLDEFR(JL)  

!------------------
! Update tendancies
!------------------
    PTENQ(JL,JK)=PTENQ(JL,JK)-ZDQ*ZQTMST
    PTENT(JL,JK)=PTENT(JL,JK)+ZDT*ZQTMST
    PTENA(JL,JK)=PTENA(JL,JK)+ZDA(JL)*ZQTMST

!------------------------------------------------------------------
! check for supersaturation when Semi-Langrangian advection is off
!------------------------------------------------------------------
    IF( .NOT. LDSLPHY ) THEN
      ZQNEW=PQORIG(JL,JK)+PTSPHY*PTENQ(JL,JK)
      ZTNEW=PTORIG(JL,JK)+PTSPHY*PTENT(JL,JK)
      ZANEW=ZAORIG(JL,JK)+PTSPHY*PTENA(JL,JK)
      ZALFAW=FOEALFA(ZTNEW)
      IF (ZTNEW>=RTICE .OR. NSSOPT==0) THEN
        ZFAC=1.0_JPRB
        ZFACI=PTSPHY
      ELSE
        ZFAC=ZANEW+FOKOOP(ZTNEW)*(1.0_JPRB-ZANEW)
        ZFACI=RKOOPTAU
      ENDIF
      ZQSAT=FOEEWM(ZTNEW)/PAP(JL,JK)
      ZQSAT=MIN(0.5_JPRB,ZQSAT)
      ZQSAT=ZQSAT/(1.0_JPRB-RETV*ZQSAT)
      IF (ZQNEW>ZFAC*ZQSAT) THEN 
        ZCOND=(ZQNEW-ZFAC*ZQSAT)/ZCORQS(JL)
        ZCOND=ZCOND/PTSPHY
        PTENA(JL,JK)=(1.0_JPRB-PAORIG(JL,JK))/ZFACI
        PTENQ(JL,JK)=PTENQ(JL,JK)-ZCOND
!       PTENT(JL,JK)=PTENT(JL,JK)+FOELDCPM(ZTP1(JL,JK))*ZCOND
        PTENT(JL,JK)=PTENT(JL,JK)+ZFOELDCPMA(JL)*ZCOND
        ZDL(JL,JK)=ZDL(JL,JK)+ZCOND*PTSPHY
      ENDIF
    ENDIF

!-----------------------------------------------------------------
! calculate tendancy for cloud or total amount of cloud water + ice 
!-----------------------------------------------------------------
!   ZALFAW=FOEALFA(ZTP1(JL,JK))
    ZALFAW=ZALFAWM(JL)
    IF( LDSLPHY ) THEN
      PLINEW(JL,JK) = ZLORIG(JL,JK) + ZDL(JL,JK)
    ELSE
      ZLINEW = ZLORIG(JL,JK) + ZDL(JL,JK)
      ZLNEW  =       ZALFAW  * ZLINEW
      ZINEW  =(1.0_JPRB-ZALFAW) * ZLINEW
      PTENL(JL,JK) = (ZLNEW-PL(JL,JK)) * ZQTMST
      PTENI(JL,JK) = (ZINEW-PI(JL,JK)) * ZQTMST
    ENDIF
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
  ! add sedimention flux to surface snow fall
  ! this is all the advection terms in zsollb except rain production
  ZZCO=ZLNEWM1(JL)*(ZSOLLB(JL)-ZSNOWAUT(JL)-ZRAINAUT(JL))
  ! Zrain in delta.l * M - to give total column mass    
  PFPLSN(JL,KLEV+1)=PFPLSN(JL,KLEV+1)+ZZCO/ZDTGDP(JL)
ENDDO

ZRG_R=1.0_JPRB/RG
DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
!   ZGDPH=-RG/(PAPH(JL,JK+1)-PAPH(JL,JK))*PTSPHY
    ZGDPH_R=-ZRG_R*(PAPH(JL,JK+1)-PAPH(JL,JK))*ZQTMST
    ZALFAW=FOEALFA(ZTP1(JL,JK))
    PFSQLF(JL,JK+1)=ZALFAW*(ZDL(JL,JK)-PLUDE(JL,JK))*ZGDPH_R+PFSQLF(JL,JK)
    PFSQIF(JL,JK+1)=(1.0_JPRB-ZALFAW)*(ZDL(JL,JK)-PLUDE(JL,JK))*ZGDPH_R+&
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
