SUBROUTINE WRITEMUSC( KIDIA  , KFDIA  , KLON   ,&
  &KTDIA  , KLEV   , KGL1   , KGL2   , &
  &KSTEP  , KSGST  , KCSS   , &
  &PAPHI  , PAPRS  , PAPHIF , PAPRSF , PALPH  , PARG   , PD2    ,&
  &PDELP  , PIVEG  , PLAI   , PLNPR  , PRDELP , PRSMIN , PSAB   ,&
  &PGZ0HF , &
  &PU     , PV     , PT     , PQ     , PQI     , PQL   , &
  &PQSN   , PQR    , PQG    , PECT   , PEFB1   , PEFB2 , PEFB3 ,&
  &PCP    , PCVGQ   , PR    , &
  &PPBLH  ,&
  &PSNS   , PALBNS , PRHONS ,&
  &PTP    , PTS    , PWL    , PWP    , PWPI    , PWS   , PWSI   ,&
  &PHV    , PVERVEL, &
  &PEMTD  , PEMTU  , PTRSO  , PCLON  , PSLON  ,&
  &PALV   , PALBF  , PALBSF , PEMISF , PGETRL , PITM   , PVEG0  ,&
  &PGZ0F  , PGZ0RLF, PVRLAN ,&
  &PVRLDI , PMU0   , PGELAM , PGEMU  , PGM    , POROG  ,&
 & PDIFCQ , PDIFCQI, PDIFCQL, PDIFCS , PDIFTQ , PDIFTQI, PDIFTQL,&
 & PDIFTS , PFCCQL , PFCCQN , PFCSQL , PFCSQN , PFCQVNG, PFCQING,&
 & PFCQLNG, PFCQRNG, PFCQSNG, PFPLCL , PFPLCN , PFPLSL , PFPLSN ,&
 & PFPLSG, PFPLSHL, &
 & PFRSO  , PFRSOC , PFRTH  , PFRTHC , PSTRCU , PSTRCV , PSTRDU ,&
 & PSTRDV , PSTRTU , PSTRTV , PSTRMU , PSTRMV , PFRMH  , PFRMQ  ,&
 & PFCHOZ , PCPS   , PLHS   , PRS    , PLH    , PLSCPE , PNEB   ,&
 & PQICE  , PQLI   , PQSAT  , PQW    , PRH    , PTW    , PALB   ,&
 & PCD    , PCDN   , PCH    , PC1    , PC2    , PCT    , PEMIS  ,&
 & PFCHSP , PFCLL  , PFCLN  , PFCS   , PFEVI  , PFEVL  , PFEVN  ,&
 & PFEVV  , PFTR   , PFLWSP , PFONTE , PALBH  ,&
 & PFGEL  , PFGELS , PFRSODS, PFRSOPS, PFRSOPT, PFRSOLU, PFRTHDS,&
 & PFPFPSL, PFPFPSN, PFPFPCL, PFPFPCN, PFPEVPSL,PFPEVPSN,PFPEVPCL,&
 & PFPEVPCN,PFTKE  , PFEFB1 , PFEFB2 , PFEFB3  ,PGZ0   , PGZ0H  , &
 & PNEIJ  , PVEG   , PQS    ,&
 & PQSATS , PRUISL , PRUISP , PRUISS , PUCLS  , PVCLS  , PTCLS  ,&
 & PQCLS  , PRHCLS , PCLCT  , PCLCH  , PCLCM  , PCLCL  , &
 & PCLCC  , PCAPE  , KCLPH  , PCLPH  , PUGST  , PVGST  ,&
 & CDLOCK ) 

!     **** *WRITEMUSC* - Ecriture des resultats de la physique.

!     Purpose.
!     --------
!     Ecriture des resultats de la physique.

!     **   Interface.
!     ----------

!     Explicit arguments :    None.
!     --------------------

!     Implicit arguments :    None.
!     --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!     Eric Bazile, Francois Bouyssel et Jean-Marcel Piriou
!     Original :97-02-01

!     Modifications.
!     --------------
!     Modified for MUSC 2008-04-23 Eric BAZILE
!     F. Kocaman 2011-10-04 : CY38 cleaning
!     K. Yessad (July 2014): Move some variables.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOMVERT  , ONLY : YRVETA   

USE YOMRIP0  , ONLY : NINDAT   ,NSSSSS
USE YOMRIP   , ONLY : YRRIP
USE YOMPHY   , ONLY : YRPHY
USE YOMPHY2  , ONLY : YRPHY2
USE YOMCST   , ONLY : RPI, RG, RCPD, RKAPPA, RETV, RATM, RTT, &
                   &RLVTT, RCPV, RCW, RLSTT, RCS, RALPW, RBETW, &
                   &RGAMW, RALPS, RBETS, RGAMS, RALPD, RBETD, &
                   &RGAMD, RV 
USE YOMPHY0  , ONLY : YRPHY0
USE YOMCT0   , ONLY : LECMWF, LAROME
USE YOMARPHY , ONLY : YRARPHY

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KFDIA, KGL1, KGL2, KIDIA, KSTEP
INTEGER(KIND=JPIM),INTENT(IN) :: KTDIA, KLEV, KLON , KCLPH(KLON)
INTEGER(KIND=JPIM),INTENT(IN) :: KSGST, KCSS
REAL(KIND=JPRB),INTENT(IN) :: PAPHI(KLON,0:KLEV),PAPRS(KLON,0:KLEV)
REAL(KIND=JPRB),INTENT(IN) :: PAPHIF(KLON,KLEV) ,PAPRSF(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN) :: PALPH(KLON,KLEV)  ,PDELP(KLON,KLEV)   ,PLNPR(KLON,KLEV),&
     &PRDELP(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN) :: PU(KLON,KLEV)     ,PV(KLON,KLEV)      ,&
     &PT(KLON,KLEV)     ,PQ(KLON,KLEV)      ,&
     &PECT(KLON,KLEV)   ,PEFB1(KLON,KLEV)   ,PEFB2(KLON,KLEV)   ,PEFB3(KLON,KLEV)   ,&
     &PCP(KLON,KLEV),&
     &PCVGQ(KLON,KLEV)  ,&
     &PR(KLON,KLEV)      ,PQI(KLON,KLEV),&
     &PQL(KLON,KLEV)    ,PQR(KLON,KLEV), PQSN(KLON,KLEV), PQG(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN) :: PSNS(KLON), PALBNS(KLON), PRHONS(KLON),PALBH(KLON)
REAL(KIND=JPRB),INTENT(IN) :: PTP(KLON,KCSS), PTS(KLON)
REAL(KIND=JPRB),INTENT(IN) :: PC1(KLON), PC2(KLON), PCT(KLON)
REAL(KIND=JPRB),INTENT(IN) :: PWL(KLON)  , PWP(KLON) , PWPI(KLON), PWSI(KLON)
REAL(KIND=JPRB),INTENT(IN) :: PWS(KLON) 
REAL(KIND=JPRB),INTENT(IN) :: PALBF(KLON),PALBSF(KLON),PARG(KLON),PD2(KLON),&
  &PEMISF(KLON),PGETRL(KLON),PITM(KLON),PIVEG(KLON),PALV(KLON),&
  &PLAI(KLON), PMU0(KLON), PRSMIN(KLON),&
  &PSAB(KLON), PVEG0(KLON), PGZ0F(KLON), PGZ0RLF(KLON),&
  &PVRLAN(KLON), PGZ0HF(KLON),PGZ0H(KLON),&
  &PVRLDI(KLON), PGEMU(KLON),PGELAM(KLON),&
  &PGM(KLON),POROG(KLON)
REAL(KIND=JPRB),INTENT(IN) :: PDIFCS(KLON,0:KLEV),PDIFTS(KLON,0:KLEV),&
  &PDIFCQ(KLON,0:KLEV),PDIFCQI(KLON,0:KLEV),PDIFCQL(KLON,0:KLEV),&
  &PDIFTQ(KLON,0:KLEV),PDIFTQI(KLON,0:KLEV),PDIFTQL(KLON,0:KLEV),&
  &PFCQING(KLON,0:KLEV),PFCQLNG(KLON,0:KLEV),PFCQRNG(KLON,0:KLEV),&
  &PFCQSNG(KLON,0:KLEV),&
  &PFPLCL (KLON,0:KLEV),PFPLCN (KLON,0:KLEV),&
  &PFPLSL(KLON,0:KLEV),PFPLSN (KLON,0:KLEV),&
  &PFPLSG(KLON,0:KLEV),PFPLSHL(KLON,0:KLEV),&
  &PFRSO(KLON,0:KLEV,KSGST+1),PFRTH(KLON,0:KLEV,KSGST+1),&
  &PSTRCU(KLON,0:KLEV),&
  &PSTRCV(KLON,0:KLEV),PSTRDU(KLON,0:KLEV),PSTRDV(KLON,0:KLEV),&
  &PSTRTU(KLON,0:KLEV),PSTRTV(KLON,0:KLEV)
REAL(KIND=JPRB),INTENT(IN) :: PFPFPSL(KLON,0:KLEV), PFPFPSN(KLON,0:KLEV),&
  & PFPFPCL(KLON,0:KLEV),PFPFPCN(KLON,0:KLEV),&
  & PFPEVPSL(KLON,0:KLEV),PFPEVPSN(KLON,0:KLEV),&
  & PFPEVPCL(KLON,0:KLEV),PFPEVPCN(KLON,0:KLEV), PFTKE(KLON,0:KLEV),&
  & PFEFB1(KLON,0:KLEV),PFEFB2(KLON,0:KLEV),PFEFB3(KLON,0:KLEV)
REAL(KIND=JPRB),INTENT(IN) :: PPBLH(KLON)
REAL(KIND=JPRB),INTENT(IN) :: PSTRMU(KLON,0:KLEV),PSTRMV(KLON,0:KLEV),&
         & PFRMH (KLON,0:KLEV), PFRMQ(KLON,0:KLEV)
REAL(KIND=JPRB),INTENT(IN) :: PFCHOZ(KLON,0:KLEV),PFCCQN(KLON,0:KLEV),PFCCQL(KLON,0:KLEV),&
  &PFCSQN(KLON,0:KLEV),PFCSQL(KLON,0:KLEV)
REAL(KIND=JPRB),INTENT(IN) :: PFCQVNG(KLON,0:KLEV)
REAL(KIND=JPRB),INTENT(IN) :: PLH(KLON,KLEV),PLSCPE(KLON,KLEV),&
  &PNEB(KLON,KLEV), PQLI(KLON,KLEV),&
  &PQSAT(KLON,KLEV),PQW(KLON,KLEV),PTW(KLON,KLEV),&
  &PQICE(KLON,KLEV),PRH(KLON,KLEV)
REAL(KIND=JPRB),INTENT(IN) :: PFRSOC(KLON,0:1),PFRTHC(KLON,0:1)
REAL(KIND=JPRB),INTENT(IN) :: PALB(KLON),PCD(KLON),PCDN(KLON),PCH(KLON),PEMIS(KLON),PHV(KLON)
REAL(KIND=JPRB),INTENT(IN) :: PFCHSP(KLON,KCSS),PFCLL(KLON,KSGST+1),PFCLN(KLON,KSGST+1),&
  &PFCS(KLON,KSGST+1),PFEVL(KLON,KSGST+1),PFEVI(KLON,KSGST+1),&
  &PFEVN(KLON,KSGST+1),PFEVV(KLON),PFTR(KLON),PFLWSP(KLON),&
  &PFONTE(KLON),PFGEL(KLON),PFGELS(KLON),&
  &PFRSODS(KLON),PFRSOPS(KLON),PFRSOPT(KLON),PFRSOLU(KLON),PFRTHDS(KLON),&
  &PGZ0(KLON),PNEIJ(KLON),PVEG(KLON),&
  &PQS(KLON),PQSATS(KLON),&
  &PRUISL(KLON),PRUISP(KLON),PRUISS(KLON)
REAL(KIND=JPRB),INTENT(IN) :: PCPS(KLON),PLHS(KLON),PRS(KLON)
REAL(KIND=JPRB),INTENT(IN) :: PUCLS(KLON), PVCLS(KLON), PTCLS(KLON), PQCLS(KLON)
REAL(KIND=JPRB),INTENT(IN) :: PRHCLS(KLON)
REAL(KIND=JPRB),INTENT(IN) :: PCLCT(KLON), PCLCH(KLON), PCLCM(KLON), &
    & PCLCL(KLON),PCLCC(KLON),PCAPE(KLON),PCLPH(KLON),PUGST(KLON),&
    & PVGST(KLON)
REAL(KIND=JPRB),INTENT(IN) :: PCLON(KLON), PSLON(KLON), PEMTD(KLON,0:KLEV),PEMTU(KLON,0:KLEV)
REAL(KIND=JPRB),INTENT(IN) :: PTRSO(KLON,0:KLEV), PVERVEL(KLON,KLEV)
CHARACTER(LEN=9)  ,INTENT(IN)    :: CDLOCK

!     ------------------------------------------------------------------
! ----------------------------------------------
! Postprocessing fields
! ----------------------------------------------

REAL(KIND=JPRB) :: ZW(KLON,KLEV)
REAL(KIND=JPRB) :: ZVENT(KLON,KLEV),ZDIRVENT(KLON,KLEV)
REAL(KIND=JPRB) :: ZVENTCLS(KLON),ZDIRCLS(KLON)
REAL(KIND=JPRB) :: ZECT(KLON,0:KLEV)
REAL(KIND=JPRB) :: zelevation(klon,klev+1)
REAL(KIND=JPRB) :: ztheta(klon,klev+1)
REAL(KIND=JPRB) :: zthetal_ke(klon,klev+1)
REAL(KIND=JPRB) :: zthetal(klon,klev+1)
REAL(KIND=JPRB) :: zthetal_LES(klon,klev+1)
REAL(KIND=JPRB) :: zthetav(klon,klev+1)
REAL(KIND=JPRB) :: zthetavl(klon,klev+1)
REAL(KIND=JPRB) :: zqc(klon,klev),zh(KLON,KLEV)
REAL(KIND=JPRB) :: zlwp(KLON),zect_int(klon)
REAL(KIND=JPRB) :: ziwp(KLON)
REAL(KIND=JPRB) :: zcwp(KLON)
REAL(KIND=JPRB) :: zwvp(KLON)
REAL(KIND=JPRB) :: zthetas(KLON),zlmo(KLON),zheats(klon),zblhg(klon),zustar(klon)
REAL(KIND=JPRB) :: zrho(KLON,KLEV),zrhoflux(KLON,0:KLEV),zcpflux(KLON,0:KLEV)
REAL(KIND=JPRB) :: zupwp(KLON,0:KLEV),zvpwp(KLON,0:KLEV),zlim(klon)
REAL(KIND=JPRB) :: zwpqp(KLON,0:KLEV),zheat(KLON,0:KLEV),zwt(KLON,0:KLEV)
REAL(KIND=JPRB) :: zrrtotal(KLON,0:KLEV)
REAL(KIND=JPRB) :: zwthetal(KLON,0:KLEV)
REAL(KIND=JPRB) :: zwpqlp(KLON,0:KLEV),zwpqip(KLON,0:KLEV),zlwpqtp(KLON,0:KLEV)
REAL(KIND=JPRB) :: zwpqps(KLON),ZLH(KLON,0:KLEV)
REAL(KIND=JPRB) :: ZRI(KLON,0:KLEV),ZDTRAD(KLON,KLEV)
REAL(KIND=JPRB) :: zzuv,zzuvb,zalpha,zbeta,zz,ZDPHI,ZZRTI,ZCIS,ZDTETA,ZSTA
REAL(KIND=JPRB) :: zmean_sat_def(KLON),ztop(klon),zbase(klon),zhcla
REAL(KIND=JPRB) :: znebmax(klon),zmaxfrac(klon)
REAL(KIND=JPRB) :: zdeltapsg,zval,zdelta,zt

INTEGER(KIND=JPIM) :: JLEV,JLON,ILEV, IUSCM
REAL(KIND=JPRB) :: ZThetabot(klon),ZRbot(klon),ZLCL(klon)

REAL(KIND=JPRB), external :: theta,thetal_ke,thetav,THETAVL,hcla
REAL(KIND=JPRB), external :: thetae_bolton,thetaes_bolton

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "ecr1d.intfb.h"
#include "wrscmr.intfb.h"
#include "fcttrm.func.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WRITEMUSC',0,ZHOOK_HANDLE)
ASSOCIATE(VKARMN=>YRPHY0%VKARMN, &
 & TSPHY=>YRPHY2%TSPHY, &
 & LMSE=>YRARPHY%LMSE, &
 & LCONDWT=>YRPHY%LCONDWT, LECTFL=>YRPHY%LECTFL, LSOLV=>YRPHY%LSOLV, &
 & LRAYFM=>YRPHY%LRAYFM, LVGSN=>YRPHY%LVGSN, LECT=>YRPHY%LECT, LSNV=>YRPHY%LSNV, &
 & LEFB=>YRPHY%LEFB, LPROCLD=>YRPHY%LPROCLD, &
 & RSTATI=>YRRIP%RSTATI)
!     ------------------------------------------------------------------

! * basic dimensioning (levels, time, vertical structure functions ...)
IF(CDLOCK /= 'WRITEMUSC') CALL ABOR1('BAD NUMBER OF ARGUMENTS!')

IUSCM=86
do jlon=kidia,kfdia
   do jlev=ktdia,klev
      zrho(jlon,jlev)=PAPRSF(jlon,jlev)/(PR(jlon,jlev)*PT(jlon,jlev))
   enddo
enddo
CALL WRSCMR(IUSCM,'RHO',zrho,KLON,KLEV)
do jlon=kidia,kfdia
zrhoflux(jlon,KLEV)=PAPRS(jlon,KLEV)/(PR(jlon,KLEV)*PT(jlon,KLEV))
zrhoflux(jlon,0)=zrho(jlon,1)
enddo
do jlev=1,klev-1
do jlon=kidia,kfdia
      zrhoflux(jlon,jlev)=(PAPRSF(jlon,jlev)*zrho(jlon,jlev)+&
         &                 PAPRSF(jlon,jlev+1)*zrho(jlon,jlev+1))&
         &                /(PAPRSF(jlon,jlev)+PAPRSF(jlon,jlev+1))
enddo
enddo
CALL WRSCMR(IUSCM,'RHO_flux',zrhoflux,KLON,KLEV+1)
CALL LFAECRI(IUSCM,'KLEV',KLEV,1)
CALL LFAECRR(IUSCM,'TSPHY',TSPHY,1)
!CALL WRSCMR(IUSCM,'VAH',VAH,KLON,KLEV+1)
!CALL WRSCMR(IUSCM,'VBH',VBH,KLON,KLEV+1)
CALL LFAECRI(IUSCM,'NINDAT',NINDAT,1)
CALL LFAECRI(IUSCM,'NSSSSS',NSSSSS,1)
CALL LFAECRI(IUSCM,'KCLPH',KCLPH(2),1)
CALL LFAECRR(IUSCM,'RSTATI',RSTATI,1)


! * prognostic fields at time

CALL WRSCMR(IUSCM,'PU',PU,KLON,KLEV)
CALL WRSCMR(IUSCM,'PV',PV,KLON,KLEV)
ZVENT(:,:)=SQRT(PU(:,:)**2+PV(:,:)**2)
CALL WRSCMR(IUSCM,'PVENT',ZVENT,KLON,KLEV)
DO JLON=1,KLON
DO JLEV=1,KLEV
CALL RECPOL(PU(JLON,JLEV),PV(JLON,JLEV),ZVENT(JLON,JLEV),ZDIRVENT(JLON,JLEV))
ZDIRVENT(JLON,JLEV)=ZDIRVENT(JLON,JLEV)/RPI*180._JPRB
ZDIRVENT(JLON,JLEV)=270._JPRB-ZDIRVENT(JLON,JLEV)
IF (ZDIRVENT(JLON,JLEV) < 0.0_JPRB) THEN
   ZDIRVENT(JLON,JLEV)=360._JPRB+ZDIRVENT(JLON,JLEV)
ELSEIF (ZDIRVENT(JLON,JLEV) > 360.0_JPRB) THEN
   ZDIRVENT(JLON,JLEV)=ZDIRVENT(JLON,JLEV)-360._JPRB
ENDIF
ENDDO
ENDDO
CALL WRSCMR(IUSCM,'PDIRVENT',ZDIRVENT,KLON,KLEV)
CALL WRSCMR(IUSCM,'PT',PT,KLON,KLEV)
CALL WRSCMR(IUSCM,'PQ',PQ,KLON,KLEV)
ZH(:,:)=PCP(:,:)*PT(:,:)+PAPHIF(:,:) 
CALL WRSCMR(IUSCM,'ZH',ZH,KLON,KLEV)

!-------------------------------------------------
! Compute theta, theta_v and theta_vl.
!-------------------------------------------------

do jlon=kidia,kfdia
do jlev=ktdia,klev
   ztheta(jlon,jlev)=theta(paprsf(jlon,jlev),pt(jlon,jlev))
   zthetav(jlon,jlev)=thetav(paprsf(jlon,jlev),pt(jlon,jlev),pq(jlon,jlev))
   zqc(jlon,jlev)=pqli(jlon,jlev)+pqice(jlon,jlev)
   zthetal_ke(jlon,jlev)=thetal_ke(paprsf(jlon,jlev),pt(jlon,jlev),pq(jlon,jlev),zqc(jlon,jlev))
   zthetal(jlon,jlev)=ztheta(jlon,jlev)*(1.-(PLH(JLON,JLEV)*zqc(jlon,jlev))/(PCP(JLON,JLEV)*PT(JLON,JLEV)))
   zthetal_LES(jlon,jlev)=ztheta(jlon,jlev)*(1.-(2.5E+06*zqc(jlon,jlev))/(1005.*PT(JLON,JLEV)))
   zthetavl(jlon,jlev)=thetavl(paprsf(jlon,jlev),pt(jlon,jlev),pq(jlon,jlev),zqc(jlon,jlev))
   zelevation(jlon,jlev)=(paphif(jlon,jlev)-paphi(jlon,klev))/rg
enddo
enddo
do jlon=kidia,kfdia
   ztheta(jlon,klev+1)=theta(paprs(jlon,klev),pts(jlon))
   zthetav(jlon,klev+1)=thetav(paprs(jlon,klev),pts(jlon),pqs(jlon))
   zthetas(jlon)=ztheta(jlon,klev+1)
!   zthetavl(jlon,klev+1)=thetavl(paprs(jlon,klev),pts(jlon),pqs(jlon),zqc(jlon,klev))
   zelevation(jlon,klev+1)=0.
enddo
CALL WRSCMR(IUSCM,'THETA',ZTHETA,KLON,KLEV)
CALL WRSCMR(IUSCM,'THETAV',ZTHETAV,KLON,KLEV)
CALL WRSCMR(IUSCM,'THETAL_KE',ZTHETAL_KE,KLON,KLEV)
CALL WRSCMR(IUSCM,'THETAL_BS',ZTHETAL_LES,KLON,KLEV)
CALL WRSCMR(IUSCM,'THETAL',ZTHETAL,KLON,KLEV)
CALL WRSCMR(IUSCM,'THETAVL',ZTHETAVL,KLON,KLEV)
ZRI(:,:)=0._JPRB
DO JLEV=KTDIA,KLEV-1
DO JLON=KIDIA,KFDIA
     ZDPHI=PAPHIF(JLON,JLEV)-PAPHIF(JLON,JLEV+1)
     ZZRTI=2.0_JPRB/(PR(JLON,JLEV)*PT(JLON,JLEV)+PR(JLON,JLEV+1)*PT(JLON,JLEV+1))
     ZCIS=MAX(1.E-14_JPRB,(PU(JLON,JLEV)-PU(JLON,JLEV+1))**2+(PV(JLON,JLEV)-PV(JLON,JLEV+1))**2)
     ZDTETA=PR(JLON,JLEV)*PT(JLON,JLEV)-PR(JLON,JLEV+1)*PT(JLON,JLEV+1)+RKAPPA*ZDPHI
     ZSTA=ZDPHI*ZDTETA*ZZRTI
     ZRI(JLON,JLEV)=ZSTA/ZCIS
ENDDO
ENDDO
CALL WRSCMR(IUSCM,'ZRI',ZRI,KLON,KLEV+1)

IF (LAROME) THEN
   CALL WRSCMR(IUSCM,'PECT',PECT,KLON,KLEV)
ELSEIF (LECT) THEN
  IF (LECTFL) THEN
     CALL WRSCMR(IUSCM,'PECT',PECT,KLON,KLEV)
  ELSE         
     ZECT(:,:)=0._JPRB
     DO JLON=1,KLON
     DO JLEV=1,KLEV
        ZECT(JLON,JLEV)=PECT(JLON,JLEV)
     ENDDO
     ENDDO
     CALL WRSCMR(IUSCM,'PECT',ZECT,KLON,KLEV+1)
  ENDIF
ENDIF
IF (LEFB) THEN
   CALL WRSCMR(IUSCM,'PEFB1',PEFB1,KLON,KLEV)
   CALL WRSCMR(IUSCM,'PEFB2',PEFB2,KLON,KLEV)
   CALL WRSCMR(IUSCM,'PEFB3',PEFB3,KLON,KLEV)
ENDIF   
IF (LCONDWT.OR.LECMWF.OR.LAROME) THEN
  CALL WRSCMR(IUSCM,'PQI',PQI,KLON,KLEV)
  CALL WRSCMR(IUSCM,'PQL',PQL,KLON,KLEV)
  IF (LPROCLD.OR.LAROME) THEN
     CALL WRSCMR(IUSCM,'PQSN',PQSN,KLON,KLEV)
     CALL WRSCMR(IUSCM,'PQR',PQR,KLON,KLEV)
     IF (LAROME) THEN
        CALL WRSCMR(IUSCM,'PQG',PQG,KLON,KLEV)
     ENDIF
  ENDIF
ENDIF
! * dimensions used in physics

CALL LFAECRI(IUSCM,'KGL1',KGL1,1)
CALL LFAECRI(IUSCM,'KGL2',KGL2,1)
CALL LFAECRI(IUSCM,'KSGST',KSGST,1)
CALL LFAECRI(IUSCM,'KSTEP',KSTEP,1)
CALL LFAECRI(IUSCM,'KCSS',KCSS,1)
CALL ECR1D(IUSCM,'PMU0',PMU0,1,KLON)
CALL ECR1D(IUSCM,'PGEMU',PGEMU,1,KLON)
CALL ECR1D(IUSCM,'PGELAM',PGELAM,1,KLON)
! * input parameters for physics

CALL WRSCMR(IUSCM,'PAPHI',PAPHI,KLON,KLEV+1)
CALL WRSCMR(IUSCM,'PAPRS',PAPRS,KLON,KLEV+1)
CALL WRSCMR(IUSCM,'PAPHIF',PAPHIF,KLON,KLEV)
CALL WRSCMR(IUSCM,'PAPRSF',PAPRSF,KLON,KLEV)
CALL WRSCMR(IUSCM,'PALPH',PALPH,KLON,KLEV)
IF (LSOLV.OR.LECMWF) THEN
  CALL ECR1D(IUSCM,'PD2',PD2,1,KLON)
ENDIF
CALL WRSCMR(IUSCM,'PDELP',PDELP,KLON,KLEV)
IF (LSOLV) THEN
  CALL ECR1D(IUSCM,'PHV',PHV,1,KLON)
  CALL ECR1D(IUSCM,'PARG',PARG,1,KLON)
  CALL ECR1D(IUSCM,'PIVEG',PIVEG,1,KLON)
  CALL ECR1D(IUSCM,'PLAI',PLAI,1,KLON)
  CALL ECR1D(IUSCM,'PRSMIN',PRSMIN,1,KLON)
  CALL ECR1D(IUSCM,'PSAB',PSAB,1,KLON)
  CALL ECR1D(IUSCM,'PGZ0HF',PGZ0HF,1,KLON)
  CALL ECR1D(IUSCM,'PGZ0H',PGZ0H,1,KLON)
  CALL ECR1D(IUSCM,'PALBF',PALBF,1,KLON)
  IF (LVGSN) THEN
     CALL ECR1D(IUSCM,'PALBH',PALBH,1,KLON)
     CALL ECR1D(IUSCM,'PALV',PALV,1,KLON)
  ENDIF
ENDIF
IF(LSNV.AND..NOT.LECMWF )THEN
  CALL ECR1D(IUSCM,'PALBSF',PALBSF,1,KLON)
ENDIF
CALL WRSCMR(IUSCM,'PLNPR',PLNPR,KLON,KLEV)
CALL WRSCMR(IUSCM,'PRDELP',PRDELP,KLON,KLEV)
CALL WRSCMR(IUSCM,'PCP',PCP,KLON,KLEV)
IF (.NOT.LAROME) CALL WRSCMR(IUSCM,'PCVGQ',PCVGQ,KLON,KLEV)
CALL WRSCMR(IUSCM,'PR',PR,KLON,KLEV)
!-------------------------------------------------
! Vertical velocity in pressure coordinate: omega/P (Pa/s).
!-------------------------------------------------

CALL WRSCMR(IUSCM,'PVERVEL',PVERVEL,KLON,KLEV)
!-------------------------------------------------
! Vertical velocity w (m/s).
!-------------------------------------------------

DO JLEV=1,KLEV
DO JLON=1,KLON
   ZW(JLON,JLEV)=-PR(JLON,JLEV)*PT(JLON,JLEV)/RG*PVERVEL(JLON,JLEV)
ENDDO
ENDDO
CALL WRSCMR(IUSCM,'ZW',ZW,KLON,KLEV)
DO JLEV=1,KLEV
DO JLON=1,KLON
   ZW(JLON,JLEV)=PAPRSF(JLON,JLEV)*PVERVEL(JLON,JLEV)
ENDDO
ENDDO
CALL WRSCMR(IUSCM,'ZOMEGA',ZW,KLON,KLEV)
!-------------------------------------------------
! ECMWF radiation.
!-------------------------------------------------

IF( LECMWF.OR.LRAYFM ) THEN
  CALL WRSCMR(IUSCM,'PEMTD',PEMTD,KLON,KLEV+1)
  CALL WRSCMR(IUSCM,'PEMTU',PEMTU,KLON,KLEV+1)
  CALL WRSCMR(IUSCM,'PTRSO',PTRSO,KLON,KLEV+1)
ENDIF
CALL ECR1D(IUSCM,'PCLON',PCLON,1,KLON)
CALL ECR1D(IUSCM,'PSLON',PSLON,1,KLON)
CALL WRSCMR(IUSCM,'PFRSO',PFRSO,KLON,KLEV+1)
CALL WRSCMR(IUSCM,'PFRTH',PFRTH,KLON,KLEV+1)
DO JLEV=1,KLEV
    DO JLON=1,KLON
      ZDTRAD(JLON,JLEV)= RG*PRDELP(JLON,JLEV)/PCP(JLON,JLEV)* &
                         & (PFRSO(JLON,JLEV-1,1)+PFRTH(JLON,JLEV-1,1)- &
                         & PFRSO(JLON,JLEV,1)+PFRTH(JLON,JLEV,1))
    ENDDO
ENDDO
CALL WRSCMR(IUSCM,'ZDTRAD',ZDTRAD,KLON,KLEV)
CALL ECR1D(IUSCM,'PTCLS',PTCLS,1,KLON)
CALL ECR1D(IUSCM,'PUCLS',PUCLS,1,KLON)
CALL ECR1D(IUSCM,'PVCLS',PVCLS,1,KLON)
CALL ECR1D(IUSCM,'PQCLS',PQCLS,1,KLON)
CALL ECR1D(IUSCM,'PCLCT',PCLCT,1,KLON)
CALL ECR1D(IUSCM,'PCLCH',PCLCH,1,KLON)
CALL ECR1D(IUSCM,'PCLCM',PCLCM,1,KLON)
CALL ECR1D(IUSCM,'PCLCL',PCLCL,1,KLON)
CALL ECR1D(IUSCM,'PCLCC',PCLCC,1,KLON)
!ZVENTCLS(:)=SQRT(PUCLS(:)**2+PVCLS(:)**2)
DO JLON=1,KLON
CALL RECPOL(PUCLS(JLON),PVCLS(JLON),ZVENTCLS(JLON),ZDIRCLS(JLON))
ENDDO
ZDIRCLS(:)=ZDIRCLS(:)/RPI*180._JPRB
ZDIRCLS(:)=270._JPRB-ZDIRCLS(:)
DO JLON=1,KLON
IF (ZDIRCLS(JLON) < 0._JPRB) THEN
   ZDIRCLS(JLON)=360._JPRB+ZDIRCLS(JLON)
ELSEIF (ZDIRCLS(JLON) > 360.0_JPRB) THEN
   ZDIRCLS(JLON)=ZDIRCLS(JLON)-360._JPRB
ENDIF
ENDDO
CALL ECR1D(IUSCM,'VENTCLS',ZVENTCLS,1,KLON)
CALL ECR1D(IUSCM,'DIRCLS',ZDIRCLS,1,KLON)
CALL ECR1D(IUSCM,'PFCLL',PFCLL,1,KLON)
CALL ECR1D(IUSCM,'PFCLN',PFCLN,1,KLON)
CALL ECR1D(IUSCM,'PFCS',PFCS,1,KLON)
CALL WRSCMR(IUSCM,'PNEB',PNEB,KLON,KLEV)
CALL ECR1D(IUSCM,'PCLPH',PCLPH,1,KLON)
IF (.NOT.LAROME) THEN 
   CALL WRSCMR(IUSCM,'PQSAT',PQSAT,KLON,KLEV)
   CALL ECR1D(IUSCM,'PRHCLS',PRHCLS,1,KLON)
ENDIF

!-------------------------------------------------
! Perform some vertical integrals.
!-------------------------------------------------

do jlon=kidia,kfdia
   zect_int(jlon)=0._JPRB
   do jlev=ktdia,klev
        zect_int(jlon)=zect_int(jlon)+pect(jlon,jlev)* pdelp(jlon,jlev)/rg
   enddo
enddo
CALL ECR1D(IUSCM,'ECT_INT',zect_int,1,KLON)
IF (LAROME) THEN
do jlon=kidia,kfdia
   zlwp(jlon)=0._JPRB
   ziwp(jlon)=0._JPRB
   zwvp(jlon)=0._JPRB
   do jlev=ktdia,klev
        zlwp(jlon)=zlwp(jlon)+pql(jlon,jlev)* pdelp(jlon,jlev)/rg
        ziwp(jlon)=ziwp(jlon)+pqi(jlon,jlev)*pdelp(jlon,jlev)/rg
        zwvp(jlon)=zwvp(jlon)+pq(jlon,jlev)*pdelp(jlon,jlev)/rg
    enddo
    zcwp(jlon)=zlwp(jlon)+ziwp(jlon)
enddo
ELSE
do jlon=kidia,kfdia
   zlwp(jlon)=0._JPRB
   ziwp(jlon)=0._JPRB
   zwvp(jlon)=0._JPRB
   do jlev=ktdia,klev
        zlwp(jlon)=zlwp(jlon)+pqli(jlon,jlev)* pdelp(jlon,jlev)/rg
        ziwp(jlon)=ziwp(jlon)+pqice(jlon,jlev)*pdelp(jlon,jlev)/rg
        zwvp(jlon)=zwvp(jlon)+pq(jlon,jlev)*pdelp(jlon,jlev)/rg
    enddo
    zcwp(jlon)=zlwp(jlon)+ziwp(jlon)
enddo
ENDIF
CALL ECR1D(IUSCM,'LWP',zlwp,1,KLON) ! liquid water path. Kg/m2
CALL ECR1D(IUSCM,'IWP',ziwp,1,KLON) ! ice water path.
CALL ECR1D(IUSCM,'CWP',zcwp,1,KLON) ! (liquid+ice) = condensated water path.
CALL ECR1D(IUSCM,'WVP',zwvp,1,KLON) ! water vapour path.
CALL WRSCMR(IUSCM,'PFPLSL',PFPLSL,KLON,KLEV+1)
CALL WRSCMR(IUSCM,'PFPLSN',PFPLSN,KLON,KLEV+1)
IF (LAROME) THEN
   CALL WRSCMR(IUSCM,'PFPLSG',PFPLSG,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PFPLSHL',PFPLSHL,KLON,KLEV+1)
   zrrtotal(:,:)=PFPLSN(:,:)+PFPLSG(:,:)+PFPLSHL(:,:)
   CALL WRSCMR(IUSCM,'PREC_SOL',zrrtotal,KLON,KLEV+1)
   zrrtotal(:,:)=PFPLSL(:,:)
   CALL WRSCMR(IUSCM,'PREC_LIQ',zrrtotal,KLON,KLEV+1)
   zrrtotal(:,:)=PFPLSL(:,:)+PFPLSN(:,:)+PFPLSG(:,:)+PFPLSHL(:,:)
   CALL WRSCMR(IUSCM,'PREC_TOT',zrrtotal,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PQICE',PQI,KLON,KLEV)
   CALL WRSCMR(IUSCM,'PQLI',PQL,KLON,KLEV)
ELSE
   CALL WRSCMR(IUSCM,'PFPLCL',PFPLCL,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PFPLCN',PFPLCN,KLON,KLEV+1)
   zrrtotal(:,:)=PFPLSN(:,:)+PFPLCN(:,:)
   CALL WRSCMR(IUSCM,'PREC_SOL',zrrtotal,KLON,KLEV+1)
   zrrtotal(:,:)=PFPLSL(:,:)+PFPLCL(:,:)
   CALL WRSCMR(IUSCM,'PREC_LIQ',zrrtotal,KLON,KLEV+1)
   zrrtotal(:,:)=PFPLSL(:,:)+PFPLSN(:,:)+PFPLCL(:,:)+PFPLCN(:,:)
   CALL WRSCMR(IUSCM,'PREC_TOT',zrrtotal,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PQICE',PQICE,KLON,KLEV)
   CALL WRSCMR(IUSCM,'PQLI',PQLI,KLON,KLEV)
ENDIF

!  Paramters for EDMF intercomparison

ZThetabot(:)=ztheta(:,klev)
ZRbot(:)=PQ(:,klev)/(1._JPRB-PQ(:,klev))
ZLCL(:)=(20._JPRB + (PT(:,klev)-273.15_JPRB)/5._JPRB)*(100._JPRB - PRH(:,klev))  

CALL ECR1D(IUSCM,'THETABOT',ZThetabot,1,KLON)
CALL ECR1D(IUSCM,'RBOT',ZRbot,1,KLON)
CALL ECR1D(IUSCM,'LCL',ZLCL,1,KLON)

! END Paramters for EDMF intercomparison

CALL WRSCMR(IUSCM,'PRH',PRH,KLON,KLEV) ! relative humidity.
CALL ECR1D(IUSCM,'PTS',PTS,1,KLON)
CALL ECR1D(IUSCM,'PQS',PQS,1,KLON)
CALL ECR1D(IUSCM,'PFRSODS',PFRSODS,1,KLON)
CALL ECR1D(IUSCM,'PFRTHDS',PFRTHDS,1,KLON)
CALL ECR1D(IUSCM,'PITM',PITM,1,KLON)
CALL WRSCMR(IUSCM,'PSTRTU',PSTRTU,KLON,KLEV+1)
CALL WRSCMR(IUSCM,'PSTRTV',PSTRTV,KLON,KLEV+1)
CALL WRSCMR(IUSCM,'PFRSOC',PFRSOC,KLON,2)
CALL WRSCMR(IUSCM,'PFRTHC',PFRTHC,KLON,2)
IF (.NOT.LAROME) THEN
   CALL ECR1D(IUSCM,'PALB',PALB,1,KLON)
   CALL WRSCMR(IUSCM,'PLH',PLH,KLON,KLEV)
   CALL WRSCMR(IUSCM,'PDIFCQ',PDIFCQ,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PDIFCQI',PDIFCQI,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PDIFCQL',PDIFCQL,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PDIFCS',PDIFCS,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PDIFTQ',PDIFTQ,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PDIFTQI',PDIFTQI,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PDIFTQL',PDIFTQL,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PDIFTS',PDIFTS,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PFCCQL',PFCCQL,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PFCCQN',PFCCQN,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PFCSQL',PFCSQL,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PFCSQN',PFCSQN,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PFCQVNG',PFCQVNG,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PFCQING',PFCQING,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PFCQLNG',PFCQLNG,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PFCQRNG',PFCQRNG,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PFCQSNG',PFCQSNG,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PFPFPSL',PFPFPSL,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PFPFPSL',PFPFPSN,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PFPFPSL',PFPFPCL,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PFPFPSL',PFPFPCN,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PFPEVPSL',PFPEVPSL,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PFPEVPSN',PFPEVPSN,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PFPEVPCL',PFPEVPCL,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PFPEVPCN',PFPEVPCN,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PFTKE',PFTKE,KLON,KLEV+1)
   IF (LEFB) THEN
      CALL WRSCMR(IUSCM,'PFEFB1',PFEFB1,KLON,KLEV+1)
      CALL WRSCMR(IUSCM,'PFEFB2',PFEFB2,KLON,KLEV+1)
      CALL WRSCMR(IUSCM,'PFEFB3',PFEFB3,KLON,KLEV+1)
   ENDIF   
   CALL WRSCMR(IUSCM,'PSTRCU',PSTRCU,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PSTRCV',PSTRCV,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PSTRDU',PSTRDU,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PSTRDV',PSTRDV,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PSTRMU',PSTRMU,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PSTRMV',PSTRMV,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PFRMH',PFRMH,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PFRMQ',PFRMQ,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'PFCHOZ',PFCHOZ,KLON,KLEV+1)
ENDIF
IF ((.NOT.LMSE).AND.(LSOLV)) THEN  
  CALL ECR1D(IUSCM,'PCD',PCD,1,KLON)
  CALL ECR1D(IUSCM,'PCDN',PCDN,1,KLON)
  CALL ECR1D(IUSCM,'PCH',PCH,1,KLON)
  CALL ECR1D(IUSCM,'PEMIS',PEMIS,1,KLON)
  CALL ECR1D(IUSCM,'PGZ0',PGZ0,1,KLON)
  CALL ECR1D(IUSCM,'PGZ0F',PGZ0F,1,KLON)
  CALL ECR1D(IUSCM,'PSNS',PSNS,1,KLON)
  CALL ECR1D(IUSCM,'PCPS',PCPS,1,KLON)
  CALL ECR1D(IUSCM,'PLHS',PLHS,1,KLON)
  CALL ECR1D(IUSCM,'PRS',PRS,1,KLON)
  CALL WRSCMR(IUSCM,'PLSCPE',PLSCPE,KLON,KLEV)
  CALL WRSCMR(IUSCM,'PQW',PQW,KLON,KLEV)
  CALL WRSCMR(IUSCM,'PTW',PTW,KLON,KLEV)
  CALL ECR1D(IUSCM,'PFCHSP',PFCHSP,1,KLON)
!CALL ECR1D(IUSCM,'PEMISF',PEMISF,1,KLON)
!CALL ECR1D(IUSCM,'PGETRL',PGETRL,1,KLON)
  CALL ECR1D(IUSCM,'PVEG0',PVEG0,1,KLON)
!CALL ECR1D(IUSCM,'PVRLAN',PVRLAN,1,KLON)
!CALL ECR1D(IUSCM,'PVRLDI',PVRLDI,1,KLON)
!CALL ECR1D(IUSCM,'POROG',POROG,1,KLON)
!CALL ECR1D(IUSCM,'PGM',PGM,1,KLON)
  CALL ECR1D(IUSCM,'PC1',PC1,1,KLON)
  CALL ECR1D(IUSCM,'PC2',PC2,1,KLON)
  CALL ECR1D(IUSCM,'PCT',PCT,1,KLON)
  CALL ECR1D(IUSCM,'PFEVV',PFEVV,1,KLON)
  CALL ECR1D(IUSCM,'PFTR',PFTR,1,KLON)
  CALL ECR1D(IUSCM,'PFGEL',PFGEL,1,KLON)
  CALL ECR1D(IUSCM,'PFGELS',PFGELS,1,KLON)
  CALL ECR1D(IUSCM,'PFRSOPT',PFRSOPT,1,KLON)
  CALL ECR1D(IUSCM,'PFRSOLU',PFRSOLU,1,KLON)
  CALL ECR1D(IUSCM,'PNEIJ',PNEIJ,1,KLON)
  CALL ECR1D(IUSCM,'PVEG',PVEG,1,KLON)
  CALL ECR1D(IUSCM,'PQSATS',PQSATS,1,KLON)
  CALL ECR1D(IUSCM,'PRUISL',PRUISL,1,KLON)
  CALL ECR1D(IUSCM,'PFEVL',PFEVL,1,KLON)
  CALL ECR1D(IUSCM,'PFEVI',PFEVI,1,KLON)
  CALL ECR1D(IUSCM,'PFEVN',PFEVN,1,KLON)
  CALL ECR1D(IUSCM,'PFLWSP',PFLWSP,1,KLON)
  CALL ECR1D(IUSCM,'PFONTE',PFONTE,1,KLON)
  CALL ECR1D(IUSCM,'PFRSOPS',PFRSOPS,1,KLON)
  CALL ECR1D(IUSCM,'PRUISP',PRUISP,1,KLON)
  CALL ECR1D(IUSCM,'PRUISS',PRUISS,1,KLON)
!CALL ECR1D(IUSCM,'PDCLS',PDCLS,1,KLON)
  CALL ECR1D(IUSCM,'PCAPE',PCAPE,1,KLON)
  CALL ECR1D(IUSCM,'PUGST',PUGST,1,KLON)
  CALL ECR1D(IUSCM,'PVGST',PVGST,1,KLON)
! * surface variables time T (ARPEGE style)
  CALL WRSCMR(IUSCM,'PTP',PTP,KLON,KCSS)
  CALL ECR1D(IUSCM,'PWL',PWL,1,KLON)
  CALL ECR1D(IUSCM,'PWP',PWP,1,KLON)
  CALL ECR1D(IUSCM,'PWPI',PWPI,1,KLON)
  CALL ECR1D(IUSCM,'PWSI',PWSI,1,KLON)
  CALL ECR1D(IUSCM,'PWS',PWS,1,KLON)
ENDIF
CALL LFAECRR(IUSCM,'VETAH',YRVETA%VETAH,KLEV+1)
CALL LFAECRR(IUSCM,'VETAF',YRVETA%VETAF,KLEV+2)
IF (LSNV.OR.LVGSN) THEN
  CALL ECR1D(IUSCM,'PALBNS',PALBNS,1,KLON)
  CALL ECR1D(IUSCM,'PRHONS',PRHONS,1,KLON)
ENDIF
IF (.NOT.LAROME) THEN
   do jlon=kidia,kfdia
   zheats(jlon)= -(1./(zrho(JLON,KLEV)*PCP(JLON,KLEV))*PFCS(JLON,1)+RETV*&
   &(PFCLL(JLON,1)+PFCLN(JLON,1))*PTCLS(JLON)&
   &/(ZRHO(JLON,KLEV)*PLH(JLON,KLEV)))
   enddo
   CALL ECR1D(IUSCM,'ZHEATS',zheats,1,KLON)
ENDIF

!-------------------------------------------------
! Surface values, to give as entry to the PBL depth computation.
!-------------------------------------------------

ilev=klev+1
CALL ECR1D(IUSCM,'THETAS',zthetas,1,KLON)
zhcla=hcla(ilev,zthetavl,zelevation,'DINT')
CALL LFAECRR(IUSCM,'HCLA',zhcla,1)

zhcla=hcla(ilev,zthetavl,zelevation,'AY1996')
CALL LFAECRR(IUSCM,'HCLA_AY1996',zhcla,1)

!   Diagnostic pour GABLS : - ZBLHG : boundary layer height
!                           - Surf. Potantial temperature flux  
!                           - Monin-Obukhov length

zcpflux(:,KLEV)=PCPS(:)
zcpflux(:,0)=PCP(:,1)
do jlon=kidia,kfdia
do jlev=klev-1,1,-1
      zcpflux(jlon,jlev)=(PAPRSF(jlon,jlev)*pcp(jlon,jlev)+&
         &                 PAPRSF(jlon,jlev+1)*pcp(jlon,jlev+1))&
         &                /(PAPRSF(jlon,jlev)+PAPRSF(jlon,jlev+1))
enddo
enddo
CALL WRSCMR(IUSCM,'ZCP_flux',zcpflux,KLON,KLEV+1)
! Calcul de ZLH sur les niveaux flux
do jlon=kidia,kfdia
   ZDELTA=MAX(0.0_JPRB,SIGN(1.0_JPRB,RTT-PT(JLON,1)))
   ZLH(JLON,0)=FOLH (PT(JLON,1),ZDELTA)
   do jlev=2,klev
      zt=(PT(jlon,jlev-1)+PT(jlon,jlev))*0.5_JPRB
      ZDELTA=MAX(0.0_JPRB,SIGN(1.0_JPRB,RTT-zt))
      ZLH(JLON,jlev-1)=FOLH (zt,ZDELTA)
   enddo
   ZDELTA=MAX(0.0_JPRB,SIGN(1.0_JPRB,RTT-PTS(JLON)))
   ZLH(JLON,KLEV)=FOLH (PTS(JLON),ZDELTA)
enddo
CALL WRSCMR(IUSCM,'ZLH_flux',ZLH,KLON,KLEV+1)
!
!   Calcul de Upwp, Vpwp et ZUSTAR
do jlon=kidia,kfdia
   zupwp(jlon,0)=0._JPRB
   zvpwp(jlon,0)=0._JPRB
   do jlev=1,klev
      zupwp(jlon,jlev)=-PSTRTU(jlon,jlev)/zrhoflux(jlon,jlev)
      zvpwp(jlon,jlev)=-PSTRTV(jlon,jlev)/zrhoflux(jlon,jlev)
   enddo
   zustar(jlon)=(zupwp(jlon,klev)**2+zvpwp(jlon,klev)**2)**0.25
enddo
CALL WRSCMR(IUSCM,'ZUPWP_tur',zupwp,KLON,KLEV+1)
CALL WRSCMR(IUSCM,'ZVPWP_tur',zvpwp,KLON,KLEV+1)
CALL ECR1D(IUSCM,'ZUSTAR',zustar,1,KLON)

IF (.NOT.LAROME) THEN
   do jlon=kidia,kfdia
      zupwp(jlon,0)=0._JPRB
      zvpwp(jlon,0)=0._JPRB
      do jlev=1,klev
         zupwp(jlon,jlev)=-PSTRCU(jlon,jlev)/zrhoflux(jlon,jlev)
         zvpwp(jlon,jlev)=-PSTRCV(jlon,jlev)/zrhoflux(jlon,jlev)
      enddo
   enddo
   CALL WRSCMR(IUSCM,'ZUPWP_dee',zupwp,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'ZVPWP_dee',zvpwp,KLON,KLEV+1)
   do jlon=kidia,kfdia
   if (zheats(jlon) /= 0._JPRB) then
      zlmo(jlon)=-zustar(jlon)**3*PTCLS(JLON)/(VKARMN*RG*zheats(jlon))
   endif
   enddo
   CALL ECR1D(IUSCM,'ZLMO',zlmo,1,KLON)

   !! Part Turbulente 
   do jlon=kidia,kfdia
   zwpqp(jlon,0)=0._JPRB
   zwpqlp(jlon,0)=0._JPRB
   zwpqip(jlon,0)=0._JPRB
   zheat(jlon,0)=0._JPRB
   zwt(jlon,0)=0._JPRB
   zwthetal(jlon,0)=0._JPRB
      do jlev=1,klev
      zwpqp(jlon,jlev)=-PDIFTQ(jlon,jlev)/zrhoflux(jlon,jlev)
      zwt(jlon,jlev)=-PDIFTS(jlon,jlev)/zrhoflux(jlon,jlev) &
        & /zcpflux(jlon,jlev)
      zheat(jlon,jlev)=-PDIFTS(jlon,jlev)/zrhoflux(jlon,jlev) &
        & *(RATM/PAPRS(jlon,jlev))**(RKAPPA)/RCPD
      zwthetal(jlon,jlev)=zheat(jlon,jlev) -(ZLH(jlon,jlev)/RCPD)* &
      & (RATM/PAPRS(jlon,jlev))**(RKAPPA)*(-PDIFTQL(jlon,jlev) &
        &  -PDIFTQI(jlon,jlev))/zrhoflux(jlon,jlev)
      zwpqlp(jlon,jlev)=-PDIFTQL(jlon,jlev)/zrhoflux(jlon,jlev)
      zwpqip(jlon,jlev)=-PDIFTQI(jlon,jlev)/zrhoflux(jlon,jlev)
      enddo
      zwpqps(jlon)=-(PFEVL(jlon,1)+PFEVN(jlon,1))/zrhoflux(jlon,KLEV)
   enddo
   zlwpqtp(:,:)=zwpqlp(:,:)+zwpqip(:,:)+zwpqp(:,:)
   CALL WRSCMR(IUSCM,'ZWPQT_tur',zlwpqtp,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'WTHL_tur',zwthetal,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'ZWPQP_tur',zwpqp,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'ZHEAT_tur',zheat,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'ZWT_tur',zwt,KLON,KLEV+1)
   CALL ECR1D(IUSCM,'ZWPQPS',zwpqps,1,KLON)
   !! Part Deep Convection
   do jlon=kidia,kfdia
   zwpqp(jlon,0)=0._JPRB
   zwpqlp(jlon,0)=0._JPRB
   zwpqip(jlon,0)=0._JPRB
   zheat(jlon,0)=0._JPRB
   zwt(jlon,0)=0._JPRB
   zwthetal(jlon,0)=0._JPRB
      do jlev=1,klev
      zwpqp(jlon,jlev)=-PDIFCQ(jlon,jlev)/zrhoflux(jlon,jlev)
      zwt(jlon,jlev)=-PDIFCS(jlon,jlev)/zrhoflux(jlon,jlev) &
        & /zcpflux(jlon,jlev)
      zheat(jlon,jlev)=-PDIFCS(jlon,jlev)/zrhoflux(jlon,jlev) &
        & *(RATM/PAPRS(jlon,jlev))**(RKAPPA)/RCPD
      zwthetal(jlon,jlev)=zheat(jlon,jlev) -(ZLH(jlon,jlev)/RCPD)* &
      & (RATM/PAPRS(jlon,jlev))**(RKAPPA)*(-PDIFCQL(jlon,jlev) &
        &  -PDIFCQI(jlon,jlev))/zrhoflux(jlon,jlev)
      zwpqlp(jlon,jlev)=-PDIFCQL(jlon,jlev)/zrhoflux(jlon,jlev)
      zwpqip(jlon,jlev)=-PDIFCQI(jlon,jlev)/zrhoflux(jlon,jlev)
      enddo
   enddo
   zlwpqtp(:,:)=zwpqlp(:,:)+zwpqip(:,:)+zwpqp(:,:)
   CALL WRSCMR(IUSCM,'ZWPQT_dee',zlwpqtp,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'WTHL_dee',zwthetal,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'ZWPQP_dee',zwpqp,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'ZHEAT_dee',zheat,KLON,KLEV+1)
   CALL WRSCMR(IUSCM,'ZWT_dee',zwt,KLON,KLEV+1)

   do jlon=kidia,kfdia
   zlim(jlon)=0.05*zustar(jlon)**2
   zblhg(jlon)=(PAPHIF(jlon,KLEV)-PAPHI(jlon,KLEV))/RG
   zzuvb=zlim(jlon)
   zz=0.
   do jlev=klev-1,0,-1
      zzuv=SQRT(zupwp(jlon,jlev)**2+zvpwp(jlon,jlev)**2)
      if ((zzuv<=zlim(jlon)).and.(zz==0.)) then
         zalpha=(zzuvb-zzuv)*RG/(PAPHI(jlon,jlev+1)-PAPHI(jlon,jlev))
         zbeta=zzuv-zalpha*(PAPHI(jlon,jlev)-PAPHI(jlon,KLEV))/RG
         zblhg(jlon)= (zlim(jlon)-zbeta)/max(zalpha,0.0000001_JPRB)
         zz=1.
      endif
      zzuvb=zzuv
   enddo
   enddo
   CALL ECR1D(IUSCM,'ZBLHG',zblhg,1,KLON)
ENDIF

!-------------------------------------------------
! Vertical mean of saturation deficit (thetaES - thetaE) between 0 and 15 km.
!-------------------------------------------------

do jlon=kidia,kfdia
   zmean_sat_def(jlon)=0._JPRB
   zdeltapsg=0._JPRB
   do jlev=ktdia,klev
      if (paphif(jlon,jlev)/rg < 15000._JPRB ) then
         zval=thetaes_bolton(paprsf(jlon,jlev),pt(jlon,jlev)) &
                & -thetae_bolton(paprsf(jlon,jlev),pt(jlon,jlev),pq(jlon,jlev))
         zmean_sat_def(jlon)=zmean_sat_def(jlon)+zval*pdelp(jlon,jlev)/rg
         zdeltapsg=zdeltapsg+pdelp(jlon,jlev)/rg
      endif
   enddo
   zmean_sat_def(jlon)=zmean_sat_def(jlon)/zdeltapsg
enddo
CALL ECR1D(IUSCM,'SAT_DEF_0-15',zmean_sat_def,1,KLON) ! vertical mean of saturation deficit.

!-------------------------------------------------
! Vertical mean of saturation deficit (thetaES - thetaE) between 1 and 15 km.
!-------------------------------------------------

do jlon=kidia,kfdia
   zmean_sat_def(jlon)=0._JPRB
   zdeltapsg=0._JPRB
   do jlev=ktdia,klev
      if (paphif(jlon,jlev)/rg > 1000._JPRB .and. &
         & paphif(jlon,jlev)/rg < 15000._JPRB ) then
         zval=thetaes_bolton(paprsf(jlon,jlev),pt(jlon,jlev)) &
             & -thetae_bolton(paprsf(jlon,jlev),pt(jlon,jlev),pq(jlon,jlev))
         zmean_sat_def(jlon)=zmean_sat_def(jlon)+zval*pdelp(jlon,jlev)/rg
         zdeltapsg=zdeltapsg+pdelp(jlon,jlev)/rg
      endif
   enddo
   if (zdeltapsg/=0._JPRB) zmean_sat_def(jlon)=zmean_sat_def(jlon)/zdeltapsg
enddo
CALL ECR1D(IUSCM,'SAT_DEF_1-15',zmean_sat_def,1,KLON) ! vertical mean of saturation deficit.

!-------------------------------------------------
! Vertical mean of saturation deficit (thetaES - thetaE) between 2.5 and 4.5 km.
!-------------------------------------------------

do jlon=kidia,kfdia
   zmean_sat_def(jlon)=0._JPRB
   zdeltapsg=0._JPRB
   do jlev=ktdia,klev
      if(paphif(jlon,jlev)/rg > 2500._JPRB .and. &
        & paphif(jlon,jlev)/rg < 4500._JPRB ) then
        zval=thetaes_bolton(paprsf(jlon,jlev),pt(jlon,jlev)) &
           & -thetae_bolton(paprsf(jlon,jlev),pt(jlon,jlev),pq(jlon,jlev))
        zmean_sat_def(jlon)=zmean_sat_def(jlon)+zval*pdelp(jlon,jlev)/rg
        zdeltapsg=zdeltapsg+pdelp(jlon,jlev)/rg
      endif
    enddo
    if (zdeltapsg/=0._JPRB) zmean_sat_def(jlon)=zmean_sat_def(jlon)/zdeltapsg
enddo
CALL ECR1D(IUSCM,'SAT_DEF_2.5-4.5',zmean_sat_def,1,KLON) ! vertical mean of saturation deficit.

!-------------------------------------------------
! Vertical mean of saturation deficit (thetaES - thetaE) between 1.4 and 3.0 km.
!-------------------------------------------------

do jlon=kidia,kfdia
   zmean_sat_def(jlon)=0._JPRB
   zdeltapsg=0._JPRB
   do jlev=ktdia,klev
      if(paphif(jlon,jlev)/rg > 1400._JPRB .and. &
        & paphif(jlon,jlev)/rg < 3000._JPRB ) then
        zval=thetaes_bolton(paprsf(jlon,jlev),pt(jlon,jlev)) &
           & -thetae_bolton(paprsf(jlon,jlev),pt(jlon,jlev),pq(jlon,jlev))
        zmean_sat_def(jlon)=zmean_sat_def(jlon)+zval*pdelp(jlon,jlev)/rg
        zdeltapsg=zdeltapsg+pdelp(jlon,jlev)/rg
      endif
   enddo
   if (zdeltapsg/=0._JPRB) zmean_sat_def(jlon)=zmean_sat_def(jlon)/zdeltapsg
enddo
CALL ECR1D(IUSCM,'SAT_DEF_1.4-3',zmean_sat_def,1,KLON) ! vertical mean of saturation deficit.

!-------------------------------------------------
! Vertical mean of saturation deficit (qvsat - qv) between 0 and 15 km.
!-------------------------------------------------

do jlon=kidia,kfdia
   zmean_sat_def(jlon)=0._JPRB
   zdeltapsg=0._JPRB
   do jlev=ktdia,klev
      if(paphif(jlon,jlev)/rg >= 0._JPRB .and. &
        & paphif(jlon,jlev)/rg < 15000._JPRB ) then
        zval=(pqsat(jlon,jlev)-pq(jlon,jlev))*1000._JPRB
        zmean_sat_def(jlon)=zmean_sat_def(jlon)+zval*pdelp(jlon,jlev)/rg
        zdeltapsg=zdeltapsg+pdelp(jlon,jlev)/rg
      endif
   enddo
   if (zdeltapsg/=0._JPRB) zmean_sat_def(jlon)=zmean_sat_def(jlon)/zdeltapsg
enddo
CALL ECR1D(IUSCM,'SAT_DEF_QV_0-15',zmean_sat_def,1,KLON)

!-------------------------------------------------
! Vertical mean of saturation deficit (qvsat - qv) between 1 and 15 km.
!-------------------------------------------------

do jlon=kidia,kfdia
   zmean_sat_def(jlon)=0._JPRB
   zdeltapsg=0._JPRB
   do jlev=ktdia,klev
      if(paphif(jlon,jlev)/rg >= 1000._JPRB .and.&
        & paphif(jlon,jlev)/rg < 15000._JPRB ) then
        zval=(pqsat(jlon,jlev)-pq(jlon,jlev))*1000._JPRB
        zmean_sat_def(jlon)=zmean_sat_def(jlon)+zval*pdelp(jlon,jlev)/rg
        zdeltapsg=zdeltapsg+pdelp(jlon,jlev)/rg
      endif
   enddo
   if (zdeltapsg/=0.) zmean_sat_def(jlon)=zmean_sat_def(jlon)/zdeltapsg
enddo
CALL ECR1D(IUSCM,'SAT_DEF_QV_1-15',zmean_sat_def,1,KLON)

!-------------------------------------------------
! Vertical mean of saturation deficit (qvsat - qv) between 2.5 and 4.5 km.
!-------------------------------------------------

do jlon=kidia,kfdia
   zmean_sat_def(jlon)=0._JPRB
   zdeltapsg=0._JPRB
   do jlev=ktdia,klev
      if(paphif(jlon,jlev)/rg >= 2500._JPRB & 
        &.and. paphif(jlon,jlev)/rg < 4500._JPRB ) then
        zval=(pqsat(jlon,jlev)-pq(jlon,jlev))*1000.
        zmean_sat_def(jlon)=zmean_sat_def(jlon)+zval*pdelp(jlon,jlev)/rg
        zdeltapsg=zdeltapsg+pdelp(jlon,jlev)/rg
      endif
   enddo
   if (zdeltapsg/=0._JPRB) zmean_sat_def(jlon)=zmean_sat_def(jlon)/zdeltapsg
enddo
CALL ECR1D(IUSCM,'SAT_DEF_QV_2.5-4.5',zmean_sat_def,1,KLON)

!-------------------------------------------------
! Vertical mean of saturation deficit (qvsat - qv) between 1.4 and 3 km.
!-------------------------------------------------

do jlon=kidia,kfdia
   zmean_sat_def(jlon)=0._JPRB
   zdeltapsg=0._JPRB
   do jlev=ktdia,klev
      if(paphif(jlon,jlev)/rg >= 1400._JPRB &
        & .and. paphif(jlon,jlev)/rg < 3000._JPRB ) then
        zval=(pqsat(jlon,jlev)-pq(jlon,jlev))*1000._JPRB
        zmean_sat_def(jlon)=zmean_sat_def(jlon)+zval*pdelp(jlon,jlev)/rg
        zdeltapsg=zdeltapsg+pdelp(jlon,jlev)/rg
      endif
   enddo
   if (zdeltapsg/=0._JPRB) zmean_sat_def(jlon)=zmean_sat_def(jlon)/zdeltapsg
enddo
CALL ECR1D(IUSCM,'SAT_DEF_QV_1.4-3',zmean_sat_def,1,KLON)

!-------------------------------------------------
! Base and Top of PBL clouds 
!-------------------------------------------------

do jlon=kidia,kfdia
   ztop(jlon)=0._JPRB
   zbase(jlon)=0._JPRB
   znebmax(jlon)=0._JPRB
   zmaxfrac(jlon)=0._JPRB
   do jlev=klev,ktdia,-1
      if(pneb(jlon,jlev) > 0.01_JPRB .and. &
     &  ((paphif(jlon,jlev)/rg) < 5000._JPRB) .and. &
     &  ((paphif(jlon,jlev)/rg) > 50._JPRB)) then 
        ztop(jlon)=paphif(jlon,jlev)/rg
      endif
      if ((pneb(jlon,jlev) > znebmax(jlon)).and. &
      &   ((paphif(jlon,jlev)/rg) < 5000._JPRB)) then
        zmaxfrac(jlon)=paphif(jlon,jlev)/rg
        znebmax(jlon)=pneb(jlon,jlev)
      endif
   enddo
   do jlev=ktdia,klev
      if(pneb(jlon,jlev) > 0.01_JPRB .and. &
     &  ((paphif(jlon,jlev)/rg) > 50._JPRB)) then 
        zbase(jlon)=paphif(jlon,jlev)/rg
      endif
   enddo
enddo
CALL ECR1D(IUSCM,'ZCLDTOP',ztop,1,KLON) 
CALL ECR1D(IUSCM,'ZCLDBAS',zbase,1,KLON) 
CALL ECR1D(IUSCM,'ZMAXFRAC',zmaxfrac,1,KLON) 
CALL ECR1D(IUSCM,'ZNEBMAX',znebmax,1,KLON) 

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('WRITEMUSC',1,ZHOOK_HANDLE)
END SUBROUTINE WRITEMUSC
