SUBROUTINE CPEDIA(CDCONF,KPROMA,KIDIA,KFDIA,LDFSTEP,LDMLPP,LDRSACC &
 &, PFPLCL ,PFPLCN ,PFPLSL ,PFPLSN &
 &, PFRSO  ,PFRSOD ,PFRTH  ,PFRTHD ,PUVDF  , PPARF  , PCAPE &
 &, PDIFTS ,PDIFTQ ,PSTRTU ,PSTRTV &
 &, PFCLL  ,PFCLN  ,PTCLS  ,PISUND &
 &, PVDIS  ,PVDISG ,PUSTRG &
 &, PVSTRG ,PRUISS ,PRUISP &
 &, PRESH  ,PRESF  ,PDELP &
 &, PT     ,PQ     ,PO3    ,PL     ,PI     ,POROG  &
 &, PDLSP  ,PDCP   ,PDSF   ,PDBLD  ,PSUND &
 &, PITTRC ,PITSRC ,PISTRC ,PISSRC ,PIES, PISMLT, PI10FG, PILSPF&
 &, PVTTRC ,PVTSRC ,PVSTRC ,PVSSRC ,PVES, PVSMLT, PV10FG, PVLSPF&
 &, PDSSHF ,PDSLHF ,PDMSL &
 &, PDSSR  ,PDSTR  ,PDSSRD ,PDSTRD ,PDTSR  ,PDTTR  &
 &, PDUVDF ,PDPARF ,PDCAPE &
 &, PDEWSS ,PDNSSS ,PDE    ,PDLGWS &
 &, PDMGWS ,PDGWD  ,PDMX2T ,PDMN2T ,PDRO  &
 &, PDCSF  ,PDLSSF &
 &, PDIEWSS,PDINSSS,PDISSHF,PDIE   ,PDTCW  ,PDTCWV,PDTCO3)

!**** *CPEDIA* - DIAGNOSTIC FIELDS FROM ECMWF PHYSICS

!     Purpose.
!     --------

!           COMPUTE THE DIAGNOSTIC FIELDS FOR FROM ECMWF PHYSICS.

!**   Interface.
!     ----------
!        *CALL* *CPEDIA(...)*

!        Explicit arguments :
!        --------------------
!        KPROMA   : dimension
!        KIDIA    : start of horizontal loop
!        KFDIA    : end of horizontal loop
!        LDFSTEP  : .true. if first step
!        LDMLPP   : .true. if first step after a write-out
!        LDRSACC  : .true. to reset accumulated fluxes at PP time
! Inputs for CPEDIA = outputs from APLPAR (same names as in APLPAR):

!        PFPLCL   : convective precipitation as rain.
!        PFPLCN   : convective precipitation as snow.
!        PFPLSL   : stratiform precipitation as rain.
!        PFPLSN   : stratiform precipitation as snow.
!        PFRSO    : shortwave radiative flux.
!        PFRTH    : longwave radiative flux.
!        PFRSOD   : downward shortwave radiative flux at surface.
!        PFRTHD   : downward longwave radiative flux at surface.
!        PUVDF    : downward UV flux at surface
!        PPARF    : downward PAR flux at surface
!        PCAPE    : CAPE
!        PDIFTS   : sensible heat flux from vertical diffusion
!        PDIFTQ   : moisture flux from vertical diffusion
!        PSTRTU   : flux of u momentum from vertical diffusion
!        PSTRTV   : flux of v momentum from vertical diffusion
!        PFCLL    : latent heat flux corresponding to evaporation   
!        PFCLN    : latent heat flux corresponding to sublimation    
!        PTCLS    : temperature at 2 meters (diagnostic).
!        PRESH    : half level pressure
!        PRESF    : full level pressure
!        PDELP    : pressure difference across layers
!        PT       : temperature
!        PQ       : Q
!        PO3      : ozone mixing ratio
!        PL       : Cloud liquid water
!        PI       : Cloud ice
!        POROG    : orography
!        PITTRC   : top thermal radiation clear sky
!        PITSRC   : top solar radiation clear sky
!        PISTRC   : surface thermal radiation clear sky
!        PISSRC   : surface solar radiation clear sky 
!        PIES     : snow evaporation
!        PISMLT   : snow melt
!        PI10FG   : gust a 10 m
!        PILSPF   : large scale precipitation fraction


!        PDLSP    : large scale precipitation             (output)
!        PDCP     : convective precipitation              (output)
!        PDSF     : snow fall                             (output)
!        PDBLD    : boundary layer dissipitaion           (output)
!        PDSSHF   : surface sensible heat flux            (output)
!        PDSLHF   : surface latent heat flux              (output)
!        PDMSL    : mean sea level pressure               (output)
!        PDSSR    : surface solar radiation               (output)
!        PDSTR    : surface thermal radiation             (output)
!        PDSSRD   : surface solar radiation downwards     (output)
!        PDSTRD   : surface thermal radiation downwards   (output)
!        PDTSR    : top solar radiation                   (output)
!        PDTTR    : top thermal radiation                 (output)
!        PDUVDF   : surface UV                            (output)
!        PDPARF   : surface PAR                           (output)
!        PDCAPE   : CAPE                                  (output)
!        PDEWSS   : U-sterss                              (output)
!        PDNSSS   : V-stress                              (output)
!        PDE      : evaporation                           (output)
!        PDLGWS   : lat. comp. of gravity wave stress     (output)
!        PDMGWS   : mer. comp. of gravity wave stress     (output)
!        PDGWD    : gravity wave dissipation              (output)
!        PDMX2T   : max temp. at 2 m since prev. p.p.     (output)
!        PDMN2T   : min temp. at 2 m since prev. p.p.     (output)
!        PDRO     : runoff                                (output)
!        PDCSF    ; convective snow fall                  (output)
!        PDLSSF   : large scale snow fall                 (output)
!        PDIE     : instantaneous water vapour flux over  (output)
!                   liquid water (or wet soil)         
!        PDISSHF  : instantaneous sensible heat flux at   (output)
!                   surface level.
!        PDIEWSS  : instantaneous surface u-stress        (output) 
!        PDINSSS  : instantaneous surface v-stress        (output)
!        PDTCW    : total column water (all phases)       (output)
!        PDTCWV   : total column water vapour             (output)
!        PDTCO3   : total column ozone                    (output)
!        PVTTRC   : top thermal radiation clear sky       (output)
!        PVTSRC   : top solar radiation clear sky         (output)
!        PVSTRC   : surface thermal radiation clear sky   (output)
!        PVSSRC   : surface solar radiation clear sky     (output)
!        PVES     : snow evaporation                      (output)
!        PVSMLT   : snow melt                             (output)
!        PV10FG   : gust a 10 m                           (output)
!        PVLSPF   : large scale precipitation fraction    (output)


!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        M. Hamrud    ECMWF

!     Modifications.
!     --------------
!      Original     : 93-02-15
!      Modification : 93-06-01 M.Hamrud (Runoff fields)
!      Modification : 93-09-15 M.Hamrud/P.Viterbo (more fields)
!      Modification : 94-04-26 M.Hamrud (max and min temp. mod.)
!      Modification : 96-06-04 D.Dent   (reset accumulated fluxes)
!      Modification : 99-03-26 J.Teixeira  (surface tiling)
!      Modified     : 00-03-06 by A.Beljaars: PP of TTRC,TSRC,STRC,SSRC,ES,SMLT,10FG,LSPF
!      Modified     : 00-11-27 S. Abdalla: Force MSL computations at first step (line~350)
!      Modified     : 15-10-01 D.Salmond FULLIMP mods
!      Modified     : 02-09-01 JJMorcrette UV, PAR, CAPE

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG 
USE YOMDYN   , ONLY : TSTEP
USE YOMSTA   , ONLY : NLEXTRAP
USE YOMPPC   , ONLY : M2DGGP ,NO2DGG
USE YOMFPC   , ONLY : MFPPHY ,NFPPHY
USE YOMCT0   , ONLY : LFPOS
USE YOM_YGFL, ONLY :  YO3, YL, YI   


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: ISRCHEQ


CHARACTER*1 CDCONF

!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KPROMA

!     DUMMY LOGICAL SCALARS
LOGICAL LDFSTEP
LOGICAL LDMLPP
LOGICAL LDRSACC



REAL_B :: PFPLCL(KPROMA,0:NFLEVG)
REAL_B :: PFPLCN(KPROMA,0:NFLEVG), PFPLSL(KPROMA,0:NFLEVG)
REAL_B :: PFPLSN(KPROMA,0:NFLEVG)
REAL_B :: PFRSO (KPROMA,0:NFLEVG), PFRSOD(KPROMA)
REAL_B :: PFRTH (KPROMA,0:NFLEVG), PFRTHD(KPROMA)
REAL_B :: PUVDF (KPROMA), PPARF(KPROMA), PCAPE(KPROMA)
REAL_B :: PDIFTS(KPROMA,0:NFLEVG), PDIFTQ(KPROMA,0:NFLEVG)
REAL_B :: PSTRTU(KPROMA,0:NFLEVG), PSTRTV(KPROMA,0:NFLEVG)
REAL_B :: PVDIS (KPROMA)
REAL_B :: PVDISG(KPROMA),PUSTRG(KPROMA),PVSTRG(KPROMA)
REAL_B :: PTCLS (KPROMA)
REAL_B :: PRUISS(KPROMA)
REAL_B :: PRUISP(KPROMA)
REAL_B :: PFCLL (KPROMA),PFCLN (KPROMA)
REAL_B :: PRESH (KPROMA,0:NFLEVG),PRESF(KPROMA,NFLEVG)
REAL_B :: PDELP (KPROMA,0:NFLEVG+1)
REAL_B :: PT    (KPROMA,NFLEVG)  ,POROG(KPROMA)
REAL_B :: PQ    (KPROMA,NFLEVG)  ,PO3   (KPROMA,NFLEVG)
REAL_B :: PL    (KPROMA,NFLEVG)  ,PI    (KPROMA,NFLEVG)

REAL_B :: PDLSP  (KPROMA),PDCP   (KPROMA),PDSF   (KPROMA)
REAL_B :: PDBLD  (KPROMA),PDSSHF (KPROMA),PDSLHF (KPROMA)
REAL_B :: PDMSL  (KPROMA)
REAL_B :: PDSSR  (KPROMA),PDSTR  (KPROMA),PDTSR  (KPROMA)
REAL_B :: PDSSRD (KPROMA),PDSTRD (KPROMA)
REAL_B :: PDTTR  (KPROMA),PDEWSS (KPROMA),PDNSSS (KPROMA)
REAL_B :: PDUVDF (KPROMA),PDPARF (KPROMA),PDCAPE (KPROMA)
REAL_B :: PDE    (KPROMA)
REAL_B :: PDLGWS (KPROMA)
REAL_B :: PDMGWS (KPROMA),PDGWD  (KPROMA),PDMX2T (KPROMA)
REAL_B :: PDMN2T (KPROMA),PDRO   (KPROMA)
REAL_B :: PDCSF  (KPROMA),PDLSSF (KPROMA),PDIE   (KPROMA)
REAL_B :: PDISSHF(KPROMA),PDIEWSS(KPROMA),PDINSSS(KPROMA)
REAL_B :: PDTCW  (KPROMA),PDTCWV (KPROMA),PDTCO3 (KPROMA)

REAL_B :: ZTB    (KPROMA),ZPRESBH(KPROMA),ZPRESBF(KPROMA)
REAL_B :: ZTSTAR (KPROMA),ZT0    (KPROMA)
REAL_B :: ZWCH   (KPROMA,0:NFLEVG)
REAL_B :: ZWVLI  (KPROMA,NFLEVG)
REAL_B :: PISUND (KPROMA) , PSUND(KPROMA)

REAL_B :: PITTRC(KPROMA),PITSRC(KPROMA),PISTRC(KPROMA),PISSRC(KPROMA)&
        &,PIES  (KPROMA),PISMLT(KPROMA),PI10FG(KPROMA),PILSPF(KPROMA)&
        &,PVTTRC(KPROMA),PVTSRC(KPROMA),PVSTRC(KPROMA),PVSSRC(KPROMA)&
        &,PVES  (KPROMA),PVSMLT(KPROMA),PV10FG(KPROMA),PVLSPF(KPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IMN2T, IMX2T, I10FG, JK, JROF

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLMN2TPP, LLMX2TPP, LL10FGPP

REAL_B :: ZTSTEP


!     ------------------------------------------------------------------

!*       1.    COMPUTE DIAGNOSTIC QUANTITIES.
!              ------------------------------


!*       1.1  ACCUMULATED FIELDS

ZTSTEP=TSTEP

IF(LDRSACC.AND.(LDFSTEP.OR.LDMLPP)) THEN
!        reset accumulated fluxes
  DO JROF=KIDIA,KFDIA
    PDCP  (JROF)=(PFPLCL(JROF,NFLEVG)+PFPLCN(JROF,NFLEVG))*ZTSTEP
    PDLSP (JROF)=(PFPLSL(JROF,NFLEVG)+PFPLSN(JROF,NFLEVG))*ZTSTEP
    PDSF  (JROF)=(PFPLCN(JROF,NFLEVG)+PFPLSN(JROF,NFLEVG))*ZTSTEP
    PDCSF (JROF)= PFPLCN(JROF,NFLEVG)*ZTSTEP
    PDLSSF(JROF)= PFPLSN(JROF,NFLEVG)*ZTSTEP
    PDSLHF(JROF)=(PFCLL (JROF)+PFCLN(JROF))*ZTSTEP
    PDSSHF(JROF)= PDIFTS(JROF,NFLEVG)*ZTSTEP
    PDE   (JROF)= PDIFTQ(JROF,NFLEVG)*ZTSTEP
    PDBLD (JROF)= PVDIS (JROF)       *ZTSTEP
    PDEWSS(JROF)= PSTRTU(JROF,NFLEVG)*ZTSTEP
    PDNSSS(JROF)= PSTRTV(JROF,NFLEVG)*ZTSTEP
    PDGWD (JROF)= PVDISG(JROF)       *ZTSTEP
    PDLGWS(JROF)= PUSTRG(JROF)       *ZTSTEP
    PDMGWS(JROF)= PVSTRG(JROF)       *ZTSTEP
    PDRO  (JROF)=(PRUISS(JROF) + PRUISP(JROF)      )*ZTSTEP
    PDSSR (JROF)= PFRSO (JROF,NFLEVG)*ZTSTEP
    PDSSRD(JROF)= PFRSOD(JROF)       *ZTSTEP
    PDSTR (JROF)= PFRTH (JROF,NFLEVG)*ZTSTEP
    PDSTRD(JROF)= PFRTHD(JROF)       *ZTSTEP
    PDTSR (JROF)= PFRSO (JROF,0     )*ZTSTEP
    PDTTR (JROF)= PFRTH (JROF,0     )*ZTSTEP
    PSUND (JROF)= PISUND(JROF)       *ZTSTEP
    PDUVDF(JROF)= PUVDF (JROF)       *ZTSTEP
    PDPARF(JROF)= PPARF (JROF)       *ZTSTEP
!    PDCAPE(JROF)= PCAPE (JROF)       *ZTSTEP

    PVTTRC(JROF)= PITTRC(JROF)       *ZTSTEP
    PVTSRC(JROF)= PITSRC(JROF)       *ZTSTEP
    PVSTRC(JROF)= PISTRC(JROF)       *ZTSTEP
    PVSSRC(JROF)= PISSRC(JROF)       *ZTSTEP
    PVES  (JROF)= PIES  (JROF)       *ZTSTEP
    PVSMLT(JROF)= PISMLT(JROF)       *ZTSTEP
    PVLSPF(JROF)= PILSPF(JROF)       *ZTSTEP

  ENDDO
ELSE

  DO JROF=KIDIA,KFDIA
    PDCP  (JROF)=PDCP  (JROF)+(PFPLCL(JROF,NFLEVG)+PFPLCN(JROF,NFLEVG))*ZTSTEP
    PDLSP (JROF)=PDLSP (JROF)+(PFPLSL(JROF,NFLEVG)+PFPLSN(JROF,NFLEVG))*ZTSTEP
    PDSF  (JROF)=PDSF  (JROF)+(PFPLCN(JROF,NFLEVG)+PFPLSN(JROF,NFLEVG))*ZTSTEP
    PDCSF (JROF)=PDCSF (JROF)+ PFPLCN(JROF,NFLEVG)*ZTSTEP
    PDLSSF(JROF)=PDLSSF(JROF)+ PFPLSN(JROF,NFLEVG)*ZTSTEP
    PDSLHF(JROF)=PDSLHF(JROF)+(PFCLL (JROF)+PFCLN(JROF))*ZTSTEP
    PDSSHF(JROF)=PDSSHF(JROF)+ PDIFTS(JROF,NFLEVG)*ZTSTEP
    PDE   (JROF)=PDE   (JROF)+ PDIFTQ(JROF,NFLEVG)*ZTSTEP
    PDBLD (JROF)=PDBLD (JROF)+ PVDIS (JROF)       *ZTSTEP
    PDEWSS(JROF)=PDEWSS(JROF)+ PSTRTU(JROF,NFLEVG)*ZTSTEP
    PDNSSS(JROF)=PDNSSS(JROF)+ PSTRTV(JROF,NFLEVG)*ZTSTEP
    PDGWD (JROF)=PDGWD (JROF)+ PVDISG(JROF)       *ZTSTEP
    PDLGWS(JROF)=PDLGWS(JROF)+ PUSTRG(JROF)       *ZTSTEP
    PDMGWS(JROF)=PDMGWS(JROF)+ PVSTRG(JROF)       *ZTSTEP
    PDRO  (JROF)=PDRO  (JROF)+(PRUISS(JROF)+ PRUISP(JROF)      )*ZTSTEP
    PDSSR (JROF)=PDSSR (JROF)+ PFRSO (JROF,NFLEVG)*ZTSTEP
    PDSSRD(JROF)=PDSSRD(JROF)+ PFRSOD(JROF)       *ZTSTEP
    PDSTR (JROF)=PDSTR (JROF)+ PFRTH (JROF,NFLEVG)*ZTSTEP
    PDSTRD(JROF)=PDSTRD(JROF)+ PFRTHD(JROF)       *ZTSTEP
    PDTSR (JROF)=PDTSR (JROF)+ PFRSO (JROF,0     )*ZTSTEP
    PDTTR (JROF)=PDTTR (JROF)+ PFRTH (JROF,0     )*ZTSTEP
    PSUND (JROF)=PSUND (JROF)+ PISUND(JROF)       *ZTSTEP
    PDUVDF(JROF)=PDUVDF(JROF)+ PUVDF (JROF)       *ZTSTEP
    PDPARF(JROF)=PDPARF(JROF)+ PPARF (JROF)       *ZTSTEP
!    PDCAPE(JROF)=PDCAPE(JROF)+ PCAPE (JROF)       *ZTSTEP

    PVTTRC(JROF)=PVTTRC(JROF)+ PITTRC(JROF)       *ZTSTEP
    PVTSRC(JROF)=PVTSRC(JROF)+ PITSRC(JROF)       *ZTSTEP
    PVSTRC(JROF)=PVSTRC(JROF)+ PISTRC(JROF)       *ZTSTEP
    PVSSRC(JROF)=PVSSRC(JROF)+ PISSRC(JROF)       *ZTSTEP
    PVES  (JROF)=PVES  (JROF)+ PIES  (JROF)       *ZTSTEP
    PVSMLT(JROF)=PVSMLT(JROF)+ PISMLT(JROF)       *ZTSTEP
    PVLSPF(JROF)=PVLSPF(JROF)+ PILSPF(JROF)       *ZTSTEP

  ENDDO

ENDIF

!*       1.2  INSTANTANEOUS FIELDS


LLMX2TPP=.FALSE.
LLMN2TPP=.FALSE.
LL10FGPP=.FALSE.
IF(LDMLPP ) THEN
  IF(LFPOS) THEN
    IMX2T = ISRCHEQ(NFPPHY,MFPPHY,1,201)
    IF(IMX2T <= NFPPHY) LLMX2TPP=.TRUE.
    IMN2T = ISRCHEQ(NFPPHY,MFPPHY,1,202)
    IF(IMN2T <= NFPPHY) LLMN2TPP=.TRUE.
    I10FG = ISRCHEQ(NFPPHY,MFPPHY,1,49)
    IF(I10FG <= NFPPHY) LL10FGPP=.TRUE.
  ELSE
    IMX2T = ISRCHEQ(NO2DGG,M2DGGP,1,201)
    IF(IMX2T <= NO2DGG) LLMX2TPP=.TRUE.
    IMN2T = ISRCHEQ(NO2DGG,M2DGGP,1,202)
    IF(IMN2T <= NO2DGG) LLMN2TPP=.TRUE.
    I10FG = ISRCHEQ(NO2DGG,M2DGGP,1,49)
    IF(I10FG <= NO2DGG) LL10FGPP=.TRUE.
  ENDIF
ENDIF

DO JROF=KIDIA,KFDIA

  IF(LLMX2TPP.OR.LDFSTEP) THEN
    PDMX2T  (JROF) = PTCLS (JROF)
  ELSE
    PDMX2T  (JROF) = MAX(PTCLS (JROF),PDMX2T(JROF))
  ENDIF
  IF(LLMN2TPP.OR.LDFSTEP) THEN
    PDMN2T  (JROF) = PTCLS (JROF)
  ELSE
    PDMN2T  (JROF) = MIN(PTCLS (JROF),PDMN2T(JROF))
  ENDIF
  IF(LL10FGPP.OR.LDFSTEP) THEN
    PV10FG  (JROF) = PI10FG(JROF)
  ELSE
    PV10FG  (JROF) = MAX(PI10FG(JROF),PV10FG(JROF))
  ENDIF
  PDIE(JROF)    = PDIFTQ(JROF,NFLEVG)
  PDISSHF(JROF) = PDIFTS(JROF,NFLEVG)
  PDIEWSS(JROF) = PSTRTU(JROF,NFLEVG)
  PDINSSS(JROF) = PSTRTV(JROF,NFLEVG)

ENDDO

!*       1.3  MEAN SEA LEVEL PRESSURE


DO JROF=KIDIA,KFDIA
  ZTB    (JROF) = PT   (JROF,NLEXTRAP)
  ZPRESBH(JROF) = PRESH(JROF,NFLEVG)
  ZPRESBF(JROF) = PRESF(JROF,NLEXTRAP)
ENDDO
CALL CTSTAR(KPROMA,KIDIA,KFDIA,ZTB,ZPRESBH,ZPRESBF,POROG,ZTSTAR,ZT0)
CALL PPPMER(KPROMA,KIDIA,KFDIA,ZPRESBH,POROG,ZTSTAR,ZT0,PDMSL)

!*       1.4  TOTAL COLUMN WATER VAPOUR AND TOTAL COLUMN WATER

IF(LDMLPP ) THEN
  CALL GPPWC(KPROMA,KIDIA,KFDIA,NFLEVG,ZWCH,PQ,PRESH)
  DO JROF=KIDIA,KFDIA
    PDTCWV(JROF)=ZWCH(JROF,NFLEVG)
    PDCAPE(JROF)=PCAPE(JROF)
  ENDDO
  IF (YL%LACTIVE .AND. YI%LACTIVE) THEN
    DO JK=1,NFLEVG
      DO JROF=KIDIA,KFDIA
        ZWVLI(JROF,JK)=((PI(JROF,JK))+PL(JROF,JK))+PQ(JROF,JK)

      ENDDO
    ENDDO
    CALL GPPWC(KPROMA,KIDIA,KFDIA,NFLEVG,ZWCH,ZWVLI,PRESH)
  ENDIF
  DO JROF=KIDIA,KFDIA
    PDTCW(JROF)=ZWCH(JROF,NFLEVG)
  ENDDO
ENDIF

!*       1.5  TOTAL COLUMN OZONE

IF(LDMLPP .AND. YO3%LACTIVE) THEN
  CALL GPTCO3(KPROMA,KIDIA,KFDIA,NFLEVG,PDELP,PO3,PDTCO3)
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CPEDIA
