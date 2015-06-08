SUBROUTINE AER_SRC &
 &( KIDIA, KFDIA, KLON , KTDIA, KLEV, KTILES, KSTART, KSTEP ,KSTGLO, & 
 &  KSW  , KTRAC, KAERO, KBINSS, KBINDD, &
 &  PALB , PALBD ,PALUVD, PAPHI , &
 &  PAERDEP, PAERLTS, PAERSCC, PAERGUST, PALTH ,&
 &  PBCBF, PBCFF, PBCGF, POMBF, POMFF, POMGF, &
 &  PSO2L, PSO2H, PSOGF, PSOA , PVOLC, PVOLE, PDMS, &
 &  PAPH , PAP  , PCI  , PINJF, PBLH, PDELP, PGELAM, PGELAT, PGEMU , PFRTI , PHSDFOR, &
 &  PLSM , PQ   , PRHO , PSNS  , PT    , PTS   , PTSPHY, PZ0M, &
 &  PWIND, PWS1 , &
 &  PDMSO, PLDAY, PLISS, PSO2  , PTDMS, PAERFLX, PAERLIF, PAERMAP , PCFLX , PCEN  , PTENC, &
 &  PODMS)

!*** * AER_SRC* - SOURCE TERMS FOR TEST AEROSOLS

!**   INTERFACE.
!     ----------
!          *AER_SRC* IS CALLED FROM *AER_PHY2*

!     AUTHOR.
!     -------
!        JEAN-JACQUES MORCRETTE  *ECMWF*
!        ORIGINAL : 2004-04-27

!     MODIFICATIONS.
!     --------------
!        JJMorcrette 20110707  Revision for handling volcanic aerosol emission
!        JJMorcrette 20111222  Revision of dust emission formulation
!        JJMorcrette 20130619  oceanic DMS
!        K. Yessad (July 2014): Move some variables.
!        S.Rémy      20150126  Biomass burning emissions injection heights
!        S.Rémy      20150126  MACCity SO2 emissions : no need to renormalize with mass
!        S.Rémy      20150130  Add P.Nabat's scheme for dust emissions
!                              (Marticorena et al., 1995, Kok et al., 2011)
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM, JPRB
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK
USE YOMLUN    ,ONLY : NULOUT, NULERR
USE YOM_YGFL  ,ONLY : YGFL
USE YOMCST    ,ONLY : RA, RPI, RDAY, RG
USE YOMCT3    ,ONLY : NSTEP
USE YOMDIM    ,ONLY : YRDIM
USE YOMGEM    ,ONLY : YRGEM
USE YOMLEG    ,ONLY : YRCSGLEG
USE YOMMP     ,ONLY : YRMP
USE YOMRIP0   ,ONLY : NINDAT, NSSSSS
USE YOMRIP    ,ONLY : YRRIP
USE YOEPHY    ,ONLY : YREPHY
USE YOEAERATM ,ONLY : YREAERATM
USE YOEAERMAP ,ONLY : YREAERMAP
USE YOEAERSRC ,ONLY : YREAERSRC
USE YOEAERVOL ,ONLY : YREAERVOL
USE YOEAERSNK, ONLY : YREAERSNK

IMPLICIT NONE

!-----------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON, KIDIA, KFDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV, KTDIA, KSTGLO
INTEGER(KIND=JPIM),INTENT(IN)    :: KTILES
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP, KSTART
INTEGER(KIND=JPIM),INTENT(IN)    :: KSW
INTEGER(KIND=JPIM),INTENT(IN)    :: KTRAC
INTEGER(KIND=JPIM),INTENT(IN)    :: KBINSS, KBINDD
INTEGER(KIND=JPIM),INTENT(IN)    :: KAERO(YGFL%NAERO)

REAL(KIND=JPRB)   ,INTENT(IN)    :: PALB(KLON), PALBD(KLON,KSW)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPHI(KLON,0:KLEV), PALTH(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAERDEP(KLON), PAERLTS(KLON), PAERSCC(KLON), PALUVD(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBCBF(KLON), PBCFF(KLON), PBCGF(KLON), POMBF(KLON), POMFF(KLON), POMGF(KLON)
REAL(KIND=JPRB),   INTENT(IN)    :: PAERGUST(KLON), PHSDFOR(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSO2L(KLON), PSO2H(KLON), PSOGF(KLON), PSOA(KLON), PVOLC(KLON), PVOLE(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDMS(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAP(KLON,KLEV), PAPH(KLON,0:KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGELAM(KLON), PGELAT(KLON), PGEMU(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFRTI(KLON,KTILES) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCI(KLON), PLSM(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PINJF(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBLH(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDELP(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQ(KLON,KLEV), PRHO(KLON,KLEV), PSNS(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTS(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWIND(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWS1(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSPHY
REAL(KIND=JPRB)   ,INTENT(IN)    :: PZ0M(KLON)

REAL(KIND=JPRB)   ,INTENT(INOUT) :: PAERMAP(KLON,5), PAERFLX(KLON,12,9), PAERLIF(KLON,9)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCFLX(KLON,KTRAC)

REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCEN(KLON,KLEV,KTRAC)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTENC(KLON,KLEV,KTRAC)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDMSO(KLON), PLDAY(KLON), PLISS(KLON), PSO2(KLON), PTDMS(KLON)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PODMS(KLON)


!*       0.5   LOCAL VARIABLES
!              ---------------

INTEGER(KIND=JPIM) :: JAER, JK, JL, JSS , JN, JNT, JNM
INTEGER(KIND=JPIM) :: IFLAG, INBAER, IHTST, ITEST, IWAVL
INTEGER(KIND=JPIM) :: JS

LOGICAL ::  LLDUST(KLON,12), LLPRINT, LLPDUSTS(KLON)
!LOGICAL :: LLDVOL(KLON)

REAL(KIND=JPRB) :: ZFAERO(KLON,YGFL%NACTAERO)     , ZAEROCLIS(KLON,KLEV,2) 
REAL(KIND=JPRB) :: ZAEROK(KLON,KLEV,YGFL%NACTAERO), ZTAEROK(KLON,KLEV,YGFL%NACTAERO)

REAL(KIND=JPRB) :: ZGLAT(KLON), ZGLON(KLON)
REAL(KIND=JPRB) :: ZHDD, ZHSS
REAL(KIND=JPRB) :: ZDETAH(KLON,KLEV), ZETA(KLON,KLEV) , ZETAH(KLON,0:KLEV)
REAL(KIND=JPRB) :: ZQSAT(KLON,KLEV) , ZRHCL(KLON,KLEV), ZTH(KLON,0:KLEV)

!-- various alternate sources can be tested
REAL(KIND=JPRB) :: ZFLX_SDUST(KLON,9,12), ZFLX_SSALT(KLON,9,3)
REAL(KIND=JPRB) :: ZLOCALTIM   , ZDIURN(KLON)
REAL(KIND=JPRB) :: ZSCC2(KLON) , ZDEP2(KLON) , ZLTS2(KLON), ZLTSMIN(KLON), ZLTSMAX(KLON)
REAL(KIND=JPRB) :: ZBCGF(KLON) , ZOMGF(KLON) , ZSOGF(KLON) 
REAL(KIND=JPRB) :: ZSO2L(KLON) , ZSO2H(KLON) , ZSO2HD(KLON)
REAL(KIND=JPRB) :: ZWNDDU(KLON), ZWNDSS(KLON), ZWND3(KLON) 
REAL(KIND=JPRB) :: ZDUEMPOT(KLON,KBINDD)
REAL(KIND=JPRB) :: ZBCSOURC, ZOMSOURC, ZSO2SOURC
REAL(KIND=JPRB) :: ZDEGRAD , ZFSWET , ZSWETN, ZSWETN2
REAL(KIND=JPRB) :: ZRWPWP , ZRWSAT , ZSO2MSS
REAL(KIND=JPRB) :: ZEPSISS, ZEPSIDD, ZEPSIRA, ZEPSSNO, ZEPSARE
!REAL(KIND=JPRB) :: ZHVO

!-- volcano-related variables
INTEGER(KIND=JPIM) :: INDLAT(KLON)
INTEGER(KIND=JPIM) :: IBASPL, ITOPPL, IGLGLO, IGVOLC, IGVOLE
INTEGER(KIND=JPIM) :: JVOLC, JVOLE
INTEGER(KIND=JPIM) :: IVDATES, IVDAY, IVSECND
INTEGER(KIND=JPIM) :: IYY, IMM, IDD, IMDATE 
INTEGER(KIND=JPIM) :: IY0, IM0, ID0, INC, IMON(12)

REAL(KIND=JPRB)    :: ZDIST(KLON)   , ZGRDLON(KLON) , ZGELAT(KLON), ZGDLAT(KLON), ZGDLON(KLON)
REAL(KIND=JPRB)    :: ZVOLCASH(KLON), ZVOLEASH(KLON)
REAL(KIND=JPRB)    :: ZVOLCSO2(KLON), ZVOLESO2(KLON)
REAL(KIND=JPRB)    :: ZAREA, ZCIRCLE, ZDEEPLUME, ZDLAT, ZDLON, ZEQUATOR, ZLATSQ, ZLONSQ
REAL(KIND=JPRB)    :: ZGELAA, ZGELAB, ZGELAV, ZGELOA, ZGELOB, ZGELOV, ZPIH, ZPI2, ZVOLUME
REAL(KIND=JPRB)    :: ZGRDLAT, ZGRDLAT2, ZGRDLON2, ZINCLAT, ZA, ZC, Z1GP

!-- map 
INTEGER(KIND=JPIM) :: IFF, ITYPDU
REAL(KIND=JPRB)    :: ZBNDA, ZBNDB, ZBNDC, ZBNDD, ZBNDE, ZBNDF, ZBNDG, ZBNDH, ZBNDI
REAL(KIND=JPRB)    :: ZBNDJ, ZBNDK, ZBNDL, ZBNDM
REAL(KIND=JPRB)    :: ZLAT, ZLON, ZLONE, ZLONGB, ZLONW
REAL(KIND=JPRB)    :: ZREFRAD, ZREFSPD, ZRADREF

!-- QnD oceanic DMS
REAL(KIND=JPRB)    :: ZCOS0, ZSIN0, ZRAD2DEG, Z_S_SO2, ZDMS2SO2
REAL(KIND=JPRB)    :: ZDMSMIN
REAL(KIND=JPRB)    :: ZDMSO(KLON), ZGEMU(KLON), ZLATK(KLON)

!-------------------------  Dust constants--------------
INTEGER(KIND=JPIM), PARAMETER :: ISIZE = 12
INTEGER(KIND=JPIM), PARAMETER :: INATS = 12
INTEGER(KIND=JPIM) , PARAMETER :: INSOIL = 152
INTEGER(KIND=JPIM) , PARAMETER :: INSOILMODE = 3
INTEGER(KIND=JPIM) , PARAMETER :: INBIN = 3
REAL(KIND=JPRB),PARAMETER :: ZZ0S=3.E-05_JPRB   ! en m
REAL(KIND=JPRB), PARAMETER :: ZCSTD = 3.4
REAL(KIND=JPRB), PARAMETER :: ZRVONKAR = 0.4
REAL(KIND=JPRB), PARAMETER :: ZSIGMAS = 3.0
!     Normalization constant
REAL(KIND=JPRB), PARAMETER :: ZRCV=12.62
REAL(KIND=JPRB), PARAMETER :: ZLAMBDA=12.0
REAL(KIND=JPRB) , DIMENSION(INBIN,2) :: ZTRSIZE
REAL(KIND=JPRB) , DIMENSION(3,12) :: ZMMD , ZPCENT , ZSIGMA
REAL(KIND=JPRB), DIMENSION(2,ISIZE)  ::  ZAEROSIZE
!----------------  Other dust variables
REAL(KIND=JPRB) :: ZSTOTAL , ZXK , ZXL , ZXM , ZXN, ZRWI, ZTOTV, ZRC, ZUTMIN
REAL(KIND=JPRB) :: ZCOEF
REAL(KIND=JPRB) :: ZRE, ZKK, ZDELDP, ZUTH, ZFDP1, ZFDP2, ZREPS
REAL(KIND=JPRB), DIMENSION(KLON,INSOIL,INATS) :: ZSREL
REAL(KIND=JPRB), DIMENSION(INSOIL) :: ZSS, ZDP_ARRAY
REAL(KIND=JPRB), DIMENSION(KLON) :: ZCLAY,ZSAND,ZRHO,ZFW,ZFEFF,ZUSTAR
REAL(KIND=JPRB), DIMENSION(KLON,ISIZE,INATS) :: ZRSFROWSUB
REAL(KIND=JPRB), DIMENSION(KLON,KBINDD,INATS) :: ZRSFROWT
REAL(KIND=JPRB), DIMENSION(KLON,INSOIL) :: ZUSTARTS, ZUSTART
REAL(KIND=JPRB), DIMENSION(ISIZE) :: ZFRAC
REAL(KIND=JPRB), DIMENSION(KLON,INATS) :: ZALPHAPROP, ZFSOIL, ZFTEX

!-- Injection height for biomass burning emissions
INTEGER(KIND=JPIM) :: ILINJ1, ILINJ2, IX(1)
REAL(KIND=JPRB)    :: ZDELP

#ifndef __PGI
INTRINSIC ERF
#else
REAL(KIND=JPRB) :: ERF
#endif

!! REAL(KIND=JPRB)    :: ZDMSSRC(KLON)

REAL(KIND=JPRB)    :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "updcal.intfb.h"
#include "fcttim.func.h"

#include "surf_inq.h"

#include "aer_ssalt.intfb.h"
#include "aer_ssalt_ms.intfb.h"
!#include "aer_sdust.intfb.h"
#include "aer_dmso.intfb.h"
#include "satur.intfb.h"
#include "aer_volce.intfb.h"
#include "aer_stratcl.intfb.h"

IF (LHOOK) CALL DR_HOOK('AER_SRC',0,ZHOOK_HANDLE)

!-----------------------------------------------------------------------
!  Constants for PNabat's scheme

data  ZTRSIZE/0.01 , 1.0 , 2.5 , 1.0 , 2.5 , 20.0 /

data  ZAEROSIZE/1.0E-08 , 2.0E-08 , 2.0E-08 , 4.0E-08 , 4.0E-08 ,   &
         & 8.0E-08 , 8.0E-08 , 1.6E-07 , 1.6E-07 , 3.2E-07 , 3.2E-07 ,  &
         & 6.4E-07 , 6.4E-07 , 1.28E-06 , 1.28E-06 , 2.56E-06 ,         &
         & 2.56E-06 , 5.12E-06 , 5.12E-06 , 10.24E-06 , 10.24E-06 ,      &
         & 20.48E-06 , 20.48E-06 , 40.96E-06/

 data ZREPS/1.0E-7/
!
data ZMMD/690.0 , 210.0 , 10.0 , 690.0 , 210.0 , 0.0 , 690.0 ,     &
         & 210.0 , 0.0 , 520.0 , 100.0 , 5.0 , 520.0 , 75.0 , 2.5 ,     &
         & 520.0 , 75.0 , 2.5 , 210.0 , 75.0 , 2.5 , 210.0 , 50.0 ,     &
         & 2.5 , 125.0 , 50.0 , 1.0 , 100.0 , 10.0 , 1.0 , 100.0 ,      &
         & 10.0 , 0.5 , 100.0 , 10.0 , 0.5/
!
data ZSIGMA/1.6 , 1.8 , 1.8 , 1.6 , 1.8 , 1.8 , 1.6 , 1.8 , 1.8 ,  &
         & 1.6 , 1.7 , 1.8 , 1.6 , 1.7 , 1.8 , 1.6 , 1.7 , 1.8 , 1.7 ,  &
         & 1.7 , 1.8 , 1.7 , 1.7 , 1.8 , 1.7 , 1.7 , 1.8 , 1.8 , 1.8 ,  &
         & 1.8 , 1.8 , 1.8 , 1.8 , 1.8 , 1.8 , 1.8/
!
data ZPCENT/1.0 , 0.00 , 0.00 , 0.90 , 0.10 , 0.00 , 0.80 , 0.20 ,&
         & 0.00 , 0.50 , 0.35 , 0.15 , 0.45 , 0.40 , 0.15 , 0.35 ,      &
         & 0.50 , 0.15 , 0.30 , 0.50 , 0.20 , 0.30 , 0.50 , 0.20 ,      &
         & 0.20 , 0.50 , 0.30 , 0.65 , 0.00 , 0.35 , 0.60 , 0.00 ,      &
         & 0.40 , 0.50 , 0.00 , 0.50/

!-----------------------------------------------------------------------
ASSOCIATE(LAERODIU=>YGFL%LAERODIU, LFIRE=>YGFL%LFIRE, LINJ=>YGFL%LINJ, &
 & NACTAERO=>YGFL%NACTAERO, NAERO=>YGFL%NAERO, &
 & NDGLG=>YRDIM%NDGLG, &
 & LAERCLIST=>YREAERATM%LAERCLIST, LAERELVS=>YREAERATM%LAERELVS, &
 & LAERVOL=>YREAERATM%LAERVOL, &
 & NDUSRCP=>YREAERMAP%NDUSRCP, RDDUAER=>YREAERMAP%RDDUAER, &
 & RDUSRCP=>YREAERMAP%RDUSRCP, &
 & RRHO_DD=>YREAERSNK%RRHO_DD, &
 & LOCNDMS=>YREAERSRC%LOCNDMS, NAERWND=>YREAERSRC%NAERWND, &
 & NDDUST=>YREAERSRC%NDDUST, NDMSO=>YREAERSRC%NDMSO, NSSALT=>YREAERSRC%NSSALT, &
 & NTYPAER=>YREAERSRC%NTYPAER, RAERDUB=>YREAERSRC%RAERDUB, &
 & RBCPHIL=>YREAERSRC%RBCPHIL, RBCPHOB=>YREAERSRC%RBCPHOB, &
 & RCODECA=>YREAERSRC%RCODECA, RCOVSRA=>YREAERSRC%RCOVSRA, &
 & RDDUSRC=>YREAERSRC%RDDUSRC, RDMSMIN=>YREAERSRC%RDMSMIN, &
 & RFCTSS=>YREAERSRC%RFCTSS, ROMPHIL=>YREAERSRC%ROMPHIL, &
 & ROMPHOB=>YREAERSRC%ROMPHOB, RSIDECA=>YREAERSRC%RSIDECA, &
 & RSIVSRA=>YREAERSRC%RSIVSRA, &
 & NAERVOLC=>YREAERVOL%NAERVOLC, NAERVOLE=>YREAERVOL%NAERVOLE, &
 & NVOLDATS=>YREAERVOL%NVOLDATS, NVOLERUP=>YREAERVOL%NVOLERUP, &
 & RAERVOLC=>YREAERVOL%RAERVOLC, RAERVOLE=>YREAERVOL%RAERVOLE, &
 & LE4ALB=>YREPHY%LE4ALB, LVDFTRAC=>YREPHY%LVDFTRAC, YSURF=>YREPHY%YSURF, &
 & NLOENG=>YRGEM%NLOENG, &
 & NGLOBALAT=>YRMP%NGLOBALAT, &
 & NSTASS=>YRRIP%NSTASS, RHGMT=>YRRIP%RHGMT, RSTATI=>YRRIP%RSTATI)

! N.B.: In ECMWF model conventions, flux going upward from the surface 
! are negative
! All surface fluxes PCFLUX in kg m-2 s-1

!-----------------------------------------------------------------------

! N.B.: Security parameters
ZEPSISS=1.E-09_JPRB
ZEPSIDD=1.E-12_JPRB
ZEPSIRA=1.E-06_JPRB
ZEPSISS=0.E+00_JPRB
ZEPSIDD=0.E+00_JPRB
ZEPSIRA=0.E+00_JPRB
ZEPSSNO=1.E-03_JPRB
ZEPSARE=1.E-03_JPRB

Z_S_SO2=0.5_JPRB
ZSO2MSS=64.058E-03_JPRB
ZDMS2SO2=1.0_JPRB
ZDMSMIN = 5.E-11_JPRB
ZRAD2DEG= 180._JPRB/RPI

LLPRINT=.FALSE.
!DO JL=1,NSTPDBG
!  IF (KSTEP == KSTART .OR. KSTEP == KSTPDBG(JL)) THEN
!    LLPRINT=.TRUE.
!  ENDIF
!ENDDO
LLPRINT=.FALSE.

IF (LLPRINT) WRITE(NULOUT,9001)
9001 format(1x,'just entering AER_SRC')
!-----------------------------------------------------------------------

!*       0.1   TIME AND DATE OF THE MODEL
!              --------------------------
 
IY0=NCCAA(NINDAT)
IM0=NMM(NINDAT)
ID0=NDD(NINDAT)
INC=(NSSSSS + NINT(RSTATI)/NINT(RDAY))
CALL UPDCAL (ID0, IM0, IY0, INC,  IDD, IMM, IYY, IMON, -1)
IMDATE=IYY*10000+IMM*100+IDD

!*       0.2   A LENGTH OF DAY INDEX
!              ---------------------

DO JL=KIDIA,KFDIA
  IGLGLO=NGLOBALAT(KSTGLO+JL-1)
  ZGEMU(JL)=YRCSGLEG%RMU(IGLGLO)                      ! sine of latitude
  ZLAT=ASIN(YRCSGLEG%RMU(IGLGLO))*ZRAD2DEG
  ZLATK(JL)=ZLAT
  ZCOS0=1._JPRB
  ZSIN0=0._JPRB
  PLDAY(JL)=MAX( RSIDECA*ZGEMU(JL)&
   & -RCODECA*RCOVSRA*SQRT(1.0_JPRB-ZGEMU(JL)**2)* ZCOS0 &
   & +RCODECA*RSIVSRA*SQRT(1.0_JPRB-ZGEMU(JL)**2)* ZSIN0 &
   & ,0.0_JPRB)
  PDMSO(JL)=0._JPRB
  PLISS(JL)=0._JPRB
  PSO2(JL) =0._JPRB
  PTDMS(JL)=0._JPRB         
  PODMS(JL)=0._JPRB
!  IF (NSTEP < 1 .AND. (JL == KIDIA .OR. JL == KFDIA)) THEN
!    WRITE(NULOUT,9005) NSTEP,ZLAT,RSIDECA,RCODECA,RCOVSRA,RSIVSRA,ZGEMU(KIDIA),ZGEMU(KFDIA),PLDAY(KIDIA),PLDAY(KFDIA)
!9005 format(1x,'param.declination: ',I3,F8.3,4E13.6,' ZGEMU= ',2E13.5,1X,2E13.5)
!  ENDIF
ENDDO

!-----------------------------------------------------------------------

!*       0.5   CONSTANTS AND ACCESS TO DATA
!              ----------------------------

CALL SURF_INQ(YSURF,PRWPWP=ZRWPWP)
CALL SURF_INQ(YSURF,PRWSAT=ZRWSAT)

IHTST=20

! WRITE(UNIT=NULERR,FMT='(1X,''aer_src_1'',18I3)') (KAERO(JAER),JAER=1,NACTAERO),NACTAERO, KBINSS, KBINDD


DO JAER=1,NACTAERO
  DO JL=KIDIA,KFDIA
    PCFLX(JL,KAERO(JAER))=0._JPRB
  ENDDO
ENDDO

ZETAH(KIDIA:KFDIA,0)=0._JPRB
DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    ZETA(JL,JK) =PAP(JL,JK) /PAPH(JL,KLEV)
    ZETAH(JL,JK)=PAPH(JL,JK)/PAPH(JL,KLEV)
  ENDDO
ENDDO

ITEST=0
ZDEGRAD= 180._JPRB/RPI
ZDLAT  = 180._JPRB / NDGLG      ! distance in degrees between latitude lines
ZGRDLAT= RPI / NDGLG                          ! distance in radians between latitude lines
ZGRDLAT2=ZGRDLAT*0.55_JPRB

DO JL=KIDIA,KFDIA
  IGLGLO=NGLOBALAT(KSTGLO+JL-1)
  INDLAT(JL)=IGLGLO
  Z1GP=1.0_JPRB/REAL(NLOENG(IGLGLO),JPRB)
  ZDLON=Z1GP*2.0_JPRB*RPI      ! distance in radians between longitude points on a given latitude line
  ZGRDLON(JL)=ZDLON
  ZLAT=ASIN(YRCSGLEG%RMU(IGLGLO))             ! latitude in radians
  ZA=COS(ZLAT)*SIN(ZDLON/2.0_JPRB)
  ZC=2.0_JPRB * ASIN( MIN(1.0_JPRB,ZA) )
  ZDIST(JL)=RA * ZC /1000.0_JPRB      ! distance in km between longitude points on a given latitude line

  ZGLON(JL)=PGELAM(JL)*ZDEGRAD
  ZGLAT(JL)=ZLAT*ZDEGRAD
  ZGDLAT(JL)=ZDLAT
  ZGDLON(JL)=360._JPRB*Z1GP 

  ZLOCALTIM =RHGMT + ZGLON(JL)/360._JPRB*RDAY
  ZDIURN(JL)=COS( ((ZLOCALTIM-54000._JPRB)/RDAY) * 2._JPRB*RPI)+1._JPRB
!  IF (LLPRINT) WRITE(UNIT=NULOUT,FMT=9000) JL,ZDEGRAD,ZGEMU(JL),ZGLAT(JL),PGELAM(JL),ZGLON(JL)
9000 FORMAT(1X,'aer_src Geo0',I4,5E12.5)
ENDDO
IF (.NOT.LAERODIU) THEN
  ZDIURN(KIDIA:KFDIA)=1.0_JPRB
ENDIF

!IF (KSTEP == KSTART .AND. LLPRINT) THEN
!  WRITE(NULOUT,FMT='(" ZGLAT =",20F6.1)') (ZGLAT(JL),JL=KIDIA,KFDIA)
!  WRITE(NULOUT,FMT='(" ZGLON =",20F6.1)') (ZGLON(JL),JL=KIDIA,KFDIA)
!  WRITE(NULOUT,FMT='(" ZGDLAT=",20F6.1)') (ZGDLAT(JL),JL=KIDIA,KFDIA)
!  WRITE(NULOUT,FMT='(" ZGDLON=",20F6.1)') (ZGDLON(JL),JL=KIDIA,KFDIA)
!  WRITE(NULOUT,FMT='(" ZDIURN=",20F6.1)') (ZDIURN(JL),JL=KIDIA,KFDIA)
!ENDIF




!*       0.6   EMPIRICAL EFFICIENCY FACTORS FOR SOURCES
!              ----------------------------------------

PAERMAP(KIDIA:KFDIA,1:5) = 0._JPRB
DO JL=KIDIA,KFDIA
  ZLAT=ZGLAT(JL)
  ZLON=ZGLON(JL) 
  zbnda= 30._JPRB+(36._JPRB -zlat)*14._JPRB/24._JPRB
  zbndb= 30._JPRB+(36._JPRB -zlat)*40._JPRB/16._JPRB
  zbndc= 38._JPRB+(zlon-124._JPRB)*12._JPRB/29._JPRB
  zbndd= 32._JPRB-(zlon-243._JPRB)* 6._JPRB/21._JPRB

!-- Eastern border Canada/USA
  zbnde= 49._JPRB
  if (zlon > 268._JPRB .and. zlon < 277._JPRB) then
    zbnde= 49._JPRB-(zlon-268._JPRB)*7._JPRB/9._JPRB
  elseif (zlon >= 277._JPRB .and. zlon < 285._JPRB) then
    zbnde= 42._JPRB+(zlon-277._JPRB)*2._JPRB/8._JPRB
  elseif (zlon >= 285._JPRB .and. zlon < 310._JPRB) then
    zbnde= 44._JPRB+(zlon-285._JPRB)*3._JPRB/25._JPRB
  endif

!-- limits Britain
  zlongb=-9999._JPRB
  if (zlon > 354._JPRB .and. zlon < 360._JPRB) then
    zlongb=zlon
  elseif (zlon >= 0._JPRB .and. zlon < 3._JPRB) then
    zlongb=zlon+360._JPRB
  endif
  zbndf= 47._JPRB+(zlongb-349._JPRB)*4.5_JPRB/14._JPRB

!-- limits Ireland
  zbndg= 61._JPRB-(zlon-349._JPRB)*7._JPRB/6._JPRB
  zbndh= 45._JPRB+(zlon-349._JPRB)*9._JPRB/6._JPRB

!-- Western border Brazil
  if (zlat <= 4._JPRB .and. zlat > 2._JPRB) then
    zbndi= 296._JPRB
  elseif (zlat <= 2._JPRB .and. zlat > -4._JPRB) then
    zbndi= 290._JPRB
  elseif (zlat <= -4._JPRB .and. zlat > -7._JPRB) then
    zbndi= 290._JPRB-(-4._JPRB-zlat)*4._JPRB/3._JPRB
  elseif (zlat <= -7._JPRB .and. zlat > -11._JPRB) then
    zbndi= 286._JPRB+(-7._JPRB-zlat)*4._JPRB/4._JPRB
  endif

  if (zlat <= -11._JPRB .and. zlat > -18._JPRB) then
    zbndj= 294._JPRB+(-11._JPRB-zlat)*8._JPRB/7._JPRB
  elseif (zlat <= -18._JPRB .and. zlat > -27._JPRB) then
    zbndj= 302._JPRB+(-18._JPRB-zlat)*4._JPRB/9._JPRB
  elseif (zlat <= -27._JPRB .and. zlat > -30._JPRB) then
    zbndj= 306._JPRB-(-27._JPRB-zlat)*3._JPRB/3._JPRB
  elseif (zlat <= -30._JPRB .and. zlat >= -34._JPRB) then
    zbndj= 303._JPRB+(-30._JPRB-zlat)*4._JPRB/4._JPRB
  endif

!-- Northern border India
  if (zlon > 70._JPRB .and. zlon <= 90._JPRB) then
    zbndk= 35._JPRB-(zlon-70._JPRB)*0.5_JPRB
  endif

!-- South border of Asian deserts
  if (zlon > 90._JPRB .and. zlon <= 135._JPRB) then
    zbndl= 25._JPRB+(zlon-90._JPRB)*15._JPRB/45._JPRB
  endif

!-- North limit of the Argentinian pampas
  if (zlon > 285._JPRB .and. zlon <= 297._JPRB) then
    zbndm= -42._JPRB+(zlon-285._JPRB)*6._JPRB/12._JPRB 
  endif

  iff=0
  ITYPDU=0
 
!-- North America
!  ITYPDU=1
!----- Canada
  if ( zlat >= zbnde .and. &
    &      (zlon > 190._JPRB .and. zlon < 330._JPRB) ) then
    iff=1
!----- USA
  elseif ( (zlat >= zbndd .and. zlat < zbnde ) &
    & .and. (zlon > 190._JPRB .and. zlon < 330._JPRB) ) then
    iff=3
  endif
!-- Alaska
  if ( (zlat < 72._JPRB .and. zlat > 52._JPRB) &
    & .and. (zlon > 190._JPRB .and. zlon <= 219._JPRB) ) then
    iff=2
  endif

!-- Central America
  if (zlat < zbndd .and.   &
    &     (zlon > 190._JPRB .and. zlon < 330._JPRB) ) then
    iff=4
  endif

!-- South America
  if ( zlat < 12._JPRB .and.    &
    &      (zlon > 190._JPRB .and. zlon < 330._JPRB) ) then
    iff=5
  endif
!-- Brazil
  if ( (zlat <= 4._JPRB .and. zlat > 2._JPRB)  &
    &      .and. (zlon >= 296._JPRB .and. zlon <= 300._JPRB) ) then
    iff=6 
  endif
  if ( (zlat <= 2._JPRB .and. zlat > -11._JPRB)   &
    &     .and. (zlon >= zbndi .and. zlon < 330._JPRB) ) then
    iff=6
  endif
  if ( (zlat <= -11._JPRB .and. zlat >= -34._JPRB)  &
    &     .and. (zlon >= zbndj .and. zlon < 330._JPRB) ) then
    iff=6
  endif

!-- Western Europe
  if ( zlat > 36._JPRB .and. ( zlon >= 330._JPRB .or. zlon <= 30._JPRB) ) then
    iff=10
  endif

!----- Iceland
  if ( (zlat < 67._JPRB .and. zlat > 63._JPRB)   &
    &      .and. ( zlon > 335._JPRB .and. zlon < 353._JPRB) ) then
    iff=7
  endif
!----- Britain  
  if ( (zlat < 63._JPRB .and. zlat > zbndf)  &
    &      .and. ( zlon > 354._JPRB .or. zlon < 3._JPRB) ) then
    iff=9
  endif
!----- Ireland
  if ( (zlat < zbndg .and. zlat > zbndh) &
    &      .and. ( zlon > 349._JPRB .and. zlon < 355._JPRB) ) then
    iff=8
  endif
  ITYPDU=1
  if ( (iff >= 1 .and. iff <= 10) .or. iff == 16) then
    NDUSRCP(iff)=ITYPDU
  endif        

! ITYPDU=2 
!-- Russia to Urals
  if ( zlon > 30._JPRB .and. zlon <= 70._JPRB ) then
    if ( zlat > 51._JPRB ) then
      iff=11
    elseif ( zlat > 36._JPRB ) then
      iff=12
    endif
  endif
  ITYPDU=2
  if ( iff >= 11 .and. iff <= 12 ) then
    NDUSRCP(iff)=ITYPDU
  endif        

! ITYPDU=3 
!-- Northern Sahara
!  if ( ( zlat <= 36._JPRB .and. zlat >= 21._JPRB) &
!    & .and. ( zlon >= 330._JPRB .or. zlon <= zbnda) ) then
!    iff=13
!-- Northern Sahara (West)
  if ( ( zlat <= 36._JPRB .and. zlat >= 21._JPRB) &
    & .and. ( zlon >= 330._JPRB .or. zlon < 2._JPRB) ) then
    iff=36
!-- Northern Sahara (East)
  elseif ( ( zlat <= 36._JPRB .and. zlat >= 21._JPRB) &
    & .and. ( zlon >= 2._JPRB .or. zlon <= zbnda) ) then
    iff=37
!-- Southern Sahara (West)
  elseif ( ( zlat < 21._JPRB .and. zlat >= 12._JPRB) &
    & .and. ( zlon >= 330._JPRB .or. zlon < 8._JPRB) ) then
    iff=34
!-- Southern Sahara (East)
  elseif ( ( zlat < 21._JPRB .and. zlat >= 12._JPRB) &
    & .and. ( zlon >= 8._JPRB .and. zlon <= zbnda) ) then
    iff=35
!-- Central Africa
  elseif ( ( zlat < 12._JPRB .and. zlat >= -12._JPRB) &
    &      .and. ( zlon >= 330._JPRB .or. zlon <= 60._JPRB) ) then
    iff=14
!-- Southern Africa
  elseif ( zlat < -12._JPRB .and. zlat >= -60._JPRB &
    &      .and. ( zlon >= 330._JPRB .or. zlon <= 60._JPRB) ) then
    iff=15
  endif
  ITYPDU=3
  if ( (iff >= 13 .and. iff <= 15) .or. (iff >= 34 .and. iff <= 37) ) then
    NDUSRCP(iff)=ITYPDU
  endif        

!  ITYPDU=4
!-- Australasia
  if (zlon > 70._JPRB .and. zlon <= 190._JPRB) then
    iff=26

!-- Siberia
    if (zlat <= 90._JPRB .and. zlat > 51._JPRB) then
      iff=16

!-- South Australasia
!---- Tropical Pacific Islands
    elseif ( zlat > -10.5_JPRB) then
      iff=27
!---- Australia
    elseif ( zlat <= -10.5_JPRB .and. zlat >= -60._JPRB) then
      iff=28
    endif
  endif
  ITYPDU=4
  if ( iff >= 26 .and. iff <= 28 ) then
    NDUSRCP(iff)=ITYPDU
  endif    

! ITYPDU=5
!-- Asian deserts
  if ((zlon > 90._JPRB .and. zlon <= 135._JPRB) &
    & .and. (zlat <= 51._JPRB .and. zlat > zbndl)) then
      iff=17
  endif

!-- Saudi Arabia
  if ((zlat <= 36._JPRB .and. zlat >= 12._JPRB) &
    & .and.( zlon > zbnda .and. zlon < zbndb) ) then
    iff=18
  endif
!-- Irak, Iran, Pakistan
  if ((zlat <= 36._JPRB   .and. zlat >= 20._JPRB) &
    & .and.( zlon > zbndb .and. zlon < 70._JPRB) ) then
    iff=19
  endif

!-- Central Asia and India
  if ( zlon > 70._JPRB .and. zlon <= 90._JPRB) then
!----- Central Asia: Taklamakan
    if (zlat <= 43._JPRB .and. zlat >= zbndk) then
      iff=20
!----- India
    elseif (zlat <= zbndk .and. zlat > 7._JPRB) then
      iff=21
    endif
  endif
!-- other Gobi(s) in South Mongolia and Central China
  if ( zlat <= 49._JPRB .and. zlat > 35._JPRB) then
    if (zlon > 90._JPRB .and. zlon <= 110._JPRB)  then
      iff=22
    elseif (zlon > 110._JPRB .and. zlon <= 125._JPRB) then
      iff=23
    endif
  endif

!-- South China  
  if ( (zlon > 90._JPRB .and. zlon <= 135._JPRB) .and. &
    & (zlat <= zbndl .and. zlat > 7._JPRB) ) then
      iff=24
  endif
  ITYPDU=5
  if ( iff >= 17 .and. iff <= 24 ) then
    NDUSRCP(iff)=ITYPDU
  endif    


! ITYPDU=7
!-- Japan and S.Korea
  if ( (zlon > 124._JPRB .and. zlon < 153._JPRB) &
    & .and. (zlat > 24._JPRB .and. zlat < zbndc) ) then
    iff=25
  endif

!-- Greenland
  if (zlat > 50._JPRB) then
    zinclat=(90._JPRB-zlat)/40._JPRB*45._JPRB
    zlonw=270._JPRB +zinclat
    zlone=360._JPRB -zinclat
    if ( zlon > zlonw .and. zlon <  zlone ) then
      iff=29
    endif
  endif

!-- Antarctica
  if (zlat < -60._JPRB) then
    iff=30
  endif
  ITYPDU=7
  if ( (iff >= 29 .and. iff <= 30) .or. iff == 25 ) then
    NDUSRCP(iff)=ITYPDU
  endif

!-- awaiting a proper recoding, new areas are set between iff=31 and 35
! ITYPDU=6 
  if ( zlon > 285._JPRB .and. zlon < 295._JPRB) then
!- Atacama desert and Salar de Uyuni
    if ( zlat < -16._JPRB  .and. zlat > -28._JPRB) then
      iff=31
    endif
!- Salar de Pipanaco and other small ones
    if ( zlat <= -28._JPRB .and. zlat > zbndm) then
      iff=32
    endif
  endif
!- Argentinian pampas
  if ( (zlon > 285._JPRB .and. zlon < 297._JPRB) &
    & .and. zlat <= zbndm ) then
    iff=33
  endif
  ITYPDU=6
  if ( iff >= 31 .and. iff <= 33 ) then
    NDUSRCP(iff)=ITYPDU
  endif
       
  IF (IFF /= 0) THEN
    PAERMAP(JL,1)=iff*PLSM(JL)                                   ! area index
    PAERMAP(JL,3)=RDUSRCP(NDUSRCP(iff),1)                        ! reference speed
    PAERMAP(JL,4)=RDUSRCP(NDUSRCP(iff),2)                        ! reference particule radius
    DO JAER=1,KBINDD
      ZDUEMPOT(JL,JAER)=RDDUAER(iff)*RDDUSRC(iff,JAER)*PLSM(JL)  ! dust emission potential factor (including land-sea mask)
    ENDDO
    PAERMAP(JL,2)=ZDUEMPOT(JL,1)                                 ! for diagnostics only
  ELSE
    WRITE(NULOUT,FMT='(''aer_src: Unassigned grid for Lat,Lon='',2F8.2)') ZLAT,ZLON
    PAERMAP(JL,:)=0._JPRB
  ENDIF
ENDDO
!  print 9012, ZGLAT(KIDIA),((PAERMAP(JL,JA),JA=1,4),JL=KIDIA,KFDIA,10)
9012    format(F5.0,40F5.0)


 
! WRITE(UNIT=NULERR,FMT=9003) NACTAERO,(KAERO(JAER),JAER=1,NACTAERO)
9003 FORMAT(1X,'aer_src_2 ',15I6)

ZFAERO (KIDIA:KFDIA,         1:NACTAERO) = 0.0_JPRB
ZAEROK (KIDIA:KFDIA, 1:KLEV, 1:NACTAERO) = PCEN (KIDIA:KFDIA, 1:KLEV, KAERO(1):KAERO(NACTAERO)) 
ZTAEROK(KIDIA:KFDIA, 1:KLEV, 1:NACTAERO) = PTENC(KIDIA:KFDIA, 1:KLEV, KAERO(1):KAERO(NACTAERO))

INBAER=0

! WRITE(NULERR,FMT='(1X,''aer_src_3'')')
!-----------------------------------------------------------------------

!*       0.3   SURFACE WIND VARIABLE RELEVANT FOR SS AND DU EMISSIONS
!              ------------------------------------------------------

IF (NAERWND == 0) THEN
!-- no gust accounted for
  ZWNDDU(KIDIA:KFDIA) = PWIND(KIDIA:KFDIA)
  ZWNDSS(KIDIA:KFDIA) = PWIND(KIDIA:KFDIA)
ELSEIF (NAERWND == 1) THEN
!-- gust only for SS, 10-m wind for DU
  ZWNDDU(KIDIA:KFDIA) = PWIND(KIDIA:KFDIA)
  ZWNDSS(KIDIA:KFDIA) = PAERGUST(KIDIA:KFDIA)
ELSEIF (NAERWND == 2) THEN
!-- gust only for DU, 10-m wind for SS
  ZWNDDU(KIDIA:KFDIA) = PAERGUST(KIDIA:KFDIA)
  ZWNDSS(KIDIA:KFDIA) = PWIND(KIDIA:KFDIA)
ELSEIF (NAERWND == 3) THEN
!-- gust for both SS and DU
  ZWNDDU(KIDIA:KFDIA) = PAERGUST(KIDIA:KFDIA)
  ZWNDSS(KIDIA:KFDIA) = PAERGUST(KIDIA:KFDIA)
ENDIF

!-----------------------------------------------------------------------

!*       1.0   SEA SALT
!              --------

!- Simplistic lifting from surface based on 10-m wind and land-sea mask
ZHSS=MAX(1.0_JPRB,8434._JPRB/1000._JPRB)

IF (NTYPAER(1) /= 0) THEN

!- ECMWF sea salt fluxes come in either 3- or 10-size bins
! 0.03 - 0.50 - 5.0 - 20.
! 0.03 - 0.06 - 0.12 - 0.24 - 0.48 - 0.96 - 1.92 - 3.84 - 7.68 - 15.36 - 30.72

! ZFLX_SSALT is positive in kg m-2 s-1 out of AER_SSALT, 
! but ECMWF conventions have PCFLX as a negative upward flux

  ZFLX_SSALT(KIDIA:KFDIA,1:9,1:3)=0.0_JPRB

  CALL AER_SSALT (KIDIA, KFDIA, KLON, KBINSS, &
    & PCI, PLSM, ZWNDSS, ZFLX_SSALT(:,:,1) &
    &)

  CALL AER_SSALT_MS (KIDIA, KFDIA, KLON, &
    & PCI, PLSM, ZWNDSS, ZFLX_SSALT(:,:,2) &
    &)

!  WRITE(NULERR,FMT='(1X,''aer_src_4'')')

  DO JAER=1,KBINSS
    INBAER=INBAER+1
    DO JSS=1,3
      DO JL=KIDIA,KFDIA
        ZFLX_SSALT(JL,JAER,JSS)=RFCTSS * MAX(ZFLX_SSALT(JL,JAER,JSS), ZEPSISS)
      ENDDO
    ENDDO
    DO JL=KIDIA,KFDIA
      PCFLX(JL,KAERO(INBAER))=-ZFLX_SSALT(JL,JAER,NSSALT)*1.E+00_JPRB
    ENDDO
!    IF (LLPRINT .AND. PLSM(KIDIA) < 0.5) THEN
!      WRITE(UNIT=NULOUT,FMT='(1x,''src SS'',I1,E10.3,(20E10.3))') INBAER,(PCFLX(JL,KAERO(INBAER)),JL=KIDIA,KFDIA,10)
!    ENDIF

!-- if no vertical diffusion, distribute the flux in layers with scale height
!-- between half-levels IHTST-1 and KLEV
    IF (.NOT.LVDFTRAC) THEN
      DO JK=IHTST,KLEV
        DO JL=KIDIA,KFDIA
          ZDETAH(JL,JK) = ZETAH(JL,JK)**ZHSS - ZETAH(JL,JK-1)**ZHSS
          PTENC(JL,JK,KAERO(INBAER)) = PTENC(JL,JK,KAERO(INBAER))+ZFLX_SSALT(JL,JAER,NSSALT)*ZDETAH(JL,JK)
        ENDDO
      ENDDO
    ENDIF
  ENDDO

!  WRITE(NULERR,FMT='(1X,''aer_src_5'')')

ENDIF

!-----------------------------------------------------------------------

!*       2.0   DESERT DUST
!              -----------

!- Simplistic lifting from surface based on 10-m wind and surface albedo
ZHDD=MAX(1.0_JPRB,8434._JPRB/1000._JPRB)

PAERLIF(KIDIA:KFDIA,1:9)=0._JPRB
PAERFLX(KIDIA:KFDIA,1:12,1:9)=0._JPRB
ZFLX_SDUST(KIDIA:KFDIA,1:9,1:12)=0._JPRB

IF (NTYPAER(2) /= 0) THEN
 !-----------------------------------------------

 IF (NDDUST == 2 ) THEN ! case P. Nabat formulation

  ! Calculation of ZDP_ARRAY
  ZDP_ARRAY(1)=0.0001_JPRB  !cm
  DO JS=2,INSOIL
   ZDP_ARRAY(JS) = ZDP_ARRAY(JS-1)*EXP(0.0460517018598807_JPRB)
  ENDDO


 ! Emission distribution (Kok, 2011)
        ZTOTV = 0.0_JPRB
        DO JN=1,ISIZE
          ZRWI = (ZAEROSIZE(1,JN)+ZAEROSIZE(2,JN))/2.0_JPRB*1.E6_JPRB
          ZFRAC(JN) = ZRWI/ZRCV*(1+ERF(log(ZRWI/ZCSTD)/sqrt(2.0_JPRB)/log(ZSIGMAS)))*exp(-(ZRWI/ZLAMBDA)**3.0_JPRB)
  !see Kok (2011)
          ZTOTV = ZTOTV + ZFRAC(JN)
        ENDDO
        DO JN=1,ISIZE
          ZFRAC(JN) = ZFRAC(JN)/ZTOTV
          IF ( ZFRAC(JN) < 1.E-9_JPRB ) ZFRAC(JN) = 0.0_JPRB
        ENDDO

  !-- surface source of dust is assumed if fraction of bare soil is > 0.1 and/or UVis albedo > 0.11
  !    10m wind > threshold = f(soil wetness, particle radius)
  !    no snow, and below the wilting point (0.171)
    DO JL=KIDIA,KFDIA
      LLDUST(JL,:)=.TRUE.
      ZFLX_SDUST(JL,1:JAER,1:12)=0._JPRB

      ZSAND(JL)=PAERDEP(JL)
      ZCLAY(JL)=PAERSCC(JL)
      ZRHO(JL)    = PRHO(JL,KLEV)   

     !-------------------------------------------------------------------
     ! ---  MB95 - Modifications by P.Nabat (10/2013)

    IF (PLSM(JL) >= 0.99_JPRB .AND. PSNS(JL) == 0.0_JPRB .AND. PFRTI(JL,8) >= 0.70_JPRB &
                & .AND. PWS1(JL) <= 2._JPRB * ZRWPWP ) THEN

      ! ZFEFF = correction factor for the effect of surface roughness
      ZFEFF(JL)=1-(LOG(MIN(0.5E-4_JPRB,PZ0M(JL))/ZZ0S)/LOG(0.35_JPRB*(0.1_JPRB/ZZ0S)**0.8_JPRB))
    
      ! ZFW = factor for the effect of soil moisture
      ZSWETN = MIN(1._JPRB, MAX(0.001_JPRB, (PWS1(JL)-ZRWPWP)/(ZRWSAT-ZRWPWP) ))
      ZSWETN2 = 0.0015_JPRB*ZCLAY(JL)**2.0_JPRB+0.17_JPRB*ZCLAY(JL)
      IF (ZSWETN <= ZSWETN2) THEN
         ZFW(JL)=1
      ELSE
         ZFW(JL)=(1.0_JPRB+1.21_JPRB*(ZSWETN-ZSWETN2)**0.68_JPRB)**0.5_JPRB   ! Fecan et al., 1999
      ENDIF

      ! ZUSTARTS = ideal minimum threshold friction velocity
      DO JS = 1,INSOIL
         ZRE = 1331.647_JPRB*ZDP_ARRAY(JS)**1.561228_JPRB+0.38194_JPRB
         ZKK = SQRT(2.0_JPRB*RG*RRHO_DD(1)*100.0_JPRB*ZDP_ARRAY(JS)/ZRHO(JL)*(1.0_JPRB+0.006_JPRB/(RRHO_DD(1)* &
         & RG*(2.0_JPRB*100.0_JPRB*ZDP_ARRAY(JS))**2.5_JPRB)))
         IF (ZRE > 10.0_JPRB) THEN
             ZUSTARTS(JL,JS)=0.129_JPRB*ZKK*(1-0.0858_JPRB*exp(-0.0617_JPRB*(ZRE-10.0_JPRB)))
         ELSE
             ZUSTARTS(JL,JS)=0.129_JPRB*ZKK/(1.928_JPRB*(ZRE**0.092_JPRB)-1.0_JPRB)**0.5_JPRB
         ENDIF
         ZUSTART(JL,JS) = ZUSTARTS(JL,JS)/ZFEFF(JL)*ZFW(JL)
      ENDDO

      ! Determination of zsrel
      ZSREL(:,:,:) = 0.
        DO JNT = 1 , INATS
            ZSS(:) =0.0_JPRB
            ZSTOTAL = 0.0_JPRB
            IF ( ZSAND(JL) > 0.0_JPRB )  THEN
              DO JS = 1 , INSOIL          !soil size segregatoin no
                DO JNM = 1 , INSOILMODE       !soil mode = 3
                  IF ((ZPCENT(JNM,JNT) > ZREPS) .AND. (ZSIGMA(JNM,JNT)/=0.0_JPRB)) THEN
                  ZXK = ZPCENT(JNM,JNT)/(sqrt(2.0_JPRB*RPI)*LOG(ZSIGMA(JNM,JNT)))
                    ZXL = ((LOG(ZDP_ARRAY(JS))-LOG(ZMMD(JNM,JNT)*1.E-4_JPRB))**2.0_JPRB)/ &
                    & (2.0_JPRB*(LOG(ZSIGMA(JNM,JNT)))**2.0_JPRB)
                    ZXM = ZXK*EXP(-ZXL)
                  ELSE
                    ZXM = 0.0_JPRB
                  ENDIF
                  ZXN = RRHO_DD(1)*(2.0_JPRB/3.0_JPRB)*(ZDP_ARRAY(JS)/2.0_JPRB)
                  ZDELDP = 0.0460517018598807_JPRB        !zdp_array(2)-zdp_array(1) zss(nsoil)
                  ZSS(JS) = ZSS(JS) + (ZXM*ZDELDP/ZXN)
                ENDDO
                ZSTOTAL = ZSTOTAL + ZSS(JS)
              ENDDO
              DO JS = 1 , INSOIL
                 IF (ZSTOTAL > 0.0_JPRB) THEN
                    ZSREL(JL,JS,JNT) = ZSS(JS)/ZSTOTAL
                 ENDIF
              ENDDO
          ENDIF
        ENDDO                    ! soil types
    

        ! Saltation flux (Marticorena and Bergametti, 1995)
        ZFSOIL(JL,:) = 0.0_JPRB
        ZCOEF = 0.50_JPRB
        DO JNT=1,INATS
          IF (ZCLAY(JL) <= 20.0_JPRB) THEN
                 ZALPHAPROP(JL,JNT) = ZCOEF*1.0E-6_JPRB*10.0_JPRB**(0.134_JPRB*ZCLAY(JL)-6.0_JPRB)
              ELSE
                 ZALPHAPROP(JL,JNT) = ZCOEF*1.0E-6_JPRB*10.0_JPRB**(-0.1_JPRB*ZCLAY(JL)-1.2_JPRB)
          ENDIF
          DO JS=1,INSOIL
              ZUTMIN = (15.0_JPRB/(100.0_JPRB*ZRVONKAR*ZFEFF(JL)))*LOG(1000.0_JPRB/PZ0M(JL))
              IF ( ZWNDDU(JL) >= ZUTMIN )  THEN
                    ZUSTAR(JL) = 100.0_JPRB*ZWNDDU(JL) + 0.3_JPRB*(ZWNDDU(JL)-ZUTMIN)**2.0_JPRB
        ELSE
                    ZUSTAR(JL) = 100.0_JPRB*ZWNDDU(JL)
              ENDIF
              ZUTH = ZUSTART(JL,JS)/ZUSTAR(JL)
              ZFDP1 = ZUSTAR(JL)**3.0_JPRB * MAX(0.0_JPRB,(1.0_JPRB-ZUTH**2.0_JPRB))
              ZFDP2 = (1+ZUTH)*(1.0E-5_JPRB)*ZRHO(JL)/RG
              ZFSOIL(JL,JNT) = ZFSOIL(JL,JNT) + ZALPHAPROP(JL,JNT)*ZSREL(JL,JS,JNT)*ZFDP1*ZFDP2

              !WRITE(*,'(A10,E9.3)') "ZUSTAR=   ",ZUSTAR(JL)
              !WRITE(*,'(A10,E9.3)') "ZUSTART=  ",ZUSTART(JL,JS)
              !WRITE(*,'(A10,E9.3)') "ZFDP1=    ",ZFDP1
              !WRITE(*,'(A10,E9.3)') "ZFDP2=    ",ZFDP2
              !WRITE(*,'(A10,E9.3)') "ZUTH=     ",ZUTH
              !WRITE(*,'(A10,E9.3)') "ZRC=      ",ZRC
              !WRITE(*,'(A10,E9.3)') "ZALPHAP=  ",ZALPHAPROP(JL,JNT)        
              !WRITE(*,'(A10,E9.3)') "ZFSOIL=    ",ZFSOIL(JL,JNT)

           ENDDO
        ENDDO

         ! Calculate vertical fluxes
        ZRSFROWT(JL,:,:) = 0.0_JPRB
       DO JAER=1,KBINDD
         DO JNT=1,INATS
           DO JN=1,ISIZE
              ZRSFROWSUB(JL,JN,JNT) = ZFSOIL(JL,JNT)*ZFRAC(JN)
              !WRITE(*,'(A10,E9.3)') "ZFSOIL=   ",ZFSOIL(JL,JNT)
              !WRITE(*,'(A10,E9.3)') "ZFRAC=    ",ZFRAC(JN)
              !WRITE(*,'(A12,E9.3)') "ZRSFROWSUB= ",ZRSFROWSUB(JL,JN,JNT)
              ZRWI = (ZAEROSIZE(1,JN)+ZAEROSIZE(2,JN))/2.0_JPRB*1.E6_JPRB
              IF (ZRWI >= ZTRSIZE(JAER,1) .AND. ZRWI < ZTRSIZE(JAER,2)) THEN
                ZRSFROWT(JL,JAER,JNT) = ZRSFROWT(JL,JAER,JNT) + ZRSFROWSUB(JL,JN,JNT)
              ENDIF
            ENDDO
          ENDDO

    
          DO JNT=1,INATS
            ZFLX_SDUST(JL,JAER,2) = ZFLX_SDUST(JL,JAER,2) + ZRSFROWT(JL,JAER,JNT)*ZFTEX(JL,JNT)*PFRTI(JL,8)*(1-PSNS(JL))*PLSM(JL)
          ENDDO


        PAERFLX(JL,2,JAER)=ZFLX_SDUST(JL,JAER,2)

      ENDDO ! enddo KBINDD
    ENDIF ! endtest PFRTI

  ENDDO  ! enddo KIDIA

ENDIF ! case NDDUST == 2

IF (NDDUST == 3 ) THEN ! case ECMWF formulation

 !- ECMWF dust emission fluxes come in either 3- or 10-size bins
 ! 0.03 - 0.55 - 0.9 - 20.
 ! 0.03 - 0.06 - 0.12 - 0.24 - 0.48 - 0.96 - 1.92 - 3.84 - 7.68 - 15.36 - 30.72

 !!-- for potential dust sources, select land points, snow-free, and zero ice, no wet skin cover
 !!   with fraction of bare soil > 10%, no high vegetation, possible low vegetation < 50% but 
 !!   with soil moisture below moisture corresponding to twice the wilting point (0.171), and 
 !!   a flatish surface (st.dev.orog < 50) with total albedo < 50%

 !-- for potential dust sources, select land points, snow-free, and zero ice, 
 !   no wet skin cover, with some fraction of bare soil, with test on soil 
 !   moisture, and a flatish surface (st.dev.orog < 50) with total albedo < 52%

  DO JL=KIDIA,KFDIA    
!-- default values for non-land points
    LLPDUSTS(JL)=.FALSE.
    PAERMAP(JL,5)=0.0_JPRB
    ZSCC2(JL)=0._JPRB
    ZDEP2(JL)=0._JPRB
    ZLTS2(JL)=0._JPRB  
    IF (PLSM(JL) >= 0.99_JPRB) THEN
      ZREFSPD = PAERMAP(JL,3)
      ZREFRAD = PAERMAP(JL,4)
      ZRADREF = ZREFSPD * ZREFRAD**0.25_JPRB
!-- default min and max of LTS correspond to PWS1 = ZRWPWP and PSW1 = ZRWSAT
      ZLTSMIN(JL) = 0.6_JPRB * ZRADREF       ! ZFSWET = 0.6 
      ZLTSMAX(JL) = 1.2_JPRB * ZRADREF       ! ZFSWET = 1.2
      ZSWETN = MIN(1._JPRB, MAX(0.001_JPRB, (PWS1(JL)-ZRWPWP)/(ZRWSAT-ZRWPWP) ) )
      ZFSWET = 1.2_JPRB+0.2_JPRB*LOG10(ZSWETN)
!-- background lifting threshold speed (defined for all land points)
      ZLTS2(JL) = MIN( ZLTSMAX(JL), MAX( ZLTSMIN(JL), ZFSWET * ZRADREF ))
!-- replace  by simpler test on:
!     absence of snow
!     flatish surface
!     total albedo < 0.52 (no permanent ice)
!     type 8 fraction bare soil > 10%
!     type 4 cover by dry snow-free low vegetated < 50%
!     all other cover types < 0.1%
      IF (PSNS(JL) < ZEPSSNO .AND. PHSDFOR(JL) <= 50._JPRB .AND. PALB(JL) < 0.52_JPRB .AND. &
        & PFRTI(JL,2) < ZEPSARE .AND. PFRTI(JL,3) < ZEPSARE .AND. &    ! no ice, no wet skin
        & PFRTI(JL,5) < ZEPSARE .AND. PFRTI(JL,6) < ZEPSARE .AND. &    ! no snow under bare soil-low veg, no dry high veg
        & PFRTI(JL,7) < ZEPSARE .AND. &                                ! no snow under high veg
        & PFRTI(JL,8) > 0.1_JPRB .AND. PFRTI(JL,4) < 0.5_JPRB ) THEN
        LLPDUSTS(JL)=.TRUE.
        PAERMAP(JL,5)=RAERDUB * ZDUEMPOT(JL,1)                         ! for diagnostics only
      ENDIF
    ENDIF
  ENDDO   

! ZFLX_SDUST is positive in kg m-2 s-1
! but ECMWF conventions have PCFLX as a negative upward flux
! input parameters from climatology are:
!  -- soil clay content        (%)
!     dust emission potential  (kg s2 m-5)
!     lifting thereshold speed (m s-1)
!     
  DO JAER=1,KBINDD

!-- surface source of dust is assumed if LLPTDUSTS is true, and/or UVis albedo > 0.11
!                                        10m wind > threshold = f(soil wetness, mean particle radius)
    DO JL=KIDIA,KFDIA
      LLDUST(JL,:)=.FALSE.
      ZFLX_SDUST(JL,JAER,1:12)=0._JPRB

!---------------------------------------------------------------------
!-- ECMWF formulation

      IF (LLPDUSTS(JL)) THEN
        ZDEP2(JL)= RAERDUB * ZDUEMPOT(JL,JAER)
        ZSCC2(JL)= 20._JPRB

!-- Present formulation in MACC (June'11, still kept June'13)
!      use a formula of threshold wind velocity modified from Ginoux et al., 2001
!      based on 1st layer soil wetness and an averaged particle radius
!--    All of the above limes computed above
        PAERLIF(JL,JAER)=ZLTS2(JL)    ! for diagnostics only

!- compare surface 10-m wind with threshold wind velocity

        ZWND3(JL) = MAX(0._JPRB, (ZWNDDU(JL)-ZLTS2(JL)) *ZWNDDU(JL)*ZWNDDU(JL) )

!- preferred approach: flux is based on MODIS-derived UVis_Alb (0.3-0.7 um)
        IF (LE4ALB) THEN
!          IF (PALBD(JL,1) >= 0.20_JPRB .AND. PALBD(JL,1) < 0.55_JPRB ) THEN
          IF (PALBD(JL,1) >= 0.08_JPRB .AND. PALBD(JL,1) < 0.55_JPRB ) THEN
            ZFLX_SDUST(JL,JAER,3)= ZDEP2(JL) * PALBD(JL,1) * ZWND3(JL)
          ENDIF
!-- alternate approach, if MODIS-derived albedo not available, use total albedo
        ELSE 
          ZFLX_SDUST(JL,JAER,3)= ZDEP2(JL) * PALB(JL) * ZWND3(JL)
        ENDIF

        LLDUST(JL,3)=.TRUE.
        PAERFLX(JL,3,JAER) = ZFLX_SDUST(JL,JAER,3)
      ENDIF
    ENDDO
  ENDDO
ENDIF  ! case NDDUST == 3

!-- PCFLX in kg m-2 s-1

  DO JAER=1,KBINDD
    INBAER=INBAER+1
    DO JL=KIDIA,KFDIA
      IF (LLDUST(JL,NDDUST) .AND. ZFLX_SDUST(JL,JAER,NDDUST) > 0._JPRB) THEN
        ZFLX_SDUST(JL,JAER,NDDUST)=ZFLX_SDUST(JL,JAER,NDDUST)
      ENDIF
      PCFLX(JL,KAERO(INBAER))=-ZFLX_SDUST(JL,JAER,NDDUST) * 1.E+00_JPRB
    ENDDO


!-- if no vertical diffusion, distribute the flux in layers with scale height
!-- between half-levels IHTST-1 and KLEV
    IF (.NOT.LVDFTRAC) THEN
      DO JK=IHTST,KLEV
        DO JL=KIDIA,KFDIA
          ZDETAH(JL,JK) = ZETAH(JL,JK)**ZHDD - ZETAH(JL,JK-1)**ZHDD
          PTENC(JL,JK,KAERO(INBAER)) = PTENC(JL,JK,KAERO(INBAER))+PCFLX(JL,KAERO(INBAER))*ZDETAH(JL,JK)
        ENDDO
      ENDDO
    ENDIF
  ENDDO

ENDIF

!-----------------------------------------------------------------------

!*       3.0   ORGANIC MATTER (ORGANIC CARBON, POM, SECONDARY ORGANIC MATTER)
!              --------------------------------------------------------------

IF (LLPRINT) WRITE(NULERR,FMT='(1X,''aer_src_10'')')
IF (NTYPAER(3) /= 0) THEN
  DO JL=KIDIA,KFDIA
    ZOMSOURC=(POMBF(JL)*ZDIURN(JL)+POMFF(JL)+PSOA(JL))
    IF (LFIRE) THEN
      IF (POMGF(JL) < 0._JPRB) THEN
        ZOMGF(JL) = -POMGF(JL)
      ELSE
        ZOMGF(JL) = POMGF(JL)
      ENDIF
      ! Height of injection for biomass burning emissions : update tendency
      IF (LINJ) THEN
        IF (PINJF(JL) > 200._JPRB .AND. PBLH(JL) > 500._JPRB) THEN
          IX=MINLOC( ABS( (PAPHI(JL,1:KLEV)-PAPHI(JL,KLEV))/RG - PINJF(JL)))
          ILINJ1=IX(1)
          ILINJ2=ILINJ1
          ! calculate total deltap over injected levels
          ZDELP=0.0_JPRB
          DO JK = ILINJ1, ILINJ2
             ZDELP = ZDELP + PDELP(JL,JK)
          ENDDO
          DO JK = ILINJ1, ILINJ2
            PTENC(JL,JK,KAERO(INBAER+1)) = PTENC(JL,JK,KAERO(INBAER+1)) + &
            &  ZOMGF(JL) * RG * ROMPHIL *ZDIURN(JL) / ZDELP
            PTENC(JL,JK,KAERO(INBAER+2)) = PTENC(JL,JK,KAERO(INBAER+2)) + &
            &  ZOMGF(JL) * RG * ROMPHOB *ZDIURN(JL) / ZDELP
          ENDDO
        ELSE
          ZDELP=0.0_JPRB
          DO JK = KLEV-3, KLEV-2
               ZDELP = ZDELP + PDELP(JL,JK)
          ENDDO
          DO JK = KLEV-3, KLEV-2
            PTENC(JL,JK,KAERO(INBAER+1)) = PTENC(JL,JK,KAERO(INBAER+1)) + &
              &  ZOMGF(JL) * RG * ROMPHIL *ZDIURN(JL) / ZDELP
            PTENC(JL,JK,KAERO(INBAER+2)) = PTENC(JL,JK,KAERO(INBAER+2)) + &
            &  ZOMGF(JL) * RG * ROMPHOB *ZDIURN(JL) / ZDELP
          ENDDO
      ENDIF
    ELSE 
      ZOMSOURC=ZOMSOURC+ZOMGF(JL)
    ENDIF
    ENDIF
    PCFLX(JL,KAERO(INBAER+1))= -ZOMSOURC * ROMPHIL
    PCFLX(JL,KAERO(INBAER+2))= -ZOMSOURC * ROMPHOB 
  ENDDO
  INBAER=INBAER+2
ENDIF

!-----------------------------------------------------------------------

!*       4.0   BLACK CARBON
!              ------------

IF (LLPRINT) WRITE(NULERR,FMT='(1X,''aer_src_12'')')
IF (NTYPAER(4) /= 0) THEN
  DO JL=KIDIA,KFDIA    
    ZBCSOURC=(PBCBF(JL)*ZDIURN(JL)+PBCFF(JL))
    IF (LFIRE) THEN
      IF (PBCGF(JL) < 0._JPRB) THEN
        ZBCGF(JL) = -PBCGF(JL)
      ELSE
        ZBCGF(JL) = PBCGF(JL)
      ENDIF 
      ! Height of injection for biomass burning emissions : update tendency
      IF (LINJ) THEN
        IF (PINJF(JL) > 200._JPRB .AND. PBLH(JL) > 500._JPRB) THEN
          IX=MINLOC( ABS( (PAPHI(JL,1:KLEV)-PAPHI(JL,KLEV))/RG - PINJF(JL)))
          ILINJ1=IX(1)
          ILINJ2=ILINJ1
          ! calculate total deltap over injected levels
          ZDELP=0.0_JPRB
          DO JK = ILINJ1, ILINJ2
             ZDELP = ZDELP + PDELP(JL,JK)
          ENDDO
          DO JK = ILINJ1, ILINJ2
            PTENC(JL,JK,KAERO(INBAER+1)) = PTENC(JL,JK,KAERO(INBAER+1)) + &
            &  ZBCGF(JL) * RG * RBCPHIL *ZDIURN(JL) / ZDELP
            PTENC(JL,JK,KAERO(INBAER+2)) = PTENC(JL,JK,KAERO(INBAER+2)) + &
            &  ZBCGF(JL) * RG * RBCPHOB *ZDIURN(JL) / ZDELP
          ENDDO
        ELSE
          ZDELP=0.0_JPRB
          DO JK = KLEV-3, KLEV-2
               ZDELP = ZDELP + PDELP(JL,JK)
          ENDDO
          DO JK = KLEV-3, KLEV-2
            PTENC(JL,JK,KAERO(INBAER+1)) = PTENC(JL,JK,KAERO(INBAER+1)) + &
              &  ZBCGF(JL) * RG * RBCPHIL *ZDIURN(JL) / ZDELP
            PTENC(JL,JK,KAERO(INBAER+2)) = PTENC(JL,JK,KAERO(INBAER+2)) + &
            &  ZBCGF(JL) * RG * RBCPHOB *ZDIURN(JL) / ZDELP
          ENDDO
      ENDIF
    ELSE 
      ZBCSOURC=ZBCSOURC+ZBCGF(JL)
    ENDIF
    ENDIF
    PCFLX(JL,KAERO(INBAER+1))= -ZBCSOURC * RBCPHIL
    PCFLX(JL,KAERO(INBAER+2))= -ZBCSOURC * RBCPHOB 
  ENDDO
  INBAER=INBAER+2
ENDIF

!-----------------------------------------------------------------------

!*       5.0   SURFACE SULFATE (SO2 --> SO4)
!              -----------------------------

IF (LLPRINT) WRITE(NULERR,FMT='(1X,''aer_src_14'')')
IF (NTYPAER(5) /= 0) THEN

!-- originally, quick fix to produce a flux of oceanic DMS, following Liss & Merlivat, 
!   1986, in "The Role of Air-Sea Exchange in Geochemical Cycling", 
!   ed. Buat-Menard, 113-128.

  IF (NDMSO /= 0 .AND. LOCNDMS) THEN
!    IF (NSTEP < 1) THEN
!      WRITE(UNIT=NULOUT,FMT='(1X,"RDMSMIN=",E13.6)') RDMSMIN
!    ENDIF

    CALL AER_DMSO (KIDIA, KFDIA, KLON, &
      & PCI, PDMS, PLDAY, PLSM,  PTS, PWIND, &
      & ZDMSO, PLISS, PTDMS, &
      & PODMS)

!    IF (NSTEP < 1) THEN
!      WRITE(NULOUT,FMT='("dms-related SRC ",I4,F8.3,9E12.5)') KIDIA,ZLATK(KIDIA),ZDMSO(KIDIA),ZDMSSRC(KIDIA),&
!       & PTS(KIDIA),PCI(KIDIA),PTDMS(KIDIA),PWIND(KIDIA),PLISS(KIDIA),PLDAY(KIDIA),PODMS(KIDIA)
!    ENDIF

    IF (NDMSO == 1) THEN
      DO JL=KIDIA,KFDIA
        PDMSO(JL)=ZDMSO(JL)
      ENDDO
    ELSEIF (NDMSO == 2) THEN
      DO JL=KIDIA,KFDIA
        PDMSO(JL)=PODMS(JL)
      ENDDO
    ENDIF 
  ENDIF
!-- whatever the source representation (from parametrisation =1 or file =2) 
!   apply a weighting coefficient representing transfer from DMS to SO2 
!   30% from Kloster et al., 2005
  DO JL=KIDIA,KFDIA
    PDMSO(JL)=ZDMS2SO2 * PDMSO(JL)
  ENDDO

  IF(.NOT.LAERELVS) THEN
    DO JL=KIDIA,KFDIA    
! renormalise by the mass of SO2 : no need with MACCity!
      ZSO2L(JL)=PSO2L(JL)
      ZSO2H(JL)=PSO2H(JL)  
      ZSO2SOURC=(ZSO2L(JL)*ZDIURN(JL)+ZSO2H(JL)) + PDMSO(JL)
      PSO2(JL)=(ZSO2L(JL)*ZDIURN(JL)+ZSO2H(JL))
      IF (LFIRE) THEN
        IF (PSOGF(JL) < 0._JPRB) THEN
          ZSOGF(JL) = -PSOGF(JL)
        ELSE
          ZSOGF(JL) = PSOGF(JL)
        ENDIF
        ZSOGF(JL)=ZSOGF(JL)*ZSO2MSS
        ! Height of injection for biomass burning emissions : update tendancy
        IF (LINJ) THEN
          IF (PINJF(JL) > 200._JPRB .AND. PBLH(JL) > 500._JPRB) THEN
            IX=MINLOC( ABS( (PAPHI(JL,1:KLEV)-PAPHI(JL,KLEV))/RG - PINJF(JL)))
            ILINJ1=IX(1)
            ILINJ2=ILINJ1
            ! calculate total detltap over injected levels
            ZDELP=0.0_JPRB
            DO JK = ILINJ1, ILINJ2
              ZDELP = ZDELP + PDELP(JL,JK)
            ENDDO
            DO JK = ILINJ1, ILINJ2
              PTENC(JL,JK,KAERO(INBAER+2)) = PTENC(JL,JK,KAERO(INBAER+2)) + &
              &  ZSOGF(JL) * RG *ZDIURN(JL) / ZDELP
            ENDDO
          ELSE
            ZDELP=0.0_JPRB
            DO JK = KLEV-3, KLEV-2
               ZDELP = ZDELP + PDELP(JL,JK)
            ENDDO
            DO JK = KLEV-3, KLEV-2
              PTENC(JL,JK,KAERO(INBAER+2)) = PTENC(JL,JK,KAERO(INBAER+2)) + &
             &  ZSOGF(JL) * RG *ZDIURN(JL) / ZDELP
           ENDDO
         ENDIF
     ELSE 
        ZSO2SOURC=ZSO2SOURC+ZSOGF(JL)
     ENDIF
     ENDIF
      PCFLX(JL,KAERO(INBAER+2))= -ZSO2SOURC
      PCFLX(JL,KAERO(INBAER+1))= 0._JPRB
    ENDDO
  ELSE
    DO JL=KIDIA,KFDIA    
! renormalise by the mass of SO2 : no need with MACCity!
      ZSO2L(JL)=PSO2L(JL)
      ZSO2H(JL)=PSO2H(JL)   
      ZSO2SOURC=ZSO2L(JL)*ZDIURN(JL) + PDMSO(JL)
      PSO2(JL)=(ZSO2L(JL)*ZDIURN(JL)+ZSO2H(JL))
      IF (LFIRE) THEN
        IF (PSOGF(JL) < 0._JPRB) THEN
          ZSOGF(JL) = -PSOGF(JL)
        ELSE
          ZSOGF(JL) = PSOGF(JL)
        ENDIF
        ZSOGF(JL)=ZSOGF(JL)*ZSO2MSS
        IF (LINJ) THEN
          IF (PINJF(JL) > 200._JPRB .AND. PBLH(JL) > 500._JPRB) THEN
            IX=MINLOC( ABS( (PAPHI(JL,1:KLEV)-PAPHI(JL,KLEV))/RG - PINJF(JL)))
            ILINJ1=IX(1)
            ILINJ2=ILINJ1
            ! calculate total detltap over injected levels
            ZDELP=0.0_JPRB
            DO JK = ILINJ1, ILINJ2
              ZDELP = ZDELP + PDELP(JL,JK)
            ENDDO
            DO JK = ILINJ1, ILINJ2
              PTENC(JL,JK,KAERO(INBAER+2)) = PTENC(JL,JK,KAERO(INBAER+2)) + &
              &  ZSOGF(JL) * RG *ZDIURN(JL) / ZDELP
            ENDDO
          ELSE
            ZDELP=0.0_JPRB
            DO JK = KLEV-3, KLEV-2
               ZDELP = ZDELP + PDELP(JL,JK)
            ENDDO
            DO JK = KLEV-3, KLEV-2
              PTENC(JL,JK,KAERO(INBAER+2)) = PTENC(JL,JK,KAERO(INBAER+2)) + &
             &  ZSOGF(JL) * RG *ZDIURN(JL) / ZDELP
           ENDDO
         ENDIF
     ELSE 
        ZSO2SOURC=ZSO2SOURC+ZSOGF(JL)
     ENDIF
     ENDIF
      PCFLX(JL,KAERO(INBAER+2))= -ZSO2SOURC
      PCFLX(JL,KAERO(INBAER+1))= 0._JPRB
    ENDDO
!  distributing the elevated source of SO2 over the four lowest layers
!  original SO2 flux in kg m-2 s-1 (ZSO2H)
    DO JL=KIDIA,KFDIA
      ZSO2HD(JL)=ZSO2H(JL)/(PAPH(JL,KLEV)-PAPH(JL,KLEV-4))
    ENDDO
! Flux (kg m-2 s-1) = concentration (kg kg-1) DeltaPress(kg m-1 s-2) / [timestep (s) * gravity (m s-2)] 
! therefore, increment concentration (kg kg-1 s-1) = flux * timestep * gravity / [DeltaPress * timestep ]
    DO JK=KLEV,KLEV-3
      DO JL=KIDIA,KFDIA
        PTENC(JL,JK,KAERO(INBAER+2))=PTENC(JL,JK,KAERO(INBAER+2))+&
          & ZSO2HD(JL)*(PAPH(JL,JK)-PAPH(JL,JK-1))*RG
      ENDDO
    ENDDO
  ENDIF 
  INBAER=INBAER+2
ENDIF
!-----------------------------------------------------------------------

!*       6.0   FLY ASH AND SO2 FROM VOLCANIC ERUPTIONS
!              ---------------------------------------

!IF (NTYPAER(6) /= 0) THEN
IF (LAERVOL) THEN
! surface flux is set to zero as tendencies are directly updated over the volcano.
  DO JL=KIDIA,KFDIA
    PCFLX(JL,KAERO(INBAER+1))=0._JPRB
  ENDDO
!  IF (NSTEP < 1 .AND. LLPRINT) THEN
!    WRITE(NULOUT,FMT='("INBAER is at ",I2)') INBAER
!  ENDIF

  ZPI2 = 2 * RPI
  ZPIH = RPI/2._JPRB
  ZDLAT  = 180._JPRB / NDGLG
  ZEQUATOR = ZPI2 * RA
  ZLATSQ = ZEQUATOR / (2*NDGLG)  ! length (m) of the latitude side of the grid
  ZGRDLAT= 180._JPRB / NDGLG
  ZGRDLAT2= ZDLAT*0.55_JPRB

  DO JL=KIDIA,KFDIA
    IGLGLO=NGLOBALAT(KSTGLO+JL-1)
!    IGLGLO=MYLATS(JL)
    Z1GP=1.0_JPRB/REAL(NLOENG(IGLGLO),JPRB)
    ZDLON=Z1GP*2.0_JPRB*RPI
    ZGDLAT(JL)=ZDLAT
    ZGDLON(JL)=360._JPRB*Z1GP 
  ENDDO

  IF (LLPRINT .AND. NSTEP < 1) THEN
    WRITE(NULOUT,9419) NDGLG,IGLGLO,NLOENG(IGLGLO),ZGRDLAT,ZDLON, ZGRDLAT2, INBAER
9419  FORMAT(1x,'VOLC_Gen NDGLG=',I4,' IGLGLO=',I10,' INBLON=',I5,' DistLatLonRad=',2F10.6,3X,F10.6,' INBAER=',I3)
  ENDIF

!-- for the NAERVOLC continuous volcanoes, no time/height information is assumed  
  IF (NAERVOLC /= 0) THEN
    DO JVOLC=1,NAERVOLC
      ZGELAV=RAERVOLC(JVOLC,1)
      ZGELOV=RAERVOLC(JVOLC,2)
!-- find closest latitude points on the model grid
      ZCIRCLE=ZEQUATOR*COS(ZGELAV*RPI/180._JPRB)

      IF (LLPRINT .AND. NSTEP < 1) THEN
        WRITE(NULOUT,9421) NDGLG,ZGELAV,ZGELOV,ZEQUATOR,ZCIRCLE,ZGRDLAT
9421    FORMAT(1X,'VOLC_0C NDGLG=',I4,' VolcLat_Lon=',2F10.6,' Eqtr=',F13.0,' Parall=',F13.0,' LatSide=',F12.6)
      ENDIF       

      DO JL=KIDIA,KFDIA
        ZVOLCASH(JL)=0._JPRB
        ZVOLCSO2(JL)=0._JPRB
        IBASPL=KLEV
        ITOPPL=1
        IGVOLC=0

        IGLGLO=NGLOBALAT(KSTGLO+JL-1)
!        IGLGLO=MYLATS(JL)
        Z1GP=1.0_JPRB/REAL(NLOENG(IGLGLO),JPRB)
        ZGELAT(JL)=ASIN(YRCSGLEG%RMU(IGLGLO))      ! latitude in radians
        ZDLON=Z1GP*2.0_JPRB*RPI                      ! longitude increment in radians
        ZGRDLON(JL)=ZDLON
        ZGRDLON2=0.55_JPRB*ZGRDLON(JL)

        ZGELAA = MIN( 90._JPRB, RAERVOLC(JVOLC,1)+ZGDLAT(JL)*0.55_JPRB)
        ZGELAB = MAX(-90._JPRB, RAERVOLC(JVOLC,1)-ZGDLAT(JL)*0.55_JPRB)
        ZGELOA = MAX(  0._JPRB, RAERVOLC(JVOLC,2)-ZGDLON(JL)*0.55_JPRB)
        ZGELOB = MIN(360._JPRB, RAERVOLC(JVOLC,2)+ZGDLON(JL)*0.55_JPRB)

        IF (ZGLON(JL) >= ZGELOA .AND. ZGLON(JL) < ZGELOB .AND. &
          & ZGLAT(JL) <= ZGELAA .AND. ZGLAT(JL) > ZGELAB ) THEN
          IGVOLC=JL
          ZLONSQ=ZEQUATOR * ZGRDLON(JL) / (2._JPRB*RPI) ! length (m) of the longitude side of the grid 
          ZAREA=ZLATSQ*ZLONSQ
          DO JK=1,KLEV
            IF (RAERVOLC(JVOLC,5) < PALTH(JL,JK) .AND. RAERVOLC(JVOLC,5) >= PALTH(JL,JK+1)) THEN
              IBASPL=JK
            ENDIF
            IF (RAERVOLC(JVOLC,6) < PALTH(JL,JK) .AND. RAERVOLC(JVOLC,6) >= PALTH(JL,JK+1)) THEN
              ITOPPL=JK
            ENDIF
          ENDDO
          IF (IBASPL == ITOPPL) THEN
            ITOPPL=ITOPPL-1
          ENDIF
          ZDEEPLUME=(PAPHI(JL,ITOPPL)-PAPHI(JL,IBASPL))/RG
          ZVOLUME=ZAREA*ZDEEPLUME
          ZVOLCASH(JL)=RAERVOLC(JVOLC,3)*RAERVOLC(JVOLC,7)/ZVOLUME
          ZVOLCSO2(JL)=RAERVOLC(JVOLC,4)*RAERVOLC(JVOLC,8)/ZVOLUME
          DO JK=ITOPPL,IBASPL
!- updating fly ash tendency (should be in variable 13)
            PTENC(JL,JK,KAERO(INBAER+1))=PTENC(JL,JK,KAERO(INBAER+1))+&
              & ZVOLCASH(JL)*(PAPHI(JL,JK-1)-PAPHI(JL,JK))/RG
!- updating volcanic SO2 tendency (should be in variable 14)
            PTENC(JL,JK,KAERO(INBAER+2))=PTENC(JL,JK,KAERO(INBAER+2))+&
              & ZVOLCSO2(JL)*(PAPHI(JL,JK-1)-PAPHI(JL,JK))/RG
          ENDDO

          IF (LLPRINT .AND. NSTEP < 1) THEN
            WRITE(NULOUT,9611) JVOLC,IGVOLC,IBASPL,ITOPPL,ZDEEPLUME,ZAREA,ZVOLUME,&
              & ZGELOV,PGELAM(JL),ZGELAV,ZGELAT(JL),ZGRDLAT2,(RAERVOLC(JVOLC,JN),JN=1,8)
9611        FORMAT(1X,'VOLC    ',4I4,3E10.3,5F8.5,2F9.3,6E12.5)
            WRITE(NULOUT,9612) ZVOLCASH(JL),INBAER+1,KAERO(INBAER+1),(PTENC(JL,JK,KAERO(INBAER+1)),JK=ITOPPL,IBASPL) 
9612        FORMAT(1X,'VOLCASH ',E12.5,1X,2I4,10E10.3)
            WRITE(NULOUT,9613) ZVOLCSO2(JL),INBAER  ,KAERO(INBAER+2),(PTENC(JL,JK,KAERO(INBAER+2)),JK=ITOPPL,IBASPL) 
9613        FORMAT(1X,'VOLCSO2 ',E12.5,1X,2I4,10E10.3)
          ENDIF

        ENDIF
      ENDDO

    ENDDO
  ENDIF
!-- end of contribution by continous volcanoes

  
!-- Explosive volcanoes but no time/height information is assumed  
  IF (NAERVOLE /= 0 .AND. NVOLERUP == 1) THEN    
    DO JVOLE=1,NAERVOLE
      ZGELAV=RAERVOLE(JVOLE,1)
      ZGELOV=RAERVOLE(JVOLE,2)
!-- find closest latitude points on the model grid
      ZCIRCLE=ZEQUATOR*COS(ZGELAV*RPI/180._JPRB)
      IVDATES=NVOLDATS(JVOLE)
      IVDAY=IVDATES/100
      IVSECND=(IVDATES-IVDAY*100)*3600

      IF (LLPRINT .AND. NSTEP < 1) THEN
        WRITE(NULOUT,9431) NDGLG,RAERVOLE(JVOLE,1),RAERVOLE(JVOLE,2),ZGELAV,ZGELOV,ZEQUATOR,ZCIRCLE,ZGRDLAT2
9431    FORMAT(1X,'VOLE_0 NDGLG=',I4,' VolcLat_Lon=',2F10.3,1X,2F10.3,' Eqtr=',F13.0,' Parall=',F13.0,' LatSide=',F12.6)
      ENDIF       

      IF (IMDATE > IVDAY .OR. (IMDATE == IVDAY .AND. NSTASS >= IVSECND)) THEN 

        DO JL=KIDIA,KFDIA
          ZVOLEASH(JL)=0._JPRB
          ZVOLESO2(JL)=0._JPRB
          IBASPL=KLEV
          ITOPPL=1
          IGVOLE=0
          IGLGLO=NGLOBALAT(KSTGLO+JL-1)
!          IGLGLO=MYLATS(JL)
          Z1GP=1.0_JPRB/REAL(NLOENG(IGLGLO),JPRB)
          ZGELAT(JL)=ASIN(YRCSGLEG%RMU(IGLGLO))      ! latitude in radians
          ZGRDLON(JL)=ZDLON
          ZGRDLON2=1.00_JPRB*ZGRDLON(JL) 
          ZGDLAT(JL)=ZDLAT
          ZGDLON(JL)=360._JPRB*Z1GP 

          ZGELAA = MIN( 90._JPRB, RAERVOLE(JVOLE,1)+ZGDLAT(JL)*0.55_JPRB)
          ZGELAB = MAX(-90._JPRB, RAERVOLE(JVOLE,1)-ZGDLAT(JL)*0.55_JPRB)
          ZGELOA = MAX(  0._JPRB, RAERVOLE(JVOLE,2)-ZGDLON(JL)*0.55_JPRB)
          ZGELOB = MIN(360._JPRB, RAERVOLE(JVOLE,2)+ZGDLON(JL)*0.55_JPRB)

          IF (LLPRINT .AND. NSTEP < 1) THEN 
            WRITE(NULOUT,9432) JL,ZGLAT(JL),ZGELAA,ZGELAB,ZGLON(JL),ZGELOA,ZGELOB
9432        FORMAT(1X,'VOLE_2 JL=',I3,' GrdLat=',F10.4,' VLatBoxNS=',2F10.4,' GrdLon=',F10.4,' VLonBoxWE=',2F10.4)
          ENDIF

          IF (ZGLON(JL) >= ZGELOA .AND. ZGLON(JL) < ZGELOB .AND. &
            & ZGLAT(JL) <= ZGELAA .AND. ZGLAT(JL) > ZGELAB ) THEN

            IF (LLPRINT .AND. NSTEP < 1 ) THEN
              WRITE(NULOUT,9433) JL,ZGLAT(JL),ZGELAA,ZGELAB,ZGLON(JL),ZGELOA,ZGELOB
9433          FORMAT(1X,'VOLE_3 JL=',I3,' GrdLat=',F10.6,' VLatBoxNS=',2F10.6,' GrdLon=',F10.6,' VLonBoxWE=',2F10.6)
            ENDIF

            IGVOLE=JL
            ZLONSQ = ZEQUATOR * ZGRDLON(JL) / (2._JPRB*RPI)  ! length (m) of the longitude side of the grid 
            ZAREA = ZLATSQ*ZLONSQ
            DO JK=1,KLEV
              IF (RAERVOLE(JVOLE,5) < PALTH(JL,JK) .AND. RAERVOLE(JVOLE,5) >= PALTH(JL,JK+1)) THEN
                IBASPL=JK
              ENDIF
              IF (RAERVOLE(JVOLE,6) < PALTH(JL,JK) .AND. RAERVOLE(JVOLE,6) >= PALTH(JL,JK+1)) THEN
                ITOPPL=JK
              ENDIF
            ENDDO
            IF (IBASPL == ITOPPL) THEN
              ITOPPL=ITOPPL-1
            ENDIF
            ZDEEPLUME=(PAPHI(JL,ITOPPL)-PAPHI(JL,IBASPL))/RG
            ZVOLUME=ZAREA*ZDEEPLUME
            ZVOLEASH(JL)=RAERVOLE(JVOLE,3)*RAERVOLE(JVOLE,7)/ZVOLUME
            ZVOLESO2(JL)=RAERVOLE(JVOLE,4)*RAERVOLE(JVOLE,8)/ZVOLUME

            DO JK=ITOPPL,IBASPL
!- updating fly ash tendency (should be in variable 13)
              PTENC(JL,JK,KAERO(INBAER+1))=PTENC(JL,JK,KAERO(INBAER+1))+&
               & ZVOLEASH(JL)*(PAPHI(JL,JK-1)-PAPHI(JL,JK))/RG
!- updating volcanic SO2 tendency (should be in variable 14)
              PTENC(JL,JK,KAERO(INBAER+2))=PTENC(JL,JK,KAERO(INBAER+2))+&
               & ZVOLESO2(JL)*(PAPHI(JL,JK-1)-PAPHI(JL,JK))/RG
            ENDDO

            IF (LLPRINT .AND. NSTEP < 1) THEN
              WRITE(NULOUT,9621) JVOLE,IGVOLE,IBASPL,ITOPPL,ZDEEPLUME,ZAREA,ZVOLUME,&
                & ZGELOV,PGELAM(JL),ZGELAV,ZGELAT(JL),ZGRDLAT2,(RAERVOLE(JVOLE,JN),JN=1,8)
9621          FORMAT(1X,'VOLEPL  ',4I4,3E10.3,5F8.3,1X,2F9.3,6E10.3)
              WRITE(NULOUT,9622) ZVOLEASH(JL),INBAER+1,KAERO(INBAER+1),(PTENC(JL,JK,KAERO(INBAER+1)),JK=ITOPPL,IBASPL) 
9622          FORMAT(1X,'VOLEASH ',E12.5,1X,2I4,10E10.3)
              WRITE(NULOUT,9623) ZVOLESO2(JL),INBAER  ,KAERO(INBAER)  ,(PTENC(JL,JK,KAERO(INBAER  )),JK=ITOPPL,IBASPL) 
9623          FORMAT(1X,'VOLESO2 ',E12.5,1X,2I4,10E10.3)
            ENDIF

          ENDIF
        ENDDO
      ENDIF
    ENDDO
!-- end of contribution by explosive volcano without emission details

!-- Explosive volcanoes but some volcanoes without and some with time/height information 
  ELSEIF (NAERVOLE /= 0 .AND. NVOLERUP == 2) THEN

!    IF (LLPRINT) WRITE(NULOUT,FMT='(1X,''about to enter aer_volce'')')

    CALL AER_VOLCE &
     &( KIDIA, KFDIA, KLON  , KTDIA, KLEV , KSTART, KSTEP, KSTGLO, &
     &  KTRAC, KAERO, INBAER, &
     &  PALTH, PAPHI, PCEN  , ZGLAT, ZGLON, PRHO  , &
     &  PCFLX, PTENC  &
     &)
 
!    IF (LLPRINT) WRITE(NULOUT,FMT='(1X,''out of aer_volce'')')
  ENDIF

  INBAER=INBAER+1

ENDIF
!-----------------------------------------------------------------------

!*       7.0 / 8.0  PSEUDO-STRATOSPHERIC BACKAGROUND AND VOLCANIC AEROSOLS
!                   ------------------------------------------------------
!                   ******* IN PRINCIPLE SHOULD NOT BE USED ANYMORE ******

!-- preliminary configuration: on the first time-step, climatological 
!   stratospheric background and volcanic aerosol optical thicknesses 
!   at 0.55 um are used as initial conditions; they are translated 
!   into mass mixing ratios then advected by the model

IF (KSTEP > KSTART) LAERCLIST = .FALSE.
!IF (LAERCLIST .AND. KSTEP == KSTART .AND. (NTYPAER(7) /= 0 .OR. NTYPAER(8) /= 0)) THEN
IF (LAERCLIST .AND. KSTEP == KSTART .AND. NTYPAER(8) /= 0) THEN
  IFLAG=2
  CALL SATUR (KIDIA, KFDIA, KLON  , KTDIA, KLEV,&
    & PAP, PT   , ZQSAT, IFLAG )  

  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      ZRHCL(JL,JK)=PQ(JL,JK)/ZQSAT(JL,JK)
    ENDDO
  ENDDO
  DO JK=1,KLEV-1
    DO JL=KIDIA,KFDIA
      ZTH(JL,JK)=(PT(JL,JK)*PAP(JL,JK)&
       & *(PAP(JL,JK+1)-PAPH(JL,JK+1))&
       & +PT(JL,JK+1)*PAP(JL,JK+1)*(PAPH(JL,JK+1)-PAP(JL,JK)))&
       & *(1.0_JPRB/(PAPH(JL,JK+1)*(PAP(JL,JK+1)-PAP(JL,JK))))  
    ENDDO
  ENDDO
  DO JL=KIDIA,KFDIA
    ZTH(JL,0)=PT(JL,1)-PAP(JL,1)*(PT(JL,1)-ZTH(JL,1))&
     & /(PAP(JL,1)-PAPH(JL,1)) 
    ZTH(JL,KLEV)=PTS(JL)  
  ENDDO

!-- location of reference wavelength 0.55 um
  IWAVL= 9

  CALL AER_STRATCL &
    &( KIDIA, KFDIA, KLON  , KLEV , IWAVL, &
    &  PAPH , ZGEMU, ZRHCL, ZTH, &
    &  ZAEROCLIS )

!-- filling up relevant arrays depending on required aerosol

!-- stratospheric background aerosols
  IF (NTYPAER(7) /= 0) THEN
    DO JL=KIDIA,KFDIA
      PCFLX(JL,KAERO(INBAER+1))=0._JPRB
    ENDDO
!- atmospheric concentration 
    DO JK=1,KLEV
      DO JL=KIDIA,KFDIA
        PCEN(JL,JK,KAERO(INBAER+1)) = PCEN(JL,JK,KAERO(INBAER+1)) + ZAEROCLIS(JL,JK,1)
      ENDDO
    ENDDO
    INBAER=INBAER+1
  ENDIF

!-- volcanic background aerosols  
  IF (NTYPAER(8) /= 0) THEN
    DO JL=KIDIA,KFDIA
      PCFLX(JL,KAERO(INBAER+1))=0._JPRB
    ENDDO
!- atmospheric concentration 
    DO JK=1,KLEV
      DO JL=KIDIA,KFDIA
        PCEN(JL,JK,KAERO(INBAER+1)) = PCEN(JL,JK,KAERO(INBAER+1)) + ZAEROCLIS(JL,JK,2)
      ENDDO
    ENDDO
    INBAER=INBAER+1
  ENDIF
!  IF (LLPRINT) WRITE(NULERR,FMT='(1X,''aer_src_17'')')
ENDIF

!-----------------------------------------------------------------------
IF (LLPRINT) WRITE(NULOUT,9002)
9002 format(1x,'just about to come out of AER_SRC')
!-----------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('AER_SRC',1,ZHOOK_HANDLE)
END SUBROUTINE AER_SRC

