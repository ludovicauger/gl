SUBROUTINE SU_AERW(YDGSGEOM_NB,YDGEM,YDMODEL)

!**** *SU_AERW*   - DEFINES INDICES AND PARAMETERS FOR VARIOUS AEROSOL VARIABLES

!     PURPOSE.
!     --------
!           INITIALIZE YOEAERATM, YOEAERSRC, YOEAERSNK, THE MODULES THAT CONTAINS INDICES
!           ALLOWING TO GET THE AEROSOL PARAMETERS RELEVANT FOR THE PROGNOSTIC AEROSOL
!           CONFIGURATION.

!**   INTERFACE.
!     ----------
!        *CALL* *SU_AERW

!        EXPLICIT ARGUMENTS :
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS :
!        --------------------
!        YOEAERATM, YOEAERSRC

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!        JEAN-JACQUES MORCRETTE *ECMWF*
!        ORIGINAL : 2005-07-08

!     MODIFICATIONS.
!     --------------
!     G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TGSGEOM
!     H. Hersbach  : 01-04-2011 Initialize extinction coeffs for historical aerosols
!     T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!     K. Yessad (July 2014): Move some variables.
!     S.Remy (Jan 2015): Change the dust emissions, RDDUSRC, more larger particles
!     S.Remy (Jan 2016): Reduce dust emissions over Taklamakan and India
!     S.Remy (Jan 2016): LAERSOA_CHEM added
!     S.Remy (Sep 2016): nitrates added
!     ------------------------------------------------------------------

USE TYPE_MODEL , ONLY : MODEL
USE YOMGSGEOM  , ONLY : TGSGEOM
USE YOMGEM     , ONLY : TGEM
USE PARKIND1   , ONLY : JPIM, JPRB
USE YOMHOOK    , ONLY : LHOOK, DR_HOOK
USE YOMCST     , ONLY : RPI
USE YOMLUN     , ONLY : NULNAM, NULOUT
USE YOMRIP0    , ONLY : NINDAT, NSSSSS
!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TGSGEOM), INTENT(IN)  :: YDGSGEOM_NB
TYPE(TGEM)   , INTENT(IN)  :: YDGEM
TYPE(MODEL)  ,INTENT(INOUT), TARGET :: YDMODEL
INTEGER(KIND=JPIM) :: IAER, ICAER, ITAER
INTEGER(KIND=JPIM) :: J, JAER, JL, JVOLE

!-- map 
INTEGER(KIND=JPIM) :: IFF
REAL(KIND=JPRB) :: ZDDUAER(50)
REAL(KIND=JPRB) :: ZBNDA, ZBNDB, ZBNDC, ZBNDD, ZBNDE, ZBNDF, ZBNDG, ZBNDH,&
  & ZBNDI, ZBNDJ, ZBNDK, ZBNDL, ZBNDM
REAL(KIND=JPRB) :: ZDEGRAD, ZINCLAT, ZLAT, ZLON, ZLONE, ZLONGB, ZLONW
CHARACTER(LEN=45) :: CLAERWND(0:3)

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!     ----------------------------------------------------------------

#include "posnam.intfb.h"

#include "su_aerp.intfb.h"
#include "su_aerop.intfb.h"
!      ----------------------------------------------------------------

LOGICAL, POINTER :: LAERCLIMG, LAERCLIMZ, LAERCLIST, LAERDRYDP, LAERELVS,&
 & LAEREXTR, LAERGBUD, LAERHYGRO, LAERNGAT, LAERPRNT, LAERSCAV,&
 & LAERSEDIM, LAERSURF, LAERGTOP, LAER6SDIA, LAERCCN, &
 & LAERINIT, LAERCSTR, LAERRRTM, LAERDIAG1, LAERDIAG2, LAERUVP,&
 & LAERVOL, LEPAERO, LAEROMIN, LOCNDMS, LAERSCAV_CHEM, LAERSOA_CHEM,&
 & LDRYDEPVEL_DYN, LSEASALT_RH80

INTEGER(KIND=JPIM), POINTER :: NAERCONF, NXT3DAER, NINIDAY, NBCOPTP,&
 & NDDOPTP, NOMOPTP, NSSOPTP, NSUOPTP, NVISWL, NDRYDEP, NWHTSCAV,&
 & NTAER, NTYPAER(:), NDDUST, NSSALT, NDMSO, NPIST, KSTPDBG(:), NSTPDBG,&
 & NAERWND, NAERLISI, NDUSRCP(:), NAERVOLC, NAERVOLE, NVOLDATS(:), NVOLERUP,&
 & NVOLERUZ(:), NVOLOPTP, NVOLHOMO, NINTERPT

REAL(KIND=JPRB), POINTER :: RAERDUB, RDDUAER(:), RFCTDUR, RFCTSSR, RLATVOL,&
 & RLONVOL, RVSEDSS(:), RVSEDDU(:), RVSEDOM(:), RVSEDBC(:), RVSEDSU(:),&
 & RVDEPSS(:), RVDEPDU(:), RVDEPOM(:), RVDEPBC(:), RVDEPSU(:), RWDEPSS(:),&
 & RWDEPOM(:), RWDEPBC(:), RWDEPSU(:), RWDEPDU(:), RSUCV1, RSUCV2,&
 & RAERVOLC(:,:), RAERVOLE(:,:), RVOLERUZ(:),&
 & RVSEDVOL, RVDEPVOL, RWDEPVOL,&
 & RVSEDNI(:), RVSEDAM,RVDEPNI(:), RVDEPAM, RWDEPNI(:), RWDEPAM

#include "naeaer.nam.h"
#include "naevol.nam.h"

!      ----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SU_AERW',0,ZHOOK_HANDLE)
ASSOCIATE(YDEAERMAP=>YDMODEL%YRML_PHY_AER%YREAERMAP,YDCOMPO=>YDMODEL%YRML_CHEM%YRCOMPO, &
 & YDERAD=>YDMODEL%YRML_PHY_RAD%YRERAD,YDEAERSRC=>YDMODEL%YRML_PHY_AER%YREAERSRC, &
 & YGFL=>YDMODEL%YRML_GCONF%YGFL,YDEAERATM=>YDMODEL%YRML_PHY_RAD%YREAERATM, &
 & YDEAERSNK=>YDMODEL%YRML_PHY_AER%YREAERSNK, YDEAERVOL=>YDMODEL%YRML_PHY_AER%YREAERVOL)
ASSOCIATE(NGPTOT=>YDGEM%NGPTOT, &
 & NINDDDEP=>YDEAERATM%NINDDDEP, NINDSCAV=>YDEAERATM%NINDSCAV, &
 & NINDSEDM=>YDEAERATM%NINDSEDM, NTDDEP=>YDEAERATM%NTDDEP, &
 & NTSCAV=>YDEAERATM%NTSCAV, NTSEDM=>YDEAERATM%NTSEDM, &
 & NWHTDDEP=>YDEAERATM%NWHTDDEP, NWHTSEDM=>YDEAERATM%NWHTSEDM, &
 & REPSCAER=>YDEAERATM%REPSCAER, &
 & RSS_DRY_DIAFAC=>YDEAERATM%RSS_DRY_DIAFAC, &
 & RSS_DRY_DENSFAC=>YDEAERATM%RSS_DRY_DENSFAC, &
 & RSS_DRY_MASSFAC=>YDEAERATM%RSS_DRY_MASSFAC, &
 & RSS_RH80_DIAFAC=>YDEAERATM%RSS_RH80_DIAFAC, &
 & RSS_RH80_DENSFAC=>YDEAERATM%RSS_RH80_DENSFAC, &
 & RSS_RH80_MASSFAC=>YDEAERATM%RSS_RH80_MASSFAC, &
 & RSSGROWTH_RHTAB=>YDEAERSNK%RSSGROWTH_RHTAB, &
 & RSSDENS_RHTAB=>YDEAERSNK%RSSDENS_RHTAB, &
 & LFIRE=>YDCOMPO%LFIRE, NACTAERO=>YGFL%NACTAERO, NAERO=>YGFL%NAERO, &
 & NBIN=>YDEAERSRC%NBIN, NINDAER=>YDEAERSRC%NINDAER, &
 & NMAXTAER=>YDEAERSRC%NMAXTAER, NTYP=>YDEAERSRC%NTYP, &
 & RBCPHIL=>YDEAERSRC%RBCPHIL, RBCPHOB=>YDEAERSRC%RBCPHOB, &
 & RDDUSRC=>YDEAERSRC%RDDUSRC, RFCTSS=>YDEAERSRC%RFCTSS, &
 & ROMPHIL=>YDEAERSRC%ROMPHIL, ROMPHOB=>YDEAERSRC%ROMPHOB, &
 & RSSFLX=>YDEAERSRC%RSSFLX, RDMSMIN=>YDEAERSRC%RDMSMIN, &
 & RDUSRCP=>YDEAERMAP%RDUSRCP, RFCTDU=>YDEAERSRC%RFCTDU, &
 & LESO4HIS=>YDERAD%LESO4HIS, NCHEM=>YGFL%NCHEM, &
 & LAERCHEM=>YGFL%LAERCHEM, &
 & LAERNITRATE=>YDCOMPO%LAERNITRATE)

! Associate pointers for variables in namelist
LAERCLIMG => YDEAERATM%LAERCLIMG
LDRYDEPVEL_DYN=> YDEAERSNK%LDRYDEPVEL_DYN
LAERCLIMZ => YDEAERATM%LAERCLIMZ
LAERCLIST => YDEAERATM%LAERCLIST
LAERDRYDP => YDEAERATM%LAERDRYDP
LAERELVS  => YDEAERATM%LAERELVS
LAEREXTR  => YDEAERATM%LAEREXTR
LAERGBUD  => YDEAERATM%LAERGBUD 
LAERHYGRO => YDEAERATM%LAERHYGRO
LAERNGAT  => YDEAERATM%LAERNGAT
LAERPRNT  => YDEAERATM%LAERPRNT
LAERSCAV  => YDEAERATM%LAERSCAV
LAERSEDIM => YDEAERATM%LAERSEDIM
LAERSURF  => YDEAERATM%LAERSURF
LAERGTOP  => YDEAERATM%LAERGTOP
LAER6SDIA => YDEAERATM%LAER6SDIA
LAERCCN   => YDEAERATM%LAERCCN
LAERINIT  => YDEAERATM%LAERINIT
LAERCSTR  => YDEAERATM%LAERCSTR
LAERRRTM  => YDEAERATM%LAERRRTM
LAERDIAG1 => YDEAERATM%LAERDIAG1
LAERDIAG2 => YDEAERATM%LAERDIAG2
LAERUVP   => YDEAERATM%LAERUVP
LAERVOL   => YDEAERATM%LAERVOL
NAERCONF  => YDEAERATM%NAERCONF
NXT3DAER  => YDEAERATM%NXT3DAER
NINIDAY   => YDEAERATM%NINIDAY
NBCOPTP   => YDEAERATM%NBCOPTP
NDDOPTP   => YDEAERATM%NDDOPTP
NOMOPTP   => YDEAERATM%NOMOPTP
NSSOPTP   => YDEAERATM%NSSOPTP
NSUOPTP   => YDEAERATM%NSUOPTP
NVISWL    => YDEAERATM%NVISWL
LAERSCAV_CHEM => YDEAERATM%LAERSCAV_CHEM
LAERSOA_CHEM => YDEAERATM%LAERSOA_CHEM
NDRYDEP   => YDEAERATM%NDRYDEP
NWHTSCAV  => YDEAERATM%NWHTSCAV
LSEASALT_RH80=> YDEAERATM%LSEASALT_RH80
LEPAERO   => YDEAERSRC%LEPAERO 
LAEROMIN  => YDEAERSRC%LAEROMIN
LOCNDMS   => YDEAERSRC%LOCNDMS
NTAER     => YDEAERSRC%NTAER
NTYPAER   => YDEAERSRC%NTYPAER
NDDUST    => YDEAERSRC%NDDUST
NSSALT    => YDEAERSRC%NSSALT
NDMSO     => YDEAERSRC%NDMSO
NPIST     => YDEAERSRC%NPIST
KSTPDBG   => YDMODEL%YRML_PHY_AER%YREDBUG%KSTPDBG
NSTPDBG   => YDMODEL%YRML_PHY_AER%YREDBUG%NSTPDBG
NAERWND   => YDEAERSRC%NAERWND
NAERLISI  => YDMODEL%YRML_PHY_AER%YREAERLID%NAERLISI
NDUSRCP   => YDEAERMAP%NDUSRCP
RAERDUB   => YDEAERSRC%RAERDUB
RDDUAER   => YDEAERMAP%RDDUAER
RFCTDUR   => YDEAERSRC%RFCTDUR
RFCTSSR   => YDEAERSRC%RFCTSSR
RLATVOL   => YDEAERSRC%RLATVOL
RLONVOL   => YDEAERSRC%RLONVOL
RVSEDSS   => YDEAERSNK%RVSEDSS 
RVSEDDU   => YDEAERSNK%RVSEDDU
RVSEDOM   => YDEAERSNK%RVSEDOM
RVSEDBC   => YDEAERSNK%RVSEDBC
RVSEDSU   => YDEAERSNK%RVSEDSU
RVSEDNI   => YDEAERSNK%RVSEDNI
RVSEDAM   => YDEAERSNK%RVSEDAM
RVDEPSS   => YDEAERSNK%RVDEPSS
RVDEPDU   => YDEAERSNK%RVDEPDU
RVDEPOM   => YDEAERSNK%RVDEPOM
RVDEPBC   => YDEAERSNK%RVDEPBC
RVDEPSU   => YDEAERSNK%RVDEPSU
RVDEPNI   => YDEAERSNK%RVDEPNI
RVDEPAM   => YDEAERSNK%RVDEPAM
RWDEPSS   => YDEAERSNK%RWDEPSS
RWDEPOM   => YDEAERSNK%RWDEPOM
RWDEPBC   => YDEAERSNK%RWDEPBC
RWDEPSU   => YDEAERSNK%RWDEPSU
RWDEPNI   => YDEAERSNK%RWDEPNI
RWDEPAM   => YDEAERSNK%RWDEPAM
RWDEPDU   => YDEAERSNK%RWDEPDU
RSUCV1    => YDEAERSNK%RSUCV1
RSUCV2    => YDEAERSNK%RSUCV2
NAERVOLC  => YDEAERVOL%NAERVOLC
NAERVOLE  => YDEAERVOL%NAERVOLE
NVOLDATS  => YDEAERVOL%NVOLDATS
NVOLERUP  => YDEAERVOL%NVOLERUP
NVOLERUZ  => YDEAERVOL%NVOLERUZ
NVOLOPTP  => YDEAERVOL%NVOLOPTP
NVOLHOMO  => YDEAERVOL%NVOLHOMO
NINTERPT  => YDEAERVOL%NINTERPT
RAERVOLC  => YDEAERVOL%RAERVOLC
RAERVOLE  => YDEAERVOL%RAERVOLE
RVOLERUZ  => YDEAERVOL%RVOLERUZ
RVSEDVOL  => YDEAERVOL%RVSEDVOL
RVDEPVOL  => YDEAERVOL%RVDEPVOL
RWDEPVOL  => YDEAERVOL%RWDEPVOL

!      ----------------------------------------------------------------

!*       1.       DEFAULT VALUES OF PARAMETERS
!                 ----------------------------

NMAXTAER=9
! the 8 types and assumed number of bins are:
!  NTYPAER    bins  type
!     1       1- 3  sea-salt  0.03 - 0.5 -  5  - 20 microns
!     2       4- 6  dust      0.03 - 0.5 - 0.9 - 20 microns
!     3       7- 8  POM    hydrophilic, hydrophobic
!     4       9-10  BC     hydrophilic, hydrophobic
!     5      11-12  SO4/SO2 including sulfate prognostic stratospheric aerosols (SO4 is 11)
!     6      13-14  Nitrate fine and coarse
!     7      15     Ammonium
!     8      16     fly ash
!     9      17-18   volcanic SO2/SO4
 
DO JAER=1,NMAXTAER
  NTYPAER(JAER)=0
ENDDO
NTYPAER(1)=3
NTYPAER(2)=3
NTYPAER(3)=2
NTYPAER(4)=2
NTYPAER(5)=2

RVSEDSS(:)= 0._JPRB
RVSEDDU(:)= 0._JPRB
RVSEDOM(:)= 0._JPRB
RVSEDBC(:)= 0._JPRB
RVSEDSU(:)= 0._JPRB
RVSEDNI(:)= 0._JPRB
RVSEDAM= 0._JPRB

RVDEPSS(:)= 0._JPRB
RVDEPDU(:)= 0._JPRB
RVDEPOM(:)= 0._JPRB
RVDEPBC(:)= 0._JPRB
RVDEPSU(:)= 0._JPRB
RVDEPNI(:)= 0._JPRB
RVDEPAM= 0._JPRB

RWDEPSS(:)= 0._JPRB
RWDEPDU(:)= 0._JPRB
RWDEPOM(:)= 0._JPRB
RWDEPBC(:)= 0._JPRB
RWDEPSU(:)= 0._JPRB
RWDEPNI(:)= 0._JPRB
RWDEPAM= 0._JPRB

NSTPDBG=10
DO J=1,NSTPDBG
  KSTPDBG(J)=-999
ENDDO

NBCOPTP = 1
NDDOPTP = 3
NOMOPTP = 1
NSSOPTP = 1
NSUOPTP = 1
NVISWL  = 7

RSUCV1  = 0._JPRB
RSUCV2  = 0._JPRB
RDMSMIN = 0._JPRB

NWHTDDEP = 0
NWHTSCAV = 0
NWHTSEDM = 0
NINDDDEP(:) = 0
NINDSCAV(:) = 0
NINDSEDM(:) = 0

! Default to backwards compatibility for now
LSEASALT_RH80 = .TRUE.

IF (NAERO == 0) THEN
  LEPAERO  =.FALSE.
  LAERCLIMG=.FALSE.
  LAERCLIMZ=.FALSE.
  LAERCLIST=.FALSE.
  LDRYDEPVEL_DYN=.FALSE.

  LAERDRYDP=.FALSE.
  LAERGTOP =.FALSE.
  LAERHYGRO=.FALSE.
  LAERNGAT =.FALSE.
  LAERSCAV =.FALSE.
  LAERSCAV_CHEM =.FALSE.
  LAERSOA_CHEM =.FALSE.
  LAERSEDIM=.FALSE.
  LAERSURF =.FALSE.
  LAERELVS =.FALSE.
  LAER6SDIA=.FALSE.
  LAERCCN  =.FALSE.
  LAERCSTR =.FALSE.
  LAERRRTM =.FALSE.
  LAERUVP  =.FALSE. 
  LOCNDMS  =.FALSE.
  NDMSO = 0

  NAERLISI =0
  NDUSRCP(:) = 0
  NWHTSCAV =0

  LAERDIAG1=.FALSE.
  LAERDIAG2=.FALSE.

  LAERVOL = .FALSE.
  NAERVOLC= 0
  NAERVOLE= 0
  NINTERPT= 0
  NVOLERUP= 0
  NVOLOPTP= 0
  NVOLHOMO= 0
  NVOLERUZ(:)= 0
  RAERVOLC(:,:)=0._JPRB
  RAERVOLE(:,:)=0._JPRB
  RVOLERUZ(:)= 1._JPRB
  RVSEDVOL = 0._JPRB 
  RVDEPVOL = 0._JPRB 
  RWDEPVOL = 0._JPRB 
 
  IF (YDERAD%NAERMACC == 1) THEN
    LAERRRTM=.TRUE.
    CALL SU_AERP(YDEAERATM,YDMODEL%YRML_PHY_AER,YDCOMPO)
    CALL SU_AEROP(YDEAERATM,YDMODEL%YRML_PHY_AER%YREAERLID,YDEAERSRC)
  ENDIF    

ELSE
!-- define a default configuration that can be modified through the "naeaer" namelist

  LEPAERO  =.TRUE.
  LAERCLIMG=.FALSE.
  LAERCLIMZ=.FALSE.
  LAERCLIST=.FALSE.

  LAERDRYDP=.TRUE.
  LAERGTOP =.TRUE.
  LAERHYGRO=.TRUE.
  LAERNGAT =.TRUE.
  LAERSCAV =.TRUE.
  LAERSCAV_CHEM =.FALSE.
  LAERSEDIM=.TRUE.
  LAERSURF =.TRUE.
  LAERELVS =.FALSE. 
  LAER6SDIA=.FALSE.
  LAERCCN  =.FALSE.
  LAERCSTR =.FALSE.
  LAERRRTM =.FALSE.
  LAERUVP  =.TRUE. 
  LOCNDMS  =.TRUE.
  LDRYDEPVEL_DYN=.TRUE.
  NDMSO = 2
  NPIST = 1

  NTYPAER(1)=3
  NTYPAER(2)=3
  NTYPAER(3)=2
  NTYPAER(4)=2
  NTYPAER(5)=2
!-- Nitrates set later
  NTYPAER(6)=0
  NTYPAER(7)=0 
!-- NB: if volcanic activity is to be accounted for, it has to appear in naerad
  NTYPAER(8)=0
  NTYPAER(9)=0 

  NAERLISI  =1
!-- NWHTDDEP, NWHTSCAV, NWHTSEDM respectively define which aerosols are
!   dery deposited,  scavenged and sedimented
  NWHTDDEP  =0
  NWHTSCAV  =0
  NWHTSEDM  =0

  LAERDIAG1=.FALSE.
  LAERDIAG2=.FALSE.

!-- NB: if volcanic activity is to be accounted for, LAERVOL has to appear in naerad
  LAERVOL = .FALSE.
!-- and the other parameters have to be potentially defined in naervol
  NAERVOLC= 0
  NAERVOLE= 0
  NINTERPT= 0 
  NVOLERUP= 0
  NVOLOPTP= 1              ! SO4 as taken default value for optp.prop. of volcanic aerosols
  NVOLHOMO= 0
  NVOLERUZ(:)= 0
  RAERVOLC(:,:)=0._JPRB
  RAERVOLE(:,:)=0._JPRB
  RVOLERUZ(:)= 1._JPRB  
  RVSEDVOL = 0._JPRB
  RVDEPVOL = 0._JPRB
  RWDEPVOL = 0._JPRB
  
  LAERINIT =.FALSE.


!-- default value are for use of "plain" or "gusty" 10-m wind as predictor for SS and DU 
  NAERWND  = 2
!--  other values would be: (see *aer_src*)
!- NAERWND = 0 for "plain" 10-m wind as predictor for sea salt and desert dust emissions
!- NAERWND = 1 for wind+gust in sea salt emission
!- NAERWND = 2 for wind+gust in dust emission
!- NAERWND = 3 for wind+gust in sea salt and dust emissions

!-- SSalt : 1 is Monahan et al. 1986
!           2 is a la LSCE
!           3 is Grythe et al (2014) adapted
  NSSALT =3

!-- DDust : 2 is "a la Ginoux et al., 2001"   =f(DEP*WND3 +filter on ALUV and FrBaS) NB: now obsolete
!           3 is "pre-operational" with filter on StDevOrog, MODIS Albedo
  NDDUST =3       
  RAERDUB=1.E-11_JPRB   !  dust emission potential modulated by the areas' RDDUAER  
!                       !  (default value when gustiness is accounted for in dust emission)
! NB: if no gustiness is accounted for (NAERWND=0, explicit need to enter RAERDUB ~5.E-11

!-- default values are for use of 10-m wind as predictor for SS and DU
  RFCTDU     = 1.0_JPRB
  RFCTSS     = 1.0_JPRB  
  RFCTDUR    = 1.0_JPRB   ! in preliminary tests rfctdur=0.40
  RFCTSSR    = 1.0_JPRB   !                      rfctssr=0.52 
  NDUSRCP(:) = 1

!-- dry deposition as in GEMS
  NDRYDEP = 1

!-- minimum oceanic production of DMS
  RDMSMIN = 5.E-11_JPRB

ENDIF

!-- from BEN

LAEROMIN=.FALSE.

!- note that NAERCONF is now irrelevant
NAERCONF=-99
NXT3DAER=0
NINIDAY=19000101

NTAER  =0
 
REPSCAER=1.E-20_JPRB

RBCPHIL = 0.2_JPRB
RBCPHOB = 1.0_JPRB-RBCPHIL
ROMPHIL = 0.5_JPRB
ROMPHOB = 1.0_JPRB-ROMPHIL

ZDDUAER(:) = 1.00_JPRB
RDDUAER(:) = 0.0_JPRB
RDDUSRC(:,:)= 0.0_JPRB
NDUSRCP(:) = 1
RDUSRCP(:,:) = 0.0_JPRB

!* Default values for RDDUAER
RDDUAER(1)=1.0_JPRB
RDDUAER(2)=1.0_JPRB
RDDUAER(3)=0.5_JPRB
RDDUAER(4)=0.6_JPRB
RDDUAER(5)=0.6_JPRB
RDDUAER(6)=1.0_JPRB
RDDUAER(7)=1.0_JPRB
RDDUAER(8)=1.0_JPRB
RDDUAER(9)=1.0_JPRB
RDDUAER(10)=1.0_JPRB
RDDUAER(11)=1.0_JPRB
RDDUAER(12)=1.0_JPRB
RDDUAER(13)=0.0_JPRB
RDDUAER(14)=0.2_JPRB
RDDUAER(15)=0.5_JPRB
RDDUAER(16)=1.0_JPRB
RDDUAER(17)=1.0_JPRB
RDDUAER(18)=0.5_JPRB
RDDUAER(19)=0.5_JPRB
RDDUAER(20)=0.8_JPRB
RDDUAER(21)=1.2_JPRB
RDDUAER(22)=1.5_JPRB
RDDUAER(23)=1.5_JPRB
RDDUAER(24)=0.5_JPRB
RDDUAER(25)=1.0_JPRB
RDDUAER(26)=0.5_JPRB
RDDUAER(27)=1.0_JPRB
RDDUAER(28)=0.5_JPRB
RDDUAER(29)=1.0_JPRB
RDDUAER(30)=1.0_JPRB
RDDUAER(31)=0.1_JPRB
RDDUAER(32)=0.1_JPRB
RDDUAER(33)=0.3_JPRB
RDDUAER(34)=0.8_JPRB
RDDUAER(35)=0.5_JPRB
RDDUAER(36)=0.4_JPRB
RDDUAER(37)=0.6_JPRB

!* default reference values for threshold speed and reference particle radius
! -- 1 N & S America, Europe
RDUSRCP(1,1) = 6.0_JPRB
RDUSRCP(1,2) = 5.0_JPRB
! -- 2 Russia, Urals
RDUSRCP(2,1) = 6.0_JPRB
RDUSRCP(2,2) = 5.0_JPRB
! -- 3  Africa, Sahara, S. Africa
RDUSRCP(3,1) = 6.0_JPRB
RDUSRCP(3,2) = 5.0_JPRB
! -- 4 Australasia
RDUSRCP(4,1) = 4.0_JPRB
RDUSRCP(4,2) = 5.0_JPRB
! -- 5 Asian deserts
RDUSRCP(5,1) = 3.5_JPRB
RDUSRCP(5,2) = 5.0_JPRB
! -- 6 dry lands of S.America
RDUSRCP(6,1) = 4.0_JPRB
RDUSRCP(6,2) = 5.0_JPRB
! -- 7 the rest (Japan, Greenland, Antarctica)
RDUSRCP(7,1) = 4.0_JPRB
RDUSRCP(7,2) = 5.0_JPRB

!-- default values are for use of 10-m wind as predictor for SS and DU
RFCTDU     = 1.0_JPRB
RFCTSS     = 1.0_JPRB  
!* New defaults taken from previous namelist; stj - 27-10-2010
RFCTDUR    = 1.0_JPRB
RFCTSSR    = 1.0_JPRB
CLAERWND(0) = '10-M WIND AS PREDICTOR FOR SS AND DU         '
CLAERWND(1) = 'PREDICTORS: WIND GUST FOR SS, 10M-WIND FOR DU'
CLAERWND(2) = 'PREDICTORS: WIND GUST FOR DU, 10M-WIND FOR SS'
CLAERWND(3) = 'WIND GUST AS PREDICTORS FOR SS AND DU        '


!     ------------------------------------------------------------------

!*       2.       INITIALIZE GEOGRAPHICALLY-DEPENDENT AEROSOL PARAMETERS
!                 ------------------------------------------------------

! Canada                     1     1.    
! Alaska                     2     1.   
! USA                        3     1.    
! Central America            4     0.60  
! South America              5     0.60 
! Brazil                     6     1.    
! Iceland                    7     1.   
! Ireland                    8     1.   
! Britain                    9     1.    
! Cont'al Europe            10     1.    
! Russia (Europe)           11     1.   
! Russia (Georgia)          12     1.    

! Northern Sahara           13     0.00  *now represented by 34-37
! Central Africa            14     0.20  
! Southern Africa           15     0.50  

! Siberia                   16     1.   
! Asian deserts             17     1.    

! Saudi Arabia              18     0.50  
! Irak, Iran, Pakistan      19     0.50  

! Central Asia Taklamakan   20     0.40  
! India                     21     0.6   

! Mongolia and Gobi         22     1.5   
! Central China             23     1.5   

! South China               24     0.5   
! Japan, South Korea        25     1.0   

!-- padding Asia            26     0.5   

! Tropical Pacific Islands  27     1.    
! Australia. New Zealand    28     0.5   
!   
! Greenland                 29     1.    
! Antarctica                30     1.    

! Additional areas -----------------------
! Atacama and Uyuni         31     0.1  
! Pipanaco and others       32     0.1   
! Argentinian pampas        33     0.3   
! Southern Sahara (West)    34     0.80  
! Southern Sahara (East)    35     0.50  
! Northern Sahara (West)    36     0.40  
! Northern Sahara (East)    37     0.60  
!==============================

! USA                        3
ZDDUAER( 3) = 1.00_JPRB

! Central America            4
ZDDUAER( 4) = 0.60_JPRB

! South America              5
ZDDUAER( 5) = 0.60_JPRB

! Russia (Georgia)          12
ZDDUAER(12) = 1.00_JPRB

! Sahara                    13
! Central Africa            14
! Southern Africa           15
ZDDUAER(13) = 0.00_JPRB
ZDDUAER(14) = 0.20_JPRB
ZDDUAER(15) = 0.50_JPRB

! Siberia                   16 
! Asian deserts             17

ZDDUAER(16) = 1.00_JPRB
ZDDUAER(17) = 1.00_JPRB

! Saudi Arabia              18
! Irak, Iran, Pakistan      19
ZDDUAER(18) = 0.50_JPRB
ZDDUAER(19) = 0.50_JPRB

! Central Asia Taklamakan   20
! India                     21
ZDDUAER(20) = 0.40_JPRB
ZDDUAER(21) = 0.60_JPRB

! Mongolia and Gobi         22
! Central China             23
ZDDUAER(22) = 1.50_JPRB
ZDDUAER(23) = 1.50_JPRB

! South China         24
! Japan, South Korea        25
ZDDUAER(24) = 0.50_JPRB
ZDDUAER(25) = 1.00_JPRB

!-- padding Asia            26 
ZDDUAER(26) = 0.50_JPRB

! Tropical Pacific Islands  27
! Australia. New Zealand    28
ZDDUAER(27) = 1.00_JPRB
ZDDUAER(28) = 0.50_JPRB

! Atacama and other areas, Argentinian pampas
ZDDUAER(31) = 0.10_JPRB
ZDDUAER(32) = 0.10_JPRB
ZDDUAER(33) = 0.30_JPRB

! Southern Sahara West
ZDDUAER(34) = 0.80_JPRB

! Southern Sahara East
ZDDUAER(35) = 0.50_JPRB

! Northern Sahara West
ZDDUAER(36) = 0.40_JPRB

! Northern Sahara East
ZDDUAER(37) = 0.60_JPRB

!     ------------------------------------------------------------------

!*       2.       READ VALUES OF PROGNOSTIC AEROSOL CONFIGURATION
!                 -----------------------------------------------


IF(NAERO > 0) THEN
 CALL POSNAM(NULNAM,'NAEAER')
 READ (NULNAM,NAEAER)
 IF (LAERVOL) THEN
   CALL POSNAM(NULNAM,'NAEVOL')
   READ (NULNAM,NAEVOL)
 ENDIF 
ENDIF

IF (NINDAT == NINIDAY .AND. NSSSSS == 00000) THEN
  LAERCLIST=.TRUE.
ENDIF
IF (LAERNITRATE) THEN
  NTYPAER(6)=2            ! Nitrate (fine and coarse)
  NTYPAER(7)=1            ! Ammonium
ENDIF

!-- if LAERCHEM is set, we use SO2 oxidation from the chemistry scheme,
!   and the aerosol scheme does not need its own tracer.

IF (LAERCHEM .AND. NTYPAER(5)==2) THEN
  NTYPAER(5)=1
ENDIF

!-- if some volcanic aerosols are present (LAERVOL=true in NAERAD), default 
!   configuration NTYPAER((6) and defaults values for volcanic optical 
!   properties and volcanic eruption handling are set up (if nothing 
!   else has been read in from namelist NAEVOL)
!
IF (LAERVOL) THEN
  NTYPAER(8)=1            ! fly ash
  NTYPAER(9)=2            ! SO4 and SO2 of volcanic origin
  IF (NVOLERUP == 0) THEN
    NVOLERUP = 1          ! a priori no knowledge of the height distribution of the plume
  ENDIF                   ! if such knowledge exists NVOLERUP=2 and provide a proper file ...
ENDIF


!*       2.1      DEFINING THE CONFIGURATION FOR DRY DEPOSITION
!                 ---------------------------------------------

!-- what is being dry deposited
!IF (NWHTDDEP == 0) THEN            ! all aerosols and SO2     NB: default configuration
  NTDDEP =NACTAERO
  DO JAER=1,NTDDEP
    NINDDDEP(JAER)=JAER
  ENDDO
!ENDIF


!*       2.2      DEFINING THE CONFIGURATION FOR SEDIMENTATION
!                 --------------------------------------------

!-- what is being sedimentated
IF (NWHTSEDM == 0) THEN             ! 3rd bin SS, 3rd bin DU, 2nd bin NI   NB:  default configuration
  NTSEDM =2
  NINDSEDM(1)=NTYPAER(1)
  NINDSEDM(2)=NTYPAER(1)+NTYPAER(2)
  IF (LAERVOL) THEN
    NTSEDM = NTSEDM+2
    NINDSEDM(NTSEDM-1)=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+NTYPAER(5)+NTYPAER(6)+NTYPAER(7)+1
    NINDSEDM(NTSEDM)=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+NTYPAER(5)+NTYPAER(6)+NTYPAER(7)+2
  ENDIF
  IF (LAERNITRATE) THEN
    NTSEDM = NTSEDM+1
    NINDSEDM(NTSEDM)=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+NTYPAER(5)+2
  ENDIF
ELSEIF (NWHTSEDM == 4) THEN         ! 2nd-3rd bin SS, 2nd-3rd bin DU, 2 bins NI
  NTSEDM =4
  NINDSEDM(1)=NTYPAER(1)-1
  NINDSEDM(2)=NTYPAER(1)
  NINDSEDM(3)=NTYPAER(1)+NTYPAER(2)-1
  NINDSEDM(4)=NTYPAER(1)+NTYPAER(2)
  IF (LAERNITRATE) THEN
    NTSEDM = NTSEDM+1
    NINDSEDM(NTSEDM)=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+NTYPAER(5)+2
  ENDIF
ELSEIF (NWHTSEDM == 3) THEN         ! 2nd-3rd bin SS, 2nd-3rd bin DU, hydrophilic OM, SO4, NI, AM
  NTSEDM =6
  NINDSEDM(1)=NTYPAER(1)-1
  NINDSEDM(2)=NTYPAER(1)
  NINDSEDM(3)=NTYPAER(1)+NTYPAER(2)-1
  NINDSEDM(4)=NTYPAER(1)+NTYPAER(2)
  NINDSEDM(5)=NTYPAER(1)+NTYPAER(2)+1
  NINDSEDM(6)=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+1
  IF (LAERNITRATE) THEN
    NTSEDM = NTSEDM+3
    NINDSEDM(NTSEDM-2)=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+NTYPAER(5)+1
    NINDSEDM(NTSEDM-1)=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+NTYPAER(5)+2
    NINDSEDM(NTSEDM)=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+NTYPAER(5)+NTYPAER(6)+1
  ENDIF
ELSEIF (NWHTSEDM == 2) THEN         ! all SS, all DU, hydrophilic BC and OM, and SO4 aerosols
  NTSEDM =9
  DO JAER=1,7
    NINDSEDM(JAER)=JAER
  ENDDO
  NINDSEDM(8)=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+1
  NINDSEDM(9)=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+1
  IF (LAERNITRATE) THEN
    NTSEDM = NTSEDM+3
    NINDSEDM(NTSEDM-2)=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+NTYPAER(5)+1
    NINDSEDM(NTSEDM-1)=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+NTYPAER(5)+2
    NINDSEDM(NTSEDM)=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+NTYPAER(5)+NTYPAER(6)+1
  ENDIF
ELSEIF (NWHTSEDM == 1) THEN         ! all considered aerosols
  NTSEDM  = NACTAERO
  DO JAER=1,NTSEDM
    NINDSEDM(JAER)=JAER
  ENDDO
ENDIF



!*       2.3      DEFINING THE CONFIGURATION FOR SCAVENGING
!                 -----------------------------------------

!-- what is being scavenged
IF (NWHTSCAV == 0) THEN             ! all aerosols             NB: default configuration
  NTSCAV =11
  DO JAER=1,NTSCAV
    NINDSCAV(JAER)=JAER
  ENDDO
  IF (LAERVOL) THEN
    NTSCAV = NTSCAV+2
    NINDSCAV(NTSCAV-1)=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+NTYPAER(5)+NTYPAER(6)+NTYPAER(7)+1
    NINDSCAV(NTSCAV)=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+NTYPAER(5)+NTYPAER(6)+NTYPAER(7)+2
  ENDIF
  IF (LAERNITRATE) THEN
    NTSCAV = NTSCAV+3
    NINDSCAV(NTSCAV-2)=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+NTYPAER(5)+1
    NINDSCAV(NTSCAV-1)=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+NTYPAER(5)+2
    NINDSCAV(NTSCAV)=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+NTYPAER(5)+NTYPAER(6)+1
  ENDIF
ELSEIF (NWHTSCAV == 4) THEN         ! 3rd bin SS, 3rd bin DU, SO4, NI, AM
  NTSCAV =3
  NINDSCAV(1)=NTYPAER(1)
  NINDSCAV(2)=NTYPAER(1)+NTYPAER(2)
  NINDSCAV(3)=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+1
  IF (LAERNITRATE) THEN
    NTSCAV = NTSCAV+3
    NINDSCAV(NTSCAV-2)=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+NTYPAER(5)+1
    NINDSCAV(NTSCAV-1)=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+NTYPAER(5)+2
    NINDSCAV(NTSCAV)=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+NTYPAER(5)+NTYPAER(6)+1
  ENDIF
ELSEIF (NWHTSCAV == 3) THEN         ! 2nd-3rd bin SS, 2nd-3rd bin DU, hydrophilic OM, SO4, NI, AM
  NTSCAV =6
  NINDSCAV(1)=NTYPAER(1)-1
  NINDSCAV(2)=NTYPAER(1)
  NINDSCAV(3)=NTYPAER(1)+NTYPAER(2)-1
  NINDSCAV(4)=NTYPAER(1)+NTYPAER(2)
  NINDSCAV(5)=NTYPAER(1)+NTYPAER(2)+1
  NINDSCAV(6)=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+1
  IF (LAERNITRATE) THEN
    NTSCAV = NTSCAV+3
    NINDSCAV(NTSCAV-2)=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+NTYPAER(5)+1
    NINDSCAV(NTSCAV-1)=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+NTYPAER(5)+2
    NINDSCAV(NTSCAV)=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+NTYPAER(5)+NTYPAER(6)+1
  ENDIF
ELSEIF (NWHTSCAV == 2) THEN         ! all SS, all DU, hydrophilic BC and OM, SO4 and NI AM aerosols
  NTSCAV = 9
  DO JAER=1,7
    NINDSCAV(JAER)=JAER
  ENDDO
  NINDSCAV(8)=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+1
  NINDSCAV(9)=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+1
  IF (LAERNITRATE) THEN
    NTSCAV = NTSCAV+3
    NINDSCAV(NTSCAV-2)=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+NTYPAER(5)+1
    NINDSCAV(NTSCAV-1)=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+NTYPAER(5)+2
    NINDSCAV(NTSCAV)=NTYPAER(1)+NTYPAER(2)+NTYPAER(3)+NTYPAER(4)+NTYPAER(5)+NTYPAER(6)+1
  ENDIF
ELSEIF (NWHTSCAV == 1) THEN         ! all considered aerosols (including SO2)
  NTSCAV  = NACTAERO
  DO JAER=1,NTSCAV
    NINDSCAV(JAER)=JAER
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*       3.       DISTRIBUTE DUST AEROSOL SOURCE FUNCTIONS
!                 ----------------------------------------

IF (NTYPAER(2) /= 9) THEN
  RDDUSRC(:,1)=0.3_JPRB
  ! online dry deposition increases a lot dry dep for dust bin 2 and 3 => need
  ! to increase sources to compensate
  IF (LDRYDEPVEL_DYN) THEN
    RDDUSRC(:,2)=1._JPRB
    RDDUSRC(:,3)=7._JPRB
  ELSE
    RDDUSRC(:,2)=0.8_JPRB
    RDDUSRC(:,3)=5.5_JPRB
  ENDIF
ELSE
  RDDUSRC(:,:)=1.0_JPRB
ENDIF
  
ZDEGRAD=180._JPRB/RPI
DO JL=1,NGPTOT
  ZLON=YDGSGEOM_NB%GELAM(JL)*ZDEGRAD
  ZLAT=ASIN(YDGSGEOM_NB%GEMU(JL))*ZDEGRAD

  ZBNDA= 30._JPRB+(36._JPRB -ZLAT)*14._JPRB/24._JPRB
  ZBNDB= 30._JPRB+(36._JPRB -ZLAT)*40._JPRB/16._JPRB
  ZBNDC= 38._JPRB+(ZLON-124._JPRB)*12._JPRB/29._JPRB
  ZBNDD= 32._JPRB-(ZLON-243._JPRB)* 6._JPRB/21._JPRB

!-- Eastern border Canada/USA
  ZBNDE= 49._JPRB
  IF (ZLON > 268._JPRB .AND. ZLON < 277._JPRB) THEN
    ZBNDE= 49._JPRB-(ZLON-268._JPRB)*7._JPRB/9._JPRB
  ELSEIF (ZLON >= 277._JPRB .AND. ZLON < 285._JPRB) THEN
    ZBNDE= 42._JPRB+(ZLON-277._JPRB)*2._JPRB/8._JPRB
  ELSEIF (ZLON >= 285._JPRB .AND. ZLON < 310._JPRB) THEN
    ZBNDE= 44._JPRB+(ZLON-285._JPRB)*3._JPRB/25._JPRB
  ENDIF

!-- limits Britain
  ZLONGB=-9999._JPRB
  IF (ZLON > 354._JPRB .AND. ZLON < 360._JPRB) THEN
    ZLONGB=ZLON
  ELSEIF (ZLON >= 0._JPRB .AND. ZLON < 3._JPRB) THEN
    ZLONGB=ZLON+360._JPRB
  ENDIF
  ZBNDF= 47._JPRB+(ZLONGB-349._JPRB)*4.5_JPRB/14._JPRB

!-- limits Ireland
  ZBNDG= 61._JPRB-(ZLON-349._JPRB)*7._JPRB/6._JPRB
  ZBNDH= 45._JPRB+(ZLON-349._JPRB)*9._JPRB/6._JPRB

!-- Western border Brazil
  IF (ZLAT <= 4._JPRB .AND. ZLAT > 2._JPRB) THEN
    ZBNDI= 296._JPRB
  ELSEIF (ZLAT <= 2._JPRB .AND. ZLAT > -4._JPRB) THEN
    ZBNDI= 290._JPRB
  ELSEIF (ZLAT <= -4._JPRB .AND. ZLAT > -7._JPRB) THEN
    ZBNDI= 290._JPRB-(-4._JPRB-ZLAT)*4._JPRB/3._JPRB
  ELSEIF (ZLAT <= -7._JPRB .AND. ZLAT > -11._JPRB) THEN
    ZBNDI= 286._JPRB+(-7._JPRB-ZLAT)*4._JPRB/4._JPRB
  ENDIF

  IF (ZLAT <= -11._JPRB .AND. ZLAT > -18._JPRB) THEN
    ZBNDJ= 294._JPRB+(-11._JPRB-ZLAT)*8._JPRB/7._JPRB
  ELSEIF (ZLAT <= -18._JPRB .AND. ZLAT > -27._JPRB) THEN
    ZBNDJ= 302._JPRB+(-18._JPRB-ZLAT)*4._JPRB/9._JPRB
  ELSEIF (ZLAT <= -27._JPRB .AND. ZLAT > -30._JPRB) THEN
    ZBNDJ= 306._JPRB-(-27._JPRB-ZLAT)*3._JPRB/3._JPRB
  ELSEIF (ZLAT <= -30._JPRB .AND. ZLAT >= -34._JPRB) THEN
    ZBNDJ= 303._JPRB+(-30._JPRB-ZLAT)*4._JPRB/4._JPRB
  ENDIF

!-- Northern border India
  IF (ZLON > 70._JPRB .AND. ZLON <= 90._JPRB) THEN
    ZBNDK= 35._JPRB-(ZLON-70._JPRB)*0.5_JPRB
  ENDIF

!-- South border of Asian deserts
  IF (ZLON > 90._JPRB .AND. ZLON <= 135._JPRB) THEN
    ZBNDL= 25._JPRB+(ZLON-90._JPRB)*15._JPRB/45._JPRB
  ENDIF

!-- North limit of the Argentinian pampas
  IF (ZLON > 285._JPRB .AND. ZLON <= 297._JPRB) THEN
    ZBNDM= -42._JPRB+(ZLON-285._JPRB)*6._JPRB/12._JPRB 
  ENDIF

  IFF=0
 
!-- North America
!----- Canada
  IF ( ZLAT >= ZBNDE .AND.&
    &      (ZLON > 190._JPRB .AND. ZLON < 330._JPRB) ) THEN
    IFF=1
!----- USA
  ELSEIF ( (ZLAT >= ZBNDD .AND. ZLAT < ZBNDE )&
    &      .AND. (ZLON > 190._JPRB .AND. ZLON < 330._JPRB) ) THEN
    IFF=3
  ENDIF
!-- Alaska
  IF ( (ZLAT < 72._JPRB .AND. ZLAT > 52._JPRB)&
    & .AND. (ZLON > 190._JPRB .AND. ZLON <= 219._JPRB) ) THEN
    IFF=2
  ENDIF

!-- Central America
  IF (ZLAT < ZBNDD .AND.&
    & (ZLON > 190._JPRB .AND. ZLON < 330._JPRB) ) THEN
    IFF=4
  ENDIF

!-- South America
  IF ( ZLAT < 12._JPRB .AND.&
    & (ZLON > 190._JPRB .AND. ZLON < 330._JPRB) ) THEN
    IFF=5
  ENDIF
!-- Brazil
  IF ( (ZLAT <= 4._JPRB .AND. ZLAT > 2._JPRB)&
    & .AND. (ZLON >= 296._JPRB .AND. ZLON <= 300._JPRB) ) THEN
    IFF=6 
  ENDIF
  IF ( (ZLAT <= 2._JPRB .AND. ZLAT > -11._JPRB)&
    & .AND. (ZLON >= ZBNDI .AND. ZLON < 330._JPRB) ) THEN
    IFF=6
  ENDIF
  IF ( (ZLAT <= -11._JPRB .AND. ZLAT >= -34._JPRB)&
    & .AND. (ZLON >= ZBNDJ .AND. ZLON < 330._JPRB) ) THEN
    IFF=6
  ENDIF

!-- Western Europe
  IF ( ZLAT > 36._JPRB .AND. ( ZLON >= 330._JPRB .OR. ZLON <= 30._JPRB) ) THEN
    IFF=10
  ENDIF

!----- Iceland
  IF ( (ZLAT < 67._JPRB .AND. ZLAT > 63._JPRB)&
    & .AND. ( ZLON > 335._JPRB .AND. ZLON < 353._JPRB) ) THEN
    IFF=7
  ENDIF
!----- Britain  
  IF ( (ZLAT < 63._JPRB .AND. ZLAT > ZBNDF)&
    & .AND. ( ZLON > 354._JPRB .OR. ZLON < 3._JPRB) ) THEN
    IFF=9
  ENDIF
!----- Ireland
  IF ( (ZLAT < ZBNDG .AND. ZLAT > ZBNDH)&
    & .AND. ( ZLON > 349._JPRB .AND. ZLON < 355._JPRB) ) THEN
    IFF=8
  ENDIF


!-- Russia to Urals
  IF ( ZLON > 30._JPRB .AND. ZLON <= 70._JPRB ) THEN
    IF ( ZLAT > 51._JPRB ) THEN
      IFF=11
    ELSEIF ( ZLAT > 36._JPRB ) THEN
      IFF=12
    ENDIF
  ENDIF

!-- Northern Sahara
!  if ( ( zlat <= 36._JPRB .and. zlat >= 21._JPRB) &
!    & .and. ( zlon >= 330._JPRB .or. zlon <= zbnda) ) then
!    iff=13
!-- Northern Sahara (West)
  IF ( ( ZLAT <= 36._JPRB .AND. ZLAT >= 21._JPRB)&
    & .AND. ( ZLON >= 330._JPRB .OR. ZLON < 2._JPRB) ) THEN
    IFF=36
!-- Northern Sahara (East)
  ELSEIF ( ( ZLAT <= 36._JPRB .AND. ZLAT >= 21._JPRB)&
    & .AND. ( ZLON >= 2._JPRB .OR. ZLON <= ZBNDA) ) THEN
    IFF=37
!-- Southern Sahara (West)
  ELSEIF ( ( ZLAT < 21._JPRB .AND. ZLAT >= 12._JPRB)&
    & .AND. ( ZLON >= 330._JPRB .OR. ZLON < 8._JPRB) ) THEN
    IFF=34
!-- Southern Sahara (East)
  ELSEIF ( ( ZLAT < 21._JPRB .AND. ZLAT >= 12._JPRB)&
    & .AND. ( ZLON >= 8._JPRB .AND. ZLON <= ZBNDA) ) THEN
    IFF=35
!-- Central Africa
  ELSEIF ( (ZLAT < 12._JPRB .AND. ZLAT >= -12._JPRB)&
    & .AND. ( ZLON >= 330._JPRB .OR. ZLON <= 60._JPRB) ) THEN
    IFF=14
!-- Southern Africa
  ELSEIF ( ZLAT < -12._JPRB .AND. ZLAT >= -60._JPRB&
    & .AND. ( ZLON >= 330._JPRB .OR. ZLON <= 60._JPRB) ) THEN
    IFF=15
  ENDIF


!-- Australasia
  IF (ZLON > 70._JPRB .AND. ZLON <= 190._JPRB) THEN
    IFF=26

!-- Siberia
    IF (ZLAT <= 90._JPRB .AND. ZLAT > 51._JPRB) THEN
      IFF=16

!-- Australasia
!---- Tropical Pacific Islands
    ELSEIF ( ZLAT > -10.5_JPRB) THEN
      IFF=27
!---- Australia
    ELSEIF ( ZLAT <= -10.5_JPRB .AND. ZLAT >= -60._JPRB) THEN
      IFF=28
    ENDIF
  ENDIF

!-- Asian deserts
  IF ((ZLON > 90._JPRB .AND. ZLON <= 135._JPRB)&
    & .AND. (ZLAT <= 51._JPRB .AND. ZLAT > ZBNDL)) THEN
      IFF=17
  ENDIF



!-- Saudi Arabia
 IF ((ZLAT <= 36._JPRB .AND. ZLAT >= 12._JPRB)&
    & .AND.( ZLON > ZBNDA .AND. ZLON < ZBNDB) ) THEN
    IFF=18
  ENDIF
!-- Irak, Iran, Pakistan
  IF ((ZLAT <= 36._JPRB   .AND. ZLAT >= 20._JPRB)&
    & .AND.( ZLON > ZBNDB .AND. ZLON < 70._JPRB) ) THEN
    IFF=19
  ENDIF



!-- Central Asia and India
  IF ( ZLON > 70._JPRB .AND. ZLON <= 90._JPRB) THEN
!----- Central Asia: Taklamakan
    IF (ZLAT <= 43._JPRB .AND. ZLAT >= ZBNDK) THEN
      IFF=20
!----- India
    ELSEIF (ZLAT <= ZBNDK .AND. ZLAT > 7._JPRB) THEN
      IFF=21
    ENDIF
  ENDIF
!-- other Gobi(s) in South Mongolia and Central China
  IF ( ZLAT <= 49._JPRB .AND. ZLAT > 35._JPRB) THEN
    IF (ZLON > 90._JPRB .AND. ZLON <= 110._JPRB)  THEN
      IFF=22
    ELSEIF (ZLON > 110._JPRB .AND. ZLON <= 125._JPRB) THEN
      IFF=23
    ENDIF
  ENDIF

!-- South China  
  IF ( (ZLON > 90._JPRB .AND. ZLON <= 135._JPRB) .AND.&
    & (ZLAT <= ZBNDL .AND. ZLAT > 7._JPRB) ) THEN
      IFF=24
  ENDIF



!-- Japan and S.Korea
  IF ( (ZLON > 124._JPRB .AND. ZLON < 153._JPRB)&
    & .AND. (ZLAT > 24._JPRB .AND. ZLAT < ZBNDC) ) THEN
    IFF=25
  ENDIF

!-- Greenland
  IF (ZLAT > 50._JPRB) THEN
    ZINCLAT=(90._JPRB-ZLAT)/40._JPRB*45._JPRB
    ZLONW=270._JPRB +ZINCLAT
    ZLONE=360._JPRB -ZINCLAT
    IF ( ZLON > ZLONW .AND. ZLON <  ZLONE ) THEN
      IFF=29
    ENDIF
  ENDIF

!-- Antarctica
  IF (ZLAT < -60._JPRB) THEN
    IFF=30
  ENDIF

!-- awaiting a proper recoding, new areas are set between iff=31 and 35

  IF ( ZLON > 285._JPRB .AND. ZLON < 295._JPRB) THEN
!- Atacama desert and Salar de Uyuni
    IF ( ZLAT < -16._JPRB  .AND. ZLAT > -28._JPRB) THEN
      IFF=31
    ENDIF
!- Salar de Pipanaco and other small ones
    IF ( ZLAT <= -28._JPRB .AND. ZLAT >  ZBNDM) THEN
      IFF=32
    ENDIF
  ENDIF
!- Argentianian pampas
  IF ( (ZLON > 285._JPRB .AND. ZLON < 297._JPRB)&
    & .AND. ZLAT <= ZBNDM ) THEN
    IFF=33
  ENDIF
       
!-- if area is recognized       
  IF (IFF /= 0) THEN
!-- either use the default value
    IF (RDDUAER(IFF) == 0._JPRB) THEN
      RDDUAER(IFF) = ZDDUAER(IFF)
    ELSE
!-- or what is read in via the namelist is kept as such
  ENDIF
  ELSE
    WRITE(NULOUT,FMT='(''su_aerw: Unassigned grid for Lat,Lon='',2F8.2)') ZLAT,ZLON
  ENDIF
ENDDO

!     ------------------------------------------------------------------

!*       4.       DEFINE VALUES OF PROGNOSTIC AEROSOL CONFIGURATION
!                 -------------------------------------------------

WRITE(UNIT=NULOUT,FMT='(''NAERO='',I2,'' NACTAERO='',I2)') NAERO,NACTAERO

IF (NACTAERO > 0) THEN

  WRITE(UNIT=NULOUT,FMT='(''NAERO='',I2,'' NACTAERO='',I2,3X,8I3)') NAERO,NACTAERO,(NTYPAER(JAER),JAER=1,8)

! define a composite index for each bin of each different aerosol type to be used
! in source, sedimentation and deposition routines
 
  ICAER=0
  DO JAER=1,NMAXTAER
    IF (NTYPAER(JAER) /= 0) THEN
      NTAER=NTAER+1
      ITAER=NTYPAER(JAER)
      DO IAER=1,ITAER
        ICAER=ICAER+1
        NINDAER(ICAER)=JAER*10+IAER
        NTYP(ICAER)  =JAER
        NBIN(ICAER)  =IAER
      ENDDO
    ENDIF
  ENDDO

!-- if MACC model includes volcanic aerosol, no startospheric adjustment is included
  IF (LAERVOL) THEN
    LAERCSTR=.FALSE.
  ENDIF

!     ------------------------------------------------------------------

!*       5.    INITIALIZE PROGNOSTIC AEROSOL PHYSICAL AND OPTICAL PARAMETERS
!              -------------------------------------------------------------

  CALL SU_AERP(YDEAERATM,YDMODEL%YRML_PHY_AER,YDCOMPO)
  CALL SU_AEROP(YDEAERATM,YDMODEL%YRML_PHY_AER%YREAERLID,YDEAERSRC)

! Pre-compute conversion factors for dry vs. 80%-RH sea salt
IF (LSEASALT_RH80) THEN
  ! Factors to convert transported SS (@ 80% RH) to dry sea salt
  RSS_DRY_DIAFAC = 1._JPRB/RSSGROWTH_RHTAB(9)
  RSS_DRY_DENSFAC = RSSDENS_RHTAB(1)/RSSDENS_RHTAB(9)
  RSS_DRY_MASSFAC = RSS_DRY_DENSFAC * (RSS_DRY_DIAFAC**3._JPRB)
  RSS_RH80_DIAFAC = 1.0_JPRB
  RSS_RH80_DENSFAC = 1.0_JPRB
  RSS_RH80_MASSFAC = 1.0_JPRB
ELSE
  RSS_DRY_DIAFAC = 1.0_JPRB
  RSS_DRY_DENSFAC = 1.0_JPRB
  RSS_DRY_MASSFAC = 1.0_JPRB
  ! Factors to convert transported SS (dry) to sea salt @ 80% RH
  RSS_RH80_DIAFAC = RSSGROWTH_RHTAB(9)
  RSS_RH80_DENSFAC = RSSDENS_RHTAB(9)/RSSDENS_RHTAB(1)
  RSS_RH80_MASSFAC = RSS_RH80_DENSFAC * (RSS_RH80_DIAFAC**3._JPRB)
ENDIF

!      ----------------------------------------------------------------

!*       6.    PRINT FINAL VALUES.
!              -------------------

  WRITE(UNIT=NULOUT,FMT='('' LEPAERO = '',L5&
   & ,'' NTAER   = '',I2 ,'' NDDUST = '',I1,'' NSSALT = '',I1,/&
   & ,'' NTYPAER = '',9I3,/&
   & ,'' NINIDAY = '',I8&
   & ,'' NTYP    = '',18I3,/&
   & ,'' NBIN    = '',18I3&
   & )')&
   & LEPAERO,NTAER,NDDUST,NSSALT,(NTYPAER(JAER),JAER=1,9),&
   & NINIDAY, (NTYP(JAER),JAER=1,18), (NBIN(JAER),JAER=1,18)
    
  WRITE(UNIT=NULOUT,FMT='('' NAERO = '',I2,'' NACTAERO = '',I2,&
   &'' NXT3DAER = '',I2,'' NAERCONF = '',I3,'' LFIRE = '',L5)')&
   & NAERO,NACTAERO,NXT3DAER,NAERCONF,LFIRE

  WRITE(UNIT=NULOUT,FMT='('' LAERINIT = '',L1)') LAERINIT
  WRITE(UNIT=NULOUT,FMT='(" LAERSURF = ",L1&
   & ,'' LAERELVS = '',L1&
   & ,'' LOCNDMS  = '',L1&
   & ,'' RDMSMIN  = '',E10.3&
   & ,'' NDMSO = '',I1&
   & ,'' NPIST = '',I1&
   & )')&
   & LAERSURF,LAERELVS, LOCNDMS, RDMSMIN, NDMSO, NPIST
  WRITE(UNIT=NULOUT,FMT='('' LAERGBUD = '',L1&
   & ,'' LAERNGAT = '',L1&
   & ,'' LAERDRYDP= '',L1&
   & ,'' LAERSEDIM= '',L1&
   & ,'' LAERGTOP = '',L1&
   & ,'' LAERHYGRO= '',L1&
   & ,'' LAERSCAV = '',L1&
   & ,'' LAERCHEM = '',L1&
   & ,'' LAERNITRATE = '',L1&
   & ,'' LAERSCAV_CHEM = '',L1&
   & ,'' LDRYDEPVEL_DYN = '',L1&
   & ,'' LAERSOA_CHEM = '',L1&
   & ,'' LAER6SDIA= '',L1&
   & ,'' LAERCLIMZ= '',L1&
   & ,'' LAERCLIMG= '',L1&
   & ,'' LAERCLIST= '',L1&
   & )')&
   & LAERGBUD,LAERNGAT,LAERDRYDP,LAERSEDIM,LAERGTOP,LAERHYGRO,LAERSCAV,LAERCHEM,LAERNITRATE,&
   & LAERSCAV_CHEM,LDRYDEPVEL_DYN,LAERSOA_CHEM,LAER6SDIA,&
   & LAERCLIMZ,LAERCLIMG,LAERCLIST
  WRITE(UNIT=NULOUT,FMT='('' NAERLISI = '',I1)') NAERLISI
  WRITE(UNIT=NULOUT,FMT='('' LAERDIAG1 = '',L1&
   & ,'' LAERDIAG2 = '',L1&
   & )')&
   & LAERDIAG1,LAERDIAG2

  WRITE(UNIT=NULOUT,FMT='('' RSSFLX= '',9E10.3)') RSSFLX
  WRITE(UNIT=NULOUT,FMT='('' NAERWND= '',I1,'' RFCTSS= '',F4.1,'' RFCTDU= '',F4.1,2X,A45)')&
   & NAERWND, RFCTSS, RFCTDU, CLAERWND(NAERWND)
  WRITE(UNIT=NULOUT,FMT='('' RAERDUB= '',E10.3)') RAERDUB
  WRITE(UNIT=NULOUT,FMT='('' RDDUAER= '',25F6.3)') (RDDUAER(J),J= 1,25)
  WRITE(UNIT=NULOUT,FMT='('' NDUSRCP= '',25I6  )') (NDUSRCP(J),J= 1,25)
  WRITE(UNIT=NULOUT,FMT='('' RDDUAER= '',25F6.3)') (RDDUAER(J),J=26,50)
  WRITE(UNIT=NULOUT,FMT='('' NDUSRCP= '',25I6  )') (NDUSRCP(J),J=26,50)
  WRITE(UNIT=NULOUT,FMT='('' LAERUVP= '',L3)') LAERUVP

  WRITE(UNIT=NULOUT,FMT='('' Interaction prognostic aerosols and radiation: '',&
    &'' LAERCSTR= '',L1,'' LAERRRTM= '',L1)') LAERCSTR,LAERRRTM
  WRITE(UNIT=NULOUT,FMT='('' Progn. aerosol optical properties: NBCOPTP = '',I1&
   & ,'' NDDOPTP = '',I1&
   & ,'' NOMOPTP = '',I1&
   & ,'' NSSOPTP = '',I1&
   & ,'' NSUOPTP = '',I1&
   & )')&
   & NBCOPTP,NDDOPTP,NOMOPTP,NSSOPTP,NSUOPTP

  WRITE(UNIT=NULOUT,FMT='('' Interaction prognostic aerosols and eff.radius of liq.wat.clouds: LAERCCN= '',&
    &L1)') LAERCCN
  WRITE(UNIT=NULOUT,FMT='(" Visibility calculations for wavelength NVISWL= ",I2)') NVISWL
  WRITE(UNIT=NULOUT,FMT='(" Aerosol being dry deposited: NWHTDDEP=",I2," NDRYDEP=",I2)') NWHTDDEP, NDRYDEP
  WRITE(UNIT=NULOUT,FMT='(" Aerosol being dry deposited: NTDDEP  =",I3," Indices=",18I3)') NTDDEP ,(NINDDDEP(JAER),JAER=1,NTDDEP )
  WRITE(UNIT=NULOUT,FMT='(" Aerosol being scavenged    : NWHTSCAV=",I2)') NWHTSCAV
  WRITE(UNIT=NULOUT,FMT='(" Aerosol being scavenged    : NTSCAV  =",I3," Indices=",18I3)') NTSCAV ,(NINDSCAV(JAER),JAER=1,NTSCAV )
  WRITE(UNIT=NULOUT,FMT='(" Aerosol being sedimented   : NWHTSEDM=",I2)') NWHTSEDM
  WRITE(UNIT=NULOUT,FMT='(" Aerosol being sedimented   : NTSEDM  =",I3," Indices=",18I3)') NTSEDM ,(NINDSEDM(JAER),JAER=1,NTSEDM )

  IF (LAERVOL) THEN
    WRITE(UNIT=NULOUT,FMT='(" LAERVOL= ",L2,"  NVOLOPTP=",I3)') LAERVOL,NVOLOPTP
    WRITE(UNIT=NULOUT,FMT='(" NAERVOLC=",I3,"  NAERVOLE=",I3,"  NVOLERUP =",I3)')&
     & NAERVOLC,NAERVOLE,NVOLERUP
    IF (NAERVOLC /=  0) THEN
      WRITE(UNIT=NULOUT,FMT='(" VOLC lat ",10F12.3)') (RAERVOLC(J,1),J= 1,NAERVOLC)
      WRITE(UNIT=NULOUT,FMT='(" VOLC lon ",10F12.3)') (RAERVOLC(J,2),J= 1,NAERVOLC)
      WRITE(UNIT=NULOUT,FMT='(" VOLC mssa",10F12.1)') (RAERVOLC(J,3),J= 1,NAERVOLC)
      WRITE(UNIT=NULOUT,FMT='(" VOLC mssu",10E12.5)') (RAERVOLC(J,4),J= 1,NAERVOLC)
      WRITE(UNIT=NULOUT,FMT='(" VOLC bsp ",10E12.5)') (RAERVOLC(J,5),J= 1,NAERVOLC)
      WRITE(UNIT=NULOUT,FMT='(" VOLC tpp ",10E12.5)') (RAERVOLC(J,6),J= 1,NAERVOLC)
      WRITE(UNIT=NULOUT,FMT='(" VOLC fAsh",10E12.5)') (RAERVOLC(J,7),J= 1,NAERVOLC)
      WRITE(UNIT=NULOUT,FMT='(" VOLC fSO2",10E12.5)') (RAERVOLC(J,8),J= 1,NAERVOLC)
    ENDIF
    IF (NAERVOLE /=  0) THEN
      WRITE(UNIT=NULOUT,FMT='(" VOLE lat ",10F12.3)') (RAERVOLE(J,1),J= 1,NAERVOLE)
      WRITE(UNIT=NULOUT,FMT='(" VOLE lon ",10F12.3)') (RAERVOLE(J,2),J= 1,NAERVOLE)
      WRITE(UNIT=NULOUT,FMT='(" VOLE mssa",10F12.1)') (RAERVOLE(J,3),J= 1,NAERVOLE)
      WRITE(UNIT=NULOUT,FMT='(" VOLE mssu",10E12.5)') (RAERVOLE(J,4),J= 1,NAERVOLE)
      WRITE(UNIT=NULOUT,FMT='(" VOLE bsp ",10E12.5)') (RAERVOLE(J,5),J= 1,NAERVOLE)
      WRITE(UNIT=NULOUT,FMT='(" VOLE tpp ",10E12.5)') (RAERVOLE(J,6),J= 1,NAERVOLE)
      WRITE(UNIT=NULOUT,FMT='(" VOLE fAsh",10E12.5)') (RAERVOLE(J,7),J= 1,NAERVOLE)
      WRITE(UNIT=NULOUT,FMT='(" VOLE fSO2",10E12.5)') (RAERVOLE(J,8),J= 1,NAERVOLE)
      IF (NVOLERUP /= 0) THEN 
        DO JVOLE=1,NAERVOLE
          IF (NVOLERUZ(JVOLE) == 1) THEN
            WRITE(UNIT=NULOUT,FMT='("PROFILE ERUPTION DATA AVAILABLE FOR VOLCANO No ",I3,&
             &" WITH SCALING FACTOR=",F5.2," FROM TIME: ",I10)')&
             & JVOLE,RVOLERUZ(JVOLE),NVOLDATS(JVOLE)
            WRITE(UNIT=NULOUT,FMT='(" NVOLHOMO=",I3," NINTERPT=",I3)') NVOLHOMO,NINTERPT 
          ENDIF
        ENDDO
      ENDIF
    ENDIF
  ENDIF

  WRITE(UNIT=NULOUT,FMT='('' LSEASALT_RH80 = '',L1)') LSEASALT_RH80
  WRITE(UNIT=NULOUT,FMT='('' RSS_DRY_DIAFAC = '',F6.3 &
   & ,'' RSS_DRY_DENSFAC = '',F6.3 &
   & ,'' RSS_DRY_MASSFAC = '',F6.3)') &
   & RSS_DRY_DIAFAC, RSS_DRY_DENSFAC, RSS_DRY_MASSFAC
  WRITE(UNIT=NULOUT,FMT='('' RSS_RH80_DIAFAC= '',F6.3 &
   & ,'' RSS_RH80_DENSFAC= '',F6.3 &
   & ,'' RSS_RH80_MASSFAC= '',F6.3)') &
   & RSS_RH80_DIAFAC, RSS_RH80_DENSFAC, RSS_RH80_MASSFAC

ELSEIF (LESO4HIS) THEN
  WRITE(NULOUT,*)"SU_AERW: INITIALIZE AEROSOL EXTINCTION COEFFICIENTS FOR HISTORICAL AEROSOLS"
  CALL SU_AERP(YDEAERATM,YDMODEL%YRML_PHY_AER,YDCOMPO)
  CALL SU_AEROP(YDEAERATM,YDMODEL%YRML_PHY_AER%YREAERLID,YDEAERSRC)
ENDIF

!     ----------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SU_AERW',1,ZHOOK_HANDLE)
END SUBROUTINE SU_AERW
