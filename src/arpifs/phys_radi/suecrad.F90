SUBROUTINE SUECRAD (KULOUT, KLEV, PETAH )

!**** *SUECRAD*   - INITIALIZE COMMONS YOERxx CONTROLLING RADIATION

!     PURPOSE.
!     --------
!           INITIALIZE YOERAD, THE COMMON THAT CONTROLS THE
!           RADIATION OF THE MODEL, AND YOERDU THAT INCLUDES
!           ADJUSTABLE PARAMETERS FOR RADIATION COMPUTATIONS

!**   INTERFACE.
!     ----------
!        CALL *SUECRAD* FROM *SUPHEC*
!              -------        ------

!        EXPLICIT ARGUMENTS :
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS :
!        --------------------
!        COMMONS YOERAD, YOERDU

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        SUAER, SUAERH, SUAERV, SULW, SUSW, SUOCST, SUSAT
!        SUAERL, SUAERSN, SUSRTAER, SRTM_INIT, SUSRTCOP

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        JEAN-JACQUES MORCRETTE  *ECMWF*
!        ORIGINAL : 88-12-15

!     MODIFICATIONS.
!     --------------
!        R. El Khatib 01-02-02 proper initialization of NFRRC moved in SUCFU
!        010129 JJMorcrette clean-up LERAD1H, NLNGR1H
!        011105 GMozdzynski support new radiation grid
!        011005 JJMorcrette CCN --> Re Water clouds
!        R. El Khatib 01-02-02 LRRTM=lecmwf by default
!        020909 GMozdzynski support NRADRES to specify radiation grid
!        021001 GMozdzynski support on-demand radiation communications
!        030422 GMozdzynski automatic min-halo
!        030501 JJMorcrette new radiation grid on, new aerosols on (default)
!        030513 JJMorcrette progn. O3 / radiation interactions off (default)
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        050315 JJMorcrette prog.aerosols v1
!        041214 JJMorcrette SRTM
!        050111 JJMorcrette new cloud optical properties
!        050415 GMozdzynski Reduced halo support for radiation interpolation
!        051004 JJMorcrette UV surface radiation processor
!        051220 JJMorcrette SRTM112g+LWSCAT+UVprocessor+(bgfx:swclr, radaca)
!        060113 M.Janiskova constants for lw transmission functions
!        060510 JJMorcrette MODIS albedo (UVis, NIR)x(parallel+diffuse)
!        JJMorcrette 20060721 PP of clear-sky PAR and TOA incident solar radiation
!        060625 JJMorcrette MODIS albedo (UVis, NIR)x(parallel+diffuse)
!        060726 JJMorcrette McICA default operational configuration
!        JJMorcrette 20080318 O.Boucher sulphate obs: 1920-1990, A1B: 2000-2100
!        080423 JJMorcrette 3D climatologies for CO2, CH4, N2O
!        080520 M.Janiskova NPROMALW for AD longwave radiation
!        081002 Y.Bouteloup : Two read of namelist NAERAD (usefull when LSRTM=FALSE)
!        JJMorcrette 20090213 GEMS-derived CO2, CH4, O3 climatologies
!        090113 JJMorcrette/MJIacono Look-up table for exponentials in SW
!        JJMorcrette 20090804 Change ice cloud De as f(latitude)
!        JJMorcrette 20090805 Decorrelation for CF and CW as f(latitude)
!        091201 JJMorcrette Total and clear-sky direct SW radiation flux at surface 
!        010411 HHersbach Initialization of various new CMIP5 switches
!        G. Mozdzynski (Aug 2011): support higher order interpolatio
!        31 Oct 2011  M Ahlgrimm Surface downward clear-sky LW and SW fluxes
!        JJMorcrette 20111007 Possiblity of different frequency of full rad. for EPS
!      R. El Khatib 22-Mar-2012 Fix uninitialized variables
!        P Bechtold 14/05/2012 replcae 86400 by RDAY
!        G. Mozdzynski (May 2012): further cleaning
!        N.Semane+P.Bechtold   04-10-2012 replace 3600s by RHOUR and add RPLRADI for small planet
!        2013-11, J. Masek: Ensure NTSW=NSW=NSWB_MNH=1 for LRAY=.T.
!        (compatibility of ACRANEB/ACRANEB2 with SURFEX).
!        2015-5, E.Gleeson, L. Rontu and K.P. Nielsen: Default settings + cleaning
!        2016-3, L.Rontu: Further streamlining and cleaning  
! End Modifications
!-------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE PARDIM   , ONLY : JPMXGL
USE YOESRTM  , ONLY : JPGPT
USE YOMCT0   , ONLY : LECMWF, LOUTPUT, NPRINTLEV, LALLOPR, NPROC
USE YOMDIM   , ONLY : NDLON, NSMAX, NDGENL, NDGSAL, NDGLG, NDGSAG, NDGENG, &
 & NDSUR1, NDLSUR, NDGSUR, NGPBLKS, NPROMA, NSTENCILWIDE, NDGSAH, NDGENH
USE YOMDIMV  , ONLY : NFLEVG
USE YOMPLDSW , ONLY : LOPT_SCALAR
USE YOMDYN   , ONLY : TSTEP
USE YOMLUN   , ONLY : NULNAM, NULRAD, NULOUT
USE YOMCST   , ONLY : RPI, RI0, RNAVO , RDAY, RHOUR
USE YOMPHY   , ONLY : LMPHYS, LRAY, LRAYFM, LRAYFM15, LHLRADUPD
USE YOMPARAR , ONLY : NSWB_MNH
USE YOEPHY   , ONLY : LEPHYS, LERADI, LE4ALB
USE YOERDI   , ONLY : RCCO2, RCCH4, RCN2O, RCNO2, RCCFC11, RCCFC12,&
 & RCCFC22, RCCCL4, RSOLINC
USE YOERAD   , ONLY : NAER, NOZOCL, NRADFR, NRADPFR, NRADPLA, &
 & NRADNFR, NRADSFR, NRADE1H, NRADE3H, NRADELG, NOVLP, NRPROMA, &
 & NSW, NTSW, NCSRADF, NMODE, NLNGR1H, NSWNL, NSWTL, NUV, NREDGLW, NREDGSW, &
 & LERAD1H, LEPO3RA, LONEWSW, LCCNL, LCCNO, NVOLCVERT, NDECOLAT, NMINICE, &
 & LECSRAD, LHVOLCA, LNEWAER, LRRTM, LSRTM, LDIFFC, NRADINT, NRADRES, &
 & LVOLCSPEC, LVOLCDAMP, RVOLCSPEC, CRTABLEDIR, CRTABLEFIL, &
 & NSWLIQOPT,NLWLIQOPT,NSWICEOPT,NLWICEOPT,&
 & NRADIP, NRADLP, NINHOM, NLAYINH,LRAYL, LOPTRPROMA, &
 & RCCNLND, RCCNSEA, RLWINHF, RSWINHF, RRe2De, RMINICE, &
 & RPERTOZ, NPERTOZ, NMCICA, NGHGRAD, RNs, RSIGAIR, &
 & LNOTROAER, NPERTAER, LECO2VAR, LHGHG, NHINCSOL, NSCEN, &
 & LEDBUG, LEMODAL, LPERPET, LESO4HIS, LETRACGMS, LAERCLIM, LAERVISI, LDIAGFORCING
USE YOESW    , ONLY : RSUN, RSUN2 
USE YOERDU   , ONLY : NUAER, NTRAER, R10E, &
 & REPLOG, REPSC, REPSCA, REPSCO, REPSCQ, REPSCT, REPSCW, DIFF  
USE YOEAERD  , ONLY : CVDAES, CVDAEL, CVDAEU, CVDAED, RCAEOPS, RCAEOPL, RCAEOPU, &
 & RCAEOPD, RCTRBGA, RCVOBGA, RCSTBGA, RCTRPT, RCAEADM, RCAEROS, RCAEADK
USE YOE_UVRAD, ONLY : JUVLAM, LUVPROC, LUVTDEP, LUVDBG, LUVAERP, &
 & NRADUV, NUVTIM, RUVLAM, RMUZUV
USE YOECMIP5 , ONLY : LEO3VAR, CO3DATADIR, CO3DATAFIL, &
 & LGHGCMIP5, GHGDATADIR, NRCP
USE YOEAERATM, ONLY : LAERUVP
USE YOMMP0   , ONLY : MYPROC, NPRCIDS, LSPLIT
USE YOMMP    , ONLY : NSTA, NONL, &
 & NPTRFLOFF, NFRSTLOFF, MYFRSTACTLAT, MYLSTACTLAT, NPTRFRSTLAT, NFRSTLAT, NLSTLAT, &
 & MY_REGION_NS, MY_REGION_EW, NGLOBALINDEX, N_REGIONS_NS, N_REGIONS_EW
USE OML_MOD, ONLY : OML_MAX_THREADS
USE YOMGC    , ONLY : YRGSGEOM_NB
USE YOMLEG   , ONLY : YRCSGLEG
USE YOMGEM   , ONLY : NGPTOT, NGPTOTG, NGPTOTMX, NLOENG
USE YOMTAG   , ONLY : MTAGRAD
USE YOMPRAD  , ONLY : RADGRID
USE YOMRADF  , ONLY : EMTD, TRSW, EMTC, TRSC, SRLWDC, SRSWD, SRSWDC, SRLWD, SRSWDCS, &
 & SRLWDCS, SRSWDV, SRSWDUV, EDRO, SRSWPAR, SRSWUVB, SRSWPARC, SRSWTINC, &
 & EMTU, RMOON, TAUAER, SRFDIR, SRCDIR 
USE YOPHNC   , ONLY : LERADN2, LERADLW2
USE YOELWRAD , ONLY : NLOOPLW, NLOOPLWO, NPROMALW, NLASTLW, LOPTLWPR 
USE MPL_MODULE,ONLY : MPL_BROADCAST, MPL_SEND, MPL_RECV
USE YOM_YGFL , ONLY : YO3
USE YOMDYNCORE,ONLY : LAQUA, RPLRADI
USE YOELWCONST,ONLY : RCH4A, RCH4B, RCN2OA, RCN2OB
USE YOEAERC  , ONLY : LVOLCDATA, CVOLCDATA, CLISTSO4
USE EINT_MOD , ONLY : YRRI, YRRO

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PETAH(KLEV+1) 
!     LOCAL ARRAYS FOR THE PURPOSE OF READING NAMRGRI (RADIATION GRID)
INTEGER(KIND=JPIM) :: NRGRI(JPMXGL)

INTEGER(KIND=JPIM) :: IDGL,INBLW,IRADFR,IST1HR,ISTNHR,IDIR,IFIL
INTEGER(KIND=JPIM) :: JLON,JGLAT,JGL,JGLSUR,IDLSUR,IOFF,ILAT,ISTLON,IENDLON
INTEGER(KIND=JPIM) :: ILBRLATI,IUBRLATI,IGLGLO,IDUM,IU
INTEGER(KIND=JPIM) :: I,J,JJ,JROC,IGPTOT
INTEGER(KIND=JPIM) :: IROWIDEMAXN,IROWIDEMAXS,IROWIDEMAXW,IROWIDEMAXE
INTEGER(KIND=JPIM) :: IRIWIDEMAXN,IRIWIDEMAXS,IRIWIDEMAXW,IRIWIDEMAXE
INTEGER(KIND=JPIM) :: IARIB1MAX,IAROB1MAX
INTEGER(KIND=JPIM) :: IWIDE(10)
INTEGER(KIND=JPIM) :: ILATS_DIFF_F,ILATS_DIFF_C
INTEGER(KIND=JPIM) :: ITHRMAX,IRPROMA,IRPROMABEG,IRPROMAEND,IGPBLKSMX,IMX,IPR
INTEGER(KIND=JPIM), PARAMETER :: JP_MIN_HALO=5
INTEGER(KIND=JPIM) :: ISW,JUV,IDAYUV
INTEGER(KIND=JPIM) :: IDGSAH,IDGENH

LOGICAL :: LLINEAR_GRID, LLREDURAD
LOGICAL :: LLDEBUG,LLP,LLGRIDONLY

REAL(KIND=JPRB) :: ZSTPHR, ZTSTEP, ZGEMU, ZLON, ZD1, ZD2, ZD3, ZD4, ZD5, ZD6
REAL(KIND=JPRB) :: ZMINRADLAT,ZMAXRADLAT,ZMINRADLON,ZMAXRADLON
REAL(KIND=JPRB) :: ZMINMDLLAT,ZMAXMDLLAT,ZMINMDLLON,ZMAXMDLLON
REAL(KIND=JPRB) :: ZLAT

REAL(KIND=JPRB) :: ZCCO2, ZLAMBDA, Z1LMBD2, Z1LMBD4, ZLAMBDACM, ZLMBDCM4
REAL(KIND=JPRB) :: ZFN2, ZFO2, ZNFAIR, ZDFAIR, ZFAIR, ZRIM1_300, ZRIAIRM1
REAL(KIND=JPRB) :: ZRIAIR, ZRIAIR2

CHARACTER (LEN = 300) ::  CLFN
INTEGER(KIND=JPIM), PARAMETER :: JPIOMASTER=1

INTEGER(KIND=JPIM), ALLOCATABLE :: IGLOBALINDEX(:)

REAL(KIND=JPRB),ALLOCATABLE :: ZLATX(:)
REAL(KIND=JPRB),ALLOCATABLE :: ZLONX(:)
LOGICAL        :: LACRHL

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "setup_trans.h"
#include "trans_inq.h"

#include "abor1.intfb.h"
#include "posnam.intfb.h"
#include "rrtm_init_140gp.intfb.h"

#include "slcset.intfb.h"
#include "suaerh.intfb.h"
#include "suaerl.intfb.h"
#include "suaersn.intfb.h"
#include "suaerv.intfb.h"
#include "suclopn.intfb.h"
#include "sulwn.intfb.h"
#include "sulwneur.intfb.h"
#include "suovlp.intfb.h"
#include "surdi.intfb.h"
#include "surrtab.intfb.h"
!  #include "surrtftr.intfb.h"
#include "surrtpk.intfb.h"
#include "surrtrf.intfb.h"

#include "suswn.intfb.h"
#include "susrtab.intfb.h"
#include "susrtaer.intfb.h"
#include "srtm_init.intfb.h"
#include "susrtcop.intfb.h"
!! #include "su_aerw.intfb.h"
#include "su_uvradi.intfb.h"
#include "su_mcica.intfb.h"
#include "su_clop550.intfb.h"

!      ----------------------------------------------------------------

#include "naerad.nam.h"
#include "namrgri.nam.h"

!*         0.       PREINITIALIZE DIMENSIONINGS USED LATER IN SL
!                   --------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUECRAD',0,ZHOOK_HANDLE)

YRRI%NSLWIDEN=0
YRRI%NSLWIDES=0
YRRI%NSLWIDEW=0
YRRI%NSLWIDEE=0
YRRO%NSLWIDEN=0
YRRO%NSLWIDES=0
YRRO%NSLWIDEW=0
YRRO%NSLWIDEE=0

!*         1.       INITIALIZE NEUROFLUX LONGWAVE RADIATION
!                   ---------------------------------------

CALL GSTATS(1818,0)

IF (LERADN2) THEN
  CALL SULWNEUR(KLEV)
ENDIF

!*         2.       SET DEFAULT VALUES.
!                   -------------------

IDUM=0
!*         2.1      PRESET INDICES IN *YOERAD*
!                   --------------------------

LERAD1H=.FALSE.
NLNGR1H=12

LONEWSW=.TRUE.
LECSRAD=.FALSE.

!- Use variable ozone instead of climatology (for CMIP5 runs)
LEO3VAR=.FALSE.
LGHGCMIP5=.FALSE.
NRCP=1
CO3DATADIR='./'
CO3DATAFIL='not set'
GHGDATADIR='./'

LDIAGFORCING=.FALSE.

LEMODAL=LE4ALB
!This is read from SU0PHY in NAEPHY and put in YOEPHY

!  Cloud liquid and ice optical properties (N{SW,LW}{LIQ,ICE}OPT
!  Default values set in ../phys_radi/suecrad.F90,
!  modified in namelist &NAERAD

!  liquid water cloud 0: Fouquart    (SW), Smith-Shi   (LW)
!                     1: Slingo      (SW), Savijarvi   (LW)
!                     2: Slingo      (SW), Lindner-Li  (LW)
!                     3: Nielsen     (SW), Smith-Shi   (LW)
!  ice water cloud    0: Ebert-Curry (SW), Smith-Shi   (LW)
!                     1: Ebert-Curry (SW), Ebert-Curry (LW)
!                     2: Fu-Liou'93  (SW), Fu-Liou'93  (LW)
!                     3: Fu'96       (SW), Fu et al'98 (LW)
NLWLIQOPT=2    ! NLIQOPT before 32R1 ECMWF 2 | MF operational 0
NSWLIQOPT=2    ! NLIQOPT before 32R1 ECMWF 2 | MF operational 0 
NLWICEOPT=3    ! NICEOPT before 32R1 ECMWF 3 | MF operational 1
NSWICEOPT=3    ! NICEOPT before 32R1 ECMWF 3 | MF operational 1
IF (LHLRADUPD) THEN
   NLWLIQOPT=3
   NSWLIQOPT=3
ENDIF

!- default setting of cloud effective radius/diameter
!  liquid water cloud 0: f(P) 10 to 45
!                     1: 13: ocean; 10: land
!                     2: Martin et al. CCN 50 over ocean, 900 over land
!  ice water cloud    0: 40 microns
!                     1: f(T) 40 to 130 microns
!                     2: f(T) 30 to 60
!                     3: f(T,IWC) Sun'01: 22.5 to 175 microns
!  conversion factor between effective radius and particle size for ice
NRADIP=3            ! before 32R1 default=3 EC  2 MF
NRADLP=2            ! before 32R1 default=2 EC  2 MF
RRe2De=0.64952_JPRB ! hexagonal crystals for definition of equivalent radius/diameter
		    ! before 32R1 default=0.5_JPRB spherical  

!-- changed by PBe with CY35R3
!-- RMINICE=48._JPRB
NMINICE=1 ! 0=Constant, 1=varies with latitude (larger at Equator)
RMINICE=60._JPRB
NDECOLAT=2

!- RRTM as LW scheme
LRRTM  = LECMWF
!- SRTM as SW scheme
LSRTM = .TRUE.     ! before 32R1 default was .FALSE.   
!-- reduced number of g-points in both RRTM_LW and _SW 
!  =0               original RRTM_LW 256 and RRTM_SW 224 g-point configurations
!  =1               ECMWF high-resolution model configuration _LW: 140, _SW: 112
!  =2               ECMWF EPS configuration _LW: 70, _SW: 56
NREDGLW=1
NREDGSW=1

! -- McICA treatment of cloud-radiation interactions 
! - 1 is maximum-random, 2 is generalized cloud overlap (before 31R1 default=0 no McICA)
NMcICA = 2          !  2 for generalized overlap

LLREDURAD=.FALSE.
IF (LSRTM .AND. NMcICA /= 0) THEN
  LLREDURAD=.TRUE.
ENDIF

!- Inhomogeneity factors in LW and SW (0=F, 1=0.7 in both, 2=Barker's, 3=Cairns)
NLAYINH = 0
NINHOM  = 0          
RLWINHF = 1.0_JPRB  ! before 32R1 default=0.7
RSWINHF = 1.0_JPRB  ! before 32R1 default=0.7  

IF (LHLRADUPD) THEN
   NINHOM = 0          ! before 32R1 default=1 
   RLWINHF = 1.0_JPRB  ! before 32R1 default=0.7
   RSWINHF = 1.0_JPRB  ! before 32R1 default=0.7  
ENDIF

!- Diffusivity correction a la Savijarvi
LDIFFC = .FALSE.    ! before 32R1 default=.FALSE. no change

!- history of volcanic aerosols
LHVOLCA=.FALSE.
LVOLCDATA=.FALSE.
CVOLCDATA=""
NVOLCVERT=0
LVOLCSPEC=.FALSE.
LVOLCDAMP=.FALSE.
RVOLCSPEC(:)=(/0.0001_JPRB,0.0001_JPRB,0.0001_JPRB/)

!- monthly climatol. of tropospheric aerosols from Tegen et al. (1997)
LNEWAER=.TRUE.
LNOTROAER=.FALSE.
NPERTAER=0
LESO4HIS=.FALSE.
CLISTSO4=""
!- monthly climatologies of CO2, CH4 and O3 derived from GEMS-analyses
LETRACGMS=.TRUE.

!- New Rayleigh formulation
LRAYL=.TRUE.

!- perpetual run for radiation
LPERPET=.FALSE.
IF( LAQUA ) THEN
  LPERPET=.TRUE.
ENDIF

!- Number concentration of aerosols if specified
LCCNL=.TRUE.        ! before 32R1 default=.FALSE.     true
LCCNO=.TRUE.        ! before 32R1 default=.FALSE.     true
RCCNLND=900._JPRB   ! before 32R1 default=900. now irrelevant
RCCNSEA=50._JPRB    ! before 32R1 default=50.  now irrelevant
LAERCLIM=.FALSE.    ! to save the optical depths of the 6 types of climatological aerosols
LAERVISI=.TRUE.     ! to save the visibility using climatological or prognostic aerosols (if active)

! Constants used for longwave transmission functions related to CH4 and N2O
RCH4A = 4._JPRB/0.103_JPRB
RCH4B = 4._JPRB/0.113_JPRB
RCN2OA = 4._JPRB/0.416_JPRB
RCN2OB = 4._JPRB/0.197_JPRB

!- interaction radiation / prognostic O3 off by default
LEPO3RA=.FALSE.
IF (.NOT.YO3%LGP) THEN
  LEPO3RA=.FALSE.
ENDIF
RPERTOZ=0._JPRB
NPERTOZ=0
!- 3D climatologies for CO2, CH4, N2O for radiation
NGHGRAD=21

NAER=1
IF( LAQUA ) THEN
  NAER=0
ENDIF
NMODE  =0
NOZOCL =1
NRADPFR=0
NRADPLA=15

!-- Frequency of calls to full radiation 
!    Please also note that, within a forecast, a one-hour configuration, 
!    followed by a 3-hour configuration can be obtained by defining 
!    NRADELG /= 0 in &NAERAD.
!    This NRADELG refers to the number of hours during which the 1-hour 
!    configuration is kept before switching to a 3-hour configuration.
NRADFR =-3
NRADELG= 0
IF ( REAL(NSMAX,JPRB)/RPLRADI >= 511._JPRB ) NRADFR =-1

! -- UV diagnostic of surface fluxes over the 280-400 nm interval 
!    with up-to 24 values (5 nm wide spectral intervals)
LUVPROC=.FALSE.
LUVTDEP=.TRUE.
LUVDBG =.FALSE.
LUVAERP= LAERUVP    ! prognostic aerosols in UV processor
NRADUV =-1
NUVTIM = 0
NUV    = 72
RMUZUV = 1.E-03_JPRB
DO JUV=1,NUV
  RUVLAM(JUV)=280._JPRB+(JUV-1)*5._JPRB
ENDDO

!- radiation interpolation (George M's grid on by default)
LLDEBUG=.FALSE.
LEDBUG=.FALSE.
NRADINT=3
NRADRES=0

CRTABLEDIR='./'
CRTABLEFIL='not set'
YRRI%LSLONDEM=.TRUE.
YRRO%LSLONDEM=.TRUE.
!GM Temporary as per trans/external/setup_trans.F90
LLINEAR_GRID=NSMAX > (NDLON+3)/3
IF( LLDEBUG )THEN
  WRITE(NULOUT,'("SUECRAD: NSMAX=",I6)')NSMAX
  WRITE(NULOUT,'("SUECRAD: NDLON=",I6)')NDLON
  WRITE(NULOUT,'("SUECRAD: LLINEAR_GRID=",L5)')LLINEAR_GRID
ENDIF

NUAER  = 24
NTRAER = 15
NOVLP  = 1
IF ( LRAY ) THEN
  NTSW = 1
  NSW  = 1
ELSE
  NTSW = 14
  NSW  = 6
ENDIF
IF ( LHLRADUPD ) THEN
  NTSW = 14
  NSW  = 6
ENDIF
NSWNL  = 6
NSWTL  = 2
NCSRADF= 1

IF(LOPT_SCALAR) THEN
  NRPROMA=-8
ELSE
  NRPROMA=511
ENDIF
IRPROMA=NRPROMA

!*         2.3      SET SECURITY PARAMETERS
!                   -----------------------

REPSC  = 1.E-04_JPRB
REPSCA = 1.E-10_JPRB
REPSCO = 1.E-12_JPRB
REPSCQ = 1.E-12_JPRB
REPSCT = 1.E-12_JPRB
REPSCW = 1.E-12_JPRB
REPLOG = 1.E-12_JPRB


!*          2.4     BACKGROUND GAS CONCENTRATIONS (IPCC/SACC, 1990)
!                   -----------------------------------------------

LECO2VAR=.FALSE.
LHGHG   =.TRUE.
NHINCSOL= 0
NSCEN   = 1
RSOLINC = RI0

RCCO2   = 353.E-06_JPRB
RCCH4   = 1.72E-06_JPRB
RCN2O   = 310.E-09_JPRB
RCNO2   = 500.E-13_JPRB
RCCFC11 = 280.E-12_JPRB
RCCFC12 = 484.E-12_JPRB
RCCFC22 =   0.E-12_JPRB
RCCCL4  =   0.E-12_JPRB
!RCCFC22 = 170.E-12_JPRB
!RCCCL4  = 883.E-13_JPRB


!*          2.5     PREPARATORY WORK FOR VISIBILITY CALCULATIONS
!                   --------------------------------------------

zcCO2  =RCCO2 * 100._JPRB
ZLAMBDA=0.55_JPRB
Z1LMBD2=1._JPRB/(ZLAMBDA*ZLAMBDA)
Z1LMBD4=Z1LMBD2*Z1LMBD2
ZLAMBDACM=ZLAMBDA*1.E-04_JPRB
ZLMBDCM4 =ZLAMBDACM**4

!-- depolarization factors due to various gases
ZFN2   =1.034_JPRB + 3.17E-04_JPRB * Z1LMBD2
ZFO2   =1.096_JPRB + 1.385E-03_JPRB * Z1LMBD2 + 1.448E-04_JPRB * Z1LMBD4
ZNFair =78.084_JPRB * zFN2 + 20.946_JPRB * zFO2 + 0.934_JPRB + zcCO2 * 1.15_JPRB
ZDFair =78.084_JPRB        + 20.496_JPRB        + 0.934_JPRB + zcCO2
zFair  =zNFair/zDFair
!-- molecular density (molecules cm-3) at T=273.15
RNs    =RNAVO / (22.414_JPRB * 1000._JPRB)
!-- refractive index of air for 300 ppm of CO2
zRIm1_300 = 1E-08_JPRB*(8060.51_JPRB + 2480990._JPRB/(132.274_JPRB - Z1LMBD2) &
 &            + 17455.7_JPRB/(39.32957_JPRB - Z1LMBD2))
!-- applying conversion factor for refractive index of air at zcCO2 /= 300 ppm
zRIairM1 = zRIm1_300 * (1._JPRB + 0.54_JPRB * (RCCO2 - 0.0003_JPRB))
!-- refractive index of air
zRIair   = 1._JPRB + zRIairM1
zRIair2  = zRIair*zRIair
!-- invariable bits of the scattering cross section at given zlambda 
!  (final one to be in cm-2 molec-1)  
RSIGAIR = 24._JPRB*RPI**3 * (zRIair2 -1._JPRB)**2 * zFair &
  &     / (ZLMBDCM4 * (zRIair2 +2._JPRB)**2)

!     ------------------------------------------------------------------

!*         3.       READ VALUES OF RADIATION CONFIGURATION
!                   --------------------------------------

CALL POSNAM(NULNAM,'NAERAD')
READ (NULNAM,NAERAD)
IF (NRPROMA==0) NRPROMA=IRPROMA  ! restore default nrproma

! To return pre-cy32 MF defaults for LRAYFM
! reset some parameters if SW6 is used
IF (.NOT.LSRTM) THEN
     NMcICA = 0
     LCCNL  = .FALSE. 
     LCCNO  = .FALSE.
     LDIFFC = .FALSE.
     IF (.NOT.LHLRADUPD) THEN   ! MF operational defaults
        NLWICEOPT= 1
        NSWICEOPT= 1
        NLWLIQOPT= 0
        NSWLIQOPT= 0
        NRADIP = 2
        NRADLP = 2
        RRe2De = 0.5_JPRB
        NINHOM = 1
        RLWINHF= 0.7_JPRB
        RSWINHF= 0.7_JPRB
     ENDIF
ENDIF

! New read of namelist to modify the default values when LSRTM=.FALSE. 

CALL POSNAM(NULNAM,'NAERAD')
READ (NULNAM,NAERAD)
IF (NRPROMA==0) NRPROMA=IRPROMA     ! restore default nrproma

IF (LHLRADUPD) THEN
   IF (NRADIP /= 3) RRe2De = 0.5_JPRB
   ! spherical crystals for non-default NRADIP
   IF (NINHOM == 1 .AND. RSWINHF == 1.0_JPRB .AND. RLWINHF == 1.0_JPRB) THEN
      RLWINHF=0.7_JPRB
      RSWINHF=0.7_JPRB
   ENDIF
ENDIF
IF (NINHOM == 0) THEN
   RLWINHF=1.0_JPRB
   RSWINHF=1.0_JPRB
ENDIF

!- for McICA computations, make sure these parameters are as follows ...
IF (NMCICA /= 0) THEN
  NINHOM = 0
  RLWINHF= 1.0_JPRB
  RSWINHF= 1.0_JPRB
!-- read the XCW values for Raisanen-Cole-Barker cloud generator
  CALL SU_McICA
ENDIF



IF( LLDEBUG )THEN
  WRITE(NULOUT,'("SUECRAD: NRADINT=",I2)')NRADINT
  WRITE(NULOUT,'("SUECRAD: NRADRES=",I4)')NRADRES
ENDIF

!     DETERMINE WHETHER NRPROMA IS NEGATIVE AND SET LOPTRPROMA

LOPTRPROMA=NRPROMA > 0
NRPROMA=ABS(NRPROMA)

IF( NRADINT > 0 .AND. NRADRES == NSMAX )THEN
  WRITE(NULOUT,'("SUECRAD: NRADINT > 0 .AND. NRADRES = NSMAX, NRADINT RESET TO 0")')
  NRADINT=0
ENDIF

IF( NRADINT > 0 .AND. LRAYFM .AND. NAER /= 0 .AND. .NOT.LHVOLCA )THEN
!   This combination is not supported as aerosol data would be
!   required to be interpolated (see radintg)
  WRITE(NULOUT,'("SUECRAD: NRADINT>0, LRAYFM=T NAER /= 0 .AND. LHVOLCA=F,",&
   & " NRADRES RESET TO NSMAX (NO INTERPOLATION)")')  
  NRADRES=NSMAX
ENDIF
CALL GSTATS(1818,1)

100 CONTINUE

! Nullify some pointer for a preper deallocation at the end of the model:
NULLIFY(RADGRID%NRGRI)
NULLIFY(RADGRID%NLOENG)
NULLIFY(RADGRID%NSTA)
NULLIFY(RADGRID%NONL)
NULLIFY(RADGRID%NPTRFRSTLAT)
NULLIFY(RADGRID%NFRSTLAT)
NULLIFY(RADGRID%NLSTLAT)
NULLIFY(RADGRID%RMU)
NULLIFY(RADGRID%RSQM2)
NULLIFY(RADGRID%RLATIG)
NULLIFY(RADGRID%NASM0)
NULLIFY(RADGRID%MYMS)
NULLIFY(RADGRID%GELAM)
NULLIFY(RADGRID%GELAT)
NULLIFY(RADGRID%GESLO)
NULLIFY(RADGRID%GECLO)
NULLIFY(RADGRID%GEMU)
NULLIFY(RADGRID%RLATI)
NULLIFY(RADGRID%RIPI)


IF( LERADI )THEN   ! START OF LERADI BLOCK

  IF( NRADINT == 0 )THEN

    IF( NRADRES /= NSMAX )THEN
      WRITE(NULOUT,'("SUECRAD: NRADINT=0 REQUESTED, NRADRES RESET TO NSMAX")')
      NRADRES=NSMAX
    ENDIF
    RADGRID%NGPTOT=NGPTOT
    RADGRID%NGPTOTMX=NGPTOTMX

    YRRI%NASLB1=0
    YRRO%NASLB1=0

  ELSEIF( NRADINT >=1 .AND. NRADINT <= 3 )THEN

    LLGRIDONLY = .NOT.NRADINT==1
    YRRI%NASLB1=0
    YRRO%NASLB1=0

! set the default radiation grid resolution for the current model resolution
! if not already specified
    IF (LLREDURAD) THEN
      IF( NRADRES == 0 )THEN
        IF( LLINEAR_GRID )THEN                ! RATIO OF GRID-POINTS (MODEL/RAD)
          IF( NSMAX == 63 )THEN               
            NRADRES=21                        ! 3.62
            LLINEAR_GRID=.FALSE.
          ENDIF
          IF( NSMAX ==   95 ) NRADRES=   95   ! 1.00
          IF( NSMAX ==  159 ) NRADRES=   63   ! 5.84
          IF( NSMAX ==  255 ) NRADRES=   95   ! 6.69
          IF( NSMAX ==  319 ) NRADRES=  159   ! 3.87
          IF( NSMAX ==  399 ) NRADRES=  159   !
          IF( NSMAX ==  511 ) NRADRES=  159   !
          IF( NSMAX ==  639 ) NRADRES=  255   !
          IF( NSMAX ==  799 ) NRADRES=  319   !
          IF( NSMAX == 1023 ) NRADRES=  399   !
          IF( NSMAX == 1279 ) NRADRES=  511   ! 
          IF( NSMAX == 2047 ) NRADRES=  799   ! 
        ELSE ! NOT LINEAR GRID                
          IF( NSMAX ==   21 ) NRADRES=   21   ! 1.00
          IF( NSMAX ==   42 ) NRADRES=   21   ! 3.62
          IF( NSMAX ==   63 ) NRADRES=   42   ! 2.17
          IF( NSMAX ==  106 ) NRADRES=   63   ! 2.69
          IF( NSMAX ==  170 ) NRADRES=   63   ! 6.69
          IF( NSMAX ==  213 ) NRADRES=  106   ! 3.87
          IF( NSMAX ==  266 ) NRADRES=  106   ! 5.99
          IF( NSMAX ==  341 ) NRADRES=  106   !
          IF( NSMAX ==  426 ) NRADRES=  170   !
          IF( NSMAX ==  533 ) NRADRES=  213   !
          IF( NSMAX ==  682 ) NRADRES=  266   !
        ENDIF
      ENDIF
    ELSE
      IF( NRADRES == 0 )THEN
        IF( LLINEAR_GRID )THEN                ! RATIO OF GRID-POINTS (MODEL/RAD)
          IF( NSMAX == 63 )THEN               
            NRADRES=21                        ! 3.62
            LLINEAR_GRID=.FALSE.
          ENDIF
          IF( NSMAX ==   95 ) NRADRES=   95   ! 1.00
          IF( NSMAX ==  159 ) NRADRES=   63   ! 5.84
          IF( NSMAX ==  255 ) NRADRES=   95   ! 6.69
          IF( NSMAX ==  319 ) NRADRES=  159   ! 3.87
          IF( NSMAX ==  399 ) NRADRES=  159   ! 5.99
          IF( NSMAX ==  511 ) NRADRES=  255   ! 3.92
          IF( NSMAX ==  639 ) NRADRES=  319   ! 3.92
          IF( NSMAX ==  799 ) NRADRES=  399   ! 3.94
          IF( NSMAX == 1023 ) NRADRES=  511   ! 3.94
          IF( NSMAX == 1279 ) NRADRES=  639       ! 
          IF( NSMAX == 2047 ) NRADRES= 1023       ! 
        ELSE ! NOT LINEAR GRID                
          IF( NSMAX ==   21 ) NRADRES=   21   ! 1.00
          IF( NSMAX ==   42 ) NRADRES=   21   ! 3.62
          IF( NSMAX ==   63 ) NRADRES=   42   ! 2.17
          IF( NSMAX ==  106 ) NRADRES=   63   ! 2.69
          IF( NSMAX ==  170 ) NRADRES=   63   ! 6.69
          IF( NSMAX ==  213 ) NRADRES=  106   ! 3.87
          IF( NSMAX ==  266 ) NRADRES=  106   ! 5.99
          IF( NSMAX ==  341 ) NRADRES=  170   ! 3.92
          IF( NSMAX ==  426 ) NRADRES=  213   ! 3.92
          IF( NSMAX ==  533 ) NRADRES=  266   ! 3.94
          IF( NSMAX ==  682 ) NRADRES=  341   ! 3.94
        ENDIF
      ENDIF
    ENDIF

! test if radiation grid resolution has been set
    IF( NRADRES == 0 )THEN
      WRITE(NULOUT,'("SUECRAD: NRADRES NOT SET OR DEFAULT FOUND,NSMAX=",I4)')NSMAX
      CALL ABOR1('SUECRAD: NRADRES NOT SET OR DEFAULT FOUND')
    ENDIF

! test if no interpolation is required
    IF( NRADINT > 0 .AND. NRADRES == NSMAX )THEN
      WRITE(NULOUT,'("SUECRAD: NRADINT > 0 .AND. NRADRES = NSMAX, NRADINT RESET TO 0")')
      NRADINT=0
      GOTO 100
    ENDIF

    CALL GSTATS(1818,0)
    IF( CRTABLEFIL == 'not set' )THEN
      IF( LLINEAR_GRID )THEN
        IF( NRADRES < 1000 )THEN
          WRITE(CRTABLEFIL,'("rtablel_2",I3.3)')NRADRES
        ELSE
          WRITE(CRTABLEFIL,'("rtablel_2",I4.4)')NRADRES
        ENDIF
      ELSE
        IF( NRADRES < 1000 )THEN
          WRITE(CRTABLEFIL,'("rtable_2" ,I3.3)')NRADRES
        ELSE
          WRITE(CRTABLEFIL,'("rtable_2" ,I4.4)')NRADRES
        ENDIF
      ENDIF
    ENDIF
    CALL GSTATS(1818,1)

    RADGRID%NSMAX=NRADRES

    IF( MYPROC == JPIOMASTER )THEN
      IDIR=LEN_TRIM(CRTABLEDIR)
      IFIL=LEN_TRIM(CRTABLEFIL)
      CLFN=CRTABLEDIR(1:IDIR)//CRTABLEFIL(1:IFIL)
      OPEN(NULRAD,FILE=CLFN,ACTION="READ",STATUS="OLD",ERR=999)
      GOTO 1000
      999 CONTINUE
      WRITE(NULOUT,'("SUECRAD: UNABLE TO OPEN FILE ",A)')CLFN
      CALL ABOR1('SUECRAD: UNABLE TO OPEN RADIATION GRID RTABLE FILE')
      1000 CONTINUE
      NRGRI(:)=0
      CALL POSNAM(NULRAD,'NAMRGRI')
      READ (NULRAD,NAMRGRI)
      IDGL=1
      DO WHILE( NRGRI(IDGL)>0 )
        IF( LLDEBUG )THEN
          WRITE(NULOUT,'("SUECRAD: NRGRI(",I4,")=",I4)')IDGL,NRGRI(IDGL)
        ENDIF
        IDGL=IDGL+1
      ENDDO
      IDGL=IDGL-1
      RADGRID%NDGLG=IDGL
      IF( LLDEBUG )THEN
        WRITE(NULOUT,'("SUECRAD: RADGRID%NDGLG=",I4)')RADGRID%NDGLG
      ENDIF
      CLOSE(NULRAD)
    ENDIF
    CALL GSTATS(667,0)
    IF( NPROC > 1 )THEN
      CALL MPL_BROADCAST (RADGRID%NDGLG,MTAGRAD,JPIOMASTER,CDSTRING='SUECRAD:')
    ENDIF
    ALLOCATE(RADGRID%NRGRI(RADGRID%NDGLG))
    IF( MYPROC == JPIOMASTER )THEN
      RADGRID%NRGRI(1:RADGRID%NDGLG)=NRGRI(1:RADGRID%NDGLG)
    ENDIF
    IF( NPROC > 1 )THEN
      CALL MPL_BROADCAST (RADGRID%NRGRI(1:RADGRID%NDGLG),MTAGRAD,JPIOMASTER,CDSTRING='SUECRAD:')
    ENDIF
    CALL GSTATS(667,1)

    CALL GSTATS(1818,0)
    IF    ( NRADINT == 1 )THEN
      WRITE(NULOUT,'("SUECRAD: INTERPOLATION METHOD - SPECTRAL TRANSFORM")')
      RADGRID%NDGSUR=0
      YRRI%NSLWIDEN=0
      YRRI%NSLWIDES=0
      YRRI%NSLWIDEW=0
      YRRI%NSLWIDEE=0
      YRRO%NSLWIDEN=0
      YRRO%NSLWIDES=0
      YRRO%NSLWIDEW=0
      YRRO%NSLWIDEE=0
    ELSEIF( NRADINT == 2 )THEN
      WRITE(NULOUT,'("SUECRAD: INTERPOLATION METHOD - 4 POINT")')
      RADGRID%NDGSUR=2
    ELSEIF( NRADINT == 3 )THEN
      WRITE(NULOUT,'("SUECRAD: INTERPOLATION METHOD - 12 POINT")')
      RADGRID%NDGSUR=2
    ENDIF
    WRITE(NULOUT,'("SUECRAD: RADGRID%NDGSUR       =",I8)')RADGRID%NDGSUR

    RADGRID%NDGSAG=1-RADGRID%NDGSUR
    RADGRID%NDGENG=RADGRID%NDGLG+RADGRID%NDGSUR
    RADGRID%NDLON=RADGRID%NRGRI(RADGRID%NDGLG/2)
    WRITE(NULOUT,'("SUECRAD: RADGRID%NDGSAG       =",I8)')RADGRID%NDGSAG
    WRITE(NULOUT,'("SUECRAD: RADGRID%NDGENG       =",I8)')RADGRID%NDGENG
    WRITE(NULOUT,'("SUECRAD: RADGRID%NDGLG        =",I8)')RADGRID%NDGLG
    WRITE(NULOUT,'("SUECRAD: RADGRID%NDLON        =",I8)')RADGRID%NDLON
    CALL FLUSH(NULOUT)

    ALLOCATE(RADGRID%NLOENG(RADGRID%NDGSAG:RADGRID%NDGENG))
    RADGRID%NLOENG(1:RADGRID%NDGLG)=RADGRID%NRGRI(1:RADGRID%NDGLG)
    IF(RADGRID%NDGSUR >= 1)THEN
      DO JGLSUR=1,RADGRID%NDGSUR
        RADGRID%NLOENG(1-JGLSUR)=RADGRID%NLOENG(JGLSUR)
      ENDDO
      DO JGLSUR=1,RADGRID%NDGSUR
        RADGRID%NLOENG(RADGRID%NDGLG+JGLSUR)=RADGRID%NLOENG(RADGRID%NDGLG+1-JGLSUR)
      ENDDO
    ENDIF
    CALL GSTATS(1818,1)

! Setup the transform package for the radiation grid
    CALL SETUP_TRANS (KSMAX=RADGRID%NSMAX, &
     & KDGL=RADGRID%NDGLG, &
     & KLOEN=RADGRID%NLOENG(1:RADGRID%NDGLG), &
     & LDLINEAR_GRID=LLINEAR_GRID, &
     & LDSPLIT=LSPLIT, &
     & KRESOL=RADGRID%NRESOL_ID, &
     & LDGRIDONLY=LLGRIDONLY)

    ALLOCATE(RADGRID%NSTA(RADGRID%NDGSAG:RADGRID%NDGENG+N_REGIONS_NS-1,N_REGIONS_EW))
    ALLOCATE(RADGRID%NONL(RADGRID%NDGSAG:RADGRID%NDGENG+N_REGIONS_NS-1,N_REGIONS_EW))
    ALLOCATE(RADGRID%NPTRFRSTLAT(N_REGIONS_NS))
    ALLOCATE(RADGRID%NFRSTLAT(N_REGIONS_NS))
    ALLOCATE(RADGRID%NLSTLAT(N_REGIONS_NS))
    ALLOCATE(RADGRID%RMU(RADGRID%NDGSAG:RADGRID%NDGENG))
    ALLOCATE(RADGRID%RSQM2(RADGRID%NDGSAG:RADGRID%NDGENG))
    ALLOCATE(RADGRID%RLATIG(RADGRID%NDGSAG:RADGRID%NDGENG))

! Interrogate the transform package for the radiation grid
    CALL GSTATS(1818,0)
    CALL TRANS_INQ (KRESOL     =RADGRID%NRESOL_ID, &
     & KSPEC2     =RADGRID%NSPEC2, &
     & KNUMP      =RADGRID%NUMP, &
     & KGPTOT     =RADGRID%NGPTOT, &
     & KGPTOTG    =RADGRID%NGPTOTG, &
     & KGPTOTMX   =RADGRID%NGPTOTMX, &
     & KPTRFRSTLAT=RADGRID%NPTRFRSTLAT, &
     & KFRSTLAT   =RADGRID%NFRSTLAT, &
     & KLSTLAT    =RADGRID%NLSTLAT, &
     & KFRSTLOFF  =RADGRID%NFRSTLOFF, &
     & KSTA       =RADGRID%NSTA(1:RADGRID%NDGLG+N_REGIONS_NS-1,:), &
     & KONL       =RADGRID%NONL(1:RADGRID%NDGLG+N_REGIONS_NS-1,:), &
     & KPTRFLOFF  =RADGRID%NPTRFLOFF, &
     & PMU        =RADGRID%RMU(1:) )  

    IF( NRADINT == 2 .OR. NRADINT == 3 )THEN
      DO JGL=1,RADGRID%NDGLG
        RADGRID%RSQM2(JGL) = SQRT(1.0_JPRB - RADGRID%RMU(JGL)*RADGRID%RMU(JGL))
        RADGRID%RLATIG(JGL) = ASIN(RADGRID%RMU(JGL))
!       WRITE(NULOUT,'("SUECRAD: JGL=",I6," RADGRID%RLATIG=",F10.3)')&
!        & JGL,RADGRID%RLATIG(JGL)
      ENDDO
      IF(RADGRID%NDGSUR >= 1)THEN
        DO JGLSUR=1,RADGRID%NDGSUR
          RADGRID%RMU(1-JGLSUR)=RADGRID%RMU(JGLSUR)
          RADGRID%RSQM2(1-JGLSUR)=RADGRID%RSQM2(JGLSUR)
          RADGRID%RLATIG(1-JGLSUR)=RPI-RADGRID%RLATIG(JGLSUR)
        ENDDO
        DO JGLSUR=1,RADGRID%NDGSUR
          RADGRID%RMU(RADGRID%NDGLG+JGLSUR)=RADGRID%RMU(RADGRID%NDGLG+1-JGLSUR)
          RADGRID%RSQM2(RADGRID%NDGLG+JGLSUR)=RADGRID%RSQM2(RADGRID%NDGLG+1-JGLSUR)
          RADGRID%RLATIG(RADGRID%NDGLG+JGLSUR)=-RPI-RADGRID%RLATIG(RADGRID%NDGLG+1-JGLSUR)
        ENDDO
      ENDIF
    ENDIF

    RADGRID%NDGSAL=1
    RADGRID%NDGENL=RADGRID%NLSTLAT(MY_REGION_NS)-RADGRID%NFRSTLOFF
    RADGRID%NDSUR1=NSTENCILWIDE*2-1-MOD(RADGRID%NDLON,2)
    IDLSUR=MAX(RADGRID%NDLON,2*RADGRID%NSMAX+1)
    RADGRID%NDLSUR=IDLSUR+RADGRID%NDSUR1
    RADGRID%MYFRSTACTLAT=RADGRID%NFRSTLAT(MY_REGION_NS)
    RADGRID%MYLSTACTLAT=RADGRID%NLSTLAT(MY_REGION_NS)

    WRITE(NULOUT,'("SUECRAD: RADGRID%NRESOL_ID    =",I8)')RADGRID%NRESOL_ID
    WRITE(NULOUT,'("SUECRAD: RADGRID%NSMAX        =",I8)')RADGRID%NSMAX
    IF( NRADINT == 1 )THEN
      WRITE(NULOUT,'("SUECRAD: RADGRID%NSPEC2       =",I8)')RADGRID%NSPEC2
    ENDIF
    WRITE(NULOUT,'("SUECRAD: RADGRID%NGPTOT       =",I8)')RADGRID%NGPTOT
    WRITE(NULOUT,'("SUECRAD: RADGRID%NGPTOTG      =",I8)')RADGRID%NGPTOTG
    WRITE(NULOUT,'("SUECRAD: RADGRID%NDGSAL       =",I8)')RADGRID%NDGSAL
    WRITE(NULOUT,'("SUECRAD: RADGRID%NDGENL       =",I8)')RADGRID%NDGENL
    WRITE(NULOUT,'("SUECRAD: RADGRID%NDSUR1       =",I8)')RADGRID%NDSUR1
    WRITE(NULOUT,'("SUECRAD: RADGRID%NDLSUR       =",I8)')RADGRID%NDLSUR
    WRITE(NULOUT,'("SUECRAD: RADGRID%MYFRSTACTLAT =",I8)')RADGRID%MYFRSTACTLAT
    WRITE(NULOUT,'("SUECRAD: RADGRID%MYLSTACTLAT  =",I8)')RADGRID%MYLSTACTLAT
    CALL FLUSH(NULOUT)

    IF( NRADINT == 1 )THEN
      ALLOCATE(RADGRID%NASM0(0:RADGRID%NSMAX))
      ALLOCATE(RADGRID%MYMS(RADGRID%NUMP))
      CALL TRANS_INQ (KRESOL     =RADGRID%NRESOL_ID, &
       & KASM0      =RADGRID%NASM0, &
       & KMYMS      =RADGRID%MYMS )  
    ENDIF

    ALLOCATE(RADGRID%GELAM(RADGRID%NGPTOT))
    ALLOCATE(RADGRID%GELAT(RADGRID%NGPTOT))
    ALLOCATE(RADGRID%GESLO(RADGRID%NGPTOT))
    ALLOCATE(RADGRID%GECLO(RADGRID%NGPTOT))
    ALLOCATE(RADGRID%GEMU (RADGRID%NGPTOT))

    IOFF=0
    ILAT=RADGRID%NPTRFLOFF
    DO JGLAT=RADGRID%NFRSTLAT(MY_REGION_NS), &
       & RADGRID%NLSTLAT(MY_REGION_NS)  
      ZGEMU=RADGRID%RMU(JGLAT)
      ILAT=ILAT+1
      ISTLON  = RADGRID%NSTA(ILAT,MY_REGION_EW)
      IENDLON = ISTLON-1 + RADGRID%NONL(ILAT,MY_REGION_EW)

      DO JLON=ISTLON,IENDLON
        ZLON=  REAL(JLON-1,JPRB)*2.0_JPRB*RPI &
         & /REAL(RADGRID%NLOENG(JGLAT),JPRB)  
        IOFF=IOFF+1
        RADGRID%GELAM(IOFF) = ZLON
        RADGRID%GELAT(IOFF) = ASIN(ZGEMU)
        RADGRID%GESLO(IOFF) = SIN(ZLON)
        RADGRID%GECLO(IOFF) = COS(ZLON)
        RADGRID%GEMU (IOFF) = ZGEMU
      ENDDO
    ENDDO

    IF( NRADINT == 2 .OR. NRADINT == 3 )THEN

!   For grid point interpolations we need to calculate the halo size
!   required by each processor

      ALLOCATE(ZLATX(RADGRID%NGPTOTMX))
      ALLOCATE(ZLONX(RADGRID%NGPTOTMX))
      DO J=1,RADGRID%NGPTOT
        ZLATX(J)=RADGRID%GELAT(J)/RPI*2.0_JPRB*90.0_JPRB
        ZLONX(J)=(RADGRID%GELAM(J)-RPI)/RPI*180.0_JPRB+180.0_JPRB
      ENDDO
      ZMINRADLAT=MINVAL(ZLATX(1:RADGRID%NGPTOT))
      ZMAXRADLAT=MAXVAL(ZLATX(1:RADGRID%NGPTOT))
      ZMINRADLON=MINVAL(ZLONX(1:RADGRID%NGPTOT))
      ZMAXRADLON=MAXVAL(ZLONX(1:RADGRID%NGPTOT))
      IF( LLDEBUG )THEN
        WRITE(NULOUT,'("RADGRID,BEGIN")')
        IF( MYPROC /= 1 )THEN
          CALL MPL_SEND(RADGRID%NGPTOT,KDEST=NPRCIDS(1),KTAG=1,CDSTRING='SUECRAD.R')
          CALL MPL_SEND(ZLATX(1:RADGRID%NGPTOT),KDEST=NPRCIDS(1),KTAG=2,CDSTRING='SUECRAD.R')
          CALL MPL_SEND(ZLONX(1:RADGRID%NGPTOT),KDEST=NPRCIDS(1),KTAG=3,CDSTRING='SUECRAD.R')
        ENDIF
        IF( MYPROC == 1 )THEN
          DO JROC=1,NPROC
            IF( JROC == MYPROC )THEN
              DO J=1,RADGRID%NGPTOT
                WRITE(NULOUT,'(F7.2,2X,F7.2,2X,I6)')ZLATX(J),ZLONX(J),MYPROC
              ENDDO
            ELSE
              CALL MPL_RECV(IGPTOT,KSOURCE=NPRCIDS(JROC),KTAG=1,CDSTRING='SUECRAD.M')
              CALL MPL_RECV(ZLATX(1:IGPTOT),KSOURCE=NPRCIDS(JROC),KTAG=2,CDSTRING='SUECRAD.M')
              CALL MPL_RECV(ZLONX(1:IGPTOT),KSOURCE=NPRCIDS(JROC),KTAG=3,CDSTRING='SUECRAD.M')
              DO J=1,IGPTOT
                WRITE(NULOUT,'(F7.2,2X,F7.2,2X,I6)')ZLATX(J),ZLONX(J),JROC
              ENDDO
            ENDIF
          ENDDO
        ENDIF
        WRITE(NULOUT,'("RADGRID,END")')
      ENDIF
      DEALLOCATE(ZLATX)
      DEALLOCATE(ZLONX)
  
      ALLOCATE(ZLATX(NGPTOTMX))
      ALLOCATE(ZLONX(NGPTOTMX))
      DO J=1,NGPTOT
        ZLATX(J)=YRGSGEOM_NB%GELAT(J)/RPI*2.0_JPRB*90.0_JPRB
        ZLONX(J)=(YRGSGEOM_NB%GELAM(J)-RPI)/RPI*180.0_JPRB+180.0_JPRB
      ENDDO
      ZMINMDLLAT=MINVAL(ZLATX(1:NGPTOT))
      ZMAXMDLLAT=MAXVAL(ZLATX(1:NGPTOT))
      ZMINMDLLON=MINVAL(ZLONX(1:NGPTOT))
      ZMAXMDLLON=MAXVAL(ZLONX(1:NGPTOT))
      IF( LLDEBUG )THEN
        WRITE(NULOUT,'("MODELGRID,BEGIN")')
        IF( MYPROC /= 1 )THEN
          CALL MPL_SEND(NGPTOT,KDEST=NPRCIDS(1),KTAG=1,CDSTRING='SUECRAD')
          CALL MPL_SEND(ZLATX(1:NGPTOT),KDEST=NPRCIDS(1),KTAG=2,CDSTRING='SUECRAD')
          CALL MPL_SEND(ZLONX(1:NGPTOT),KDEST=NPRCIDS(1),KTAG=3,CDSTRING='SUECRAD')
          CALL MPL_SEND(NGLOBALINDEX(1:NGPTOT),KDEST=NPRCIDS(1),KTAG=4,CDSTRING='SUECRAD')
        ENDIF
        IF( MYPROC == 1 )THEN
          DO JROC=1,NPROC
            IF( JROC == MYPROC )THEN
              DO J=1,NGPTOT
                WRITE(NULOUT,'(F7.2,2X,F7.2,2X,I6,2X,I12)')ZLATX(J),ZLONX(J),MYPROC,NGLOBALINDEX(J)
              ENDDO
            ELSE
              CALL MPL_RECV(IGPTOT,KSOURCE=NPRCIDS(JROC),KTAG=1,CDSTRING='SUECRAD')
              CALL MPL_RECV(ZLATX(1:IGPTOT),KSOURCE=NPRCIDS(JROC),KTAG=2,CDSTRING='SUECRAD')
              CALL MPL_RECV(ZLONX(1:IGPTOT),KSOURCE=NPRCIDS(JROC),KTAG=3,CDSTRING='SUECRAD')
              ALLOCATE(IGLOBALINDEX(1:IGPTOT))
              CALL MPL_RECV(IGLOBALINDEX(1:IGPTOT),KSOURCE=NPRCIDS(JROC),KTAG=4,CDSTRING='SUECRAD')
              DO J=1,IGPTOT
                WRITE(NULOUT,'(F7.2,2X,F7.2,2X,I6,2X,I12)')ZLATX(J),ZLONX(J),JROC,IGLOBALINDEX(J)
              ENDDO
              DEALLOCATE(IGLOBALINDEX)
            ENDIF
          ENDDO
        ENDIF
        WRITE(NULOUT,'("MODELGRID,END")')
      ENDIF
      DEALLOCATE(ZLATX)
      DEALLOCATE(ZLONX)
  
      IF( LLDEBUG )THEN
        WRITE(NULOUT,'("ZMINRADLAT=",F10.2)')ZMINRADLAT
        WRITE(NULOUT,'("ZMINMDLLAT=",F10.2)')ZMINMDLLAT
        WRITE(NULOUT,'("ZMAXRADLAT=",F10.2)')ZMAXRADLAT
        WRITE(NULOUT,'("ZMAXMDLLAT=",F10.2)')ZMAXMDLLAT
        WRITE(NULOUT,'("ZMINRADLON=",F10.2)')ZMINRADLON
        WRITE(NULOUT,'("ZMINMDLLON=",F10.2)')ZMINMDLLON
        WRITE(NULOUT,'("ZMAXRADLON=",F10.2)')ZMAXRADLON
        WRITE(NULOUT,'("ZMAXMDLLON=",F10.2)')ZMAXMDLLON
      ENDIF

      ZLAT=NDGLG/180.0_JPRB
      ILATS_DIFF_C=CEILING(ABS(ZMINRADLAT-ZMINMDLLAT)*ZLAT)
      ILATS_DIFF_F=FLOOR  (ABS(ZMINRADLAT-ZMINMDLLAT)*ZLAT)
      IF( ZMINRADLAT < ZMINMDLLAT )THEN
        YRRI%NSLWIDES=JP_MIN_HALO+ILATS_DIFF_C
      ELSE
        YRRI%NSLWIDES=MAX(0,JP_MIN_HALO-ILATS_DIFF_F)
      ENDIF
      ILATS_DIFF_C=CEILING(ABS(ZMAXRADLAT-ZMAXMDLLAT)*ZLAT)
      ILATS_DIFF_F=FLOOR  (ABS(ZMAXRADLAT-ZMAXMDLLAT)*ZLAT)
      IF( ZMAXRADLAT < ZMAXMDLLAT )THEN
        YRRI%NSLWIDEN=MAX(0,JP_MIN_HALO-ILATS_DIFF_F)
      ELSE
        YRRI%NSLWIDEN=JP_MIN_HALO+ILATS_DIFF_C
      ENDIF
      ILATS_DIFF_C=CEILING(ABS(ZMINRADLON-ZMINMDLLON)*ZLAT)
      ILATS_DIFF_F=FLOOR  (ABS(ZMINRADLON-ZMINMDLLON)*ZLAT)
      IF( ZMINRADLON < ZMINMDLLON )THEN
        YRRI%NSLWIDEW=JP_MIN_HALO+ILATS_DIFF_C
      ELSE
        YRRI%NSLWIDEW=MAX(0,JP_MIN_HALO-ILATS_DIFF_F)
      ENDIF
      ILATS_DIFF_C=CEILING(ABS(ZMAXRADLON-ZMAXMDLLON)*ZLAT)
      ILATS_DIFF_F=FLOOR  (ABS(ZMAXRADLON-ZMAXMDLLON)*ZLAT)
      IF( ZMAXRADLON < ZMAXMDLLON )THEN
        YRRI%NSLWIDEE=MAX(0,JP_MIN_HALO-ILATS_DIFF_F)
      ELSE
        YRRI%NSLWIDEE=JP_MIN_HALO+ILATS_DIFF_C
      ENDIF

      ZLAT=RADGRID%NDGLG/180.0_JPRB
      ILATS_DIFF_C=CEILING(ABS(ZMINRADLAT-ZMINMDLLAT)*ZLAT)
      ILATS_DIFF_F=FLOOR  (ABS(ZMINRADLAT-ZMINMDLLAT)*ZLAT)
      IF( ZMINMDLLAT < ZMINRADLAT )THEN
        YRRO%NSLWIDES=JP_MIN_HALO+ILATS_DIFF_C
      ELSE
        YRRO%NSLWIDES=MAX(0,JP_MIN_HALO-ILATS_DIFF_F)
      ENDIF
      ILATS_DIFF_C=CEILING(ABS(ZMAXRADLAT-ZMAXMDLLAT)*ZLAT)
      ILATS_DIFF_F=FLOOR  (ABS(ZMAXRADLAT-ZMAXMDLLAT)*ZLAT)
      IF( ZMAXMDLLAT < ZMAXRADLAT )THEN
        YRRO%NSLWIDEN=MAX(0,JP_MIN_HALO-ILATS_DIFF_F)
      ELSE
        YRRO%NSLWIDEN=JP_MIN_HALO+ILATS_DIFF_C
      ENDIF
      ILATS_DIFF_C=CEILING(ABS(ZMINRADLON-ZMINMDLLON)*ZLAT)
      ILATS_DIFF_F=FLOOR  (ABS(ZMINRADLON-ZMINMDLLON)*ZLAT)
      IF( ZMINMDLLON < ZMINRADLON )THEN
        YRRO%NSLWIDEW=JP_MIN_HALO+ILATS_DIFF_C
      ELSE
        YRRO%NSLWIDEW=MAX(0,JP_MIN_HALO-ILATS_DIFF_F)
      ENDIF
      ILATS_DIFF_C=CEILING(ABS(ZMAXRADLON-ZMAXMDLLON)*ZLAT)
      ILATS_DIFF_F=FLOOR  (ABS(ZMAXRADLON-ZMAXMDLLON)*ZLAT)
      IF( ZMAXMDLLON < ZMAXRADLON )THEN
        YRRO%NSLWIDEE=MAX(0,JP_MIN_HALO-ILATS_DIFF_F)
      ELSE
        YRRO%NSLWIDEE=JP_MIN_HALO+ILATS_DIFF_C
      ENDIF

    ENDIF

    RADGRID%NDGSAH=MAX(RADGRID%NDGSAG,&
     & RADGRID%NDGSAL+RADGRID%NFRSTLOFF-YRRO%NSLWIDEN)-RADGRID%NFRSTLOFF  
    RADGRID%NDGENH=MIN(RADGRID%NDGENG,&
     & RADGRID%NDGENL+RADGRID%NFRSTLOFF+YRRO%NSLWIDES)-RADGRID%NFRSTLOFF  
    WRITE(NULOUT,'("SUECRAD: RADGRID%NDGSAH       =",I8)')RADGRID%NDGSAH
    WRITE(NULOUT,'("SUECRAD: RADGRID%NDGENH       =",I8)')RADGRID%NDGENH

    IF( NRADINT == 2 .OR. NRADINT == 3 )THEN

      ILBRLATI = MAX(RADGRID%NDGSAG,&
       & RADGRID%NDGSAL+RADGRID%NFRSTLOFF-YRRO%NSLWIDEN)-RADGRID%NFRSTLOFF  
      IUBRLATI = MIN(RADGRID%NDGENG,&
       & RADGRID%NDGENL+RADGRID%NFRSTLOFF+YRRO%NSLWIDES)-RADGRID%NFRSTLOFF  
      ALLOCATE(RADGRID%RLATI(ILBRLATI:IUBRLATI))
      ALLOCATE(RADGRID%RIPI(ILBRLATI:IUBRLATI,3))
  
      DO JGL= ILBRLATI,IUBRLATI
        IGLGLO=JGL+RADGRID%NFRSTLOFF
        IF(IGLGLO >= 0.AND.IGLGLO <= RADGRID%NDGLG) THEN
          ZD1=RADGRID%RLATIG(IGLGLO-1)-RADGRID%RLATIG(IGLGLO)
          ZD2=RADGRID%RLATIG(IGLGLO-1)-RADGRID%RLATIG(IGLGLO+1)
          ZD3=RADGRID%RLATIG(IGLGLO-1)-RADGRID%RLATIG(IGLGLO+2)
          ZD4=RADGRID%RLATIG(IGLGLO  )-RADGRID%RLATIG(IGLGLO+1)
          ZD5=RADGRID%RLATIG(IGLGLO  )-RADGRID%RLATIG(IGLGLO+2)
          ZD6=RADGRID%RLATIG(IGLGLO+1)-RADGRID%RLATIG(IGLGLO+2)
          RADGRID%RIPI(JGL,1)=-1.0_JPRB/(ZD1*ZD4*ZD5)
          RADGRID%RIPI(JGL,2)= 1.0_JPRB/(ZD2*ZD4*ZD6)
          RADGRID%RIPI(JGL,3)=-1.0_JPRB/(ZD3*ZD5*ZD6)
        ENDIF
        RADGRID%RLATI(JGL)=RADGRID%RLATIG(IGLGLO)
      ENDDO

      YRRI%CVER='RI'
      IDGSAH = MAX(NDGSAG,NDGSAL+NFRSTLOFF-YRRI%NSLWIDEN)-NFRSTLOFF
      IDGENH = MIN(NDGENG,NDGENL+NFRSTLOFF+YRRI%NSLWIDES)-NFRSTLOFF
      CALL SLCSET(YRRI,MY_REGION_NS,MY_REGION_EW,&
       & NDGLG,NDLON,NDGSAG,NDGENG,NDGSAL,NDGENL,IDGSAH,IDGENH,&
       & IDUM,IDUM,IDUM,IDUM,IDUM,&
       & NDSUR1,NDLSUR,NDGSUR,NGPTOT,&
       & NPTRFLOFF,NFRSTLOFF,MYFRSTACTLAT,MYLSTACTLAT,&
       & NSTA,NONL,NLOENG,NPTRFRSTLAT,NFRSTLAT,NLSTLAT,&
       & YRCSGLEG%RMU,YRCSGLEG%RSQM2)
      WRITE(NULOUT,'("SUECRAD: YRRI%NASLB1=",I12)')YRRI%NASLB1

      YRRO%CVER='RO'
      CALL SLCSET(YRRO,MY_REGION_NS,MY_REGION_EW,&
       & RADGRID%NDGLG,RADGRID%NDLON,RADGRID%NDGSAG,&
       & RADGRID%NDGENG,RADGRID%NDGSAL,RADGRID%NDGENL,RADGRID%NDGSAH,RADGRID%NDGENH,&
       & IDUM,IDUM,IDUM,IDUM,IDUM,&
       & RADGRID%NDSUR1,RADGRID%NDLSUR,RADGRID%NDGSUR,RADGRID%NGPTOT,&
       & RADGRID%NPTRFLOFF,RADGRID%NFRSTLOFF,RADGRID%MYFRSTACTLAT,RADGRID%MYLSTACTLAT,&
       & RADGRID%NSTA,RADGRID%NONL,RADGRID%NLOENG,RADGRID%NPTRFRSTLAT,&
       & RADGRID%NFRSTLAT,RADGRID%NLSTLAT,&
       & RADGRID%RMU,RADGRID%RSQM2)
      WRITE(NULOUT,'("SUECRAD: YRRO%NASLB1=",I12)')YRRO%NASLB1

      IF( LLDEBUG )THEN
        WRITE(NULOUT,'("")')
        IRIWIDEMAXN=0
        IRIWIDEMAXS=0
        IRIWIDEMAXW=0
        IRIWIDEMAXE=0
        IROWIDEMAXN=0
        IROWIDEMAXS=0
        IROWIDEMAXW=0
        IROWIDEMAXE=0
        IARIB1MAX=0
        IAROB1MAX=0
        IWIDE(1)=YRRI%NSLWIDEN
        IWIDE(2)=YRRI%NSLWIDES
        IWIDE(3)=YRRI%NSLWIDEW
        IWIDE(4)=YRRI%NSLWIDEE
        IWIDE(5)=YRRO%NSLWIDEN
        IWIDE(6)=YRRO%NSLWIDES
        IWIDE(7)=YRRO%NSLWIDEW
        IWIDE(8)=YRRO%NSLWIDEE
        IWIDE(9)=YRRI%NASLB1
        IWIDE(10)=YRRO%NASLB1
        IF( MYPROC /= 1 )THEN
          CALL MPL_SEND(IWIDE(1:10),KDEST=NPRCIDS(1),KTAG=1,CDSTRING='SUECRAD.W')
        ENDIF
        IF( MYPROC == 1 )THEN
          DO JROC=1,NPROC
            IF( JROC /= MYPROC )THEN
              CALL MPL_RECV(IWIDE(1:10),KSOURCE=NPRCIDS(JROC),KTAG=1,CDSTRING='SUECRAD.W')
            ENDIF
            WRITE(NULOUT,'("SUECRAD: PROC=",I5,2X,"YRRI%NSLWIDEN=",I3,2X,"YRRO%NSLWIDEN=",I3 )')&
             & JROC,IWIDE(1),IWIDE(5)  
            WRITE(NULOUT,'("SUECRAD: PROC=",I5,2X,"YRRI%NSLWIDES=",I3,2X,"YRRO%NSLWIDES=",I3 )')&
             & JROC,IWIDE(2),IWIDE(6)  
            WRITE(NULOUT,'("SUECRAD: PROC=",I5,2X,"YRRI%NSLWIDEW=",I3,2X,"YRRO%NSLWIDEW=",I3 )')&
             & JROC,IWIDE(3),IWIDE(7)  
            WRITE(NULOUT,'("SUECRAD: PROC=",I5,2X,"YRRI%NSLWIDEE=",I3,2X,"YRRO%NSLWIDEE=",I3 )')&
             & JROC,IWIDE(4),IWIDE(8)  
            WRITE(NULOUT,'("SUECRAD: PROC=",I5,2X,"YRRI%NASLB1=",I10,2X,"YRRO%NASLB1=",I10 )')&
             & JROC,IWIDE(9),IWIDE(10)
            WRITE(NULOUT,'("")')
            IF( IWIDE(1) > IRIWIDEMAXN ) IRIWIDEMAXN=IWIDE(1)
            IF( IWIDE(2) > IRIWIDEMAXS ) IRIWIDEMAXS=IWIDE(2)
            IF( IWIDE(3) > IRIWIDEMAXW ) IRIWIDEMAXW=IWIDE(3)
            IF( IWIDE(4) > IRIWIDEMAXE ) IRIWIDEMAXE=IWIDE(4)
            IF( IWIDE(5) > IROWIDEMAXN ) IROWIDEMAXN=IWIDE(5)
            IF( IWIDE(6) > IROWIDEMAXS ) IROWIDEMAXS=IWIDE(6)
            IF( IWIDE(7) > IROWIDEMAXW ) IROWIDEMAXW=IWIDE(7)
            IF( IWIDE(8) > IROWIDEMAXE ) IROWIDEMAXE=IWIDE(8)
            IF( IWIDE(9)  > IARIB1MAX  ) IARIB1MAX  =IWIDE(9)
            IF( IWIDE(10) > IAROB1MAX  ) IAROB1MAX  =IWIDE(10)
          ENDDO
          WRITE(NULOUT,'("")')
          WRITE(NULOUT,'("SUECRAD: YRRI%NSLWIDEN(MAX)  =",I8)')IRIWIDEMAXN
          WRITE(NULOUT,'("SUECRAD: YRRI%NSLWIDES(MAX)  =",I8)')IRIWIDEMAXS
          WRITE(NULOUT,'("SUECRAD: YRRI%NSLWIDEW(MAX)  =",I8)')IRIWIDEMAXW
          WRITE(NULOUT,'("SUECRAD: YRRI%NSLWIDEE(MAX)  =",I8)')IRIWIDEMAXE
          WRITE(NULOUT,'("SUECRAD: YRRO%NSLWIDEN(MAX)  =",I8)')IROWIDEMAXN
          WRITE(NULOUT,'("SUECRAD: YRRO%NSLWIDES(MAX)  =",I8)')IROWIDEMAXS
          WRITE(NULOUT,'("SUECRAD: YRRO%NSLWIDEW(MAX)  =",I8)')IROWIDEMAXW
          WRITE(NULOUT,'("SUECRAD: YRRO%NSLWIDEE(MAX)  =",I8)')IROWIDEMAXE
          WRITE(NULOUT,'("SUECRAD: YRRI%NASLB1(MAX)    =",I10)')IARIB1MAX
          WRITE(NULOUT,'("SUECRAD: YRRO%NASLB1(MAX)    =",I10)')IAROB1MAX
          WRITE(NULOUT,'("")')
        ENDIF
        CALL FLUSH(NULOUT)
      ENDIF

    ENDIF
    CALL GSTATS(1818,1)

  ELSE

    WRITE(NULOUT,'("SUECRAD: INVALID VALUE FOR NRADINT=",I6)')NRADINT
    CALL ABOR1('SUECRAD: NRADINT INVALID')

  ENDIF

!  Adjust NRPROMA to optimise for memory usage and vector length
!  Only do this if LOPTRPROMA is true

  IF (LOPTRPROMA) THEN
!   Allow nrproma to drift upwards by up to 5 percent if this results
!   in a reduction of the number of grid point blocks
    ITHRMAX=OML_MAX_THREADS()
    IF( ITHRMAX > 1 )THEN
!    Optimise NRPROMA for maximum number of threads
      IRPROMA=NRPROMA*1.05
      NRPROMA=(RADGRID%NGPTOTMX-1)/ITHRMAX+1
      I=1
      DO WHILE( NRPROMA > IRPROMA )
        I=I+1
        NRPROMA=(RADGRID%NGPTOTMX-1)/(ITHRMAX*I)+1
      ENDDO
! Check if we have enough blocks to switch to a more optimal nrproma
! i.e. more than 10 blocks per thread
      IGPBLKSMX=(RADGRID%NGPTOTMX-1)/NRPROMA+1
      IF( IGPBLKSMX/ITHRMAX > 10 )THEN
        NRPROMA=8
      ENDIF
    ELSE
      IRPROMABEG=NRPROMA+1
      IRPROMAEND=IRPROMABEG+NRPROMA*5/100
      IGPBLKSMX=(RADGRID%NGPTOTMX-1)/NRPROMA+1
      NRPROMA=(RADGRID%NGPTOTMX-1)/IGPBLKSMX+1
      DO JJ=IRPROMABEG,IRPROMAEND
        IMX=(RADGRID%NGPTOTMX-1)/JJ+1
        IPR=(RADGRID%NGPTOTMX-1)/IMX+1
        IF (IMX < IGPBLKSMX) THEN
          IGPBLKSMX=IMX
          NRPROMA=IPR
        ENDIF
      ENDDO
    ENDIF
  ENDIF

ENDIF              ! END OF LERADI BLOCK


! Default value of NPROMALW set to NPROMA

NPROMALW = NPROMA

! Set-up for the linearized (TL/AD) longwave radiation

IF (LERADLW2) THEN
  
!  Adjust NPROMALW to optimise for memory usage and vector length
!  Only do this if LOPTLWPR is true

!mj  IF (LOPTLWPR .AND. LH2OCO2) THEN
  IF (LOPTLWPR) THEN

! First estimate based on number of suggested loops inside of LWAD

    NPROMALW = NPROMA/NLOOPLW

! Adjustment for optimal length    

    IRPROMABEG=NPROMALW+1
    IRPROMAEND=IRPROMABEG+NPROMALW*5/100
    IGPBLKSMX=(NPROMA-1)/NPROMALW+1
    NPROMALW=(NPROMA-1)/IGPBLKSMX+1
    DO JJ=IRPROMABEG,IRPROMAEND
      IMX=(NPROMA-1)/JJ+1
      IPR=(NPROMA-1)/IMX+1
      IF (IMX < IGPBLKSMX) THEN
        IGPBLKSMX=IMX
        NPROMALW=IPR
      ENDIF
    ENDDO
  ENDIF

! Length of the last loop inside of LWAD after NPROMALW optimization

  NLASTLW = MOD(NPROMA,NPROMALW)

! Number of optimzed loops 

  NLOOPLWO = NPROMA/NPROMALW
  IF (NLASTLW /= 0) THEN
    NLOOPLWO = NLOOPLWO +1
  ENDIF
   
ELSE
  NLOOPLWO=0
  NLASTLW=0
ENDIF

!      ----------------------------------------------------------------

!*       4.    INITIALIZE RADIATION COEFFICIENTS.
!              ----------------------------------

DIFF   = 1.66_JPRB
R10E   = 0.4342945_JPRB

CALL GSTATS(1818,0)
CALL SURDI

!      ----------------------------------------------------------------

!*       5.    INITIALIZE RADIATION ABSORPTION COEFFICIENTS
!              --------------------------------------------

!*       5.1.  Initialization routine for RRTM
!              -------------------------------

CALL SURRTAB
CALL SURRTPK
CALL SURRTRF
!!! CALL SURRTFTR 
CALL SU_CLOP550

IF (LRRTM) THEN
  IF (KLEV > NFLEVG) THEN
    WRITE(UNIT=KULOUT,&
     & FMT='('' RRTM MAXIMUM NUMBER OF LAYERS IS REACHED'',&
     & '' CALL ABORT'')')  
    CALL ABOR1(' ABOR1 CALLED SUECRAD')
  ENDIF
    
! Read the absorption coefficient data and reduce from 256 to 140 g-points

  CALL RRTM_INIT_140GP

  INBLW=16

ELSE
  INBLW=6

ENDIF

LACRHL=LRAY.AND.LHLRADUPD
CALL SULWN
IF(LACRHL.OR..NOT.LRAY) THEN
   CALL SUSWN(NTSW, NSW)
ENDIF
   ! with LHLRADUPD, also for LRAY and LRAYHL to initialize RSUN weights

IF(.NOT.LRAY) THEN
   CALL SUCLOPN(NTSW, NSW, KLEV)
   CALL SUAERSN (NTSW,NSW)
ENDIF

!-- routines specific to SRTM
IF (LSRTM) THEN
  NTSW=14
  ISW =14
  CALL SRTM_INIT
  CALL SUSRTAB
  CALL SUSRTAER
  CALL SUSRTCOP
  WRITE(UNIT=KULOUT,FMT='(''SRTM Configuration'',L8,3I4)')LSRTM,NTSW,ISW,JPGPT
ELSEIF (.NOT.LRAY) THEN  ! LRAYFM with NSW .le. 6
  IF (.NOT.LONEWSW .OR. ((NSW /= 2).AND.(NSW /= 4).AND.(NSW /= 6)) ) THEN
     WRITE(UNIT=KULOUT,FMT='(''Wrong SW Configuration for IFSRAD'',L8,I3)')LONEWSW,NSW
  ENDIF
ELSEIF (LRAY.AND.(NSW /= 1.OR.NSWB_MNH /= 1)) THEN
  WRITE(UNIT=KULOUT,FMT='(A,I3,A,I3,A)') &
   & 'SUECRAD: LRAY=.T. with NSW=',NSW,' and NSWB_MNH=',NSWB_MNH,' != 1!'
   IF (.NOT.LACRHL) CALL ABOR1('SUECRAD: ABORT')
ENDIF
WRITE(UNIT=KULOUT,FMT='('' INBLW,NTSW,NSW SET EQUAL TO:'',3I3)') INBLW,NTSW,NSW


!-- routine specific to the UV processor
IF (LUVPROC) THEN
  NUVTIM = NUVTIM * INT(RDAY)
  CALL SU_UVRADI ( NUV )
ENDIF

!      ----------------------------------------------------------------

!*       6.    INITIALIZE AEROSOL OPTICAL PARAMETERS AND DISTRIBUTION
!              ------------------------------------------------------

!- LW optical properties
CALL SUAERL
!- SW optical properties moved above
!CALL SUAERSN (NTSW,NSW)

!- horizontal distribution      
CALL SUAERH

!- vertical distribution
CALL SUAERV ( KLEV  , PETAH,&
 & CVDAES , CVDAEL , CVDAEU , CVDAED,&
 & RCTRBGA, RCVOBGA, RCSTBGA, RCAEOPS, RCAEOPL, RCAEOPU,&
 & RCAEOPD, RCTRPT , RCAEADK, RCAEADM, RCAEROS &
 & )  

!-- Overlap function (only used if NOVLP=4)
CALL SUOVLP ( KLEV )

!-- parameters for prognostic aerosols: now called from phys_ec/suphec.F90
!IF (NACTAERO > 0) THEN
!  CALL SU_AERW
!ENDIF

!      ----------------------------------------------------------------

!*       7.    INITIALIZE SATELLITE GEOMETRICAL/RADIOMETRIC PARAMETERS
!              -------------------------------------------------------

!IF (LEPHYS .AND. NMODE > 1) THEN
!  CALL SUSAT
!ENDIF
CALL GSTATS(1818,1)

!      ----------------------------------------------------------------

!*       8.    INITIALIZE CLIMATOLOGICAL OZONE DISTRIBUTION
!              --------------------------------------------
!                  (not done here!!!  called from APLPAR as it depends
!                     on model pressure levels!)

!      ----------------------------------------------------------------

!*       9.    SET UP MODEL CONFIGURATION FOR TIME-SPACE INTERPOLATION
!              -------------------------------------------------------

ZTSTEP=MAX(TSTEP,1.0_JPRB)
ZSTPHR=RHOUR/ZTSTEP
IRADFR=NRADFR
IF(NRADFR < 0) THEN
  NRADFR=-NRADFR*ZSTPHR+0.5_JPRB
ENDIF
NRADPFR=NRADPFR*NRADFR
IF (MOD(NRADPLA,2) == 0.AND. NRADPLA /= 0) THEN
  NRADPLA=NRADPLA+1
ENDIF

IF(NRADUV < 0) THEN
  NRADUV=-NRADUV*ZSTPHR+0.5_JPRB
ENDIF

IST1HR=ZSTPHR+0.05_JPRB
ISTNHR=  NLNGR1H *ZSTPHR+0.05_JPRB
IF (MOD(RHOUR,ZTSTEP) > 0.1_JPRB) THEN
  801 CONTINUE
  IST1HR=IST1HR+1
  IF (MOD(ISTNHR,IST1HR) /= 0) GO TO 801
ENDIF
IF (NRADFR == 1) THEN
  NRADSFR=NRADFR
ELSE
  NRADSFR=IST1HR
ENDIF
NRADNFR=NRADFR
NRADE1H=IST1HR
NRADE3H=3*IST1HR

IF(LRAYFM) THEN
  NRPROMA=NDLON+6+(1-MOD(NDLON,2))
ENDIF

!      ----------------------------------------------------------------

!*       10.    ALLOCATE WORK ARRAYS
!               --------------------

IU = NULOUT
LLP = NPRINTLEV >= 1.OR. LALLOPR

IF (LEPHYS) THEN
  ALLOCATE(EMTD(NPROMA,NFLEVG+1,NGPBLKS))
  IF(LLP)WRITE(IU,9) 'EMTD     ',SIZE(EMTD     ),SHAPE(EMTD     )
  ALLOCATE(TRSW(NPROMA,NFLEVG+1,NGPBLKS))
  IF(LLP)WRITE(IU,9) 'TRSW     ',SIZE(TRSW     ),SHAPE(TRSW     )
  ALLOCATE(EMTC(NPROMA,NFLEVG+1,NGPBLKS))
  IF(LLP)WRITE(IU,9) 'EMTC     ',SIZE(EMTC     ),SHAPE(EMTC     )
  ALLOCATE(TRSC(NPROMA,NFLEVG+1,NGPBLKS))
  IF(LLP)WRITE(IU,9) 'TRSC     ',SIZE(TRSC     ),SHAPE(TRSC     )


!  IF (LEPAERO) THEN
    ALLOCATE(TAUAER(NPROMA,NFLEVG,6,NGPBLKS))
    IF(LLP)WRITE(IU,9) 'TAUAER   ',SIZE(TAUAER   ),SHAPE(TAUAER   )
    TAUAER = 0._JPRB
!  ENDIF

  ALLOCATE(SRSWD(NPROMA,NGPBLKS))
  IF(LLP)WRITE(IU,9) 'SRSWD    ',SIZE(SRSWD    ),SHAPE(SRSWD    )
  ALLOCATE(SRSWDC(NPROMA,NGPBLKS))                               
  IF(LLP)WRITE(IU,9) 'SRSWDC   ',SIZE(SRSWDC   ),SHAPE(SRSWDC   )
  ALLOCATE(SRLWD(NPROMA,NGPBLKS))
  IF(LLP)WRITE(IU,9) 'SRLWD    ',SIZE(SRLWD    ),SHAPE(SRLWD    )
  ALLOCATE(SRLWDC(NPROMA,NGPBLKS))                               
  IF(LLP)WRITE(IU,9) 'SRLWDC   ',SIZE(SRLWDC   ),SHAPE(SRLWDC   )
  ALLOCATE(SRSWDCS(NPROMA,NGPBLKS))
  IF(LLP)WRITE(IU,9) 'SRSWDCS  ',SIZE(SRSWDCS  ),SHAPE(SRSWDCS  )
  ALLOCATE(SRLWDCS(NPROMA,NGPBLKS))
  IF(LLP)WRITE(IU,9) 'SRLWDCS  ',SIZE(SRLWDCS  ),SHAPE(SRLWDCS  )
  ALLOCATE(SRSWDV(NPROMA,NGPBLKS))
  IF(LLP)WRITE(IU,9) 'SRSWDV   ',SIZE(SRSWDV   ),SHAPE(SRSWDV   )
  ALLOCATE(SRSWDUV(NPROMA,NGPBLKS))
  IF(LLP)WRITE(IU,9) 'SRSWDUV  ',SIZE(SRSWDUV  ),SHAPE(SRSWDUV  )
  ALLOCATE(EDRO(NPROMA,NGPBLKS))
  IF(LLP)WRITE(IU,9) 'EDRO     ',SIZE(EDRO     ),SHAPE(EDRO     )
  ALLOCATE(SRSWPAR(NPROMA,NGPBLKS))
  IF(LLP)WRITE(IU,9) 'SRSWPAR  ',SIZE(SRSWPAR  ),SHAPE(SRSWPAR  )
  ALLOCATE(SRSWUVB(NPROMA,NGPBLKS))
  IF(LLP)WRITE(IU,9) 'SRSWUVB  ',SIZE(SRSWUVB  ),SHAPE(SRSWUVB  )

ELSEIF(LMPHYS .AND. (LRAYFM.OR.LRAYFM15)) THEN
  ALLOCATE(EMTD(NPROMA,NFLEVG+1,NGPBLKS))
  IF(LLP)WRITE(IU,9) 'EMTD     ',SIZE(EMTD     ),SHAPE(EMTD     )
  ALLOCATE(TRSW(NPROMA,NFLEVG+1,NGPBLKS))
  IF(LLP)WRITE(IU,9) 'TRSW     ',SIZE(TRSW     ),SHAPE(TRSW     )
  ALLOCATE(EMTU(NPROMA,NFLEVG+1,NGPBLKS))
  IF(LLP)WRITE(IU,9) 'EMTC     ',SIZE(EMTU     ),SHAPE(EMTU     )
  ALLOCATE(RMOON(NPROMA,NGPBLKS))
  IF(LLP)WRITE(IU,9) 'RMOON    ',SIZE(RMOON    ),SHAPE(RMOON    )
ENDIF
ALLOCATE(SRSWPARC(NPROMA,NGPBLKS))
IF(LLP)WRITE(IU,9) 'SRSWPARC ',SIZE(SRSWPARC ),SHAPE(SRSWPARC )
ALLOCATE(SRSWTINC(NPROMA,NGPBLKS))
IF(LLP)WRITE(IU,9) 'SRSWTINC ',SIZE(SRSWTINC ),SHAPE(SRSWTINC )
ALLOCATE(SRFDIR(NPROMA,NGPBLKS))
IF(LLP)WRITE(IU,9) 'SRFDIR   ',SIZE(SRFDIR   ),SHAPE(SRFDIR   )
ALLOCATE(SRCDIR(NPROMA,NGPBLKS))
IF(LLP)WRITE(IU,9) 'SRCDIR   ',SIZE(SRCDIR   ),SHAPE(SRCDIR   )

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!      ----------------------------------------------------------------

!*       10.    PRINT FINAL VALUES.
!               -------------------

IF (LOUTPUT) THEN
  WRITE(UNIT=KULOUT,FMT='('' COMMON YOERAD '')')
  WRITE(UNIT=KULOUT,FMT='('' LERADI  = '',L5 &
   & ,'' LERAD1H = '',L5,'' LECO2VAR= '',L5,'' LHGHG = '',L5 &
   & ,'' NLNGR1H = '',I2,'' NRADSFR = '',I2)')&
   & LERADI,LERAD1H,LECO2VAR,LHGHG,NLNGR1H,NRADSFR  
  WRITE(UNIT=KULOUT,FMT='('' LEPO3RA  = '',L5,'' YO3%LGP = '',L5 )') LEPO3RA,YO3%LGP
  WRITE(UNIT=KULOUT,FMT='('' NRADFR  = '',I2 &
   & ,'' NRADPFR = '',I3 &
   & ,'' NRADE1H = '',I3 &
   & ,'' NRADE3H = '',I3 &
   & ,'' NRADELG = '',I3 &
   & ,'' NRADPLA = '',I2 &
   & ,'' NRPROMA = '',I5 &
   & )')&
   & NRADFR,NRADPFR,NRADE1H,NRADE3H,NRADELG,NRADPLA,NRPROMA
  WRITE(UNIT=KULOUT,FMT='('' NLOOPLWO= '',I5 &
   & ,'' NPROMALW= '',I5 &
   & ,'' NLASTLW = '',I5 &
   & )')&
   & NLOOPLWO,NPROMALW,NLASTLW
  WRITE(UNIT=KULOUT,FMT='('' LRRTM = '',L5 &
   & ,'' LSRTM = '',L5 &
   & ,'' NMODE = '',I1 &
   & ,'' NOZOCL= '',I1 &
   & ,'' NAER  = '',I1 &
   & ,'' NHINCSOL='',I2 &
   & )')&
   & LRRTM,LSRTM,NMODE,NOZOCL,NAER,NHINCSOL
  IF (.NOT.LHGHG .AND. .NOT.LECO2VAR) WRITE(UNIT=KULOUT,FMT='('' RCCO2= '',E10.3 &
    &,'' RCCH4= '',E10.3,'' RCN2O= '',E10.3,'' RCCFC11= '',E10.3,'' RCFC12= '',E10.3 &
    &,'' RCCFC22= '',E10.3,'' RCCCL4= '',E10.3)')&
    & RCCO2,RCCH4,RCN2O,RCCFC11,RCCFC12,RCCFC22,RCCCL4
  WRITE(UNIT=KULOUT,FMT='('' NINHOM = '',I1 &
   & ,'' NLAYINH='',I1   &
   & ,'' RLWINHF='',F4.2 &
   & ,'' RSWINHF='',F4.2 &
   & )')&
   & NINHOM,NLAYINH,RLWINHF,RSWINHF  
  IF (NPERTAER /= 0 .OR. NPERTOZ /= 0) THEN
    WRITE(UNIT=KULOUT,FMT='('' NPERTAER= '',I2 &
   & ,'' LNOTROAER='',L5 &
   & ,'' NPERTOZ = '',I1 &
   & ,'' RPERTOZ = '',F5.0 &
   & )')&
   & NPERTAER,LNOTROAER,NPERTOZ,RPERTOZ
  ENDIF
  WRITE(UNIT=KULOUT,FMT='('' NRADINT = '',I2)')NRADINT
  WRITE(UNIT=KULOUT,FMT='('' NRADRES = '',I4)')NRADRES
  WRITE(UNIT=KULOUT,FMT='('' YRRI%LSLONDEM = '',L5)')YRRI%LSLONDEM
  WRITE(UNIT=KULOUT,FMT='('' YRRO%LSLONDEM = '',L5)')YRRO%LSLONDEM
  IF( NRADINT > 0 )THEN
    IDIR=LEN_TRIM(CRTABLEDIR)
    IFIL=LEN_TRIM(CRTABLEFIL)
    WRITE(UNIT=KULOUT,FMT='('' CRTABLEDIR = '',A,'' CRTABLEFIL = '',A)')&
     & CRTABLEDIR(1:IDIR),CRTABLEFIL(1:IFIL)  
  ENDIF
  WRITE(UNIT=KULOUT,FMT='('' LEO3VAR = '',L5, '' LGHGCMIP5 = '',L5, '' NRCP = '',I2 )')&
  &  LEO3VAR, LGHGCMIP5,NRCP
  IF( LEO3VAR  )THEN
    WRITE(UNIT=KULOUT,FMT='('' CO3DATADIR = '',A)') TRIM(CO3DATADIR)
  ENDIF
  IF( LGHGCMIP5  )THEN
    WRITE(UNIT=KULOUT,FMT='('' GHGDATADIR = '',A)') TRIM(GHGDATADIR)
  ENDIF
  WRITE(UNIT=KULOUT,FMT='('' LCCNL = '',L5 &
   & ,'' LCCNO = '',L5 &
   & ,'' RCCNLND= '',F5.0 &
   & ,'' RCCNSEA= '',F5.0 &
   & ,'' LEMODAL= '',L2 &
   & ,'' LAERCLIM='',L2 &
   & ,'' LAERVISI='',L2 &
   &)')&
   & LCCNL,LCCNO,RCCNLND,RCCNSEA,LEMODAL,LAERCLIM,LAERVISI
  IF (NGHGRAD /= 0) THEN
    WRITE(UNIT=KULOUT,FMT='('' NGHGRAD= '',I3,'' LETRACGMS= '',L2 &
     &)')&
     & NGHGRAD,LETRACGMS
  ENDIF  
  WRITE(UNIT=KULOUT,FMT='('' HISTORY OF SO4 AEROSOLS, LESO4HIS '',L5)')LESO4HIS
  IF (LESO4HIS) THEN
      WRITE(UNIT=KULOUT,FMT='(''FILE CONTAINING  LIST OF DECADE-WISE DATA: '',A)')TRIM(CLISTSO4)
  ENDIF
  IF (LHVOLCA) THEN
    WRITE(UNIT=KULOUT,FMT='('' HISTORY OF VOLCANIC AEROSOLS= '',L5)')LHVOLCA
    WRITE(UNIT=KULOUT,FMT='('' NVOLCVERT = '',I2)') NVOLCVERT
    IF(NVOLCVERT==3.AND..NOT.LEPO3RA) THEN
      WRITE(UNIT=KULOUT,FMT='('' INCOMPATIBLE WITH LEPO3RA = '',L5)')LEPO3RA
      CALL ABOR1('SUECRAD: ABORT')
    ENDIF
    IF (LVOLCSPEC) THEN
      WRITE(UNIT=KULOUT,FMT='('' SPECIFIED VOLCANIC AEROSOL= '',L5)')LVOLCSPEC
      WRITE(UNIT=KULOUT,FMT='('' DAMPING FROM INITIAL VALUE= '',L5)')LVOLCDAMP
      WRITE(UNIT=KULOUT,FMT='('' RVOLCSPEC = '',3F8.4)') RVOLCSPEC
    ENDIF
    IF (LVOLCDATA) THEN
      WRITE(UNIT=KULOUT,FMT='('' LVOLCDATA= '',L5)')LVOLCDATA
      WRITE(UNIT=KULOUT,FMT='('' READ GISS DATA FROM CVOLCDATA: '',A)') TRIM(CVOLCDATA)
    ENDIF
  ENDIF
  WRITE(UNIT=KULOUT,FMT='('' LDIAGFORCING = '',L5)')LDIAGFORCING
  WRITE(UNIT=KULOUT,FMT='('' LONEWSW= '',L5 &
   & ,'' NRADIP = '',I1 &
   & ,'' NRADLP = '',I1 &
   & ,'' RRe2De = '',E9.3 &
   & ,'' LDIFFC = '',L5 &
   & )')&
   & LONEWSW,NRADIP,NRADLP,RRe2De,LDIFFC

  WRITE(UNIT=KULOUT,FMT='(&
   &  '' NLWICEOPT= '',I1 &
   & ,'' NLWLIQOPT= '',I1 &
   & ,'' NSWICEOPT= '',I1 &
   & ,'' NSWLIQOPT= '',I1 &
   & ,'' NSW      = '',I1 &
   & ,'' NSWB_MNH = '',I1 &
   & )')&
   & NLWICEOPT,NLWLIQOPT,NSWICEOPT,NSWLIQOPT,NSW,NSWB_MNH
  WRITE(UNIT=KULOUT,FMT='('' NMINICE= '',I1 &
   & ,'' NDECOLAT='',I3 &
   & )')&
   & NMINICE,NDECOLAT
  WRITE(UNIT=KULOUT,FMT='('' WARNING! CLOUD OVERLAP ASSUMPT. IS''&
   & ,'' NOVLP   = '',I2 &
   & )')&
   & NOVLP  
  IF (LUVPROC) THEN
    IDAYUV=NUVTIM/INT(RDAY)
    WRITE(UNIT=KULOUT,FMT='('' LUVPROC = '',L5 &
   & ,'' LUVTDEP= '',L5 &
   & ,'' NRADUV = '',I2 &
   & ,'' NUV = '',I2 &
   & ,'' NDAYUV = '',I5 &
   & ,'' RMUZUV = '',E9.3 &
   & )')&
   & LUVPROC,LUVTDEP,NRADUV,NUV,IDAYUV,RMUZUV
    WRITE(UNIT=KULOUT,FMT='('' RUVLAM = '',24F6.1)') (RUVLAM(JUV),JUV=1,NUV) 
    WRITE(UNIT=KULOUT,FMT='('' JUVLAM = '',24(3X,I1,2X))') (JUVLAM(JUV),JUV=1,NUV) 
  ENDIF
  WRITE(UNIT=KULOUT,FMT='('' NMCICA= '',I2 &
   & ,'' NREDGLW= '',I2 &
   & ,'' NREDGSW= '',I2 &
   & )')&
   & NMCICA,NREDGLW,NREDGSW
  WRITE(UNIT=KULOUT,FMT='('' LECSRAD= '',L5,'' NCSRADF= '',I1 &
   & )')&
   & LECSRAD,NCSRADF

  IF (ALLOCATED(RSUN)) &
   &  WRITE(UNIT=KULOUT,FMT='('' RSUN  FROM YOESW = '',6F10.5)')(RSUN(I),I=1,NSW)
  IF (ALLOCATED(RSUN2)) &
   &  WRITE(UNIT=KULOUT,FMT='('' RSUN2 FROM YOESW = '',6F10.5)')(RSUN2(I),I=1,NSW)

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUECRAD',1,ZHOOK_HANDLE)
END SUBROUTINE SUECRAD
