SUBROUTINE SUDIM


#include "tsmbkind.h"

USE PARDIM   , ONLY : JPFPPYX
USE YOMARG   , ONLY : NULIM    ,NARGS    ,NUTMAX   ,NUCMAX   ,&
            &NUDGL    ,NUDLON   ,NUFLEV   ,NUSMAX   ,NUSTTYP  ,&
            &USTRET
USE YOMDIM   , ONLY : NDGL     ,NDGLG    ,NDGNH    ,NDGSUR   ,&
            &NDGSA    ,NDGSAG   ,NDGEN    ,NDGENG   ,NDLON    ,&
            &NDSUR1   ,NDLSUR   ,NDLSM    ,NDGUN    ,NDGUX    ,&
            &NDLUN    ,NDLUX    ,NFLEV    ,NFLEVL   ,NFLEVLMX ,&
            &NFLEVG   ,NFTHER   ,NFPASS   ,NFAUX    ,NF3D     ,&
            &NFD2D    ,NFC2D    ,NPROMA   ,NFGPUA   ,NFTHERG  ,&
            &NFPASSG  ,NFLSUR   ,NFGPNH   ,NFLSUL   ,NFLSA    ,&
            &NFLEN    ,NFPP3M   ,NFLPFLPSUR,NFTC1    ,NFTC2    ,&
            &NGTC     ,NPPM     ,NG2D0    ,NG2D1    ,NG2D9    ,&
            &NG3D0    ,NG3D1    ,NG3D9    ,NG2C     ,NG2D5    ,&
            &NG3D5    ,NG3D1N   ,NG3L0    ,NG3L9    ,NGT0     ,&
            &NGT1     ,NFLILT0  ,NFLILT5  ,NPROMB   ,NPROMC   ,&
            &NPROMP   ,NPROME   ,NPROMM   ,NPROMV   ,&
            &NVARMAX  ,NMSMAX   ,&
            &NSMAX    ,NSEFRE   ,NSPECG   ,NSPEC2G  ,NS3D     ,&
            &NS2D     ,NSA      ,NSS      ,NSAUX    ,NSMIN    ,&
            &NSPOLEG  ,NPMAX    ,NCMAX    ,NTCMAX   ,NMTCMAX  ,&
            &NTCEFRE  ,NTCPEC2  ,NDGUNG   ,NDGUXG   ,NDLUNG   ,&
            &NDLUXG   ,NXMAX    ,NXPECG   ,NTMAX    ,NLEI1    ,&
            &NLEI2    ,NLEI3    ,NLEI4    ,NLEI6    ,NLEI7    ,&
            &NLED1    ,NLED2    ,NLED3    ,NLEITC1  ,NLEITC2  ,&
            &NLEITC4  ,NLEDTC2  ,NLEDTC3  ,NLEDTC4  ,NLED4    ,&
            &NLED5    ,NLTD1N   ,NFPPYX   ,NFPPYE   ,NRLEVX   ,&
            &NDIMDHU  ,NUMP     ,NPROMNH  ,LVOR     ,&
            &LGRAQ    ,LADER    ,LUVDER   ,LGPUA    ,LGPQ     ,&
            &LGPO3    ,LGPL     ,LGPI     ,LGPA     ,LSPT     ,&
            &LSPQ     ,LSPO3    ,LSPL     ,LSPI     ,LSPA     ,&
            &LOZSP    ,&
            &LGPQIN   ,LCLDPIN  ,NFPXLEV  ,NFPGT1   ,NFPAUXB  ,&
            &NFPSPA   ,NFPSPD   ,NFPSPB   ,NFPGT0B  ,NFPPHYB  ,&
            &NFPDYNB  ,NFPLEI   ,NFPLED   ,NUNDEFLD ,&
            &LOPTPROMA,NPROMVC
USE YOMDIMT  , ONLY : NPROMT
USE YOMDGC5  , ONLY : NG52C
USE YOMLUN   , ONLY : NULOUT   ,NULNAM   ,NULERR
USE YOMSLPHY , ONLY : LSLPHY
USE YOMCT0   , ONLY : NCONF    ,NSTOP    ,NOPGMR   ,NPRTRV   ,&
            &LSLAG    ,LTWOTL   ,LFPOS    ,LFPART2  ,LSPRT    ,&
            &LNHDYN   ,LCANARI  ,LGUESS   ,LOBS     ,LOBSC1   ,&
            &LOBSREF  ,LSIMOB   ,LELAM    ,LCUD     ,&
            &LMESSP   ,LRETC    ,LWRTC    ,LRUBC    ,LVSLWBC  ,&
            &LRETCFOU ,LWRTCFOU ,LRADVTORO,LRDAORG  ,LFULLIMP ,&
            &LVERCOR
USE YOMCT0B  , ONLY : LECMWF
USE YOMNMIA  , ONLY : NLEX     ,NVMOD    ,NTIDL    ,NFILTN   ,&
            &NOPTDIA  ,NXTIDE   ,LNMIRQ   ,LNMIDB   ,LEXTIDE  ,&
            &LTIDCEP  ,LRPIMP   ,LNPROJ   ,LCONMO   ,LCOIMP   ,&
            &LCOTYGR  ,LCOTYDB  ,LCOTYTD  ,LEULNMI
USE YOMDPHY  , ONLY : NGP      ,NGPP     ,NVPD     ,NGP5     ,&
            &NVOC     ,NVSO     ,NVEG     ,NVSC     ,NVSG     ,&
            &NVRS     ,NVWV     ,NVXP     ,NVXP2    ,NCOC     ,&
            &NCSS     ,NCSV     ,NCSN     ,NCWV     ,NCXP     ,&
            &NTILES   ,&
            &NTSL     ,NVSF     ,NVCLIP   ,NVCLIV   ,NVCLIN   ,&
            &NVCLIA   ,NVCLIG   ,NVCLIU   ,NVRADF   ,NVEXTR   ,&
            &NVXTR2   ,NVDIAG   ,NCRADF   ,NCEXTR   ,NVCLIX   ,&
            &NVCLIS   ,NTOZ1D   ,&
            &NTOZ2D   ,NTOZ3D   ,NTSSG    ,NTVG     ,&
            &NLOA     ,NLOE     ,NCHAC    ,NCHIN    ,NSIRA    ,&
            &NPH0     ,NPH5     ,NPH9     ,NPHS     ,NVTEND   ,&
            &NVCAN
USE YOMVAR   , ONLY : LJC      ,LAVCGL
USE YOMMCC   , ONLY : N923     ,LMCC01   ,LMCC02   ,LMCC03   ,&
           &LMCC04   ,LMCCEC   ,LMCCIEC  ,LMCC12   ,LMCC19   ,&
           &LN923    ,NOACOMM
USE YOMPHY   , ONLY : LMPHYS   ,LNEIGE   ,LGWDC    ,LNEBCO   ,&
            &LNEBN    ,LNEBT    ,LOZONE   ,LRAYFM   ,LRAYFM15 ,&
            &LSNV     ,LSOLV    ,LFGEL    ,LNEBR    ,LFGELS   ,LVGSN
USE YOMPHYDS , ONLY : JPVOC    ,JPVSO    ,JPVEG    ,JPVSC    ,&
            &JPVSG    ,JPVRS    ,JPVXP    ,JPCOC    ,JPCSV    ,&
            &JPCSN    ,JPCXP    ,JPCSS    ,JPVSF    ,JPVCLIP  ,&
            &JPVDIAG  ,JPVCLIU  ,JPCAN
USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY   ,LEPCLD   ,LEO3CH
USE YOMJG    , ONLY : LFGNMI
USE YOMINI   , ONLY : NEINI
USE PARFPOS  , ONLY : JPOSSCVA
USE YOMFPC   , ONLY : NFPPHY   ,NFPCFU   ,NFPXFU   ,NFP3P    ,&
            &NFP3H    ,NFP3TH   ,NFP3PV   ,NFP3S    ,NFPCLI
USE YOMFPG   , ONLY : NFPMAX
USE YOMAFPDS , ONLY : NAFPOS
USE YOMVRTL  , ONLY : L131TL
USE YOMVFP   , ONLY : LREFFP
USE YOMMP    , ONLY : MYSETV   ,NUMLL    ,NPSURF   ,NPSP
USE YOMNUD   , ONLY : NFNUDG   ,LNUDG    ,LNUDRM   ,LNUDSD   ,&
            &LNUDSM   ,LNUDST
USE YOMSIMPHL, ONLY : LSIMPH
USE YOMMVO   , ONLY :&
            &LGOMU    ,LGOMV    ,LGOMT    ,LGOMQ    ,&
            &LGOMO3   ,LGOMCLW  ,LGOMCIW  ,LGOMCC   ,&
            &LGSMU    ,LGSMV    ,LGSMT    ,LGSMQ    ,&
            &LGSMO3   ,LGSMCLW  ,LGSMCIW  ,LGSMCC
USE YOMRCOEF , ONLY : LRCOEF   ,NG3SR    ,NGMTR    ,&
            &NLATWR   ,NLATRD   ,&
            &NPCKFSR  ,NPCKFTHR , NEXPBSR ,NEXPBTHR
USE YOPHLC   , ONLY : LSPHLC
USE YOMGEM   , ONLY : NLOENG   ,NMENG    ,NSTTYP   ,NHTYP    ,&
            &REFLCAPE ,REFLKUO  ,&
            &RMUCEN   ,RLOCEN   ,RSTRET   ,RNLGINC

#ifdef DOC

!**** *SUDIM * - Setting up of the dimensioning of the model

!     Purpose.
!     --------
!           Initialization of YOMDIM, and some prints
!**   Interface.
!     ----------
!        *CALL* *SUDIM*

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------
!           Common YOMDIM
!           Common YOMDPHY
!           Common YOMARG

!     Method.
!     -------

!     Externals.
!     ----------
!        SUDIMO - DIMENSIONS OF OBS. RELATED ARRAYS
!        SUFPDIM- DIMENSIONS OF Full-POS RELATED ARRAYS

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        D. VASILJEVIC  : 90-06-19 DIMENSIONS FOR OBS. RELATED ARRAYS
!        Christian Blondin : 90-09-19 Dimensioning for O.I job.
!        D. VASILJEVIC  : 90-11-20 REORGANISTION REGARDING OBS./GUESS
!      Modified 91-02-28 by Michel Deque (Relaxation of deep soil values
!      Modified 91-03-15 by Michel Deque (Ozone parameterization)
!      Modified 91-04-01 by Michel Deque (pseudo-historical cloudiness)
!      Modified 91-05-21 by A.Lasserre-Bigorry (scalar variables)
!      Modified 91-07-02 by Philippe Courtier (u-v formulation)
!      Modified 91-07-02 by Philippe Courtier (cleaning)
!      Modified 91-07-02 by Philippe Courtier (Legendre transforms)
!      Modified 91-07-07 by Pascal Marquet (check NMI values)
!      Modified 91-10-01 by M. Deque (anisotropic orography variance)
!      Modified 91-05-11 YOMNMI --> (YOMNMIA and YOMNMIB)
!      Modified 91-11-06 by P. Courtier and M.Hamrud security JPARITY
!      Modified 91-11-20 by P. Moll (Trajectory array positioning)
!      Modified 92-02-16 by M. Deque (2d  and 3d fields for ozone,
!                                             2d fields for vegetation)
!      Modified 92-01-19 by D. Giard (NMI tests)
!      Modified 92-04-28 by Bill Heckley (Initialization of First-guess)
!      Modified 30/5/92 by A. Joly (Introduction of dyn.met. pp)
!      Modified 92-07-15 by D. Giard (NG3DTN suppressed)
!      Modified 93-04-13 by L. Labbe (Dim. for inverse Legendre transfor
!      Modified 93-03-19 by D. Giard : NTMAX,NTEFRE added
!       (NTMAX=truncation for tendencies on the transformed sphere)
!                                    : direct Legendre transf. modified
!      Modified 93-??-?? by L. Labbe :Dim. for GT0    (add orography)
!                                     Dim. for GT0BUF (add orography)
!                                     Dim. for YOMGC5 (trajectory orogra
!      Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by
!      Modified by R. El Khatib  :93-05-06 Set-up through command line
!      Modified by M. Hamrud     :93-07-05 Make use of above for ECMWF
!      Modified by C. Temperton  :93-11-01 Specification of NXMAX
!      Modified by R. Buizza     :93-12-01 Set up to run conf 601
!      Modified by C. Temperton  :94-01-13 Fix for T21 diabatic NMI
!      Modified by D. Giard      :94-02-08 corrections, set-up of NXTIDE
!      Modified by R. EL Khatib : 94-03-03 Full-POS implementation
!      Modified by M. Deque     : 94-09-05 Aerosols
!      K. YESSAD (APRIL 1994): Unified horizontal diffusion scheme.
!      Modified by C. Temperton  :94-05-18 Spectral RT option
!      Modified by M. Hamrud    : 94-04-09 Upper air gridpoint fields
!      Modified by R. EL Khatib : 94-03-03 More Full-POS implementation
!      Modified by C. Temperton  :94-05-18 Spectral RT option
!      Modified by M. Hamrud    : 94-04-09 Upper air gridpoint fields
!      Modified by J. N Thepaut : 94-07-14 number of surf fields for TL
!                                 incremental.
!      Modified by R. EL Khatib : 94-11-10 Non-hydrostatic dynamics
!      Modified by M. Tolstykh  : 94-08-31 CUD interpolation in
!                                 semi-Lag scheme
!      Modified by Ph. Dandin   : 94-11-17 FMR scheme with MF physics
!      Modified by C. Temperton : 95-02-06 Two-time-level scheme
!      Modified by G. Radnoti   : 95-01-23 NDGSUR for ALADIN full-pos
!                                 as well
!      Modified by M. Deque     : 95-04-26 ice coupler
!      Modified by K. Yessad    : 95-05-05 Add new variable NOSIHEG.
!      Modified by L. Isaksen   : 95-06-06 Reordering of spectral arrays
!      Modified by D. Giard     : 95-08-30 NXEFRE, NTEFRE suppressed
!      Modified by J. N Thepaut : 95-01-10 disabling of obs dimensioning
!                                 during Full-Pos.
!      Modified by C. Temperton : 95-10-13 Bugfix for two-time-level scheme.
!      Modified by K. YESSAD (AUGUST 1995):
!        - change value of NG3D9 for 2TL SL scheme.
!        - rewritting according to F90 norms.
!      Modified by R. EL Khatib : 95-11-16 Fullpos LFPART2 without command line
!      Modified by M. Deque     : 95-11-27 2nd call to APLPAR (NPROMB)
!      Modified by N. Wedi      : 95-12-10 FULL_POS in LECMWF mode
!      Modified L. Isaksen      : 96-02-20 Remove NFLSURL,NFLSURG
!                                          Introduce NFLEVLMX
!      Modified by A. Untch     : 96-03 grid-point prognostic ozone (EC)
!      Modified by C. Temperton : 96-10-23 Check semi-Lag is being used
!                                          on linear grid
!      Modified by F. Rabier    : 96-10 dimensioning for conf 801
!      Modified by K. YESSAD    : 96-04-03 NDGSUR=5 instead of 6 for CUD5.
!      Modified by R. EL Khatib : 96-05-13 NDLSUR/NDSUR1 for "under-linear" grid
!      Modified by T. Lagarde   : 96-06-01 2nd call to APLPAR (NPROMC)
!      Modified by M. Deque     : 96-07-01 Nudging (NVCLIU)
!      Modified by R. EL Khatib : 96-07-30 NFGPNH : number of gridpoint NH
!        fields moved from aladin to Arpege/Ifs
!      Modified by J.M. Piriou  : 97-02-28 initialization of NVCLIN in case of
!                                 LNEBN
!      Modified OCT 1996 by K. YESSAD: removal of variable uncentering.
!      Modified MAY 1997 by M. DEQUE : frozen FMR
!      Modified by M. Janiskova : 95-12-12 set physics dimensioning for
!                                 simpl.phys.par.
!      Modified SEPT 1996 by K. YESSAD:
!          - Spectral transforms for transmission coefficients.
!      Modified by G. Hello : 97-08 dimensioning for conf 801 MF.
!      Modified by J. Bidlot    : 97-06-12 implement wave fields
!      Modified by E.Andersson  : 97-11-17 Flexible GOM arrays.
!      Modified by E.Holm       : 98-01-08 Include spectral ozone switch
!                                          for data assimilation
!      Modified by C. Temperton : 98-01-19 2TL SL scheme for SWE.
!      Modified by C. Temperton : 98-03-04 Fix for TL/AD of SWE.
!      Modified by C. Madeira, A. Dziedzic : 97-07-23 ISBA Fields in FULL-POS
!      Modified by E. Bazile    : 97-11-18 Soil freezing (LFGEL)
!      Modified by M. Janiskova : 97-11-14 dimensioning NVCLIN for conf.131 MF
!      Modified by J.M. Piriou  : 97-12-22 dimensioning NVCLIN after NAMDIM read.
!      Modified by J.M. Piriou  : 97-12-23 dimensioning NVCLIN independent from LNOINI.
!      Modified by M. Deque     : 98-02-20 NVCLIN when LNEBR AND LNEBCO
!      Modified by M. Janiskova : 98-11-18 dimensioning for MF conf.131,401,501
!                               : 99-02-21 specified variables for rad.coef.
!      Modified by V. Lorant    : 98-08-05 NVCLIN whith mixing length
!                                 NVCLIS variables stored as 1d fields (NTOZ1D)
!      Modified by T. Bergot  : 98-08 dimensioning for conf 601 MF.
!      Modified by K. YESSAD    : 98-08-07 : rewrite the computation of NG3D9 and
!        NG2D9 in a more readable way for 3D and 2D models, make this part of
!        code consistent with the number of t-dt variables read/written in
!        SC2RDT9/SC2WRT9 (and probably correct some bugs).
!      Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!        - removal of LRPOLE in YOMCT0.
!        - removal of code under LRPOLE.
!      Modified by R. El Khatib : 98-08-31 Adiabatic pp.
!      Modified by Z. Bencetic Klaic: 98-10-20 switch for ozone coefficients (LOZSP);
!      Modified by R. El Khatib : 98-11-03 IPROM2 in namelist replaces NPROMA if fullpos LFPART2
!      Modified by J. Teixeira  : 99-03-26 Surface tiling
!      Modified by C. Temperton : 99-08-31 Fix for TL/AD of SL (3D model)
!      Modified by E. Bazile    : 99-01-04 Surface soil freezing (NVRS=4)
!      Modified by M. Charron   : 99-02-01 non-hydrostatic NPROMT
!      Modified 99-02-17 by K. YESSAD: options LRETCFOU, LWRTCFOU.
!      Modified by K. YESSAD : 98-12-04 New option 'lradvtoro'.
!      Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!      Modified 99-06-04 by K. YESSAD: correct default for (NSMIN,NSMAX,NDGL)
!        in configurations 911 and 912. 
!        - if command line, correct bugs (false and fancy previous code).
!        - if not command line, allow options letting SUDIM to compute
!          some adequate default values for NSMAX, NDGL.
!      Modified by C. Fischer   : 99-06-30 nvarmax for cost-functions
!      Modified NOV 1999 by K. YESSAD:
!       - in 'lacudw', compute PDLAT and ILA as in 'lascaw' =>
!         'nrlatx', 'nindlat' and 'rdllat' become useless.
!      R. El Khatib : 00-01-28 Fix to enable in-line fullpos + any initialisation witout integration.
!      Modified by K. YESSAD : 00-08-21 relaxation of thin layer hypothesis.
!    R. El Khatib : 00-0-31 NAFPOS initialization moved from SUAFPDS.
!      Modified by D. Giard     : 00-09-12 cleaning old 923
!      Modified by D. Giard     : 00-09-25 bugfix for 923-DM (NFAUX)
!      Modified by D. Giard     : 00-10-25 Snow & Vegetation (NVCLIV=10,LVGSN)
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

INTEGER_M,SAVE :: IPROM2

#include "namdim.h"
#include "namdphy.h"
#include "nammcc.h"
#include "namgem.h"

INTEGER_M :: IKNTMP(0:500),IKMTMP(0:500)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IAL1, IAL2, IDERI, IDGSUR, IDGSURFPOS, IDGSUROBS,&
             &IDGSURSL, IDLSUR, IFD2DD, IFD2DU, IFPP2T3,&
             &IG3D9, IGRAQ, IKN, ILEI2, ILEVPP, INVTL, &
             &IPRUSED, IREST, IUNDGL, IUVDER, IVOR, IWIND, JJ, &
             &JM, JN, JROCB

!     LOCAL LOGICAL SCALARS
LOGICAL :: LL2D, LLAEQB, LLCON, LLGRID, LLGRW, LLNMI, LLSHW, LLVEQ

!     LOCAL REAL SCALARS
REAL_B :: ZDGL,ZDLON,ZEPS,ZNCS,ZSEUIL

!     ------------------------------------------------------------------
!*       0. DEFINE SOME THRESHOLDS.
!        --------------------------

ZSEUIL=1.E-13_JPRB
ZEPS=1.E-12_JPRB

!     ------------------------------------------------------------------
!*       1. SET DEFAULT VALUES AND MODIFY THEM.
!           -----------------------------------

!*       1.1 SET DEFAULT VALUES.

!        1.1.1 Set implicit default values

NDGL  =32
NDLON =64
NFLEVG=19
NSMAX =21
NCMAX = 1
NTMAX = 1
NTCMAX= MIN(6,NSMAX)

!     NMTCMAX not yet defined, put provisionaly value NTCMAX
NMTCMAX=NTCMAX

NPROMA=67
NPROMB=0
NPROMC=0
NDGUN = 1
NDGUX = NDGL
NDLUN = 1
NDLUX = NDLON

!     IWIND=0 allows to suppress the wind from the model working arrays
IWIND =1

NRLEVX=100000
NFPASS=0
NFAUX =0
NFPP3M=3
!      the following NFPPYX is not adjustable, for this see NFPPYE, so
!      dont change it, thanks (no big arrays are dimensioned with NFPPYX
NFPPYX=JPFPPYX
NFPPYE = 0
NPPM=4

NFC2D=1

NMSMAX = NSMAX
NSMIN = 21
NXMAX = 1
NPMAX = NSMAX

NPH0=1
NPH5=1
NPH9=1
NPHS=1
NVOC=0
NVSO=3
NVEG=0
NVSC=0
IF(.NOT.LECMWF)THEN
  NVSG=1
ELSE
  NVSG=4
ENDIF
NVRS=3
NVWV=0
NVXP=0
NVXP2=0
NVCAN=0

NCOC=0
NCSS=1
NCSV=1
NCSN=0
NCWV=0
NCXP=0
NTILES=0
NTSL=0
NTVG=0
NLOA=0
NLOE=0
NCHAC=0
NCHIN=0
NSIRA=2
NVSF=7
NVCLIP=0
NVCLIV=8
NVCLIN=3
NVCLIA=0
NVCLIG=0
NVCLIU=0
IF(LNUDG) THEN
  IF(LNUDST)NVCLIU=NVCLIU+1
  IF(LNUDSM)NVCLIU=NVCLIU+1
  IF(LNUDRM)NVCLIU=NVCLIU+1
  IF(LNUDSD)NVCLIU=NVCLIU+1
  NVCLIU=NVCLIU*NFNUDG
ENDIF
NVCLIX=0
NVRADF=0
NVEXTR=0
NVXTR2=0
NVDIAG=0
NCEXTR=0
NCRADF=0
NTSSG=0
NVCLIS=0
NTOZ1D=0
NTOZ2D=0
NTOZ3D=0
NVTEND=0

LSPT = .TRUE.
LSPQ = .TRUE.
LSPO3= .FALSE.
LSPL = .FALSE.
LSPI = .FALSE.
LSPA = .FALSE.
LOZSP= .FALSE.
LGPQ = .FALSE.
LGPO3= .FALSE.
LGPL = .FALSE.
LGPI = .FALSE.
LGPA = .FALSE.

LGPQIN = .FALSE.
LCLDPIN= .FALSE.

!   Flexible GOM-variables. Conventional data. Defaults.
LGOMU=.TRUE.
LGOMV=.TRUE.
LGOMT=.TRUE.
LGOMQ=.TRUE.
LGOMO3=.FALSE.
LGOMCLW=.FALSE.
LGOMCIW=.FALSE.
LGOMCC=.FALSE.

!   Flexible GOM-variables. TOVS/SATEM data. Defaults.
LGSMU=.FALSE.
LGSMV=.FALSE.
LGSMT=.TRUE.
LGSMQ=.TRUE.
LGSMO3=.FALSE.
LGSMCLW=.FALSE.
LGSMCIW=.FALSE.
LGSMCC=.FALSE.

LLCON= LCONMO .OR. LCOIMP .OR. LCOTYGR .OR. LCOTYDB .OR. LCOTYTD
LLNMI= LNMIRQ .OR. LNPROJ .OR. LLCON .OR.&
      &( (NCONF == 151.OR. NCONF == 101.OR.NCONF == 131) .AND.&
        &(LJC .OR. LGUESS .OR. LFGNMI) )
LLSHW=NCONF == 201.OR.NCONF == 121.OR.NCONF == 321.OR.&
 &NCONF == 421.OR.NCONF == 521.OR.NCONF == 621.OR.&
 &NCONF == 821
LLVEQ=NCONF == 202.OR.NCONF == 122.OR.NCONF == 322.OR.&
 &NCONF == 422.OR.NCONF == 522.OR.NCONF == 622
LLGRW=NCONF == 203.OR.NCONF == 123.OR.NCONF == 323.OR.&
 &NCONF == 423.OR.NCONF == 523.OR.NCONF == 623
LL2D=LLSHW.OR.LLVEQ.OR.LLGRW

! Set default for index to be used for unused/undefined fields
NUNDEFLD=-99999999

!        1.1.2 Modify default values according to LECMWF

IF (LECMWF) THEN
  NVCLIV=0
  NVSO=3
  NVRS=2
  NPROMA=2047
  IF(NARGS > 0.OR.LFPART2) THEN
    IF (LFPART2) THEN
      NSMAX=NFPMAX(1)
      NPMAX=NFPMAX(1)
    ELSE
      NSMAX=NUSMAX
      NPMAX=NUSMAX
    ENDIF
  ENDIF
  IF(ANY(SPREAD(NCONF,1,3) == (/1,601,801/))) THEN
    LSPQ = .FALSE.
    LSPO3= .FALSE.
    LSPL = .FALSE.
    LSPI = .FALSE.
    LSPA = .FALSE.
    LOZSP= .FALSE.
    LGPQ = .TRUE.
    LGPO3= .FALSE.
    LGPL = .TRUE.
    LGPI = .TRUE.
    LGPA = .TRUE.
    LGPQIN = .TRUE.
    LCLDPIN= .TRUE.
    NCSV=2
    NCSS=4
    NTILES=8
    NVCLIN=3
    NVSF=15
    NVRADF=5
    NCRADF=NFLEVG+1
    INVTL=5
    NVDIAG=52+INVTL*NTILES
  ELSEIF (NCONF == 501.OR.NCONF == 401) THEN
    NCSV=2
    NCSS=4
    NTILES=8
    NVCLIN=3
    NVSF=15
    NVRADF=5
    NCRADF=NFLEV+1
    INVTL=5
    NVDIAG=52+INVTL*NTILES
  ELSEIF (ANY(SPREAD(NCONF,1,3) == (/101,131,151/))) THEN
    NCSV=2
    NCSS=4
    NTILES=8
    NVCLIN=3
    NVSF=15
    IF(NCONF == 131.AND.L131TL) THEN
      NVRADF=5
      NCRADF=NFLEVG+1
      INVTL=5
      NVDIAG=52+INVTL*NTILES
    ENDIF
  ELSEIF (NCONF == 926) THEN
    NVSF=8
  ELSEIF ((NCONF == 911).OR.(NCONF == 912)) THEN
    NFLEVG = 1
    NUFLEV = 1
  ENDIF
  IF (NCONF == 1.AND.LEO3CH) THEN
    NTOZ3D=0
    NTOZ2D=1
    NTOZ1D=0
    NVCLIS=7
  ENDIF
  NVWV=1
  NCWV=3
  IF (.NOT.LFPART2) THEN
    IF (LFPOS.AND.NFPCLI == 2) THEN
      NVCLIX=7
    ENDIF
  ENDIF
ELSE
  IF (NARGS /= 0.OR.LFPART2) THEN
    NDGL=NUDGL
    NDLON=NUDLON
    NFLEVG = NUFLEV
    NSMAX = NUSMAX
    NTMAX = NUTMAX
    NCMAX = NUCMAX
    NPMAX = NUSMAX
    IF (ANY(SPREAD(NCONF,1,4) == (/1,601,801,940/))) THEN
      IF (ABS(USTRET-_ONE_) <= ZEPS) THEN
        NCMAX = NUSMAX
        NUCMAX = NUSMAX
        NTMAX = NUSMAX
        NUTMAX = NUSMAX
      ENDIF
    ELSEIF ((NCONF == 701).OR.(NCONF == 926)) THEN
      NCMAX = NUSMAX
      NUCMAX = NUSMAX
    ELSEIF ((NCONF == 911).OR.(NCONF == 912)) THEN
!     * compute RSTRET:
      IF (NCONF == 911) THEN
        RSTRET=USTRET
      ENDIF
!     * compute NSMIN:
      NSMIN = NUSMAX
!     * compute NSMAX:
      IF (NCONF == 911) THEN
!       * Call SUNCMAX to compute NUCMAX (NUCMAX is unknown in this case!!).
        CALL SUNCMAX(NSMIN,USTRET,ZSEUIL,NUCMAX)
        NSMAX=NUCMAX
      ELSEIF ((NCONF == 912).AND.(USTRET == _ONE_)) THEN
!       * No dilatation matrix has been made in this case, and NSMAX=NSMIN.
        NSMAX=NSMIN
      ELSEIF ((NCONF == 912).AND.(USTRET > _ONE_)) THEN
!       * A dilatation matrix file has been previously made, which provides
!         NUCMAX.
        NSMAX=NUCMAX
      ENDIF
!     * compute NDGL; for a given couple (NSMIN,NSMAX), the same value of
!       NDGL is used for dilatation matrices and rotation matrices.
!       Save NDGL in IUNDGL.
      IF (USTRET > _ONE_) THEN
        ZNCS=3._JPRB
      ELSE
        ZNCS=1._JPRB
      ENDIF
      ZDLON=3._JPRB*REAL(NSMAX,JPRB)+ZNCS
      ZDGL=_HALF_*ZDLON
      NDGL=NINT(ZDGL)
      NDGL=NDGL+MOD(NDGL,2)
      IUNDGL=NDGL
!     * compute NFLEVG and NUFLEV.
      NFLEVG = 1
      NUFLEV = 1
    ELSEIF(ANY(SPREAD(NCONF,1,3) == (/951,952,953/))) THEN
      NCMAX = NUSMAX
      NUCMAX = NUSMAX
    ENDIF
    IF (LELAM) THEN
      NMSMAX=NUSTTYP
      NVARMAX=NMSMAX
      NDLUN=NULIM(3)
      NDLUX=NULIM(4)
      NDGUN=NULIM(5)
      NDGUX=NULIM(6)
    ENDIF
  ENDIF
  IF(ANY(SPREAD(NCONF,1,8) == (/1,2,131,401,501,601,801,940/))) THEN
    NVCLIN=3
    NVSF=8
    IF (NEINI == 1.OR.NEINI == 3.OR.NEINI == 4) THEN
      IF (NSMAX > 21) THEN
        NXMAX=30
      ELSE
        NXMAX=18
      ENDIF
    ENDIF
  ELSEIF (NCONF == 101.OR.NCONF == 131) THEN
    IF (NEINI == 3.OR.NEINI == 4) THEN
      IF (NSMAX > 21) THEN
        NXMAX=30
      ELSE
        NXMAX=18
      ENDIF
    ENDIF
  ELSEIF (NCONF == 701) THEN
    NVCLIN=0
    NVSF=8
    NXMAX=1
    NVXP2=4
    NVCAN=8
    IF (LSOLV) THEN
      NVXP2=NVXP2+3
      NVCAN=NVCAN+5
    ENDIF
  ELSEIF (NCONF == 926) THEN
    NVSF=8
    NXMAX=1
  ELSEIF (NCONF == 911.OR.NCONF == 912) THEN
    NFLEVG = 1
    NXMAX=1
  ELSEIF(ANY(SPREAD(NCONF,1,3) == (/951,952,953/))) THEN
    NXMAX=1
  ENDIF
  IF (.NOT.LFPART2) THEN
    IF (LFPOS) THEN
      IF (NFPCLI == 2) THEN
        NVCLIX=6
      ELSEIF (NFPCLI == 3) THEN
        NVCLIX=8
      ENDIF
    ELSEIF (LCANARI) THEN
      NVCLIX=6
    ENDIF
  ENDIF
  IF (LSOLV.AND.NCONF /= 923) THEN
    NVCLIV=8
    NVRS=3
    IF (LSNV) THEN
      NVSF=10
      NVSG=3
    ENDIF
    IF (LVGSN) NVCLIV=10
  ENDIF
ENDIF


IF (.NOT. LELAM) THEN
  NMSMAX =NSMAX
  NVARMAX=NSMAX
ENDIF

!*       1.2 READ NAMELISTS THEN OVERWRITE WITH COMMAND LINE ARGUMENT

CALL POSNAM(NULNAM,'NAMDIM')
READ(NULNAM,NAMDIM)

IF (.NOT.LFPART2) THEN
  IPROM2=NPROMA
ELSE
  NPROMA=IPROM2
ENDIF

! Determine whether NPROMA is negative and set LOPTPROMA

LOPTPROMA=NPROMA > 0
NPROMA=IABS(NPROMA)

!-----------------------------------------------------------------------
!     CHOIX DE LA VALEUR DE NVCLIN, DIMENSION DU TABLEAU DE VALEURS
!     PSEUDO-HISTORIQUES VCLIN (PNEBH DANS APLPAR):

!     SI LNEBCO ET LNEBT VRAIS, NVCLIN DOIT VALOIR 3.
!     SI LNEBCO ET LNEBR VRAIS, NVCLIN DOIT VALOIR NFLEVG+5.
!     SI LNEBN EST VRAI, NVCLIN DOIT VALOIR (NFLEVG+1).
!     SINON NVCLIN PEUT VALOIR 0.
!-----------------------------------------------------------------------

IF (.NOT.LECMWF .AND. ((NCONF == 1).OR.(NCONF == 801)&
    &.OR.(NCONF == 601).OR.(NCONF == 131)).AND.LMPHYS) THEN
  IF(LNEBN) THEN
    NVCLIN=NFLEVG+1
  ELSEIF(LNEBCO.AND.LNEBT) THEN
    NVCLIN=3
  ELSEIF(LNEBCO.AND.LNEBR) THEN
    NVCLIN=NFLEVG+5
  ENDIF
ENDIF

!     READ NAMELISTS.

IF ((NCONF == 911) .AND. (NARGS == 0)) THEN
! * one needs RSTRET to compute a correct default value for (NSMAX,NDGL)
!   once known NSMIN, if command line is not activated (default=1).
  RSTRET=1._JPRB
  CALL POSNAM(NULNAM,'NAMGEM')
  READ(NULNAM,NAMGEM)
ENDIF

CALL POSNAM(NULNAM,'NAMDPHY')
READ(NULNAM,NAMDPHY)
CALL POSNAM(NULNAM,'NAMMCC')
READ(NULNAM,NAMMCC)

IF ((NARGS /= 0.OR.LFPART2).AND..NOT.((NCONF == 911).OR.(NCONF == 912))) THEN
  IF (NSMAX /= NUSMAX) THEN
    NSMAX=NUSMAX
    WRITE(NULOUT,*) 'NSMAX   OVERWRITTEN BY COMMAND LINE'
  ENDIF
  IF (NDGL /= NUDGL) THEN
    NDGL=NUDGL
    WRITE(NULOUT,*) 'NDGL   OVERWRITTEN BY COMMAND LINE'
  ENDIF
  IF (NDLON /= NUDLON) THEN
    NDLON=NUDLON
    WRITE(NULOUT,*) 'NDLON   OVERWRITTEN BY COMMAND LINE'
  ENDIF
  IF (NFLEVG /= NUFLEV) THEN
    NFLEVG=NUFLEV
    WRITE(NULOUT,*) 'NFLEVG   OVERWRITTEN BY COMMAND LINE'
  ENDIF
  IF (NCMAX /= NUCMAX) THEN
    NCMAX=NUCMAX
    WRITE(NULOUT,*) 'NCMAX   OVERWRITTEN BY COMMAND LINE'
  ENDIF
  IF (NTMAX /= NUTMAX) THEN
    NTMAX=NUTMAX
    WRITE(NULOUT,*) 'NTMAX   OVERWRITTEN BY COMMAND LINE'
  ENDIF

!        ALADIN SETTINGS
  IF (LELAM) THEN
    IF (NMSMAX /= NUSTTYP) THEN
      NMSMAX=NUSTTYP
      WRITE(NULOUT,*) 'NMSMAX   OVERWRITTEN BY COMMAND LINE'
    ENDIF
    IF (NDLUN /= NULIM(3)) THEN
      NDLUN=NULIM(3)
      WRITE(NULOUT,*) 'NDLUN   OVERWRITTEN BY COMMAND LINE'
    ENDIF
    IF (NDLUX /= NULIM(4)) THEN
      NDLUX=NULIM(4)
      WRITE(NULOUT,*) 'NDLUX   OVERWRITTEN BY COMMAND LINE'
    ENDIF
    IF (NDGUN /= NULIM(5)) THEN
      NDGUN=NULIM(5)
      WRITE(NULOUT,*) 'NDGUN   OVERWRITTEN BY COMMAND LINE'
    ENDIF
    IF (NDGUX /= NULIM(6)) THEN
      NDGUX=NULIM(6)
      WRITE(NULOUT,*) 'NDGUX   OVERWRITTEN BY COMMAND LINE'
    ENDIF
  ENDIF
ELSEIF ((NARGS /= 0).AND.(NCONF == 911)) THEN
  IF (RSTRET /= USTRET) THEN
    RSTRET=USTRET
    WRITE(NULOUT,*) 'RSTRET   OVERWRITTEN BY COMMAND LINE'
  ENDIF
  IF (NSMIN /= NUSMAX) THEN
    NSMIN=NUSMAX
    WRITE(NULOUT,*) 'NSMIN   OVERWRITTEN BY COMMAND LINE'
  ENDIF
  IF (NSMAX /= NUCMAX) THEN
    NSMAX=NUCMAX
    WRITE(NULOUT,*) 'NSMAX   OVERWRITTEN BY COMMAND LINE'
  ENDIF
  IF (NDGL /= IUNDGL) THEN
    NDGL=IUNDGL
    WRITE(NULOUT,*) 'NDGL   OVERWRITTEN BY COMMAND LINE'
  ENDIF
ELSEIF ((NARGS /= 0).AND.(NCONF == 912)) THEN
  IF (NSMIN /= NUSMAX) THEN
    NSMIN=NUSMAX
    WRITE(NULOUT,*) 'NSMIN   OVERWRITTEN BY COMMAND LINE'
  ENDIF
  IF (NSMAX /= NUCMAX) THEN
    NSMAX=NUCMAX
    WRITE(NULOUT,*) 'NSMAX   OVERWRITTEN BY COMMAND LINE'
  ENDIF
  IF (NDGL /= IUNDGL) THEN
    NDGL=IUNDGL
    WRITE(NULOUT,*) 'NDGL   OVERWRITTEN BY COMMAND LINE'
  ENDIF
ENDIF
!     KEEP TRACK OF THE NAMELIST WILL "NPROMA=NPROMB" BEFORE ADAPTING NPROMA
LLAEQB=(NPROMA == NPROMB)

!*       1.3 ADAPT DIMENSIONS TO THE CONFIGURATION.

IF ((NARGS == 0) .AND. (NCONF == 911)) THEN
! * For configuration 911, if the command line is not activated,
!   RSTRET and NSMIN are compulsory (if not specified the above
!   defined default value is taken).
!   For NSMAX and NDGL:
!   - if a negative value is specified in the namelist for NSMAX, but not
!     for NDGL, the code recomputes a "good" value of NSMAX but does not
!     modify NDGL.
!   - if a negative value is specified in the namelist for NDGL, but not
!     for NSMAX, the code recomputes a "good" value of NDGL according to 
!     NSMAX, but does not modify NSMAX.
!   - if a negative value is specified in the namelist for NSMAX and
!     NDGL, the code recomputes a "good" value of NSMAX, then a value of
!     NDGL consistent with NSMAX.
!   - in the other cases, the (positive) default value (computed above)
!     or the (>=0) namelist value (if present) is taken into account,
!     even if the value of NDGL is not consistent with the value of NSMAX;
!     if NSMAX < NSMIN, then abort.
  IF ((NSMAX >= 0) .AND. (NSMIN > NSMAX)) THEN
    WRITE(NULOUT,*) ' SUDIM: NSMIN HAS TO BE < OR = NSMAX'
    CALL ABOR1(' SUDIM: ABOR1 CALLED')
  ENDIF
  IF (NSMAX < 0) THEN 
    CALL SUNCMAX(NSMIN,RSTRET,ZSEUIL,NSMAX)
  ENDIF 
  IF (NDGL < 0) THEN
    IF (RSTRET > _ONE_) THEN
      ZNCS=3._JPRB
    ELSE
      ZNCS=1._JPRB
    ENDIF
    ZDLON=3._JPRB*REAL(NSMAX,JPRB)+ZNCS
    ZDGL=_HALF_*ZDLON
    NDGL=NINT(ZDGL)
    NDGL=NDGL+MOD(NDGL,2)
  ENDIF
ENDIF

IF ((NARGS == 0) .AND. (NCONF == 912)) THEN
! * For configuration 912, if the command line is not activated:
!   - if NSMIN <= NSMAX nothing else to do.
!     if NSMIN > NSMAX, then abort.
!   - no negative value specified in namelist for NDGL:
!     nothing else to do.
!   - a negative value is given in namelist for NDGL.
!     NDGL is recomputed consistently with NSMIN and NSMAX.
  IF (NSMIN > NSMAX) THEN
    WRITE(NULOUT,*) ' SUDIM: NSMIN HAS TO BE < OR = NSMAX'
    CALL ABOR1(' SUDIM: ABOR1 CALLED')
  ENDIF
  IF (NDGL < 0) THEN
    IF (NSMIN < NSMAX) THEN
      ZNCS=3._JPRB
    ELSE
      ZNCS=1._JPRB
    ENDIF
    ZDLON=3._JPRB*REAL(NSMAX,JPRB)+ZNCS
    ZDGL=_HALF_*ZDLON
    NDGL=NINT(ZDGL)
    NDGL=NDGL+MOD(NDGL,2)
  ENDIF
ENDIF

WRITE(UNIT=NULOUT,FMT='('' SUDIM PRINTOUTS'',//)')
IF(ANY(SPREAD(NCONF,1,18) == (/1,101,131,151,301,351,401,&
 &501,601,701,801,901,902,903,940,951,952,953/))) THEN
  IFD2DD=1
  IF(LRUBC) THEN
    IFD2DU=1
  ELSE
    IFD2DU=0
  ENDIF
  NFC2D =1
  LVOR=.TRUE.
  IF(LLNMI) THEN
    IF (LRPIMP) THEN
      NXMAX = NLEX+5
    ELSE
      NXMAX=NSMAX
      NLEX=NXMAX
    ENDIF
  ENDIF
  IF(LSLAG.AND..NOT.LNHDYN.AND..NOT.(LNMIRQ.AND.LEULNMI)) THEN
    IF (LRADVTORO) THEN
      LUVDER=.TRUE.
    ELSE
      LUVDER=.FALSE.
    ENDIF
  ELSE
    LUVDER=.TRUE.
    IF (.NOT.LSLAG) NRLEVX=1
  ENDIF
  IF(NCRADF /= 0) THEN
    NCRADF=NFLEVG+1
  ENDIF
  IF(NCONF == 701)THEN
    LADER=.FALSE.
  ELSE
    LADER=.TRUE.
  ENDIF
  IF ((NCONF == 151.OR.(NCONF == 131.AND.NSTOP == 0)).AND..NOT.LLNMI) THEN
    NPH0=1
    NPH9=0
  ELSEIF ((NCONF == 151.OR.(NCONF == 131.AND.NSTOP == 0)).AND.LLNMI) THEN
    NPH0=1
    NPH9=1
  ELSEIF (NCONF == 701) THEN
    NPH0=1
    NPH9=0
    IF (LSOLV) THEN
      NVXP2=7
    ELSE
      NVXP2=4
    ENDIF
  ELSE
    NPH0=1
    NPH9=1
  ENDIF
  IF (NCONF >= 100.AND.NCONF < 900.AND.NCONF /= 701) THEN
    NPH5=1
  ELSE
    NPH5=0
  ENDIF
  NPHS=1
ELSEIF(ANY(SPREAD(NCONF,1,21) ==&
   &(/121,122,123,201,202,203,321,322,323,421,422,423,&
     &521,522,523,621,622,623,821,921,922/))) THEN
  IF(ANY(SPREAD(NCONF,1,19) ==&
   &(/121,122,123,201,202,203,321,322,323,421,422,423,&
   &521,522,523,621,622,623,821/))) THEN
    NVSF=0
    NVCLIP=0
    NVCLIN=0
    NVCLIA=0
    NVCLIG=0
    NVOC=0
    NCOC=0
    NVSO=0
    NCSS=0
    NTILES=0
    NVEG=0
    NCSV=0
    NVSC=0
    NCSN=0
    NVSG=0
    NVRS=0
    NVWV=0
    NCWV=0
    NVXP=0
    NCXP=0
    NVXP2=0
  ENDIF
  NPH0=0
  NPH5=0
  NPH9=0
  NPHS=0
  NFPP3M=0
  NFLEVG=1
  NRLEVX=1
  LSPT = .FALSE.
  LSPQ = .FALSE.
  LSPO3= .FALSE.
  LSPL = .FALSE.
  LSPI = .FALSE.
  LSPA = .FALSE.
  LOZSP=.FALSE.
  LGPQ = .FALSE.
  LGPO3= .FALSE.
  LGPL = .FALSE.
  LGPI = .FALSE.
  LGPA = .FALSE.
  NFPASS=0
  IFD2DD=1
  IFD2DU=0
  NFC2D = 1
  NVPD=0
  LVOR=.TRUE.
  LADER=.TRUE.
  LUVDER=.TRUE.
ELSEIF(ANY(SPREAD(NCONF,1,3) == (/900,911,912/))) THEN
  NPH0=0
  NPH5=0
  NPH9=0
  NPHS=0
  NFLEVG=1
  NRLEVX=1
  NDLON =1
  NCMAX=NSMAX
  NTMAX=NSMAX
  LSPT = .FALSE.
  LSPQ = .FALSE.
  LSPO3= .FALSE.
  LSPL = .FALSE.
  LSPI = .FALSE.
  LSPA = .FALSE.
  LOZSP= .FALSE.
  LGPQ = .FALSE.
  LGPO3= .FALSE.
  LGPL = .FALSE.
  LGPI = .FALSE.
  LGPA = .FALSE.
  NFPASS=0
  IFD2DD=0
  IFD2DU=0
  NFC2D =0
  IWIND =0
  NFPP3M=0
  NVSO=0
  NVSG=0
  NVRS=0
  NVPD=0
  NCSV=0
  NSIRA=0
  NVSF=0
  NVCLIP=0
  NVCLIV=0
  NVCLIS=0
  NTSSG=0
  NVDIAG=0
  NTOZ1D=0
  NTOZ2D=0
  NTOZ3D=0
  NVCLIN=0
  LVOR=.FALSE.
  LADER=.FALSE.
  LUVDER=.FALSE.
ELSEIF (ANY(SPREAD(NCONF,1,2) == (/923,931/))) THEN
  NPH0=0
  NPH5=0
  NPH9=0
  NPHS=0
  LSPT = .FALSE.
  LSPQ = .FALSE.
  LSPO3= .FALSE.
  LSPL = .FALSE.
  LSPI = .FALSE.
  LSPA = .FALSE.
  LOZSP= .FALSE.
  LGPQ = .FALSE.
  LGPO3= .FALSE.
  LGPL = .FALSE.
  LGPI = .FALSE.
  LGPA = .FALSE.
  NFPASS=0
  IFD2DD=0
  IFD2DU=0
  NFC2D =0
  IWIND =0
  NFPP3M=0
  NSIRA=0
  NTSSG=0
  NVCLIS=0
  NVCLIN=0
  NVDIAG=0
  NTILES=0
  LVOR=.FALSE.
  LADER=.FALSE.
  LUVDER=.FALSE.
ELSEIF (NCONF == 926) THEN
  NFPP3M=0
  NF3D=0
  IWIND=0
  LSPT = .FALSE.
  LSPQ = .FALSE.
  LSPO3= .FALSE.
  LSPL = .FALSE.
  LSPI = .FALSE.
  LSPA = .FALSE.
  LOZSP= .FALSE.
  LGPQ = .FALSE.
  LGPO3= .FALSE.
  LGPL = .FALSE.
  LGPI = .FALSE.
  LGPA = .FALSE.
  NFPASS=0
ELSE
  WRITE(UNIT=NULERR,FMT='('' CONFIGURATION NOT EXPECTED'')')
  CALL ABOR1('SUDIM')
ENDIF

IF (LMESSP .AND. NCONF == 923) THEN
  NFAUX=1
ENDIF

! dimensioning of surface field array to include total ozone
IF(LGPO3) NVDIAG=NVDIAG+1
! inclusion of ozone observations 
IF(LGPO3.OR.LSPO3) LGSMO3=.TRUE.

IF (LRAYFM.OR.LRAYFM15) THEN
  NVRADF=3
  NCRADF=NFLEVG+1
ENDIF

IF (LFPART2) THEN
  NVCLIX=0
  NVSF=NVSF+1
  IF (LMPHYS.OR.LEPHYS) THEN
    NVRS=NVRS+1
  ENDIF
ENDIF

IF( LSLPHY ) THEN
  NVTEND=4
  IF(LSPL.OR.LGPL) NVTEND=NVTEND+1
  IF(LSPI.OR.LGPI) NVTEND=NVTEND+1
  IF(LSPA.OR.LGPA) NVTEND=NVTEND+1
  IF(LSPO3.OR.LGPO3) NVTEND=NVTEND+1
ENDIF

NGPP=NVOC*NCOC+NVSO*NCSS+NVEG*NCSV+NVSC*NCSN+NVSG+NVRS+&
     &NVWV*NCWV+NVXP*NCXP+NVXP2+NVCAN
NVPD=NVSF+NVCLIP+NVCLIN+NVCLIV+NVCLIA+NVCLIG+NVRADF*NCRADF+&
     &NVEXTR*NCEXTR+NVXTR2+NVDIAG+NVCLIU
NGP=(NPH0+NPH9)*NGPP+NPHS*NVPD+NVCLIX+NVTEND*NFLEVG
NGP5=NPH5*(NGPP+NPHS*NVPD)

!     TESTS OF CONSISTENCY BETWEEN YOMPHY AND YOMDPHY

IF (LMESSP.AND.NTSSG == 1) THEN
  CALL ABOR1('SUDIM: NTSSG == 1 IS NOT IMPLEMENTED FOR MESSAGE PASSING')
ENDIF
IF (LOZONE) THEN
  IF (NVCLIS*(NTOZ1D+NTOZ2D+NTOZ3D) < 4) THEN
    CALL ABOR1('SUDIM: LOZONE INCONSISTENT WITH YOMDPHY ')
  ENDIF
ENDIF
IF (.NOT.LECMWF &
    &.AND. (NCONF == 1.OR.NCONF == 131.OR.NCONF == 601 &
                     &.OR.NCONF == 801)&
    &.AND. (LMPHYS.AND.LNEBT.AND.LNEBCO)&
    &.AND. (NVCLIN < 3)) THEN
  CALL ABOR1('SUDIM: LNEBCO INCONSISTENT WITH YOMDPHY')
ENDIF
IF (.NOT.LECMWF &
    &.AND. (NCONF == 1.OR.NCONF == 131.OR.NCONF == 601 &
                     &.OR.NCONF == 801)&
    &.AND. (LMPHYS.AND.LNEBR.AND.LNEBCO)&
    &.AND. (NVCLIN < NFLEVG+4)) THEN
  WRITE(NULOUT,FMT='('' LNEBCO INCONSISTENT WITH YOMDPHY '')')
  CALL ABOR1('SUDIM: ABOR1 CALLED')
ENDIF
IF (.NOT.LECMWF &
    &.AND. (NCONF == 1.OR.NCONF == 131.OR.NCONF == 801)&
    &.AND. (LMPHYS.AND.LNEBR.AND.LNEBCO)&
    &.AND. (NVCLIN < NFLEVG+5)) THEN
  WRITE(NULOUT,FMT='('' LNEBCO INCONSISTENT WITH YOMDPHY '')')
  CALL ABOR1('SUDIM: ABOR1 CALLED')
ENDIF
IF (.NOT.LECMWF .AND.&
     &(NCONF == 1.OR.NCONF == 801.OR.NCONF == 601)&
    &.AND. (LMPHYS.AND.LNEBN)&
    &.AND. (NVCLIN < NFLEVG+1)) THEN
  WRITE(NULOUT,FMT='('' LNEBN INCONSISTENT WITH YOMDPHY '')')
  CALL ABOR1('SUDIM: ABOR1 CALLED')
ENDIF
IF (LMPHYS.AND.(LNEBN.AND.(LNEBT.OR.LNEBCO.OR.LGWDC))) THEN
  WRITE(NULERR,&
   &FMT='('' LNEBN INCONSISTENT WITH OTHER CLOUDINESS SCHEMES '')')
  WRITE(NULOUT,*) 'LNEBN=',LNEBN,' LNEBCO='&
   &,LNEBCO,' LNEBT=',LNEBT,' LGWDC=',LGWDC
  CALL ABOR1('SUDIM: ABOR1 CALLED')
ENDIF
IF (LSOLV.AND.NCONF /= 923) THEN
  IF ( NVCLIV < 7.OR.NCSS < 1.OR.NVSO < 2.OR.NVRS < 3 ) THEN
    CALL ABOR1('SUDIM: LSOLV INCONSISTENT WITH YOMDPHY ')
  ENDIF
  IF (LFGEL.AND.(NVSO < 3)) THEN
    CALL ABOR1('SUDIM: LFGEL INCONSISTENT WITH YOMDPHY ')
  ENDIF
  IF (LFGELS.AND.(.NOT.LFGEL)) THEN
    CALL ABOR1('SUDIM: LFGELS INCONSISTENT WITH LFGEL  ')
  ENDIF
  IF (LFGELS.AND.(NVRS < 4)) THEN
    CALL ABOR1('SUDIM: LFGELS INCONSISTENT WITH NVRS   ')
  ENDIF
  IF (LSNV) THEN
    IF (NVSG < 3.OR.NVSF < 10) THEN
      CALL ABOR1('SUDIM: LSNV INCONSISTENT WITH YOMDPHY ')
    ENDIF
    IF(.NOT.LSOLV .OR. .NOT.LNEIGE ) THEN
      CALL ABOR1('SUDIM: LSNV INCONSISTENT WITH LSOLV OR LNEIGE')
    ENDIF
  ENDIF
  IF (LVGSN.AND.(NVCLIV < 10)) THEN
    CALL ABOR1('SUDIM: LVGSN INCONSISTENT WITH NVCLIV  ')
  ENDIF
ENDIF
IF (NTSSG > 0.AND..NOT.LMCC01)THEN
  CALL ABOR1('SUDIM: NTSSG MUST BE 0 IF UPDCLISM IS NOT CALLED')
ENDIF

!     TESTS OF CONSISTENCY IN SETTINGS FOR OZONE (ECMWF)

IF (LEO3CH.AND..NOT.LGPO3) THEN
  CALL ABOR1('SUDIM:CHEMISTRY CALLED BUT O3 NOT ADVECTED')
ENDIF
IF (LEO3CH) THEN
  IF (NVCLIS*(NTOZ1D+NTOZ2D+NTOZ3D) < 7) THEN
    WRITE(NULERR,FMT='('' LEO3CH=.T. BUT NTOZ2D=0 AND NTOZ3D=0 '',&
     &'' OR NVCLIS /= 7! '')')
    CALL ABOR1('SUDIM: ABOR1 CALLED')
  ENDIF
ENDIF

!*       1.4   DIMENSIONS OF OBS. PROCESSING, JO AND JG RELATED ARRAYS

IF(LOBSC1) THEN
  IF(LFPOS.AND..NOT.LFPART2) THEN
    IF(.NOT.LREFFP) THEN
      LOBS=.FALSE.
    ENDIF
  ENDIF
ENDIF
CALL SUDIMO(NULOUT)

!*       1.5  Print physic's dimensioning

WRITE(NULOUT,*) '      PHYSICS DIMENSIONING '
WRITE(NULOUT,*) ' NGP  = ',NGP ,' NGPP = ',NGPP,' NVPD = ',NVPD &
               &,' NGP5 = ',NGP5
WRITE(NULOUT,*) ' NVOC = ',NVOC,' NVSO = ',NVSO,' NVEG = ',NVEG &
               &,' NVSC = ',NVSC,' NVSG = ',NVSG,' NVRS = ',NVRS &
               &,' NVWV = ',NVWV,' NVXP = ',NVXP,' NVXP2 = ',NVXP2 &
               &,' NVCAN = ',NVCAN
WRITE(NULOUT,*) ' NCOC = ',NCOC,' NCSS = ',NCSS,' NCSV = ',NCSV &
               &,' NCSN = ',NCSN,' NCWV = ',NCWV,' NCXP = ',NCXP &
               &,' NTILES = ',NTILES
WRITE(NULOUT,*) ' NTSL = ',NTSL,' NTVG = ',NTVG
WRITE(NULOUT,*) ' NLOA = ',NLOA,' NLOE = ',NLOE,' NVSF = ',NVSF
WRITE(NULOUT,*) ' NVCLIP = ',NVCLIP,' NVCLIV = ',NVCLIV &
      &,' NVCLIN = ',NVCLIN,' NVCLIA = ',NVCLIA
WRITE(NULOUT,*)' NVRADF =',NVRADF,' NVCLIU =',NVCLIU
WRITE(NULOUT,*)&
       &' NVEXTR = ',NVEXTR,' NVXTR2 = ',NVXTR2,' NVCLIG =',NVCLIG &
      &,' NVTEND =',NVTEND
WRITE(NULOUT,*) ' NVDIAG = ',NVDIAG,' NCRADF = ',NCRADF &
      &,' NCEXTR= ',NCEXTR,' NVCLIX = ',NVCLIX
WRITE(NULOUT,*)' NVCLIS = ',NVCLIS,' NTOZ2D = ',NTOZ2D &
      &,' NTOZ3D = ',NTOZ3D,' NTSSG = ',NTSSG
WRITE(NULOUT,*) ' NVCLIS = ',NVCLIS,' NTOZ1D = ',NTOZ1D,' NTOZ2D = ',NTOZ2D
WRITE(NULOUT,*) ' NTOZ3D = ',NTOZ3D,' NTSSG = ',NTSSG
WRITE(NULOUT,*) ' NPH0 = ',NPH0,' NPH9 = ',NPH9 &
               &,' NPH5 = ',NPH5,' NPHS = ',NPHS

!*       1.6  Verify values of NCMAX, NTMAX and NXMAX according to YOMNM

! NTMAX will be checked in SUGEM1 too.

NCMAX = MAX(NCMAX,NSMAX)
IF (LELAM) NCMAX = MAX(NCMAX,NMSMAX)
NTMAX = MAX(NTMAX,NSMAX)

IF (LLNMI) THEN

  IF (NVMOD > NFLEVG) THEN
    WRITE(NULERR,*)' SUDIM: NVMOD=',NVMOD,' NFLEVG=',NFLEVG
    CALL ABOR1(' NVMOD CANNOT BE GREATER THAN NFLEVG')
  ENDIF

  IF (NXMAX < 1.OR. NCMAX < 1) THEN
    CALL ABOR1(' NXMAX AND NCMAX CANNOT BE LOWER THAN 1')
  ENDIF

  IF (.NOT.LRPIMP) THEN
    IF (NLEX /= NXMAX .OR. NXMAX /= NCMAX)&
     &CALL ABOR1(' NLEX=NXMAX=NCMAX IF PURE EXPLICIT SCHEME')
    IF (LNMIDB .AND. NFILTN >= NXMAX)&
     &CALL ABOR1(' NXMAX MUST BE GREATER THAN NFILTN')
  ELSEIF (NLEX > 0) THEN
    IF (NXMAX > NCMAX)CALL ABOR1(' NXMAX CANNOT BE GREATER THAN NCMAX')
    IF (NLEX >= NXMAX-2)CALL ABOR1(' NXMAX MUST BE GREATER THAN NLEX+2')
    IF (LNMIDB .AND. NFILTN >= NXMAX)&
     &CALL ABOR1(' NXMAX MUST BE GREATER THAN NFILTN')
  ENDIF

! Second dimension of arrays TIDE and TIDET
  IF (LEXTIDE.AND.LTIDCEP) THEN
    IF (NOPTDIA == 1.OR.NOPTDIA == 3) THEN
      NXTIDE= 6*(2*NXMAX-1)
    ELSEIF (NOPTDIA == 2.OR.NOPTDIA == 4) THEN
      NXTIDE= 8*(NTIDL+1)
    ENDIF
  ENDIF
ENDIF

IF (NTCMAX > NSMAX) THEN
  CALL ABOR1(' SUDIM: NTCMAX MUST BE LOWER THAN NSMAX.')
ENDIF

!*       1.7  CHECK THAT PHYSICS DIMENSIONING CONSISTANT WITH PARDIM

IF(NVOC > JPVOC) THEN
  WRITE(NULERR,'(''NVOC MUST BE SMALLER OR EQ. TO JPVOC'')')
  CALL ABOR1(' PROBLEM WITH NVOC ')
ENDIF
IF(NVSO > JPVSO) THEN
  WRITE(NULERR,'(''NVSO MUST BE SMALLER OR EQ. TO JPVSO'')')
  CALL ABOR1(' PROBLEM WITH NVSO ')
ENDIF
IF(NVEG > JPVEG) THEN
  WRITE(NULERR,'(''NVEG MUST BE SMALLER OR EQ. TO JPVEG'')')
  CALL ABOR1(' PROBLEM WITH NVEG ')
ENDIF
IF(NVSC > JPVSC) THEN
  WRITE(NULERR,'(''NVSC MUST BE SMALLER OR EQ. TO JPVSC'')')
  CALL ABOR1(' PROBLEM WITH NVSC ')
ENDIF
IF(NVSG > JPVSG) THEN
  WRITE(NULERR,'(''NVSG MUST BE SMALLER OR EQ. TO JPVSG'')')
  CALL ABOR1(' PROBLEM WITH NVSG ')
ENDIF
IF(NVRS > JPVRS) THEN
  WRITE(NULERR,'(''NVRS MUST BE SMALLER OR EQ. TO JPVRS'')')
  CALL ABOR1(' PROBLEM WITH NVRS ')
ENDIF
IF(NVXP > JPVXP) THEN
  WRITE(NULERR,'(''NVXP MUST BE SMALLER OR EQ. TO JPVXP'')')
  CALL ABOR1(' PROBLEM WITH NVXP ')
ENDIF
IF(NCOC > JPCOC) THEN
  WRITE(NULERR,'(''NCOC MUST BE SMALLER OR EQ. TO JPCOC'')')
  CALL ABOR1(' PROBLEM WITH NCOC ')
ENDIF
IF(NCSS > JPCSS) THEN
  WRITE(NULERR,'(''NCSS MUST BE SMALLER OR EQ. TO JPCSS'')')
  CALL ABOR1(' PROBLEM WITH NCSS ')
ENDIF
IF(NCSV > JPCSV) THEN
  WRITE(NULERR,'(''NCSV MUST BE SMALLER OR EQ. TO JPCSV'')')
  CALL ABOR1(' PROBLEM WITH NCSV ')
ENDIF
IF(NCSN > JPCSN) THEN
  WRITE(NULERR,'(''NCSN MUST BE SMALLER OR EQ. TO JPCSN'')')
  CALL ABOR1(' PROBLEM WITH NCSN ')
ENDIF
IF(NCXP > JPCXP) THEN
  WRITE(NULERR,'(''NCXP MUST BE SMALLER OR EQ. TO JPCXP'')')
  CALL ABOR1(' PROBLEM WITH NCXP ')
ENDIF
IF(NVSF > JPVSF) THEN
  WRITE(NULERR,'(''NVSF MUST BE SMALLER OR EQ. TO JPVSF'')')
  CALL ABOR1(' PROBLEM WITH NVSF ')
ENDIF
IF(NVCLIP > JPVCLIP) THEN
  WRITE(NULERR,'(''NVCLIP MUST BE SMALLER OR EQ. TO JPVCLIP'')')
  CALL ABOR1(' PROBLEM WITH NVCLIP ')
ENDIF
IF(NVCLIU > JPVCLIU) THEN
  WRITE(NULERR,'(''NVCLIU MUST BE SMALLER OR EQ. TO JPVCLIU'')')
  CALL ABOR1(' PROBLEM WITH NVCLIU ')
ENDIF
IF(NVDIAG > JPVDIAG) THEN
  WRITE(NULERR,'(''NVDIAG MUST BE SMALLER OR EQ. TO JPVDIAG'')')
  CALL ABOR1(' PROBLEM WITH NVDIAG ')
ENDIF
IF(NVCAN > JPCAN) THEN
  WRITE(NULERR,'(''NVCAN MUST BE SMALLER OR EQ. TO JPCAN'')')
  CALL ABOR1(' PROBLEM WITH NVCAN ')
ENDIF

!*       1.8  Compare NPMAX with NSMAX

IF(NPMAX > NSMAX) THEN
  NPMAX = NSMAX
  WRITE(NULOUT,'(''WARNING !! NPMAX RESET TO NSMAX'')')
ENDIF

!*       1.9  CHECK REPRESENTION FOR THERMO-DYNAMIC FIELDS

IF(LGPQ.AND.LSPQ) THEN
  WRITE(NULERR,'(''BOTH LGPQ AND LSPQ TRUE'')')
  CALL ABOR1(' SUDIM ')
ENDIF
IF(LGPO3.AND.LSPO3) THEN
  WRITE(NULERR,'(''BOTH LGPO3 AND LSPO3 TRUE'')')
  CALL ABOR1(' SUDIM ')
ENDIF
IF(LGPL.AND.LSPL) THEN
  WRITE(NULERR,'(''BOTH LGPL AND LSPL TRUE'')')
  CALL ABOR1(' SUDIM ')
ENDIF
IF(LGPI.AND.LSPI) THEN
  WRITE(NULERR,'(''BOTH LGPI AND LSPI TRUE'')')
  CALL ABOR1(' SUDIM ')
ENDIF
IF(LGPA.AND.LSPA) THEN
  WRITE(NULERR,'(''BOTH LGPI AND LSPI TRUE'')')
  CALL ABOR1(' SUDIM ')
ENDIF
IF(LGPQ.AND..NOT.LSPRT) THEN
  WRITE(NULERR,'(''LGPQ TRUE ONLY WORKS WITH LSPRT TRUE'')')
  CALL ABOR1(' SUDIM ')
ENDIF
IF(LEPHYS.AND.LEPCLD) THEN
  IF(.NOT.(LGPL.AND.LGPI.AND.LGPA)) THEN
    WRITE(NULERR,'(''LEPCLD REQUIRES LGPL.AND.LGPI.AND.LGPA'')')
    CALL ABOR1(' SUDIM ')
  ENDIF
ENDIF

!     ------------------------------------------------------------------
!*       2. Initialize collocation grid dimensioning.
!           -----------------------------------------

!*       2.1 CHECK FOR ALIASING.

IAL1=3*NSMAX+2-(2*NDGL-1)
IAL2=3*NSMAX+2-(NDLON-1)
IF(IAL1 > 0.OR.IAL2 > 0)THEN
  WRITE(UNIT=NULOUT,FMT='('' ******* ALIASING IN THE STRETCHED ''&
   &,'' COORDINATE MODEL ******** '')')
ENDIF
IF(IAL1 > 2.OR.IAL2 > 2)THEN
  WRITE(UNIT=NULOUT,FMT='('' ******* ALIASING IN THE UNIFORM   ''&
   &,'' COORDINATE MODEL ******** '')')
ENDIF

!*       2.2 Initialize collocation grid dimensioning.

NDGNH =(NDGL+1)/2
IF (LELAM) THEN
  NDGSUR=0
ELSE
!       * IDGSURSL: number of extra-latitudes needed for SL interpolations.
  IF (LSLAG) THEN
    IF(LCUD) THEN
      IDGSURSL=5
    ELSE
      IDGSURSL=2
    ENDIF
  ELSE
    IDGSURSL=0
  ENDIF
!       * IDGSUROBS: number of extra-latitudes needed for obs interpolations.
  IF (.NOT.LSIMOB.OR.NCONF/100 == 3) THEN
    IDGSUROBS=2
  ELSE
    IDGSUROBS=0
  ENDIF
!       * IDGSURFPOS: number of extra-latitudes needed for FULL-POS
!         interpolations.
  IF (LFPOS) THEN
    IDGSURFPOS=2
  ELSE
    IDGSURFPOS=0
  ENDIF
!        NDGSUR is the max of IDGSURSL, IDGSUROBS, IDGSURFPOS.
  IDGSUR=0
  IDGSUR=MAX(IDGSUR,IDGSURSL)
  IDGSUR=MAX(IDGSUR,IDGSUROBS)
  IDGSUR=MAX(IDGSUR,IDGSURFPOS)
  NDGSUR=IDGSUR
ENDIF
NDGSA=1-NDGSUR
NDGEN=NDGL+NDGSUR
IF (.NOT.LELAM) THEN
  NDGUN = NDGSA
  NDGUX = NDGEN
  NDLUN = 1
  NDLUX = NDLON
ENDIF
IF (LELAM) THEN
  IDLSUR=MAX(NDLON,2*NMSMAX+1)
ELSE
  IDLSUR=MAX(NDLON,2*NSMAX+1)
ENDIF
IF (NCONF == 911.OR.NCONF == 912)THEN
  NDSUR1=0
ELSE
  NDSUR1=3-MOD(NDLON,2)
ENDIF
NDLSUR=IDLSUR+NDSUR1
IF (.NOT.LMESSP) THEN
  NPROMA=MAX(NPROMA,NDLSUR)
  NPROMA=NPROMA+1-MOD(NPROMA,2)
ENDIF
IF (NPROMC  /=  0) THEN
  NPROMC=NPROMC+1-MOD(NPROMC,2)
ENDIF
IF(LMPHYS.OR.LEPHYS) THEN
  NPROMP=NPROMA
ELSE
  NPROMP=0
ENDIF
IF(LMPHYS.OR.(LEPHYS.AND..NOT.LAGPHY)) THEN
  NPROMM=NPROMA
ELSE
  NPROMM=0
ENDIF
IF(LSIMPH) THEN
  NPROMM=NPROMA
ENDIF
IF ((LNHDYN.AND..NOT.LTWOTL).OR.LSIMPH) THEN
  NPROMT=NPROMA
ELSE
  NPROMT=NPROMM
ENDIF
IF(LEPHYS) THEN
  NPROME=NPROMA
ELSE
  NPROME=0
ENDIF
IF(LOBSC1.OR.LOBSREF) THEN
  NPROMV=NPROMA
ELSE
  NPROMV=0
ENDIF
IF(LNHDYN) THEN
  NPROMNH=NPROMA
ELSE
  NPROMNH=1
ENDIF
IF(LVERCOR) THEN
  NPROMVC=NPROMA
ELSE
  NPROMVC=1
ENDIF
NDLSM=NDLSUR-1
!     RESTORE THE NAMELIST WILL "NPROMA=NPROMB"
IF(LLAEQB)NPROMB=NPROMA
WRITE(NULOUT,'('' COLLOCATION GRID DIMENSIONING '')')
WRITE(UNIT=NULOUT,FMT='('' NDGL  ='',I6,'' NDGNH ='',I6,&
        &'' NDGSUR='',I6,'' NDGSA ='',I6,'' NDGEN ='',I6,/,&
        &'' NDLON ='',I6,'' NDSUR1='',I6,'' NDLSUR='',I6,&
        &'' NDLSM ='',I6,/,&
        &'' NDGUN ='',I6,'' NDGUX ='',I6,'' NDLUN ='',I6,&
        &'' NDLUX ='',I6,/,&
        &'' NPROMA='',I6,'' NPROMP='',I6,'' NPROMM='',I6,&
        &'' NPROME='',I6,'' NPROMV='',I6,'' NPROMNH='',I6,/,&
        &'' NPROMB='',I6,'' NPROMC='',I6,'' NPROMVC='',I6 &
 &)')&
 &NDGL  ,NDGNH ,NDGSUR,NDGSA ,NDGEN ,NDLON ,NDSUR1,NDLSUR,NDLSM,&
 &NDGUN ,NDGUX ,NDLUN ,NDLUX ,NPROMA,NPROMP,NPROMM,NPROME,NPROMV,&
 &NPROMNH,NPROMB,NPROMC,NPROMVC

!     define global variables

NDGLG=NDGL
NDGSAG = NDGSA
NDGENG = NDGEN
NDLUNG=NDLUN
NDLUXG=NDLUX
NDGUNG=NDGUN
NDGUXG=NDGUX
WRITE(NULOUT,'('' GLOBAL VERSIONS OF VARIABLES '')')
WRITE(UNIT=NULOUT,FMT='('' NDGLG ='',I6,'' NDGSAG='',I6,&
        &'' NDGENG='',I6,'' NDGUNG ='',I6,'' NDGUXG ='',I6,&
        &'' NDLUNG ='',I6,'' NDLUXG ='',I6)')&
 &NDGLG ,NDGSAG , NDGENG,NDGUNG,NDGUXG,NDLUNG,NDLUXG

!     check that Eulerian scheme is not being used on linear grid
!
IF( .NOT.LELAM )THEN
  LLGRID=NSMAX > (NDLON+3)/3
ELSE
  LLGRID=NSMAX > (NDGL -1)/3 .OR. NMSMAX > (NDLON -1)/3
ENDIF
IF(.NOT.LFPOS) THEN
  IF ((NCONF == 1).AND.LLGRID.AND..NOT.LSLAG) THEN
    CALL ABOR1('SUDIM:EULERIAN SHOULD BE USED ON LINEAR GRID')
  ENDIF
ENDIF

!     ------------------------------------------------------------------
!*       3. Initialize the number of fields in model
!           ----------------------------------------

NFTHER=0
NFGPNH=0
IF(LSPT)  NFTHER=NFTHER+1
IF(LSPQ)  NFTHER=NFTHER+1
IF(LSPO3) NFTHER=NFTHER+1
IF(LSPL)  NFTHER=NFTHER+1
IF(LSPI)  NFTHER=NFTHER+1
IF(LNHDYN) THEN
  NFTHER=NFTHER+2
  NFGPNH=5*NFLEVG
ENDIF
NF3D  =2*IWIND+NFTHER+NFPASS

NFTHERG=0
IF(LGPQ)  NFTHERG=NFTHERG+1
IF(LGPO3) NFTHERG=NFTHERG+1
IF(LGPL)  NFTHERG=NFTHERG+1
IF(LGPI)  NFTHERG=NFTHERG+1
NFPASSG=0
IF(LGPA)  NFPASSG=NFPASSG+1
NFGPUA= (NFTHERG+NFPASSG)*NFLEVG
IF(LGPQ.OR.LGPO3.OR.LGPL.OR.LGPI.OR.LGPA) THEN
  LGPUA=.TRUE.
ELSE
  LGPUA=.FALSE.
ENDIF
LGRAQ=LSPQ

IF(LADER)THEN
  IDERI=1
  IF(LVOR)THEN
    IVOR=IWIND
  ELSE
    IVOR=0
  ENDIF
  IF(LUVDER .OR. (NCONF == 131 .AND. LSLAG))THEN
    IUVDER=IWIND
  ELSE
    IUVDER=0
  ENDIF

  IF(LGRAQ)THEN
    IGRAQ=NFTHER
  ELSE
    IGRAQ=MIN(NFTHER,1)
  ENDIF
ELSE
  IVOR=0
  IDERI=0
  IGRAQ=0
  IUVDER=0
  LVOR=.FALSE.
  LGRAQ=.FALSE.
  LUVDER=.FALSE.
ENDIF

!*      2.7    GOM arrays require that model fields are there.

LGOMQ  =LGOMQ   .AND. (LGPQ.OR.LSPQ)
LGOMO3 =LGOMO3.AND. (LGPO3.OR.LSPO3)
LGOMCLW=LGOMCLW .AND. (LGPL.OR.LSPL)
LGOMCIW=LGOMCIW .AND. (LGPI.OR.LSPI)
LGOMCC =LGOMCC  .AND. (LGPA.OR.LSPA)

LGSMQ  =LGSMQ   .AND. (LGPQ.OR.LSPQ)
LGSMO3 =LGSMO3.AND. (LGPO3.OR.LSPO3)
LGSMCLW=LGSMCLW .AND. (LGPL.OR.LSPL)
LGSMCIW=LGSMCIW .AND. (LGPI.OR.LSPI)
LGSMCC =LGSMCC  .AND. (LGPA.OR.LSPA)

WRITE(NULOUT,'('' REQUESTED MODEL LEVEL GOM-ARRAYS: '')')
WRITE(NULOUT,'('' CONVENTIONAL DATA LGOMU/V/T/Q/O3/CLW/CIW/CC = ''&
    &,8L2)') LGOMU    ,LGOMV    ,LGOMT    ,LGOMQ &
           &,LGOMO3   ,LGOMCLW  ,LGOMCIW  ,LGOMCC
WRITE(NULOUT,'('' TOVS/SATEM   DATA LGSMU/V/T/Q/O3/CLW/CIW/CC = ''&
    &,8L2)') LGSMU    ,LGSMV    ,LGSMT    ,LGSMQ &
           &,LGSMO3   ,LGSMCLW  ,LGSMCIW  ,LGSMCC

!     Determine number of local levels for Fourier and Legendre calculations
!     This is based on the supplied NFLEVG and NPRTRV

IPRUSED=MIN(NFLEVG+1,NPRTRV)
ILEVPP=NFLEVG/NPRTRV
IREST=NFLEVG-ILEVPP*NPRTRV

DO JROCB=1,NPRTRV
  IF(JROCB <= IREST) THEN
    NUMLL(JROCB)=ILEVPP+1
  ELSE
    NUMLL(JROCB)=ILEVPP
  ENDIF
ENDDO
NUMLL(IPRUSED+1:NPRTRV+1)=0

!     Define local definitions for this processor set

NFLEVL=NUMLL(MYSETV)
NFLEVLMX=NUMLL(1)

IF (LMESSP) THEN

!     NFLEVG or NFLEVL should be used instead of NFLEV

!cliccliNFLEV=-999999
  NFLEV=NFLEVG
ELSE
  NFLEV=NFLEVG
ENDIF

DO JROCB=1,IPRUSED
  NPSURF(JROCB)=0
ENDDO
NPSURF(IPRUSED)=1
NPSP=NPSURF(MYSETV)
!!li  NFLSUR =NFLEVL+1-MOD(NFLEVL,2)
!!li  Fix until IFS works if NFLSUR>NFLEVL
NFLSUR=NFLEVL

NFLPFLPSUR=(NFLEVG+1)*(NFLEVG+1)+MOD((NFLEVG+1)*(NFLEVG+1)+1,2)
IF (LL2D) THEN
  NFLSUL=0
ELSE
  IF(LSLAG) THEN
    NFLSUL=1
  ELSE
    NFLSUL=0
  ENDIF
ENDIF
NFLSA=1-NFLSUL
NFLEN=NFLEVG+NFLSUL
NFD2D=IFD2DD+IFD2DU
WRITE(NULOUT,'('' NUMBER OF FIELDS '')')
WRITE(UNIT=NULOUT,FMT='('' NFLEVG ='',I6,'' NFLEVL ='',I6,&
        &'' NPSP='',I6,'' NFTHER='',I6,&
        &'' NFPASS='',I6,'' NFAUX ='',I6,'' NF3D  ='',I6,&
        &'' NFD2D ='',I6,'' NFC2D ='',I6)')&
  &NFLEVG, NFLEVL,NPSP,NFTHER,NFPASS,NFAUX ,NF3D  ,NFD2D ,NFC2D
WRITE(UNIT=NULOUT,FMT='('' NFTHERG='',I6,&
        &'' NFPASSG='',I6,'' NFGPUA ='',I6,'' NFGPNH ='',I6)')&
  &NFTHERG,NFPASSG,NFGPUA,NFGPNH
WRITE(UNIT=NULOUT,FMT='(&
        &'' NFLSUR ='',I6,'' NFPP3M='',I6,'' NPPM = '',I6,/,&
        &'' NFLSUL='',I6,'' NFLSA ='',I6,'' NFLEN ='',I6)')&
  &NFLSUR,NFPP3M,NPPM,NFLSUL,NFLSA,NFLEN
WRITE(UNIT=NULOUT,FMT='('' NFLPFLPSUR='',I6)')NFLPFLPSUR
WRITE(UNIT=NULOUT,FMT='('' NFPPYX='',I6,'' NFPPYE='',I6)')NFPPYX,NFPPYE
WRITE(UNIT=NULOUT,FMT='('' NRLEVX='',I10)')NRLEVX

!     ------------------------------------------------------------------
!*       4. Initialize the number of fields in Full Post-processing
!           -------------------------------------------------------

IF (LFPOS.AND.NFPASS > JPOSSCVA) THEN
  CALL ABOR1 (' TOO MANY PASSIVE SCALARS FOR POST-PROCESSING')
ENDIF
NFPXLEV=MAX(NFP3P,NFP3H,NFP3TH,NFP3PV,NFP3S,NFLEVG)
NFPPHYB=NFPPHY+NFPCFU+NFPXFU
CALL SUFPDIM(NFPGT1,NFPAUXB,NFPSPA,NFPSPD,NFPSPB,NFPGT0B,NFPDYNB,&
            &NFPLEI,NFPLED,NAFPOS,NFPXLEV)

IF (.NOT.LFPOS) THEN
! ****   TEMPORARY FIX *****
  NFPAUXB=0
  IF(LGPQ) NFPAUXB=NFPAUXB+NFLEVG
  IF(LGPO3)NFPAUXB=NFPAUXB+NFLEVG
  IF(LGPL) NFPAUXB=NFPAUXB+NFLEVG
  IF(LGPI) NFPAUXB=NFPAUXB+NFLEVG
  IF(LGPA) NFPAUXB=NFPAUXB+NFLEVG
ENDIF

WRITE(UNIT=NULOUT,FMT='('' FULL-POS DIMENSIONING'')')
WRITE(UNIT=NULOUT,FMT='('' NFPGT1  = '',I4,'' NFPAUXB = '',I4,&
    &'' NFPSPA  = '',I4,'' NFPSPD  = '',I4,'' NFPSPB  = '',I4,&
    &'' NFPGT0B = '',I4,'' NFPDYNB = '',I4,'' NFPPHYB = '',I4,&
    &'' NFPLEI  = '',I4,'' NFPLED  = '',I4,'' NAFPOS  = '',I4,'' NFPXLEV = '',&
    &I4)') NFPGT1,NFPAUXB,NFPSPA,NFPSPD,NFPSPB,NFPGT0B,NFPDYNB,NFPPHYB,NFPLEI,&
    &NFPLED,NAFPOS,NFPXLEV

!     ------------------------------------------------------------------
!*       5. Initialize grid point array dimensioning.
!           ----------------------------------------

IFPP2T3=0
IF(NCONF == 701) THEN

!*       5.1      REDUCE DIMENSIONING FOR OPTIMAL INTERPOLATION.

  NG2C =14+NFC2D
  IF(LNHDYN) THEN
    NG2C=17+NFC2D
  ENDIF
  NG52C=0

  NG3D0=0
  NG3D1=NF3D+MAX(NFAUX,NFPP3M+IFPP2T3)
  NG3D1N=NF3D+NFAUX
  NG3D5=0
  NG3D9=0

  NG2D0=0
  NG2D1=IFD2DD
  NG2D5=0
  NG2D9=0

  NFLILT0=0
  NFLILT5=0

  IF (LMESSP) THEN
    NFLILT0=NG3D1*NFLEVL+NG2D1
    NG3D0=NG3D1
    NG2D0=NG2D1
  ENDIF

ELSEIF(NCONF == 911.OR.NCONF == 912) THEN

!*       5.2      REDUCE DIMENSIONING FOR ROTATION OR DILATATION MATRIX
!*                INITIALIZATION.

  NG2C =0
  NG52C=0

  NG3D0=0
  NG3D1=0
  NG3D1N=0
  NG3D5=0
  NG3D9=0

  NG2D0=0
  NG2D1=0
  NG2D5=0
  NG2D9=0
  NFLILT0=0
  NFLILT5=0

ELSEIF(NCONF == 926) THEN

!*       5.3      REDUCE DIMENSIONING FOR INTERPOLATION OF THE
!*                INITIAL FIELDS.

  NG2C =14+NFC2D
  IF(LNHDYN) THEN
    NG2C=17+NFC2D
  ENDIF
  NG52C=0
  NG2D0=(1+2*IDERI)*IFD2DD+IFD2DU
  NG2D1=0
  NG2D5=0
  NG2D9=0

  NG3D0=0
  NG3D1=0
  NG3D1N=0
  NG3D5=0
  NG3D9=0
  NFLILT0=0
  NFLILT5=0
  NFLILT5=0

  NG3L0=0
  NG3L9=0

ELSE

!*       5.4      OTHER CONFIGURATIONS

  NG2C =14+NFC2D
  IF(LNHDYN) THEN
    NG2C=17+NFC2D
  ENDIF
  NG52C=0
! (vor) div u v ul vl T q Tl ql tm qm pas pasl pasm
  NG3D0=NF3D+IWIND*IDERI+IVOR+2*IWIND*IUVDER+2*(IGRAQ+NFPASS)
  NG2D0=(1+2*IDERI)*IFD2DD + IFD2DU
  NFLILT0=NFLEVL*(NF3D+IWIND*IDERI+IVOR+(IGRAQ+NFPASS))+&
   &(1+IDERI)*IFD2DD*NPSP + IFD2DU*NPSP
  NG3D1=NF3D+MAX(NFAUX,NFPP3M+IFPP2T3)
  NG2D1=IFD2DD
  NG3D1N=NF3D+NFAUX

!       * Computation of NG3D9 and NG2D9 (has to be consistent with the
!         number of fields read/written in SC2RDT9/SC2WRT9).
  IF ( (NSTOP == 0.AND.NEINI == 0) .OR. LL2D .OR. &
   &((NCONF == 151.OR.(NCONF == 131.AND.NSTOP == 0)) .AND..NOT.LLNMI)) THEN
!   * no t-dt 3D quantity is used in this case.
    NG3D9=0
  ELSE
    IF (LTWOTL) THEN
!           * the t-dt 3D variables used are:
!             - "UT9","VT9","EDOTT9","UNLT9","VNLT9","SPNLT9" (always)
!             - "TNLT9" if NFTHER > 0
!             - "DATT9","DACT9" if LRDAORG
!             - "SVDNLT9","SPDNLT9","YNLT9" if LNHDYN.
      IG3D9=6
      IF (NFTHER > 0) IG3D9=IG3D9+1
      IF (LRDAORG) IG3D9=IG3D9+2
      IF (LNHDYN) IG3D9=IG3D9+3
      NG3D9=IG3D9

      IF(LFULLIMP)THEN
        NG3D9=NG3D9+3
        IF (NFTHER > 0)    NG3D9=NG3D9+4
        IF (LSPL.OR.LGPL)  NG3D9=NG3D9+1
        IF (LSPI.OR.LGPI)  NG3D9=NG3D9+1
        IF (LSPA.OR.LGPA)  NG3D9=NG3D9+1
        IF (NFPASS > 0)    NG3D9=NG3D9+NFPASS
      ENDIF

    ELSE
!           * the t-dt 3D variables used are:
!             - "DIVT9","UT9","VT9" (always).
!             - "VORT9","UT9L","VT9L" if LVSLWBC=T.
!             - "TT9","TT9L","TT9M" if NFTHER > 0
!             - "QT9" if (LSPQ=T or LGPQ=T).
!             - "O3T9"if (LSPO3=T or LGPO3=T).
!             - "LT9" if (LSPL=T or LGPL=T).
!             - "IT9" if (LSPI=T or LGPI=T).
!             - "AT9" if (LSPA=T or LGPA=T) [LSPA=T is currently not yet coded].
!             - "SPD9","SVD9","SPD9L","SVD9L","SPD9M","SVD9M" if LNHDYN.
!             - "SVT9" if NFPASS>0 [the cases NFPASSG>O if LGPA=F, or
!               NFPASSG>1 if LGPA=T, are not coded and not taken in account].
      IG3D9=3
      IF (LVSLWBC) IG3D9=IG3D9+3
      IF (NFTHER > 0)    IG3D9=IG3D9+3
      IF (LSPQ.OR.LGPQ)   IG3D9=IG3D9+1
      IF (LSPO3.OR.LGPO3) IG3D9=IG3D9+1
      IF (LSPL.OR.LGPL)   IG3D9=IG3D9+1
      IF (LSPI.OR.LGPI)   IG3D9=IG3D9+1
      IF (LSPA.OR.LGPA)   IG3D9=IG3D9+1
      IF (LNHDYN)         IG3D9=IG3D9+6
      IF (NFPASS > 0)    IG3D9=IG3D9+NFPASS
      NG3D9=IG3D9
    ENDIF
  ENDIF
  IF((NCONF == 151.OR.(NCONF == 131.AND.NSTOP == 0)).AND..NOT.LLNMI)THEN
    NG2D9=0
  ELSEIF (LL2D) THEN
    IF (LTWOTL) THEN
!           * the t-dt variables used are "UT9","VT9","SPNLT9".
      NG2D9=3
    ELSE
!           * the t-dt var used are "DIVT9","UT9","VT9","SPT9","SPT9L","SPT9M".
      NG2D9=6
    ENDIF
  ELSE
    IF (LTWOTL) THEN
!           * no t-dt 2D quantity is used in this case.
      NG2D9=0
    ELSE
!           * the t-dt 2D variables used are "SPT9","SPT9L","SPT9M".
!             (IFD2DD=1 for config calling CPG or CPGAD or CPGTL).
      NG2D9=3*IFD2DD
    ENDIF
  ENDIF

  IF(NCONF/100 == 0.OR.NCONF/100 == 2) THEN
    NG3D5=0
    NG2D5=0
    NFLILT5=0
  ELSE
    NG3D5=NG3D0
    NG2D5=NG2D0
    NFLILT5=NFLILT0
  ENDIF
ENDIF
NGT0=MAX(NG3D0*NFLEVG+NG2D0,NFPGT0B)
NGT1=MAX(NG3D1*NFLEVG+NG2D1,NFPGT1)

!*       5.5      SPECIFIC VARIABLES FOR TRANSMISSION COEFFICIENTS.

IF (LRETC.OR.LWRTC.OR.LRETCFOU.OR.LWRTCFOU) THEN
  NFTC1=17
  NFTC2=1
  NG3SR=0
  NGMTR=0
ELSE IF (LRCOEF) THEN
  NFTC1=17
  NFTC2=1
  NG3SR=17
  NGMTR=1
ELSE
  NFTC1=0
  NFTC2=0
  NG3SR=0
  NGMTR=0
ENDIF
!       max(1,...) to avoid array bounds problems
NGTC=MAX(1,NFTC1*NFLEVG+NFTC2*(NFLEVG+1)*(NFLEVG+1))

NLATWR=0
NLATRD=0
NPCKFSR=1
NPCKFTHR=1
NEXPBSR=6
NEXPBTHR=6

WRITE(NULOUT,'('' GRID POINT ARRAY DIMENSIONING '')')
WRITE(UNIT=NULOUT,FMT='('' NG2D0 ='',I6,'' NG2D1 ='',I6,&
        &'' NG2D9 ='',I6,'' NG3D0 ='',I6,'' NG3D1 ='',I6,&
        &'' NG3D9 ='',I6,'' NG52C ='',I6)')&
  &NG2D0 ,NG2D1 ,NG2D9 ,NG3D0 ,NG3D1 , NG3D9, NG52C
WRITE(UNIT=NULOUT,FMT='(&
        &'' NG2C  ='',I6,'' NG2D5 ='',I6,'' NG3D5 ='',I6,&
        &'' NG3D1N='',I6,'' NFLILT0='',I6,'' NFLILT5='',I6)')&
  &NG2C  ,NG2D5 ,NG3D5 ,NG3D1N,NFLILT0,NFLILT5
WRITE(UNIT=NULOUT,FMT='(&
        &'' LVOR  ='',L2,'' LGRAQ ='',L2,'' LADER ='',L2,&
        &'' LUVDER='',L2)')&
  &LVOR  ,LGRAQ ,LADER, LUVDER
WRITE(UNIT=NULOUT,FMT='(&
        &'' LGPUA ='',L2,'' LGPQ  ='',L2,'' LGPO3  ='',L2,&
        &'' LGPL  ='',L2,'' LGPI ='',L2,'' LGPA ='',L2)')&
  &LGPUA,LGPQ,LGPO3 ,LGPL,LGPI,LGPA
WRITE(UNIT=NULOUT,FMT='('' LGPQIN ='',L2,'' LCLDPIN  ='',L2)')LGPQIN,LCLDPIN
WRITE(UNIT=NULOUT,FMT='(&
        &'' LSPQ  ='',L2,'' LSPO3  ='',L2,'' LSPL  ='',L2,&
        &'' LSPI  ='',L2,'' LSPA ='',L2,'' LOZSP ='',L2)')&
  &LSPQ,LSPO3,LSPL,LSPI,LSPA,LOZSP
WRITE(UNIT=NULOUT,FMT='('' NGT0 = '',I6,'' NGT1 = '',I6)')NGT0,NGT1
WRITE(UNIT=NULOUT,FMT='('' NFTC1 = '',I6,'' NFTC2 = '',I6,&
                        &'' NGTC = '',I6,'' NG3SR = '',I6,&
                        &'' NGMTR = '',I6)')&
      &NFTC1,NFTC2,NGTC,NG3SR,NGMTR

!     ------------------------------------------------------------------
!*       6. Initialize Laplace space dimensioning.
!           --------------------------------------

!     Local view versions of NSPEC, NCPEC2, .. are defined in sump.F

!     Calculation of NSEFRE in the case of ALADIN and ARPEGE

IF (LELAM) THEN
  NSEFRE=0
  CALL ELLIPS(NSMAX,NMSMAX,IKNTMP,IKMTMP)
  DO JM=0,NMSMAX
    IKN=IKNTMP(JM)
    NSEFRE=NSEFRE+4*(IKN+1)
  ENDDO
  NSPECG =NSEFRE/2
  NSPEC2G=NSEFRE
ELSE
  NSEFRE=(NSMAX+1)*(NSMAX+1)
  NSPECG=(NSMAX+1)*(NSMAX+2)/2
  NSPEC2G=NSPECG*2
ENDIF

!     Calculation of NTCEFRE in the case of ALADIN and ARPEGE

IF (LELAM) THEN
  NTCEFRE=0
  CALL ELLIPS(NTCMAX,NMTCMAX,IKNTMP,IKMTMP)
  DO JM=0,NMTCMAX
    IKN=IKNTMP(JM)
    NTCEFRE=NTCEFRE+4*(IKN+1)
  ENDDO
  NTCPEC2=NTCEFRE
ELSE
  NTCEFRE=(NTCMAX+1)*(NTCMAX+1)
  NTCPEC2=(NTCMAX+1)*(NTCMAX+2)
ENDIF

NS3D  =NF3D
NS2D  =NFD2D+NFC2D
NSAUX=MAX(NFAUX,NFPP3M+IFPP2T3)
NSA   =(NSMAX+1)*(NSMAX+1)/4
NSS   =(NSMAX+2)*(NSMAX+2)/4
NXPECG=(NXMAX+1)*(NXMAX+2)/2
NSPOLEG=0
IF (.NOT.LELAM) THEN
  DO JM=0,NSMAX
    DO JN=JM,NTMAX+1
      NSPOLEG=NSPOLEG+1
    ENDDO
  ENDDO
ENDIF

WRITE(NULOUT,'('' LAPLACE SPACE DIMENSIONING '')')
WRITE(NULOUT,'('' NSMAX ='',I6,'' NMSMAX='',I6,'' NPMAX ='',I6,&
               &'' NSEFRE='',I6,'' NSPECG ='',I6,&
               &'' NSPEC2G='',I6,'' NS3D  ='',I6,'' NS2D  ='',I6,&
               &'' NSA   ='',I6,'' NSS   ='',I6,'' NSAUX ='',I6)')&
 &NSMAX ,NMSMAX,NPMAX,NSEFRE,NSPECG,NSPEC2G,NS3D,NS2D,NSA,NSS,&
 &NSAUX
WRITE(NULOUT,'('' NVARMAX ='',I6)') NVARMAX
WRITE(NULOUT,'('' NTCMAX ='',I6,'' NTCPEC2='',I6,&
               &'' NMTCMAX='',I6,'' NTCEFRE='',I6)')&
 &NTCMAX,NTCPEC2,NMTCMAX,NTCEFRE
WRITE(NULOUT,'('' NSMIN ='',I6,'' NSPOLEG='',I6)') NSMIN ,NSPOLEG
WRITE(NULOUT,'('' NCMAX ='',I6,&
               &'' NXMAX ='',I6,'' NXPECG='',I6,'' NTMAX ='',I6)')&
 &NCMAX ,NXMAX ,NXPECG ,NTMAX
WRITE(NULOUT,'('' NPSURF '')')
WRITE(UNIT=NULOUT,FMT='(20(1X,I4))')(NPSURF(JJ),JJ=1,NPRTRV)

!     ------------------------------------------------------------------
!*       7. Initialize Legendre transform dimensioning.
!           -------------------------------------------

NLEI1 =NSMAX+4+MOD(NSMAX+4+1,2)
ILEI2 =2*NFLEVL*(4+2*NFPASS+2*NFTHER)+2*(2*IFD2DD+IFD2DU)*NPSP
NLEI3 =NDGNH+MOD(NDGNH+2,2)
NLEI4 =NSMAX+2

IF(LADER)THEN
  IF(LVOR)THEN
    NLEI6=0
  ELSE
    NLEI6=2*NFLEVL
  ENDIF

  IF(LGRAQ)THEN
    NLEI7=ILEI2-NLEI6
  ELSE
    NLEI7=ILEI2-2*NFLEVL*MAX(NFTHER-1,0)-NLEI6
  ENDIF
ELSE
  NLEI6=4*NFLEVL
  NLEI7=ILEI2-2*NFLEVL*(NFTHER+NFPASS)-NLEI6-2*NPSP
ENDIF

NLEI2=MAX(ILEI2,NFPLEI)

NLEITC1=NTCMAX+4+MOD(NTCMAX+5,2)
NLEITC2=2*NGTC
NLEITC4=NTCMAX+2

NLTD1N=NFLEVL*2*(NF3D+NFAUX)+2*NFD2D*NPSP
NLED1=NDGNH+MOD(NDGNH,2)
NLED2=NFLEVL*2*(NF3D+NSAUX)+2*NFD2D*NPSP
NLED3=NTMAX+2+MOD(NTMAX+3,2)
NLED4=NTMAX+3+MOD(NTMAX+4,2)
NLED5=4*NFLEVL

NLED2=MAX(NLED2,2*NFPGT1)
NLED2=MAX(2,NLED2)

NLED5=MAX(NLED5,NFPLED)

NLEDTC2=2*NGTC
NLEDTC3=NTCMAX+2+MOD(NTCMAX+3,2)
NLEDTC4=NTCMAX+3+MOD(NTCMAX+4,2)

WRITE(NULOUT,'('' LEGENDRE TRANSFORM DIMENSIONING '')')
WRITE(UNIT=NULOUT,FMT='('' NLEI1 ='',I6,'' NLEI2='',I6,&
 &'' NLEI3 ='',I6,'' NLEI4 ='',I6)')&
 &NLEI1 ,NLEI2 ,NLEI3 ,NLEI4
WRITE(UNIT=NULOUT,FMT='('' NLEI6='',I6,'' NLEI7 ='',I6)')NLEI6 ,NLEI7
WRITE(UNIT=NULOUT,FMT='(&
 &'' NLED1 ='',I6,'' NLED2 ='',I6,'' NLED3 ='',I6,&
 &'' NLED4 ='',I6,'' NLED5 ='',I6,'' NLTD1N='',I6)')&
 &NLED1 ,NLED2 ,NLED3 , NLED4 , NLED5 , NLTD1N
WRITE(UNIT=NULOUT,FMT='('' NLEITC1 ='',I6,'' NLEITC2='',I6,&
 &'' NLEITC4 ='',I6)')&
 &NLEITC1 ,NLEITC2 ,NLEITC4
WRITE(UNIT=NULOUT,FMT='(&
 &'' NLEDTC2 ='',I6,'' NLEDTC3 ='',I6,&
 &'' NLEDTC4 ='',I6)')&
 &NLEDTC2 ,NLEDTC3 ,NLEDTC4
!     ------------------------------------------------------------------

!*       18. Initialize dimension variables for semi-implicit and
!            horizontal diffusion scheme.
!            ----------------------------------------------------

IF (NOPGMR == 0) THEN
  NDIMDHU=1
ELSE
  NDIMDHU=NFLEVG*(2+NFTHER+NFPASS)+1
ENDIF

WRITE (NULOUT,'(A,I4)') ' NDIMDHU=',NDIMDHU

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE SUDIM
