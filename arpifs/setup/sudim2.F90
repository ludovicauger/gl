SUBROUTINE SUDIM2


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
            &NFPDYNB  ,NUNDEFLD ,LOPTPROMA,NPROMVC
USE YOMDIMT  , ONLY : NPROMT
USE YOMDGC5  , ONLY : NG52C
USE YOMLUN   , ONLY : NULOUT   ,NULNAM   ,NULERR
USE YOMSLPHY , ONLY : LSLPHY
USE YOMCT0   , ONLY : NCONF    ,NSTOP    ,NOPGMR   ,NPRTRV   ,&
            &LSLAG    ,LTWOTL   ,LFPOS    ,LFPART2  ,LSPRT    ,&
            &LNHDYN   ,LCANARI  ,LGUESS   ,LOBS     ,LOBSC1   ,&
            &LOBSREF  ,LSIMOB   ,LELAM    ,&
            &LRETC    ,LWRTC    ,LRUBC    ,LVSLWBC  ,&
            &LRETCFOU ,LWRTCFOU ,LFULLIMP ,&
            &LVERCOR
USE YOMCT0B  , ONLY : LECMWF
USE YOMNMIA  , ONLY : NLEX     ,NVMOD    ,NTIDL    ,NFILTN   ,&
            &NOPTDIA  ,NXTIDE   ,LNMIRQ   ,LNMIDB   ,LEXTIDE  ,&
            &LTIDCEP  ,LRPIMP   ,LNPROJ   ,LCONMO   ,LCOIMP   ,&
            &LCOTYGR  ,LCOTYDB  ,LCOTYTD  ,LEULNMI
USE YOMDPHY  , ONLY : NGP      ,NGPP     ,NVPD     ,&
            &NVOC     ,NVSO     ,NVEG     ,NVSC     ,NVSG     ,&
            &NVRS     ,NVWV     ,NVXP     ,NVXP2    ,NCOC     ,&
            &NCSS     ,NCSV     ,NCSN     ,NCWV     ,NCXP     ,&
            &NCSI     ,NCSNEC   ,NTILES   ,&
            &NTSL     ,NVSF     ,NVCLIP   ,NVCLIV   ,NVCLIN   ,&
            &NVCLIA   ,NVCLIG   ,NVCLIU   ,NVRADF   ,NVEXTR   ,&
            &NVXTR2   ,NVDIAG   ,NCRADF   ,NCEXTR   ,NVCLIX   ,&
            &NVCLIS   ,NTOZ1D   ,&
            &NTOZ2D   ,NTOZ3D   ,NTSSG    ,NTVG     ,&
            &NLOA     ,NLOE     ,NCHAC    ,NCHIN    ,NSIRA    ,&
            &NPH0     ,NPH9     ,NPHS     ,NVTEND   ,NVCAN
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
!      Modified 00-05-15 by C. Jakob: new EC surface dimensions
!      Modified NOV 1999 by K. YESSAD:
!       - in 'lacudw', compute PDLAT and ILA as in 'lascaw' =>
!         'nrlatx', 'nindlat' and 'rdllat' become useless.
!      R. El Khatib : 00-01-28 Fix to enable in-line fullpos + any initialisation witout integration.
!      Modified by K. YESSAD : 00-08-21 relaxation of thin layer hypothesis.
!    R. El Khatib : 00-0-31 NAFPOS initialization moved from SUAFPDS.
!      Modified by D. Giard     : 00-09-12 cleaning old 923
!      Modified by D. Giard     : 00-09-25 bugfix for 923-DM (NFAUX)
!      Modified by D. Giard     : 00-10-25 Snow & Vegetation (NVCLIV=10,LVGSN)
!      Modified by E. Holm      : 00-11-28 Heterogeneous chemistry coefficient added (NVCLIS=8)
!      Modified by E. Bazile    : 00-12-12 NVRS=4 by default.
!      Modified by M. Hamrud    : 01-03-25 Split SUDIM in SUDIM1 and SUDIM2
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

INTEGER_M,SAVE :: IPROM2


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
REAL_B :: ZDGL,ZDLON,ZEPS,ZNCS

!     ------------------------------------------------------------------
!*       1. DEFINE SOME SWITCHES.
!        --------------------------

LLSHW=NCONF == 201.OR.NCONF == 121.OR.NCONF == 321.OR.&
 &NCONF == 421.OR.NCONF == 521.OR.NCONF == 621.OR.&
 &NCONF == 821
LLVEQ=NCONF == 202.OR.NCONF == 122.OR.NCONF == 322.OR.&
 &NCONF == 422.OR.NCONF == 522.OR.NCONF == 622
LLGRW=NCONF == 203.OR.NCONF == 123.OR.NCONF == 323.OR.&
 &NCONF == 423.OR.NCONF == 523.OR.NCONF == 623
LL2D=LLSHW.OR.LLVEQ.OR.LLGRW
!     IWIND=0 allows to suppress the wind from the model working arrays
IWIND =1
IF(ANY(SPREAD(NCONF,1,3) == (/900,911,912/))) THEN
  IWIND =0
ELSEIF (ANY(SPREAD(NCONF,1,2) == (/923,931/))) THEN
  IWIND =0
ELSEIF (NCONF == 926) THEN
  IWIND =0
ENDIF
!     KEEP TRACK OF THE NAMELIST WILL "NPROMA=NPROMB" BEFORE ADAPTING NPROMA
LLAEQB=(NPROMA == NPROMB)

IF(ANY(SPREAD(NCONF,1,18) == (/1,101,131,151,301,351,401,&
 &501,601,701,801,901,902,903,940,951,952,953/))) THEN
  IFD2DD=1
  IF(LRUBC) THEN
    IFD2DU=1
  ELSE
    IFD2DU=0
  ENDIF
ELSEIF(ANY(SPREAD(NCONF,1,21) ==&
   &(/121,122,123,201,202,203,321,322,323,421,422,423,&
     &521,522,523,621,622,623,821,921,922/))) THEN
  IFD2DD=1
  IFD2DU=0
ELSEIF(ANY(SPREAD(NCONF,1,3) == (/900,911,912/))) THEN
  IFD2DD=0
  IFD2DU=0
ELSEIF (ANY(SPREAD(NCONF,1,2) == (/923,931/))) THEN
  IFD2DD=0
  IFD2DU=0
ENDIF

LLCON= LCONMO .OR. LCOIMP .OR. LCOTYGR .OR. LCOTYDB .OR. LCOTYTD
LLNMI= LNMIRQ .OR. LNPROJ .OR. LLCON .OR.&
      &( (NCONF == 151.OR. NCONF == 101.OR.NCONF == 131) .AND.&
        &(LJC .OR. LGUESS .OR. LFGNMI) )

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
    IDGSURSL=2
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


!     NFLEVG or NFLEVL should be used instead of NFLEV

NFLEV=NFLEVG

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
            &NAFPOS,NFPXLEV)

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
    &'' NAFPOS  = '',I4,'' NFPXLEV = '',&
    &I4)') NFPGT1,NFPAUXB,NFPSPA,NFPSPD,NFPSPB,NFPGT0B,NFPDYNB,NFPPHYB,&
    &NAFPOS,NFPXLEV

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

  NFLILT0=NG3D1*NFLEVL+NG2D1
  NG3D0=NG3D1
  NG2D0=NG2D1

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
!             - "SVDNLT9","SPDNLT9","YNLT9" if LNHDYN.
!             - "VCASRST9" if LVERCOR.
      IG3D9=6
      IF (NFTHER > 0) IG3D9=IG3D9+1
      IF (LNHDYN) IG3D9=IG3D9+3
      IF (LVERCOR) IG3D9=IG3D9+1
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
END SUBROUTINE SUDIM2
