SUBROUTINE SUDIM1

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE PARDIM   , ONLY : JPFPPYX
USE YOMARG   , ONLY : NULIM    ,NARGS    ,NUTMAX   ,NUCMAX   ,&
 & NUDGL    ,NUDLON   ,NUFLEV   ,NUSMAX   ,NUSTTYP  ,&
 & USTRET  
USE YOMDIM   , ONLY : NDGLG    ,NDLON    ,&
 & NFLEVG   ,NFAUX    ,NFC2D    ,NPROMA   ,&
 & NPPM     ,&
 & NPROMB   ,NPROMC   ,&
 & NVARMAX  ,NMSMAX   ,&
 & NSMAX    ,NSMIN    ,&
 & NCMAX    ,NTCMAX   ,NMTCMAX  ,&
 & NDGUNG   ,NDGUXG   ,NDLUNG   ,&
 & NDLUXG   ,NXMAX    ,NTMAX    ,&
 & NFPPYX   ,NFPPYE   ,NRLEVX   ,LVOR     ,&
 & LADER    ,LUVDER   ,LSPT    ,&
 & NUNDEFLD , &
 & LOPTPROMA  
USE YOMLUN   , ONLY : NULOUT   ,NULNAM   ,NULERR
USE YOMSLPHY , ONLY : LSLPHY   ,NVTEND
USE YOMCT0   , ONLY : NCONF    ,NSTOP    ,LARPEGEF ,&
 & LSLAG    ,LFPOS    ,LFPART2  ,LSPRT   ,&
 & LNHDYN   ,LCANARI  ,LELAM    ,LVERCOR  ,LPC_FULL ,LSFORC
USE YOMCT0B  , ONLY : LECMWF
USE YOMNMIA  , ONLY : NLEX     ,NVMOD    ,&
 & LNMIRQ   ,&
 & LRPIMP   ,LNPROJ   ,LCONMO   ,LCOIMP   ,&
 & LCOTYGR  
USE YOMDPHY  , ONLY : NGP      ,NGPP     ,NVPD     ,&
 & NVOC     ,NVSO     ,NVEG     ,NVSC     ,NVSG     ,&
 & NVRS     ,NVWV     ,NVXP     ,NVXP2    ,NCOC     ,&
 & NCSS     ,NCSV     ,NCSN     ,NCWV     ,NCXP     ,&
 & NCSI     ,NCSNEC   ,NTILES   ,&
 & NVSF     ,NVCLIP   ,NVCLIV   ,NVCLIN   ,&
 & NVCLIH   ,NVCLIA   ,NVCLIG   ,NVCLIU   ,NVRADF   ,&
 & NVEXTR   ,NVXTR2   ,NVDIAG   ,NCRADF   ,NCEXTR   ,&
 & NVCLIX   ,NVCLIS   ,NTOZ1D   ,NVO3ABC  ,NVRMOON  ,&
 & NTOZ2D   ,NTOZ3D   ,NTSSG    ,NTVG     ,&
 & NLOA     ,NLOE     ,NVEXTRDYN,&
 & NPH0     ,NPH9     ,NPHS     ,NVCAN  
USE YOMVAR   , ONLY : LJC      ,LJCNMI   ,LJCNMTL  , LMODERR
USE YOMMCC   , ONLY : N923     ,LMCC01   ,LMCC02   ,LMCC03   ,&
 & LMCC04   ,LMCCEC   ,LMCCIEC ,LMCCICEIC,LMCC12   ,LMCC19   ,&
 & LN923    ,NOACOMM  ,LMCC05  ,NFRCPL
USE YOMPHY   , ONLY : LMPHYS   ,LNEIGE   ,LGWDC    ,LNEBCO   ,&
 & LNEBN    ,LNEBT    ,LOZONE   ,LRAYFM   ,LRAYFM15 ,&
 & LSNV     ,LSOLV    ,LFGEL    ,LNEBR    ,LVGSN    ,&
 & LRRGUST  ,LO3ABC   ,LRAYLU   ,CGMIXLEN ,LPROCLD
USE YOMARPHY , ONLY : LMPA , LMSE, LUSECHEM, LRDUST, LORILAM
USE YOMPHYDS , ONLY : JPVOC    ,JPVSO    ,JPVEG    ,JPVSC    ,&
 & JPVSG    ,JPVRS    ,JPVXP    ,JPCOC    ,JPCSV    ,&
 & JPCSN    ,JPCXP    ,JPCSS    ,JPVSF    ,JPVCLIP  ,&
 & JPVDIAG  ,JPVCLIU  ,JPCAN    ,JPVCLIA
USE YOEPHY   , ONLY : LEPHYS   ,LEPCLD   ,LEO3CH
USE YOMINI   , ONLY : NEINI
USE YOMFPC
USE YOMFPG   , ONLY : NFPMAX
USE YOMVRTL  , ONLY : L131TL
USE YOMNUD   , ONLY : NFNUDG   ,LNUDG    ,LNUDRM   ,LNUDSD   ,&
 & LNUDSM   ,LNUDST  ,&
 & LNDRIV   ,LNUDTG   ,LNUDQG   ,LNUDUG   ,LNUDVG   ,LNUDPG
USE YOMGEM   , ONLY :        NSTTYP   ,NHTYP    ,&
 & REFLCAPE ,REFLKUO  ,REFLRHC        ,&
 & RMUCEN   ,RLOCEN   ,RSTRET   ,RNLGINC  
USE MODEL_ERROR, ONLY: NTYPE_MODERR, NDIM_MODERR, NSERR, LMODERR_PERIODIC, &
                     & LBGMODERR, ALPHAQ, WEAK4D_INTERV, TSTEP_ERR, NPRTMODERR
USE YOMJQ    , ONLY : LJQVCOR, LJQHCOR, LJQZERO
USE YOMDYNA  , ONLY : LSLHD
USE YHLOPTION, ONLY : LHL
USE YOM_YGFL , ONLY : YQ_NL,YI_NL,YL_NL,YS_NL,YR_NL,YG_NL,YTKE_NL,&
  & YA_NL,YO3_NL,YEXT_NL,NGFL_EXT,YCPF_NL,YSPF_NL,&
  & JPAERO,NAERO,YAERO_NL,YSRC_NL, YCVGQ_NL, NGHG, NGRG,&
  & YSDSAT_NL,YCVV_NL,&
  & JPFORC,NGFL_FORC,YFORC_NL,&
  & JPEZDIAG,NGFL_EZDIAG,YEZDIAG_NL,&
  & JPGFL,JPNAMED_GFL,YQVA_NL
USE YOMNSV   , ONLY : NSV_CHEMBEG, NSV_CHEMEND, NSV_DSTBEG, NSV_DSTEND, &
 &                    NSV_AERBEG, NSV_AEREND
USE YOMCVER  , ONLY : LVSPLIP
USE YOPHNC   , ONLY : LENCLD2


USE GOMS     , ONLY : NUSE_ECCI

#ifdef DOC

!**** *SUDIM1 * - Setting up of the dimensioning of the model

!     Purpose.
!     --------
!           Initialization of YOMDIM, and some prints
!**   Interface.
!     ----------
!        *CALL* *SUDIM1*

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
!      Modified 93-??-?? by L. Labbe : Dim. for GT0    (add orography)
!                                      Dim. for GT0BUF (add orography)
!                                      Dim. for YOMGC5 (trajectory orogra
!      Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by
!      Modified by R. El Khatib : 93-05-06 Set-up through command line
!      Modified by M. Hamrud    : 93-07-05 Make use of above for ECMWF
!      Modified by C. Temperton : 93-11-01 Specification of NXMAX
!      Modified by R. Buizza    : 93-12-01 Set up to run conf 601
!      Modified by C. Temperton : 94-01-13 Fix for T21 diabatic NMI
!      Modified by D. Giard     : 94-02-08 corrections, set-up of NXTIDE
!      Modified by R. EL Khatib : 94-03-03 Full-POS implementation
!      Modified by M. Deque     : 94-09-05 Aerosols
!      K. YESSAD (APRIL 1994)   : Unified horizontal diffusion scheme.
!      Modified by C. Temperton : 94-05-18 Spectral RT option
!      Modified by M. Hamrud    : 94-04-09 Upper air gridpoint fields
!      Modified by R. EL Khatib : 94-03-03 More Full-POS implementation
!      Modified by C. Temperton : 94-05-18 Spectral RT option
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
!      Modified by R. EL Khatib : 96-05-13 NDLSUR/NDSUR1 for under-linear grid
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
!      Modified by J.M. Piriou  : 97-12-22
!       - dimensioning NVCLIN after NAMDIM read.
!      Modified by J.M. Piriou  : 97-12-23
!       - dimensioning NVCLIN independent from LNOINI.
!      Modified by M. Deque     : 98-02-20 NVCLIN when LNEBR AND LNEBCO
!      Modified by M. Janiskova : 98-11-18 dimensioning for MF conf.131,401,501
!                               : 99-02-21 specified variables for rad.coef.
!      Modified by V. Lorant    : 98-08-05 NVCLIN whith mixing length
!                                 NVCLIS variables stored as 1d fields (NTOZ1D)
!      Modified by T. Bergot    : 98-08 dimensioning for conf 601 MF.
!      Modified by K. YESSAD    : 98-08-07 rewrite the computation of NG3D9 and
!        NG2D9 in a more readable way for 3D and 2D models, make this part of
!        code consistent with the number of t-dt variables read/written in
!        SC2RDT9/SC2WRT9 (and probably correct some bugs).
!      Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!        - removal of LRPOLE in YOMCT0.
!        - removal of code under LRPOLE.
!      Modified by R. El Khatib : 98-08-31 Adiabatic pp.
!      Modified by Z. Bencetic Klaic: 98-10-20
!       - switch for ozone coefficients (LOZSP);
!      Modified by R. El Khatib : 98-11-03
!       - IPROM2 in namelist replaces NPROMA if fullpos LFPART2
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
!      R. El Khatib : 00-01-28
!       - Fix to enable in-line fullpos + any initialisation witout integration
!      Modified by K. YESSAD : 00-08-21 relaxation of thin layer hypothesis.
!      R. El Khatib : 00-0-31 NAFPOS initialization moved from SUAFPDS.
!      Modified by D. Giard     : 00-09-12 cleaning old 923
!      Modified by D. Giard     : 00-09-25 bugfix for 923-DM (NFAUX)
!      Modified by D. Giard     : 00-10-25 Snow & Vegetation (NVCLIV=10,LVGSN)
!      Modified by E. Holm      : 00-11-28
!       - Heterogeneous chemistry coefficient added (NVCLIS=8)
!      Modified by E. Bazile    : 00-12-12 NVRS=4 by default.
!      Modified 01-07-10 by K. YESSAD: relaxation of thin layer hyp for SL2TL.
!      R. El Khatib : 01-08-07 Pruning options
!      Modified by M. Hamrud    : 01-03-25 Split in two
!      Modified 01-11-27 by S. ABDALLA: NCWV increased from 3 to 8
!                               (Charnock, U10, V10, Q2m, MSL, SKT, ice?, Zi/L)
!      Modified by R. El khatib : 01-10-23
!       - quick&dirty fix for fullpos after split in two
!      Modified by Y.Bouteloup  : 02-03-29
!       - xxO3ABC => climatological ozone profiles
!      Modified by F. Bouyssel  : 02-06-25 introduction of NVCLIH
!      Modified by K. YESSAD    : 02-10-23
!       - Allow NTCMAX=NDLON/2.
!       - replace SUDIM by SUDIM1 in all prints.
!       - print all error diagnostics on NULERR.
!      Modified by P.Smolikova  : 02-09-30 option NVDVAR=4 for d4 in NH
!      R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!      Modified by JJMorcrette 02-09-30 ECMWF PAR, UV, CAPE
!      Modified by C. Moussy   03-10-01:
!       - Initialisation YxNL%LCOUPLING, YEXT_NL(JGFL)%LCOUPLING
!      Modified by F. Vana      : 03-08-20 LUVDER = .true. when SLHD
!      Modified by M. Tudor     : 03-10-06 
!       - MF part of NVCLIN removed, NVCLIH modified
!      Modified 03-11-01 by J. Bidlot: NCWV decreased from 8 to 5
!                                      (Charnock, U10, V10, air density, Zi/L)
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!      Modified by M. Tudor     : 03-10-17 
!       - moved 3D variables from NVCLIH to GFL
!      Modified by P. Marquet   : 02-07-17 add VCLIA for aerosol files
!      Modified by Y. Seity     : 04-11-18 add AROME GFL 
!      Modified by C. Temperton : 04-01-30 Fix for shallow water equations
!        M.Hortal      01-Dec-2003 NVEXTRDYN: Extra-fields coming from dynamics
!      Modified by A. Tompkins: 11-02-04 Added 2 to NVDIAG for new TCLW,TCIW
!        G. Radnoti    12-Aug-2004 LUVDER=T in nconf=131 when LJC
!        Y.Tremolet    27-Jul-2004 Model error setup
!        D.Tan         14-Mar-2005 Aeolus setup (under PILOT)
!        A. Untch      March 2005: Aerosols in GFL 
!         20-Feb-2005 J. Vivoda     3TL Eul PC scheme, GWADV scheme for PC_FULL
!      Modified by G. Hello : 05-04-25 lground option (ee927 for arome + surfex)
!        May-2005    C. Payan   : default (and if LECMWF) NUSE_ECCI values
!                                  modification by namdim
!        Oct-2005    Y. Bouteloup : Introduce YCVGQ  
!                                  (Moisture convergence for French physics)
!      Modified by A. Alias : 31-08-05 GMGEC/EAC modif. (M. Deque grid point nudging)
!      Modified by A. Alias : 10-03-06 correct value of NVCLIU if LNUDPG
!      Modified by A. Alias : 20-03-06 default for YSDSAT and YCVV
!                  
!     ----------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER(KIND=JPIM) :: INVTL, IUNDGLG, IVCLIH
INTEGER(KIND=JPIM),SAVE :: IPROM2
INTEGER(KIND=JPIM) :: INS_ZON,JGFL

LOGICAL :: LLCON, LLNMI
LOGICAL :: LLCOMPUTE_CVGQ
 
CHARACTER(LEN=15), DIMENSION(JPGFL) :: CLNAME

REAL(KIND=JPRB) :: ZDGL,ZDLON,ZEPS,ZNCS,ZSEUIL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "namdim.h"
#include "namgfl.h"
#include "namdphy.h"
#include "nammcc.h"
#include "namgem.h"
#include "namfpc.h"
#include "nammoderr.h"

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "posnam.intfb.h"
#include "sudimo.intfb.h"
#include "suncmax.intfb.h"
#include "aroini_nsv0.h"


!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUDIM1',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------
!*       0. DEFINE SOME THRESHOLDS.
!        --------------------------

ZSEUIL=1.E-13_JPRB
ZEPS=1.E-12_JPRB

!     ------------------------------------------------------------------
!*       1. SET DEFAULT VALUES AND MODIFY THEM.
!           -----------------------------------

!*       1.1 SET DEFAULT VALUES.

!        1.1.1 Set implicit default values for items other than GFL attributes

NDGLG =32
NDLON =64
NFLEVG=19
NSMAX =21
NCMAX = 1
NTMAX = 1
NTCMAX= MIN(6,NSMAX)

NPROMA=67
NPROMB=0
NPROMC=0
NDGUNG= 1
NDGUXG= NDGLG
NDLUNG= 1
NDLUXG= NDLON

NRLEVX=200000

NGHG=0
NGRG=0
NAERO=0
NGFL_FORC=0
NGFL_EZDIAG=0
NGFL_EXT=0
NFAUX =0
!      the following NFPPYX is not adjustable, for this see NFPPYE, so
!      dont change it, thanks (no big arrays are dimensioned with NFPPYX
NFPPYX=JPFPPYX
NFPPYE = 0
NPPM=4

NFC2D=1

NMSMAX = NSMAX
NTCMAX= MIN(NTCMAX,NMSMAX)
NSMIN = 21
NXMAX = 1

NPH0=1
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
NCSI=0
NCSNEC=0
NCWV=0
NCXP=0
NTILES=0
NTVG=0
NLOA=0
NLOE=0
NVSF=7
NVCLIP=0
NVCLIV=8
NVCLIN=3
NVCLIH=0
NVCLIA=0
NVCLIG=0
NVCLIU=0
NVO3ABC=0
IF (LO3ABC) THEN
  NVO3ABC=3
ENDIF   
NVRMOON=0
IF (LMPHYS.AND.LRAYLU.AND.(LRAYFM.OR.LRAYFM15)) THEN
  NVRMOON=1
ENDIF   
IF(LNUDG) THEN
! SORRY, WE NEED THE ACTUAL NFLEVG AT THIS POINT WHEN GRID POINT NUDGING
  CALL POSNAM(NULNAM,'NAMDIM')
  READ       (NULNAM, NAMDIM)
  IF(LNUDST)NVCLIU=NVCLIU+1
  IF(LNUDSM)NVCLIU=NVCLIU+1
  IF(LNUDRM)NVCLIU=NVCLIU+1
  IF(LNUDSD)NVCLIU=NVCLIU+1
  IF(LNUDTG)NVCLIU=NVCLIU+NFLEVG
  IF(LNUDQG)NVCLIU=NVCLIU+NFLEVG
  IF(LNUDUG)NVCLIU=NVCLIU+NFLEVG
  IF(LNUDVG)NVCLIU=NVCLIU+NFLEVG
  IF(LNUDPG)NVCLIU=NVCLIU+1
  NVCLIU=NVCLIU*NFNUDG
ENDIF
NVCLIX=0
NVRADF=0
NVEXTR=0
NVEXTRDYN=0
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

!   Flexible EC-variables. Defaults
NUSE_ECCI=0

LLCON= LCONMO .OR. LCOIMP .OR. LCOTYGR
LLNMI= LNMIRQ .OR. LNPROJ .OR. LLCON .OR.&
 & ( NCONF == 131 .AND.(LJCNMI .OR. LJCNMTL ) )  

! Set default for index to be used for unused/undefined fields
NUNDEFLD=-99999999

NFPCLI=0

!        1.1.2a Set implicit default values for GFL attributes
!               (other than "aero" and "ext").

! ky: I think that each attribute setup would be better to be put in a
!     specific routine, for example SUDEF_GFLATTR_LGP for LGP,
!     SUDEF_GFLATTR_NREQIN for NREQIN, etc...

! * Default for attribute LGP
!   (some of them will be readjusted after some namelists reading).
IF (LECMWF) THEN
  IF(ANY(SPREAD(NCONF,1,3) == (/1,601,801/))) THEN
    ! ky: this must be checked by ECMWF
    !     (I am not sure for ozon)
    YQ_NL%LGP = .TRUE.
    YL_NL%LGP = .TRUE.
    YI_NL%LGP = .TRUE.
    YS_NL%LGP = .FALSE.
    YR_NL%LGP = .FALSE.
    YG_NL%LGP = .FALSE.
    YTKE_NL%LGP = .FALSE.
    YA_NL%LGP = .TRUE.
    YSRC_NL%LGP= .FALSE.
    YO3_NL%LGP= .TRUE.
    YCPF_NL%LGP= .FALSE.
    YSPF_NL%LGP= .FALSE.
    YCVGQ_NL%LGP= .FALSE.
    YQVA_NL%LGP= .FALSE.
    YSDSAT_NL%LGP= .FALSE.
    YCVV_NL%LGP= .FALSE.
  ELSE
    ! ky: this must be checked by ECMWF
    !     (I am not sure that the same thing is done as for conf 1).
    YQ_NL%LGP = .TRUE.
    YL_NL%LGP = .TRUE.
    YI_NL%LGP = .TRUE.
    YS_NL%LGP = .FALSE.
    YR_NL%LGP = .FALSE.
    YG_NL%LGP = .FALSE.
    YTKE_NL%LGP = .FALSE.
    YA_NL%LGP = .TRUE.
    YSRC_NL%LGP= .FALSE.
    YO3_NL%LGP= .TRUE.
    YCPF_NL%LGP= .FALSE.
    YSPF_NL%LGP= .FALSE.
    YCVGQ_NL%LGP= .FALSE.
    YQVA_NL%LGP= .FALSE.
    YSDSAT_NL%LGP= .FALSE.
    YCVV_NL%LGP= .FALSE.
  ENDIF
ELSEIF ((.NOT.LECMWF).AND. LMPA) THEN
  YQ_NL%LGP = .TRUE.
  YL_NL%LGP = .TRUE.
  YI_NL%LGP = .TRUE.
  YS_NL%LGP = .TRUE.
  YR_NL%LGP = .TRUE.
  YG_NL%LGP = .TRUE.
  YTKE_NL%LGP = .TRUE.
  YA_NL%LGP = .TRUE.
  YSRC_NL%LGP= .TRUE.
  YO3_NL%LGP= .FALSE.
  YCPF_NL%LGP= .FALSE.
  YSPF_NL%LGP= .FALSE.
  YCVGQ_NL%LGP= .FALSE.
  YQVA_NL%LGP= .FALSE.
  YSDSAT_NL%LGP= .FALSE.
  YCVV_NL%LGP= .FALSE.
ELSE
  YQ_NL%LGP = .FALSE.
  YL_NL%LGP = .FALSE.
  YI_NL%LGP = .FALSE.
  YS_NL%LGP = .FALSE.
  YR_NL%LGP = .FALSE.
  YG_NL%LGP = .FALSE.
  YTKE_NL%LGP = .FALSE.
  YA_NL%LGP = .FALSE.
  YSRC_NL%LGP= .FALSE.
  YO3_NL%LGP= .FALSE.
  YCPF_NL%LGP= .FALSE.
  YSPF_NL%LGP= .FALSE.
  YCVGQ_NL%LGP= .FALSE.
  YQVA_NL%LGP= .FALSE.
  YSDSAT_NL%LGP= .FALSE.
  YCVV_NL%LGP= .FALSE.
ENDIF

! * Default for attribute LSP
!   (some of them will be readjusted after some namelists reading).
IF (LECMWF) THEN
  IF(ANY(SPREAD(NCONF,1,3) == (/1,601,801/))) THEN
    ! ky: this must be checked by ECMWF
    !     (I am not sure for ozon)
    YQ_NL%LSP = .FALSE.
    YL_NL%LSP = .FALSE.
    YI_NL%LSP = .FALSE.
    YS_NL%LSP = .FALSE.
    YR_NL%LSP = .FALSE.
    YG_NL%LSP = .FALSE.
    YTKE_NL%LSP = .FALSE.
    YA_NL%LSP = .FALSE.
    YSRC_NL%LSP= .FALSE.
    YO3_NL%LSP= .FALSE.
    YCPF_NL%LSP= .FALSE.
    YSPF_NL%LSP= .FALSE.
    YCVGQ_NL%LSP= .FALSE.
    YQVA_NL%LSP= .FALSE.
    YSDSAT_NL%LSP= .FALSE.
    YCVV_NL%LSP= .FALSE.
  ELSE
    ! ky: this must be checked by ECMWF
    !     (I am not sure that the same thing is done as for conf 1).
    YQ_NL%LSP = .FALSE.
    YL_NL%LSP = .FALSE.
    YI_NL%LSP = .FALSE.
    YS_NL%LSP = .FALSE.
    YR_NL%LSP = .FALSE.
    YG_NL%LSP = .FALSE.
    YTKE_NL%LSP = .FALSE.
    YA_NL%LSP = .FALSE.
    YSRC_NL%LSP= .FALSE.
    YO3_NL%LSP= .FALSE.
    YCPF_NL%LSP= .FALSE.
    YSPF_NL%LSP= .FALSE.
    YCVGQ_NL%LSP= .FALSE.
    YQVA_NL%LSP= .FALSE.
    YSDSAT_NL%LSP= .FALSE.
    YCVV_NL%LSP= .FALSE.
  ENDIF
ELSEIF ((.NOT.LECMWF).AND. LMPA) THEN
  YQ_NL%LSP = .FALSE.
  YL_NL%LSP = .FALSE.
  YI_NL%LSP = .FALSE.
  YS_NL%LSP = .FALSE.
  YR_NL%LSP = .FALSE.
  YG_NL%LSP = .FALSE.
  YTKE_NL%LSP = .FALSE.
  YA_NL%LSP = .FALSE.
  YSRC_NL%LSP= .FALSE.
  YO3_NL%LSP= .FALSE.
  YCPF_NL%LSP= .FALSE.
  YSPF_NL%LSP= .FALSE.
  YCVGQ_NL%LSP= .FALSE.
  YQVA_NL%LSP= .FALSE.
  YSDSAT_NL%LSP= .FALSE.
  YCVV_NL%LSP= .FALSE.
ELSE
  YQ_NL%LSP = .TRUE.
  YL_NL%LSP = .FALSE.
  YI_NL%LSP = .FALSE.
  YS_NL%LSP = .FALSE.
  YR_NL%LSP = .FALSE.
  YG_NL%LSP = .FALSE.
  YTKE_NL%LSP = .FALSE.
  YA_NL%LSP = .FALSE.
  YSRC_NL%LSP= .FALSE.
  YO3_NL%LSP= .FALSE.
  YCPF_NL%LSP= .FALSE.
  YSPF_NL%LSP= .FALSE.
  YCVGQ_NL%LSP= .FALSE.
  YQVA_NL%LSP= .FALSE.
  YSDSAT_NL%LSP= .FALSE.
  YCVV_NL%LSP= .FALSE.
ENDIF

! * Default for attribute NREQIN and REFVALI
!   REFVALI is given only when NREQIN=-1
IF (ANY(SPREAD(NCONF,1,3) == (/1,601,801/))) THEN
  IF (LECMWF) THEN
    ! ky: this must be checked by ECMWF
    YQ_NL%NREQIN = 1
    YL_NL%NREQIN = 1
    YI_NL%NREQIN = 1
    YS_NL%NREQIN = 0
    YR_NL%NREQIN = 0
    YG_NL%NREQIN = 0
    YTKE_NL%NREQIN = 0
    YA_NL%NREQIN = 1
    YSRC_NL%NREQIN= 0
    YO3_NL%NREQIN= 1
    YCPF_NL%NREQIN= 0
    YSPF_NL%NREQIN= 0
    YCVGQ_NL%NREQIN= 0
    YQVA_NL%NREQIN= 0
    YSDSAT_NL%NREQIN= 0
    YCVV_NL%NREQIN= 0
  ELSEIF ((.NOT.LECMWF).AND. LMPA) THEN
    YQ_NL%NREQIN = 1
    YL_NL%NREQIN = 1
    YI_NL%NREQIN = 1
    YS_NL%NREQIN = 1
    YR_NL%NREQIN = 1
    YG_NL%NREQIN = 1
    YTKE_NL%NREQIN = -1
    YTKE_NL%REFVALI = 0.000001_JPRB
    YA_NL%NREQIN = -1
    YA_NL%REFVALI = 0.0_JPRB
    YSRC_NL%NREQIN= -1
    YSRC_NL%REFVALI = 0.0_JPRB
    YO3_NL%NREQIN= 0
    YCPF_NL%NREQIN= 0
    YSPF_NL%NREQIN= 0
    YCVGQ_NL%NREQIN= 0
    YQVA_NL%NREQIN= 0
    YSDSAT_NL%NREQIN= 0
    YCVV_NL%NREQIN= 0
  ELSE
    YQ_NL%NREQIN = 1
    YL_NL%NREQIN = 0
    YI_NL%NREQIN = 0
    YS_NL%NREQIN = 0
    YR_NL%NREQIN = 0
    YG_NL%NREQIN = 0
    YTKE_NL%NREQIN = 0
    YA_NL%NREQIN = 0
    YSRC_NL%NREQIN= 0
    YO3_NL%NREQIN= 0
    YCPF_NL%NREQIN= 0
    YSPF_NL%NREQIN= 0
    YCVGQ_NL%NREQIN= 0
    YQVA_NL%NREQIN= 0
    YSDSAT_NL%NREQIN= 0
    YCVV_NL%NREQIN= 0
  ENDIF
ELSE
  YQ_NL%NREQIN = 1
  YL_NL%NREQIN = 0
  YI_NL%NREQIN = 0
  YS_NL%NREQIN = 0
  YR_NL%NREQIN = 0
  YG_NL%NREQIN = 0
  YTKE_NL%NREQIN = 0
  YA_NL%NREQIN = 0
  YSRC_NL%NREQIN= 0
  YO3_NL%NREQIN= 0
  YCPF_NL%NREQIN= 0
  YSPF_NL%NREQIN= 0
  YCVGQ_NL%NREQIN= 0
  YQVA_NL%NREQIN= 0
  YSDSAT_NL%NREQIN= 0
  YCVV_NL%NREQIN= 0
ENDIF

! * Default for attribute LREQOUT
!   ky: I don't know exactly what to do for conf other than 1,601,801.
!       Currently I assume that we write on files the same GFL as
!       for conf 1, even if there are not read on initial files.
IF (LECMWF) THEN
  ! ky: this must be checked by ECMWF
  YQ_NL%LREQOUT = .TRUE.
  YL_NL%LREQOUT = .TRUE.
  YI_NL%LREQOUT = .TRUE.
  YS_NL%LREQOUT = .FALSE.
  YR_NL%LREQOUT = .FALSE.
  YG_NL%LREQOUT = .FALSE.
  YTKE_NL%LREQOUT = .FALSE.
  YA_NL%LREQOUT = .TRUE.
  YSRC_NL%LREQOUT= .FALSE.
  YO3_NL%LREQOUT= .TRUE.
  YCPF_NL%LREQOUT= .FALSE.
  YSPF_NL%LREQOUT= .FALSE.
  YCVGQ_NL%LREQOUT= .FALSE.
  YQVA_NL%LREQOUT= .FALSE.
  YSDSAT_NL%LREQOUT= .FALSE.
  YCVV_NL%LREQOUT= .FALSE.
ELSEIF ((.NOT.LECMWF).AND. LMPA) THEN
  YQ_NL%LREQOUT = .TRUE.
  YL_NL%LREQOUT = .TRUE.
  YI_NL%LREQOUT = .TRUE.
  YS_NL%LREQOUT = .TRUE.
  YR_NL%LREQOUT = .TRUE.
  YG_NL%LREQOUT = .TRUE.
  YTKE_NL%LREQOUT = .TRUE.
  YA_NL%LREQOUT = .TRUE.
  YSRC_NL%LREQOUT= .FALSE.
  YO3_NL%LREQOUT= .FALSE.
  YCPF_NL%LREQOUT= .FALSE.
  YSPF_NL%LREQOUT= .FALSE.
  YCVGQ_NL%LREQOUT= .FALSE.
  YQVA_NL%LREQOUT= .FALSE.
  YSDSAT_NL%LREQOUT= .FALSE.
  YCVV_NL%LREQOUT= .FALSE.
ELSE
  YQ_NL%LREQOUT = .TRUE.
  YL_NL%LREQOUT = .FALSE.
  YI_NL%LREQOUT = .FALSE.
  YS_NL%LREQOUT = .FALSE.
  YR_NL%LREQOUT = .FALSE.
  YG_NL%LREQOUT = .FALSE.
  YTKE_NL%LREQOUT = .FALSE.
  YA_NL%LREQOUT = .FALSE.
  YSRC_NL%LREQOUT= .FALSE.
  YO3_NL%LREQOUT= .FALSE.
  YCPF_NL%LREQOUT= .FALSE.
  YSPF_NL%LREQOUT= .FALSE.
  YCVGQ_NL%LREQOUT= .FALSE.
  YQVA_NL%LREQOUT= .FALSE.
  YSDSAT_NL%LREQOUT= .FALSE.
  YCVV_NL%LREQOUT= .FALSE.
ENDIF

! * Default for attribute LGPINGP
IF (ANY(SPREAD(NCONF,1,3) == (/1,601,801/))) THEN
  YQ_NL%LGPINGP = .TRUE.
  YL_NL%LGPINGP = .FALSE.
  YI_NL%LGPINGP = .FALSE.
  YS_NL%LGPINGP = .FALSE.
  YR_NL%LGPINGP = .FALSE.
  YG_NL%LGPINGP = .FALSE.
  YTKE_NL%LGPINGP = .FALSE.
  YA_NL%LGPINGP = .FALSE.
  YSRC_NL%LGPINGP= .FALSE.
  YO3_NL%LGPINGP = .TRUE.
  YCPF_NL%LGPINGP= .FALSE.
  YSPF_NL%LGPINGP= .FALSE.
  YCVGQ_NL%LGPINGP= .FALSE.
  YQVA_NL%LGPINGP= .FALSE.
  YSDSAT_NL%LGPINGP= .FALSE.
  YCVV_NL%LGPINGP= .FALSE.
ELSE
  YQ_NL%LGPINGP = .FALSE.
  YL_NL%LGPINGP = .FALSE.
  YI_NL%LGPINGP = .FALSE.
  YS_NL%LGPINGP = .FALSE.
  YR_NL%LGPINGP = .FALSE.
  YG_NL%LGPINGP = .FALSE.
  YTKE_NL%LGPINGP = .FALSE.
  YA_NL%LGPINGP = .FALSE.
  YSRC_NL%LGPINGP= .FALSE.
  YO3_NL%LGPINGP = .FALSE.
  YCPF_NL%LGPINGP= .FALSE.
  YSPF_NL%LGPINGP= .FALSE.
  YCVGQ_NL%LGPINGP= .FALSE.
  YQVA_NL%LGPINGP= .FALSE.
  YSDSAT_NL%LGPINGP= .FALSE.
  YCVV_NL%LGPINGP= .FALSE.
ENDIF

! * Default for attribute LTRAJIO
IF (LECMWF) THEN
  YQ_NL%LTRAJIO = .TRUE.
  YL_NL%LTRAJIO = .FALSE.
  YI_NL%LTRAJIO = .FALSE.
  YS_NL%LTRAJIO = .FALSE.
  YR_NL%LTRAJIO = .FALSE.
  YG_NL%LTRAJIO = .FALSE.
  YTKE_NL%LTRAJIO = .FALSE.
  YA_NL%LTRAJIO = .FALSE.
  YSRC_NL%LTRAJIO = .FALSE.
  YO3_NL%LTRAJIO= .TRUE.
  YCPF_NL%LTRAJIO= .FALSE.
  YSPF_NL%LTRAJIO= .FALSE.
  YCVGQ_NL%LTRAJIO= .FALSE.
  YQVA_NL%LTRAJIO= .FALSE.

  YSDSAT_NL%LTRAJIO= .FALSE.
  YCVV_NL%LTRAJIO= .FALSE.
ELSE
  YQ_NL%LTRAJIO = .FALSE.
  YL_NL%LTRAJIO = .FALSE.
  YI_NL%LTRAJIO = .FALSE.
  YS_NL%LTRAJIO = .FALSE.
  YR_NL%LTRAJIO = .FALSE.
  YG_NL%LTRAJIO = .FALSE.
  YTKE_NL%LTRAJIO = .FALSE.
  YA_NL%LTRAJIO = .FALSE.
  YSRC_NL%LTRAJIO = .FALSE.
  YO3_NL%LTRAJIO= .FALSE.
  YCPF_NL%LTRAJIO= .FALSE.
  YSPF_NL%LTRAJIO= .FALSE.
  YCVGQ_NL%LTRAJIO= .FALSE.
  YQVA_NL%LTRAJIO= .FALSE.
  YSDSAT_NL%LTRAJIO= .FALSE.
  YCVV_NL%LTRAJIO= .FALSE.
ENDIF

! * Default for attribute LADV
IF (LECMWF) THEN
  IF (LSLAG) THEN
    YQ_NL%LADV = .TRUE.
    YL_NL%LADV = .TRUE.
    YI_NL%LADV = .TRUE.
    YS_NL%LADV = .FALSE.
    YR_NL%LADV = .FALSE.
    YG_NL%LADV = .FALSE.
    YTKE_NL%LADV = .FALSE.
    YA_NL%LADV = .TRUE.
    YSRC_NL%LADV= .FALSE.
    YO3_NL%LADV = .TRUE.
    YCPF_NL%LADV= .FALSE.
    YSPF_NL%LADV= .FALSE.
    YCVGQ_NL%LADV= .FALSE.
    YQVA_NL%LADV= .FALSE.
    YSDSAT_NL%LADV= .FALSE.
    YCVV_NL%LADV= .FALSE.
  ELSE
    YQ_NL%LADV = .TRUE.
    YL_NL%LADV = .FALSE.
    YI_NL%LADV = .FALSE.
    YS_NL%LADV = .FALSE.
    YR_NL%LADV = .FALSE.
    YG_NL%LADV = .FALSE.
    YTKE_NL%LADV = .FALSE.
    YA_NL%LADV = .FALSE.
    YSRC_NL%LADV= .FALSE.
    YO3_NL%LADV = .FALSE.
    YCPF_NL%LADV= .FALSE.
    YSPF_NL%LADV= .FALSE.
    YCVGQ_NL%LADV= .FALSE.
    YQVA_NL%LADV= .FALSE.
    YSDSAT_NL%LADV= .FALSE.
    YCVV_NL%LADV= .FALSE.
  ENDIF
  IF (LENCLD2 .AND. .NOT.LEPCLD) THEN
    YQ_NL%LADV = .TRUE.
    YL_NL%LADV = .FALSE.
    YI_NL%LADV = .FALSE.
    YS_NL%LADV = .FALSE.
    YR_NL%LADV = .FALSE.
    YG_NL%LADV = .FALSE.
    YTKE_NL%LADV = .FALSE.
    YA_NL%LADV = .FALSE.
    YSRC_NL%LADV= .FALSE.
    YO3_NL%LADV = LSLAG
    YCPF_NL%LADV= .FALSE.
    YSPF_NL%LADV= .FALSE.
    YCVGQ_NL%LADV= .FALSE.
    YQVA_NL%LADV= .FALSE.
    YSDSAT_NL%LADV= .FALSE.
    YCVV_NL%LADV= .FALSE.
  ENDIF
ELSEIF ((.NOT.LECMWF).AND. LMPA) THEN
  IF (LSLAG) THEN
    YQ_NL%LADV = .TRUE.
    YL_NL%LADV = .TRUE.
    YI_NL%LADV = .TRUE.
    YS_NL%LADV = .TRUE.
    YR_NL%LADV = .TRUE.
    YG_NL%LADV = .TRUE.
    YTKE_NL%LADV = .TRUE.
    YA_NL%LADV = .FALSE.
    YSRC_NL%LADV= .FALSE.
    YO3_NL%LADV = .FALSE.
    YCPF_NL%LADV= .FALSE.
    YSPF_NL%LADV= .FALSE.
    YCVGQ_NL%LADV= .FALSE.
    YQVA_NL%LADV= .FALSE.
    YSDSAT_NL%LADV= .FALSE.
    YCVV_NL%LADV= .FALSE.
  ELSE
    IF (LSFORC) THEN
      ! * no advection if LSFORC=T
      YQ_NL%LADV = .FALSE.
    ELSEIF((.NOT.LSFORC).AND.LSPRT.AND.YQ_NL%LGP) THEN
      ! * no advection
      YQ_NL%LADV = .FALSE.
    ELSE
      YQ_NL%LADV = .TRUE.
    ENDIF
    YL_NL%LADV = .FALSE.
    YI_NL%LADV = .FALSE.
    YS_NL%LADV = .FALSE.
    YR_NL%LADV = .FALSE.
    YG_NL%LADV = .FALSE.
    YTKE_NL%LADV = .FALSE.
    YA_NL%LADV = .FALSE.
    YSRC_NL%LADV= .FALSE.
    YO3_NL%LADV = .FALSE.
    YCPF_NL%LADV= .FALSE.
    YSPF_NL%LADV= .FALSE.
    YCVGQ_NL%LADV= .FALSE.
    YQVA_NL%LADV= .FALSE.
    YSDSAT_NL%LADV= .FALSE.
    YCVV_NL%LADV= .FALSE.
  ENDIF
ELSE
  IF (LSLAG) THEN
    ! * for the time being attribute is let to .F. for ql,qi,qr,qs
    !   but the diabatic forecast in the MF operational suite now requires .T.
    YQ_NL%LADV = .TRUE.
    YL_NL%LADV = .FALSE.
    YI_NL%LADV = .FALSE.
    YS_NL%LADV = .FALSE.
    YR_NL%LADV = .FALSE.
    YG_NL%LADV = .FALSE.
    YTKE_NL%LADV = .FALSE.
    YA_NL%LADV = .FALSE.
    YSRC_NL%LADV= .FALSE.
    YO3_NL%LADV = .FALSE.
    YCPF_NL%LADV= .FALSE.
    YSPF_NL%LADV= .FALSE.
    YCVGQ_NL%LADV= .FALSE.
    YQVA_NL%LADV= .FALSE.
    YSDSAT_NL%LADV= .FALSE.
    YCVV_NL%LADV= .FALSE.
  ELSE
    IF (LSFORC) THEN
      ! * no advection if LSFORC=T
      YQ_NL%LADV = .FALSE.
    ELSEIF((.NOT.LSFORC).AND.LSPRT.AND.YQ_NL%LGP) THEN
      ! * no advection
      YQ_NL%LADV = .FALSE.
    ELSE
      YQ_NL%LADV = .TRUE.
    ENDIF
    YL_NL%LADV = .FALSE.
    YI_NL%LADV = .FALSE.
    YS_NL%LADV = .FALSE.
    YR_NL%LADV = .FALSE.
    YG_NL%LADV = .FALSE.
    YTKE_NL%LADV = .FALSE.
    YA_NL%LADV = .FALSE.
    YSRC_NL%LADV= .FALSE.
    YO3_NL%LADV = .FALSE.
    YCPF_NL%LADV= .FALSE.
    YSPF_NL%LADV= .FALSE.
    YCVGQ_NL%LADV= .FALSE.
    YQVA_NL%LADV= .FALSE.
    YSDSAT_NL%LADV= .FALSE.
    YCVV_NL%LADV= .FALSE.
  ENDIF
ENDIF

! * Default for attribute LCDERS,LT9,LT1,LT5
!   This value is automatically computed in SUGFL.

! * Default for attribute LPT
YQ_NL%LPT = .TRUE.
YL_NL%LPT = .TRUE.
YI_NL%LPT = .TRUE.
YS_NL%LPT = .TRUE.
YR_NL%LPT = .TRUE.
YG_NL%LPT = .TRUE.
YTKE_NL%LPT = .TRUE.
YA_NL%LPT = .TRUE.
YSRC_NL%LPT = .FALSE.
YO3_NL%LPT= .TRUE.
YCPF_NL%LPT= .FALSE.
YSPF_NL%LPT= .FALSE.
YCVGQ_NL%LPT= .FALSE.
YQVA_NL%LPT= .FALSE.
YSDSAT_NL%LPT= .FALSE.
YCVV_NL%LPT= .FALSE.

! * Default for attribute LPC
YQ_NL%LPC = .TRUE.
YL_NL%LPC = .TRUE.
YI_NL%LPC = .TRUE.
YS_NL%LPC = .TRUE.
YR_NL%LPC = .TRUE.
YG_NL%LPC = .TRUE.
YTKE_NL%LPC = .TRUE.
YA_NL%LPC = .TRUE.
YSRC_NL%LPC = .TRUE.
YO3_NL%LPC= .TRUE.
YCPF_NL%LPC= .TRUE.
YSPF_NL%LPC= .TRUE.
YCVGQ_NL%LPC= .TRUE.
YSDSAT_NL%LPC= .FALSE.
YCVV_NL%LPC= .FALSE.
YQVA_NL%LPC= .FALSE.

! * Default for attribute CNAME,IGRBCODE
!   This value is automatically computed in SUGFL.

! * Default for attribute NCOUPLING and REFVALC
!   REFVALC is given only when NCOUPLING=-1
IF ((.NOT.LECMWF).AND. LMPA) THEN
  ! ky: do we need a specific setup for ALARO?
  IF(LELAM) THEN
    YQ_NL%NCOUPLING = 1
  ELSE
    YQ_NL%NCOUPLING = 0
  ENDIF
  YL_NL%NCOUPLING = 1
  YI_NL%NCOUPLING = 1
  YS_NL%NCOUPLING = 1
  YR_NL%NCOUPLING = 1
  YG_NL%NCOUPLING = 1
  YTKE_NL%NCOUPLING = -1
  YTKE_NL%REFVALC = 0.000001_JPRB
  YA_NL%NCOUPLING = 0
  YSRC_NL%NCOUPLING = 0
  YO3_NL%NCOUPLING = 0
  YCPF_NL%NCOUPLING = 0
  YSPF_NL%NCOUPLING = 0
  YCVGQ_NL%NCOUPLING = 0
  YQVA_NL%NCOUPLING = 0
  YSDSAT_NL%NCOUPLING= 0
  YCVV_NL%NCOUPLING= 0
ELSE
  IF(LELAM) THEN
    YQ_NL%NCOUPLING = 1
  ELSE
    YQ_NL%NCOUPLING = 0
  ENDIF
  YL_NL%NCOUPLING = 0
  YI_NL%NCOUPLING = 0
  YS_NL%NCOUPLING = 0
  YR_NL%NCOUPLING = 0
  YG_NL%NCOUPLING = 0
  YTKE_NL%NCOUPLING = 0
  YA_NL%NCOUPLING = 0
  YSRC_NL%NCOUPLING = 0
  YO3_NL%NCOUPLING = 0
  YCPF_NL%NCOUPLING = 0
  YSPF_NL%NCOUPLING = 0
  YCVGQ_NL%NCOUPLING = 0
  YQVA_NL%NCOUPLING = 0
  YSDSAT_NL%NCOUPLING= 0
  YCVV_NL%NCOUPLING= 0
ENDIF

! * Default for attribute LSLHD
YQ_NL%LSLHD=.FALSE.
YL_NL%LSLHD=.FALSE.
YI_NL%LSLHD=.FALSE.
YS_NL%LSLHD=.FALSE.
YR_NL%LSLHD=.FALSE.
YG_NL%LSLHD=.FALSE.
YTKE_NL%LSLHD=.FALSE.
YA_NL%LSLHD=.FALSE.
YSRC_NL%LSLHD=.FALSE.
YO3_NL%LSLHD=.FALSE.
YCPF_NL%LSLHD=.FALSE.
YSPF_NL%LSLHD=.FALSE.
YCVGQ_NL%LSLHD=.FALSE.
YQVA_NL%LSLHD=.FALSE.
YSDSAT_NL%LSLHD=.FALSE.
YCVV_NL%LSLHD=.FALSE.

! * Default for attribute LVSPLIP
YQ_NL%LVSPLIP=.FALSE.
YL_NL%LVSPLIP=.FALSE.
YI_NL%LVSPLIP=.FALSE.
YS_NL%LVSPLIP=.FALSE.
YR_NL%LVSPLIP=.FALSE.
YG_NL%LVSPLIP=.FALSE.
YTKE_NL%LVSPLIP=.FALSE.
YA_NL%LVSPLIP=.FALSE.
YSRC_NL%LVSPLIP=.FALSE.
YO3_NL%LVSPLIP=.FALSE.
YCPF_NL%LVSPLIP=.FALSE.
YSPF_NL%LVSPLIP=.FALSE.
YCVGQ_NL%LVSPLIP=.FALSE.
YQVA_NL%LVSPLIP=.FALSE.
YSDSAT_NL%LVSPLIP=.FALSE.
YCVV_NL%LVSPLIP=.FALSE.

! * Default for attribute LRSPLINE
YQ_NL%LRSPLINE=.FALSE.
YL_NL%LRSPLINE=.FALSE.
YI_NL%LRSPLINE=.FALSE.
YS_NL%LRSPLINE=.FALSE.
YR_NL%LRSPLINE=.FALSE.
YG_NL%LRSPLINE=.FALSE.
YTKE_NL%LRSPLINE=.FALSE.
YA_NL%LRSPLINE=.FALSE.
YSRC_NL%LRSPLINE=.FALSE.
YO3_NL%LRSPLINE=.FALSE.
YCPF_NL%LRSPLINE=.FALSE.
YSPF_NL%LRSPLINE=.FALSE.
YCVGQ_NL%LRSPLINE=.FALSE.
YQVA_NL%LRSPLINE=.FALSE.
YSDSAT_NL%LRSPLINE=.FALSE.
YCVV_NL%LRSPLINE=.FALSE.

! * Default for attribute LQM
IF (LECMWF) THEN
  ! ky: this must be checked by ECMWF
  YQ_NL%LQM=LSLAG.AND.(NCONF == 1)
  YL_NL%LQM=LSLAG
  YI_NL%LQM=LSLAG
  YS_NL%LQM=.FALSE.
  YR_NL%LQM=.FALSE.
  YG_NL%LQM=.FALSE.
  YTKE_NL%LQM=.FALSE.
  YA_NL%LQM=LSLAG
  YSRC_NL%LQM=.FALSE.
  YO3_NL%LQM=LSLAG
  YCPF_NL%LQM=.FALSE.
  YSPF_NL%LQM=.FALSE.
  YCVGQ_NL%LQM=.FALSE.
  YQVA_NL%LQM=.FALSE.
  YSDSAT_NL%LQM=.FALSE.
  YCVV_NL%LQM=.FALSE.
ELSEIF ((.NOT.LECMWF).AND.LMPA) THEN
  ! * for the time being attribute is let to .F. for active GFL other than q and TKE 
  !   but SL2TL tests done with this case probably require .T. for some of them.
  YQ_NL%LQM=LSLAG
  YL_NL%LQM=.FALSE.
  YI_NL%LQM=.FALSE.
  YS_NL%LQM=.FALSE.
  YR_NL%LQM=.FALSE.
  YG_NL%LQM=.FALSE.
  YTKE_NL%LQM=LSLAG
  YA_NL%LQM=.FALSE.
  YSRC_NL%LQM=.FALSE.
  YO3_NL%LQM=.FALSE.
  YCPF_NL%LQM=.FALSE.
  YSPF_NL%LQM=.FALSE.
  YCVGQ_NL%LQM=.FALSE.
  YQVA_NL%LQM=.FALSE.
  YSDSAT_NL%LQM=.FALSE.
  YCVV_NL%LQM=.FALSE.
ELSE
  ! * for the time being attribute is let to .F. for ql,qi,qr,qs
  !   but the diabatic SL2TL forecast in the MF operational suite now requires .T.
  YQ_NL%LQM=LSLAG.AND.(NCONF == 1 .OR. NCONF == 131)
  YL_NL%LQM=.FALSE.
  YI_NL%LQM=.FALSE.
  YS_NL%LQM=.FALSE.
  YR_NL%LQM=.FALSE.
  YG_NL%LQM=.FALSE.
  YTKE_NL%LQM=.FALSE.
  YA_NL%LQM=.FALSE.
  YSRC_NL%LQM=.FALSE.
  YO3_NL%LQM=.FALSE.
  YCPF_NL%LQM=.FALSE.
  YSPF_NL%LQM=.FALSE.
  YCVGQ_NL%LQM=.FALSE.
  YQVA_NL%LQM=.FALSE.
  YSDSAT_NL%LQM=.FALSE.
  YCVV_NL%LQM=.FALSE.
ENDIF

! * Default for attribute LQMH
YQ_NL%LQMH=.FALSE.
YL_NL%LQMH=.FALSE.
YI_NL%LQMH=.FALSE.
YS_NL%LQMH=.FALSE.
YR_NL%LQMH=.FALSE.
YG_NL%LQMH=.FALSE.
YTKE_NL%LQMH=.FALSE.
YA_NL%LQMH=.FALSE.
YSRC_NL%LQMH=.FALSE.
YO3_NL%LQMH=.FALSE.
YCPF_NL%LQMH=.FALSE.
YSPF_NL%LQMH=.FALSE.
YCVGQ_NL%LQMH=.FALSE.
YQVA_NL%LQMH=.FALSE.
YSDSAT_NL%LQMH=.FALSE.
YCVV_NL%LQMH=.FALSE.

! * Default for attribute LHV
YQ_NL%LHV=.FALSE.
YL_NL%LHV=.FALSE.
YI_NL%LHV=.FALSE.
YS_NL%LHV=.FALSE.
YR_NL%LHV=.FALSE.
YG_NL%LHV=.FALSE.
YTKE_NL%LHV=.FALSE.
YA_NL%LHV=.FALSE.
YSRC_NL%LHV=.FALSE.
YO3_NL%LHV=.FALSE.
YCPF_NL%LHV=.FALSE.
YSPF_NL%LHV=.FALSE.
YCVGQ_NL%LHV=.FALSE.
YQVA_NL%LHV=.FALSE.
YSDSAT_NL%LHV=.FALSE.
YCVV_NL%LHV=.FALSE.

!        1.1.2b Set implicit default values for GFL attributes
!               ("aero", "forcing", "easy diag" and "ext").

! * Defaults for aerosols attributes
DO JGFL=1,JPAERO
  YAERO_NL(JGFL)%LGP = .FALSE.
  YAERO_NL(JGFL)%LSP = .FALSE.
  YAERO_NL(JGFL)%NREQIN = 0
  YAERO_NL(JGFL)%LREQOUT = .FALSE.
  YAERO_NL(JGFL)%LGPINGP = .FALSE.
  YAERO_NL(JGFL)%LTRAJIO = .FALSE.
  YAERO_NL(JGFL)%LADV = .FALSE.
  YAERO_NL(JGFL)%LCDERS = .FALSE.
  YAERO_NL(JGFL)%LT9 = .FALSE.
  YAERO_NL(JGFL)%LT1 = .FALSE.
  YAERO_NL(JGFL)%LT5 = .FALSE.
  YAERO_NL(JGFL)%LPT = .FALSE.
  YAERO_NL(JGFL)%LPC = .FALSE.
  YAERO_NL(JGFL)%CNAME = 'XXXXXXXXXXXXXXX'
  YAERO_NL(JGFL)%IGRBCODE = 999
  YAERO_NL(JGFL)%NCOUPLING = 0
  YAERO_NL(JGFL)%LSLHD=.FALSE.
  YAERO_NL(JGFL)%LVSPLIP=.FALSE.
  YAERO_NL(JGFL)%LRSPLINE=.FALSE.
  YAERO_NL(JGFL)%LQM=.FALSE.
  YAERO_NL(JGFL)%LQMH=.FALSE.
  YAERO_NL(JGFL)%LHV=.FALSE.
ENDDO

! * Defaults for forcing attributes
DO JGFL=1,JPFORC
  YFORC_NL(JGFL)%LGP = .TRUE.
  YFORC_NL(JGFL)%LSP = .FALSE.
  YFORC_NL(JGFL)%NREQIN = 1
  YFORC_NL(JGFL)%LREQOUT = .FALSE.
  YFORC_NL(JGFL)%LGPINGP = .TRUE.
  YFORC_NL(JGFL)%LTRAJIO = .FALSE.
  YFORC_NL(JGFL)%LADV = .FALSE.
  YFORC_NL(JGFL)%LCDERS = .FALSE.
  YFORC_NL(JGFL)%LT9 = .FALSE.
  YFORC_NL(JGFL)%LT1 = .FALSE.
  YFORC_NL(JGFL)%LT5 = .FALSE.
  YFORC_NL(JGFL)%LPT = .FALSE.
  YFORC_NL(JGFL)%LPC = .FALSE.
  YFORC_NL(JGFL)%CNAME = 'XXXXXXXXXXXXXXX'
  YFORC_NL(JGFL)%IGRBCODE = 999
  YFORC_NL(JGFL)%NCOUPLING = 0
  YFORC_NL(JGFL)%LSLHD=.FALSE.
  YFORC_NL(JGFL)%LVSPLIP=.FALSE.
  YFORC_NL(JGFL)%LRSPLINE=.FALSE.
  YFORC_NL(JGFL)%LQM=.FALSE.
  YFORC_NL(JGFL)%LQMH=.FALSE.
  YFORC_NL(JGFL)%LHV=.FALSE.
ENDDO

! * Defaults for easy diag attributes
DO JGFL=1,JPEZDIAG
  YEZDIAG_NL(JGFL)%LGP = .TRUE.
  YEZDIAG_NL(JGFL)%LSP = .FALSE.
  YEZDIAG_NL(JGFL)%NREQIN = 0
  YEZDIAG_NL(JGFL)%LREQOUT = .TRUE.
  YEZDIAG_NL(JGFL)%LGPINGP = .TRUE.
  YEZDIAG_NL(JGFL)%LTRAJIO = .FALSE.
  YEZDIAG_NL(JGFL)%LADV = .FALSE.
  YEZDIAG_NL(JGFL)%LCDERS = .FALSE.
  YEZDIAG_NL(JGFL)%LT9 = .FALSE.
  YEZDIAG_NL(JGFL)%LT1 = .FALSE.
  YEZDIAG_NL(JGFL)%LT5 = .FALSE.
  YEZDIAG_NL(JGFL)%LPT = .FALSE.
  YEZDIAG_NL(JGFL)%LPC = .FALSE.
  YEZDIAG_NL(JGFL)%CNAME = 'XXXXXXXXXXXXXXX'
  YEZDIAG_NL(JGFL)%IGRBCODE = 999
  YEZDIAG_NL(JGFL)%NCOUPLING = 0
  YEZDIAG_NL(JGFL)%LSLHD=.FALSE.
  YEZDIAG_NL(JGFL)%LVSPLIP=.FALSE.
  YEZDIAG_NL(JGFL)%LRSPLINE=.FALSE.
  YEZDIAG_NL(JGFL)%LQM=.FALSE.
  YEZDIAG_NL(JGFL)%LQMH=.FALSE.
  YEZDIAG_NL(JGFL)%LHV=.FALSE.
ENDDO

! * Defaults for extra-GFL attributes
DO JGFL=1,SIZE(YEXT_NL)
  YEXT_NL(JGFL)%LGP = .FALSE.
  YEXT_NL(JGFL)%LSP = .FALSE.
  YEXT_NL(JGFL)%NREQIN = 0
  YEXT_NL(JGFL)%LREQOUT = .FALSE.
  YEXT_NL(JGFL)%LGPINGP = .FALSE.
  YEXT_NL(JGFL)%LTRAJIO = .FALSE.
  YEXT_NL(JGFL)%LADV = .FALSE.
  YEXT_NL(JGFL)%LCDERS = .FALSE.
  YEXT_NL(JGFL)%LT9 = .FALSE.
  YEXT_NL(JGFL)%LT1 = .FALSE.
  YEXT_NL(JGFL)%LT5 = .FALSE.
  YEXT_NL(JGFL)%LPT = .FALSE.
  YEXT_NL(JGFL)%LPC = .FALSE.  
  YEXT_NL(JGFL)%CNAME = 'XXXXXXXXXXXXXXX'
  YEXT_NL(JGFL)%IGRBCODE = 999
  YEXT_NL(JGFL)%NCOUPLING = 0
  YEXT_NL(JGFL)%LSLHD=.FALSE. 
  YEXT_NL(JGFL)%LVSPLIP=.FALSE.  
  YEXT_NL(JGFL)%LRSPLINE=.FALSE.
  YEXT_NL(JGFL)%LQM=.FALSE.
  YEXT_NL(JGFL)%LQMH=.FALSE.
  YEXT_NL(JGFL)%LHV=.FALSE.
ENDDO
! initialize pointers for AROME Chemistry
! ky: it would be better to design a specific GFL structure 'CHEM'
!     for that purpose in the future
!     (NCHEM variables, JPCHEM = max number of chemical variables).
NSV_CHEMBEG=0
NSV_CHEMEND=0
NSV_DSTBEG=0
NSV_DSTEND=0
NSV_AERBEG=0
NSV_AEREND=0
IF (LMPA.AND.(LUSECHEM).OR.(LRDUST)) THEN
  !      initialise scalar (gas chemistry, aerosols,..)  NGFL_EXT
  CALL AROINI_NSV0(LUSECHEM,LORILAM,LRDUST,JPGFL,NGFL_EXT,&
   &              NSV_CHEMBEG, NSV_CHEMEND, NSV_DSTBEG, NSV_DSTEND, &
   &              NSV_AERBEG, NSV_AEREND,CLNAME)

  !  WRITE(NULOUT,*)'NSV_CHEMBEG, NSV_CHEMEND =',NSV_CHEMBEG, NSV_CHEMEND
  !  WRITE(NULOUT,*)'NSV_AERBEG, NSV_AEREND =',NSV_AERBEG, NSV_AEREND
  !  WRITE(NULOUT,*)'NSV_DSTBEG, NSV_DSTEND =',NSV_DSTBEG, NSV_DSTEND
  !  WRITE(NULOUT,*)'LUSECHEM,LORILAM,LRDUST =',LUSECHEM,LORILAM,LRDUST
  !  WRITE(NULOUT,*)'CLNAME =',CLNAME(1:NGFL_EXT)
  IF (LUSECHEM) THEN
    YEXT_NL(NSV_CHEMBEG:NSV_CHEMEND)%CNAME(1:15) = &
             &CLNAME(NSV_CHEMBEG:NSV_CHEMEND)(1:15)
  ENDIF
  IF (LRDUST)  THEN
    YEXT_NL(NSV_DSTBEG:NSV_DSTEND)%CNAME(1:15) = &
           &CLNAME(NSV_DSTBEG:NSV_DSTEND)(1:15)
  ENDIF
  IF (LORILAM) THEN
    YEXT_NL(NSV_AERBEG:NSV_AEREND)%CNAME(1:15) = &
          & CLNAME(NSV_AERBEG:NSV_AEREND)(1:15)
  ENDIF
  WRITE(NULOUT,*)'YEXT_NL%CNAME =',YEXT_NL(1:NGFL_EXT)%CNAME
ENDIF

!        1.1.3 Read NAMFPC.

CALL POSNAM(NULNAM,'NAMFPC')
READ(NULNAM,NAMFPC)

!        1.1.4 Modify default values according to LECMWF
!              and to some values read in namelist NAMFPC.

IF (LECMWF) THEN
  NVCLIV=0
  NVSO=3
  NVRS=2
  NPROMA=2047
  IF(NARGS > 0.OR.LFPART2) THEN
    IF (LFPART2) THEN
      NSMAX=NFPMAX(1)
    ELSE
      NSMAX=NUSMAX
    ENDIF
  ENDIF
  IF(ANY(SPREAD(NCONF,1,3) == (/1,601,801/))) THEN
    NCSV=2
    NCSS=4
    NCSI=4
    NCSNEC=1
    NTILES=8
    NVCLIN=3
    NVSF=17
    INVTL=5
!    NVDIAG=52+INVTL*NTILES
    NVDIAG=57+INVTL*NTILES
    IF (NCONF == 1) THEN
      NVDIAG=57+INVTL*NTILES
    ENDIF
  ELSEIF (NCONF == 501.OR.NCONF == 401) THEN
    NCSV=2
    NCSS=4
    NCSI=4
    NCSNEC=1
    NTILES=8
    NVCLIN=3
    NVSF=17
    INVTL=5
!    NVDIAG=52+INVTL*NTILES
    NVDIAG=57+INVTL*NTILES
  ELSEIF (NCONF == 131) THEN
    NCSV=2
    NCSS=4
    NCSI=4
    NCSNEC=1
    NTILES=8
    NVCLIN=3
    NVSF=17
    IF(NCONF == 131.AND.L131TL) THEN
      INVTL=5
!      NVDIAG=52+INVTL*NTILES
      NVDIAG=57+INVTL*NTILES
    ENDIF
  ELSEIF ((NCONF == 911).OR.(NCONF == 912)) THEN
    NFLEVG = 1
    NUFLEV = 1
  ENDIF
  IF (NCONF == 1.AND.LEO3CH) THEN
    NTOZ3D=0
    NTOZ2D=1
    NTOZ1D=0
    NVCLIS=8
  ENDIF
  NVWV=8
  NCWV=1
  NUSE_ECCI=1
ELSE
  IF (NARGS /= 0.OR.LFPART2) THEN
    NDGLG=NUDGL
    NDLON=NUDLON
    NFLEVG = NUFLEV
    NSMAX = NUSMAX
    NTMAX = NUTMAX
    NCMAX = NUCMAX
    IF (ANY(SPREAD(NCONF,1,4) == (/1,601,801,940/))) THEN
      IF (ABS(USTRET-1.0_JPRB) <= ZEPS) THEN
        NCMAX = NUSMAX
        NUCMAX = NUSMAX
        NTMAX = NUSMAX
        NUTMAX = NUSMAX
      ENDIF
    ELSEIF (NCONF == 701) THEN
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
      ELSEIF ((NCONF == 912).AND.(USTRET == 1.0_JPRB)) THEN
!       * No dilatation matrix has been made in this case, and NSMAX=NSMIN.
        NSMAX=NSMIN
      ELSEIF ((NCONF == 912).AND.(USTRET > 1.0_JPRB)) THEN
!       * A dilatation matrix file has been previously made, which provides
!         NUCMAX.
        NSMAX=NUCMAX
      ENDIF
!     * compute NDGLG; for a given couple (NSMIN,NSMAX), the same value of
!       NDGLG is used for dilatation matrices and rotation matrices.
!       Save NDGLG in IUNDGLG.
      IF (USTRET > 1.0_JPRB) THEN
        ZNCS=3._JPRB
      ELSE
        ZNCS=1._JPRB
      ENDIF
      ZDLON=3._JPRB*REAL(NSMAX,JPRB)+ZNCS
      ZDGL=0.5_JPRB*ZDLON
      NDGLG=NINT(ZDGL)
      NDGLG=NDGLG+MOD(NDGLG,2)
      IUNDGLG=NDGLG
!     * compute NFLEVG and NUFLEV.
      NFLEVG = 1
      NUFLEV = 1
    ELSEIF(NCONF == 951) THEN
      NCMAX = NUSMAX
      NUCMAX = NUSMAX
    ENDIF
    IF (LELAM) THEN
      NMSMAX=NUSTTYP
      NVARMAX=NMSMAX
      NDLUNG=NULIM(3)
      NDLUXG=NULIM(4)
      NDGUNG=NULIM(5)
      NDGUXG=NULIM(6)
    ENDIF
  ENDIF
  IF(ANY(SPREAD(NCONF,1,7) == (/1,131,401,501,601,801,940/))) THEN
    NVCLIN=3
    NVSF=8
    IF (NEINI == 1.OR.NEINI == 3.OR.NEINI == 4) THEN
      IF (NSMAX > 21) THEN
        NXMAX=30
      ELSE
        NXMAX=18
      ENDIF
    ENDIF
  ELSEIF (NCONF == 131) THEN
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
  ELSEIF (NCONF == 911.OR.NCONF == 912) THEN
    NFLEVG = 1
    NXMAX=1
  ELSEIF(NCONF == 951) THEN
    NXMAX=1
  ENDIF
  IF (.NOT.LFPART2.AND.LFPOS.AND.(NFPCLI == 3)) THEN
    NVCLIX=8
    IF(LMSE) NVCLIX=10
  ELSEIF (LCANARI) THEN
    NVCLIX=6
  ELSEIF (.NOT.LFPART2.AND.LFPOS.AND.LMSE) THEN
    NVCLIX=10
  ENDIF
  IF (LSOLV.AND.NCONF /= 923) THEN
    NVCLIV=8
    NVRS=3
    IF (LFGEL) NVRS=4
    IF (LSNV) THEN
      NVSF=10
      NVSG=3
    ENDIF
    IF (LVGSN) THEN
      NVCLIV=10
      NVSG=4
    ENDIF
  ENDIF
  IF (LMSE) THEN
     NVRS=3
     NVSO=3
     NVSG=1
     NVCLIV=3
  ENDIF
ENDIF

IF (.NOT. LELAM) THEN
  NMSMAX =NSMAX
  NVARMAX=NSMAX
ENDIF

!  Initialize basic setting in the HIRLAM case

  IF( LHL ) THEN
    YQ_NL%LSP=.TRUE.
    YQ_NL%LGP=.FALSE.
    YL_NL%LSP=.TRUE.
    YL_NL%LGP=.FALSE.
    YI_NL%LSP=.TRUE.
    YI_NL%LGP=.FALSE.
    YA_NL%LSP=.TRUE.
    YA_NL%LGP=.FALSE.
    YQVA_NL%LSP=.TRUE.
    YQVA_NL%LGP=.FALSE.
    WRITE(NULERR, '(''Basic humidity variabl. for HIRLAM initialized '')')
  ENDIF

!*       1.2 READ NAMELISTS THEN OVERWRITE WITH COMMAND LINE ARGUMENT

CALL POSNAM(NULNAM,'NAMDIM')
READ(NULNAM,NAMDIM)
CALL POSNAM(NULNAM,'NAMGFL')
READ(NULNAM,NAMGFL)

! consistency checks for interpolator switches for ozone

IF (YA_NL%LVSPLIP .OR. YI_NL%LVSPLIP .OR. YL_NL%LVSPLIP &
 & .OR. YR_NL%LVSPLIP .OR. YS_NL%LVSPLIP .OR. YG_NL%LVSPLIP &
 & .OR. YTKE_NL%LVSPLIP .OR. YSRC_NL%LVSPLIP .OR. YCPF_NL%LVSPLIP &
 & .OR. YSPF_NL%LVSPLIP .OR. YCVGQ_NL%LVSPLIP.OR. YQVA_NL%LVSPLIP ) THEN
  CALL ABOR1('SUDIM1, CALL ABOR1: LVSPLIP can only be used with YO3')
ENDIF

IF (YO3_NL%LVSPLIP .AND. (YO3_NL%LSLHD.OR.YO3_NL%LQM.OR.YO3_NL%LQMH &
  &                       .OR. YO3_NL%LRSPLINE .OR. YO3_NL%LHV) ) THEN
  CALL ABOR1('SUDIM1: if YO3_NL%LVSPLIP == .T., all others YO3_NL interpolation descriptors must be .F.!')
ENDIF


IF (YA_NL%LHV .OR. YI_NL%LHV .OR. YL_NL%LHV &
 & .OR. YR_NL%LHV .OR. YS_NL%LHV .OR. YG_NL%LHV &
 & .OR. YTKE_NL%LHV .OR. YSRC_NL%LHV .OR. YCPF_NL%LHV &
 & .OR. YSPF_NL%LHV .OR. YCVGQ_NL%LHV .OR. YQVA_NL%LHV ) THEN
  CALL ABOR1('SUDIM1, CALL ABOR1: LHV can only be used with YO3')
ENDIF

IF (YO3_NL%LHV .AND. (YO3_NL%LSLHD.OR.YO3_NL%LRSPLINE) ) THEN
  CALL ABOR1('SUDIM1 CALL ABOR1: if YO3_NL%LHV == .T., YO3_NL%LSLHD and YO3_NL%LRSPLINE can not be .T.!')
ENDIF

LSLHD = LSLHD.OR. (YA_NL%LSLHD .OR. &
   &               YI_NL%LSLHD .OR. &
   &               YL_NL%LSLHD .OR. &
   &               YR_NL%LSLHD .OR. & 
   &               YS_NL%LSLHD .OR. &
   &               YG_NL%LSLHD .OR. &
   &               YTKE_NL%LSLHD .OR. &
   &               YSRC_NL%LSLHD .OR. &
   &               YCPF_NL%LSLHD .OR. &
   &               YSPF_NL%LSLHD .OR. &
   &               YCVGQ_NL%LSLHD.OR. &
   &               YQVA_NL%LSLHD)

DO JGFL=1,JPAERO
  LSLHD = LSLHD.OR.(YAERO_NL(JGFL)%LSLHD) 
ENDDO

DO JGFL=1,SIZE(YEXT_NL)
  LSLHD = LSLHD.OR.(YEXT_NL(JGFL)%LSLHD)
ENDDO

LVSPLIP = LVSPLIP.OR. (YA_NL%LVSPLIP .OR. &
   &               YI_NL%LVSPLIP .OR. &
   &               YL_NL%LVSPLIP .OR. &
   &               YR_NL%LVSPLIP .OR. &
   &               YS_NL%LVSPLIP .OR. &
   &               YG_NL%LVSPLIP .OR. &
   &               YTKE_NL%LVSPLIP .OR. &
   &               YSRC_NL%LVSPLIP .OR. &
   &               YCPF_NL%LVSPLIP .OR. &
   &               YSPF_NL%LVSPLIP .OR. &
   &               YCPF_NL%LVSPLIP .OR. &
   &               YSPF_NL%LVSPLIP .OR. &
   &               YCVGQ_NL%LVSPLIP.OR. &
   &               YQVA_NL%LVSPLIP)

DO JGFL=1,JPAERO
  LVSPLIP = LVSPLIP.OR.(YAERO_NL(JGFL)%LVSPLIP)
ENDDO

DO JGFL=1,SIZE(YEXT_NL)
  LVSPLIP = LVSPLIP.OR.(YEXT_NL(JGFL)%LVSPLIP)
ENDDO

IF (.NOT.LFPART2) THEN
  IPROM2=NPROMA
ELSE
  NPROMA=IPROM2
ENDIF

! Determine whether NPROMA is negative and set LOPTPROMA

LOPTPROMA=NPROMA > 0
NPROMA=IABS(NPROMA)

!     NMTCMAX not yet defined, put provisionaly value NTCMAX
NMTCMAX=NTCMAX

IF (.NOT.LARPEGEF) THEN

!   Set default values for grib codes and names of GFL extra fields 
!   in case they were not given in the namelist.
!   Grib codes IGRBCODE should be numbers between 301 and 400. 
!   The field will be archived in MARS as parameter (IGRBCODE-200)
!   using MARS local table number 210.

  DO JGFL=1,NGFL_EXT
    IF(YEXT_NL(JGFL)%IGRBCODE == 999) &
      & CALL ABOR1(' THE GRIB CODES OF THE GFL EXTRA FIELDS MUST BE GIVEN')
    IF(YEXT_NL(JGFL)%CNAME == 'XXXXXXXXXXXXXXX') &
      & CALL ABOR1(' THE NAMES OF THE GFL EXTRA FIELDS MUST BE GIVEN')
    IF(YEXT_NL(JGFL)%IGRBCODE < 301 .OR. YEXT_NL(JGFL)%IGRBCODE > 400) THEN
      WRITE(NULERR,*)' SUDIM1: GRIB CODES FOR EXTRA GFL FIELDS SHOULD', &
                    &' BE BETWEEN 301 AND 400.'
      WRITE(NULERR,*)' The field will be archived in MARS as', &
                    &' parameter (IGRBCODE-200) using MARS local', &
                    &' table number 210.'
      CALL ABOR1('')
    ENDIF
  ENDDO

ENDIF

!-----------------------------------------------------------------------
!     CHOIX DE LA VALEUR DE NVCLIH, DIMENSION DU TABLEAU DE VALEURS
!     PSEUDO-HISTORIQUES VCLIH :
!-----------------------------------------------------------------------

IF (.NOT.LECMWF .AND. (NCONF == 1 .OR. NCONF == 801 .OR. NCONF == 701 &
   & .OR. NCONF == 401 .OR. NCONF == 501 &
   & .OR. NCONF == 601 .OR. NCONF == 131) .AND. LMPHYS) THEN  
  IF(LNEBCO.OR.LGWDC)                     NVCLIH=NVCLIH+3 ! PTCCH,PSCCH,PBCCH
  IF(LNEBR.OR.(TRIM(CGMIXLEN) == 'TM'))   NVCLIH=NVCLIH+1 ! PPBLH

  IF(LRRGUST) THEN
    YCPF_NL%LGP=.TRUE.
    YSPF_NL%LGP=.TRUE.
  ELSEIF((LNEBN.OR.LNEBR).AND.(.NOT.LRRGUST)) THEN 
    YCPF_NL%LGP=.TRUE.
  ENDIF
ENDIF
IVCLIH=NVCLIH

!     READ NAMELISTS.

IF ((NCONF == 911) .AND. (NARGS == 0)) THEN
! * one needs RSTRET to compute a correct default value for (NSMAX,NDGLG)
!   once known NSMIN, if command line is not activated (default=1).
  RSTRET=1._JPRB
  CALL POSNAM(NULNAM,'NAMGEM')
  READ(NULNAM,NAMGEM)
ENDIF

CALL POSNAM(NULNAM,'NAMDPHY')
READ(NULNAM,NAMDPHY)
IF(LNDRIV) THEN
! IF GRID POIND NUDGING WITH A MASK, ONE FIELD MORE IN AEROSOLS
!  SURFAEROS.NUDG (NOT USED IN THE RADIATION SCHEME)
  NVCLIA=NVCLIA+1
ENDIF

CALL POSNAM(NULNAM,'NAMMCC')
READ(NULNAM,NAMMCC)

IF ((NARGS /= 0.OR.LFPART2).AND..NOT.((NCONF == 911).OR.(NCONF == 912))) THEN
  IF (NSMAX /= NUSMAX) THEN
    NSMAX=NUSMAX
    WRITE(NULOUT,*) 'NSMAX   OVERWRITTEN BY COMMAND LINE'
  ENDIF
  IF (NDGLG /= NUDGL) THEN
    NDGLG=NUDGL
    WRITE(NULOUT,*) 'NDGLG  OVERWRITTEN BY COMMAND LINE'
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
    IF (NDLUNG /= NULIM(3)) THEN
      NDLUNG=NULIM(3)
      WRITE(NULOUT,*) 'NDLUNG  OVERWRITTEN BY COMMAND LINE'
    ENDIF
    IF (NDLUXG /= NULIM(4)) THEN
      NDLUXG=NULIM(4)
      WRITE(NULOUT,*) 'NDLUXG  OVERWRITTEN BY COMMAND LINE'
    ENDIF
    IF (NDGUNG /= NULIM(5)) THEN
      NDGUNG=NULIM(5)
      WRITE(NULOUT,*) 'NDGUNG  OVERWRITTEN BY COMMAND LINE'
    ENDIF
    IF (NDGUXG /= NULIM(6)) THEN
      NDGUXG=NULIM(6)
      WRITE(NULOUT,*) 'NDGUXG  OVERWRITTEN BY COMMAND LINE'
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
  IF (NDGLG /= IUNDGLG) THEN
    NDGLG=IUNDGLG
    WRITE(NULOUT,*) 'NDGLG  OVERWRITTEN BY COMMAND LINE'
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
  IF (NDGLG /= IUNDGLG) THEN
    NDGLG=IUNDGLG
    WRITE(NULOUT,*) 'NDGLG  OVERWRITTEN BY COMMAND LINE'
  ENDIF
ENDIF

!*       1.3 ADAPT DIMENSIONS TO THE CONFIGURATION.

IF ((NARGS == 0) .AND. (NCONF == 911)) THEN
! * For configuration 911, if the command line is not activated,
!   RSTRET and NSMIN are compulsory (if not specified the above
!   defined default value is taken).
!   For NSMAX and NDGLG:
!   - if a negative value is specified in the namelist for NSMAX, but not
!     for NDGLG, the code recomputes a "good" value of NSMAX but does not
!     modify NDGLG.
!   - if a negative value is specified in the namelist for NDGLG, but not
!     for NSMAX, the code recomputes a "good" value of NDGLG according to 
!     NSMAX, but does not modify NSMAX.
!   - if a negative value is specified in the namelist for NSMAX and
!     NDGLG, the code recomputes a "good" value of NSMAX, then a value of
!     NDGLG consistent with NSMAX.
!   - in the other cases, the (positive) default value (computed above)
!     or the (>=0) namelist value (if present) is taken into account,
!     even if the value of NDGLG is not consistent with the value of NSMAX;
!     if NSMAX < NSMIN, then abort.
  IF ((NSMAX >= 0) .AND. (NSMIN > NSMAX)) THEN
    WRITE(NULERR,*) ' SUDIM1: NSMIN HAS TO BE < OR = NSMAX'
    CALL ABOR1(' SUDIM1: ABOR1 CALLED')
  ENDIF
  IF (NSMAX < 0) THEN 
    CALL SUNCMAX(NSMIN,RSTRET,ZSEUIL,NSMAX)
  ENDIF 
  IF (NDGLG < 0) THEN
    IF (RSTRET > 1.0_JPRB) THEN
      ZNCS=3._JPRB
    ELSE
      ZNCS=1._JPRB
    ENDIF
    ZDLON=3._JPRB*REAL(NSMAX,JPRB)+ZNCS
    ZDGL=0.5_JPRB*ZDLON
    NDGLG=NINT(ZDGL)
    NDGLG=NDGLG+MOD(NDGLG,2)
  ENDIF
ENDIF

IF ((NARGS == 0) .AND. (NCONF == 912)) THEN
! * For configuration 912, if the command line is not activated:
!   - if NSMIN <= NSMAX nothing else to do.
!     if NSMIN > NSMAX, then abort.
!   - no negative value specified in namelist for NDGLG:
!     nothing else to do.
!   - a negative value is given in namelist for NDGLG.
!     NDGLG is recomputed consistently with NSMIN and NSMAX.
  IF (NSMIN > NSMAX) THEN
    WRITE(NULERR,*) ' SUDIM1: NSMIN HAS TO BE < OR = NSMAX'
    CALL ABOR1(' SUDIM1: ABOR1 CALLED')
  ENDIF
  IF (NDGLG < 0) THEN
    IF (NSMIN < NSMAX) THEN
      ZNCS=3._JPRB
    ELSE
      ZNCS=1._JPRB
    ENDIF
    ZDLON=3._JPRB*REAL(NSMAX,JPRB)+ZNCS
    ZDGL=0.5_JPRB*ZDLON
    NDGLG=NINT(ZDGL)
    NDGLG=NDGLG+MOD(NDGLG,2)
  ENDIF
ENDIF

! Model error setup
NTYPE_MODERR=0
NDIM_MODERR=0
NSERR=0
LBGMODERR=.false.
ALPHAQ=0.0_JPRB
WEAK4D_INTERV=0.0_JPRB
LJQVCOR=.true.
LJQHCOR=.true.
LJQZERO=.false.
TSTEP_ERR=3600.0_JPRB
NPRTMODERR=0
LMODERR_PERIODIC=.false.

IF (LMODERR) THEN
  NTYPE_MODERR=2
  NSERR=NSMAX
  LBGMODERR=.false.
  ALPHAQ=0.3_JPRB
  NPRTMODERR=1

  CALL POSNAM(NULNAM,'NAMMODERR')
  READ(NULNAM,NAMMODERR)

  IF (NSERR<0) NSERR=NSMAX

  WRITE(NULOUT,*)'NTYPE_MODERR=',NTYPE_MODERR
  WRITE(NULOUT,*)'WEAK4D_INTERV=',WEAK4D_INTERV
  WRITE(NULOUT,*)'LBGMODERR=',LBGMODERR
  WRITE(NULOUT,*)'NSERR=',NSERR
  WRITE(NULOUT,*)'ALPHAQ=',ALPHAQ
  WRITE(NULOUT,*)'TSTEP_ERR=',TSTEP_ERR
  WRITE(NULOUT,*)'LMODERR_PERIODIC=',LMODERR_PERIODIC
  WRITE(NULOUT,*)'LJQVCOR,LJQHCOR=',LJQVCOR,LJQHCOR
  WRITE(NULOUT,*)'NPRTMODERR=',NPRTMODERR

  IF (NTYPE_MODERR<1) CALL ABOR1('SUDIM1: NTYPE_MODERR<1 no model error.')
  IF (NTYPE_MODERR>3) CALL ABOR1('SUDIM1: NTYPE_MODERR invalid.')
  IF (ALPHAQ<=0.0_JPRB) CALL ABOR1('SUDIM1: ALPHAQ negative.')
  IF (NSERR>NSMAX) CALL ABOR1('SUDIM1: NSERR>NSMAX')
  IF (TSTEP_ERR<0.0_JPRB) CALL ABOR1('SUDIM1: TSTEP_ERR<0.')
  IF (WEAK4D_INTERV<0.0_JPRB) CALL ABOR1('SUDIM1: WEAK4D_INTERV<0.')
ENDIF

IF (LELAM) THEN
  INS_ZON=NMSMAX
ELSE
  INS_ZON=NSMAX
ENDIF
IF (INS_ZON == 0) NTCMAX=0

WRITE(UNIT=NULOUT,FMT='('' SUDIM1 PRINTOUTS'',//)')
IF(ANY(SPREAD(NCONF,1,11) == (/1,131,401,&
   & 501,601,701,801,901,903,940,951/))) THEN  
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
  IF(LSLAG) THEN
    IF (LVERCOR.OR.LNHDYN.OR.LNMIRQ.OR.LSLHD.OR.(NCONF == 131.AND.LJC)) THEN
      LUVDER=.TRUE.
    ELSE
      LUVDER=.FALSE.
    ENDIF
  ELSE
    LUVDER=.TRUE.
  ENDIF
  IF (.NOT.LSLAG) NRLEVX=1
  IF(NCRADF /= 0) THEN
    NCRADF=NFLEVG+1
  ENDIF
  IF(NCONF == 701)THEN
    LADER=.FALSE.
  ELSE
    LADER=.TRUE.
  ENDIF
  IF ((NCONF == 131.AND.NSTOP == 0).AND..NOT.LLNMI) THEN
    NPH0=1
    NPH9=0
  ELSEIF ((NCONF == 131.AND.NSTOP == 0).AND.LLNMI) THEN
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
  NPHS=1
ELSEIF(ANY(SPREAD(NCONF,1,6) ==&
   & (/201,202,421,422,521,522/))) THEN  
  NVSF=0
  NVCLIP=0
  NVCLIN=0
  NVCLIA=0
  NVCLIG=0
  NVOC=0
  NCOC=0
  NVSO=0
  NCSS=0
  NCSI=0
  NCSNEC=0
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

  NPH0=0
  NPH9=0
  NPHS=0
  NFLEVG=1
  NRLEVX=1
  LSPT = .FALSE.
  YQ_NL%LSP = .FALSE.
  YO3_NL%LSP= .FALSE.
  YL_NL%LSP = .FALSE.
  YI_NL%LSP = .FALSE.
  YS_NL%LSP = .FALSE.
  YR_NL%LSP = .FALSE.
  YG_NL%LSP = .FALSE.
  YTKE_NL%LSP = .FALSE.
  YA_NL%LSP = .FALSE.
  YSRC_NL%LSP = .FALSE.
  YCPF_NL%LSP= .FALSE.
  YSPF_NL%LSP= .FALSE.
  YQ_NL%LGP = .FALSE.
  YO3_NL%LGP= .FALSE.
  YL_NL%LGP = .FALSE.
  YI_NL%LGP = .FALSE.
  YS_NL%LGP = .FALSE.
  YR_NL%LGP = .FALSE.
  YG_NL%LGP = .FALSE.
  YTKE_NL%LGP = .FALSE.
  YA_NL%LGP = .FALSE.
  YSRC_NL%LGP = .FALSE.
  YCPF_NL%LGP= .FALSE.
  YSPF_NL%LGP= .FALSE.
  YQVA_NL%LGP= .FALSE.
  NFC2D = 1
  NVPD=0
  LVOR=.TRUE.
  LADER=.TRUE.
  IF (LSLAG) THEN
    LUVDER=.FALSE.
  ELSE
    LUVDER=.TRUE.
  ENDIF
ELSEIF(ANY(SPREAD(NCONF,1,2) == (/911,912/))) THEN
  NPH0=0
  NPH9=0
  NPHS=0
  NFLEVG=1
  NRLEVX=1
  NDLON =1
  NCMAX=NSMAX
  NTMAX=NSMAX
  LSPT = .FALSE.
  YQ_NL%LSP = .FALSE.
  YO3_NL%LSP= .FALSE.
  YL_NL%LSP = .FALSE.
  YI_NL%LSP = .FALSE.
  YS_NL%LSP = .FALSE.
  YR_NL%LSP = .FALSE.
  YG_NL%LSP = .FALSE.
  YTKE_NL%LSP = .FALSE.
  YA_NL%LSP = .FALSE.
  YSRC_NL%LSP = .FALSE.
  YCPF_NL%LSP= .FALSE.
  YSPF_NL%LSP= .FALSE.
  YQVA_NL%LSP= .FALSE.
  YQ_NL%LGP = .FALSE.
  YO3_NL%LGP= .FALSE.
  YL_NL%LGP = .FALSE.
  YI_NL%LGP = .FALSE.
  YS_NL%LGP = .FALSE.
  YR_NL%LGP = .FALSE.
  YG_NL%LGP = .FALSE.
  YTKE_NL%LGP = .FALSE.
  YA_NL%LGP = .FALSE.
  YSRC_NL%LGP = .FALSE.
  YCPF_NL%LGP= .FALSE.
  YSPF_NL%LGP= .FALSE.
  YQVA_NL%LGP= .FALSE.
  NFC2D =0
  NVSO=0
  NVSG=0
  NVRS=0
  NVPD=0
  NCSV=0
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
ELSEIF (ANY(SPREAD(NCONF,1,3) == (/923,931,932/))) THEN
  NPH0=0
  NPH9=0
  NPHS=0
  LSPT = .FALSE.
  YQ_NL%LSP = .FALSE.
  YO3_NL%LSP= .FALSE.
  YL_NL%LSP = .FALSE.
  YI_NL%LSP = .FALSE.
  YA_NL%LSP = .FALSE.
  YR_NL%LSP = .FALSE.
  YS_NL%LSP = .FALSE.
  YG_NL%LSP = .FALSE.
  YTKE_NL%LSP = .FALSE.
  YSRC_NL%LSP = .FALSE.
  YCPF_NL%LSP= .FALSE.
  YSPF_NL%LSP= .FALSE.
  YQVA_NL%LSP= .FALSE.
  YQ_NL%LGP = .FALSE.
  YO3_NL%LGP= .FALSE.
  YL_NL%LGP = .FALSE.
  YI_NL%LGP = .FALSE.
  YS_NL%LGP = .FALSE.
  YR_NL%LGP = .FALSE.
  YG_NL%LGP = .FALSE.
  YTKE_NL%LGP = .FALSE.
  YSRC_NL%LGP = .FALSE.
  YA_NL%LGP = .FALSE.
  YCPF_NL%LGP= .FALSE.
  YSPF_NL%LGP= .FALSE.
  YQVA_NL%LGP= .FALSE.
  NFC2D =0
  NTSSG=0
  NVCLIS=0
  NVCLIN=0
  NVDIAG=0
  NTILES=0
  LVOR=.FALSE.
  LADER=.FALSE.
  LUVDER=.FALSE.
ELSE
  WRITE(UNIT=NULERR,FMT='('' CONFIGURATION NOT EXPECTED'')')
  CALL ABOR1('SUDIM1')
ENDIF

IF (NCONF == 923) THEN
  NFAUX=1
ENDIF

! dimensioning of surface field array to include total ozone
IF(YO3_NL%LGP) NVDIAG=NVDIAG+1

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
  IF(LPC_FULL)THEN
    NVTEND=8
  ELSE
    NVTEND=4
  ENDIF
ENDIF

NGPP=NVOC*NCOC+NVSO*NCSS+NVEG*NCSV+NVSC*NCSN+NVSG+NVRS+&
 & NVWV*NCWV+NVXP*NCXP+NVXP2+NVCAN  
NVPD=NVSF+NVCLIP+NVCLIN+NVCLIH+NVCLIV+NVCLIA+NVCLIG+NVRADF*NCRADF+&
 & NVEXTR*NCEXTR+NVXTR2+NVDIAG+NVCLIU  
NGP=(NPH0+NPH9)*NGPP+NPHS*NVPD+NVCLIX+NVO3ABC+NVRMOON

!     TESTS OF CONSISTENCY BETWEEN YOMPHY AND YOMDPHY

IF (NTSSG == 1) THEN
  CALL ABOR1('SUDIM1: NTSSG == 1 IS NOT IMPLEMENTED FOR MESSAGE PASSING')
ENDIF
IF (LOZONE) THEN
  IF (NVCLIS*(NTOZ1D+NTOZ2D+NTOZ3D) < 4) THEN
    CALL ABOR1('SUDIM1: LOZONE INCONSISTENT WITH YOMDPHY ')
  ENDIF
ENDIF
IF (.NOT.LECMWF &
   & .AND. (NCONF == 1 .OR. NCONF == 131 .OR. NCONF == 601 &
   & .OR. NCONF == 701 .OR. NCONF == 801)&
   & .AND. (LMPHYS.AND.(LNEBN.OR.LRRGUST.OR.LNEBR.OR.LNEBCO.OR.&
   &  LGWDC.OR.(TRIM(CGMIXLEN) == 'TM')))&
   & .AND. (NVCLIH < IVCLIH)) THEN  
  WRITE(NULERR,FMT='('' NVCLIH INCONSISTENT WITH YOMDPHY '')')
  WRITE(NULOUT,*) 'LNEBN=',LNEBN,' LRRGUST=',LRRGUST,' LNEBR=',LNEBR,&
   & ' LNEBCO=',LNEBCO,' LGWDC=',LGWDC
  CALL ABOR1('SUDIM1: ABOR1 CALLED')
ENDIF
IF (LMPHYS.AND.(LNEBN.AND.(LNEBT.OR.LNEBCO.OR.LGWDC))) THEN
  WRITE(NULERR,&
   & FMT='('' LNEBN INCONSISTENT WITH OTHER CLOUDINESS SCHEMES '')')  
  WRITE(NULOUT,*) 'LNEBN=',LNEBN,' LNEBCO='&
   & ,LNEBCO,' LNEBT=',LNEBT,' LGWDC=',LGWDC  
  CALL ABOR1('SUDIM1: ABOR1 CALLED')
ENDIF
IF (LSOLV.AND.NCONF /= 923) THEN
  IF ( NVCLIV < 7.OR.NCSS < 1.OR.NVSO < 2.OR.NVRS < 3 ) THEN
     CALL ABOR1('SUDIM1: LSOLV INCONSISTENT WITH YOMDPHY ')
  ENDIF
  IF (LFGEL.AND.(NVSO < 3)) THEN
    CALL ABOR1('SUDIM1: LFGEL INCONSISTENT WITH YOMDPHY ')
  ENDIF
  IF (LFGEL.AND.(NVRS < 4)) THEN
    CALL ABOR1('SUDIM1: LFGEL INCONSISTENT WITH NVRS   ')
  ENDIF
  IF (LSNV) THEN
    IF (NVSG < 3.OR.NVSF < 10) THEN
      CALL ABOR1('SUDIM1: LSNV INCONSISTENT WITH YOMDPHY ')
    ENDIF
    IF(.NOT.LSOLV .OR. .NOT.LNEIGE ) THEN
      CALL ABOR1('SUDIM1: LSNV INCONSISTENT WITH LSOLV OR LNEIGE')
    ENDIF
  ENDIF
  IF (LVGSN.AND.(NVCLIV < 10)) THEN
    CALL ABOR1('SUDIM1: LVGSN INCONSISTENT WITH NVCLIV  ')
  ENDIF
ENDIF
IF(NVEXTR < NVEXTRDYN) THEN
  WRITE(NULERR,*) ' SUDIM1: NVEXTR=',NVEXTR,' NVEXTRDYN=',NVEXTRDYN
  CALL ABOR1('SUDIM1: NVEXTR can not be < NVEXTRDYN')
ENDIF
IF (NTSSG > 0.AND..NOT.LMCC01)THEN
  CALL ABOR1('SUDIM1: NTSSG MUST BE 0 IF UPDCLISM IS NOT CALLED')
ENDIF

!     TESTS OF CONSISTENCY IN SETTINGS FOR OZONE (ECMWF)

IF (LEO3CH.AND..NOT.YO3_NL%LGP) THEN
  CALL ABOR1('SUDIM1: CHEMISTRY CALLED BUT O3 NOT ADVECTED')
ENDIF
IF (LEO3CH) THEN
  IF (NVCLIS*(NTOZ1D+NTOZ2D+NTOZ3D) < 8) THEN
    WRITE(NULERR,FMT='('' LEO3CH=.T. BUT NTOZ2D=0 AND NTOZ3D=0 '',&
     & '' OR NVCLIS /= 8! '')')  
    CALL ABOR1('SUDIM1: ABOR1 CALLED')
  ENDIF
ENDIF

!*       1.4   DIMENSIONS OF OBS. PROCESSING, JO AND JG RELATED ARRAYS

CALL SUDIMO(NULOUT)

CALL GSTATS(1934,0)

!*       1.5  Print physic's dimensioning

WRITE(NULOUT,*) '      PHYSICS DIMENSIONING '
WRITE(NULOUT,*) ' NGP  = ',NGP ,' NGPP = ',NGPP,' NVPD = ',NVPD
WRITE(NULOUT,*) ' NVOC = ',NVOC,' NVSO = ',NVSO,' NVEG = ',NVEG &
 & ,' NVSC = ',NVSC,' NVSG = ',NVSG,' NVRS = ',NVRS &
 & ,' NVWV = ',NVWV,' NVXP = ',NVXP,' NVXP2 = ',NVXP2 &
 & ,' NVCAN = ',NVCAN  
WRITE(NULOUT,*) ' NCOC = ',NCOC,' NCSS = ',NCSS,' NCSV = ',NCSV &
 & ,' NCSN = ',NCSN,' NCWV = ',NCWV,' NCXP = ',NCXP &
 & ,' NTILES = ',NTILES  
WRITE(NULOUT,*) ' NTVG = ',NTVG
WRITE(NULOUT,*) ' NLOA = ',NLOA,' NLOE = ',NLOE,' NVSF = ',NVSF
WRITE(NULOUT,*) ' NVCLIP = ',NVCLIP,' NVCLIV = ',NVCLIV &
 & ,' NVCLIN = ',NVCLIN,' NVCLIH = ',NVCLIH,' NVCLIA = ',NVCLIA  
WRITE(NULOUT,*)' NVRADF =',NVRADF,' NVCLIU =',NVCLIU
WRITE(NULOUT,*)&
 & ' NVEXTR = ',NVEXTR,' NVXTR2 = ',NVXTR2,' NVCLIG =',NVCLIG &
 & ,' NVTEND =',NVTEND,' NVEXTRDYN = ',NVEXTRDYN  
WRITE(NULOUT,*) ' NVDIAG = ',NVDIAG,' NCRADF = ',NCRADF &
 & ,' NCEXTR= ',NCEXTR,' NVCLIX = ',NVCLIX  
WRITE(NULOUT,*)' NVCLIS = ',NVCLIS,' NTSSG = ',NTSSG, &
 & 'NTOZ1D = ',NTOZ1D,' NTOZ2D = ',NTOZ2D,' NTOZ3D = ',NTOZ3D
WRITE(NULOUT,*) ' NPH0 = ',NPH0,' NPH9 = ',NPH9,' NPHS = ',NPHS

!*       1.6  Verify values of NCMAX, NTMAX and NXMAX according to YOMNM

! NTMAX will be checked in SUGEM1 too.

NCMAX = MAX(NCMAX,NSMAX)
IF (LELAM) NCMAX = MAX(NCMAX,NMSMAX)
NTMAX = MAX(NTMAX,NSMAX)

IF (LLNMI) THEN

  IF (NVMOD > NFLEVG) THEN
    WRITE(NULERR,*)' SUDIM1: NVMOD=',NVMOD,' NFLEVG=',NFLEVG
    CALL ABOR1(' NVMOD CANNOT BE GREATER THAN NFLEVG')
  ENDIF

  IF (NXMAX < 1.OR. NCMAX < 1) THEN
    CALL ABOR1(' NXMAX AND NCMAX CANNOT BE LOWER THAN 1')
  ENDIF

  IF (.NOT.LRPIMP) THEN
    IF (NLEX /= NXMAX .OR. NXMAX /= NCMAX)&
     & CALL ABOR1(' NLEX=NXMAX=NCMAX IF PURE EXPLICIT SCHEME')  
  ELSEIF (NLEX > 0) THEN
    IF (NXMAX > NCMAX)CALL ABOR1(' NXMAX CANNOT BE GREATER THAN NCMAX')
    IF (NLEX >= NXMAX-2)CALL ABOR1(' NXMAX MUST BE GREATER THAN NLEX+2')
  ENDIF

ENDIF

!*       1.7  Check value of NTCMAX

! * The allowed values for NTCMAX are:
!   - all values NTCMAX <= NSMAX in ARPEGE/IFS.
!   - all values NTCMAX <= NMSMAX in ALADIN.
!   - NTCMAX=NDLON/2 if INS_ZON>0: for informatic validation only,
!     to check that the grid-point fields produced by LRETCFOU=T are identical
!     to the fields written by LWRTCFOU=T in this case.

IF (.NOT.((NTCMAX <= INS_ZON).OR.(NTCMAX == NDLON/2))) THEN
  WRITE (NULERR,*) ' SUDIM1: NTCMAX must be either <= NSMAX '&
   & ,' (or NMSMAX in ALADIN) or equal to NDLON/2;'&
   & ,' other values are not allowed.'  
  CALL ABOR1(' SUDIM1 ')
ENDIF

!*       1.8  CHECK THAT PHYSICS DIMENSIONING CONSISTANT WITH PARDIM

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
IF(NVCLIA > JPVCLIA) THEN
  WRITE(NULERR,'(''NVCLIA MUST BE SMALLER OR EQ. TO JPVCLIA'')')
  WRITE(NULERR,'(''NVCLIA='',I5,'' JPVCLIA='',I5)') NVCLIA, JPVCLIA
  CALL ABOR1(' PROBLEM WITH : NVCLIA > JPVCLIA ')
ENDIF
IF(NVDIAG > JPVDIAG) THEN
  WRITE(NULERR,'(''NVDIAG MUST BE SMALLER OR EQ. TO JPVDIAG'')')
  CALL ABOR1(' PROBLEM WITH NVDIAG ')
ENDIF
IF(NVCAN > JPCAN) THEN
  WRITE(NULERR,'(''NVCAN MUST BE SMALLER OR EQ. TO JPCAN'')')
  CALL ABOR1(' PROBLEM WITH NVCAN ')
ENDIF

!*       1.10 CHECK REPRESENTION FOR GFL FIELDS

IF(YQ_NL%LGP.AND.YQ_NL%LSP) THEN
  WRITE(NULERR,'(''BOTH YQ_NL%LGP AND YQ_NL%LSP TRUE'')')
  CALL ABOR1(' SUDIM1 ')
ENDIF
IF(YO3_NL%LGP.AND.YO3_NL%LSP) THEN
  WRITE(NULERR,'(''BOTH YO3_NL%LGP AND YO3_NL%LSP TRUE'')')
  CALL ABOR1(' SUDIM1 ')
ENDIF
IF(YL_NL%LGP.AND.YL_NL%LSP) THEN
  WRITE(NULERR,'(''BOTH YL_NL%LGP AND YL_NL%LSP TRUE'')')
  CALL ABOR1(' SUDIM1 ')
ENDIF
IF(YI_NL%LGP.AND.YI_NL%LSP) THEN
  WRITE(NULERR,'(''BOTH YI_NL%LGP AND YI_NL%LSP TRUE'')')
  CALL ABOR1(' SUDIM1 ')
ENDIF
IF(YA_NL%LGP.AND.YA_NL%LSP) THEN
  WRITE(NULERR,'(''BOTH YA_NL%LGP AND YA_NL%LSP TRUE'')')
  CALL ABOR1(' SUDIM1 ')
ENDIF
IF(YR_NL%LGP.AND.YR_NL%LSP) THEN
  WRITE(NULERR,'(''BOTH YR_NL%LGP AND YR_NL%LSP TRUE'')')
  CALL ABOR1(' SUDIM1 ')
ENDIF
IF(YS_NL%LGP.AND.YS_NL%LSP) THEN
  WRITE(NULERR,'(''BOTH YS_NL%LGP AND YS_NL%LSP TRUE'')')
  CALL ABOR1(' SUDIM1 ')
ENDIF
IF(YG_NL%LGP.AND.YG_NL%LSP) THEN
  WRITE(NULERR,'(''BOTH YG_NL%LGP AND YG_NL%LSP TRUE'')')
  CALL ABOR1(' SUDIM1 ')
ENDIF
IF(YTKE_NL%LGP.AND.YTKE_NL%LSP) THEN
  WRITE(NULERR,'(''BOTH YTKE_NL%LGP AND YTKE_NL%LSP TRUE'')')
  CALL ABOR1(' SUDIM1 ')
ENDIF
IF(YSRC_NL%LGP.AND.YSRC_NL%LSP) THEN
  WRITE(NULERR,'(''BOTH YSRC_NL%LGP AND YSRC_NL%LSP TRUE'')')
  CALL ABOR1(' SUDIM1 ')
ENDIF
IF(YCPF_NL%LGP.AND.YCPF_NL%LSP) THEN
  WRITE(NULERR,'(''BOTH YCPF_NL%LGP AND YCPF_NL%LSP TRUE'')')
  CALL ABOR1(' SUDIM1 ')
ENDIF
IF(YSPF_NL%LGP.AND.YSPF_NL%LSP) THEN
  WRITE(NULERR,'(''BOTH YSPF_NL%LGP AND YSPF_NL%LSP TRUE'')')
  CALL ABOR1(' SUDIM1 ')
ENDIF
IF(YCVGQ_NL%LGP.AND.YCVGQ_NL%LSP) THEN
  WRITE(NULERR,'(''BOTH YCVGQ_NL%LGP AND YCVGQ_NL%LSP TRUE'')')
  CALL ABOR1(' SUDIM1 ')
ENDIF
IF(YQVA_NL%LGP.AND.YQVA_NL%LSP) THEN
  WRITE(NULERR,'(''BOTH YQVA_NL%LGP AND YQVA_NL%LSP TRUE'')')
  CALL ABOR1(' SUDIM1 ')
ENDIF
IF(YQ_NL%LGP.AND..NOT.LSPRT.AND..NOT.LCANARI) THEN
  WRITE(NULERR,'(''YQ_NL%LGP TRUE ONLY WORKS WITH LSPRT TRUE'')')
  CALL ABOR1(' SUDIM1 ')
ENDIF
IF(LMPHYS.AND.(LNEBN.OR.LNEBR.OR.LRRGUST).AND.(.NOT.YCPF_NL%LGP)) THEN
  WRITE(NULERR,'(''WHEN MF PHYSICS IS ACTIVATED'')')
  WRITE(NULERR,'(''LNEBN.OR.LNEBR.OR.LRRGUST REQUIRES YCPF_NL%LGP'')')
  CALL ABOR1(' SUDIM1 ')
ENDIF
IF(LMPHYS.AND.LRRGUST.AND.(.NOT.YSPF_NL%LGP)) THEN
  WRITE(NULERR,'(''WHEN MF PHYSICS IS ACTIVATED'')')
  WRITE(NULERR,'(''LRRGUST REQUIRES YSPF_NL%LGP'')')
  CALL ABOR1(' SUDIM1 ')
ENDIF
IF(LEPHYS.AND.LEPCLD) THEN
  IF(.NOT.(YL_NL%LGP.AND.YI_NL%LGP.AND.YA_NL%LGP)) THEN
    WRITE(NULERR,'(''WHEN ECMWF PHYSICS IS ACTIVATED'')')
    WRITE(NULERR,'(''LEPCLD REQUIRES YL_NL%LGP.AND.YI_NL%LGP.AND.YA_NL%LGP'')')
    CALL ABOR1(' SUDIM1 ')
  ENDIF
ENDIF

IF(LMPHYS.AND.LPROCLD) THEN
  IF(.NOT.(YL_NL%LGP.AND.YI_NL%LGP.AND.YR_NL%LGP)) THEN
    WRITE(NULERR,'(''WHEN FRENCH PHYSICS IS ACTIVATED'')')
    WRITE(NULERR,'(''LPROCLD REQUIRES YL_NL%LGP.AND.YI_NL%LGP.AND.YR_NL%LGP'')')
    CALL ABOR1(' SUDIM1 ')
  ENDIF
ENDIF

! ky: definition of this local variable must be the same everywhere in the code.
LLCOMPUTE_CVGQ=LMPHYS.AND.(.NOT.LMPA)
IF (LLCOMPUTE_CVGQ) THEN
IF (YQ_NL%LGP .AND. .NOT. (YCVGQ_NL%LGP .OR. YCVGQ_NL%LSP) &
   &                               .AND. (NSTOP>0.OR.NEINI>0)) THEN
    WRITE(NULERR,'(''WHEN NON-AROME FRENCH PHYSICS IS ACTIVATED'')')
    WRITE(NULERR,'(''YQ GRID POINT REQUIRES YCVGQ ACTIVE'')')
    CALL ABOR1(' SUDIM1 ')
  ENDIF
ENDIF      

!*       1.11 CHECK AEROSOLS

IF(NAERO > JPAERO) THEN
  WRITE(NULERR,*)' Too many aerosols have been asked for!',&
  &' Increase parameter JPAERO in yom_ygfl.F90',&
  &' and JPOSAERO in parfpos.F90 to at least NAERO.' 
  CALL ABOR1('SUDIM1')
ENDIF

!*       1.12 CHECK FORCINGS

IF(NGFL_FORC > JPFORC) THEN
  WRITE(NULERR,*)' Too many forcings have been asked for!',&
  &' Increase parameter JPFORC in yom_ygfl.F90',&
  &' and JPOSFORC in parfpos.F90 to at least NGFL_FORC.'
  CALL ABOR1('SUDIM1')
ENDIF

!*       1.13 CHECK EZDIAG

IF(NGFL_EZDIAG > JPEZDIAG) THEN
  WRITE(NULERR,*)' Too many forcings have been asked for!',&
  &' Increase parameter JPEZDIAG in yom_ygfl.F90',&
  &' and JPOSEZDIAG in parfpos.F90 to at least NGFL_EZDIAG.'
  CALL ABOR1('SUDIM1')
ENDIF

!*       1.14 MISCELLANEOUS CHECKINGS

IF(LMPA) THEN
  IF(.NOT.(YL_NL%LGP.AND.YI_NL%LGP.AND.YS_NL%LGP.AND.YR_NL%LGP.AND.&
    & YG_NL%LGP.AND.YTKE_NL%LGP)) THEN  
    WRITE(NULERR,'('' AROME REQUIRES YL YI YS YR YG YTKE_NL%LGP'')')
    CALL ABOR1(' SUDIM1 ')
  ENDIF
ENDIF

! * Use LSPRT=T and grid-point "q" with an Eulerian advection scheme?
!   LSPRT=T with LSLAG=F can be used only if one of the following
!    conditions is realized:
!    - LSFORC=T (in this case horizontal advections are zero).
!    - NCONF >=900
!    - NSTOP=0
!    - no advected grid-point humidity
IF (LSPRT.AND.(.NOT.LSLAG)) THEN
  IF((.NOT.LSFORC).AND.(NCONF<900).AND.(NSTOP>0) &
   & .AND.(YQ_NL%LGP).AND.(YQ_NL%LADV)) THEN
    WRITE (NULOUT,*) &
     & 'SUDIM1: case where LSPRT=T cannot be used with an Eulerian scheme'
    CALL ABOR1('SUCT0: ABOR1 CALLED')
  ENDIF
ENDIF

CALL GSTATS(1934,1)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUDIM1',1,ZHOOK_HANDLE)
END SUBROUTINE SUDIM1
