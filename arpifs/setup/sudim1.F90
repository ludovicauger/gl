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
 & LSLAG    ,LFPART2  ,LSPRT   ,&
 & LNHDYN   ,LCANARI  ,LELAM    ,LVERCOR  ,LPC_FULL ,LSFORC
USE YOMCT0B  , ONLY : LECMWF
USE YOMNMIA  , ONLY : NLEX     ,NVMOD    ,&
 & LNMIRQ   ,&
 & LRPIMP   ,LNPROJ   ,LCONMO   ,LCOIMP   ,&
 & LCOTYGR  
USE YOMDPHY  , ONLY : &
 & NVXP     ,NVXP2    ,&
 & NCXP     ,&
 & NCSI     ,NCSNEC   ,NTILES   ,&
 & NVEXTR   ,NVXTR2   ,NCEXTR   ,&
 & NVCLIS   ,NTOZ1D   ,&
 & NTOZ2D   ,NTOZ3D   ,NTSSG    ,NTVG     ,&
 & NLOA     ,NLOE     ,NVEXTRDYN,&
 & LTPROF
USE YOMGEMS  , ONLY : NCO2
USE YOMVAR   , ONLY : LJC      ,LJCNMI   ,LJCNMTL  , LMODERR, NUPTRA
USE YOMMCC   , ONLY : N923     ,LMCC01   ,LMCC02   ,LMCC03   ,&
 & LMCC04   ,LMCCEC   ,LMCCIEC ,LMCCICEIC,LMCC12   ,LMCC19   ,&
 & LN923    ,NOACOMM  ,LMCC05  ,NFRCPL
USE YOMPHY   , ONLY : LMPHYS   ,LGWDC    ,LNEBCO   ,&
 & LNEBN    ,LOZONE   ,&
 & LSOLV    ,LNEBR    ,&
 & LRRGUST  ,LPROCLD  ,LCVRA   ,&
 & LCVPRO   ,LCDDPRO  ,LENTCH  ,L3MT     ,LSTRAPRO
USE YOMARPHY , ONLY : LMPA , LUSECHEM, LRDUST, LORILAM
USE YOMPHYDS , ONLY : JPVXP    ,JPCXP
USE YOEPHY   , ONLY : LEPHYS   ,LEPCLD   ,LEO3CH
USE YOMINI   , ONLY : NEINI
USE YOMFPC
USE YOMFPG   , ONLY : NFPMAX
USE YOMGEM   , ONLY :        NSTTYP   ,NHTYP    ,&
 & REFLCAPE ,REFLKUO  ,REFLRHC        ,&
 & RMUCEN   ,RLOCEN   ,RSTRET   ,RNLGINC  
USE MODEL_ERROR, ONLY: NTYPE_MODERR, NDIM_MODERR, NSERR, LFGMODERR, &
                     & LBGMODERR, ALPHAQ, WEAK4D_INTERV, TSTEP_ERR, &
                     & LMODERR_PERIODIC, NPRTMODERR
USE YOMJQ    , ONLY : LQEQB, LJQBAL, LJQVCOR, LJQHCOR, LJQZERO
USE YOMDYNA  , ONLY : LSLHD
USE YHLOPTION, ONLY : LHL
USE YOM_YGFL , ONLY : YQ_NL,YI_NL,YL_NL,YS_NL,YR_NL,YG_NL,YTKE_NL,&
  & YA_NL,YO3_NL,YEXT_NL,NGFL_EXT,YCPF_NL,YSPF_NL,&
  & YSRC_NL, YCVGQ_NL  ,&
  & JPGFL ,& 
  & JPAERO, LAEROSFC, NACTAERO, NAERO, YAERO_NL ,&
  & JPGHG , LGHGSFC , NGHG, YGHG_NL ,&
  & JPGRG , NGRG, YGRG_NL , JPTRAC, LSF6SFC , NTRAC , YTRAC_NL ,&
  & YSDSAT_NL,YCVV_NL,JPFORC,NGFL_FORC,YFORC_NL,&
  & JPEZDIAG,NGFL_EZDIAG,YEZDIAG_NL,YQVA_NL,&
  & YUOM_NL,YUAL_NL,YDOM_NL,YDAL_NL,YUEN_NL,YUNEBH_NL
USE YOMNSV   , ONLY : NSV_CHEMBEG, NSV_CHEMEND, NSV_DSTBEG, NSV_DSTEND, &
 &                    NSV_AERBEG, NSV_AEREND
USE YOMCVER  , ONLY : LVSPLIP
USE YOPHNC   , ONLY : LENCLD2
USE GOMS     , ONLY : NUSE_ECCI
USE GEMS_PROFILES, ONLY : NGEMS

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
!        R. Engelen    17-Mar-2005 Greenhouse gases in GFL
!        D.Tan         14-Mar-2005 Aeolus setup (under PILOT)
!        A. Untch      March 2005: Aerosols in GFL 
!         20-Feb-2005 J. Vivoda     3TL Eul PC scheme, GWADV scheme for PC_FULL
!      Modified by G. Hello : 05-04-25 lground option (ee927 for arome + surfex)
!        May-2005    C. Payan   : default (and if LECMWF) NUSE_ECCI values
!                                  modification by namdim
!      Modified by A. Alias : 31-08-05 GMGEC/EAC modif. (M. Deque grid point nudging)
!        Oct-2005    Y. Bouteloup : Introduce YCVGQ  
!                                  (Moisture convergence for French physics)
!        S. Serrar    : 05-06-23 CO2 surface fluxes added (NVSF)
!        JJMorcrette   10-05-2006  MODIS albedo
!        @%4£@"£$!!! ???????? add +5 to NVDIAG 
!        JJMorcrette 20060510 MODIS albedo
!        JJMorcrette 20060726 Add 2 to NVDIAG for clear-sky PAR and TOA inc.solar radiation
!        JJMorcrette   10-05-2006  MODIS albedo
!        S. Serrar     07-09-2006  tracers used for diagnostics only (GEMS)
!        M.Hamrud      01-Jul-2006 Revised surface fields
!      Modified by A. Alias : 10-03-06 correct value of NVCLIU if LNUDPG
!      Modified by A. Alias : 20-03-06 default for YSDSAT and YCVV
!      Modified by K. Yessad (Oct 2006): do some cleanings and a lot of
!       'hidden bugs' fixes (GFL attr.) during the merge of CY31T2 and CY31R2.
!      28-Sep-2006 M. Bellus : defaults for prognostic covection fields (ALARO0)
!      Modified by A. Alias : 30-11-06 Introduction of severals vertical layers 
!                                      in deep SOIL (LTPROF)
!     ----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IUNDGLG
INTEGER(KIND=JPIM),SAVE :: IPROM2
INTEGER(KIND=JPIM) :: INS_ZON,JGFL

LOGICAL :: LLCON, LLNMI
LOGICAL :: LLCOMPUTE_CVGQ
 
CHARACTER(LEN=15), DIMENSION(JPGFL) :: CLNAME

REAL(KIND=JPRB) :: ZDGL,ZDLON,ZEPS,ZNCS,ZSEUIL
REAL(KIND=JPRB) :: ZREFVALC_USELESS,ZREFVALI_USELESS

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
NTRAC=0
NGRG=0
NAERO=0
NACTAERO=0
LAEROSFC=.FALSE.
NGFL_FORC=0
NGFL_EZDIAG=0
NGFL_EXT=0
LGHGSFC=.false.
LSF6SFC=.false.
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

NVXP=0
NVXP2=0

NCO2=3

NCSI=0
NCSNEC=0
NCXP=0
NTILES=0
NTVG=0
NLOA=0
NLOE=0
NVEXTR=0
NVEXTRDYN=0
NVXTR2=0
NCEXTR=0
NTSSG=0
NVCLIS=0
NTOZ1D=0
NTOZ2D=0
NTOZ3D=0
NVTEND=0
LTPROF=.FALSE.

LSPT = .TRUE.

!   Flexible EC-variables. Defaults
NUSE_ECCI=0

LLCON= LCONMO .OR. LCOIMP .OR. LCOTYGR
LLNMI= LNMIRQ .OR. LNPROJ .OR. LLCON .OR.&
 & ( NCONF == 131 .AND.(LJCNMI .OR. LJCNMTL ) )  

! Set default for index to be used for unused/undefined fields
NUNDEFLD=-99999999

! =============================================================================
! k.y.: Parts 1.1.2a and 1.1.2b should be put in a specific routine
!        (SUDEFO_GFLATTR) in the future (planned for CY32T1).
!       All the GFL attributes defaults computed before reading the namelists
!        NAMDIM and NAMGFL SHOULD be defined in parts 1.1.2a and 1.1.2b.
!       Parts 1.1.2a and 1.1.2b should do a comprehensive setting-up for
!        GFL attributes defaults.

!        1.1.2a Set implicit default values for GFL attributes
!               (other than "GHG", "GRG", "TRAC", "AERO", "FORCING",
!               "EASY DIAG" and "EXT").

! * Default for attribute LGP
!   (some of them will be readjusted after some namelists reading).
IF (LECMWF) THEN
  IF(ANY(SPREAD(NCONF,1,3) == (/1,601,801/))) THEN
    ! ky: this must be checked by ECMWF
    YQ_NL%LGP = .TRUE.
    YL_NL%LGP = .TRUE.
    YI_NL%LGP = .TRUE.
    YS_NL%LGP = .FALSE.
    YR_NL%LGP = .FALSE.
    YG_NL%LGP = .FALSE.
    YTKE_NL%LGP = .FALSE.
    YA_NL%LGP = .TRUE.
    YSRC_NL%LGP= .FALSE.
    YO3_NL%LGP= .FALSE.
    YCPF_NL%LGP= .FALSE.
    YSPF_NL%LGP= .FALSE.
    YCVGQ_NL%LGP= .FALSE.
    YQVA_NL%LGP= .FALSE.
    YSDSAT_NL%LGP= .FALSE.
    YCVV_NL%LGP= .FALSE.
    YUOM_NL%LGP=.FALSE.
    YUAL_NL%LGP=.FALSE.
    YDOM_NL%LGP=.FALSE.
    YDAL_NL%LGP=.FALSE.
    YUEN_NL%LGP=.FALSE.
    YUNEBH_NL%LGP=.FALSE.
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
    YUOM_NL%LGP=.FALSE.
    YUAL_NL%LGP=.FALSE.
    YDOM_NL%LGP=.FALSE.
    YDAL_NL%LGP=.FALSE.
    YUEN_NL%LGP=.FALSE.
    YUNEBH_NL%LGP=.FALSE.
  ENDIF
ELSEIF (LHL) THEN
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
  YUOM_NL%LGP=.FALSE.
  YUAL_NL%LGP=.FALSE.
  YDOM_NL%LGP=.FALSE.
  YDAL_NL%LGP=.FALSE.
  YUEN_NL%LGP=.FALSE.
  YUNEBH_NL%LGP=.FALSE.
ELSEIF ((.NOT.LECMWF).AND.(.NOT.LHL).AND.LMPA) THEN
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
  YUOM_NL%LGP=.FALSE.
  YUAL_NL%LGP=.FALSE.
  YDOM_NL%LGP=.FALSE.
  YDAL_NL%LGP=.FALSE.
  YUEN_NL%LGP=.FALSE.
  YUNEBH_NL%LGP=.FALSE.
ELSE
  YQ_NL%LGP = .FALSE.
  YL_NL%LGP=.FALSE.
  YI_NL%LGP=.FALSE.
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
  YUEN_NL%LGP=.FALSE.
  YUOM_NL%LGP=.FALSE.
  YUAL_NL%LGP=.FALSE.
  YDOM_NL%LGP=.FALSE.
  YDAL_NL%LGP=.FALSE.
  YUNEBH_NL%LGP=.FALSE.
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
    YUOM_NL%LSP=.FALSE.
    YUAL_NL%LSP=.FALSE.
    YDOM_NL%LSP=.FALSE.
    YDAL_NL%LSP=.FALSE.
    YUEN_NL%LSP=.FALSE.
    YUNEBH_NL%LSP=.FALSE.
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
    YUOM_NL%LSP=.FALSE.
    YUAL_NL%LSP=.FALSE.
    YDOM_NL%LSP=.FALSE.
    YDAL_NL%LSP=.FALSE.
    YUEN_NL%LSP=.FALSE.
    YUNEBH_NL%LSP=.FALSE.
  ENDIF
ELSEIF (LHL) THEN
  YQ_NL%LSP = .TRUE.
  YL_NL%LSP = .TRUE.
  YI_NL%LSP = .TRUE.
  YS_NL%LSP = .FALSE.
  YR_NL%LSP = .FALSE.
  YG_NL%LSP = .FALSE.
  YTKE_NL%LSP = .FALSE.
  YA_NL%LSP = .TRUE.
  YSRC_NL%LSP= .FALSE.
  YO3_NL%LSP= .FALSE.
  YCPF_NL%LSP= .FALSE.
  YSPF_NL%LSP= .FALSE.
  YCVGQ_NL%LSP= .FALSE.
  YQVA_NL%LSP= .TRUE.
  YSDSAT_NL%LSP= .FALSE.
  YCVV_NL%LSP= .FALSE.
  YUOM_NL%LSP=.FALSE.
  YUAL_NL%LSP=.FALSE.
  YDOM_NL%LSP=.FALSE.
  YDAL_NL%LSP=.FALSE.
  YUEN_NL%LSP=.FALSE.
  YUNEBH_NL%LSP=.FALSE.
ELSEIF ((.NOT.LECMWF).AND.(.NOT.LHL).AND.LMPA) THEN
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
  YUOM_NL%LSP=.FALSE.
  YUAL_NL%LSP=.FALSE.
  YDOM_NL%LSP=.FALSE.
  YDAL_NL%LSP=.FALSE.
  YUEN_NL%LSP=.FALSE.
  YUNEBH_NL%LSP=.FALSE.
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
  YUOM_NL%LSP=.FALSE.
  YUAL_NL%LSP=.FALSE.
  YDOM_NL%LSP=.FALSE.
  YDAL_NL%LSP=.FALSE.
  YUEN_NL%LSP=.FALSE.
  YUNEBH_NL%LSP=.FALSE.
ENDIF

! * Default for attribute NREQIN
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
    YUOM_NL%NREQIN=0
    YUAL_NL%NREQIN=0
    YDOM_NL%NREQIN=0
    YDAL_NL%NREQIN=0
    YUEN_NL%NREQIN=0
    YUNEBH_NL%NREQIN=0
  ELSEIF ((.NOT.LECMWF).AND. LMPA) THEN
    YQ_NL%NREQIN = 1
    YL_NL%NREQIN = 1
    YI_NL%NREQIN = 1
    YS_NL%NREQIN = 1
    YR_NL%NREQIN = 1
    YG_NL%NREQIN = 1
    YTKE_NL%NREQIN = -1
    YA_NL%NREQIN = -1
    YSRC_NL%NREQIN= -1
    YO3_NL%NREQIN= 0
    YCPF_NL%NREQIN= 0
    YSPF_NL%NREQIN= 0
    YCVGQ_NL%NREQIN= 0
    YQVA_NL%NREQIN= 0
    YSDSAT_NL%NREQIN= 0
    YCVV_NL%NREQIN= 0
    YUOM_NL%NREQIN=0
    YUAL_NL%NREQIN=0
    YDOM_NL%NREQIN=0
    YDAL_NL%NREQIN=0
    YUEN_NL%NREQIN=0
    YUNEBH_NL%NREQIN=0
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
    YUOM_NL%NREQIN=0
    YUAL_NL%NREQIN=0
    YDOM_NL%NREQIN=0
    YDAL_NL%NREQIN=0
    YUEN_NL%NREQIN=0
    YUNEBH_NL%NREQIN=0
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
  YO3_NL%NREQIN= 1 
  YCPF_NL%NREQIN= 0
  YSPF_NL%NREQIN= 0
  YCVGQ_NL%NREQIN= 0
  YQVA_NL%NREQIN= 0
  YSDSAT_NL%NREQIN= 0
  YCVV_NL%NREQIN= 0
  YUOM_NL%NREQIN=0
  YUAL_NL%NREQIN=0
  YDOM_NL%NREQIN=0
  YDAL_NL%NREQIN=0
  YUEN_NL%NREQIN=0
  YUNEBH_NL%NREQIN=0
ENDIF

! * Default for attribute REFVALI
!   REFVALI is useful only when NREQIN=-1,
!    but to avoid unitialised values, REFVALI is set to -999 in the other cases.
ZREFVALI_USELESS=-999._JPRB
IF (ANY(SPREAD(NCONF,1,3) == (/1,601,801/))) THEN
  IF (LECMWF) THEN
    YQ_NL%REFVALI = ZREFVALI_USELESS
    YL_NL%REFVALI = ZREFVALI_USELESS
    YI_NL%REFVALI = ZREFVALI_USELESS
    YS_NL%REFVALI = ZREFVALI_USELESS
    YR_NL%REFVALI = ZREFVALI_USELESS
    YG_NL%REFVALI = ZREFVALI_USELESS
    YTKE_NL%REFVALI = ZREFVALI_USELESS
    YA_NL%REFVALI = ZREFVALI_USELESS
    YSRC_NL%REFVALI= ZREFVALI_USELESS
    YO3_NL%REFVALI= ZREFVALI_USELESS
    YCPF_NL%REFVALI= ZREFVALI_USELESS
    YSPF_NL%REFVALI= ZREFVALI_USELESS
    YCVGQ_NL%REFVALI= ZREFVALI_USELESS
    YQVA_NL%REFVALI= ZREFVALI_USELESS
    YSDSAT_NL%REFVALI= ZREFVALI_USELESS
    YCVV_NL%REFVALI= ZREFVALI_USELESS
    YUOM_NL%REFVALI= ZREFVALI_USELESS
    YUAL_NL%REFVALI= ZREFVALI_USELESS
    YDOM_NL%REFVALI= ZREFVALI_USELESS
    YDAL_NL%REFVALI= ZREFVALI_USELESS
    YUEN_NL%REFVALI= ZREFVALI_USELESS
    YUNEBH_NL%REFVALI= ZREFVALI_USELESS
  ELSEIF ((.NOT.LECMWF).AND. LMPA) THEN
    YQ_NL%REFVALI = ZREFVALI_USELESS
    YL_NL%REFVALI = ZREFVALI_USELESS
    YI_NL%REFVALI = ZREFVALI_USELESS
    YS_NL%REFVALI = ZREFVALI_USELESS
    YR_NL%REFVALI = ZREFVALI_USELESS
    YG_NL%REFVALI = ZREFVALI_USELESS
    YTKE_NL%REFVALI = 0.000001_JPRB
    YA_NL%REFVALI = 0.0_JPRB
    YSRC_NL%REFVALI = 0.0_JPRB
    YO3_NL%REFVALI= ZREFVALI_USELESS
    YCPF_NL%REFVALI= ZREFVALI_USELESS
    YSPF_NL%REFVALI= ZREFVALI_USELESS
    YCVGQ_NL%REFVALI= ZREFVALI_USELESS
    YQVA_NL%REFVALI= ZREFVALI_USELESS
    YSDSAT_NL%REFVALI= ZREFVALI_USELESS
    YCVV_NL%REFVALI= ZREFVALI_USELESS
    YUOM_NL%REFVALI= ZREFVALI_USELESS
    YUAL_NL%REFVALI= ZREFVALI_USELESS
    YDOM_NL%REFVALI= ZREFVALI_USELESS
    YDAL_NL%REFVALI= ZREFVALI_USELESS
    YUEN_NL%REFVALI= ZREFVALI_USELESS
    YUNEBH_NL%REFVALI= ZREFVALI_USELESS
  ELSE
    YQ_NL%REFVALI = ZREFVALI_USELESS
    YL_NL%REFVALI = ZREFVALI_USELESS
    YI_NL%REFVALI = ZREFVALI_USELESS
    YS_NL%REFVALI = ZREFVALI_USELESS
    YR_NL%REFVALI = ZREFVALI_USELESS
    YG_NL%REFVALI = ZREFVALI_USELESS
    YTKE_NL%REFVALI = ZREFVALI_USELESS
    YA_NL%REFVALI = ZREFVALI_USELESS
    YSRC_NL%REFVALI= ZREFVALI_USELESS
    YO3_NL%REFVALI= ZREFVALI_USELESS
    YCPF_NL%REFVALI= ZREFVALI_USELESS
    YSPF_NL%REFVALI= ZREFVALI_USELESS
    YCVGQ_NL%REFVALI= ZREFVALI_USELESS
    YQVA_NL%REFVALI= ZREFVALI_USELESS
    YSDSAT_NL%REFVALI= ZREFVALI_USELESS
    YCVV_NL%REFVALI= ZREFVALI_USELESS
    YUOM_NL%REFVALI= ZREFVALI_USELESS
    YUAL_NL%REFVALI= ZREFVALI_USELESS
    YDOM_NL%REFVALI= ZREFVALI_USELESS
    YDAL_NL%REFVALI= ZREFVALI_USELESS
    YUEN_NL%REFVALI= ZREFVALI_USELESS
    YUNEBH_NL%REFVALI= ZREFVALI_USELESS
  ENDIF
ELSE
  YQ_NL%REFVALI = ZREFVALI_USELESS
  YL_NL%REFVALI = ZREFVALI_USELESS
  YI_NL%REFVALI = ZREFVALI_USELESS
  YS_NL%REFVALI = ZREFVALI_USELESS
  YR_NL%REFVALI = ZREFVALI_USELESS
  YG_NL%REFVALI = ZREFVALI_USELESS
  YTKE_NL%REFVALI = ZREFVALI_USELESS
  YA_NL%REFVALI = ZREFVALI_USELESS
  YSRC_NL%REFVALI= ZREFVALI_USELESS
  YO3_NL%REFVALI= ZREFVALI_USELESS
  YCPF_NL%REFVALI= ZREFVALI_USELESS
  YSPF_NL%REFVALI= ZREFVALI_USELESS
  YCVGQ_NL%REFVALI= ZREFVALI_USELESS
  YQVA_NL%REFVALI= ZREFVALI_USELESS
  YSDSAT_NL%REFVALI= ZREFVALI_USELESS
  YCVV_NL%REFVALI= ZREFVALI_USELESS
  YUOM_NL%REFVALI= ZREFVALI_USELESS
  YUAL_NL%REFVALI= ZREFVALI_USELESS
  YDOM_NL%REFVALI= ZREFVALI_USELESS
  YDAL_NL%REFVALI= ZREFVALI_USELESS
  YUEN_NL%REFVALI= ZREFVALI_USELESS
  YUNEBH_NL%REFVALI= ZREFVALI_USELESS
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
  YUOM_NL%LREQOUT= .FALSE.
  YUAL_NL%LREQOUT= .FALSE.
  YDOM_NL%LREQOUT= .FALSE.
  YDAL_NL%LREQOUT= .FALSE.
  YUEN_NL%LREQOUT= .FALSE.
  YUNEBH_NL%LREQOUT= .FALSE.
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
  YUOM_NL%LREQOUT= .FALSE.
  YUAL_NL%LREQOUT= .FALSE.
  YDOM_NL%LREQOUT= .FALSE.
  YDAL_NL%LREQOUT= .FALSE.
  YUEN_NL%LREQOUT= .FALSE.
  YUNEBH_NL%LREQOUT= .FALSE.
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
  YUOM_NL%LREQOUT= .FALSE.
  YUAL_NL%LREQOUT= .FALSE.
  YDOM_NL%LREQOUT= .FALSE.
  YDAL_NL%LREQOUT= .FALSE.
  YUEN_NL%LREQOUT= .FALSE.
  YUNEBH_NL%LREQOUT= .FALSE.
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
  YUOM_NL%LGPINGP= .TRUE.
  YUAL_NL%LGPINGP= .TRUE.
  YDOM_NL%LGPINGP= .TRUE.
  YDAL_NL%LGPINGP= .TRUE.
  YUEN_NL%LGPINGP= .TRUE.
  YUNEBH_NL%LGPINGP= .TRUE.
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
  YUOM_NL%LGPINGP= .TRUE.
  YUAL_NL%LGPINGP= .TRUE.
  YDOM_NL%LGPINGP= .TRUE.
  YDAL_NL%LGPINGP= .TRUE.
  YUEN_NL%LGPINGP= .TRUE.
  YUNEBH_NL%LGPINGP= .TRUE.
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
  YUOM_NL%LTRAJIO= .FALSE.
  YUAL_NL%LTRAJIO= .FALSE.
  YDOM_NL%LTRAJIO= .FALSE.
  YDAL_NL%LTRAJIO= .FALSE.
  YUEN_NL%LTRAJIO= .FALSE.
  YUNEBH_NL%LTRAJIO= .FALSE.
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
  YUOM_NL%LTRAJIO= .FALSE.
  YUAL_NL%LTRAJIO= .FALSE.
  YDOM_NL%LTRAJIO= .FALSE.
  YDAL_NL%LTRAJIO= .FALSE.
  YUEN_NL%LTRAJIO= .FALSE.
  YUNEBH_NL%LTRAJIO= .FALSE.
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
    YUOM_NL%LADV= .FALSE.
    YUAL_NL%LADV= .FALSE.
    YDOM_NL%LADV= .FALSE.
    YDAL_NL%LADV= .FALSE.
    YUEN_NL%LADV= .FALSE.
    YUNEBH_NL%LADV= .FALSE.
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
    YUOM_NL%LADV= .FALSE.
    YUAL_NL%LADV= .FALSE.
    YDOM_NL%LADV= .FALSE.
    YDAL_NL%LADV= .FALSE.
    YUEN_NL%LADV= .FALSE.
    YUNEBH_NL%LADV= .FALSE.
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
    YUOM_NL%LADV= .FALSE.
    YUAL_NL%LADV= .FALSE.
    YDOM_NL%LADV= .FALSE.
    YDAL_NL%LADV= .FALSE.
    YUEN_NL%LADV= .FALSE.
    YUNEBH_NL%LADV= .FALSE.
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
    YUOM_NL%LADV= .FALSE.
    YUAL_NL%LADV= .FALSE.
    YDOM_NL%LADV= .FALSE.
    YDAL_NL%LADV= .FALSE.
    YUEN_NL%LADV= .FALSE.
    YUNEBH_NL%LADV= .FALSE.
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
    YUOM_NL%LADV= .FALSE.
    YUAL_NL%LADV= .FALSE.
    YDOM_NL%LADV= .FALSE.
    YDAL_NL%LADV= .FALSE.
    YUEN_NL%LADV= .FALSE.
    YUNEBH_NL%LADV= .FALSE.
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
    YUOM_NL%LADV= .FALSE.
    YUAL_NL%LADV= .FALSE.
    YDOM_NL%LADV= .FALSE.
    YDAL_NL%LADV= .FALSE.
    YUEN_NL%LADV= .FALSE.
    YUNEBH_NL%LADV= .FALSE.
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
    YUOM_NL%LADV= .FALSE.
    YUAL_NL%LADV= .FALSE.
    YDOM_NL%LADV= .FALSE.
    YDAL_NL%LADV= .FALSE.
    YUEN_NL%LADV= .FALSE.
    YUNEBH_NL%LADV= .FALSE.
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
YUOM_NL%LPT= .FALSE.
YUAL_NL%LPT= .FALSE.
YDOM_NL%LPT= .FALSE.
YDAL_NL%LPT= .FALSE.
YUEN_NL%LPT= .FALSE.
YUNEBH_NL%LPT= .FALSE.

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
YUOM_NL%LPC= .FALSE.
YUAL_NL%LPC= .FALSE.
YDOM_NL%LPC= .FALSE.
YDAL_NL%LPC= .FALSE.
YUEN_NL%LPC= .FALSE.
YUNEBH_NL%LPC= .FALSE.

! * Default for attribute CNAME
!   This value is automatically computed in SUGFL.

! * Default for attribute IGRBCODE
!   This value is automatically computed in SUGFL.
!   A provisional value has been given for prognostic convection variables
!   used in the ALARO physics (unattributed GRIB codes in the ECMWF table).
YUOM_NL%IGRBCODE=81
YUAL_NL%IGRBCODE=82
YDOM_NL%IGRBCODE=84
YDAL_NL%IGRBCODE=85
YUEN_NL%IGRBCODE=86
YUNEBH_NL%IGRBCODE=79

! * Default for attribute NCOUPLING
IF ((.NOT.LECMWF).AND. LMPA) THEN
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
  YA_NL%NCOUPLING = 0
  YSRC_NL%NCOUPLING = 0
  YO3_NL%NCOUPLING = 0
  YCPF_NL%NCOUPLING = 0
  YSPF_NL%NCOUPLING = 0
  YCVGQ_NL%NCOUPLING = 0
  YQVA_NL%NCOUPLING = 0
  YSDSAT_NL%NCOUPLING= 0
  YCVV_NL%NCOUPLING= 0
  YUOM_NL%NCOUPLING= 0
  YUAL_NL%NCOUPLING= 0
  YDOM_NL%NCOUPLING= 0
  YDAL_NL%NCOUPLING= 0
  YUEN_NL%NCOUPLING= 0
  YUNEBH_NL%NCOUPLING= 0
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
  YUOM_NL%NCOUPLING= 0
  YUAL_NL%NCOUPLING= 0
  YDOM_NL%NCOUPLING= 0
  YDAL_NL%NCOUPLING= 0
  YUEN_NL%NCOUPLING= 0
  YUNEBH_NL%NCOUPLING= 0
ENDIF

! * Default for attribute REFVALC
!   REFVALC is useful only when NCOUPLING=-1,
!    but to avoid unitialised values, REFVALC is set to -999 in the other cases.
ZREFVALC_USELESS=-999._JPRB
IF ((.NOT.LECMWF).AND. LMPA) THEN
  YQ_NL%REFVALC = ZREFVALC_USELESS
  YL_NL%REFVALC = ZREFVALC_USELESS
  YI_NL%REFVALC = ZREFVALC_USELESS
  YS_NL%REFVALC = ZREFVALC_USELESS
  YR_NL%REFVALC = ZREFVALC_USELESS
  YG_NL%REFVALC = ZREFVALC_USELESS
  YTKE_NL%REFVALC = 0.000001_JPRB
  YA_NL%REFVALC = ZREFVALC_USELESS
  YSRC_NL%REFVALC = ZREFVALC_USELESS
  YO3_NL%REFVALC = ZREFVALC_USELESS
  YCPF_NL%REFVALC = ZREFVALC_USELESS
  YSPF_NL%REFVALC = ZREFVALC_USELESS
  YCVGQ_NL%REFVALC = ZREFVALC_USELESS
  YQVA_NL%REFVALC = ZREFVALC_USELESS
  YSDSAT_NL%REFVALC= ZREFVALC_USELESS
  YCVV_NL%REFVALC= ZREFVALC_USELESS
  YUOM_NL%REFVALC= ZREFVALC_USELESS
  YUAL_NL%REFVALC= ZREFVALC_USELESS
  YDOM_NL%REFVALC= ZREFVALC_USELESS
  YDAL_NL%REFVALC= ZREFVALC_USELESS
  YUEN_NL%REFVALC= ZREFVALC_USELESS
  YUNEBH_NL%REFVALC= ZREFVALC_USELESS
ELSE
  YQ_NL%REFVALC = ZREFVALC_USELESS
  YL_NL%REFVALC = ZREFVALC_USELESS
  YI_NL%REFVALC = ZREFVALC_USELESS
  YS_NL%REFVALC = ZREFVALC_USELESS
  YR_NL%REFVALC = ZREFVALC_USELESS
  YG_NL%REFVALC = ZREFVALC_USELESS
  YTKE_NL%REFVALC = ZREFVALC_USELESS
  YA_NL%REFVALC = ZREFVALC_USELESS
  YSRC_NL%REFVALC = ZREFVALC_USELESS
  YO3_NL%REFVALC = ZREFVALC_USELESS
  YCPF_NL%REFVALC = ZREFVALC_USELESS
  YSPF_NL%REFVALC = ZREFVALC_USELESS
  YCVGQ_NL%REFVALC = ZREFVALC_USELESS
  YQVA_NL%REFVALC = ZREFVALC_USELESS
  YSDSAT_NL%REFVALC= ZREFVALC_USELESS
  YCVV_NL%REFVALC= ZREFVALC_USELESS
  YUOM_NL%REFVALC= ZREFVALC_USELESS
  YUAL_NL%REFVALC= ZREFVALC_USELESS
  YDOM_NL%REFVALC= ZREFVALC_USELESS
  YDAL_NL%REFVALC= ZREFVALC_USELESS
  YUEN_NL%REFVALC= ZREFVALC_USELESS
  YUNEBH_NL%REFVALC= ZREFVALC_USELESS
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
YUOM_NL%LSLHD=.FALSE.
YUAL_NL%LSLHD=.FALSE.
YDOM_NL%LSLHD=.FALSE.
YDAL_NL%LSLHD=.FALSE.
YUEN_NL%LSLHD=.FALSE.
YUNEBH_NL%LSLHD=.FALSE.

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
YUOM_NL%LVSPLIP=.FALSE.
YUAL_NL%LVSPLIP=.FALSE.
YDOM_NL%LVSPLIP=.FALSE.
YDAL_NL%LVSPLIP=.FALSE.
YUEN_NL%LVSPLIP=.FALSE.
YUNEBH_NL%LVSPLIP=.FALSE.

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
YUOM_NL%LRSPLINE=.FALSE.
YUAL_NL%LRSPLINE=.FALSE.
YDOM_NL%LRSPLINE=.FALSE.
YDAL_NL%LRSPLINE=.FALSE.
YUEN_NL%LRSPLINE=.FALSE.
YUNEBH_NL%LRSPLINE=.FALSE.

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
  YUOM_NL%LQM=.FALSE.
  YUAL_NL%LQM=.FALSE.
  YDOM_NL%LQM=.FALSE.
  YDAL_NL%LQM=.FALSE.
  YUEN_NL%LQM=.FALSE.
  YUNEBH_NL%LQM=.FALSE.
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
  YUOM_NL%LQM=.FALSE.
  YUAL_NL%LQM=.FALSE.
  YDOM_NL%LQM=.FALSE.
  YDAL_NL%LQM=.FALSE.
  YUEN_NL%LQM=.FALSE.
  YUNEBH_NL%LQM=.FALSE.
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
  YUOM_NL%LQM=.FALSE.
  YUAL_NL%LQM=.FALSE.
  YDOM_NL%LQM=.FALSE.
  YDAL_NL%LQM=.FALSE.
  YUEN_NL%LQM=.FALSE.
  YUNEBH_NL%LQM=.FALSE.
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
YUOM_NL%LQMH=.FALSE.
YUAL_NL%LQMH=.FALSE.
YDOM_NL%LQMH=.FALSE.
YDAL_NL%LQMH=.FALSE.
YUEN_NL%LQMH=.FALSE.
YUNEBH_NL%LQMH=.FALSE.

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
YUOM_NL%LHV=.FALSE.
YUAL_NL%LHV=.FALSE.
YDOM_NL%LHV=.FALSE.
YDAL_NL%LHV=.FALSE.
YUEN_NL%LHV=.FALSE.
YUNEBH_NL%LHV=.FALSE.

!        1.1.2b Set implicit default values for GFL attributes
!               (GHG, GRG, AERO, TRAC, FORCING, EASY DIAG and EXT).

! * Defaults for greenhouse gases (GHG) attributes
DO JGFL=1,JPGHG
  YGHG_NL(JGFL)%LGP    = .FALSE.
  YGHG_NL(JGFL)%LSP    = .FALSE.
  YGHG_NL(JGFL)%NREQIN = 1
  YGHG_NL(JGFL)%LREQOUT= .TRUE.
  YGHG_NL(JGFL)%LGPINGP= .TRUE.
  IF (LECMWF) THEN
    YGHG_NL(JGFL)%LTRAJIO= .TRUE.
  ELSE
    YGHG_NL(JGFL)%LTRAJIO= .FALSE.
  ENDIF
  YGHG_NL(JGFL)%LADV   = .FALSE.
  YGHG_NL(JGFL)%LCDERS = .FALSE.
  YGHG_NL(JGFL)%LT9 =.FALSE.
  YGHG_NL(JGFL)%LT1 =.FALSE.
  YGHG_NL(JGFL)%LT5 =.FALSE.
  YGHG_NL(JGFL)%LPT =.FALSE.
  YGHG_NL(JGFL)%LPC =.FALSE.
  YGHG_NL(JGFL)%CNAME ='XXXXXXXXXXXXXXX'
  YGHG_NL(JGFL)%IGRBCODE = 999
  YGHG_NL(JGFL)%NCOUPLING= 0
  YGHG_NL(JGFL)%LSLHD    =.FALSE.
  YGHG_NL(JGFL)%LVSPLIP  =.FALSE.
  YGHG_NL(JGFL)%LRSPLINE =.FALSE.
  YGHG_NL(JGFL)%LQM      =.FALSE.
  YGHG_NL(JGFL)%LQMH     =.FALSE.
  YGHG_NL(JGFL)%LHV      =.FALSE.
ENDDO

! * Defaults for diagnostic tracers (TRAC, as SF6 or Radon) attributes
DO JGFL=1,JPTRAC
  YTRAC_NL(JGFL)%LGP    = .FALSE.
  YTRAC_NL(JGFL)%LSP    = .FALSE.
  YTRAC_NL(JGFL)%NREQIN = 1
  YTRAC_NL(JGFL)%LREQOUT= .TRUE.
  YTRAC_NL(JGFL)%LGPINGP= .TRUE.
  YTRAC_NL(JGFL)%LTRAJIO= .FALSE.
  YTRAC_NL(JGFL)%LADV   = .FALSE.
  YTRAC_NL(JGFL)%LCDERS = .FALSE.
  YTRAC_NL(JGFL)%LT9 =.FALSE.
  YTRAC_NL(JGFL)%LT1 =.FALSE.
  YTRAC_NL(JGFL)%LT5 =.FALSE.
  YTRAC_NL(JGFL)%LPT =.FALSE.
  YTRAC_NL(JGFL)%LPC =.FALSE.
  YTRAC_NL(JGFL)%CNAME ='XXXXXXXXXXXXXXX'
  YTRAC_NL(JGFL)%IGRBCODE = 999
  YTRAC_NL(JGFL)%NCOUPLING= 0
  YTRAC_NL(JGFL)%LSLHD    =.FALSE.
  YTRAC_NL(JGFL)%LVSPLIP  =.FALSE.
  YTRAC_NL(JGFL)%LRSPLINE =.FALSE.
  YTRAC_NL(JGFL)%LQM      =.FALSE.
  YTRAC_NL(JGFL)%LQMH     =.FALSE.
  YTRAC_NL(JGFL)%LHV      =.FALSE.
ENDDO

! * Defaults for reactive gases (GRG) attributes
DO JGFL=1,JPGRG
  YGRG_NL(JGFL)%LGP    = .FALSE.
  YGRG_NL(JGFL)%LSP    = .FALSE.
  YGRG_NL(JGFL)%NREQIN = 1
  YGRG_NL(JGFL)%LREQOUT= .TRUE.
  YGRG_NL(JGFL)%LGPINGP= .TRUE.
  IF (LECMWF) THEN
    YGRG_NL(JGFL)%LTRAJIO= .TRUE.
  ELSE
    YGRG_NL(JGFL)%LTRAJIO= .FALSE.
  ENDIF
  YGRG_NL(JGFL)%LADV   = .FALSE.
  YGRG_NL(JGFL)%LCDERS = .FALSE.
  YGRG_NL(JGFL)%LT9 =.FALSE.
  YGRG_NL(JGFL)%LT1 =.FALSE.
  YGRG_NL(JGFL)%LT5 =.FALSE.
  YGRG_NL(JGFL)%LPT =.FALSE.
  YGRG_NL(JGFL)%LPC =.FALSE.
  YGRG_NL(JGFL)%CNAME = 'XXXXXXXXXXXXXXX'
  YGRG_NL(JGFL)%IGRBCODE = 999
  YGRG_NL(JGFL)%NCOUPLING= 0
  YGRG_NL(JGFL)%LSLHD    =.FALSE.
  YGRG_NL(JGFL)%LVSPLIP  =.FALSE.
  YGRG_NL(JGFL)%LRSPLINE =.FALSE.
  YGRG_NL(JGFL)%LQM      =.FALSE.
  YGRG_NL(JGFL)%LQMH     =.FALSE.
  YGRG_NL(JGFL)%LHV      =.FALSE.
ENDDO

! * Defaults for aerosols attributes
DO JGFL=1,JPAERO
  YAERO_NL(JGFL)%LGP    = .FALSE.
  YAERO_NL(JGFL)%LSP    = .FALSE.
  YAERO_NL(JGFL)%NREQIN = 1
  YAERO_NL(JGFL)%LREQOUT= .TRUE.
  YAERO_NL(JGFL)%LGPINGP= .TRUE.
  IF (LECMWF) THEN
    YAERO_NL(JGFL)%LTRAJIO= .TRUE.
  ELSE
    YAERO_NL(JGFL)%LTRAJIO= .FALSE.
  ENDIF
  YAERO_NL(JGFL)%LADV   = .FALSE.
  YAERO_NL(JGFL)%LCDERS = .FALSE.
  YAERO_NL(JGFL)%LT9 = .FALSE.
  YAERO_NL(JGFL)%LT1 = .FALSE.
  YAERO_NL(JGFL)%LT5 = .FALSE.
  YAERO_NL(JGFL)%LPT = .FALSE.
  YAERO_NL(JGFL)%LPC = .FALSE.
  YAERO_NL(JGFL)%CNAME = 'XXXXXXXXXXXXXXX'
  YAERO_NL(JGFL)%IGRBCODE = 999
  YAERO_NL(JGFL)%NCOUPLING= 0
  YAERO_NL(JGFL)%LSLHD    =.FALSE.
  YAERO_NL(JGFL)%LVSPLIP  =.FALSE.
  YAERO_NL(JGFL)%LRSPLINE =.FALSE.
  YAERO_NL(JGFL)%LQM      =.FALSE.
  YAERO_NL(JGFL)%LQMH     =.FALSE.
  YAERO_NL(JGFL)%LHV      =.FALSE.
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
  YEXT_NL(JGFL)%LGP    = .FALSE.
  YEXT_NL(JGFL)%LSP    = .FALSE.
  YEXT_NL(JGFL)%NREQIN = 0
  YEXT_NL(JGFL)%LREQOUT= .FALSE.
  YEXT_NL(JGFL)%LGPINGP= .FALSE.
  YEXT_NL(JGFL)%LTRAJIO= .FALSE.
  YEXT_NL(JGFL)%LADV   = .FALSE.
  YEXT_NL(JGFL)%LCDERS = .FALSE.
  YEXT_NL(JGFL)%LT9 = .FALSE.
  YEXT_NL(JGFL)%LT1 = .FALSE.
  YEXT_NL(JGFL)%LT5 = .FALSE.
  YEXT_NL(JGFL)%LPT = .FALSE.
  YEXT_NL(JGFL)%LPC = .FALSE.  
  YEXT_NL(JGFL)%CNAME = 'XXXXXXXXXXXXXXX'
  YEXT_NL(JGFL)%IGRBCODE = 999
  YEXT_NL(JGFL)%NCOUPLING= 0
  YEXT_NL(JGFL)%LSLHD    =.FALSE. 
  YEXT_NL(JGFL)%LVSPLIP  =.FALSE.  
  YEXT_NL(JGFL)%LRSPLINE =.FALSE.
  YEXT_NL(JGFL)%LQM      =.FALSE.
  YEXT_NL(JGFL)%LQMH     =.FALSE.
  YEXT_NL(JGFL)%LHV      =.FALSE.
ENDDO

! initialize pointers for AROME Chemistry
! ky: it would be better to design a specific GFL structure 'CHEM'
!     for that purpose in the future
!     (NCHEM variables, JPCHEM = max number of chemical variables),
!     or to dispatch these GFL on some already existing GFL groups like
!     AERO, GHG, GRG, TRAC.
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

! k.y.: end of parts 1.1.2a and 1.1.2b which should pe put in a specific routine
!        (SUDEFO_GFLATTR) in the future (planned for CY32T1).
! =============================================================================

!        1.1.3 Read NAMFPC.

NFPCLI=0
NFPSURFEX=0
CALL POSNAM(NULNAM,'NAMFPC')
READ(NULNAM,NAMFPC)
IF (LFPART2) NFPCLI=0

!        1.1.4 Modify default values according to LECMWF
!              and to some values read in namelist NAMFPC.

! k.y.: GFL setting-up SHOULD NOT appear in part 1.1.4.!

IF (LECMWF) THEN
  NPROMA=2047
  IF(NARGS > 0.OR.LFPART2) THEN
    IF (LFPART2) THEN
      NSMAX=NFPMAX(1)
    ELSE
      NSMAX=NUSMAX
    ENDIF
  ENDIF
  IF(ANY(SPREAD(NCONF,1,3) == (/1,601,801/))) THEN
    NCSI=4
    NCSNEC=1
    NTILES=8
  ELSEIF (NCONF == 501.OR.NCONF == 401) THEN
    NCSI=4
    NCSNEC=1
    NTILES=8
  ELSEIF (NCONF == 131) THEN
    NCSI=4
    NCSNEC=1
    NTILES=8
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
    NXMAX=1
    NVXP2=4
    IF (LSOLV) THEN
      NVXP2=NVXP2+3
    ENDIF
  ELSEIF (NCONF == 911.OR.NCONF == 912) THEN
    NFLEVG = 1
    NXMAX=1
  ELSEIF(NCONF == 951) THEN
    NXMAX=1
  ENDIF
ENDIF

IF (.NOT. LELAM) THEN
  NMSMAX =NSMAX
  NVARMAX=NSMAX
ENDIF

!*       1.2 READ NAMELISTS THEN OVERWRITE WITH COMMAND LINE ARGUMENT

! k.y.: All checkings about GFL attributes (parts 1.2.2, 1.2.4, 1.3.3,
!       1.9.1, 1.9.2, 1.9.3, 1.9.4 and maybe also 1.10.1 to 1.10.6),
!       and some tests about GFL attributes currently done in SUDYN,
!       should be gathered and put in a specific routine
!       (SUCTRL_GFLATTR) in the future (planned for CY32T1).

!        1.2.1  Read NAMDIM and NAMGFL

CALL POSNAM(NULNAM,'NAMDIM')
READ(NULNAM,NAMDIM)
CALL POSNAM(NULNAM,'NAMGFL')
READ(NULNAM,NAMGFL)

!        1.2.2  Some consistency checks for GFL attributes.

! * Attribute LVSPLIP:
!   - Is currently coded only for ozone O3.
!   - Exclude some semi-Lagrangian interpolators.
!   - Variable LVSPLIP is set to .TRUE. if the attribute LVSPLIP
!     is .TRUE. for at least one of the GFL variables.

IF (YQ_NL%LVSPLIP &
 & .OR. YA_NL%LVSPLIP .OR. YI_NL%LVSPLIP .OR. YL_NL%LVSPLIP &
 & .OR. YR_NL%LVSPLIP .OR. YS_NL%LVSPLIP .OR. YG_NL%LVSPLIP &
 & .OR. YTKE_NL%LVSPLIP .OR. YSRC_NL%LVSPLIP .OR. YCPF_NL%LVSPLIP &
 & .OR. YSPF_NL%LVSPLIP .OR. YCVGQ_NL%LVSPLIP.OR. YQVA_NL%LVSPLIP &
 & .OR. YSDSAT_NL%LVSPLIP .OR. YCVV_NL%LVSPLIP &
 & .OR. YUOM_NL%LVSPLIP .OR. YUAL_NL%LVSPLIP &
 & .OR. YDOM_NL%LVSPLIP .OR. YDAL_NL%LVSPLIP &
 & .OR. YUEN_NL%LVSPLIP .OR. YUNEBH_NL%LVSPLIP &
 & .OR. ANY(YGHG_NL(:)%LVSPLIP) &
 & .OR. ANY(YTRAC_NL(:)%LVSPLIP) &
 & .OR. ANY(YGRG_NL(:)%LVSPLIP) &
 & .OR. ANY(YAERO_NL(:)%LVSPLIP) &
 & .OR. ANY(YFORC_NL(:)%LVSPLIP) &
 & .OR. ANY(YEZDIAG_NL(:)%LVSPLIP) &
 & .OR. ANY(YEXT_NL(:)%LVSPLIP) &
 & ) THEN
  CALL ABOR1('SUDIM1, CALL ABOR1: LVSPLIP can only be used with YO3')
ENDIF

IF (YO3_NL%LVSPLIP .AND. (YO3_NL%LSLHD.OR.YO3_NL%LQM.OR.YO3_NL%LQMH &
  &                       .OR. YO3_NL%LRSPLINE .OR. YO3_NL%LHV) ) THEN
  CALL ABOR1('SUDIM1: if YO3_NL%LVSPLIP == .T., all others YO3_NL interpolation descriptors must be .F.!')
ENDIF

LVSPLIP = LVSPLIP.OR. (YQ_NL%LVSPLIP .OR. &
   &               YA_NL%LVSPLIP .OR. &
   &               YI_NL%LVSPLIP .OR. &
   &               YL_NL%LVSPLIP .OR. &
   &               YR_NL%LVSPLIP .OR. &
   &               YS_NL%LVSPLIP .OR. &
   &               YG_NL%LVSPLIP .OR. &
   &               YTKE_NL%LVSPLIP .OR. &
   &               YSRC_NL%LVSPLIP .OR. &
   &               YO3_NL%LVSPLIP .OR. &
   &               YCPF_NL%LVSPLIP .OR. &
   &               YSPF_NL%LVSPLIP .OR. &
   &               YCVGQ_NL%LVSPLIP.OR. &
   &               YQVA_NL%LVSPLIP.OR. &
   &               YSDSAT_NL%LVSPLIP.OR. &
   &               YCVV_NL%LVSPLIP.OR. &
   &               YUOM_NL%LVSPLIP.OR. &
   &               YUAL_NL%LVSPLIP.OR. &
   &               YDOM_NL%LVSPLIP.OR. &
   &               YDAL_NL%LVSPLIP.OR. &
   &               YUEN_NL%LVSPLIP.OR. &
   &               YUNEBH_NL%LVSPLIP)

DO JGFL=1,JPGHG
  LVSPLIP = LVSPLIP.OR.(YGHG_NL(JGFL)%LVSPLIP)
ENDDO

DO JGFL=1,JPTRAC
  LVSPLIP = LVSPLIP.OR.(YTRAC_NL(JGFL)%LVSPLIP)
ENDDO

DO JGFL=1,JPGRG
  LVSPLIP = LVSPLIP.OR.(YGRG_NL(JGFL)%LVSPLIP)
ENDDO

DO JGFL=1,JPAERO
  LVSPLIP = LVSPLIP.OR.(YAERO_NL(JGFL)%LVSPLIP)
ENDDO

DO JGFL=1,JPFORC
  LVSPLIP = LVSPLIP.OR.(YFORC_NL(JGFL)%LVSPLIP)
ENDDO

DO JGFL=1,JPEZDIAG
  LVSPLIP = LVSPLIP.OR.(YEZDIAG_NL(JGFL)%LVSPLIP)
ENDDO

DO JGFL=1,SIZE(YEXT_NL)
  LVSPLIP = LVSPLIP.OR.(YEXT_NL(JGFL)%LVSPLIP)
ENDDO

! * Attribute LHV: is currently coded only for ozone O3.
!   If LHV=T, semi-Lagrangian interpolations cannot be spline or SLHD interp.

IF (YQ_NL%LHV .OR. YA_NL%LHV .OR. YI_NL%LHV .OR. YL_NL%LHV &
 & .OR. YR_NL%LHV .OR. YS_NL%LHV .OR. YG_NL%LHV &
 & .OR. YTKE_NL%LHV .OR. YSRC_NL%LHV .OR. YCPF_NL%LHV &
 & .OR. YSPF_NL%LHV .OR. YCVGQ_NL%LHV .OR. YQVA_NL%LHV &
 & .OR. YSDSAT_NL%LHV .OR. YCVV_NL%LHV &
 & .OR. YUOM_NL%LHV .OR. YUAL_NL%LHV &
 & .OR. YDOM_NL%LHV .OR. YDAL_NL%LHV &
 & .OR. YUEN_NL%LHV .OR. YUNEBH_NL%LHV &
 & .OR. ANY(YGHG_NL(:)%LHV) &
 & .OR. ANY(YTRAC_NL(:)%LHV) &
 & .OR. ANY(YGRG_NL(:)%LHV) &
 & .OR. ANY(YAERO_NL(:)%LHV) &
 & .OR. ANY(YFORC_NL(:)%LHV) &
 & .OR. ANY(YEZDIAG_NL(:)%LHV) &
 & .OR. ANY(YEXT_NL(:)%LHV) &
 & ) THEN
  CALL ABOR1('SUDIM1, CALL ABOR1: LHV can only be used with YO3')
ENDIF

IF (YO3_NL%LHV .AND. (YO3_NL%LSLHD.OR.YO3_NL%LRSPLINE) ) THEN
  CALL ABOR1('SUDIM1 CALL ABOR1: if YO3_NL%LHV == .T., YO3_NL%LSLHD and YO3_NL%LRSPLINE can not be .T.!')
ENDIF

! * Attribute LSLHD: variable LSLHD is set to .TRUE. if the attribute LSLHD
!   is .TRUE. for at least one of the GFL variables.

LSLHD = LSLHD.OR. (YQ_NL%LSLHD .OR. &
   &               YA_NL%LSLHD .OR. &
   &               YI_NL%LSLHD .OR. &
   &               YL_NL%LSLHD .OR. &
   &               YR_NL%LSLHD .OR. & 
   &               YS_NL%LSLHD .OR. &
   &               YG_NL%LSLHD .OR. &
   &               YTKE_NL%LSLHD .OR. &
   &               YSRC_NL%LSLHD .OR. &
   &               YO3_NL%LSLHD .OR. &
   &               YCPF_NL%LSLHD .OR. &
   &               YSPF_NL%LSLHD .OR. &
   &               YCVGQ_NL%LSLHD.OR. &
   &               YQVA_NL%LSLHD.OR. &
   &               YSDSAT_NL%LSLHD.OR. &
   &               YCVV_NL%LSLHD.OR. &
   &               YUOM_NL%LSLHD.OR. &
   &               YUAL_NL%LSLHD.OR. &
   &               YDOM_NL%LSLHD.OR. &
   &               YDAL_NL%LSLHD.OR. &
   &               YUEN_NL%LSLHD.OR. &
   &               YUNEBH_NL%LSLHD)

DO JGFL=1,JPGHG
  LSLHD = LSLHD.OR.(YGHG_NL(JGFL)%LSLHD) 
ENDDO

DO JGFL=1,JPTRAC
  LSLHD = LSLHD.OR.(YTRAC_NL(JGFL)%LSLHD)
ENDDO

DO JGFL=1,JPGRG
  LSLHD = LSLHD.OR.(YGRG_NL(JGFL)%LSLHD) 
ENDDO

DO JGFL=1,JPAERO
  LSLHD = LSLHD.OR.(YAERO_NL(JGFL)%LSLHD) 
ENDDO

DO JGFL=1,JPFORC
  LSLHD = LSLHD.OR.(YFORC_NL(JGFL)%LSLHD)
ENDDO

DO JGFL=1,JPEZDIAG
  LSLHD = LSLHD.OR.(YEZDIAG_NL(JGFL)%LSLHD)
ENDDO

DO JGFL=1,SIZE(YEXT_NL)
  LSLHD = LSLHD.OR.(YEXT_NL(JGFL)%LSLHD)
ENDDO

! * Attribute LGP for CPF and SPF:

IF (.NOT.LECMWF .AND. (NCONF == 1 .OR. NCONF == 801 .OR. NCONF == 701 &
   & .OR. NCONF == 401 .OR. NCONF == 501 &
   & .OR. NCONF == 601 .OR. NCONF == 131) .AND. LMPHYS) THEN

  IF(LRRGUST) THEN
    YCPF_NL%LGP=.TRUE.
    YSPF_NL%LGP=.TRUE.
  ELSEIF((LNEBN.OR.LNEBR).AND.(.NOT.LRRGUST)) THEN
    YCPF_NL%LGP=.TRUE.
  ENDIF
ENDIF

!        1.2.3  Some consistency checks and resettings for dimensioning variables.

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

!        1.2.4  Some consistency checks for GRIB codes for GFL.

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

!        1.2.5  Read NAMGEM, NAMDPHY and NAMMCC.

IF ((NCONF == 911) .AND. (NARGS == 0)) THEN
  ! * one needs RSTRET to compute a correct default value for (NSMAX,NDGLG)
  !   once known NSMIN, if command line is not activated (default=1).
  RSTRET=1._JPRB
  CALL POSNAM(NULNAM,'NAMGEM')
  READ(NULNAM,NAMGEM)
ENDIF

CALL POSNAM(NULNAM,'NAMDPHY')
READ(NULNAM,NAMDPHY)

CALL POSNAM(NULNAM,'NAMMCC')
READ(NULNAM,NAMMCC)

!        1.2.6  Some consistency checks and resettings for command line
!               variables.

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

  !      ALADIN SETTINGS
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

!*       1.3 MISCELLANEOUS CHECKINGS AND RESETTINGS.

!        1.3.1  Check and reset dimensions for configurations 911 and 912.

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

!        1.3.2  Model error setup, and reading of namelist NAMMODERR.

! Model error setup
NTYPE_MODERR=0
NDIM_MODERR=0
NSERR=0
LBGMODERR=.false.
LFGMODERR=.false.
ALPHAQ=0.0_JPRB
WEAK4D_INTERV=0.0_JPRB
LQEQB=.false.
LJQBAL=.true.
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

  LFGMODERR=(NUPTRA>0).OR.(NTYPE_MODERR==2).OR.(NTYPE_MODERR==3)

  CALL POSNAM(NULNAM,'NAMMODERR')
  READ(NULNAM,NAMMODERR)

  IF (NSERR<0) NSERR=NSMAX

  WRITE(NULOUT,*)'NTYPE_MODERR=',NTYPE_MODERR
  WRITE(NULOUT,*)'WEAK4D_INTERV=',WEAK4D_INTERV
  WRITE(NULOUT,*)'LFGMODERR=',LFGMODERR
  WRITE(NULOUT,*)'LBGMODERR=',LBGMODERR
  WRITE(NULOUT,*)'NSERR=',NSERR
  WRITE(NULOUT,*)'ALPHAQ=',ALPHAQ
  WRITE(NULOUT,*)'TSTEP_ERR=',TSTEP_ERR
  WRITE(NULOUT,*)'LQEQB=',LQEQB
  WRITE(NULOUT,*)'LJQBAL=',LJQBAL
  WRITE(NULOUT,*)'LJQVCOR,LJQHCOR=',LJQVCOR,LJQHCOR
  WRITE(NULOUT,*)'LMODERR_PERIODIC=',LMODERR_PERIODIC
  WRITE(NULOUT,*)'NPRTMODERR=',NPRTMODERR

  IF (NTYPE_MODERR<1) CALL ABOR1('SUDIM1: NTYPE_MODERR<1 no model error.')
  IF (NTYPE_MODERR>4) CALL ABOR1('SUDIM1: NTYPE_MODERR invalid.')
  IF (ALPHAQ<=0.0_JPRB) CALL ABOR1('SUDIM1: ALPHAQ negative.')
  IF (NSERR>NSMAX) CALL ABOR1('SUDIM1: NSERR>NSMAX')
  IF (TSTEP_ERR<0.0_JPRB) CALL ABOR1('SUDIM1: TSTEP_ERR<0.')
  IF (WEAK4D_INTERV<0.0_JPRB) CALL ABOR1('SUDIM1: WEAK4D_INTERV<0.')
ENDIF

!        1.3.3  Reset the GFL attributes LSP and LGP for configurations
!               where there is no GFL at all.

IF(ANY(SPREAD(NCONF,1,11) ==&
   & (/201,202,421,422,521,522,911,912,923,931,932/))) THEN  
  ! * reset the LSP attribute to .FALSE. for all GFL variables.
  !   (there are no GFL variables for such configurations).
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
  YUOM_NL%LSP= .FALSE.
  YUAL_NL%LSP= .FALSE.
  YDOM_NL%LSP= .FALSE.
  YDAL_NL%LSP= .FALSE.
  YUEN_NL%LSP= .FALSE.
  YUNEBH_NL%LSP= .FALSE.
  YGHG_NL(:)%LSP= .FALSE.
  YTRAC_NL(:)%LSP= .FALSE.
  YGRG_NL(:)%LSP= .FALSE.
  YAERO_NL(:)%LSP= .FALSE.
  YFORC_NL(:)%LSP= .FALSE.
  YEZDIAG_NL(:)%LSP= .FALSE.
  YEXT_NL(:)%LSP= .FALSE.
  ! * reset the LGP attribute for all GFL variables.
  !   (there are no GFL variables for such configurations).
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
  YUOM_NL%LGP= .FALSE.
  YUAL_NL%LGP= .FALSE.
  YDOM_NL%LGP= .FALSE.
  YDAL_NL%LGP= .FALSE.
  YUEN_NL%LGP= .FALSE.
  YUNEBH_NL%LGP= .FALSE.
  YGHG_NL(:)%LGP= .FALSE.
  YTRAC_NL(:)%LGP= .FALSE.
  YGRG_NL(:)%LGP= .FALSE.
  YAERO_NL(:)%LGP= .FALSE.
  YFORC_NL(:)%LGP= .FALSE.
  YEZDIAG_NL(:)%LGP= .FALSE.
  YEXT_NL(:)%LGP= .FALSE.
ENDIF

!        1.3.4  Miscellaneous checkings and resettings.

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
  IF(NCONF == 701)THEN
    LADER=.FALSE.
  ELSE
    LADER=.TRUE.
  ENDIF
  IF ((NCONF == 131.AND.NSTOP == 0).AND..NOT.LLNMI) THEN
  ELSEIF ((NCONF == 131.AND.NSTOP == 0).AND.LLNMI) THEN
  ELSEIF (NCONF == 701) THEN
    IF (LSOLV) THEN
      NVXP2=7
    ELSE
      NVXP2=4
    ENDIF
  ELSE
  ENDIF
ELSEIF(ANY(SPREAD(NCONF,1,6) ==&
   & (/201,202,421,422,521,522/))) THEN  
  NCSI=0
  NCSNEC=0
  NTILES=0
  NFLEVG=1
  NRLEVX=1
  LSPT = .FALSE.
  NFC2D = 1
  LVOR=.TRUE.
  LADER=.TRUE.
  IF (LSLAG) THEN
    LUVDER=.FALSE.
  ELSE
    LUVDER=.TRUE.
  ENDIF
ELSEIF(ANY(SPREAD(NCONF,1,2) == (/911,912/))) THEN
  NFLEVG=1
  NRLEVX=1
  NDLON =1
  NCMAX=NSMAX
  NTMAX=NSMAX
  LSPT = .FALSE.
  NFC2D =0
  NVCLIS=0
  NTSSG=0
  NTOZ1D=0
  NTOZ2D=0
  NTOZ3D=0
  LVOR=.FALSE.
  LADER=.FALSE.
  LUVDER=.FALSE.
ELSEIF (ANY(SPREAD(NCONF,1,3) == (/923,931,932/))) THEN
  LSPT = .FALSE.
  NFC2D =0
  NTSSG=0
  NVCLIS=0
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

IF( LSLPHY ) THEN
  IF(LPC_FULL)THEN
    NVTEND=8
  ELSE
    NVTEND=4
  ENDIF
ENDIF

!        1.3.5  Tests of consistency between YOMPHY and YOMDPHY

IF (NTSSG == 1) THEN
  CALL ABOR1('SUDIM1: NTSSG == 1 IS NOT IMPLEMENTED FOR MESSAGE PASSING')
ENDIF
IF (LOZONE) THEN
  IF (NVCLIS*(NTOZ1D+NTOZ2D+NTOZ3D) < 4) THEN
    CALL ABOR1('SUDIM1: LOZONE INCONSISTENT WITH YOMDPHY ')
  ENDIF
ENDIF
IF (LMPHYS.AND.(LNEBN.AND.(LNEBCO.OR.LGWDC))) THEN
  WRITE(NULERR,&
   & FMT='('' LNEBN INCONSISTENT WITH OTHER CLOUDINESS SCHEMES '')')  
  WRITE(NULOUT,*) 'LNEBN=',LNEBN,' LNEBCO='&
   & ,LNEBCO,' LGWDC=',LGWDC  
  CALL ABOR1('SUDIM1: ABOR1 CALLED')
ENDIF
IF(NVEXTR < NVEXTRDYN) THEN
  WRITE(NULERR,*) ' SUDIM1: NVEXTR=',NVEXTR,' NVEXTRDYN=',NVEXTRDYN
  CALL ABOR1('SUDIM1: NVEXTR can not be < NVEXTRDYN')
ENDIF
IF (NTSSG > 0.AND..NOT.LMCC01)THEN
  CALL ABOR1('SUDIM1: NTSSG MUST BE 0 IF UPDCLISM IS NOT CALLED')
ENDIF

!        1.3.6  Tests of consistency in settings for ozone (ECMWF)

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
WRITE(NULOUT,*) ' NVXP = ',NVXP,' NVXP2 = ',NVXP2
WRITE(NULOUT,*) ' NCXP = ',NCXP, &
 & ' NTILES = ',NTILES  
WRITE(NULOUT,*) ' NTVG = ',NTVG
WRITE(NULOUT,*) ' NLOA = ',NLOA,' NLOE = ',NLOE
WRITE(NULOUT,*)&
 & ' NVEXTR = ',NVEXTR,' NVXTR2 = ',NVXTR2,&
 & ' NVTEND =',NVTEND,' NVEXTRDYN = ',NVEXTRDYN  
WRITE(NULOUT,*) ' NCEXTR= ',NCEXTR
WRITE(NULOUT,*)' NVCLIS = ',NVCLIS,' NTSSG = ',NTSSG, &
 & ' NTOZ1D = ',NTOZ1D,' NTOZ2D = ',NTOZ2D,' NTOZ3D = ',NTOZ3D, &
 & ' LTPROF = ',LTPROF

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


IF(NVXP > JPVXP) THEN
  WRITE(NULERR,'(''NVXP MUST BE SMALLER OR EQ. TO JPVXP'')')
  CALL ABOR1(' PROBLEM WITH NVXP ')
ENDIF
IF(NCXP > JPCXP) THEN
  WRITE(NULERR,'(''NCXP MUST BE SMALLER OR EQ. TO JPCXP'')')
  CALL ABOR1(' PROBLEM WITH NCXP ')
ENDIF

!*       1.9  CHECK REPRESENTION FOR GFL FIELDS

!*       1.9.1  check for all GFL that LGP and LSP are not both TRUE.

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
IF(YSDSAT_NL%LGP.AND.YSDSAT_NL%LSP) THEN
  WRITE(NULERR,'(''BOTH YSDSAT_NL%LGP AND YSDSAT_NL%LSP TRUE'')')
  CALL ABOR1(' SUDIM1 ')
ENDIF
IF(YCVV_NL%LGP.AND.YCVV_NL%LSP) THEN
  WRITE(NULERR,'(''BOTH YCVV_NL%LGP AND YCVV_NL%LSP TRUE'')')
  CALL ABOR1(' SUDIM1 ')
ENDIF
IF(YUOM_NL%LGP.AND.YUOM_NL%LSP) THEN
  WRITE(NULERR,'(''BOTH YUOM_NL%LGP AND YUOM_NL%LSP TRUE'')')
  CALL ABOR1(' SUDIM1 ')
ENDIF
IF(YUAL_NL%LGP.AND.YUAL_NL%LSP) THEN
  WRITE(NULERR,'(''BOTH YUAL_NL%LGP AND YUAL_NL%LSP TRUE'')')
  CALL ABOR1(' SUDIM1 ')
ENDIF
IF(YDOM_NL%LGP.AND.YDOM_NL%LSP) THEN
  WRITE(NULERR,'(''BOTH YDOM_NL%LGP AND YDOM_NL%LSP TRUE'')')
  CALL ABOR1(' SUDIM1 ')
ENDIF
IF(YDAL_NL%LGP.AND.YDAL_NL%LSP) THEN
  WRITE(NULERR,'(''BOTH YDAL_NL%LGP AND YDAL_NL%LSP TRUE'')')
  CALL ABOR1(' SUDIM1 ')
ENDIF
IF(YUEN_NL%LGP.AND.YUEN_NL%LSP) THEN
  WRITE(NULERR,'(''BOTH YUEN_NL%LGP AND YUEN_NL%LSP TRUE'')')
  CALL ABOR1(' SUDIM1 ')
ENDIF
IF(YUNEBH_NL%LGP.AND.YUNEBH_NL%LSP) THEN
  WRITE(NULERR,'(''BOTH YUNEBH_NL%LGP AND YUNEBH_NL%LSP TRUE'')')
  CALL ABOR1(' SUDIM1 ')
ENDIF

DO JGFL=1,JPGHG
  IF(YGHG_NL(JGFL)%LGP.AND.YGHG_NL(JGFL)%LSP) THEN
    WRITE(NULERR,'(A,I3)') ' For greenhouse gas number',JGFL
    WRITE(NULERR,'(''BOTH YGHG_NL%LGP AND YGHG_NL%LSP TRUE'')')
    CALL ABOR1(' SUDIM1 ')
  ENDIF
ENDDO

DO JGFL=1,JPTRAC
  IF(YTRAC_NL(JGFL)%LGP.AND.YTRAC_NL(JGFL)%LSP) THEN
    WRITE(NULERR,'(A,I3)') ' For diagnostic tracer number',JGFL
    WRITE(NULERR,'(''BOTH YTRAC_NL%LGP AND YTRAC_NL%LSP TRUE'')')
    CALL ABOR1(' SUDIM1 ')
  ENDIF
ENDDO

DO JGFL=1,JPGRG
  IF(YGRG_NL(JGFL)%LGP.AND.YGRG_NL(JGFL)%LSP) THEN
    WRITE(NULERR,'(A,I3)') ' For reactive gas number',JGFL
    WRITE(NULERR,'(''BOTH YGRG_NL%LGP AND YGRG_NL%LSP TRUE'')')
    CALL ABOR1(' SUDIM1 ')
  ENDIF
ENDDO

DO JGFL=1,JPAERO
  IF(YAERO_NL(JGFL)%LGP.AND.YAERO_NL(JGFL)%LSP) THEN
    WRITE(NULERR,'(A,I3)') ' For aerosol number',JGFL
    WRITE(NULERR,'(''BOTH YAERO_NL%LGP AND YAERO_NL%LSP TRUE'')')
    CALL ABOR1(' SUDIM1 ')
  ENDIF
ENDDO

DO JGFL=1,JPFORC
  IF(YFORC_NL(JGFL)%LGP.AND.YFORC_NL(JGFL)%LSP) THEN
    WRITE(NULERR,'(A,I3)') ' For forcing number',JGFL
    WRITE(NULERR,'(''BOTH YFORC_NL%LGP AND YFORC_NL%LSP TRUE'')')
    CALL ABOR1(' SUDIM1 ')
  ENDIF
ENDDO

DO JGFL=1,JPEZDIAG
  IF(YEZDIAG_NL(JGFL)%LGP.AND.YEZDIAG_NL(JGFL)%LSP) THEN
    WRITE(NULERR,'(A,I3)') ' For easy diagnostic number',JGFL
    WRITE(NULERR,'(''BOTH YEZDIAG_NL%LGP AND YEZDIAG_NL%LSP TRUE'')')
    CALL ABOR1(' SUDIM1 ')
  ENDIF
ENDDO

DO JGFL=1,SIZE(YEXT_NL)
  IF(YEXT_NL(JGFL)%LGP.AND.YEXT_NL(JGFL)%LSP) THEN
    WRITE(NULERR,'(A,I3)') ' For extra-GFL number',JGFL
    WRITE(NULERR,'(''BOTH YEXT_NL%LGP AND YEXT_NL%LSP TRUE'')')
    CALL ABOR1(' SUDIM1 ')
  ENDIF
ENDDO

!*       1.9.2  Check that LGP is TRUE for ql,qi,qs,qr,qg,TKE when the AROME
!               physics is activated.

IF(LMPA) THEN
  IF(.NOT.(YL_NL%LGP.AND.YI_NL%LGP.AND.YS_NL%LGP.AND.YR_NL%LGP.AND.&
    & YG_NL%LGP.AND.YTKE_NL%LGP)) THEN
    WRITE(NULERR,'('' AROME REQUIRES YL YI YS YR YG YTKE_NL%LGP'')')
    CALL ABOR1(' SUDIM1 ')
  ENDIF
ENDIF

!*       1.9.3  Checkings for ALARO prognostic convection variables

! * UAL and UOM should be both spectral or both grid-point when required.
IF ((YUAL_NL%LGP.AND..NOT.YUOM_NL%LGP).OR.&
    &(YUOM_NL%LGP.AND..NOT.YUAL_NL%LGP)) THEN
  WRITE(NULERR,'(''YUOM_NL%LGP AND YUAL_NL%LGP MUST BE EQUAL'')')
  CALL ABOR1(' SUDIM1 ')
ENDIF
IF ((YUAL_NL%LSP.AND..NOT.YUOM_NL%LSP).OR.&
    &(YUOM_NL%LSP.AND..NOT.YUAL_NL%LSP)) THEN
  WRITE(NULERR,'(''YUOM_NL%LSP AND YUAL_NL%LSP MUST BE EQUAL'')')
  CALL ABOR1(' SUDIM1 ')
ENDIF

! * DAL and DOM should be both spectral or both grid-point when required.
IF ((YDAL_NL%LGP.AND..NOT.YDOM_NL%LGP).OR.&
    &(YDOM_NL%LGP.AND..NOT.YDAL_NL%LGP)) THEN
  WRITE(NULERR,'(''YDOM_NL%LGP AND YDAL_NL%LGP MUST BE EQUAL'')')
  CALL ABOR1(' SUDIM1 ')
ENDIF
IF ((YDAL_NL%LSP.AND..NOT.YDOM_NL%LSP).OR.&
    &(YDOM_NL%LSP.AND..NOT.YDAL_NL%LSP)) THEN
  WRITE(NULERR,'(''YDOM_NL%LSP AND YDAL_NL%LSP MUST BE EQUAL'')')
  CALL ABOR1(' SUDIM1 ')
ENDIF

! * If LCVRA, DOM and UOM should be both spectral or both grid-point.
IF (LCVRA) THEN ! Prognostic dd but not PLIC
  IF (YDOM_NL%LGP.AND. .NOT. YUOM_NL%LGP) THEN
    WRITE(NULERR,'(''UNDER LCVRA, YDOM_NL%LGP REQUIRES YUOM_NL%LGP'')')
    CALL ABOR1(' SUDIM1 ')
  ENDIF
  IF (YDOM_NL%LSP.AND. .NOT. YUOM_NL%LSP) THEN
    WRITE(NULERR,'(''UNDER LCVRA, YDOM_NL%LSP REQUIRES YUOM_NL%LSP'')')
    CALL ABOR1(' SUDIM1 ')
  ENDIF
ENDIF

! * If L3MT or LSTRAPRO, LGP should be .TRUE. for ql,qi,qr,qs.
IF (L3MT.OR.LSTRAPRO) THEN
  IF (.NOT. (YL_NL%LGP.AND.YI_NL%LGP.AND.YR_NL%LGP.AND.YS_NL%LGP)) THEN
    WRITE(NULERR,'(''L3MT AND LSTRAPRO REQUIRE ALL YL_NL%LGP AND&
                    & YI_NL%LGP AND YR_NL%LGP AND YS_NL%LGP'')')
    CALL ABOR1(' SUDIM1 ')
  ENDIF
ENDIF

! * If L3MT, LGP should be .TRUE. for historic cloudiness
IF (L3MT) THEN
  IF (.NOT. YUNEBH_NL%LGP) THEN
    WRITE(NULERR,'(''L3MT REQUIRES YUNEBH_NL%LGP'')')
    CALL ABOR1(' SUDIM1 ')
  ENDIF
ENDIF

! * If LCVPRO, LGP should be .TRUE. for updraft variables
IF (LCVPRO) THEN
  IF (.NOT. (YUOM_NL%LGP.AND.YUAL_NL%LGP)) THEN
    WRITE(NULERR,'(''LCVPRO REQUIRES ALL YUOM_NL%LGP AND YUAL_NL%LGP'')')
    CALL ABOR1(' SUDIM1 ')
  ENDIF
ENDIF

! * If LCDDPRO, LGP should be .TRUE. for downdraft variables
IF (LCDDPRO) THEN
  IF (.NOT. (YDOM_NL%LGP.AND.YDAL_NL%LGP)) THEN
    WRITE(NULERR,'(''LCVPRO REQUIRES ALL YDOM_NL%LGP AND YDAL_NL%LGP'')')
    CALL ABOR1(' SUDIM1 ')
  ENDIF
ENDIF

! * If LENTCH, LGP should be .TRUE. for historic entrainment
IF (LENTCH) THEN
  IF (.NOT.YUEN_NL%LGP) THEN
    WRITE(NULERR,'(''LENTCH REQUIRES YUEN_NL%LGP'')')
    CALL ABOR1(' SUDIM1 ')
  ENDIF
ENDIF

!*       1.9.4  additional checkings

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

!*       1.10  CHECK for some GFL that N[GFL class] < or = JP[GFL class]
!              and compute NGEMS.

!*       1.10.1 CHECK AEROSOLS

IF(NAERO > JPAERO) THEN
  WRITE(NULERR,*)' Too many aerosols have been asked for!',&
  &' Increase parameter JPAERO in yom_ygfl.F90',&
  &' and JPOSAERO in parfpos.F90 to at least NAERO.' 
  CALL ABOR1('SUDIM1')
ENDIF
!*       1.10.2 CHECK GREENHOUSE GASES

IF(NGHG > JPGHG) THEN
  WRITE(NULERR,*)' Too many greenhouse gases have been asked for!',&
  &' Increase parameter JPGHG in yom_ygfl.F90',&
  &' and JPOSGHG in parfpos.F90 to at least NGHG.' 
  CALL ABOR1('SUDIM1')
ENDIF
!*       1.10.3 CHECK TRACERS

IF(NTRAC > JPTRAC) THEN
  WRITE(NULERR,*)' Too many tracers have been asked for!',&
  &' Increase parameter JPTRAC in yom_ygfl.F90',&
  &' and JPOSTRAC in parfpos.F90 to at least NTRAC.'
  CALL ABOR1('SUDIM1')
ENDIF
!*       1.10.4 CHECK REACTIVE GASES

IF(NGRG > JPGRG) THEN
  WRITE(NULERR,*)' Too many reactive gases have been asked for!',&
  &' Increase parameter JPGRG in yom_ygfl.F90',&
  &' and JPOSGRG in parfpos.F90 to at least NGRG.' 
  CALL ABOR1('SUDIM1')
ENDIF

!*       1.10.5 CHECK FORCINGS

IF(NGFL_FORC > JPFORC) THEN
  WRITE(NULERR,*)' Too many forcings have been asked for!',&
  &' Increase parameter JPFORC in yom_ygfl.F90',&
  &' and JPOSFORC in parfpos.F90 to at least NGFL_FORC.'
  CALL ABOR1('SUDIM1')
ENDIF

!*       1.10.6 CHECK EZDIAG

IF(NGFL_EZDIAG > JPEZDIAG) THEN
  WRITE(NULERR,*)' Too many easy diagnostics have been asked for!',&
  &' Increase parameter JPEZDIAG in yom_ygfl.F90',&
  &' and JPOSEZDIAG in parfpos.F90 to at least NGFL_EZDIAG.'
  CALL ABOR1('SUDIM1')
ENDIF

!*       1.10.7 Total number of GEMS fields

! k.y.: does the calculation of NGEMS require the inclusion of NGFL_FORC
!       and NGFL_EZDIAG?
NGEMS=NGHG+NGRG+NAERO+NTRAC
CALL GSTATS(1934,1)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUDIM1',1,ZHOOK_HANDLE)
END SUBROUTINE SUDIM1
