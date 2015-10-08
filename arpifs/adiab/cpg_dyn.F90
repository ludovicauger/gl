#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE CPG_DYN(YDGEOMETRY,YDGMV,&
 ! --- INPUT ----------------------------------------------------------
 & KST,KEND,PBETADT,PDT,&
 & PSLHDA,PSLHDD0,&
 & YDCSGEOM,YDGSGEOM,YDOROG,POROGL,POROGM,&
 & PRE0,PRDELP0,PUVH0,&
 & PHI0,PHIF0,PRCP0,&
 & PCTY0,PKENE0,&
 & PVCRS0,PVCW0F,PWDLW0F,&
 & PVCRSSA9F,PRDLR0,PRDLR9,&
 & PLSM,PTSOL,PQSOL,&
 & PATND,PDBBC,PRDPHI,PGWT0,PGWT9,&
 & PNHXT0,PNHXT9,&
 & PGFL,&
 ! --- INPUT/OUTPUT ---------------------------------------------------
 & KSETTLOFF,PGFLPC,PGWS,PGMV,PGMVS,&
 & PB1,PB2,PGMVT1,PGMVT1S,PGFLT1,PGMVTNDSI,&
 & PTRAJ_SLAG)

! -------------------------------------------------------------
!**** *CPG_DYN* - Grid point calculations: non lagged dynamics.

!     Purpose.
!     --------
!           Grid point calculations non lagged dynamics.
!           + simple physics.

!           Abbreviation "vwv" stands for "vertical wind variable".

!**   Interface.
!     ----------
!        *CALL* *CPG_DYN(...)*

!        Explicit arguments :
!        --------------------

!     INPUT:
!     ------
!        KST       : first element of work.
!        KEND      : last element of work.
!        PBETADT   : BETADT or 0 according to configuration.
!        PDT       : For a leap-frog scheme (three time level scheme):
!                     'dt' at the first time-step, '2 dt' otherwise.
!                    For a 2TL SL scheme: timestep 'dt'.
!        PSLHDA    : Scaling factor of the deformation in f(d) function
!                    (including the model resolution correction)
!        PSLHDD0   :  Treshold for deformation tensor enhancement
!        YDCSGEOM  : structure for computational sphere horizontal geometry
!        YDGSGEOM  : structure for geographical sphere horizontal geometry
!        YDOROG    : structure for orography
!        POROGL    : zonal component of "rssavnabla(surf orography)"
!        POROGM    : meridian component of "rssavnabla(surf orography)"
!        PRE0      : hydrostatic pressure "prehyd" at half levels at time t.
!        PRDELP0   : 1/(hydrostatic pressure depth of layers) at t.
!        PUVH0     : horizontal wind at time t at half levels.
!        PHI0      : geopotential height "gz" at t at half levels.
!        PHIF0     : geopotential height "gz" at t at full levels.
!        PRCP0     : contains "cp", "R" and "Kap=R/Cp" at t.
!        PCTY0     : contains vertical velocities, vertical integral of divergence at t.
!        PKENE0    : kinetic energy at t.
!        PVCRS0    : array containing quantities for LVERCOR=T (for ex. rs/a) at t.
!        PVCW0F    : pseudo-vertical velocity " W = Drs/Dt " at full levels at t.
!        PWDLW0F   : vertical velocity " w = Dr/Dt " at full levels at t.
!        PVCRSSA9F : "rs/a" at full levels at t-dt.
!        PRDLR0    : array containing "r/a", "a/r", "grad(r/a)" at t.
!        PRDLR9    : array containing "r/a", "a/r" at t-dt.
!        PLSM      : land-sea mask.
!        PTSOL     : surface temperature.
!        PQSOL     : surface specific humidity.
!        PATND     : adiabatic Lagrangian tendencies.
!        PDBBC     : [D (r**2/a**2) (Gw)_surf / Dt]_adiab if lrwsdlr.and.lrwsdlr2=T.
!                    [D (Gw)_surf / Dt]_adiab otherwise.
!        PRDPHI    : pre/(Rd T prehyd [Delta log(prehyd)]) at t.
!        PGWT0     : [Gw] at t (LGWADV=T only; levels: see in CPG_GP).
!        PGWT9     : [Gw] at t-dt (LGWADV=T only; levels: see in CPG_GP).
!        PNHXT0    : "X" at full levels at t, diagnosed in CPG_GP.
!        PNHXT9    : "X" at full levels at t-dt, diagnosed in CPG_GP.
!        PGFL      : unified_treatment grid-point fields at t.

!     INPUT/OUTPUT:
!     -------------
!        PGFLPC    : unified_treatment grid-point fields at t (3TL PC only)
!        PGWS      : (r**2/a**2)_surf [Gw]_surf at t if lrwsdlr.and.lrwsdlr2=T
!                    [Gw]_surf at t otherwise (LRDBBC only).
!        PGMV      : GMV variables at t-dt and t.
!        PGMVS     : GMVS variables at t-dt and t.
!        PB1       : "SLBUF1" buffer.
!        PB2       : "SLBUF2" buffer.
!        PGMVT1    : GMV variables at t+dt.
!        PGMVT1S   : GMVS variables at t+dt.
!        PGFLT1    : t+dt term for the unified_treatment of grid-point fields
!                    (as input contains the non lagged physics).
!        PGMVTNDSI : GMV: tendency due to linear terms (for DDH).
!        PTRAJ_SLAG: Stored SL quantities for TL/AD models

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ARPEGE documentation about Eulerian and semi-Lagrangian schemes.

! Author
! ------
!   09-Aug-2001 K. YESSAD after part 7 of CPG. 

! Modifications
! -------------
!   04 JAN 2002: K.YESSAD - pruning; thin layer hyp relaxation for SL.
!   Modified 03-2002  J.Vivoda : PC schemes for NH dynamics (LPC_XXXX keys)
!   Modified 02-02-05 by C. Temperton: Changed call to 
!                        STORE_TRAJ_SLAG (for LSPRT=.T.)
!   Modified 09-2002  P.Smolikova : variable d4 in NH
!   Modified 08-2002 C. Smith : use "w" as prognostic variable in the
!    semi-lag advection of vertical divergence in the NH model.
!   Modified 01-2003  P.Smolikova : variable d4 in 2tl PC NH
!   Modified 2003-03-16 M.Hamrud - Revised data flow (GFL)
!   Modified 2003-07-17 C. Fischer - psvdauxt0* come from pgmv
!   Modified 2003-08-25 F. Vana - SL diffusion
!   Modified 2003-08 P. Smolikova : option LRDBBC
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   M.Hortal 01-Dec-2003 Extra-fields coming from the dynamics
!      Jan-2004 K. YESSAD  remove PZ(Z)SPT.. arrays and use PGMVS instead.
!      Jan-2004 K. YESSAD  use PB1 and PB2 as dummy arguments.
!      Jan-2004 K. YESSAD  make the code valid for any value of NFLSA.
!   10-Jun-2004 J. Masek   NH cleaning (LPC_NOTR)
!   01-Jul-2004 K. Yessad  Make clearer the tests for PC scheme.
!   Modified 2004-11 F. Vana - MSLB[1,2]DEF0 replaced by MSLB2KAPPA
!   12-Jan-2005 K. Yessad: GNHPDVD replaced by GP./GNH. routines in CPG_GP.
!   20-Feb-2005 J. Vivoda  3TL PC Eulerian scheme, GWADV scheme for PC_FULL
!   06-Jun-2006 S. Malardel: add calls for large scale forcing (CALL CP_FORCING)
!   08-Jun-2006 F. Vana   PSLHDA and PSLHDD0 fields to LACDYN
!   K. Yessad 07-02-2007: Splitting alti/surf for (gw) in NH+LGWADV.
!   K. Yessad 07-03-2007: Remove useless (gw)_surf interpolations in NH+LGWADV.
!   17-Apr-2007 S. Ivatek-S Over dimensioning of PGPNH to NFGPNH+1, boundary
!                           checking problem if NFGPNH=0 bf
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   09-Sep-2008 J. Masek  Dataflow for flow deformation along pressure levels
!   K. Yessad (Dec 2008): remove dummy CDLOCK + cleanings
!   F. Vana 13-Jan-2009: Storing KAPPA for TL/AD of SLHD
!   K. Yessad (Nov 2009): cleanings, DT/Dt now pre-computed in CPG_GP.
!   K. Yessad (Nov 2009): prune lpc_old.
!   K. Yessad (Dec 2009): deep-layer NH dynamics for LGWADV=F.
!   K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
!   E. Bazile  19-01-2011 : Modified CP_FORCING input.
!   K. Yessad (Nov 2011): various contributions, call CP_FORCING moved in CPG_GP.
!   F. Vana    19-03-2012 : supression of storing not available values
!   K. Yessad (Nov 2012): simplify testings.
!   F. Vana  28-Nov-2013 : Redesigned trajectory handling
!   F. Vana    13-Feb-2014 Specific buffer for KAPPAT.
!   M. Diamantakis (Dec 2013): code for LSETTLSVF=true
!   T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!   K. Yessad (July 2014): Move some variables.
!   O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!   O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
! End Modifications
!------------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGMV   , ONLY : TGMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOEPHY   , ONLY : YREPHY
USE YOMCT0   , ONLY : LSLAG, LTWOTL
USE YOM_YGFL , ONLY : YGFL
USE YOMPHY   , ONLY : YRPHY
USE YOMDYN   , ONLY : YRDYN
USE YOMDYNA  , ONLY : LSLHD, LSLHD_STATIC
USE YOPHLC   , ONLY : YRPHLC
USE PTRSLB1  , ONLY : YRPTRSLB1
USE PTRSLB2  , ONLY : YRPTRSLB2
USE PAR_RDLR , ONLY : JP_DIMR0, JP_DIMR9
USE YOMMDDH  , ONLY : YRMDDH
USE YOMCSGEOM, ONLY : TCSGEOM
USE YOMGSGEOM, ONLY : TGSGEOM
USE YOMOROG  , ONLY : TOROG
USE INTDYN_MOD,ONLY : YYTVC0, YYTTND, YYTHW0, YYTCTY0, YYTRCP0
USE YOMTRAJ  , ONLY : TRAJ_SLAG_TYPE,  LPRTTRAJ, LTRAJSAVE, LTRAJSLAG
USE YOMLUN   , ONLY : NULOUT
USE YOMRIP   , ONLY : YRRIP

!    ------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGMV) , INTENT(INOUT) :: YDGMV
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KSETTLOFF(YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBETADT
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSLHDA(YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSLHDD0(YDGEOMETRY%YRDIM%NPROMA)
TYPE(TCSGEOM)     ,INTENT(IN)    :: YDCSGEOM
TYPE(TGSGEOM)     ,INTENT(IN)    :: YDGSGEOM
TYPE(TOROG)       ,INTENT(IN)    :: YDOROG
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL(YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM(YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRE0(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUVH0(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG,YYTHW0%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHI0(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHIF0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRCP0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTRCP0%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCTY0(YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG,YYTCTY0%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKENE0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCRS0(YDGEOMETRY%YRDIM%NPROMVC,0:YDGEOMETRY%YRDIMV%NFLEVG,YYTVC0%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCW0F(YDGEOMETRY%YRDIM%NPROMVC,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWDLW0F(YDGEOMETRY%YRDIM%NPROMDLW,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCRSSA9F(YDGEOMETRY%YRDIM%NPROMVC,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDLR0(YDGEOMETRY%YRDIM%NPROMDLR,0:YDGEOMETRY%YRDIMV%NFLEVG,JP_DIMR0)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDLR9(YDGEOMETRY%YRDIM%NPROMDLR,0:YDGEOMETRY%YRDIMV%NFLEVG,JP_DIMR9)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSM(YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSOL(YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQSOL(YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PATND(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTTND%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDBBC(YDGEOMETRY%YRDIM%NPROMNH)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDPHI(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGWT0(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGWT9(YDGEOMETRY%YRDIM%NPROMNH,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNHXT0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNHXT9(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLPC(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YGFL%NDIMPC)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGWS(YDGEOMETRY%YRDIM%NPROMNH)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGMV%NDIMGMV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVS(YDGEOMETRY%YRDIM%NPROMA,YDGMV%NDIMGMVS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB1(YDGEOMETRY%YRDIM%NPROMA,YRPTRSLB1%NFLDSLB1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB2(YDGEOMETRY%YRDIM%NPROMA,YRPTRSLB2%NFLDSLB2) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVT1(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YDGMV%YT1%NDIM) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVT1S(YDGEOMETRY%YRDIM%NPROMA,YDGMV%YT1%NDIMS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLT1(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YGFL%NDIM1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVTNDSI(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YRMDDH%NDIMSIGMV)
TYPE (TRAJ_SLAG_TYPE), INTENT(INOUT) :: PTRAJ_SLAG
!     ------------------------------------------------------------------
INTEGER(KIND=JPIM) :: JGFL, JJOFF
REAL(KIND=JPRB) :: ZTSTEP
REAL(KIND=JPRB) :: ZWRL95(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "cpeuldyn.intfb.h"
#include "lacdyn.intfb.h"
#include "vdiflcz.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPG_DYN',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NDIM=>YGFL%NDIM, NDIM1=>YGFL%NDIM1, NDIMPC=>YGFL%NDIMPC, &
 & NUMFLDS=>YGFL%NUMFLDS, YCOMP=>YGFL%YCOMP, YQ=>YGFL%YQ, &
 & NPROMA=>YDDIM%NPROMA, NPROMDLR=>YDDIM%NPROMDLR, NPROMDLW=>YDDIM%NPROMDLW, &
 & NPROMNH=>YDDIM%NPROMNH, NPROMVC=>YDDIM%NPROMVC, &
 & NFLEN=>YDDIMV%NFLEN, NFLEVG=>YDDIMV%NFLEVG, NFLSA=>YDDIMV%NFLSA, &
 & L2TLFF=>YRDYN%L2TLFF, LADVF=>YRDYN%LADVF, LSETTLSVF=>YRDYN%LSETTLSVF, &
 & LSLHDHEAT=>YRDYN%LSLHDHEAT, &
 & LEPHYS=>YREPHY%LEPHYS, &
 & NDIMGMV=>YDGMV%NDIMGMV, NDIMGMVS=>YDGMV%NDIMGMVS, YT0=>YDGMV%YT0, &
 & YT1=>YDGMV%YT1, YT9=>YDGMV%YT9, &
 & NDIMSIGMV=>YRMDDH%NDIMSIGMV, &
 & LSPHLC=>YRPHLC%LSPHLC, &
 & MSLB1C9=>YRPTRSLB1%MSLB1C9, MSLB1GFL9=>YRPTRSLB1%MSLB1GFL9, &
 & MSLB1SP9=>YRPTRSLB1%MSLB1SP9, MSLB1T0=>YRPTRSLB1%MSLB1T0, &
 & MSLB1T9=>YRPTRSLB1%MSLB1T9, MSLB1U0=>YRPTRSLB1%MSLB1U0, &
 & MSLB1U9=>YRPTRSLB1%MSLB1U9, MSLB1UR0=>YRPTRSLB1%MSLB1UR0, &
 & MSLB1V0=>YRPTRSLB1%MSLB1V0, MSLB1V9=>YRPTRSLB1%MSLB1V9, &
 & MSLB1VR0=>YRPTRSLB1%MSLB1VR0, MSLB1WR0=>YRPTRSLB1%MSLB1WR0, &
 & NFLDSLB1=>YRPTRSLB1%NFLDSLB1, &
 & MSLB2KAPPA=>YRPTRSLB2%MSLB2KAPPA, MSLB2KAPPAT=>YRPTRSLB2%MSLB2KAPPAT, &
 & MSLB2URL=>YRPTRSLB2%MSLB2URL, MSLB2VRL=>YRPTRSLB2%MSLB2VRL, &
 & MSLB2WRL=>YRPTRSLB2%MSLB2WRL, NFLDSLB2=>YRPTRSLB2%NFLDSLB2, &
 & TSTEP=>YRRIP%TSTEP, LMPHYS=>YRPHY%LMPHYS)

!     ------------------------------------------------------------------

!*       2.    Semi-lagrangian scheme
!              ----------------------

!* Cases nsiter=0, predictor and corrector for lpc_full.

IF (LSLAG) THEN

!*       2.1   Semi-lagrangian dynamics (not lagged part).

  CALL LACDYN(YDGEOMETRY,YDGMV,&
   ! --- INPUT ----------------------------------------------------------------
   & KST,KEND,PBETADT,PDT,PSLHDA,PSLHDD0,&
   & YDGSGEOM,YDOROG,POROGL,POROGM,&
   & PVCRSSA9F,PNHXT9,PVCRS0,PVCW0F,PWDLW0F,PRDLR0,PRDLR9,PNHXT0,&
   & PRE0,PRDELP0,PCTY0,PUVH0,&
   & PATND,PDBBC,PRDPHI,PGWT0,PGWT9,PGFL,&
   ! --- INPUT/OUTPUT ---------------------------------------------------------
   & KSETTLOFF,PGMV(1,1,1),PGMVS(1,1),PB1(1,1),PB2(1,1),PGMVT1(1,1,1),&
   & PGMVT1S(1,1),PGWS,PGMVTNDSI(1,1,1),ZWRL95)

!*       2.2   Simple physics.

  IF ((.NOT.(LMPHYS.OR.LEPHYS)).AND.LSPHLC) THEN
    IF (LTWOTL) THEN
      CALL VDIFLCZ (KST,KEND,NPROMA,NFLEVG,PDT,PLSM,&
       & PHI0,PHIF0,PRCP0(1,1,YYTRCP0%M_CP),PRCP0(1,1,YYTRCP0%M_R),PRDELP0,&
       & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),PRE0,&
       & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),&
       & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MT))  
    ELSE
      CALL VDIFLCZ (KST,KEND,NPROMA,NFLEVG,PDT,PLSM,&
       & PHI0,PHIF0,PRCP0(1,1,YYTRCP0%M_CP),PRCP0(1,1,YYTRCP0%M_R),PRDELP0,&
       & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),PRE0,&
       & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),PGMV(1,1,YT9%MT),&
       & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MT))  
    ENDIF
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       3.    Eulerian scheme.
!              ----------------

!* Cases nsiter=0, predictor and corrector for lpc_full.

IF (.NOT.LSLAG) THEN

!*       3.1   Dynamics with Eulerian advection treatment 

  CALL CPEULDYN(YDGEOMETRY,YDGMV,&
   ! --- INPUT ----------------------------------------------------
   & KST,KEND,PBETADT,PDT,&
   & YDCSGEOM,YDGSGEOM,YDOROG,&
   & PGFL,PTSOL,PQSOL,PNHXT0,PKENE0,PCTY0,&
   & PVCRS0,PRDLR0,PRE0,PRDELP0,PATND,PNHXT9,&
   ! --- INPUT/OUTPUT ---------------------------------------------
   & PGFLT1,PGMVT1(1,1,1),PGMVT1S(1,1),PGFLPC,PGMV(1,1,1),PGMVS(1,1),&
   ! --- OUTPUT ---------------------------------------------------
   & PB2(1,1))

!*       3.2   Simple physics.

  IF ((.NOT.(LMPHYS.OR.LEPHYS)).AND.LSPHLC) THEN
    CALL VDIFLCZ (KST,KEND,NPROMA,NFLEVG,PDT,PLSM,&
     & PHI0,PHIF0,PRCP0(1,1,YYTRCP0%M_CP),PRCP0(1,1,YYTRCP0%M_R),PRDELP0,&
     & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),PRE0,&
     & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),PGMV(1,1,YT9%MT),&
     & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MT))  
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       4.   Stores some variables for AD/TL.
!             --------------------------------

IF (LTRAJSAVE .AND. LTRAJSLAG) THEN
  IF (TSTEP == 0.0_JPRB) THEN
    ZTSTEP=1.0_JPRB
  ELSE
    ZTSTEP=TSTEP
  ENDIF
  PTRAJ_SLAG%PUL95(KST:KEND,1:NFLEVG)=PB1(KST:KEND,MSLB1U9+1-NFLSA:MSLB1U9+NFLEVG-NFLSA)
  PTRAJ_SLAG%PVL95(KST:KEND,1:NFLEVG)=PB1(KST:KEND,MSLB1V9+1-NFLSA:MSLB1V9+NFLEVG-NFLSA)
  PTRAJ_SLAG%PTL95(KST:KEND,1:NFLEVG)=PB1(KST:KEND,MSLB1T9+1-NFLSA:MSLB1T9+NFLEVG-NFLSA)
  DO JGFL=1,NUMFLDS
    IF(YCOMP(JGFL)%LADV) THEN
      JJOFF=(NFLEN-NFLSA+1)*(YCOMP(JGFL)%MP_SL1-1)-NFLSA
      PTRAJ_SLAG%PGFLL95(KST:KEND,1:NFLEVG,YCOMP(JGFL)%MP_SL1) =&
         & PB1(KST:KEND,MSLB1GFL9+1+JJOFF:MSLB1GFL9+NFLEVG+JJOFF)
      ! store absolute position as a label for recognition in the TL/AD code
      PTRAJ_SLAG%IGFLL95(YCOMP(JGFL)%MP_SL1) = YCOMP(JGFL)%MP
    ENDIF
  ENDDO
  ! Some fields are tendencies which include a TSTEP factor which may
  ! be different when fields will be read in.
  PTRAJ_SLAG%PCL95(KST:KEND,1:NFLEVG)=PB1(KST:KEND,MSLB1C9+1-NFLSA:MSLB1C9+NFLEVG-NFLSA)/ZTSTEP
  PTRAJ_SLAG%PUL05(KST:KEND,1:NFLEVG)=PB1(KST:KEND,MSLB1U0+1-NFLSA:MSLB1U0+NFLEVG-NFLSA)/ZTSTEP
  PTRAJ_SLAG%PVL05(KST:KEND,1:NFLEVG)=PB1(KST:KEND,MSLB1V0+1-NFLSA:MSLB1V0+NFLEVG-NFLSA)/ZTSTEP
  PTRAJ_SLAG%PTL05(KST:KEND,1:NFLEVG)=PB1(KST:KEND,MSLB1T0+1-NFLSA:MSLB1T0+NFLEVG-NFLSA)/ZTSTEP
  IF (LADVF.AND.L2TLFF) THEN
    PTRAJ_SLAG%PUT15(KST:KEND,1:NFLEVG)=PGMVT1(KST:KEND,1:NFLEVG,YT1%MU)
    PTRAJ_SLAG%PVT15(KST:KEND,1:NFLEVG)=PGMVT1(KST:KEND,1:NFLEVG,YT1%MV)
  ENDIF
  PTRAJ_SLAG%PURL05(KST:KEND,1:NFLEVG)=PB1(KST:KEND,MSLB1UR0+1-NFLSA:MSLB1UR0+NFLEVG-NFLSA)
  PTRAJ_SLAG%PVRL05(KST:KEND,1:NFLEVG)=PB1(KST:KEND,MSLB1VR0+1-NFLSA:MSLB1VR0+NFLEVG-NFLSA)
  PTRAJ_SLAG%PWRL05(KST:KEND,1:NFLEVG)=PB1(KST:KEND,MSLB1WR0+1-NFLSA:MSLB1WR0+NFLEVG-NFLSA)
  PTRAJ_SLAG%PURL5(KST:KEND,1:NFLEVG)=PB2(KST:KEND,MSLB2URL:MSLB2URL+NFLEVG-1)
  PTRAJ_SLAG%PVRL5(KST:KEND,1:NFLEVG)=PB2(KST:KEND,MSLB2VRL:MSLB2VRL+NFLEVG-1)
  PTRAJ_SLAG%PWRL5(KST:KEND,1:NFLEVG)=PB2(KST:KEND,MSLB2WRL:MSLB2WRL+NFLEVG-1)
  IF (LSLHD.AND.(.NOT.LSLHD_STATIC)) THEN
    PTRAJ_SLAG%PKAPPA5(KST:KEND,1:NFLEVG)=PB2(KST:KEND,MSLB2KAPPA:MSLB2KAPPA+NFLEVG-1)
    IF (LSLHDHEAT) THEN
      PTRAJ_SLAG%PKAPPAT5(KST:KEND,1:NFLEVG)=PB2(KST:KEND,MSLB2KAPPAT:MSLB2KAPPAT+NFLEVG-1)
    ENDIF
  ENDIF
  IF (LSETTLSVF) THEN
    PTRAJ_SLAG%PWRL95(KST:KEND,1:NFLEVG)=ZWRL95(KST:KEND,1:NFLEVG)
  ENDIF
  PTRAJ_SLAG%PX95(KST:KEND)=PB1(KST:KEND,MSLB1SP9)

  IF (LPRTTRAJ.AND.PTRAJ_SLAG%LASTCHUNK) WRITE(NULOUT,*)'GREPTRAJ STORE TRAJ_SLAG in CPG_DYN'
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CPG_DYN',1,ZHOOK_HANDLE)
END SUBROUTINE CPG_DYN
