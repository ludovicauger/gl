#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE CPG_DYN( &
 ! --- INPUT ----------------------------------------------------------
 & CDCONF, &
 & KST,KEND,KSTGLO, &
 & LDLADNMI, &
 & PDT, &
 & PSLHDA,PSLHDD0, &
 & PGM,PGNORDL,PGNORDM,PRCORI,PRCORIC,PGOMVRL,PGOMVRM,PRATATX,PRATATH, &
 & POROG,POROGL,POROGM, &
 & PRE0,PRE0F,PRDELP0,PLNPR0, &
 & PLHU0,PLHV0, &
 & PHI0,PHIF0,PCP0,PR0, &
 & PKAP0,PEVEL0,PVVEL0,PSDVBC0,PKENE0, &
 & PSGRTL,PSGRTM, &
 & PVCRSSA0F,PVCASRS0F,PVCASRS0H,PVCW0F, &
 & PVCRSSA9F, &
 & PITM,PTSOL,PQSOL, &
 & PGFL,&
 & PTNDPD,PTNDVD,PTNDGW,P3DIVG,PD3Y9,PDBBC,PRDPHI,PGWT0,PGWT9,&
 & PNHXT0,PNHXT9,&
 ! --- INPUT/OUTPUT ---------------------------------------------------
 & PGFLPC,&
 & PGWS,&
 & PGMV,PGMVS,&
 & PGPNH,PB1,PB2,PGMVT1,PGMVT1S,PGFLT1, &
 & PD3Y0, &
 ! --- OUTPUT ---------------------------------------------------------
 & PEXTRA, &
 ! --- INPUT-TEST -----------------------------------------------------
 & CDLOCK)  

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
!        CDCONF    : configuration.
!        KST       : first element of work.
!        KEND      : last element of work.
!        KSTGLO    : global offset.
!        LDLADNMI  : .T. if adiabatic NNMI iteration.
!        PDT       : For a leap-frog scheme (three time level scheme):
!                     'dt' at the first time-step, '2 dt' otherwise.
!                    For a 2TL SL scheme: timestep 'dt'.
!        PSLHDA    : Scaling factor of the deformation in f(d) function
!                    (including the model resolution correction)
!        PSLHDD0   :  Treshold for deformation tensor enhancement
!        PGM       : mapping factor.
!        PGNORDL   : zonal component ("Gnordl") of the unit vector
!                    directed towards the true North pole.
!        PGNORDM   : meridian component ("Gnordm") of the unit vector
!                    directed towards the true North pole.
!        PRCORI    : Coriolis parameter "f = 2 Omega sin(theta)".
!        PRCORIC   : 2 Omega cos(theta).
!        PGOMVRL   : zonal component of "2 Omega vec a k".
!        PGOMVRM   : meridian component of "2 Omega vec a k".
!        PRATATX   : spherical geometry: zero
!                    plane geometry: 2 S (sin(theta) - K_L)/(a cos(theta))
!                    Used for curvature terms.
!        PRATATH   : spherical geometry: 2 tan(theta_bne)/a
!                    (theta_bne = tilted but not stretched sphere latitude)
!                    plane geometry: 2 C (sin(theta) - K_L)/(a cos(theta))
!                    Used for curvature terms.
!        POROG     : surface orography.
!        POROGL    : zonal component of "rssavnabla(surf orography)"
!        POROGM    : meridian component of "rssavnabla(surf orography)"
!        PRE0      : hydrostatic pressure "prehyd" on interlayers at time t.
!        PRE0F     : hydrostatic pressure "prehyd" on layers at time t.
!        PRDELP0   : 1/(hydrostatic pressure depth of layers) at t.
!        PLNPR0    : "delta" on layers at time t.
!        PLHU0     : zonal wind time t on interlayers.
!        PLHV0     : meridian wind time t on interlayers.
!        PHI0      : geopotential height "gz" at t on interlayers.
!        PHIF0     : geopotential height "gz" at t on layers.
!        PCP0      : "cp" at t.
!        PR0       : air constant "R" at t.
!        PKAP0     : "kappa = R/cp" at t.
!        PEVEL0    : "etadot d prehyd / d eta" at t.
!                    On interlayers (resp. layers) if LVERTFE=F (resp. T).
!        PVVEL0    : "omega/prehyd" on layers at t.
!        PSDVBC0   : vertical integral of divergence computed in "gpcty",
!                    including the "lrubc" and "delta m=1" contributions
!                    of "etadot d prehyd / d eta".
!        PKENE0    : kinetic energy at t.
!        PSGRTL    : semi-reduced zonal component of the pressure force grad.
!        PSGRTM    : semi-reduced merid. component of the pressure force grad.
!        PVCRSSA0F : "rs/a" on layers at t.
!        PVCASRS0F : "a/rs" on layers at t.
!        PVCASRS0H : "a/rs" on interlayers at t.
!        PVCW0F    : pseudo-vertical velocity " W = Drs/Dt " on layers at t.
!        PVCRSSA9F : "rs/a" on layers at t-dt.
!        PITM      : land-sea mask.
!        PTSOL     : surface temperature.
!        PQSOL     : surface specific humidity.
!        PGFL      : unified_treatment grid-point fields at t.
!        PTNDPD    : [D(pressure departure variable)/Dt]_adiab
!        PTNDVD    : [D(vertical divergence variable)/Dt]_adiab
!        PTNDGW    : [D(gw)/Dt]_adiab
!        P3DIVG    : D3 at t (full levels).
!        PD3Y9     : term 'Y' at t-dt.
!        PDBBC     : [D(gw)_surf/Dt]_adiab.
!        PRDPHI    : (RT prehyd [Delta log(prehyd)])/pre at t.
!        PGWT0     : [gw] at t (half levels).
!        PGWT9     : [gw] at t-dt (half levels).
!        PNHXT0    : "X" on layers at t, diagnosed in CPG_GP.
!        PNHXT9    : "X" on layers at t-dt, diagnosed in CPG_GP.

!     INPUT/OUTPUT:
!     -------------
!        PGFLPC    : unified_treatment grid-point fields at t (3TL PC only)
!        PGWS      : [gw]_surf at t.
!        PGMV      : GMV variables at t-dt and t.
!        PGMVS     : GMVS variables at t-dt and t.
!        PGPNH     : buffer containing some fields used only in the NH model.
!        PB1       : "SLBUF1" buffer.
!        PB2       : "SLBUF2" buffer.
!        PGMVT1    : GMV variables at t+dt.
!        PGMVT1S   : GMVS variables at t+dt.
!        PGFLT1    : t+dt term for the unified_treatment of grid-point fields
!                    (as input contains the non lagged physics).
!        PD3Y0     : term 'Y' at t.

!     OUTPUT:
!     -------
!        PEXTRA    :

!     INPUT-TEST:
!     -----------
!        CDLOCK    : contains the name of the current subroutine;
!                    is used to check the number of dummy arguments.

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
! End Modifications
!------------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK

USE YOEPHY   , ONLY : LEPHYS
USE YOMCT0   , ONLY : LSLAG    ,LTWOTL   ,LVERCOR  ,LPC_OLD  ,&
 & LPC_FULL, LSFORC
USE YOMCT3   , ONLY : NSTEP
USE YOMDIM   , ONLY : NPROMA   ,NPROMNH  ,NPROMVC  ,NFLEVG   ,&
 & NFLSA    ,NFGPNH
USE YOMDYN   , ONLY : NCURRENT_ITER
USE YOM_YGFL , ONLY : YGFL , YQ, YFORC
USE YOMPHY   , ONLY : LMPHYS
USE YOMTRSL  , ONLY : NTRSLTYPE
USE YOPHLC   , ONLY : LSPHLC
USE YOMDPHY  , ONLY : NVEXTRDYN
USE TRAJ_DATA, ONLY : LTRAJSAVE, LTRAJSLAG
USE TRAJ_SEMILAG , ONLY : STORE_TRAJ_SLAG
USE YOMGMV   , ONLY : NDIMGMV,NDIMGMVS,YT0,YT1,YT9
USE YOMSC2   , ONLY : NFLDSLB1 ,NFLDSLB2
USE PTRSLB1  , ONLY : MSLB1U9  ,MSLB1V9  ,&
 & MSLB1T9  ,MSLB1GFL9 ,MSLB1GFLSP9 ,&
 & MSLB1PD9 ,MSLB1VD9 ,&
 & MSLB1Y9  ,MSLB1UR0 ,MSLB1VR0 ,MSLB1WR0 ,MSLB1WRA ,MSLB1UR9 ,&
 & MSLB1VR9 ,MSLB1U0  ,MSLB1V0  ,MSLB1T0  ,&
 & MSLB1PD0 ,MSLB1VD0 ,MSLB1C9  ,MSLB1SP9 ,&
 & MSLB1UP9 ,MSLB1VP9 ,MSLB1TP9 ,MSLB1GFLP9 ,MSLB1RSSA9,&
 & MSLB1DBBC9,MSLB1DPHI9,MSLB1GWS9,MSLB1NHX9
USE PTRSLB2  , ONLY : &
 & MSLB2Y1  ,&
 & MSLB2USI ,MSLB2VSI ,MSLB2TSI ,MSLB2PDSI,MSLB2VDSI,&
 & MSLB2SPSI,MSLB2URL ,MSLB2VRL ,MSLB2WRL ,MSLB2VCVWEI,&
 & MSLB2DBBC1,MSLB2DPHI1,&
 & MSLB2KAPPA
USE PTRGPNH  , ONLY : &
 & MGPNH_Y  ,MGPNH_GL ,MGPNH_GM ,MGPNH_RR ,&
 & MGPNH_U  ,MGPNH_V  ,MGPNH_T  ,MGPNH_SPD ,MGPNH_SVD ,MGPNH_SP

!    ------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO 
LOGICAL           ,INTENT(IN)    :: LDLADNMI 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSLHDA(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSLHDD0(NPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDL(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORI(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORIC(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGOMVRL(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGOMVRM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRATATX(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRATATH(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROG(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRE0(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRE0F(NPROMA,NFLEVG) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNPR0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLHU0(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLHV0(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHI0(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PHIF0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCP0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PR0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAP0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVEL0(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVVEL0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSDVBC0(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKENE0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRTL(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRTM(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCRSSA0F(NPROMVC,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCASRS0F(NPROMVC,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCASRS0H(NPROMVC,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCW0F(NPROMVC,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCRSSA9F(NPROMVC,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PITM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSOL(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQSOL(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL(NPROMA,NFLEVG,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTNDPD(NPROMNH,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTNDVD(NPROMNH,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTNDGW(NPROMNH,0:NFLEVG-1)
REAL(KIND=JPRB)   ,INTENT(IN)    :: P3DIVG(NPROMNH,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PD3Y9(NPROMNH,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDBBC(NPROMNH)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDPHI(NPROMNH,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGWT0(NPROMA,0:NFLEVG-1)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGWT9(NPROMA,0:NFLEVG-1)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNHXT0(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNHXT9(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLPC(NPROMA,NFLEVG,YGFL%NDIMPC)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGWS(NPROMNH)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(NPROMA,NFLEVG,NDIMGMV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVS(NPROMA,NDIMGMVS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGPNH(NPROMA,NFGPNH+1)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB1(NPROMA,NFLDSLB1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB2(NPROMA,NFLDSLB2) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVT1(NPROMA,NFLEVG,YT1%NDIM) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVT1S(NPROMA,YT1%NDIMS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLT1(NPROMA,NFLEVG,YGFL%NDIM1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PD3Y0(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PEXTRA(NPROMA,NFLEVG,NVEXTRDYN)
CHARACTER(LEN=7)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IBLK
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "cpeuldyn.intfb.h"
#include "cp_forcing.intfb.h"
#include "gnhsim.intfb.h"
#include "lacdyn.intfb.h"
#include "vdiflcz.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPG_DYN',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'CPG_DYN') CALL ABOR1('CPG_DYN: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    NHS iteration: corrective step for LPC_OLD.
!              -------------------------------------------

IF (NCURRENT_ITER > 0 .AND. LPC_OLD) THEN

  CALL GNHSIM(KST,KEND,&
   & POROGL,POROGM,&
   & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),&
   & PLHU0,PLHV0,PLNPR0,&
   & PGPNH(1,MGPNH_Y),PGPNH(1,MGPNH_RR),PGPNH(1,MGPNH_GL),PGPNH(1,MGPNH_GM),&
   & PGMVT1(1,1,YT1%MSPD))  

ENDIF

!     ------------------------------------------------------------------

!*       2.    Semi-lagrangian scheme
!              ----------------------

!* Cases nsiter=0, predictor for lpc_old, predictor and corrector for lpc_full.

IF(LSLAG.AND.((NCURRENT_ITER == 0).OR.(NCURRENT_ITER > 0 .AND. LPC_FULL))) THEN

!*       2.1   Semi-lagrangian dynamics (not lagged part).

  CALL LACDYN(&
   ! --- INPUT ----------------------------------------------------------------
   & CDCONF,&
   & KST,KEND,PDT,&
   & PVCRSSA9F,&
   & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),PGMV(1,1,YT9%MT),&
   & PGMV(1,1,YT9%MSVD),PNHXT9,PGMV(1,1,YT9%MSPD),&
   & PGMV(1,1,YT9%MDIV),PGMVS(1,YT9%MSP),PGMV(1,1,YT9%MTL),&
   & PGMV(1,1,YT9%MTM),PGMV(1,1,YT9%MSPDL),PGMV(1,1,YT9%MSPDM),&
   & PGMVS(1,YT9%MSPL),PGMVS(1,YT9%MSPM),&
   & PVCRSSA0F,PVCASRS0F,PVCASRS0H,PVCW0F,&
   & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),PGFL,&
   & PGMV(1,1,YT0%MSVD),PNHXT0,PGMV(1,1,YT0%MSPD),&
   & PGMVS(1,YT0%MSP),&
   & PGMV(1,1,YT0%MUL),PGMV(1,1,YT0%MVL),PGMV(1,1,YT0%MTL),&
   & PGMV(1,1,YT0%MSPDL),PGMVS(1,YT0%MSPL),&
   & PGMV(1,1,YT0%MDIV),PGMV(1,1,YT0%MVOR),PGMV(1,1,YT0%MTM),&
   & PGMV(1,1,YT0%MSPDM),PGMVS(1,YT0%MSPM),&
   & PRE0,&
   & PKAP0,&
   & PRDELP0,PEVEL0,PVVEL0,PSDVBC0,PSGRTL,PSGRTM,&
   & PSLHDA,PSLHDD0,&
   & PGM,PGNORDL,PGNORDM,PRCORI,PRCORIC,PGOMVRL,PGOMVRM,&
   & POROG,POROGL,POROGM,&
   & PTNDPD,PTNDVD,PTNDGW,P3DIVG,PD3Y0,PD3Y9,PDBBC,PRDPHI,PGWT0,PGWT9,&
   ! --- INPUT/OUTPUT ---------------------------------------------------------
   & PGWS,&
   & PGMV(1,1,YT9%MEDOT),PGMV(1,1,YT9%MVCASRS),&
   & PGMV(1,1,YT9%MUNL),PGMV(1,1,YT9%MVNL),&
   & PGMV(1,1,YT9%MTNL),PGMV(1,1,YT9%MSPNL),&
   & PGMV(1,1,YT9%MVWVNL),PGMV(1,1,YT9%MSPDNL),&
   & PGMV(1,1,YT9%MYNL),PGMV(1,1,YT9%MNHX),&
   & PGMVS(1,YT9%MDBBC),PGMV(1,1,YT9%MDPHI),PGMVS(1,YT9%MGWS),&
   & PGMV(1,1,YT9%MCDBBC),PGMVS(1,YT9%MCDPHI),&
   !---- iterative scheme , (jv, 03/2002 ) ---
   & PGMV(1,1,YT9%MCUNL), PGMV(1,1,YT9%MCVNL) , PGMV(1,1,YT9%MCTNL),&
   & PGMV(1,1,YT9%MCSPDNL) ,PGMV(1,1,YT9%MCVWVNL),&
   & PGMV(1,1,YT9%MCSPNL),&
   & PGMV(1,1,YT9%MGW),&
   & PGPNH(1,MGPNH_U),PGPNH(1,MGPNH_V),PGPNH(1,MGPNH_T),&
   & PGPNH(1,MGPNH_SPD),PGPNH(1,MGPNH_SVD),&
   & PGPNH(1,MGPNH_SP),&
   !------------------------------------------
   & PB1(1,MSLB1RSSA9),&
   & PB1(1,MSLB1U9),PB1(1,MSLB1V9),PB1(1,MSLB1T9),&
   & PB1(1,MSLB1GFL9),PB1(1,MSLB1GFLSP9),PB1(1,MSLB1C9),&
   & PB1(1,MSLB1VD9),PB1(1,MSLB1NHX9),PB1(1,MSLB1PD9),&
   & PB1(1,MSLB1U0),PB1(1,MSLB1V0),PB1(1,MSLB1T0),PB1(1,MSLB1SP9),&
   & PB1(1,MSLB1VD0),PB1(1,MSLB1PD0),&
   & PB1(1,MSLB1Y9),& ! used for option LPC_OLD.
   & PB1(1,MSLB1UP9),PB1(1,MSLB1VP9),PB1(1,MSLB1TP9),PB1(1,MSLB1GFLP9),&
   & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MT),&
   & PGMVT1S(1,YT1%MSP),&
   & PGMVT1(1,1,YT1%MSVD),&
   & PGMVT1(1,1,YT1%MNHX),PGMVT1(1,1,YT1%MSPD),PB2(1,MSLB2Y1),&
   & PB2(1,MSLB2VCVWEI),&
   ! --- OUTPUT ---------------------------------------------------------------
   & PB1(1,MSLB1UR0),PB1(1,MSLB1VR0),PB1(1,MSLB1WR0),PB1(1,MSLB1WRA),&
   & PB1(1,MSLB1UR9),PB1(1,MSLB1VR9),&
   & PB2(1,MSLB2USI),PB2(1,MSLB2VSI),PB2(1,MSLB2TSI),&
   & PB2(1,MSLB2VDSI),PB2(1,MSLB2PDSI),PB2(1,MSLB2SPSI),&
   & PB2(1,MSLB2URL),PB2(1,MSLB2VRL),PB2(1,MSLB2WRL),PEXTRA,&
   & PB1(1,MSLB1DBBC9),PB1(1,MSLB1DPHI9),PB1(1,MSLB1GWS9),&
   & PB2(1,MSLB2DBBC1),PB2(1,MSLB2DPHI1),&
   & PB2(1,MSLB2KAPPA),&
   & 'LACDYN')  

!*       2.2   Add large scale forcing for SCUM (Single Column Unified Model)

  ! A centered scheme is used for SL3TL and an uncentered scheme is used for
  ! SL2TL (RHS at time "t" for predictor step, provisional "t+dt" step for
  ! corrector step).
  IF (LSFORC) THEN
    CALL CP_FORCING (KST, KEND, PDT, PGFL(1,1,YFORC(1)%MP), &
     & PGMV(1,1,YT0%MU), PGMV(1,1,YT0%MV), &
     & PGMVT1(1,1,YT1%MU), PGMVT1(1,1,YT1%MV), PGMVT1(1,1,YT1%MT), PGFLT1(1,1,YQ%MP) )
  ENDIF

!*       2.3   Simple physics.

  IF ((.NOT.LDLADNMI).AND.(.NOT.(LMPHYS.OR.LEPHYS)).AND.LSPHLC) THEN
    IF (LTWOTL) THEN
      CALL VDIFLCZ (KST,KEND,NPROMA,NFLEVG,&
       & PDT,&
       & PITM,&
       & PHI0,PHIF0,PCP0,PR0,PRDELP0,&
       & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),PRE0,&
       & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),&
       & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MT))  
    ELSE
      CALL VDIFLCZ (KST,KEND,NPROMA,NFLEVG,&
       & PDT,&
       & PITM,&
       & PHI0,PHIF0,PCP0,PR0,PRDELP0,&
       & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),PRE0,&
       & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),PGMV(1,1,YT9%MT),&
       & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MT))  
    ENDIF
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       3.    Eulerian scheme.
!              ----------------

!* Cases nsiter=0, predictor for lpc_old, predictor and corrector for lpc_full.

IF ( &
 & .NOT.LSLAG.AND.((NCURRENT_ITER == 0).OR.(NCURRENT_ITER > 0 .AND. LPC_FULL))&
 & ) THEN

!*       3.1   Dynamics with Eulerian advection treatment 

  CALL CPEULDYN(&
   ! --- INPUT ----------------------------------------------------
   & CDCONF ,LVERCOR,&
   & NPROMVC,NPROMA,KST,KEND,PDT,&
   & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),&
   & PGFL,&
   & PGMV(1,1,YT0%MVOR),PGMV(1,1,YT0%MDIV),&
   & PTSOL,PQSOL,&
   & PGMV(1,1,YT0%MUL),PGMV(1,1,YT0%MVL),PGMV(1,1,YT0%MTL),&
   & PGMVS(1,YT0%MSPL),&
   & PGMV(1,1,YT0%MTM),PGMVS(1,YT0%MSPM),&
   & PGMV(1,1,YT0%MSPD),PGMV(1,1,YT0%MSVD),&
   & PGMV(1,1,YT0%MSPDL),PGMV(1,1,YT0%MSPDM),&
   & PGMV(1,1,YT0%MSVDL),PGMV(1,1,YT0%MSVDM),&
   & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),&
   & PGMV(1,1,YT9%MDIV),&
   & PGMV(1,1,YT9%MSPD),PGMV(1,1,YT9%MSVD),&
   & PGMV(1,1,YT9%MTL),PGMVS(1,YT9%MSPL),&
   & PGMV(1,1,YT9%MSPDL),PGMV(1,1,YT9%MTM),PGMVS(1,YT9%MSPM),&
   & PGMV(1,1,YT9%MSPDM),&
   & PGMV(1,1,YT0%MNHXL),PGMV(1,1,YT0%MNHXM),PNHXT0,&
   & PGNORDL,PGNORDM,&
   & PRCORI,PRCORIC,PGM,PRATATH,PRATATX,PSDVBC0,PKENE0,PEVEL0,PVVEL0,&
   & PSGRTL,PSGRTM,&
   & PVCASRS0F,PVCASRS0H,PVCW0F,&
   & PRE0,PRDELP0,&
   & PKAP0,&
   & PTNDPD,PTNDVD,P3DIVG,PD3Y9,PNHXT9,&
   ! --- INPUT/OUTPUT ---------------------------------------------
   & PD3Y0,&
   & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MT),&
   & PGFLT1,&
   & PGMVT1(1,1,YT1%MSPD),PGMVT1(1,1,YT1%MSVD),PGMVT1S(1,YT1%MSP),&
   & PGMV(1,1,YT9%MUNL  )  , PGMV(1,1,YT9%MVNL  ) , PGMV(1,1,YT9%MTNL  ),&
   & PGMV(1,1,YT9%MSPDNL)  , PGMV(1,1,YT9%MVWVNL) , PGMVS(1,YT9%MSPNL)  ,&
   & PGMV(1,1,YT9%MCUNL  ) , PGMV(1,1,YT9%MCVNL  ), PGMV(1,1,YT9%MCTNL) ,&
   & PGMV(1,1,YT9%MCSPDNL) , PGMV(1,1,YT9%MCVWVNL), PGMVS(1,YT9%MCSPNL) ,&
   & PGMV(1,1,YT9%MNHXNL)  , PGMV(1,1,YT9%MCNHXNL),&
   & PGMV(1,1,YT9%MCURHS  ),&
   & PGMV(1,1,YT9%MCVRHS  ), PGMV(1,1,YT9%MCTRHS  ),&
   & PGMV(1,1,YT9%MCSPDRHS), PGMV(1,1,YT9%MCSVDRHS), PGMVS(1,YT9%MCSPRHS),&
   & PGFLPC,&
   ! --- OUTPUT ---------------------------------------------------
   & PGMVT1(1,1,YT1%MNHX),&
   & PB2(1,MSLB2USI),PB2(1,MSLB2VSI),PB2(1,MSLB2TSI),&
   & PB2(1,MSLB2SPSI),PB2(1,MSLB2PDSI),PB2(1,MSLB2VDSI),&
   ! --- INPUT-TEST -----------------------------------------------
   & 'CPEULDYN')  

!*       3.2   Add large scale forcing for SCUM (Single Column Unified Model)

  ! A centered scheme is used for EUL.
  IF (LSFORC) THEN
    CALL CP_FORCING (KST, KEND, PDT, PGFL(1,1,YFORC(1)%MP), &
     & PGMV(1,1,YT0%MU), PGMV(1,1,YT0%MV), &
     & PGMVT1(1,1,YT1%MU), PGMVT1(1,1,YT1%MV), PGMVT1(1,1,YT1%MT), PGFLT1(1,1,YQ%MP) )
  ENDIF

!*       3.3   Simple physics.

  IF ((.NOT.LDLADNMI).AND.(.NOT.(LMPHYS.OR.LEPHYS)).AND.LSPHLC) THEN
    CALL VDIFLCZ (KST,KEND,NPROMA,NFLEVG,&
     & PDT,&
     & PITM,&
     & PHI0,PHIF0,PCP0,PR0,PRDELP0,&
     & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MT),PRE0,&
     & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),PGMV(1,1,YT9%MT),&
     & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),PGMVT1(1,1,YT1%MT))  
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       4.   Stores some variables for AD/TL.
!             --------------------------------

IF (LTRAJSAVE .AND. LTRAJSLAG .AND. NTRSLTYPE==2) THEN
  IBLK=(KSTGLO-1)/NPROMA+1
  CALL STORE_TRAJ_SLAG(&
    & PB1(1,MSLB1U9+1-NFLSA),PB1(1,MSLB1V9+1-NFLSA),&
    & PB1(1,MSLB1T9+1-NFLSA),PB1(1,MSLB1GFL9), &
    & PB1(1,MSLB1C9+1-NFLSA),&
    & PB1(1,MSLB1U0+1-NFLSA),PB1(1,MSLB1V0+1-NFLSA),PB1(1,MSLB1T0+1-NFLSA),&
    & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),&
    & PGMVT1(1,1,YT1%MT),PGFLT1(1,1,YQ%MP),&
    & PB1(1,MSLB1UR0+1-NFLSA),PB1(1,MSLB1VR0+1-NFLSA),&
    & PB1(1,MSLB1WR0+1-NFLSA),&
    & PB2(1,MSLB2URL),PB2(1,MSLB2VRL),PB2(1,MSLB2WRL),PB1(1,MSLB1SP9),&
    & NSTEP,IBLK,KST,KEND)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPG_DYN',1,ZHOOK_HANDLE)
END SUBROUTINE CPG_DYN
