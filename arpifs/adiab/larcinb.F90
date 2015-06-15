#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE LARCINB(YDGMV, &
 ! --- INPUT ----------------------------------------------------------
 & KST,KPROF,KASLB1,KHVI,LDSLPHY,LD2TLFF1,&
 & KL0,KLH0,PLSCAW,PRSCAW,PB1,&
 ! --- INOUT ----------------------------------------------------------
 & PGMVTNDSL,PGFLTNDSL,PGMVTNDSI,&
 ! --- OUTPUT --------------------------------------------------------
 & PGMVF,PGMVF_SI,PDP,PGFLF,PCF,PCF_SI,&
 & PRSAF,PUFZ,PVFZ,PUPF,PVPF,PTPF,PGFLPF,PDBBCF,PDPHIF,PGWSF)

!**** *LARCINB    -  semi-LAgrangian scheme:(Interpolation)

!     Purpose.
!     --------
!       Does the interpolations necessary in the semi-Lagrangian scheme.

!**   Interface.
!     ----------
!        *CALL* *LARCINB(......)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KST         - first element where computations are performed.
!          KPROF       - depth of work.
!          KASLB1      - horizontal dimension of SL fields
!          KHVI        - 1/0: Cubic Hermite vert. interp. are needed/not needed
!          LDSLPHY     - split physics in semi lagrangian mode.
!          LD2TLFF1    - .T./.F.: Refined treatement of (2*Omega Vec r) at
!                        the origin point when there is t-dt (or t in SL2TL)
!                        physics / Other cases.
!          KL0         - index of the four western points
!                        of the 16 points interpolation grid.
!          KLH0        - second value of index of the four western points
!                        of the 16 points interpolation grid if needed.
!          PLSCAW      - linear weights (distances) for interpolations.
!          PRSCAW      - non-linear weights for interpolations.
!          PB1         - "SLBUF1" buffer for interpolations.

!        INOUT:
!          PGMVTNDSL   - cf. GMVTNDSL_DDH in YOMGPDDH
!          PGFLTNDSL   - cf. GFLTNDSL_DDH in YOMGPDDH
!          PGMVTNDSI   - cf. GMVTNDSI_DDH in YOMGPDDH

!        OUTPUT:
!          PGMVF       - Interpolated quantity at O for GMV.
!          PGMVF_SI    - interpolated separate linear terms at O for GMV.
!          PDP         - Interpolated 2D term at O for continuity equation.
!          PGFLF       - Interpolated quantity at O in the GFL fields.
!          PCF         - Interpolated 3D quantity at O in the cont. eqn.
!          PCF_SI      - Interpolated 3D quantity at O in the cont. eqn (SI).
!          PRSAF       - Interpolated "rs/a" or "r/a" at O.
!          PUFZ and PVFZ for SL2TL scheme:
!          PUFZ        - Interpolated U-wind at O for L2TLFF=.T. option.
!          PVFZ        - Interpolated V-wind at O for L2TLFF=.T. option.
!          PUPF        - Interpolated quantity at O in U-wind eqn
!                        for split physics (if LDSLPHY=.T. only).
!          PVPF        - Interpolated quantity at O in V-wind eqn
!                        for split physics (if LDSLPHY=.T. only).
!          PTPF        - Interpolated quantity at O in T eqn
!                        for split physics (if LDSLPHY=.T. only).
!          PGFLPF      - Interpolated quantity at O in 
!                        unified_treatment grid-point fields.
!          PDBBCF      - interpolated "(dGw_s/dt)/(pressure depth)_L" term at O.
!          PDPHIF      - interpolated "(p/m Rd T)_L" term at O.
!          PGWSF       - interpolated "(Gw_s)" term at O(L).

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        Called by LAPINEB.
!        Calls LAITLI,LAIDDI,
!              LAITRE_GMV,LAITRE_GFL

!     Reference.
!     ----------

!     Author.
!     -------
!      K. YESSAD, after the subroutine LAGINT0 written by Maurice IMBARD
!      Alain CRAPLET and Michel ROCHAS  METEO FRANCE/EERM/CRMD
!      Original : JUNE 1991.

! Modifications
! -------------
!   Modified 01-06-26 by K. YESSAD:
!    - cleanings (remove useless variables),
!      update or correct some comments, especially in the context of the
!      introduction of thin layer hypothesis relaxation ("(a/rs)*winds"
!      are interpolated and no longer winds if lvercor=true).
!    - Relaxation of thin layer hypothesis.
!    - Restore options using Hermite vertical interpolations.
!   Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!   D.Salmond (15-10-01) FULLIMP mods
!   J.Vivoda 03-2002 PC schemes for NH dynamics (LPC_XXXX keys)
!   Modified 02-09-30 by P. Smolikova : variable d4 in NH
!   J.Vivoda 03-2002 PC schemes for NH dynamics (LPC_XXXX keys)
!   Modified 08-2002 C. Smith : use "w" as prognostic variable in the
!    semi-lag advection of vertical divergence in the NH model.
!   Modified 2003-03-16 M.Hamrud/M.Hortal - Revised data flow (GFL)
!   Modified 2003-08-19 by F. Vana: SL diffusion.
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   D.Salmond     22-Dec-2003 Karim's Larcin cleaning
!   09-Jun-2004 J. Masek   NH cleaning (LPC_NOTR, LFULLIMP)
!   01-Jul-2004 K. Yessad  Make clearer the tests for PC scheme.
!   07-Jul-2004 K. Yessad  LSLHD with monotonic interpolations.
!   19-Nov-2004 F. Vana    introducing LAITRE_GMV and LAITRE_GFL
!   14-Feb-2005 F. Vana    - Split of the global LSLHD key.
!                          - 2D spline interpolations.
!   28-Aug-2007 F. Vana  removing the 4-points splines.
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   30-Jun-2008 J. Masek   Dataflow for new SLHD interpolators.
!   17-Sep-2008 F. Vana  updating arguments for LAITRE_GFL
!   K. Yessad Nov 2008: rationalisation of dummy argument interfaces
!   K. Yessad Nov 2008: interpolation routines: merge QM with not-QM version.
!   F. Vana  15-Oct-2009: option NSPLTHOI
!   K. Yessad Nov 2009: rationalisation of dummy argument interfaces: PGMVF
!   K. Yessad (Nov 2009): prune lpc_old.
!   K. Yessad (Oct 2010): remove useless LFINDVSEP calculations.
!   K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
!   F. Vana  21-Feb-2011: horiz. turbulence, gp diff to physics (NSPLTHOI=1), N[x]LAG=4 and LTDIABLIN.
!   G. Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!   M. Diamantakis (Jun 2012): extra argument for quasi-monotone mass fixer
!   S. Malardel (Nov 2013): COMAD weights for SL interpolations
!   K. Yessad (July 2014): Rename some variables.
!   F. Vana  13-Feb-2014 Distinguish between momentum and heat variables in SLHD.
!   O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
! End Modifications
!------------------------------------------------------------------------------

USE YOMGMV   , ONLY : TGMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LNHDYN
USE YOMCVER  , ONLY : LVFE_GW
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMF  , ONLY : YRDIMF
USE YOMDYNA  , ONLY : LGWADV, LRDBBC, NVDVAR, LNH_PDVD, LNH_GEOGW, &
 & LSLHD_W, LSLHD_T, LSLHD_SPD, LSLHD_SVD, LVERCOR, LRWSDLW, LRWSDLR, ND4SYS, L3DTURB,&
 & LCOMAD_W, LCOMAD_T, LCOMAD_SPD, LCOMAD_SVD, LCOMAD_SP, LSLINL, LSLINLC1, LSLINLC2
USE YOM_YGFL , ONLY : YGFL
USE YOMDYN   , ONLY : YRDYN
USE PTRSLB1  , ONLY : YRPTRSLB1
USE YOMLDDH  , ONLY : YRLDDH
USE YOMMDDH  , ONLY : YRMDDH
USE INTDYNSL_MOD,ONLY : YYTRSCAW, YYTLSCAW

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TGMV) , INTENT(INOUT) :: YDGMV
INTEGER(KIND=JPIM),INTENT(IN)    :: KHVI 
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KASLB1
LOGICAL           ,INTENT(IN)    :: LDSLPHY 
LOGICAL           ,INTENT(IN)    :: LD2TLFF1 
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(YRDIM%NPROMA,YRDIMV%NFLEVG,0:3) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLH0(YRDIM%NPROMA,YRDIMV%NFLEVG,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSCAW(YRDIM%NPROMA,YRDIMV%NFLEVG,YYTLSCAW%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRSCAW(YRDIM%NPROMA,YRDIMV%NFLEVG,YYTRSCAW%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB1(KASLB1,YRPTRSLB1%NFLDSLB1)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVTNDSL(YRDIM%NPROMA,YRDIMV%NFLEVG,2+YRDIMF%NFTHER)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLTNDSL(YRDIM%NPROMA,YRDIMV%NFLEVG,YGFL%NUMFLDS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVTNDSI(YRDIM%NPROMA,YRDIMV%NFLEVG,YRMDDH%NDIMSIGMV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGMVF(YRDIM%NPROMA,YRDIMV%NFLEVG,YDGMV%NGPGMV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGMVF_SI(YRDIM%NPROMA,YRDIMV%NFLEVG,YDGMV%NGPGMV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDP(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFLF(YRDIM%NPROMA,YRDIMV%NFLEVG,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCF(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCF_SI(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRSAF(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUFZ(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVFZ(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUPF(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVPF(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTPF(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFLPF(YRDIM%NPROMA,YRDIMV%NFLEVG,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDBBCF(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDPHIF(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGWSF(YRDIM%NPROMA) 
!     ------------------------------------------------------------------
REAL(KIND=JPRB) :: ZGMVF(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB),ALLOCATABLE :: ZGFLF(:,:)
REAL(KIND=JPRB) :: ZWCLA(YRDIM%NPROMA,3),ZWCLO(YRDIM%NPROMA,3,2)
REAL(KIND=JPRB) :: ZWDLO(YRDIM%NPROMA,0:3),ZWDLAT(YRDIM%NPROMA),ZWDVER(YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZWCLAMAD(YRDIM%NPROMA,3),ZWCLOMAD(YRDIM%NPROMA,3,2)
REAL(KIND=JPRB) :: ZWDLOMAD(YRDIM%NPROMA,0:3),ZWDLAMAD(YRDIM%NPROMA),ZWDVERMAD(YRDIM%NPROMA)

INTEGER(KIND=JPIM) :: JLEV, JROF, JGFL, JF 
INTEGER(KIND=JPIM) :: IWK, IWNT, IWKM, IWKH, IWKGFL

LOGICAL :: LLTDIABLIN,LLHORTURB,LLCOMAD
LOGICAL :: LLNOSLHD, LLHOI2
LOGICAL :: LL1,LL2,LL3,LLMOM

CHARACTER(LEN=12) :: CLINT

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "laiddi.intfb.h"
#include "laitli.intfb.h"
#include "laitre_gmv.intfb.h"
#include "laitre_gfl.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LARCINB',0,ZHOOK_HANDLE)
ASSOCIATE(NUMFLDS=>YGFL%NUMFLDS, YCOMP=>YGFL%YCOMP, &
 & NPROMA=>YRDIM%NPROMA, &
 & NFTHER=>YRDIMF%NFTHER, &
 & NFLEN=>YRDIMV%NFLEN, NFLEVG=>YRDIMV%NFLEVG, NFLSA=>YRDIMV%NFLSA, &
 & LADVFW=>YRDYN%LADVFW, LQMHP=>YRDYN%LQMHP, LQMHPD=>YRDYN%LQMHPD, &
 & LQMHT=>YRDYN%LQMHT, LQMHVD=>YRDYN%LQMHVD, LQMHW=>YRDYN%LQMHW, &
 & LQMP=>YRDYN%LQMP, LQMPD=>YRDYN%LQMPD, LQMT=>YRDYN%LQMT, LQMVD=>YRDYN%LQMVD, &
 & LQMW=>YRDYN%LQMW, LSPLTHOIGFL=>YRDYN%LSPLTHOIGFL, &
 & NCURRENT_ITER=>YRDYN%NCURRENT_ITER, NSITER=>YRDYN%NSITER, &
 & NSLDIMK=>YRDYN%NSLDIMK, NSPDLAG=>YRDYN%NSPDLAG, NSPLTHOI=>YRDYN%NSPLTHOI, &
 & NSVDLAG=>YRDYN%NSVDLAG, NTLAG=>YRDYN%NTLAG, NVLAG=>YRDYN%NVLAG, &
 & NWLAG=>YRDYN%NWLAG, LSLHDHEAT=>YRDYN%LSLHDHEAT, &
 & MGPGMV_NHX=>YDGMV%MGPGMV_NHX, MGPGMV_SPD=>YDGMV%MGPGMV_SPD, &
 & MGPGMV_SVD=>YDGMV%MGPGMV_SVD, MGPGMV_T=>YDGMV%MGPGMV_T, &
 & MGPGMV_U=>YDGMV%MGPGMV_U, MGPGMV_V=>YDGMV%MGPGMV_V, NGPGMV=>YDGMV%NGPGMV, &
 & LRSIDDH=>YRLDDH%LRSIDDH, LRSLDDH=>YRLDDH%LRSLDDH, &
 & MSIDDH_PD0=>YRMDDH%MSIDDH_PD0, MSIDDH_T0=>YRMDDH%MSIDDH_T0, &
 & MSIDDH_U0=>YRMDDH%MSIDDH_U0, MSIDDH_V0=>YRMDDH%MSIDDH_V0, &
 & MSIDDH_VD0=>YRMDDH%MSIDDH_VD0, MSLDDH_NHX=>YRMDDH%MSLDDH_NHX, &
 & MSLDDH_T=>YRMDDH%MSLDDH_T, MSLDDH_U=>YRMDDH%MSLDDH_U, &
 & MSLDDH_V=>YRMDDH%MSLDDH_V, MSLDDH_VD=>YRMDDH%MSLDDH_VD, &
 & NDIMSIGMV=>YRMDDH%NDIMSIGMV, &
 & MSLB1C9=>YRPTRSLB1%MSLB1C9, MSLB1C9_SI=>YRPTRSLB1%MSLB1C9_SI, &
 & MSLB1DBBC9=>YRPTRSLB1%MSLB1DBBC9, MSLB1DPHI9=>YRPTRSLB1%MSLB1DPHI9, &
 & MSLB1GFL9=>YRPTRSLB1%MSLB1GFL9, MSLB1GFLF9=>YRPTRSLB1%MSLB1GFLF9, &
 & MSLB1GFLP9=>YRPTRSLB1%MSLB1GFLP9, MSLB1GFLSP9=>YRPTRSLB1%MSLB1GFLSP9, &
 & MSLB1GFLSPF9=>YRPTRSLB1%MSLB1GFLSPF9, MSLB1GWS9=>YRPTRSLB1%MSLB1GWS9, &
 & MSLB1NHX9=>YRPTRSLB1%MSLB1NHX9, MSLB1PD0=>YRPTRSLB1%MSLB1PD0, &
 & MSLB1PD9=>YRPTRSLB1%MSLB1PD9, MSLB1PD9_SI=>YRPTRSLB1%MSLB1PD9_SI, &
 & MSLB1RSSA9=>YRPTRSLB1%MSLB1RSSA9, MSLB1SP9=>YRPTRSLB1%MSLB1SP9, &
 & MSLB1T0=>YRPTRSLB1%MSLB1T0, MSLB1T9=>YRPTRSLB1%MSLB1T9, &
 & MSLB1T9_SI=>YRPTRSLB1%MSLB1T9_SI, MSLB1TF9=>YRPTRSLB1%MSLB1TF9, &
 & MSLB1TP9=>YRPTRSLB1%MSLB1TP9, MSLB1U0=>YRPTRSLB1%MSLB1U0, &
 & MSLB1U9=>YRPTRSLB1%MSLB1U9, MSLB1U9_SI=>YRPTRSLB1%MSLB1U9_SI, &
 & MSLB1UF9=>YRPTRSLB1%MSLB1UF9, MSLB1UP9=>YRPTRSLB1%MSLB1UP9, &
 & MSLB1UR9=>YRPTRSLB1%MSLB1UR9, MSLB1V0=>YRPTRSLB1%MSLB1V0, &
 & MSLB1V9=>YRPTRSLB1%MSLB1V9, MSLB1V9_SI=>YRPTRSLB1%MSLB1V9_SI, &
 & MSLB1VD0=>YRPTRSLB1%MSLB1VD0, MSLB1VD9=>YRPTRSLB1%MSLB1VD9, &
 & MSLB1VD9_SI=>YRPTRSLB1%MSLB1VD9_SI, MSLB1VDF9=>YRPTRSLB1%MSLB1VDF9, &
 & MSLB1VF9=>YRPTRSLB1%MSLB1VF9, MSLB1VP9=>YRPTRSLB1%MSLB1VP9, &
 & MSLB1VR9=>YRPTRSLB1%MSLB1VR9, NFLDSLB1=>YRPTRSLB1%NFLDSLB1)

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS + ALLOCATIONS.
!              ------------------------------------------

! * switch for GMV fields where SLHD is not applied
LLNOSLHD=.FALSE.

! * Pointers for interpolation weights controlling the horizontal part of 3D turbulence
!   IWNT - for those quantities being never subject to 3D turb
!   IWKM - momentum variables
!   IWKH - heat variables (for the moment all scalar variables)
IWNT=1
IWKGFL=1
IF (L3DTURB) THEN
  IWKM=2
  IWKH=3
ELSE
  IWKM=1
  IWKH=1
ENDIF

!     ------------------------------------------------------------------

!*       2.    ORIGIN POINT INTERPOLATIONS FOR GMV VARIABLES.
!              ----------------------------------------------

! * U-Momentum equation:

LLMOM=.TRUE.

! --- part of the RHS requiring a "high order" interpolation:
CALL LAITRE_GMV(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,IWKM,&
 & LCOMAD_W,LSLHD_W,LLMOM,LQMW,LQMHW,KL0,PLSCAW,PRSCAW, &
 & PB1(1,MSLB1U9),PGMVF(1,1,MGPGMV_U))

IF (LRSLDDH) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      PGMVTNDSL(JROF,JLEV,MSLDDH_U)=PGMVTNDSL(JROF,JLEV,MSLDDH_U) &
      & +PGMVF(JROF,JLEV,MGPGMV_U)
    ENDDO
  ENDDO
ENDIF

IF ((NSPLTHOI /= 0).AND.(NWLAG < 4)) THEN
  ! --- part of the RHS requiring special "high order" interpolation
  IF (NSPLTHOI == 1) THEN
    LLHOI2=LLNOSLHD
    IWK=NSLDIMK
  ELSE
    LLHOI2=LSLHD_W
    IWK=IWKM
  ENDIF
  CALL LAITRE_GMV(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,IWK,&
   & LCOMAD_W,LLHOI2,LLMOM,LQMW,LQMHW,KL0,PLSCAW,PRSCAW, &
   & PB1(1,MSLB1UF9),ZGMVF)
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      PGMVF(JROF,JLEV,MGPGMV_U)=PGMVF(JROF,JLEV,MGPGMV_U)+ZGMVF(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

IF(NWLAG >= 3) THEN

  ! --- save U in some cases:
  IF (LD2TLFF1) THEN
    ! Interpolate U at the origin point and use PUFZ
    ! to store the interpolated quantities.
    CALL LAITRE_GMV(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,IWKM,&
     & LCOMAD_W,LSLHD_W,LLMOM,LQMW,LQMHW,KL0,PLSCAW,PRSCAW, &
     & PB1(1,MSLB1UR9),PUFZ)
  ELSE
    ! Save PGMVF(.,.,MGPGMV_U) in case of refined treatment of
    ! Coriolis term and lagged physics in 2TL scheme:
    PUFZ(KST:KPROF,1:NFLEVG)=PGMVF(KST:KPROF,1:NFLEVG,MGPGMV_U)
  ENDIF

  ! --- part of the RHS requiring a trilinear interpolation:
  IF (LCOMAD_W) THEN
    CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
     & PLSCAW(1,1,YYTLSCAW%M_WDLAMAD),PLSCAW(1,1,YYTLSCAW%M_WDLOMAD+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVERMAD),&
     & PB1(1,MSLB1U0),ZGMVF)  
  ELSE
    CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
     & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PLSCAW(1,1,YYTLSCAW%M_WDLO+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVER),&
     & PB1(1,MSLB1U0),ZGMVF)  
  ENDIF
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      PGMVF(JROF,JLEV,MGPGMV_U)=PGMVF(JROF,JLEV,MGPGMV_U)+ZGMVF(JROF,JLEV)
    ENDDO
  ENDDO

  IF (LRSIDDH) THEN
    ! Linear terms interpolated separately for DDH.
    IF (LCOMAD_W) THEN
      CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
       & PLSCAW(1,1,YYTLSCAW%M_WDLAMAD),PLSCAW(1,1,YYTLSCAW%M_WDLOMAD+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVERMAD),&
       & PB1(1,MSLB1U9_SI),ZGMVF)
    ELSE
      CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
       & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PLSCAW(1,1,YYTLSCAW%M_WDLO+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVER),&
       & PB1(1,MSLB1U9_SI),ZGMVF)
    ENDIF
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        PGMVTNDSI(JROF,JLEV,MSIDDH_U0)=PGMVTNDSI(JROF,JLEV,MSIDDH_U0)+ZGMVF(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF

  IF (LSLINL .AND. NCURRENT_ITER == 0) THEN
    ! Linear terms interpolated separately when required.
    IF (LCOMAD_W) THEN
      CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
       & PLSCAW(1,1,YYTLSCAW%M_WDLAMAD),PLSCAW(1,1,YYTLSCAW%M_WDLOMAD+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVERMAD),&
       & PB1(1,MSLB1U9_SI),PGMVF_SI(1,1,MGPGMV_U))  
    ELSE
      CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
       & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PLSCAW(1,1,YYTLSCAW%M_WDLO+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVER),&
       & PB1(1,MSLB1U9_SI),PGMVF_SI(1,1,MGPGMV_U))  
    ENDIF
  ENDIF

  ! --- Split physics requiring a trilinear interpolation:
  IF(LDSLPHY) THEN
    IF (LCOMAD_W) THEN
      CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
       & PLSCAW(1,1,YYTLSCAW%M_WDLAMAD),PLSCAW(1,1,YYTLSCAW%M_WDLOMAD+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVERMAD),&
       & PB1(1,MSLB1UP9),PUPF) 
    ELSE
      CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
       & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PLSCAW(1,1,YYTLSCAW%M_WDLO+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVER),&
       & PB1(1,MSLB1UP9),PUPF)   
    ENDIF   
  ENDIF

ENDIF
   
! * V-Momentum equation:

LLMOM=.TRUE.

! --- part of the RHS requiring a "high order" interpolation:
CALL LAITRE_GMV(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,IWKM,&
 & LCOMAD_W,LSLHD_W,LLMOM,LQMW,LQMHW,KL0,PLSCAW,PRSCAW, &
 & PB1(1,MSLB1V9),PGMVF(1,1,MGPGMV_V))

IF (LRSLDDH) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      PGMVTNDSL(JROF,JLEV,MSLDDH_V)=PGMVTNDSL(JROF,JLEV,MSLDDH_V) &
      & +PGMVF(JROF,JLEV,MGPGMV_V)
    ENDDO
  ENDDO
ENDIF

IF ((NSPLTHOI /= 0).AND.(NWLAG < 4)) THEN
  ! --- part of the RHS requiring special "high order" interpolation
  IF (NSPLTHOI == 1) THEN
    LLHOI2=LLNOSLHD
    IWK=NSLDIMK
  ELSE
    LLHOI2=LSLHD_W
    IWK=IWKM
  ENDIF
  CALL LAITRE_GMV(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,IWK,&
   & LCOMAD_W,LLHOI2,LLMOM,LQMW,LQMHW,KL0,PLSCAW,PRSCAW, &
   & PB1(1,MSLB1VF9),ZGMVF)
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      PGMVF(JROF,JLEV,MGPGMV_V)=PGMVF(JROF,JLEV,MGPGMV_V)+ZGMVF(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

IF(NWLAG >= 3) THEN

  ! --- save V in some cases:
  IF (LD2TLFF1) THEN
    ! Interpolate V at the origin point and use PVFZ
    ! to store the interpolated quantities.
    CALL LAITRE_GMV(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,IWKM,&
     & LCOMAD_W,LSLHD_W,LLMOM,LQMW,LQMHW,KL0,PLSCAW,PRSCAW, &
     & PB1(1,MSLB1VR9),PVFZ)
  ELSE
    ! Save PGMVF(.,.,MGPGMV_V) in case of refined treatment of
    ! Coriolis term and lagged physics in 2TL scheme:
    PVFZ(KST:KPROF,1:NFLEVG)=PGMVF(KST:KPROF,1:NFLEVG,MGPGMV_V)
  ENDIF

  ! --- part of the RHS requiring a trilinear interpolation:
  IF (LCOMAD_W) THEN
    CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
     & PLSCAW(1,1,YYTLSCAW%M_WDLAMAD),PLSCAW(1,1,YYTLSCAW%M_WDLOMAD+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVERMAD),&
     & PB1(1,MSLB1V0),ZGMVF)
  ELSE
    CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
     & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PLSCAW(1,1,YYTLSCAW%M_WDLO+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVER),&
     & PB1(1,MSLB1V0),ZGMVF)
  ENDIF  
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      PGMVF(JROF,JLEV,MGPGMV_V)=PGMVF(JROF,JLEV,MGPGMV_V)+ZGMVF(JROF,JLEV)
    ENDDO
  ENDDO

  IF (LRSIDDH) THEN
    ! Linear terms interpolated separately for DDH.
    IF (LCOMAD_W) THEN
      CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
       & PLSCAW(1,1,YYTLSCAW%M_WDLAMAD),PLSCAW(1,1,YYTLSCAW%M_WDLOMAD+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVERMAD),&
       & PB1(1,MSLB1V9_SI),ZGMVF)
    ELSE
      CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
       & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PLSCAW(1,1,YYTLSCAW%M_WDLO+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVER),&
       & PB1(1,MSLB1V9_SI),ZGMVF)
    ENDIF  
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        PGMVTNDSI(JROF,JLEV,MSIDDH_V0)=PGMVTNDSI(JROF,JLEV,MSIDDH_V0)+ZGMVF(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF

  IF (LSLINL .AND. NCURRENT_ITER == 0) THEN
    ! Linear terms interpolated separately when required.
    IF (LCOMAD_W) THEN
      CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
       & PLSCAW(1,1,YYTLSCAW%M_WDLAMAD),PLSCAW(1,1,YYTLSCAW%M_WDLOMAD+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVERMAD),&
       & PB1(1,MSLB1V9_SI),PGMVF_SI(1,1,MGPGMV_V)) 
    ELSE
      CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
       & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PLSCAW(1,1,YYTLSCAW%M_WDLO+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVER),&
       & PB1(1,MSLB1V9_SI),PGMVF_SI(1,1,MGPGMV_V)) 
    ENDIF  
  ENDIF

  ! --- Split physics requiring a trilinear interpolation:
  IF(LDSLPHY) THEN
    IF (LCOMAD_W) THEN
      CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
       & PLSCAW(1,1,YYTLSCAW%M_WDLAMAD),PLSCAW(1,1,YYTLSCAW%M_WDLOMAD+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVERMAD),&
       & PB1(1,MSLB1VP9),PVPF)
    ELSE
      CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
       & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PLSCAW(1,1,YYTLSCAW%M_WDLO+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVER),&
       & PB1(1,MSLB1VP9),PVPF)
    ENDIF                
  ENDIF

ENDIF

! * Temperature equation:

LLMOM=.FALSE. .OR. (.NOT.LSLHDHEAT)

! --- part of the RHS requiring a "high order" interpolation:
CALL LAITRE_GMV(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,IWKH,&
 & LCOMAD_T,LSLHD_T,LLMOM,LQMT,LQMHT,KL0,PLSCAW,PRSCAW, &
 & PB1(1,MSLB1T9),PGMVF(1,1,MGPGMV_T))

IF (LRSLDDH) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      PGMVTNDSL(JROF,JLEV,MSLDDH_T)=PGMVTNDSL(JROF,JLEV,MSLDDH_T) &
      & +PGMVF(JROF,JLEV,MGPGMV_T)
    ENDDO
  ENDDO
ENDIF

IF ((NSPLTHOI /= 0).AND.(NTLAG < 4)) THEN
  ! --- part of the RHS requiring special "high order" interpolation
  IF (NSPLTHOI == 1) THEN
    LLHOI2=LLNOSLHD
    IWK=NSLDIMK
  ELSE
    LLHOI2=LSLHD_T
    IWK=IWKH
  ENDIF
  CALL LAITRE_GMV(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,IWK,&
   & LCOMAD_T,LLHOI2,LLMOM,LQMT,LQMHT,KL0,PLSCAW,PRSCAW, &
   & PB1(1,MSLB1TF9),ZGMVF)
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      PGMVF(JROF,JLEV,MGPGMV_T)=PGMVF(JROF,JLEV,MGPGMV_T)+ZGMVF(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

IF(NTLAG >= 3) THEN

  ! --- part of the RHS requiring a trilinear interpolation:
  IF (LCOMAD_T) THEN
    CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
     & PLSCAW(1,1,YYTLSCAW%M_WDLAMAD),PLSCAW(1,1,YYTLSCAW%M_WDLOMAD+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVERMAD),&
     & PB1(1,MSLB1T0),ZGMVF)
  ELSE
    CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
     & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PLSCAW(1,1,YYTLSCAW%M_WDLO+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVER),&
     & PB1(1,MSLB1T0),ZGMVF)
  ENDIF  
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      PGMVF(JROF,JLEV,MGPGMV_T)=PGMVF(JROF,JLEV,MGPGMV_T)+ZGMVF(JROF,JLEV)
    ENDDO
  ENDDO

  IF (LRSIDDH) THEN
    ! Linear terms interpolated separately for DDH.
    IF (LCOMAD_T) THEN
      CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
       & PLSCAW(1,1,YYTLSCAW%M_WDLAMAD),PLSCAW(1,1,YYTLSCAW%M_WDLOMAD+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVERMAD),&
       & PB1(1,MSLB1T9_SI),ZGMVF)
    ELSE
      CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
       & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PLSCAW(1,1,YYTLSCAW%M_WDLO+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVER),&
       & PB1(1,MSLB1T9_SI),ZGMVF)
    ENDIF
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        PGMVTNDSI(JROF,JLEV,MSIDDH_T0)=PGMVTNDSI(JROF,JLEV,MSIDDH_T0)+ZGMVF(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF

  IF (LSLINL .AND. NCURRENT_ITER == 0) THEN
    ! Linear terms interpolated separately when required.
    IF (LCOMAD_T) THEN
      CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
       & PLSCAW(1,1,YYTLSCAW%M_WDLAMAD),PLSCAW(1,1,YYTLSCAW%M_WDLOMAD+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVERMAD),&
       & PB1(1,MSLB1T9_SI),PGMVF_SI(1,1,MGPGMV_T)) 
    ELSE
      CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
       & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PLSCAW(1,1,YYTLSCAW%M_WDLO+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVER),&
       & PB1(1,MSLB1T9_SI),PGMVF_SI(1,1,MGPGMV_T))  
    ENDIF
  ENDIF

  ! --- Split physics requiring a trilinear interpolation:
  IF(LDSLPHY) THEN
    IF (LCOMAD_T) THEN
      CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
       & PLSCAW(1,1,YYTLSCAW%M_WDLAMAD),PLSCAW(1,1,YYTLSCAW%M_WDLOMAD+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVERMAD),&
       & PB1(1,MSLB1TP9),PTPF)
    ELSE
      CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
       & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PLSCAW(1,1,YYTLSCAW%M_WDLO+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVER),&
       & PB1(1,MSLB1TP9),PTPF)
    ENDIF
  ENDIF

ENDIF

! * Pressure departure variable equation (NH model):

IF (LNHDYN) THEN

LLMOM=.TRUE.

  ! --- part of the RHS requiring a "high order" interpolation:
  CALL LAITRE_GMV(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,IWNT,&
   & LCOMAD_SPD,LSLHD_SPD,LLMOM,LQMPD,LQMHPD,KL0,PLSCAW,PRSCAW, &
   & PB1(1,MSLB1PD9),PGMVF(1,1,MGPGMV_SPD))

  ! diabatic tendency is 0 for the time being in this equation;
  ! some code must be activated here in the future when the non-zero
  ! diabatic tendency will be coded.
  !later IF (LRSLDDH) THEN
  !later   PGMVTNDSL(KST:KPROF,1:NFLEVG,MSLDDH_PD)=PGMVTNDSL(KST:KPROF,1:NFLEVG,MSLDDH_PD) &
  !later    & +PGMVF(KST:KPROF,1:NFLEVG,MGPGMV_SPD)
  !later ENDIF

  !later IF ((NSPLTHOI /= 0).AND.(NSPDLAG < 4)) THEN
  !later   ...
  !later ENDIF

  !later IF(NSPDLAG >= 3) THEN
  IF(NSPDLAG == 3) THEN

    ! --- part of the RHS requiring a trilinear interpolation:
    IF (LCOMAD_SPD) THEN
      CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
       & PLSCAW(1,1,YYTLSCAW%M_WDLAMAD),PLSCAW(1,1,YYTLSCAW%M_WDLOMAD+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVERMAD),&
       & PB1(1,MSLB1PD0),ZGMVF)
    ELSE
      CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
       & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PLSCAW(1,1,YYTLSCAW%M_WDLO+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVER),&
       & PB1(1,MSLB1PD0),ZGMVF)
    ENDIF  
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        PGMVF(JROF,JLEV,MGPGMV_SPD)=PGMVF(JROF,JLEV,MGPGMV_SPD)+ZGMVF(JROF,JLEV)
      ENDDO
    ENDDO

    IF (LRSIDDH) THEN
      ! Linear terms interpolated separately for DDH.
      IF (LCOMAD_SPD) THEN
        CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
         & PLSCAW(1,1,YYTLSCAW%M_WDLAMAD),PLSCAW(1,1,YYTLSCAW%M_WDLOMAD+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVERMAD),&
         & PB1(1,MSLB1PD9_SI),ZGMVF)
      ELSE
        CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
         & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PLSCAW(1,1,YYTLSCAW%M_WDLO+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVER),&
         & PB1(1,MSLB1PD9_SI),ZGMVF)
      ENDIF
      DO JLEV=1,NFLEVG
        DO JROF=KST,KPROF
          PGMVTNDSI(JROF,JLEV,MSIDDH_PD0)=PGMVTNDSI(JROF,JLEV,MSIDDH_PD0)+ZGMVF(JROF,JLEV)
        ENDDO
      ENDDO
    ENDIF

    IF (LSLINL .AND. NCURRENT_ITER == 0) THEN
      ! Linear terms interpolated separately when required.
      IF (LCOMAD_SPD) THEN
        CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
         & PLSCAW(1,1,YYTLSCAW%M_WDLAMAD),PLSCAW(1,1,YYTLSCAW%M_WDLOMAD+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVERMAD),&
         & PB1(1,MSLB1PD9_SI),PGMVF_SI(1,1,MGPGMV_SPD))  
      ELSE
        CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
         & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PLSCAW(1,1,YYTLSCAW%M_WDLO+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVER),&
         & PB1(1,MSLB1PD9_SI),PGMVF_SI(1,1,MGPGMV_SPD))  
      ENDIF
    ENDIF

  ENDIF

ENDIF

! * Vertical divergence equation (NH model):
!   Valid for:
!   - LNH_PDVD=T: case LGWADV=F.
!   - LNH_PDVD=T: case (LGWADV,LVFE_GW)=T,T.
!   - LNH_GEOGW=T: case LVERTFE=T.

IF (LNHDYN) THEN

  LLMOM=.TRUE.
  LL1=LNH_PDVD.AND.(.NOT.LGWADV)
  LL2=LNH_PDVD.AND.LGWADV.AND.LVFE_GW
  LL3=LNH_PDVD.AND.LGWADV.AND.(ND4SYS == 2).AND.(NCURRENT_ITER < NSITER)

  ! --- part of the RHS requiring a "high order" interpolation:
  IF (LL1.OR.LL2.OR.LNH_GEOGW) THEN
    CALL LAITRE_GMV(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,IWKM,&
     & LCOMAD_SVD,LSLHD_SVD,LLMOM,LQMVD,LQMHVD,KL0,PLSCAW,PRSCAW, &
     & PB1(1,MSLB1VD9),PGMVF(1,1,MGPGMV_SVD))
  ENDIF

  IF (LRSLDDH) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        PGMVTNDSL(JROF,JLEV,MSLDDH_VD)=PGMVTNDSL(JROF,JLEV,MSLDDH_VD) &
        & +PGMVF(JROF,JLEV,MGPGMV_SVD)
      ENDDO
    ENDDO
  ENDIF

  IF ((NSPLTHOI /= 0).AND.(NSVDLAG < 4)) THEN
    ! --- part of the RHS requiring special "high order" interpolation
    IF (NSPLTHOI == 1) THEN
      LLHOI2=LLNOSLHD
      IWK=NSLDIMK
    ELSE
      LLHOI2=LSLHD_SVD
      IWK=IWKM
    ENDIF
    CALL LAITRE_GMV(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,IWK,&
     & LCOMAD_SVD,LLHOI2,LLMOM,LQMVD,LQMHVD,KL0,PLSCAW,PRSCAW, &
     & PB1(1,MSLB1VDF9),ZGMVF)
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        PGMVF(JROF,JLEV,MGPGMV_SVD)=PGMVF(JROF,JLEV,MGPGMV_SVD)+ZGMVF(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF

  ! --- "X" variable requiring a "high order" interpolation,
  !     present only if NVDVAR=4 (the SLHD interpolation is never
  !     applied to this quantity):
  IF ((LL1.OR.LL3).AND.(NVDVAR == 4)) THEN
    CALL LAITRE_GMV(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,IWNT,&
     & LCOMAD_SVD,LLNOSLHD,LLMOM,LQMVD,LQMHVD,KL0,PLSCAW,PRSCAW, &
     & PB1(1,MSLB1NHX9),PGMVF(1,1,MGPGMV_NHX))
  ENDIF

  IF (LRSLDDH) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        PGMVTNDSL(JROF,JLEV,MSLDDH_NHX)=PGMVTNDSL(JROF,JLEV,MSLDDH_NHX) &
        & +PGMVF(JROF,JLEV,MGPGMV_NHX)
      ENDDO
    ENDDO
  ENDIF

  IF(NSVDLAG >= 3) THEN

    ! --- part of the RHS requiring a trilinear interpolation:
    IF(LL1.OR.LL2.OR.LNH_GEOGW) THEN
      IF (LCOMAD_SVD) THEN
        CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
         & PLSCAW(1,1,YYTLSCAW%M_WDLAMAD),PLSCAW(1,1,YYTLSCAW%M_WDLOMAD+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVERMAD),&
         & PB1(1,MSLB1VD0),ZGMVF)
      ELSE
        CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
         & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PLSCAW(1,1,YYTLSCAW%M_WDLO+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVER),&
         & PB1(1,MSLB1VD0),ZGMVF)
      ENDIF  
      DO JLEV=1,NFLEVG
        DO JROF=KST,KPROF
          PGMVF(JROF,JLEV,MGPGMV_SVD)=PGMVF(JROF,JLEV,MGPGMV_SVD)+ZGMVF(JROF,JLEV)
        ENDDO
      ENDDO
    ENDIF

    IF (LRSIDDH) THEN
      ! Linear terms interpolated separately when required.
      IF (LCOMAD_SVD) THEN
        CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
         & PLSCAW(1,1,YYTLSCAW%M_WDLAMAD),PLSCAW(1,1,YYTLSCAW%M_WDLOMAD+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVERMAD),&
         & PB1(1,MSLB1VD9_SI),ZGMVF)
      ELSE
        CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
         & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PLSCAW(1,1,YYTLSCAW%M_WDLO+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVER),&
         & PB1(1,MSLB1VD9_SI),ZGMVF)
      ENDIF
      DO JLEV=1,NFLEVG
        DO JROF=KST,KPROF
          PGMVTNDSI(JROF,JLEV,MSIDDH_VD0)=PGMVTNDSI(JROF,JLEV,MSIDDH_VD0)+ZGMVF(JROF,JLEV)
        ENDDO
      ENDDO
    ENDIF

    IF (LSLINL .AND. NCURRENT_ITER == 0) THEN
      ! Linear terms interpolated separately when required.
      IF (LCOMAD_SVD) THEN
        CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
         & PLSCAW(1,1,YYTLSCAW%M_WDLAMAD),PLSCAW(1,1,YYTLSCAW%M_WDLOMAD+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVERMAD),&
         & PB1(1,MSLB1VD9_SI),PGMVF_SI(1,1,MGPGMV_SVD))
      ELSE
        CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
         & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PLSCAW(1,1,YYTLSCAW%M_WDLO+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVER),&
         & PB1(1,MSLB1VD9_SI),PGMVF_SI(1,1,MGPGMV_SVD))  
      ENDIF
    ENDIF

  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       3.    ORIGIN POINT INTERPOLATIONS FOR GFL VARIABLES.
!              ----------------------------------------------

! * Allocation:
IF ((NSPLTHOI /= 0).OR.LSPLTHOIGFL) ALLOCATE (ZGFLF(NPROMA,NFLEVG))

! * The interpolations are tri-dimensional ones.

DO JGFL=1,NUMFLDS

  IF(YCOMP(JGFL)%LADV) THEN

    IF (TRIM(YCOMP(JGFL)%CNAME) == 'TKE' ) THEN
      LLMOM=.TRUE.
    ELSE
      LLMOM=.FALSE. .OR. (.NOT.LSLHDHEAT)
    ENDIF

    IF (L3DTURB) THEN
      LLHORTURB=YCOMP(JGFL)%LHORTURB
      IF(LLHORTURB) THEN
        IWKGFL=IWKH
        IF (TRIM(YCOMP(JGFL)%CNAME) == 'TKE' ) IWKGFL=IWKM
      ELSE
        IWKGFL=1
      ENDIF
    ELSE
      IWKGFL=1
    ENDIF
      
    ! --- part of the RHS requiring a "high order" interpolation or a linear one
    !     according to the value of YCOMP(JGFL)%CSLINT:
    IF (YCOMP(JGFL)%CSLINT == 'LIN(MAD)    ') THEN
      CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
       & PLSCAW(1,1,YYTLSCAW%M_WDLAMAD),PLSCAW(1,1,YYTLSCAW%M_WDLOMAD+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVERMAD),&
       & PB1(1,MSLB1GFL9+(YCOMP(JGFL)%MP_SL1-1)*(NFLEN-NFLSA+1)),PGFLF(1,1,JGFL))
    ELSEIF (YCOMP(JGFL)%CSLINT == 'LIN         ') THEN
      CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
       & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PLSCAW(1,1,YYTLSCAW%M_WDLO+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVER),&
       & PB1(1,MSLB1GFL9+(YCOMP(JGFL)%MP_SL1-1)*(NFLEN-NFLSA+1)),PGFLF(1,1,JGFL))
    ELSE
      ! --- GFL requiring a "high order" interpolation:
      CALL LAITRE_GFL(JGFL,KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,KHVI,IWKGFL, &
       & YCOMP(JGFL)%CSLINT,LLMOM,KL0,PLSCAW,PRSCAW, &
       & PB1(1,MSLB1GFL9+(YCOMP(JGFL)%MP_SL1-1)*(NFLEN-NFLSA+1)), &
       & PB1(1,MSLB1GFLSP9+(YCOMP(JGFL)%MP_SPL-1)*(NFLEN-NFLSA+1)), &
       & PGFLF(1,1,JGFL))
    ENDIF

    IF (LRSLDDH) THEN
      DO JLEV=1,NFLEVG
        DO JROF=KST,KPROF
          PGFLTNDSL(JROF,JLEV,JGFL)=PGFLTNDSL(JROF,JLEV,JGFL) &
          & +PGFLF(JROF,JLEV,JGFL)
        ENDDO
      ENDDO
    ENDIF

    LLTDIABLIN=YCOMP(JGFL)%LTDIABLIN
    IF ((NSPLTHOI /= 0).AND.(.NOT.LLTDIABLIN)) THEN
      ! --- part of the RHS requiring special "high order" interpolation
      IF (NSPLTHOI == 1) THEN
        ! Deactivate SLHD in case it is active
        SELECT CASE (YCOMP(JGFL)%CSLINT)
          CASE ('LAITQM(SLD) ')
            CLINT='LAITQM      '
          CASE ('LAITQMH(SLD)')
            CLINT='LAITQMH     '
          CASE ('LAITRI(SLD) ')
            CLINT='LAITRI      '
          CASE DEFAULT
            CLINT=YCOMP(JGFL)%CSLINT
        END SELECT
        IWK=NSLDIMK
      ELSE
        CLINT=YCOMP(JGFL)%CSLINT
        IWK=IWKGFL
      ENDIF
      CALL LAITRE_GFL(JGFL,KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,KHVI,IWK, &
       & CLINT,LLMOM,KL0,PLSCAW,PRSCAW, &
       & PB1(1,MSLB1GFLF9+(YCOMP(JGFL)%MP_SL1-1)*(NFLEN-NFLSA+1)), &
       & PB1(1,MSLB1GFLSPF9+(YCOMP(JGFL)%MP_SPL-1)*(NFLEN-NFLSA+1)), &
       & ZGFLF)
      DO JLEV=1,NFLEVG
        DO JROF=KST,KPROF
          PGFLF(JROF,JLEV,JGFL)= PGFLF(JROF,JLEV,JGFL) + ZGFLF(JROF,JLEV)
        ENDDO
      ENDDO
    ENDIF

    ! --- Split physics requiring a trilinear interpolation:
    !  This time the same but for different purpose (and different physics). 
    !  Unlike in previous case, here the useless computation is not performed.
    LLTDIABLIN=YCOMP(JGFL)%LTDIABLIN

    LLCOMAD=(YCOMP(JGFL)%CSLINT == 'LIN(MAD)    ') .OR. &
     &      (YCOMP(JGFL)%CSLINT == 'LAITQM(MAD) ') .OR. &
     &      (YCOMP(JGFL)%CSLINT == 'LAITQMH(MAD)') .OR. &
     &      (YCOMP(JGFL)%CSLINT == 'LAITRI(MAD) ') 

    IF(LLTDIABLIN) THEN
      IF (LLCOMAD ) THEN
        CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
         & PLSCAW(1,1,YYTLSCAW%M_WDLAMAD),PLSCAW(1,1,YYTLSCAW%M_WDLOMAD+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVERMAD),&
         & PB1(1,MSLB1GFLF9+(YCOMP(JGFL)%MP_SL1-1)*(NFLEN-NFLSA+1)),ZGFLF)
      ELSE
        CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
         & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PLSCAW(1,1,YYTLSCAW%M_WDLO+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVER),&
         & PB1(1,MSLB1GFLF9+(YCOMP(JGFL)%MP_SL1-1)*(NFLEN-NFLSA+1)),ZGFLF)
      ENDIF
      DO JLEV=1,NFLEVG
        DO JROF=KST,KPROF
          PGFLF(JROF,JLEV,JGFL)=PGFLF(JROF,JLEV,JGFL)+ZGFLF(JROF,JLEV)
        ENDDO
      ENDDO
    ENDIF

  ENDIF ! YCOMP(JGFL)%LADV

  ! --- Split physics requiring a trilinear interpolation:
  IF(YCOMP(JGFL)%LPHY) THEN
    ! The numbering of GFL fields in PGFLSLP should be consistent with
    !  what is done in GPADDSLPHY and SUSLB.
    ! For the time being fields in interpolation buffer are counted even
    !  if they are useless.
    LLCOMAD=(YCOMP(JGFL)%CSLINT == 'LIN(MAD)    ') .OR. &
     &      (YCOMP(JGFL)%CSLINT == 'LAITQM(MAD) ') .OR. &
     &      (YCOMP(JGFL)%CSLINT == 'LAITQMH(MAD)') .OR. &
     &      (YCOMP(JGFL)%CSLINT == 'LAITRI(MAD) ') 
    IF (LLCOMAD ) THEN
      CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
       & PLSCAW(1,1,YYTLSCAW%M_WDLAMAD),PLSCAW(1,1,YYTLSCAW%M_WDLOMAD+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVERMAD),&
       & PB1(1,MSLB1GFLP9+(JGFL-1)*(NFLEN-NFLSA+1)),PGFLPF(1,1,JGFL))
    ELSE
      CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
       & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PLSCAW(1,1,YYTLSCAW%M_WDLO+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVER),&
       & PB1(1,MSLB1GFLP9+(JGFL-1)*(NFLEN-NFLSA+1)),PGFLPF(1,1,JGFL))
    ENDIF  
  ENDIF

ENDDO

! Deallocation
IF (ALLOCATED(ZGFLF)) DEALLOCATE(ZGFLF)

!     ------------------------------------------------------------------

!*       4.    ORIGIN POINT INTERPOLATIONS FOR GMVS VARIABLES.
!              -----------------------------------------------

LLMOM=.TRUE.

! * The interpolations are tri-dimensional and 2D ones.
!   Remark: 
!   The available 2D "high order" interpolator is LAIDDI.
!   The SLHD interpolator is never applied to continuity equation.

! * Continuity equation:

! --- 3D part of the RHS requiring a "high order" interpolation:
IF(NVLAG == 2) THEN
  CALL LAITRE_GMV(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,IWNT,&
   & LCOMAD_SP,LLNOSLHD,LLMOM,LQMP,LQMHP,KL0,PLSCAW,PRSCAW, &
   & PB1(1,MSLB1C9),PCF)
ENDIF

! --- 3D part of the RHS requiring a trilinear interpolation:
IF(NVLAG == 3) THEN
  IF (LCOMAD_SP) THEN
    CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
     & PLSCAW(1,1,YYTLSCAW%M_WDLAMAD),PLSCAW(1,1,YYTLSCAW%M_WDLOMAD+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVERMAD),&
     & PB1(1,MSLB1C9),PCF)
  ELSE
    CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
     & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PLSCAW(1,1,YYTLSCAW%M_WDLO+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVER),&
     & PB1(1,MSLB1C9),PCF)
  ENDIF  
  IF (LSLINLC1.OR.(LSLINLC2.AND. NCURRENT_ITER == 0)) THEN
    IF (LCOMAD_SP) THEN
      CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
       & PLSCAW(1,1,YYTLSCAW%M_WDLAMAD),PLSCAW(1,1,YYTLSCAW%M_WDLOMAD+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVERMAD),&
       & PB1(1,MSLB1C9_SI),PCF_SI)
    ELSE
      CALL LAITLI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,&
       & PLSCAW(1,1,YYTLSCAW%M_WDLAT),PLSCAW(1,1,YYTLSCAW%M_WDLO+1),KL0(1,1,1),PLSCAW(1,1,YYTLSCAW%M_WDVER),&
       & PB1(1,MSLB1C9_SI),PCF_SI)
    ENDIF
  ENDIF
ENDIF

! --- 2D part of the RHS requiring a "high order" interpolation:
IF(.NOT.LQMP.AND..NOT.LQMHP) THEN
  IF (LCOMAD_SP) THEN
    CALL LAIDDI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,0, &
     & PRSCAW(1,1,YYTRSCAW%M_WCLAMAD(IWNT)),PLSCAW(1,1,YYTLSCAW%M_WDLOMAD),PRSCAW(1,1,YYTRSCAW%M_WCLOMAD(IWNT)),KLH0,&
     & PB1(1,MSLB1SP9),PDP)
  ELSE
    CALL LAIDDI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,0, &
     & PRSCAW(1,1,YYTRSCAW%M_WCLA(IWNT)),PLSCAW(1,1,YYTLSCAW%M_WDLO),PRSCAW(1,1,YYTRSCAW%M_WCLO(IWNT)),KLH0,&
     & PB1(1,MSLB1SP9),PDP)
  ENDIF
ELSE
  IF (LCOMAD_SP) THEN
    CALL LAIDDI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,1, &
     & PRSCAW(1,1,YYTRSCAW%M_WCLAMAD(IWNT)),PLSCAW(1,1,YYTLSCAW%M_WDLOMAD),PRSCAW(1,1,YYTRSCAW%M_WCLOMAD(IWNT)),KLH0,&
     & PB1(1,MSLB1SP9),PDP)
  ELSE
    CALL LAIDDI(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,1, &
     & PRSCAW(1,1,YYTRSCAW%M_WCLA(IWNT)),PLSCAW(1,1,YYTLSCAW%M_WDLO),PRSCAW(1,1,YYTRSCAW%M_WCLO(IWNT)),KLH0,&
     & PB1(1,MSLB1SP9),PDP)
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       5.    ORIGIN POINT INTERPOLATIONS FOR SOME MISCELLANEOUS VARIABLES.
!              -------------------------------------------------------------

! * The interpolations are tri-dimensional ones (excepted for
!   the horizontal quantity "GWD" which requires a horizontal
!   interpolation).
!   Remark: the available 3D "high order" interpolators are
!   LAITRI, LAITQM and LAITQMH (called via LAITRE_GMV and LAITRE_GFL);
!   the 3D trilinear interpolator is LAITLI;
!   the available 2D "high order" interpolator is LAIDDI.
!   The SLHD interpolator is never applied on these variables.

! * Term "rs/a" used for the deep atmosphere formulation of equations:
!   It requires a "high order" interpolation.

IF ((LVERCOR.OR.(LRWSDLW.AND.LRWSDLR)).AND.LADVFW) THEN
  CALL LAITRE_GMV(KASLB1,NPROMA,KST,KPROF,NFLEVG,NFLSA,NFLEN,IWNT,&
   & LCOMAD_W,LLNOSLHD,LLMOM,LQMW,LQMHW,KL0,PLSCAW,PRSCAW, &
   & PB1(1,MSLB1RSSA9),PRSAF)
ENDIF

! * Additional terms required for diagnostic BBC in NH model.
!   - Quantity "GWS" requires a 2D horizontal "high order" interpolation.
!   - If NSVDLAG=2, quantities "DBBC" and "DPHI" requires a "high order"
!     interpolation (SLHD interpolations, vertical Hermite cubic and
!     vertical spline cubic interpolations are not coded for these
!     quantities).
!   - If NSVDLAG=3, quantities "DBBC" and "DPHI" requires a trilinear
!     interpolation.
!   - Note that the calculation which is done for "DBBC" and "DPHI"
!     only provides the interpolated value for the bottom full layer.

IF (LNHDYN.AND.LRDBBC) THEN

  DO JF=1,3
    DO JROF=KST,KPROF
      ZWCLA(JROF,JF)=PRSCAW(JROF,NFLEVG,YYTRSCAW%M_WCLA(IWNT)+JF-1)
      ZWCLO(JROF,JF,1)=PRSCAW(JROF,NFLEVG,YYTRSCAW%M_WCLO(IWNT)+JF-1)
      ZWCLO(JROF,JF,2)=PRSCAW(JROF,NFLEVG,YYTRSCAW%M_WCLO(IWNT)+JF+2)
      ZWCLAMAD(JROF,JF)=PRSCAW(JROF,NFLEVG,YYTRSCAW%M_WCLAMAD(IWNT)+JF-1)
      ZWCLOMAD(JROF,JF,1)=PRSCAW(JROF,NFLEVG,YYTRSCAW%M_WCLOMAD(IWNT)+JF-1)
      ZWCLOMAD(JROF,JF,2)=PRSCAW(JROF,NFLEVG,YYTRSCAW%M_WCLOMAD(IWNT)+JF+2)
    ENDDO
  ENDDO
  DO JROF=KST,KPROF
    ZWDLO(JROF,0)=PLSCAW(JROF,NFLEVG,YYTLSCAW%M_WDLO)
    ZWDLO(JROF,1)=PLSCAW(JROF,NFLEVG,YYTLSCAW%M_WDLO+1)
    ZWDLO(JROF,2)=PLSCAW(JROF,NFLEVG,YYTLSCAW%M_WDLO+2)
    ZWDLO(JROF,3)=PLSCAW(JROF,NFLEVG,YYTLSCAW%M_WDLO+3)
    ZWDLAT(JROF)=PLSCAW(JROF,NFLEVG,YYTLSCAW%M_WDLAT)
    ZWDVER(JROF)=PLSCAW(JROF,NFLEVG,YYTLSCAW%M_WDVER)
    ZWDLOMAD(JROF,0)=PLSCAW(JROF,NFLEVG,YYTLSCAW%M_WDLOMAD)
    ZWDLOMAD(JROF,1)=PLSCAW(JROF,NFLEVG,YYTLSCAW%M_WDLOMAD+1)
    ZWDLOMAD(JROF,2)=PLSCAW(JROF,NFLEVG,YYTLSCAW%M_WDLOMAD+2)
    ZWDLOMAD(JROF,3)=PLSCAW(JROF,NFLEVG,YYTLSCAW%M_WDLOMAD+3)
    ZWDLAMAD(JROF)=PLSCAW(JROF,NFLEVG,YYTLSCAW%M_WDLAMAD)
    ZWDVERMAD(JROF)=PLSCAW(JROF,NFLEVG,YYTLSCAW%M_WDVERMAD)
  ENDDO

  IF(.NOT.LQMHVD.AND..NOT.LQMVD) THEN
    IF (LCOMAD_SVD) THEN
      CALL LAIDDI(KASLB1,NPROMA,KST,KPROF,1,NFLSA,NFLEN,0, &
       & ZWCLAMAD,ZWDLOMAD,ZWCLOMAD,KLH0(1:NPROMA,NFLEVG,0:3), &
       & PB1(1,MSLB1GWS9),PGWSF)
    ELSE
      CALL LAIDDI(KASLB1,NPROMA,KST,KPROF,1,NFLSA,NFLEN,0, &
       & ZWCLA,ZWDLO,ZWCLO,KLH0(1:NPROMA,NFLEVG,0:3), &
       & PB1(1,MSLB1GWS9),PGWSF)
    ENDIF
  ELSE
    IF (LCOMAD_SVD) THEN
      CALL LAIDDI(KASLB1,NPROMA,KST,KPROF,1,NFLSA,NFLEN,1, &
       & ZWCLAMAD,ZWDLOMAD,ZWCLOMAD,KLH0(1:NPROMA,NFLEVG,0:3), &
       & PB1(1,MSLB1GWS9),PGWSF)
    ELSE
      CALL LAIDDI(KASLB1,NPROMA,KST,KPROF,1,NFLSA,NFLEN,1, &
       & ZWCLA,ZWDLO,ZWCLO,KLH0(1:NPROMA,NFLEVG,0:3), &
       & PB1(1,MSLB1GWS9),PGWSF)
    ENDIF
  ENDIF

  IF (NSVDLAG == 2) THEN
    CALL LAITRE_GMV(KASLB1,NPROMA,KST,KPROF,1,NFLSA,NFLEN,IWNT, &
     & LCOMAD_SVD,LLNOSLHD,LLMOM,LQMVD,LQMHVD,KL0(1:NPROMA,NFLEVG,0:3), &
     & PLSCAW(1:NPROMA,NFLEVG,1:YYTLSCAW%NDIM),PRSCAW(1:NPROMA,NFLEVG,1:YYTRSCAW%NDIM), &
     & PB1(1,MSLB1DBBC9),PDBBCF)
    CALL LAITRE_GMV(KASLB1,NPROMA,KST,KPROF,1,NFLSA,NFLEN,IWNT, &
     & LCOMAD_SVD,LLNOSLHD,LLMOM,LQMVD,LQMHVD,KL0(1:NPROMA,NFLEVG,0:3), &
     & PLSCAW(1:NPROMA,NFLEVG,1:YYTLSCAW%NDIM),PRSCAW(1:NPROMA,NFLEVG,1:YYTRSCAW%NDIM), &
     & PB1(1,MSLB1DPHI9),PDPHIF)
  ELSEIF (NSVDLAG >= 3) THEN
    IF (LCOMAD_SVD) THEN
      CALL LAITLI(KASLB1,NPROMA,KST,KPROF,1,NFLSA,NFLEN,&
       & ZWDLAMAD,ZWDLOMAD(1,1),KL0(1:NPROMA,NFLEVG,1:2),ZWDVERMAD,&
       & PB1(1,MSLB1DBBC9),PDBBCF)  
      CALL LAITLI(KASLB1,NPROMA,KST,KPROF,1,NFLSA,NFLEN,&
       & ZWDLAMAD,ZWDLOMAD(1,1),KL0(1:NPROMA,NFLEVG,1:2),ZWDVERMAD,&
       & PB1(1,MSLB1DPHI9),PDPHIF)  
    ELSE
      CALL LAITLI(KASLB1,NPROMA,KST,KPROF,1,NFLSA,NFLEN,&
       & ZWDLAT,ZWDLO(1,1),KL0(1:NPROMA,NFLEVG,1:2),ZWDVER,&
       & PB1(1,MSLB1DBBC9),PDBBCF)  
      CALL LAITLI(KASLB1,NPROMA,KST,KPROF,1,NFLSA,NFLEN,&
       & ZWDLAT,ZWDLO(1,1),KL0(1:NPROMA,NFLEVG,1:2),ZWDVER,&
       & PB1(1,MSLB1DPHI9),PDPHIF) 
    ENDIF
  ENDIF

ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('LARCINB',1,ZHOOK_HANDLE)
END SUBROUTINE LARCINB
