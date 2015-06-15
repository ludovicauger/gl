SUBROUTINE LAPINEB(YDGMV, &
 ! --- INPUT ------------------------------------------------------------------
 & KFLDSLB2,KST,KPROF,YDSL,KSTGLO,LDSLPHY,&
 & YDGSGEOM,YDCSGEOM,YDOROG,&
 & KL0,KLH0,PLSCAW,PRSCAW,KL0H,PLSCAWH,PRSCAWH,&
 & PUF,PVF,&
 & PB1,PQ,&
 ! --- INPUT/OUTPUT -----------------------------------------------------------
 & PSCO,PCCO,&
 & PB2,PGMVT1,PGMVT1S,PGFLT1,PGFLPC,PGMVTNDSL,PGFLTNDSL,PGMVTNDSI,&
 ! --- OUTPUT -----------------------------------------------------------------
 & PUP9,PVP9,PTP9,PGFLP9)

!**** *LAPINEB* - semi-LAgrangian scheme(Interpolation):
!                Interface subroutine for interpolations and lagrangian
!                trends. (Programme INterface d'Ensemble).

!     Purpose.
!     --------
!       Grid point calculations in dynamics.

!       Does the interpolations at the origin point O of the SL-trajectory.
!       Then adds the interpolated quantities of the RHS of equations to
!       yield a provisional value for X(t+dt) for each prognostic variable X.

!       Abbreviation "vwv" stands for "vertical wind variable".

!**   Interface.
!     ----------
!        *CALL* *LAPINEB(.....)

!        Explicit arguments :
!        --------------------
!        INPUT:
!          KFLDSLB2    - second dimension of PB2 (must be >= NFLDSLB2)
!          KST         - first element where computations are performed.
!          KPROF       - depth of work.
!          YDSL        - SL_STRUCT definition
!          KSTGLO      - global offset into nproma buffer.
!          LDSLPHY     - split physics in semi lagrangian mode.
!          YDGSGEOM    - grid point geometry.
!          YDCSGEOM    - computational sphere geometry.
!          YDOROG      - orography arrays.
!          KL0         - index of the four western points
!                        of the 16 points interpolation grid.
!          KLH0        - second value of index of the four western points
!                        of the 16 points interpolation grid if needed.
!          PLSCAW      - linear weights (distances) for interpolations.
!          PRSCAW      - non-linear weights for interpolations.
!          KL0H        - half-level KL0
!          PLSCAWH     - linear weights (distances) for interpolations at half levels.
!          PRSCAWH     - non-linear weights for interpolations at half levels.
!          PUF,PVF     - U-comp and V-comp of "(a/rs)*wind" at the medium point necessary
!                        to find the positions of the medium and origin points,
!                        in a local repere linked to computational sphere.
!                        Used in this routine for l2tlff=T.
!          PB1         - "SLBUF1" buffer for interpolations.
!          PQ          - moisture at "t".

!        INPUT/OUTPUT:
!          PSCO        - information about geographic position of interpol. point.
!          PCCO        - information about comput. space position of interpol. point.
!          PB2         - "SLBUF2" buffer.
!          PGMVT1      - t+dt GMV (upper air) variables.
!          PGMVT1S     - t+dt GMVS (surface) variables.
!          PGFLT1      - t+dt unified_treatment grid-point fields.
!          PGFLPC      - to store PC scheme quantities for GFL.
!          PGMVTNDSL   - cf. GMVTNDSL_DDH in YOMGPDDH
!          PGFLTNDSL   - cf. GFLTNDSL_DDH in YOMGPDDH
!          PGMVTNDSI   - cf. GMVTNDSI_DDH in YOMGPDDH

!        OUTPUT:
!          PUP9        - Interpolated quantity at O in U-wind eqn
!                        for split physics (if LDSLPHY=.T. only).
!          PVP9        - Interpolated quantity at O in V-wind eqn
!                        for split physics (if LDSLPHY=.T. only).
!          PTP9        - Interpolated quantity at O in T eqn
!                        for split physics (if LDSLPHY=.T. only).
!          PGFLP9      - Interpolated quantity at O in unified_treatment
!                        grid-point fields
!                        for split physics (if LDSLPHY=.T. only).

!        Implicit arguments :
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!      Called by CALL_SL.

!     Reference.
!     ----------
!        ARPEGE documentation about semi-Lagrangian scheme.

!     Author.
!     -------
!      K. YESSAD after the subroutine CPLGDY2 written by
!      Maurice IMBARD   METEO FRANCE/EERM/CRMD
!      Original : JUNE 1991.

! Modifications
! -------------
!   Modified 02-03-08 by K. YESSAD:
!    - Relaxation of thin layer hypothesis for l2tlff=true.
!   J.Vivoda 03-2002 PC schemes for NH dynamics (LPC_XXXX keys)
!   Modified 08-2002 C. Smith : use "w" as prognostic variable in the
!    semi-lag advection of vertical divergence in the NH model.
!   Modified 02-09-30 by P. Smolikova : variable d4 in NH
!   Modified 2003-03-16 M.Hamrud/M.Hortal - Revised data flow (GFL)
!   Modified 03-2003 by J. Vivoda : bugfix for option LGWADV=T.
!   Modified 08-2003 by F. Vana : option LSLHD.
!   Modified 08-2003 by P. Smolikova : option LRDBBC.
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   M.Hortal 01-Dec-2003 Extra-fields coming from the dynamics
!   D.Salmond 22-Dec-2003 Karim's Larcin cleaning
!   09-Jun-2004 J. Masek   NH cleaning (LPC_NOTR, LVSLWBC)
!   01-Jul-2004 K. Yessad  Make clearer the tests for PC scheme.
!   04-Nov-2004 F. Vana   : No more interpolation for SLHD coeff. + splines
!   20-Feb-2005 J. Vivoda : 3TL Eul PC scheme, GWADV scheme for PC_FULL 
!   11-Feb-2005 F. Vana : Clening
!   07-Sep-2005 K. Yessad : directly calls LARCINHB.
!   14-Oct-2005 Y. Bouteloup : Computation of CVGQ for French physics 
!   K. Yessad 07-02-2007: Splitting alti/surf for (gw) in NH+LGWADV.
!   K. Yessad 07-02-2007: Call GPUVS everywhere to compute (U,V)_surf.
!   K. Yessad 07-02-2007: Cleaning (indentations).
!   K. Yessad 07-03-2007: Remove useless (gw)_surf interpolations in NH+LGWADV.
!   28-Aug-2007 F. Vana : Removing splines
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   30-Jun-2008 J. Masek   Dataflow for new SLHD interpolators
!   K. Yessad Nov 2008: rationalisation of dummy argument interfaces
!   K. Yessad Nov 2009: use ZGMV9 and ZGMV9_SI.
!   K. Yessad (Nov 2009): prune lpc_old.
!   K. Yessad (Jan 2011): introduce INTDYN_MOD structures.
!   G. Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!   G. Mozdzynski (Feb 2011): OOPS cleaning, use of derived types TGSGEOM, TCSGEOM and TOROG
!   K. Yessad (Dec 2011): Use GPHPRE.
!   M. Diamantakis (Jun 2012): extra argument for quasi-monotone mass fixer
!   G. Mozdzynski (May 2012): further cleaning
!   P. Marguinaud (Jan 2013): Move initialisation of MGPGMV* in lapineb_setup.F90
!   M. Diamantakis (Feb 2013): Remove PCUB due to simplification of mass fixers
!   T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!   K. Yessad (July 2014): Rename some variables.
!   O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
! End Modifications
!     ------------------------------------------------------------------

USE YOMGMV   , ONLY : TGMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOEPHY   , ONLY : YREPHY
USE YOMSTA   , ONLY : YRSTA
USE YOMCST   , ONLY : RPI, ROMEGA, RA, RD
USE YOMCT0   , ONLY : LNHDYN, LRPLANE
USE YOMCVER  , ONLY : LVERTFE, LVFE_GW, LVFE_INTB
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMF  , ONLY : YRDIMF
USE YOMDYNA  , ONLY : LGWADV, NGWADVSI, LRDBBC, NVDVAR, LNH_PDVD, &
 & LVERCOR, LRWSDLR, LRWSDLR2, LRWSDLW, ND4SYS, LSLDIA, LPC_CHEAP, LSLINL, LSLINLC1, LSLINLC2
USE YOMDYN   , ONLY : YRDYN
USE YOMGEM   , ONLY : YRGEM
USE YOMCSGEOM, ONLY : TCSGEOM
USE YOMGSGEOM, ONLY : TGSGEOM
USE YOMOROG  , ONLY : TOROG
USE YOMVERT  , ONLY : YRVAB, YRVETA, YRVFE
USE YEMGEO   , ONLY : YREGEO
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMPHY   , ONLY : YRPHY
USE YOMRIP   , ONLY : YRRIP
USE YOM_YGFL , ONLY : YGFL
USE YOMGPPCB , ONLY : GPPCBUF
USE PTRGPPC  , ONLY : YRPTRGPPC
USE PTRSLB1  , ONLY : YRPTRSLB1
USE PTRSLB2  , ONLY : YRPTRSLB2
USE PAR_RDLR , ONLY : JP_RSAF, JP_ASRF, JP_RSAH, JP_ASRH, JP_DIMR1
USE YOMMDDH  , ONLY : YRMDDH
USE EINT_MOD , ONLY : SL_STRUCT
USE INTDYN_MOD,ONLY : YYTVC1
USE INTDYNSL_MOD,ONLY : YYTCCO, YYTSCO, YYTRSCAWH, YYTRSCAW, YYTLSCAWH, YYTLSCAW

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TGMV) , INTENT(INOUT) :: YDGMV
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDSLB2
INTEGER(KIND=JPIM),INTENT(IN)    :: KST
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF
TYPE(SL_STRUCT),   INTENT(IN)    :: YDSL
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO
LOGICAL           ,INTENT(IN)    :: LDSLPHY
TYPE(TGSGEOM)     ,INTENT(IN)    :: YDGSGEOM
TYPE(TCSGEOM)     ,INTENT(IN)    :: YDCSGEOM
TYPE(TOROG)       ,INTENT(INOUT) :: YDOROG
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(YRDIM%NPROMA,YRDIMV%NFLEVG,0:3)
INTEGER(KIND=JPIM),INTENT(IN)    :: KLH0(YRDIM%NPROMA,YRDIMV%NFLEVG,0:3)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSCAW(YRDIM%NPROMA,YRDIMV%NFLEVG,YYTLSCAW%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRSCAW(YRDIM%NPROMA,YRDIMV%NFLEVG,YYTRSCAW%NDIM)
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0H(YRDIM%NPROMA,0:YRDIMV%NFLEVG-1,0:3)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSCAWH(YRDIM%NPROMA,0:YRDIMV%NFLEVG-1,YYTLSCAWH%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRSCAWH(YRDIM%NPROMA,0:YRDIMV%NFLEVG-1,YYTRSCAWH%NDIM)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUF(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVF(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB1(YDSL%NASLB1,YRPTRSLB1%NFLDSLB1)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQ(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSCO(YRDIM%NPROMA,YRDIMV%NFLEVG,YYTSCO%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCCO(YRDIM%NPROMA,YRDIMV%NFLEVG,YYTCCO%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB2(YRDIM%NPROMA,KFLDSLB2)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVT1(YRDIM%NPROMA,YRDIMV%NFLEVG,YDGMV%YT1%NDIM)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVT1S(YRDIM%NPROMA,YDGMV%YT1%NDIMS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLT1(YRDIM%NPROMA,YRDIMV%NFLEVG,YGFL%NDIM1)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLPC(YRDIM%NPROMA,YRDIMV%NFLEVG,YGFL%NDIMPC)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVTNDSL(YRDIM%NPROMA,YRDIMV%NFLEVG,YRDIMF%NFTHER+2)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLTNDSL(YRDIM%NPROMA,YRDIMV%NFLEVG,YGFL%NUMFLDS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVTNDSI(YRDIM%NPROMA,YRDIMV%NFLEVG,YRMDDH%NDIMSIGMV)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUP9(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVP9(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTP9(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFLP9(YRDIM%NPROMA,YRDIMV%NFLEVG,YGFL%NUMFLDS)
!     ------------------------------------------------------------------
INTEGER(KIND=JPIM) :: IHVIO
INTEGER(KIND=JPIM) :: JLEV
INTEGER(KIND=JPIM) :: JROF
INTEGER(KIND=JPIM) :: JGFL
INTEGER(KIND=JPIM) :: IVDVAR
INTEGER(KIND=JPIM) :: IDIMGFL

LOGICAL :: LL2TLFFO
LOGICAL :: LLCOMPUTE_OMVAK_O,LLDL
LOGICAL :: LLNEED_RS1 ! T: rs(t+dt) is needed.
LOGICAL :: LLNEED_R1  ! T: r(t+dt) is needed.
LOGICAL :: LLNEED_NHX
LOGICAL :: LLDER
LOGICAL :: LLSLINLC2

! * interpolated quantities arrays.
REAL(KIND=JPRB) :: ZUT1(YRDIM%NPROMA,YRDIMV%NFLEVG),ZVT1(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZUZ9(YRDIM%NPROMA,YRDIMV%NFLEVG),ZVZ9(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSPT1(YRDIM%NPROMA,YRDIMV%NFLEVG),ZSPTO(YRDIM%NPROMA,YRDIMV%NFLEVG+1)
REAL(KIND=JPRB) :: ZRSA9(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZDP9(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZGFL9(YRDIM%NPROMA,YRDIMV%NFLEVG,YGFL%NUMFLDS)
REAL(KIND=JPRB) :: ZC9(YRDIM%NPROMA,YRDIMV%NFLEVG),ZC9_SI(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZIN2(YRDIM%NPROMA,0:YRDIMV%NFLEVG+1)
! * interpolated quantities arrays for NH:
REAL(KIND=JPRB),ALLOCATABLE :: ZGMV9(:,:,:),ZGMV9_SI(:,:,:)
! * interpolated quantities for physics tendencies:
REAL(KIND=JPRB) ,ALLOCATABLE :: ZUP9(:,:), ZVP9(:,:)

! * t+dt quantities used only if lvercor=.true.:
REAL(KIND=JPRB),ALLOCATABLE :: ZPREHYD1H(:,:)    ! "prehyd" on interlayers.
REAL(KIND=JPRB),ALLOCATABLE :: ZPREHYD1F(:,:)    ! "prehyd" on layers.
REAL(KIND=JPRB),ALLOCATABLE :: ZVCRS1(:,:,:)     ! "a/rs", "rs/a".
REAL(KIND=JPRB),ALLOCATABLE :: ZRDLR1(:,:,:)     ! "a/r", "r/a". 
! * rssavnabla(orog) used only for NH model with lgwadv=true or lrdbbc=true:
REAL(KIND=JPRB),ALLOCATABLE :: ZOROGL_SR(:)
REAL(KIND=JPRB),ALLOCATABLE :: ZOROGM_SR(:)
! * surface wind when lgwadv=true or lrdbbc=true (NH):
REAL(KIND=JPRB),ALLOCATABLE :: ZUST1(:)
REAL(KIND=JPRB),ALLOCATABLE :: ZVST1(:)
! * used only for NH model with lgwadv=true:
REAL(KIND=JPRB),ALLOCATABLE :: ZVWVT1(:,:),ZVWVT1S(:)
REAL(KIND=JPRB),ALLOCATABLE :: ZSVDT1(:,:)
! * interpolated quantities arrays for diagnostic BBC in NH:
REAL(KIND=JPRB)  :: ZDBBC9(YRDIM%NPROMA)
REAL(KIND=JPRB)  :: ZDPHI9(YRDIM%NPROMA)
REAL(KIND=JPRB)  :: ZGWS9(YRDIM%NPROMA)
! * other quantities (declared in alphabetical order).
REAL(KIND=JPRB) :: ZGMDTX(YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZGMDTY(YRDIM%NPROMA)
REAL(KIND=JPRB),ALLOCATABLE :: ZGPPC(:,:)
REAL(KIND=JPRB) :: ZINEZV(YRDIM%NPROMA)
REAL(KIND=JPRB),ALLOCATABLE :: ZP2(:,:),ZQ2(:,:)
REAL(KIND=JPRB) :: ZVWEI(YRDIM%NPROMA,YRDIMV%NFLEVG) ! weight for vertical integrations.

REAL(KIND=JPRB) :: ZCOPHI
REAL(KIND=JPRB) :: ZDEPI
REAL(KIND=JPRB) :: ZDGUN
REAL(KIND=JPRB) :: ZDGUX
REAL(KIND=JPRB) :: ZDLUN
REAL(KIND=JPRB) :: ZDLUX
REAL(KIND=JPRB) :: ZDSTRET
REAL(KIND=JPRB) :: ZPHI
REAL(KIND=JPRB) :: ZPP
REAL(KIND=JPRB) :: ZPP1
REAL(KIND=JPRB) :: ZPP9
REAL(KIND=JPRB) :: ZQQ
REAL(KIND=JPRB) :: ZQQ1
REAL(KIND=JPRB) :: ZQQ9
REAL(KIND=JPRB) :: ZSINX
REAL(KIND=JPRB) :: ZTXO
REAL(KIND=JPRB) :: ZTYO
REAL(KIND=JPRB) :: ZCMSLP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "elarche.intfb.h"
#include "gnhdlra.intfb.h"
#include "gnhgw2svd.intfb.h"
#include "gphpre.intfb.h"
#include "gpuvs.intfb.h"
#include "gpvcrs.intfb.h"
#include "lacone.intfb.h"
#include "larche.intfb.h"
#include "larcinb.intfb.h"
#include "larcinhb.intfb.h"
#include "sc2rdg.intfb.h"
#include "sc2wrg.intfb.h"
#include "verint.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAPINEB',0,ZHOOK_HANDLE)
ASSOCIATE(NDIM1=>YGFL%NDIM1, NDIMPC=>YGFL%NDIMPC, NUMFLDS=>YGFL%NUMFLDS, &
 & YCOMP=>YGFL%YCOMP, YCVGQ=>YGFL%YCVGQ, YQ=>YGFL%YQ, &
 & NPROMA=>YRDIM%NPROMA, NPROMDLR=>YRDIM%NPROMDLR, NPROMVC=>YRDIM%NPROMVC, &
 & NFTHER=>YRDIMF%NFTHER, &
 & NFLEN=>YRDIMV%NFLEN, NFLEVG=>YRDIMV%NFLEVG, NFLSA=>YRDIMV%NFLSA, &
 & L2TLFF=>YRDYN%L2TLFF, LADVF=>YRDYN%LADVF, LADVFW=>YRDYN%LADVFW, &
 & NCURRENT_ITER=>YRDYN%NCURRENT_ITER, NSITER=>YRDYN%NSITER, NVLAG=>YRDYN%NVLAG, &
 & RCMSLP0=>YRDYN%RCMSLP0, RW2TLFF=>YRDYN%RW2TLFF, &
 & EDELX=>YREGEO%EDELX, EDELY=>YREGEO%EDELY, &
 & LAGPHY=>YREPHY%LAGPHY, LEPHYS=>YREPHY%LEPHYS, &
 & NSTTYP=>YRGEM%NSTTYP, RC2M1=>YRGEM%RC2M1, RC2P1=>YRGEM%RC2P1, &
 & RLOCEN=>YRGEM%RLOCEN, RMUCEN=>YRGEM%RMUCEN, RSTRET=>YRGEM%RSTRET, &
 & MGPGMV_NHX=>YDGMV%MGPGMV_NHX, MGPGMV_SPD=>YDGMV%MGPGMV_SPD, &
 & MGPGMV_SVD=>YDGMV%MGPGMV_SVD, MGPGMV_T=>YDGMV%MGPGMV_T, &
 & MGPGMV_U=>YDGMV%MGPGMV_U, MGPGMV_V=>YDGMV%MGPGMV_V, NGPGMV=>YDGMV%NGPGMV, &
 & YT1=>YDGMV%YT1, &
 & NDIMSIGMV=>YRMDDH%NDIMSIGMV, &
 & MGPPCF_BBC=>YRPTRGPPC%MGPPCF_BBC, MGPPCF_CP=>YRPTRGPPC%MGPPCF_CP, &
 & MGPPCF_CPSI=>YRPTRGPPC%MGPPCF_CPSI, MGPPCF_GFLP=>YRPTRGPPC%MGPPCF_GFLP, &
 & MGPPCF_NHX=>YRPTRGPPC%MGPPCF_NHX, MGPPCF_SP=>YRPTRGPPC%MGPPCF_SP, &
 & MGPPCF_SPD=>YRPTRGPPC%MGPPCF_SPD, MGPPCF_SVD=>YRPTRGPPC%MGPPCF_SVD, &
 & MGPPCF_T=>YRPTRGPPC%MGPPCF_T, MGPPCF_TP=>YRPTRGPPC%MGPPCF_TP, &
 & MGPPCF_U=>YRPTRGPPC%MGPPCF_U, MGPPCF_UP=>YRPTRGPPC%MGPPCF_UP, &
 & MGPPCF_V=>YRPTRGPPC%MGPPCF_V, MGPPCF_VP=>YRPTRGPPC%MGPPCF_VP, &
 & NFGPPC=>YRPTRGPPC%NFGPPC, &
 & NFLDSLB1=>YRPTRSLB1%NFLDSLB1, &
 & MSLB2DBBC1=>YRPTRSLB2%MSLB2DBBC1, MSLB2DPHI1=>YRPTRSLB2%MSLB2DPHI1, &
 & MSLB2GDW=>YRPTRSLB2%MSLB2GDW, MSLB2GWF=>YRPTRSLB2%MSLB2GWF, &
 & MSLB2GWS=>YRPTRSLB2%MSLB2GWS, MSLB2PDSI=>YRPTRSLB2%MSLB2PDSI, &
 & MSLB2SPSI=>YRPTRSLB2%MSLB2SPSI, MSLB2TSI=>YRPTRSLB2%MSLB2TSI, &
 & MSLB2USI=>YRPTRSLB2%MSLB2USI, MSLB2VCVWEI=>YRPTRSLB2%MSLB2VCVWEI, &
 & MSLB2VDSI=>YRPTRSLB2%MSLB2VDSI, MSLB2VSI=>YRPTRSLB2%MSLB2VSI, &
 & RTDT=>YRRIP%RTDT, &
 & RTSUR=>YRSTA%RTSUR, LMPHYS=>YRPHY%LMPHYS)

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY ALLOCATIONS AND INITIALISATIONS:
!              -------------------------------------------

LLNEED_RS1=LVERCOR.AND.(LADVF.OR.LADVFW)

! ky: if LGWADV.AND.ND4SYS==2.AND.NCURRENT_ITER==NSITER, PGMVT1(.,YT1%MNHX)
!     is updated in CPGLAG with a diagnosed value of NHX, so no need to do here
LLNEED_NHX=(NVDVAR == 4 .AND. ((&
 & .NOT.LGWADV).OR.(LGWADV.AND.ND4SYS==2.AND.NCURRENT_ITER<NSITER)))

! The exact conditions when we actually need to compute r(t+dt) when LRWSDLR=T
! are too tricky to list: we decide to compute it always if LRWSDLR=T.
! We need it at least when: 
!  (LRWSDLW.AND.LRWSDLR).AND.(LADVF.OR.LADVFW)=T
!  LRWSDLR.AND.LGWADV=T (for the surface condition)
LLNEED_R1=LRWSDLR

ZDEPI=2.0_JPRB*RPI

ZDSTRET=2.0_JPRB*RSTRET

ALLOCATE (ZGMV9(NPROMA,NFLEVG,NGPGMV))
ZGMV9(:,:,:)=0.0_JPRB

! Following arrays must be allocated because they are passed to subroutine(s)
ALLOCATE (ZGMV9_SI(NPROMA,NFLEVG,NGPGMV))
ALLOCATE (ZUP9(NPROMA,NFLEVG))
ALLOCATE (ZVP9(NPROMA,NFLEVG))

IF(LSLINL) THEN
  ZGMV9_SI(:,:,:)=0.0_JPRB
ENDIF

IF( LDSLPHY ) THEN
  ZUP9(:,:)=0.0_JPRB
  ZVP9(:,:)=0.0_JPRB
ENDIF

IF (LLNEED_RS1) THEN
  ALLOCATE (ZPREHYD1H(NPROMVC,0:NFLEVG))
  ALLOCATE (ZPREHYD1F(NPROMVC,NFLEVG))
  ALLOCATE (ZVCRS1(NPROMVC,0:NFLEVG,YYTVC1%NDIM))
ENDIF

IF (LLNEED_R1) ALLOCATE (ZRDLR1(NPROMDLR,0:NFLEVG,JP_DIMR1))

IF (LPC_CHEAP) THEN
  IF (.NOT.ALLOCATED(ZGPPC)) ALLOCATE(ZGPPC(NPROMA,NFGPPC))
  ZGPPC(:,:)=0.0_JPRB
ENDIF

IHVIO=0
DO JGFL=1,NUMFLDS
  IF(YCOMP(JGFL)%CSLINT == 'LAIHVT      ' .OR. &
     & YCOMP(JGFL)%CSLINT == 'LAIHVTQM    ' .OR. &
     & YCOMP(JGFL)%CSLINT == 'LAIHVTQMH   ' ) THEN  
    IHVIO=1
  ENDIF
ENDDO

LL2TLFFO=L2TLFF.AND.(LMPHYS.OR.LEPHYS).AND.(.NOT.LAGPHY)

IF(LRPLANE) THEN
  ZDLUN=REAL(YDSL%NDLUNG,JPRB)
  ZDLUX=REAL(YDSL%NDLUXG,JPRB)
  ZDGUN=REAL(YDSL%NDGUNG,JPRB)
  ZDGUX=REAL(YDSL%NDGUXG,JPRB)
  DO JROF = KST, KPROF
    ZGMDTX (JROF)=0.5_JPRB*YDGSGEOM%GM(JROF)*RTDT/EDELX
    ZGMDTY (JROF)=0.5_JPRB*YDGSGEOM%GM(JROF)*RTDT/EDELY
    ZINEZV(JROF)=MAX(0.0_JPRB,SIGN(1.0_JPRB,(YDCSGEOM%RINDX(JROF)-ZDLUN)*(&
     & ZDLUX-YDCSGEOM%RINDX(JROF))))*&
     & MAX(0.0_JPRB,SIGN(1.0_JPRB,(YDCSGEOM%RINDY(JROF)-ZDGUN)*(ZDGUX-YDCSGEOM%RINDY(JROF))))
  ENDDO
  ! * Retrieve the origin point coordinates from LAPINEA
  !   for "2 Omega vectorial a k" recalculation.
  PCCO(KST:KPROF,1:NFLEVG,YYTCCO%M_RLON)=PSCO(KST:KPROF,1:NFLEVG,YYTSCO%M_SINLA)
  PCCO(KST:KPROF,1:NFLEVG,YYTCCO%M_RLAT)=PSCO(KST:KPROF,1:NFLEVG,YYTSCO%M_COPHI)
ENDIF

IF (LVERCOR) THEN
  ! * [vertical weight]_l =
  !   {[delta B]_l (rs**2/a**2)_l} / {sum_k=1_to_k=L [delta B]_k (rs**2/a**2)_k}
  DO JLEV=1,NFLEVG
    ZVWEI(KST:KPROF,JLEV)=PB2(KST:KPROF,MSLB2VCVWEI-1+JLEV)
  ENDDO
ELSE
  ! * [vertical weight]_l = [delta B]_l
  DO JLEV=1,NFLEVG
    ZVWEI(KST:KPROF,JLEV)=YRVAB%VDELB(JLEV)
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*       2.    INTERPOLATIONS AT THE ORIGIN POINT AND UPDATE EQNS RHS
!              ------------------------------------------------------

!        2.1   INTERPOLATIONS AND/OR GET/SAVE INTERPOLATED VALUES.

!        2.1.1 INTERPOLATIONS.

IF ( .NOT. (LPC_CHEAP.AND.(NCURRENT_ITER > 0)) ) THEN

  ! * Full level quantities:

  CALL LARCINB(YDGMV,&
   ! --- INPUT ---------------------------------------------------------
   & KST,KPROF,YDSL%NASLB1,IHVIO,LDSLPHY,LL2TLFFO,&
   & KL0,KLH0,PLSCAW,PRSCAW,PB1,&
   ! --- INOUT ---------------------------------------------------------
   & PGMVTNDSL,PGFLTNDSL,PGMVTNDSI,&
   ! --- OUTPUT --------------------------------------------------------
   & ZGMV9,ZGMV9_SI,ZDP9,ZGFL9,ZC9,ZC9_SI,&
   & ZRSA9,ZUZ9,ZVZ9,ZUP9,ZVP9,PTP9,PGFLP9,ZDBBC9,ZDPHI9,ZGWS9)

  ! * Half level quantities:
  IF (LNHDYN.AND.LNH_PDVD.AND.LGWADV.AND.(.NOT.LVFE_GW)) THEN
    ! * Remarks:
    !   - LARCINHB is called only:
    !     - in a finite difference vertical discretisation;
    !     - in a VFE discretisation if (gw) is at half levels and if the
    !       Laplacian term is discretised with FD.
    !     For the other cases of VFE, (gw) is at full levels so the ad-hoc
    !      interpolation should be done under LARCINB.
    CALL LARCINHB(KST,KPROF,YDSL%NASLB1,KL0H,PLSCAWH,PRSCAWH,PB1,ZGMV9(1,1,MGPGMV_SVD))
  ENDIF

ENDIF

!        2.1.2 SAVE INTERPOLATED VALUES IN GPPCBUF AND ZGPPC.

IF ( LPC_CHEAP.AND.(NCURRENT_ITER == 0) ) THEN

  ! U,V:
  ! - includes rotation matrix.
  ! - if LADVF=T, does not yet include [2 Omega wedge vec(r)] at O
  !   (additional incrementation to be done in part 2.3.2).
  DO JLEV=1,NFLEVG 
    DO JROF=KST,KPROF 
      ZPP=PCCO(JROF,JLEV,YYTCCO%M_RQX)*YDGSGEOM%GNORDM(JROF)-PCCO(JROF,JLEV,YYTCCO%M_RQY)*YDGSGEOM%GNORDL(JROF)
      ZQQ=PCCO(JROF,JLEV,YYTCCO%M_RQY)*YDGSGEOM%GNORDM(JROF)+PCCO(JROF,JLEV,YYTCCO%M_RQX)*YDGSGEOM%GNORDL(JROF)
      ZGPPC(JROF,MGPPCF_U+JLEV-1)= &
       & ZPP*ZGMV9(JROF,JLEV,MGPGMV_U)+ZQQ*ZGMV9(JROF,JLEV,MGPGMV_V)
      ZGPPC(JROF,MGPPCF_V+JLEV-1)= &
       & -ZQQ*ZGMV9(JROF,JLEV,MGPGMV_U)+ZPP*ZGMV9(JROF,JLEV,MGPGMV_V)
      IF( LDSLPHY ) THEN
        ZGPPC(JROF,MGPPCF_UP+JLEV-1)=ZPP*ZUP9(JROF,JLEV)+ZQQ*ZVP9(JROF,JLEV)
        ZGPPC(JROF,MGPPCF_VP+JLEV-1)=-ZQQ*ZUP9(JROF,JLEV)+ZPP*ZVP9(JROF,JLEV)
      ENDIF
    ENDDO
  ENDDO

  ! T:
  ZGPPC(KST:KPROF,MGPPCF_T:MGPPCF_T+NFLEVG-1)=ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_T)
  IF( LDSLPHY ) THEN
    ZGPPC(KST:KPROF,MGPPCF_TP:MGPPCF_TP+NFLEVG-1)=PTP9(KST:KPROF,1:NFLEVG)
  ENDIF

  ! NH variables:
  IF( LNHDYN ) THEN
    ZGPPC(KST:KPROF,MGPPCF_SPD:MGPPCF_SPD+NFLEVG-1) &
     & =ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_SPD)
    ZGPPC(KST:KPROF,MGPPCF_SVD:MGPPCF_SVD+NFLEVG-1) &
     & =ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_SVD)
    IF (LLNEED_NHX)THEN
      ZGPPC(KST:KPROF,MGPPCF_NHX:MGPPCF_NHX+NFLEVG-1) &
       & =ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_NHX)
    ENDIF
    IF( LRDBBC ) THEN
      ZGPPC(KST:KPROF,MGPPCF_BBC)=ZDBBC9(KST:KPROF)
      ZGPPC(KST:KPROF,MGPPCF_BBC+1)=ZDPHI9(KST:KPROF)
      ZGPPC(KST:KPROF,MGPPCF_BBC+2)=ZGWS9(KST:KPROF)
    ENDIF
  ENDIF

  ! Continuity equation:
  ZGPPC(KST:KPROF,MGPPCF_SP:MGPPCF_SP+NFLEVG-1)=ZDP9(KST:KPROF,1:NFLEVG)
  ZGPPC(KST:KPROF,MGPPCF_CP:MGPPCF_CP+NFLEVG-1)=ZC9(KST:KPROF,1:NFLEVG)
  IF (LSLINLC1) THEN
    ZGPPC(KST:KPROF,MGPPCF_CPSI:MGPPCF_CPSI+NFLEVG-1)=ZC9_SI(KST:KPROF,1:NFLEVG)
  ENDIF

  ! GFL:
  IF( LDSLPHY ) THEN
    ! ky: this one must be saved in GFL(PC), not in ZGPPC (change to do later).
    DO JGFL=1,NUMFLDS
      ZGPPC(KST:KPROF,MGPPCF_GFLP+(JGFL-1)*NFLEVG:MGPPCF_GFLP+JGFL*NFLEVG-1)=&
       & PGFLP9(KST:KPROF,1:NFLEVG,JGFL)
    ENDDO
  ENDIF
  DO JGFL=1,NUMFLDS
    IF ((YCOMP(JGFL)%LADV).AND.(YCOMP(JGFL)%LPC)) THEN
      DO JLEV=1,NFLEVG
        DO JROF=KST,KPROF
          PGFLPC(JROF,JLEV,YCOMP(JGFL)%MPPC)=ZGFL9(JROF,JLEV,JGFL)
        ENDDO
      ENDDO
    ENDIF
  ENDDO

  CALL SC2WRG(GPPCBUF,KSTGLO,KST,KPROF,ZGPPC(1:NPROMA,1:NFGPPC))

ENDIF

!        2.1.3 GET INTERPOLATED VALUES FROM GPPCBUF AND ZGPPC.

IF ( LPC_CHEAP.AND.(NCURRENT_ITER > 0) ) THEN

  ! fill interpolated quantities from buffer
  ! read gmv variables
  CALL SC2RDG(GPPCBUF,KSTGLO,KST,KPROF,ZGPPC(1:NPROMA,1:NFGPPC))

  ! U,V:
  ! - includes rotation matrix.
  ! - if LADVF=T, includes 2 Omega wedge vec(r) at O.
  ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_U)=ZGPPC(KST:KPROF,MGPPCF_U:MGPPCF_U+NFLEVG-1)
  ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_V)=ZGPPC(KST:KPROF,MGPPCF_V:MGPPCF_V+NFLEVG-1)
  IF( LDSLPHY ) THEN
    ZUP9(KST:KPROF,1:NFLEVG)=ZGPPC(KST:KPROF,MGPPCF_UP:MGPPCF_UP+NFLEVG-1)
    ZVP9(KST:KPROF,1:NFLEVG)=ZGPPC(KST:KPROF,MGPPCF_VP:MGPPCF_VP+NFLEVG-1)
  ENDIF

  ! T:
  ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_T)=ZGPPC(KST:KPROF,MGPPCF_T:MGPPCF_T+NFLEVG-1)
  IF( LDSLPHY ) THEN
    PTP9(KST:KPROF,1:NFLEVG)=ZGPPC(KST:KPROF,MGPPCF_TP:MGPPCF_TP+NFLEVG-1)
  ENDIF

  ! NH variables:
  IF( LNHDYN ) THEN
    ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_SPD)= &
     & ZGPPC(KST:KPROF,MGPPCF_SPD:MGPPCF_SPD+NFLEVG-1)
    ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_SVD)= &
     & ZGPPC(KST:KPROF,MGPPCF_SVD:MGPPCF_SVD+NFLEVG-1)
    IF (LLNEED_NHX)THEN
      ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_NHX)= &
       & ZGPPC(KST:KPROF,MGPPCF_NHX:MGPPCF_NHX+NFLEVG-1)
    ENDIF
    IF( LRDBBC ) THEN
      ZDBBC9(KST:KPROF)=ZGPPC(KST:KPROF,MGPPCF_BBC)
      ZDPHI9(KST:KPROF)=ZGPPC(KST:KPROF,MGPPCF_BBC+1)
      ZGWS9(KST:KPROF)=ZGPPC(KST:KPROF,MGPPCF_BBC+2)
    ENDIF
  ENDIF

  ! Continuity equation:
  ZDP9(KST:KPROF,1:NFLEVG)=ZGPPC(KST:KPROF,MGPPCF_SP:MGPPCF_SP+NFLEVG-1)
  ZC9(KST:KPROF,1:NFLEVG)=ZGPPC(KST:KPROF,MGPPCF_CP:MGPPCF_CP+NFLEVG-1)
  IF (LSLINLC1) THEN
    ZC9_SI(KST:KPROF,1:NFLEVG)=ZGPPC(KST:KPROF,MGPPCF_CPSI:MGPPCF_CPSI+NFLEVG-1)
  ENDIF

  ! GFL:
  IF( LDSLPHY ) THEN
    DO JGFL=1,NUMFLDS
      PGFLP9(KST:KPROF,1:NFLEVG,JGFL)=&
       & ZGPPC(KST:KPROF,MGPPCF_GFLP+(JGFL-1)*NFLEVG:MGPPCF_GFLP+JGFL*NFLEVG-1)
    ENDDO
  ENDIF
  DO JGFL=1,NUMFLDS
    IF ((YCOMP(JGFL)%LADV).AND.(YCOMP(JGFL)%LPC)) THEN
      DO JLEV=1,NFLEVG
        DO JROF=KST,KPROF
          ZGFL9(JROF,JLEV,JGFL)=PGFLPC(JROF,JLEV,YCOMP(JGFL)%MPPC)
        ENDDO
      ENDDO
    ENDIF
  ENDDO

ENDIF

!*       2.2   ADD QUANTITIES INTERPOLATED AT THE ORIGIN POINT
!              TO ARRAYS P(X)T1 FOR CONTINUITY EQUATION.

!        2.2.1 ADD INTERPOLATED TERMS.

IF (NVLAG == 2) THEN

  IF(LVERTFE) THEN
    CALL ABOR1(' LAPINEB 2.2.1: LVERTFE=.T. NOT CODED WITH NVLAG == 2')
  ELSE
    DO JLEV=1,NFLEVG
      PGMVT1S(KST:KPROF,YT1%MSP)=PGMVT1S(KST:KPROF,YT1%MSP)+ &
       & ZVWEI(KST:KPROF,JLEV)*(ZDP9(KST:KPROF,JLEV)+ZC9(KST:KPROF,JLEV))
    ENDDO
  ENDIF

ELSEIF (NVLAG == 3) THEN

  IF(LVERTFE) THEN
    DO JLEV=1,NFLEVG
      ZSPT1(KST:KPROF,JLEV)=ZVWEI(KST:KPROF,JLEV)*YRVETA%VFE_RDETAH(JLEV)&
       & *(ZDP9(KST:KPROF,JLEV)+ZC9(KST:KPROF,JLEV))  
    ENDDO
    IF( LVFE_INTB )THEN
      DO JROF=KST,KPROF
        ZIN2(JROF,0)=0.0_JPRB
        ZIN2(JROF,1:NFLEVG)=ZSPT1(JROF,1:NFLEVG)
        ZIN2(JROF,NFLEVG+1)=0.0_JPRB
      ENDDO
      CALL VERINT(NPROMA,KST,KPROF,NFLEVG+2,NFLEVG+1,YRVFE%RINTBF11,ZIN2,ZSPTO,0)
    ELSE
      CALL VERINT(NPROMA,KST,KPROF,NFLEVG,NFLEVG+1,YRVFE%RINTE,ZSPT1,ZSPTO,0)
    ENDIF
    PGMVT1S(KST:KPROF,YT1%MSP)=PGMVT1S(KST:KPROF,YT1%MSP) &
     & +ZSPTO(KST:KPROF,NFLEVG+1)
    IF (LSLINLC1.AND.(.NOT.LSLINLC2)) THEN
      ! caution: for LSLINLC1.AND.LSLINLC2, PGMVT1S should not be incremented
      !  with any linear term (in this case the linear term is added to PB2
      !  (see below) and PB2 is added to the RHS of continuity equation in
      !  GPENDTR).
      DO JLEV=1,NFLEVG
        PGMVT1S(KST:KPROF,YT1%MSP)=PGMVT1S(KST:KPROF,YT1%MSP) &
         & +ZVWEI(KST:KPROF,JLEV)*ZC9_SI(KST:KPROF,JLEV)
      ENDDO
    ENDIF
  ELSE
    DO JLEV=1,NFLEVG
      PGMVT1S(KST:KPROF,YT1%MSP)=PGMVT1S(KST:KPROF,YT1%MSP)+ &
      & ZVWEI(KST:KPROF,JLEV)*(ZDP9(KST:KPROF,JLEV)+ZC9(KST:KPROF,JLEV))  
    ENDDO
  ENDIF

  LLSLINLC2=LSLINLC2.AND.NGWADVSI==1.AND.(NCURRENT_ITER == 0)
  IF (LLSLINLC2.AND. .NOT.(LVERTFE.AND..NOT.LSLINLC1)) THEN
    ! Add the linear term, FD vertically integrated, to PB2.
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        PB2(JROF,MSLB2SPSI)=PB2(JROF,MSLB2SPSI) &
         & +ZVWEI(JROF,JLEV)*ZC9_SI(JROF,JLEV)
      ENDDO
    ENDDO
  ELSEIF (LLSLINLC2.AND.(LVERTFE.AND..NOT.LSLINLC1)) THEN
    ! Add the linear term, VFE vertically integrated, to PB2.
    DO JLEV=1,NFLEVG
      ZSPT1(KST:KPROF,JLEV)=ZVWEI(KST:KPROF,JLEV)*YRVETA%VFE_RDETAH(JLEV)&
       & *ZC9_SI(KST:KPROF,JLEV)
    ENDDO
    IF( LVFE_INTB )THEN
      DO JROF=KST,KPROF
        ZIN2(JROF,0)=0.0_JPRB
        ZIN2(JROF,1:NFLEVG)=ZSPT1(JROF,1:NFLEVG)
        ZIN2(JROF,NFLEVG+1)=0.0_JPRB
      ENDDO
      CALL VERINT(NPROMA,KST,KPROF,NFLEVG+2,NFLEVG+1,YRVFE%RINTBF11,ZIN2,ZSPTO,0)
    ELSE
      CALL VERINT(NPROMA,KST,KPROF,NFLEVG,NFLEVG+1,YRVFE%RINTE,ZSPT1,ZSPTO,0)
    ENDIF
    PB2(KST:KPROF,MSLB2SPSI)=PB2(KST:KPROF,MSLB2SPSI)+ZSPTO(KST:KPROF,NFLEVG+1)
  ENDIF

ENDIF

!        2.2.2 COMPUTE "rs/a" AT t+dt (LVERCOR).

IF (LLNEED_RS1) THEN
  ! * compute "prehyds"(t+dt):
  DO JROF=KST,KPROF
    ZPREHYD1H(JROF,NFLEVG)=EXP(PGMVT1S(JROF,YT1%MSP))
  ENDDO
  ! * compute "prehyd"(t+dt):
  CALL GPHPRE(NPROMVC,NFLEVG,KST,KPROF,YRVAB,ZPREHYD1H,PRESF=ZPREHYD1F)
  ! * compute "rs/a" quantities at t+dt:
  CALL GPVCRS(NPROMVC,KST,KPROF,NFLEVG,ZPREHYD1F,ZPREHYD1H,ZVCRS1)
ENDIF

!*       2.3   ADD QUANTITIES INTERPOLATED AT THE ORIGIN
!              POINTS TO ARRAYS P(X)T1 FOR EQUATIONS OTHER THAN
!              CONTINUITY EQUATION.

!        2.3.1a ADD GENERAL CONTRIBUTIONS IN P[X]T1.

! * Momentum equation.
IF( LPC_CHEAP.AND.(NCURRENT_ITER > 0) ) THEN
  ! Rotation (p,q) has already been taken into account in (ZU..9,ZV..9).
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      PGMVT1(JROF,JLEV,YT1%MU)=PGMVT1(JROF,JLEV,YT1%MU)+ZGMV9(JROF,JLEV,MGPGMV_U)
      PGMVT1(JROF,JLEV,YT1%MV)=PGMVT1(JROF,JLEV,YT1%MV)+ZGMV9(JROF,JLEV,MGPGMV_V)
    ENDDO
  ENDDO
  IF( LDSLPHY ) THEN
    PUP9(KST:KPROF,1:NFLEVG)=ZUP9(KST:KPROF,1:NFLEVG)
    PVP9(KST:KPROF,1:NFLEVG)=ZVP9(KST:KPROF,1:NFLEVG)
  ENDIF
ELSE
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      ZPP=PCCO(JROF,JLEV,YYTCCO%M_RQX)*YDGSGEOM%GNORDM(JROF)-PCCO(JROF,JLEV,YYTCCO%M_RQY)*YDGSGEOM%GNORDL(JROF)
      ZQQ=PCCO(JROF,JLEV,YYTCCO%M_RQY)*YDGSGEOM%GNORDM(JROF)+PCCO(JROF,JLEV,YYTCCO%M_RQX)*YDGSGEOM%GNORDL(JROF)
      PGMVT1(JROF,JLEV,YT1%MU)=PGMVT1(JROF,JLEV,YT1%MU) &
       & +ZPP*ZGMV9(JROF,JLEV,MGPGMV_U)+ZQQ*ZGMV9(JROF,JLEV,MGPGMV_V)
      PGMVT1(JROF,JLEV,YT1%MV)=PGMVT1(JROF,JLEV,YT1%MV) &
       & -ZQQ*ZGMV9(JROF,JLEV,MGPGMV_U)+ZPP*ZGMV9(JROF,JLEV,MGPGMV_V)
      IF( LDSLPHY ) THEN
        PUP9(JROF,JLEV)=ZPP*ZUP9(JROF,JLEV)+ZQQ*ZVP9(JROF,JLEV)
        PVP9(JROF,JLEV)=-ZQQ*ZUP9(JROF,JLEV)+ZPP*ZVP9(JROF,JLEV)
      ENDIF
    ENDDO
  ENDDO
  IF (LSLINL.AND.NGWADVSI==1.AND.NCURRENT_ITER==0) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        ZPP=PCCO(JROF,JLEV,YYTCCO%M_RQX)*YDGSGEOM%GNORDM(JROF)-PCCO(JROF,JLEV,YYTCCO%M_RQY)*YDGSGEOM%GNORDL(JROF)
        ZQQ=PCCO(JROF,JLEV,YYTCCO%M_RQY)*YDGSGEOM%GNORDM(JROF)+PCCO(JROF,JLEV,YYTCCO%M_RQX)*YDGSGEOM%GNORDL(JROF)
        PB2(JROF,MSLB2USI-1+JLEV)=PB2(JROF,MSLB2USI-1+JLEV) &
         & +ZPP*ZGMV9_SI(JROF,JLEV,MGPGMV_U)+ZQQ*ZGMV9_SI(JROF,JLEV,MGPGMV_V)
        PB2(JROF,MSLB2VSI-1+JLEV)=PB2(JROF,MSLB2VSI-1+JLEV) &
         & -ZQQ*ZGMV9_SI(JROF,JLEV,MGPGMV_U)+ZPP*ZGMV9_SI(JROF,JLEV,MGPGMV_V)
      ENDDO
    ENDDO
  ELSEIF (LSLINL.AND.NGWADVSI==2.AND.NCURRENT_ITER==0) THEN
    ! Simply save the version of ZPP,ZQQ not modified by L2TLFF
    ALLOCATE (ZP2(NPROMA,NFLEVG))
    ALLOCATE (ZQ2(NPROMA,NFLEVG))
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        ZP2(JROF,JLEV)=PCCO(JROF,JLEV,YYTCCO%M_RQX)*YDGSGEOM%GNORDM(JROF) &
         & -PCCO(JROF,JLEV,YYTCCO%M_RQY)*YDGSGEOM%GNORDL(JROF)
        ZQ2(JROF,JLEV)=PCCO(JROF,JLEV,YYTCCO%M_RQY)*YDGSGEOM%GNORDM(JROF) &
         & +PCCO(JROF,JLEV,YYTCCO%M_RQX)*YDGSGEOM%GNORDL(JROF)
      ENDDO
    ENDDO
  ENDIF
ENDIF

! * Temperature equation.
PGMVT1(KST:KPROF,1:NFLEVG,YT1%MT)=PGMVT1(KST:KPROF,1:NFLEVG,YT1%MT) &
 & +ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_T)  
IF (LSLINL.AND.NGWADVSI==1.AND.NCURRENT_ITER==0) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KST,KPROF
      PB2(JROF,MSLB2TSI-1+JLEV)=PB2(JROF,MSLB2TSI-1+JLEV)+ZGMV9_SI(JROF,JLEV,MGPGMV_T)
    ENDDO
  ENDDO
ENDIF
 
! * GFL variables equations.
DO JGFL=1,NUMFLDS
  IF (LSLDIA .AND. (&
   & YCOMP(JGFL)%CNAME == 'DPDETA0         ') .AND. YCOMP(JGFL)%LGP) THEN
    ! SL dynamics diagnostics
    ZCMSLP=RCMSLP0/(RD*RTSUR)
    IF (LVERTFE) THEN
      DO JLEV=1,NFLEVG
        DO JROF=KST,KPROF
          PGFLT1(JROF,JLEV,YCOMP(JGFL)%MP1)=YRVAB%VDELA(JLEV) &
           & + EXP(ZDP9(JROF,JLEV)-ZCMSLP*YDOROG%OROG(JROF))*YRVAB%VDELB(JLEV)
        ENDDO
      ENDDO
    ELSE
      DO JLEV=1,NFLEVG
        DO JROF=KST,KPROF
          PGFLT1(JROF,JLEV,YCOMP(JGFL)%MP1)=(YRVAB%VAH(JLEV)-YRVAB%VAH(JLEV-1)) &
           & + EXP(ZDP9(JROF,JLEV)-ZCMSLP*YDOROG%OROG(JROF))*YRVAB%VDELB(JLEV)
        ENDDO
      ENDDO
    ENDIF    
  ENDIF
  IF (YCOMP(JGFL)%LADV) THEN
    IF ((YCOMP(JGFL)%CNAME == 'CVGQ            ') .AND. YCOMP(JGFL)%LGP) THEN
      ! Computation of SL Moisture Convergence for MF physics
      DO JLEV=1,NFLEVG
        DO JROF=KST,KPROF
          PGFLT1(JROF,JLEV,YCOMP(JGFL)%MP1)=&
          & ZGFL9(JROF,JLEV,JGFL) - PQ(JROF,JLEV)
        ENDDO
      ENDDO
    ELSE     
      PGFLT1(KST:KPROF,1:NFLEVG,YCOMP(JGFL)%MP1)=&
       & PGFLT1(KST:KPROF,1:NFLEVG,YCOMP(JGFL)%MP1)+&
       & ZGFL9(KST:KPROF,1:NFLEVG,JGFL)  
    ENDIF
  ENDIF
ENDDO

! * Computation of spectral Moisture Convergence for French physics
IF (YCVGQ%LSP) THEN
  PGFLT1(KST:KPROF,1:NFLEVG,YCVGQ%MP1)=PGFLT1(KST:KPROF,1:NFLEVG,YQ%MP1)
ENDIF   

! * NH variables equations.
IF(LNHDYN) THEN
  ! PGMVT1(.,.,YT1%MSVD): half levels lbar=0 to nflevg-1
  !  if LGWADV.AND.(.NOT.LVFE_GW); full levels otherwise.
  PGMVT1(KST:KPROF,1:NFLEVG,YT1%MSVD)=PGMVT1(KST:KPROF,1:NFLEVG,YT1%MSVD) &
   & +ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_SVD)  
  IF (LLNEED_NHX) THEN
    PGMVT1(KST:KPROF,1:NFLEVG,YT1%MNHX)=PGMVT1(KST:KPROF,1:NFLEVG,YT1%MNHX) &
     & +ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_NHX)  
  ENDIF
  PGMVT1(KST:KPROF,1:NFLEVG,YT1%MSPD)=PGMVT1(KST:KPROF,1:NFLEVG,YT1%MSPD) &
   & +ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_SPD)  
  IF (LSLINL.AND.NGWADVSI==1.AND.NCURRENT_ITER==0) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        PB2(JROF,MSLB2VDSI-1+JLEV)=PB2(JROF,MSLB2VDSI-1+JLEV)&
         & +ZGMV9_SI(JROF,JLEV,MGPGMV_SVD)
        PB2(JROF,MSLB2PDSI-1+JLEV)=PB2(JROF,MSLB2PDSI-1+JLEV)&
         & +ZGMV9_SI(JROF,JLEV,MGPGMV_SPD)
      ENDDO
    ENDDO
  ENDIF
ENDIF

!        2.3.1c COMPUTE "r/a" AT t+dt (LRWSDLR).

IF (LLNEED_R1) THEN
  IDIMGFL=NDIM1
  CALL GNHDLRA(NPROMDLR,IDIMGFL,KST,KPROF,1,.FALSE.,.FALSE.,YDOROG%OROG, &
   & PGMVT1S(1,YT1%MSP),PGMVT1(1,1,YT1%MT),PGMVT1(1,1,YT1%MSPD),ZRDLR1, &
   & PGFL=PGFLT1)
ENDIF

!        2.3.2 SPECIAL TREATMENT OF CORIOLIS TERM:

! For the corrector step of LPC_CHEAP nothing has to be done here
!  because term [2 Omega wedge vec(r)] at O has already been taken
!  into account in the calculations done in part 2.1.3.

IF ( .NOT. (LPC_CHEAP.AND.(NCURRENT_ITER > 0)) ) THEN

  LLDL=(LVERCOR.OR.(LRWSDLW.AND.LRWSDLR))
  LLCOMPUTE_OMVAK_O= (((&
   & .NOT.LLDL).AND.LADVF).OR.(LLDL.AND.(LADVF.OR.LADVFW)))  

  IF (LLCOMPUTE_OMVAK_O) THEN
    ! * Analytical computation of "2 Omega wedge a k" at "O":
    IF (LRPLANE) THEN
      ! * calculation of LACONE done already in ELARCHE -> results are in
      !   zlon, zlat tables.
      ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_U)=PCCO(KST:KPROF,1:NFLEVG,YYTCCO%M_RLON)
      ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_V)=PCCO(KST:KPROF,1:NFLEVG,YYTCCO%M_RLAT)
    ELSE
      CALL LACONE(NPROMA,KST,KPROF,NFLEVG,NSTTYP,&
       & ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN,RA,RPI,&
       & PCCO(1,1,YYTCCO%M_RLON),PCCO(1,1,YYTCCO%M_RLAT),&
       & ZGMV9(1,1,MGPGMV_U),ZGMV9(1,1,MGPGMV_V))  
    ENDIF
  ENDIF

  IF ((LVERCOR.OR.(LRWSDLW.AND.LRWSDLR)).AND.LADVFW) THEN
    IF (LADVF) THEN
      ! * Replace "2 Omega wedge a k" by "2 Omega wedge rs k".
      ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_U)= &
       & ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_U)*ZRSA9(KST:KPROF,1:NFLEVG)  
      ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_V)= &
       & ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_V)*ZRSA9(KST:KPROF,1:NFLEVG)  
    ELSE
      ! * Replace "2 Omega wedge a k" by "2 Omega wedge (rs-a) k".
      ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_U)= &
       & ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_U)*(ZRSA9(KST:KPROF,1:NFLEVG)-1.0_JPRB)
      ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_V)= &
       & ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_V)*(ZRSA9(KST:KPROF,1:NFLEVG)-1.0_JPRB)
    ENDIF
  ENDIF

  IF (LLCOMPUTE_OMVAK_O) THEN
    ! * Add the content of "pu9,pv9" to "(U,V)(t+dt)":
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        ZPP=PCCO(JROF,JLEV,YYTCCO%M_RQX)*YDGSGEOM%GNORDM(JROF)-PCCO(JROF,JLEV,YYTCCO%M_RQY)*YDGSGEOM%GNORDL(JROF)
        ZQQ=PCCO(JROF,JLEV,YYTCCO%M_RQY)*YDGSGEOM%GNORDM(JROF)+PCCO(JROF,JLEV,YYTCCO%M_RQX)*YDGSGEOM%GNORDL(JROF)
        PGMVT1(JROF,JLEV,YT1%MU)=PGMVT1(JROF,JLEV,YT1%MU) &
         & +ZPP*ZGMV9(JROF,JLEV,MGPGMV_U)+ZQQ*ZGMV9(JROF,JLEV,MGPGMV_V)
        PGMVT1(JROF,JLEV,YT1%MV)=PGMVT1(JROF,JLEV,YT1%MV) &
         & -ZQQ*ZGMV9(JROF,JLEV,MGPGMV_U)+ZPP*ZGMV9(JROF,JLEV,MGPGMV_V)
      ENDDO
    ENDDO
  ENDIF

  IF ( LLCOMPUTE_OMVAK_O .AND. (.NOT.L2TLFF) &
   & .AND. LPC_CHEAP.AND.(NCURRENT_ITER == 0) ) THEN
    ! ZGPPC(wind) must be incremented with term [2 Omega wedge vec(r)] at O.
    !  If L2TLFF=T, the incrementation is not done here but in part 2.3.4
    !  in order to take account of the recomputed version of O.
    DO JLEV=1,NFLEVG 
      DO JROF=KST,KPROF 
        ZPP=PCCO(JROF,JLEV,YYTCCO%M_RQX)*YDGSGEOM%GNORDM(JROF)-PCCO(JROF,JLEV,YYTCCO%M_RQY)*YDGSGEOM%GNORDL(JROF)
        ZQQ=PCCO(JROF,JLEV,YYTCCO%M_RQY)*YDGSGEOM%GNORDM(JROF)+PCCO(JROF,JLEV,YYTCCO%M_RQX)*YDGSGEOM%GNORDL(JROF)
        ZGPPC(JROF,MGPPCF_U+JLEV-1)=ZGPPC(JROF,MGPPCF_U+JLEV-1) &
         & +ZPP*ZGMV9(JROF,JLEV,MGPGMV_U)+ZQQ*ZGMV9(JROF,JLEV,MGPGMV_V)
        ZGPPC(JROF,MGPPCF_V+JLEV-1)=ZGPPC(JROF,MGPPCF_V+JLEV-1) &
         & -ZQQ*ZGMV9(JROF,JLEV,MGPGMV_U)+ZPP*ZGMV9(JROF,JLEV,MGPGMV_V)
      ENDDO
    ENDDO
    CALL SC2WRG(GPPCBUF,KSTGLO,KST,KPROF,ZGPPC(1:NPROMA,1:NFGPPC))
  ENDIF

ENDIF

!        2.3.3 ADD CORIOLIS TERM AT "F" WHEN NOT DONE IN ROUTINE "LATTEX"

! * Involves the cases of lvercor=.true. when "rs/a" is needed at t+dt.
!   In this case work cannot be done in routine "LATTEX" because
!   at this stage of calculations "rs/a"(t+dt) is not yet available.
IF (LVERCOR.AND.LADVFW) THEN
  IF (LADVF) THEN
    ! * Substract "2 Omega wedge rs k" at F and t+dt
    !   to obtain (U,V)(t+dt) from ((U,V)+2 Omega wedge rs k)(t+dt):
    DO JLEV=1,NFLEVG
      PGMVT1(KST:KPROF,JLEV,YT1%MU)=PGMVT1(KST:KPROF,JLEV,YT1%MU) &
       & -YDGSGEOM%GOMVRL(KST:KPROF)*ZVCRS1(KST:KPROF,JLEV,YYTVC1%M_VCRSSAF)  
      PGMVT1(KST:KPROF,JLEV,YT1%MV)=PGMVT1(KST:KPROF,JLEV,YT1%MV) &
       & -YDGSGEOM%GOMVRM(KST:KPROF)*ZVCRS1(KST:KPROF,JLEV,YYTVC1%M_VCRSSAF)  
    ENDDO
  ELSE
    ! * Substract "2 Omega wedge (rs-a) k" at F and t+dt
    !   to obtain (U,V)(t+dt) from ((U,V)+2 Omega wedge (rs-a) k)(t+dt):
    DO JLEV=1,NFLEVG
      PGMVT1(KST:KPROF,JLEV,YT1%MU)=PGMVT1(KST:KPROF,JLEV,YT1%MU) &
       & -YDGSGEOM%GOMVRL(KST:KPROF)*(ZVCRS1(KST:KPROF,JLEV,YYTVC1%M_VCRSSAF)-1.0_JPRB)  
      PGMVT1(KST:KPROF,JLEV,YT1%MV)=PGMVT1(KST:KPROF,JLEV,YT1%MV) &
       & -YDGSGEOM%GOMVRM(KST:KPROF)*(ZVCRS1(KST:KPROF,JLEV,YYTVC1%M_VCRSSAF)-1.0_JPRB)  
    ENDDO
  ENDIF
ENDIF

! * Involves the cases of LRWSDLW.AND.LRWSDLR=.true. when "r/a" is needed at
!   t+dt.
!   In this case work cannot be done in routine "LATTEX" because
!   at this stage of calculations "r/a"(t+dt) is not yet available.
IF ((LRWSDLW.AND.LRWSDLR).AND.LADVFW) THEN
  IF (LADVF) THEN
    ! * Substract "2 Omega wedge r k" at F and t+dt
    !   to obtain (U,V)(t+dt) from ((U,V)+2 Omega wedge r k)(t+dt):
    DO JLEV=1,NFLEVG
      PGMVT1(KST:KPROF,JLEV,YT1%MU)=PGMVT1(KST:KPROF,JLEV,YT1%MU) &
       & -YDGSGEOM%GOMVRL(KST:KPROF)*ZRDLR1(KST:KPROF,JLEV,JP_RSAF)  
      PGMVT1(KST:KPROF,JLEV,YT1%MV)=PGMVT1(KST:KPROF,JLEV,YT1%MV) &
       & -YDGSGEOM%GOMVRM(KST:KPROF)*ZRDLR1(KST:KPROF,JLEV,JP_RSAF)
    ENDDO
  ELSE
    ! * Substract "2 Omega wedge (r-a) k" at F and t+dt
    !   to obtain (U,V)(t+dt) from ((U,V)+2 Omega wedge (r-a) k)(t+dt):
    DO JLEV=1,NFLEVG
      PGMVT1(KST:KPROF,JLEV,YT1%MU)=PGMVT1(KST:KPROF,JLEV,YT1%MU) &
       & -YDGSGEOM%GOMVRL(KST:KPROF)*(ZRDLR1(KST:KPROF,JLEV,JP_RSAF)-1.0_JPRB)  
      PGMVT1(KST:KPROF,JLEV,YT1%MV)=PGMVT1(KST:KPROF,JLEV,YT1%MV) &
       & -YDGSGEOM%GOMVRM(KST:KPROF)*(ZRDLR1(KST:KPROF,JLEV,JP_RSAF)-1.0_JPRB)  
    ENDDO
  ENDIF
ENDIF

!        2.3.4 SPECIAL TREATMENT OF CORIOLIS TERM:
!              CASE "L2TLFF=T".

! * Refined calculation of the origin point.
!   Refined treatment of Coriolis term in 2TL scheme (or in 3TL SLI scheme).
!   Works for the following configurations:
!    - SL3TL or SL2TL.
!    - LADVF=.T. or LADVFW=.T.
!    - NWLAG=3.
!   If LPC_CHEAP=T recalculation of O is done in the predictor step only.

IF ( L2TLFF .AND. .NOT.(LPC_CHEAP.AND.(NCURRENT_ITER > 0)) ) THEN

  IF (LRPLANE) THEN

    ! * compute new origin point:
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        ! * old rotation and vector deplacement:
        ZPP=PCCO(JROF,JLEV,YYTCCO%M_RQX)*YDGSGEOM%GNORDM(JROF)-PCCO(JROF,JLEV,YYTCCO%M_RQY)*YDGSGEOM%GNORDL(JROF)
        ZQQ=PCCO(JROF,JLEV,YYTCCO%M_RQY)*YDGSGEOM%GNORDM(JROF)+PCCO(JROF,JLEV,YYTCCO%M_RQX)*YDGSGEOM%GNORDL(JROF)
        ! * new estimate of trajectory (a/rs)*wind:
        !   at this stage (pgmvt1(U,V)) contains wind;
        !   (puf,pvf) and (zuz9,zvz9) contain (a/rs)*wind.
        IF (LVERCOR) THEN
          ZUT1(JROF,JLEV)=RW2TLFF*0.5_JPRB*(&
           & ZVCRS1(JROF,JLEV,YYTVC1%M_VCASRSF)*PGMVT1(JROF,JLEV,YT1%MU) + ZUZ9(JROF,JLEV))&
           & +(1.0_JPRB-RW2TLFF)*PUF(JROF,JLEV)  
          ZVT1(JROF,JLEV)=RW2TLFF*0.5_JPRB*(&
           & ZVCRS1(JROF,JLEV,YYTVC1%M_VCASRSF)*PGMVT1(JROF,JLEV,YT1%MV) + ZVZ9(JROF,JLEV))&
           & +(1.0_JPRB-RW2TLFF)*PVF(JROF,JLEV)  
        ELSEIF(LRWSDLR) THEN
          ZUT1(JROF,JLEV)=RW2TLFF*0.5_JPRB*(&
           & ZRDLR1(JROF,JLEV,JP_ASRF)*PGMVT1(JROF,JLEV,YT1%MU) &
           & + ZUZ9(JROF,JLEV))+(1.0_JPRB-RW2TLFF)*PUF(JROF,JLEV)  
          ZVT1(JROF,JLEV)=RW2TLFF*0.5_JPRB*(&
           & ZRDLR1(JROF,JLEV,JP_ASRF)*PGMVT1(JROF,JLEV,YT1%MV) &
           & + ZVZ9(JROF,JLEV))+(1.0_JPRB-RW2TLFF)*PVF(JROF,JLEV)  
        ELSE
          ZUT1(JROF,JLEV)=(1.0_JPRB-RW2TLFF)*PUF(JROF,JLEV) &
           & +RW2TLFF*0.5_JPRB*(PGMVT1(JROF,JLEV,YT1%MU) + ZUZ9(JROF,JLEV))
          ZVT1(JROF,JLEV)=(1.0_JPRB-RW2TLFF)*PVF(JROF,JLEV) &
           & +RW2TLFF*0.5_JPRB*(PGMVT1(JROF,JLEV,YT1%MV) + ZVZ9(JROF,JLEV))
        ENDIF
        ! * subtract old estimate of advected Coriolis term:
        PGMVT1(JROF,JLEV,YT1%MU)=PGMVT1(JROF,JLEV,YT1%MU)&
         & -ZPP*ZGMV9(JROF,JLEV,MGPGMV_U)-ZQQ*ZGMV9(JROF,JLEV,MGPGMV_V)  
        PGMVT1(JROF,JLEV,YT1%MV)=PGMVT1(JROF,JLEV,YT1%MV)&
         & +ZQQ*ZGMV9(JROF,JLEV,MGPGMV_U)-ZPP*ZGMV9(JROF,JLEV,MGPGMV_V)  
        ! * compute the new origin point ON:
        ZTXO=YDCSGEOM%RINDX(JROF)-2.0_JPRB*ZUT1(JROF,JLEV)*ZGMDTX(JROF)
        ZTYO=YDCSGEOM%RINDY(JROF)-2.0_JPRB*ZVT1(JROF,JLEV)*ZGMDTY(JROF)
        PCCO(JROF,JLEV,YYTCCO%M_RLON)=ZTXO*ZINEZV(JROF)+YDCSGEOM%RINDX(JROF)*(1.0_JPRB-ZINEZV(JROF))
        PCCO(JROF,JLEV,YYTCCO%M_RLAT)=ZTYO*ZINEZV(JROF)+YDCSGEOM%RINDY(JROF)*(1.0_JPRB-ZINEZV(JROF))
        ZTXO=MIN(MAX(ZTXO,ZDLUN),ZDLUX)
        ZTYO=MIN(MAX(ZTYO,ZDGUN),ZDGUX)
        PSCO(JROF,JLEV,YYTSCO%M_COSCO)=ZTXO*ZINEZV(JROF)+YDCSGEOM%RINDX(JROF)*(1.0_JPRB-ZINEZV(JROF))
        PSCO(JROF,JLEV,YYTSCO%M_SINCO)=ZTYO*ZINEZV(JROF)+YDCSGEOM%RINDY(JROF)*(1.0_JPRB-ZINEZV(JROF))
      ENDDO
    ENDDO
    ! * compute rotation matrix and Coriolis term "2 Omega wedge a k"
    !   at the new origin point ON.
    CALL ELARCHE(NPROMA,KST,KPROF,NFLEVG,YDSL,YDGSGEOM,PSCO,PCCO)
    ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_U)=PCCO(KST:KPROF,1:NFLEVG,YYTCCO%M_RLON)
    ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_V)=PCCO(KST:KPROF,1:NFLEVG,YYTCCO%M_RLAT)
    IF ((LVERCOR.OR.(LRWSDLW.AND.LRWSDLR)).AND.LADVFW) THEN
      IF (LADVF) THEN
        ! * multiply by (rs/a) at O to obtain "(rs/a)_O (2 Omega wedge a k)_ON".
        ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_U)=&
         & ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_U)*ZRSA9(KST:KPROF,1:NFLEVG)  
        ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_V)=&
         & ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_V)*ZRSA9(KST:KPROF,1:NFLEVG)  
      ELSE
        ! * multiply by (rs/a - 1) at O
        !   to obtain "(rs/a - 1)_O (2 Omega wedge a k)_ON".
        ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_U)=ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_U) &
         & *(ZRSA9(KST:KPROF,1:NFLEVG)-1.0_JPRB)
        ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_V)=ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_V) &
         & *(ZRSA9(KST:KPROF,1:NFLEVG)-1.0_JPRB)
      ENDIF
    ENDIF
    ! * add new estimate of advected Coriolis term:
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        ZPP=PCCO(JROF,JLEV,YYTCCO%M_RQX)*YDGSGEOM%GNORDM(JROF)-PCCO(JROF,JLEV,YYTCCO%M_RQY)*YDGSGEOM%GNORDL(JROF)
        ZQQ=PCCO(JROF,JLEV,YYTCCO%M_RQY)*YDGSGEOM%GNORDM(JROF)+PCCO(JROF,JLEV,YYTCCO%M_RQX)*YDGSGEOM%GNORDL(JROF)
        PGMVT1(JROF,JLEV,YT1%MU)=PGMVT1(JROF,JLEV,YT1%MU)&
         & +ZPP*ZGMV9(JROF,JLEV,MGPGMV_U)+ZQQ*ZGMV9(JROF,JLEV,MGPGMV_V)  
        PGMVT1(JROF,JLEV,YT1%MV)=PGMVT1(JROF,JLEV,YT1%MV)&
         & -ZQQ*ZGMV9(JROF,JLEV,MGPGMV_U)+ZPP*ZGMV9(JROF,JLEV,MGPGMV_V)  
      ENDDO
    ENDDO

  ELSE

    ! * compute new origin point:
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        ! * old rotation and vector deplacement:
        ZPP=PCCO(JROF,JLEV,YYTCCO%M_RQX)*YDGSGEOM%GNORDM(JROF)-PCCO(JROF,JLEV,YYTCCO%M_RQY)*YDGSGEOM%GNORDL(JROF)
        ZQQ=PCCO(JROF,JLEV,YYTCCO%M_RQY)*YDGSGEOM%GNORDM(JROF)+PCCO(JROF,JLEV,YYTCCO%M_RQX)*YDGSGEOM%GNORDL(JROF)
        ZPP9=PCCO(JROF,JLEV,YYTCCO%M_RQX)
        ZQQ9=PCCO(JROF,JLEV,YYTCCO%M_RQY)
        ZPP1=YDGSGEOM%GNORDM(JROF)
        ZQQ1=-YDGSGEOM%GNORDL(JROF)
        ! * new estimate of trajectory (a/rs)*wind:
        !   at this stage (pgmvt1(U,V)) contains wind;
        !   (puf,pvf) and (zuz9,zvz9) contain (a/rs)*wind.
        IF (LVERCOR) THEN
          ZUT1(JROF,JLEV)=RW2TLFF*0.5_JPRB*(&
           & ZPP1*ZVCRS1(JROF,JLEV,YYTVC1%M_VCASRSF)*PGMVT1(JROF,JLEV,YT1%MU)&
           & +ZQQ1*ZVCRS1(JROF,JLEV,YYTVC1%M_VCASRSF)*PGMVT1(JROF,JLEV,YT1%MV)&
           & +ZPP9*ZUZ9(JROF,JLEV)+ZQQ9*ZVZ9(JROF,JLEV))&
           & +(1.0_JPRB-RW2TLFF)*(ZPP1*PUF(JROF,JLEV)+ZQQ1*PVF(JROF,JLEV))  
          ZVT1(JROF,JLEV)=RW2TLFF*0.5_JPRB*(&
           & -ZQQ1*ZVCRS1(JROF,JLEV,YYTVC1%M_VCASRSF)*PGMVT1(JROF,JLEV,YT1%MU)&
           & +ZPP1*ZVCRS1(JROF,JLEV,YYTVC1%M_VCASRSF)*PGMVT1(JROF,JLEV,YT1%MV)&
           & -ZQQ9*ZUZ9(JROF,JLEV)+ZPP9*ZVZ9(JROF,JLEV))&
           & +(1.0_JPRB-RW2TLFF)*(-ZQQ1*PUF(JROF,JLEV)+ZPP1*PVF(JROF,JLEV))  
        ELSEIF (LRWSDLR) THEN
          ZUT1(JROF,JLEV)=RW2TLFF*0.5_JPRB*(&
           & ZPP1*ZRDLR1(JROF,JLEV,JP_ASRF)*PGMVT1(JROF,JLEV,YT1%MU)&
           & +ZQQ1*ZRDLR1(JROF,JLEV,JP_ASRF)*PGMVT1(JROF,JLEV,YT1%MV)&
           & +ZPP9*ZUZ9(JROF,JLEV)+ZQQ9*ZVZ9(JROF,JLEV))&
           & +(1.0_JPRB-RW2TLFF)*(ZPP1*PUF(JROF,JLEV)+ZQQ1*PVF(JROF,JLEV))  
          ZVT1(JROF,JLEV)=RW2TLFF*0.5_JPRB*(&
           & -ZQQ1*ZRDLR1(JROF,JLEV,JP_ASRF)*PGMVT1(JROF,JLEV,YT1%MU)&
           & +ZPP1*ZRDLR1(JROF,JLEV,JP_ASRF)*PGMVT1(JROF,JLEV,YT1%MV)&
           & -ZQQ9*ZUZ9(JROF,JLEV)+ZPP9*ZVZ9(JROF,JLEV))&
           & +(1.0_JPRB-RW2TLFF)*(-ZQQ1*PUF(JROF,JLEV)+ZPP1*PVF(JROF,JLEV))  
        ELSE
          ZUT1(JROF,JLEV)=RW2TLFF*0.5_JPRB*(&
           & ZPP1*PGMVT1(JROF,JLEV,YT1%MU)+ZQQ1*PGMVT1(JROF,JLEV,YT1%MV)&
           & +ZPP9*ZUZ9(JROF,JLEV)+ZQQ9*ZVZ9(JROF,JLEV))&
           & +(1.0_JPRB-RW2TLFF)*(ZPP1*PUF(JROF,JLEV)+ZQQ1*PVF(JROF,JLEV))  
          ZVT1(JROF,JLEV)=RW2TLFF*0.5_JPRB*(&
           & -ZQQ1*PGMVT1(JROF,JLEV,YT1%MU)+ZPP1*PGMVT1(JROF,JLEV,YT1%MV)&
           & -ZQQ9*ZUZ9(JROF,JLEV)+ZPP9*ZVZ9(JROF,JLEV))&
           & +(1.0_JPRB-RW2TLFF)*(-ZQQ1*PUF(JROF,JLEV)+ZPP1*PVF(JROF,JLEV))  
        ENDIF
        ! * subtract old estimate of advected Coriolis term:
        PGMVT1(JROF,JLEV,YT1%MU)=PGMVT1(JROF,JLEV,YT1%MU)&
         & -ZPP*ZGMV9(JROF,JLEV,MGPGMV_U)-ZQQ*ZGMV9(JROF,JLEV,MGPGMV_V)  
        PGMVT1(JROF,JLEV,YT1%MV)=PGMVT1(JROF,JLEV,YT1%MV)&
         & +ZQQ*ZGMV9(JROF,JLEV,MGPGMV_U)-ZPP*ZGMV9(JROF,JLEV,MGPGMV_V)  
        ! * compute the new origin point ON:
        ZPHI=0.5_JPRB*RTDT*SQRT(ZUT1(JROF,JLEV)*ZUT1(JROF,JLEV)&
         & +ZVT1(JROF,JLEV)*ZVT1(JROF,JLEV))/RA  
        ZCOPHI=1.0_JPRB-0.5_JPRB*ZPHI*ZPHI
        ZSINX=ZCOPHI*RTDT*(1.0_JPRB-ZPHI*ZPHI/6.0_JPRB)/RA
        PSCO(JROF,JLEV,YYTSCO%M_SINLA)=YDGSGEOM%GEMU(JROF)*(2.0_JPRB*ZCOPHI*ZCOPHI-1.0_JPRB)&
         & -ZVT1(JROF,JLEV)*YDGSGEOM%GSQM2(JROF)*ZSINX  
        PSCO(JROF,JLEV,YYTSCO%M_COSCO)=YDGSGEOM%GSQM2(JROF)*(2.0_JPRB*ZCOPHI*ZCOPHI-1.0_JPRB)&
         & +ZVT1(JROF,JLEV)*YDGSGEOM%GEMU(JROF)*ZSINX  
        PSCO(JROF,JLEV,YYTSCO%M_SINCO)=-ZUT1(JROF,JLEV)*ZSINX
        PSCO(JROF,JLEV,YYTSCO%M_COPHI)=2.0_JPRB*ZCOPHI*ZCOPHI-1.0_JPRB
      ENDDO
    ENDDO
    ! * compute rotation matrix and Coriolis term "2 Omega wedge a k"
    !   at the new origin point ON.
    CALL LARCHE(NPROMA,KST,KPROF,NFLEVG,NSTTYP,ZDSTRET,&
     & RC2M1,RC2P1,RPI,ZDEPI,RLOCEN,RMUCEN,YDGSGEOM,YDCSGEOM,PSCO,1,PCCO)  
    CALL LACONE(NPROMA,KST,KPROF,NFLEVG,NSTTYP,&
     & ROMEGA,ZDSTRET,RC2M1,RC2P1,RMUCEN,RA,RPI,&
     & PCCO(1,1,YYTCCO%M_RLON),PCCO(1,1,YYTCCO%M_RLAT),&
     & ZGMV9(1,1,MGPGMV_U),ZGMV9(1,1,MGPGMV_V))  
    IF ((LVERCOR.OR.(LRWSDLW.AND.LRWSDLR)).AND.LADVFW) THEN
      IF (LADVF) THEN
        ! * multiply by (rs/a) at O to obtain "(rs/a)_O (2 Omega wedge a k)_ON".
        ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_U)=&
         & ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_U)*ZRSA9(KST:KPROF,1:NFLEVG)  
        ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_V)=&
         & ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_V)*ZRSA9(KST:KPROF,1:NFLEVG)  
      ELSE
        ! * multiply by (rs/a - 1) at O
        !   to obtain "(rs/a - 1)_O (2 Omega wedge a k)_ON".
        ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_U)=ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_U) &
         & *(ZRSA9(KST:KPROF,1:NFLEVG)-1.0_JPRB)
        ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_V)=ZGMV9(KST:KPROF,1:NFLEVG,MGPGMV_V) &
         & *(ZRSA9(KST:KPROF,1:NFLEVG)-1.0_JPRB)
      ENDIF
    ENDIF
    ! * add new estimate of advected Coriolis term:
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        ZPP=PCCO(JROF,JLEV,YYTCCO%M_RQX)*YDGSGEOM%GNORDM(JROF)-PCCO(JROF,JLEV,YYTCCO%M_RQY)*YDGSGEOM%GNORDL(JROF)
        ZQQ=PCCO(JROF,JLEV,YYTCCO%M_RQY)*YDGSGEOM%GNORDM(JROF)+PCCO(JROF,JLEV,YYTCCO%M_RQX)*YDGSGEOM%GNORDL(JROF)
        PGMVT1(JROF,JLEV,YT1%MU)=PGMVT1(JROF,JLEV,YT1%MU)&
         & +ZPP*ZGMV9(JROF,JLEV,MGPGMV_U)+ZQQ*ZGMV9(JROF,JLEV,MGPGMV_V)  
        PGMVT1(JROF,JLEV,YT1%MV)=PGMVT1(JROF,JLEV,YT1%MV)&
         & -ZQQ*ZGMV9(JROF,JLEV,MGPGMV_U)+ZPP*ZGMV9(JROF,JLEV,MGPGMV_V)  
      ENDDO
    ENDDO

  ENDIF

  IF ( LPC_CHEAP.AND.(NCURRENT_ITER == 0) ) THEN
    ! ZGPPC(wind) must be incremented with term [2 Omega wedge vec(r)] at O.
    DO JLEV=1,NFLEVG 
      DO JROF=KST,KPROF 
        ZPP=PCCO(JROF,JLEV,YYTCCO%M_RQX)*YDGSGEOM%GNORDM(JROF)-PCCO(JROF,JLEV,YYTCCO%M_RQY)*YDGSGEOM%GNORDL(JROF)
        ZQQ=PCCO(JROF,JLEV,YYTCCO%M_RQY)*YDGSGEOM%GNORDM(JROF)+PCCO(JROF,JLEV,YYTCCO%M_RQX)*YDGSGEOM%GNORDL(JROF)
        ZGPPC(JROF,MGPPCF_U+JLEV-1)=ZGPPC(JROF,MGPPCF_U+JLEV-1) &
         & +ZPP*ZGMV9(JROF,JLEV,MGPGMV_U)+ZQQ*ZGMV9(JROF,JLEV,MGPGMV_V)
        ZGPPC(JROF,MGPPCF_V+JLEV-1)=ZGPPC(JROF,MGPPCF_V+JLEV-1) &
         & -ZQQ*ZGMV9(JROF,JLEV,MGPGMV_U)+ZPP*ZGMV9(JROF,JLEV,MGPGMV_V)
      ENDDO
    ENDDO
    CALL SC2WRG(GPPCBUF,KSTGLO,KST,KPROF,ZGPPC(1:NPROMA,1:NFGPPC))
  ENDIF

ENDIF

!        2.3.5 CONVERT "gw" TOWARDS "d-hat"
!              + diagnostic BBC in NH (LNH_PDVD=T only).

IF(LGWADV.OR.LRDBBC) THEN
  ! * allocate arrays for storing rssavnabla(orog)=M*vnabla'(orog).
  ALLOCATE(ZOROGL_SR(NPROMA)) 
  ALLOCATE(ZOROGM_SR(NPROMA)) 
  ZOROGL_SR(KST:KPROF)=YDGSGEOM%GM(KST:KPROF)*YDOROG%OROGL(KST:KPROF)
  ZOROGM_SR(KST:KPROF)=YDGSGEOM%GM(KST:KPROF)*YDOROG%OROGM(KST:KPROF)
  ! * allocate arrays for storing the surface wind, and compute them.
  ALLOCATE(ZUST1(NPROMA)) 
  ALLOCATE(ZVST1(NPROMA)) 
  LLDER=.FALSE.
  CALL GPUVS(NFLEVG,NPROMA,KST,KPROF,LLDER, &
   & PGMVT1(1,1,YT1%MU),PGMVT1(1,1,YT1%MV),ZUST1,ZVST1)
ENDIF

IF(LGWADV) THEN

  ! * allocate ZVWVT1,ZVWVT1S and ZSVDT1.
  IF (LVERTFE.AND.LVFE_GW) THEN
    ALLOCATE (ZVWVT1(NPROMA,1:NFLEVG))
    ALLOCATE (ZVWVT1S(NPROMA))
  ELSE
    ALLOCATE (ZVWVT1(NPROMA,0:NFLEVG))
  ENDIF
  ALLOCATE (ZSVDT1(NPROMA,NFLEVG))

  ! * Update ZVWVT1:
  !   "gw(surf) is assumed to be equal to vecV(l=L)*gradorog
  !   If LRWSDLR=T, take account to the fact that ZOROG(L,M)_SR contains
  !    (r/a)*nabla(orog) and that we need to use nabla(orog).
  IF (LVERTFE.AND.LVFE_GW) THEN
    ZVWVT1(KST:KPROF,1:NFLEVG)=PGMVT1(KST:KPROF,1:NFLEVG,YT1%MSVD)
    ZVWVT1S(KST:KPROF)=&
     & ZUST1(KST:KPROF)*ZOROGL_SR(KST:KPROF)&
     & +ZVST1(KST:KPROF)*ZOROGM_SR(KST:KPROF)  
    IF (LRWSDLR) THEN
      ZVWVT1S(KST:KPROF)=ZRDLR1(KST:KPROF,NFLEVG,JP_ASRH)*ZVWVT1S(KST:KPROF)
    ENDIF
  ELSE
    ZVWVT1(KST:KPROF,0:NFLEVG-1)=PGMVT1(KST:KPROF,1:NFLEVG,YT1%MSVD)
    ZVWVT1(KST:KPROF,NFLEVG)=&
     & ZUST1(KST:KPROF)*ZOROGL_SR(KST:KPROF)&
     & +ZVST1(KST:KPROF)*ZOROGM_SR(KST:KPROF)  
    IF (LRWSDLR) THEN
      ZVWVT1(KST:KPROF,NFLEVG)= &
       & ZRDLR1(KST:KPROF,NFLEVG,JP_ASRH)*ZVWVT1(KST:KPROF,NFLEVG)
    ENDIF
  ENDIF

  ! * Convert explicit guess of (gw) towards d3.
  !   (for d4, X-term is added in GPENDTR via the SI term).
  IF (NVDVAR==4) THEN
    IVDVAR=3
  ELSE
    IVDVAR=NVDVAR 
  ENDIF
  IF (LVERTFE.AND.LVFE_GW) THEN
    ! * RDERI is not the exact inverse of RINTE, so it is not advised at all
    !   to apply RDERI to (gw)(t+dt): the choice done here is to apply
    !   RDERI to ((gw)(t+dt)-(gw)(t)), and to use quantities saved in buffer
    !   SLBUF2 ((gw)(t), (gw_surf)(t) and (-g dw)(t)).
    IF (LRWSDLR) THEN
      CALL GNHGW2SVD(KST,KPROF,IVDVAR,&
       & PGMVT1S(1,YT1%MSP),PGMVT1(1,1,YT1%MT),PGMVT1(1,1,YT1%MSPD),ZSVDT1,&
       & LDRWSDLR=LRWSDLR,PRDLR=ZRDLR1,&
       & PGWF=ZVWVT1,PGWS=ZVWVT1S,PGWRF=PB2(1,MSLB2GWF), &
       & PGWRS=PB2(1,MSLB2GWS),PGDWR=PB2(1,MSLB2GDW))
    ELSE
      CALL GNHGW2SVD(KST,KPROF,IVDVAR,&
       & PGMVT1S(1,YT1%MSP),PGMVT1(1,1,YT1%MT),PGMVT1(1,1,YT1%MSPD),ZSVDT1,&
       & PGWF=ZVWVT1,PGWS=ZVWVT1S,PGWRF=PB2(1,MSLB2GWF), &
       & PGWRS=PB2(1,MSLB2GWS),PGDWR=PB2(1,MSLB2GDW))
    ENDIF
  ELSE
    IF (LRWSDLR) THEN
      CALL GNHGW2SVD(KST,KPROF,IVDVAR,&
       & PGMVT1S(1,YT1%MSP),PGMVT1(1,1,YT1%MT),PGMVT1(1,1,YT1%MSPD),ZSVDT1,&
       & LDRWSDLR=LRWSDLR,PRDLR=ZRDLR1,&
       & PGWH=ZVWVT1)  
    ELSE
      CALL GNHGW2SVD(KST,KPROF,IVDVAR,&
       & PGMVT1S(1,YT1%MSP),PGMVT1(1,1,YT1%MT),PGMVT1(1,1,YT1%MSPD),ZSVDT1,&
       & PGWH=ZVWVT1)  
    ENDIF
  ENDIF

  ! * Transfer ZSVDT1 into PGMVT1(.,.,YT1%MSVD).
  PGMVT1(KST:KPROF,1:NFLEVG,YT1%MSVD)=ZSVDT1(KST:KPROF,1:NFLEVG)

  ! * deallocate arrays (zvwvt1,zvwvt1s,zsvdt1).
  IF (ALLOCATED (ZVWVT1)) DEALLOCATE(ZVWVT1)
  IF (ALLOCATED (ZVWVT1S)) DEALLOCATE(ZVWVT1S)
  IF (ALLOCATED (ZSVDT1)) DEALLOCATE(ZSVDT1)

ENDIF

IF (LRDBBC) THEN
  ! * Diagnostic BBC in NH:
  IF (LRWSDLR.AND.LRWSDLR2) THEN
    DO JROF=KST,KPROF
      PGMVT1(JROF,NFLEVG,YT1%MSVD) = PGMVT1(JROF,NFLEVG,YT1%MSVD) &
       & - 0.5_JPRB*(ZDPHI9(JROF)+PB2(JROF,MSLB2DPHI1)) &
       & *(ZUST1(JROF)*ZRDLR1(JROF,NFLEVG,JP_RSAH)*ZOROGL_SR(JROF) &
       & + ZVST1(JROF)*ZRDLR1(JROF,NFLEVG,JP_RSAH)*ZOROGM_SR(JROF) &
       & - ZGWS9(JROF))-(ZDBBC9(JROF)+PB2(JROF,MSLB2DBBC1))
    ENDDO
  ELSEIF (LRWSDLR.AND..NOT.LRWSDLR2) THEN
    DO JROF=KST,KPROF
      PGMVT1(JROF,NFLEVG,YT1%MSVD) = PGMVT1(JROF,NFLEVG,YT1%MSVD) &
       & - 0.5_JPRB*(ZDPHI9(JROF)+PB2(JROF,MSLB2DPHI1)) &
       & *(ZUST1(JROF)*ZRDLR1(JROF,NFLEVG,JP_ASRH)*ZOROGL_SR(JROF) &
       & + ZVST1(JROF)*ZRDLR1(JROF,NFLEVG,JP_ASRH)*ZOROGM_SR(JROF) &
       & - ZGWS9(JROF))-(ZDBBC9(JROF)+PB2(JROF,MSLB2DBBC1))
    ENDDO
  ELSE
    DO JROF=KST,KPROF 
      PGMVT1(JROF,NFLEVG,YT1%MSVD) = PGMVT1(JROF,NFLEVG,YT1%MSVD) &
       & - 0.5_JPRB*(ZDPHI9(JROF)+PB2(JROF,MSLB2DPHI1)) &
       & * (ZUST1(JROF)*ZOROGL_SR(JROF)+ZVST1(JROF)*ZOROGM_SR(JROF) &
       & - ZGWS9(JROF))-(ZDBBC9(JROF)+PB2(JROF,MSLB2DBBC1))
    ENDDO
  ENDIF
ENDIF

IF(LGWADV.OR.LRDBBC) THEN
  ! * deallocate arrays (zorogl_sr,zorogm_sr,zust1,zvst1).
  IF (ALLOCATED(ZOROGL_SR)) DEALLOCATE(ZOROGL_SR)
  IF (ALLOCATED(ZOROGM_SR)) DEALLOCATE(ZOROGM_SR)
  IF (ALLOCATED(ZUST1)) DEALLOCATE(ZUST1)
  IF (ALLOCATED(ZVST1)) DEALLOCATE(ZVST1)
ENDIF

!        2.3.6 Add linear contributions interpolated at O if NGWADVSI=2
!              (some specific cases of NH + LGWADV only).

! In this case the linear contributions interpolated at O are added to
! the equations RHS after the conversion (gw) -> d4, but before the
! lagged physics and the specific treatment of term NHX done in CPGLAG.
! This is done only at the predictor step (only case where the terms added
! are non-zero).
! Not coded for the obsolescent option NVLAG=2.

! * Continuity equation:
IF (NVLAG == 3 .AND. NCURRENT_ITER == 0) THEN
  IF (LSLINLC2.AND. .NOT.(LVERTFE.AND..NOT.LSLINLC1) .AND.NGWADVSI==2) THEN
    ! Add the linear term, FD vertically integrated, to PB2.
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        PGMVT1S(JROF,YT1%MSP)=PGMVT1S(JROF,YT1%MSP) &
         & +ZVWEI(JROF,JLEV)*ZC9_SI(JROF,JLEV)
      ENDDO
    ENDDO
  ELSEIF (LSLINLC2.AND.(LVERTFE.AND..NOT.LSLINLC1) .AND.NGWADVSI==2) THEN
    ! Add the linear term, VFE vertically integrated, to PB2.
    DO JLEV=1,NFLEVG
      ZSPT1(KST:KPROF,JLEV)=ZVWEI(KST:KPROF,JLEV)*YRVETA%VFE_RDETAH(JLEV)&
       & *ZC9_SI(KST:KPROF,JLEV)
    ENDDO
    IF( LVFE_INTB )THEN
      DO JROF=KST,KPROF
        ZIN2(JROF,0)=0.0_JPRB
        ZIN2(JROF,1:NFLEVG)=ZSPT1(JROF,1:NFLEVG)
        ZIN2(JROF,NFLEVG+1)=0.0_JPRB
      ENDDO
      CALL VERINT(NPROMA,KST,KPROF,NFLEVG+2,NFLEVG+1,YRVFE%RINTBF11,ZIN2,ZSPTO,0)
    ELSE
      CALL VERINT(NPROMA,KST,KPROF,NFLEVG,NFLEVG+1,YRVFE%RINTE,ZSPT1,ZSPTO,0)
    ENDIF
    PGMVT1S(KST:KPROF,YT1%MSP)=PGMVT1S(KST:KPROF,YT1%MSP) &
     & +ZSPTO(KST:KPROF,NFLEVG+1)
  ENDIF
ENDIF

! * Momentum equation (should use the versions of ZPP,ZQQ not modified by
!   L2TLFF):
IF (NCURRENT_ITER == 0) THEN
  IF (LSLINL.AND.NGWADVSI==2) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        ZPP=ZP2(JROF,JLEV)
        ZQQ=ZQ2(JROF,JLEV)
        PGMVT1(JROF,JLEV,YT1%MU)=PGMVT1(JROF,JLEV,YT1%MU) &
         & +ZPP*ZGMV9_SI(JROF,JLEV,MGPGMV_U)+ZQQ*ZGMV9_SI(JROF,JLEV,MGPGMV_V)
        PGMVT1(JROF,JLEV,YT1%MV)=PGMVT1(JROF,JLEV,YT1%MV) &
         & -ZQQ*ZGMV9_SI(JROF,JLEV,MGPGMV_U)+ZPP*ZGMV9_SI(JROF,JLEV,MGPGMV_V)
      ENDDO
    ENDDO
    IF( ALLOCATED(ZP2) ) DEALLOCATE(ZP2)
    IF( ALLOCATED(ZQ2) ) DEALLOCATE(ZQ2)
  ENDIF
ENDIF

! * Temperature equation:
IF (NCURRENT_ITER == 0) THEN
  IF (LSLINL.AND.NGWADVSI==2) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        PGMVT1(JROF,JLEV,YT1%MT)=PGMVT1(JROF,JLEV,YT1%MT) &
         & +ZGMV9_SI(JROF,JLEV,MGPGMV_T)
      ENDDO
    ENDDO
  ENDIF
ENDIF

! * NH equations:
IF (NCURRENT_ITER == 0) THEN
  IF (LSLINL.AND.NGWADVSI==2) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KST,KPROF
        PGMVT1(JROF,JLEV,YT1%MSVD)=PGMVT1(JROF,JLEV,YT1%MSVD) &
         & +ZGMV9_SI(JROF,JLEV,MGPGMV_SVD)
        PGMVT1(JROF,JLEV,YT1%MSPD)=PGMVT1(JROF,JLEV,YT1%MSPD) &
         & +ZGMV9_SI(JROF,JLEV,MGPGMV_SPD)
      ENDDO
    ENDDO
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       4.    DEALLOCATIONS
!              -------------

IF( ALLOCATED(ZUP9) ) DEALLOCATE(ZUP9)
IF( ALLOCATED(ZVP9) ) DEALLOCATE(ZVP9)

IF (ALLOCATED (ZPREHYD1H)) DEALLOCATE (ZPREHYD1H)
IF (ALLOCATED (ZPREHYD1F)) DEALLOCATE (ZPREHYD1F)
IF (ALLOCATED (ZVCRS1))    DEALLOCATE (ZVCRS1)
IF (ALLOCATED (ZRDLR1))    DEALLOCATE (ZRDLR1)

IF (ALLOCATED (ZGMV9)) DEALLOCATE (ZGMV9)
IF (ALLOCATED (ZGMV9_SI)) DEALLOCATE (ZGMV9_SI)

IF ( ALLOCATED( ZGPPC ) ) DEALLOCATE(ZGPPC)

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('LAPINEB',1,ZHOOK_HANDLE)
END SUBROUTINE LAPINEB
