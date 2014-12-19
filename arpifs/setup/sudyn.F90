#ifdef VPP
!OCL SCALAR
#endif
SUBROUTINE SUDYN(KULOUT)

!------------------------------------------------------------------------------
!**** *SUDYN*   - Initialize constants and control for the dynamics

!     Purpose.
!     --------
!           Initialize YOMDYN, the common that controls the
!           dynamics of the model. Initialize semi-implicit
!           including computation of vertical structure matrix.
!           Also computes vertical modes .
!**   Interface.
!     ----------
!        *CALL* *SUDYN(KULOUT)

!        Explicit arguments :
!        --------------------
!        KULOUT : Logical unit for the output

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Called by SU0YOMB.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-10-15

! Modifications
! -------------
!   R. El Khatib : 03-01-14 Remove fullpos aspects (see pos.F90)
!   R. El Khatib : 03-04-17 Use MAXVAL
!   F. Vana      : 03-08-25 setup of YOMSLD
!   M.Hamrud : 03-04-03 GFL
!   C. Fischer: 03-08-19 allocate t9 gfl for predictor/corrector
!    (used to save t0 initial data while processing the corrector step)
!   R. El Khatib : 03-04-17 Use MAXVAL
!   C. Moussy : 03-10-01 LDCOUPLING argument in SET_GFL_ATTR calls 
!   P.BENARD : 03-10-08 New set-up for horiz. diffusions
!   01-Oct-2003 M. Hamrud           CY28 Cleaning
!   05-Mar-2003 Y. Bouteloup        New variables Snow, Rain, Graupel and TKE
!   17-Oct-2003 M. Tudor            add YCPF and YSPF to GFL
!      Dec-2003 K.Yessad            cleaning of horizontal diffusion
!      Dec-2003 K.Yessad            LSIDG moved into YOMDYN.
!      Dec-2003 F. Vana, K. YESSAD  rewriting the SLHD diffusion.
!      Feb-2004 K. Yessad           Monotonic SL interpolations become defaults
!   10-Jun-2004 J. Masek            NH cleaning (LPC_NOTR, LFULLIMP)
!   07-Jul-2004 K. Yessad
!    - Bound the increase of hor diffusion in the upper stratosphere.
!    - LPC_XIDT now in YOMDYN/SUDYN, computed from XIDT.
!    - LSLHD with monotonic interpolations.
!   R. El Khatib : 04-09-30 : No SL features for YCPF/YSPF (diagnostic fields !)
!   M.Hortal      01-Dec-2003 LSVTSM: Stratospheric vertical velocity smoothed
!   March 2005 A. Untch : Aerosols in GFL 
!   April 2005 J. Flemming : Aerosols replaced with GRG in GFL
!   Y. SEITY : 04-11-16 Add new GFL for AROME (SRC)
!   29-Nov-2004 F. Vana  - new setup for diffusions (SLHD and spec)
!                        - new setup for GFL interpolation
!   15-Feb-2005 F. Vana  - Split of the global LSLHD key + 2D spline interp.
!   20-Feb-2005 J. Vivoda  3TL Eul PC scheme, GWADV scheme for PC_FULL
!   15-Sep-2005 F. Vana  - defaults for SLHD
!   K. Yessad (Aug 2005): computation of RKRF now in SURAYFRIC.
!   K. Yessad (Aug 2005): computation of RCORDI... now in SURCORDI.
!   K. Yessad (Aug 2005): SUELDYNB and SUEHDF now called in SUDYN.
!   K. Yessad (Aug 2005): SUALDYNB and SUHDF called only if LELAM=F.
!   12-Oct-2005 Y. Bouteloup : Initialisation of NCOMP_CVGQ
!   K. Yessad (Jan 2006): Set default LREPHD to F (consistency with cy29t2_op2)
!   M. Jidane 13-04-2006 : CY31 (add LDRY_ECMWF : R with or without q varaibles)
!   JJMorcrette 20060512 GEMS variables in cy31
!   B. Sass introduce HIRLAM field YQVA
!   F. Vana 08-Jun-2006 - proper SLHD setup for stretched geometry
!   20-Mar-2006 A. Alias - introduction of YSDSAT and YCVV
!   K. Yessad 15-May-2006: memory optimisations for stretched geometry
!   03-Jul-2006 S. Ivatek-Sahdan: set default LDRY_ECMWF=F for arp/ald
!   F. Bouyssel, F. Vana 30-Oct-2006 - change SLHD setup for stretched geometry
!   25-Jul-2006 A. Alias - bugfix in CSLINT setup of YSDSAT and YCVV
!   29-Sep-2006 M. Bellus: Add prognostic convection variables (ALARO-0)
!   31-Jan-2007 K. Yessad: Modularisation (GFL attributes) and big cleaning.
!   07-Mar-2007 K. Yessad: Remove LREPHD and LVERAVE_HLUV.
!   28-Aug-2007 F. Vana: Remove LRSPLINE_[x] and better setup for supp. diff.
!   K. Yessad Aug-2007: allow to relax the C1 constraint (NDLNPR=0) in NH
!   M. Drusch     22-Jan-2007 introduce nconf 302
!   J. Vivoda and K. Yessad Oct-2007: VFE for NH model
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   30-Jun-2008 J. Masek   New SLHD interpolators.
!   01-Jun-2008 F. Vana: Timestep check (to recycle SUTSTEP)
!   K. Yessad (Sep 2008): prune enhanced diffusion (lfrein), remove lpc_xidt.
!   F. Vana  13-Jan-2008: corrected setup for SLHD (including TL/AD)
!   K. Yessad (Aug 2009): prune some unused obsolete options.
!   F. Vana  16-Oct-2009: option NSPLTHOI + new SLHD triggering by D2
!   K. Yessad (Nov 2009): prune lpc_old.
!   I. Santos, I. Martinez (Mar 2010): Variable map factor for RTM.
!   K. Yessad (Jan 2011): introduce INTDYN_MOD structures; add RPRES_SVTSM.
!   F. Vana  22-Feb-2011: 3D turbulence, (MF) physical tendencies diff, N[X]LAG=4
!   G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TGSGEOM
!   K. Yessad (Nov 2011): various contributions, code reordering, printings reordering.
!   M. Fisher   7-March-2012 Move SIBI out of Jb (to allow late Jb setup)
!   K. Yessad (Jul 2012): calls to SUSTA and SUSTADLR moved in SU0YOMB.
!   F. Vana    15-March-2013: Revisited diffusion setup for LECMWF=T
!   K. Yessad (Sep 2013): Some checkings and printings about YOMDYNA SLHD variables moved in SUDYNA.
!   J. Vivoda (Oct 2013): VFE-NH
!   2013-11, J. Masek: Conversion of ACRANEB2 thermal intermittent
!                      frequency NTHRAYFR from hours to timesteps.
!   K. Yessad (July 2013): Allocation of FTHSOR moved in SUSC2B.
!   T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!   K. Yessad (Oct 2013): allow NESC without ICI-PC scheme.
!   K. Yessad (Oct 2013): use LSETTLSV instead of LSETTLST for vertical SL displacement.
! End Modifications
!-------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMPHY   , ONLY : YRPHY
USE YOMARPHY , ONLY : YRARPHY
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMVERT  , ONLY : YRVAB
USE YOMGEM   , ONLY : YRGEM
USE YOMGSGEOM, ONLY : YRGSGEOM_NB
USE YOMLUN   , ONLY : NULNAM
USE YOMCT0   , ONLY : LR2D, NCONF, LSLAG, LTWOTL, LNHDYN, LELAM, NSTOP, LRUBC, LVERCOR, &
 & LPC_NESC, LSLPHY, LPC_NESCT, LPC_NESCV, LPC_FULL, N2DINI, LPC_CHEAP, LECMWF
USE YOMDYNA  , ONLY : LSLHD, LSLHD_STATIC, LGWADV, LSLHD_W, LSLHD_SVD, LNH_PDVD, &
 & LRWSDLW, LRWSDLR, SLHDKMIN, SLHDKMAX, LSLHD_OLD, SLHDEPSH, L3DTURB, LSLHD_T, NDLNPR
USE YOMDYN   , ONLY : YRDYN
USE YOMCST   , ONLY : RD
USE YOMINI   , ONLY : LDFI
USE YOMCVER  , ONLY : LVERTFE, LRNHC1
USE YOMPONG  , ONLY : NSPONGE
USE TRAJECTORY_MOD, ONLY: TSTEP_TRAJ, NSMAX_TRAJ, NSMAX_BACKGR00, NSMAX_BACKGR01, &
 & NSMAX_BACKGR02, NSMAX_BACKGR03
USE YOM_YGFL , ONLY : YGFL
USE YOEWCOU  , ONLY : LWCOU
USE YOMLDDH  , ONLY : LSDDH, LRSLDDH
USE TESTVAR_MIX,ONLY: SETUP_TESTVAR
USE INTDYNSL_MOD, ONLY : SUINTDYNSL
USE YEMDYN   , ONLY : YREDYN

!     ------------------------------------------------------------------
IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 

!     ------------------------------------------------------------------

LOGICAL :: LL2TLFFX_NOVC
LOGICAL :: LL2TLFFX_VC
LOGICAL :: LL2TLFFX
LOGICAL :: LLSTRSG ! .T. => spherical stretched geometry.
LOGICAL :: LLCOMPUTE_CVGQ
LOGICAL :: LLNH_NOC1

REAL(KIND=JPRB) :: ZEPS, ZSLHDP1, ZSLHDP3, ZLXY, ZSTPHR, ZTSTEP, ZNOTUSED
REAL(KIND=JPRB) :: SLHDD00

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

REAL(KIND=JPRB), POINTER  :: REPS1, REPS2, REPSP1, REPSM1, REPSM2, &
 & HDIRVOR, HDIRDIV, HDIRT, HDIRQ, HDIRO3, HDIRPD, HDIRVD, HDIRSP, &
 & BETADT, XIDT, REFGEO, RW2TLFF, SIPR, SITR, SITRA, SITRUB, SIPRUB, &
 & RRDXTAU, RDAMPVOR, RDAMPDIV, RDAMPT, RDAMPQ, RDAMPO3, RDAMPPD, RDAMPVD, &
 & RDAMPSP, REXPDH, FRANDH, SLEVDH, SLEVDH1, SLEVDH2, SLEVDH3, VNORM, &
 & VMAX1, VMAX2, VESL, RCMSLP0, RTEMRB, VETAON, VETAOX, VCPR, VCTR, VCAK, &
 & SLHDA0, SLHDB, SLHDDIV, SLHDRATDDIV, SLHDHOR, REXPDHS, SLEVDHS, SLEVDHS1, &
 & SLEVDHS2, RDAMPDIVS, SDRED, RDAMPVORS, RDAMPVDS, RRFZ1, RRFPLM, RRFTAU, &
 & RPRES_SVTSM, RPROFHDBT, RPROFHDTP, RPROFHDMX, RPROFHDEX, RCLSTRESS,RCLPOLE

INTEGER(KIND=JPIM), POINTER :: NVLAG, NITMP, NWLAG, NTLAG, NSPDLAG, &
 & NSVDLAG, NSPLTHOI, NSITER, NSREFDH, NCOMP_CVGQ, NITERHELM, NPROFILEHD, &
 & NDIFFACT, NVSEPC, NVSEPL

!LOGICAL, POINTER :: LADVF, LIMPF, LSETTLST, LSETTLSV, LSETTLS, LELTRA, LNEWHD, &
! & LQMW, LQMHW, LQMT, LQMHT, LQMP, LQMHP, LQMPD, LQMHPD, LQMVD, LQMHVD,  LADVFW, &
! & LDRY_ECMWF, LRHDI_LASTITERPC, LSVTSM, LRDISPE_EC, LHDIFFM

LOGICAL, POINTER :: LADVF, LIMPF, LSETTLST, LSETTLSV, LSETTLS, LELTRA, LNEWHD, &
 & LQMW, LQMHW, LQMT, LQMHT, LQMP, LQMHP, LQMPD, LQMHPD, LQMVD, LQMHVD,  LADVFW, &
 & LDRY_ECMWF, LRHDI_LASTITERPC, LSVTSM, LRDISPE_EC, LHDIFFM, LGPSTRESS, &
 & LMASDRY, LMASCOR
#include "namdyn.nam.h"

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "posnam.intfb.h"
#include "sualdynb.intfb.h"
#include "suehdf.intfb.h"
#include "suedyn.intfb.h"
#include "sueldynb.intfb.h"
#include "suhdf.intfb.h"
#include "suhdf_ec.intfb.h"
#include "suhdf2.intfb.h"
#include "suhdir.intfb.h"
#include "suhdu.intfb.h"
#include "suheg.intfb.h"
#include "sunhsi.intfb.h"
#include "sunhsi_testconv.intfb.h"
#include "surcordi.intfb.h"
#include "surayfric.intfb.h"
#include "susi.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUDYN',0,ZHOOK_HANDLE)
ASSOCIATE(LMPA=>YRARPHY%LMPA, &
 & NSMAX=>YRDIM%NSMAX, &
 & NSTTYP=>YRGEM%NSTTYP, SLHDP=>YRGEM%SLHDP, RNLGINC=>YRGEM%RNLGINC, &
 & RSTRET=>YRGEM%RSTRET, NGPTOT=>YRGEM%NGPTOT, &
 & LSLINL=>YRDYN%LSLINL, HRDIRSP=>YRDYN%HRDIRSP, RDAMPHDS=>YRDYN%RDAMPHDS, &
 & HRDIRVOR=>YRDYN%HRDIRVOR, HDSRVD=>YRDYN%HDSRVD, LSIDG=>YRDYN%LSIDG, &
 & LSLINLC1=>YRDYN%LSLINLC1, HRDSRVOR=>YRDYN%HRDSRVOR, LSLINLC2=>YRDYN%LSLINLC2, &
 & SITIME=>YRDYN%SITIME, LSTRHD=>YRDYN%LSTRHD, HRDSRDIV=>YRDYN%HRDSRDIV, &
 & HDSRVOR=>YRDYN%HDSRVOR, GMASSI=>YRDYN%GMASSI, HRDIRDIV=>YRDYN%HRDIRDIV, &
 & SIRPRG=>YRDYN%SIRPRG, NCURRENT_ITER=>YRDYN%NCURRENT_ITER, &
 & SIRPRN=>YRDYN%SIRPRN, HRDIRO3=>YRDYN%HRDIRO3, TSTEP=>YRDYN%TSTEP, &
 & HRDIRQ=>YRDYN%HRDIRQ, L2TLFF=>YRDYN%L2TLFF, NSLDIMK=>YRDYN%NSLDIMK, &
 & SIVP=>YRDYN%SIVP, HRDIRT=>YRDYN%HRDIRT, HRDSRVD=>YRDYN%HRDSRVD, &
 & HRDIRVD=>YRDYN%HRDIRVD, RBT=>YRDYN%RBT, HRDIRPD=>YRDYN%HRDIRPD, &
 & RBTS2=>YRDYN%RBTS2, NRUBC=>YRDYN%NRUBC, HDTIME_STRHD=>YRDYN%HDTIME_STRHD, &
 & HDSRDIV=>YRDYN%HDSRDIV, TDT=>YRDYN%TDT, &
 & YQ=>YGFL%YQ, YCVGQ=>YGFL%YCVGQ, YQ_NL=>YGFL%YQ_NL, &
 & LESIDG=>YREDYN%LESIDG, &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & NSORAYFR=>YRPHY%NSORAYFR, NRAY=>YRPHY%NRAY, NTHRAYFR=>YRPHY%NTHRAYFR, &
 & LMPHYS=>YRPHY%LMPHYS)
!     ------------------------------------------------------------------

! Associate pointers for variables in namelist

REPS1            => YRDYN%REPS1
REPS2            => YRDYN%REPS2
REPSP1           => YRDYN%REPSP1
REPSM1           => YRDYN%REPSM1
REPSM2           => YRDYN%REPSM2
HDIRVOR          => YRDYN%HDIRVOR
HDIRDIV          => YRDYN%HDIRDIV
HDIRT            => YRDYN%HDIRT
HDIRQ            => YRDYN%HDIRQ
HDIRO3           => YRDYN%HDIRO3
HDIRPD           => YRDYN%HDIRPD
HDIRVD           => YRDYN%HDIRVD
HDIRSP           => YRDYN%HDIRSP
BETADT           => YRDYN%BETADT
XIDT             => YRDYN%XIDT
REFGEO           => YRDYN%REFGEO
RW2TLFF          => YRDYN%RW2TLFF
SIPR             => YRDYN%SIPR
SITR             => YRDYN%SITR
SITRA            => YRDYN%SITRA
SITRUB           => YRDYN%SITRUB
SIPRUB           => YRDYN%SIPRUB
RRDXTAU          => YRDYN%RRDXTAU
RDAMPVOR         => YRDYN%RDAMPVOR
RDAMPDIV         => YRDYN%RDAMPDIV
RDAMPT           => YRDYN%RDAMPT
RDAMPQ           => YRDYN%RDAMPQ
RDAMPO3          => YRDYN%RDAMPO3
RDAMPPD          => YRDYN%RDAMPPD
RDAMPVD          => YRDYN%RDAMPVD
RDAMPSP          => YRDYN%RDAMPSP
REXPDH           => YRDYN%REXPDH
FRANDH           => YRDYN%FRANDH
SLEVDH           => YRDYN%SLEVDH
SLEVDH1          => YRDYN%SLEVDH1
SLEVDH2          => YRDYN%SLEVDH2
SLEVDH3          => YRDYN%SLEVDH3
VNORM            => YRDYN%VNORM
VMAX1            => YRDYN%VMAX1
VMAX2            => YRDYN%VMAX2
VESL             => YRDYN%VESL
RCMSLP0          => YRDYN%RCMSLP0
RTEMRB           => YRDYN%RTEMRB
VETAON           => YRDYN%VETAON
VETAOX           => YRDYN%VETAOX
VCPR             => YRDYN%VCPR
VCTR             => YRDYN%VCTR
VCAK             => YRDYN%VCAK
SLHDA0           => YRDYN%SLHDA0
SLHDB            => YRDYN%SLHDB
SLHDDIV          => YRDYN%SLHDDIV
SLHDRATDDIV      => YRDYN%SLHDRATDDIV
SLHDHOR          => YRDYN%SLHDHOR
REXPDHS          => YRDYN%REXPDHS
SLEVDHS          => YRDYN%SLEVDHS
SLEVDHS1         => YRDYN%SLEVDHS1
SLEVDHS2         => YRDYN%SLEVDHS2
RDAMPDIVS        => YRDYN%RDAMPDIVS
SDRED            => YRDYN%SDRED
RDAMPVORS        => YRDYN%RDAMPVORS
RDAMPVDS         => YRDYN%RDAMPVDS
RRFZ1            => YRDYN%RRFZ1
RRFPLM           => YRDYN%RRFPLM
RRFTAU           => YRDYN%RRFTAU
RPRES_SVTSM      => YRDYN%RPRES_SVTSM
RPROFHDBT        => YRDYN%RPROFHDBT
RPROFHDTP        => YRDYN%RPROFHDTP
RPROFHDMX        => YRDYN%RPROFHDMX
RPROFHDEX        => YRDYN%RPROFHDEX
RCLSTRESS        => YRDYN%RCLSTRESS
RCLPOLE          => YRDYN%RCLPOLE
NVLAG            => YRDYN%NVLAG
NITMP            => YRDYN%NITMP
NWLAG            => YRDYN%NWLAG
NTLAG            => YRDYN%NTLAG
NSPDLAG          => YRDYN%NSPDLAG
NSVDLAG          => YRDYN%NSVDLAG
NSPLTHOI         => YRDYN%NSPLTHOI
NSITER           => YRDYN%NSITER
NSREFDH          => YRDYN%NSREFDH
NCOMP_CVGQ       => YRDYN%NCOMP_CVGQ
NITERHELM        => YRDYN%NITERHELM
NPROFILEHD       => YRDYN%NPROFILEHD
NDIFFACT         => YRDYN%NDIFFACT
NVSEPC           => YRDYN%NVSEPC
NVSEPL           => YRDYN%NVSEPL
LIMPF            => YRDYN%LIMPF
LADVF            => YRDYN%LADVF
LSETTLST         => YRDYN%LSETTLST
LSETTLSV         => YRDYN%LSETTLSV
LSETTLS          => YRDYN%LSETTLS
LELTRA           => YRDYN%LELTRA
LNEWHD           => YRDYN%LNEWHD
LQMW             => YRDYN%LQMW
LQMHW            => YRDYN%LQMHW
LQMT             => YRDYN%LQMT
LQMHT            => YRDYN%LQMHT
LQMP             => YRDYN%LQMP
LQMHP            => YRDYN%LQMHP
LQMPD            => YRDYN%LQMPD
LQMHPD           => YRDYN%LQMHPD
LQMVD            => YRDYN%LQMVD
LQMHVD           => YRDYN%LQMHVD
LADVFW           => YRDYN%LADVFW
LDRY_ECMWF       => YRDYN%LDRY_ECMWF
LRHDI_LASTITERPC => YRDYN%LRHDI_LASTITERPC
LSVTSM           => YRDYN%LSVTSM
LRDISPE_EC       => YRDYN%LRDISPE_EC
LHDIFFM          => YRDYN%LHDIFFM
LGPSTRESS        => YRDYN%LGPSTRESS
LMASDRY          => YRDYN%LMASDRY
LMASCOR          => YRDYN%LMASCOR


!     ------------------------------------------------------------------

!*       1.    Set default values.
!              -------------------

ZNOTUSED=-9999._JPRB

!*       1.01  Time step.

TSTEP_TRAJ=-1._JPRB  ! TSTEP can still be modified

!*       1.02  Truncation for trajectory and background.

NSMAX_TRAJ=NSMAX
NSMAX_BACKGR00=NSMAX
NSMAX_BACKGR01=NSMAX
NSMAX_BACKGR02=NSMAX
NSMAX_BACKGR03=NSMAX

!*       1.03  Temporal filter.

IF(LECMWF) THEN
  REPS1=.1_JPRB
  REPS2=.1_JPRB
  REPSP1=.1_JPRB
  REPSM1=.1_JPRB
  REPSM2=.1_JPRB
ELSE
  IF (LSLAG.AND.LTWOTL) THEN
    REPS1=0._JPRB
    REPS2=0._JPRB
    REPSP1=0._JPRB
    REPSM1=0._JPRB
    REPSM2=0._JPRB
  ELSE
    REPS1=.05_JPRB
    REPS2=.05_JPRB
    REPSP1=.05_JPRB
    REPSM1=.05_JPRB
    REPSM2=.05_JPRB
  ENDIF
ENDIF

!*       1.04a Spectral horizontal diffusion.

IF(LECMWF) THEN
  LNEWHD=.FALSE.
  REXPDH=4._JPRB
  FRANDH=0._JPRB
  RRDXTAU=57.32_JPRB
  RDAMPDIV= 1._JPRB
  RDAMPVOR= 1._JPRB
  RDAMPT=1._JPRB
  RDAMPQ=1._JPRB
  RDAMPSP=0._JPRB
  RDAMPO3=0._JPRB
  RDAMPVD=1._JPRB
  RDAMPPD=1._JPRB
  IF(.NOT.LSLAG) THEN
    RRDXTAU=143.3_JPRB
    RDAMPVOR=2.5_JPRB
    RDAMPT  =2.5_JPRB
    RDAMPQ  =2.5_JPRB
  ENDIF
  NPROFILEHD=1
  LRDISPE_EC=.TRUE.
ELSE
  LNEWHD=.FALSE.
  REXPDH=4._JPRB
  FRANDH=0._JPRB
  RRDXTAU=123._JPRB
  RDAMPDIV= 1._JPRB
  RDAMPVOR= 5._JPRB
  RDAMPT=5._JPRB
  RDAMPQ=5._JPRB
  RDAMPSP=0._JPRB
  RDAMPO3=0._JPRB
  IF(LNHDYN) THEN
    RDAMPVD=1._JPRB
    RDAMPPD=5._JPRB
  ELSE
    RDAMPVD=0._JPRB
    RDAMPPD=0._JPRB
  ENDIF
  NPROFILEHD=3
  LRDISPE_EC=.FALSE.
ENDIF

! Security for new HD setting through namelist 
HDIRVOR= ZNOTUSED
HDIRDIV= ZNOTUSED
HDIRT  = ZNOTUSED
HDIRQ  = ZNOTUSED
HDIRO3 = ZNOTUSED
HDIRSP = ZNOTUSED
HDIRPD = ZNOTUSED
HDIRVD = ZNOTUSED

SLEVDH=1._JPRB
SLEVDH1=0.05_JPRB
SLEVDH2=0.005_JPRB
SLEVDH3=100._JPRB/YRVAB%VP00 ! to be tuned later.
NSREFDH=NSMAX

! RPROFHDBT to RPROFHDEX are used only if NPROFILEHD=2
RPROFHDBT=10000._JPRB
RPROFHDTP=100._JPRB
RPROFHDMX=10000._JPRB
RPROFHDEX=1.0_JPRB

!*       1.04b Semi Lagrangian diffusion (SLHD)

! * RDAMP[X]S:
RDAMPDIVS= 0._JPRB
RDAMPVORS= 0._JPRB
RDAMPVDS = 0._JPRB
RDAMPHDS = 1._JPRB
IF(LSLHD_W .OR. LSLHD_SVD) RDAMPHDS= 1.5_JPRB - RNLGINC * 0.5_JPRB
IF(LSLHD_W) THEN
  RDAMPDIVS= 1._JPRB
  RDAMPVORS= 5._JPRB
ENDIF
IF(LSLHD_SVD) RDAMPVDS = 15._JPRB

! * Reset RDAMPQ to zero if SLHD is applied on moisture.
IF(YQ_NL%LSLHD) RDAMPQ= 0._JPRB

! * Other quantities:
SLHDA0  =  0.25_JPRB
SLHDB   =  4.0_JPRB
SLHDDIV =  0.0_JPRB
SLHDRATDDIV = 1.0_JPRB
SLHDHOR     = 0._JPRB
REXPDHS =  6.0_JPRB
SLEVDHS=0.25_JPRB
SLEVDHS1=0.05_JPRB
SLEVDHS2=0.005_JPRB
SDRED=1._JPRB
IF (LSLHD.AND.(.NOT.LSLHD_W).AND.(.NOT.LSLHD_T).AND.(.NOT.LSLHD_SVD)) SDRED=0._JPRB

! The following ones are local in SUDYN and are also present in NAMDYN.
ZSLHDP1 = 1.7_JPRB
ZSLHDP3 = 0.6_JPRB
SLHDD00 = 0.000065_JPRB

!*       1.04c Set default horizontal diffusion coefficients for ECMWF
!              (If LNEWHD=T is set by namelist, the setup will be
!               relaunched second time. At this level LNEWHD is always F.)
IF (LECMWF.AND.(.NOT.LNEWHD)) CALL SUHDIR

!*       1.04d Diffusion

IF(LECMWF) THEN
  LHDIFFM=.TRUE.
  NDIFFACT=6
  LGPSTRESS=.FALSE.
  RCLSTRESS=1.0_JPRB
  RCLPOLE=0.99_JPRB
ELSE
  ! Not used for the time being at MF
  LHDIFFM=.FALSE.
  NDIFFACT=6
  LGPSTRESS=.FALSE.
  RCLSTRESS=1.0_JPRB
  RCLPOLE=0.99_JPRB
ENDIF

!*       1.07  Dynamical quantities:
!         - SI scheme: BETADT,REFGEO,SIPR,SITR,SITRA,NITERHELM
!         - Coriolis term: LADVF,LIMPF
!         - Advec scheme, SL traj: LELTRA,RW2TLFF,LSETTLST,LSETTLSV,LSETTLS,NITMP,
!           RCMSLP0,LSVTSM
!         - Uncentering: XIDT,VESL
!         - Discretisation of eqns in SL scheme: N[X]LAG

REFGEO=100000._JPRB

BETADT=1._JPRB

IF (LECMWF) THEN
  IF (LR2D) THEN
    XIDT=0.0_JPRB
    LELTRA=.FALSE.
    LADVF=.FALSE.
    RW2TLFF=0.0_JPRB
    LIMPF=.TRUE.
    LSETTLST=LTWOTL
    LSETTLSV=LTWOTL
    LSETTLS=LTWOTL
    NITMP=2
  ELSE
    XIDT=0.05_JPRB
    LELTRA=.FALSE.
    RW2TLFF=1.0_JPRB
    LSETTLST=LTWOTL
    LSETTLSV=LTWOTL
    LSETTLS=LTWOTL
    IF(LSLAG.AND.LTWOTL) THEN
      LIMPF=.TRUE.
      LADVF=.FALSE.
    ELSE
      LIMPF=.FALSE.
      LADVF=.TRUE.
    ENDIF
    IF ((LSETTLST.OR.LSETTLSV).AND.(NCONF == 1.OR.NCONF == 302)) THEN
      NITMP=3
    ELSE
      NITMP=2
    ENDIF
  ENDIF
  VESL=0._JPRB
  IF (LSLAG) THEN
    RCMSLP0=1._JPRB
  ELSE
    RCMSLP0=0._JPRB
  ENDIF
  IF (LNHDYN) THEN
    IF (LSLAG.AND.LTWOTL) THEN
      ! * for models with top in the mesosphere (above 1hPa)
      IF (0.5_JPRB*YRVAB%VAH(1) < 100.0_JPRB.OR.LVERTFE) THEN
        SITR=350._JPRB
      ELSE
        SITR=300._JPRB
      ENDIF
    ELSE
      SITR=300._JPRB
    ENDIF
    SIPR=85000._JPRB
    SITRA=100._JPRB
    XIDT=0._JPRB
  ELSE
    IF (LSLAG.AND.LTWOTL) THEN
      ! * for models with top in the mesosphere (above 1hPa)
      IF (0.5_JPRB*YRVAB%VAH(1) < 100.0_JPRB.OR.LVERTFE) THEN
        SITR=350._JPRB
        SIPR=100000._JPRB
        XIDT=0._JPRB
      ELSE
        SITR=300._JPRB
        SIPR=100000._JPRB
      ENDIF
    ELSE
      SITR=300._JPRB
      SIPR=80000._JPRB
    ENDIF
    ! ky: SITRA is not used in this case.
    SITRA=SITR
  ENDIF
ELSE
  LIMPF=.FALSE.
  LELTRA=.FALSE.
  IF (LSLAG.AND.LTWOTL.AND.(.NOT.LR2D)) THEN
    ! * SL2TL scheme, 3D model.
    LADVF=.TRUE.
    RW2TLFF=1._JPRB
    LSETTLST=.TRUE.
    LSETTLSV=.TRUE.
    LSETTLS=.TRUE.
    NITMP=3
    RCMSLP0=1._JPRB
    XIDT=0.05_JPRB
    VESL=0._JPRB
    SITR=300._JPRB
    SITRA=50._JPRB
    SIPR=100000._JPRB
  ELSEIF (LSLAG.AND.LTWOTL.AND.LR2D) THEN
    ! * SL2TL scheme, 2D model.
    LADVF=.TRUE.
    RW2TLFF=0._JPRB
    LSETTLST=.TRUE.
    LSETTLSV=.TRUE. ! not used in 2D models
    LSETTLS=.TRUE.
    NITMP=3
    RCMSLP0=1._JPRB
    XIDT=0._JPRB
    VESL=0.1_JPRB
    SITR=350._JPRB
    ! ky: SITRA is not used in this case.
    SITRA=SITR
    SIPR=100000._JPRB
  ELSEIF (LSLAG.AND.(.NOT.LTWOTL)) THEN
    ! * SL3TL scheme.
    LADVF=.FALSE.
    RW2TLFF=0._JPRB
    LSETTLST=.FALSE.
    LSETTLSV=.FALSE.
    LSETTLS=.FALSE.
    NITMP=3
    RCMSLP0=1._JPRB
    XIDT=0._JPRB
    VESL=0.1_JPRB
    SITR=350._JPRB
    SITRA=100._JPRB
    SIPR=100000._JPRB
  ELSE
    ! * Eulerian scheme.
    LADVF=.FALSE.
    RW2TLFF=0._JPRB
    LSETTLST=.FALSE.
    LSETTLSV=.FALSE.
    LSETTLS=.FALSE.
    NITMP=0
    RCMSLP0=0._JPRB
    XIDT=0._JPRB
    VESL=0._JPRB
    SITR=300._JPRB
    SITRA=100._JPRB
    SIPR=80000._JPRB
  ENDIF
ENDIF

NVLAG=3
NTLAG=3
NWLAG=3
NSPDLAG=3
NSVDLAG=3

NSPLTHOI=0

! * Smoothing of the vertical velocity in the trajectory computation 
!   in pure pressure levels.

LSVTSM=.FALSE.

RPRES_SVTSM=1.01325_JPRB

NITERHELM=0

!*       1.08  Semi-Lagrangian interpolators for GMV and GMVS variables.
!              - Quasi-monotonic interpolations: LQM[X], LQMH[X].

IF (LSLAG.AND.(NCONF == 1.OR.NCONF == 302)) THEN
  LQMHW = .TRUE.
  LQMHT = .TRUE.
  LQMP  = .TRUE.
ELSEIF ((.NOT.LECMWF).AND.LSLAG.AND.NCONF == 131) THEN
  LQMHW = .TRUE.
  LQMHT = .TRUE.
  LQMP  = .TRUE.
ELSE
  LQMHW = .FALSE.
  LQMHT = .FALSE.
  LQMP  = .FALSE.
ENDIF

LQMW  = .FALSE.
LQMT  = .FALSE.
LQMHP = .FALSE.
LQMPD = .FALSE.
LQMHPD= .FALSE.
LQMVD = .FALSE.
LQMHVD= .FALSE.


!*       1.09  ICI (PC) schemes.

NCURRENT_ITER=0
NSITER=0
LRHDI_LASTITERPC=.TRUE.

!*       1.10  Control the length of the SL trajectory.

IF(NFLEVG >= 91) THEN
  VMAX1=250._JPRB
  VMAX2=400._JPRB
ELSE
  VMAX1=220._JPRB
  VMAX2=320._JPRB
ENDIF

VETAON=1.0_JPRB
VETAOX=1.0_JPRB

!*       1.11  NH model specific options.

NRUBC=0
IF (LRUBC) THEN
  RTEMRB=280._JPRB
  SITRUB=0._JPRB
  SIPRUB=0._JPRB
  NRUBC=1
ENDIF

!*       1.12  Deep-layer equation model.

VCPR=YRVAB%VP00
IF (LVERCOR) THEN
  VCAK=1._JPRB
  VCTR=288.15_JPRB
  LADVFW=(LADVF.OR.LIMPF)
ELSEIF (LRWSDLW.AND.(.NOT.LRWSDLR)) THEN
  VCAK=0._JPRB
  VCTR=0._JPRB
  LADVFW=.FALSE.
ELSEIF (LRWSDLW.AND.LRWSDLR) THEN
  VCAK=0._JPRB
  VCTR=0._JPRB
  LADVFW=(LADVF.OR.LIMPF)
ELSEIF ((.NOT.LRWSDLW).AND.LRWSDLR) THEN
  VCAK=0._JPRB
  VCTR=0._JPRB
  LADVFW=.FALSE.
ELSE
  VCAK=0._JPRB
  VCTR=0._JPRB
  LADVFW=.FALSE.
ENDIF

!*       1.14  Initial values for safe vertical separation for updates
!              (vectorization of adjoint semi-Lagrangian scheme).

NVSEPC=4
NVSEPL=2

!*       1.15  Computation of moisture convergence CVGQ.

! Initialisation of NCOMP_CVGQ : switch for computation of Moisture Convergence 
! for french deep convection scheme
!   0 ==> YQ must be spectral and derivative are used 
!   1 ==> YQ unspecified and YCVGQ spectral 
!   2 ==> YQ unspecified and YCVGQ grid point, SL computation are performed
NCOMP_CVGQ=0

!*       1.16  Miscellaneous quantities.

LMASCOR = .FALSE.
LMASDRY = .FALSE.
GMASSI  = 0.0_JPRB
IF (LECMWF) THEN
  LDRY_ECMWF=.TRUE.
  VNORM = 0.04_JPRB
ELSE
  LDRY_ECMWF=.FALSE.
  VNORM = 1._JPRB  
ENDIF

!*       1.18  Rayleigh friction (if active)

!  Defaults still same as 36r1, to be revised later.
!  Suggested values: RRFZ1=68, RRFPLM=100

RRFZ1=61._JPRB
RRFPLM=990._JPRB
RRFTAU=3._JPRB*86400._JPRB

!     ------------------------------------------------------------------

!*       2.    Modify default values.
!              ----------------------

!        2.1   Read namelist.

CALL POSNAM(NULNAM,'NAMDYN')
READ(NULNAM,NAMDYN)

!        2.2   Overwrite namelist with command line arguments

IF (LELAM) THEN
  CALL SUEDYN
ELSE
  LESIDG=.FALSE.
ENDIF

!     ------------------------------------------------------------------

!*       3.    Reset variables and test.
!              -------------------------

!*       3.01  Timestep and truncation (model, traj, background).

! This should go in suvar but it seems that
! TSTEP is not known yet when suvar is called...

IF (TSTEP_TRAJ<0) TSTEP_TRAJ=TSTEP

WRITE(KULOUT,*)'SUDYN: TSTEP_TRAJ,TSTEP=',TSTEP_TRAJ,TSTEP
IF (TSTEP /= 0._JPRB) THEN
  IF (MOD(TSTEP_TRAJ,TSTEP)/=0) &
   & CALL ABOR1('SUDYN: TSTEP_TRAJ has to be a multiple of TSTEP')  
ENDIF
WRITE(KULOUT,*)'SUDYN: NSMAX_TRAJ,NSMAX=',NSMAX_TRAJ,NSMAX
IF (NSMAX_TRAJ>NSMAX) CALL ABOR1('SUDYN: nsmax_traj>nsmax not possible')
WRITE(KULOUT,*) &
 & 'SUDYN: NSMAX_BACKGR00, NSMAX_BACKGR01, NSMAX_BACKGR02, NSMAX_BACKGR03=',&
 & NSMAX_BACKGR00, NSMAX_BACKGR01, NSMAX_BACKGR02, NSMAX_BACKGR03

! This should go in suvar but it seems that
! TSTEP is not known yet when suvar is called...
CALL SETUP_TESTVAR

TDT=TSTEP

!*       3.02  Stretched geometry specific features.

ZEPS=100.0_JPRB*TINY(1.0_JPRB)
LLSTRSG=(.NOT.LELAM).AND.(ABS(RSTRET-1.0_JPRB)>ZEPS)
LSTRHD=LLSTRSG.AND.(NCONF<900)
LSIDG=LLSTRSG.AND.(NCONF<900).AND.(NSTOP > 0.OR.LDFI)

!*       3.04  Semi-implicit scheme reference profiles.

SIRPRG=RD*SITR
SIRPRN=1.0_JPRB/SIPR

! * Use negative value or zero value for REFGEO?
IF (REFGEO <= 0.0_JPRB) THEN
  CALL ABOR1(' SUDYN : REFGEO MUST BE GREATER THAN 0.')
ENDIF

!*       3.05  Horizontal diffusion scheme.

! * Check NSREFDH, SLEVDH.. quantities, and reset SLEVDH2 and SLEVDHS2 when relevant:
IF (NSREFDH == NSMAX) THEN
  SLEVDH1=SLEVDH
  SLEVDH2=SLEVDH
  SLEVDHS1=SLEVDHS
  SLEVDHS2=SLEVDHS
ENDIF
IF ( (SLEVDH2 > SLEVDH1) .OR. (SLEVDHS2 > SLEVDHS1) ) THEN
  ! * Use (SLEVDH2 > SLEVDH1) or (SLEVDHS2 > SLEVDHS1) (not coded)?
  WRITE(KULOUT,*) 'SLEVDH2 must be <= SLEVDH1.'
  WRITE(KULOUT,*) 'SLEVDHS2 must be <= SLEVDHS1.'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF
IF (NPROFILEHD == 4) THEN
  SLEVDH1=SLEVDH
  SLEVDHS1=SLEVDHS
ENDIF

! * Check LRDISPE_EC:
IF (LRDISPE_EC .AND. LELAM) THEN
  ! * Use LRDISPE_EC in LAM models (not coded)?
  WRITE(KULOUT,*) 'If LELAM=T, LRDISPE_EC must be F.'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF

! * HDIR[X], HRDIR[X], HDSR[X], HRDSR[X].
! Check for MF setup 
! (It will always complain for LECMWF=true, as there
!  the diffusion is initialized in the old style: LNEWHD=F.)
IF (.NOT. LECMWF) THEN
  IF((HDIRVOR /= ZNOTUSED).OR.(HDIRDIV /= ZNOTUSED) .OR. &
   & (HDIRT   /= ZNOTUSED).OR.(HDIRQ   /= ZNOTUSED) .OR. &
   & (HDIRO3  /= ZNOTUSED).OR.(HDIRSP  /= ZNOTUSED) .OR. &
   & (HDIRVD  /= ZNOTUSED).OR.(HDIRPD  /= ZNOTUSED)) THEN
    WRITE(KULOUT,*) &
     & 'SUDYN WARNING: The spectral diffusion in this case ', &
     & 'is not any more driven by namelist parameters HDIR[x] !!! ', &
     & 'Please remove them from your namelist and use new set-up.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
ENDIF

! Setup for the 'modern style' diffusion
! (i.e. in case of ECMWF the setup is launched second time with the correct settings)
IF ((LECMWF .AND. LNEWHD) .OR. (.NOT. LECMWF)) THEN
  CALL SUHDIR
ELSE
  ! Here we do some minimal promotion of the old setup to be a way
  ! compatible with the new one.
  IF(HDIRVOR /= 0._JPRB) THEN
    HRDIRVOR = 1._JPRB/HDIRVOR
  ELSE
    HRDIRVOR = 0._JPRB
  ENDIF
  IF(HDIRDIV /= 0._JPRB) THEN
    HRDIRDIV = 1._JPRB/HDIRDIV
  ELSE
    HRDIRDIV = 0._JPRB
  ENDIF
  IF(HDIRT   /= 0._JPRB) THEN
    HRDIRT   = 1._JPRB/HDIRT  
  ELSE
    HRDIRT   = 0._JPRB
  ENDIF
  IF(HDIRQ   /= 0._JPRB) THEN
    HRDIRQ   = 1._JPRB/HDIRQ  
  ELSE
    HRDIRQ   = 0._JPRB
  ENDIF
  IF(HDIRO3  /= 0._JPRB) THEN
    HRDIRO3  = 1._JPRB/HDIRO3 
  ELSE
    HRDIRO3  = 0._JPRB
  ENDIF
  IF(HDIRSP  /= 0._JPRB) THEN
    HRDIRSP  = 1._JPRB/HDIRSP 
  ELSE
    HRDIRSP  = 0._JPRB
  ENDIF
  IF(HDIRVD  /= 0._JPRB) THEN
    HRDIRVD  = 1._JPRB/HDIRVD 
  ELSE
    HRDIRVD  = 0._JPRB
  ENDIF
  IF(HDIRPD  /= 0._JPRB) THEN
    HRDIRPD  = 1._JPRB/HDIRPD 
  ELSE
    HRDIRPD  = 0._JPRB
  ENDIF
  ! Supporting diffusion is driven fully by HDIR[x] coef. in the IFS
  HDSRDIV=0._JPRB
  HDSRVOR=0._JPRB
  HDSRVD =0._JPRB
  HRDSRDIV=0._JPRB
  HRDSRVOR=0._JPRB
  HRDSRVD =0._JPRB
ENDIF

! * Warning: with ECMWF, LNEWHD=.F., nam. param. RRDXTAU is ignored
IF (LECMWF.AND..NOT.LNEWHD) THEN
  WRITE(KULOUT,*) 'WARNING: LNEWHD=.F. => RRDXTAU IGNORED (IF SET)'
ENDIF

! * Check value of NPROFILEHD
IF (NPROFILEHD < 1 .OR. NPROFILEHD > 4) THEN
  WRITE(KULOUT,*) ' SUDYN: NPROFILEHD must be between 1 and 4!'
  CALL ABOR1(' SUDYN: ABOR1 CALLED')
ENDIF
IF (LRDISPE_EC.AND.NPROFILEHD == 4) THEN
  WRITE(KULOUT,*) ' SUDYN: NPROFILEHD must be between 1 and 3 if LRDISPE_EC=T!'
  CALL ABOR1(' SUDYN: ABOR1 CALLED')
ENDIF
IF (LELAM.AND.NPROFILEHD == 4) THEN
  WRITE(KULOUT,*) ' SUDYN: NPROFILEHD must be between 1 and 3 if LELAM=T!'
  CALL ABOR1(' SUDYN: ABOR1 CALLED')
ENDIF
IF (LECMWF.AND.(.NOT.LNEWHD).AND.(.NOT.LRDISPE_EC)) THEN
  WRITE(KULOUT,*) ' SUDYN: if LECMWF=T and LRDISPE_EC=F, LNEWHD must be T!'
  CALL ABOR1(' SUDYN: ABOR1 CALLED')
ENDIF

! * Reset values of RPROFHDBT and RPROFHDTP between YRVAB%VAH(0) and YRVAB%VP00
RPROFHDBT=MIN(YRVAB%VP00,MAX(RPROFHDBT,YRVAB%VAH(0)))
RPROFHDTP=MIN(YRVAB%VP00,MAX(RPROFHDTP,YRVAB%VAH(0)))

! * Check that RPROFHDBT >= RPROFHDTP
IF (RPROFHDBT < RPROFHDTP) THEN
  WRITE(KULOUT,*) ' SUDYN: RPROFHDBT must be >= RPROFHDTP!'
  CALL ABOR1(' SUDYN: ABOR1 CALLED')
ENDIF

! * Check that RPROFHDEX >= 0
IF (RPROFHDEX < 0.0_JPRB) THEN
  WRITE(KULOUT,*) ' SUDYN: RPROFHDEX must be >= 0!'
  CALL ABOR1(' SUDYN: ABOR1 CALLED')
ENDIF

! * Check that RPROFHDMX >= 1
IF (RPROFHDMX < 1.0_JPRB) THEN
  WRITE(KULOUT,*) ' SUDYN: RPROFHDMX must be >= 1!'
  CALL ABOR1(' SUDYN: ABOR1 CALLED')
ENDIF

! * Check SLHD:
IF (LSLHD) THEN
  ! * Use SDRED out of interval [0;1]?
  IF ((SDRED < 0.0_JPRB ).OR.(SDRED > 1.0_JPRB )) THEN
    WRITE(KULOUT,*) &
     & 'SUDYN WARNING: SDRED should be within interval <0,1> !'  
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF (.NOT.LELAM .AND. LSLHD_SVD .AND. (RDAMPVDS /= 0._JPRB)) THEN
    WRITE(KULOUT,*) &
     & 'SUDYN WARNING!: When LNHDYN and SLHD are TRUE on sphere',&
     & 'the supporting diffusion of SVD is not coded yet!'
  ENDIF
ENDIF

! * Quasi-horizontal triggering in TL/AD model
!   (Note that the LSLHD can be still redefined in SUCTRL_GFLATTR,
!    thus some bizzare settings might pass through this security.)
IF (LSLHD.AND.(SLHDHOR /= 0._JPRB).AND.(NCONF == 131.OR.NCONF == 401 &
 &  .OR.NCONF == 501.OR.NCONF == 601.OR.NCONF == 801).AND. &
 &  (.NOT.LSLHD_STATIC)) THEN
  WRITE(KULOUT,*) ' SUDYN: TL/AD versions of SLHD are coded only for SLHDHOR=0.'
  CALL ABOR1(' SUDYN: ABOR1 CALLED')
ENDIF

!*       3.07  Advection, SL scheme, Coriolis term.
!         - Coriolis term: LADVF,LIMPF
!         - Advec scheme, SL traj: LELTRA,RW2TLFF,LSETTLST,LSETTLSV,LSETTLS,NITMP,
!           RCMSLP0,LSVTSM
!         - Discretisation of eqns in SL scheme: N[X]LAG
!         - Option NSPLTHOI

IF (LRSLDDH .AND. (NSPLTHOI==0))  THEN
  NSPLTHOI=-1
ENDIF

IF (LR2D) THEN

  ! * N[X]LAG out of bounds?
  IF ((NVLAG /= 2).AND.(NVLAG /= 3).AND.(NVLAG /= -2)) THEN
    WRITE(KULOUT,*) '2D MODEL. NVLAG MUST BE -2 OR 2 OR 3.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF ((NVLAG == -2).AND.LTWOTL) THEN
    WRITE(KULOUT,*) '2D MODEL. 2TLSL NOT CODED FOR NVLAG=-2.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF (NWLAG /= 2.AND.NWLAG /= 3) THEN
    WRITE(KULOUT,*) '2D MODEL. NWLAG MUST BE 2 OR 3.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  ! * Use LSETTLST=T when not coded?
  IF (LSETTLST.AND..NOT.LTWOTL) THEN
    WRITE(KULOUT,*) 'LSETTLST ONLY WORKS WITH LTWOTL'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  ! * Use LSETTLSV=T when not coded?
  IF (LSETTLSV.AND..NOT.LTWOTL) THEN
    WRITE(KULOUT,*) 'LSETTLSV ONLY WORKS WITH LTWOTL'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  ! * Use LSETTLS=T when not coded?
  IF (LSETTLS.AND..NOT.(NWLAG == 3.AND.NVLAG == 3.AND.LTWOTL)) THEN
    WRITE(KULOUT,*) 'LSETTLS ONLY WORKS WITH LTWOTL and NWLAG=NVLAG=3'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  ! *  Proper use of LADVF/LIMPF?
  IF (LADVF.AND.LIMPF) THEN
    WRITE(KULOUT,*) 'LADVF and LIMPF CANNOT BOTH BE TRUE.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF (LIMPF.AND.(NSTTYP /= 1.OR.LLSTRSG)) THEN
    WRITE(KULOUT,*) 'LIMPF CANNOT BE USED WITH TILTING OR',' STRETCHING.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  ! * Use RCMSLP0 /= 0 when not available?
  IF ((RCMSLP0 /= 0.0_JPRB).AND.(.NOT.LSLAG)) THEN
    WRITE(KULOUT,*) 'RCMSLP0 /= ZERO CAN BE USED ONLY FOR SL SCHEME.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF ((RCMSLP0 /= 0.0_JPRB).AND.LSLAG.AND.(NVLAG < 0)) THEN
    WRITE(KULOUT,*) 'RCMSLP0 /= ZERO CANNOT BE USED FOR LAGRANGIAN',&
     & ' FORMULATION OF CONTINUITY EQUATION.'  
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF (NSPLTHOI /= 0) THEN
    WRITE(KULOUT,*) 'NSPLTHOI /= 0 IS NOT CODED FOR 2D MODEL'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF

ELSE

  ! * N[X]LAG out of bounds?
  IF (NVLAG < 2.OR.NVLAG > 3) THEN
    WRITE(KULOUT,*) '3D MODEL. NVLAG MUST BE BETWEEN 2 AND 3.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF (NWLAG < 2.OR.NWLAG > 4) THEN
    WRITE(KULOUT,*) '3D MODEL. NWLAG MUST BE BETWEEN 2 AND 4.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF (NTLAG < 2.OR.NTLAG > 4) THEN
    WRITE(KULOUT,*) '3D MODEL. NTLAG MUST BE BETWEEN 2 AND 4.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF ((.NOT.LMPHYS).AND.(NWLAG==4 .OR. NTLAG==4 .OR. NSVDLAG==4)) THEN
    WRITE(KULOUT,*) '3D MODEL. N[x]LAG=4 HAS ONLY MEANING WITH M-F PHYSICS.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  ! * Check of NSPLTHOI
  IF ((NSPLTHOI /= -1).AND.(NSPLTHOI /= 0).AND.(NSPLTHOI /= 1)) THEN
    WRITE(KULOUT,*) 'WRONG VALUE OF NSPLTHOI: ',NSPLTHOI
    WRITE(KULOUT,*) 'IT CAN ONLY BE SET TO -1,0,1'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF ((NSPLTHOI /= 0).AND.(NCONF /= 1)) THEN
    WRITE(KULOUT,*) 'NSPLTHOI /= 0 IS ONLY CODED FOR CONF 001.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF ((NSPLTHOI /= 0).AND.LECMWF) THEN
    WRITE(KULOUT,*) 'NSPLTHOI /= 0 IS ONLY CODED FOR THE MF PHYSICS DATAFLOW.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF ((NSPLTHOI /= 0).AND.LSLPHY) THEN
    WRITE(KULOUT,*) 'NSPLTHOI /= 0 IS ONLY CODED FOR THE LSLPHY=.F. CASE.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF ((NSPLTHOI == 1).AND.(SLHDEPSH == 0.0_JPRB).AND. &
    & ((.NOT.LSLHD_OLD).AND.(SLHDKMAX == SLHDKMIN))) THEN
    WRITE(KULOUT,*) 'YOUR NSPLTHOI=1 SETTING WILL JUST CONSUME CPUs BY PERFORMING'
    WRITE(KULOUT,*) 'TWICE THE SAME KIND OF INTERPOLATION: Set either NSPLTHOI=0'
    WRITE(KULOUT,*) 'or activate smoother by better values of SLHDEPSH or SLHDKMAX.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF

  IF (LNHDYN.AND.(NSPDLAG < 2.OR.NSPDLAG > 3)) THEN
    WRITE(KULOUT,*) '3D MODEL. NSPDLAG MUST BE BETWEEN 2 AND 3.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF (LNHDYN.AND.(NSVDLAG < 2.OR.NSVDLAG > 4)) THEN
    WRITE(KULOUT,*) '3D MODEL. NSVDLAG MUST BE BETWEEN 2 AND 4.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  ! * Use LSETTLST=T when not coded?
  IF (LSETTLST.AND..NOT.LTWOTL) THEN  
    WRITE(KULOUT,*) 'LSETTLST ONLY WORKS WITH LTWOTL=T'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  ! * Use LSETTLSV=T when not coded?
  IF (LSETTLSV.AND..NOT.LTWOTL) THEN
    WRITE(KULOUT,*) 'LSETTLSV ONLY WORKS WITH LTWOTL=T'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  ! * Use .NOT.(LPC_NESCT.OR.LSETTLST)=T (not coded any more)?
  IF (LSLAG.AND.LTWOTL.AND.(.NOT.(LPC_NESCT.OR.LSETTLST))) THEN
    ! * Use SL2TL scheme with LPC_NESCT=F and LSETTLST=F?
    WRITE(KULOUT,*) ' LPC_NESCT or LSETTLST must be T in the SL2TL.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  ! * Use .NOT.(LPC_NESCV.OR.LSETTLSV)=T (not coded any more)?
  IF (LSLAG.AND.LTWOTL.AND.(.NOT.(LPC_NESCV.OR.LSETTLSV))) THEN
    ! * Use SL2TL scheme with LPC_NESCV=F and LSETTLSV=F?
    WRITE(KULOUT,*) ' LPC_NESCV or LSETTLSV must be T in the SL2TL.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  ! * Use LSETTLS=T when not coded?
  IF (LSETTLS.AND..NOT.(NWLAG >= 3.AND.NTLAG >= 3.AND.NVLAG == 3 &
     & .AND.LTWOTL)) THEN  
    WRITE(KULOUT,*) 'LSETTLS ONLY WORKS WITH NWLAG=NTLAG=NVLAG=3,(4) LTWOTL=T'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF (LNHDYN.AND.LSETTLS.AND..NOT.(NSPDLAG == 3.AND.NSVDLAG >= 3 &
     & .AND.LTWOTL)) THEN  
    WRITE(KULOUT,*) 'LSETTLS ONLY WORKS WITH NSPDLAG=NSVDLAG=3,(4) LTWOTL=T'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  ! * Use .NOT.(LPC_NESC.OR.LSETTLS)=T when not coded?
  IF (LGWADV.AND.LSLAG.AND.LTWOTL.AND.(.NOT.(LPC_NESC.OR.LSETTLS))) THEN
    ! * Use SL2TL scheme with LPC_NESC=F and LSETTLS=F when LGWADV=true?
    WRITE(KULOUT,*) ' LGWADV=T requires LPC_NESC=T or LSETTLS=T in the SL2TL.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
    ! The not coded cases require additional interpolations for linear terms.
    ! LSETTLS=(SETTLS for total terms, NESC for linear terms).
  ENDIF
  ! *  Proper use of LADVF/LIMPF?
  IF (LADVF.AND.LIMPF) THEN
    WRITE(KULOUT,*) 'LADVF and LIMPF CANNOT BOTH BE TRUE.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF (LIMPF.AND.(NSTTYP /= 1.OR.LLSTRSG)) THEN
    WRITE(KULOUT,*) 'LIMPF CANNOT BE USED WITH TILTING OR',' STRETCHING.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  ! * Use RCMSLP0 /= 0 when not available?
  IF ((RCMSLP0 /= 0.0_JPRB).AND.(.NOT.LSLAG)) THEN
    WRITE(KULOUT,*) 'RCMSLP0 /= ZERO CAN BE USED ONLY FOR SL SCHEME.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF

ENDIF

!*       3.08  Check settings of BETADT and XIDT.

! Reset VESL to zero when XIDT is non zero.
IF (LR2D) THEN
  XIDT=0._JPRB
  IF(N2DINI == 11) BETADT=0.0_JPRB
ELSE
  IF (LSLAG.AND.LTWOTL) THEN
    IF (XIDT > 0.0_JPRB) THEN
      WRITE(KULOUT,*) ' SUDYN: NON-ZERO XIDT IS REQUESTED,',&
       & ' SO VESL IS RESET TO ZERO.'  
      VESL=0._JPRB
    ENDIF
    IF (XIDT < 0.0_JPRB) THEN
      WRITE(KULOUT,*) ' SUDYN: XIDT<0. NOT ALLOWED,',&
       & ' SO XIDT IS RESET TO ZERO.'  
      XIDT=0._JPRB
    ENDIF
  ELSE
    XIDT=0._JPRB
  ENDIF
ENDIF

!*       3.09  Deep-layer equations.

! Check consistency of "VCAK", "VCTR" and LADVFW.
! LVERCOR = .TRUE.  ==> no additional change.
! LVERCOR = .FALSE. ==> VCAK and VCTR are reset to zero.
! LVERCOR=LRWSDLW=F ==> LADVFW is reset to .FALSE.
IF (.NOT.LVERCOR) THEN
  VCAK=0._JPRB
  VCTR=0._JPRB
ENDIF
IF (.NOT.(LVERCOR.OR.(LRWSDLW.AND.LRWSDLR))) THEN
  LADVFW=.FALSE.
ENDIF

!*       3.10  RW2TLFF.

!      Check RW2TLFF and reset if necessary; compute L2TLFF:
!      Refined computation of 2*Omega*Vec*r can be activated only if:
!      - Semi-Lagrangian scheme.
!      - LADVF=T or LADVFW=T.
!      - NWLAG>=3.

LL2TLFFX_NOVC= &
 & (RW2TLFF > 0._JPRB).AND.(.NOT.(LVERCOR.OR.LRWSDLW.OR.LRWSDLR)).AND.LADVF
LL2TLFFX_VC= &
 & (RW2TLFF > 0._JPRB).AND.(LVERCOR.OR.LRWSDLW.OR.LRWSDLR).AND.(LADVF.OR.LADVFW)
LL2TLFFX=LL2TLFFX_NOVC.OR.(LL2TLFFX_VC.AND.(NCONF == 1.OR.NCONF == 302))
IF (LSLAG.AND.(NWLAG >= 3).AND.LL2TLFFX) THEN
  ! * cases where l2tlff=.true. is available and asked for.
  IF (NCONF == 1.OR.NCONF == 302) THEN
    ! - case where l2tlff=.true. and all values of rw2tlff are available.
    L2TLFF=.TRUE.
  ELSE
    ! - case where (l2tlff=.true.; rw2tlff=1.) is available, but not
    !   rw2tlff different from one if non-zero => reset RW2TLFF to one.
    L2TLFF=.TRUE.
    RW2TLFF=1.0_JPRB
  ENDIF
ELSE
  ! * cases where either l2tlff=.true. is not available or not asked for.
  L2TLFF=.FALSE.
  RW2TLFF=0.0_JPRB
ENDIF

!*       3.11  VNORM.

! * Use negative value or zero value for VNORM?
IF (VNORM <= 0.0_JPRB) THEN
  WRITE(UNIT=KULOUT,FMT=&
   & '('' WRONG CHOICE FOR THE SCALING OF VERTICAL EIGENMODES '')')  
  WRITE(KULOUT,*) 'VNORM must be > 0'
  CALL ABOR1('SUDYN : ABOR1 CALLED')
ENDIF

!*       3.12  ICI (PC) schemes.

! *  Use LPC_NESCT,LPC_NESCV,LPC_NESC when not available?
IF( LPC_NESCT.AND.LSETTLST )THEN
  WRITE(KULOUT,*) 'LPC_NESCT cannot be used with LSETTLST'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF
IF( LPC_NESCV.AND.LSETTLSV )THEN
  WRITE(KULOUT,*) 'LPC_NESCV cannot be used with LSETTLSV'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF
IF( LPC_NESC.AND.LSETTLS )THEN
  WRITE(KULOUT,*) 'LPC_NESC cannot be used with LSETTLS'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF
! *  Use LPC_CHEAP when not available?
IF( LPC_CHEAP.AND..NOT.LPC_FULL )THEN
  WRITE(KULOUT,*) 'LPC_CHEAP (cheap PC_FULL scheme)', &
   & ' HAS MEANING ONLY WITH PC SCHEME LPC_FULL'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF
IF( LPC_CHEAP.AND..NOT.LSLAG )THEN
  WRITE(KULOUT,*) 'LPC_CHEAP IS CODED ONLY IN THE SL SCHEME'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF
IF( LPC_CHEAP.AND..NOT.LPC_NESC )THEN
  ! LPC_CHEAP is not coded for extrapolating schemes in the eqns RHS 
  !  (for LPC_NESC=F interpolated quantities are not the same ones
  !  at the predictor and corrector steps, and the LPC_CHEAP code
  !  currently assumes that they are identical; changes are to be expected
  !  at least in lattex.F90, lattex_dnt.F90, lattes.F90, lavabo.F90,
  !  lapineb.F90, larcinb.F90, suslb.F90, ptrslb1.F90 due to additional
  !  SL interpolations to code in the predictor step).
  WRITE(KULOUT,*) 'LPC_CHEAP WITH .NOT.LPC_NESC not yet coded'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF
! * Consistency between NSITER and (LPC_FULL or LRUBC):
IF (NSITER < 0) THEN
  WRITE(KULOUT,*) 'Negative value of NSITER is not allowed'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF
IF( NSITER==0.AND.LPC_FULL )THEN
  WRITE(KULOUT,*) 'No iterations NSITER=0 but LPC_FULL is .T.'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF
IF( NSITER>0.AND..NOT.LPC_FULL)THEN
  WRITE(KULOUT,*) 'dynamics with NSITER>0 needs LPC_FULL'          
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF
IF(NSITER==0 .AND. LRUBC) THEN
  WRITE(KULOUT,*) 'When LRUBC=true, at least one PC scheme must be plugged on'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF
! * Use LPC_FULL for leap-frog schemes?
IF ((NSITER>0).AND.(.NOT.LTWOTL.AND.LSLAG).AND.LPC_FULL) THEN
  WRITE(KULOUT,*) 'P/C scheme not yet coded for 3TL LSLAG scheme'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF

!*       3.13  NH dynamics.

! * Use LRUBC in spherical geometry or improper options for LRUBC?
IF (LRUBC) THEN
  IF (.NOT.LELAM) THEN
    WRITE(KULOUT,*)'Radiative upper boundary not ready for ARPEGE'
    WRITE(KULOUT,*)'with LRUBC=.T. you can run Aladin only'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ELSEIF (NDLNPR /= 1.OR. NSITER /= 1) THEN
    WRITE(KULOUT,*)'for LRUBC=.T.'
    WRITE(KULOUT,*)'is needed NDLNPR=1, NSITER=1'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  NRUBC=MAX(1,MIN(2,NRUBC))
ELSE
  NRUBC=0
ENDIF

! * Set-up the LSLINL.. variables
! Separate linear from other terms in continuity equation
LSLINLC1=LNHDYN.AND.LNH_PDVD.AND.(LVERTFE.AND.LRNHC1)
LSLINLC2=LNHDYN.AND.LNH_PDVD.AND.(LTWOTL.AND.LGWADV.AND.LSETTLS)
! Separate linear from other terms in other equations
LSLINL=LNHDYN.AND.LNH_PDVD.AND.(LTWOTL.AND.LGWADV.AND.LSETTLS)

!*       3.15  Moisture convergence.

! * CVGQ for french deep convection scheme:

! ky: definition of LLCOMPUTE_CVGQ must be the same everywhere in the code.
!     (also in CPPHINP).
LLCOMPUTE_CVGQ=LMPHYS.AND.(.NOT.LMPA)

IF (LLCOMPUTE_CVGQ) THEN
  ! * Try to compute an Eulerian CVGQ with spectral YQ-GFL when YQ is
  !   available only in grid-point space?
  IF ((NCOMP_CVGQ==0) .AND. YQ%LGP .AND. (NSTOP>0.OR.LDFI)) THEN
    WRITE(KULOUT,*) &
     & 'SUDYN WARNING: when NCOMP_CVGQ = 0 YQ must be spectral'
    CALL ABOR1('SUDYN: NCOMP_CVGQ inconsistency ABOR1 CALLED')
  ENDIF
  ! * Try to compute an Eulerian CVGQ with spectral YCVGQ-GFL when
  !   the GFL variable YCVGQ is not available, or when this GFL variable
  !   is available in grid-point only?
  IF ((NCOMP_CVGQ == 1) .AND. ((.NOT. YCVGQ%LACTIVE).OR. (YCVGQ%LGP))) THEN
    WRITE(KULOUT,*) &
     & 'SUDYN WARNING: when NCOMP_CVGQ == 1 YCVGQ must be active and spectral'
    CALL ABOR1('SUDYN: NCOMP_CVGQ inconsistency ABOR1 CALLED')
  ENDIF
  ! * Try to compute a Semi-Lagrangian CVGQ with grid-point YCVGQ-GFL when
  !   the GFL variable YCVGQ is not available, or when this GFL variable
  !   is available in spectral space only?
  IF ((NCOMP_CVGQ == 2) .AND. ((.NOT. YCVGQ%LACTIVE).OR. (YCVGQ%LSP))) THEN
    WRITE(KULOUT,*) &
     & 'SUDYN WARNING: when NCOMP_CVGQ == 2 YCVGQ must be active and grid point'
    CALL ABOR1('SUDYN: NCOMP_CVGQ inconsistency ABOR1 CALLED')
  ENDIF
  ! * Try to use NCOMP_CVGQ>0 in an Eulerian model?
  IF ((NCOMP_CVGQ > 0) .AND. (.NOT.LSLAG) .AND. (NSTOP>0.OR.LDFI)) THEN
    WRITE(KULOUT,*) &
     & 'SUDYN WARNING: in an Eulerian scheme only NCOMP_CVGQ=0 can be used'
    CALL ABOR1('SUDYN: NCOMP_CVGQ inconsistency ABOR1 CALLED')
  ENDIF
  ! * Try to use NCOMP_CVGQ=2 in a 3TLSL model (not yet coded)?
  IF ((NCOMP_CVGQ == 2) .AND. (.NOT.LTWOTL)) THEN
    WRITE(KULOUT,*) &
     & 'SUDYN WARNING: NCOMP_CVGQ=2 is currently available in a SL2TL scheme only'
    CALL ABOR1('SUDYN: NCOMP_CVGQ inconsistency ABOR1 CALLED')
  ENDIF
ENDIF

!*       3.16  Disable (old obsolescent) sponge in configurations not designed for that.

IF (.NOT.LELAM) NSPONGE=0
IF (LDFI) NSPONGE=0

!*       3.17  3D turbulence.

IF (L3DTURB.AND.(.NOT.LSLAG)) THEN
  WRITE(KULOUT,*) 'L3DTURB=.T. works only with SL advection!'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF
IF (L3DTURB.AND.(.NOT.LMPHYS)) THEN
  WRITE(KULOUT,*) 'L3DTURB=.T. works (for the moment) only with Meteo-France physics!'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF
IF (L3DTURB.AND.(NCONF /= 1)) THEN
  WRITE(KULOUT,*) 'L3DTURB=.T. works only with configuration 001'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF

!*       3.18  Convert frequency for update of gaseous transmissions
!              from hours to timesteps (this belongs to SU0PHY but TSTEP
!              is not known yet when SU0PHY is called)

IF ( NRAY > 1 ) THEN
  ZTSTEP=MAX(TSTEP,1.0_JPRB)
  ZSTPHR=3600._JPRB/ZTSTEP
  IF ( NSORAYFR < 0 ) THEN
    NSORAYFR=-NSORAYFR*ZSTPHR+0.5_JPRB   
    WRITE(KULOUT,'('' NSORAYFR converted to timesteps = '',I5)') NSORAYFR
  ENDIF
  IF ( NTHRAYFR < 0 ) THEN
    NTHRAYFR=-NTHRAYFR*ZSTPHR+0.5_JPRB
    WRITE(KULOUT,'('' NTHRAYFR converted to timesteps = '',I5)') NTHRAYFR
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       3B.  SET DIMENSION OF SL WEIGHTS 
!             ---------------------------

!!! ky: this must be moved just after the call to SUVERT in SU0YOMB.
! Used in horizontal part of 3D turbulence and diffusion of phys. tendencies
IF (LSLAG) THEN

  ! By default there's only one set of weights.
  NSLDIMK=1

  ! 3D turbulence adds two more sets for K_M and K_H
  IF (L3DTURB) NSLDIMK=NSLDIMK+2

  ! Diffusive interpolator for physics
  IF (NSPLTHOI == 1) NSLDIMK=NSLDIMK+1

ENDIF

!     ------------------------------------------------------------------

!*       4.    SET DYNAMICS STRUCTURES OF INTDYN_MOD
!              -------------------------------------

! Requires final calculation of NSPLTHOI and NSLDIMK
! must be called after calling SUGFL3.
! Useful if semi-Lagrangian scheme only.
IF (LSLAG) CALL SUINTDYNSL

!     ------------------------------------------------------------------

!*       5.    ALLOCATE SOME ARRAYS.
!              ---------------------

IF (NSTOP > 0.OR.LDFI) THEN
  IF (LELAM) THEN
    CALL SUELDYNB
  ELSE
    CALL SUALDYNB
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       6.    Print final values.
!              -------------------

WRITE(UNIT=KULOUT,FMT='('' MODULE YOMDYN '')')

WRITE(KULOUT,*) '* SUDYN: Timestep.'
WRITE(UNIT=KULOUT,FMT='('' TSTEP  = '',E14.8,'' TDT    = '',E14.8)') TSTEP,TDT

WRITE(KULOUT,*) '* SUDYN: Asselin temporal filter.'
WRITE(UNIT=KULOUT,FMT='('' REPS1  = '',E14.8,'' REPS2  = '',E14.8)') REPS1,REPS2
WRITE(UNIT=KULOUT,FMT='('' REPSM1  = '',E14.8,'' REPSM2  = '',E14.8 &
 & ,'' REPSP1  = '',E14.8)') REPSM1,REPSM2,REPSP1

WRITE(KULOUT,*) '* SUDYN: Spectral horizontal diffusion.'
WRITE(UNIT=KULOUT,FMT='('' LNEWHD  = '',L2,'' RRDXTAU = '',E14.8)') LNEWHD,RRDXTAU
WRITE(UNIT=KULOUT,FMT='('' RDAMPVOR = '',E14.8,'' RDAMPDIV = '',E14.8)') RDAMPVOR,RDAMPDIV
WRITE(UNIT=KULOUT,FMT='('' RDAMPT   = '',E14.8,'' RDAMPQ   = '',E14.8)') RDAMPT,RDAMPQ
WRITE(UNIT=KULOUT,FMT='(A,E14.8)') ' RDAMPO3 = ', RDAMPO3
WRITE(UNIT=KULOUT,FMT='('' RDAMPPD  = '',E14.8,'' RDAMPVD  = '',E14.8)') RDAMPPD,RDAMPVD
WRITE(UNIT=KULOUT,FMT='('' RDAMPSP  = '',E14.8)') RDAMPSP
WRITE(UNIT=KULOUT,FMT='('' HDIRVOR = '',E14.8,'' HDIRDIV = '',E14.8)') HDIRVOR,HDIRDIV
WRITE(UNIT=KULOUT,FMT='('' HDIRT   = '',E14.8,'' HDIRQ   = '',E14.8)') HDIRT,HDIRQ
WRITE(UNIT=KULOUT,FMT='(A,E14.8)') ' HDIRO3 = ', HDIRO3
WRITE(UNIT=KULOUT,FMT='('' HDIRPD  = '',E14.8,'' HDIRVD  = '',E14.8)') HDIRPD,HDIRVD
WRITE(UNIT=KULOUT,FMT='('' HDIRSP  = '',E14.8)') HDIRSP
WRITE(UNIT=KULOUT,FMT='('' REXPDH = '',E14.8,'' FRANDH = '',E14.8)') REXPDH,FRANDH
WRITE(UNIT=KULOUT,FMT='('' SLEVDH = '',E14.8,'' SLEVDH3 = '',E14.8)') SLEVDH,SLEVDH3
WRITE(UNIT=KULOUT,FMT='('' SLEVDH1= '',E14.8,'' SLEVDH2 = '',E14.8,'' NSREFDH = '',I5)') SLEVDH1,SLEVDH2,NSREFDH
WRITE(UNIT=KULOUT,FMT='('' NPROFILEHD= '',I2)') NPROFILEHD
WRITE(UNIT=KULOUT,FMT='('' RPROFHDBT = '',E14.8,'' RPROFHDTP = '',E14.8 &
 & ,'' RPROFHDEX = '',E14.8,'' RPROFHDMX = '',E14.8)') RPROFHDBT,RPROFHDTP,RPROFHDMX,RPROFHDEX
WRITE(UNIT=KULOUT,FMT='('' LRDISPE_EC= '',L2)') LRDISPE_EC
WRITE(UNIT=KULOUT,FMT='('' LSTRHD = '',L2)') LSTRHD
WRITE(UNIT=KULOUT,FMT='('' LRHDI_LASTITERPC = '',L2)') LRHDI_LASTITERPC

WRITE(KULOUT,*) '* SUDYN: diffusion quantities.'
WRITE(UNIT=KULOUT,FMT='('' LHDIFFM = '',L2)') LHDIFFM
WRITE(UNIT=KULOUT,FMT='('' NDIFFACT =  '',I1)') NDIFFACT
WRITE(UNIT=KULOUT,FMT='('' LGPSTRESS = '',L2)') LGPSTRESS
WRITE(UNIT=KULOUT,FMT='('' RCLSTRESS = '',E10.4)') RCLSTRESS
WRITE(UNIT=KULOUT,FMT='('' RCLPOLE = '',E10.4)') RCLPOLE

IF (LSLHD) THEN
  WRITE(KULOUT,*) '* SUDYN: semi-Lagrangian diffusion (SLHD).'
  WRITE(UNIT=KULOUT,FMT='('' SLHDA0  = '',E14.8)') SLHDA0
  WRITE(UNIT=KULOUT,FMT='('' SLHDB   = '',E14.8)') SLHDB
  WRITE(UNIT=KULOUT,FMT='('' SLHDD00 = '',E14.8)') SLHDD00
  WRITE(UNIT=KULOUT,FMT='('' SLHDDIV = '',E14.8)') SLHDDIV
  WRITE(UNIT=KULOUT,FMT='('' SLHDRATDDIV = '',E14.8)') SLHDRATDDIV
  WRITE(UNIT=KULOUT,FMT='('' SLHDHOR = '',E14.8)') SLHDHOR
  WRITE(UNIT=KULOUT,FMT='('' ZSLHDP1 = '',E14.8,'' ZSLHDP3 = '',E14.8)') ZSLHDP1,ZSLHDP3
  WRITE(UNIT=KULOUT,FMT='('' REXPDHS = '',E14.8)') REXPDHS
  WRITE(UNIT=KULOUT,FMT='('' SLEVDHS = '',E14.8)') SLEVDHS
  WRITE(UNIT=KULOUT,FMT='('' SLEVDHS1= '',E14.8,'' SLEVDHS2 = '',E14.8)') SLEVDHS1,SLEVDHS2
  WRITE(UNIT=KULOUT,FMT='('' SDRED   = '',E14.8)') SDRED
  WRITE(UNIT=KULOUT,FMT='('' RDAMPDIVS= '',E14.8)') RDAMPDIVS
  WRITE(UNIT=KULOUT,FMT='('' RDAMPVORS= '',E14.8)') RDAMPVORS
  WRITE(UNIT=KULOUT,FMT='('' RDAMPVDS= '',E14.8)') RDAMPVDS
  WRITE(UNIT=KULOUT,FMT='('' RDAMPHDS = '',E14.8)') RDAMPHDS
  IF (HRDSRVOR /= 0.0_JPRB) THEN
    WRITE(UNIT=KULOUT,FMT='('' 1/HRDSRVOR = '',E14.8)') 1.0_JPRB/HRDSRVOR
  ENDIF
  IF (HRDSRDIV /= 0.0_JPRB) THEN
    WRITE(UNIT=KULOUT,FMT='('' 1/HRDSRDIV = '',E14.8)') 1.0_JPRB/HRDSRDIV
  ENDIF
  IF (LNHDYN .AND. HRDSRVD /= 0.0_JPRB) THEN
    WRITE(UNIT=KULOUT,FMT='('' 1/HRDSRVD = '',E14.8)') 1.0_JPRB/HRDSRVD
  ENDIF
ENDIF

WRITE(KULOUT,*) '* SUDYN: Semi-implicit scheme.'
WRITE(UNIT=KULOUT,FMT='('' LSIDG = '',L2)') LSIDG
WRITE(UNIT=KULOUT,FMT='('' BETADT = '',E14.8)') BETADT
WRITE(UNIT=KULOUT,FMT='('' SITR   = '',E14.8,'' SITRA  = '',E14.8,'' SIPR   = '',E14.8)') SITR,SITRA,SIPR
WRITE(UNIT=KULOUT,FMT='('' REFGEO = '',E14.8)') REFGEO
WRITE(UNIT=KULOUT,FMT='('' NITERHELM= '',I2)') NITERHELM
WRITE(UNIT=KULOUT,FMT='('' LIMPF = '',L2)') LIMPF

WRITE(KULOUT,*) '* SUDYN: ICI (PC) scheme.'
WRITE(UNIT=KULOUT,FMT='('' NSITER = '',I2)') NSITER

WRITE(KULOUT,*) '* SUDYN: Semi-Lagrangian scheme.'
WRITE(UNIT=KULOUT,FMT='('' NITMP= '',I2)') NITMP
WRITE(UNIT=KULOUT,FMT='('' NVLAG  = '',I8,'' NWLAG  = '',I8,'' NTLAG = '',I8)') NVLAG,NWLAG,NTLAG
WRITE(UNIT=KULOUT,FMT='('' NSVDLAG = '',I8,'' NSPDLAG = '',I8)') NSVDLAG,NSPDLAG
WRITE(UNIT=KULOUT,FMT='('' NSPLTHOI = '',I8)') NSPLTHOI
WRITE(UNIT=KULOUT,FMT='('' LQMW = '',L2,'' LQMHW  = '',L2)') LQMW,LQMHW
WRITE(UNIT=KULOUT,FMT='('' LQMT = '',L2,'' LQMHT  = '',L2)') LQMT,LQMHT
WRITE(UNIT=KULOUT,FMT='('' LQMP = '',L2,'' LQMHP  = '',L2)') LQMP,LQMHP
WRITE(UNIT=KULOUT,FMT='('' LQMPD = '',L2,'' LQMHPD  = '',L2)') LQMPD,LQMHPD
WRITE(UNIT=KULOUT,FMT='('' LQMVD = '',L2,'' LQMHVD  = '',L2)') LQMVD,LQMHVD
WRITE(UNIT=KULOUT,FMT='('' Provisional VMAX1 = '',E14.8,'' Provisional VMAX2  = '',E14.8)') VMAX1,VMAX2
WRITE(UNIT=KULOUT,FMT='('' N.B.: VMAX1, VMAX2 WILL BE RECOMPUTED IN SUSC2B'')')
WRITE(UNIT=KULOUT,FMT='('' VETAON = '',F16.12,'' VETAOX  = '',F16.12)') VETAON,VETAOX
WRITE(UNIT=KULOUT,FMT='('' VESL  = '',E14.8)') VESL
WRITE(UNIT=KULOUT,FMT='('' XIDT  = '',E14.8)') XIDT
WRITE(UNIT=KULOUT,FMT='('' RW2TLFF = '',E14.8)') RW2TLFF
WRITE(UNIT=KULOUT,FMT='('' L2TLFF = '',L2)') L2TLFF
WRITE(UNIT=KULOUT,FMT='('' LSETTLST = '',L2)') LSETTLST
WRITE(UNIT=KULOUT,FMT='('' LSETTLSV = '',L2)') LSETTLSV
WRITE(UNIT=KULOUT,FMT='('' LSETTLS = '',L2)') LSETTLS
WRITE(UNIT=KULOUT,FMT='('' LELTRA = '',L2)') LELTRA
WRITE(UNIT=KULOUT,FMT='('' LSVTSM = '',L2)') LSVTSM
WRITE(UNIT=KULOUT,FMT='('' RPRES_SVTSM ='',E14.8)') RPRES_SVTSM
WRITE(UNIT=KULOUT,FMT='('' LSLINLC1 = '',L2)') LSLINLC1
WRITE(UNIT=KULOUT,FMT='('' LSLINLC2 = '',L2)') LSLINLC2
WRITE(UNIT=KULOUT,FMT='('' LSLINL = '',L2)') LSLINL
WRITE(UNIT=KULOUT,FMT='('' NVSEPC = '',I8,'' NVSEPL = '',I8)') NVSEPC, NVSEPL
IF (LSLAG) THEN
  WRITE(UNIT=KULOUT,FMT='('' NSLDIMK = '',I2)') NSLDIMK
ENDIF

WRITE(KULOUT,*) '* SUDYN: change of variable in dynamics.'
WRITE(UNIT=KULOUT,FMT='('' LADVF = '',L2)') LADVF
WRITE(UNIT=KULOUT,FMT='('' LADVFW = '',L2)') LADVFW
WRITE(UNIT=KULOUT,FMT='('' RCMSLP0 ='',E14.8)') RCMSLP0

WRITE(KULOUT,*) '* SUDYN: option LRUBC.'
WRITE(UNIT=KULOUT,FMT='('' NRUBC = '',I1)') NRUBC
IF (LRUBC) THEN
  WRITE(UNIT=KULOUT,FMT='('' RTEMRB= '',E14.8)') RTEMRB
  WRITE(UNIT=KULOUT,FMT='('' SITRUB= '',E14.8)') SITRUB
  WRITE(UNIT=KULOUT,FMT='('' SIPRUB= '',E14.8)') SIPRUB
ENDIF

WRITE(KULOUT,*) '* SUDYN: deep-layer equations.'
WRITE(UNIT=KULOUT,FMT='('' VCPR ='',E14.8)') VCPR
WRITE(UNIT=KULOUT,FMT='('' VCAK ='',E14.8)') VCAK
WRITE(UNIT=KULOUT,FMT='('' VCTR ='',E14.8)') VCTR

WRITE(KULOUT,*) '* SUDYN: miscellaneous.'
WRITE(UNIT=KULOUT,FMT='('' VNORM  = '',F6.3)') VNORM
WRITE(UNIT=KULOUT,FMT='('' LDRY_ECMWF= '',L2)') LDRY_ECMWF
WRITE(UNIT=KULOUT,FMT='('' NCOMP_CVGQ = '',I1)') NCOMP_CVGQ

WRITE(UNIT=KULOUT,FMT='('' '')')

!     ------------------------------------------------------------------

!*       7.    INITIALIZE SEMI-IMPLICIT AND VERTICAL NORMAL MODES.
!              ---------------------------------------------------

! ky: In the 3D model, when NSTOP=0, the setup of the SI scheme should be
!     called each time we need to call CPG at instant 0 (for example to do
!     diagnostics). This is the case for example if LSDDH=T.
!     The test should be consistent with CNT4 code.

IF (LSLAG) THEN
  IF (LR2D) THEN
    ! XIDT>0 not coded in 2D models.
    RBT=(1.0_JPRB+VESL)*BETADT
  ELSE
    IF (LTWOTL) THEN
      RBT=(1.0_JPRB+VESL)*BETADT*(1.0_JPRB+XIDT)
    ELSE
      RBT=(1.0_JPRB+VESL)*BETADT
    ENDIF
  ENDIF
ELSE
  RBT=BETADT
ENDIF
RBTS2=0.5_JPRB*RBT

IF (ALLOCATED(YRDYN%SIBI)) DEALLOCATE(YRDYN%SIBI)
ALLOCATE(YRDYN%SIBI(NFLEVG,NFLEVG))

IF (.NOT.LELAM) THEN
  IF (.NOT.LR2D) THEN
    ! Setup of the SI scheme for 3D models.
    IF ((NSTOP > 0).OR.LDFI.OR.(NSTOP==0.AND.LSDDH).OR.(NSTOP==0.AND.LWCOU)) THEN
      IF (LNHDYN) THEN
        SITIME=-1.0_JPRB
        CALL SUNHSI(KULOUT,.TRUE.)

        ! Test of convergence of the iterative Helmholtz solver if needed
        LLNH_NOC1=LNH_PDVD.AND.(.NOT.(NDLNPR == 1)).AND.(.NOT.LRNHC1)
        IF (LLNH_NOC1 .AND. NFLEVG>1) THEN
          CALL SUNHSI_TESTCONV
        ENDIF
      ELSE
        CALL SUSI(KULOUT)
      ENDIF
    ENDIF
  ELSE
    ! Setup of the SI scheme for 2D models.
    IF (NSTOP > 0.OR.LDFI) THEN
      SIVP(1)=REFGEO
      IF (LSIDG) THEN
        SITIME=-1.0_JPRB
        CALL SUHEG
      ENDIF
      YRDYN%SIBI(1,1)=1.0_JPRB/SIVP(1)
    ENDIF
  ENDIF ! LR2D
ELSE
  IF (.NOT.LR2D) THEN
    ! Setup of the SI scheme for 3D models.
    IF ((NSTOP > 0).OR.LDFI.OR.(NSTOP==0.AND.LSDDH).OR.(NSTOP==0.AND.LWCOU)) THEN
      IF (LNHDYN) THEN
        SITIME=-1.0_JPRB
        CALL SUNHSI(KULOUT,.TRUE.)

        ! Test of convergence of the iterative Helmholtz solver if needed
        LLNH_NOC1=LNH_PDVD.AND.(.NOT.(NDLNPR == 1)).AND.(.NOT.LRNHC1)
        IF (LLNH_NOC1 .AND. NFLEVG>1) THEN
          CALL SUNHSI_TESTCONV
        ENDIF
      ELSE
        CALL SUSI(KULOUT)
      ENDIF
    ENDIF
  ELSE
    ! LELAM shallow-water model not implemented.
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF ! LR2D
ENDIF ! .NOT.LELAM

!     ------------------------------------------------------------------

!*       8.   INITIALIZE HORIZONTAL DIFFUSION.
!             --------------------------------

IF (NSTOP > 0.OR.LDFI) THEN

  !*     8.1. resolution correction for SLHD

  IF (LSLHD.AND.(.NOT.LSLHD_STATIC)) THEN

    ! rescaling of SLHDA with respect to the generalised (horizontal)
    !  smallest wavenumber times sqrt(2.)
    ! and computing of SLHDD0 with respect of mesh-size (after Leith(1969))

    ZLXY=52349.828_JPRB  ! reference mesh-size at a location where M=1

    ! * NOTE: The proposed setting is valid only for resolutions finer
    !   than 40-50 km of horizontal mesh. When a coarser resolution
    !   is used, the linear formula for SLHDD0 (and SLHDA) has to be
    !   generalized by a saturation above the mentioned limit.
    !   Since it is quite easy to meet this limit when LLSTRSG=.T., 
    !   a temporal fix has been implemented for this option. It has
    !   been experimantally proven as fine for the operational ARPEGE
    !   model configuration at MF (June, 2006). For the other geometries
    !   with LLSTRSG=.T. the SLHD performance is not garranted.
    IF (LLSTRSG) THEN
      YRDYN%SLHDA(1:NGPTOT) =SLHDA0 * ( ZLXY * YRGSGEOM_NB%GM(1:NGPTOT) / SLHDP )**(ZSLHDP1)
      YRDYN%SLHDD0(1:NGPTOT)=SLHDD00 *( ZLXY * YRGSGEOM_NB%GM(1:NGPTOT) / SLHDP )**(ZSLHDP3) &
       & * SQRT(RSTRET/YRGSGEOM_NB%GM(1:NGPTOT))
    ELSE
      ! LAM model or unstretched ARP/IFS.
      YRDYN%SLHDA(1:NGPTOT) =SLHDA0 * ( ZLXY * YRGSGEOM_NB%GM(1:NGPTOT) / SLHDP )**(ZSLHDP1)
      YRDYN%SLHDD0(1:NGPTOT)=SLHDD00 *( ZLXY * YRGSGEOM_NB%GM(1:NGPTOT) / SLHDP )**(ZSLHDP3)
    ENDIF

  ENDIF

  !*     8.2. spectral HD

  IF (LELAM) THEN
    IF (LR2D) THEN
      ! LELAM shallow-water model not implemented.
      CALL ABOR1('SUDYN: ABOR1 CALLED')
    ELSE
      CALL SUEHDF
    ENDIF
  ELSE
    IF (LECMWF) THEN
      CALL SUHDF_EC
    ELSE
      IF (LR2D) THEN
        CALL SUHDF2
      ELSE
        CALL SUHDF
      ENDIF
    ENDIF
  ENDIF

  IF (LSTRHD) THEN
    HDTIME_STRHD=-1.0_JPRB
    CALL SUHDU
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       9.   INITIALIZE RCORDI... ARRAYS.
!             ----------------------------

CALL SURCORDI

!     ------------------------------------------------------------------

!*       10.   INITIALIZE RKRF (RAYLEIGH FRICTION).
!              ------------------------------------

CALL SURAYFRIC

!     ------------------------------------------------------------------

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUDYN',1,ZHOOK_HANDLE)
END SUBROUTINE SUDYN
