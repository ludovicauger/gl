!OCL  SCALAR
SUBROUTINE SUDYN(KULOUT)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMPHY   , ONLY : LMPHYS
USE YOMARPHY , ONLY : LMPA
USE YOMARG   , ONLY : UTSTEP
USE YOMDIM   , ONLY : NFLEVG   ,NSMAX    ,NMSMAX
USE YOMGEM   , ONLY : VAH      ,&
 & NSTTYP   ,RSTRET   ,NGPTOT   ,VP00     ,RNLGINC
USE YOMLUN   , ONLY : NULNAM
USE YOMCT0   , ONLY : NCONF    ,LSLAG    ,LAPRXPK  ,LTWOTL   ,&
 & LNHDYN   ,LELAM    ,LRPLANE  ,LSITRIC  ,&
 & NSTOP    ,LRUBC    ,LVERCOR  ,&
 & LPC_OLD  ,LPC_NESC ,LPC_FULL ,N2DINI
USE YOMCT0B  , ONLY : LECMWF
USE YOMDYNA  , ONLY : LSLHD    ,LGWADV    ,LRDBBC   ,LSLHD_W  ,&
 & LSLHD_T  ,LSLHD_SPD,LSLHD_SVD
USE YOMDYN   , ONLY : GMR      ,SCGMAP   ,&
 & SIVP     ,SITRUB   ,SIPRUB   ,&
 & NVLAG    ,NWLAG    ,NTLAG    ,NSPDLAG  ,&
 & NSVDLAG  ,NITMP    ,NSITER   ,NSREFDH  ,&
 & NDLNPR   ,TSTEP    ,TDT      ,REPS1    ,&
 & REPS2    ,REPSP1   ,LNEWHD   ,RRDXTAU  ,&
 & LREPHD   ,REXPDH   ,HDIRVOR  ,HDIRDIV  ,&
 & HDIRT    ,HDIRQ    ,HDIRO3   ,HDIRPD   ,HDIRVD   ,&
 & HDIRSP   ,HDTIME_STRHD,&
 & HRDIRVOR ,HRDIRDIV ,HRDIRT   ,HRDIRQ   ,HRDIRO3  ,&
 & HRDIRPD  ,HRDIRVD  ,HRDIRSP  ,&
 & HDSRDIV  ,HDSRVOR  ,HDSRVD   ,HRDSRDIV ,HRDSRVOR ,HRDSRVD ,&
 & RDAMPDIV ,RDAMPVOR ,RDAMPT   ,RDAMPQ   ,RDAMPSP  ,&
 & RDAMPVD  ,RDAMPPD  ,RDAMPO3  ,&
 & BETADT   ,REFGEO   ,SIPR     ,&
 & SITR     ,SITRA    ,SITIME   ,SIRPRG   ,SIRPRN   ,&
 & FRANDH   ,SLEVDH   ,SLEVDH2  ,SLEVDH3  ,VNORM    ,&
 & VMAX1    ,VMAX2    ,VESL     ,FLCCRI   ,&
 & RFREIN   ,REPSM1   ,REPSM2   ,RCMSLP0  ,XIDT     ,&
 & VETAON   ,VETAOX   ,&
 & LFREIN   ,LADVF    ,&
 & LIMPF    ,LQMW     ,LQMHW    ,LQMT     ,&
 & LQMHT    ,LQMP     ,LQMHP    ,&
 & LQMPD    ,LQMHPD   ,LQMVD    ,&
 & LQMHVD   ,LRSPLINE_W, LRSPLINE_T, LRSPLINE_SPD,&
 & LRSPLINE_SVD, LRSPLINE_P, &
 & L2TLFF   ,LFREINF  ,NRUBC    ,&
 & LSETTLS  ,LELTRA   ,&
 & RTEMRB   ,RHYDR0   ,&
 & NCURRENT_ITER,&
 & LVERFLT  ,REPSVFVO ,REPSVFDI ,NLEVVF,&
 & VCAK     ,VCTR     ,VCPR     ,LADVFW,&
 & RW2TLFF  ,LVERAVE_HLUV,&
 & SLHDA0   ,SLHDA    ,SLHDB    ,SLHDD0   ,&
 & ALPHINT  ,GAMMAX0  ,GAMMAX   ,SLHDKMAX ,LSTRHD   ,LSIDG    ,&
 & RDAMPHDS ,SDRED    ,&
 & REXPDHS  ,SLEVDHS  ,SLEVDHS2 ,RDAMPDIVS,RDAMPVORS,RDAMPVDS ,&
 & LPC_XIDT ,LSL_UNLPHY_F ,NCOMP_CVGQ ,LDRY_ECMWF,LRHDI_LASTITERPC
USE YOMCST   , ONLY : RD       
USE YOMJG    , ONLY : LJBENER  ,SIBI
USE YOMPPC   , ONLY : LMOVPH
USE YOMWM    , ONLY : FTHSOR
USE YOEPHY   , ONLY : NEPHYS_PCFULL      ,LEPHYS
USE YOMMASS  , ONLY : GMASSI   ,GMASS0   ,GMASS9   ,LMASCOR  ,LMASPRT
USE YOMINI   , ONLY : NEINI
USE YOMDFI   , ONLY : RTDFI, NSTDFI
USE YOMVAR   , ONLY : LJCDFI
USE YOMCVER  , ONLY : LVERTFE  ,LVSPLIP, LSVTSM
USE YOMPONG  , ONLY : NSPONGE
USE TRAJECTORY, ONLY: TSTEP_TRAJ, NSMAX_TRAJ, NSMAX_BACKGR00, NSMAX_BACKGR01, &
 & NSMAX_BACKGR02, NSMAX_BACKGR03
USE YOMSEP   , ONLY : NVSEPC   ,NVSEPL
USE TESTVAR  , ONLY : SETUP_TESTVAR
USE YOMSLD   , ONLY : SLHDP
USE GFL_SUBS , ONLY : SET_GFL_ATTR,PRINT_GFL
USE YOM_YGFL , ONLY : YL, YI, YS, YR, YG, YTKE, YA, YO3,YSRC,YEXT,YQ,NGFL_EXT,&
 & YQ_NL,YI_NL,YS_NL,YR_NL,YG_NL,YTKE_NL,YA_NL,YO3_NL,YSRC_NL,YL_NL, YEXT_NL, &
 & YCPF, YSPF, YCPF_NL, YSPF_NL, NAERO, YAERO, YAERO_NL, NGRG, YGRG, YGRG_NL, &
 & NGFL_FORC, YFORC, YFORC_NL, NGFL_EZDIAG, YEZDIAG, YEZDIAG_NL, NGHG, YGHG,  &
 & YGHG_NL, YCVGQ, YCVGQ_NL , NTRAC , YTRAC , YTRAC_NL, YSDSAT, YSDSAT_NL,    &
 & YCVV, YCVV_NL, YQVA, YQVA_NL, &
 & YUOM, YUAL, YDOM, YDAL, YUEN, YUNEBH, &
 & YUOM_NL, YUAL_NL, YDOM_NL,YDAL_NL, YUEN_NL,YUNEBH_NL
USE YOMSLPHY  ,ONLY : LSLPHY
USE YOMCT3    ,ONLY : LRECALL_SUHDF_IN_CNT4
USE YOMGC    , ONLY : GM
USE YOMSIMPHL, ONLY : LSIMPH

#ifdef DOC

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
!        Mats Hamrud and Philippe Courtier  *ECMWF*

! Modifications
! -------------
!   Original : 87-10-15
!   CLIVE TEMPERTON: 90-01-30 : ORDER OF VERTICAL MODES REVERSED
!   BILL HECKLEY   : 90-06-06 : FIX SIGNS OF VERTICAL MODES
!   MICHEL DEQUE   : 91-03-31 : HORIZONTAL DIFFUSION
!   PASCAL MARQUET : 91-07-07 : REFGEO and REFHEI
!   DOMINIQUE GIARD: 92-01-09 : NEW SCALING OF VERTICAL MODES
!   GABOR RADNOTI  : 92-12-24 : MOVE HOR. DIFF. TO SEPARATE ROUTINE
!   K. YESSAD      : DEC 1992 : adding decentering factor VESL
!                    and logical LVADL for semi-lag scheme.
!   K. YESSAD      : MAR 1993 : adding logical LVADRES.
!   K. YESSAD      : 08/03/93 : adding HDCRDIV,HDCRVOR,HDCRHV,HDCRSV,
!                    NEXPDHC,FRANDHC (additional horizontal diffusion
!                    in not stretched sphere) and call to SUHDG.
!   R. EL Khatib   : 93-04-02 Set-up defaults controled by LECMWF
!   R. El Khatib   : 93-05-06 Set-up through command line
!   R. El Khatib   : 93-05-10 Spectral brake"
!   C. TEMPERTON   : 93-11-01 : NORMV, VNORM for ECMWF
!   Modified 93-12-14 by K. YESSAD: interpolations at medium point for
!                                 semi-lagrangian temperature equation.
!   C. TEMPERTON   : 93-12-20 : interpolation at mid-point for
!                                 semi-Lagrangian moisture equation
!   M. Hortal   : 94-03-23 : interpolation at mid-point for
!                                 semi-Lagrangian momentum equations
!   Modified by K. YESSAD    : OCTOBER 1993. Semi-implicit scheme with
!                              not reduced divergence.
!   Modified by K. YESSAD and R. EL KHATIB: 18/02/1994:
!                    Harmonisation of enhanced diffusions (LFREIN).
!   K. YESSAD: 18/02/1994. Improvement of format prints.
!              Change definition of constants HDIR(...), HDCR(...),
!               now times.
!   K. YESSAD: APRIL 1994. Unified horizontal diffusion
!                          + some cleaning in default values.
!   J.L. Ricard: 7/06/94. Allocation of the array FTHSOR (Physical fields
!                         for animation)
!   M.Tolstykh: 31/08/94: Modified decentering in semi-Lag. scheme.
!   C. Temperton   : 95-02-06 : Two-time-level scheme
!   K. YESSAD (JAN 1995):
!       - Call to SUCUD to initialise weights RCUDWL and RCUDWM for
!         optimised computation of CUD-5 derivatives.
!       - Default value of LVADL set to .T. at METEO-FRANCE.
!       - Split constant part of decentering factor into
!         VESLA for explicit terms and VESL for semi-implicit terms
!         in semi-lagrangian scheme.
!       - Add prints (value of NVINTSL, NITMP, SIQR, NDLNPR).
!   R. BUBNOVA (JAN 1995):
!       - Add integer NSLTOR.
!   K. YESSAD (MARCH 1995):
!       - Optimisation of semi-implicit scheme if variable decentering.
!       - Use new array NSE0 (YOMLAP) to store coefficients in
!         spectral matricial operators (GMR, SCGMAP, SCVESL,
!         Helmholtz and horizontal diffusion LU decompositions).
!   K. YESSAD (OCTOBER 1995):
!       - Add switches for accurate 2TL SL scheme, second-order
!         decentering for 2TL SL scheme, Tanguay-Ritchie modification
!         for SL scheme.
!       - Rewriting according to F90 norms.
!   C. Temperton   : 95-10-13 : New SITR, SIPR for two-time-level scheme
!               and new treatment of orography in continuity equation
!   K. YESSAD (NOV 1995):
!       - Removal of HDC horizontal diffusion scheme.
!       - NEXPDH changed into REXPDH.
!   C. Temperton : 96-03-07 : Removal of time-filtering
!         in two-time-level scheme
!   C. Temperton : 96-04-16 : "Alternative (2nd-order) averaging"
!         and refinement of Coriolis term, both in two-time-level scheme
!   K. YESSAD (MARCH 1996):
!       - New switch LCORAN.
!   Modified by K. YESSAD (AUGUST 1996):
!       - Hermite cubic vertical interpolations for passive scalars.
!         Not yet coded for plane geometry.
!         Not yet coded for CUD-5 scheme.
!       - New variables VETAON and VETAOX to bound vertical position
!         of the origin point. Equivalent of what existed in the
!         cycle 15 is VETAON=VETAOX=1.
!       - Change for some default values (SL and HDIF schemes).
!       - Removal of variable uncentering.
!   M. TOLSTYKH (OCT 1996): Fourier space horizontal diffusion
!   C. Temperton : 96-10-23 : Default timesteps for 2TL scheme
!                             - also default values for T159, T319
!   B.Edgington : 97-06-05 : Include control of mass correction
!   C. Temperton : 97-05-14 : NVLAG=3 and NWLAG=3 for SWE model
!   D. Giard : 97-04_23 : call to SUSTA even if NFLEVG=1 (conf. 923)
!   C. Temperton : 98-01-19 : 2TL SL scheme for SWE model
!   C. Temperton : 98-03-04 : default values of NITMP; prevent use of
!                             LIMPF with stretched or rotated grid
!   J.Boutahar & R.Elkhatib :97-06-16: NH FULL-POS
!   K. YESSAD (98-05-07): use of L2TLFF also for non lagged physics,
!    NSTTYP=2, 3TLSLI scheme.
!   J. Boutahar : 98-06-15 : LJBENER to FALSE in case LELAM
!   K. YESSAD (98-08-05): cleanings.
!       - Removal of NODEC, L2TLAT, L2TLAW.
!       - Redefinition of NVLAG for 2D model:
!         NVLAG<0: Lagrangian formulation of continuity eqn.
!         NVLAG>0: Conventional formulation of continuity eqn.
!       - Redefinition of NWLAG for 2D model for consistency with 3D:
!         NWLAG=1 becomes NWLAG=2.
!       - Cleaning in some tests.
!       - Add LCUTRA in YOMDYN and NAMDYN.
!       - Removal of VESLA.
!       - LEVGO set to F by default for EUL model (if LECMWF=F).
!   K. YESSAD (98-12-04): new option 'lradvtoro'.
!   L. Gerard   : 98-12-07 : RPRESCR (Lvl from which horiz diff >)
!   K. YESSAD (98-12-18): LELTRA also for:
!       - 3D model (LSETTLS = T or F for RHS equations).
!       - 2D model with LSETTLS = T for RHS equations.
!   C. Temperton : 99-01-05 : NVLAG=2 for SWE model
!   R. El Khatib : 99-03-30 : NRUBC
!    + additional correction of K. YESSAD: BETADT has to be reset to 1
!      for SL2TL even if a value different from 1 is specified
!      in the namelist.
!   Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!   R. El Khatib : 99-05-21 default value of BETADT = 1. always. 
!   P. Gauthier  : 99-07-xx additional controls for Jc-dfi
!   C. Temperton : 99-08-16 : Removed redundant NVINTSL,RKROMA,LVADL;
!       check value of NQLAG only if LVENIN is true
!   C. Temperton : 99-08-27 : Allow LIMPF even if NCONF /= 1 !
!   C. Temperton : 99-09-08 : QM defaults true only for NCONF=1
!   C. Temperton : 00-03-24 : NITMP=2 for S/L TL/AD applications
!   C. Temperton : 00-04-11 : Bugfix for ECMWF only: definition of
!       VETAON and VETAOX to be independent of the existence of
!       passive scalars.
!   K. YESSAD : 99-11-17: VMAXTORO expression for ALADIN.
!   M. SZCZECH : 00-04-18: new variables for thermodynamic ozon.
!   D. Giard : 00-07-10 : control of NSITER
!   K. YESSAD:  00-08-07: relaxation of thin layer hypothesis.
!   M. Hortal:  01-11-08: set horizontal diffusion parameters
!   P. Smolikova : 01-03-30: options NPDVAR,NVDVAR for variables in NH.
!   J. PADILLA BARBOSA: 01-03-12: Subroutine SUDFHD
!   J. Masek : 25-05-2002: (NPDVAR, NVDVAR) other than (0, 0) enabled
!   Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!   R. El Khatib : 01-08-07 Pruning options
!   K. YESSAD: 02-03-12 Thin layer hyp relaxation for L2TLFF=T.
!   J. Vivoda:    03-2002: PC schemes for NH dynamics
!   P. Smolikova 02-09-30: variable d4 in NH (NVDVAR=4)
!   J. Masek : 12-10-2002: PC bugfix, SUPONG moved to ALADIN version
!                          of CNT3 (sponge disabled for ARPEGE)
!   Modified 08-2002 C. Smith : use "w" as prognostic variable in the
!    semi-lag advection of vertical divergence in the NH model.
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
!       R. El Khatib : 04-09-30 : No SL features for YCPF/YSPF (diagnostic
!          fields !)
!        M.Hortal      01-Dec-2003 LSVTSM: Stratospheric vertical velocity smoothed
!   March 2005 A. Untch : Aerosols in GFL 
!   April 2005 J. Flemming : Aerosols replaced with GRG in GFL
!   Y. SEITY : 04-11-16 Add new GFL for AROME (SRC)
!   29-Nov-2004 F. Vana  - new setup for diffusions (SLHD and spec)
!                        - new setup for GFL interpolation
!   15-Feb-2005 F. Vana  - Split of the global LSLHD key + 2D spline interp.
!   20-Feb-2005 J. Vivoda  3TL Eul PC scheme, GWADV scheme for PC_FULL
!   15-Sep-2005 F. Vana  - defaults for SLHD
!   K. Yessad (Aug 2005): computation of RKRF now in SURFRIC.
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
! End Modifications
!------------------------------------------------------------------------------

#endif

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV
INTEGER(KIND=JPIM) :: JGFL

LOGICAL :: LL2D
LOGICAL :: LL2TLFFX_NOVC
LOGICAL :: LL2TLFFX_VC
LOGICAL :: LL2TLFFX
LOGICAL :: LL2TLNOANT
LOGICAL :: LL3TLSLI
LOGICAL :: LLN2HYD
LOGICAL :: LL2DPLANE
LOGICAL :: LLT9,LLPT,LLPC
LOGICAL :: LLSTRSG ! .T. => spherical stretched geometry.
LOGICAL :: LL_NOVSPLIP,LL_NOHV,LL_NOSLHD
LOGICAL :: LLAD
LOGICAL :: LLCOMPUTE_CVGQ
LOGICAL :: LLDIAB
LOGICAL :: LPSLHDN  ! .T. preserves SLHD norms with situation before CY31t2

REAL(KIND=JPRB) :: ZEPS, ZSLHDP1, ZSLHDP3, ZLXY, ZTSTEP, ZNOTUSED
REAL(KIND=JPRB) :: SLHDD00

CHARACTER(LEN=12) :: CLSLINT

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "posnam.intfb.h"
#include "sualdynb.intfb.h"
#include "sucslint.intfb.h"
#include "suehdf.intfb.h"
#include "sueldynb.intfb.h"
#include "suhdf.intfb.h"
#include "suhdir.intfb.h"
#include "suhdu.intfb.h"
#include "suheg.intfb.h"
#include "sunhsi.intfb.h"
#include "susavtend.intfb.h"
#include "surcordi.intfb.h"
#include "surfric.intfb.h"
#include "susi.intfb.h"
#include "susmap.intfb.h"
#include "suspgm.intfb.h"
#include "susta.intfb.h"
#include "sutstep.intfb.h"

!     ------------------------------------------------------------------

#include "namdyn.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUDYN',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    Set default values.
!              -------------------
ZNOTUSED=-9999._JPRB

IF (NCONF/100 == 2.OR. NCONF/10 == 42.OR.NCONF/10  == 52) THEN
  LL2D = .TRUE.
ELSE
  LL2D = .FALSE.
ENDIF

LL2DPLANE = NSMAX==0.OR.NMSMAX==0

!        1.1  Time step.

IF (UTSTEP > 0) THEN
  TSTEP=UTSTEP
ELSE
  IF(NSMAX == 639) THEN
    IF(LSLAG) THEN
      IF (LTWOTL) THEN
        TSTEP=600._JPRB
      ELSE
        TSTEP=300._JPRB
      ENDIF
    ELSE
      TSTEP=100._JPRB
    ENDIF
  ELSEIF(NSMAX == 319) THEN
    IF(LSLAG) THEN
      IF (LTWOTL) THEN
        TSTEP=1200._JPRB
      ELSE
        TSTEP=600._JPRB
      ENDIF
    ELSE
      TSTEP=300._JPRB
    ENDIF
  ELSEIF(NSMAX == 213) THEN
    IF(LSLAG) THEN
      IF (LTWOTL) THEN
        TSTEP=1200._JPRB
      ELSE
        TSTEP=600._JPRB
      ENDIF
    ELSE
      TSTEP=300._JPRB
    ENDIF
  ELSEIF(NSMAX == 159) THEN
    IF(LSLAG) THEN
      IF (LTWOTL) THEN
        TSTEP=3600._JPRB
      ELSE
        TSTEP=1800._JPRB
      ENDIF
    ELSE
      TSTEP=600._JPRB
    ENDIF
  ELSEIF(NSMAX == 106) THEN
    IF(LSLAG) THEN
      IF (LTWOTL) THEN
        TSTEP=3600._JPRB
      ELSE
        TSTEP=1800._JPRB
      ENDIF
    ELSE
      TSTEP=900._JPRB
    ENDIF
  ELSEIF(NSMAX == 95) THEN
    IF(LSLAG) THEN
      IF (LTWOTL) THEN
        TSTEP=3600._JPRB
      ELSE
        TSTEP=1800._JPRB
      ENDIF
    ELSE
      TSTEP=1350._JPRB
    ENDIF
  ELSEIF(NSMAX == 63) THEN
    IF(LSLAG) THEN
      IF (LTWOTL) THEN
        TSTEP=3600._JPRB
      ELSE
        TSTEP=1800._JPRB
      ENDIF
    ELSE
      TSTEP=1350._JPRB
    ENDIF
  ELSEIF(NSMAX < 63) THEN
    IF(LSLAG) THEN
      IF (LTWOTL) THEN
        TSTEP=3600._JPRB
      ELSE
        TSTEP=1800._JPRB
      ENDIF
    ELSE
      TSTEP=1800._JPRB
    ENDIF
  ENDIF
  IF (NCONF > 899) TSTEP=1._JPRB
ENDIF
tstep_traj=-1.  ! TSTEP can still be modified
nsmax_traj=nsmax
nsmax_backgr00=nsmax
nsmax_backgr01=nsmax
nsmax_backgr02=nsmax
nsmax_backgr03=nsmax

!        1.2  Temporal filter.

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

!        1.3  Horizontal diffusion.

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
  RDAMPVD=0._JPRB
  RDAMPPD=0._JPRB
  IF(.NOT.LSLAG) THEN
    RRDXTAU=143.3_JPRB
    RDAMPVOR=2.5_JPRB
    RDAMPT  =2.5_JPRB
    RDAMPQ  =2.5_JPRB
  ENDIF
  RDAMPDIVS= 0._JPRB
  RDAMPVORS= 0._JPRB
  RDAMPVDS = 0._JPRB
  RDAMPHDS=1.5_JPRB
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
    RDAMPVDS=1._JPRB
  ELSE
    RDAMPVD=0._JPRB
    RDAMPPD=0._JPRB
    RDAMPVDS=0._JPRB
  ENDIF
  RDAMPDIVS= 0._JPRB
  RDAMPVORS= 0._JPRB
  RDAMPHDS=1.5_JPRB
ENDIF

LREPHD=.FALSE.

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
SLEVDH2=0.01_JPRB
SLEVDH3=100._JPRB/VP00 ! to be tuned later.
NSREFDH=NSMAX

!        1.4  control of mass correction.

LMASCOR=.FALSE.
GMASSI=0._JPRB
GMASS0=0._JPRB
GMASS9=0._JPRB

!        1.5  Enhanced horizontal diffusion.

IF (LECMWF) THEN
  IF(LSLAG) THEN
    LFREIN=.FALSE.
    LFREINF=.FALSE.
  ELSE
    IF(NCONF == 1) THEN
      LFREIN=.TRUE.
      LFREINF=.FALSE.
    ELSE
      LFREIN=.FALSE.
      LFREINF=.TRUE.
    ENDIF
  ENDIF
!        FLCCRI=1.008596614562
  FLCCRI=0.9_JPRB
  RFREIN=2.5_JPRB
ELSE
  IF (LSLAG) THEN
    LFREIN=.FALSE.
  ELSE
    LFREIN=.TRUE.
  ENDIF
  LFREINF=.FALSE.
  FLCCRI=0.9_JPRB
  RFREIN=2.2_JPRB
ENDIF

!        1.6  Other quantities.

REFGEO=100000._JPRB

BETADT=1._JPRB

IF (LECMWF) THEN
  LLN2HYD=.TRUE.
  IF (LL2D) THEN
    XIDT=0.0_JPRB
    LELTRA=.FALSE.
    LADVF=.FALSE.
    RW2TLFF=0.0_JPRB
    LIMPF=.TRUE.
    LSETTLS=LTWOTL
    NITMP=2
  ELSE
    XIDT=0.05_JPRB
    LELTRA=.FALSE.
    RW2TLFF=1.0_JPRB
    LSETTLS=LTWOTL
    IF(LSLAG.AND.LTWOTL) THEN
      LIMPF=.TRUE.
      LADVF=.FALSE.
    ELSE
      LIMPF=.FALSE.
      LADVF=.TRUE.
    ENDIF
    IF (LSETTLS.AND.NCONF == 1) THEN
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
  ! * defaults consistent with XIDT > 0.
  IF (LSLAG.AND.LTWOTL) THEN
    ! * for models with top in the mesosphere (above 1hPa)
    IF (0.5_JPRB*VAH(1) < 100.0_JPRB.OR.LVERTFE) THEN
      SITR=350._JPRB
      SIPR=100000._JPRB
      XIDT=0._JPRB
    ELSE
      SITR=300._JPRB
      SIPR=100000._JPRB
    ENDIF
    SITRA=50._JPRB
  ELSE
    SITR=300._JPRB
    SITRA=SITR
    SIPR=80000._JPRB
  ENDIF
ELSE
  LIMPF=.FALSE.
  LLN2HYD=.FALSE.
  LELTRA=.FALSE.
  IF (LSLAG.AND.LTWOTL.AND.(.NOT.LL2D)) THEN
    ! * SL2TL scheme, 3D model.
    LADVF=.TRUE.
    RW2TLFF=1._JPRB
    LSETTLS=.TRUE.
    NITMP=3
    RCMSLP0=1._JPRB
    XIDT=0.05_JPRB
    VESL=0._JPRB
    SITR=300._JPRB
    SITRA=50._JPRB
    SIPR=100000._JPRB
  ELSEIF (LSLAG.AND.LTWOTL.AND.LL2D) THEN
    ! * SL2TL scheme, 2D model.
    LADVF=.TRUE.
    RW2TLFF=0._JPRB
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
    LSETTLS=.FALSE.
    NITMP=3
    RCMSLP0=1._JPRB
    XIDT=0._JPRB
    VESL=0.1_JPRB
    SITR=350._JPRB
    SITRA=SITR
    SIPR=100000._JPRB
  ELSE
    ! * Eulerian scheme.
    LADVF=.FALSE.
    RW2TLFF=0._JPRB
    LSETTLS=.FALSE.
    NITMP=0
    RCMSLP0=0._JPRB
    XIDT=0._JPRB
    VESL=0._JPRB
    SITR=300._JPRB
    SITRA=SITR
    SIPR=80000._JPRB
  ENDIF
ENDIF

NVLAG=3
NTLAG=3
NWLAG=3
NSPDLAG=3
NSVDLAG=3

IF (LSLAG.AND.NCONF == 1) THEN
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

LRSPLINE_W   = .FALSE.
LRSPLINE_T   = .FALSE.
LRSPLINE_SPD = .FALSE.
LRSPLINE_SVD = .FALSE.
LRSPLINE_P   = .FALSE.

! Remark Filip Vana and K. Yessad:
! the logicals LRSPLINE_[X] are provisionally kept to .FALSE.
! (some validation remains to be done); it is planned to put them
! to .TRUE. if SLHD diffusion, in the future.
!neu ! Use spline interpolation for variables diffused by SLHD
!neu IF(LSLHD_W) LRSPLINE_W   = .TRUE.
!neu IF(LSLHD_T) LRSPLINE_T   = .TRUE.
!neu IF(LSLHD_Q) LRSPLINE_Q   = .TRUE.
!neu IF(LSLHD_SPD) LRSPLINE_SPD = .TRUE.
!neu IF(LSLHD_SVD) LRSPLINE_SVD = .TRUE.
!neu IF(LSLHD_W.AND.LSLHD_T) LRSPLINE_P=.TRUE.
!neu IF(LSLHD_O3) LRSPLINE_O3 = .TRUE.
!neu IF(LSLHD_PREC.OR.LSLHD_CIW.OR.LSLHD_TKE.OR.LSLHD_V) LRSPLINE_V =.TRUE.

NCURRENT_ITER=0
NSITER=0

IF (LECMWF) THEN
  VNORM = 0.04_JPRB
ELSE
  VNORM = 1._JPRB
ENDIF


IF(NFLEVG == 91) THEN
  VMAX1=250._JPRB
  VMAX2=400._JPRB
ELSE
  VMAX1=220._JPRB
  VMAX2=280._JPRB
ENDIF

VETAON=1.0_JPRB
VETAOX=1.0_JPRB

IF (LELAM) THEN
  LJBENER=.FALSE.
ENDIF

RHYDR0=1._JPRB
NDLNPR=0
NRUBC=0
IF (LRUBC) THEN
  RTEMRB=280._JPRB
  SITRUB=0._JPRB
  SIPRUB=0._JPRB
  NDLNPR=1
  NRUBC=1
ENDIF

VCPR=VP00
IF (LVERCOR) THEN
  VCAK=1._JPRB
  VCTR=288.15_JPRB
  LADVFW=(LADVF.OR.LIMPF)
ELSE
  VCAK=0._JPRB
  VCTR=0._JPRB
  LADVFW=.FALSE.
ENDIF

LSL_UNLPHY_F=.NOT.LSLAG
LRHDI_LASTITERPC=.FALSE.

!*       1.7 Physical fields for animation.

IF (LMOVPH) THEN
  ALLOCATE(FTHSOR(NGPTOT))
  WRITE(KULOUT,9990) 'FTHSOR   ',SIZE(FTHSOR   ),SHAPE(FTHSOR   )
  FTHSOR=0._JPRB
ENDIF

!*       1.8 Vertical filter.

IF (LECMWF) THEN
  IF(LSLAG.AND.NCONF == 1 .AND..NOT.LVERTFE) THEN
    NLEVVF=1
! apply vertical filter only for levels above about 5hPa
    IVERFLT: DO JLEV=1,NFLEVG
      IF(0.5_JPRB*(VAH(JLEV-1)+VAH(JLEV)) >= 500.0_JPRB) THEN
        NLEVVF=JLEV
        EXIT IVERFLT
      ENDIF
    ENDDO IVERFLT
    IF(NLEVVF > 1) THEN
      LVERFLT=.TRUE.
      REPSVFVO=0.005_JPRB
      REPSVFDI=0.01_JPRB
    ELSE
      LVERFLT=.FALSE.
      REPSVFVO=0.0_JPRB
      REPSVFDI=0.0_JPRB
    ENDIF
  ELSE
    LVERFLT=.FALSE.
    REPSVFVO=0.0_JPRB
    REPSVFDI=0.0_JPRB
    NLEVVF=1
  ENDIF      
ELSE
  LVERFLT=.FALSE.
  REPSVFVO=0.0_JPRB
  REPSVFDI=0.0_JPRB
  NLEVVF=1
ENDIF
!*       1.8.1 Smoothing of the vertical velocity in the trajectory computation
!*               in pure pressure levels

IF(LECMWF) THEN
  IF(NSMAX > 500 .AND. NCONF == 1) THEN
    LSVTSM=.TRUE.
  ELSE
    LSVTSM=.FALSE.
  ENDIF
ELSE
  LSVTSM=.FALSE.
ENDIF

!*       1.9 Specific variables for NH model.

LVERAVE_HLUV=.FALSE.

!        1.10  INITIAL VALUES FOR SAFE VERTICAL SEPARATION FOR UPDATES
!              (VECTORIZATION AF ADJOINT SEMILAGRANGIEN)

NVSEPC=4
NVSEPL=2

!*       1.11 Semi Lagrangian diffusion (SLHD)

SLHDA0  =  0.25_JPRB
SLHDB   =  4.0_JPRB
SLHDKMAX=  1.0_JPRB
ALPHINT =  0.15_JPRB
GAMMAX0 =  0.15_JPRB

REXPDHS =  6.0_JPRB
SLEVDHS=0.25_JPRB
SLEVDHS2=0.01_JPRB

SDRED=1._JPRB

IF(LSLHD_W .OR. LSLHD_SVD) RDAMPHDS= 1.5_JPRB - RNLGINC * 0.5_JPRB
IF(LSLHD_W) THEN
  RDAMPDIVS= 1._JPRB
  RDAMPVORS= 5._JPRB
ENDIF
IF(LSLHD_SVD) RDAMPVDS = 1._JPRB
IF(YQ_NL%LSLHD) RDAMPQ= 0._JPRB

! The following ones are local in SUDYN and are also present in NAMDYN.
ZSLHDP1 = 1.7_JPRB
ZSLHDP3 = 0.6_JPRB
SLHDD00 = 0.000065_JPRB
LPSLHDN=.TRUE.  ! Maintains continuity with situation before CY31T2

! Initialisation of NCOMP_CVGQ : switch for computation of Moisture Convergence 
! for french deep convection scheme
! NCOMP_CVGQ        :  0 ==> YQ must be spectral and derivative are used 
!                 1 ==> YQ unspecified and YCVGQ spectral 
!                 2 ==> YQ unspecified and YCVGQ grid point, SL computation are performed

NCOMP_CVGQ=0

IF (LECMWF.AND.(.NOT.LNEWHD)) CALL SUHDIR

IF (LECMWF) THEN
  LDRY_ECMWF=.TRUE.
ELSE
  LDRY_ECMWF=.FALSE.
ENDIF
!     ------------------------------------------------------------------

!*       2.    Modify default values.
!              ----------------------

!        2.1   Read namelist.

CALL POSNAM(NULNAM,'NAMDYN')
READ(NULNAM,NAMDYN)

!        2.2   Overwrite namelist with command line arguments

IF (UTSTEP > 0) THEN
  IF (TSTEP /= UTSTEP) THEN
    TSTEP=UTSTEP
    WRITE(KULOUT,*) 'TSTEP   OVERWRITTEN BY COMAND LINE'
  ENDIF
ENDIF

! This should go in suvar but it seems that
! TSTEP is not known yet when suvar is called...
IF (tstep_traj<0) tstep_traj=tstep

WRITE(KULOUT,*)'SUDYN: TSTEP_TRAJ,TSTEP=',tstep_traj,tstep
IF (TSTEP /= 0._JPRB) THEN
  IF (MOD(tstep_traj,tstep)/=0) &
   & CALL ABOR1('SUDYN: TSTEP_TRAJ has to be a multiple of TSTEP')  
ENDIF
WRITE(KULOUT,*)'SUDYN: NSMAX_TRAJ,NSMAX=',nsmax_traj,nsmax
IF (nsmax_traj>nsmax) CALL ABOR1('SUDYN: nsmax_traj>nsmax not possible')
WRITE(KULOUT,*)'SUDYN: NSMAX_BACKGR00, NSMAX_BACKGR01, NSMAX_BACKGR02, NSMAX_BACKGR03=',&
 & NSMAX_BACKGR00, NSMAX_BACKGR01, NSMAX_BACKGR02, NSMAX_BACKGR03

! This should go in suvar but it seems that
! TSTEP is not known yet when suvar is called...
CALL SETUP_TESTVAR

!*       2.3   Reset variables and test

ZEPS=100.0_JPRB*TINY(1.0_JPRB)
LLSTRSG=(.NOT.LELAM).AND.(ABS(RSTRET-1.0_JPRB)>ZEPS)
LSTRHD=LLSTRSG.AND.(NCONF<900)
LSIDG=LLSTRSG.AND.(NCONF<900)

IF(LLN2HYD) THEN
  IF(NFLEVG == 90) THEN
    RHYDR0=0.163_JPRB
  ELSE
    RHYDR0=LOG(2.0_JPRB)
  ENDIF
ENDIF
TDT=TSTEP

IF (NSREFDH == NSMAX) THEN
  SLEVDH2=SLEVDH
  SLEVDHS2=SLEVDHS
ENDIF

IF (.NOT.LTWOTL) THEN
  ! * Overwrite SITRA by SITR.
  SITRA=SITR
ENDIF

!      HD setup - the new way 

IF ((LECMWF .AND. LNEWHD) .OR. (.NOT. LECMWF)) THEN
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
  CALL SUHDIR
ELSE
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
  ! for the time being, no SLHD in this case
  HDSRDIV=0._JPRB
  HDSRVOR=0._JPRB
  HDSRVD =0._JPRB
  HRDSRDIV=0._JPRB
  HRDSRVOR=0._JPRB
  HRDSRVD =0._JPRB
ENDIF

IF (NCONF/100 == 1 .AND. LJCDFI) THEN
  IF (TSTEP /= RTDFI .OR. NSTOP /= 2*NSTDFI) THEN
    WRITE(KULOUT,*) ' INCONSISTENCY BETWEEN FILTER AND ASSIMILATION SPANS'
    WRITE(KULOUT,*) RTDFI,2*NSTDFI,' VERSUS ',TSTEP,NSTOP
    CALL ABOR1('SUDYN: PB WITH NAMDFI AND NAMDYN FOR JC-DFI')
  ENDIF
ENDIF

IF (LL2D) THEN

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
  IF (LTWOTL.AND..NOT.(LADVF.OR.LIMPF)) THEN
    WRITE(KULOUT,*) 'FOR 2TL, LADVF OR LIMPF MUST BE TRUE.'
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

ELSE

! * N[X]LAG out of bounds?
  IF (NVLAG < 2.OR.NVLAG > 3) THEN
    WRITE(KULOUT,*) '3D MODEL. NVLAG MUST BE BETWEEN 2 AND 3.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF (NWLAG < 2.OR.NWLAG > 3) THEN
    WRITE(KULOUT,*) '3D MODEL. NWLAG MUST BE BETWEEN 2 AND 3.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF (NTLAG < 2.OR.NTLAG > 3) THEN
    WRITE(KULOUT,*) '3D MODEL. NTLAG MUST BE BETWEEN 2 AND 3.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF (LNHDYN.AND.(NSPDLAG < 2.OR.NSPDLAG > 3)) THEN
    WRITE(KULOUT,*) '3D MODEL. NSPDLAG MUST BE BETWEEN 2 AND 3.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF (LNHDYN.AND.(NSVDLAG < 2.OR.NSVDLAG > 3)) THEN
    WRITE(KULOUT,*) '3D MODEL. NSVDLAG MUST BE BETWEEN 2 AND 3.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
! * Use LSETTLS=T when not coded?
  IF (LSETTLS.AND..NOT.(NWLAG == 3.AND.NTLAG == 3.AND.NVLAG == 3 &
     & .AND.LTWOTL)) THEN  
    WRITE(KULOUT,*) 'LSETTLS ONLY WORKS WITH NWLAG=NTLAG=NVLAG=3'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF (LNHDYN.AND.LSETTLS.AND..NOT.(NSPDLAG == 3.AND.NSVDLAG == 3 &
     & .AND.LTWOTL)) THEN  
    WRITE(KULOUT,*) 'LSETTLS ONLY WORKS WITH NSPDLAG=NSVDLAG=3'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
! *  Proper use of LADVF/LIMPF?
  IF (LADVF.AND.LIMPF) THEN
    WRITE(KULOUT,*) 'LADVF and LIMPF CANNOT BOTH BE TRUE.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF ((LTWOTL.AND..NOT.(LADVF.OR.LIMPF)).AND..NOT.LL2DPLANE) THEN
    WRITE(KULOUT,*) 'FOR 2TL, LADVF OR LIMPF MUST BE TRUE.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF (LIMPF.AND.(NSTTYP /= 1.OR.LLSTRSG)) THEN
    WRITE(KULOUT,*) 'LIMPF CANNOT BE USED WITH TILTING OR',' STRETCHING.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
! * Use LHVO3 when not coded?
  IF (YO3_NL%LHV.AND.LRPLANE) THEN
    WRITE(KULOUT,*) 'YO3_NL%LHV=T NOT CODED FOR PLANE GEOMETRY.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
! * Proper use of LSITRIC?
  IF (LSITRIC.AND.(LIMPF.OR.LSIDG)) THEN
    WRITE(KULOUT,*) 'LSITRIC MUST BE FALSE.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF

! * Use Eulerian scheme with options only available in SL?
  IF(YI%LADV.AND..NOT.LSLAG) THEN
    WRITE(KULOUT,*) ' YI%LADV=TRUE NOT ALLOWED IN EULERIAN.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF(YL%LADV.AND..NOT.LSLAG) THEN
    WRITE(KULOUT,*) ' YL%LADV=TRUE NOT ALLOWED IN EULERIAN.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF(YA%LADV.AND..NOT.LSLAG) THEN
    WRITE(KULOUT,*) ' YA%LADV=TRUE NOT ALLOWED IN EULERIAN.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF(YS%LADV.AND..NOT.LSLAG) THEN
    WRITE(KULOUT,*) ' YS%LADV=TRUE NOT ALLOWED IN EULERIAN.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF(YG%LADV.AND..NOT.LSLAG) THEN
    WRITE(KULOUT,*) ' YG%LADV=TRUE NOT ALLOWED IN EULERIAN.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF(YR%LADV.AND..NOT.LSLAG) THEN
    WRITE(KULOUT,*) ' YR%LADV=TRUE NOT ALLOWED IN EULERIAN.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF(YTKE%LADV.AND..NOT.LSLAG) THEN
    WRITE(KULOUT,*) ' YTKE%LADV=TRUE NOT ALLOWED IN EULERIAN.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF(YSRC%LADV.AND..NOT.LSLAG) THEN
    WRITE(KULOUT,*) ' YSRC%LADV=TRUE NOT ALLOWED IN EULERIAN.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF

  IF(YO3%LGP.AND..NOT.LSLAG.AND.NSTOP > 0) THEN
    WRITE(KULOUT,*) ' YO3%LGP=TRUE NOT ALLOWED IN EULERIAN.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  DO JGFL=1,NAERO
    IF(YAERO(JGFL)%LGP.AND..NOT.LSLAG.AND.NSTOP > 0) THEN
      WRITE(KULOUT,*) ' GRIDPOINT AEROSOLS NOT ALLOWED IN EULERIAN.' 
      CALL ABOR1('SUDYN: ABOR1 CALLED')
    ENDIF
  ENDDO
  DO JGFL=1,NGHG
    IF(YGHG(JGFL)%LGP.AND..NOT.LSLAG.AND.NSTOP > 0) THEN
      WRITE(KULOUT,*) ' GRIDPOINT GREENHOUSE GASES NOT ALLOWED IN EULERIAN.' 
      CALL ABOR1('SUDYN: ABOR1 CALLED')
    ENDIF
  ENDDO
  DO JGFL=1,NTRAC
    IF(YTRAC(JGFL)%LGP.AND..NOT.LSLAG.AND.NSTOP > 0) THEN
      WRITE(KULOUT,*) ' GRIDPOINT GREENHOUSE GASES NOT ALLOWED IN EULERIAN.'
      CALL ABOR1('SUDYN: ABOR1 CALLED')
    ENDIF
  ENDDO
  DO JGFL=1,NGRG
    IF(YGRG(JGFL)%LGP.AND..NOT.LSLAG.AND.NSTOP > 0) THEN
      WRITE(KULOUT,*) ' GRIDPOINT GEMS-GRG NOT ALLOWED IN EULERIAN.'
      CALL ABOR1('SUDYN: ABOR1 CALLED')
    ENDIF
  ENDDO
! * Use RCMSLP0 /= 0 when not available?
  IF ((RCMSLP0 /= 0.0_JPRB).AND.(.NOT.LSLAG)) THEN
    WRITE(KULOUT,*) 'RCMSLP0 /= ZERO CAN BE USED ONLY FOR SL SCHEME.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF

ENDIF

! * Warning: with ECMWF, LNEWHD=.F., nam. param. RRDXTAU is ignored
IF (LECMWF.AND..NOT.LNEWHD) THEN
  WRITE(KULOUT,*) 'WARNING: LNEWHD=.F. => RRDXTAU IGNORED (IF SET)'
ENDIF

!     Check settings of BETADT and XIDT.
!     Reset VESL to zero when XIDT is non zero.
!     Reset BETADT to 1 for SL2TL if a value different from 1 has been
!      specified in the namelist.
!     Set LPC_XIDT according to XIDT and LPC_FULL.
IF (LL2D) THEN
  XIDT=0._JPRB
  IF(N2DINI == 11) BETADT=0.0_JPRB
ELSE
  IF (LSLAG.AND.LTWOTL) THEN
    BETADT=1._JPRB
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

LPC_XIDT=LPC_FULL.AND.(XIDT > 0.0_JPRB)

!      Check RW2TLFF and reset if necessary; compute L2TLFF:
!      Refined computation of 2*Omega*Vec*r can be activated only if:
!      - 3TL SLI scheme, LADVF=.T. or 2TL SL scheme, LADVF=.T. if LVERCOR=.F.
!        3TL SLI scheme, (LADVF=.T. or LADVFW=.T.) or
!        2TL SLI scheme, (LADVF=.T. or LADVFW=.T.) if LVERCOR=.T.
!      - NWLAG=3.

LL2TLFFX_NOVC=(RW2TLFF > 0._JPRB).AND.(.NOT.LVERCOR).AND.LADVF
LL2TLFFX_VC=(RW2TLFF > 0._JPRB).AND.LVERCOR.AND.(LADVF.OR.LADVFW)
LL2TLFFX=LL2TLFFX_NOVC.OR.(LL2TLFFX_VC.AND.(NCONF == 1))
LL3TLSLI=LSLAG.AND.(.NOT.LTWOTL)
LL2TLNOANT=LSLAG.AND.LTWOTL
IF ((LL3TLSLI.OR.LL2TLNOANT).AND.(NWLAG == 3).AND.LL2TLFFX) THEN
! * cases where l2tlff=.true. is available and asked for.
  IF (NCONF == 1) THEN
!   - case where l2tlff=.true. and all values of rw2tlff are available.
    L2TLFF=.TRUE.
  ELSE
!   - case where (l2tlff=.true.; rw2tlff=1.) is available, but not
!     rw2tlff different from one if non-zero => reset RW2TLFF to one.
    L2TLFF=.TRUE.
    RW2TLFF=1.0_JPRB
  ENDIF
ELSE
! * cases where either l2tlff=.true. is not available or not asked for.
  L2TLFF=.FALSE.
  RW2TLFF=0.0_JPRB
ENDIF

SIRPRG=RD*SITR
SIRPRN=1.0_JPRB/SIPR

! * Use negative value or zero value for REFGEO?
IF (REFGEO <= 0.0_JPRB) THEN
  CALL ABOR1(' SUDYN : REFGEO MUST BE GREATER THAN 0.')
ENDIF

! * Use negative value or zero value for VNORM?
IF (VNORM <= 0.0_JPRB) THEN
  WRITE(UNIT=KULOUT,FMT=&
   & '('' WRONG CHOICE FOR THE SCALING OF VERTICAL EIGENMODES '')')  
  WRITE(KULOUT,*) 'VNORM must be > 0'
  CALL ABOR1('SUDYN : ABOR1 CALLED')
ENDIF

! *  Use LPC_NESC when not available?
IF( LPC_NESC.AND..NOT.LPC_FULL )THEN
  WRITE(KULOUT,*) 'LPC_NESC (nonetrapolating scheme)', &
   & ' HAS MEANING ONLY WITH PC SCHEME LPC_FULL'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF
IF( LPC_NESC.AND.LSETTLS )THEN
  WRITE(KULOUT,*) 'LPC_NESC cannot be used with LSETTLS'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF
! * Use "not yet coded" LPC_XIDT=true when LGWADV=true?
IF (LPC_XIDT.AND.LGWADV) THEN
  WRITE(KULOUT,*) ' LPC_XIDT=true is not yet coded for LGWADV=true.'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF
! * Use "not yet coded" LPC_XIDT=true
!   for hydrostatic SL2TL model with LPC_FULL=T ?
IF ((.NOT.LNHDYN).AND.(LSLAG.AND.LTWOTL).AND.LPC_FULL.AND.LPC_XIDT) THEN
  WRITE(KULOUT,*) ' LPC_XIDT=true does not yet work properly'
  WRITE(KULOUT,*) ' for hydrostatic model with SL2TL and LPC_FULL=T.'
  WRITE(KULOUT,*) ' Retry with XIDT=0.'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF
! * Use "not yet coded" LPC_XIDT=true
!   for NH SL2TL model with LPC_FULL=T and LRDBBC=T?
IF (LNHDYN.AND.(LSLAG.AND.LTWOTL).AND.LPC_FULL.AND.LPC_XIDT.AND.LRDBBC) THEN
  WRITE(KULOUT,*) ' LPC_XIDT=true does not yet work properly'
  WRITE(KULOUT,*) ' for NH model with SL2TL and LPC_FULL=T and LRDBBC=T.'
  WRITE(KULOUT,*) ' Retry with XIDT=0.'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF
! *  Use LPC_OLD when not available?
IF( LPC_OLD.AND..NOT.LNHDYN )THEN
  WRITE(KULOUT,*) &
   & 'Old D3 Predictor/Corrector (LPC_OLD) works for NH dynamics only'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF
! * Consistency between NSITER and (LPC_OLD or LPC_FULL or LRUBC):
IF (NSITER < 0) THEN
  WRITE(KULOUT,*) 'Negative value of NSITER is not allowed'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF
IF( NSITER==0.AND.((LPC_OLD.AND.LNHDYN).OR.LPC_FULL) )THEN
  WRITE(KULOUT,*) 'No iterations NSITER=0 but LPC_OLD or LPC_FULL is .T.'
  WRITE(KULOUT,*) 'A lot of meaningless allocations'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF
IF( NSITER>0.AND..NOT.((LPC_OLD.AND.LNHDYN).OR.LPC_FULL))THEN
  WRITE(KULOUT,*) 'dynamics with NSITER>0 needs LPC_OLD or LPC_FULL'          
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF
IF( LRUBC .AND. NSITER==0) THEN
  WRITE(KULOUT,*) 'When LRUBC=true, at least one PC scheme must be plugged on'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF
! * Check that one (and no more) PC scheme is plugged on.
IF( LPC_OLD.AND.LPC_FULL )THEN
  WRITE(KULOUT,*) 'Two versions of iterative scheme are ON'          
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF
! * Use LPC_FULL for leap-frog schemes?
IF ((.NOT.LTWOTL.AND.LSLAG).AND.LPC_FULL.AND.(NSITER>0)) THEN
  WRITE(KULOUT,*) 'P/C scheme not yet coded for 3TL LSLAG scheme'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF
! * Use improper options for NH dynamics?
IF(LNHDYN) THEN
  IF(LAPRXPK) THEN
    WRITE(KULOUT,*) 'You have a wrong option for full-level'
    WRITE(KULOUT,*) 'pressures. LAPRXPK must be .F. in NH dyn.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF(NDLNPR /= 1) THEN
    WRITE(KULOUT,*) 'NH dyn cannot work with your NDLNPR.'
    WRITE(KULOUT,*) 'Set it to 1, please.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
ENDIF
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

! Check consistency of "VCAK", "VCTR" and LADVFW with "LVERCOR".
! LVERCOR = .TRUE.  ==> no additional change.
! LVERCOR = .FALSE. ==> VCAK and VCTR are reset to zero.
!                       LADVFW is reset to .FALSE.
IF (.NOT.LVERCOR) THEN
  VCAK=0._JPRB
  VCTR=0._JPRB
  LADVFW=.FALSE.
ENDIF

LMASPRT=LMASCOR

! Reset LVERAVE_HLUV to "false" for hydrostatic model.
IF (.NOT.LNHDYN) LVERAVE_HLUV=.FALSE.

!      Check NSREFDH and (SLEVDH2,SLEVDHS2):

IF ((NSREFDH /= NSMAX) .AND. LELAM) THEN
  ! * Use (NSREFDH /= NSMAX) in ALADIN (not coded)?
  WRITE(KULOUT,*) 'Case NSREFDH /= NSMAX is not coded in ALADIN.'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF

IF ( (SLEVDH2 > SLEVDH) .OR. (SLEVDHS2 > SLEVDHS) ) THEN
  ! * Use (SLEVDH2 > SLEVDH) or (SLEVDHS2 > SLEVDHS) (not coded)?
  WRITE(KULOUT,*) 'SLEVDH2 must be <= SLEVDH.'
  WRITE(KULOUT,*) 'SLEVDHS2 must be <= SLEVDHS.'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF


!      Check SLHD:

IF (LSLHD) THEN
  ! * Use ALPHINT out of interval [0;0.5]?
  IF ((ALPHINT < 0.0_JPRB ).OR.(ALPHINT > 0.5_JPRB )) THEN
    WRITE(KULOUT,*) &
     & 'SUDYN WARNING: ALPHINT should be within interval <0,0.5> !'  
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  ! * Use GAMMAX0 out of interval [0;1]?
  IF ((GAMMAX0 < 0.0_JPRB ).OR.(GAMMAX0 > 1.0_JPRB )) THEN
    WRITE(KULOUT,*) &
     & 'SUDYN WARNING: GAMMAX0 should be within interval <0,1> !'  
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  ! * Use SLHDKMAX out of interval [0;5]?
  IF ((SLHDKMAX < 0.0_JPRB ).OR.(SLHDKMAX > 5._JPRB)) THEN
    WRITE(KULOUT,*) &
     & 'SUDYN WARNING: SLHDKMAX is restricted to interval <0,5>'  
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  ! * Use SDRED out of interval [0;1]?
  IF ((SDRED < 0.0_JPRB ).OR.(SDRED > 1.0_JPRB )) THEN
    WRITE(KULOUT,*) &
     & 'SUDYN WARNING: SDRED should be within interval <0,1> !'  
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  ! * Use SLHDKMAX > 1?
  IF (SLHDKMAX  > 1.0_JPRB ) THEN
    WRITE(KULOUT,*) &
     & 'SUDYN WARNING!: SLHDKMAX bigger than 1. should cause',&
     & ' unpredictable consequences!'  
  ENDIF
  IF (.NOT.LELAM .AND. LSLHD_SVD .AND. (RDAMPVDS /= 0._JPRB)) THEN
    WRITE(KULOUT,*) &
     & 'SUDYN WARNING!: When LNHDYN and SLHD are TRUE on sphere',&
     & 'the supporting diffusion of SVD is not coded yet!'
  ENDIF
ENDIF

! * Use SLHD with vertical Hermite cubic interpolations?
IF (YO3_NL%LSLHD.AND.YO3_NL%LHV) THEN
  WRITE(KULOUT,*) &
   & 'SUDYN WARNING: when YO3%LSLHD_NL=T,',&
   & 'vertical Hermite cubic interpolations cannot be used.'  
  WRITE(KULOUT,*) 'All the Y[X]_NL%LHV must be reset to .F.'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF

! * Use SLHD with vertical spline cubic interpolations?
IF (YO3_NL%LSLHD.AND.LVSPLIP) THEN
  WRITE(KULOUT,*) &
   & 'SUDYN WARNING: when YO3_NL%LSLHD=T,',&
   & 'vertical spline cubic interpolations cannot be used.'  
  WRITE(KULOUT,*) 'All Y[X]_NL%LVSPLIP must be reset to .F.'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF

! * CVGQ for french deep convection scheme:

! ky: definition of LLCOMPUTE_CVGQ must be the same everywhere in the code.
!     (also in CPPHINP).
LLCOMPUTE_CVGQ=LMPHYS.AND.(.NOT.LMPA)

IF (LLCOMPUTE_CVGQ) THEN
  ! * Try to compute an Eulerian CVGQ with spectral YQ-GFL when YQ is
  !   available only in grid-point space?
  IF ((NCOMP_CVGQ==0) .AND. YQ%LGP .AND. (NSTOP>0.OR.NEINI>0)) THEN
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
  IF ((NCOMP_CVGQ > 0) .AND. (.NOT.LSLAG) .AND. (NSTOP>0.OR.NEINI>0)) THEN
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

!     ------------------------------------------------------------------

!*       3.    INITIALIZE STANDARD ATMOSPHERE.
!              -------------------------------

CALL SUSTA

!     ------------------------------------------------------------------

!*       4.    ALLOCATE SOME ARRAYS.
!              ---------------------

IF (NSTOP > 0.OR.NEINI /= 0) THEN
  IF (LELAM) THEN
    CALL SUELDYNB
  ELSE
    CALL SUALDYNB
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       5.    INITIALIZE COEFFICIENTS FOR SPECTRAL MULTIPLICATIONS
!              BY POLYNOMIAL EXPRESSIONS OF GM (GM=MAP FACTOR).
!              ----------------------------------------------------

IF (NSTOP > 0.OR.NEINI /= 0) THEN
  IF (LSIDG) THEN
    CALL SUSMAP(KULOUT,SCGMAP(1,1),SCGMAP(1,2),SCGMAP(1,3))
  ENDIF
  IF (LSTRHD) THEN
    CALL SUSPGM(KULOUT,GMR(1,1),GMR(1,2))
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       5bis. INITIALIZE POINTERS TO SAVE ECMWF PHYSICAL TENDENCIES
!              -----------------------------------------------------

CALL SUSAVTEND

!     ------------------------------------------------------------------

!*       6.    Print final values.
!              -------------------

WRITE(UNIT=KULOUT,FMT='('' MODULE YOMDYN '')')
WRITE(UNIT=KULOUT,FMT='('' TSTEP  = '',E14.8 &
 & ,'' TDT    = '',E14.8 )') TSTEP,TDT  
WRITE(UNIT=KULOUT,FMT='('' REPS1  = '',E14.8 &
 & ,'' REPS2  = '',E14.8)') REPS1 ,REPS2  
WRITE(UNIT=KULOUT,FMT='('' REPSM1  = '',E14.8 &
 & ,'' REPSM2  = '',E14.8 &
 & ,'' REPSP1  = '',E14.8)')&
 & REPSM1,REPSM2,REPSP1  
WRITE(UNIT=KULOUT,FMT='('' LNEWHD  = '',L2 &
 & '' LREPHD = '',L2,'' RRDXTAU = '',E14.8)')&
 & LNEWHD,LREPHD,RRDXTAU
WRITE(UNIT=KULOUT,FMT='('' RDAMPVOR = '',E14.8 &
 & ,'' RDAMPDIV = '',E14.8)')&
 & RDAMPVOR,RDAMPDIV  
WRITE(UNIT=KULOUT,FMT='('' RDAMPT   = '',E14.8 &
 & ,'' RDAMPQ   = '',E14.8)')&
 & RDAMPT,RDAMPQ  
WRITE(UNIT=KULOUT,FMT='(A,E14.8)') ' RDAMPO3 = ', RDAMPO3
WRITE(UNIT=KULOUT,FMT='('' RDAMPPD  = '',E14.8 &
 & ,'' RDAMPVD  = '',E14.8)')&
 & RDAMPPD,RDAMPVD  
WRITE(UNIT=KULOUT,FMT='('' RDAMPSP  = '',E14.8)') RDAMPSP  
WRITE(UNIT=KULOUT,FMT='('' HDIRVOR = '',E14.8 &
 & ,'' HDIRDIV = '',E14.8)')&
 & HDIRVOR,HDIRDIV  
WRITE(UNIT=KULOUT,FMT='('' HDIRT   = '',E14.8 &
 & ,'' HDIRQ   = '',E14.8)')&
 & HDIRT,HDIRQ  
WRITE(UNIT=KULOUT,FMT='(A,E14.8)') ' HDIRO3 = ', HDIRO3
WRITE(UNIT=KULOUT,FMT='('' HDIRPD  = '',E14.8 &
 & ,'' HDIRVD  = '',E14.8)')&
 & HDIRPD,HDIRVD  
WRITE(UNIT=KULOUT,FMT='('' HDIRSP  = '',E14.8)') HDIRSP  
WRITE(UNIT=KULOUT,&
 & FMT='('' REXPDH = '',E14.8,'' FRANDH = '',E14.8)')&
 & REXPDH,FRANDH  
WRITE(UNIT=KULOUT,FMT='(&
 & '' SLEVDH = '',E14.8,'' SLEVDH2 = '',E14.8 &
 & ,'' SLEVDH3 = '',E14.8 &
 & ,'' NSREFDH = '',I3)')&
 & SLEVDH,SLEVDH2,SLEVDH3,NSREFDH  
WRITE(UNIT=KULOUT,FMT='('' LSTRHD = '',L2)') LSTRHD
WRITE(UNIT=KULOUT,FMT='('' LSIDG = '',L2)') LSIDG
WRITE(UNIT=KULOUT,FMT='('' BETADT = '',E14.8,'' XIDT = '',E14.8 &
 & ,'' SITR   = '',E14.8 &
 & ,'' SITRA  = '',E14.8 &
 & ,'' SIPR   = '',E14.8 &
 & ,'' NSITER = '',I2)')&
 & BETADT,XIDT,SITR,SITRA,SIPR,NSITER  
WRITE(UNIT=KULOUT,FMT='('' LPC_XIDT  = '',L2)') LPC_XIDT
WRITE(UNIT=KULOUT,FMT='('' NITMP= '',I2)') NITMP
WRITE(UNIT=KULOUT,FMT='('' REFGEO = '',E14.8 &
 & ,'' NVLAG  = '',I8,'' NWLAG  = '',I8 &
 & ,'' NTLAG = '',I8)')&
 & REFGEO,NVLAG,NWLAG,NTLAG  
WRITE(UNIT=KULOUT,FMT='('' NSVDLAG = '',I8 &
 & ,'' NSPDLAG = '',I8)') NSVDLAG,NSPDLAG  

!WRITE(UNIT=KULOUT,FMT='('' LQMW = '',L2 &
! & ,'' LQMHW  = '',L2,'' LQMT  = '',L2,'' LQMHT  = '',L2 &
! & ,'' LQMQ = '',L2,'' LQMHQ = '',L2)')&
! & LQMW,LQMHW,LQMT,LQMHT,LQMQ,LQMHQ  
!WRITE(UNIT=KULOUT,FMT='('' LQMP = '',L2 &
! & ,'' LQMHP  = '',L2,'' LQMV  = '',L2,'' LQMHV  = '',L2)')&
! & LQMP,LQMHP,LQMV,LQMHV  
!WRITE(UNIT=KULOUT,FMT='('' LQMPD = '',L2 &
! & ,'' LQMHPD  = '',L2,'' LQMVD  = '',L2,'' LQMHVD  = '',L2)')&
! & LQMPD,LQMHPD,LQMVD,LQMHVD  
!WRITE(UNIT=KULOUT,FMT='('' LRSPLINE_W = '',L2 &
! & ,'' LRSPLINE_T  = '',L2,'' LRSPLINE_SPD  = '',L2 &
! & ,'' LRSPLINE_SVD  = '',L2,'' LRSPLINE_P  = '',L2)')&
! & LRSPLINE_W,LRSPLINE_T,LRSPLINE_SPD,LRSPLINE_SVD,LRSPLINE_P
!WRITE(UNIT=KULOUT,FMT='('' LRSPLINE_Q = '',L2 &
! & ,'' LRSPLINE_O3  = '',L2,'' LRSPLINE_V  = '',L2)')&
! & LRSPLINE_Q,LRSPLINE_O3,LRSPLINE_V
!WRITE(UNIT=KULOUT,FMT='('' LHVO3 = '',L2)') LHVO3

WRITE(UNIT=KULOUT,FMT='('' VNORM  = '',F6.3)') VNORM
WRITE(UNIT=KULOUT &
 & ,FMT='('' VMAX1 = '',E10.4,'' VMAX2  = '',E10.4)')&
 & VMAX1,VMAX2  
WRITE(UNIT=KULOUT &
 & ,FMT='('' VETAON = '',F16.12,'' VETAOX  = '',F16.12)')&
 & VETAON,VETAOX  
WRITE(UNIT=KULOUT,FMT=&
 & '('' N.B.: VMAX1, VMAX2 WILL BE RECOMPUTED IN SUSC2'')')  
WRITE(UNIT=KULOUT,FMT='('' VESL  = '',E10.4)') VESL
WRITE(UNIT=KULOUT,FMT='('' LIMPF = '',L2)') LIMPF
WRITE(UNIT=KULOUT,FMT='('' LADVF = '',L2)') LADVF
WRITE(UNIT=KULOUT,FMT='('' RW2TLFF = '',E14.8)') RW2TLFF
WRITE(UNIT=KULOUT,FMT='('' L2TLFF = '',L2)') L2TLFF
WRITE(UNIT=KULOUT,FMT='('' LSETTLS = '',L2)') LSETTLS
WRITE(UNIT=KULOUT,FMT='('' LELTRA = '',L2)') LELTRA
WRITE(UNIT=KULOUT,FMT='('' RCMSLP0 ='',E14.8)') RCMSLP0
WRITE(UNIT=KULOUT,FMT='('' RHYDR0= '',E10.4)') RHYDR0
WRITE(UNIT=KULOUT,FMT='('' LFREIN = '',L2,'' RFREIN = '',E14.8 &
 & ,'' FLCCRI = '',E14.8)')&
 & LFREIN,RFREIN,FLCCRI  
WRITE(UNIT=KULOUT,FMT='('' LFREINF = '',L2)') LFREINF
WRITE(UNIT=KULOUT,FMT='('' NDLNPR= '',I1)') NDLNPR
IF (LRUBC) THEN
  WRITE(UNIT=KULOUT,FMT='('' RTEMRB= '',E10.4)') RTEMRB
  WRITE(UNIT=KULOUT,FMT='('' SITRUB= '',E10.4)') SITRUB
  WRITE(UNIT=KULOUT,FMT='('' SIPRUB= '',E10.4)') SIPRUB
ENDIF
WRITE(UNIT=KULOUT,FMT='('' NRUBC = '',I1)') NRUBC
WRITE(UNIT=KULOUT,FMT='('' LVERFLT = '',L2,'' REPSVFVO = '',E10.4 &
 & ,'' REPSVFVO = '',E10.4,'' NLEVVF = '',I4)')&
 & LVERFLT,REPSVFVO,REPSVFDI,NLEVVF  
WRITE(UNIT=KULOUT,FMT='('' VCPR ='',E14.8)') VCPR
WRITE(UNIT=KULOUT,FMT='('' VCAK ='',E14.8)') VCAK
WRITE(UNIT=KULOUT,FMT='('' VCTR ='',E14.8)') VCTR
WRITE(UNIT=KULOUT,FMT='('' LADVFW = '',L2)') LADVFW
WRITE(UNIT=KULOUT,FMT='('' LVERAVE_HLUV = '',L2)') LVERAVE_HLUV
WRITE(UNIT=KULOUT,FMT='('' NVSEPC = '',I8,'' NVSEPL = '',I8)') NVSEPC, NVSEPL
WRITE(UNIT=KULOUT,FMT='('' LSVTSM = '',L2)') LSVTSM
IF (LSLHD) THEN
  WRITE(KULOUT,*) 'SUDYN: variables controlling SLHD scheme.'
  WRITE(UNIT=KULOUT,FMT='('' SLHDA0  = '',E10.4)') SLHDA0
  WRITE(UNIT=KULOUT,FMT='('' SLHDB   = '',E10.4)') SLHDB
  WRITE(UNIT=KULOUT,FMT='('' SLHDD00 = '',E14.8)') SLHDD00
  WRITE(UNIT=KULOUT,FMT='(&
   & '' ZSLHDP1 = '',E14.8,'' ZSLHDP3 = '',E14.8)')&
   & ZSLHDP1,ZSLHDP3
  WRITE(UNIT=KULOUT,FMT='('' LPSLHDN= '',L2)') LPSLHDN
  WRITE(UNIT=KULOUT,FMT='('' ALPHINT = '',E10.4)') ALPHINT
  WRITE(UNIT=KULOUT,FMT='('' GAMMAX0 = '',E10.4)') GAMMAX0
  WRITE(UNIT=KULOUT,FMT='('' SLHDKMAX= '',E10.4)') SLHDKMAX
  WRITE(UNIT=KULOUT,FMT='('' REXPDHS = '',E14.8)') REXPDHS
  WRITE(UNIT=KULOUT,FMT='(&
   & '' SLEVDHS = '',E14.8,'' SLEVDHS2 = '',E14.8)')&
   & SLEVDHS,SLEVDHS2
  WRITE(UNIT=KULOUT,FMT='('' SDRED   = '',E14.8)') SDRED
  WRITE(UNIT=KULOUT,FMT='('' RDAMPDIVS= '',E14.8)') RDAMPDIVS
  WRITE(UNIT=KULOUT,FMT='('' RDAMPVORS= '',E14.8)') RDAMPVORS
  WRITE(UNIT=KULOUT,FMT='('' RDAMPVDS= '',E14.8)') RDAMPVDS
  WRITE(UNIT=KULOUT,FMT='('' RDAMPHDS = '',E14.8)') RDAMPHDS
ENDIF
WRITE(UNIT=KULOUT,FMT='('' LSL_UNLPHY_F = '',L2)') LSL_UNLPHY_F
WRITE(UNIT=KULOUT,FMT='('' LDRY_ECMWF= '',L2)') LDRY_ECMWF
WRITE(UNIT=KULOUT,FMT='('' LRHDI_LASTITERPC = '',L2)') LRHDI_LASTITERPC
WRITE(UNIT=KULOUT,FMT='('' NCOMP_CVGQ = '',I1)') NCOMP_CVGQ
IF (NSTOP > 0.OR.NEINI /= 0) THEN
  WRITE(UNIT=KULOUT,FMT='('' NEPHYS_PCFULL = '',I3)') NEPHYS_PCFULL
ENDIF

!     ------------------------------------------------------------------

!*       7.    INITIALIZE SEMI-IMPLICIT AND VERTICAL NORMAL MODES.
!              ---------------------------------------------------

IF ((NSTOP > 0.OR.NEINI /= 0).AND.(NFLEVG > 1)) THEN

  IF (LNHDYN) THEN
    ! * remark: for the time being, for LELAM, SUEHEL is still called.
    SITIME=-1.0_JPRB
    CALL SUNHSI(KULOUT,.TRUE.)
  ELSE
    CALL SUSI(KULOUT)
  ENDIF

ELSEIF(NSTOP > 0.OR.NEINI /= 0) THEN

  SIVP(1)=REFGEO

  IF (LSIDG) THEN
    SITIME=-1.0_JPRB
    CALL SUHEG
  ENDIF

  SIBI(1,1)=1.0_JPRB/SIVP(1)

ENDIF

!     ------------------------------------------------------------------

!*       8.    INITIALIZE HORIZONTAL DIFFUSION.
!              --------------------------------

IF (NSTOP > 0.OR.NEINI /= 0) THEN

!*       8.1.  resolution correction for SLHD

  IF (LSLHD) THEN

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
      SLHDA(1:NGPTOT) =SLHDA0 * ( ZLXY * GM(1:NGPTOT) / SLHDP )**(ZSLHDP1)
      SLHDD0(1:NGPTOT)=SLHDD00 *( ZLXY * GM(1:NGPTOT) / SLHDP )**(ZSLHDP3) &
       & * SQRT(RSTRET/GM(1:NGPTOT))
    ELSE
      IF (LPSLHDN) THEN
      ! preservs SLHD norms for non-stretched grid
        SLHDA(1:NGPTOT) =SLHDA0 * ( ZLXY / SLHDP )**(ZSLHDP1)
        SLHDD0(1:NGPTOT)=SLHDD00 *( ZLXY / SLHDP )**(ZSLHDP3)
      ELSE
      ! this more general fashion is preferable for the future
        SLHDA(1:NGPTOT) =SLHDA0 * ( ZLXY * GM(1:NGPTOT) / SLHDP )**(ZSLHDP1)
        SLHDD0(1:NGPTOT)=SLHDD00 *( ZLXY * GM(1:NGPTOT) / SLHDP )**(ZSLHDP3)
      ENDIF
    ENDIF

    ! rescaling of GAMMAX with respect to the timestep:
    CALL SUTSTEP(ZTSTEP)
    GAMMAX=GAMMAX0*(TSTEP/ZTSTEP)
    GAMMAX=MAX(0.0_JPRB,MIN(1.0_JPRB,GAMMAX))

  ENDIF

!*       8.2.  spectral HD

  IF (LELAM) THEN
    CALL SUEHDF(LSLHD)
  ELSE
    CALL SUHDF(LSLHD)
  ENDIF
  LRECALL_SUHDF_IN_CNT4=.FALSE.

  IF (LSTRHD) THEN
    HDTIME_STRHD=-1.0_JPRB
    CALL SUHDU(LSLHD)
  ENDIF

ENDIF
!     ------------------------------------------------------------------

!*       9.    INITIALIZE RCORDI... ARRAYS.
!              ----------------------------

CALL SURCORDI

!     ------------------------------------------------------------------

!*       10.   INITIALIZE RKRF (RAYLEIGH FRICTION).
!              ------------------------------------

CALL SURFRIC

!     ------------------------------------------------------------------

!*       11.   DISABLE SPONGE IN GLOBAL MODEL
!              ------------------------------

IF ( .NOT.LELAM ) THEN
  NSPONGE = 0
ENDIF

!     ------------------------------------------------------------------

!*       12.   SET GFL ATTRIBUTES
!              ------------------

! * Note that in this part the order of the GFL variables is no longer
!   the "SUGFL-standard order" (cf. in SUGFL) but a random order which reduces
!   the risk of "hidden" bugs.
!   This SUDYN-order is used to order the GFL variables at time "t-dt".

! k.y.: SUDYN has become too long (around 2200 lines!!)
!       and this part 12 must be put in a separate new subroutine
!       SUDYN_SETGFLATTR (planned for CY32T1).

LLT9 = (.NOT. LTWOTL) .OR. LPC_FULL

LL_NOVSPLIP=.FALSE.
LL_NOHV=.FALSE.
LL_NOSLHD=.FALSE.

! ky: quid for HIRLAM physics? LLDIAB must be probably T in this case too.
LLDIAB=LEPHYS.OR.LMPHYS.OR.LSIMPH

! Ozone

IF(YO3%LACTIVE) THEN
  CALL SUCSLINT(YO3_NL%LSLHD,YO3_NL%LRSPLINE,YO3_NL%LVSPLIP,YO3_NL%LHV, &
 &              YO3_NL%LQM ,YO3_NL%LQMH   ,CLSLINT)
  LLPT = LPC_FULL .AND. LLDIAB .AND. LSLAG .AND. (YO3_NL%LPT.OR.NEPHYS_PCFULL==2)
  LLPC = LPC_FULL.AND..NOT.LTWOTL.AND.YO3_NL%LPC
  CALL SET_GFL_ATTR(YO3,LDADV=YO3_NL%LADV,LDT9=LLT9,LDPHY=LSLPHY, &
 &                  LDPT=LLPT,LDPC=LLPC,KCOUPLING=YO3_NL%NCOUPLING, &
 &                  CDSLINT=CLSLINT,PREFVALC=YO3_NL%REFVALC)  
ENDIF

! * Specific humidity:
!   Remarks: vertical Hermite cubic interpolations are not yet coded for q;
!            vertical spline cubic interpolations are not yet coded for q.

IF(YQ%LACTIVE) THEN
  CALL SUCSLINT(YQ_NL%LSLHD,YQ_NL%LRSPLINE,YQ_NL%LVSPLIP,YQ_NL%LHV, &
 &              YQ_NL%LQM,YQ_NL%LQMH,CLSLINT)
  LLPT = LPC_FULL .AND. LLDIAB .AND. LSLAG .AND. (YQ_NL%LPT.OR.NEPHYS_PCFULL==2)
  LLPC = LPC_FULL.AND..NOT.LTWOTL.AND.YQ_NL%LPC 
  CALL SET_GFL_ATTR(YQ,LDADV=YQ_NL%LADV,LDT9=LLT9,LDPHY=LSLPHY, &
 &                  LDPT=LLPT,LDPC=LLPC,KCOUPLING=YQ_NL%NCOUPLING, &
 &                  CDSLINT=CLSLINT,PREFVALC=YQ_NL%REFVALC)  
ENDIF

! * Liquid water, ice, cloud fraction:
!   Remarks: vertical Hermite cubic interpol. are not yet coded for ql,qi,qa;
!            vertical spline cubic interpol. are not yet coded for ql,qi,qa.

IF(YA%LACTIVE) THEN
  CALL SUCSLINT(YA_NL%LSLHD,YA_NL%LRSPLINE,YA_NL%LVSPLIP,YA_NL%LHV, &
 &              YA_NL%LQM,YA_NL%LQMH,CLSLINT)
  LLPT = LPC_FULL .AND. LLDIAB .AND. LSLAG .AND. (YA_NL%LPT.OR.NEPHYS_PCFULL==2)
  LLPC = LPC_FULL.AND..NOT.LTWOTL.AND.YA_NL%LPC
  CALL SET_GFL_ATTR(YA,LDADV=YA_NL%LADV,LDT9=LLT9,LDPHY=LSLPHY, & 
 &                  LDPT=LLPT,LDPC=LLPC,KCOUPLING=YA_NL%NCOUPLING, &
 &                  CDSLINT=CLSLINT,PREFVALC=YA_NL%REFVALC)
ENDIF

IF(YSRC%LACTIVE) THEN
  CALL SUCSLINT(YSRC_NL%LSLHD,YSRC_NL%LRSPLINE,YSRC_NL%LVSPLIP,YSRC_NL%LHV, &
 &              YSRC_NL%LQM,YSRC_NL%LQMH,CLSLINT)
! Notice : this field is not supposed to be pronostic !
  LLPT = LPC_FULL .AND. LLDIAB .AND. YSRC_NL%LPT.AND.LSLAG
  LLPC = LPC_FULL.AND..NOT.LTWOTL.AND.YSRC_NL%LPC
  CALL SET_GFL_ATTR(YSRC,LDADV=YSRC_NL%LADV,LDT9=LLT9,LDPHY=LSLPHY, &
 &                  LDPT=LLPT,LDPC=LLPC,KCOUPLING=YSRC_NL%NCOUPLING, &
 &                  CDSLINT=CLSLINT,PREFVALC=YSRC_NL%REFVALC)  
ENDIF

IF(YL%LACTIVE) THEN
  CALL SUCSLINT(YL_NL%LSLHD,YL_NL%LRSPLINE,YL_NL%LVSPLIP,YL_NL%LHV, &
 &              YL_NL%LQM,YL_NL%LQMH,CLSLINT) 
  LLPT = LPC_FULL .AND. LLDIAB .AND. LSLAG .AND. (YL_NL%LPT.OR.NEPHYS_PCFULL==2)
  LLPC = LPC_FULL.AND..NOT.LTWOTL.AND.YL_NL%LPC
  CALL SET_GFL_ATTR(YL,LDADV=YL_NL%LADV,LDT9=LLT9,LDPHY=LSLPHY, &
 &                  LDPT=LLPT,LDPC=LLPC,KCOUPLING=YL_NL%NCOUPLING, &
 &                  CDSLINT=CLSLINT,PREFVALC=YL_NL%REFVALC)
ENDIF

IF(YI%LACTIVE) THEN
  CALL SUCSLINT(YI_NL%LSLHD,YI_NL%LRSPLINE,YI_NL%LVSPLIP,YI_NL%LHV, &
 &              YI_NL%LQM,YI_NL%LQMH,CLSLINT)
  LLPT = LPC_FULL .AND. LLDIAB .AND. LSLAG .AND. (YI_NL%LPT.OR.NEPHYS_PCFULL==2)
  LLPC = LPC_FULL.AND..NOT.LTWOTL.AND.YI_NL%LPC
  CALL SET_GFL_ATTR(YI,LDADV=YI_NL%LADV,LDT9=LLT9,LDPHY=LSLPHY, &
 &                  LDPT=LLPT,LDPC=LLPC,KCOUPLING=YI_NL%NCOUPLING, &
 &                  CDSLINT=CLSLINT,PREFVALC=YI_NL%REFVALC)
ENDIF

! * Snow, Rain, Graupels, TKE:
!   Remarks: vertical Hermite cubic interpol. are not yet coded;
!            vertical spline cubic interpol. are not yet coded.
IF(YS%LACTIVE) THEN
  CALL SUCSLINT(YS_NL%LSLHD,YS_NL%LRSPLINE,YS_NL%LVSPLIP,YS_NL%LHV, &
 &              YS_NL%LQM,YS_NL%LQMH,CLSLINT)
  LLPT = LPC_FULL .AND. LLDIAB .AND. YS_NL%LPT.AND.LSLAG
  LLPC = LPC_FULL.AND..NOT.LTWOTL.AND.YS_NL%LPC
  CALL SET_GFL_ATTR(YS,LDADV=YS_NL%LADV,LDT9=LLT9,LDPHY=LSLPHY, &
   &                LDPT=LLPT,LDPC=LLPC,KCOUPLING=YS_NL%NCOUPLING, &
   &                CDSLINT=CLSLINT,PREFVALC=YS_NL%REFVALC)
ENDIF

IF(YR%LACTIVE) THEN
  CALL SUCSLINT(YR_NL%LSLHD,YR_NL%LRSPLINE,YR_NL%LVSPLIP,YR_NL%LHV, &
 &              YR_NL%LQM,YR_NL%LQMH,CLSLINT)
  LLPT = LPC_FULL .AND. LLDIAB .AND. YR_NL%LPT.AND.LSLAG
  LLPC = LPC_FULL.AND..NOT.LTWOTL.AND.YR_NL%LPC
  CALL SET_GFL_ATTR(YR,LDADV=YR_NL%LADV,LDT9=LLT9,LDPHY=LSLPHY, &
 &                  LDPT=LLPT,LDPC=LLPC,KCOUPLING=YR_NL%NCOUPLING, &
 &                  CDSLINT=CLSLINT,PREFVALC=YR_NL%REFVALC)
ENDIF

IF(YG%LACTIVE) THEN
  CALL SUCSLINT(YG_NL%LSLHD,YG_NL%LRSPLINE,YG_NL%LVSPLIP,YG_NL%LHV, &
 &              YG_NL%LQM,YG_NL%LQMH,CLSLINT)
  LLPT = LPC_FULL .AND. LLDIAB .AND. YG_NL%LPT.AND.LSLAG
  LLPC = LPC_FULL.AND..NOT.LTWOTL.AND.YG_NL%LPC
  CALL SET_GFL_ATTR(YG,LDADV=YG_NL%LADV,LDT9=LLT9,LDPHY=LSLPHY, &
 &                  LDPT=LLPT,LDPC=LLPC,KCOUPLING=YG_NL%NCOUPLING, &
 &                  CDSLINT=CLSLINT,PREFVALC=YG_NL%REFVALC)
ENDIF

! * CVGQ:

LLAD=YCVGQ%LGP
IF(YCVGQ%LACTIVE) THEN
  CALL SUCSLINT(YCVGQ_NL%LSLHD,YCVGQ_NL%LRSPLINE,YCVGQ_NL%LVSPLIP, &
 &              YCVGQ_NL%LHV,YCVGQ_NL%LQM,YCVGQ_NL%LQMH,CLSLINT)
  LLPT = LPC_FULL .AND. LLDIAB .AND. YCPF_NL%LPT.AND.LSLAG
  LLPC = LPC_FULL.AND..NOT.LTWOTL.AND.YCPF_NL%LPC
  CALL SET_GFL_ATTR(YCVGQ,LDADV=LLAD,LDT9=LLT9,LDPHY=LSLPHY,LDPT=LLPT,&
   & LDPC=LLPC,KCOUPLING=0,CDSLINT=CLSLINT, PREFVALC=YCVGQ_NL%REFVALC)
ENDIF

IF(YTKE%LACTIVE) THEN
  CALL SUCSLINT(YTKE_NL%LSLHD,YTKE_NL%LRSPLINE,YTKE_NL%LVSPLIP, & 
 &              YTKE_NL%LHV,YTKE_NL%LQM,YTKE_NL%LQMH,CLSLINT)
  LLPT = LPC_FULL .AND. LLDIAB .AND. YTKE_NL%LPT.AND.LSLAG
  LLPC = LPC_FULL.AND..NOT.LTWOTL.AND.YTKE_NL%LPC
  CALL SET_GFL_ATTR(YTKE,LDADV=YTKE_NL%LADV,LDT9=LLT9,LDPHY=LSLPHY, &
 &                  LDPT=LLPT,LDPC=LLPC,KCOUPLING=YTKE_NL%NCOUPLING, &
 &                  CDSLINT=CLSLINT,PREFVALC=YTKE_NL%REFVALC)
ENDIF

IF(YCPF%LACTIVE) THEN
  CALL SUCSLINT(YCPF_NL%LSLHD,YCPF_NL%LRSPLINE,YCPF_NL%LVSPLIP, &
 &              YCPF_NL%LHV,YCPF_NL%LQM,YCPF_NL%LQMH,CLSLINT)
! Notice : this field is not supposed to be pronostic !
  LLPT = LPC_FULL .AND. LLDIAB .AND. YCPF_NL%LPT.AND.LSLAG
  LLPC = LPC_FULL.AND..NOT.LTWOTL.AND.YCPF_NL%LPC
  CALL SET_GFL_ATTR(YCPF,LDADV=.FALSE.,LDT9=LLT9,LDPHY=LSLPHY, &
 &                  LDPT=LLPT,LDPC=LLPC,KCOUPLING=YCPF_NL%NCOUPLING, &
 &                  PREFVALC=YCPF_NL%REFVALC)
ENDIF

IF(YSPF%LACTIVE) THEN
  CALL SUCSLINT(YSPF_NL%LSLHD,YSPF_NL%LRSPLINE,YSPF_NL%LVSPLIP, &
 &              YSPF_NL%LHV,YSPF_NL%LQM,YSPF_NL%LQMH,CLSLINT)
! Notice : this field is not supposed to be pronostic !
  LLPT = LPC_FULL .AND. LLDIAB .AND. YSPF_NL%LPT.AND.LSLAG
  LLPC = LPC_FULL.AND..NOT.LTWOTL.AND.YSPF_NL%LPC
  CALL SET_GFL_ATTR(YSPF,LDADV=.FALSE.,LDT9=LLT9,LDPHY=LSLPHY, &
 &                  LDPT=LLPT,LDPC=LLPC,KCOUPLING=YSPF_NL%NCOUPLING, &
 &                  PREFVALC=YSPF_NL%REFVALC)
ENDIF

IF(YSDSAT%LACTIVE) THEN
  CALL SUCSLINT(YSDSAT_NL%LSLHD,YSDSAT_NL%LRSPLINE,YSDSAT_NL%LVSPLIP, &
 &              YSDSAT_NL%LHV,YSDSAT_NL%LQM,YSDSAT_NL%LQMH,CLSLINT)
! Notice : this field is not supposed to be pronostic !
  LLPT = LPC_FULL .AND. LLDIAB .AND. YSDSAT_NL%LPT.AND.LSLAG
  LLPC = LPC_FULL.AND..NOT.LTWOTL.AND.YSDSAT_NL%LPC
  CALL SET_GFL_ATTR(YSDSAT,LDADV=YSDSAT_NL%LADV,LDT9=LLT9,LDPHY=LSLPHY, &
 &                  LDPT=LLPT,LDPC=LLPC,KCOUPLING=YSDSAT_NL%NCOUPLING, &
 &                  CDSLINT=CLSLINT,PREFVALC=YSDSAT_NL%REFVALC)
ENDIF

IF(YCVV%LACTIVE) THEN
  CALL SUCSLINT(YCVV_NL%LSLHD,YCVV_NL%LRSPLINE,YCVV_NL%LVSPLIP, &
 &              YCVV_NL%LHV,YCVV_NL%LQM,YCVV_NL%LQMH,CLSLINT)
! Notice : this field is not supposed to be pronostic !
  LLPT = LPC_FULL .AND. LLDIAB .AND. YCVV_NL%LPT.AND.LSLAG
  LLPC = LPC_FULL.AND..NOT.LTWOTL.AND.YCVV_NL%LPC
  CALL SET_GFL_ATTR(YCVV,LDADV=YCVV_NL%LADV,LDT9=LLT9,LDPHY=LSLPHY, &
 &                  LDPT=LLPT,LDPC=LLPC,KCOUPLING=YCVV_NL%NCOUPLING, &
 &                  CDSLINT=CLSLINT,PREFVALC=YCVV_NL%REFVALC)
ENDIF

IF(YQVA%LACTIVE) THEN
! prepare variable YQVA used in HIRLAM cloud- and condensation. 
! Notice : this field is not supposed to be pronostic 
  CALL SUCSLINT(YQVA_NL%LSLHD,YQVA_NL%LRSPLINE,YQVA_NL%LVSPLIP, &
 &              YQVA_NL%LHV,YQVA_NL%LQM,YQVA_NL%LQMH,CLSLINT)
  LLPT = LPC_FULL .AND. LLDIAB .AND. YQVA_NL%LPT.AND.LSLAG
  LLPC = LPC_FULL.AND..NOT.LTWOTL.AND.YQVA_NL%LPC
  CALL SET_GFL_ATTR(YQVA,LDADV=.FALSE.,LDT9=LLT9,LDPHY=LSLPHY, &
 &                  LDPT=LLPT,LDPC=LLPC,KCOUPLING=YQVA_NL%NCOUPLING, &
 &                  PREFVALC=YQVA_NL%REFVALC)
ENDIF

! * "Prognostic convection" variables: interpolations like for q
IF(YUOM%LACTIVE) THEN
  CALL SUCSLINT(YUOM_NL%LSLHD,YUOM_NL%LRSPLINE,YUOM_NL%LVSPLIP, &
 &              YUOM_NL%LHV,YUOM_NL%LQM,YUOM_NL%LQMH,CLSLINT)
  LLPT = LPC_FULL .AND. LLDIAB .AND. YUOM_NL%LPT.AND.LSLAG
  LLPC = LPC_FULL.AND..NOT.LTWOTL.AND.YUOM_NL%LPC 
  CALL SET_GFL_ATTR(YUOM,LDADV=YUOM_NL%LADV,LDT9=LLT9,LDPHY=LSLPHY, &
   &                LDPT=LLPT,LDPC=LLPC,KCOUPLING=YUOM_NL%NCOUPLING, & 
   &                CDSLINT=CLSLINT,PREFVALC=YUOM_NL%REFVALC)
ENDIF
IF(YUAL%LACTIVE) THEN
  CALL SUCSLINT(YUAL_NL%LSLHD,YUAL_NL%LRSPLINE,YUAL_NL%LVSPLIP, &
 &              YUAL_NL%LHV,YUAL_NL%LQM,YUAL_NL%LQMH,CLSLINT)
  LLPT = LPC_FULL .AND. LLDIAB .AND. YUAL_NL%LPT.AND.LSLAG
  LLPC = LPC_FULL.AND..NOT.LTWOTL.AND.YUAL_NL%LPC 
  CALL SET_GFL_ATTR(YUAL,LDADV=YUAL_NL%LADV,LDT9=LLT9,LDPHY=LSLPHY, &
 &                  LDPT=LLPT,LDPC=LLPC,KCOUPLING=YUAL_NL%NCOUPLING, & 
 &                  CDSLINT=CLSLINT,PREFVALC=YUAL_NL%REFVALC)
ENDIF
IF(YDOM%LACTIVE) THEN
  CALL SUCSLINT(YDOM_NL%LSLHD,YDOM_NL%LRSPLINE,YDOM_NL%LVSPLIP, &
 &              YDOM_NL%LHV,YDOM_NL%LQM,YDOM_NL%LQMH,CLSLINT)
  LLPT = LPC_FULL .AND. LLDIAB .AND. YDOM_NL%LPT.AND.LSLAG
  LLPC = LPC_FULL.AND..NOT.LTWOTL.AND.YDOM_NL%LPC 
  CALL SET_GFL_ATTR(YDOM,LDADV=YDOM_NL%LADV,LDT9=LLT9,LDPHY=LSLPHY, &
 &                  LDPT=LLPT,LDPC=LLPC,KCOUPLING=YDOM_NL%NCOUPLING, &
 &                  CDSLINT=CLSLINT,PREFVALC=YDOM_NL%REFVALC)
ENDIF
IF(YDAL%LACTIVE) THEN
  CALL SUCSLINT(YDAL_NL%LSLHD,YDAL_NL%LRSPLINE,YDAL_NL%LVSPLIP, &
 &              YDAL_NL%LHV,YDAL_NL%LQM,YDAL_NL%LQMH,CLSLINT)
  LLPT = LPC_FULL .AND. LLDIAB .AND. YDAL_NL%LPT.AND.LSLAG
  LLPC = LPC_FULL.AND..NOT.LTWOTL.AND.YDAL_NL%LPC 
  CALL SET_GFL_ATTR(YDAL,LDADV=YDAL_NL%LADV,LDT9=LLT9,LDPHY=LSLPHY, &
 &                  LDPT=LLPT,LDPC=LLPC,KCOUPLING=YDAL_NL%NCOUPLING, &
 &                  CDSLINT=CLSLINT,PREFVALC=YDAL_NL%REFVALC)
ENDIF
IF(YUEN%LACTIVE) THEN
  CALL SUCSLINT(YUEN_NL%LSLHD,YUEN_NL%LRSPLINE,YUEN_NL%LVSPLIP, &
 &              YUEN_NL%LHV,YUEN_NL%LQM,YUEN_NL%LQMH,CLSLINT)
  LLPT = LPC_FULL .AND. LLDIAB .AND. YUEN_NL%LPT.AND.LSLAG
  LLPC = LPC_FULL.AND..NOT.LTWOTL.AND.YUEN_NL%LPC 
  CALL SET_GFL_ATTR(YUEN,LDADV=YUEN_NL%LADV,LDT9=LLT9,LDPHY=LSLPHY, &
   &                LDPT=LLPT,LDPC=LLPC,KCOUPLING=YUEN_NL%NCOUPLING, &
   &                CDSLINT=CLSLINT,PREFVALC=YUEN_NL%REFVALC)
ENDIF
IF(YUNEBH%LACTIVE) THEN
  CALL SUCSLINT(YUNEBH_NL%LSLHD,YUNEBH_NL%LRSPLINE,YUNEBH_NL%LVSPLIP, &
 &              YUNEBH_NL%LHV,YUNEBH_NL%LQM,YUNEBH_NL%LQMH,CLSLINT)
  LLPT = LPC_FULL .AND. LLDIAB .AND. YUNEBH_NL%LPT.AND.LSLAG
  LLPC = LPC_FULL.AND..NOT.LTWOTL.AND.YUNEBH_NL%LPC 
  CALL SET_GFL_ATTR(YUNEBH,LDADV=YUNEBH_NL%LADV,LDT9=LLT9,LDPHY=LSLPHY, &
 &                  LDPT=LLPT,LDPC=LLPC,KCOUPLING=YUNEBH_NL%NCOUPLING, &
 &                  CDSLINT=CLSLINT,PREFVALC=YUNEBH_NL%REFVALC)
ENDIF

! Aerosols, greenhouse gases, tracers, reactive gases
!   Remarks: vertical Hermite cubic interpol. are not yet coded;
!            vertical spline cubic interpol. are not yet coded.
!   Remark k.y.: these variables are currently used for ECMWF applications
!    and LDADV=LSLAG, LDPHY=LSLPHY in the CALL of SET_GFL_ATTR
!    (that means that the namelist value of Y[X]_NL(JGFL)%LADV and
!    Y[X]_NL(JGFL)%LPHY is not taken into account). The calls to SET_GFL_ATTR
!    must be probably revised if some other teams wanted to use such GFL for
!    their own applications.

DO JGFL=1,NAERO
  CALL SUCSLINT(YAERO_NL(JGFL)%LSLHD,YAERO_NL(JGFL)%LRSPLINE, &
 &              YAERO_NL(JGFL)%LVSPLIP,YAERO_NL(JGFL)%LHV, & 
 &              YAERO_NL(JGFL)%LQM,YAERO_NL(JGFL)%LQMH,CLSLINT)
  LLPT = LPC_FULL .AND. LLDIAB .AND. LSLAG .AND. (YAERO_NL(JGFL)%LPT.OR.NEPHYS_PCFULL==2)
  LLPC = LPC_FULL.AND..NOT.LTWOTL.AND.YAERO_NL(JGFL)%LPC
!-- equivalent to original cy31
!  CALL SET_GFL_ATTR(YAERO(JGFL), LDADV=YAERO_NL(JGFL)%LADV, LDT9=LLT9,&
! &                  LDPHY=YAERO_NL(JGFL)%LPHY, LDPT=LLPT, LDPC=LLPC,&
! &                  KCOUPLING=YAERO_NL(JGFL)%NCOUPLING, CDSLINT=CLSLINT,&
! &                  PREFVALC=YAERO_NL(JGFL)%REFVALC)
!-- equivalent to what was in cy30R2
! BEN - make sure semi-lagrangian advection and physics are on!!!!!!!!!!!!!!!!!!!!!!!!!!!
  CALL SET_GFL_ATTR(YAERO(JGFL), LDADV=LSLAG, LDT9=LLT9,&
 &                  LDPHY=.FALSE., LDPT=LLPT, LDPC=LLPC,&
 &                  KCOUPLING=YAERO_NL(JGFL)%NCOUPLING, CDSLINT=CLSLINT,&
 &                  PREFVALC=YAERO_NL(JGFL)%REFVALC)
ENDDO
DO JGFL=1,NGHG
  CALL SUCSLINT(YGHG_NL(JGFL)%LSLHD,YGHG_NL(JGFL)%LRSPLINE, &
 &              YGHG_NL(JGFL)%LVSPLIP,YGHG_NL(JGFL)%LHV, & 
 &              YGHG_NL(JGFL)%LQM,YGHG_NL(JGFL)%LQMH,CLSLINT)
  LLPT = LPC_FULL .AND. LLDIAB .AND. YGHG_NL(JGFL)%LPT.AND.LSLAG
  LLPC = LPC_FULL.AND..NOT.LTWOTL.AND.YGHG_NL(JGFL)%LPC
!-- equivalent to original cy31
!  CALL SET_GFL_ATTR(YGHG(JGFL), LDADV=YGHG_NL(JGFL)%LADV, LDT9=LLT9,&
! &                  LDPHY=YGHG_NL(JGFL)%LPHY, LDPT=LLPT, LDPC=LLPC,&
! &                  KCOUPLING=YGHG_NL(JGFL)%NCOUPLING, CDSLINT=CLSLINT,&
! &                  PREFVALC=YGHG_NL(JGFL)%REFVALC)
!-- equivalent to what was in cy30R2
  CALL SET_GFL_ATTR(YGHG(JGFL), LDADV=LSLAG, LDT9=LLT9,&
 &                  LDPHY=.FALSE., LDPT=LLPT, LDPC=LLPC,&
 &                  KCOUPLING=YGHG_NL(JGFL)%NCOUPLING, CDSLINT=CLSLINT,&
 &                  PREFVALC=YGHG_NL(JGFL)%REFVALC)
ENDDO
DO JGFL=1,NTRAC
  CALL SUCSLINT(YTRAC_NL(JGFL)%LSLHD,YTRAC_NL(JGFL)%LRSPLINE, &
 &              YTRAC_NL(JGFL)%LVSPLIP,YTRAC_NL(JGFL)%LHV, &
 &              YTRAC_NL(JGFL)%LQM,YTRAC_NL(JGFL)%LQMH,CLSLINT)
  LLPT = LPC_FULL .AND. LLDIAB .AND. YTRAC_NL(JGFL)%LPT.AND.LSLAG
  LLPC = LPC_FULL.AND..NOT.LTWOTL.AND.YTRAC_NL(JGFL)%LPC
!-- equivalent to original cy31
!  CALL SET_GFL_ATTR(YTRAC(JGFL), LDADV=YTRAC_NL(JGFL)%LADV, LDT9=LLT9,&
! &                  LDPHY=YTRAC_NL(JGFL)%LPHY, LDPT=LLPT, LDPC=LLPC,&
! &                  KCOUPLING=YTRAC_NL(JGFL)%NCOUPLING, CDSLINT=CLSLINT,&
! &                  PREFVALC=YTRAC_NL(JGFL)%REFVALC)
!-- equivalent to what was in cy30R2
  CALL SET_GFL_ATTR(YTRAC(JGFL), LDADV=LSLAG, LDT9=LLT9,&
 &                  LDPHY=.FALSE., LDPT=LLPT, LDPC=LLPC,&
 &                  KCOUPLING=YTRAC_NL(JGFL)%NCOUPLING, CDSLINT=CLSLINT,&
 &                  PREFVALC=YTRAC_NL(JGFL)%REFVALC)
ENDDO
DO JGFL=1,NGRG
  CALL SUCSLINT(YGRG_NL(JGFL)%LSLHD,YGRG_NL(JGFL)%LRSPLINE, &
 &              YGRG_NL(JGFL)%LVSPLIP,YGRG_NL(JGFL)%LHV, & 
 &              YGRG_NL(JGFL)%LQM,YGRG_NL(JGFL)%LQMH,CLSLINT)
  LLPT = LPC_FULL .AND. LLDIAB .AND. YGRG_NL(JGFL)%LPT.AND.LSLAG
  LLPC = LPC_FULL.AND..NOT.LTWOTL.AND.YGRG_NL(JGFL)%LPC
!-- equivalent to original cy31
!  CALL SET_GFL_ATTR(YGRG(JGFL), LDADV=YGRG_NL(JGFL)%LADV, LDT9=LLT9,&
! &                  LDPHY=YGRG_NL(JGFL)%LPHY, LDPT=LLPT, LDPC=LLPC,&
! &                  KCOUPLING=YGRG_NL(JGFL)%NCOUPLING, CDSLINT=CLSLINT,&
! &                  PREFVALC=YGRG_NL(JGFL)%REFVALC)
!-- equivalent to what was in cy30R2
  CALL SET_GFL_ATTR(YGRG(JGFL), LDADV=LSLAG, LDT9=LLT9,&
 &                  LDPHY=.FALSE., LDPT=LLPT, LDPC=LLPC,&
 &                  KCOUPLING=YGRG_NL(JGFL)%NCOUPLING, CDSLINT=CLSLINT,&
 &                  PREFVALC=YGRG_NL(JGFL)%REFVALC)
ENDDO

! * Forcings (FORC).
!   Remarks: vertical Hermite cubic interpol. are not yet coded;
!            vertical spline cubic interpol. are not yet coded.
DO JGFL=1,NGFL_FORC
  CALL SUCSLINT(YFORC_NL(JGFL)%LSLHD,YFORC_NL(JGFL)%LRSPLINE, &
 &              YFORC_NL(JGFL)%LVSPLIP,YFORC_NL(JGFL)%LHV, &
 &              YFORC_NL(JGFL)%LQM,YFORC_NL(JGFL)%LQMH,CLSLINT)
  LLPT = LPC_FULL .AND. LLDIAB .AND. LSLAG .AND. (YFORC_NL(JGFL)%LPT.OR.NEPHYS_PCFULL==2)
  LLPC = LPC_FULL.AND..NOT.LTWOTL.AND.YFORC_NL(JGFL)%LPC
  CALL SET_GFL_ATTR(YFORC(JGFL), LDADV=YFORC_NL(JGFL)%LADV, LDT9=LLT9,&
 &                  LDPHY=YFORC_NL(JGFL)%LPHY, LDPT=LLPT, LDPC=LLPC,&
 &                  KCOUPLING=YFORC_NL(JGFL)%NCOUPLING, CDSLINT=CLSLINT,&
 &                  PREFVALC=YFORC_NL(JGFL)%REFVALC)
ENDDO

! * Easy diagnostics (EZDIAG).
!   Remarks: vertical Hermite cubic interpol. are not yet coded;
!            vertical spline cubic interpol. are not yet coded.
DO JGFL=1,NGFL_EZDIAG
  CALL SUCSLINT(YEZDIAG_NL(JGFL)%LSLHD,YEZDIAG_NL(JGFL)%LRSPLINE, &
 &              YEZDIAG_NL(JGFL)%LVSPLIP,YEZDIAG_NL(JGFL)%LHV, &
 &              YEZDIAG_NL(JGFL)%LQM,YEZDIAG_NL(JGFL)%LQMH,CLSLINT)
  LLPT = LPC_FULL .AND. LLDIAB .AND. LSLAG .AND. (YEZDIAG_NL(JGFL)%LPT.OR.NEPHYS_PCFULL==2)
  LLPC = LPC_FULL.AND..NOT.LTWOTL.AND.YEZDIAG_NL(JGFL)%LPC
  CALL SET_GFL_ATTR(YEZDIAG(JGFL), LDADV=YEZDIAG_NL(JGFL)%LADV, LDT9=LLT9,&
 &                  LDPHY=YEZDIAG_NL(JGFL)%LPHY, LDPT=LLPT, LDPC=LLPC,&
 &                  KCOUPLING=YEZDIAG_NL(JGFL)%NCOUPLING, CDSLINT=CLSLINT,&
 &                  PREFVALC=YEZDIAG_NL(JGFL)%REFVALC)
ENDDO

! * Other GFL variables:
!   Remarks: vertical Hermite cubic interpol. are not yet coded;
!            vertical spline cubic interpol. are not yet coded.

DO JGFL=1,NGFL_EXT
  CALL SUCSLINT(YEXT_NL(JGFL)%LSLHD,YEXT_NL(JGFL)%LRSPLINE, &
 &              YEXT_NL(JGFL)%LVSPLIP,YEXT_NL(JGFL)%LHV, &
 &              YEXT_NL(JGFL)%LQM,YEXT_NL(JGFL)%LQMH,CLSLINT)
  LLPT = LPC_FULL .AND. LLDIAB .AND. LSLAG .AND. (YEXT_NL(JGFL)%LPT.OR.NEPHYS_PCFULL==2)
  LLPC = LPC_FULL.AND..NOT.LTWOTL.AND.YEXT_NL(JGFL)%LPC
  CALL SET_GFL_ATTR(YEXT(JGFL),LDADV=YEXT_NL(JGFL)%LADV,LDT9=LLT9,&
  &                 LDPHY=YEXT_NL(JGFL)%LPHY,LDPT=LLPT,LDPC=LLPC,&
  &                 KCOUPLING=YEXT_NL(JGFL)%NCOUPLING,CDSLINT=CLSLINT, &
  &                 PREFVALC=YEXT_NL(JGFL)%REFVALC)
ENDDO


! * Print GFL attributes:
CALL PRINT_GFL

!     ------------------------------------------------------------------

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUDYN',1,ZHOOK_HANDLE)
END SUBROUTINE SUDYN
