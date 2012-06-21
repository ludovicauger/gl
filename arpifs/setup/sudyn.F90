!OCL  SCALAR
SUBROUTINE SUDYN(KULOUT)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMARG   , ONLY : UTSTEP
USE YOMDIM   , ONLY : NDGLG    ,NDLON    ,NFLEVG   ,NFPASS   ,&
 & NSMAX    ,NMSMAX    
USE YOMGC    , ONLY : GM
USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB    ,&
 & NSTTYP   ,RSTRET   ,NGPTOT   ,VP00     ,RNLGINC  
USE YOMLUN   , ONLY : NULNAM
USE YOMCT0   , ONLY : NCONF    ,NOPGMR    ,LSLAG    ,LAPRXPK  ,LTWOTL   ,&
 & LNHDYN   ,LELAM    ,LRPLANE  ,LSIDG    ,LSITRIC  ,&
 & NSTOP    ,LRUBC    ,LFULLIMP ,LVERCOR  ,&
 & LPC_OLD  ,LPC_NOTR ,LPC_NESC ,LPC_FULL, LPC_XIDT  
USE YOMCT0B  , ONLY : LECMWF
USE YOMDYNA  , ONLY :    LNEWHDU  ,LSLHD
USE YOMDYN   , ONLY :  GMR      ,SCGMAP   ,SIALPH   ,SILNPR   ,&
 & SIDELP   ,SIRDEL   ,SITLAH   ,SITLAF   ,SIDPHI   ,&
 & SIB      ,SIMO     ,SIMI     ,SIVP     ,&
 & SITRUB   ,SIPRUB   ,NSREFDHU ,&
 & NVLAG    ,NWLAG    ,NTLAG    ,NSPDLAG  ,&
 & NSVDLAG  ,NITMP    ,NSITER   ,NSREFDH  ,&
 & NDLNPR   ,TSTEP    ,TDT      ,REPS1    ,&
 & REPS2    ,REPSP1   ,LNEWHD   ,RRDXTAU  ,RDAMPDIV ,&
 & REXPDH   ,HDIRVOR  ,HDIRDIV  ,&
 & HDIRT    ,HDIRQ    ,HDIRO3   ,HDIRPD   ,HDIRVD   ,&
 & HDIRSV   ,HDIRSP   ,HDUTIME  ,REXPDHU  ,&
 & SLEVDHU  ,SLEVDHU2 ,HDURVOR  ,HDURDIV  ,HDURT    ,&
 & HDURQ    ,HDURO3   ,HDURPD   ,HDURVD   ,HDURSV   ,&
 & HDURSP   ,BETADT   ,REFGEO   ,SIPR     ,&
 & SITR     ,SITRA    ,SITIME   ,SIRPRG   ,SIRPRN   ,&
 & FRANDH   ,SLEVDH   ,SLEVDH2  ,VNORM    ,&
 & VMAX1    ,VMAX2    ,VESL     ,FLCCRI   ,&
 & RFREIN   ,REPSM1   ,REPSM2   ,RCMSLP0  ,XIDT     ,&
 & VETAON   ,VETAOX   ,HDFRVOR  ,HDFRDIV  ,HDFRT    ,&
 & HDFRQ    ,HDFRO3   ,HDFRPD   ,HDFRVD   ,HDFRSV   ,&
 & HDFRSP   ,LFREIN   ,LADVAMV  ,LADVF    ,&
 & LIMPF    ,LQMW     ,LQMHW    ,LQMT     ,&
 & LQMHT    ,LQMP     ,LQMHP    ,LQMQ     ,LQMHQ    ,&
 & LQMV     ,LQMHV    ,LQMPD    ,LQMHPD   ,LQMVD    ,&
 & LQMHVD   ,L2TLFF   ,LFREINF  ,NRUBC    ,&
 & LHVSV    ,LHVO3    ,LSETTLS  ,LELTRA   ,&
 & RTEMRB   ,RHYDR0   ,&
 & LSIMPLE_FIRST, LSIMPLE_LAST, LSIMPLE_ITER, NCURRENT_ITER,&
 & LVERFLT  ,REPSVFVO ,REPSVFDI ,NLEVVF,&
 & VCAK     ,VCTR     ,VCPR     ,LADVFW,&
 & RW2TLFF  ,LVERAVE_HLUV,&
 & SLHDA    ,SLHDB    ,SLHDAB   ,&
 & HHDDIV   ,HHDVOR   ,HHDT     ,HHDQ     ,&
 & HHDO3    ,HHDPD    ,HHDVD    ,&
 & REXPDHT  ,VPSHDOT  ,SLHDD0   ,&
 & ALPHINT  ,GAMMAX   ,SLHDKMAX  
USE YOMFIMP  , ONLY : BCOR     ,BCOR_VERT,BCOR_HORIZ
USE YOMCST   , ONLY : RG       ,R        ,RD       
USE YOMJG    , ONLY : LJBENER  ,SIBI
USE YOMLEG   , ONLY : RW       ,RMU
USE YOMPPC   , ONLY : LMOVPH
USE YOMWM    , ONLY : FTHSOR
USE YOMLAP   , ONLY : NSE0
USE YOMMASS  , ONLY : GMASSI   ,GMASS0   ,GMASS9   ,LMASCOR  ,LMASPRT
USE YOMINI   , ONLY : NEINI
USE YOMDFI   , ONLY : RTDFI, NSTDFI
USE YOMVAR   , ONLY : LJCDFI, LTESTVAR
USE YOMCVER  , ONLY : LVERTFE  ,LVSPLIP
USE YOMPONG  , ONLY : NSPONGE
USE TRAJECTORY, ONLY: TSTEP_TRAJ, NSMAX_TRAJ
USE YOMAUX   , ONLY : LVDAUX
USE TESTVAR  , ONLY : NSMAX_TESTVAR      ,TIME_TESTVAR       ,&
 & NSTEP_TESTVAR      ,LTESTSPEC  
USE YOMSEP   , ONLY : NVSEPC   ,NVSEPL
USE YOMSLD   , ONLY : SLHDP
USE GFL_SUBS , ONLY : SET_GFL_ATTR,PRINT_GFL
USE YOM_YGFL , ONLY : YL, YI, YA, YO3, YEXT, YQ,NGFL_EXT,  &
 & YQ_NL,YI_NL,YA_NL,YO3_NL,YL_NL, YEXT_NL  
USE YOMSLPHY  ,ONLY : LSLPHY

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
!        COMMON YOMDYN
!        COMMON YOMARG

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!     GPPRE  - compute pressures
!     GPXYB  - compute auxillary variables for hybrid coordinates
!     SUSMAP - initialize coefficients for spectral multiplications
!              by (GM**2) (GM=map factor).
!     SUBMAT - compute vertical structure matrix B
!     SUHEG  - solve helmholtz equation if LSIDG=.T.
!     RG     - from EISPACK, eigenvalue/vector solver
!     SCORDO - sort eigenvalues/vectors
!     SUHDF  - setup horizontal diffusion
!     SUXDHV,SUGMRA,SUGMRD,SUGMRE,SUHDU: unified horizontal diffusion scheme.
!     SUHDOC - compute default values for horizontal diffusion coefficients.
!     SUDFHD - default values for Fourier horizontal diffusion coefficients.
!     SUFGPHD - setup for Fourier space horizontal diffusion

!     Called by SU0YOMB.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        CLIVE TEMPERTON: 90-01-30 : ORDER OF VERTICAL MODES REVERSED
!        BILL HECKLEY   : 90-06-06 : FIX SIGNS OF VERTICAL MODES
!        MICHEL DEQUE   : 91-03-31 : HORIZONTAL DIFFUSION
!        PASCAL MARQUET : 91-07-07 : REFGEO and REFHEI
!        DOMINIQUE GIARD: 92-01-09 : NEW SCALING OF VERTICAL MODES
!        GABOR RADNOTI  : 92-12-24 : MOVE HOR. DIFF. TO SEPARATE ROUTINE
!        K. YESSAD      : DEC 1992 : adding decentering factor VESL
!                         and logical LVADL for semi-lag scheme.
!        K. YESSAD      : MAR 1993 : adding logical LVADRES.
!        K. YESSAD      : 08/03/93 : adding HDCRDIV,HDCRVOR,HDCRHV,HDCRSV,
!                         NEXPDHC,FRANDHC (additional horizontal diffusion
!                         in not stretched sphere) and call to SUHDG.
!        R. EL Khatib   : 93-04-02 Set-up defaults controled by LECMWF
!        R. El Khatib   : 93-05-06 Set-up through command line
!        R. El Khatib   : 93-05-10 Spectral brake"
!        C. TEMPERTON   : 93-11-01 : NORMV, VNORM for ECMWF
!        Modified 93-12-14 by K. YESSAD: interpolations at medium point for
!                                      semi-lagrangian temperature equation.
!        C. TEMPERTON   : 93-12-20 : interpolation at mid-point for
!                                      semi-Lagrangian moisture equation
!        M. Hortal   : 94-03-23 : interpolation at mid-point for
!                                      semi-Lagrangian momentum equations
!        Modified by K. YESSAD    : OCTOBER 1993. Semi-implicit scheme with
!                                   not reduced divergence.
!        Modified by K. YESSAD and R. EL KHATIB: 18/02/1994:
!                         Harmonisation of enhanced diffusions (LFREIN).
!        K. YESSAD: 18/02/1994. Improvement of format prints.
!                   Change definition of constants HDIR(...), HDCR(...),
!                    now times.
!        K. YESSAD: APRIL 1994. Unified horizontal diffusion
!                               + some cleaning in default values.
!        J.L. Ricard: 7/06/94. Allocation of the array FTHSOR (Physical fields
!                              for animation)
!        M.Tolstykh: 31/08/94: Modified decentering in semi-Lag. scheme.
!        C. Temperton   : 95-02-06 : Two-time-level scheme
!        K. YESSAD (JAN 1995):
!            - Call to SUCUD to initialise weights RCUDWL and RCUDWM for
!              optimised computation of CUD-5 derivatives.
!            - Default value of LVADL set to .T. at METEO-FRANCE.
!            - Split constant part of decentering factor into
!              VESLA for explicit terms and VESL for semi-implicit terms
!              in semi-lagrangian scheme.
!            - Add prints (value of NVINTSL, NITMP, SIQR, NDLNPR).
!        R. BUBNOVA (JAN 1995):
!            - Add integer NSLTOR.
!        K. YESSAD (MARCH 1995):
!            - Optimisation of semi-implicit scheme if variable decentering.
!            - Use new array NSE0 (YOMLAP) to store coefficients in
!              spectral matricial operators (GMR, SCGMAP, SCVESL,
!              Helmholtz and horizontal diffusion LU decompositions).
!        K. YESSAD (OCTOBER 1995):
!            - Add switches for accurate 2TL SL scheme, second-order
!              decentering for 2TL SL scheme, Tanguay-Ritchie modification
!              for SL scheme.
!            - Rewriting according to F90 norms.
!        C. Temperton   : 95-10-13 : New SITR, SIPR for two-time-level scheme
!                    and new treatment of orography in continuity equation
!        K. YESSAD (NOV 1995):
!            - Removal of HDC horizontal diffusion scheme.
!            - NEXPDH changed into REXPDH.
!        C. Temperton : 96-03-07 : Removal of time-filtering
!              in two-time-level scheme
!        C. Temperton : 96-04-16 : "Alternative (2nd-order) averaging"
!              and refinement of Coriolis term, both in two-time-level scheme
!        K. YESSAD (MARCH 1996):
!            - New switch LCORAN.
!        Modified by K. YESSAD (AUGUST 1996):
!            - Hermite cubic vertical interpolations for passive scalars.
!              Not yet coded for plane geometry.
!              Not yet coded for CUD-5 scheme.
!            - New variables VETAON and VETAOX to bound vertical position
!              of the origin point. Equivalent of what existed in the
!              cycle 15 is VETAON=VETAOX=1.
!            - Change for some default values (SL and HDIF schemes).
!            - Removal of variable uncentering.
!        M. TOLSTYKH (OCT 1996): Fourier space horizontal diffusion
!        C. Temperton : 96-10-23 : Default timesteps for 2TL scheme
!                                  - also default values for T159, T319
!        B.Edgington : 97-06-05 : Include control of mass correction
!        C. Temperton : 97-05-14 : NVLAG=3 and NWLAG=3 for SWE model
!        D. Giard : 97-04_23 : call to SUSTA even if NFLEVG=1 (conf. 923)
!        C. Temperton : 98-01-19 : 2TL SL scheme for SWE model
!        C. Temperton : 98-03-04 : default values of NITMP; prevent use of
!                                  LIMPF with stretched or rotated grid
!        J.Boutahar & R.Elkhatib :97-06-16: NH FULL-POS
!        K. YESSAD (98-05-07): use of L2TLFF also for non lagged physics,
!         NSTTYP=2, 3TLSLI scheme.
!        J. Boutahar : 98-06-15 : LJBENER to FALSE in case LELAM
!        K. YESSAD (98-08-05): cleanings.
!            - Removal of NODEC, L2TLAT, L2TLAW.
!            - Redefinition of NVLAG for 2D model:
!              NVLAG<0: Lagrangian formulation of continuity eqn.
!              NVLAG>0: Conventional formulation of continuity eqn.
!            - Redefinition of NWLAG for 2D model for consistency with 3D:
!              NWLAG=1 becomes NWLAG=2.
!            - Cleaning in some tests.
!            - Add LCUTRA in YOMDYN and NAMDYN.
!            - Removal of VESLA.
!            - LEVGO set to F by default for EUL model (if LECMWF=F).
!        K. YESSAD (98-12-04): new option 'lradvtoro'.
!        L. Gerard   : 98-12-07 : RPRESCR (Lvl from which horiz diff >)
!        K. YESSAD (98-12-18): LELTRA also for:
!            - 3D model (LSETTLS = T or F for RHS equations).
!            - 2D model with LSETTLS = T for RHS equations.
!        C. Temperton : 99-01-05 : NVLAG=2 for SWE model
!        R. El Khatib : 99-03-30 : NRUBC
!         + additional correction of K. YESSAD: BETADT has to be reset to 1
!           for SL2TL even if a value different from 1 is specified
!           in the namelist.
!        Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!        R. El Khatib : 99-05-21 default value of BETADT = 1. always. 
!        P. Gauthier  : 99-07-xx additional controls for Jc-dfi
!        C. Temperton : 99-08-16 : Removed redundant NVINTSL,RKROMA,LVADL;
!            check value of NQLAG only if LVENIN is true
!        C. Temperton : 99-08-27 : Allow LIMPF even if NCONF /= 1 !
!        C. Temperton : 99-09-08 : QM defaults true only for NCONF=1
!        C. Temperton : 00-03-24 : NITMP=2 for S/L TL/AD applications
!        C. Temperton : 00-04-11 : Bugfix for ECMWF only: definition of
!            VETAON and VETAOX to be independent of the existence of
!            passive scalars.
!        K. YESSAD : 99-11-17: VMAXTORO expression for ALADIN.
!        M. SZCZECH : 00-04-18: new variables for thermodynamic ozon.
!        D. Giard : 00-07-10 : control of NSITER
!        K. YESSAD:  00-08-07: relaxation of thin layer hypothesis.
!        M. Hortal:  01-11-08: set horizontal diffusion parameters
!        P. Smolikova : 01-03-30: options NPDVAR,NVDVAR for variables in NH.
!        J. PADILLA BARBOSA: 01-03-12: Subroutine SUDFHD
!        J. Masek : 25-05-2002: (NPDVAR, NVDVAR) other than (0, 0) enabled
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        R. El Khatib : 01-08-07 Pruning options
!        K. YESSAD: 02-03-12 Thin layer hyp relaxation for L2TLFF=T.
!        J. Vivoda:    03-2002: PC schemes for NH dynamics
!        P. Smolikova 02-09-30: variable d4 in NH (NVDVAR=4)
!        J. Masek : 12-10-2002: PC bugfix, SUPONG moved to ALADIN version
!                               of CNT3 (sponge disabled for ARPEGE)
!        Modified 08-2002 C. Smith : use "w" as prognostic variable in the
!         semi-lag advection of vertical divergence in the NH model.
!        R. El Khatib : 03-01-14 Remove fullpos aspects (see pos.F90)
!        R. El Khatib : 03-04-17 Use MAXVAL
!        F. Vana      : 03-08-25 setup of YOMSLD
!        M.Hamrud : 03-04-03 GFL
!        C. Fischer: 03-08-19 allocate t9 gfl for predictor/corrector
!         (used to save t0 initial data while processing the corrector step)
!         R. El Khatib : 03-04-17 Use MAXVAL
!        C. Moussy : 03-10-01 LDCOUPLING argument in SET_GFL_ATTR calls 
!        P.BENARD : 03-10-08 New set-up for horiz. diffusions
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

#endif

IMPLICIT NONE

! * DUMMY:
INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 
!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JPLL
PARAMETER(JPLL=1)

REAL(KIND=JPRB) :: ZPRES(JPLL ,0:NFLEVG),ZPRESF(JPLL ,NFLEVG)
REAL(KIND=JPRB) :: ZRPRE(JPLL ,  NFLEVG),ZRPP  (JPLL ,NFLEVG)
REAL(KIND=JPRB) :: ZDELP(JPLL ,NFLEVG),ZRDELP(JPLL ,NFLEVG),ZLNPR(JPLL ,NFLEVG)
REAL(KIND=JPRB) :: ZALPH(JPLL ,NFLEVG),ZRTGR(JPLL ,NFLEVG)
REAL(KIND=JPRB) :: ZWORK(2*NFLEVG)
REAL(KIND=JPRB) :: ZWO(NFLEVG+1),ZA(NFLEVG,NFLEVG),ZFR(NFLEVG)
REAL(KIND=JPRB) :: ZFI(NFLEVG),ZMO(NFLEVG,NFLEVG)

INTEGER(KIND=JPIM) :: IWO(NFLEVG+1)

INTEGER(KIND=JPIM) :: IER, ISIGN, J, JJ, JL1, JL2, JLEV, JLON
INTEGER(KIND=JPIM) :: JGFL

LOGICAL :: LL2D
LOGICAL :: LL2TLFFX_NOVC
LOGICAL :: LL2TLFFX_VC
LOGICAL :: LL2TLFFX
LOGICAL :: LL2TLNOANT
LOGICAL :: LL3TLSLI
LOGICAL :: LLN2HYD
LOGICAL :: LL2DPLANE
LOGICAL :: LLT9,LLADVO3
LOGICAL :: LLSLHD_LAM,LLSLHD_SPH_HDI,LLSLHD_SPH_HDG

REAL(KIND=JPRB) :: ZDET, ZDGMRPC, ZEPS, ZGMRA0, ZGMRA1,&
 & ZGMRA2, ZNEXPDHV, ZSTRETE, ZSTRETEN, ZSTRETEX, &
 & ZSUM, ZTES, ZSLHDP1, ZSLHDP2, ZLXY, ZTSTEP  

CHARACTER(LEN=10) :: CLSLINT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "eigsol.intfb.h"
#include "gppref.intfb.h"
#include "gppreh.intfb.h"
#include "gpxyb.intfb.h"
#include "posnam.intfb.h"
#include "scordo.intfb.h"
#include "submat.intfb.h"
#include "sudfhd.intfb.h"
#include "sufgphd.intfb.h"
#include "sugmra.intfb.h"
#include "sugmrd.intfb.h"
#include "sugmre.intfb.h"
#include "suhdf.intfb.h"
#include "suhdir.intfb.h"
#include "suhdu.intfb.h"
#include "suheg.intfb.h"
#include "susmap.intfb.h"
#include "susta.intfb.h"
#include "suxdhv.intfb.h"

!     ------------------------------------------------------------------
#include "namdyn.h"
#include "namtestvar.h"

!     ------------------------------------------------------------------

!*       1.    Set default values.
!              -------------------

IF (LHOOK) CALL DR_HOOK('SUDYN',0,ZHOOK_HANDLE)
ZDET=0._JPRB
IER=0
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
ENDIF
tstep_traj=-1.  ! TSTEP can still be modified
nsmax_traj=nsmax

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
  REXPDHU=4._JPRB
  RRDXTAU=20.8_JPRB
  RDAMPDIV= 1._JPRB
  IF(.NOT.LSLAG) RDAMPDIV=2.5_JPRB
ELSE
  LNEWHD=.FALSE.
  REXPDH=4._JPRB
  FRANDH=0._JPRB
  REXPDHU=4._JPRB
  RRDXTAU=123._JPRB
  RDAMPDIV= 5._JPRB
ENDIF

SLEVDH=1._JPRB
SLEVDH2=0.01_JPRB
NSREFDH=NSMAX
SLEVDHU=1._JPRB
SLEVDHU2=0.01_JPRB
NSREFDHU=NSMAX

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
    LELTRA=LTWOTL
    LADVF=.FALSE.
    RW2TLFF=0.0_JPRB
    LIMPF=.TRUE.
    LSETTLS=.FALSE.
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
  ELSE
    SITR=300._JPRB
    SIPR=80000._JPRB
  ENDIF
ELSE
  LIMPF=.FALSE.
  LLN2HYD=.FALSE.
  LELTRA=.FALSE.
  IF (LSLAG.AND.LTWOTL.AND.(.NOT.LL2D)) THEN
    ! * SL2TL scheme, 3D model.
    LADVF=.TRUE.
    RW2TLFF=0._JPRB
    LSETTLS=.TRUE.
    NITMP=3
    RCMSLP0=1._JPRB
    XIDT=0.05_JPRB
    VESL=0._JPRB
    SITR=300._JPRB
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
    SIPR=80000._JPRB
  ENDIF
ENDIF

SITRA=0.

IF (LECMWF) THEN
  NVLAG=3
  NTLAG=3
  NWLAG=3
  NSPDLAG=3
  NSVDLAG=3
  IF (LSLAG.AND.NCONF == 1) THEN
    LQMHW = .TRUE.
    LQMHT = .TRUE.
    LQMQ  = .TRUE.
    LQMP  = .TRUE.
  ELSE
    LQMHW = .FALSE.
    LQMHT = .FALSE.
    LQMQ  = .FALSE.
    LQMP  = .FALSE.
  ENDIF
  IF (LSLAG.AND.(YL%LGP.OR.YI%LGP.OR.YA%LGP)) THEN
    LADVAMV = .TRUE.
  ELSE
    LADVAMV = .FALSE.
  ENDIF
  LQMV  = .TRUE.
ELSE
  NVLAG=3
  NWLAG=3
  NTLAG=3
  NSPDLAG=3
  NSVDLAG=3
  LQMHW = .FALSE.
  LQMHT = .FALSE.
  LQMQ  = .FALSE.
  LQMP  = .FALSE.
  LADVAMV = .FALSE.
  LQMV  = .FALSE.
ENDIF
LQMW  = .FALSE.
LQMT  = .FALSE.
LQMHQ = .FALSE.
LQMHP = .FALSE.
LQMHV = .FALSE.
LQMPD = .FALSE.
LQMHPD= .FALSE.
LQMVD = .FALSE.
LQMHVD= .FALSE.
LHVSV = .FALSE.
LHVO3 = .FALSE.

ZTES=0._JPRB

IF(LFULLIMP)THEN
  BCOR_VERT=0.5_JPRB
  BCOR_HORIZ=0.5_JPRB
  BCOR=MAX(BCOR_VERT,BCOR_HORIZ)
  LSIMPLE_FIRST=.FALSE.
  LSIMPLE_ITER=.FALSE.
  LSIMPLE_LAST=.FALSE.
  NCURRENT_ITER=0
  NSITER=1
ELSE
  BCOR_VERT=0.0_JPRB
  BCOR_HORIZ=0.0_JPRB
  BCOR=0.0_JPRB
  LSIMPLE_FIRST=.FALSE.
  LSIMPLE_ITER=.FALSE.
  LSIMPLE_LAST=.FALSE.
  NCURRENT_ITER=0
  NSITER=0
ENDIF

IF (LECMWF) THEN
  VNORM = 0.04_JPRB
ELSE
  VNORM = 1._JPRB
ENDIF

VMAX1=220._JPRB
VMAX2=280._JPRB

!     For SLI scheme, VETAON=VETAOX=0 highly desirable for ozon.
IF (LECMWF.OR.NFPASS == 0) THEN
!       * Provisional maintain of the old solution.
  VETAON=1
  VETAOX=1
ELSE
!       * Highly desirable value especially for ozon.
  VETAON=0
  VETAOX=0
ENDIF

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

!*       1.9 Specific variables for NH model.

IF (LNHDYN) THEN
  LVERAVE_HLUV=.TRUE.
ELSE
  LVERAVE_HLUV=.FALSE.
ENDIF

!        1.10  INITIAL VALUES FOR SAFE VERTICAL SEPARATION FOR UPDATES
!              (VECTORIZATION AF ADJOINT SEMILAGRANGIEN)

NVSEPC=4
NVSEPL=2

!*       1.11 Semi Lagrangian diffusion (SLHD)

! These defaults are currently valid for ALADIN, they must
! be tuned for ARPEGE in the future.

SLHDA   =  20._JPRB
SLHDB   =  1.0_JPRB
SLHDAB  =  5._JPRB
SLHDD0  =  0.0001_JPRB
SLHDKMAX=  1.0_JPRB
ALPHINT =  0.1_JPRB
GAMMAX  =  0.0_JPRB
REXPDHT = REXPDH
IF (LSLHD) THEN
  HHDVOR  = 2.0_JPRB
  HHDDIV  = 2.0_JPRB
  HHDT    = 2.0_JPRB
  HHDQ    = 2.0_JPRB
  HHDO3   = 2.0_JPRB
  HHDPD   = 2.0_JPRB
  HHDVD   = 2.0_JPRB
  VPSHDOT = 6._JPRB
ELSE
  HHDVOR  = 1.0_JPRB
  HHDDIV  = 1.0_JPRB
  HHDT    = 1.0_JPRB
  HHDQ    = 1.0_JPRB
  HHDO3   = 1.0_JPRB
  HHDPD   = 1.0_JPRB
  HHDVD   = 1.0_JPRB
  VPSHDOT = 1.0_JPRB
ENDIF

! The two following ones are local in SUDYN and are also present in NAMDYN.
ZSLHDP1=3._JPRB
ZSLHDP2=0.0_JPRB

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

! This should go in suvar but it seems that
! TSTEP is not known yet when suvar is called...
IF (LTESTVAR) THEN
  ltestspec=.false.
  nsmax_testvar=NSMAX
  time_testvar=12.

  CALL POSNAM(NULNAM,'NAMTESTVAR')
  READ(NULNAM,NAMTESTVAR)

  nstep_testvar=NINT(time_testvar*3600./TSTEP)
  nsmax_testvar=MIN(nsmax_testvar,NSMAX)
ENDIF

!*       2.3   Reset variables and test

IF(LLN2HYD) THEN
  IF(NFLEVG == 90) THEN
    RHYDR0=0.163_JPRB
  ELSE
    RHYDR0=LOG(2.0_JPRB)
  ENDIF
ENDIF
TDT=TSTEP

IF (SITRA < 0.00001) THEN
  SITRA=SITR
ENDIF

CALL SUHDIR(NSMAX,NDLON,RSTRET,RNLGINC)

IF (NOPGMR == 4)  THEN !Fourier Horiz. Diffusion
  CALL SUDFHD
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
    WRITE(KULOUT,*) 'LSETTLS ONLY WORKS WITH NWLAG=NVLAG=3'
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
  IF (LIMPF.AND.(NSTTYP /= 1.OR.RSTRET /= 1.0_JPRB)) THEN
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
! * Use LFULLIMP=T when not coded?
  IF (LFULLIMP.AND..NOT.(NWLAG == 3.AND.NTLAG == 3.AND.NVLAG == 3 &
     & .AND.LTWOTL)) THEN  
    WRITE(KULOUT,*) 'LFULLIMP ONLY WORKS WITH NWLAG=NTLAG=NVLAG=3'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF (LNHDYN.AND.LFULLIMP.AND..NOT.(NSPDLAG == 3.AND.NSVDLAG == 3 &
     & .AND.LTWOTL)) THEN  
    WRITE(KULOUT,*) 'LFULLIMP ONLY WORKS WITH NSPDLAG=NSVDLAG=3'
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
  IF (LIMPF.AND.(NSTTYP /= 1.OR.RSTRET /= 1.0_JPRB)) THEN
    WRITE(KULOUT,*) 'LIMPF CANNOT BE USED WITH TILTING OR',' STRETCHING.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
! * Use LHVO3 when not coded?
  IF (LHVO3.AND.LRPLANE) THEN
    WRITE(KULOUT,*) 'LHVO3=T NOT CODED FOR PLANE GEOMETRY.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
! * Use LHVSV when not coded?
  IF (LHVSV.AND.LRPLANE) THEN
    WRITE(KULOUT,*) 'LHVSV=T NOT CODED FOR PLANE GEOMETRY.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
! * Proper use of LSITRIC?
  IF (LSITRIC.AND.(LIMPF.OR.LSIDG)) THEN
    WRITE(KULOUT,*) 'LSITRIC MUST BE FALSE.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
! * Use Eulerian scheme with options only available in SL?
  IF(LADVAMV.AND..NOT.LSLAG) THEN
    WRITE(KULOUT,*) ' LADVAMV=TRUE NOT ALLOWED IN EULERIAN.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF(YO3%LGP.AND..NOT.LSLAG.AND.NSTOP > 0) THEN
    WRITE(KULOUT,*) ' YO3%LGP=TRUE NOT ALLOWED IN EULERIAN.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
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
IF (LL2D) THEN
  XIDT=0._JPRB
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

IF(LFULLIMP)THEN
  NVLAG=4
  NTLAG=4
  NWLAG=4
ENDIF

SIRPRG=RD*SITR
SIRPRN=1.0_JPRB/SIPR

IF (REFGEO <= 0.0_JPRB) THEN
  CALL ABOR1(' SUDYN : REFGEO MUST BE GREATER THAN 0.')
ENDIF

IF (VNORM <= 0.0_JPRB) THEN
  WRITE(UNIT=KULOUT,FMT=&
   & '('' WRONG CHOICE FOR THE SCALING OF VERTICAL EIGENMODES '')')  
  CALL ABOR1('SUDYN : ABOR1 CALLED')
ENDIF

IF( LSETTLS.AND.LPC_NESC )THEN
  WRITE(KULOUT,*) 'LSETTLS cannot be used with LPC_NESC'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF

IF( LPC_XIDT.AND..NOT.(LPC_FULL.OR.LPC_NESC) )THEN
  WRITE(KULOUT,*) 'LPC_XIDT has meaning only with key LPC_FULL or LPC_NESC'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF

IF( LPC_XIDT.AND.XIDT <= 0.0_JPRB )THEN
  WRITE(KULOUT,*) 'If LPC_XIDT is on then XIDT has to be bigger than 0.0'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF

IF( LPC_FULL.AND.XIDT > 0.0_JPRB.AND.(.NOT.LPC_XIDT) )THEN
  WRITE(KULOUT,*) 'LPC_FULL with XIDT > 0.0 requires LPC_XIDT to be .TRUE.'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF

IF( LPC_NESC.AND.XIDT > 0.0_JPRB.AND.(.NOT.LPC_XIDT) )THEN
  WRITE(KULOUT,*) 'LPC_NESC with XIDT > 0.0 requires LPC_XIDT to be .TRUE.'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF

IF( LPC_OLD.AND..NOT.LNHDYN )THEN
  WRITE(KULOUT,*) 'Old D3 Predictor/Corrector (LPC_OLD) works for NH dynamics only'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF

IF( LPC_NESC.AND..NOT.(LPC_FULL.OR.LPC_NOTR) )THEN
  WRITE(KULOUT,*) 'LPC_NESC (nonetrapolating scheme) HAS MEANING ONLY WITH PC SCHEME LPC_FULL.OR.LPC_NOTR'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF

IF( NSITER==0.AND.((LPC_OLD.AND.LNHDYN).OR.LPC_FULL.OR.LPC_NOTR ) )THEN
  WRITE(KULOUT,*) 'No iterations NSITER=0 but LPC_OLD or LPC_FULL or LPC_NOTR is .T.'
  WRITE(KULOUT,*) 'A lot of meaningless allocations'
!  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF

IF( NSITER>0.AND..NOT.((LPC_OLD.AND.LNHDYN).OR.LPC_FULL.OR.LPC_NOTR))THEN
  WRITE(KULOUT,*) 'NH dyn with NSITER>0 needs LPC_OLD or LPC_FULL or LPC_NOTR'          
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF

IF( LPC_OLD.AND.(LPC_FULL.OR.LPC_NOTR.OR.LFULLIMP) )THEN
  WRITE(KULOUT,*) 'Two versions of iterative scheme are ON'          
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF

IF( LPC_FULL.AND.(LPC_NOTR.OR.LFULLIMP) )THEN
  WRITE(KULOUT,*) 'Two versions of iterative scheme are ON'          
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF

IF( LPC_NOTR.AND.LFULLIMP )THEN
  WRITE(KULOUT,*) 'Two versions of iterative scheme are ON'          
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF

IF( .NOT.LTWOTL.AND.(LPC_FULL.OR.LPC_NOTR).AND.(NSITER>0) )THEN
  WRITE(KULOUT,*) 'P/C scheme not yet coded for 3TL'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF

IF(LNHDYN) THEN
  IF(.NOT.LELAM.AND.RSTRET /= 1.0_JPRB) THEN
    IF(NSTOP > 0.OR.NEINI /= 0) THEN
      WRITE(KULOUT,*) 'Non hydrostatic is not yet ready for'
      WRITE(KULOUT,*) 'stretched sphere geometry. Run Aladin.'
      CALL ABOR1('SUDYN: ABOR1 CALLED')
    ENDIF
  ENDIF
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

IF (NSITER < 0) THEN
  CALL ABOR1('SUDYN: NEGATIVE NSITER NOT ALLOWED')
ELSEIF (NSITER > 0 .AND..NOT.(LFULLIMP.OR.LRUBC.OR.LPC_OLD.OR.LPC_FULL.OR.LPC_NOTR)) THEN
  CALL ABOR1('SUDYN: NSITER > 0 ONLY FOR LFULLIMP.OR.LRUBC.OR.LPC_OLD.OR.LPC_FULL.OR.LPC_NOTR')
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

!      Check SLHD:

LLSLHD_LAM=LSLHD.AND.LELAM
LLSLHD_SPH_HDI=LSLHD.AND.(.NOT.LELAM).AND.(NOPGMR == 0)
LLSLHD_SPH_HDG=LSLHD.AND.(.NOT.LELAM).AND.(NOPGMR /= 0)
IF (.NOT.LSLHD) THEN
  ! * Is there at least one HHD[X] different from 1 when LSLHD=F?
  IF ((HHDVOR /= 1.0_JPRB).OR.(HHDDIV /= 1.0_JPRB) &
     & .OR.(HHDT /= 1.0_JPRB).OR.(HHDQ /= 1.0_JPRB).OR.(HHDO3 /= 1.0_JPRB)) THEN  
    WRITE(KULOUT,*) &
     & 'SUDYN: if LSLHD=F, all the HHD[X] must be set to 1.'  
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  ! * Are there two different values for REXPDHT and REXPDH when LSLHD=F?
  IF (REXPDHT /= REXPDH) THEN
    WRITE(KULOUT,*) &
     & 'SUDYN: if LSLHD=F, REXPDHT must be equal to REXPDH.'  
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
ELSEIF (LLSLHD_LAM.OR.LLSLHD_SPH_HDI) THEN
  ! * Use negative values for HHD[X]?
  IF ((HHDVOR  < 0.0_JPRB).OR.(HHDDIV < 0.0_JPRB).OR.(HHDPD < 0.0_JPRB) &
     & .OR.(HHDT  < 0.0_JPRB).OR.(HHDQ  < 0.0_JPRB) .OR.(HHDO3 < 0.0_JPRB) &
     & .OR.(HHDVD < 0.0_JPRB)) THEN  
    WRITE(KULOUT,*) &
     & 'SUDYN WARNING: HHDx should not be negative value!'  
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  ! * Use REXPDHT > REXPDH in ALADIN?
  IF (LLSLHD_LAM.AND.(REXPDHT > REXPDH)) THEN
    WRITE(KULOUT,*) &
     & 'SUDYN WARNING: REXPDHT is recommended to be smaller than REXPDH !'  
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  ! * Use REXPDHT /= REXPDH in ARPEGE?
  IF (LLSLHD_SPH_HDI.AND.(REXPDHT /= REXPDH)) THEN
    WRITE(KULOUT,*) &
     & 'SUDYN WARNING: in ARPEGE, REXPDHT must be equal to REXPDH !'  
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  ! * Use ALPHINT out of interval [0;0.5]?
  IF ((ALPHINT < 0.0_JPRB ).OR.(ALPHINT > 0.5_JPRB )) THEN
    WRITE(KULOUT,*) &
     & 'SUDYN WARNING: ALPHINT should be within interval <0,0.5> !'  
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  ! * Use GAMMAX out of interval [0;1]?
  IF ((GAMMAX < 0.0_JPRB ).OR.(GAMMAX > 1.0_JPRB )) THEN
    WRITE(KULOUT,*) &
     & 'SUDYN WARNING: GAMMAX should be within interval <0,1> !'  
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  ! * Use SLHDKMAX out of interval [0;5]?
  IF ((SLHDKMAX <= 0.0_JPRB ).OR.(SLHDKMAX > 5._JPRB)) THEN
    WRITE(KULOUT,*) &
     & 'SUDYN WARNING: SLHDKMAX is restricted to interval <0,5>'  
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  ! * Use SLHDKMAX > 1?
  IF (SLHDKMAX  > 1.0_JPRB ) THEN
    WRITE(KULOUT,*) &
     & 'SUDYN WARNING!: SLHDKMAX bigger than 1. should cause',&
     & ' unpredictable consequences!'  
  ENDIF
  ! * Warning if LELAM=F: 
  IF (.NOT.LELAM) THEN
    WRITE(KULOUT,*) &
     & 'SUDYN WARNING!: Some SLHD defaults can be currently',&
     & ' not correctly specified for spherical geometry!'  
  ENDIF
ELSEIF (LLSLHD_SPH_HDG) THEN
  WRITE(KULOUT,*) &
   & 'SUDYN WARNING: Please do not currently use LSLHD=T ',&
   & 'with unified diffusion scheme or Fourier diffusion scheme.'  
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF

! * Use VPSHDOT < 0?
IF (VPSHDOT <= 0.0_JPRB) THEN
  WRITE(KULOUT,*) &
   & 'SUDYN WARNING: VPSHDOT must be always above 0. !'  
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF

! * Use SLHD with monotonous interpolations?
IF (LSLHD.AND.(LQMW.OR.LQMT.OR.LQMQ.OR.LQMP.OR.LQMV.OR.LQMPD.OR.LQMVD)) THEN
  WRITE(KULOUT,*) &
   & 'SUDYN WARNING: when LSLHD=T, monotonous interpolations cannot be used.'  
  WRITE(KULOUT,*) 'All the LQM[X] must be reset to .F.'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF

! * Use SLHD with horizontally monotonous interpolations?
IF (LSLHD.AND.(LQMHW.OR.LQMHT.OR.LQMHQ.OR.LQMHP.OR.LQMHV.OR.LQMHPD.OR.LQMHVD))&
   & THEN  
  WRITE(KULOUT,*) &
   & 'SUDYN WARNING: when LSLHD=T,',&
   & 'horizontally monotonous interpolations cannot be used.'  
  WRITE(KULOUT,*) 'All the LQMH[X] must be reset to .F.'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF

! * Use SLHD with vertical Hermite cubic interpolations?
IF (LSLHD.AND.(LHVSV.OR.LHVO3)) THEN
  WRITE(KULOUT,*) &
   & 'SUDYN WARNING: when LSLHD=T,',&
   & 'vertical Hermite cubic interpolations cannot be used.'  
  WRITE(KULOUT,*) 'All the LHV[X] must be reset to .F.'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF

! * Use SLHD with vertical spline cubic interpolations?
IF (LSLHD.AND.LVSPLIP) THEN
  WRITE(KULOUT,*) &
   & 'SUDYN WARNING: when LSLHD=T,',&
   & 'vertical spline cubic interpolations cannot be used.'  
  WRITE(KULOUT,*) 'LVSPLIP must be reset to .F.'
  CALL ABOR1('SUDYN: ABOR1 CALLED')
ENDIF

!     ------------------------------------------------------------------

!*       3.    INITIALIZE STANDARD ATMOSPHERE.
!              -------------------------------

CALL SUSTA

!     ------------------------------------------------------------------

!*       4.    INITIALIZE COEFFICIENTS FOR SPECTRAL MULTIPLICATIONS
!              BY POLYNOMIAL EXPRESSIONS OF GM (GM=MAP FACTOR).
!              ----------------------------------------------------

IF (LSIDG) THEN
  CALL SUSMAP(KULOUT,NSMAX,RSTRET,NSE0,SCGMAP(1,1),SCGMAP(1,2),SCGMAP(1,3))
ENDIF

!     ------------------------------------------------------------------

!*       5.    Print final values.
!              -------------------

WRITE(UNIT=KULOUT,FMT='('' COMMON YOMDYN '')')
WRITE(UNIT=KULOUT,FMT='('' TSTEP  = '',E14.8 &
 & ,'' TDT    = '',E14.8 )') TSTEP,TDT  
WRITE(UNIT=KULOUT,FMT='('' REPS1  = '',E14.8 &
 & ,'' REPS2  = '',E14.8)') REPS1 ,REPS2  
WRITE(UNIT=KULOUT,FMT='('' REPSM1  = '',E14.8 &
 & ,'' REPSM2  = '',E14.8 &
 & ,'' REPSP1  = '',E14.8)')&
 & REPSM1,REPSM2,REPSP1  
WRITE(UNIT=KULOUT,FMT='('' LNEWHD  = '',L2 &
 & ,'' RRDXTAU = '',E14.8 &
 & ,'' RDAMPDIV  = '',E14.8)')&
 & LNEWHD,RRDXTAU,RDAMPDIV  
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
WRITE(UNIT=KULOUT,FMT='('' HDIRSV  = '',E14.8 &
 & ,'' HDIRSP  = '',E14.8)')&
 & HDIRSV,HDIRSP  
WRITE(UNIT=KULOUT,FMT='('' HDURVOR = '',E14.8 &
 & ,'' HDURDIV = '',E14.8)')&
 & HDURVOR,HDURDIV  
WRITE(UNIT=KULOUT,FMT='('' HDURT   = '',E14.8 &
 & ,'' HDURQ   = '',E14.8)')&
 & HDURT,HDURQ  
WRITE(UNIT=KULOUT,FMT='(A,E14.8)') ' HDURO3 = ', HDURO3
WRITE(UNIT=KULOUT,FMT='('' HDURPD  = '',E14.8 &
 & ,'' HDURVD  = '',E14.8)')&
 & HDURPD,HDURVD  
WRITE(UNIT=KULOUT,FMT='('' HDURSV  = '',E14.8 &
 & ,'' HDURSP  = '',E14.8)')&
 & HDURSV,HDURSP  
WRITE(UNIT=KULOUT,FMT='('' HDFRVOR = '',E14.8 &
 & ,'' HDFRDIV = '',E14.8)')&
 & HDFRVOR,HDFRDIV  
WRITE(UNIT=KULOUT,FMT='('' HDFRT   = '',E14.8 &
 & ,'' HDFRQ   = '',E14.8)')&
 & HDFRT,HDFRQ  
WRITE(UNIT=KULOUT,FMT='(A,E14.8)') ' HDFRO3 = ', HDFRO3
!      WRITE(UNIT=KULOUT,FMT='('' HDFRPD  = '',E14.8
!     S     ,'' HDFRVD  = '',E14.8)')
!     S HDFRPD,HDFRVD
WRITE(UNIT=KULOUT,FMT='('' HDFRSV  = '',E14.8 &
 & ,'' HDFRSP  = '',E14.8)')&
 & HDFRSV,HDFRSP  
WRITE(UNIT=KULOUT,FMT='(A,E14.8)') ' REXPDHU = ', REXPDHU
WRITE(UNIT=KULOUT,FMT='(&
 & '' SLEVDHU = '',E14.8,'' SLEVDHU2 = '',E14.8 &
 & ,'' NSREFDHU = '',I3)')&
 & SLEVDHU,SLEVDHU2,NSREFDHU  
WRITE(UNIT=KULOUT,&
 & FMT='('' REXPDH = '',E14.8,'' FRANDH = '',E14.8)')&
 & REXPDH,FRANDH  
WRITE(UNIT=KULOUT,FMT='(&
 & '' SLEVDH = '',E14.8,'' SLEVDH2 = '',E14.8 &
 & ,'' NSREFDH = '',I3)')&
 & SLEVDH,SLEVDH2,NSREFDH  
WRITE(UNIT=KULOUT,FMT='('' BETADT = '',E14.8,'' XIDT = '',E14.8 &
 & ,'' SITR   = '',E14.8 &
 & ,'' SITRA  = '',E14.8 &
 & ,'' SIPR   = '',E14.8 &
 & ,'' NSITER = '',I2)')&
 & BETADT,XIDT,SITR,SITRA,SIPR,NSITER  
WRITE(UNIT=KULOUT,FMT='('' NITMP= '',I2)') NITMP
WRITE(UNIT=KULOUT,FMT='('' REFGEO = '',E14.8 &
 & ,'' NVLAG  = '',I8,'' NWLAG  = '',I8 &
 & ,'' NTLAG = '',I8)')&
 & REFGEO,NVLAG,NWLAG,NTLAG  
WRITE(UNIT=KULOUT,FMT='('' NSVDLAG = '',I8 &
 & ,'' NSPDLAG = '',I8)') NSVDLAG,NSPDLAG  
WRITE(UNIT=KULOUT,FMT='('' LADVAMV = '',L2)') LADVAMV
WRITE(UNIT=KULOUT,FMT='('' LQMW = '',L2 &
 & ,'' LQMHW  = '',L2,'' LQMT  = '',L2,'' LQMHT  = '',L2 &
 & ,'' LQMQ = '',L2,'' LQMHQ = '',L2)')&
 & LQMW,LQMHW,LQMT,LQMHT,LQMQ,LQMHQ  
WRITE(UNIT=KULOUT,FMT='('' LQMP = '',L2 &
 & ,'' LQMHP  = '',L2,'' LQMV  = '',L2,'' LQMHV  = '',L2)')&
 & LQMP,LQMHP,LQMV,LQMHV  
WRITE(UNIT=KULOUT,FMT='('' LQMPD = '',L2 &
 & ,'' LQMHPD  = '',L2,'' LQMVD  = '',L2,'' LQMHVD  = '',L2)')&
 & LQMPD,LQMHPD,LQMVD,LQMHVD  
WRITE(UNIT=KULOUT,FMT='('' LHVSV = '',L2,'' LHVO3 = '',L2)') LHVSV,LHVO3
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
WRITE(UNIT=KULOUT,FMT='('' LVDAUX = '',L2)') LVDAUX
WRITE(UNIT=KULOUT,FMT='('' NVSEPC = '',I8,'' NVSEPL = '',I8)') NVSEPC, NVSEPL
IF (LSLHD) THEN
  WRITE(KULOUT,*) 'SUDYN: variables controlling SLHD scheme.'
  WRITE(UNIT=KULOUT,FMT='('' SLHDA  = '',E10.4)') SLHDA
  WRITE(UNIT=KULOUT,FMT='('' SLHDB  = '',E10.4)') SLHDB
  WRITE(UNIT=KULOUT,FMT='('' SLHDAB = '',E10.4)') SLHDAB
  WRITE(UNIT=KULOUT,FMT='('' SLHDD0 = '',E10.4)') SLHDD0
  WRITE(UNIT=KULOUT,FMT='('' ALPHINT= '',E10.4)') ALPHINT
  WRITE(UNIT=KULOUT,FMT='('' GAMMAX = '',E10.4)') GAMMAX
  WRITE(UNIT=KULOUT,FMT='('' SLHDKMAX= '',E10.4)') SLHDKMAX
  WRITE(UNIT=KULOUT,FMT='('' HHDVOR = '',E10.4)') HHDVOR
  WRITE(UNIT=KULOUT,FMT='('' HHDDIV = '',E10.4)') HHDDIV
  WRITE(UNIT=KULOUT,FMT='('' HHDT   = '',E10.4)') HHDT
  WRITE(UNIT=KULOUT,FMT='('' HHDQ   = '',E10.4)') HHDQ
  WRITE(UNIT=KULOUT,FMT='('' HHDO3  = '',E10.4)') HHDO3
  WRITE(UNIT=KULOUT,FMT='('' HHDPD  = '',E10.4)') HHDPD
  WRITE(UNIT=KULOUT,FMT='('' HHDVD  = '',E10.4)') HHDVD
  WRITE(UNIT=KULOUT,FMT='('' REXPDHT= '',E10.4)') REXPDHT
  WRITE(UNIT=KULOUT,FMT='('' VPSHDOT= '',E10.4)') VPSHDOT
ENDIF

!     ------------------------------------------------------------------

!*       6.    INITIALIZE SEMI-IMPLICIT AND VERTICAL NORMAL MODES.
!              ---------------------------------------------------

IF(NFLEVG > 1) THEN

!*       6.1   INITIALIZE SEMI-IMPLICIT COMPUTATION.

  DO JLON=1,JPLL
    ZPRES(JLON,NFLEVG)=SIPR
  ENDDO

  CALL GPPREH(JPLL,JPLL,JPLL,NFLEVG,VAH,VBH,ZPRES)
  CALL GPXYB(JPLL,JPLL,JPLL,NFLEVG,VDELB,VC,&
   & ZPRES,ZDELP,ZRDELP,ZLNPR,ZALPH,ZRTGR,ZRPRE,ZRPP)  
  CALL GPPREF(JPLL,JPLL,JPLL,NFLEVG,VAH,VBH,ZALPH,ZPRES,ZPRESF)

  DO JLEV=1,NFLEVG
    SIDELP(JLEV)=ZDELP(1,JLEV)
    SIRDEL(JLEV)=ZRDELP(1,JLEV)
    SILNPR(JLEV)=ZLNPR(1,JLEV)
    SIALPH(JLEV)=ZALPH(1,JLEV)
    SITLAH(JLEV)=ZPRES(1,JLEV)
  ENDDO
  DO JLEV=1,NFLEVG
    SITLAF(JLEV)=ZDELP(1,JLEV)/ZLNPR(1,JLEV)
    SIDPHI(JLEV)=RD*SITR*ZLNPR(1,JLEV)
  ENDDO
  DO J=1,NFLEVG
    WRITE(UNIT=KULOUT,FMT='('' JLEV = '',I3.3,&
     & '' SITLAF = '',E14.8,'' SIDPHI = '',E14.8)')&
     & J,SITLAF(J),SIDPHI(J)  
  ENDDO

  SITLAH(0)=ZPRES(1,0)

!*       6.2   INITIALIZE MATRIX B (SIB)

  CALL SUBMAT
  
!*       6.3   SOLVE EIGEN PROBLEM

  DO JL1=1,NFLEVG
    DO JL2=1,NFLEVG
      ZA(JL1,JL2)=SIB(JL1,JL2)
    ENDDO
  ENDDO

  CALL EIGSOL(NFLEVG,NFLEVG,ZA,ZFR,ZFI,1,ZMO,IWO,ZWO,IER)
  IF(IER /= 0)THEN
    CALL ABOR1('ABORT IN SUDYN AFTER CALL TO RG')
  ENDIF
  CALL SCORDO(NFLEVG,ZFR,ZFI,ZMO,ZA)

  DO JL1=1,NFLEVG
    DO JL2=1,NFLEVG
      SIMO(JL1,NFLEVG+1-JL2)=ZMO(JL1,JL2)
    ENDDO
  ENDDO

  DO JL1=1,NFLEVG
    SIVP(NFLEVG+1-JL1)=ZFR(JL1)
  ENDDO

  ZTES=MAXVAL(ZFI)

!        6.4   NORMALIZE THE VERTICAL MODES
!                               --
! NEW SCALING     , > X(J)**2 *DP(J)/PSOL = VNORM
!                               --
!  (PRESERVING THE AMPLITUDE OF THE EIGENMODE AS THE VERTICAL RESOLUTION
!   -NFLEVG- CHANGES , C.TEMPERTON  09/91)

  DO J=1,NFLEVG
    ZSUM = 0._JPRB
    DO JJ=1,NFLEVG
      ZSUM=ZSUM+SIMO(JJ,J)*SIMO(JJ,J)*SIDELP(JJ)
    ENDDO
    ZSUM = ZSUM/SIPR/VNORM
    ZSUM = SQRT(ZSUM)
    DO JJ=1,NFLEVG
      SIMO(JJ,J) = SIMO(JJ,J)/ZSUM
    ENDDO
  ENDDO

!        6.5   CHECK SIGNS OF VERTICAL MODES

  DO J=1,NFLEVG
    ISIGN = +1
    IF (SIMO(NFLEVG,J) < 0.0_JPRB) ISIGN = -ISIGN
    IF (ISIGN == -1) THEN
      DO JJ=1,NFLEVG
        SIMO(JJ,J) = -SIMO(JJ,J)
      ENDDO
    ENDIF
  ENDDO

  DO JL1=1,NFLEVG
    DO JL2=1,NFLEVG
      ZMO(JL1,JL2) = SIMO(JL1,JL2)
    ENDDO
  ENDDO

!*       6.6   INVERSE MODE MATRIX

  ZEPS=100.0_JPRB*TINY(1.0_JPRB)
  CALL MINV(ZMO,NFLEVG,NFLEVG,ZWORK,ZDET,ZEPS,0,1)
  DO JL1=1,NFLEVG
    DO JL2=1,NFLEVG
      SIMI(JL1,JL2) = ZMO(JL1,JL2)
    ENDDO
  ENDDO

!*       6.7   PRINT OUT INFORMATION ON VERTICAL MODES

  WRITE(KULOUT,481) SITR,SIPR,(J,VAH(J-1),VBH(J-1),SIVP(J),J=1,NFLEVG)
  481 FORMAT('1VERTICAL MODES FOR SITR=',F6.1,' K;   SIPR=',F8.0,&
   & ' PA'///,' VERTICAL RESOLUTION         A(K)            B(K)',&
   & 26X,'EIGENVALUES '/&
   & (20X,I4,G13.5,4X,G13.5,18X,G13.5))  
  WRITE(KULOUT,482) ZTES
  482 FORMAT(///'0LARGEST IMAGINARY PART OF EIGENVALUES:',G13.5)
  IF (ZTES /= 0.0_JPRB) THEN
    WRITE(UNIT=KULOUT,FMT='('' IMAGINARY PARTS OF EIGENVALUES'')')
    WRITE(KULOUT,FMT='(14(1X,E8.2))')(ZFI(NFLEVG+1-J),J=1,NFLEVG)
  ENDIF

!*       6.8   SOLVE INVERSE HELMOTZ EQUATION IF LSIDG=.T.

  IF (LSIDG) THEN
    SITIME=-1.0_JPRB
    CALL SUHEG
  ENDIF

ELSE

  SIVP(1)=REFGEO

  IF (LSIDG) THEN
    SITIME=-1.0_JPRB
    CALL SUHEG
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       7.    INITIALIZE HORIZONTAL DIFFUSION.
!              --------------------------------

!*       7.1.  resolution correction for SLHD

IF (LSLHD) THEN

! Preliminary remark: these coefficient have been tuned for ALADIN
! but not yet for ARPEGE spherical geometry; specification of correct
! values for ARPEGE spherical geometry must be done in the future.

! rescaling of SLHDA with respect to the generalised (horizontal)
!  smallest wavenumber times sqrt(2.)

  ZLXY=52349.828_JPRB  ! relevant parameter for ALADIN/LACE 2002
  SLHDA= SLHDA * ( ZLXY / SLHDP )**(ZSLHDP1+SLHDB*ZSLHDP2)

! similar generalization for GAMMAX

  ZTSTEP=514.286_JPRB  ! relevant parameter for ALADIN/LACE 2003
  GAMMAX=MIN(  MAX(1.0_JPRB,GAMMAX), &
   & GAMMAX*TSTEP*ZLXY/(SLHDP*ZTSTEP) )  

ENDIF

!*      7.2.  spectral HD

IF (NOPGMR == 2) THEN

  CALL SUXDHV(REXPDHU,FRANDH,KULOUT,ZNEXPDHV)

  ZSTRETE=-999._JPRB
  ZSTRETEN=0.9_JPRB*RSTRET
  ZSTRETEX=RSTRET
  CALL SUGMRA(RSTRET,ZSTRETEN,ZSTRETEX,ZNEXPDHV,NDGLG,RMU(1),RW(1),&
   & 100,KULOUT,ZDGMRPC,ZSTRETE)  

  CALL SUGMRD(LNEWHDU,RSTRET,ZSTRETE,ZDGMRPC,ZNEXPDHV,NDGLG,RMU(1),&
   & KULOUT,ZGMRA0,ZGMRA1,ZGMRA2)  

  WRITE (KULOUT,'(A,A)') ' SUDYN: CALL TO SUGMRE TO ',&
   & 'INITIALIZE COEFFICIENTS FOR SPECTRAL MULT. BY GM**R.'  
  WRITE (KULOUT,'(A)')&
   & '  USED BY UNIFIED HORIZONTAL DIFFUSION SCHEME IF NOPGMR=2.'  

  CALL SUGMRE(KULOUT,NSMAX,ZGMRA0,ZGMRA1,ZGMRA2,NSE0,&
   & GMR(1,1),GMR(1,2),GMR(1,3))  

ENDIF

CALL SUHDF

IF (NOPGMR == 2) THEN
  HDUTIME=-1.0_JPRB
  CALL SUHDU
ENDIF

IF (NOPGMR == 4) THEN
  HDUTIME=-1.0_JPRB
  CALL SUFGPHD
ENDIF

!     ------------------------------------------------------------------

!*       8.    CALCULATE INVERSE OF THE B MATRIX.
!              ----------------------------------

IF(.FALSE.) THEN
  DO JL1=1,NFLEVG
    DO JL2=1,NFLEVG
      SIBI(JL1,JL2) = SIB(JL1,JL2)
    ENDDO
  ENDDO

  ZEPS=100.0_JPRB*TINY(1.0_JPRB)
  CALL MINV(SIBI,NFLEVG,NFLEVG,ZWORK,ZDET,ZEPS,0,1)
ENDIF

!     ------------------------------------------------------------------

!*       9.    DISABLE SPONGE IN GLOBAL MODEL
!              ------------------------------

IF ( .NOT.LELAM ) THEN
  NSPONGE = 0
ENDIF

!     ------------------------------------------------------------------

!*       10.   SET GFL ATTRIBUTES
!              ------------------

LLT9 = (.NOT. LTWOTL) .OR. LFULLIMP .OR. LPC_FULL

! * Specific humidity:
!   Remarks: vertical Hermite cubic interpolations are not yet coded for q;
!            vertical spline cubic interpolations are not yet coded for q.
IF(LSLHD) THEN
  CLSLINT='LAITSLD   '
ELSEIF(LQMQ) THEN
  CLSLINT='LAITQM    '
ELSEIF(LQMHQ) THEN
  CLSLINT='LAITQMH   '
ELSE
  CLSLINT='LAITRI    '
ENDIF
IF(YQ%LACTIVE) THEN
  CALL SET_GFL_ATTR(YQ,LDADV=.TRUE.,LDT9=LLT9,LDSLP=LSLPHY,&
   & LDCOUPLING=YQ_NL%LCOUPLING,CDSLINT=CLSLINT)  
ENDIF

! * Liquid water, ice, cloud fraction:
!   Remarks: vertical Hermite cubic interpol. are not yet coded for ql,qi,qa;
!            vertical spline cubic interpol. are not yet coded for ql,qi,qa.
IF(LSLHD) THEN
  CLSLINT='LAITSLD   '
ELSEIF(LQMV) THEN
  CLSLINT='LAITQM    '
ELSEIF(LQMHV) THEN
  CLSLINT='LAITQMH   '
ELSE
  CLSLINT='LAITRI    '
ENDIF
IF(YL%LACTIVE) THEN
  CALL SET_GFL_ATTR(YL,LDADV=LADVAMV,LDT9=LLT9,LDSLP=LSLPHY,&
   & LDCOUPLING=YL_NL%LCOUPLING,CDSLINT=CLSLINT)  
ENDIF
IF(YI%LACTIVE) THEN
  CALL SET_GFL_ATTR(YI,LDADV=LADVAMV,LDT9=LLT9,LDSLP=LSLPHY,&
   & LDCOUPLING=YI_NL%LCOUPLING,CDSLINT=CLSLINT)  
ENDIF
IF(YA%LACTIVE) THEN
  CALL SET_GFL_ATTR(YA,LDADV=LADVAMV,LDT9=LLT9,LDSLP=LSLPHY,&
   & LDCOUPLING=YA_NL%LCOUPLING,CDSLINT=CLSLINT)  
ENDIF

! * Ozone:
IF(YO3%LACTIVE) THEN
  IF(LSLHD) THEN
    CLSLINT='LAITSLD   '
  ELSEIF(LVSPLIP) THEN
    CLSLINT='LAITVSPCQM'
  ELSEIF(LHVO3) THEN
    IF(.NOT. LQMHV .AND. .NOT. LQMV) THEN
      CLSLINT='LAIHVT    '
    ELSEIF(LQMV) THEN
      CLSLINT='LAIHVTQM  '
    ELSE
      CLSLINT='LAIHVTQMH '
    ENDIF
  ELSE
    IF(.NOT. LQMHV .AND. .NOT. LQMV) THEN
      CLSLINT='LAITRI    '
    ELSEIF(LQMV) THEN
      CLSLINT='LAITQM    '
    ELSE
      CLSLINT='LAITQMH   '
    ENDIF
  ENDIF
  LLADVO3=LSLAG
  CALL SET_GFL_ATTR(YO3,LDADV=LLADVO3,LDT9=LLT9,LDSLP=LSLPHY,&
   & LDCOUPLING=YO3_NL%LCOUPLING,CDSLINT=CLSLINT)  
ENDIF

! * Other GFL variables:
!   Remarks: vertical Hermite cubic interpol. are not yet coded;
!            vertical spline cubic interpol. are not yet coded.
IF(LSLHD) THEN
  CLSLINT='LAITSLD   '
ELSEIF(LQMV) THEN
  CLSLINT='LAITQM    '
ELSEIF(LQMHV) THEN
  CLSLINT='LAITQMH   '
ELSE
  CLSLINT='LAITRI    '
ENDIF
DO JGFL=1,NGFL_EXT
  CALL SET_GFL_ATTR(YEXT(JGFL),LDADV=.TRUE.,LDT9=LLT9,LDSLP=LSLPHY,&
   & LDCOUPLING=YEXT_NL(JGFL)%LCOUPLING,CDSLINT=CLSLINT)  
ENDDO

! * Print GFL attributes:
CALL PRINT_GFL

!     ------------------------------------------------------------------

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
IF (LHOOK) CALL DR_HOOK('SUDYN',1,ZHOOK_HANDLE)
END SUBROUTINE SUDYN
