!OCL  SCALAR
SUBROUTINE SUDYN(KULOUT)


#include "tsmbkind.h"

USE YOMARG   , ONLY : UTSTEP
USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NFLEVG   ,NFPASS   ,&
            &NSMAX    ,LGPO3    ,LGPL     ,LGPI     ,LGPA
USE YOMGC    , ONLY : GM
USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB    ,&
            &NSTTYP   ,RSTRET   ,NGPTOT   ,NBDYSZ
USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMCT0   , ONLY : NCONF    ,NOPGMR   ,LFROG    ,LSLAG    ,&
            &LAPRXPK  ,LTWOTL   ,LVENIN   ,LNHDYN   ,LSIMOB   ,&
            &LELAM    ,LRPLANE  ,LSIDG    ,LCUD     ,LMESSP   ,&
            &LSITRIC  ,NSTOP    ,LFPART2  ,LRUBC    ,NPRINTLEV,&
            &LALLOPR  ,LRADVTORO,LRDAORG
USE YOMCT0B  , ONLY : LECMWF
USE YOMDYN   , ONLY : GMR      ,SCGMAP   ,SIALPH   ,SILNPR   ,&
            &SIDELP   ,SIRDEL   ,SITLAH   ,SITLAF   ,SIDPHI   ,&
            &SIB      ,SIMO     ,SIMI     ,SIVP     ,SIRUB    ,&
            &SITRUB   ,SIPRUB   ,&
            &S2ETA    ,NSREFDHU ,NLOSP    ,NVLAG    ,NWLAG    ,&
            &NTLAG    ,NQLAG    ,NSPDLAG  ,NSVDLAG  ,NVINTSL  ,&
            &NITMP    ,NSITER   ,NSREFDH  ,NORMV    ,NSLTOR   ,&
            &NDLNPR   ,TSTEP    ,TDT      ,REPS1    ,&
            &REPS2    ,RKROMA   ,REPSP1   ,REXPDH   ,HDIRVOR  ,&
            &HDIRDIV  ,HDIRT    ,HDIRQ    ,HDIRPD   ,HDIRVD   ,&
            &HDIRSV   ,HDIRSP   ,HDUTIME  ,RSTRETE  ,REXPDHU  ,&
            &SLEVDHU  ,SLEVDHU2 ,HDURVOR  ,HDURDIV  ,HDURT    ,&
            &HDURQ    ,HDURPD   ,HDURVD   ,HDURSV   ,HDURSP   ,&
            &BETADT   ,BETAZQ   ,REFGEO   ,SIPR     ,SITR     ,&
            &SIQR     ,SITIME   ,SIRPRG   ,SIRPRN   ,FRANDH   ,&
            &SLEVDH   ,SLEVDH2  ,VMXPLA   ,VNORM    ,VMAX1    ,&
            &RPRESCR  ,&
            &VMAX2    ,VESL     ,RHYDR0   ,FLCCRI   ,&
            &RFREIN   ,REPSM1   ,REPSM2   ,RCMSLP0  ,XIDT     ,&
            &VETAON   ,VETAOX   ,HDFRVOR  ,HDFRDIV  ,HDFRT    ,&
            &HDFRQ    ,HDFRPD   ,HDFRVD   ,HDFRSV   ,HDFRSP   ,&
            &LVADL    ,LVADRES  ,LFREIN   ,LADVAMV  ,LADVF    ,&
            &LCORAN   ,LIMPF    ,LQMW     ,LQMHW    ,LQMT     ,&
            &LQMHT    ,LQMP     ,LQMHP    ,LQMQ     ,LQMHQ    ,&
            &LQMV     ,LQMHV    ,LQMPD    ,LQMHPD   ,LQMVD    ,&
            &LQMHVD   ,LEVGO    ,L2TLFF   ,NRUBC    ,&
            &LHVSV    ,LSETTLS  ,LELTRA   ,LCUTRA   ,RTEMRB   ,&
            &VMAXTORO ,VCFLTORO ,RWTORO
USE YOMCST   , ONLY : RG       ,R        ,RD       ,RA
USE YOMJG    , ONLY : LSTABAL  ,LJBENER  ,SIBI
USE YOMNMIA  , ONLY : LCONMO
USE YOMMCC   , ONLY : LMCC01
USE YOMLEG   , ONLY : RW       ,RMU
USE YOMPPC   , ONLY : LMOVPH
USE YOMWM    , ONLY : FTHSOR
USE YOMLAP   , ONLY : NSE0
USE YOEPHY   , ONLY : LAGPHY
USE YOMMASS  , ONLY : GMASSI   ,GMASS0   ,GMASS9   ,LMASCOR  ,LMASPRT
USE YOMINI   , ONLY : NEINI
USE YOMDFI   , ONLY : RTDFI, NSTDFI
USE YOMVAR   , ONLY : LJCDFI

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
!        L. Gerard   : 98-12-07 : RPRESCR (Lvl from which horiz diff >)
!        K. YESSAD (98-12-18): LELTRA also for:
!            - 3D model (LSETTLS = T or F for RHS equations).
!            - 2D model with LSETTLS = T for RHS equations.
!        C. Temperton : 99-01-05 : NVLAG=2 for SWE model
!        K. YESSAD (98-12-04): new option 'lradvtoro'.
!        Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!        R. El Khatib : 99-05-21 default value of BETADT = 1. always. 
!        R. El Khatib : 99-03-30 : NRUBC
!         + additional correction of K. YESSAD: BETADT has to be reset to 1
!           for SL2TL even if a value different from 1 is specified
!           in the namelist.
!        P. Gauthier  : 99-07-xx additional controls for Jc-dfi

!     ------------------------------------------------------------------

#endif

IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: ISAMAX

!     DUMMY INTEGER SCALARS
INTEGER_M :: KULOUT

!     LOCAL INTEGER PARAMETERS
INTEGER_M :: JPLL
PARAMETER(JPLL=1)

REAL_B :: ZPRES(JPLL ,0:NFLEVG),ZPRESF(JPLL ,NFLEVG)
REAL_B :: ZRPRE(JPLL ,  NFLEVG),ZRPP  (JPLL ,NFLEVG)
REAL_B :: ZDELP(JPLL ,NFLEVG),ZRDELP(JPLL ,NFLEVG),ZLNPR(JPLL ,NFLEVG)
REAL_B :: ZALPH(JPLL ,NFLEVG),ZRTGR(JPLL ,NFLEVG)
REAL_B :: ZWORK(2*NFLEVG)
REAL_B :: ZWO(NFLEVG+1),ZA(NFLEVG,NFLEVG),ZFR(NFLEVG)
REAL_B :: ZFI(NFLEVG),ZMO(NFLEVG,NFLEVG)
INTEGER_M :: IWO(NFLEVG+1)
REAL_B :: ZL(0:NFLEVG,0:NFLEVG)
REAL_B :: ZTL(0:NFLEVG,0:NFLEVG)
REAL_B :: ZD(0:NFLEVG,NFLEVG)
REAL_B :: ZDD(0:NFLEVG,NFLEVG)
REAL_B :: ZAI(0:NFLEVG),ZAR(0:NFLEVG)
REAL_B :: ZS(NFLEVG-2,NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: I0, IER, ISIGN, IU, J, J1, J2, JJ, JL1, JL2, JLEV, JLON, JX, JY

!     LOCAL LOGICAL:
LOGICAL :: LL2D
LOGICAL :: LL2TLFFX
LOGICAL :: LL2TLNOANT
LOGICAL :: LL3TLSLI
LOGICAL :: LLN2HYD
LOGICAL :: LLP
LOGICAL :: LLRADVTOROX

!     LOCAL REAL SCALARS
REAL_B :: ZC, ZDET, ZDGMRPC, ZEPS, ZGMRA0, ZGMRA1,&
          &ZGMRA2, ZLSSL, ZNEXPDHV, ZSTEP, ZSTRETEN, ZSTRETEX, &
          &ZSUM, ZTES, ZZS

#include "namdyn.h"

!     ------------------------------------------------------------------

!*       1.    Set default values.
!              -------------------

ZDET=_ZERO_
IER=0
IF (NCONF/100 == 2.OR. NCONF/10 == 12.OR.&
    &NCONF/10  == 32.OR. NCONF/10 == 42.OR.&
    &NCONF/10  == 52.OR. NCONF/10 == 62.OR.&
    &NCONF/10  == 82 )THEN
  LL2D = .TRUE.
ELSE
  LL2D = .FALSE.
ENDIF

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

!        1.2  Temporal filter.

IF(LECMWF) THEN
  REPS1=.1_JPRB
  REPS2=.1_JPRB
  REPSP1=.1_JPRB
  REPSM1=.1_JPRB
  REPSM2=.1_JPRB
ELSE
  IF (LSLAG.AND.LTWOTL) THEN
    REPS1=_ZERO_
    REPS2=_ZERO_
    REPSP1=_ZERO_
    REPSM1=_ZERO_
    REPSM2=_ZERO_
  ELSE
    REPS1=.05_JPRB
    REPS2=.05_JPRB
    REPSP1=.05_JPRB
    REPSM1=.05_JPRB
    REPSM2=.05_JPRB
  ENDIF
ENDIF
RKROMA=_ONE_

!        1.3  Horizontal diffusion.

IF(LECMWF) THEN
  REXPDH=4._JPRB
  FRANDH=_ZERO_
  REXPDHU=4._JPRB
  HDURVOR=_ZERO_
  HDURDIV=_ZERO_
  HDURT  =_ZERO_
  HDURQ  =_ZERO_
  HDURPD =_ZERO_
  HDURVD =_ZERO_
  HDURSV =_ZERO_
  HDURSP =_ZERO_
  HDFRVOR=_ZERO_
  HDFRDIV=_ZERO_
  HDFRT  =_ZERO_
  HDFRQ  =_ZERO_
  HDFRSP =_ZERO_
  HDFRSV =_ZERO_
  IF(NSMAX == 213) THEN
    HDIRVOR=2700._JPRB
    HDIRDIV=2700._JPRB
    HDIRT  =2700._JPRB
    HDIRQ  =2700._JPRB
    HDIRPD =2700._JPRB
    HDIRVD =2700._JPRB
    HDIRSV =2700._JPRB
    HDIRSP =_ZERO_
  ELSEIF(NSMAX == 319) THEN
    HDIRVOR=2100._JPRB
    HDIRDIV=2100._JPRB
    HDIRT  =2100._JPRB
    HDIRQ  =2100._JPRB
    HDIRPD =2100._JPRB
    HDIRVD =2100._JPRB
    HDIRSV =2100._JPRB
    HDIRSP =_ZERO_
  ELSEIF(NSMAX == 159) THEN
    HDIRVOR=5400._JPRB
    HDIRDIV=5400._JPRB
    HDIRT  =5400._JPRB
    HDIRQ  =5400._JPRB
    HDIRPD =5400._JPRB
    HDIRVD =5400._JPRB
    HDIRSV =5400._JPRB
    HDIRSP =_ZERO_
  ELSEIF(NSMAX == 106) THEN
    HDIRVOR=12570._JPRB
    HDIRDIV=5028._JPRB
    HDIRSV =12570._JPRB
    HDIRT  =12570._JPRB
    HDIRQ  =12570._JPRB
    HDIRPD =12570._JPRB
    HDIRVD =5028._JPRB
    HDIRSP =_ZERO_
  ELSEIF(NSMAX == 63) THEN
    HDIRVOR=43200._JPRB
    HDIRDIV=17280._JPRB
    HDIRT  =43200._JPRB
    HDIRQ  =43200._JPRB
    HDIRPD =43200._JPRB
    HDIRVD =17280._JPRB
    HDIRSV =43200._JPRB
    HDIRSP =_ZERO_
  ELSE
    HDIRVOR=216000._JPRB
    HDIRDIV=86400._JPRB
    HDIRT  =216000._JPRB
    HDIRQ  =216000._JPRB
    HDIRPD =216000._JPRB
    HDIRVD =86400._JPRB
    HDIRSV =216000._JPRB
    HDIRSP =_ZERO_
  ENDIF
ELSE
  FRANDH=_ZERO_
  CALL SUHDOC(NSMAX,RSTRET,REXPDH,REXPDHU &
   &,HDIRDIV,HDIRVOR,HDIRT,HDIRQ,HDIRSV &
   &,HDIRSP,HDIRPD,HDIRVD &
   &,HDURDIV,HDURVOR,HDURT,HDURQ,HDURSV &
   &,HDURSP,HDURPD,HDURVD)
  HDFRDIV = 0.8_JPRB*HDURDIV
  HDFRVOR = 0.8_JPRB*HDURVOR
  HDFRT = 0.8_JPRB*HDURT
  HDFRQ = 0.8_JPRB*HDURQ
  HDFRSP = 0.8_JPRB*HDURSP
  HDFRSV = 0.8_JPRB*HDURSV
ENDIF

RPRESCR=_ZERO_
SLEVDH=_ONE_
SLEVDH2=0.01_JPRB
NSREFDH=NSMAX
SLEVDHU=_ONE_
SLEVDHU2=0.01_JPRB
NSREFDHU=NSMAX

!        1.4  control of mass correction.

LMASCOR=.FALSE.
LMASPRT=.FALSE.
GMASSI=_ZERO_
GMASS0=_ZERO_
GMASS9=_ZERO_

!        1.5  Enhanced horizontal diffusion.

IF (LECMWF) THEN
  IF(LSLAG) THEN
    LFREIN=.FALSE.
  ELSE
    IF(NCONF == 1) THEN
      LFREIN=.TRUE.
    ELSE
      LFREIN=.FALSE.
    ENDIF
  ENDIF
  FLCCRI=1.008596614562_JPRB
  RFREIN=2.5_JPRB
ELSE
  IF (LSLAG) THEN
    LFREIN=.FALSE.
  ELSE
    LFREIN=.TRUE.
  ENDIF
  FLCCRI=0.9_JPRB
  RFREIN=2.2_JPRB
ENDIF

!        1.6  Other quantities.

VMXPLA=1.E+12_JPRB
BETAZQ=_ZERO_

REFGEO=100000._JPRB
RCMSLP0=_ONE_

BETADT=_ONE_

IF (LECMWF) THEN
  LLN2HYD=.TRUE.
  NLOSP=0
  IF (LL2D) THEN
    XIDT=_ZERO_
    LELTRA=LTWOTL
    LCUTRA=.FALSE.
    LADVF=.FALSE.
    L2TLFF=.FALSE.
    LIMPF=.TRUE.
    LSETTLS=.FALSE.
    NITMP=2
  ELSE
    XIDT=0.05_JPRB
    LELTRA=.FALSE.
    LCUTRA=.FALSE.
    L2TLFF=.TRUE.
    LSETTLS=LTWOTL
    IF(NCONF == 1.AND.LSLAG.AND.LTWOTL) THEN
      LIMPF=.TRUE.
      LADVF=.FALSE.
    ELSE
      LIMPF=.FALSE.
      LADVF=.TRUE.
    ENDIF
    IF (LSETTLS) THEN
      NITMP=3
    ELSE
      NITMP=2
    ENDIF
  ENDIF
  VESL=_ZERO_
  LVADL =.TRUE.
  LVADRES =.FALSE.
  LCORAN=.TRUE.
  IF (LSLAG) THEN
    LEVGO=.TRUE.
  ELSE
    LEVGO=.FALSE.
  ENDIF
ELSE
  LIMPF=.FALSE.
  XIDT=_ZERO_
  LLN2HYD=.FALSE.
  LVADL =.TRUE.
  LVADRES =.TRUE.
  LIMPF=.FALSE.
  IF (LTWOTL) THEN
    LADVF=.TRUE.
    LCORAN=.TRUE.
  ELSE
    LADVF=.FALSE.
    LCORAN=.FALSE.
  ENDIF
  L2TLFF=.FALSE.
  LSETTLS=.FALSE.
  LELTRA=.FALSE.
  LCUTRA=.FALSE.
  NITMP=2
  IF (LSLAG) THEN
    NLOSP=0
    VESL=0.1_JPRB
    LEVGO=.TRUE.
  ELSE
    NLOSP=1
    VESL=_ZERO_
    LEVGO=.FALSE.
  ENDIF
ENDIF

IF (LECMWF) THEN
  NVLAG=3
  NTLAG=3
  NWLAG=3
  NSPDLAG=3
  NSVDLAG=3
  IF (LL2D) THEN
    LQMHW = .FALSE.
  ELSE
    LQMHW = .TRUE.
  ENDIF
  LQMHT = .TRUE.
  LQMQ  = .TRUE.
  LQMP  = .TRUE.
  IF (LSLAG.AND.(LGPL.OR.LGPI.OR.LGPA)) THEN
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
NVINTSL=1
NSLTOR=2
NQLAG=1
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

SIQR=1.E-5_JPRB
IF (LECMWF) THEN
!       defaults consistent with XIDT > 0.
  IF (LSLAG.AND.LTWOTL) THEN
! for models with top in the mesosphere (above 1hPa)
    IF (_HALF_*VAH(1) < 100.0_JPRB) THEN
      SITR=350._JPRB
      SIPR=100000._JPRB
      XIDT=_ZERO_
    ELSE
      SITR=300._JPRB
      SIPR=100000._JPRB
    ENDIF
  ELSE
    SITR=300._JPRB
    SIPR=80000._JPRB
  ENDIF
ELSE
!       defaults consistent with XIDT = 0.
  IF (LSLAG.AND.LTWOTL) THEN
    SITR=350._JPRB
    SIPR=100000._JPRB
  ELSE
    SITR=300._JPRB
    SIPR=80000._JPRB
  ENDIF
ENDIF
ZTES=_ZERO_
NSITER=0

NORMV = 1
IF (LECMWF) THEN
  VNORM = 0.04_JPRB
ELSE
  VNORM = _ONE_
ENDIF

IF (NSTTYP == 1) THEN
  IF (LMESSP) THEN
    VMAX1=110._JPRB
    VMAX2=150._JPRB
  ELSE
    VMAX1=90._JPRB
    VMAX2=110._JPRB
  ENDIF
ELSE
  VMAX1=110._JPRB
  VMAX2=150._JPRB
ENDIF

IF (LECMWF.AND._HALF_*VAH(1) < 100.0_JPRB) THEN
! for models with top in the mesosphere (above 1hPa)
  VMAX1=110._JPRB
  VMAX2=280._JPRB
ENDIF

!     For SLI scheme, VETAON=VETAOX=0 highly desirable for ozon.
IF (NFPASS == 0) THEN
!       * Provisional maintain of the old solution.
  VETAON=1
  VETAOX=1
ELSE
  IF (LVENIN) THEN
!         * VETAON and VETAOX are "inactive" in this case.
    VETAON=1
    VETAOX=1
  ELSE
!         * Highly desirable value especially for ozon.
    VETAON=0
    VETAOX=0
  ENDIF
ENDIF

IF (LELAM) THEN
  LJBENER=.FALSE.
ENDIF

RHYDR0=_ONE_
NDLNPR=0
NRUBC=0
IF (LRUBC) THEN
  RTEMRB=280._JPRB
  SITRUB=_ZERO_
  SIPRUB=_ZERO_
  NDLNPR=1
  NRUBC=1
ENDIF
IF (NOPGMR == 2) THEN
  RSTRETE=-999._JPRB
ENDIF

VCFLTORO=_HALF_
RWTORO=_ONE_

!*       1.7 Physical fields for animation.

IF (LMOVPH) THEN
  ALLOCATE(FTHSOR(NGPTOT))
  WRITE(NULOUT,9990) 'FTHSOR   ',SIZE(FTHSOR   ),SHAPE(FTHSOR   )
  FTHSOR=_ZERO_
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
    WRITE(NULOUT,*) 'TSTEP   OVERWRITTEN BY COMAND LINE'
  ENDIF
ENDIF

!*       2.3   Reset variables and test

IF(LLN2HYD) THEN
  RHYDR0=LOG(_TWO_)
ENDIF
TDT=TSTEP

IF (.NOT.LFROG) THEN
  REPS1=_ONE_
  REPS2=_ONE_
  RKROMA=_ZERO_
ENDIF

IF (NCONF/100 == 1 .AND. LJCDFI) THEN
  IF (TSTEP /= RTDFI .OR. NSTOP /= 2*NSTDFI) THEN
    WRITE(KULOUT,*) ' INCONSISTENCY BETWEEN FILTER AND ASSIMILATION SPANS'
    WRITE(KULOUT,*) RTDFI,2*NSTDFI,' VERSUS ',TSTEP,NSTOP
    CALL ABOR1('SUDYN: PB WITH NAMDFI AND NAMDYN FOR JC-DFI')
  ENDIF
ENDIF

IF (LL2D) THEN

!       * N[X]LAG out of bounds?
  IF ((NVLAG /= 1).AND.(NVLAG /= 2).AND.(NVLAG /= 3).AND.(NVLAG /= -2)) THEN
    WRITE(KULOUT,*) '2D MODEL. NVLAG MUST BE -2 OR 1 OR 2 OR 3.'
  ENDIF
  IF ((NVLAG == -2).AND.LTWOTL) THEN
    WRITE(KULOUT,*) '2D MODEL. 2TLSL NOT CODED FOR NVLAG=-2.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF (NWLAG /= 2.AND.NWLAG /= 3) THEN
    WRITE(KULOUT,*) '2D MODEL. NWLAG MUST BE 2 OR 3.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
!       * Use LSETTLS=T when not coded?
  IF (LSETTLS.AND..NOT.(NWLAG == 3.AND.NVLAG == 3.AND.LTWOTL)) THEN
    WRITE(NULOUT,*) 'LSETTLS ONLY WORKS WITH NWLAG=NVLAG=3'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
!       *  Proper use of LADVF/LIMPF?
  IF (LADVF.AND.LIMPF) THEN
    WRITE(NULOUT,*) 'LADVF and LIMPF CANNOT BOTH BE TRUE.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF (LTWOTL.AND..NOT.(LADVF.OR.LIMPF)) THEN
    WRITE(NULOUT,*) 'FOR 2TL, LADVF OR LIMPF MUST BE TRUE.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF (LIMPF.AND.(NSTTYP /= 1.OR.RSTRET /= _ONE_)) THEN
    WRITE(NULOUT,*) 'LIMPF CANNOT BE USED WITH TILTING OR',' STRETCHING.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
!       * Use unavailable CUD-5 interpolations?
  IF (LCUD) THEN
    WRITE(NULOUT,*) 'CUD-5 INTERP NOT AVAILABLE FOR 2D MODEL.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
!       * Use LEVGO=T when not available?
  IF (LEVGO.AND.(.NOT.LSLAG)) THEN
    WRITE(NULOUT,*) 'LEVGO=T CAN BE USED ONLY FOR SL SCHEME.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF (LEVGO.AND.LSLAG.AND.(NVLAG < 0)) THEN
    WRITE(NULOUT,*) 'LEVGO=T CANNOT BE USED FOR LAGRANGIAN',&
     &' FORMULATION OF CONTINUITY EQUATION.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF

ELSE

!       * N[X]LAG out of bounds?
  IF (NVLAG < 1.OR.NVLAG > 3) THEN
    WRITE(NULOUT,*) '3D MODEL. NVLAG MUST BE BETWEEN 1 AND 3.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF (NWLAG < 1.OR.NWLAG > 3) THEN
    WRITE(NULOUT,*) '3D MODEL. NWLAG MUST BE BETWEEN 1 AND 3.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF (NWLAG == 1.AND.LRPLANE) THEN
    WRITE(NULOUT,*) 'NWLAG=1 OPTION IS NOT CODED FOR PLANE'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF (NTLAG < 1.OR.NTLAG > 3) THEN
    WRITE(NULOUT,*) '3D MODEL. NTLAG MUST BE BETWEEN 1 AND 3.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF (NQLAG < 1.OR.NQLAG > 2) THEN
    WRITE(NULOUT,*) '3D MODEL. NQLAG MUST BE BETWEEN 1 AND 2.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF (LNHDYN.AND.(NSPDLAG < 1.OR.NSPDLAG > 3)) THEN
    WRITE(NULOUT,*) '3D MODEL. NSPDLAG MUST BE BETWEEN 1 AND 3.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF (LNHDYN.AND.(NSVDLAG < 1.OR.NSVDLAG > 3)) THEN
    WRITE(NULOUT,*) '3D MODEL. NSVDLAG MUST BE BETWEEN 1 AND 3.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
!       * Use LSETTLS=T when not coded?
  IF (LSETTLS.AND..NOT.(NWLAG == 3.AND.NTLAG == 3.AND.NVLAG == 3 &
   &.AND.LTWOTL)) THEN
    WRITE(NULOUT,*) 'LSETTLS ONLY WORKS WITH NWLAG=NTLAG=NVLAG=3'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF (LNHDYN.AND.LSETTLS.AND..NOT.(NSPDLAG == 3.AND.NSVDLAG == 3 &
   &.AND.LTWOTL)) THEN
    WRITE(NULOUT,*) 'LSETTLS ONLY WORKS WITH NSPDLAG=NSVDLAG=3'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
!       * Use LVENIN=T when not coded?
  IF (LVENIN.AND.LTWOTL) THEN
    WRITE(NULOUT,*) 'LVENIN ONLY WORKS FOR 3TLSL SCHEME'
    WRITE(NULOUT,*) 'FOR 2TL, LVENIN MUST BE FALSE.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF (LVENIN.AND.LNHDYN) THEN
    WRITE(NULOUT,*) 'LVENIN ONLY WORKS FOR HYDROSTATIC MODEL'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
!       * Use LRDAORG=T when not coded?
  IF (LRDAORG.AND..NOT.LSETTLS) THEN
    WRITE(NULOUT,*) 'LRDAORG ONLY WORKS FOR LSETTLS'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF (LRDAORG.AND..NOT.LEVGO) THEN
    WRITE(NULOUT,*) 'LRDAORG ONLY WORKS FOR LEVGO'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
!       *  Proper use of LADVF/LIMPF?
  IF (LADVF.AND.LIMPF) THEN
    WRITE(NULOUT,*) 'LADVF and LIMPF CANNOT BOTH BE TRUE.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF (LTWOTL.AND..NOT.(LADVF.OR.LIMPF)) THEN
    WRITE(NULOUT,*) 'FOR 2TL, LADVF OR LIMPF MUST BE TRUE.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF (LIMPF.AND.(NSTTYP /= 1.OR.RSTRET /= _ONE_)) THEN
    WRITE(NULOUT,*) 'LIMPF CANNOT BE USED WITH TILTING OR',' STRETCHING.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
!       * Use unavailable CUD-5 interpolations?
  IF (LCUD.AND.LMESSP) THEN
    WRITE(NULOUT,*) 'CUD-5 INTERP NOT AVAILABLE FOR DM CODE.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
!       * Use LHVSV when not coded?
  IF (LHVSV.AND.LRPLANE) THEN
    WRITE(NULOUT,*) 'LHVSV=T NOT CODED FOR PLANE GEOMETRY.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF (LHVSV.AND.LCUD) THEN
    WRITE(NULOUT,*) 'LHVSV=T NOT CODED FOR CUD5 INTERPOLATIONS.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
!       * Proper use of LSITRIC?
  IF (LSITRIC.AND.(LIMPF.OR.LSIDG)) THEN
    WRITE(NULOUT,*) 'LSITRIC MUST BE FALSE.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
!       * Use Eulerian scheme with options only available in SL?
  IF(LADVAMV.AND..NOT.LSLAG) THEN
    WRITE(NULOUT,*) ' LADVAMV=TRUE NOT ALLOWED IN EULERIAN.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF(LGPO3.AND..NOT.LSLAG) THEN
    WRITE(NULOUT,*) ' LGPO3=TRUE NOT ALLOWED IN EULERIAN.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
!       * Use CUD-5 interpolations for variables not available with this option?
  IF(LCUD.AND.LGPO3) THEN
    WRITE(NULOUT,*) ' CUD-5 INTERPOLATIONS NOT YET CODED',&
     &' FOR PROGNOSTIC GRID-POINT OZONE (LGPO3=TRUE).'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
  IF(LCUD.AND.LNHDYN) THEN
    WRITE(NULOUT,*) ' CUD-5 INTERPOLATIONS NOT YET CODED',&
     &' FOR NON HYDROSTATIC VARIABLES.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
!       * Use unavailable LCUTRA option?
  IF (LCUTRA) THEN
    WRITE(NULOUT,*) ' LCUTRA=T NOT AVAILABLE FOR 3D MODEL '
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF
!       * Use LEVGO=T when not available?
  IF (LEVGO.AND.(.NOT.LSLAG)) THEN
    WRITE(NULOUT,*) 'LEVGO=T CAN BE USED ONLY FOR SL SCHEME.'
    CALL ABOR1('SUDYN: ABOR1 CALLED')
  ENDIF

ENDIF

!     Check settings of BETADT and XIDT.
!     Reset VESL to zero when XIDT is non zero.
!     Reset BETADT to 1 for SL2TL if a value different from 1 has been
!      specified in the namelist.
IF (LL2D) THEN
  XIDT=_ZERO_
ELSE
  IF (LSLAG.AND.LTWOTL) THEN
    BETADT=_ONE_
    IF (XIDT > _ZERO_) THEN
      WRITE(NULOUT,*) ' SUDYN: NON-ZERO XIDT IS REQUESTED,',&
       &' SO VESL IS RESET TO ZERO.'
      VESL=_ZERO_
    ENDIF
    IF (XIDT < _ZERO_) THEN
      WRITE(NULOUT,*) ' SUDYN: XIDT<0. NOT ALLOWED,',&
       &' SO XIDT IS RESET TO ZERO.'
      XIDT=_ZERO_
    ENDIF
  ELSE
    XIDT=_ZERO_
  ENDIF
ENDIF

!     Check L2TLFF and reset if necessary:
!     Refined computation of 2*Omega*Vec*r can be activated only if:
!      - 3TL SLI scheme, LADVF=.T., LCORAN=.T. or
!        2TL SL scheme, LADVF=.T., LCORAN=.T.,
!      - NWLAG=3.

LL2TLFFX=L2TLFF.AND.LADVF.AND.LCORAN
LL3TLSLI=LSLAG.AND.(.NOT.LTWOTL).AND.(.NOT.LVENIN)
LL2TLNOANT=LSLAG.AND.LTWOTL
IF ((LL3TLSLI.OR.LL2TLNOANT).AND.(NWLAG == 3).AND.LL2TLFFX) THEN
  L2TLFF=.TRUE.
ELSE
  L2TLFF=.FALSE.
ENDIF

!     Check LRADVTORO and reset if necessary:
!     Refined computation of origin point + residual horizontal advection
!     can be activated only if:
!      - 3TL SLI scheme, LADVF=.T., LCORAN=.T., L2TLFF=.T., or
!        2TL SL scheme, LADVF=.T., LCORAN=.T., L2TLFF=.T.
!      - NWLAG=3.

LLRADVTOROX=LRADVTORO.AND.LADVF.AND.LCORAN.AND.L2TLFF
LL3TLSLI=LSLAG.AND.(.NOT.LTWOTL).AND.(.NOT.LVENIN)
LL2TLNOANT=LSLAG.AND.LTWOTL
IF((LL3TLSLI.OR.LL2TLNOANT).AND.(NWLAG == 3).AND.LLRADVTOROX) THEN
  LRADVTORO=.TRUE.
ELSE
  LRADVTORO=.FALSE.
ENDIF

IF(NLOSP == 1)THEN
  SIRPRG=RD*SITR/SIPR
  SIRPRN=_ONE_
ELSEIF(NLOSP == 0)THEN
  SIRPRG=RD*SITR
  SIRPRN=_ONE_/SIPR
ENDIF

IF (REFGEO <= _ZERO_) THEN
  CALL ABOR1(' SUDYN : REFGEO MUST BE GREATER THAN 0.')
ENDIF

IF ((NORMV < 0).OR.(NORMV > 1 ).OR.(VNORM <= _ZERO_)) THEN
  WRITE(UNIT=KULOUT,FMT=&
   &'('' WRONG CHOICE FOR THE SCALING OF VERTICAL EIGENMODES :'',&
   &'' L2-NORM WILL BE USED .'')')
  NORMV = 0
ENDIF

IF(LNHDYN) THEN
  IF(.NOT.LELAM.AND.RSTRET /= _ONE_) THEN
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
IF (.NOT.LEVGO) THEN
  RCMSLP0=_ZERO_
ENDIF

!*       2.4   INITIALIZE STANDARD ATMOSPHERE.

CALL SUSTA

!*       2.5   INITIALIZE COEFFICIENTS FOR SPECTRAL MULTIPLICATIONS
!              BY POLYNOMIAL EXPRESSIONS OF GM (GM=MAP FACTOR).

IF (LSIDG) THEN
  CALL SUSMAP(KULOUT,NSMAX,RSTRET,NSE0,SCGMAP(1,1),SCGMAP(1,2),SCGMAP(1,3))
ENDIF

!*       2.6   INITIALIZE COEFFICIENTS FOR CUD-5 DERIVATIVES.

IF (LSLAG.AND.LCUD) CALL SUCUD

!     ------------------------------------------------------------------

!*       3.    Print final values.
!              -------------------

WRITE(UNIT=KULOUT,FMT='('' COMMON YOMDYN '')')
WRITE(UNIT=KULOUT,FMT='('' TSTEP  = '',E14.8 &
     &,'' TDT    = '',E14.8 )') TSTEP,TDT
WRITE(UNIT=KULOUT,FMT='('' REPS1  = '',E14.8 &
     &,'' REPS2  = '',E14.8,'' RKROMA = '',E14.8 &
     &)')&
 &REPS1 ,REPS2 ,RKROMA
WRITE(UNIT=KULOUT,FMT='('' REPSM1  = '',E14.8 &
     &,'' REPSM2  = '',E14.8 &
     &,'' REPSP1  = '',E14.8)')&
 &REPSM1,REPSM2,REPSP1
WRITE(UNIT=KULOUT,FMT='('' HDIRVOR = '',E14.8 &
     &,'' HDIRDIV = '',E14.8)')&
 &HDIRVOR,HDIRDIV
WRITE(UNIT=KULOUT,FMT='('' HDIRT   = '',E14.8 &
     &,'' HDIRQ   = '',E14.8)')&
 &HDIRT,HDIRQ
WRITE(UNIT=KULOUT,FMT='('' HDIRPD  = '',E14.8 &
     &,'' HDIRVD  = '',E14.8)')&
 &HDIRPD,HDIRVD
WRITE(UNIT=KULOUT,FMT='('' HDIRSV  = '',E14.8 &
     &,'' HDIRSP  = '',E14.8)')&
 &HDIRSV,HDIRSP
WRITE(UNIT=KULOUT,FMT='('' HDURVOR = '',E14.8 &
     &,'' HDURDIV = '',E14.8)')&
 &HDURVOR,HDURDIV
WRITE(UNIT=KULOUT,FMT='('' HDURT   = '',E14.8 &
     &,'' HDURQ   = '',E14.8)')&
 &HDURT,HDURQ
WRITE(UNIT=KULOUT,FMT='('' HDURPD  = '',E14.8 &
     &,'' HDURVD  = '',E14.8)')&
 &HDURPD,HDURVD
WRITE(UNIT=KULOUT,FMT='('' HDURSV  = '',E14.8 &
     &,'' HDURSP  = '',E14.8)')&
 &HDURSV,HDURSP
WRITE(UNIT=KULOUT,FMT='('' HDFRVOR = '',E14.8 &
     &,'' HDFRDIV = '',E14.8)')&
 &HDFRVOR,HDFRDIV
WRITE(UNIT=KULOUT,FMT='('' HDFRT   = '',E14.8 &
     &,'' HDFRQ   = '',E14.8)')&
 &HDFRT,HDFRQ
!      WRITE(UNIT=KULOUT,FMT='('' HDFRPD  = '',E14.8
!     S     ,'' HDFRVD  = '',E14.8)')
!     S HDFRPD,HDFRVD
WRITE(UNIT=KULOUT,FMT='('' HDFRSV  = '',E14.8 &
     &,'' HDFRSP  = '',E14.8)')&
 &HDFRSV,HDFRSP
WRITE(UNIT=KULOUT,FMT='(A,E14.8)') ' REXPDHU = ', REXPDHU
WRITE(UNIT=KULOUT,FMT='(&
      &'' SLEVDHU = '',E14.8,'' SLEVDHU2 = '',E14.8 &
     &,'' NSREFDHU = '',I3)')&
      &SLEVDHU,SLEVDHU2,NSREFDHU
WRITE(UNIT=KULOUT,&
      &FMT='('' REXPDH = '',E14.8,'' FRANDH = '',E14.8)')&
      &REXPDH,FRANDH
WRITE(UNIT=KULOUT,FMT='(&
      &'' SLEVDH = '',E14.8,'' SLEVDH2 = '',E14.8 &
     &,'' RPRESCR = '',E14.8 &
     &,'' NSREFDH = '',I3,/,'' VMXPLA = '',E14.8)')&
      &SLEVDH,SLEVDH2,RPRESCR,NSREFDH,VMXPLA
WRITE(UNIT=KULOUT,FMT='('' BETADT = '',E14.8,'' XIDT = '',E14.8 &
     &,'' BETAZQ = '',E14.8,'' SITR   = '',E14.8 &
     &,'' SIPR   = '',E14.8,'' SIQR   = '',E14.8 &
     &,'' NSITER = '',I2)')&
 &BETADT,XIDT,BETAZQ,SITR,SIPR,SIQR,NSITER
WRITE(UNIT=KULOUT,FMT='('' NVINTSL= '',I1)') NVINTSL
WRITE(UNIT=KULOUT,FMT='('' NITMP= '',I2)') NITMP
WRITE(UNIT=KULOUT,FMT='('' NSLTOR= '',I1)') NSLTOR
WRITE(UNIT=KULOUT,FMT='('' REFGEO = '',E14.8 &
     &,'' NLOSP  = '',I8,'' NVLAG  = '',I8,'' NWLAG  = '',I8 &
     &,'' NTLAG = '',I8,'' NQLAG = '',I8)')&
 &REFGEO,NLOSP,NVLAG,NWLAG,NTLAG,NQLAG
WRITE(UNIT=KULOUT,FMT='('' NSVDLAG = '',I8 &
     &,'' NSPDLAG = '',I8)') NSVDLAG,NSPDLAG
WRITE(UNIT=KULOUT,FMT='('' LADVAMV = '',L2)') LADVAMV
WRITE(UNIT=KULOUT,FMT='('' LQMW = '',L2 &
     &,'' LQMHW  = '',L2,'' LQMT  = '',L2,'' LQMHT  = '',L2 &
     &,'' LQMQ = '',L2,'' LQMHQ = '',L2)')&
 &LQMW,LQMHW,LQMT,LQMHT,LQMQ,LQMHQ
WRITE(UNIT=KULOUT,FMT='('' LQMP = '',L2 &
     &,'' LQMHP  = '',L2,'' LQMV  = '',L2,'' LQMHV  = '',L2)')&
 &LQMP,LQMHP,LQMV,LQMHV
WRITE(UNIT=KULOUT,FMT='('' LQMPD = '',L2 &
     &,'' LQMHPD  = '',L2,'' LQMVD  = '',L2,'' LQMHVD  = '',L2)')&
 &LQMPD,LQMHPD,LQMVD,LQMHVD
WRITE(UNIT=KULOUT,FMT='('' LHVSV = '',L2)') LHVSV
WRITE(UNIT=KULOUT,FMT='('' NORMV = '',I1,'' VNORM  = '',F6.3)')NORMV,VNORM
WRITE(UNIT=KULOUT &
  &,FMT='('' VMAX1 = '',E10.4,'' VMAX2  = '',E10.4)')&
   &VMAX1,VMAX2
WRITE(UNIT=KULOUT &
  &,FMT='('' VETAON = '',F16.12,'' VETAOX  = '',F16.12)')&
   &VETAON,VETAOX
WRITE(UNIT=KULOUT,FMT=&
  &'('' N.B.: VMAX1, VMAX2 WILL BE RECOMPUTED IN SUSC2'')')
WRITE(UNIT=KULOUT,FMT='('' VESL  = '',E10.4)') VESL
WRITE(UNIT=KULOUT,FMT='('' LVADL = '',L2)') LVADL
WRITE(UNIT=KULOUT,FMT='('' LVADRES = '',L2)') LVADRES
WRITE(UNIT=KULOUT,FMT='('' LIMPF = '',L2)') LIMPF
WRITE(UNIT=KULOUT,FMT='('' LADVF = '',L2)') LADVF
WRITE(UNIT=KULOUT,FMT='('' LCORAN = '',L2)') LCORAN
WRITE(UNIT=KULOUT,FMT='('' L2TLFF = '',L2)') L2TLFF
WRITE(UNIT=KULOUT,FMT='('' LSETTLS = '',L2)') LSETTLS
WRITE(UNIT=KULOUT,FMT='('' LELTRA = '',L2)') LELTRA
WRITE(UNIT=KULOUT,FMT='('' LCUTRA = '',L2)') LCUTRA
WRITE(UNIT=KULOUT,FMT='('' LEVGO = '',L2)') LEVGO
WRITE(UNIT=KULOUT,FMT='('' RCMSLP0 ='',E14.8)') RCMSLP0
WRITE(UNIT=KULOUT,FMT='('' RHYDR0= '',E10.4)') RHYDR0
WRITE(UNIT=KULOUT,FMT='('' LFREIN = '',L2,'' RFREIN = '',E14.8 &
                     &,'' FLCCRI = '',E14.8)')&
      &LFREIN,RFREIN,FLCCRI
WRITE(UNIT=KULOUT,FMT='('' NDLNPR= '',I1)') NDLNPR
IF (LRUBC) THEN
  WRITE(UNIT=KULOUT,FMT='('' RTEMRB= '',E10.4)') RTEMRB
  WRITE(UNIT=KULOUT,FMT='('' SITRUB= '',E10.4)') SITRUB
  WRITE(UNIT=KULOUT,FMT='('' SIPRUB= '',E10.4)') SIPRUB
ENDIF
WRITE(UNIT=KULOUT,FMT='('' NRUBC = '',I1)') NRUBC
WRITE(UNIT=KULOUT,FMT='('' VCFLTORO ='',E14.8)') VCFLTORO
WRITE(UNIT=KULOUT,FMT='('' RWTORO ='',E14.8)') RWTORO
WRITE(UNIT=KULOUT,FMT='('' Definite value of LRADVTORO = '',L2)')LRADVTORO

!     ------------------------------------------------------------------

!*       4.    INITIALIZE SEMI-IMPLICIT AND VERTICAL NORMAL MODES.
!              ---------------------------------------------------

IF(NFLEVG > 1) THEN

!*       4.1   INITIALIZE SEMI-IMPLICIT COMPUTATION.

  DO JLON=1,JPLL
    ZPRES(JLON,NFLEVG)=SIPR
  ENDDO

  CALL GPPREH(JPLL,JPLL,JPLL,NFLEVG,VAH,VBH,ZPRES)
  CALL GPXYB(JPLL,JPLL,JPLL,NFLEVG,VDELB,VC,&
   &ZPRES,ZDELP,ZRDELP,ZLNPR,ZALPH,ZRTGR,ZRPRE,ZRPP)
  CALL GPPREF(JPLL,JPLL,JPLL,NFLEVG,VAH,VBH,ZALPH,ZPRES,ZPRESF)

  DO JLEV=1,NFLEVG
    SIDELP(JLEV)=ZDELP(1,JLEV)
    SIRDEL(JLEV)=ZRDELP(1,JLEV)
    SILNPR(JLEV)=ZLNPR(1,JLEV)
    SIALPH(JLEV)=ZALPH(1,JLEV)
    SITLAH(JLEV)=ZPRES(1,JLEV)
  ENDDO
  IF (LFPART2) THEN
    SITLAF(:)=_ONE_
    SIDPHI(:)=_ONE_
  ELSE
    DO JLEV=1,NFLEVG
      SITLAF(JLEV)=ZDELP(1,JLEV)/ZLNPR(1,JLEV)
      SIDPHI(JLEV)=RD*SITR*ZLNPR(1,JLEV)
    ENDDO
  ENDIF
  DO J=1,NFLEVG
    WRITE(UNIT=KULOUT,FMT='('' JLEV = '',I3.3,&
     &'' SITLAF = '',E14.8,'' SIDPHI = '',E14.8)')&
     &J,SITLAF(J),SIDPHI(J)
  ENDDO

  SITLAH(0)=ZPRES(1,0)

!*       4.2   INITIALIZE MATRIX B (SIB)

  CALL SUBMAT

!*       4.4   SOLVE EIGEN PROBLEM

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

  ZTES=ZFI(ISAMAX(NFLEVG,ZFI,1))

!        4.5   NORMALIZE THE VERTICAL MODES
!                               --
! NORMV = 0 : L2-NORM IS USED , > X(J)**2 = 1.
!                               --
!                               --
! NORMV = 1 : NEW SCALING     , > X(J)**2 *DP(J)/PSOL = VNORM
!                               --
!  (PRESERVING THE AMPLITUDE OF THE EIGENMODE AS THE VERTICAL RESOLUTION
!   -NFLEVG- CHANGES , C.TEMPERTON  09/91)

  DO J=1,NFLEVG
    ZSUM = _ZERO_
    DO JJ=1,NFLEVG
      IF (NORMV == 0) ZSUM=ZSUM+SIMO(JJ,J)*SIMO(JJ,J)
      IF (NORMV == 1) ZSUM=ZSUM+SIMO(JJ,J)*SIMO(JJ,J)*SIDELP(JJ)
    ENDDO
    IF (NORMV == 1) ZSUM = ZSUM/SIPR/VNORM
    ZSUM = SQRT(ZSUM)
    DO JJ=1,NFLEVG
      SIMO(JJ,J) = SIMO(JJ,J)/ZSUM
    ENDDO
  ENDDO

!        4.6   CHECK SIGNS OF VERTICAL MODES

  DO J=1,NFLEVG
    ISIGN = +1
    IF (SIMO(NFLEVG,J) < _ZERO_) ISIGN = -ISIGN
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

!*       4.7   INVERSE MODE MATRIX

  ZEPS=100.0_JPRB*TINY(_ONE_)
  CALL MINV(ZMO,NFLEVG,NFLEVG,ZWORK,ZDET,ZEPS,0,1)
  DO JL1=1,NFLEVG
    DO JL2=1,NFLEVG
      SIMI(JL1,JL2) = ZMO(JL1,JL2)
    ENDDO
  ENDDO

!*       4.8   PRINT OUT INFORMATION ON VERTICAL MODES

  IF (LCONMO) THEN
    WRITE(KULOUT,481) SITR,SIPR,(J,VAH(J-1),VBH(J-1),SIVP(J),J=1,NFLEVG)
    481 FORMAT('1VERTICAL MODES FOR SITR=',F6.1,' K;   SIPR=',F8.0,&
     &' PA'///,' VERTICAL RESOLUTION         A(K)            B(K)',&
     &26X,'EIGENVALUES '/&
     &(20X,I4,G13.5,4X,G13.5,18X,G13.5))
    WRITE(KULOUT,482) ZTES
    482 FORMAT(///'0LARGEST IMAGINARY PART OF EIGENVALUES:',G13.5)
    IF (ZTES /= _ZERO_) THEN
      WRITE(UNIT=KULOUT,FMT='('' IMAGINARY PARTS OF EIGENVALUES'')')
      WRITE(KULOUT,FMT='(14(1X,E8.2))')(ZFI(NFLEVG+1-J),J=1,NFLEVG)
    ENDIF
  ENDIF

!*       4.9   SOLVE INVERSE HELMOTZ EQUATION IF LSIDG=.T.

  IF (LSIDG) THEN
    SITIME=-_ONE_
    CALL SUHEG
  ENDIF

ELSE

  SIVP(1)=REFGEO

  IF (LSIDG) THEN
    SITIME=-_ONE_
    CALL SUHEG
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       5.    INITIALIZE HORIZONTAL DIFFUSION.
!              --------------------------------

IF (NOPGMR == 2) THEN

  CALL SUXDHV(REXPDHU,FRANDH,KULOUT,ZNEXPDHV)

  IF (RSTRETE == -999._JPRB) THEN
!           RSTRETE has not been modified in NAMDYN and has to be
!           recomputed in routine SUGMRA.
    ZSTRETEN=0.9_JPRB*RSTRET
    ZSTRETEX=RSTRET
  ELSEIF ((RSTRETE < _ONE_).OR.(RSTRETE > (_TWO_*RSTRET))) THEN
!           RSTRETE has been modified in NAMDYN but has an absurd value.
!           It has to be recomputed in routine SUGMRA.
    ZSTRETEN=0.9_JPRB*RSTRET
    ZSTRETEX=RSTRET
  ELSEIF ((RSTRETE >= _ONE_).AND.(RSTRETE <= (_TWO_*RSTRET))&
   &.AND.(RSTRETE /= RSTRET)&
   &.AND.((RSTRET == _ONE_).OR.(ZNEXPDHV == _TWO_))) THEN
!           RSTRETE has been modified in NAMDYN but has to be equal to
!           RSTRET in this case.
    ZSTRETEN=RSTRET
    ZSTRETEX=RSTRET
  ELSE
!           RSTRETE has been modified in NAMDYN and has to be kept
!           at its namelist value in the call to SUGMRA and after.
    ZSTRETEN=RSTRETE
    ZSTRETEX=RSTRETE
  ENDIF
  CALL SUGMRA(RSTRET,ZSTRETEN,ZSTRETEX,ZNEXPDHV,NDGL,RMU(1),RW(1)&
   &,100,KULOUT,ZDGMRPC,RSTRETE)

  CALL SUGMRD(RSTRET,RSTRETE,ZDGMRPC,ZNEXPDHV,NDGL,RMU(1)&
   &,KULOUT,ZGMRA0,ZGMRA1,ZGMRA2)

  WRITE (KULOUT,'(A,A)') ' SUDYN: CALL TO SUGMRE TO ',&
   &'INITIALIZE COEFFICIENTS FOR SPECTRAL MULT. BY GM**R.'
  WRITE (KULOUT,'(A)')&
   &'  USED BY UNIFIED HORIZONTAL DIFFUSION SCHEME IF NOPGMR=2.'

  CALL SUGMRE(KULOUT,NSMAX,ZGMRA0,ZGMRA1,ZGMRA2,NSE0 &
   &,GMR(1,1),GMR(1,2),GMR(1,3))

ENDIF

CALL SUHDF

IF (NOPGMR == 2) THEN
  HDUTIME=-_ONE_
  CALL SUHDU
ENDIF

IF (NOPGMR == 4) THEN
  HDUTIME=-_ONE_
  CALL SUFGPHD
ENDIF

!     ------------------------------------------------------------------

!*    6.0   CALCULATE INVERSE OF THE B MATRIX.
!           ----------------------------------

IF((NCONF/100==1).AND.(.NOT.LSIMOB).AND.(.NOT.LSTABAL)&
                 &.AND.(.NOT.LJBENER)) THEN
  DO JL1=1,NFLEVG
    DO JL2=1,NFLEVG
      SIBI(JL1,JL2) = SIB(JL1,JL2)
    ENDDO
  ENDDO

  ZEPS=100.0_JPRB*TINY(_ONE_)
  CALL MINV(SIBI,NFLEVG,NFLEVG,ZWORK,ZDET,ZEPS,0,1)
ENDIF
!     ------------------------------------------------------------------
!                                                     -1
!*       7.0   COMPUTES SIRUB, THE KERNEL OF -SIGAM->B  -SITNU->
!              -------------------------------------------------

IF((NCONF/100==1).AND.(.NOT.LSIMOB).AND.(.NOT.LSTABAL)&
   &.AND.(.NOT.LJBENER).AND.(NFLEVG>1).AND.(.NOT.LMCC01)) THEN

  DO JX=0,NFLEVG
    DO JY=0,NFLEVG
      ZL(JX,JY)=_ONE_-MIN(ABS(REAL(JX-JY,JPRB)),_ONE_)
    ENDDO
  ENDDO
!        * Computes transpose of L
!          since surface pressure has to be contiguous in memory.
  CALL SIGAM(NFLEVG+1,1,ZD(0,1),ZL(0,1),ZL(0,0),NFLEVG+1)
  CALL MXMAOP(SIBI,1,NFLEVG,ZD(0,1),NFLEVG+1,1,ZDD(0,1),&
   &NFLEVG+1,1,NFLEVG,NFLEVG,NFLEVG+1)
  CALL SITNU(NFLEVG+1,1,ZDD(0,1),ZTL(0,1),ZTL(0,0),NFLEVG+1)
  DO JX=0,NFLEVG
    DO JY=0,NFLEVG
      ZL(JX,JY)=ZTL(JY,JX)
    ENDDO
  ENDDO
  CALL EIGSOL(NFLEVG+1,NFLEVG+1,ZL,ZAR,ZAI,1,ZTL,IWO,ZWO,IER)
  IF(IER /= 0)THEN
    CALL ABOR1('ABORT IN SUDYN AFTER CALL TO RG FOR L')
  ENDIF
!        * Find the eigen-value close to 0.
  ZEPS=SQRT(EPSILON(_ONE_))
  I0=0
  DO JX=0,NFLEVG
    IF(ABS(ZAR(JX)) <= ZEPS) I0=JX
  ENDDO
!        * Check that the other eigen-values are close to 1.
  DO JX=0,NFLEVG
    IF(ABS(ZAR(JX)-_ONE_) > ZEPS.AND.JX /= I0) THEN
      WRITE(UNIT=KULOUT,FMT='('' ERROR IN SUDYN, L '',I6,E20.14)')JX,ZAR(JX)
    ENDIF
  ENDDO
  CALL SISCAL(1,NFLEVG,ZTL(1,I0),ZTL(0,I0),ZTL(1,I0),ZTL(0,I0),ZZS,1)
  DO JX=0,NFLEVG
    SIRUB(JX)=ZTL(JX,I0)/SQRT(ZZS)
  ENDDO

!        FIX THE SIGNS OF THE EIGENVECTORS
  IF (SIRUB(NFLEVG) < _ZERO_) THEN
    DO JX=0,NFLEVG
      SIRUB(JX)=-SIRUB(JX)
    ENDDO
  ENDIF
  WRITE(UNIT=KULOUT,FMT='('' SIRUB, PS '',E13.7)')SIRUB(0)
  WRITE(UNIT=KULOUT,FMT='('' SIRUB, T  '',10(1X,E10.4))')&
   &(SIRUB(JX),JX=1,NFLEVG)

!        DEFINE THE LAPLACIAN MATRIX  (S)
  DO J1=1,NFLEVG-2
    DO J2=1,NFLEVG
      ZC = (SIDELP(J1+2)-SIDELP(J1))/&
       &(SIDELP(J1+2)+_TWO_*SIDELP(J1+1)+SIDELP(J1))
      ZS(J1,J2) = _ZERO_
      IF(J2 == J1)   ZS(J1,J2)= _ONE_+ZC
      IF(J2 == J1+1) ZS(J1,J2)=-_TWO_
      IF(J2 == J1+2) ZS(J1,J2)= _ONE_-ZC
    ENDDO
  ENDDO
!                            t
!        COMPUTE THE MATRIX S S  (S2ETA)
  CALL MXMAOP(ZS,NFLEVG-2,1,ZS,1,NFLEVG-2,&
   &ZMO,1,NFLEVG,NFLEVG,NFLEVG-2,NFLEVG)
!                             t
!        COMPUTE THE VECTOR (S S).SIRUB
  DO J2=1,NFLEVG
    S2ETA(J2)=_ZERO_
    DO J1=1,NFLEVG
      S2ETA(J2)=S2ETA(J2)+ZMO(J2,J1)*SIRUB(J1)
    ENDDO
  ENDDO
!                                t  t
!        COMPUTE THE LENGTH SIRUB.(S S).SIRUB
  ZLSSL=_ZERO_
  DO J1=1,NFLEVG
    ZLSSL=ZLSSL+SIRUB(J1)*S2ETA(J1)
  ENDDO

!        DIVIDE S2ETA BY THE ABOVE LENGTH
  DO J1=1,NFLEVG
    S2ETA(J1)=S2ETA(J1)/ZLSSL
  ENDDO

ENDIF

!     ------------------------------------------------------------------
!
!*       8.0   MAXIMUM WIND FOR OPTION 'LRADVTORO'.
!              ------------------------------------

IF (LRADVTORO) THEN
! ??? VMAXTORO: Formula at least valid for spherical geometry.
!     Correct formula of CFL to be provided for ALADIN by ALADIN staff
!     in this routine or in SUEDYN.
  LLP = NPRINTLEV >= 1.OR. LALLOPR
  IU = NULOUT
  ALLOCATE(VMAXTORO(NBDYSZ))
  IF(LLP)WRITE(IU,9990) 'VMAXTORO ',SIZE(VMAXTORO),SHAPE(VMAXTORO)
  ZSTEP=MAX(1.E-12_JPRB,ABS(TSTEP))
  VMAXTORO(1:NBDYSZ)=&
   &(VCFLTORO*RA)/(GM(1:NBDYSZ)*ZSTEP*SQRT(REAL(NSMAX*(NSMAX+1),JPRB)))
ENDIF

!     ------------------------------------------------------------------
!                                                     -1
!*       9.0   INITIALIZE SPONGE                          
!              -------------------------------------------------
IF(NFLEVG > 1) THEN
  CALL SUPONG
ENDIF

!     ------------------------------------------------------------------

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
RETURN
END SUBROUTINE SUDYN
