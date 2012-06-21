!OCL  SCALAR
      SUBROUTINE SUDYN(KULOUT)


      USE YOMARG   , ONLY : UTSTEP
      USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NFLEVG   ,NFPASS   ,
     &            NSMAX    ,LGPO3    ,LGPL     ,LGPI     ,LGPA     
      USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB    ,
     &            NSTTYP   ,RSTRET   ,NGPTOT
      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMCT0   , ONLY : NCONF    ,NOPGMR   ,LFROG    ,LSLAG    ,
     &            LAPRXPK  ,LTWOTL   ,LVENIN   ,LNHDYN   ,LSIMOB   ,
     &            LELAM    ,LRPLANE  ,LSIDG    ,LCUD     ,LMESSP   ,
     &            LSITRIC  ,NSTOP    ,LFPART2  ,LRUBC
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMDYN   , ONLY : GMR      ,SCGMAP   ,SIALPH   ,SILNPR   ,
     &            SIDELP   ,SIRDEL   ,SITLAH   ,SITLAF   ,SIDPHI   ,
     &            SIB      ,SIMO     ,SIMI     ,SIVP     ,SIRUB    ,
     &            SITRUB   ,SIPRUB   ,
     &            S2ETA    ,NSREFDHU ,NLOSP    ,NVLAG    ,NWLAG    ,
     &            NTLAG    ,NQLAG    ,NSPDLAG  ,NSVDLAG  ,NVINTSL  ,
     &            NITMP    ,NSITER   ,NSREFDH  ,NORMV    ,NSLTOR   ,
     &            NDLNPR   ,TSTEP    ,TDT      ,REPS1    ,
     &            REPS2    ,RKROMA   ,REPSP1   ,REXPDH   ,HDIRVOR  ,
     &            HDIRDIV  ,HDIRT    ,HDIRQ    ,HDIRPD   ,HDIRVD   ,
     &            HDIRSV   ,HDIRSP   ,HDUTIME  ,RSTRETE  ,REXPDHU  ,
     &            SLEVDHU  ,SLEVDHU2 ,HDURVOR  ,HDURDIV  ,HDURT    ,
     &            HDURQ    ,HDURPD   ,HDURVD   ,HDURSV   ,HDURSP   ,
     &            BETADT   ,BETAZQ   ,REFGEO   ,SIPR     ,SITR     ,
     &            SIQR     ,SITIME   ,SIRPRG   ,SIRPRN   ,FRANDH   ,
     &            SLEVDH   ,SLEVDH2  ,VMXPLA   ,VNORM    ,VMAX1    ,
     &            RPRESCR  ,
     &            VMAX2    ,VESL     ,RHYDR0   ,FLCCRI   ,
     &            RFREIN   ,REPSM1   ,REPSM2   ,RCMSLP0  ,XIDT     ,
     &            VETAON   ,VETAOX   ,HDFRVOR  ,HDFRDIV  ,HDFRT    ,
     &            HDFRQ    ,HDFRPD   ,HDFRVD   ,HDFRSV   ,HDFRSP   ,
     &            LVADL    ,LVADRES  ,LFREIN   ,LADVAMV  ,LADVF    ,
     &            LCORAN   ,LIMPF    ,LQMW     ,LQMHW    ,LQMT     ,
     &            LQMHT    ,LQMP     ,LQMHP    ,LQMQ     ,LQMHQ    ,
     &            LQMV     ,LQMHV    ,LQMPD    ,LQMHPD   ,LQMVD    ,
     &            LQMHVD   ,LEVGO    ,L2TLFF   ,
     &            LHVSV    ,LSETTLS  ,LELTRA   ,LCUTRA   ,RTEMRB
      USE YOMCST   , ONLY : RG       ,R        ,RD
      USE YOMJG    , ONLY : LSTABAL  ,LJBENER  ,SIBI
      USE YOMNMIA  , ONLY : LCONMO
      USE YOMMCC   , ONLY : LMCC01
      USE YOMLEG   , ONLY : RW       ,RMU
      USE YOMPPC   , ONLY : LMOVPH
      USE YOMWM    , ONLY : FTHSOR
      USE YOMLAP   , ONLY : NSE0
      USE YOEPHY   , ONLY : LAGPHY
      USE YOMMASS  , ONLY : GMASSI   ,GMASS0   ,GMASS9   ,LMASCOR  ,
     &            LMASPRT
      USE YOMINI   , ONLY : NEINI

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
! 
!     ------------------------------------------------------------------

#endif
      IMPLICIT LOGICAL(L)

#include "namdyn.h"

      PARAMETER(JPLL=1)
      REAL ZPRES(JPLL ,0:NFLEVG),ZPRESF(JPLL ,NFLEVG)
      REAL ZRPRE(JPLL ,  NFLEVG),ZRPP  (JPLL ,NFLEVG)
      REAL ZDELP(JPLL ,NFLEVG),ZRDELP(JPLL ,NFLEVG),ZLNPR(JPLL ,NFLEVG)
      REAL ZALPH(JPLL ,NFLEVG),ZRTGR(JPLL ,NFLEVG)
      REAL ZWORK(2*NFLEVG)
      REAL ZWO(NFLEVG+1),ZA(NFLEVG,NFLEVG),ZFR(NFLEVG)
      REAL ZFI(NFLEVG),ZMO(NFLEVG,NFLEVG)
      INTEGER IWO(NFLEVG+1)
      REAL ZL(0:NFLEVG,0:NFLEVG)
      REAL ZTL(0:NFLEVG,0:NFLEVG)
      REAL ZD(0:NFLEVG,NFLEVG)
      REAL ZDD(0:NFLEVG,NFLEVG)
      REAL ZAI(0:NFLEVG),ZAR(0:NFLEVG)
      REAL ZS(NFLEVG-2,NFLEVG)
!     ------------------------------------------------------------------

!*       1.    Set default values.
!              -------------------

      ZDET=0.
      IER=0
      IF (NCONF/100.EQ.2  .OR. NCONF/10.EQ.12 .OR.
     &    NCONF/10 .EQ.32 .OR. NCONF/10.EQ.42 .OR.
     &    NCONF/10 .EQ.52 .OR. NCONF/10.EQ.62 .OR.
     &    NCONF/10 .EQ.82 )THEN
        LL2D = .TRUE.
      ELSE
        LL2D = .FALSE.
      ENDIF

!        1.1  Time step.

      IF (UTSTEP.GT.0) THEN
        TSTEP=UTSTEP
      ELSE
        IF(NSMAX.EQ.639) THEN
          IF(LSLAG) THEN
            IF (LTWOTL) THEN
              TSTEP=600.
            ELSE
              TSTEP=300.
            ENDIF
          ELSE
            TSTEP=100.
          ENDIF
        ELSEIF(NSMAX.EQ.319) THEN
          IF(LSLAG) THEN
            IF (LTWOTL) THEN
              TSTEP=1200.
            ELSE
              TSTEP=600.
            ENDIF
          ELSE
            TSTEP=300.
          ENDIF
        ELSEIF(NSMAX.EQ.213) THEN
          IF(LSLAG) THEN
            IF (LTWOTL) THEN
              TSTEP=1200.
            ELSE
              TSTEP=600.
            ENDIF
          ELSE
            TSTEP=300.
          ENDIF
        ELSEIF(NSMAX.EQ.159) THEN
          IF(LSLAG) THEN
            IF (LTWOTL) THEN
              TSTEP=3600.
            ELSE
              TSTEP=1800.
            ENDIF
          ELSE
            TSTEP=600.
          ENDIF
        ELSEIF(NSMAX.EQ.106) THEN
          IF(LSLAG) THEN
            IF (LTWOTL) THEN
              TSTEP=3600.
            ELSE
              TSTEP=1800.
            ENDIF
          ELSE
            TSTEP=900.
          ENDIF
        ELSEIF(NSMAX.EQ.95) THEN
          IF(LSLAG) THEN
            IF (LTWOTL) THEN
              TSTEP=3600.
            ELSE
              TSTEP=1800.
            ENDIF
          ELSE
            TSTEP=1350.
          ENDIF
        ELSEIF(NSMAX.EQ.63) THEN
          IF(LSLAG) THEN
            IF (LTWOTL) THEN
              TSTEP=3600.
            ELSE
              TSTEP=1800.
            ENDIF
          ELSE
            TSTEP=1350.
          ENDIF
        ELSEIF(NSMAX.LT.63) THEN
          IF(LSLAG) THEN
            IF (LTWOTL) THEN
              TSTEP=3600.
            ELSE
              TSTEP=1800.
            ENDIF
          ELSE
            TSTEP=1800.
          ENDIF
        ENDIF
      ENDIF

!        1.2  Temporal filter.

      IF(LECMWF) THEN
        REPS1=.1
        REPS2=.1
        REPSP1=.1
        REPSM1=.1
        REPSM2=.1
      ELSE
        IF (LSLAG.AND.LTWOTL) THEN
          REPS1=0.
          REPS2=0.
          REPSP1=0.
          REPSM1=0.
          REPSM2=0.
        ELSE
          REPS1=.05
          REPS2=.05
          REPSP1=.05
          REPSM1=.05
          REPSM2=.05
        ENDIF
      ENDIF
      RKROMA=1.

!        1.3  Horizontal diffusion.

      IF(LECMWF) THEN
        REXPDH=4.
        FRANDH=0.
        REXPDHU=4.
        HDURVOR=0.
        HDURDIV=0.
        HDURT  =0.
        HDURQ  =0.
        HDURPD =0.
        HDURVD =0.
        HDURSV =0.
        HDURSP =0.
        HDFRVOR=0.
        HDFRDIV=0.
        HDFRT  =0.
        HDFRQ  =0.
        HDFRSP =0.
        HDFRSV =0.
        IF(NSMAX.EQ.213) THEN
          HDIRVOR=2700.
          HDIRDIV=2700.
          HDIRT  =2700.
          HDIRQ  =2700.
          HDIRPD =2700.
          HDIRVD =2700.
          HDIRSV =2700.
          HDIRSP =0.
        ELSEIF(NSMAX.EQ.319) THEN
          HDIRVOR=2100.
          HDIRDIV=2100.
          HDIRT  =2100.
          HDIRQ  =2100.
          HDIRPD =2100.
          HDIRVD =2100.
          HDIRSV =2100.
          HDIRSP =0.
        ELSEIF(NSMAX.EQ.159) THEN
          HDIRVOR=5400.
          HDIRDIV=5400.
          HDIRT  =5400.
          HDIRQ  =5400.
          HDIRPD =5400.
          HDIRVD =5400.
          HDIRSV =5400.
          HDIRSP =0.
        ELSEIF(NSMAX.EQ.106) THEN
          HDIRVOR=12570.
          HDIRDIV=5028.
          HDIRSV =12570.
          HDIRT  =12570.
          HDIRQ  =12570.
          HDIRPD =12570.
          HDIRVD =5028.
          HDIRSP =0.
        ELSEIF(NSMAX.EQ.63) THEN
          HDIRVOR=43200.
          HDIRDIV=17280.
          HDIRT  =43200.
          HDIRQ  =43200.
          HDIRPD =43200.
          HDIRVD =17280.
          HDIRSV =43200.
          HDIRSP =0.
        ELSE
          HDIRVOR=216000.
          HDIRDIV=86400.
          HDIRT  =216000.
          HDIRQ  =216000.
          HDIRPD =216000.
          HDIRVD =86400.
          HDIRSV =216000.
          HDIRSP =0.
        ENDIF
      ELSE
        FRANDH=0.
        CALL SUHDOC(NSMAX,RSTRET,REXPDH,REXPDHU
     &   ,HDIRDIV,HDIRVOR,HDIRT,HDIRQ,HDIRSV
     &   ,HDIRSP,HDIRPD,HDIRVD
     &   ,HDURDIV,HDURVOR,HDURT,HDURQ,HDURSV
     &   ,HDURSP,HDURPD,HDURVD)
        HDFRDIV = 0.8*HDURDIV
        HDFRVOR = 0.8*HDURVOR
        HDFRT = 0.8*HDURT
        HDFRQ = 0.8*HDURQ
        HDFRSP = 0.8*HDURSP
        HDFRSV = 0.8*HDURSV
      ENDIF

      RPRESCR=0.0
      SLEVDH=1.0
      SLEVDH2=0.01
      NSREFDH=NSMAX
      SLEVDHU=1.0
      SLEVDHU2=0.01
      NSREFDHU=NSMAX

!        1.4  control of mass correction.

      LMASCOR=.FALSE.
      LMASPRT=.FALSE.
      GMASSI=0.0
      GMASS0=0.0
      GMASS9=0.0

!        1.5  Enhanced horizontal diffusion.

      IF (LECMWF) THEN
        IF(LSLAG) THEN
          LFREIN=.FALSE.
        ELSE
          IF(NCONF.EQ.1) THEN
            LFREIN=.TRUE.
          ELSE
            LFREIN=.FALSE.
          ENDIF
        ENDIF
        FLCCRI=1.008596614562
        RFREIN=2.5
      ELSE
        IF (LSLAG) THEN
          LFREIN=.FALSE.
        ELSE
          LFREIN=.TRUE.
        ENDIF
        FLCCRI=0.9
        RFREIN=2.2
      ENDIF

!        1.6  Other quantities.

      VMXPLA=1.E+12
      BETAZQ=0.0

      REFGEO=100000.
      RCMSLP0=1.

      IF (LECMWF) THEN
        LLN2HYD=.TRUE.
        NLOSP=0
        BETADT=1.0
        IF (LL2D) THEN
          XIDT=0.0
          LELTRA=LTWOTL
          LCUTRA=.FALSE.
          LADVF=.FALSE.
          L2TLFF=.FALSE.
          LIMPF=.TRUE.
          LSETTLS=.FALSE.
          NITMP=2
        ELSE
          XIDT=0.05
          LELTRA=.FALSE.
          LCUTRA=.FALSE.
          L2TLFF=.TRUE.
          LSETTLS=LTWOTL
          IF(NCONF.EQ.1.AND.LSLAG.AND.LTWOTL) THEN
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
        VESL=0.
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
        XIDT=0.0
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
          BETADT=1.0
          VESL=0.1
          LEVGO=.TRUE.
        ELSE
          NLOSP=1
          BETADT=0.75
          VESL=0.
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

      SIQR=1.E-5
      IF (LECMWF) THEN
!       defaults consistent with XIDT > 0.
        IF (LSLAG.AND.LTWOTL) THEN
! for models with top in the mesosphere (above 1hPa)
          IF (0.5*VAH(1).LT.100.0) THEN
            SITR=350.
            SIPR=100000.
            XIDT=0.0
          ELSE
            SITR=300.
            SIPR=100000.
          ENDIF
        ELSE
          SITR=300.
          SIPR=80000.
        ENDIF
      ELSE
!       defaults consistent with XIDT = 0.
        IF (LSLAG.AND.LTWOTL) THEN
          SITR=350.
          SIPR=100000.
        ELSE
          SITR=300.
          SIPR=80000.
        ENDIF
      ENDIF
      ZTES=0.
      NSITER=0

      NORMV = 1
      IF (LECMWF) THEN
        VNORM = 0.04
      ELSE
        VNORM = 1.
      ENDIF

      IF (NSTTYP.EQ.1) THEN
        IF (LMESSP) THEN
          VMAX1=110.
          VMAX2=150.
        ELSE
          VMAX1=90.
          VMAX2=110.
        ENDIF
      ELSE
        VMAX1=110.
        VMAX2=150.
      ENDIF

      IF (LECMWF.AND.0.5*VAH(1).LT.100.0) THEN
! for models with top in the mesosphere (above 1hPa)
        VMAX1=110.           
        VMAX2=280.
      ENDIF

!     For SLI scheme, VETAON=VETAOX=0 highly desirable for ozon.
      IF (NFPASS.EQ.0) THEN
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

      RHYDR0=1.0
      NDLNPR=0
      IF (LRUBC) THEN
        RTEMRB=280.
        SITRUB=0.
        SIPRUB=0.
        NDLNPR=1
      ENDIF
      IF (NOPGMR.EQ.2) THEN
        RSTRETE=-999.
      ENDIF

!*       1.7 Physical fields for animation.

      IF (LMOVPH) THEN
        ALLOCATE(FTHSOR(NGPTOT))
        WRITE(NULOUT,9990) 'FTHSOR   ',SIZE(FTHSOR   ),SHAPE(FTHSOR   )
        FTHSOR=0.
      ENDIF


!     ------------------------------------------------------------------

!*       2.    Modify default values.
!              ----------------------

!        2.1   Read namelist.

      CALL POSNAM(NULNAM,'NAMDYN')
      READ(NULNAM,NAMDYN)

!        2.2   Overwrite namelist with command line arguments

      IF (UTSTEP.GT.0) THEN
        IF (TSTEP.NE.UTSTEP) THEN
          TSTEP=UTSTEP
          WRITE(NULOUT,*) 'TSTEP   OVERWRITTEN BY COMAND LINE'
        ENDIF
      ENDIF

!*       2.3   Reset variables and test

      IF(LLN2HYD) THEN
        RHYDR0=LOG(2.)
      ENDIF
      TDT=TSTEP

      IF (.NOT.LFROG) THEN
        REPS1=1.
        REPS2=1.
        RKROMA=0.
      ENDIF

      IF (LL2D) THEN

!       * N[X]LAG out of bounds?
        IF ((NVLAG.NE.1).AND.(NVLAG.NE.2)
     &       .AND.(NVLAG.NE.3).AND.(NVLAG.NE.-2)) THEN
          WRITE(KULOUT,*) '2D MODEL. NVLAG MUST BE -2 OR 1 OR 2 OR 3.'
          CALL ABOR1('SUDYN: ABOR1 CALLED')
        ENDIF
        IF ((NVLAG.EQ.-2).AND.LTWOTL) THEN
          WRITE(KULOUT,*) '2D MODEL. 2TLSL NOT CODED FOR NVLAG=-2.'
          CALL ABOR1('SUDYN: ABOR1 CALLED')
        ENDIF
        IF (NWLAG.NE.2.AND.NWLAG.NE.3) THEN
          WRITE(KULOUT,*) '2D MODEL. NWLAG MUST BE 2 OR 3.'
          CALL ABOR1('SUDYN: ABOR1 CALLED')
        ENDIF
!       * Use LSETTLS=T when not coded?
        IF (LSETTLS.AND..NOT.(NWLAG.EQ.3.AND.NVLAG.EQ.3
     &   .AND.LTWOTL)) THEN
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
        IF (LIMPF.AND.(NSTTYP.NE.1.OR.RSTRET.NE.1.0)) THEN
          WRITE(NULOUT,*) 'LIMPF CANNOT BE USED WITH TILTING OR',
     &     ' STRETCHING.'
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
        IF (LEVGO.AND.LSLAG.AND.(NVLAG.LT.0)) THEN
          WRITE(NULOUT,*) 'LEVGO=T CANNOT BE USED FOR LAGRANGIAN',
     &     ' FORMULATION OF CONTINUITY EQUATION.'
          CALL ABOR1('SUDYN: ABOR1 CALLED')
        ENDIF

      ELSE

!       * N[X]LAG out of bounds?
        IF (NVLAG.LT.1.OR.NVLAG.GT.3) THEN
          WRITE(NULOUT,*) '3D MODEL. NVLAG MUST BE BETWEEN 1 AND 3.'
          CALL ABOR1('SUDYN: ABOR1 CALLED')
        ENDIF
        IF (NWLAG.LT.1.OR.NWLAG.GT.3) THEN
          WRITE(NULOUT,*) '3D MODEL. NWLAG MUST BE BETWEEN 1 AND 3.'
          CALL ABOR1('SUDYN: ABOR1 CALLED')
        ENDIF
        IF (NWLAG.EQ.1.AND.LRPLANE) THEN
          WRITE(NULOUT,*) 'NWLAG=1 OPTION IS NOT CODED FOR PLANE'
          CALL ABOR1('SUDYN: ABOR1 CALLED')
        ENDIF
        IF (NTLAG.LT.1.OR.NTLAG.GT.3) THEN
          WRITE(NULOUT,*) '3D MODEL. NTLAG MUST BE BETWEEN 1 AND 3.'
          CALL ABOR1('SUDYN: ABOR1 CALLED')
        ENDIF
        IF (NQLAG.LT.1.OR.NQLAG.GT.2) THEN
          WRITE(NULOUT,*) '3D MODEL. NQLAG MUST BE BETWEEN 1 AND 2.'
          CALL ABOR1('SUDYN: ABOR1 CALLED')
        ENDIF
        IF (LNHDYN.AND.(NSPDLAG.LT.1.OR.NSPDLAG.GT.3)) THEN
          WRITE(NULOUT,*) '3D MODEL. NSPDLAG MUST BE BETWEEN 1 AND 3.'
          CALL ABOR1('SUDYN: ABOR1 CALLED')
        ENDIF
        IF (LNHDYN.AND.(NSVDLAG.LT.1.OR.NSVDLAG.GT.3)) THEN
          WRITE(NULOUT,*) '3D MODEL. NSVDLAG MUST BE BETWEEN 1 AND 3.'
          CALL ABOR1('SUDYN: ABOR1 CALLED')
        ENDIF
!       * Use LSETTLS=T when not coded?
        IF (LSETTLS.AND..NOT.(NWLAG.EQ.3.AND.NTLAG.EQ.3.AND.NVLAG.EQ.3
     &   .AND.LTWOTL)) THEN
          WRITE(NULOUT,*) 'LSETTLS ONLY WORKS WITH NWLAG=NTLAG=NVLAG=3'
          CALL ABOR1('SUDYN: ABOR1 CALLED')
        ENDIF
        IF (LNHDYN.AND.LSETTLS.AND..NOT.(NSPDLAG.EQ.3.AND.NSVDLAG.EQ.3
     &   .AND.LTWOTL)) THEN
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
!       *  Proper use of LADVF/LIMPF?
        IF (LADVF.AND.LIMPF) THEN
          WRITE(NULOUT,*) 'LADVF and LIMPF CANNOT BOTH BE TRUE.'
          CALL ABOR1('SUDYN: ABOR1 CALLED')
        ENDIF
        IF (LTWOTL.AND..NOT.(LADVF.OR.LIMPF)) THEN
          WRITE(NULOUT,*) 'FOR 2TL, LADVF OR LIMPF MUST BE TRUE.'
          CALL ABOR1('SUDYN: ABOR1 CALLED')
        ENDIF
        IF (LIMPF.AND.(NSTTYP.NE.1.OR.RSTRET.NE.1.0)) THEN
          WRITE(NULOUT,*) 'LIMPF CANNOT BE USED WITH TILTING OR',
     &     ' STRETCHING.'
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
          WRITE(NULOUT,*) ' CUD-5 INTERPOLATIONS NOT YET CODED',
     &     ' FOR PROGNOSTIC GRID-POINT OZONE (LGPO3=TRUE).'
          CALL ABOR1('SUDYN: ABOR1 CALLED')
        ENDIF
        IF(LCUD.AND.LNHDYN) THEN
          WRITE(NULOUT,*) ' CUD-5 INTERPOLATIONS NOT YET CODED',
     &     ' FOR NON HYDROSTATIC VARIABLES.'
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
      IF (LL2D) THEN
        XIDT=0.0
      ELSE
        IF (LSLAG.AND.LTWOTL) THEN
          BETADT=1.0
          IF (XIDT.GT.0.) THEN
            WRITE(NULOUT,*) ' SUDYN: NON-ZERO XIDT IS REQUESTED,',
     &       ' SO VESL IS RESET TO ZERO.'
            VESL=0.
          ENDIF
          IF (XIDT.LT.0.) THEN
            WRITE(NULOUT,*) ' SUDYN: XIDT<0. NOT ALLOWED,',
     &       ' SO XIDT IS RESET TO ZERO.'
            XIDT=0.
          ENDIF
        ELSE
          XIDT=0.0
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
      IF ((LL3TLSLI.OR.LL2TLNOANT).AND.(NWLAG.EQ.3).AND.LL2TLFFX) THEN
        L2TLFF=.TRUE.
      ELSE
        L2TLFF=.FALSE.
      ENDIF

      IF(NLOSP.EQ.1)THEN
        SIRPRG=RD*SITR/SIPR
        SIRPRN=1.
      ELSEIF(NLOSP.EQ.0)THEN
        SIRPRG=RD*SITR
        SIRPRN=1./SIPR
      ENDIF

      IF (REFGEO.LE.0.) THEN
        CALL ABOR1(' SUDYN : REFGEO MUST BE GREATER THAN 0.')
      ENDIF

      IF ((NORMV.LT.0).OR.(NORMV.GT.1 ).OR.(VNORM.LE.0.)) THEN
        WRITE(UNIT=KULOUT,FMT=
     &  '('' WRONG CHOICE FOR THE SCALING OF VERTICAL EIGENMODES :'',
     &  '' L2-NORM WILL BE USED .'')')
        NORMV = 0
      ENDIF

      IF(LNHDYN) THEN
        IF(.NOT.LELAM.AND.RSTRET.NE.1.0) THEN
          IF(NSTOP.GT.0.OR.NEINI.NE.0) THEN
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
        IF(NDLNPR.NE.1) THEN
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
        ELSEIF (NDLNPR.NE.1 .OR. NSITER.NE.1) THEN  
          WRITE(KULOUT,*)'for LRUBC=.T.' 
          WRITE(KULOUT,*)'is needed NDLNPR=1, NSITER=1'
          CALL ABOR1('SUDYN: ABOR1 CALLED')
        ENDIF
      ENDIF
      IF (.NOT.LEVGO) THEN
        RCMSLP0=0.
      ENDIF

!*       2.4   INITIALIZE STANDARD ATMOSPHERE.

      CALL SUSTA

!*       2.5   INITIALIZE COEFFICIENTS FOR SPECTRAL MULTIPLICATIONS
!              BY POLYNOMIAL EXPRESSIONS OF GM (GM=MAP FACTOR).

      IF (LSIDG) THEN
        CALL SUSMAP
     &   (KULOUT,NSMAX,RSTRET,NSE0,SCGMAP(1,1),SCGMAP(1,2),SCGMAP(1,3))
      ENDIF

!*       2.6   INITIALIZE COEFFICIENTS FOR CUD-5 DERIVATIVES.

      IF (LSLAG.AND.LCUD) CALL SUCUD

!     ------------------------------------------------------------------

!*       3.    Print final values.
!              -------------------

      WRITE(UNIT=KULOUT,FMT='('' COMMON YOMDYN '')')
      WRITE(UNIT=KULOUT,FMT='('' TSTEP  = '',E14.8
     &     ,'' TDT    = '',E14.8 )') TSTEP,TDT
      WRITE(UNIT=KULOUT,FMT='('' REPS1  = '',E14.8
     &     ,'' REPS2  = '',E14.8,'' RKROMA = '',E14.8
     &     )')
     & REPS1 ,REPS2 ,RKROMA
      WRITE(UNIT=KULOUT,FMT='('' REPSM1  = '',E14.8
     &     ,'' REPSM2  = '',E14.8
     &     ,'' REPSP1  = '',E14.8)')
     & REPSM1,REPSM2,REPSP1
      WRITE(UNIT=KULOUT,FMT='('' HDIRVOR = '',E14.8
     &     ,'' HDIRDIV = '',E14.8)')
     & HDIRVOR,HDIRDIV
      WRITE(UNIT=KULOUT,FMT='('' HDIRT   = '',E14.8
     &     ,'' HDIRQ   = '',E14.8)')
     & HDIRT,HDIRQ
      WRITE(UNIT=KULOUT,FMT='('' HDIRPD  = '',E14.8
     &     ,'' HDIRVD  = '',E14.8)')
     & HDIRPD,HDIRVD
      WRITE(UNIT=KULOUT,FMT='('' HDIRSV  = '',E14.8
     &     ,'' HDIRSP  = '',E14.8)')
     & HDIRSV,HDIRSP
      WRITE(UNIT=KULOUT,FMT='('' HDURVOR = '',E14.8
     &     ,'' HDURDIV = '',E14.8)')
     & HDURVOR,HDURDIV
      WRITE(UNIT=KULOUT,FMT='('' HDURT   = '',E14.8
     &     ,'' HDURQ   = '',E14.8)')
     & HDURT,HDURQ
      WRITE(UNIT=KULOUT,FMT='('' HDURPD  = '',E14.8
     &     ,'' HDURVD  = '',E14.8)')
     & HDURPD,HDURVD
      WRITE(UNIT=KULOUT,FMT='('' HDURSV  = '',E14.8
     &     ,'' HDURSP  = '',E14.8)')
     & HDURSV,HDURSP
      WRITE(UNIT=KULOUT,FMT='('' HDFRVOR = '',E14.8
     &     ,'' HDFRDIV = '',E14.8)')
     & HDFRVOR,HDFRDIV
      WRITE(UNIT=KULOUT,FMT='('' HDFRT   = '',E14.8
     &     ,'' HDFRQ   = '',E14.8)')
     & HDFRT,HDFRQ
!      WRITE(UNIT=KULOUT,FMT='('' HDFRPD  = '',E14.8
!     S     ,'' HDFRVD  = '',E14.8)')
!     S HDFRPD,HDFRVD
      WRITE(UNIT=KULOUT,FMT='('' HDFRSV  = '',E14.8
     &     ,'' HDFRSP  = '',E14.8)')
     & HDFRSV,HDFRSP
      WRITE(UNIT=KULOUT,FMT='(A,E14.8)') ' REXPDHU = ', REXPDHU
      WRITE(UNIT=KULOUT,FMT='(
     &      '' SLEVDHU = '',E14.8,'' SLEVDHU2 = '',E14.8
     &     ,'' NSREFDHU = '',I3)')
     &      SLEVDHU,SLEVDHU2,NSREFDHU
      WRITE(UNIT=KULOUT,
     &      FMT='('' REXPDH = '',E14.8,'' FRANDH = '',E14.8)')
     &      REXPDH,FRANDH
      WRITE(UNIT=KULOUT,FMT='(
     &      '' SLEVDH = '',E14.8,'' SLEVDH2 = '',E14.8
     &     ,'' RPRESCR = '',E14.8
     &     ,'' NSREFDH = '',I3,/,'' VMXPLA = '',E14.8)')
     &      SLEVDH,SLEVDH2,RPRESCR,NSREFDH,VMXPLA
      WRITE(UNIT=KULOUT,FMT='('' BETADT = '',E14.8,'' XIDT = '',E14.8
     &     ,'' BETAZQ = '',E14.8,'' SITR   = '',E14.8
     &     ,'' SIPR   = '',E14.8,'' SIQR   = '',E14.8
     &     ,'' NSITER = '',I2)')
     & BETADT,XIDT,BETAZQ,SITR,SIPR,SIQR,NSITER
      WRITE(UNIT=KULOUT,FMT='('' NVINTSL= '',I1)') NVINTSL
      WRITE(UNIT=KULOUT,FMT='('' NITMP= '',I2)') NITMP
      WRITE(UNIT=KULOUT,FMT='('' NSLTOR= '',I1)') NSLTOR
      WRITE(UNIT=KULOUT,FMT='('' REFGEO = '',E14.8
     &     ,'' NLOSP  = '',I8,'' NVLAG  = '',I8,'' NWLAG  = '',I8
     &     ,'' NTLAG = '',I8,'' NQLAG = '',I8)')
     & REFGEO,NLOSP,NVLAG,NWLAG,NTLAG,NQLAG
      WRITE(UNIT=KULOUT,FMT='('' NSVDLAG = '',I8
     &     ,'' NSPDLAG = '',I8)') NSVDLAG,NSPDLAG
      WRITE(UNIT=KULOUT,FMT='('' LADVAMV = '',L2)') LADVAMV
      WRITE(UNIT=KULOUT,FMT='('' LQMW = '',L2
     &     ,'' LQMHW  = '',L2,'' LQMT  = '',L2,'' LQMHT  = '',L2
     &     ,'' LQMQ = '',L2,'' LQMHQ = '',L2)')
     & LQMW,LQMHW,LQMT,LQMHT,LQMQ,LQMHQ
      WRITE(UNIT=KULOUT,FMT='('' LQMP = '',L2
     &     ,'' LQMHP  = '',L2,'' LQMV  = '',L2,'' LQMHV  = '',L2)')
     & LQMP,LQMHP,LQMV,LQMHV
      WRITE(UNIT=KULOUT,FMT='('' LQMPD = '',L2
     &     ,'' LQMHPD  = '',L2,'' LQMVD  = '',L2,'' LQMHVD  = '',L2)')
     & LQMPD,LQMHPD,LQMVD,LQMHVD
      WRITE(UNIT=KULOUT,FMT='('' LHVSV = '',L2)') LHVSV
      WRITE(UNIT=KULOUT,FMT='('' NORMV = '',I1,'' VNORM  = '',F6.3)')
     & NORMV,VNORM
      WRITE(UNIT=KULOUT
     &  ,FMT='('' VMAX1 = '',E10.4,'' VMAX2  = '',E10.4)')
     &   VMAX1,VMAX2
      WRITE(UNIT=KULOUT
     &  ,FMT='('' VETAON = '',F16.12,'' VETAOX  = '',F16.12)')
     &   VETAON,VETAOX
      WRITE(UNIT=KULOUT,FMT=
     &  '('' N.B.: VMAX1, VMAX2 WILL BE RECOMPUTED IN SUSC2'')')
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
      WRITE(UNIT=KULOUT,FMT='('' LFREIN = '',L2,'' RFREIN = '',E14.8
     &                     ,'' FLCCRI = '',E14.8)')
     &      LFREIN,RFREIN,FLCCRI
      WRITE(UNIT=KULOUT,FMT='('' NDLNPR= '',I1)') NDLNPR
      IF (LRUBC) THEN 
        WRITE(UNIT=KULOUT,FMT='('' RTEMRB= '',E10.4)') RTEMRB
        WRITE(UNIT=KULOUT,FMT='('' SITRUB= '',E10.4)') SITRUB
        WRITE(UNIT=KULOUT,FMT='('' SIPRUB= '',E10.4)') SIPRUB
      ENDIF

!     ------------------------------------------------------------------

!*       4.    INITIALIZE SEMI-IMPLICIT AND VERTICAL NORMAL MODES.
!              ---------------------------------------------------

      IF(NFLEVG.GT.1) THEN

!*       4.1   INITIALIZE SEMI-IMPLICIT COMPUTATION.

        DO JLON=1,JPLL
          ZPRES(JLON,NFLEVG)=SIPR
        ENDDO

        CALL GPPREH(JPLL,JPLL,JPLL,NFLEVG,VAH,VBH,ZPRES)
        CALL GPXYB(JPLL,JPLL,JPLL,NFLEVG,VDELB,VC,
     &   ZPRES,ZDELP,ZRDELP,ZLNPR,ZALPH,ZRTGR,ZRPRE,ZRPP)
        CALL GPPREF(JPLL,JPLL,JPLL,NFLEVG,VAH,VBH,ZALPH,ZPRES,ZPRESF)

        DO JLEV=1,NFLEVG
          SIDELP(JLEV)=ZDELP(1,JLEV)
          SIRDEL(JLEV)=ZRDELP(1,JLEV)
          SILNPR(JLEV)=ZLNPR(1,JLEV)
          SIALPH(JLEV)=ZALPH(1,JLEV)
          SITLAH(JLEV)=ZPRES(1,JLEV)
        ENDDO 
        IF (LFPART2) THEN
          SITLAF(:)=1.
          SIDPHI(:)=1.
        ELSE
          DO JLEV=1,NFLEVG
            SITLAF(JLEV)=ZDELP(1,JLEV)/ZLNPR(1,JLEV)
            SIDPHI(JLEV)=RD*SITR*ZLNPR(1,JLEV)
          ENDDO
        ENDIF
        DO J=1,NFLEVG
          WRITE(UNIT=KULOUT,FMT='('' JLEV = '',I3.3,
     &     '' SITLAF = '',E14.8,'' SIDPHI = '',E14.8)') 
     &     J,SITLAF(J),SIDPHI(J)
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
        IF(IER.NE.0)THEN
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
          ZSUM = 0.0
          DO JJ=1,NFLEVG
            IF (NORMV.EQ.0) ZSUM=ZSUM+SIMO(JJ,J)*SIMO(JJ,J)
            IF (NORMV.EQ.1) ZSUM=ZSUM+SIMO(JJ,J)*SIMO(JJ,J)*SIDELP(JJ)
          ENDDO
          IF (NORMV.EQ.1) ZSUM = ZSUM/SIPR/VNORM
          ZSUM = SQRT(ZSUM)
          DO JJ=1,NFLEVG
            SIMO(JJ,J) = SIMO(JJ,J)/ZSUM
          ENDDO
        ENDDO

!        4.6   CHECK SIGNS OF VERTICAL MODES

        DO J=1,NFLEVG
          ISIGN = +1
          IF (SIMO(NFLEVG,J).LT.0.0) ISIGN = -ISIGN
          IF (ISIGN.EQ.-1) THEN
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

        ZEPS=100.0*TINY(1.0)
        CALL MINV(ZMO,NFLEVG,NFLEVG,ZWORK,ZDET,ZEPS,0,1)
        DO JL1=1,NFLEVG
          DO JL2=1,NFLEVG
            SIMI(JL1,JL2) = ZMO(JL1,JL2)
          ENDDO
        ENDDO

!*       4.8   PRINT OUT INFORMATION ON VERTICAL MODES

        IF (LCONMO) THEN
          WRITE(KULOUT,481) SITR,SIPR,
     &     (J,VAH(J-1),VBH(J-1),SIVP(J),J=1,NFLEVG)
 481      FORMAT('1VERTICAL MODES FOR SITR=',F6.1,' K;   SIPR=',F8.0,
     &     ' PA'///,' VERTICAL RESOLUTION         A(K)            B(K)',
     &     26X,'EIGENVALUES '/
     &     (20X,I4,G13.5,4X,G13.5,18X,G13.5))
          WRITE(KULOUT,482) ZTES
 482      FORMAT(///'0LARGEST IMAGINARY PART OF EIGENVALUES:',G13.5)
          IF (ZTES.NE.0.) THEN
            WRITE(UNIT=KULOUT,FMT='('' IMAGINARY PARTS OF 
     &       EIGENVALUES'')')
            WRITE(KULOUT,FMT='(14(1X,E8.2))')(ZFI(NFLEVG+1-J),J=1,
     &       NFLEVG)
          ENDIF
        ENDIF

!*       4.9   SOLVE INVERSE HELMOTZ EQUATION IF LSIDG=.T.

        IF (LSIDG) THEN
          SITIME=-1.
          CALL SUHEG
        ENDIF

      ELSE

        SIVP(1)=REFGEO

        IF (LSIDG) THEN
          SITIME=-1.
          CALL SUHEG
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

!*       5.    INITIALIZE HORIZONTAL DIFFUSION.
!              --------------------------------

      IF (NOPGMR.EQ.2) THEN

        CALL SUXDHV(REXPDHU,FRANDH,KULOUT,ZNEXPDHV)

        IF (RSTRETE.EQ.-999.) THEN
!           RSTRETE has not been modified in NAMDYN and has to be
!           recomputed in routine SUGMRA.
          ZSTRETEN=0.9*RSTRET
          ZSTRETEX=RSTRET
        ELSEIF ((RSTRETE.LT.1.).OR.(RSTRETE.GT.(2.*RSTRET))) THEN
!           RSTRETE has been modified in NAMDYN but has an absurd value.
!           It has to be recomputed in routine SUGMRA.
          ZSTRETEN=0.9*RSTRET
          ZSTRETEX=RSTRET
        ELSEIF ((RSTRETE.GE.1.).AND.(RSTRETE.LE.(2.*RSTRET))
     &   .AND.(RSTRETE.NE.RSTRET)
     &   .AND.((RSTRET.EQ.1.).OR.(ZNEXPDHV.EQ.2.))) THEN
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
        CALL SUGMRA(RSTRET,ZSTRETEN,ZSTRETEX,ZNEXPDHV,NDGL,RMU(1),RW(1)
     &   ,100,KULOUT,ZDGMRPC,RSTRETE)

        CALL SUGMRD(RSTRET,RSTRETE,ZDGMRPC,ZNEXPDHV,NDGL,RMU(1)
     &   ,KULOUT,ZGMRA0,ZGMRA1,ZGMRA2)

        WRITE (KULOUT,'(A,A)') ' SUDYN: CALL TO SUGMRE TO ',
     &   'INITIALIZE COEFFICIENTS FOR SPECTRAL MULT. BY GM**R.'
        WRITE (KULOUT,'(A)')
     &   '  USED BY UNIFIED HORIZONTAL DIFFUSION SCHEME IF NOPGMR=2.'

        CALL SUGMRE(KULOUT,NSMAX,ZGMRA0,ZGMRA1,ZGMRA2,NSE0
     &   ,GMR(1,1),GMR(1,2),GMR(1,3))

      ENDIF

      CALL SUHDF

      IF (NOPGMR.EQ.2) THEN
        HDUTIME=-1.
        CALL SUHDU
      ENDIF

      IF (NOPGMR.EQ.4) THEN
        HDUTIME=-1.
        CALL SUFGPHD
      ENDIF

!     ------------------------------------------------------------------

!*    6.0   CALCULATE INVERSE OF THE B MATRIX.
!           ----------------------------------

      IF((NCONF/100==1).AND.(.NOT.LSIMOB).AND.(.NOT.LSTABAL)
     &                 .AND.(.NOT.LJBENER)) THEN
        DO JL1=1,NFLEVG
          DO JL2=1,NFLEVG
            SIBI(JL1,JL2) = SIB(JL1,JL2)
          ENDDO
        ENDDO

        ZEPS=100.0*TINY(1.0)
        CALL MINV(SIBI,NFLEVG,NFLEVG,ZWORK,ZDET,ZEPS,0,1)
      ENDIF
!     ------------------------------------------------------------------
!                                                     -1
!*       7.0   COMPUTES SIRUB, THE KERNEL OF -SIGAM->B  -SITNU->
!              -------------------------------------------------

      IF((NCONF/100==1).AND.(.NOT.LSIMOB).AND.(.NOT.LSTABAL)
     &   .AND.(.NOT.LJBENER).AND.(NFLEVG>1).AND.(.NOT.LMCC01)) THEN

        DO JX=0,NFLEVG
          DO JY=0,NFLEVG
            ZL(JX,JY)=1.-MIN(ABS(REAL(JX-JY)),1.)
          ENDDO
        ENDDO
!        * Computes transpose of L
!          since surface pressure has to be contiguous in memory.
        CALL SIGAM(NFLEVG+1,1,ZD(0,1),ZL(0,1),ZL(0,0),NFLEVG+1)
        CALL MXMAOP(SIBI,1,NFLEVG,ZD(0,1),NFLEVG+1,1,ZDD(0,1),
     &   NFLEVG+1,1,NFLEVG,NFLEVG,NFLEVG+1)
        CALL SITNU(NFLEVG+1,1,ZDD(0,1),ZTL(0,1),ZTL(0,0),NFLEVG+1)
        DO JX=0,NFLEVG
          DO JY=0,NFLEVG
            ZL(JX,JY)=ZTL(JY,JX)
          ENDDO
        ENDDO
        CALL EIGSOL(NFLEVG+1,NFLEVG+1,ZL,ZAR,ZAI,1,ZTL,IWO,ZWO,IER)
        IF(IER.NE.0)THEN
          CALL ABOR1('ABORT IN SUDYN AFTER CALL TO RG FOR L')
        ENDIF
!        * Find the eigen-value close to 0.
        ZEPS=SQRT(EPSILON(1.0))
        I0=0
        DO JX=0,NFLEVG
          IF(ABS(ZAR(JX)).LE.ZEPS) I0=JX
        ENDDO 
!        * Check that the other eigen-values are close to 1.
        DO JX=0,NFLEVG
          IF(ABS(ZAR(JX)-1.).GT.ZEPS.AND.JX.NE.I0) THEN
            WRITE(UNIT=KULOUT,FMT='('' ERROR IN SUDYN, L '',I6,E20.14)')
     &            JX,ZAR(JX)
          ENDIF
        ENDDO
        CALL SISCAL(1,NFLEVG,ZTL(1,I0),ZTL(0,I0)
     &   ,ZTL(1,I0),ZTL(0,I0),ZZS,1)
        DO JX=0,NFLEVG
          SIRUB(JX)=ZTL(JX,I0)/SQRT(ZZS)
        ENDDO

!        FIX THE SIGNS OF THE EIGENVECTORS
        IF (SIRUB(NFLEVG).LT.0.) THEN
          DO JX=0,NFLEVG
            SIRUB(JX)=-SIRUB(JX)
          ENDDO
        ENDIF
        WRITE(UNIT=KULOUT,FMT='('' SIRUB, PS '',E13.7)')SIRUB(0)
        WRITE(UNIT=KULOUT,FMT='('' SIRUB, T  '',10(1X,E10.4))')
     &   (SIRUB(JX),JX=1,NFLEVG)

!        DEFINE THE LAPLACIAN MATRIX  (S)
        DO J1=1,NFLEVG-2
          DO J2=1,NFLEVG
            ZC = (SIDELP(J1+2)-SIDELP(J1))/
     &       (SIDELP(J1+2)+2.*SIDELP(J1+1)+SIDELP(J1))
            ZS(J1,J2) = 0.
            IF(J2.EQ.J1)   ZS(J1,J2)= 1.+ZC
            IF(J2.EQ.J1+1) ZS(J1,J2)=-2.
            IF(J2.EQ.J1+2) ZS(J1,J2)= 1.-ZC
          ENDDO
        ENDDO
!                            t
!        COMPUTE THE MATRIX S S  (S2ETA)
        CALL MXMAOP(ZS,NFLEVG-2,1,ZS,1,NFLEVG-2,
     &   ZMO,1,NFLEVG,NFLEVG,NFLEVG-2,NFLEVG)
!                             t
!        COMPUTE THE VECTOR (S S).SIRUB
        DO J2=1,NFLEVG
          S2ETA(J2)=0.
          DO J1=1,NFLEVG
            S2ETA(J2)=S2ETA(J2)+ZMO(J2,J1)*SIRUB(J1)
          ENDDO
        ENDDO
!                                t  t
!        COMPUTE THE LENGTH SIRUB.(S S).SIRUB
        ZLSSL=0.
        DO J1=1,NFLEVG
          ZLSSL=ZLSSL+SIRUB(J1)*S2ETA(J1)
        ENDDO

!        DIVIDE S2ETA BY THE ABOVE LENGTH
        DO J1=1,NFLEVG
          S2ETA(J1)=S2ETA(J1)/ZLSSL
        ENDDO

      ENDIF

!     ------------------------------------------------------------------

 9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)     
      RETURN
      END SUBROUTINE SUDYN
