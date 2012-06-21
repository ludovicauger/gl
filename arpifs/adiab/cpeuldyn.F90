SUBROUTINE CPEULDYN( &
 ! --- INPUT ------------------------------------------------------------------
 & CDCONF,LDVERCOR,&
 & KPROMVC,KPROMA,KSTART,KPROF,PDT,&
 & PUT0,PVT0,PTT0,PGFL,PVORT0,PDIVT0,PTSOL,PQSOL,&
 & PUT0L,PVT0L,PTT0L,PSPT0L,&
 & PTT0M,PSPT0M,&
 & PSPDT0,PSVDT0,&
 & PSPDT0L,PSPDT0M,PSVDT0L,PSVDT0M,&
 & PUT9,PVT9,&
 & PDIVT9,PSPDT9,PSVDT9,PSVDAUXT9,&
 & PTT9L,PSPT9L,PSPDT9L,PTT9M,PSPT9M,PSPDT9M,&
 & PSVDAUXT0,PSVDAUXT0L,PSVDAUXT0M,&
 & PGNORDL,PGNORDM,&
 & PRCORI,PRCORIC,PGM,PRATATH,PRATATX,PSDVBC,PKENE,PEVEL,PVVEL,&
 & PSGRTL,PSGRTM,&
 & PVCASRSF,PVCASRSH,PVCWF,&
 & PRES0,PRDELP,PKAP,&
 & PTNDPD,PTNDVD,P3DIVG,PD3Y9,&
 ! --- INPUT/OUTPUT -----------------------------------------------------------
 & PD3Y0,&
 & PUT1,PVT1,PTT1,PGFLT1,PSPDT1,PSVDT1,PSPT1,&
 & PUNLT9   , PVNLT9   , PTNLT9  ,&
 & PSPDNLT9 , PSVDNLT9 , PSPNLT9 ,&
 & PCUNLT9  , PCVNLT9  , PCTNLT9 ,&
 & PCSPDNLT9, PCSVDNLT9, PCSPNLT9,&
 & PD3YNLT9 , PCD3YNLT9, &
 & PURHS    , PVRHS    , PTRHS   ,&
 & PSPDRHS  , PSVDRHS  , PSPRHS  ,&
 & PGFLPC   ,&
 ! --- OUTPUT -----------------------------------------------------------------
 & PSVDAUXT1,&
 & PUSIC,PVSIC,PTSIC,PSPSIC,PSPDSIC,PSVDSIC,&
 ! --- INPUT-TEST -------------------------------------------------------------
 & CDLOCK)  

!**** *CPEULDYN* - dynamic grid point calculations for Eulerian advection.

!     Purpose.
!     --------
!           Dynamic non-linear computations in grid-point space 
!           for Eulerian advection scheme, for both hydrostatic
!           and NH models.

!**   Interface.
!     ----------
!        *CALL* *CPEULDYN(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          CDCONF      - "stepo" configuration for grid-point calculations.
!          KPROMVC     - cf. KPROMA but for arrays used only for LVERCOR=T.
!          KPROMA      - horizontal dimension.
!          KSTART      - first element of work.
!          KPROF       - depth of work.
!          PDT         - SL2TL or first timestep: timestep;
!                        otherwise 2*timestep.
!          PUT0        - U-component of the wind at t.
!          PVT0        - V-component of the wind at t.
!          PTT0        - temperature at t.
!          PGFL        - GFL variables at t.
!          PVORT0      - vorticity at t.
!          PDIVT0      - divergence at t.
!          PTSOL       - surface temperature.
!          PQSOL       - surface specific humidity.
!          PUT0L       - zonal derivative of U-wind at t.
!          PVT0L       - zonal derivative of V-wind at t.
!          PTT0L       - zonal derivative of T at t.
!          PSPT0L      - zonal derivative of ps/ln(ps) at t.
!          PTT0M       - meridian derivative of T at t.
!          PSPT0M      - meridian derivative of ps/ln(ps) at t.
!          PSPDT0      - pressure departure at t.
!          PSVDT0      - vertical divergence at t.
!          PSPDT0L     - zonal derivative of Pcha at t.
!          PSPDT0M     - meridian derivative of Pcha at t.
!          PSVDT0L     - zonal derivative of dcha at t.
!          PSVDT0M     - meridian derivative of dcha at t.
!          PUT9        - U-wind at t-dt.
!          PVT9        - V-wind at t-dt.
!          PDIVT9      - divergence at t-dt.
!          PSPDT9      - pressure departure at t-dt.
!          PSVDT9      - vertical divergence at t-dt.
!          PSVDAUXT9   - auxiliary var. for vert.div. at t-dt (NVDVAR=4).
!          PTT9L       - zonal derivative of the t-dt temperature.
!          PSPT9L      - zonal derivative of the pressure
!                        prognostic variable at t-dt (ps or ln(ps)).
!          PSPDT9L     - zonal derivative of the t-dt pressure departure.
!          PTT9M       - meridian derivative of the t-dt temperature.
!          PSPT9M      - meridian derivative of the pressure
!                        prognostic variable at t-dt (ps or ln(ps)).
!          PSPDT9M     - meridional derivative of the t-dt pressure departure.
!          PSVDAUXT0   - auxiliary var. for NVDVAR=4 time t
!          PSVDAUXT0L  - zonal der of auxiliary var. for NVDVAR=4 time t
!          PSVDAUXT0M  - merid der of auxiliary var. for NVDVAR=4 time t
!          PGNORDL     - zonal component ("Gnordl") of the unit vector
!                        directed towards the true North pole.
!          PGNORDM     - meridian component ("Gnordm") of the unit vector
!                        directed towards the true North pole.
!          PRCORI      - Coriolis parameter 2.OMEGA .
!          PRCORIC     - 2 Omega cos(theta).
!          PGM         - mapping factor.
!          PRATATH     - curvature term Cy = dm/dy (used when plane).
!          PRATATX     - curvature term Cx = dm/dx (used when plane).
!          PSDVBC      - vertical integral of divergence which appears in the
!                        RHS of continuity equation, including the "lrubc" and 
!                        "delta m=1" contribution of (ETADOT DP/DETA).
!          PKENE       - kinetic energy.
!          PEVEL       - ETADOT dP/dETA at t.
!          PVVEL       - "omega/prehyd" a t.
!          PSGRTL      - zonal component of the pressure force
!                        (grad(phi)+RT grad(p)).
!          PSGRTM      - meridian component of the pressure force.
!          PVCASRSF    - "a/rs" on layers at t.
!          PVCASRSH    - "a/rs" on interlayers at t.
!          PVCWF       - pseudo-vertical velocity "W = Drs/Dt" on layers at t.
!          PRES0       - pressure on an interlayer at t.
!          PRDELP      - 1/(pressure depth of layers) at t.
!          PKAP        - R/CP at t.
!          PTNDPD      - [D(pressure departure variable)/Dt]_adiab
!          PTNDVD      - [D(vertical divergence variable)/Dt]_adiab
!          P3DIVG      - D3 at t.
!          PD3Y9       - term 'Y' at t-dt.

!        INPUT/OUTPUT:
!          PD3Y0       - term 'Y' at t. (contains Xterm)
!          PUT1        - t+dt term for the U-wind equation.
!                        (as input contains the non lagged physics).
!          PVT1        - t+dt term for the V-wind equation.
!                        (as input contains the non lagged physics).
!          PTT1        - t+dt term for the temperature equation.
!                        (as input contains the non lagged physics).
!          PGFLT1      - t+dt term for GFL
!                        (as input contains the non lagged physics).
!          PSPDT1      - t+dt term for the pressure departure equation.
!                        (as input contains the non lagged physics).
!          PSVDT1      - t+dt term for the vertical divergence equation.
!                        (as input contains the non lagged physics).
!          PSPT1       - t+dt term for the continuity equation.
!                        (as input contains the non lagged physics).
!          P[X]NLT9    - on input contains nonlinear residual
!                        t-dt after first part of asseline filter 
!                      - on output contanis nonlinear residual t
!                        after first part of asseline filter
!                        Auxiliary quantity to compute nonlinear
!                        residual at time instant t-dt with Asseline filter
!          PC[X]NLT9   - on output contains nl. residual
!                        t-dt after second part of asseline filter 
!          PD3YNLT9    - on input contains X term time t after first part
!                        of asseline filter
!                      - on output contanis nonlinear residual t after first
!                        part of asseline filter
!                        Quantity used only for NVDVAR=4 and ND4SYS=5.
!          PCD3YNLT9   - on output contains nonlinear residual t-dt after
!                        second part of asseline filter
!                        Quantity used only for NVDVAR=4 and ND4SYS=5.
!          P[X]RHS     - quantities used to tranfer RHS
!                        between predictor and corrector 
!          PGFLPC      - storage array for GFL for LPC_FULL.

!        OUTPUT:
!          PSVDAUXT1   - t+dt term for auxiliary variable d3 (NVDVAR=4).
!          PUSIC       - SI correction for U-wind equation.
!          PVSIC       - SI correction for V-wind equation.
!          PTSIC       - SI correction for temperature equation.
!          PSPSIC      - SI correction for continuity equation.
!          PSPDSIC     - SI correction for "Pcha" equation.
!          PSVDSIC     - SI correction for "dcha" equation.

!        INPUT-TEST:
!          CDLOCK      - contains the name of the current subroutine;
!                        is used to check the number of dummy arguments.

!        Implicit arguments : none.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*  (CPDYN)
!        Radmila Bubnova *GMAP/COMPAS - stage MRE*   (GNHDYN)

! Modifications
! -------------
!   Original : 93-05-05
!   March-2005 J. Vivoda - Eulerian Iterative Schemes 
!                        - merge of CPDYN and GNHDYN -> CPEULDYN
!------------------------------------------------------------------
! End Modifications
!------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   
USE YOMCST   , ONLY : RG       ,RD       ,RCPD     ,RCVD     ,RETV,&
 & RA
USE YOMCT0   , ONLY : LSPRT    ,LPC_OLD  ,LPC_FULL ,LNHDYN   ,LRFRIC
USE YOMDYN   , ONLY : BETADT   ,SITR     ,SITRA    ,NCURRENT_ITER,&
 & LIMPF   ,LSIDG    ,RKRF
USE YOMGEM   , ONLY : RSTRET   ,VETAH
USE YOMCVER  , ONLY : LVERTFE
USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY
USE YOMPHY   , ONLY : NDPSFI   ,LMPHYS
USE YOMDYNA  , ONLY : NVDVAR   ,ND4SYS
USE YOMVX    , ONLY : VCFL
USE YOM_YGFL , ONLY : YGFL     ,YGFLC    ,YQ       , YL      , YI,&
 & YR       ,YS       ,YG   
USE YOMCT3   , ONLY : NSTEP

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMVC 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
LOGICAL           ,INTENT(IN)    :: LDVERCOR
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL(KPROMA,NFLEVG,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVORT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSOL(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQSOL(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0L(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0L(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0L(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT0L(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0M(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT0M(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT0L(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT0M(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDT0L(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDT0M(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT9(KPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDAUXT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT9L(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT9L(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT9L(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT9M(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT9M(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT9M(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDAUXT0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDAUXT0L(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDAUXT0M(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDM(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORI(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORIC(KPROMA)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRATATH(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRATATX(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSDVBC(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKENE(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVEL(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVVEL(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRTL(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRTM(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCASRSF(KPROMVC,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCASRSH(KPROMVC,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCWF(KPROMVC,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRES0(KPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAP(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTNDPD(KPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTNDVD(KPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: P3DIVG(KPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PD3Y9(KPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PD3Y0(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLT1(KPROMA,NFLEVG,YGFL%NDIM1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSVDT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT1(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUNLT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVNLT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTNLT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDNLT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSVDNLT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPNLT9(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCUNLT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCVNLT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCTNLT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCSPDNLT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCSVDNLT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCSPNLT9(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PD3YNLT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCD3YNLT9(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PURHS(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVRHS(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTRHS(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDRHS(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSVDRHS(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPRHS(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLPC(KPROMA,NFLEVG,YGFL%NDIMPC) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSVDAUXT1(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUSIC(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVSIC(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTSIC(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPSIC(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPDSIC(KPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSVDSIC(KPROMA,NFLEVG) 
CHARACTER(LEN=8)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZR0   (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSID  (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSIDL (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSIDM (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSIPR (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSIPR9(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSIPRL(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSIPRM(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSISP (KPROMA)
REAL(KIND=JPRB) :: ZSISPL(KPROMA)
REAL(KIND=JPRB) :: ZSISPM(KPROMA)
REAL(KIND=JPRB) :: ZSIT  (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSITL (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSITM (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSIVD (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZTT0L (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZTT0M (KPROMA,NFLEVG)

INTEGER(KIND=JPIM) :: IPROFS, JLEV, JROF,JGFL

REAL(KIND=JPRB) :: ZBDT, ZCPCV(KPROMA), ZDIM, ZED, ZRCV(KPROMA)
REAL(KIND=JPRB) :: ZUADV (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZVADV (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZTADV (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSPDADV (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZSVDADV (KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZUM(KPROMA,NFLEVG) 
REAL(KIND=JPRB) :: ZVM(KPROMA,NFLEVG) 
REAL(KIND=JPRB) :: ZTM(KPROMA,NFLEVG) 
REAL(KIND=JPRB) :: ZSPDM(KPROMA,NFLEVG) 
REAL(KIND=JPRB) :: ZSVDM(KPROMA,NFLEVG) 
REAL(KIND=JPRB) :: ZSPM(KPROMA) 
REAL(KIND=JPRB) :: ZURES0(KPROMA,NFLEVG) 
REAL(KIND=JPRB) :: ZVRES0(KPROMA,NFLEVG) 
REAL(KIND=JPRB) :: ZTRES0(KPROMA,NFLEVG) 
REAL(KIND=JPRB) :: ZSPDRES0(KPROMA,NFLEVG) 
REAL(KIND=JPRB) :: ZSVDRES0(KPROMA,NFLEVG) 
REAL(KIND=JPRB) :: ZSPRES0(KPROMA) 
REAL(KIND=JPRB) :: ZUSI0(KPROMA,NFLEVG) 
REAL(KIND=JPRB) :: ZVSI0(KPROMA,NFLEVG) 
REAL(KIND=JPRB) :: ZTSI0(KPROMA,NFLEVG) 
REAL(KIND=JPRB) :: ZSPDSI0(KPROMA,NFLEVG) 
REAL(KIND=JPRB) :: ZSVDSI0(KPROMA,NFLEVG) 
REAL(KIND=JPRB) :: ZSPSI0(KPROMA) 
REAL(KIND=JPRB) :: ZX9(KPROMA) 

REAL(KIND=JPRB) :: ZDUDE(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZDVDE(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZDTDE(KPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZDGFDE(KPROMA,NFLEVG,YGFL%NUMFLDS)

REAL(KIND=JPRB) :: ZFM, ZFTEND, ZUSA, ZDT, ZEPS, ZEVEL

LOGICAL         :: LLDPSFI

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "gprcp.intfb.h"
#include "gptf1pc.intfb.h"
#include "gptf2pc.intfb.h"
#include "seve.intfb.h"
#include "sidd.intfb.h"
#include "siptp.intfb.h"
#include "sigam.intfb.h"
#include "sitnu.intfb.h"
#include "verder.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPEULDYN',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!      CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'CPEULDYN') CALL ABOR1('CPEULDYN: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    INITIALISATION OF AUX QUANTITIES
!              --------------------------------

! ZFM = factor to apply on quantities to have always in buffer dt*M resp. dt*L
!       independently of time step
! ZFTEND = factor to apply in order to get correct tendency for first time step
IF( NSTEP<= 0 )THEN
  ZFM = 1.0_JPRB
  ZFTEND = 0.5_JPRB
ELSE
  ZFM = 0.5_JPRB
  ZFTEND = 1.0_JPRB
ENDIF

! put advective buffers to 0
ZUADV = 0.0_JPRB
ZVADV = 0.0_JPRB
ZTADV = 0.0_JPRB
IF(LNHDYN)THEN
  ZSPDADV = 0.0_JPRB
  ZSVDADV = 0.0_JPRB
ENDIF

! dimension for calls to SI routines
IPROFS=KPROF-KSTART+1

ZUSA=1.0_JPRB/RA

!     ------------------------------------------------------------------

!*       2.    VERTICAL ADVECTION.
!              -------------------
!     Due to stability reasons advection is evaluated 
!     at time t in predictor and corrector as well.
!     For advection we use notation A(t) in this routine.
!     A(t) is computed during predictor (SI step) and
!     than stored in GMV structure (PXRHS arrays in this routine)

IF(LVERTFE) THEN
  ! * VCFL is computed at full levels.
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZED=PDT*0.5_JPRB*PEVEL(JROF,JLEV)
      VCFL(JLEV)=MAX(VCFL(JLEV),ABS(ZED*PRDELP(JROF,JLEV)))
    ENDDO
  ENDDO
ELSE
  ! * VCFL seems to be computed at half levels (other than the top and the
  !   surface). This code has to be checked.
  DO JLEV=1,NFLEVG-1
    DO JROF=KSTART,KPROF
      ZED=PDT*0.5_JPRB*PEVEL(JROF,JLEV)
      VCFL(JLEV)=MAX(VCFL(JLEV),ABS(ZED*PRDELP(JROF,JLEV)))
    ENDDO
  ENDDO
ENDIF

IF( NCURRENT_ITER == 0 )THEN

  ! * GMV variables:

  IF(LVERTFE) THEN

    ! * In this case the vertical advection of a variable X is discretized
    !   as follows:
    !   [etadot (dX/d eta)]_l = [etadot (d prehyd/d eta)]_l
    !    * [Delta eta]_l * [1/[Delta prehyd]_l] * [dX/d eta]_l,
    !   where [dX/d eta]_l is computed on the full level number "l"
    !   from [X]_l by calling the routine VERDER.

    ! * remark KY: ZEPS can be replaced by a tunable variable in NAMDYN
    !   and YOMDYN or YOMCVER.
    ZEPS=0.25_JPRB

    ! * One first computes [dX/d eta]_l (in array ZD[X]DE):
    CALL VERDER(KPROMA,KSTART,KPROF,NFLEVG,PUT0,ZDUDE)
    CALL VERDER(KPROMA,KSTART,KPROF,NFLEVG,PVT0,ZDVDE)
    CALL VERDER(KPROMA,KSTART,KPROF,NFLEVG,PTT0,ZDTDE)

    ! * One computes then the vertical advection, with a vertical filter
    !   on [etadot (d prehyd/d eta)]_l in the high atmosphere.
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        ! * remark KY: it is cleaner to replace this unclean condition
        !   "JLEV > 1 .AND. JLEV < 20" by a condition on the standard
        !   atmosphere pressure:
        !   "STPRE(JLEV) < (a threshold defined in NAMDYN/YOMDYN or YOMCVER)"
        !   because what we want is to apply this filter in the high atmosphere.
        IF(JLEV > 1 .AND. JLEV < 20) THEN
          ZEVEL=(1._JPRB-2*ZEPS)*PEVEL(JROF,JLEV)+ZEPS*(PEVEL(JROF,JLEV-1)+&
          & PEVEL(JROF,JLEV+1))
        ELSE
          ZEVEL=PEVEL(JROF,JLEV)
        ENDIF
        ZED=PDT*ZEVEL*(VETAH(JLEV)-VETAH(JLEV-1))*PRDELP(JROF,JLEV)
        ZUADV(JROF,JLEV)=ZUADV(JROF,JLEV)-ZED*ZDUDE(JROF,JLEV)
        ZVADV(JROF,JLEV)=ZVADV(JROF,JLEV)-ZED*ZDVDE(JROF,JLEV)
        ZTADV(JROF,JLEV)=ZTADV(JROF,JLEV)-ZED*ZDTDE(JROF,JLEV)
      ENDDO
    ENDDO

  ELSE

    DO JLEV=1,NFLEVG-1
      DO JROF=KSTART,KPROF
        ZED=PDT*0.5_JPRB*PEVEL(JROF,JLEV)
        ZUADV(JROF,JLEV  )=ZUADV(JROF,JLEV  )+&
         & (PUT0(JROF,JLEV  )-PUT0(JROF,JLEV+1))&
         & *ZED*PRDELP(JROF,JLEV  )  
        ZUADV(JROF,JLEV+1)=ZUADV(JROF,JLEV+1)+&
         & (PUT0(JROF,JLEV  )-PUT0(JROF,JLEV+1))&
         & *ZED*PRDELP(JROF,JLEV+1)  

        ZVADV(JROF,JLEV  )=ZVADV(JROF,JLEV  )+&
         & (PVT0(JROF,JLEV  )-PVT0(JROF,JLEV+1))&
         & *ZED*PRDELP(JROF,JLEV  )
        ZVADV(JROF,JLEV+1)=ZVADV(JROF,JLEV+1)+&
         & (PVT0(JROF,JLEV  )-PVT0(JROF,JLEV+1))&
         & *ZED*PRDELP(JROF,JLEV+1)

        ZTADV(JROF,JLEV  )=ZTADV(JROF,JLEV  )+&
         & (PTT0(JROF,JLEV  )-PTT0(JROF,JLEV+1))&
         & *ZED*PRDELP(JROF,JLEV  )  
        ZTADV(JROF,JLEV+1)=ZTADV(JROF,JLEV+1)+&
         & (PTT0(JROF,JLEV  )-PTT0(JROF,JLEV+1))&
         & *ZED*PRDELP(JROF,JLEV+1)  
      ENDDO
    ENDDO

  ENDIF

  IF(LNHDYN)THEN
    IF(LVERTFE) THEN
      ! * For vertical finite element scheme, not yet coded for NH variables,
      !   but the treatment is the same as for U,V,T.
      CALL ABOR1(' CPEULDYN: NH with LVERTFE not yet coded!')
    ELSE
      DO JLEV=1,NFLEVG-1
        DO JROF=KSTART,KPROF
          ZED=PDT*0.5_JPRB*PEVEL(JROF,JLEV)
          ZSPDADV(JROF,JLEV  )=ZSPDADV(JROF,JLEV  )+&
           & (PSPDT0(JROF,JLEV  )-PSPDT0(JROF,JLEV+1))&
           & *ZED*PRDELP(JROF,JLEV  )  
          ZSPDADV(JROF,JLEV+1)=ZSPDADV(JROF,JLEV+1)+&
           & (PSPDT0(JROF,JLEV  )-PSPDT0(JROF,JLEV+1))&
           & *ZED*PRDELP(JROF,JLEV+1)  
        ENDDO
      ENDDO
      IF( NVDVAR == 4 )THEN
        DO JLEV=1,NFLEVG-1
          DO JROF=KSTART,KPROF
            ZED=PDT*0.5_JPRB*PEVEL(JROF,JLEV)
            ZSVDADV(JROF,JLEV  )=ZSVDADV(JROF,JLEV  )+&
             & (PSVDAUXT0(JROF,JLEV  )-PSVDAUXT0(JROF,JLEV+1))&
             & *ZED*PRDELP(JROF,JLEV  )  
            ZSVDADV(JROF,JLEV+1)=ZSVDADV(JROF,JLEV+1)+&
             & (PSVDAUXT0(JROF,JLEV  )-PSVDAUXT0(JROF,JLEV+1))&
             & *ZED*PRDELP(JROF,JLEV+1)  
          ENDDO
        ENDDO
      ELSE
        DO JLEV=1,NFLEVG-1
          DO JROF=KSTART,KPROF
            ZED=PDT*0.5_JPRB*PEVEL(JROF,JLEV)
            ZSVDADV(JROF,JLEV  )=ZSVDADV(JROF,JLEV  )+&
             & (PSVDT0(JROF,JLEV  )-PSVDT0(JROF,JLEV+1))&
             & *ZED*PRDELP(JROF,JLEV  )  
            ZSVDADV(JROF,JLEV+1)=ZSVDADV(JROF,JLEV+1)+&
             & (PSVDT0(JROF,JLEV  )-PSVDT0(JROF,JLEV+1))&
             & *ZED*PRDELP(JROF,JLEV+1)  
          ENDDO
        ENDDO
      ENDIF
    ENDIF
  ENDIF

  ! * GFL variables:
  ! GFL quantities are scalars with no thermodynamics tendency terms
  ! Only dynamical process for them is advection (hor + ver). Advection 
  ! in 3TL ICI scheme is always evaluated at time instant t and therefore
  ! there is no need to iterate it here

  IF(LVERTFE) THEN

    ! * remark KY: ZEPS can be replaced by a tunable variable in NAMDYN
    !   and YOMDYN or YOMCVER.
    ZEPS=0.25_JPRB

    ! * One first computes [dX/d eta]_l (in array ZDGFDE):
    DO JGFL=1,YGFL%NUMFLDS
      IF(YGFLC(JGFL)%LADV) THEN
        CALL VERDER(KPROMA,KSTART,KPROF,NFLEVG,&
         & PGFL(1,1,YGFLC(JGFL)%MP),ZDGFDE(1,1,YGFLC(JGFL)%MP))
      ENDIF
    ENDDO

    ! * One computes then the vertical advection, with a vertical filter
    !   on [etadot (d prehyd/d eta)]_l in the high atmosphere.
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        ! * remark KY about the unclean condition "JLEV > 1 .AND. JLEV < 20"
        !   (cf. my comments for GMV variables).
        IF(JLEV > 1 .AND. JLEV < 20) THEN
          ZEVEL=(1._JPRB-2*ZEPS)*PEVEL(JROF,JLEV)+ZEPS*(PEVEL(JROF,JLEV-1)+&
          & PEVEL(JROF,JLEV+1))
        ELSE
          ZEVEL=PEVEL(JROF,JLEV)
        ENDIF
        ZED=PDT*ZEVEL*(VETAH(JLEV)-VETAH(JLEV-1))*PRDELP(JROF,JLEV)
        DO JGFL=1,YGFL%NUMFLDS
          IF(YGFLC(JGFL)%LADV) THEN
            PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)=&
             & PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)-&
             & ZED*ZDGFDE(JROF,JLEV,YGFLC(JGFL)%MP)
          ENDIF
        ENDDO
      ENDDO
    ENDDO

  ELSE

    DO JGFL=1,YGFL%NUMFLDS
      IF(YGFLC(JGFL)%LADV) THEN
        DO JLEV=1,NFLEVG-1
          DO JROF=KSTART,KPROF
            ZED=PDT*0.5_JPRB*PEVEL(JROF,JLEV)
            PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)=&
             & PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)+&
             & (PGFL(JROF,JLEV,YGFLC(JGFL)%MP)-&
             &  PGFL(JROF,JLEV+1,YGFLC(JGFL)%MP))&
             & *ZED*PRDELP(JROF,JLEV  )  
            PGFLT1(JROF,JLEV+1,YGFLC(JGFL)%MP1)=&
             & PGFLT1(JROF,JLEV+1,YGFLC(JGFL)%MP1)+&
             & (PGFL(JROF,JLEV,YGFLC(JGFL)%MP)-&
             &  PGFL(JROF,JLEV+1,YGFLC(JGFL)%MP))&
             & *ZED*PRDELP(JROF,JLEV+1)  
          ENDDO
        ENDDO
      ENDIF
    ENDDO

  ENDIF

  ! * Additional advection term at the bottom for case "delta m=1":

  LLDPSFI=((NDPSFI == 1).AND.(CDCONF /= 'E').AND.(CDCONF /= 'F') &
   & .AND.(LMPHYS.OR.LEPHYS).AND.(.NOT.LAGPHY))

  IF (LLDPSFI.AND.LVERTFE) THEN
    ! * This case is not yet coded.
    !   The good way to code this option is probably to:
    !   - take properly account of the "delta m=1" correction in
    !     [etadot d prehyd/d eta] at full levels (must be done in
    !     routine CPMVVPS but currently not yet coded for LVERTFE).
    !   - take properly account of the surface value of X
    !     (additionally to the upper air full level values of X),
    !     when computing [dX/deta]_(l=nflevg) in routine VERDER.
    CALL ABOR1(' CPEULDYN: LVERTFE with NDPSFI=1 not yet coded')
  ENDIF

  IF (LLDPSFI.AND.(.NOT.LVERTFE)) THEN

    ! * GMV variables:
    DO JROF=KSTART,KPROF
      ZED = PDT* PRDELP(JROF,NFLEVG)* PEVEL(JROF,NFLEVG)
      ! * U_surf and V_surf are currently assumed to be zero here
      !   (not consistent with what is done in routine GPUVS)
      !   Must be changed in the future, using the output of
      !   routine GPUVS.
      ZUADV(JROF,NFLEVG) =ZUADV(JROF,NFLEVG) + ZED* PUT0(JROF,NFLEVG)
      ZVADV(JROF,NFLEVG) =ZVADV(JROF,NFLEVG) + ZED* PVT0(JROF,NFLEVG)
      ! * T_surf is contained in array PTSOL.
      ZTADV(JROF,NFLEVG) =ZTADV(JROF,NFLEVG) -&
       & ZED* (PTSOL(JROF) - PTT0(JROF,NFLEVG))  
    ENDDO

    ! * GMV NH variables: for the time being quantities are
    !   assumed to be constant under the full layer l=L,
    !   so there is no additional vertical advection term.
    !   For the pressure departure variable, this assumption
    !   is consistent with what is coded in routine GNHPREH,
    !   but for the vertical divergence variable, this assumption
    !   may create inconsistencies with the lower boundary condition
    !   (gw)_surf = V_surf * grad(Phi_surf).

    ! * Specific humidity:
    DO JROF=KSTART,KPROF
      ZED = PDT* PRDELP(JROF,NFLEVG)* PEVEL(JROF,NFLEVG)
      ! * Q_surf is contained in array PQSOL.
      PGFLT1(JROF,NFLEVG,YQ%MP1) = PGFLT1(JROF,NFLEVG,YQ%MP1) -&
       & ZED* (PQSOL(JROF) - PGFL(JROF,NFLEVG,YQ%MP))   
    ENDDO

    ! * Other GFL variables: quantity is assumed to be zero at the surface.
    DO JGFL=1,YGFL%NUMFLDS
      IF(JGFL == YQ%MP) CYCLE
      IF(YGFLC(JGFL)%LADV) THEN
        DO JROF=KSTART,KPROF
          ZED = PDT* PRDELP(JROF,NFLEVG)* PEVEL(JROF,NFLEVG)
          PGFLT1(JROF,NFLEVG,YGFLC(JGFL)%MP1) = &
           & PGFLT1(JROF,NFLEVG,YGFLC(JGFL)%MP1)+&
           & ZED*PGFL(JROF,NFLEVG,YGFLC(JGFL)%MP)  
        ENDDO
      ENDIF
    ENDDO

  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       3.    CASE "LSPRT".
!              -------------

! * Convert gradients of 'TV' to gradients of T if necessary.
!   If no gradient of Q approximate (for EUL NMI)

! GLF here contains  
! qantities valid at time t    during predictor
! qantities valid at time t+dt during corrector

IF (LSPRT) THEN
  CALL GPRCP(KPROMA,KSTART,KPROF,NFLEVG,PGFL(1,1,YQ%MP),&
   & PGFL(1,1,YI%MP),PGFL(1,1,YL%MP),PGFL(1,1,YR%MP),&
   & PGFL(1,1,YS%MP),PGFL(1,1,YG%MP),ZSITL,ZR0,ZSITM) 
  ! (ZSITL and ZSITM used as scratch space)
  DO JLEV=1,NFLEVG
    IF(YQ%LCDERS) THEN
      DO JROF=KSTART,KPROF
        ZTT0L(JROF,JLEV)=RD*(PTT0L(JROF,JLEV)-RETV*PTT0(JROF,JLEV)&
         & *PGFL(JROF,JLEV,YQ%MPL))/ZR0(JROF,JLEV)  
        ZTT0M(JROF,JLEV)=RD*(PTT0M(JROF,JLEV)-RETV*PTT0(JROF,JLEV)&
         & *PGFL(JROF,JLEV,YQ%MPM))/ZR0(JROF,JLEV)  
      ENDDO
    ELSE
      DO JROF=KSTART,KPROF
        ZTT0L(JROF,JLEV)=RD*PTT0L(JROF,JLEV)/ZR0(JROF,JLEV)
        ZTT0M(JROF,JLEV)=RD*PTT0M(JROF,JLEV)/ZR0(JROF,JLEV)
      ENDDO
    ENDIF
  ENDDO
ELSE
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZTT0L(JROF,JLEV)=PTT0L(JROF,JLEV)
      ZTT0M(JROF,JLEV)=PTT0M(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------
!*       4.    HORIZONTAL ADVECTION.
!              ---------------------
!     Due to stability reasons advection is evaluated 
!     at time t in predictor and corrector as well.
!     For advection we use notation A(t) in this routine.
!     A(t) is computed during predictor (SI step) and
!     than stored in GMV structure (PXRHS arrays in this routine)

IF(NCURRENT_ITER==0)THEN 

  IF(LDVERCOR)THEN
     
    !JV this I have to check with Karim

    ! * GMV hydrostatic variables:
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF

        ZDT=PDT*PVCASRSF(JROF,JLEV)

        ZUADV(JROF,JLEV)=ZUADV(JROF,JLEV)&
         & +ZDT* (&
         &  PVORT0(JROF,JLEV)*PVT0(JROF,JLEV)&
         & -PVT0(JROF,JLEV)*PVT0L(JROF,JLEV)&
         & -PUT0(JROF,JLEV)*PUT0L(JROF,JLEV) )

        ZVADV(JROF,JLEV)=ZVADV(JROF,JLEV)&
         & +ZDT* (&
         & -PDIVT0(JROF,JLEV)*PVT0(JROF,JLEV)&
         & -PUT0(JROF,JLEV)*PVT0L(JROF,JLEV)&
         & +PVT0(JROF,JLEV)*PUT0L(JROF,JLEV) )

        ZTADV(JROF,JLEV)=ZTADV(JROF,JLEV)&
         & -ZDT*(ZTT0L(JROF,JLEV)*PUT0(JROF,JLEV)&
         & +ZTT0M(JROF,JLEV)*PVT0(JROF,JLEV))  
      ENDDO
    ENDDO

    ! * GMV non-hydrostatic variables:
    IF(LNHDYN)THEN
      CALL ABOR1("CPEULDYN: LVERCOR NOT CODED FOR NH DYNAMICS")
    ENDIF

    ! * GFL variables:
    DO JGFL=1,YGFL%NUMFLDS
      IF(YGFLC(JGFL)%LCDERS .AND. YGFLC(JGFL)%LADV) THEN
        DO JLEV=1,NFLEVG
          DO JROF=KSTART,KPROF
            ZDT=PDT*PVCASRSF(JROF,JLEV)
            PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)=&
             & PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)-ZDT* &
             & (PGFL(JROF,JLEV,YGFLC(JGFL)%MPL)*&
             &  PUT0(JROF,JLEV)&
             & +PGFL(JROF,JLEV,YGFLC(JGFL)%MPM)*&
             &  PVT0(JROF,JLEV))  
          ENDDO
        ENDDO
      ENDIF
    ENDDO

  ELSE !LDVERCOR

    ! * GMV hydrostatic variables:
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF

      ZUADV(JROF,JLEV)=ZUADV(JROF,JLEV)&
       & +PDT* (&
       &  PVORT0(JROF,JLEV)*PVT0(JROF,JLEV)&
       & -PVT0(JROF,JLEV)*PVT0L(JROF,JLEV)&
       & -PUT0(JROF,JLEV)*PUT0L(JROF,JLEV) )

      ZVADV(JROF,JLEV)=ZVADV(JROF,JLEV)&
       & +PDT* (&
       & -PDIVT0(JROF,JLEV)*PVT0(JROF,JLEV)&
       & -PUT0(JROF,JLEV)*PVT0L(JROF,JLEV)&
       & +PVT0(JROF,JLEV)*PUT0L(JROF,JLEV) )

      ZTADV(JROF,JLEV)=ZTADV(JROF,JLEV)&
       & -PDT*(ZTT0L(JROF,JLEV)*PUT0(JROF,JLEV)&
       & +ZTT0M(JROF,JLEV)*PVT0(JROF,JLEV))  

      ENDDO
    ENDDO

    ! * GMV non-hydrostatic variables:
    IF(LNHDYN)THEN
      DO JLEV=1,NFLEVG
        DO JROF=KSTART,KPROF
          ZSPDADV(JROF,JLEV)=ZSPDADV(JROF,JLEV)&
           & -PDT*(PSPDT0L(JROF,JLEV)*PUT0(JROF,JLEV)&
           & +PSPDT0M(JROF,JLEV)*PVT0(JROF,JLEV))  
        ENDDO
      ENDDO
      IF( NVDVAR == 4 )THEN 
        DO JLEV=1,NFLEVG
          DO JROF=KSTART,KPROF
            ZSVDADV(JROF,JLEV)=ZSVDADV(JROF,JLEV)&
             & -PDT*(PSVDAUXT0L(JROF,JLEV)*PUT0(JROF,JLEV)&
             & +PSVDAUXT0M(JROF,JLEV)*PVT0(JROF,JLEV))  
          ENDDO
        ENDDO
      ELSE
        DO JLEV=1,NFLEVG
          DO JROF=KSTART,KPROF
            ZSVDADV(JROF,JLEV)=ZSVDADV(JROF,JLEV)&
             & -PDT*(PSVDT0L(JROF,JLEV)*PUT0(JROF,JLEV)&
             & +PSVDT0M(JROF,JLEV)*PVT0(JROF,JLEV))  
          ENDDO
        ENDDO
      ENDIF
    ENDIF

    ! * GFL variables:
    DO JGFL=1,YGFL%NUMFLDS
      IF(YGFLC(JGFL)%LCDERS .AND. YGFLC(JGFL)%LADV) THEN
        DO JLEV=1,NFLEVG
          DO JROF=KSTART,KPROF
            PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)=&
             & PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)-PDT* &
             & (PGFL(JROF,JLEV,YGFLC(JGFL)%MPL)*&
             &  PUT0(JROF,JLEV)&
             & +PGFL(JROF,JLEV,YGFLC(JGFL)%MPM)*&
             &  PVT0(JROF,JLEV))  
          ENDDO
        ENDDO
      ENDIF
    ENDDO

  ENDIF !LDVERCOR

ENDIF

!     ------------------------------------------------------------------

!*       5.      SEMI-IMPLICIT CORRECTION
!              -----------------------------

!    Predictor:
!       SI-correction = dt (  L(t-dt) - 2*L(t) )  
!    Corrector:
!       SI-correction = dt (  - L(t+dt) )

!    SI correction is stored in PXSI arrays.
!              -----------------------------

ZBDT=0.0_JPRB
IF (CDCONF=='A'.OR.CDCONF == 'B'.OR.(LPC_FULL.AND.NCURRENT_ITER>0)) THEN
  ZBDT=BETADT
ELSEIF (CDCONF=='E'.OR.CDCONF=='F'.OR.CDCONF=='M') THEN
  ZBDT=0.0_JPRB
ENDIF

! * GMV variables:

IF( NCURRENT_ITER == 0 )THEN

  DO JLEV=1,NFLEVG
    IF (LSIDG) THEN
      DO JROF=KSTART,KPROF
        ZSID(JROF,JLEV)=PDIVT9(JROF,JLEV)-2.0_JPRB*PDIVT0(JROF,JLEV)
      ENDDO
    ELSE
      DO JROF=KSTART,KPROF
        ZSID(JROF,JLEV)=(PDIVT9(JROF,JLEV)-2.0_JPRB*PDIVT0(JROF,JLEV))&
         & *RSTRET*RSTRET/(PGM(JROF)*PGM(JROF))  
      ENDDO
    ENDIF
    DO JROF=KSTART,KPROF
      ZSITL(JROF,JLEV)=PTT9L(JROF,JLEV)-2.0_JPRB*PTT0L(JROF,JLEV)
      ZSITM(JROF,JLEV)=PTT9M(JROF,JLEV)-2.0_JPRB*PTT0M(JROF,JLEV)
    ENDDO
  ENDDO

  IF(LNHDYN)THEN
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        ZSIPR9(JROF,JLEV)=&
         & PSPDT9(JROF,JLEV)-2.0_JPRB*PSPDT0(JROF,JLEV)
        ZSIVD(JROF,JLEV)=&
         & PSVDT9(JROF,JLEV)-2.0_JPRB*PSVDT0(JROF,JLEV)
        ZSIPRL(JROF,JLEV)=&
         & PSPDT9L(JROF,JLEV)-2.0_JPRB*PSPDT0L(JROF,JLEV)
        ZSIPRM(JROF,JLEV)=&
         & PSPDT9M(JROF,JLEV)-2.0_JPRB*PSPDT0M(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF

ELSE

  DO JLEV=1,NFLEVG
    IF (LSIDG) THEN
      DO JROF=KSTART,KPROF
        ZSID(JROF,JLEV)=-PDIVT0(JROF,JLEV)
      ENDDO
    ELSE
      DO JROF=KSTART,KPROF
        ZSID(JROF,JLEV)=-PDIVT0(JROF,JLEV)&
         & *RSTRET*RSTRET/(PGM(JROF)*PGM(JROF))  
      ENDDO
    ENDIF
    DO JROF=KSTART,KPROF
      ZSITL(JROF,JLEV)=-PTT0L(JROF,JLEV)
      ZSITM(JROF,JLEV)=-PTT0M(JROF,JLEV)
    ENDDO
  ENDDO

  IF(LNHDYN)THEN
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        ZSIPR9(JROF,JLEV)=-PSPDT0(JROF,JLEV)
        ZSIVD(JROF,JLEV)=-PSVDT0(JROF,JLEV)
        ZSIPRL(JROF,JLEV)=-PSPDT0L(JROF,JLEV)
        ZSIPRM(JROF,JLEV)=-PSPDT0M(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF

ENDIF

! * Y term combination: Y+ first guess to enter iterations
IF( LNHDYN.AND.LPC_OLD )THEN
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      PD3Y0(JROF,JLEV)=&
       & 2.0_JPRB*PD3Y0(JROF,JLEV)-PD3Y9(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

! * GMVS variables:
IF( NCURRENT_ITER == 0 )THEN
  DO JROF=KSTART,KPROF
    ZSISPL(JROF)=PSPT9L(JROF)-2.0_JPRB*PSPT0L(JROF)
    ZSISPM(JROF)=PSPT9M(JROF)-2.0_JPRB*PSPT0M(JROF)
  ENDDO
ELSE
  DO JROF=KSTART,KPROF
    ZSISPL(JROF)=-PSPT0L(JROF)
    ZSISPM(JROF)=-PSPT0M(JROF)
  ENDDO
ENDIF


IF(LNHDYN)THEN

  CALL SIPTP(KPROMA,1,ZSID(KSTART,1),ZSIVD(KSTART,1),&
   & ZSIPR(KSTART,1),ZSIT(KSTART,1),ZSISP(KSTART),IPROFS)  
  CALL SIDD (KPROMA,1,ZSIDL(KSTART,1),ZSIVD(KSTART,1),&
   & ZSIPRL(KSTART,1),ZSITL(KSTART,1),ZSISPL(KSTART),IPROFS)  
  CALL SIDD (KPROMA,1,ZSIDM(KSTART,1),ZSIVD(KSTART,1),&
   & ZSIPRM(KSTART,1),ZSITM(KSTART,1),ZSISPM(KSTART),IPROFS)  
  CALL SEVE (KPROMA,1,ZSIPR9(KSTART,1),ZSIVD(KSTART,1),IPROFS)

ELSE

  CALL SITNU(KPROMA,1,ZSID(KSTART,1),ZSIT(KSTART,1),ZSISP(KSTART),IPROFS)
  CALL SIGAM(KPROMA,1,ZSIDL(KSTART,1),ZSITL(KSTART,1),ZSISPL(KSTART),IPROFS)
  CALL SIGAM(KPROMA,1,ZSIDM(KSTART,1),ZSITM(KSTART,1),ZSISPM(KSTART),IPROFS)

  IF(LIMPF)THEN
    IF(NCURRENT_ITER==0)THEN

      DO JLEV=1,NFLEVG
        DO JROF=KSTART,KPROF
          ZSIDL(JROF,JLEV)=ZSIDL(JROF,JLEV) &
           & -PRCORI(JROF)*(PVT9(JROF,JLEV)-2.0_JPRB*PVT0(JROF,JLEV))  
          ZSIDM(JROF,JLEV)=ZSIDM(JROF,JLEV) &
           & +PRCORI(JROF)*(PUT9(JROF,JLEV)-2.0_JPRB*PUT0(JROF,JLEV))  
        ENDDO
      ENDDO

    ELSE

      !JV PC_FULL LIMPF NOT VALIDATED

      DO JLEV=1,NFLEVG
        DO JROF=KSTART,KPROF
          ZSIDL(JROF,JLEV)=ZSIDL(JROF,JLEV) &
           & -PRCORI(JROF)*(-PVT0(JROF,JLEV))  
          ZSIDM(JROF,JLEV)=ZSIDM(JROF,JLEV) &
           & +PRCORI(JROF)*(-PUT0(JROF,JLEV))  
        ENDDO
      ENDDO

    ENDIF
  ENDIF

ENDIF

DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    PUSIC(JROF,JLEV)=-ZBDT*ZSIDL(JROF,JLEV)*PDT*ZFM
    PVSIC(JROF,JLEV)=-ZBDT*ZSIDM(JROF,JLEV)*PDT*ZFM
    PTSIC(JROF,JLEV)=-ZBDT*ZSIT(JROF,JLEV)*PDT*ZFM
  ENDDO
ENDDO

IF(LNHDYN)THEN
  ZDIM = RG*RG/(RD*SITRA)
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      PSPDSIC(JROF,JLEV)=-ZBDT*ZSIPR(JROF,JLEV)*PDT*ZFM
      PSVDSIC(JROF,JLEV)=-ZBDT*ZDIM*ZSIVD(JROF,JLEV)*PDT*ZFM
    ENDDO
  ENDDO
ENDIF

IF (LNHDYN.AND.(NVDVAR==4).AND.(ND4SYS==4)) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      PTSIC(JROF,JLEV)=PTSIC(JROF,JLEV)-ZBDT*(RD*SITR/RCVD)* &
       & PDT*ZFM*(PSVDAUXT9(JROF,JLEV)-PSVDT9(JROF,JLEV) &
       & +PD3Y9(JROF,JLEV))  
      PSPDSIC(JROF,JLEV)=PSPDSIC(JROF,JLEV)-ZBDT*(RCPD/RCVD)* &
       & PDT*ZFM*(PSVDAUXT9(JROF,JLEV)-PSVDT9(JROF,JLEV) &
       & +PD3Y9(JROF,JLEV))  
    ENDDO
  ENDDO
ENDIF
  
DO JROF=KSTART,KPROF
  PSPSIC(JROF)= -ZBDT*ZSISP(JROF)*PDT*ZFM
ENDDO

! * For "spectral RT" option, adjust semi-implicit term in
!   T-equation to compensate for later multiplication by R/Rd

IF (LSPRT) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      PTSIC(JROF,JLEV)=RD*PTSIC(JROF,JLEV)/ZR0(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*       6.    SEMI-IMPLICIT FOR PC SCHEME ONLY
!              ---------------------------------

!    Predictor:
!       SI-PC-correction = dt  L(t)  
!    Corrector:
!       SI-PC-correction = dt  L(t+dt)

!    SI correction is stored in ZXSI0 array.
!    This quantity is computed to compute nonlinear residual
!    R(t) = dt ( M(t) - L(t) ) resp. R(t+dt) = dt ( M(t+dt) - L(t+dt) ).

!    During predictor R(t) is stored into GMV structure and it is used
!    then as R(t-dt) next time step. Asseline filter was applied 
!    to get correct value of R(t-dt).
!              ---------------------------------

IF( LPC_FULL )THEN

  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      IF (LSIDG) THEN
        ZSID(JROF,JLEV)=PDIVT0(JROF,JLEV)
      ELSE
        ZSID(JROF,JLEV)=PDIVT0(JROF,JLEV)&
         & *RSTRET*RSTRET/(PGM(JROF)*PGM(JROF))  
      ENDIF
      ZSITL(JROF,JLEV)=PTT0L(JROF,JLEV)
      ZSITM(JROF,JLEV)=PTT0M(JROF,JLEV)
    ENDDO
  ENDDO

  DO JROF=KSTART,KPROF
    ZSISPL(JROF)=PSPT0L(JROF)
    ZSISPM(JROF)=PSPT0M(JROF)
  ENDDO

  IF(LNHDYN)THEN
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        ZSIPR9(JROF,JLEV)=PSPDT0(JROF,JLEV)
        ZSIVD(JROF,JLEV)=PSVDT0(JROF,JLEV)
        ZSIPRL(JROF,JLEV)=PSPDT0L(JROF,JLEV)
        ZSIPRM(JROF,JLEV)=PSPDT0M(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF

  IF(LNHDYN)THEN

    CALL SIPTP(KPROMA,1,ZSID(KSTART,1),ZSIVD(KSTART,1),&
     & ZSIPR(KSTART,1),ZSIT(KSTART,1),ZSISP(KSTART),IPROFS)  
    CALL SIDD (KPROMA,1,ZSIDL(KSTART,1),ZSIVD(KSTART,1),&
     & ZSIPRL(KSTART,1),ZSITL(KSTART,1),ZSISPL(KSTART),IPROFS)  
    CALL SIDD (KPROMA,1,ZSIDM(KSTART,1),ZSIVD(KSTART,1),&
     & ZSIPRM(KSTART,1),ZSITM(KSTART,1),ZSISPM(KSTART),IPROFS)  
    CALL SEVE (KPROMA,1,ZSIPR9(KSTART,1),ZSIVD(KSTART,1),IPROFS)

  ELSE

    CALL SITNU(KPROMA,1,ZSID(KSTART,1),ZSIT(KSTART,1),ZSISP(KSTART),IPROFS)
    CALL SIGAM(KPROMA,1,ZSIDL(KSTART,1),ZSITL(KSTART,1),ZSISPL(KSTART),IPROFS)
    CALL SIGAM(KPROMA,1,ZSIDM(KSTART,1),ZSITM(KSTART,1),ZSISPM(KSTART),IPROFS)

    !JV PC_FULL LIMPF NOT VALIDATED
    IF (LIMPF) THEN
      DO JLEV=1,NFLEVG
        DO JROF=KSTART,KPROF
          ZSIDL(JROF,JLEV)=ZSIDL(JROF,JLEV)-PRCORI(JROF)*PVT0(JROF,JLEV)  
          ZSIDM(JROF,JLEV)=ZSIDM(JROF,JLEV)+PRCORI(JROF)*PUT0(JROF,JLEV)  
        ENDDO
      ENDDO
    ENDIF   

  ENDIF

  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZUSI0(JROF,JLEV)=-ZBDT*ZSIDL(JROF,JLEV)*PDT*ZFM
      ZVSI0(JROF,JLEV)=-ZBDT*ZSIDM(JROF,JLEV)*PDT*ZFM
      ZTSI0(JROF,JLEV)=-ZBDT*ZSIT(JROF,JLEV)*PDT*ZFM
    ENDDO
  ENDDO
    
  IF(LNHDYN)THEN
    ZDIM = RG*RG/(RD*SITRA)
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        ZSPDSI0(JROF,JLEV)=-ZBDT*ZSIPR(JROF,JLEV)*PDT*ZFM
        ZSVDSI0(JROF,JLEV)=&
         & -ZBDT*ZDIM*ZSIVD(JROF,JLEV)*PDT*ZFM
      ENDDO
    ENDDO
  ENDIF
  DO JROF=KSTART,KPROF
    ZSPSI0(JROF)= -ZBDT*ZSISP(JROF)*PDT*ZFM
  ENDDO

  ! * For "spectral RT" option, adjust semi-implicit term in
  !   T-equation to compensate for later multiplication by R/Rd

  IF (LSPRT) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        ZTSI0(JROF,JLEV)=&
         & RD*ZTSI0(JROF,JLEV)/ZR0(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       7.    NONLINEAR TENDENCY AT  TIME T
!              -----------------------------

!    Nonlinear model M(t) is computed (advection is not included).
!    The coriolis term, curvature terms are considered here in momentum
!    nonlinear tendency (it was a part of horizontal advection in
!    the previous version of cpdyn and gnhdyn)


!        7.1   U,V, surface pressure (same code for HYD and NH):

! * Add pressure gradient term in the horizontal wind equation.
! * Add coriolis force and curvature terms
IF (LDVERCOR) THEN

  ! convert semi-reduced pressure gradient term into geographic pressure
  ! gradient term before adding by multiplying it by "a/rs".
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF

      ZUM(JROF,JLEV)=ZFM*PDT*(&
       & PVCASRSF(JROF,JLEV)*(&
       & -PSGRTL(JROF,JLEV)+PKENE(JROF,JLEV)*PRATATX(JROF)&
       & -ZUSA*PVCWF(JROF,JLEV)*PUT0(JROF,JLEV))&
       & +PRCORI(JROF)*PVT0(JROF,JLEV)&
       & -PGNORDM(JROF)*PRCORIC(JROF)*PVCWF(JROF,JLEV))

      ZVM(JROF,JLEV)=ZFM*PDT*(&
       & PVCASRSF(JROF,JLEV)*(&
       & -PSGRTM(JROF,JLEV)-PKENE(JROF,JLEV)*PRATATH(JROF)&
       & -ZUSA*PVCWF(JROF,JLEV)*PVT0(JROF,JLEV))&
       & -PRCORI(JROF)*PUT0(JROF,JLEV)&
       & +PGNORDL(JROF)*PRCORIC(JROF)*PVCWF(JROF,JLEV))

    ENDDO
  ENDDO

ELSE

  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZUM(JROF,JLEV) = ZFM*PDT*(-PSGRTL(JROF,JLEV) &
       & +PRCORI(JROF)*PVT0(JROF,JLEV)&
       & +PKENE(JROF,JLEV)*PRATATX(JROF))
      ZVM(JROF,JLEV) = ZFM*PDT*(-PSGRTM(JROF,JLEV) &
       & -PRCORI(JROF)*PUT0(JROF,JLEV)&
       & -PKENE(JROF,JLEV)*PRATATH(JROF) )
    ENDDO
  ENDDO

ENDIF

! * Add Rayleigh friction in the horizontal wind equation.
IF(LRFRIC) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZUM(JROF,JLEV)=ZUM(JROF,JLEV)-ZFM*PDT* RKRF(JLEV)*PUT0(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

! * Add the vertical integral of divergence with the "lrubc" and "delta m=1"
!   contributions in the continuity equation.
IF (LDVERCOR) THEN
  ! the vertical integral of divergence has to be multiplied by
  ! "a**2/rs[surf]**2" before adding.
  DO JROF=KSTART,KPROF
    ZSPM(JROF)=-ZFM*PDT*PVCASRSH(JROF,NFLEVG)*PVCASRSH(JROF,NFLEVG)&
     & *PSDVBC(JROF,NFLEVG)/PRES0(JROF,NFLEVG)  
  ENDDO
ELSE
  DO JROF=KSTART,KPROF
    ZSPM(JROF)=-ZFM*PDT*PSDVBC(JROF,NFLEVG)/PRES0(JROF,NFLEVG)  
  ENDDO
ENDIF 


!        7.2   Temperature and NH variables:

IF(LNHDYN)THEN

  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZCPCV(JROF) = 1.0_JPRB/(1.0_JPRB-PKAP(JROF,JLEV))
      ZRCV(JROF)  = ZCPCV(JROF) - 1.0_JPRB
      ZTM(JROF,JLEV) =&
       & -ZFM*PDT*ZRCV(JROF)*PTT0(JROF,JLEV)*&
       & P3DIVG(JROF,JLEV)
      ZSPDM(JROF,JLEV) = ZFM*PDT*PTNDPD(JROF,JLEV)
      ZSVDM(JROF,JLEV) = ZFM*PDT*PTNDVD(JROF,JLEV)
    ENDDO
  ENDDO

ELSE

  ! * Add conversion term in the temperature equation.
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZTM(JROF,JLEV)=ZFM*PDT*PKAP(JROF,JLEV)*PTT0(JROF,JLEV)*PVVEL(JROF,JLEV)  
    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

!*       8.    TEMPORAL ADVANCE
!              ----------------

!     This part of code is now very similar to LATTEX_DNT resp. LATTES dataflow.
!     Here we mix precomputed or stored quantities to produce RHS of system.

!     P/C formulations is
      
!     (I - dt L) X(t+dt(n)) =  X(t-dt) + 2dt A(t) + 2 dt M(t)
!                  + dt ( L(t-dt) - 2 L(t) ) +
!                  + dt ( R(t+dt(n-1)) + R(t-dt) - 2 R(t) ) + phys_tendency  

!     M = nonlinear model 
!     L = linear model    
!     R = (M-L) = iterated nonlinear residual
!     X = vector of prognostic variables

!     During predictor we precompute quantity PXRHS such that the scheme can be
!     than written as

!     (I - dt L) X(t+dt(n)) = PXRHS + dt ( R(t+dt(n-1))

!     The problematic term here is R(t-dt). To avoid coplete computation of
!     M(t-dt) we rather use 2 arrays in GMV structure to transfer already
!     computed M(t) into M(t-dt). Those arrays are PXNLT9 and PCXNLT9 and
!     they are 2 due to need to perform Asseline filter on M in a same way
!     as it is done for X. This is to assure consistency between X and M.
!    ---------------------------------------------------------------------

! nonlinear residual R=dt(M-L)
IF( LPC_FULL )THEN
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      ZURES0(JROF,JLEV)=ZUM(JROF,JLEV)-ZUSI0(JROF,JLEV)
      ZVRES0(JROF,JLEV)=ZVM(JROF,JLEV)-ZVSI0(JROF,JLEV)
      ZTRES0(JROF,JLEV)=ZTM(JROF,JLEV)-ZTSI0(JROF,JLEV)
    ENDDO
  ENDDO

  IF(LNHDYN)THEN
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        ZSPDRES0(JROF,JLEV)=ZSPDM(JROF,JLEV)-ZSPDSI0(JROF,JLEV)
        ZSVDRES0(JROF,JLEV)=ZSVDM(JROF,JLEV)-ZSVDSI0(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF
  DO JROF=KSTART,KPROF
    ZSPRES0(JROF)=ZSPM(JROF)-ZSPSI0(JROF)
  ENDDO
ENDIF ! LPC_FULL

! second of time filter
IF( NCURRENT_ITER == 0 )THEN
  CALL GPTF2PC(&
   ! --- INPUT --------------------------------------------------
   & KSTART,KPROF,&
   & PUNLT9  ,PVNLT9   ,PTNLT9  ,PSPDNLT9  ,PSVDNLT9  ,&
   & PSPNLT9 ,PD3YNLT9 ,&
   & ZURES0  ,ZVRES0   ,ZTRES0  ,ZSPDRES0  ,ZSVDRES0  ,&
   & ZSPRES0 ,PD3Y0    ,&
   ! --- OUTPUT --------------------------------------------------
   & PCUNLT9 ,PCVNLT9  ,PCTNLT9 ,PCSPDNLT9 ,PCSVDNLT9 ,&
   & PCSPNLT9,PCD3YNLT9,&
   ! --- INPUT-TEST ----------------------------------------------
   & 'GPTF2PC')
ENDIF

! 3D arrays
IF( LPC_FULL.AND.NCURRENT_ITER == 0 )THEN

  ! right hand side of corrector step (this quantity is used
  ! during corrector and is overwritten at the beginnig of next
  ! time step) 
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      PURHS(JROF,JLEV) =&
       & PUT1(JROF,JLEV)+ZUADV(JROF,JLEV) + &
       & ZFTEND*( &
       & 2.0_JPRB*ZUM(JROF,JLEV)&   ! 2 dt M(t)
       &+ PUSIC  (JROF,JLEV) &      ! dt(L(t-dt) - 2 L(t))
       &+ PCUNLT9(JROF,JLEV) &
       &- 2.0_JPRB*ZURES0(JROF,JLEV) &! dt( R(t-dt) - 2 R(t))
       & )
      PVRHS(JROF,JLEV) =&
       & PVT1(JROF,JLEV)+ZVADV(JROF,JLEV) + &
       & ZFTEND*( &
       & 2.0_JPRB*ZVM(JROF,JLEV)&   ! 2 dt M(t)
       &+ PVSIC  (JROF,JLEV) &      ! dt(L(t-dt) - 2 L(t))
       &+ PCVNLT9(JROF,JLEV) &
       &- 2.0_JPRB*ZVRES0(JROF,JLEV) &! dt( R(t-dt) - 2 R(t))
       & )
      PTRHS(JROF,JLEV) =&
       & PTT1(JROF,JLEV)+ZTADV(JROF,JLEV) + &
       & ZFTEND*( &
       & 2.0_JPRB*ZTM(JROF,JLEV)&   ! 2 dt M(t)
       &+ PTSIC  (JROF,JLEV) &      ! dt(L(t-dt) - 2 L(t))
       &+ PCTNLT9(JROF,JLEV) &
       &- 2.0_JPRB*ZTRES0(JROF,JLEV) &! dt( R(t-dt) - 2 R(t))
       & )
    ENDDO
  ENDDO

  IF(LNHDYN)THEN
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        PSPDRHS(JROF,JLEV) =&
         & PSPDT1(JROF,JLEV)+ZSPDADV(JROF,JLEV) + &
         & ZFTEND*( &
         & 2.0_JPRB*ZSPDM(JROF,JLEV)&   ! 2 dt M(t)
         &+ PSPDSIC  (JROF,JLEV) &      ! dt(L(t-dt) - 2 L(t))
         &+ PCSPDNLT9(JROF,JLEV) &
         &- 2.0_JPRB*ZSPDRES0(JROF,JLEV) &! dt( R(t-dt) - 2 R(t))
         & )
        PSVDRHS(JROF,JLEV) =&
         & PSVDT1(JROF,JLEV)+ZSVDADV(JROF,JLEV) + &
         & ZFTEND*( &
         & 2.0_JPRB*ZSVDM(JROF,JLEV)&   ! 2 dt M(t)
         &+ PSVDSIC  (JROF,JLEV) &      ! dt(L(t-dt) - 2 L(t))
         &+ PCSVDNLT9(JROF,JLEV) &
         &- 2.0_JPRB*ZSVDRES0(JROF,JLEV) &! dt( R(t-dt) - 2 R(t))
         & )
      ENDDO
    ENDDO
  ENDIF
                        
ENDIF ! Predictor of LPC_FULL


! ordinary time step 
IF( NCURRENT_ITER == 0 )THEN
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      PUT1(JROF,JLEV)=PUT1(JROF,JLEV)&
       & +2.0_JPRB*ZFTEND*ZUM(JROF,JLEV)&
       & +ZUADV(JROF,JLEV)
      PVT1(JROF,JLEV)=PVT1(JROF,JLEV)&
       & +2.0_JPRB*ZFTEND*ZVM(JROF,JLEV)&
       & +ZVADV(JROF,JLEV)
      PTT1(JROF,JLEV)=PTT1(JROF,JLEV)&
       & +2.0_JPRB*ZFTEND*ZTM(JROF,JLEV)&
       & +ZTADV(JROF,JLEV)
    ENDDO
  ENDDO
  IF(LNHDYN)THEN
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        PSPDT1(JROF,JLEV)=PSPDT1(JROF,JLEV)&
         & +2.0_JPRB*ZFTEND*ZSPDM(JROF,JLEV)&
         & +ZSPDADV(JROF,JLEV)
        PSVDT1(JROF,JLEV)=PSVDT1(JROF,JLEV)&
         & +2.0_JPRB*ZFTEND*ZSVDM(JROF,JLEV)&
         & +ZSVDADV(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF
ENDIF

! 2D arrays
IF( LPC_FULL.AND.NCURRENT_ITER==0 )THEN

  DO JROF=KSTART,KPROF
    PSPRHS(JROF) = PSPT1(JROF) + &
     & ZFTEND*( &
     & 2.0_JPRB*ZSPM(JROF)&   ! 2 dt M(t)
     &+ PSPSIC  (JROF) &      ! dt(L(t-dt) - 2 L(t))
     &+ PCSPNLT9(JROF) &
     &- 2.0_JPRB*ZSPRES0(JROF) &! dt( R(t-dt) - 2 R(t))
     & )
  ENDDO

ENDIF

! first part of time filter 
IF( NCURRENT_ITER == 0)THEN
  CALL GPTF1PC(&
   ! --- INPUT ---------------------------------------------------------
   & KSTART,KPROF,&
   & PCUNLT9 ,PCVNLT9  ,PCTNLT9 ,PCSPDNLT9 ,PCSVDNLT9 ,&
   & PCSPNLT9,PCD3YNLT9,&
   & ZURES0  ,ZVRES0   ,ZTRES0  ,ZSPDRES0  ,ZSVDRES0  ,&
   & ZSPRES0 ,PD3Y0    ,&
   ! --- OUTPUT --------------------------------------------------
   & PUNLT9  ,PVNLT9   ,PTNLT9  ,PSPDNLT9  ,PSVDNLT9  ,&
   & PSPNLT9 ,PD3YNLT9 ,&
   ! --- INPUT-TEST ----------------------------------------------------
   & 'GPTF1PC')
ENDIF

! ordinary time step
IF( NCURRENT_ITER==0 )THEN
  DO JROF=KSTART,KPROF
    PSPT1(JROF)=&
     & PSPT1(JROF)+2.0_JPRB*ZFTEND*ZSPM(JROF)
  ENDDO
ENDIF

! corrector time step
IF( LPC_FULL.AND.NCURRENT_ITER > 0) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      PUT1(JROF,JLEV)=&
       & PURHS(JROF,JLEV)+ZFTEND*ZURES0(JROF,JLEV) 
      PVT1(JROF,JLEV)=&
       & PVRHS(JROF,JLEV)+ZFTEND*ZVRES0(JROF,JLEV) 
      PTT1(JROF,JLEV)=&
       & PTRHS(JROF,JLEV)+ZFTEND*ZTRES0(JROF,JLEV) 
    ENDDO
  ENDDO
  IF(LNHDYN)THEN
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        PSPDT1(JROF,JLEV)=&
         & PSPDRHS(JROF,JLEV)+ZFTEND*ZSPDRES0(JROF,JLEV) 
        PSVDT1(JROF,JLEV)=&
         & PSVDRHS(JROF,JLEV)+ZFTEND*ZSVDRES0(JROF,JLEV) 
      ENDDO
    ENDDO
  ENDIF
  DO JROF=KSTART,KPROF
    PSPT1(JROF)=PSPRHS(JROF)+ ZFTEND*ZSPRES0(JROF)
  ENDDO
ENDIF

! evolution of aux qantities for NH divergence variable d4
IF (LNHDYN.AND.NVDVAR==4) THEN

  IF( NCURRENT_ITER  == 0 )THEN

    IF (ND4SYS == 1) THEN
      DO JLEV=1,NFLEVG
        DO JROF=KSTART,KPROF
          PSVDAUXT1(JROF,JLEV)=PSVDAUXT9(JROF,JLEV)-&
           & PSVDT9(JROF,JLEV)-2.0_JPRB*PD3Y0(JROF,JLEV)+&
           & 2.0_JPRB*PD3Y9(JROF,JLEV)  
          PSVDT1(JROF,JLEV)=PSVDT1(JROF,JLEV)&
           & +2.0_JPRB*(PD3Y0(JROF,JLEV) &
           & -PD3Y9(JROF,JLEV))  
        ENDDO
      ENDDO
    ELSEIF (ND4SYS == 2) THEN
      DO JLEV=1,NFLEVG
        DO JROF=KSTART,KPROF
          PSVDAUXT1(JROF,JLEV)=PSVDT9(JROF,JLEV)-&
           & PSVDAUXT9(JROF,JLEV)-2.0_JPRB*PD3Y0(JROF,JLEV)  
          PSVDT1(JROF,JLEV)=PSVDT1(JROF,JLEV)&
           & +2.0_JPRB*(PD3Y0(JROF,JLEV) &
           & -PD3Y9(JROF,JLEV))  
        ENDDO
      ENDDO
    ELSEIF (ND4SYS == 3) THEN
      DO JLEV=1,NFLEVG
        DO JROF=KSTART,KPROF
          PSVDAUXT1(JROF,JLEV)=PSVDT9(JROF,JLEV)-&
           & PSVDAUXT9(JROF,JLEV)-2.0_JPRB*PD3Y0(JROF,JLEV)  
          PSVDT1(JROF,JLEV)=PSVDT1(JROF,JLEV)&
           & +2.0_JPRB*(PD3Y0(JROF,JLEV) &
           & -PSVDT9(JROF,JLEV)+PSVDAUXT9(JROF,JLEV))  
        ENDDO
      ENDDO
    ELSEIF (ND4SYS == 4) THEN
      DO JLEV=1,NFLEVG
        DO JROF=KSTART,KPROF
          PSVDAUXT1(JROF,JLEV)=PSVDAUXT9(JROF,JLEV)-&
           & PSVDT9(JROF,JLEV)-2.0_JPRB*PD3Y0(JROF,JLEV)+&
           & 2.0_JPRB*PD3Y9(JROF,JLEV)  
          PSVDT1(JROF,JLEV)=PSVDT1(JROF,JLEV)&
           & +2.0_JPRB*(PD3Y0(JROF,JLEV) &
           & -PD3Y9(JROF,JLEV))  
        ENDDO
      ENDDO
    ELSEIF (ND4SYS == 5) THEN
      DO JLEV=1,NFLEVG
        DO JROF=KSTART,KPROF
          ZX9(JROF) = PCD3YNLT9(JROF,JLEV)
          PSVDAUXT1(JROF,JLEV)=&
            & - ( 2.0_JPRB*PD3Y0(JROF,JLEV) - ZX9(JROF) )
          PSVDT1(JROF,JLEV)=PSVDT1(JROF,JLEV)+&
            & ( - PSVDAUXT1(JROF,JLEV)-ZX9(JROF) )  
        ENDDO
      ENDDO
    ENDIF

  ELSE

    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        ZX9(JROF) = PCD3YNLT9(JROF,JLEV)
        PSVDAUXT1(JROF,JLEV)= -PD3Y0(JROF,JLEV)
        PSVDT1(JROF,JLEV)=PSVDT1(JROF,JLEV)+&
          &( -PSVDAUXT1(JROF,JLEV)-ZX9(JROF) )  
      ENDDO
    ENDDO

  ENDIF

ENDIF

! correct SI correction with factor ZFTEND since it is added to the RHS in
! gpendtr routine
DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    PUSIC(JROF,JLEV)=ZFTEND*PUSIC(JROF,JLEV)
    PVSIC(JROF,JLEV)=ZFTEND*PVSIC(JROF,JLEV)
    PTSIC(JROF,JLEV)=ZFTEND*PTSIC(JROF,JLEV)
  ENDDO
ENDDO
IF(LNHDYN)THEN
  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      PSPDSIC(JROF,JLEV)=ZFTEND*PSPDSIC(JROF,JLEV)
      PSVDSIC(JROF,JLEV)=ZFTEND*PSVDSIC(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF
DO JROF=KSTART,KPROF
  PSPSIC(JROF)=ZFTEND*PSPSIC(JROF)
ENDDO


! artificially add to the RHS quantity +dt L X(+) 
! PXT1 arrays then contain explicit guess of X+
! It could be used to call lagged physics.
! this quantity is then sustracted in GPENDTR in order to get correct RHS.
IF( LPC_FULL.AND.NCURRENT_ITER > 0 )THEN

  DO JLEV=1,NFLEVG
    DO JROF=KSTART,KPROF
      PUT1(JROF,JLEV)=PUT1(JROF,JLEV) - PUSIC(JROF,JLEV)
      PVT1(JROF,JLEV)=PVT1(JROF,JLEV) - PVSIC(JROF,JLEV)
      PTT1(JROF,JLEV)=PTT1(JROF,JLEV) - PTSIC(JROF,JLEV)
    ENDDO
  ENDDO
  IF(LNHDYN)THEN
    DO JLEV=1,NFLEVG
      DO JROF=KSTART,KPROF
        PSPDT1(JROF,JLEV)=&
         & PSPDT1(JROF,JLEV) - PSPDSIC(JROF,JLEV)
        PSVDT1(JROF,JLEV)=&
         & PSVDT1(JROF,JLEV) - PSVDSIC(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF
  DO JROF=KSTART,KPROF
    PSPT1(JROF)=PSPT1(JROF) - PSPSIC(JROF)
  ENDDO

ENDIF


! store value of advected GFL array into auxiliary PC scheme buffer
! this has to be done in order to perform on this quantity coupling
! each corrector to have biperiodic array before spectral transforms 

! Here assumption is that content of GFL array is not changed. So, please
! do not use for lagged physics (for that purpose please move this part of the
! code into gpendtr routine).
IF( LPC_FULL )THEN
  IF( NCURRENT_ITER == 0 )THEN
    DO JGFL=1,YGFL%NUMFLDS
      IF(YGFLC(JGFL)%LPC) THEN
        DO JLEV=1,NFLEVG
          DO JROF=KSTART,KPROF
            PGFLPC(JROF,JLEV,YGFLC(JGFL)%MPPC)=&
             & PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)
          ENDDO
        ENDDO
      ENDIF
    ENDDO
  ELSE
    DO JGFL=1,YGFL%NUMFLDS
      IF(YGFLC(JGFL)%LPC) THEN
        DO JLEV=1,NFLEVG
          DO JROF=KSTART,KPROF
            PGFLT1(JROF,JLEV,YGFLC(JGFL)%MP1)=&
             & PGFLPC(JROF,JLEV,YGFLC(JGFL)%MPPC)
          ENDDO
        ENDDO
      ENDIF
    ENDDO
  ENDIF
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPEULDYN',1,ZHOOK_HANDLE)
END SUBROUTINE CPEULDYN
