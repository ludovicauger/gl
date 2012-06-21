SUBROUTINE LACDYN( &
 ! --- INPUT ------------------------------------------------------------------
 & LDNHSITER,CDCONF,&
 & KSTART,KPROF,PDT,&
 & PVCRSSA9F,&
 & PUT9  ,PVT9  ,PTT9  ,PRES9F,&
 & PSVDT9,PSVDAUXT9,PSPDT9,PDIVT9,PSPT9,&
 & PTT9L ,PTT9M ,PSPDT9L,PSPDT9M,PSPT9L,PSPT9M,&
 & PLHU9 ,PLHV9,&
 & PVCRSSA0F,PVCASRS0F,PVCASRS0H,PVCW0F,&
 & PUT0  ,PVT0  ,PTT0  ,PGFL,&
 & PSVDT0,PSVDAUXT0,PSPDT0,PSPT0,&
 & PUT0L,PVT0L,PTT0L,&
 & PSPDT0L,PSPT0L,&
 & PDIVT0,PVORT0,PTT0M,&
 & PSPDT0M,PSPT0M,&
 & PRES0 ,PRES0F,PLHU0 ,PLHV0,&
 & PKAP,&
 & PLNPR0,PLNPR9,PALPH0,PRRED0,PRTR0,&
 & PRDELP,PEVEL ,PVVEL ,PSDVBC,PSGRTL,PSGRTM,&
 & PGPHL ,PGPHM ,PGRAWL,PGRAWM,&
 & PGM   ,PGNORDL,PGNORDM,PRCORI,PRCORIC,POMVRL,POMVRM,&
 & PRATAX,PRATAH,POROG ,POROGL,POROGM,&
 & POROGLL,POROGMM,POROGLM,&
 ! --- INPUT/OUTPUT -----------------------------------------------------------
 & PEDOTT9, PVCASRS9F, PUNLT9, PVNLT9, PTNLT9, PSPNLT9,&
 & PVWVNLT9,PVWVTOPNLT9,PSPDNLT9,PYNLT9,PNHXT9,&
 & PDBBCT9,PDPHIT9,PGWST9,PCDBBCT9,PCDPHIT9,&
 !--- iterative schemes arrays ( jv, 03/2002)----
 & PCUNLT9   ,PCVNLT9   ,PCTNLT9   ,PCSPDNLT9  ,PCVWVNLT9,PCVWVTOPNLT9,&
 & PCSVDAUXT9,PCSPNLT9 ,PCUNLT99  ,PCVNLT99  ,PCTNLT99,&
 & PCSPDNLT99 ,PCVWVNLT99,PCVWVTOPNLT99,PCSPNLT99,&
 !-----------------------------------------------
 & PVCRSSAL9,&
 & PUL9  ,PVL9  ,PTL9 , PGFLL9,&
 & PGFLSPL9 ,PCL9,&
 & PVWVL9,PSVDAUXL9,PSPDL9,&
 & PUL0  ,PVL0  ,PTL0  ,PX9,&
 & PVWVL0,PSPDL0,PYL9,&
 !---- PC_NOTR iterative scheme arrays ( jv, 03/2002) ---
 & PCU9  ,PCV9 ,PCT9,&
 & PCSPD9,PCSVD9,PCSP9,&
 !-------------------------------------------------------
 & PULP9 ,PVLP9 ,PTLP9 ,PGFLLP9,&
 & PUT1  ,PVT1  ,PTT1 ,PSPT1,&
 & PVWVT1,PVWVTOPT1,PSVDAUXT1,PSPDT1,PYT1,&
 !---- PC_NOTR iterative scheme arrays ( jv, 03/2002) ---
 & PCUT1   ,PCVT1   ,PCTT1,&
 & PCSPDT1 ,PCSVDT1 ,PCSPT1,&
 !-------------------------------------------------------
 & PB2VCVWEI,&
 ! --- OUTPUT -----------------------------------------------------------------
 & PURL0 ,PVRL0 ,PWRL0 ,PURL9 ,PVRL9,&
 & PUSI  ,PVSI  ,PTSI  ,PVWVSI,PVWVTOPSI,PSPDSI,PSPSI,&
 & PURL  ,PVRL  ,PWRL,&
 & PDBBCL9,PDPHIL9,PGWSL9,PDBBCT1,PDPHIT1,&
 & PB1_DEF0,PB2_DEF0,&
 ! --- INPUT-TEST -------------------------------------------------------------
 & CDLOCK)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NPROMA   ,NPROMNH  ,NPROMVC, NFLEVG   ,NFLSA    ,NFLEN    ,&
 & NPROMNH_GWADV  
USE YOMSLPHY , ONLY : LSLPHY
USE YOMCT0   , ONLY : LSLAG    ,LTWOTL   ,LSPRT    ,LFULLIMP,&
 & LNHDYN   ,LRPLANE  ,LSIDG    ,LVSLWBC  ,&
 & LVERCOR  ,LPC_OLD  ,LPC_FULL ,LPC_NOTR ,LPC_NESC  
USE YOMCT3   , ONLY : NSTEP
USE YOMCVER  , ONLY : LVERTFE
USE YOMCST   , ONLY : RG       ,RD        ,RA
USE YOMDYNA  , ONLY : LGWADV   ,NVDVAR    ,LRDBBC   ,LSLHD
USE YOMDYN   , ONLY : RCORDIH  ,RCORDIF   ,SIDELP   ,&
 & SIRDEL   ,SITLAF   ,SIDPHI   ,NVLAG    ,&
 & NWLAG    ,NTLAG    ,NSPDLAG  ,NSVDLAG  ,&
 & BETADT   ,SITR     ,SITRA    ,VESL     ,RCMSLP0  ,XIDT     ,&
 & LADVF    ,LADVFW   ,LIMPF    ,&
 & L2TLFF   ,LSETTLS  ,LELTRA  
USE YOMFIMP  , ONLY : BCOR_VERT,BCOR_HORIZ
USE YOMSTA   , ONLY : RTSUR
USE YOMGEM   , ONLY : VETAH    ,VDELB    ,RSTRET 
USE YOEPHY   , ONLY : LEPHYS   ,LAGPHY
USE YOMPHY   , ONLY : NDPSFI   ,LMPHYS
USE YOM_YGFL , ONLY : YGFL, YQ, YL, YI

#ifdef DOC
!**** *LACDYN*   Semi-Lagrangian scheme.
!                Computation of the t and t-dt useful quantities
!                 at grid-points.

!     Purpose.
!     --------

!          Dynamic non-linear computations in grid-point space
!          for hydrostatic and NH primitive equations and SL scheme.

!          Remark (in particular when the thin layer hypothesis is relaxed):
!          input horizontal derivatives are the semi-reduced ones
!          (i.e. rssavnabla X = (rs/a) vnabla X = M vnabla' X, where "M" is
!          the mapping factor and "vnabla'" is the reduced gradient operator
!          available in spectral space); input divergence and
!          vorticity are the semi-reduced ones.

!          Additional remarks:
!          - notation "prehyds" is for hydrostatic surface pressure.
!          - for input and output upper air variables, values are on layers
!            if no other information is provided.
!          - NH variables: "P-hat" is the reduced pressure departure;
!            "d-hat" is the reduced pseudo-vertical divergence;
!            abbreviation "vwv" stands for "vertical wind variable".

!          This subroutine fills the semi-Lagrangian buffers to be
!          interpolated.

!          --- Caution !!! ---------------------------------------
!          Case (LGWADV,LPC_NOTR)=(T,T) not yet coded.
!          -------------------------------------------------------

!          For case LGWADV, the code is valid only for NVDVAR=0.

!**   Interface.
!     ----------
!        *CALL* *LACDYN(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          LDNHSITER   - corrector of iterative scheme without traj. recomputation
!          CDCONF      - configuration.
!          KSTART      - first element of work.
!          KPROF       - depth of work.
!          PDT         - For a leap-frog scheme (three time level scheme):
!                         'dt' at the first time-step, '2 dt' otherwise.
!                        For a 2TL SL scheme: timestep 'dt'.
!          PVCRSSA9F   - "rs/a" on layers at t-dt.
!          PUT9        - U-component of the wind on layers at t-dt.
!          PVT9        - V-component of the wind on layers at t-dt.
!          PTT9        - temperature on layers at t-dt.
!          PRES9F      - hydrostatic pressure "prehyd" on layers at t-dt.
!          PSVDT9      - vert.div. on layers at t-dt.
!          PSVDAUXT9   - auxiliary variable "d3" for vert.div. at t-dt (NVDVAR=4).
!          PSPDT9      - pressure departure on layers at t-dt.
!          PDIVT9      - semi-reduced divergence "(M**2 D')" on layers at t-dt.
!          PSPT9       - ln(prehyds) at t-dt.
!          PTT9L       - semi-reduced zonal derivative of the t-dt temperature.
!          PTT9M       - semi-reduced merid derivative of the t-dt temperature.
!          PSPDT9L     - semi-reduced zonal derivative of the t-dt "P-hat".
!          PSPDT9M     - semi-reduced merid derivative of the t-dt "P-hat".
!          PSPT9L      - semi-reduced zonal derivative of "ln(prehyds)" at t-dt.
!          PSPT9M      - semi-reduced merid derivative of "ln(prehyds)" at t-dt.
!          PLHU9       - half-level U-wind at t-dt.
!          PLHV9       - half-level V-wind at t-dt.
!          PVCRSSA0F   - "rs/a" on layers at t.
!          PVCASRS0F   - "a/rs" on layers at t.
!          PVCASRS0H   - "a/rs" on interlayers at t.
!          PVCW0F      - pseudo-vertical velocity "W = Drs/Dt" on layers at t.
!          PUT0        - U-component of the wind on layers at t.
!          PVT0        - V-component of the wind on layers at t.
!          PTT0        - temperature on layers at t.
!          PGFL        - unified_treatment grid-point fields
!          PSVDT0      - vert.div. on layers at t.
!          PSVDAUXT0   - auxiliary variable "d3" for vert.div. at t (NVDVAR=4).
!          PSPDT0      - pressure depqrture on layers at t.
!          PSPT0       - ln(prehyds) at t.
!          PUT0L       - semi-reduced zonal derivative of U-wind at t.
!          PVT0L       - semi-reduced zonal derivative of V-wind at t.
!          PTT0L       - semi-reduced zonal derivative of T at t.
!          PSPDT0L     - semi-reduced zonal derivative of "P-hat" at t.
!          PSPT0L      - semi-reduced zonal derivative of "ln(prehyds)" at t.
!          PDIVT0      - semi-reduced divergence "(M**2 D')" on layers at t.
!          PVORT0      - semi-reduced vorticity "(M**2 zeta')" on layers at t.
!          PTT0M       - semi-reduced meridian derivative of T at t.
!          PSPDT0M     - semi-reduced meridian derivative of "P-hat" at t.
!          PSPT0M      - semi-reduced merid derivative of "ln(prehyds)" at t.
!          PRES0       - hydrostatic pressure "prehyd" on interlayers at t.
!          PRES0F      - hydrostatic pressure "prehyd" on a layer at t.
!          PLHU0       - half-level U-wind at t.
!          PLHV0       - half-level V-wind at t.
!          PKAP        - "R/cp" on layers at t.
!          PLNPR0      - "delta" on layers at t.
!          PLNPR9      - "delta" on layers at t-dt.
!          PALPH0      - "alpha" on interlayers at t.
!          PRRED0      - reduced gas constant by (1.+Prond) in NH at t.
!          PRTR0       - R*T on layers at t.
!          PRDELP      - 1/(pressure depth of layers) at t.
!          PEVEL       - "(etadot d prehyd/d eta)" on interlayers at t.
!          PVVEL       - "omega/prehyd" on layers at t.
!          PSDVBC      - vertical integral of divergence computed in "gpcty",
!                        including the "lrubc" and "delta m=1" contributions
!                        of (etadot d prehyd/d eta).
!          PSGRTL      - semi-reduced zonal comp. of the pressure force grad.
!          PSGRTM      - semi-reduced merid. comp. of the pressure force grad.
!          PGPHL       - semi-reduced zonal component of "gz" gradient
!                        on interlayers.
!          PGPHM       - semi-reduced meridian component of "gz" gradient
!                        on interlayers.
!          PGRAWL      - semi-reduced zonal component of "gw" gradient
!                        on interlayers.
!          PGRAWM      - semi-reduced meridian component of "gw" gradient
!                        on interlayers.
!          PGM         - mapping factor.
!          PGNORDL     - zonal component ("Gnordl") of the unit vector
!                        directed towards the true North pole.
!          PGNORDM     - meridian component ("Gnordm") of the unit vector
!                        directed towards the true North pole.
!          PRCORI      - Coriolis parameter "f = 2 Omega sin(theta)".
!          PRCORIC     - 2 Omega cos(theta).
!          POMVRL      - zonal component of "2 Omega vec a k".
!          POMVRM      - meridian component of "2 Omega vec a k".
!          PRATAX      - curvature term Cx = dm/dx (used when plane).
!          PRATAH      - curvature term Cy = dm/dy (used when plane).
!          POROG       - surface orography.
!          POROGL      - zonal component of the orography semi-reduced gradient.
!          POROGM      - merid component of the orography semi-reduced gradient.
!          POROGLL     - second order zonal semi-reduced der. of the orography.
!          POROGMM     - second order merid semi-reduced der. of the orography.
!          POROGLM     - second order crossed semi-reduced der. of the orography

!        INPUT/OUTPUT:
!          PEDOTT9     - etadot at t-dt.
!          PVCASRS9F   - "a/rs" on layers at t-dt.
!                        (input variable for SL3TL scheme)
!                        (input/output variable for SL2TL scheme)
!          PUNLT9      - nonlinear term in U-equn at t-dt. (predictor)
!          PVNLT9      - nonlinear term in V-equn at t-dt. (predictor)
!          PTNLT9      - nonlinear term in T-equn at t-dt. (predictor)
!          PSPNLT9     - nonlinear term in continuity equn at t-dt. (predictor)
!          PVWVNLT9    - nonlinear term in "vwv"-equn at t-dt. (predictor)
!          PVWVTOPNLT9 - top nonlinear term in "vwv"-equn at t-dt. (predictor)
!          PSPDNLT9    - nonlinear term in "P-hat"-equn at t-dt. (predictor)
!          PYNLT9      - nonlinear term in Y-corr. s.-i. at t-dt. (predictor)
!          PNHXT9      - term X at t-dt if d4 used in NH. 
!          --- Diagnostic BBC in NH -------------------------------------------
!          --- (PCDBBCT9 and PCDPHIT9 only for 2tl PC, XIDT > 0) --------------
!          PDBBCT9     - (dgw_s/dt) at t-dt (predictor 2tl).
!          PDPHIT9     - (p/mRT) at t-dt (predictor 2tl).
!          PGWST9      - (gw_s) at t (for corrector 2tl).
!          PCDBBCT9    - (p/mRT) extrapolated at t+dt/2.
!          PCDPHIT9    - ((dgw_s/dt)/pressure depth) extrapolated at t+dt/2.
!          --------------------------------------------------------------------
!          PCUNLT9     - nonlinear term in U-equn at t. (corrector)
!          PCVNLT9     - nonlinear term in V-equn at t. (corrector)
!          PCTNLT9     - nonlinear term in T-equn at t. (corrector)
!          PCSPDNLT9   - nonlinear term in "P-hat"-equn at t. (corrector)
!          PCVWVNLT9   - nonlinear term in "vwv"-equn at t. (corrector)
!          PCVWVTOPNLT9- top nonlinear term in "vwv"-equn at t. (corrector)
!          PCSVDAUXT9  - term d3+X-d4 at t used if d4 in NH. (corrector)
!          PCSPNLT9    - nonlinear term in continuity-equn at t (corrector)

!          PCUNLT99    - nonlinear term in U-equn at t+dt/2. (corrector)
!          PCVNLT99    - nonlinear term in V-equn at t+dt/2. (corrector)
!          PCTNLT99    - nonlinear term in T-equn at t+dt/2. (corrector)
!          PCSPDNLT99  - nonlinear term in "P-hat"-equn at t+dt/2. (corrector)
!          PCVWVNLT99  - nonlinear term in "vwv"-equn at t+dt/2. (corrector)
!          PCVWVTOPNLT99 top nonlinear term in "vwv"-equn at t+dt/2. (corrector)
!          PCSPNLT99   - nonlinear term in continuity-equn at t+dt/2 (corrector)

!          PVCRSSAL9   - "rs/a" at t-dt (3TL) ot t (2TL) to be interpolat. at O.
!          PUL9        - SL quantity to be interpolated at O for U-wind eqn.
!          PVL9        - SL quantity to be interpolated at O for V-wind eqn.
!          PTL9        - SL quantity to be interpolated at O for "T" equation.
!          PGFLL9      - SL quantity for unified_treatment grid-point fields
!          PGFLSPL9    - spline representation of above
!          PCL9        - 3D SL quantity to be interpolated at O
!                        for the continuity equation.
!          PVWVL9      - SL quantity to be interpolated at O for "vwv" eqn.
!          PSVDAUXL9   - SL quantity to be interpolated at O for "d3" eqn.
!          PSPDL9      - SL quantity to be interpolated at O for "P" eqn.
!          PUL0        - second SL quantity to be
!                        interpolated (linearly) at O if NWLAG=3,
!                        for the U-wind equation.
!          PVL0        - second SL quantity to be
!                        interpolated (linearly) at O if NWLAG=3,
!                        for the V-wind equation.
!          PTL0        - second SL quantity to be
!                        interpolated (linearly) at O if NTLAG=3,
!                        for the temperature equation.
!          PX9         - 2D SL quantity to be interpolated at
!                        O for the continuity equation.
!          PSPDL0      - second SL quantity to be
!                        interpolated (linearly) at O if NSPDLAG=3,
!                        for the "P-hat" equation.
!          PVWVL0      - second SL quantity to be
!                        interpolated (linearly) at O if NSVDLAG=3,
!                        for the "vwv" equation.
!          PYL9        - SL quantity to be interpolated at
!                        O for the Y-term in s.-i. NH iterations.
!          PC[X]L9        - SL quantity to be interpolated at
!                        O for LPC_NOTR iterative schem
!          PULP9       - additional quantity in U-wind eqn for split physics
!                        to be interpolated at O (if LDSLPHY=.T. only).
!          PVLP9       - additional quantity in V-wind eqn for split physics
!                        to be interpolated at O (if LDSLPHY=.T. only).
!          PTLP9       - additional quantity in T eqn for split physics
!                        to be interpolated at O (if LDSLPHY=.T. only).
!          PGFLLP9     - additional quantity in unified_treatment grid-point fields
!                        for split physics
!          PUT1        - t+dt term and other final point terms for U-wind eqn.
!          PVT1        - t+dt term and other final point terms for V-wind eqn.
!          PTT1        - t+dt term and other final point terms for "T" eqn.
!          PSPT1       - t+dt term and other final point terms for contin. eqn.
!          PVWVT1      - t+dt term and other final point terms for "vwv" eqn.
!          PVWVTOPT1   - top t+dt term and other final point terms for "vwv" eqn.
!          PSVDAUXT1   - t+dt term and other final point terms for "d3" eqn.
!          PSPDT1      - t+dt term and other final point terms for "P" eqn.
!          PYT1        - t+dt term and other final point terms
!                        for the Y-term in s.i. NH iterations.
!          PC[X]T1     - t+dt term and other final point terms
!                        for PC_NOTR iterative scheme
!          PB2VCVWEI   - weight for vertical integrals, at "t", on layers.

!        OUTPUT:
!          PURL0       - U-component of the wind used for the
!                        research of the medium and origin points.
!                        (to be interpolated)
!          PVRL0       - V-component of the wind used for the
!                        research of the medium and origin points.
!                        (to be interpolated)
!          PWRL0       - etadot-component of the wind used for the
!                        research of the medium and origin points.
!                        (to be interpolated)
!          PURL9       - U-component of the wind to be interpolated at the
!                        origin point if L2TLFF=.T. with not lagged physics.
!          PVRL9       - V-component of the wind to be interpolated at the
!                        origin point if L2TLFF=.T. with not lagged physics.
!          PUSI        - Part of the t semi-implicit term evaluated at the
!                        final point in the U-wind equation.
!          PVSI        - Part of the t semi-implicit term evaluated at the
!                        final point in the V-wind equation.
!          PTSI        - Part of the t semi-implicit term evaluated at the
!                        final point in the temperature equation.
!          PVWVSI      - Part of the t semi-implicit term evaluated at the
!                        final point in the "vwv" equation.
!          PVWVTOPSI   - Part of the t semi-implicit term evaluated at the
!                        final point in the "vwv" equation (top).
!          PSPDSI      - Part of the t semi-implicit term evaluated at the
!                        final point in the pressure departure equation.
!          PSPSI       - Part of the t semi-implicit term evaluated at the
!                        final point in the continuity equation.
!          PURL        - U-component of the wind used for the
!                        research of the medium and origin points.
!                        (to be used at the arrival point) 
!          PVRL        - V-component of the wind used for the
!                        research of the medium and origin points.
!                        (to be used at the arrival point) 
!          PWRL        - "etadot"-component of the wind used for the
!                        research of the medium and origin points.
!                        (to be used at the arrival point) 
!          --- Diagnostic BBC in NH -------------------------------------------
!          PDBBCL9     - (dgw_s/dt)/pressure depth to be interpolated at O.
!          PDPHIL9     - (p/mRT) to be interpolated at O.
!          PGWSL9      - (gw_S) to be interpolated at O(L).
!          PDBBCT1     - (dgw_s/dt)/(pressure depth)_L at F.
!          PDPHIT1     - (p/mRT)_L at F.
!          --------------------------------------------------------------------
!          PB1_DEF0    - Rescaled horizontal deformation of the flow
!                        evaluated at instant "t",
!                        to be interpolated at the origin point.
!                        Used by SLHD scheme.
!          PB2_DEF0    - cf. PB1_DEF0 but evaluated at the final point F.

!        INPUT-TEST:
!          CDLOCK      - contains the name of the current subroutine;
!                        is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!           GNHSVD2W,GNHPDVD
!           LASURE,LASSIE,LANHSI,LAVENT,LATTEX,LATTE_BBC,LATTE_DEF,LATTE_PC,
!           LATTES,LATTEY,LAVABO
!           Called by CPG_DYN.

!     Reference.
!     ----------
!             Arpege documentation about semi-lagrangian scheme.

!     Author.
!     -------
!        K. YESSAD (METEO FRANCE/CNRM/GMAP) after routines
!          CPLGDY1 and LAGSIMP coded by Maurice IMBARD.

!     Modifications.
!     --------------
!        Original : FEBRUARY 1992.
!        D. Giard : 18.05.1992  : no "beta-term" if NNMI iteration
!        D. Giard : 30.10.1992  : CDCONF='M' for diabatic NNMI iteration
!        K. YESSAD and M. HORTAL: NOVEMBER 1992
!        K. YESSAD: DECEMBER 1992 (non interpolating vertical scheme and
!                   some cleaning, introduction of a decentering factor
!                   in semi-implicit terms and terms averaged along the
!                   semi-lagrangian trajectory).
!        K. YESSAD: MARCH 1993 (non interpolating vertical scheme with
!                   exact residual advections, option LVADRES=.T.).
!        Modified OCT 1993 by K. YESSAD: semi-implicit computations
!                                        with not reduced divergence.
!        Modified 93-12-14 by K. YESSAD: interpolations at medium point for
!                                      semi-lagrangian temperature equation.
!        Modified 93-12-21 by C. Temperton: interpolations at medium point for
!                                      semi-lagrangian moisture equation.
!        Modified 94-03-23 by M. Hortal: interpolations at medium point for
!                                      semi-lagrangian momentum equation.
!        Modified 94-05-12 by C. Temperton: spectral RT option
!        Modified 94-06-29 by C. Temperton: semi-implicit Coriolis terms
!        Modified 94-09-08 M.Tolstykh: modified decentering in semi-Lag scheme
!        Modified 94-11-12 by C. Temperton: introduction of LADVF switch
!        Modified 95-02-06 by C. Temperton: two-time-level scheme
!        Modified JAN 1995 by K. YESSAD:
!          - Delta m=1: harmonisation of surface
!            values of liquid water, ice and cloudiness with eulerian
!            computations (Z[X]SOL=0 instead of Z[X]SOL=P[X]T0(NFLEVG))
!            -> additional residual advections under switch IDPSFI=1.
!          - Constant part of decentering factor becomes VESLA for explicit
!            terms and vertical residual advections.
!        Modified JAN 1995 by R. BUBNOVA:
!          - Plane geometry in momentum equation.
!        Modified AUGUST 1995 by K. YESSAD:
!          - Modularisation: call to new routines LASURE, LASSIE, LAVENT, 
!            LATTEX, LATTES and LAVAUR + some cleaning and optimisations.
!          - Possibility of having differents decentering coefficients
!            for explicit and SI terms also in the two-time level scheme.
!          - Two-time level SL scheme for NLOSP=1.
!          - Modification in continuity equation to advect: 
!             ln(ps)+zcmslp0*phisol/(Ra*Tref) instead of ln(ps) if NLOSP=0.
!             ps+zcmslp0*(psref*phisol)/(Ra*Tref) instead of ps if NLOSP=1.
!            (after an idea of Tanguay/Ritchie). 
!          - Accurate version of two-time level semi-lagrangian scheme,
!            after Tolstykh and Janousek.
!          - Second-order decentering in two-time level scheme.
!          - Modified formulation of continuity equation according to
!            Tanguay/Ritchie and Temperton.
!          - Completion of F90 norms rewritting for loops. 
!        Modified 96-03-07 by C. Temperton: removal of time-filter in
!            the two-time-level scheme
!        Modified 96-04-16 by C. Temperton: "alternative averaging" in
!            the two-time-level scheme
!        Modified 96-03 by A. Untch : grid-point prognostic ozone (EC).
!        Modified MAY 1996 by M. JANOUSEK and R. BUBNOVA:
!          - Non hydrostatics.
!        Modified 96-08 by M. Hortal: New form of thermodynamic equation
!        Modified 96-10-23 by M. Hortal: L2TLFF passed to LATTEX
!        Modified OCT 1996 by K. YESSAD:
!          - Eulerian treatment of orography for T eqn: SLNI scheme.
!          - Removal of variable uncentering.
!        Modified JULY 1997 by P. Le Moigne:
!          - Dimensioning of OROGLL, OROGLM, OROGMM to NPROMNH
!        Modified November 1997 by R. Bubnova:  
!          - half-level wind computation moved up to CPG
!        Modified May 1998 by K. YESSAD: adaptation of L2TLFF to LAGPHY=.F..
!        Modified July 1998 by K. YESSAD and C. FISCHER: cleaning
!         - removal of options NODEC=2, L2TLAW=T, L2TLAT=T
!         - merge of VESLA and VESL into VESL
!         - reordering dummy arguments in a more convenient and logical way.
!         - (PVIDT9,PVIDT0) renamed into (PDIVT9,PDIVT0).
!         - complete declaration of dummy arguments.
!         - correction of false comments.
!        Modified 98-05-26 by E. Holm: Order of ozone changed in call,
!            and in calls to LATTEX, LAVAUR, and LAVABO.
!        Modified 98-12-18 by I. GOSPODINOV and K. YESSAD: option LELTRA.
!        Modified 98-12-04 by K. YESSAD: New option 'lradvtoro'.
!        Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!        Modified 99-06-07 by I. GOSPODINOV and K. YESSAD: physics for LELTRA.
!        Modified 99-08-16 by C. Temperton: removal of NVINTSL, LVADL
!        Modified 99-11-18 by C. Temperton: allow LSPO3 + LSLAG
!        Modified Nov 1999 by K. YESSAD: cleaning
!         - LASSIE and LANHSI rewritten using SI.. routines => less arguments.
!         - removal of useless dummy arguments in "gnhpdvd"
!         - replace "pevel" by "psdvbc" in "lattes" to avoid the re-computation
!           of a vertical integral of divergence already computed in "gpcty".
!        Modified April 2000 by Malgorzata Szczech:
!         - bug corrections for thermodynamical ozon.
!         - add option "lhvo3" for thermodynamical ozon.
!        Modified 00-11-06 by C. Temperton: bugfix for ozone advection.
!        Modified 01-06-22 by K. YESSAD:
!         - relaxation of thin layer hypothesis.
!         - correct false or ambiguous comments.
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        R. El Khatib : 01-08-07 Pruning options
!        J.Vivoda 03-2002 PC schemes for NH dynamics (LPC_XXXX keys)
!        P.Smolikova 02-09-30 : variable d4 in NH
!        Modified 08-2002 C. Smith : use "w" as prognostic variable in the
!         semi-lag advection of vertical divergence in the NH model.
!        P.Smolikova 03-01-31 : variable d4 in 2tl PC NH
!        Modified 2003-03-16 M.Hamrud/M.Hortal - Revised data flow (GFL)
!        F. Vana 03-08-25 : new vertical profile of diffusion.
!        P.Smolikova 08-2003 : option LRDBBC.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!  ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * INPUT:
LOGICAL           ,INTENT(IN)    :: LDNHSITER 
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCRSSA9F(NPROMVC,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRES9F(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDT9(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDAUXT9(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT9(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT9(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT9L(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT9M(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT9L(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT9M(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT9L(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT9M(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLHU9(NPROMNH,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLHV9(NPROMNH,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCRSSA0F(NPROMVC,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCASRS0F(NPROMVC,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCASRS0H(NPROMVC,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCW0F(NPROMVC,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL(NPROMA,NFLEVG,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDT0(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDAUXT0(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT0(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT0(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0L(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0L(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0L(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT0L(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT0L(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDIVT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVORT0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0M(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT0M(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT0M(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRES0(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRES0F(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLHU0(NPROMNH,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLHV0(NPROMNH,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAP(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNPR0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLNPR9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALPH0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRRED0(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRTR0(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVEL(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVVEL(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSDVBC(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRTL(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRTM(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGPHL(NPROMNH,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGPHM(NPROMNH,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGRAWL(NPROMNH,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGRAWM(NPROMNH,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDL(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORI(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORIC(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POMVRL(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POMVRM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRATAX(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRATAH(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROG(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGLL(NPROMNH) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGMM(NPROMNH) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGLM(NPROMNH) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PEDOTT9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVCASRS9F(NPROMVC,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUNLT9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVNLT9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTNLT9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPNLT9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVWVNLT9(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVWVTOPNLT9(NPROMNH_GWADV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDNLT9(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PYNLT9(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PNHXT9(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDBBCT9(NPROMNH) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDPHIT9(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGWST9(NPROMNH) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCDBBCT9(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCDPHIT9(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCUNLT9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCVNLT9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCTNLT9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCSPDNLT9(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCVWVNLT9(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCVWVTOPNLT9(NPROMNH_GWADV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCSVDAUXT9(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCSPNLT9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCUNLT99(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCVNLT99(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCTNLT99(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCSPDNLT99(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCVWVNLT99(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCVWVTOPNLT99(NPROMNH_GWADV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCSPNLT99(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVCRSSAL9(NPROMVC,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUL9(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVL9(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTL9(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLL9(NPROMA,NFLSA:NFLEN,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLSPL9(NPROMA,NFLSA:NFLEN,YGFL%NDIM_SPL) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCL9(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVWVL9(NPROMNH,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSVDAUXL9(NPROMNH,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDL9(NPROMNH,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUL0(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVL0(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTL0(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PX9(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVWVL0(NPROMNH,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDL0(NPROMNH,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PYL9(NPROMNH,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCU9(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCV9(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCT9(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCSPD9(NPROMNH,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCSVD9(NPROMNH,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCSP9(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PULP9(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVLP9(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTLP9(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLLP9(NPROMA,NFLSA:NFLEN,YGFL%NUMFLDS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPT1(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVWVT1(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVWVTOPT1(NPROMNH_GWADV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSVDAUXT1(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDT1(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PYT1(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCUT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCVT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCTT1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCSPDT1(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCSVDT1(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCSPT1(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PB2VCVWEI(NPROMVC,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PURL0(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVRL0(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWRL0(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PURL9(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVRL9(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUSI(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVSI(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTSI(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVWVSI(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVWVTOPSI(NPROMNH_GWADV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDSI(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPSI(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PURL(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVRL(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWRL(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDBBCL9(NPROMNH,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDPHIL9(NPROMNH,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGWSL9(NPROMNH) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDBBCT1(NPROMNH) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PDPHIT1(NPROMNH) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB1_DEF0(NPROMA,NFLSA:NFLEN) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB2_DEF0(NPROMA,NFLEVG) 
CHARACTER(LEN=6)  ,INTENT(IN)    :: CDLOCK 
! * dimensions.
! * quantities linked with timestep
! * t-dt quantities.
! * t quantities.
! * other t quantities.
! * geographical quantities.
! * INPUT/OUTPUT.
! * Quantities for extrapolations in 2TLSL scheme.
! * Quantities for interpolations.
! * t+dt final point provisional quantities.
! * OUTPUT:
! * INPUT-TEST:
!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IDPSFI, IYLAG

! * computed in GNHGW9:
REAL(KIND=JPRB),ALLOCATABLE :: ZGWT9(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZGWT0(:,:)
! * computed in GNHPDVD:
REAL(KIND=JPRB) :: ZD3Y0 (NPROMNH,NFLEVG)
REAL(KIND=JPRB) :: ZD3Y9 (NPROMNH,NFLEVG)
REAL(KIND=JPRB) :: ZTNDPD(NPROMNH,NFLEVG)
REAL(KIND=JPRB) :: ZTNDVD(NPROMNH,NFLEVG)
REAL(KIND=JPRB),ALLOCATABLE :: ZTNDGW(:,:)
REAL(KIND=JPRB) :: Z3DIVG(NPROMNH,NFLEVG)

! * Diagnostic BBC in NH:
REAL(KIND=JPRB),ALLOCATABLE :: ZDBBC(:)
REAL(KIND=JPRB),ALLOCATABLE :: ZDPHI(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZGWS(:)

! * computed in LASURE:
REAL(KIND=JPRB) :: ZBETA, ZBT, ZDTS2, ZESGM, ZESGP, ZUSA
REAL(KIND=JPRB) :: ZREDIV(NPROMA)
! * computed in LASSIE or LANHSI:
REAL(KIND=JPRB) :: ZBDT(NPROMA)
REAL(KIND=JPRB) :: ZGAGT0L(NPROMA,NFLEVG),ZGAGT0M(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZGAGT9L(NPROMA,NFLEVG),ZGAGT9M(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZLPD0(NPROMNH,NFLEVG),ZLPD9(NPROMNH,NFLEVG)
REAL(KIND=JPRB),ALLOCATABLE :: ZDPD0(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZDPD9(:,:)
REAL(KIND=JPRB) :: ZSDIV0(NPROMA),ZSDIV9(NPROMA)
REAL(KIND=JPRB) :: ZSPDS0 (NPROMNH,NFLEVG),ZSPDS9(NPROMNH,NFLEVG)
REAL(KIND=JPRB) :: ZTOD0(NPROMA,NFLEVG),ZTOD9(NPROMA,NFLEVG)
! * computed in LATTEX and LATTES.
REAL(KIND=JPRB) :: ZMOY1U(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZMOY1V(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZMOY1T(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZMOY1SP(NPROMA,NFLEVG)
REAL(KIND=JPRB),ALLOCATABLE :: ZMOY1SPD(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZMOY1VWV(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZMOY1VWVTOP(:)
! * used if LNHDYN and NVDVAR=4.
REAL(KIND=JPRB),ALLOCATABLE :: ZXM(:,:)
REAL(KIND=JPRB),ALLOCATABLE :: ZX0(:,:)

LOGICAL :: LL2TLFF1,  LLSETTLS, LLCT
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "gnhpdvd.intfb.h"
#include "gnhsvd2gw.intfb.h"
#include "lanhsi.intfb.h"
#include "lassie.intfb.h"
#include "lasure.intfb.h"
#include "latte_bbc.intfb.h"
#include "latte_def.intfb.h"
#include "lattepc.intfb.h"
#include "lattes.intfb.h"
#include "lattex.intfb.h"
#include "lattey.intfb.h"
#include "lavabo.intfb.h"
#include "lavent.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('LACDYN',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'LACDYN') CALL ABOR1('LACDYN: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       0.    ALLOCATIONS:
!              ------------

IF( LNHDYN )THEN
  IF ( LGWADV ) THEN
    ALLOCATE( ZDPD0(NPROMNH,0:NFLEVG) )
    ALLOCATE( ZDPD9(NPROMNH,0:NFLEVG) )
    ALLOCATE( ZTNDGW(NPROMNH,0:NFLEVG) )
    ALLOCATE( ZGWT0(NPROMNH,0:NFLEVG) )
    ALLOCATE( ZGWT9(NPROMNH,0:NFLEVG) )
    ALLOCATE( ZMOY1VWVTOP(NPROMNH) )
  ENDIF
  ALLOCATE( ZMOY1SPD(NPROMNH,NFLEVG) )
  ALLOCATE( ZMOY1VWV(NPROMNH,NFLEVG) )
  IF ( NVDVAR == 4) THEN
    ALLOCATE( ZXM(NPROMNH,NFLEVG) )
    ALLOCATE( ZX0(NPROMNH,NFLEVG) )
  ENDIF
  IF (LRDBBC) THEN
    ALLOCATE( ZDBBC(NPROMNH) )
    ALLOCATE( ZDPHI(NPROMNH,NFLEVG) )
    ALLOCATE( ZGWS(NPROMNH) )
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS:
!              ----------------------------

LLCT=LPC_FULL.AND.CDCONF == 'S'

IF (LNHDYN) THEN

  IF ( LGWADV ) THEN
!   * compute "gw" from "d".
!     - This code cannot still be used for nvdvar==4
!       (need to compute ZD3Y0 before calling GNHSVD2GW).
!       The call of GNHSVD2GW has to be moved later in GNHPDVD
!       between the computation of term "Y" and the computation
!       of the RHS of "w" equation.
!     - This code is currently valid for LVSLWBC=F, LVERCOR=F.
!     - For SL3TL a computation of ZD3Y9 has to be done in
!       the future (ZD3Y0 is provisional in the call).
    CALL GNHSVD2GW(&
     ! --- INPUT ----------------------------------
     & KSTART,KPROF,&
     & PSPT0,PTT0,PSPDT0,&
     & POROGL,POROGM,&
     & PUT0(1,NFLEVG),PVT0(1,NFLEVG),ZD3Y0,PSVDT0,&
     ! --- OUTPUT ---------------------------------
     & ZGWT0)  
    IF (.NOT.LTWOTL) THEN
      CALL GNHSVD2GW(&
       ! --- INPUT ----------------------------------
       & KSTART,KPROF,&
       & PSPT9,PTT9,PSPDT9,&
       & POROGL,POROGM,&
       & PUT9(1,NFLEVG),PVT9(1,NFLEVG),ZD3Y0,PSVDT9,&
       ! --- OUTPUT ---------------------------------
       & ZGWT9)  
    ENDIF
  ENDIF

  CALL GNHPDVD(NPROMA,NPROMNH,KSTART,KPROF,NFLEVG,&
   & LSLAG,LTWOTL,LRPLANE,LVSLWBC,LGWADV,&
   & RG,SIDPHI,SITLAF,SIDELP,SIRDEL,&
   & PRCORI,PRATAX,PRATAH,&
   & POROGL,POROGM,POROGLL,POROGMM,POROGLM,&
   & PUT0,PVT0,PLHU0,PLHV0,PUT9,PVT9,PLHU9,PLHV9,&
   & PDIVT0,PEVEL,PVVEL,PRDELP,PLNPR0,PLNPR9,&
   & PRES0F,PRES9F,PRTR0,PRRED0,&
   & PSPDT0,PSVDT0,PSVDAUXT0,PTT9,PSPDT9,PSVDT9,&
   & PKAP,PSGRTL,PSGRTM,PGPHL,PGPHM,PGRAWL,PGRAWM,&
   & PVORT0,PUT0L,PVT0L,&
   & PALPH0,&
   & ZTNDPD,ZTNDVD,ZTNDGW,Z3DIVG,ZD3Y0,ZD3Y9,&
   & ZDBBC,ZDPHI,ZGWS,&
   & 'GNHPDVD')  

  IF (LRDBBC.AND.LTWOTL.AND.LPC_FULL) THEN
    IF (LLCT) THEN
      ZGWS(1:NPROMNH)=PGWST9(1:NPROMNH)
    ELSE
      PGWST9(1:NPROMNH)=ZGWS(1:NPROMNH)
    ENDIF
  ENDIF

  IF (LTWOTL.AND.(NVDVAR == 4)) THEN
    IF (.NOT.LLCT) THEN
    ! predictor step or normal SI step
      IF (LPC_NESC.OR.(NSTEP <= 0)) THEN
        ZXM(KSTART:KPROF,1:NFLEVG)=ZD3Y0(KSTART:KPROF,1:NFLEVG)
      ELSEIF (LSETTLS) THEN
        ZXM(KSTART:KPROF,1:NFLEVG)=2.0_JPRB*ZD3Y0(KSTART:KPROF,1:NFLEVG) &
         & -PNHXT9(KSTART:KPROF,1:NFLEVG)  
      ELSE
        ZXM(KSTART:KPROF,1:NFLEVG)=1.5_JPRB*ZD3Y0(KSTART:KPROF,1:NFLEVG) &
         & -0.5_JPRB*PNHXT9(KSTART:KPROF,1:NFLEVG)  
      ENDIF
      ZX0(KSTART:KPROF,1:NFLEVG)=ZD3Y0(KSTART:KPROF,1:NFLEVG)
      PNHXT9(KSTART:KPROF,1:NFLEVG)=ZD3Y0(KSTART:KPROF,1:NFLEVG)
    ELSE
    ! corrector step
      ZXM(KSTART:KPROF,1:NFLEVG)=ZD3Y0(KSTART:KPROF,1:NFLEVG)
      ZX0(KSTART:KPROF,1:NFLEVG)=PNHXT9(KSTART:KPROF,1:NFLEVG)
    ENDIF
  ENDIF

ENDIF

CALL LASURE(CDCONF,BETADT,LSIDG,&
 & NPROMA,KSTART,KPROF,NFLEVG,RSTRET,PDT,VESL,&
 & LEPHYS,LMPHYS,LAGPHY,NDPSFI,L2TLFF,&
 & PGM,&
 & ZDTS2,ZBETA,ZBT,&
 & IDPSFI,LL2TLFF1,&
 & ZBDT,ZREDIV,ZESGP,ZESGM &
 & )  
ZUSA=1.0_JPRB/RA

!     ------------------------------------------------------------------

!*       2.    COMPUTATION OF THE LINEAR TERMS FOR SEMI-IMPLICIT SCHEME.
!              ---------------------------------------------------------

IF (LNHDYN) THEN

  CALL LANHSI(NPROMA,KSTART,KPROF,NFLEVG,&
   & LTWOTL,LSPRT,LIMPF,&
   & RD,RG,SITR,SITRA,&
   & PUT0,PVT0,PDIVT0,PGFL(1,1,YQ%MP),PGFL(1,1,YL%MP),&
   & PGFL(1,1,YI%MP),PSVDT0,PSPDT0,&
   & PUT9,PVT9,PDIVT9,PGFL(1,1,YQ%MP9),PGFL(1,1,YL%MP9),&
   & PGFL(1,1,YI%MP9),PSVDT9,PSPDT9,&
   & PTT0L,PTT0M,PSPT0L,PSPT0M,PSPDT0L,PSPDT0M,&
   & PTT9L,PTT9M,PSPT9L,PSPT9M,PSPDT9L,PSPDT9M,&
   & PRCORI,ZREDIV,&
   & ZSDIV0,ZSDIV9,ZTOD0,ZTOD9,&
   & ZGAGT0L,ZGAGT0M,ZGAGT9L,ZGAGT9M,&
   & ZSPDS0,ZSPDS9,ZLPD0,ZLPD9,ZDPD0,ZDPD9,&
   & 'LANHSI' &
   & )  

ELSE

  CALL LASSIE(NPROMA,KSTART,KPROF,NFLEVG,&
   & LTWOTL,LSPRT,LIMPF,RD,&
   & PUT0,PVT0,PDIVT0,PGFL(1,1,YQ%MP),PGFL(1,1,YL%MP),PGFL(1,1,YI%MP),&
   & PUT9,PVT9,PDIVT9,PGFL(1,1,YQ%MP9),PGFL(1,1,YL%MP9),PGFL(1,1,YI%MP9),&
   & PTT0L,PTT0M,PSPT0L,PSPT0M,&
   & PTT9L,PTT9M,PSPT9L,PSPT9M,&
   & PRCORI,&
   & ZSDIV0,ZSDIV9,ZTOD0,ZTOD9,&
   & ZGAGT0L,ZGAGT0M,ZGAGT9L,ZGAGT9M &
   & )  

ENDIF

!     ------------------------------------------------------------------

!*       3.    COMPUTATION OF THE WIND COMPONENTS NECESSARY FOR SL TRAJECTORY.
!              ---------------------------------------------------------------

IF( .NOT.LDNHSITER )THEN

  LLSETTLS=LSETTLS.AND.(.NOT.LELTRA)
  CALL LAVENT(CDCONF,&
   & NPROMA,NPROMVC,KSTART,KPROF,NFLEVG,NFLSA,NFLEN,&
   & NSTEP,LTWOTL,LL2TLFF1,LLSETTLS,LELTRA,&
   & LFULLIMP,LVERCOR,LVERTFE,&
   & ZUSA,&
   & PVCASRS0F,&
   & PSGRTL,PSGRTM,ZDTS2,BCOR_VERT,PRCORI,PRCORIC,&
   & PGNORDL,PGNORDM,&
   & VETAH,PRDELP,PEVEL,PVCW0F,&
   & PUT0,PVT0,PUT9,PVT9,&
   & PUL9,PVL9,&
   & PEDOTT9,PVCASRS9F,&
   & PURL0,PVRL0,PWRL0,PURL9,PVRL9,&
   & PURL ,PVRL ,PWRL,&
   & 'LAVENT')  

ENDIF

!     ------------------------------------------------------------------

!*       4.    COMPUTATION OF THE 3D-EQUATIONS RIGHT-HAND SIDE TERMS.
!              ------------------------------------------------------

!        4.1:  general case:

CALL LATTEX(LDNHSITER,CDCONF,&
 & NPROMA,NPROMVC,NPROMNH,NPROMNH_GWADV,KSTART,KPROF,NFLEVG,NFLSA,NFLEN,&
 & NWLAG,NTLAG,NSPDLAG,NSVDLAG,&
 & LNHDYN,&
 & LVERTFE,LVERCOR,&
 & ZDTS2,ZBT,ZBDT,XIDT,BCOR_HORIZ,BCOR_VERT,&
 & NSTEP,LTWOTL,LSETTLS,LADVF,LADVFW,&
 & ZESGP,ZESGM,&
 & PVCRSSA0F,PVCASRS0F,PVCRSSA9F,PVCW0F,&
 & ZGAGT0L,ZGAGT0M,ZTOD0,ZSPDS0,ZLPD0,ZDPD0,&
 & ZGAGT9L,ZGAGT9M,ZTOD9,ZSPDS9,ZLPD9,ZDPD9,&
 & PSGRTL,PSGRTM,PGNORDL,PGNORDM,PRCORI,PRCORIC,POMVRL,POMVRM,RCMSLP0,&
 & POROG,POROGL,POROGM,RTSUR,RD,RCORDIH,RCORDIF,&
 & PKAP,PVVEL,PRDELP,PEVEL,&
 & Z3DIVG,ZTNDPD,ZTNDVD,ZTNDGW,&
 & PUT0,PVT0,PTT0,PGFL,&
 & PSPDT0,PSVDT0,PSVDAUXT0,ZGWT0,ZD3Y0,&
 & PUT9,PVT9,PTT9,&
 & PSPDT9,PSVDT9,PSVDAUXT9,ZGWT9,ZD3Y9,ZXM,ZX0,&
 & PUNLT9  ,PVNLT9  ,PTNLT9  ,PSPDNLT9  ,PVWVNLT9,PVWVTOPNLT9,&
 & PCUNLT9 ,PCVNLT9 ,PCTNLT9 ,PCSPDNLT9 ,PCVWVNLT9,PCVWVTOPNLT9,&
 & PCSVDAUXT9,&
 & PCUNLT99,PCVNLT99,PCTNLT99,PCSPDNLT99,PCVWVNLT99,PCVWVTOPNLT99,&
 & PUL0,PVL0,PTL0,PSPDL0,PVWVL0,&
 & PUL9,PVL9,PTL9,PGFLL9,PGFLSPL9,&
 & PSPDL9,PVWVL9,PSVDAUXL9,PVCRSSAL9,&
 & PUT1,PVT1,PTT1,PSPDT1,PVWVT1,PVWVTOPT1,PSVDAUXT1,&
 & PUSI,PVSI,PTSI,PSPDSI,PVWVSI,PVWVTOPSI,&
 & ZMOY1U,ZMOY1V,ZMOY1T,ZMOY1SPD,ZMOY1VWV,ZMOY1VWVTOP,&
 & 'LATTEX')  

!        4.2:  Additional quantities required in the NH model
!              for option LRDBBC=T:

IF (LNHDYN.AND.LRDBBC) THEN
  CALL LATTE_BBC( &
   ! --- INPUT --------------------------------------------------
   & CDCONF,&
   & NPROMNH,KSTART,KPROF,NFLEVG,NFLSA,NFLEN,&
   & ZDTS2,XIDT,NSTEP,ZESGP,ZESGM,&
   & ZDBBC,ZDPHI,ZGWS,PGWST9,&
   ! --- INPUT/OUTPUT -------------------------------------------
   & PDBBCT9,PDPHIT9,PCDBBCT9,PCDPHIT9,&
   ! --- OUTPUT -------------------------------------------------
   & PDBBCL9,PDPHIL9,PGWSL9,PDBBCT1,PDPHIT1,&
   ! --- INPUT-TEST ---------------------------------------------
   & 'LATTE_BBC')  
ENDIF

!     ------------------------------------------------------------------

!*       5.    COMPUTATION OF THE 2D-EQUATIONS RIGHT-HAND SIDE TERMS.
!              ------------------------------------------------------
CALL LATTES(LDNHSITER,CDCONF,LVERCOR,&
 & NPROMA,NPROMVC,KSTART,KPROF,NFLEVG,NFLSA,NFLEN,&
 & NVLAG,ZDTS2,ZBDT,XIDT,BCOR_VERT,&
 & RCMSLP0,RTSUR,RD,&
 & NSTEP,LTWOTL,&
 & LSETTLS,&
 & ZESGP,ZESGM,&
 & PVCRSSA0F,PVCASRS0F,PVCASRS0H,&
 & VDELB,POROG,POROGL,POROGM,&
 & ZSDIV0,ZSDIV9,PSDVBC,PRES0,&
 & PUT0,PVT0,PSPT0,PSPT0L,PSPT0M,PSPT9,&
 & PSPNLT9,PCSPNLT9,PCSPNLT99,PCL9,PX9,&
 & PSPT1,PB2VCVWEI,PSPSI,ZMOY1SP,&
 & 'LATTES')  

!     ------------------------------------------------------------------

!*       6.    COMPUTATION OF "DEF0" AND STORE IT IN "SLBUF1" AND "SLBUF2.
!              -----------------------------------------------------------

IF (LSLHD) THEN
  ! - remark: for a PC scheme, the test needs to be checked, it is not sure
  !   that we need this calculation for both predictor and corrector steps.
  CALL LATTE_DEF( &
   ! --- INPUT -----------------------------------------------------------
   & NPROMA,KSTART,KPROF,NFLEVG,NFLSA,NFLEN,&
   & PUT0L,PVT0L,PVORT0,PDIVT0,&
   ! --- OUTPUT ----------------------------------------------------------
   & PB1_DEF0,PB2_DEF0,&
   ! --- INPUT-TEST ------------------------------------------------------
   & 'LATTE_DEF')  
ENDIF

!     ------------------------------------------------------------------

!*       7.    PREDICTOR-CORRECTOR SCHEME.
!              ---------------------------

IF (LNHDYN.AND.LPC_OLD) THEN

  IYLAG=3
  CALL LATTEY(NPROMA,KSTART,KPROF,NFLEVG,NFLSA,NFLEN,IYLAG,&
   & ZBT,NSTEP,LTWOTL,LSETTLS,XIDT,&
   & ZESGP,ZESGM,&
   & ZD3Y0,ZD3Y9,PYNLT9,PYL9,PYT1,&
   & 'LATTEY')  

ELSEIF( LPC_NOTR )THEN

! * currently not coded for lgwadv=true

  CALL LATTEPC(LDNHSITER,&
   & NPROMA,NPROMNH,KSTART,KPROF,NFLEVG,NFLSA,&
   & NFLEN,NWLAG,NTLAG,NSPDLAG,NSVDLAG,LNHDYN,&
   & ZBT,ZBDT,XIDT,NSTEP,LTWOTL,LPC_NESC,LSETTLS,&
   & LADVF,ZESGP,ZESGM,&
   !---------------------------------
   ! JV input
   !---------------------------------
   & ZGAGT0L,ZGAGT0M,ZTOD0,ZSPDS0,ZLPD0,&
   & ZMOY1U,ZMOY1V,ZMOY1T,ZMOY1SPD,ZMOY1VWV,&
   !---------------------------------
   ! for continuity equation
   !---------------------------------
   & NVLAG,ZSDIV0,VDELB,ZMOY1SP,&
   !---------------------------------
   ! JV input/output 
   !---------------------------------
   & PCUNLT9,PCVNLT9,PCTNLT9,&
   & PCSPDNLT9,PCVWVNLT9,PCSPNLT9,&
   & PCU9,PCV9,PCT9,PCSPD9,PCSVD9,PCSP9,&
   & PCUT1,PCVT1,PCTT1,PCSPDT1,PCSVDT1,PCSPT1 &
   & )      

  ! transfer of corrective terms into PB2 buffer
  IF( LDNHSITER )THEN
    PUT1  = PCUT1
    PVT1  = PCVT1
    PTT1  = PCTT1
    IF( LNHDYN )THEN
      PSPDT1= PCSPDT1
      PVWVT1= PCSVDT1
    ENDIF
    PSPT1 = PCSPT1
  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*       8.    UPPER AND LOWER LATERAL BOUNDARIES CONDITIONS.
!              ----------------------------------------------
IF( .NOT. LDNHSITER )THEN

  CALL LAVABO(NPROMA,NPROMNH,NPROMVC,KSTART,KPROF,NFLEVG,NFLSA,NFLEN,&
   & NVLAG,NWLAG,NTLAG,NSVDLAG,NSPDLAG,&
   & LNHDYN,&
   & LSLPHY,LL2TLFF1,&
   & LVERCOR,LADVFW,&
   & PUL9,PVL9,PTL9,PGFLL9,PCL9,&
   & PVWVL9,PSPDL9,PYL9,&
   !---- iterative schemes arrays  ( jv, 03/2002 ) --
   & PCU9  ,PCV9 ,PCT9,&
   & PCSPD9,PCSVD9,PCSP9,&
   !-------------------------------------------------
   & PVCRSSAL9,&
   & PUL0,PVL0,PTL0,PVWVL0,PSPDL0,&
   & PURL0,PVRL0,PWRL0,PURL9,PVRL9,&
   & PULP9,PVLP9,PTLP9,PGFLLP9,&
   & 'LAVABO')  

ENDIF

!     ------------------------------------------------------------------

!*       9.    DEALLOCATIONS:
!              --------------

IF( LNHDYN )THEN
  IF ( LGWADV ) THEN
    IF (ALLOCATED(ZDPD0)) DEALLOCATE(ZDPD0)
    IF (ALLOCATED(ZDPD9)) DEALLOCATE(ZDPD9)
    IF (ALLOCATED(ZTNDGW)) DEALLOCATE(ZTNDGW)
    IF (ALLOCATED(ZGWT0)) DEALLOCATE(ZGWT0)
    IF (ALLOCATED(ZGWT9)) DEALLOCATE(ZGWT9)
  ENDIF
  IF (ALLOCATED(ZMOY1SPD)) DEALLOCATE(ZMOY1SPD)
  IF (ALLOCATED(ZMOY1VWV)) DEALLOCATE(ZMOY1VWV)
  IF (ALLOCATED(ZMOY1VWVTOP)) DEALLOCATE(ZMOY1VWVTOP)
  IF ( NVDVAR == 4) THEN
    IF (ALLOCATED(ZXM)) DEALLOCATE(ZXM)
    IF (ALLOCATED(ZX0)) DEALLOCATE(ZX0)
  ENDIF
  IF (LRDBBC) THEN
    IF (ALLOCATED(ZDBBC)) DEALLOCATE(ZDBBC)
    IF (ALLOCATED(ZDPHI)) DEALLOCATE(ZDPHI)
    IF (ALLOCATED(ZGWS))  DEALLOCATE(ZGWS)
  ENDIF
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LACDYN',1,ZHOOK_HANDLE)
END SUBROUTINE LACDYN
