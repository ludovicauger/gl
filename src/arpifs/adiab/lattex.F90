SUBROUTINE LATTEX( &
 ! --- INPUT --------------------------------------------------
 & KPROMA,KPROMVC,KPROMDLW,KPROMDLR,KPROMNH,KSTART,KPROF,KFLEV,KFLSA,&
 & KFLEN,KWLAG,KTLAG,KSPDLAG,KSVDLAG,&
 & LDNHDYN,&
 & LDVERTFE,&
 & PDTS2,PBT,PBDT,PXI,&
 & KSTEP,LDTWOTL,LDSETTLS,&
 & LDADVF,LDADVFW,&
 & PESGP,PESGM,&
 & PVCRSSA0F,PVCASRS0F,PVCRSSA9F,PRDLR0,PRDLR9,PVCW0F,PWDLW0F,&
 & PGAGT0L,PGAGT0M,PTOD0,PSPDS0,PLPD0,PDPD0,&
 & PGAGT9L,PGAGT9M,PTOD9,PSPDS9,PLPD9,PDPD9,&
 & PSGRTL,PSGRTM,&
 & PGNORDL,PGNORDM,&
 & PRCORI,PRCORIC,POMVRL,POMVRM,PCMSLP0,&
 & POROG,POROGL,POROGM,PTSUR,PRD,PCORDIH,PCORDIF,&
 & PKAP,PVVEL,PRDELP,PEVEL,&
 & P3DIVG,PTNDPD,PTNDVD,PTNDGW,&
 & PUT0,PVT0,PTT0,PGFL,&
 & PSPDT0,PSVDT0,PNHXT0,PGWT0,&
 & PUT9,PVT9,PTT9,&
 & PSPDT9,PSVDT9,PNHXT9,PGWT9,&
 ! --- INPUT/OUTPUT -------------------------------------------
 & PGMVNHXT9,&
 & PUNLT9,PVNLT9,PTNLT9,PSPDNLT9,PVWVNLT9,&
 & PCUNLT9,PCVNLT9,PCTNLT9,PCSPDNLT9,PCVWVNLT9,&
 & PCGWT9 ,&
 & PCUNLT99,PCVNLT99,PCTNLT99,PCSPDNLT99,PCVWVNLT99,&
 & PUL0,PVL0,PTL0,PSPDL0,PVWVL0,&
 & PUL9,PVL9,PTL9,PGFLL9,PGFLSPL9,&
 & PSPDL9,PVWVL9,PNHXL9,PRSSAL9,&
 & PUT1,PVT1,PTT1,PSPDT1,PVWVT1,PGMVNHXT1,&
 ! --- OUTPUT -------------------------------------------------
 & PUSI,PVSI,PTSI,PSPDSI,PVWVSI,&
 & PMOY1U,PMOY1V,PMOY1T,PMOY1SPD,PMOY1VWV,PEXTRA,&
 ! --- INPUT-TEST ---------------------------------------------
 & CDLOCK)  

!**** *LATTEX*   Semi-Lagrangian scheme.
!                Computation of the t and t-dt useful quantities
!                 at grid-points. Equations for tri-dimensional
!                 variables.
!                Abbreviation "vwv" stands for "vertical wind variable".

!     Purpose.
!     --------
!        * This subroutine computes the equation quantities to be
!          interpolated at each grid-point of the colocation grid
!          (Gauss grid at all levels).
!          The terms considered here are the explicit terms and
!          the explicit part of the semi-implicit scheme (terms
!          previously computed in LASSIE or LANHSI).
!          Equations considered here are equations for tri-dimensional
!          variables: momentum, temperature, moisture, liquid water, ice,
!          cloudiness, extra-GFL and anhydrostatic variables equations.
!        * Remark 1: when an alternate averaging is used for linear terms
!          in the 2TL SL scheme, the first timestep is treated differently
!          (first order uncentering), no uncentering is applied to the
!          total term ("cursive A") and the term saved in P[X]NLT9
!          is [ (Delta t/2) ("cursive A" - (1 + xidt) beta "cursive B") ]
!          instead of [ (Delta t/2) ("cursive A" - beta "cursive B") ].
!        * Remark 2: for lsettls=true, uncentering is applied to
!          the 'stable' extrapolation if vesl > 0 to avoid instability
!          in the momentum equation.
!        * Remark 3: for lnh_pdvd.and.lgwadv=true in the NH model, variable
!          "gw" is advected instead of "d-hat"; it is advected at
!          half levels if lvfe_gw=f, full levels if lvfe_gw=t.
!          That means that PDPD0,PDPD9,PTNDGW,PGWT0,PGWT9 contain:
!          - half level values 0 to nflevg-1 if LVFE_GW=F.
!          - full level values 1 to nflevg if LVFE_GW=T.
!        * Remark 4: for PC schemes:
!          - this routine is called for nsiter=0.
!          - this routine is called for the predictor of lpc_old.
!          - this routine is called for the predictor of lpc_full.
!          - this routine is called for the corrector of lpc_full.

!**   Interface.
!     ----------
!        *CALL* *LATTEX(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA      - horizontal dimension.
!          KPROMVC     - horizontal dim. for arrays used only if "lvercor=T".
!          KPROMDLW    - horizontal dim. for arrays used only if "lrwsdlw=T".
!          KPROMDLR    - horizontal dim. for arrays used only if "lrwsdlr=T".
!          KPROMNH     - horizontal dimension of some NH working arrays
!                        (KPROMNH=KPROMA if LDNHDYN). 
!          KSTART      - first element of work.
!          KPROF       - depth of work.
!          KFLEV       - number of layers.
!          KFLSA       - lower number of layer for arrays with extra-layers.
!          KFLEN       - upper number of layer for arrays with extra-layers.
!          KWLAG       - type of SL discretisation for momentum equation.
!          KTLAG       - type of SL discretisation for temperature equation.
!          KSPDLAG     - type of SL discretisation for "P-hat" equation.
!          KSVDLAG     - type of SL discretisation for "d-hat" equation.
!          LDNHDYN     - .T.: non hydrostatic model; .F.: hydrostatic model.
!          LDVERTFE    - .T.: finite elements for vertical discretisations.
!          PDTS2       - 0.5*time step for the first time-integration step of
!                        a leap-frog scheme or all time-integration steps of
!                        a two-time level scheme; time step for the following
!                        time-integration steps of a leap-frog scheme.
!          PBT         - PDTS2*BETADT (BETADT is in YOMDYN).
!          PBDT        - PBT if semi-implicit scheme with unreduced
!                        divergence, PBT*(c**2/GM**2) if semi-implicit
!                        scheme with reduced divergence.
!          PXI         - coeff. for "alternative averaging" in 2TL scheme.
!          KSTEP       - Number of the current time-step.
!          LDTWOTL     - .T./.F.: Two-time level/Three-time level SL scheme.
!          LDSETTLS    - .T./.F.: Stable/Conventional extrapolations for SL2TL.
!          LDADVF      - .T./.F.: (Rochas implicit)/(No Rochas implicit)
!                        formulation for "- 2 Omega Vec V" Coriolis term.
!          LDADVFW     - .T./.F.: (Rochas implicit)/(No Rochas implicit)
!                        formulation for "- 2 Omega Vec W k" Coriolis term.
!          PESGP       - (1 + uncentering factor).
!          PESGM       - (1 - uncentering factor).
!          PVCRSSA0F   - "rs/a" on layers at t.
!          PVCASRS0F   - "a/rs" on layers at t.
!          PVCRSSA9F   - "rs/a" on layers at t-dt.
!          PRDLR0      - array containing "r/a", "a/r", "grad(r/a)" at t.
!          PRDLR9      - array containing "r/a", "a/r" at t-dt.
!          PVCW0F      - pseudo-vertical velocity "W = Drs/Dt" on layers at t.
!          PWDLW0F     - vertical velocity "w = Dr/Dt" on layers at t.
!          PGAGT0L     - semi-implicit term at time t for U-wind equation.
!          PGAGT0M     - semi-implicit term at time t for V-wind equation.
!          PTOD0       - semi-implicit term at time t for temperature equation.
!          PSPDS0      - semi-implicit term at time t for "P-hat" equation.
!          PLPD0       - semi-implicit term at time t for "d-hat" equation.
!          PDPD0       - semi-implicit term at time t for "gw" equation.
!          PGAGT9L     - semi-implicit term at time t-dt for U-wind equation.
!          PGAGT9M     - semi-implicit term at time t-dt for V-wind equation.
!          PTOD9       - semi-implicit term at time t-dt for temperature eqn.
!          PSPDS9      - semi-implicit term at time t-dt for "P-hat" equation.
!          PLPD9       - semi-implicit term at time t-dt for "d-hat" equation.
!          PDPD9       - semi-implicit term at time t-dt for "gw" equation.
!          PSGRTL      - semi-reduced zonal compon. of the pressure force grad.
!          PSGRTM      - semi-reduced merid compon. of the pressure force grad.
!          PGNORDL     - zonal component ("Gnordl") of the unit vector
!                        directed towards the true North pole.
!          PGNORDM     - meridian component ("Gnordm") of the unit vector
!                        directed towards the true North pole.
!          PRCORI      - Coriolis parameter "f = 2 Omega sin(theta)".
!          PRCORIC     - 2 Omega cos(theta).
!          POMVRL      - zonal component of "2 Omega vec a k".
!          POMVRM      - meridian component of "2 Omega vec a k".
!          PCMSLP0     - coefficient for Tanguay/Ritchie modification.
!          POROG       - surface orography.
!          POROGL      - zonal component of "rssavnabla(surf orography)"
!          POROGM      - meridian component of "rssavnabla(surf orography)"
!          PTSUR       - Reference surface temperature (standard atmosphere).
!          PRD         - Dry air constant.
!          PCORDIH     - Values for the new thermodynamic eq. at half levels
!          PCORDIF     - Values for the new thermodynamic eq. at full levels
!          PKAP        - "R/cp" on layers at t.
!          PVVEL       - "omega/prehyd" on layers a t.
!          PRDELP      - "1/(pressure depth of layers)" at t.
!          PEVEL       - "etadot (d prehyd/d eta)" on interlayers at t.
!          P3DIVG      - true 3D divergence on layers at t.
!          PTNDPD      - adiabatic term in RHS of "P-hat" equation.
!          PTNDVD      - adiabatic term in RHS of "d-hat" equation.
!          PTNDGW      - adiabatic term in RHS of "gw" equation.
!          PUT0        - U-component of the wind on layers at t.
!          PVT0        - V-component of the wind on layers at t.
!          PTT0        - temperature on layers at t.
!          PGFL        - unified_treatment grid-point fields
!          PSPDT0      - "P-hat" on layers at t.
!          PSVDT0      - "d-hat" on layers at t.
!          PNHXT0      - "X" on layers at t, diagnosed in CPG_GP.
!          PGWT0       - "gw" at t (LGWADV=T only; layers: see in CPG_GP).
!          PUT9        - U-component of the wind on layers at t-dt.
!          PVT9        - V-component of the wind on layers at t-dt.
!          PTT9        - temperature on layers at t-dt.
!          PSPDT9      - "P-hat" on layers at t-dt.
!          PSVDT9      - "d-hat" on layers at t-dt.
!          PNHXT9      - "X" on layers at t-dt, diagnosed in CPG_GP.
!          PGWT9       - "gw" at t-dt (LGWADV=T only; layers: see in CPG_GP).

!        INPUT/OUTPUT:
!          PGMVNHXT9   - "X" from the starting time-level stored at GMV
!                        T9 between predictor and corrector steps.
!          PUNLT9      - nonlinear term in U-equn at t-dt. (predictor)
!          PVNLT9      - nonlinear term in V-equn at t-dt. (predictor)
!          PTNLT9      - nonlinear term in T-equn at t-dt. (predictor)
!          PSPDNLT9    - nonlinear term in "P-hat"-equn at t-dt. (predictor)
!          PVWVNLT9    - nonlinear term in "vwv"-equn at t-dt. (predictor)

!          PCUNLT9     - nonlinear term in U-equn at t. (corrector)
!          PCVNLT9     - nonlinear term in V-equn at t. (corrector)
!          PCTNLT9     - nonlinear term in T-equn at t. (corrector)
!          PCSPDNLT9   - nonlinear term in "P-hat"-equn at t. (corrector)
!          PCVWVNLT9   - nonlinear term in "vwv"-equn at t. (corrector)
!          PCGWT9      - storage for gw(t) for GWADV scheme (corrector)

!          PCUNLT99    - nonlinear term in U-equn at t+dt/2. (corrector)
!          PCVNLT99    - nonlinear term in V-equn at t+dt/2. (corrector)
!          PCTNLT99    - nonlinear term in T-equn at t+dt/2. (corrector)
!          PCSPDNLT99  - nonlinear term in "P-hat"-eqn at t+dt/2. (corrector)
!          PCVWVNLT99  - nonlinear term in "vwv"-equn at t+dt/2. (corrector)

!          PUL0        - second SL quantity to be
!                        interpolated (linearly) at O if KWLAG=3,
!                        for the U-wind equation.
!          PVL0        - second SL quantity to be
!                        interpolated (linearly) at O if KWLAG=3,
!                        for the V-wind equation.
!          PTL0        - second SL quantity to be
!                        interpolated (linearly) at O if KTLAG=3,
!                        for the temperature equation.
!          PSPDL0      - second SL quantity to be
!                        interpolated (linearly) at O if KSPDLAG=3,
!                        for the "P-hat" equation.
!          PVWVL0      - second SL quantity to be
!                        interpolated (linearly) at O if KSVDLAG=3,
!                        for the "vwv" equation.
!          PUL9        - SL quantity to be interpolated at O for U-wind eqn.
!          PVL9        - SL quantity to be interpolated at O for V-wind eqn.
!          PTL9        - SL quantity to be interpolated at O for "T" equation.
!          PGFLL9      - SL quantity for unified_treatment grid-point fields
!          PGFLSPL9     - Spline representation of PO3L9.
!          PSPDL9      - SL quantity to be interpolated at O for "P-hat" eqn.
!          PVWVL9      - SL quantity to be interpolated at O for "vwv" eqn.
!          PNHXL9      - SL quantity to be interpolated at O for "X" eqn.
!          PRSSAL9     - "rs/a" (if lvercor=T) or "r/a" (if (lrwsdlw.and.lrwsdlr)=T)
!                        at t-dt (3TL) or t (2TL) to be interpolated at O.
!          PUT1        - t+dt term and other final point terms for U-wind eqn.
!          PVT1        - t+dt term and other final point terms for V-wind eqn.
!          PTT1        - t+dt term and other final point terms for "T" eqn.
!          PSPDT1      - t+dt term and other final point terms for "P-hat" eqn.
!          PVWVT1      - t+dt term and other final point terms for "vwv" eqn.
!          PGMVNHXT1   - t+dt term and other final point terms for "d3" eqn.

!        OUTPUT:
!          P[X]SI      - Variables P[X]SI (where [X] is U,V,T,SPD,SVD): 
!                        Part of the t semi-implicit term evaluated at the
!                        final point in the equation for variable [X], match
!                        with the notation [ - beta (Delta t/2) "cursive B" ]
!                        of the documentation.
!                        * PUSI for U-wind equation.
!                        * PVSI for V-wind equation.
!                        * PTSI for temperature equation.
!                        * PSPDSI for "P-hat" equation.
!                        * PVWVSI for "vwv" equation.
!          PMOY1[X]    - For a variable X:
!                        PMOY1[X] is the total RHS term at time t,
!                        match with the notation
!                        [ (Delta t/2) "cursive" A ] of the documentation.
!          PEXTRA      -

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
!           none
!           Called by LACDYN.

!     Reference.
!     ----------
!             Arpege documentation about semi-Lagrangian scheme.

!     Author.
!     -------
!        K. YESSAD (METEO FRANCE/CNRM/GMAP) after old part 3.2 of LACDYN. 
!        DO loops have been updated according to F90 norms.

! Modifications
! -------------
!   Original : AUGUST 1995.
!   K. YESSAD (MARCH 1996): add option LDCORAN.
!   K. YESSAD, R. BUBNOVA and M. JANOUSEK (APRIL 1996):
!     - Non hydrostatic scheme.
!   Clive Temperton 96-03-06 : removal of time-filtering in 2TL scheme
!   A. Untch 96-03 : grid-point prognostic ozone (EC)
!   Clive Temperton 96-04-16 : "alternative averaging" in 2TL scheme
!   Clive Temperton/M. Hortal 96-10-23 : analytic treatment of
!                   Coriolis term in 2TL semi-Lagrangian scheme
!     for hydrostatic model.
!   Modified OCT 1996 by K. YESSAD: removal of variable uncentering,
!     arrays PESGP, PESGM, PESGA, PESGP, PESGM, PESGA become scalar.
!   C. Temperton 97-02-24: modified first timestep when XIDT>0
!   M. Charron (June 1998): LSETTLS for NH variables
!   K. YESSAD (July 1998): cleaning
!    - removal of options NODEC=2, L2TLAW=T, L2TLAT=T
!    - merge of VESLA and VESL into VESL
!    - clearer writing of options LSETTLS=T/F
!    - clearer writing of options XIDT>0/VESL>0
!    - add uncentering in the stable extrapolation (under LDSETTLS)
!      when VESL>0 to avoid instability in the momentum equation.
!    - rewrite code in a more vectorisable way.
!   E. Holm 98-05-26: Order of ozone changed in call. 
!   Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!   K. YESSAD 14-10-1999: inhibit stable extrapolation in wind-eqn
!    if LSETTLS=T and VESL>0 (because deteriorates scores).
!   C. Temperton 00-03-24: repair LSETTLS (case PXI=0 and VESL=0)
!   K. YESSAD 15-11-1999: rewrite SL3TL like SL2TL.
!   M. SZCZECH 00-02-24: ozone - LDGPO3 -> LDADVO3.
!   Modified 01-06-22 by K. YESSAD:
!    - relaxation of thin layer hypothesis.
!    - correct false or ambiguous comments.
!   Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!   J.Vivoda (03-2002) - rationalization, PC schemes for NH dynamics
!                        (LPC_XXXX keys)
!                      - introduction of LATTEX_DNT and LATTEX_TNT routines
!   Modified 02-09-30 P. Smolikova : variable d4 in NH
!   Modified 08-2002 C. Smith : use "w" as prognostic variable in the
!    semi-lag advection of vertical divergence in the NH model.
!   Modified 03-01-31 P. Smolikova : variable d4 in 2tl PC NH
!   A. Untch 01-08-10: transforms to b-spline space for cubic spline 
!                      interpolation in the vertical
!   Modified 2003-03-16 M.Hamrud/M.Hortal - Revised data flow (GFL)
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   M.Hortal 01-Dec-2003 Introduce the possibility of extra-fields coming
!    from the dynamics
!   09-Jun-2004 J. Masek   NH cleaning (LPC_NOTR, LFULLIMP)
!   01-Jul-2004 K. Yessad  Make clearer the tests for PC scheme + optimization.
!   A.Untch June 2005: Rayleigh friction
!   12-Jan-2005 K. Yessad  Move calc. of (ZXM,ZX0,PNHXT9) from LACDYN to LATTEX
!   23-Feb-2005 J. Vivoda  GWADV scheme for 2TL PC NESC scheme
!   11-Jul-2005 R. Brozkova cleaning d4 subvariants
!   14-Oct-2005 Y. Bouteloup SL computation of CVGQ for French physics
!   K. Yessad 07-02-2007: Splitting alti/surf for (gw) in NH+LGWADV.
!   K. Yessad 07-03-2007: Remove useless (gw)_surf interpolations in NH+LGWADV.
!   K. Yessad 22-08-2007: Simplify data flux for NVDVAR=4
!   K. Yessad 22-08-2007: Bug correction (NH, NVDVAR=4, LSETTLS, corrector).
!   K. Yessad 09-10-2007: NH: fix calculation of ZMOY1T for VFE.
!   N. Wedi and K. Yessad (Nov 2007): ND4SYS=2 to improve NH model stability.
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
! End Modifications
!------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMCT0   , ONLY : LPC_FULL ,LPC_NESC ,LPC_CHEAP,LRFRIC   ,LVERCOR
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : NCURRENT_ITER, RKRF
USE YOMDYNA  , ONLY : LGWADV   ,NPDVAR   ,NVDVAR   ,ND4SYS   ,LNH_PDVD , &
 & LNH_GEOGW,LRWSDLW  ,LRWSDLR
USE YOMGEM   , ONLY : VDELB    ,VBH      ,VBF 
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOM_YGFL , ONLY : YGFL     ,YGFLC,YCVGQ,YQ
USE YOMDPHY  , ONLY : NVEXTRDYN
USE PAR_RDLR , ONLY : JP_ASRF  ,JP_RSAF  ,JP_DIMR0 ,JP_DIMR9

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMVC 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMDLW
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMDLR
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMNH 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLSA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KWLAG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTLAG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSPDLAG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSVDLAG 
LOGICAL           ,INTENT(IN)    :: LDNHDYN 
LOGICAL           ,INTENT(IN)    :: LDVERTFE 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDTS2 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBDT(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXI 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP 
LOGICAL           ,INTENT(IN)    :: LDTWOTL 
LOGICAL           ,INTENT(IN)    :: LDSETTLS 
LOGICAL           ,INTENT(IN)    :: LDADVF 
LOGICAL           ,INTENT(IN)    :: LDADVFW 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PESGP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PESGM 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCRSSA0F(KPROMVC,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCASRS0F(KPROMVC,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCRSSA9F(KPROMVC,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDLR0(KPROMDLR,0:KFLEV,JP_DIMR0)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDLR9(KPROMDLR,0:KFLEV,JP_DIMR9)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCW0F(KPROMVC,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWDLW0F(KPROMDLW,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGAGT0L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGAGT0M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTOD0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDS0(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLPD0(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDPD0(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGAGT9L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGAGT9M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTOD9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDS9(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLPD9(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDPD9(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRTL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRTM(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGNORDM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORI(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORIC(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POMVRL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POMVRM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCMSLP0 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROG(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSUR 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRD 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCORDIH(0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCORDIF(KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAP(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVVEL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVEL(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: P3DIVG(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTNDPD(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTNDVD(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTNDGW(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL(KPROMA,KFLEV,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT0(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDT0(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNHXT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGWT0(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT9(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDT9(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNHXT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGWT9(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVNHXT9(KPROMNH,KFLEV)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUNLT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVNLT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTNLT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDNLT9(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVWVNLT9(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCUNLT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCVNLT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCTNLT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCSPDNLT9(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCVWVNLT9(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCGWT9(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCUNLT99(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCVNLT99(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCTNLT99(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCSPDNLT99(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCVWVNLT99(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUL0(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVL0(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTL0(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDL0(KPROMNH,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVWVL0(KPROMNH,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLL9(KPROMA,KFLSA:KFLEN,YGFL%NUMFLDS_SL1)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLSPL9(KPROMA,KFLSA:KFLEN,YGFL%NDIM_SPL) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDL9(KPROMNH,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVWVL9(KPROMNH,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PNHXL9(KPROMNH,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRSSAL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDT1(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVWVT1(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVNHXT1(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUSI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVSI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTSI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDSI(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVWVSI(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMOY1U(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMOY1V(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMOY1T(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMOY1SPD(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMOY1VWV(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PEXTRA(KPROMA,KFLEV,NVEXTRDYN) ! Argument NOT used
CHARACTER(LEN=6)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

REAL(KIND=JPRB)               ::  ZWT0(KPROMA)
REAL(KIND=JPRB) , ALLOCATABLE ::  ZUSI9(:,:)
REAL(KIND=JPRB) , ALLOCATABLE ::  ZVSI9(:,:)
REAL(KIND=JPRB) , ALLOCATABLE ::  ZTSI9(:,:)
REAL(KIND=JPRB) , ALLOCATABLE ::  ZSPDSI9(:,:)
REAL(KIND=JPRB) , ALLOCATABLE ::  ZVWVSI9(:,:)
REAL(KIND=JPRB)               ::  ZMBF(KFLEV)
REAL(KIND=JPRB)               ::  ZMDELB(KFLEV)

INTEGER(KIND=JPIM) :: JLEV, JGFL, JROF

LOGICAL :: LLSETTLSW, LLCT, LLCTC

!     -------------------------------------------------------
!     Variables depending on second-order uncentering "xidt":
!       - first timestep: ZXIGM=1-xidt; ZXIGP=1+xidt
!       - other timesteps: ZXIGM=ZXIGP=1+xidt
REAL(KIND=JPRB) :: ZXIGM, ZXIGP
!     -------------------------------------------------------

REAL(KIND=JPRB) :: ZCMSLP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "lattex_dnt.intfb.h"
#include "lattex_tnt.intfb.h"
#include "vspltrans.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LATTEX',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LATTEX') CALL ABOR1('LATTEX: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*      1.  PRELIMINARY INITIALISATIONS.
!       --------------------------------

!       1.1  Allocate arrays for 3TL scheme:

IF(.NOT.LDTWOTL)THEN
  ALLOCATE( ZUSI9(KPROMA,KFLEV))
  ALLOCATE( ZVSI9(KPROMA,KFLEV))
  ALLOCATE( ZTSI9(KPROMA,KFLEV))
  IF( LDNHDYN )THEN
    ALLOCATE( ZSPDSI9(KPROMNH,KFLEV))
    ALLOCATE( ZVWVSI9(KPROMNH,KFLEV))
  ENDIF
ENDIF

!       1.2  Scalar initialisations:

LLCT =LPC_FULL .AND. NCURRENT_ITER > 0  ! corrector step
LLCTC=LPC_CHEAP .AND. NCURRENT_ITER > 0

ZCMSLP=PCMSLP0/(PRD*PTSUR)
IF (KSTEP <= 0) THEN
  ZXIGM=(1.0_JPRB-PXI)
  ZXIGP=(1.0_JPRB+PXI)
ELSE
  ZXIGM=(1.0_JPRB+PXI)
  ZXIGP=(1.0_JPRB+PXI)
ENDIF

!     ------------------------------------------------------------------

!*      2.  TREATMENT OF GMV VARIABLES.
!       -------------------------------

!*       2.1   Momentum equation.

! * LDSETTLS is replaced by LLSETTLSW=.FALSE. for wind-eqn if VESL>0 because
!   stable extrapolation deteriorates scores without improving stability.

IF (PESGP > PESGM) THEN
  LLSETTLSW=.FALSE.
ELSE
  LLSETTLSW=LDSETTLS
ENDIF

DO JLEV=1,KFLEV

  DO JROF=KSTART,KPROF
    PUSI(JROF,JLEV)=PBT*PGAGT0L(JROF,JLEV)
    PVSI(JROF,JLEV)=PBT*PGAGT0M(JROF,JLEV)
  ENDDO
  ! * Add pressure gradient term in the wind equation.
  !   Convert semi-reduced pressure gradient term into geographical pressure
  !   gradient term before adding by multiplying it by "a/rs".
  IF (LVERCOR) THEN
    DO JROF=KSTART,KPROF
      PMOY1U(JROF,JLEV) = -PDTS2*PVCASRS0F(JROF,JLEV)*PSGRTL(JROF,JLEV)
      PMOY1V(JROF,JLEV) = -PDTS2*PVCASRS0F(JROF,JLEV)*PSGRTM(JROF,JLEV)
    ENDDO
  ELSEIF (LRWSDLR) THEN
    DO JROF=KSTART,KPROF
      PMOY1U(JROF,JLEV) = -PDTS2*PRDLR0(JROF,JLEV,JP_ASRF)*PSGRTL(JROF,JLEV)
      PMOY1V(JROF,JLEV) = -PDTS2*PRDLR0(JROF,JLEV,JP_ASRF)*PSGRTM(JROF,JLEV)
    ENDDO
  ELSE
    DO JROF=KSTART,KPROF
      PMOY1U(JROF,JLEV) = -PDTS2*PSGRTL(JROF,JLEV)
      PMOY1V(JROF,JLEV) = -PDTS2*PSGRTM(JROF,JLEV)
    ENDDO
  ENDIF
  ! * Add Rayleigh friction
  IF(LRFRIC) THEN
    DO JROF=KSTART,KPROF
      PMOY1U(JROF,JLEV) = PMOY1U(JROF,JLEV)-PDTS2*RKRF(JLEV)*PUT0(JROF,JLEV)
    ENDDO
  ENDIF
  ! * Add "- 2 Omega vec V" explicit contribution when required.
  IF (.NOT.LDADVF) THEN
    DO JROF=KSTART,KPROF
      PMOY1U(JROF,JLEV)=PMOY1U(JROF,JLEV)+PDTS2*PRCORI(JROF)*PVT0(JROF,JLEV)
      PMOY1V(JROF,JLEV)=PMOY1V(JROF,JLEV)-PDTS2*PRCORI(JROF)*PUT0(JROF,JLEV)
    ENDDO
  ENDIF
  ! * Add "- 2 Omega vec W k" explicit contribution when required.
  IF (LVERCOR.AND.(.NOT.LDADVFW)) THEN
    DO JROF=KSTART,KPROF
      PMOY1U(JROF,JLEV)=PMOY1U(JROF,JLEV)-PDTS2* &
       & PGNORDM(JROF)*PRCORIC(JROF)*PVCW0F(JROF,JLEV)
      PMOY1V(JROF,JLEV)=PMOY1V(JROF,JLEV)+PDTS2* &
       & PGNORDL(JROF)*PRCORIC(JROF)*PVCW0F(JROF,JLEV)
    ENDDO
  ELSEIF (LRWSDLW.AND.(.NOT.LDADVFW)) THEN
    DO JROF=KSTART,KPROF
      PMOY1U(JROF,JLEV)=PMOY1U(JROF,JLEV)-PDTS2* &
       & PGNORDM(JROF)*PRCORIC(JROF)*PWDLW0F(JROF,JLEV)
      PMOY1V(JROF,JLEV)=PMOY1V(JROF,JLEV)+PDTS2* &
       & PGNORDL(JROF)*PRCORIC(JROF)*PWDLW0F(JROF,JLEV)
    ENDDO
  ENDIF
  ! * Add "- 2 Omega vec (1-a/rs) V" residual explicit contrib when required.
  IF (LVERCOR.AND.LDADVF.AND.(.NOT.LDADVFW)) THEN
    DO JROF=KSTART,KPROF
      PMOY1U(JROF,JLEV)=PMOY1U(JROF,JLEV) &
       & +PDTS2*PRCORI(JROF)*PVT0(JROF,JLEV)*(1.0_JPRB-PVCASRS0F(JROF,JLEV))
      PMOY1V(JROF,JLEV)=PMOY1V(JROF,JLEV) &
       & -PDTS2*PRCORI(JROF)*PUT0(JROF,JLEV)*(1.0_JPRB-PVCASRS0F(JROF,JLEV))
    ENDDO
  ENDIF
  ! * Add "- 2 Omega vec (1-a/r) V" residual explicit contrib when required.
  IF (LRWSDLW.AND.LRWSDLR.AND.LDADVF.AND.(.NOT.LDADVFW)) THEN
    DO JROF=KSTART,KPROF
      PMOY1U(JROF,JLEV)=PMOY1U(JROF,JLEV) &
       & +PDTS2*PRCORI(JROF)*PVT0(JROF,JLEV) &
       & *(1.0_JPRB-PRDLR0(JROF,JLEV,JP_ASRF))
      PMOY1V(JROF,JLEV)=PMOY1V(JROF,JLEV) &
       & -PDTS2*PRCORI(JROF)*PUT0(JROF,JLEV) &
       & *(1.0_JPRB-PRDLR0(JROF,JLEV,JP_ASRF))
    ENDDO
  ENDIF
  ! * Add "- 2 Omega vec (a/rs-1) V" residual explicit contrib when required.
  IF (LVERCOR.AND.(.NOT.LDADVF).AND.LDADVFW) THEN
    DO JROF=KSTART,KPROF
      PMOY1U(JROF,JLEV)=PMOY1U(JROF,JLEV) &
       & +PDTS2*PRCORI(JROF)*PVT0(JROF,JLEV)*(PVCASRS0F(JROF,JLEV)-1.0_JPRB)
      PMOY1V(JROF,JLEV)=PMOY1V(JROF,JLEV) &
       & -PDTS2*PRCORI(JROF)*PUT0(JROF,JLEV)*(PVCASRS0F(JROF,JLEV)-1.0_JPRB)
    ENDDO
  ENDIF
  ! * Add "- 2 Omega vec (a/r-1) V" residual explicit contrib when required.
  IF (LRWSDLW.AND.LRWSDLR.AND.(.NOT.LDADVF).AND.LDADVFW) THEN
    DO JROF=KSTART,KPROF
      PMOY1U(JROF,JLEV)=PMOY1U(JROF,JLEV) &
       & +PDTS2*PRCORI(JROF)*PVT0(JROF,JLEV) &
       & *(PRDLR0(JROF,JLEV,JP_ASRF)-1.0_JPRB)
      PMOY1V(JROF,JLEV)=PMOY1V(JROF,JLEV) &
       & -PDTS2*PRCORI(JROF)*PUT0(JROF,JLEV) &
       & *(PRDLR0(JROF,JLEV,JP_ASRF)-1.0_JPRB)
    ENDDO
  ENDIF

ENDDO

IF (LDTWOTL) THEN
  
  CALL LATTEX_DNT(&
   & KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,KSTEP,&
   & LLSETTLSW,&
   & KWLAG ,PESGP, PESGM,PXI  ,ZXIGP ,ZXIGM,&
   & PUT0  , PUT9,&
   & PMOY1U,&
   & PUSI , PUNLT9, PUT1  ,PUL0   ,PUL9,&
   & PCUNLT9, PCUNLT99 &
   & )
  
  CALL LATTEX_DNT(&
   & KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,KSTEP,&
   & LLSETTLSW,&
   & KWLAG ,PESGP, PESGM ,PXI  ,ZXIGP ,ZXIGM,&
   & PVT0  , PVT9,&
   & PMOY1V,&
   & PVSI , PVNLT9, PVT1  ,PVL0   ,PVL9,&
   & PCVNLT9, PCVNLT99 &
   & )
  
  IF(LVERCOR.AND.LDADVFW.AND.(.NOT.LLCTC)) THEN
    ! need to interpolate "rs/a" (instant t) at O.
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        PRSSAL9(JROF,JLEV)=PRSSAL9(JROF,JLEV)+PVCRSSA0F(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF
  IF (LRWSDLW.AND.LRWSDLR.AND.LDADVFW.AND.(.NOT.LLCTC)) THEN
    ! need to interpolate "r/a" (instant t) at O.
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        PRSSAL9(JROF,JLEV)=PRSSAL9(JROF,JLEV)+PRDLR0(JROF,JLEV,JP_RSAF)
      ENDDO
    ENDDO
  ENDIF
  
ELSE
  
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ZUSI9(JROF,JLEV)=PBT*PGAGT9L(JROF,JLEV)
      ZVSI9(JROF,JLEV)=PBT*PGAGT9M(JROF,JLEV)
    ENDDO
  ENDDO
  
  CALL LATTEX_TNT( KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,&
   & KWLAG , PESGP , PESGM,&
   & PUT9,&
   & PMOY1U, ZUSI9,&
   & PUSI  , PUT1  ,PUL0   ,PUL9   &
   & )
  
  CALL LATTEX_TNT( KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,&
   & KWLAG , PESGP , PESGM,&
   & PVT9,&
   & PMOY1V, ZVSI9,&
   & PVSI  , PVT1  ,PVL0   ,PVL9   &
   & )
  
  IF(LVERCOR.AND.LDADVFW) THEN
    ! need to interpolate "rs/a" (instant t-dt) at O.
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        PRSSAL9(JROF,JLEV)=PRSSAL9(JROF,JLEV)+PVCRSSA9F(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF
  IF (LRWSDLW.AND.LRWSDLR.AND.LDADVFW.AND.(.NOT.LLCTC)) THEN
    ! need to interpolate "r/a" (instant t-dt) at O.
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        PRSSAL9(JROF,JLEV)=PRSSAL9(JROF,JLEV)+PRDLR9(JROF,JLEV,JP_RSAF)
      ENDDO
    ENDDO
  ENDIF

ENDIF
  
IF(LDADVF.AND.(.NOT.LDADVFW)) THEN
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      PUT1(JROF,JLEV)=PUT1(JROF,JLEV)-POMVRL(JROF)
      PVT1(JROF,JLEV)=PVT1(JROF,JLEV)-POMVRM(JROF)
    ENDDO
  ENDDO
ENDIF

!*       2.2   Temperature equation.

DO JLEV=1,KFLEV

  DO JROF=KSTART,KPROF
    PTSI(JROF,JLEV)=PBDT(JROF)*PTOD0(JROF,JLEV)
  ENDDO

  ! * compute PMOY1T
  IF(LDVERTFE) THEN
    DO JROF=KSTART,KPROF
      ZWT0(JROF)=PEVEL(JROF,JLEV)*PRDELP(JROF,JLEV)
    ENDDO
  ELSE
    DO JROF=KSTART,KPROF
      ZWT0(JROF)=0.5_JPRB*(PEVEL(JROF,JLEV)&
       & +PEVEL(JROF,JLEV-1))*PRDELP(JROF,JLEV)
    ENDDO
  ENDIF
  DO JROF=KSTART,KPROF
    PMOY1T(JROF,JLEV)=&
     & PDTS2*ZCMSLP*PCORDIF(JLEV)*PUT0(JROF,JLEV)*POROGL(JROF)&
     & +PDTS2*ZCMSLP*PCORDIF(JLEV)*PVT0(JROF,JLEV)*POROGM(JROF)
  ENDDO
  IF(LVERCOR) THEN
    ! take account of the fact that (POROGL,POROGM) contain (rs/a)*nabla(orog)
    ! and that we need to use nabla(orog).
    DO JROF=KSTART,KPROF
      PMOY1T(JROF,JLEV)=PMOY1T(JROF,JLEV)*PVCASRS0F(JROF,JLEV)
    ENDDO
  ENDIF
  IF(LRWSDLR) THEN
    ! take account of the fact that (POROGL,POROGM) contain (r/a)*nabla(orog)
    ! and that we need to use nabla(orog).
    DO JROF=KSTART,KPROF
      PMOY1T(JROF,JLEV)=PMOY1T(JROF,JLEV)*PRDLR0(JROF,JLEV,JP_ASRF)
    ENDDO
  ENDIF
  IF (LDNHDYN) THEN
    DO JROF=KSTART,KPROF
      PMOY1T(JROF,JLEV)=PMOY1T(JROF,JLEV)&
       & +PDTS2*(1.0_JPRB-( 1.0_JPRB/(1.0_JPRB-PKAP(JROF,JLEV)) ))&
       & *PTT0(JROF,JLEV)*P3DIVG(JROF,JLEV) &
       & +PDTS2*ZCMSLP*(PCORDIH(JLEV)-PCORDIH(JLEV-1))*ZWT0(JROF)*POROG(JROF)
    ENDDO
  ELSE
    DO JROF=KSTART,KPROF
      PMOY1T(JROF,JLEV)=PMOY1T(JROF,JLEV)&
       & +PDTS2*PKAP(JROF,JLEV)*PTT0(JROF,JLEV)*PVVEL(JROF,JLEV)&
       & +PDTS2*ZCMSLP*(PCORDIH(JLEV)-PCORDIH(JLEV-1))*ZWT0(JROF)*POROG(JROF)
    ENDDO
  ENDIF

ENDDO

IF (LDTWOTL) THEN
  
  CALL LATTEX_DNT(&
   & KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,KSTEP,&
   & LDSETTLS,&
   & KTLAG ,PESGP, PESGM, PXI  ,ZXIGP ,ZXIGM,&
   & PTT0  , PTT9,&
   & PMOY1T,&
   & PTSI , PTNLT9, PTT1  ,PTL0   ,PTL9,&
   & PCTNLT9, PCTNLT99 &
   & )
  
ELSE
  
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ZTSI9(JROF,JLEV)=PBDT(JROF)*PTOD9(JROF,JLEV)
    ENDDO
  ENDDO
  
  CALL LATTEX_TNT( KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,&
   & KTLAG , PESGP , PESGM,&
   & PTT9,&
   & PMOY1T, ZTSI9,&
   & PTSI  , PTT1  ,PTL0   ,PTL9   &
   & )
  
ENDIF

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    PTT1(JROF,JLEV)=PTT1(JROF,JLEV)-PCORDIF(JLEV)*ZCMSLP*POROG(JROF)
  ENDDO
  IF (.NOT.LLCTC) THEN
    DO JROF=KSTART,KPROF
      PTL9(JROF,JLEV)=PTL9(JROF,JLEV)+PCORDIF(JLEV)*ZCMSLP*POROG(JROF)
    ENDDO
  ENDIF
ENDDO

!*       2.3   Anhydrostatic variables equations: "pressure departure".

IF (LDNHDYN) THEN

  DO JLEV=1,KFLEV

    DO JROF=KSTART,KPROF
      PSPDSI(JROF,JLEV)=PBDT(JROF)*PSPDS0(JROF,JLEV)
      PMOY1SPD(JROF,JLEV)=PDTS2*PTNDPD(JROF,JLEV)
    ENDDO

    IF (LNH_GEOGW .AND. NPDVAR==4) THEN
      ! Apply a Tanguay-Ritchie correction like we do for temperature
      !  equation: advect (Phi - B Phi_surf) instead of Phi in order
      !  to advect a variable less sensitive to orography.
      IF(LDVERTFE) THEN
        DO JROF=KSTART,KPROF
          ZWT0(JROF)=PEVEL(JROF,JLEV)*PRDELP(JROF,JLEV)
        ENDDO
        ZMBF(JLEV)=-VBF(JLEV)
      ELSE
        DO JROF=KSTART,KPROF
          ZWT0(JROF)=0.5_JPRB*(PEVEL(JROF,JLEV)&
           & +PEVEL(JROF,JLEV-1))*PRDELP(JROF,JLEV)
        ENDDO
        ZMBF(JLEV)=-0.5_JPRB*(VBH(JLEV)+VBH(JLEV-1))
      ENDIF
      ZMDELB(JLEV)=-VDELB(JLEV)
      ! Probably something to add later here for deep-layer equations.
      DO JROF=KSTART,KPROF
        PMOY1SPD(JROF,JLEV)=PMOY1SPD(JROF,JLEV)+&
         & PDTS2*ZCMSLP*ZMBF(JLEV)*PUT0(JROF,JLEV)*POROGL(JROF)&
         & +PDTS2*ZCMSLP*ZMBF(JLEV)*PVT0(JROF,JLEV)*POROGM(JROF)
      ENDDO
      DO JROF=KSTART,KPROF
        PMOY1SPD(JROF,JLEV)=PMOY1SPD(JROF,JLEV) &
         & +PDTS2*ZCMSLP*ZMDELB(JLEV)*ZWT0(JROF)*POROG(JROF)
      ENDDO
    ENDIF

  ENDDO

  IF (LDTWOTL) THEN
  
    CALL LATTEX_DNT(&
     & KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,KSTEP,&
     & LDSETTLS,&
     & KSPDLAG ,PESGP, PESGM,PXI  ,ZXIGP ,ZXIGM,&
     & PSPDT0  , PSPDT9,&
     & PMOY1SPD,&
     & PSPDSI , PSPDNLT9, PSPDT1  ,PSPDL0   ,PSPDL9,&
     & PCSPDNLT9, PCSPDNLT99 &
     & )
  ELSE
  
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        ZSPDSI9(JROF,JLEV)=PBDT(JROF)*PSPDS9(JROF,JLEV)
      ENDDO
    ENDDO
  
    CALL LATTEX_TNT( KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,&
     & KSPDLAG , PESGP , PESGM,&
     & PSPDT9,&
     & PMOY1SPD, ZSPDSI9,&
     & PSPDSI  , PSPDT1  ,PSPDL0   ,PSPDL9   &
     & )
  ENDIF

  IF (LNH_GEOGW .AND. NPDVAR==4) THEN
    ! Tanguay-Ritchie correction (cont'd). 
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        PSPDT1(JROF,JLEV)=PSPDT1(JROF,JLEV)-ZMBF(JLEV)*ZCMSLP*POROG(JROF)
      ENDDO
      IF (.NOT. LLCTC) THEN
        DO JROF=KSTART,KPROF
          PSPDL9(JROF,JLEV)=PSPDL9(JROF,JLEV)+ZMBF(JLEV)*ZCMSLP*POROG(JROF)
        ENDDO
      ENDIF
    ENDDO
  ENDIF

ENDIF

!*       2.4a  Anhydrostatic variables equations:
!              "vertical divergence" if LNH_PDVD.
!              "gw" if LNH_GEOGW.

IF (LDNHDYN.AND.( (LNH_PDVD.AND.(.NOT.LGWADV)).OR.LNH_GEOGW )) THEN

  IF ((NVDVAR==5 .OR.NVDVAR==6).AND.(.NOT.LDVERTFE)) THEN
    ! not coded (the following code only works if prognostic variable
    ! is at full levels).
    CALL ABOR1('LATTEX: NVDVAR==5 or 6 .AND. (.NOT.LVERTFE) not yet coded')
  ENDIF

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      PVWVSI(JROF,JLEV)=PBT*PLPD0(JROF,JLEV)
      PMOY1VWV(JROF,JLEV)=PDTS2*PTNDVD(JROF,JLEV)
    ENDDO
  ENDDO

  IF (LDTWOTL) THEN

    CALL LATTEX_DNT(&
     & KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,KSTEP,&
     & LDSETTLS,&
     & KSVDLAG,PESGP,PESGM,PXI,ZXIGP,ZXIGM,&
     & PSVDT0,PSVDT9,&
     & PMOY1VWV,&
     & PVWVSI,PVWVNLT9,PVWVT1,PVWVL0,PVWVL9,&
     & PCVWVNLT9,PCVWVNLT99 &
     & )

    IF (NVDVAR==4 .AND. ND4SYS==1) THEN

      IF (.NOT.LLCT) THEN
        ! * predictor step for LPC_FULL or normal SI step.
        IF((LPC_FULL.AND.LPC_NESC).OR.(NSTEP <= 0)) THEN
          ! * LPC_NESC=T predictor or NSTEP<=0.
          DO JLEV=1,KFLEV
            DO JROF=KSTART,KPROF
              PVWVT1(JROF,JLEV)=PVWVT1(JROF,JLEV)+PNHXT0(JROF,JLEV)
              PGMVNHXT1(JROF,JLEV)=PNHXT0(JROF,JLEV)
              PVWVL9(JROF,JLEV)=PVWVL9(JROF,JLEV)-PNHXT0(JROF,JLEV)
              PNHXL9(JROF,JLEV)=0.0_JPRB
            ENDDO
          ENDDO
        ELSEIF (.NOT.(LPC_FULL.AND.LPC_NESC).AND.(NSTEP > 0).AND.LDSETTLS) THEN
          ! * LSETTLS=T predictor if NSTEP>0.
          DO JLEV=1,KFLEV
            DO JROF=KSTART,KPROF
              PVWVT1(JROF,JLEV)=PVWVT1(JROF,JLEV)+PNHXT0(JROF,JLEV)
              PGMVNHXT1(JROF,JLEV)=PNHXT0(JROF,JLEV)
              PVWVL9(JROF,JLEV)=PVWVL9(JROF,JLEV)-PGMVNHXT9(JROF,JLEV)
              PNHXL9(JROF,JLEV)=PNHXT0(JROF,JLEV)-PGMVNHXT9(JROF,JLEV)
            ENDDO
          ENDDO
        ELSE
          ! * predictor (LPC_FULL.AND.LPC_NESC)=F, NSTEP>0, LDSETTLS=F.
          DO JLEV=1,KFLEV
            DO JROF=KSTART,KPROF
              PVWVT1(JROF,JLEV)=PVWVT1(JROF,JLEV) &
               & +1.5_JPRB*PNHXT0(JROF,JLEV)-0.5_JPRB*PGMVNHXT9(JROF,JLEV)
              PGMVNHXT1(JROF,JLEV)= &
               & 1.5_JPRB*PNHXT0(JROF,JLEV)-0.5_JPRB*PGMVNHXT9(JROF,JLEV)
              PVWVL9(JROF,JLEV)=PVWVL9(JROF,JLEV) &
               & -0.5_JPRB*PNHXT0(JROF,JLEV)-0.5_JPRB*PGMVNHXT9(JROF,JLEV)
              PNHXL9(JROF,JLEV)=0.5_JPRB*(PNHXT0(JROF,JLEV)-PGMVNHXT9(JROF,JLEV))
            ENDDO
          ENDDO
        ENDIF
        PGMVNHXT9(KSTART:KPROF,1:KFLEV)=PNHXT0(KSTART:KPROF,1:KFLEV)
      ELSE
        ! * corrector step for LPC_FULL.
        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            PVWVT1(JROF,JLEV)=PVWVT1(JROF,JLEV)+PNHXT0(JROF,JLEV)
            PGMVNHXT1(JROF,JLEV)=PNHXT0(JROF,JLEV)
          ENDDO
          IF (.NOT.LLCTC) THEN
            DO JROF=KSTART,KPROF
              PVWVL9(JROF,JLEV)=PVWVL9(JROF,JLEV)-PGMVNHXT9(JROF,JLEV)
              PNHXL9(JROF,JLEV)=0.0_JPRB
            ENDDO
          ENDIF
        ENDDO
      ENDIF

    ELSEIF (NVDVAR==4 .AND. ND4SYS==2) THEN

      IF (.NOT.LLCT) THEN
        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            PVWVT1(JROF,JLEV)=PVWVT1(JROF,JLEV)+PNHXT0(JROF,JLEV)
            PGMVNHXT1(JROF,JLEV)=PNHXT0(JROF,JLEV)
            PVWVL9(JROF,JLEV)=PVWVL9(JROF,JLEV)-PNHXT0(JROF,JLEV)
            PNHXL9(JROF,JLEV)=0.0_JPRB
          ENDDO
        ENDDO
        PGMVNHXT9(KSTART:KPROF,1:KFLEV)=PNHXT0(KSTART:KPROF,1:KFLEV)
      ELSE
        ! * corrector step for LPC_FULL (in this case PNHXT9=PGMVNHXT9)
        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            PVWVT1(JROF,JLEV)=PVWVT1(JROF,JLEV)+PGMVNHXT9(JROF,JLEV)
            PGMVNHXT1(JROF,JLEV)=PNHXT0(JROF,JLEV)
          ENDDO
          IF (.NOT.LLCTC) THEN
            DO JROF=KSTART,KPROF
              PVWVL9(JROF,JLEV)=PVWVL9(JROF,JLEV)-PGMVNHXT9(JROF,JLEV)
              PNHXL9(JROF,JLEV)=0.0_JPRB
            ENDDO
          ENDIF
        ENDDO
      ENDIF

    ENDIF

  ELSE
   
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        ZVWVSI9(JROF,JLEV)=PBT*PLPD9(JROF,JLEV)
      ENDDO
    ENDDO
  
    CALL LATTEX_TNT( KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,&
     & KSVDLAG , PESGP , PESGM,&
     & PSVDT9,&
     & PMOY1VWV, ZVWVSI9,&
     & PVWVSI  , PVWVT1  ,PVWVL0   ,PVWVL9   &
     & )

    ! LPC_FULL not yet coded, only the predictor is provided.
    IF (NVDVAR==4 .AND. ND4SYS==1) THEN
      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          PVWVT1(JROF,JLEV)=PVWVT1(JROF,JLEV)+PNHXT0(JROF,JLEV)
          PGMVNHXT1(JROF,JLEV)=PNHXT0(JROF,JLEV)
          PVWVL9(JROF,JLEV)=PVWVL9(JROF,JLEV) &
           & +PNHXT0(JROF,JLEV)-2.0_JPRB*PNHXT9(JROF,JLEV)
          PNHXL9(JROF,JLEV)=0.0_JPRB 
        ENDDO
      ENDDO
    ELSEIF (NVDVAR==4 .AND. ND4SYS==2) THEN
      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          PVWVT1(JROF,JLEV)=PVWVT1(JROF,JLEV)+PNHXT9(JROF,JLEV)
          PGMVNHXT1(JROF,JLEV)=PNHXT0(JROF,JLEV)
          PVWVL9(JROF,JLEV)=PVWVL9(JROF,JLEV)-PNHXT9(JROF,JLEV)
          PNHXL9(JROF,JLEV)=0.0_JPRB 
        ENDDO
      ENDDO
    ENDIF

  ENDIF

ENDIF

!*       2.4b  Anhydrostatic variables equations: "gw".

IF (LDNHDYN.AND.(LNH_PDVD.AND.LGWADV)) THEN

  ! To avoid the addition of an extra global 3D array, PVWVSI initially
  ! holds the SI term for the gw equation. At the end of grid-point
  ! calculations it will be converted to the SI term for the "dver" equation.
  ! The SI stage then follows exactly as usual for the "dver" equation.

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      PVWVSI(JROF,JLEV)=PBT*PDPD0(JROF,JLEV)
      PMOY1VWV(JROF,JLEV)=PDTS2*PTNDGW(JROF,JLEV)
    ENDDO
  ENDDO

  IF (LDTWOTL) THEN

    ! store "gw(t)" into buffer for corrector step
    IF( LPC_FULL.AND.NCURRENT_ITER==0)THEN
      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          PCGWT9(JROF,JLEV) = PGWT0(JROF,JLEV)
        ENDDO
      ENDDO
    ENDIF

    CALL LATTEX_DNT(&
     & KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,KSTEP,&
     & LDSETTLS,&
     & KSVDLAG,PESGP,PESGM,PXI,ZXIGP,ZXIGM,&
     & PGWT0,PCGWT9,&
     & PMOY1VWV,&
     & PVWVSI,PVWVNLT9,PVWVT1,PVWVL0,PVWVL9,&
     & PCVWVNLT9,PCVWVNLT99 &
     & )

    IF (NVDVAR==4 .AND. ND4SYS==2) THEN
      IF (.NOT.LLCT) THEN
        PNHXL9(KSTART:KPROF,1:KFLEV)=PNHXT0(KSTART:KPROF,1:KFLEV)
      ELSE
        PNHXL9(KSTART:KPROF,1:KFLEV)=PGMVNHXT9(KSTART:KPROF,1:KFLEV)
      ENDIF
    ENDIF

    IF (NVDVAR==4 .AND. ND4SYS==2 .AND. .NOT.LLCT) THEN
      ! ky: this saving does not seem to be necessary for ND4SYS=1,
      !     but this must be checked.
      PGMVNHXT9(KSTART:KPROF,1:KFLEV)=PNHXT0(KSTART:KPROF,1:KFLEV)
    ENDIF

  ELSE

    ! This piece of code has not been validated
    !  LGWADV with SL3TL => ABOR1 in the setup, missing interpolations.

    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        ZVWVSI9(JROF,JLEV)=PBT*PDPD9(JROF,JLEV)
      ENDDO
    ENDDO

    CALL LATTEX_TNT(KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,&
     & KSVDLAG,PESGP,PESGM,&
     & PGWT9,&
     & PMOY1VWV,ZVWVSI9,&
     & PVWVSI,PVWVT1,PVWVL0,PVWVL9 &
     & )

    ! LPC_FULL not yet coded, only the predictor is provided.
    IF (NVDVAR==4 .AND. ND4SYS==2) THEN
      PNHXL9(KSTART:KPROF,1:KFLEV)=PNHXT9(KSTART:KPROF,1:KFLEV)
    ENDIF

  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*      3.  TREATMENT OF GFL VARIABLES.
!       --------------------------------

IF (LDTWOTL) THEN
  
  IF(LLCT.AND.(.NOT.LLCTC))THEN
    DO JGFL=1,YGFL%NUMFLDS
      IF(YGFLC(JGFL)%LADV) THEN
        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            PGFLL9(JROF,JLEV,YGFLC(JGFL)%MP_SL1) = &
             & PGFLL9(JROF,JLEV,YGFLC(JGFL)%MP_SL1)&
             & +PGFL  (JROF,JLEV,YGFLC(JGFL)%MP9)
          ENDDO
        ENDDO
      ENDIF
    ENDDO
  ELSEIF (.NOT.LLCT) THEN
    DO JGFL=1,YGFL%NUMFLDS
      IF(YGFLC(JGFL)%LADV) THEN
        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            PGFLL9(JROF,JLEV,YGFLC(JGFL)%MP_SL1) = &
             & PGFLL9(JROF,JLEV,YGFLC(JGFL)%MP_SL1)&
             & +PGFL(JROF,JLEV,YGFLC(JGFL)%MP)
          ENDDO
        ENDDO
      ENDIF
    ENDDO
  ENDIF


!  Qv in YCVGQ for computation of SL Moisture Convergence for French physics

  IF (YCVGQ%LGP .AND. (.NOT.LLCTC)) THEN  
     DO JLEV=1,KFLEV
       DO JROF=KSTART,KPROF
         PGFLL9(JROF,JLEV,YCVGQ%MP_SL1) = PGFLL9(JROF,JLEV,YQ%MP_SL1)
       ENDDO
     ENDDO
  ENDIF   
  
ELSE
  
  DO JGFL=1,YGFL%NUMFLDS
    IF(YGFLC(JGFL)%LADV) THEN
      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          PGFLL9(JROF,JLEV,YGFLC(JGFL)%MP_SL1) = &
           & PGFLL9(JROF,JLEV,YGFLC(JGFL)%MP_SL1)&
           & +PGFL  (JROF,JLEV,YGFLC(JGFL)%MP9)
        ENDDO
      ENDDO
    ENDIF
  ENDDO

ENDIF

! * Transform the fields to be interpolated with cubic spline in the
!   vertical to "B-spline space".

IF (.NOT.LLCTC) THEN
  DO JGFL=1,YGFL%NUMFLDS
    IF(YGFLC(JGFL)%LADV .AND. YGFLC(JGFL)%CSLINT=='LAITVSPCQM  ' ) THEN
      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          PGFLSPL9(JROF,JLEV,YGFLC(JGFL)%MP_SPL)&
           & =PGFLL9(JROF,JLEV,YGFLC(JGFL)%MP_SL1)
        ENDDO
      ENDDO
      CALL VSPLTRANS(KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,&
       & PGFLSPL9(1,1,YGFLC(JGFL)%MP_SPL))
    ENDIF
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*      4.  DEALLOCATIONS.
!       ------------------

IF(.NOT.LDTWOTL)THEN
  IF( ALLOCATED( ZUSI9 ) ) DEALLOCATE( ZUSI9 )
  IF( ALLOCATED( ZVSI9 ) ) DEALLOCATE( ZVSI9 )
  IF( ALLOCATED( ZTSI9 ) ) DEALLOCATE( ZTSI9 )
  IF( LDNHDYN )THEN
    IF( ALLOCATED( ZVWVSI9 ) ) DEALLOCATE( ZVWVSI9 )
    IF( ALLOCATED( ZSPDSI9 ) ) DEALLOCATE( ZSPDSI9 )
  ENDIF
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LATTEX',1,ZHOOK_HANDLE)
END SUBROUTINE LATTEX

