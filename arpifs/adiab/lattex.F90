SUBROUTINE LATTEX( &
 ! --- INPUT --------------------------------------------------
 & KPROMA,KPROMVC,KPROMNH,KPROMNH_GWADV,KSTART,KPROF,KFLEV,KFLSA,&
 & KFLEN,KWLAG,KTLAG,KSPDLAG,KSVDLAG,&
 & LDNHDYN,&
 & LDVERTFE,LDVERCOR,&
 & PDTS2,PBT,PBDT,PXI,&
 & KSTEP,LDTWOTL,LDSETTLS,&
 & LDADVF,LDADVFW,&
 & PESGP,PESGM,&
 & PVCRSSA0F,PVCASRS0F,PVCRSSA9F,PVCW0F,&
 & PGAGT0L,PGAGT0M,PTOD0,PSPDS0,PLPD0,PDPD0,&
 & PGAGT9L,PGAGT9M,PTOD9,PSPDS9,PLPD9,PDPD9,&
 & PSGRTL,PSGRTM,&
 & PGNORDL,PGNORDM,&
 & PRCORI,PRCORIC,POMVRL,POMVRM,PCMSLP0,&
 & POROG,POROGL,POROGM,PTSUR,PRD,PCORDIH,PCORDIF,&
 & PKAP,PVVEL,PRDELP,PEVEL,&
 & P3DIVG,PTNDPD,PTNDVD,PTNDGW,&
 & PUT0,PVT0,PTT0,PGFL,&
 & PSPDT0,PSVDT0,PSVDAUXT0,PGWT0,PD3Y0,&
 & PUT9,PVT9,PTT9,&
 & PSPDT9,PSVDT9,PSVDAUXT9,PGWT9,PD3Y9,&
 ! --- INPUT/OUTPUT -------------------------------------------
 & PNHXT9,&
 & PUNLT9,PVNLT9,PTNLT9,PSPDNLT9,PVWVNLT9,PVWVTOPNLT9,&
 & PCUNLT9,PCVNLT9,PCTNLT9,PCSPDNLT9,PCVWVNLT9,PCVWVTOPNLT9,&
 & PCSVDAUXT9,&
 & PCGWT9 ,PCGWTOPT9,&
 & PCUNLT99,PCVNLT99,PCTNLT99,PCSPDNLT99,PCVWVNLT99,PCVWVTOPNLT99,&
 & PUL0,PVL0,PTL0,PSPDL0,PVWVL0,&
 & PUL9,PVL9,PTL9,PGFLL9,PGFLSPL9,&
 & PSPDL9,PVWVL9,PSVDAUXL9,PVCRSSAL9,&
 & PUT1,PVT1,PTT1,PSPDT1,PVWVT1,PVWVTOPT1,PSVDAUXT1,&
 ! --- OUTPUT -------------------------------------------------
 & PUSI,PVSI,PTSI,PSPDSI,PVWVSI,PVWVTOPSI,&
 & PMOY1U,PMOY1V,PMOY1T,PMOY1SPD,PMOY1VWV,PMOY1VWVTOP,PEXTRA,&
 ! --- INPUT-TEST ---------------------------------------------
 & CDLOCK)  

#ifdef DOC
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
!          cloudiness, passive scalar and anhydrostatic variables
!          (rescaled pressure departure "P-hat" and rescaled pseudo
!          vertical divergence "d-hat") equations.
!        * Remark 1: when an alternate averaging is used for linear terms
!          in the 2TL SL scheme, the first timestep is treated differently
!          (first order uncentering), no uncentering is applied to the
!          total term ("cursive A") and the term saved in P[X]NLT9
!          is [ (Delta t/2) ("cursive A" - (1 + xidt) beta "cursive B") ]
!          instead of [ (Delta t/2) ("cursive A" - beta "cursive B") ].
!        * Remark 2: for lsettls=true, uncentering is applied to
!          the 'stable' extrapolation if vesl > 0 to avoid instability
!          in the momentum equation.
!        * Remark 3: for lgwadv=true in the NH model, variable
!          "gw" is advected instead of "d-hat"; it is advected on 
!          interlayers.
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
!          KPROMNH     - horizontal dimension of some NH working arrays
!                        (KPROMNH=KPROMA if LDNHDYN). 
!          KPROMNH_GWADV - horizontal dimension of some NH working arrays
!                          (top values, case LGWADV=T only).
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
!          LDVERCOR    - .T./.F.: thin layer hypothesis relaxed/applied.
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
!          PVCW0F      - pseudo-vertical velocity "W = Drs/Dt" on layers at t.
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
!          PSVDAUXT0   - "d3" on layers at t.
!          PGWT0       - "gw" on interlayers at time t.
!          PD3Y0       - "X" on layers at t.
!          PUT9        - U-component of the wind on layers at t-dt.
!          PVT9        - V-component of the wind on layers at t-dt.
!          PTT9        - temperature on layers at t-dt.
!          PSPDT9      - "P-hat" on layers at t-dt.
!          PSVDT9      - "d-hat" on layers at t-dt.
!          PSVDAUXT9   - "d3" on layers at t-dt.
!          PGWT9       - "gw" on interlayers at time t-dt.
!          PD3Y9       - "X" on layers at t-dt.

!        INPUT/OUTPUT:
!          PNHXT9      - term X at t-dt if d4 used in NH.
!          PUNLT9      - nonlinear term in U-equn at t-dt. (predictor)
!          PVNLT9      - nonlinear term in V-equn at t-dt. (predictor)
!          PTNLT9      - nonlinear term in T-equn at t-dt. (predictor)
!          PSPDNLT9    - nonlinear term in "P-hat"-equn at t-dt. (predictor)
!          PVWVNLT9    - nonlinear term in "vwv"-equn at t-dt. (predictor)
!          PVWVTOPNLT9 - top nonlinear term in "vwv"-equn at t-dt. (predictor)

!          PCUNLT9      - nonlinear term in U-equn at t. (corrector)
!          PCVNLT9      - nonlinear term in V-equn at t. (corrector)
!          PCTNLT9      - nonlinear term in T-equn at t. (corrector)
!          PCSPDNLT9    - nonlinear term in "P-hat"-equn at t. (corrector)
!          PCVWVNLT9    - nonlinear term in "vwv"-equn at t. (corrector)
!          PCVWVTOPNLT9 - top nonlinear term in "vwv"-equn at t. (corrector)
!          PCSVDAUXT9   - term d3+X-d4 at t used if d4 in NH. (corrector)
!          PCGWT9      - storage for gw(t) for GWADV scheme (corrector)
!          PCGWTOPT9   - storage for gw(t)_top for GWADV scheme (corrector)

!          PCUNLT99      - nonlinear term in U-equn at t+dt/2. (corrector)
!          PCVNLT99      - nonlinear term in V-equn at t+dt/2. (corrector)
!          PCTNLT99      - nonlinear term in T-equn at t+dt/2. (corrector)
!          PCSPDNLT99    - nonlinear term in "P-hat"-eqn at t+dt/2. (corrector)
!          PCVWVNLT99    - nonlinear term in "vwv"-equn at t+dt/2. (corrector)
!          PCVWVTOPNLT99 - top nonlinear term in "vwv"-eqn at t+dt/2. (cor.)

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
!          PSVDAUXL9   - SL quantity to be interpolated at O for "d3" eqn.
!          PVCRSSAL9   - "rs/a" at t-dt (3TL) or t (2TL) to be interpolat. at O
!          PUT1        - t+dt term and other final point terms for U-wind eqn.
!          PVT1        - t+dt term and other final point terms for V-wind eqn.
!          PTT1        - t+dt term and other final point terms for "T" eqn.
!          PSPDT1      - t+dt term and other final point terms for "P-hat" eqn.
!          PVWVT1      - t+dt term and other final point terms for "vwv" eqn.
!          PVWVTOPT1   - top t+dt term and other final pt terms for "vwv" eqn.
!          PSVDAUXT1   - t+dt term and other final point terms for "d3" eqn.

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
!                        * PVWVSI and PVWVTOPSI for "vwv" equation.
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
!   12-Jan-2005 K. Yessad  Move calc. of (ZXM,ZX0,PNHXT9) from LACDYN to LATTEX
!   23-Feb-2005 J. Vivoda  GWADV scheme for 2TL PC NESC scheme
! End Modifications
!------------------------------------------------------------------------------
#endif

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMCST   , ONLY : RD       ,RCPD     ,RCVD
USE YOMCT0   , ONLY : LPC_FULL ,LPC_NESC
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : SITR     ,NCURRENT_ITER
USE YOMDYNA  , ONLY : LGWADV   ,NVDVAR   ,ND4SYS
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOM_YGFL , ONLY : YGFL     ,YGFLC
USE YOMDPHY  , ONLY : NVEXTRDYN

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMVC 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMNH 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMNH_GWADV 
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
LOGICAL           ,INTENT(IN)    :: LDVERCOR 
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVCW0F(KPROMVC,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGAGT0L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGAGT0M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTOD0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDS0(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLPD0(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDPD0(KPROMNH,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGAGT9L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGAGT9M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTOD9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDS9(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLPD9(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDPD9(KPROMNH,0:KFLEV) 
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTNDGW(KPROMNH,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL(KPROMA,KFLEV,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT0(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDT0(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDAUXT0(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGWT0(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PD3Y0(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT9(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDT9(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDAUXT9(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGWT9(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PD3Y9(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PNHXT9(KPROMNH,KFLEV)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUNLT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVNLT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTNLT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDNLT9(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVWVNLT9(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVWVTOPNLT9(KPROMNH_GWADV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCUNLT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCVNLT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCTNLT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCSPDNLT9(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCVWVNLT9(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCVWVTOPNLT9(KPROMNH_GWADV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCSVDAUXT9(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCGWT9(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCGWTOPT9(KPROMNH_GWADV)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCUNLT99(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCVNLT99(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCTNLT99(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCSPDNLT99(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCVWVNLT99(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCVWVTOPNLT99(KPROMNH_GWADV) 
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
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSVDAUXL9(KPROMNH,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVCRSSAL9(KPROMVC,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDT1(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVWVT1(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVWVTOPT1(KPROMNH_GWADV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSVDAUXT1(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUSI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVSI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTSI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPDSI(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVWVSI(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVWVTOPSI(KPROMNH_GWADV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMOY1U(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMOY1V(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMOY1T(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMOY1SPD(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMOY1VWV(KPROMNH,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PMOY1VWVTOP(KPROMNH_GWADV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PEXTRA(KPROMA,KFLEV,NVEXTRDYN) ! Argument NOT used
CHARACTER(LEN=6)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

REAL(KIND=JPRB)               ::  ZWT0(KPROMA)
REAL(KIND=JPRB) , ALLOCATABLE ::  ZUSI9(:,:)
REAL(KIND=JPRB) , ALLOCATABLE ::  ZVSI9(:,:)
REAL(KIND=JPRB) , ALLOCATABLE ::  ZTSI9(:,:)
REAL(KIND=JPRB) , ALLOCATABLE ::  ZSPDSI9(:,:)
REAL(KIND=JPRB) , ALLOCATABLE ::  ZVWVSI9(:,:)
REAL(KIND=JPRB) , ALLOCATABLE ::  ZVWVTOPSI9(:)
! * Used for NVDVAR=4 in NH
REAL(KIND=JPRB) , ALLOCATABLE ::  ZHELP(:,:)
REAL(KIND=JPRB) , ALLOCATABLE ::  ZXM(:,:) ! "X" on layers at t+dt/2 for 2tl.
REAL(KIND=JPRB) , ALLOCATABLE ::  ZX0(:,:) ! "X" on layers at t for 2tl.

INTEGER(KIND=JPIM) :: JLEV, JGFL, JROF

LOGICAL :: LLSETTLSW, LLCT, LLPR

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
    IF (LGWADV) ALLOCATE( ZVWVTOPSI9(KPROMNH_GWADV))
  ENDIF
ENDIF

!       1.2  Scalar initialisations:

LLCT =LPC_FULL .AND. NCURRENT_ITER > 0  ! corrector step
LLPR =LPC_FULL .AND. NCURRENT_ITER == 0 ! full predictor step

ZCMSLP=PCMSLP0/(PRD*PTSUR)
IF (KSTEP <= 0) THEN
  ZXIGM=(1.0_JPRB-PXI)
  ZXIGP=(1.0_JPRB+PXI)
ELSE
  ZXIGM=(1.0_JPRB+PXI)
  ZXIGP=(1.0_JPRB+PXI)
ENDIF

!       1.3  Specific calculations when using d4
!            in the vertical divergence equation.

IF(LDNHDYN.AND.(NVDVAR==4)) THEN

  ! * Allocate aux.array for d4 variable and fill it

  ALLOCATE( ZHELP(KPROMA,KFLEV))
  IF (LDTWOTL) THEN
    IF (LLCT) THEN
      ! * corrector step for lpc_full.
      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          ZHELP(JROF,JLEV)=PCSVDAUXT9(JROF,JLEV)
        ENDDO
      ENDDO
    ELSEIF (LLPR) THEN
      ! * predictor step for lpc_full.
      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          ZHELP(JROF,JLEV)=PSVDAUXT0(JROF,JLEV) &
           & -PSVDT0(JROF,JLEV)+PD3Y0(JROF,JLEV)
          PCSVDAUXT9(JROF,JLEV)=ZHELP(JROF,JLEV)
        ENDDO
      ENDDO
    ELSE ! SI step
      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          ZHELP(JROF,JLEV)=PSVDAUXT0(JROF,JLEV) &
           & -PSVDT0(JROF,JLEV)+PD3Y0(JROF,JLEV)
        ENDDO
      ENDDO
    ENDIF
  ELSE
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        ZHELP(JROF,JLEV)=PSVDAUXT9(JROF,JLEV) &
         & -PSVDT9(JROF,JLEV)+PD3Y9(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF

  ! * Compute ZXM, ZX0, and also PNHXT9 when we are not treating the
  !   corrector step of LPC_FULL.
  !   Currently not yet coded for SL3TL if LPC_FULL=T.

  IF (LDTWOTL) THEN
    ALLOCATE( ZXM(KPROMNH,KFLEV) )
    ALLOCATE( ZX0(KPROMNH,KFLEV) )
    IF (.NOT.LLCT) THEN
      ! * predictor step for LPC_FULL or normal SI step.
      IF((LPC_FULL.AND.LPC_NESC).OR.(NSTEP <= 0)) THEN
        ZXM(KSTART:KPROF,1:KFLEV)=PD3Y0(KSTART:KPROF,1:KFLEV)
      ELSEIF (.NOT.(LPC_FULL.AND.LPC_NESC).AND.(NSTEP > 0).AND.LDSETTLS) THEN
        ZXM(KSTART:KPROF,1:KFLEV)=2.0_JPRB*PD3Y0(KSTART:KPROF,1:KFLEV) &
         & -PNHXT9(KSTART:KPROF,1:KFLEV)
      ELSE
        ! * case (LPC_FULL.AND.LPC_NESC)=F, NSTEP>0, LDSETTLS=F.
        ZXM(KSTART:KPROF,1:KFLEV)=1.5_JPRB*PD3Y0(KSTART:KPROF,1:KFLEV) &
         & -0.5_JPRB*PNHXT9(KSTART:KPROF,1:KFLEV)
      ENDIF
      ZX0(KSTART:KPROF,1:KFLEV)=PD3Y0(KSTART:KPROF,1:KFLEV)
      PNHXT9(KSTART:KPROF,1:KFLEV)=PD3Y0(KSTART:KPROF,1:KFLEV)
    ELSE
      ! * corrector step for LPC_FULL.
      ZXM(KSTART:KPROF,1:KFLEV)=PD3Y0(KSTART:KPROF,1:KFLEV)
      ZX0(KSTART:KPROF,1:KFLEV)=PNHXT9(KSTART:KPROF,1:KFLEV)
    ENDIF
  ENDIF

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
  ENDDO
!   * Add pressure gradient term in the U-wind equation.
!     Convert semi-reduced pressure gradient term into geographical pressure
!     gradient term before adding by multiplying it by "a/rs".
  IF (LDVERCOR) THEN
    DO JROF=KSTART,KPROF
      PMOY1U(JROF,JLEV) = -PDTS2*PVCASRS0F(JROF,JLEV)*PSGRTL(JROF,JLEV)
    ENDDO
  ELSE
    DO JROF=KSTART,KPROF
      PMOY1U(JROF,JLEV) = -PDTS2*PSGRTL(JROF,JLEV)
    ENDDO
  ENDIF
!   * Add "- 2 Omega vec V" explicit contribution when required.
  IF (.NOT.LDADVF) THEN
    DO JROF=KSTART,KPROF
      PMOY1U(JROF,JLEV)=PMOY1U(JROF,JLEV)+PDTS2*PRCORI(JROF)*PVT0(JROF,JLEV)
    ENDDO
  ENDIF
!   * Add "- 2 Omega vec W k" explicit contribution when required.
  IF (LDVERCOR.AND.(.NOT.LDADVFW)) THEN
    DO JROF=KSTART,KPROF
      PMOY1U(JROF,JLEV)=PMOY1U(JROF,JLEV)-PDTS2* &
       & PGNORDM(JROF)*PRCORIC(JROF)*PVCW0F(JROF,JLEV)
    ENDDO
  ENDIF
!   * Add "- 2 Omega vec (1-a/rs) V" residual explicit contrib when required.
  IF (LDVERCOR.AND.LDADVF.AND.(.NOT.LDADVFW)) THEN
    DO JROF=KSTART,KPROF
      PMOY1U(JROF,JLEV)=PMOY1U(JROF,JLEV) &
       & +PDTS2*PRCORI(JROF)*PVT0(JROF,JLEV) &
       & *(1.0_JPRB-PVCASRS0F(JROF,JLEV))
    ENDDO
  ENDIF
!   * Add "- 2 Omega vec (a/rs-1) V" residual explicit contrib when required.
  IF (LDVERCOR.AND.(.NOT.LDADVF).AND.LDADVFW) THEN
    DO JROF=KSTART,KPROF
      PMOY1U(JROF,JLEV)=PMOY1U(JROF,JLEV) &
       & +PDTS2*PRCORI(JROF)*PVT0(JROF,JLEV) &
       & *(PVCASRS0F(JROF,JLEV)-1.0_JPRB)
    ENDDO
  ENDIF

  DO JROF=KSTART,KPROF
    PVSI(JROF,JLEV)=PBT*PGAGT0M(JROF,JLEV)
  ENDDO
!   * Add pressure gradient term in the V-wind equation.
!     Convert semi-reduced pressure gradient term into geographical pressure
!     gradient term before adding by multiplying it by "a/rs".
  IF (LDVERCOR) THEN
    DO JROF=KSTART,KPROF
      PMOY1V(JROF,JLEV) = -PDTS2*PVCASRS0F(JROF,JLEV)*PSGRTM(JROF,JLEV)
    ENDDO
  ELSE
    DO JROF=KSTART,KPROF
      PMOY1V(JROF,JLEV) = -PDTS2*PSGRTM(JROF,JLEV)
    ENDDO
  ENDIF
!   * Add "- 2 Omega vec V" explicit contribution when required.
  IF (.NOT.LDADVF) THEN
    DO JROF=KSTART,KPROF
      PMOY1V(JROF,JLEV)=PMOY1V(JROF,JLEV) -PDTS2*PRCORI(JROF)*PUT0(JROF,JLEV)
    ENDDO
  ENDIF
!   * Add "- 2 Omega vec W k" explicit contribution when required.
  IF (LDVERCOR.AND.(.NOT.LDADVFW)) THEN
    DO JROF=KSTART,KPROF
      PMOY1V(JROF,JLEV)=PMOY1V(JROF,JLEV)+PDTS2* &
       & PGNORDL(JROF)*PRCORIC(JROF)*PVCW0F(JROF,JLEV)
    ENDDO
  ENDIF
!   * Add "- 2 Omega vec (1-a/rs) V" residual explicit contrib when required.
  IF (LDVERCOR.AND.LDADVF.AND.(.NOT.LDADVFW)) THEN
    DO JROF=KSTART,KPROF
      PMOY1V(JROF,JLEV)=PMOY1V(JROF,JLEV) &
       & -PDTS2*PRCORI(JROF)*PUT0(JROF,JLEV) &
       & *(1.0_JPRB-PVCASRS0F(JROF,JLEV))
    ENDDO
  ENDIF
!   * Add "- 2 Omega vec (a/rs-1) V" residual explicit contrib when required.
  IF (LDVERCOR.AND.(.NOT.LDADVF).AND.LDADVFW) THEN
    DO JROF=KSTART,KPROF
      PMOY1V(JROF,JLEV)=PMOY1V(JROF,JLEV) &
       & -PDTS2*PRCORI(JROF)*PUT0(JROF,JLEV) &
       & *(PVCASRS0F(JROF,JLEV)-1.0_JPRB)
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
  
  IF(LDVERCOR.AND.LDADVFW) THEN
    ! need to interpolate "rs/a" (instant t) at O.
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        PVCRSSAL9(JROF,JLEV)=PVCRSSAL9(JROF,JLEV)+PVCRSSA0F(JROF,JLEV)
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
  
  IF(LDVERCOR.AND.LDADVFW) THEN
    ! need to interpolate "rs/a" (instant t-dt) at O.
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        PVCRSSAL9(JROF,JLEV)=PVCRSSAL9(JROF,JLEV)+PVCRSSA9F(JROF,JLEV)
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
  IF (LDNHDYN) THEN
!     ?????? only valid for ldvercor=false, ldvercor=true to be coded.
    DO JROF=KSTART,KPROF
      PMOY1T(JROF,JLEV)=&
       & PDTS2*(1.0_JPRB-( 1.0_JPRB/(1.0_JPRB-PKAP(JROF,JLEV)) ))&
       & *PTT0(JROF,JLEV)*P3DIVG(JROF,JLEV)&
       & +PDTS2*ZCMSLP*PCORDIF(JLEV)&
       & *PUT0(JROF,JLEV)*POROGL(JROF)&
       & +PDTS2*ZCMSLP*PCORDIF(JLEV)&
       & *PVT0(JROF,JLEV)*POROGM(JROF)&
       & +PDTS2*ZCMSLP*(PCORDIH(JLEV)-PCORDIH(JLEV-1))*0.5_JPRB &
       & *(PEVEL(JROF,JLEV)+PEVEL(JROF,JLEV-1))&
       & *PRDELP(JROF,JLEV)*POROG(JROF)
    ENDDO
  ELSE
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
    IF(LDVERCOR) THEN
      DO JROF=KSTART,KPROF
        PMOY1T(JROF,JLEV)=PMOY1T(JROF,JLEV)*PVCASRS0F(JROF,JLEV)
      ENDDO
    ENDIF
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

IF (LDNHDYN.AND.(NVDVAR==4).AND.(ND4SYS==4)) THEN
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      PTL9(JROF,JLEV)=PTL9(JROF,JLEV) &
       & -2.0_JPRB*PBDT(JROF)*(RD*SITR/RCVD)*ZHELP(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF
  
DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    PTT1(JROF,JLEV)=PTT1(JROF,JLEV)-PCORDIF(JLEV)*ZCMSLP*POROG(JROF)
    PTL9(JROF,JLEV)=PTL9(JROF,JLEV)+PCORDIF(JLEV)*ZCMSLP*POROG(JROF)
  ENDDO
ENDDO

!*       2.3   Anhydrostatic variables equations: "pressure departure".

IF (LDNHDYN) THEN

  ! ?????? only valid for ldvercor=false, ldvercor=true to be coded.

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      PSPDSI(JROF,JLEV)=PBDT(JROF)*PSPDS0(JROF,JLEV)
      PMOY1SPD(JROF,JLEV)=PDTS2*PTNDPD(JROF,JLEV)
    ENDDO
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

  IF ((NVDVAR==4).AND.(ND4SYS==4)) THEN
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        PSPDL9(JROF,JLEV)=PSPDL9(JROF,JLEV) &
         & +2.0_JPRB*PBDT(JROF)*(RCPD/RCVD)*ZHELP(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF
  
ENDIF

!*       2.4a  Anhydrostatic variables equations: "vertical divergence".

IF (LDNHDYN.AND.(.NOT.LGWADV)) THEN

  ! ?????? only valid for ldvercor=false, ldvercor=true to be coded.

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

    IF (NVDVAR==4) THEN
      IF (LDSETTLS) THEN
        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            PVWVT1(JROF,JLEV)=PVWVT1(JROF,JLEV)+ZX0(JROF,JLEV)
            PSVDAUXT1(JROF,JLEV)=-ZX0(JROF,JLEV)
          ENDDO
        ENDDO
      ELSE
        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            PVWVT1(JROF,JLEV)=PVWVT1(JROF,JLEV)+ZXM(JROF,JLEV)
            PSVDAUXT1(JROF,JLEV)=-ZXM(JROF,JLEV)
          ENDDO
        ENDDO
      ENDIF
      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          PVWVL9(JROF,JLEV)=PVWVL9(JROF,JLEV)-ZX0(JROF,JLEV)
        ENDDO
      ENDDO
      IF ((ND4SYS == 1).OR.(ND4SYS == 4)) THEN
        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            PSVDAUXL9(JROF,JLEV)=ZHELP(JROF,JLEV)
          ENDDO
        ENDDO
      ELSEIF (ND4SYS == 2) THEN
        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            PSVDAUXL9(JROF,JLEV)=-ZHELP(JROF,JLEV)
          ENDDO
        ENDDO
      ELSEIF (ND4SYS == 3) THEN
        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            PVWVL9(JROF,JLEV)=PVWVL9(JROF,JLEV)+2.0_JPRB*ZHELP(JROF,JLEV)
            PSVDAUXL9(JROF,JLEV)=-ZHELP(JROF,JLEV)
          ENDDO
        ENDDO
      ENDIF
      IF (.NOT.LPC_NESC.AND..NOT.LLCT) THEN
        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            PVWVL9(JROF,JLEV)=PVWVL9(JROF,JLEV)+ZXM(JROF,JLEV)-ZX0(JROF,JLEV)
            PSVDAUXL9(JROF,JLEV)=PSVDAUXL9(JROF,JLEV) &
             & -ZXM(JROF,JLEV)+ZX0(JROF,JLEV)
          ENDDO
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

    IF (NVDVAR==4) THEN
      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          PVWVT1(JROF,JLEV)=PVWVT1(JROF,JLEV)+PD3Y0(JROF,JLEV)
          PSVDAUXT1(JROF,JLEV)=-PD3Y0(JROF,JLEV)
        ENDDO
      ENDDO
      IF ((ND4SYS == 1).OR.(ND4SYS == 4)) THEN
        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            PVWVL9(JROF,JLEV)=PVWVL9(JROF,JLEV) &
             & +PD3Y0(JROF,JLEV)-2.0_JPRB*PD3Y9(JROF,JLEV)
            PSVDAUXL9(JROF,JLEV)=PSVDAUXT9(JROF,JLEV) &
             & -PSVDT9(JROF,JLEV)-PD3Y0(JROF,JLEV) &
             & +2.0_JPRB*PD3Y9(JROF,JLEV)
          ENDDO
        ENDDO
      ELSEIF (ND4SYS == 2) THEN
        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            PVWVL9(JROF,JLEV)=PVWVL9(JROF,JLEV) &
             & +PD3Y0(JROF,JLEV)-2.0_JPRB*PD3Y9(JROF,JLEV)
            PSVDAUXL9(JROF,JLEV)=PSVDT9(JROF,JLEV) &
             & -PSVDAUXT9(JROF,JLEV)-PD3Y0(JROF,JLEV)
          ENDDO
        ENDDO
      ELSEIF (ND4SYS == 3) THEN
        DO JLEV=1,KFLEV
          DO JROF=KSTART,KPROF
            PVWVL9(JROF,JLEV)=PVWVL9(JROF,JLEV)-2.0_JPRB*PSVDT9(JROF,JLEV) &
             & +2.0_JPRB*PSVDAUXT9(JROF,JLEV)+PD3Y0(JROF,JLEV)
            PSVDAUXL9(JROF,JLEV)=PSVDT9(JROF,JLEV) &
             & -PSVDAUXT9(JROF,JLEV)-PD3Y0(JROF,JLEV)
          ENDDO
        ENDDO
      ENDIF
    ENDIF

  ENDIF

ENDIF

!*       2.4b  Anhydrostatic variables equations: "gw".

IF (LDNHDYN.AND.LGWADV) THEN

  ! ?????? only valid for ldvercor=false, ldvercor=true to be coded.

  ! To avoid the addition of an extra global 3D array, PVWVSI initially
  ! holds the SI term for the gw equation. At the end of grid-point
  ! calculations it will be converted to the SI term for the d_hat equation.
  ! The SI stage then follows exactly as usual for the d_hat equation.

  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      PVWVSI(JROF,JLEV)=PBT*PDPD0(JROF,JLEV)
      PMOY1VWV(JROF,JLEV)=PDTS2*PTNDGW(JROF,JLEV)
    ENDDO
  ENDDO
  DO JROF=KSTART,KPROF
    PVWVTOPSI(JROF)=PBT*PDPD0(JROF,0)
    PMOY1VWVTOP(JROF)=PDTS2*PTNDGW(JROF,0)
  ENDDO

  IF (LDTWOTL) THEN

    ! store "gw(t)" into buffer for corrector step
    IF( LPC_FULL.AND.NCURRENT_ITER==0)THEN
      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          PCGWT9(JROF,JLEV) = PGWT0(JROF,JLEV)
        ENDDO
      ENDDO
      DO JROF=KSTART,KPROF
        PCGWTOPT9(JROF) = PGWT0(JROF,0)
      ENDDO
    ENDIF

    ! fill half-layers 1 to kflev.
    CALL LATTEX_DNT(&
     & KPROMA,KSTART,KPROF,KFLEV,1,KFLEV,KSTEP,&
     & LDSETTLS,&
     & KSVDLAG,PESGP,PESGM,PXI,ZXIGP,ZXIGM,&
     & PGWT0(1,1),PCGWT9,&
     & PMOY1VWV,&
     & PVWVSI,PVWVNLT9,PVWVT1,PVWVL0(1,2),PVWVL9(1,2),&
     & PCVWVNLT9,PCVWVNLT99 &
     & )

    ! fill half-layer 0 (top).
    CALL LATTEX_DNT(&
     & KPROMA,KSTART,KPROF,1,1,1,KSTEP,&
     & LDSETTLS,&
     & KSVDLAG,PESGP,PESGM,PXI,ZXIGP,ZXIGM,&
     & PGWT0(1,0),PCGWTOPT9,&
     & PMOY1VWVTOP,&
     & PVWVTOPSI,PVWVTOPNLT9,PVWVTOPT1,PVWVL0(1,1),PVWVL9(1,1),&
     & PCVWVTOPNLT9,PCVWVTOPNLT99 &
     & )


  ELSE

    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        ZVWVSI9(JROF,JLEV)=PBT*PDPD9(JROF,JLEV)
      ENDDO
    ENDDO
    DO JROF=KSTART,KPROF
      ZVWVTOPSI9(JROF)=PBT*PDPD9(JROF,0)
    ENDDO

    ! fill half-layers 1 to kflev.
    CALL LATTEX_TNT(KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,&
     & KSVDLAG,PESGP,PESGM,&
     & PGWT9(1,1),&
     & PMOY1VWV,ZVWVSI9,&
     & PVWVSI,PVWVT1,PVWVL0,PVWVL9 &
     & )

    ! fill half-layer 0 (top).
    CALL LATTEX_TNT(KPROMA,KSTART,KPROF,1,1,1,&
     & KSVDLAG,PESGP,PESGM,&
     & PGWT9(1,0),&
     & PMOY1VWVTOP,ZVWVTOPSI9,&
     & PVWVTOPSI,PVWVTOPT1,PVWVL0(1,0),PVWVL9(1,0) &
     & )

    !??? Case NVDVAR=4 not yet coded.

  ENDIF

ENDIF

!     ------------------------------------------------------------------

!*      3.  TREATMENT OF GFL VARIABLES.
!       --------------------------------

IF (LDTWOTL) THEN
  
  IF(LLCT)THEN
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
  ELSE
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

DO JGFL=1,YGFL%NUMFLDS
  IF(YGFLC(JGFL)%LADV .AND. YGFLC(JGFL)%MP_SPL > 0 ) THEN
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

!     ------------------------------------------------------------------

!*      4.  DEALLOCATIONS.
!       ------------------

IF(.NOT.LDTWOTL)THEN
  IF( ALLOCATED( ZUSI9 ) ) DEALLOCATE( ZUSI9 )
  IF( ALLOCATED( ZVSI9 ) ) DEALLOCATE( ZVSI9 )
  IF( ALLOCATED( ZTSI9 ) ) DEALLOCATE( ZTSI9 )
  IF( LDNHDYN )THEN
    IF( ALLOCATED( ZVWVSI9 ) ) DEALLOCATE( ZVWVSI9 )
    IF( ALLOCATED( ZVWVTOPSI9 ) ) DEALLOCATE( ZVWVTOPSI9 )
    IF( ALLOCATED( ZSPDSI9 ) ) DEALLOCATE( ZSPDSI9 )
  ENDIF
ENDIF

!  Deallocate aux.array for d4 variable in NH
IF(LDNHDYN.AND.(NVDVAR==4)) THEN
  IF( ALLOCATED( ZHELP ) ) DEALLOCATE( ZHELP )
  IF( ALLOCATED( ZXM   ) ) DEALLOCATE( ZXM )
  IF( ALLOCATED( ZX0   ) ) DEALLOCATE( ZX0 )
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LATTEX',1,ZHOOK_HANDLE)
END SUBROUTINE LATTEX

