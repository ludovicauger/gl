SUBROUTINE LATTEX( &
                 ! --- INPUT --------------------------------------------------
                 & LDNHSITER, CDCONF, LDFULLIMP &
                 &,KPROMA,KPROMVC,KPROMNH,KSTART,KPROF,KFPASS,KFLEV,KFLSA &
                 &,KFLEN,KSLEVW,KWLAG,KTLAG,KSPDLAG,KSVDLAG &
                 &,LDADVO3,LDADVL,LDADVI,LDADVA,LDNHDYN &
                 &,LDVERTFE,LDVERCOR &
                 &,PDTS2,PBT,PBDT,PXI,PBCOR_HORIZ,PBCOR_VERT &
                 &,KSTEP,LDTWOTL,LDSETTLS &
                 &,LDADVF,LDADVFW &
                 &,PESGP,PESGM &
                 &,PVCRSSA0F,PVCASRS0F,PVCRSSA9F,PVCW0F &
                 &,PGAGT0L,PGAGT0M,PTOD0,PSPDS0,PLPD0,PDPD0 &
                 &,PGAGT9L,PGAGT9M,PTOD9,PSPDS9,PLPD9,PDPD9 &
                 &,PSGRTL,PSGRTM &
                 &,PGNORDL,PGNORDM &
                 &,PRCORI,PRCORIC,POMVRL,POMVRM,PCMSLP0 &
                 &,POROG,POROGL,POROGM,PTSUR,PRD,PCORDIH,PCORDIF &
                 &,PKAP,PVVEL,PRDELP,PEVEL &
                 &,P3DIVG,PTNDPD,PTNDVD,PTNDGW &
                 &,PUT0,PVT0,PTT0,PQT0,PO3T0,PLT0,PIT0,PAT0,PSVT0 &
                 &,PSPDT0,PSVDT0,PSVDAUXT0,PGWT0,PD3Y0 &
                 &,PUT9,PVT9,PTT9,PQT9,PO3T9,PLT9,PIT9,PAT9,PSVT9 &
                 &,PSPDT9,PSVDT9,PSVDAUXT9,PGWT9,PD3Y9,PXM,PX0 &
                 ! --- INPUT/OUTPUT -------------------------------------------
                 &,PUNLT9,PVNLT9,PTNLT9,PSPDNLT9,PVWVNLT9 &
                 &,PCUNLT9,PCVNLT9,PCTNLT9,PCSPDNLT9,PCVWVNLT9,PCSVDAUXT9 &
                 &,PCUNLT99,PCVNLT99,PCTNLT99,PCSPDNLT99,PCVWVNLT99 &
                 &,PUL0,PVL0,PTL0,PSPDL0,PVWVL0 &
                 &,PUL9,PVL9,PTL9,PQL9,PO3L9,PO3SPL9,PLL9,PIL9 &
                 &,PAL9,PSVL9,PSPDL9,PVWVL9,PSVDAUXL9,PVCRSSAL9 &
                 &,PUT1,PVT1,PTT1,PSPDT1,PVWVT1,PSVDAUXT1 &
                 ! --- OUTPUT -------------------------------------------------
                 &,PUSI,PVSI,PTSI,PSPDSI,PVWVSI &
                 !---- nonlinear model for PC_NOTR scheme ( jv, 03/2002 ) ---
                 &,PMOY1U,PMOY1V,PMOY1T,PMOY1SPD,PMOY1VWV &
                 !-----------------------------------------------------------
                 ! --- INPUT-TEST ---------------------------------------------
                 &,CDLOCK)

#ifdef DOC
!**** *LATTEX*   Semi-Lagrangian scheme.
!                Computation of the t and t-dt useful quantities
!                 at grid-points. Equations for tri-dimensional
!                 variables.
!                Abbreviation "vwv" stands for "vertical wind variable".

!                --- Caution !!! ---------------------------------------
!                Case (LGWADV,LPC_NOTR)=(T,T) not yet coded.
!                -------------------------------------------------------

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


!**   Interface.
!     ----------
!        *CALL* *LATTEX(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          CDCONF      - Configuration
!          LDFULLIMP   - predictor-corrector timestepping activated
!          KPROMA      - horizontal dimension.
!          KPROMVC     - horizontal dim. for arrays used only if "lvercor=T".
!          KPROMNH     - horizontal dimension of some NH working arrays
!                        (KPROMNH=KPROMA if LDNHDYN). 
!          KSTART      - first element of work.
!          KPROF       - depth of work.
!          KFPASS      - number of passive scalars in grid-point space.
!          KFLEV       - number of layers.
!          KFLSA       - lower number of layer for arrays with extra-layers.
!          KFLEN       - upper number of layer for arrays with extra-layers.
!          KSLEVW      - lower number of layer for arrays linked to "vwv".
!                        KSLEVW=0 (resp. 1) if the array contains interlayer
!                        quantities (resp. layer quantities).
!          KWLAG       - type of SL discretisation for momentum equation.
!          KTLAG       - type of SL discretisation for temperature equation.
!          KSPDLAG     - type of SL discretisation for "P-hat" equation.
!          KSVDLAG     - type of SL discretisation for "d-hat" equation.
!          LDADVO3     - advection of thermodynamical ozone activated
!          LDADVL      - advection of liquid water activated.
!          LDADVI      - advection of ice activated.
!          LDADVA      - advection of cloudiness activated.
!          LDNHDYN     - .T.: non hydrostatic model; .F.: hydrostatic model.
!          LDVERTFE    - .T.: finite elements for vertical discretisations.
!          LDVERCOR    - .T./.F.: thin layer hypothesis relaxed/applied.
!          PDTS2       - 0.5*time step for the first time-integration step of
!                        a leap-frog scheme or all time-integration steps of
!                        a two-time level scheme; time step for the following
!                        time-integration steps of a leap-frog scheme.
!          PBT         - PDTS2*BETADT (BETADT is in YOMDYN) or zero 
!                        according to the value of CDCONF.
!          PBDT        - PBT if semi-implicit scheme with unreduced
!                        divergence, PBT*(c**2/GM**2) if semi-implicit
!                        scheme with reduced divergence.
!          PXI         - coeff. for "alternative averaging" in 2TL scheme.
!          PBCOR_HORIZ - decentring parameter for predictor-corrector scheme.
!          PBCOR_VERT  - decentring parameter for predictor-corrector scheme.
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
!          PVCW0F      - pseudo-vertical velocity " W = Drs/Dt " on layers at t.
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
!          PSGRTM      - semi-reduced merid. compon. of the pressure force grad.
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
!          PQT0        - humidity on layers at t.
!          PO3T0       - ozone mixing ratio "O3" on layers at t.
!          PLT0        - cloud liquid water "ql" on layers at t.
!          PIT0        - cloud ice "qi" on layers at t.
!          PAT0        - cloud fraction "qa" on layers at t.
!          PSVT0       - passive scalars on layers at t.
!          PSPDT0      - "P-hat" on layers at t.
!          PSVDT0      - "d-hat" on layers at t.
!          PSVDAUXT0   - "d3" on layers at t.
!          PGWT0       - "gw" on interlayers at time t.
!          PD3Y0       - "X" on layers at t.
!          PUT9        - U-component of the wind on layers at t-dt.
!          PVT9        - V-component of the wind on layers at t-dt.
!          PTT9        - temperature on layers at t-dt.
!          PQT9        - humidity on layers at t-dt.
!          PO3T9       - ozone mixing ratio "O3" on layers at t-dt.
!          PLT9        - cloud liquid water ql" on layers at t-dt.
!          PIT9        - cloud ice "qi" on layers at t-dt.
!          PAT9        - cloud fraction "qa" on layers at t-dt.
!          PSVT9       - passive scalars on layers at t-dt.
!          PSPDT9      - "P-hat" on layers at t-dt.
!          PSVDT9      - "d-hat" on layers at t-dt.
!          PSVDAUXT9   - "d3" on layers at t-dt.
!          PGWT9       - "gw" on interlayers at time t-dt.
!          PD3Y9       - "X" on layers at t-dt.
!          PXM         - "X" on layers at t+dt/2 for 2tl.
!          PX0         - "X" on layers at t for 2tl.

!        INPUT/OUTPUT:
!          PUNLT9      - nonlinear term in U-equn at t-dt. (predictor)
!          PVNLT9      - nonlinear term in V-equn at t-dt. (predictor)
!          PTNLT9      - nonlinear term in T-equn at t-dt. (predictor)
!          PSPDNLT9    - nonlinear term in "P-hat"-equn at t-dt. (predictor)
!          PVWVNLT9    - nonlinear term in "vwv"-equn at t-dt. (predictor)

!          PCUNLT9      - nonlinear term in U-equn at t. (corrector)
!          PCVNLT9      - nonlinear term in V-equn at t. (corrector)
!          PCTNLT9      - nonlinear term in T-equn at t. (corrector)
!          PCSPDNLT9    - nonlinear term in "P-hat"-equn at t. (corrector)
!          PCVWVNLT9    - nonlinear term in "vwv"-equn at t. (corrector)
!          PCSVDAUXT9   - term d3+X-d4 at t used if d4 in NH. (corrector)

!          PCUNLT99      - nonlinear term in U-equn at t+dt/2. (corrector)
!          PCVNLT99      - nonlinear term in V-equn at t+dt/2. (corrector)
!          PCTNLT99      - nonlinear term in T-equn at t+dt/2. (corrector)
!          PCSPDNLT99    - nonlinear term in "P-hat"-equn at t+dt/2. (corrector)
!          PCVWVNLT99    - nonlinear term in "vwv"-equn at t+dt/2. (corrector)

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
!          PQL9        - SL quantity to be interpolated at O for "q" equation.
!          PO3L9       - SL quantity to be interpolated at O for "O3" equation.
!          PO3SPL9     - Spline representation of PO3L9.
!          PLL9        - SL quantity to be interpolated at O for "ql" equation.
!          PIL9        - SL quantity to be interpolated at O for "qi" equation.
!          PAL9        - SL quantity to be interpolated at O for "qa" equation.
!          PSVL9       - SL quantity to be interpolated at O
!                        for the passive scalar equations.
!          PSPDL9      - SL quantity to be interpolated at O for "P-hat" eqn.
!          PVWVL9      - SL quantity to be interpolated at O for "vwv" eqn.
!          PSVDAUXL9   - SL quantity to be interpolated at O for "d3" eqn.
!          PVCRSSAL9   - "rs/a" at t-dt (3TL) or t (2TL) to be interpolat. at O.
!          PUT1        - t+dt term and other final point terms for U-wind eqn.
!          PVT1        - t+dt term and other final point terms for V-wind eqn.
!          PTT1        - t+dt term and other final point terms for "T" eqn.
!          PSPDT1      - t+dt term and other final point terms for "P-hat" eqn.
!          PVWVT1      - t+dt term and other final point terms for "vwv" eqn.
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
!                        * PVWVSI for "vwv" equation.
!          PMOY1[X]    - For a variable X:
!                        PMOY1[X] is the total RHS term at time t,
!                        match with the notation
!                        [ (Delta t/2) "cursive" A ] of the documentation.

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

!     Modifications.
!     --------------
!        Original : AUGUST 1995.
!        K. YESSAD (MARCH 1996): add option LDCORAN.
!        K. YESSAD, R. BUBNOVA and M. JANOUSEK (APRIL 1996):
!          - Non hydrostatic scheme.
!        Clive Temperton 96-03-06 : removal of time-filtering in 2TL scheme
!        A. Untch 96-03 : grid-point prognostic ozone (EC)
!        Clive Temperton 96-04-16 : "alternative averaging" in 2TL scheme
!        Clive Temperton/M. Hortal 96-10-23 : analytic treatment of
!                        Coriolis term in 2TL semi-Lagrangian scheme
!          for hydrostatic model.
!        Modified OCT 1996 by K. YESSAD: removal of variable uncentering,
!          arrays PESGP, PESGM, PESGA, PESGP, PESGM, PESGA become scalar.
!        C. Temperton 97-02-24: modified first timestep when XIDT>0
!        M. Charron (June 1998): LSETTLS for NH variables
!        K. YESSAD (July 1998): cleaning
!         - removal of options NODEC=2, L2TLAW=T, L2TLAT=T
!         - merge of VESLA and VESL into VESL
!         - clearer writing of options LSETTLS=T/F
!         - clearer writing of options XIDT>0/VESL>0
!         - add uncentering in the stable extrapolation (under LDSETTLS)
!           when VESL>0 to avoid instability in the momentum equation.
!         - rewrite code in a more vectorisable way.
!        E. Holm 98-05-26: Order of ozone changed in call. 
!        Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!        K. YESSAD 14-10-1999: inhibit stable extrapolation in wind-eqn
!         if LSETTLS=T and VESL>0 (because deteriorates scores).
!        C. Temperton 00-03-24: repair LSETTLS (case PXI=0 and VESL=0)
!        K. YESSAD 15-11-1999: rewrite SL3TL like SL2TL.
!        M. SZCZECH 00-02-24: ozone - LDGPO3 -> LDADVO3.
!        Modified 01-06-22 by K. YESSAD:
!         - relaxation of thin layer hypothesis.
!         - correct false or ambiguous comments.
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        J.Vivoda (03-2002) - rationalization, PC schemes for NH dynamics (LPC_XXXX keys)
!                            - introduction of LATTEX_DNT and LATTEX_TNT routines
!        Modified 02-09-30 P. Smolikova : variable d4 in NH
!        Modified 08-2002 C. Smith : use "w" as prognostic variable in the
!         semi-lag advection of vertical divergence in the NH model.
!        Modified 03-01-31 P. Smolikova : variable d4 in 2tl PC NH
!        A. Untch 01-08-10: transforms to b-spline space for cubic spline 
!                           interpolation in the vertical
!     ------------------------------------------------------------------
#endif
#include "tsmbkind.h"

USE YOMCST  , ONLY : RD      , RCPD    , RCVD
USE YOMCT0  , ONLY : LPC_FULL, LPC_NOTR, LPC_NESC
USE YOMDYN  , ONLY : SITR
USE YOMDYNA , ONLY : LGWADV  , NVDVAR  , ND4SYS
USE YOMCVER , ONLY : LVSPLIP

!     ------------------------------------------------------------------

IMPLICIT NONE

! * INPUT:
LOGICAL,INTENT(IN) ::  LDNHSITER
CHARACTER*1,INTENT(IN) :: CDCONF
LOGICAL,INTENT(IN) ::  LDFULLIMP
INTEGER_M,INTENT(IN) ::  KPROMA
INTEGER_M,INTENT(IN) ::  KPROMVC
INTEGER_M,INTENT(IN) ::  KPROMNH
INTEGER_M,INTENT(IN) ::  KSTART
INTEGER_M,INTENT(IN) ::  KPROF
INTEGER_M,INTENT(IN) ::  KFPASS
INTEGER_M,INTENT(IN) ::  KFLEV
INTEGER_M,INTENT(IN) ::  KFLSA
INTEGER_M,INTENT(IN) ::  KFLEN
INTEGER_M,INTENT(IN) ::  KSLEVW
INTEGER_M,INTENT(IN) ::  KWLAG
INTEGER_M,INTENT(IN) ::  KTLAG
INTEGER_M,INTENT(IN) ::  KSPDLAG
INTEGER_M,INTENT(IN) ::  KSVDLAG
LOGICAL,INTENT(IN) ::  LDADVO3
LOGICAL,INTENT(IN) ::  LDADVL
LOGICAL,INTENT(IN) ::  LDADVI
LOGICAL,INTENT(IN) ::  LDADVA
LOGICAL,INTENT(IN) ::  LDNHDYN
LOGICAL,INTENT(IN) ::  LDVERTFE
LOGICAL,INTENT(IN) ::  LDVERCOR
REAL_B,INTENT(IN) ::  PDTS2
REAL_B,INTENT(IN) ::  PBT
REAL_B,INTENT(IN) ::  PBDT(KPROMA)
REAL_B,INTENT(IN) ::  PXI
REAL_B,INTENT(IN) ::  PBCOR_HORIZ
REAL_B,INTENT(IN) ::  PBCOR_VERT
INTEGER_M,INTENT(IN) ::  KSTEP
LOGICAL,INTENT(IN) ::  LDTWOTL
LOGICAL,INTENT(IN) ::  LDSETTLS
LOGICAL,INTENT(IN) ::  LDADVF
LOGICAL,INTENT(IN) ::  LDADVFW
REAL_B,INTENT(IN) ::  PESGP
REAL_B,INTENT(IN) ::  PESGM
REAL_B,INTENT(IN) ::  PVCRSSA0F(KPROMVC,KFLEV)
REAL_B,INTENT(IN) ::  PVCASRS0F(KPROMVC,KFLEV)
REAL_B,INTENT(IN) ::  PVCRSSA9F(KPROMVC,KFLEV)
REAL_B,INTENT(IN) ::  PVCW0F(KPROMVC,KFLEV)
REAL_B,INTENT(IN) ::  PGAGT0L(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PGAGT0M(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PTOD0  (KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSPDS0 (KPROMNH,KFLEV)
REAL_B,INTENT(IN) ::  PLPD0  (KPROMNH,KFLEV)
REAL_B,INTENT(IN) ::  PDPD0  (KPROMNH,0:KFLEV)
REAL_B,INTENT(IN) ::  PGAGT9L(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PGAGT9M(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PTOD9  (KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSPDS9 (KPROMNH,KFLEV)
REAL_B,INTENT(IN) ::  PLPD9  (KPROMNH,KFLEV)
REAL_B,INTENT(IN) ::  PDPD9  (KPROMNH,0:KFLEV)
REAL_B,INTENT(IN) ::  PSGRTL (KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSGRTM (KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PGNORDL(KPROMA)
REAL_B,INTENT(IN) ::  PGNORDM(KPROMA)
REAL_B,INTENT(IN) ::  PRCORI(KPROMA)
REAL_B,INTENT(IN) ::  PRCORIC(KPROMA)
REAL_B,INTENT(IN) ::  POMVRL(KPROMA)
REAL_B,INTENT(IN) ::  POMVRM(KPROMA)
REAL_B,INTENT(IN) ::  PCMSLP0
REAL_B,INTENT(IN) ::  POROG(KPROMA)
REAL_B,INTENT(IN) ::  POROGL(KPROMA),POROGM(KPROMA)
REAL_B,INTENT(IN) ::  PTSUR
REAL_B,INTENT(IN) ::  PRD
REAL_B,INTENT(IN) ::  PCORDIH(0:KFLEV),PCORDIF(KFLEV)
REAL_B,INTENT(IN) ::  PKAP(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PVVEL(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PRDELP(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PEVEL(KPROMA,0:KFLEV)
REAL_B,INTENT(IN) ::  P3DIVG(KPROMNH,KFLEV)
REAL_B,INTENT(IN) ::  PTNDPD(KPROMNH,KFLEV)
REAL_B,INTENT(IN) ::  PTNDVD(KPROMNH,KFLEV)
REAL_B,INTENT(IN) ::  PTNDGW(KPROMNH,0:KFLEV)
REAL_B,INTENT(IN) ::  PUT0(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PVT0(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PTT0(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PQT0(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PO3T0(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PLT0(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PIT0(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PAT0(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSVT0(KPROMA,KFLEV,KFPASS)
REAL_B,INTENT(IN) ::  PSPDT0(KPROMNH,KFLEV)
REAL_B,INTENT(IN) ::  PSVDT0(KPROMNH,KFLEV)
REAL_B,INTENT(IN) ::  PSVDAUXT0(KPROMNH,KFLEV)
REAL_B,INTENT(IN) ::  PGWT0(KPROMNH,0:KFLEV)
REAL_B,INTENT(IN) ::  PD3Y0(KPROMNH,KFLEV)
REAL_B,INTENT(IN) ::  PUT9(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PVT9(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PTT9(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PQT9(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PO3T9(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PLT9(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PIT9(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PAT9(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSVT9(KPROMA,KFLEV,KFPASS)
REAL_B,INTENT(IN) ::  PSPDT9(KPROMNH,KFLEV)
REAL_B,INTENT(IN) ::  PSVDT9(KPROMNH,KFLEV)
REAL_B,INTENT(IN) ::  PSVDAUXT9(KPROMNH,KFLEV)
REAL_B,INTENT(IN) ::  PGWT9(KPROMNH,0:KFLEV)
REAL_B,INTENT(IN) ::  PD3Y9(KPROMNH,KFLEV)
REAL_B,INTENT(IN) ::  PXM(KPROMNH,KFLEV)
REAL_B,INTENT(IN) ::  PX0(KPROMNH,KFLEV)

! * INPUT/OUTPUT:
REAL_B,INTENT(INOUT) ::  PUNLT9(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PVNLT9(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PTNLT9(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PSPDNLT9(KPROMNH,KFLEV)
REAL_B,INTENT(INOUT) ::  PVWVNLT9(KPROMNH,KSLEVW:KFLEV)

REAL_B,INTENT(INOUT) ::  PCUNLT9(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PCVNLT9(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PCTNLT9(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PCSPDNLT9(KPROMNH,KFLEV)
REAL_B,INTENT(INOUT) ::  PCVWVNLT9(KPROMNH,KSLEVW:KFLEV)
REAL_B,INTENT(INOUT) ::  PCSVDAUXT9(KPROMNH,KFLEV)

REAL_B,INTENT(INOUT) ::  PCUNLT99(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PCVNLT99(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PCTNLT99(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PCSPDNLT99(KPROMNH,KFLEV)
REAL_B,INTENT(INOUT) ::  PCVWVNLT99(KPROMNH,KSLEVW:KFLEV)

REAL_B,INTENT(INOUT) ::  PUL0(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PVL0(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PTL0(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PSPDL0(KPROMNH,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PVWVL0(KPROMNH,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PUL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PVL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PTL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PQL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PO3L9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PO3SPL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PLL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PIL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PAL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PSVL9(KPROMA,KFLSA:KFLEN,KFPASS)
REAL_B,INTENT(INOUT) ::  PSPDL9(KPROMNH,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PVWVL9(KPROMNH,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PSVDAUXL9(KPROMNH,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PVCRSSAL9(KPROMVC,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PUT1(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PVT1(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PTT1(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PSPDT1(KPROMNH,KFLEV)
REAL_B,INTENT(INOUT) ::  PVWVT1(KPROMNH,KSLEVW:KFLEV)
REAL_B,INTENT(INOUT) ::  PSVDAUXT1(KPROMNH,KFLEV)

! * OUTPUT:
REAL_B,INTENT(OUT) ::  PUSI(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PVSI(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PTSI(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PSPDSI(KPROMNH,KFLEV)
REAL_B,INTENT(OUT) ::  PVWVSI(KPROMNH,KSLEVW:KFLEV)

REAL_B, INTENT(OUT) :: PMOY1U(KPROMA,KFLEV)
REAL_B, INTENT(OUT) :: PMOY1V(KPROMA,KFLEV)
REAL_B, INTENT(OUT) :: PMOY1T(KPROMA,KFLEV)
REAL_B, INTENT(OUT) :: PMOY1SPD(KPROMA,KFLEV)
REAL_B, INTENT(OUT) :: PMOY1VWV(KPROMA,KSLEVW:KFLEV)

! * INPUT-TEST:
CHARACTER*6,INTENT(IN) :: CDLOCK

! * LOCAL REAL ARRAYS:
REAL_B               ::  ZWT0(KPROMA)
REAL_B , ALLOCATABLE ::  ZUSI9(:,:)
REAL_B , ALLOCATABLE ::  ZVSI9(:,:)
REAL_B , ALLOCATABLE ::  ZTSI9(:,:)
REAL_B , ALLOCATABLE ::  ZSPDSI9(:,:)
REAL_B , ALLOCATABLE ::  ZVWVSI9(:,:)
! * Used for NVDVAR=4 in NH
REAL_B , ALLOCATABLE ::  ZHELP(:,:)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: JLEV, JVAR

! * LOCAL LOGICAL SCALARS:
LOGICAL :: LLSETTLSW, LLCT, LLPR

! * LOCAL REAL SCALARS:
!     -------------------------------------------------------
!     Variables depending on second-order uncentering "xidt":
!       - first timestep: ZXIGM=1-xidt; ZXIGP=1+xidt
!       - other timesteps: ZXIGM=ZXIGP=1+xidt
REAL_B :: ZXIGM, ZXIGP
!     -------------------------------------------------------
REAL_B :: ZBC1H, ZBC2H, ZBC1V, ZBC2V, ZCMSLP

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LATTEX') CALL ABOR1('LATTEX: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------
LLCT =(LDFULLIMP.AND.CDCONF.EQ.'T').OR.(LPC_FULL.AND.CDCONF.EQ.'S') ! corrector step
LLPR =LPC_FULL.AND.CDCONF.EQ.'A' ! full predictor step

! * Allocate arrays for 3TL scheme:
IF(.NOT.LDTWOTL)THEN
  ALLOCATE( ZUSI9(KPROMA,KFLEV))
  ALLOCATE( ZVSI9(KPROMA,KFLEV))
  ALLOCATE( ZTSI9(KPROMA,KFLEV))
  IF( LDNHDYN )THEN
    ALLOCATE( ZSPDSI9(KPROMA,KFLEV))
    ALLOCATE( ZVWVSI9(KPROMA,KSLEVW:KFLEV))
  ENDIF
ENDIF

! * Allocate aux.array for d4 variable and fill it
IF(LDNHDYN.AND.(NVDVAR==4)) THEN
  ALLOCATE( ZHELP(KPROMA,KFLEV))
  IF (LDTWOTL) THEN
    IF (LLCT) THEN
    ! corrector step
      ZHELP(KSTART:KPROF,1:KFLEV)=PCSVDAUXT9(KSTART:KPROF,1:KFLEV)
    ELSEIF (LLPR) THEN
    ! predictor step
      ZHELP(KSTART:KPROF,1:KFLEV)=PSVDAUXT0(KSTART:KPROF,1:KFLEV) &
       & -PSVDT0(KSTART:KPROF,1:KFLEV) +PD3Y0(KSTART:KPROF,1:KFLEV)
      PCSVDAUXT9(KSTART:KPROF,1:KFLEV)=ZHELP(KSTART:KPROF,1:KFLEV)
    ELSE ! SI step
      ZHELP(KSTART:KPROF,1:KFLEV)=PSVDAUXT0(KSTART:KPROF,1:KFLEV) &
       & -PSVDT0(KSTART:KPROF,1:KFLEV) +PD3Y0(KSTART:KPROF,1:KFLEV)
    ENDIF
  ELSE
    ZHELP(KSTART:KPROF,1:KFLEV)=PSVDAUXT9(KSTART:KPROF,1:KFLEV) &
     & -PSVDT9(KSTART:KPROF,1:KFLEV) +PD3Y9(KSTART:KPROF,1:KFLEV)
  ENDIF
ENDIF

IF(LDFULLIMP)THEN
  ZBC1H=2.-2.*PBCOR_HORIZ
  ZBC2H=2.-ZBC1H
  ZBC1V=2.-2.*PBCOR_VERT
  ZBC2V=2.-ZBC1V
ELSE
  ZBC1H=PESGM
  ZBC2H=PESGP
  ZBC1V=PESGM
  ZBC2V=PESGP
ENDIF


ZCMSLP=PCMSLP0/(PRD*PTSUR)
IF (KSTEP <= 0) THEN
  ZXIGM=(_ONE_-PXI)
  ZXIGP=(_ONE_+PXI)
ELSE
  ZXIGM=(_ONE_+PXI)
  ZXIGP=(_ONE_+PXI)
ENDIF

!*       1.   Momentum equation.

! * LDSETTLS is replaced by LLSETTLSW=.FALSE. for wind-eqn if VESL>0 because
!   stable extrapolation deteriorates scores without improving stability.

IF (PESGP > PESGM) THEN
  LLSETTLSW=.FALSE.
ELSE
  LLSETTLSW=LDSETTLS
ENDIF

DO JLEV=1,KFLEV

  PUSI(KSTART:KPROF,JLEV)=PBT*PGAGT0L(KSTART:KPROF,JLEV)
!   * Add pressure gradient term in the U-wind equation.
!     Convert semi-reduced pressure gradient term into geographical pressure
!     gradient term before adding by multiplying it by "a/rs".
  IF (LDVERCOR) THEN
    PMOY1U(KSTART:KPROF,JLEV) = &
     & -PDTS2*PVCASRS0F(KSTART:KPROF,JLEV)*PSGRTL(KSTART:KPROF,JLEV)
  ELSE
    PMOY1U(KSTART:KPROF,JLEV) = -PDTS2*PSGRTL(KSTART:KPROF,JLEV)
  ENDIF
!   * Add "- 2 Omega vec V" explicit contribution when required.
  IF (.NOT.LDADVF) THEN
    PMOY1U(KSTART:KPROF,JLEV)=PMOY1U(KSTART:KPROF,JLEV) &
     & +PDTS2*PRCORI(KSTART:KPROF)*PVT0(KSTART:KPROF,JLEV)
  ENDIF
!   * Add "- 2 Omega vec W k" explicit contribution when required.
  IF (LDVERCOR.AND.(.NOT.LDADVFW)) THEN
    PMOY1U(KSTART:KPROF,JLEV)=PMOY1U(KSTART:KPROF,JLEV)-PDTS2* &
     & PGNORDM(KSTART:KPROF)*PRCORIC(KSTART:KPROF)*PVCW0F(KSTART:KPROF,JLEV)
  ENDIF
!   * Add "- 2 Omega vec (1-a/rs) V" residual explicit contrib when required.
  IF (LDVERCOR.AND.LDADVF.AND.(.NOT.LDADVFW)) THEN
    PMOY1U(KSTART:KPROF,JLEV)=PMOY1U(KSTART:KPROF,JLEV) &
     & +PDTS2*PRCORI(KSTART:KPROF)*PVT0(KSTART:KPROF,JLEV) &
     & *(_ONE_-PVCASRS0F(KSTART:KPROF,JLEV))
  ENDIF
!   * Add "- 2 Omega vec (a/rs-1) V" residual explicit contrib when required.
  IF (LDVERCOR.AND.(.NOT.LDADVF).AND.LDADVFW) THEN
    PMOY1U(KSTART:KPROF,JLEV)=PMOY1U(KSTART:KPROF,JLEV) &
     & +PDTS2*PRCORI(KSTART:KPROF)*PVT0(KSTART:KPROF,JLEV) &
     & *(PVCASRS0F(KSTART:KPROF,JLEV)-_ONE_)
  ENDIF

  PVSI(KSTART:KPROF,JLEV)=PBT*PGAGT0M(KSTART:KPROF,JLEV)
!   * Add pressure gradient term in the V-wind equation.
!     Convert semi-reduced pressure gradient term into geographical pressure
!     gradient term before adding by multiplying it by "a/rs".
  IF (LDVERCOR) THEN
    PMOY1V(KSTART:KPROF,JLEV) = &
     & -PDTS2*PVCASRS0F(KSTART:KPROF,JLEV)*PSGRTM(KSTART:KPROF,JLEV)
  ELSE
    PMOY1V(KSTART:KPROF,JLEV) = -PDTS2*PSGRTM(KSTART:KPROF,JLEV)
  ENDIF
!   * Add "- 2 Omega vec V" explicit contribution when required.
  IF (.NOT.LDADVF) THEN
    PMOY1V(KSTART:KPROF,JLEV)=PMOY1V(KSTART:KPROF,JLEV) &
     & -PDTS2*PRCORI(KSTART:KPROF)*PUT0(KSTART:KPROF,JLEV)
  ENDIF
!   * Add "- 2 Omega vec W k" explicit contribution when required.
  IF (LDVERCOR.AND.(.NOT.LDADVFW)) THEN
    PMOY1V(KSTART:KPROF,JLEV)=PMOY1V(KSTART:KPROF,JLEV)+PDTS2* &
     & PGNORDL(KSTART:KPROF)*PRCORIC(KSTART:KPROF)*PVCW0F(KSTART:KPROF,JLEV)
  ENDIF
!   * Add "- 2 Omega vec (1-a/rs) V" residual explicit contrib when required.
  IF (LDVERCOR.AND.LDADVF.AND.(.NOT.LDADVFW)) THEN
    PMOY1V(KSTART:KPROF,JLEV)=PMOY1V(KSTART:KPROF,JLEV) &
     & -PDTS2*PRCORI(KSTART:KPROF)*PUT0(KSTART:KPROF,JLEV) &
     & *(_ONE_-PVCASRS0F(KSTART:KPROF,JLEV))
  ENDIF
!   * Add "- 2 Omega vec (a/rs-1) V" residual explicit contrib when required.
  IF (LDVERCOR.AND.(.NOT.LDADVF).AND.LDADVFW) THEN
    PMOY1V(KSTART:KPROF,JLEV)=PMOY1V(KSTART:KPROF,JLEV) &
     & -PDTS2*PRCORI(KSTART:KPROF)*PUT0(KSTART:KPROF,JLEV) &
     & *(PVCASRS0F(KSTART:KPROF,JLEV)-_ONE_)
  ENDIF

ENDDO

IF(.NOT.(LDNHSITER.AND.LPC_NOTR) )THEN

  IF (LDTWOTL) THEN
  
    CALL LATTEX_DNT( CDCONF, LDFULLIMP &
                 &, KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,KSTEP &
                 &, LLSETTLSW &
                 &, KWLAG ,PESGP, PESGM,PXI  ,ZXIGP ,ZXIGM,ZBC2H,ZBC1H  &
                 &, PUT0  , PUT9 &
                 &, PMOY1U &
                 &, PUSI , PUNLT9, PUT1  ,PUL0   ,PUL9   &
                 &, PCUNLT9, PCUNLT99 &
                 &)
  
  
    CALL LATTEX_DNT( CDCONF, LDFULLIMP &
                 &, KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,KSTEP &
                 &, LLSETTLSW &
                 &, KWLAG ,PESGP, PESGM ,PXI  ,ZXIGP ,ZXIGM,ZBC2H , ZBC1H &
                 &, PVT0  , PVT9 &
                 &, PMOY1V &
                 &, PVSI , PVNLT9, PVT1  ,PVL0   ,PVL9   &
                 &, PCVNLT9, PCVNLT99 &
                 &)
  
    IF(LDVERCOR.AND.LDADVFW) THEN
  !   * need to interpolate "rs/a" (instant t) at O.
      DO JLEV=1,KFLEV
        PVCRSSAL9(KSTART:KPROF,JLEV)=PVCRSSAL9(KSTART:KPROF,JLEV) &
         & +PVCRSSA0F(KSTART:KPROF,JLEV)
      ENDDO
    ENDIF
  
  ELSE
  
    DO JLEV=1,KFLEV
      ZUSI9(KSTART:KPROF,JLEV)=PBT*PGAGT9L(KSTART:KPROF,JLEV)
      ZVSI9(KSTART:KPROF,JLEV)=PBT*PGAGT9M(KSTART:KPROF,JLEV)
    ENDDO
  
    CALL LATTEX_TNT( KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN &
                 &, KWLAG , PESGP , PESGM &
                 &, PUT9 &
                 &, PMOY1U, ZUSI9  &
                 &, PUSI  , PUT1  ,PUL0   ,PUL9   &
                 &)
  
    CALL LATTEX_TNT( KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN &
                 &, KWLAG , PESGP , PESGM &
                 &, PVT9 &
                 &, PMOY1V, ZVSI9  &
                 &, PVSI  , PVT1  ,PVL0   ,PVL9   &
                 &)
  
    IF(LDVERCOR.AND.LDADVFW) THEN
  !   * need to interpolate "rs/a" (instant t-dt) at O.
      DO JLEV=1,KFLEV
        PVCRSSAL9(KSTART:KPROF,JLEV)=PVCRSSAL9(KSTART:KPROF,JLEV) &
         & +PVCRSSA9F(KSTART:KPROF,JLEV)
      ENDDO
    ENDIF

  ENDIF
  
  IF(LDADVF.AND.(.NOT.LDADVFW)) THEN
    DO JLEV=1,KFLEV
      PUT1(KSTART:KPROF,JLEV)=PUT1(KSTART:KPROF,JLEV)-POMVRL(KSTART:KPROF)
      PVT1(KSTART:KPROF,JLEV)=PVT1(KSTART:KPROF,JLEV)-POMVRM(KSTART:KPROF)
    ENDDO
  ENDIF

ENDIF

!*       2.   Temperature equation.


DO JLEV=1,KFLEV

  PTSI(KSTART:KPROF,JLEV)=PBDT(KSTART:KPROF)*PTOD0(KSTART:KPROF,JLEV)
  IF (LDNHDYN) THEN
!     ?????? only valid for ldvercor=false, ldvercor=true to be coded.
    PMOY1T(KSTART:KPROF,JLEV)=&
     &PDTS2*(_ONE_-( _ONE_/(_ONE_-PKAP(KSTART:KPROF,JLEV)) ))&
     &*PTT0(KSTART:KPROF,JLEV)*P3DIVG(KSTART:KPROF,JLEV)&
     &+PDTS2*ZCMSLP*PCORDIF(JLEV)&
     &*PUT0(KSTART:KPROF,JLEV)*POROGL(KSTART:KPROF)&
     &+PDTS2*ZCMSLP*PCORDIF(JLEV)&
     &*PVT0(KSTART:KPROF,JLEV)*POROGM(KSTART:KPROF)&
     &+PDTS2*ZCMSLP*(PCORDIH(JLEV)-PCORDIH(JLEV-1))*_HALF_ &
     &*(PEVEL(KSTART:KPROF,JLEV)+PEVEL(KSTART:KPROF,JLEV-1))&
     &*PRDELP(KSTART:KPROF,JLEV)*POROG(KSTART:KPROF)
  ELSE
    IF(LDVERTFE) THEN
      ZWT0(KSTART:KPROF)=PEVEL(KSTART:KPROF,JLEV)*PRDELP(KSTART:KPROF,JLEV)
    ELSE
      ZWT0(KSTART:KPROF)=_HALF_*(PEVEL(KSTART:KPROF,JLEV)&
       &+PEVEL(KSTART:KPROF,JLEV-1))*PRDELP(KSTART:KPROF,JLEV)
    ENDIF
    PMOY1T(KSTART:KPROF,JLEV)=&
     &PDTS2*ZCMSLP*PCORDIF(JLEV)&
     &*PUT0(KSTART:KPROF,JLEV)*POROGL(KSTART:KPROF)&
     &+PDTS2*ZCMSLP*PCORDIF(JLEV)&
     &*PVT0(KSTART:KPROF,JLEV)*POROGM(KSTART:KPROF)
    IF(LDVERCOR) THEN
      PMOY1T(KSTART:KPROF,JLEV)=PMOY1T(KSTART:KPROF,JLEV)*PVCASRS0F(KSTART:KPROF,JLEV)
    ENDIF
    PMOY1T(KSTART:KPROF,JLEV)=PMOY1T(KSTART:KPROF,JLEV)&
     &+PDTS2*PKAP(KSTART:KPROF,JLEV)*PTT0(KSTART:KPROF,JLEV)&
     &*PVVEL(KSTART:KPROF,JLEV)&
     &+PDTS2*ZCMSLP*(PCORDIH(JLEV)-PCORDIH(JLEV-1))&
     &*ZWT0(KSTART:KPROF)*POROG(KSTART:KPROF)
  ENDIF

ENDDO

IF( .NOT.(LDNHSITER.AND.LPC_NOTR) )THEN

  IF (LDTWOTL) THEN
  
    CALL LATTEX_DNT( CDCONF, LDFULLIMP &
                 &, KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,KSTEP &
                 &, LDSETTLS &
                 &, KTLAG ,PESGP, PESGM, PXI  ,ZXIGP ,ZXIGM,ZBC2V , ZBC1V &
                 &, PTT0  , PTT9 &
                 &, PMOY1T &
                 &, PTSI , PTNLT9, PTT1  ,PTL0   ,PTL9   &
                 &, PCTNLT9, PCTNLT99 &
                 &)
  
  ELSE
  
    DO JLEV=1,KFLEV
      ZTSI9(KSTART:KPROF,JLEV)=PBDT(KSTART:KPROF)*PTOD9(KSTART:KPROF,JLEV)
    ENDDO
  
    CALL LATTEX_TNT( KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN &
                 &, KTLAG , PESGP , PESGM &
                 &, PTT9 &
                 &, PMOY1T, ZTSI9  &
                 &, PTSI  , PTT1  ,PTL0   ,PTL9   &
                 &)
  
  ENDIF

  IF (LDNHDYN.AND.(NVDVAR==4).AND.(ND4SYS==4)) THEN
    DO JLEV=1,KFLEV
      PTL9(KSTART:KPROF,JLEV)=PTL9(KSTART:KPROF,JLEV) &
       & -_TWO_*PBDT(KSTART:KPROF)*(RD*SITR/RCVD)*ZHELP(KSTART:KPROF,JLEV)
    ENDDO
  ENDIF
  
  DO JLEV=1,KFLEV
  
    PTT1(KSTART:KPROF,JLEV)=PTT1(KSTART:KPROF,JLEV)&
     &-PCORDIF(JLEV)*ZCMSLP*POROG(KSTART:KPROF)       
    PTL9(KSTART:KPROF,JLEV)=PTL9(KSTART:KPROF,JLEV)&
     &+PCORDIF(JLEV)*ZCMSLP*POROG(KSTART:KPROF)
  
  ENDDO


  !*       3.   Other thermodynamic equations: 
  !             - Moisture equation.
  !             - Prognostic ozone equation (EC).
  !             - Liquid water, ice and cloudiness equations.

  IF (LDTWOTL) THEN
  
    IF(LLCT)THEN
      PQL9(KSTART:KPROF,1:KFLEV) = PQL9(KSTART:KPROF,1:KFLEV)&
       &+PQT9(KSTART:KPROF,1:KFLEV)
      IF (LDADVO3) THEN
        PO3L9(KSTART:KPROF,1:KFLEV) = PO3L9(KSTART:KPROF,1:KFLEV)&
         &+PO3T9(KSTART:KPROF,1:KFLEV)
      ENDIF
      IF (LDADVL) THEN
        PLL9(KSTART:KPROF,1:KFLEV) = PLL9(KSTART:KPROF,1:KFLEV)&
         &+PLT9(KSTART:KPROF,1:KFLEV)
      ENDIF
      IF (LDADVI) THEN
        PIL9(KSTART:KPROF,1:KFLEV) = PIL9(KSTART:KPROF,1:KFLEV)&
         &+PIT9(KSTART:KPROF,1:KFLEV)
      ENDIF
      IF(LDADVA) THEN
        PAL9(KSTART:KPROF,1:KFLEV) = PAL9(KSTART:KPROF,1:KFLEV)&
         &+PAT9(KSTART:KPROF,1:KFLEV)
      ENDIF
    ELSE
      PQL9(KSTART:KPROF,1:KFLEV) = PQL9(KSTART:KPROF,1:KFLEV)&
       &+PQT0(KSTART:KPROF,1:KFLEV)
      IF (LDADVO3) THEN
        PO3L9(KSTART:KPROF,1:KFLEV) = PO3L9(KSTART:KPROF,1:KFLEV)&
         &+PO3T0(KSTART:KPROF,1:KFLEV)
      ENDIF
      IF (LDADVL) THEN
        PLL9(KSTART:KPROF,1:KFLEV) = PLL9(KSTART:KPROF,1:KFLEV)&
         &+PLT0(KSTART:KPROF,1:KFLEV)
      ENDIF
      IF (LDADVI) THEN
        PIL9(KSTART:KPROF,1:KFLEV) = PIL9(KSTART:KPROF,1:KFLEV)&
         &+PIT0(KSTART:KPROF,1:KFLEV)
      ENDIF
      IF(LDADVA) THEN
        PAL9(KSTART:KPROF,1:KFLEV) = PAL9(KSTART:KPROF,1:KFLEV)&
         &+PAT0(KSTART:KPROF,1:KFLEV)
      ENDIF
    ENDIF
  
  ELSE
  
    PQL9(KSTART:KPROF,1:KFLEV) = PQL9(KSTART:KPROF,1:KFLEV)&
     &+PQT9(KSTART:KPROF,1:KFLEV)
    IF (LDADVO3) THEN
      PO3L9(KSTART:KPROF,1:KFLEV) = PO3L9(KSTART:KPROF,1:KFLEV)&
       &+PO3T9(KSTART:KPROF,1:KFLEV)
    ENDIF
    IF (LDADVL) THEN
      PLL9(KSTART:KPROF,1:KFLEV) = PLL9(KSTART:KPROF,1:KFLEV)&
       &+PLT9(KSTART:KPROF,1:KFLEV)
    ENDIF
    IF (LDADVI) THEN
      PIL9(KSTART:KPROF,1:KFLEV) = PIL9(KSTART:KPROF,1:KFLEV)&
       &+PIT9(KSTART:KPROF,1:KFLEV)
    ENDIF
    IF(LDADVA) THEN
      PAL9(KSTART:KPROF,1:KFLEV) = PAL9(KSTART:KPROF,1:KFLEV)&
       &+PAT9(KSTART:KPROF,1:KFLEV)
    ENDIF

  ENDIF

  ! * Transform the fields to be interpolated with cubic spline in the
  !   vertical to "B-spline space".

  IF(LVSPLIP) THEN
    ! O3:
    PO3SPL9(:,:)=PO3L9(:,:)
    CALL VSPLTRANS(KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,PO3SPL9)
  ENDIF

  
  !*       4.   Passive scalars equations.
  
  IF (LDTWOTL) THEN
  
    DO JVAR=1,KFPASS
      PSVL9(KSTART:KPROF,1:KFLEV,JVAR)=&
       &PSVL9(KSTART:KPROF,1:KFLEV,JVAR)&
       &+PSVT0(KSTART:KPROF,1:KFLEV,JVAR)
    ENDDO
  
  ELSE
  
    DO JVAR=1,KFPASS
      PSVL9(KSTART:KPROF,1:KFLEV,JVAR)=&
       &PSVL9(KSTART:KPROF,1:KFLEV,JVAR)&
       &+PSVT9(KSTART:KPROF,1:KFLEV,JVAR)
    ENDDO
  
  ENDIF

ENDIF

!*       5.   Anhydrostatic variables equations: "P-hat".

IF (LDNHDYN) THEN

!   ?????? only valid for ldvercor=false, ldvercor=true to be coded.

  DO JLEV=1,KFLEV
    PSPDSI(KSTART:KPROF,JLEV)=PBDT(KSTART:KPROF)*PSPDS0(KSTART:KPROF,JLEV)
    PMOY1SPD(KSTART:KPROF,JLEV)=PDTS2*PTNDPD(KSTART:KPROF,JLEV)
  ENDDO

  IF(.NOT.(LDNHSITER.AND.LPC_NOTR) )THEN

    IF (LDTWOTL) THEN
  
      CALL LATTEX_DNT( CDCONF, LDFULLIMP &
                   &, KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,KSTEP &
                   &, LDSETTLS &
                   &, KSPDLAG ,PESGP, PESGM,PXI  ,ZXIGP ,ZXIGM,ZBC2V , ZBC1V &
                   &, PSPDT0  , PSPDT9 &
                   &, PMOY1SPD &
                   &, PSPDSI , PSPDNLT9, PSPDT1  ,PSPDL0   ,PSPDL9   &
                   &, PCSPDNLT9, PCSPDNLT99 &
                   &)
    ELSE
  
      DO JLEV=1,KFLEV
        ZSPDSI9(KSTART:KPROF,JLEV)=PBDT(KSTART:KPROF)*PSPDS9(KSTART:KPROF,JLEV)
      ENDDO
  
      CALL LATTEX_TNT( KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN &
                 &, KSPDLAG , PESGP , PESGM &
                 &, PSPDT9 &
                 &, PMOY1SPD, ZSPDSI9  &
                 &, PSPDSI  , PSPDT1  ,PSPDL0   ,PSPDL9   &
                 &)
    ENDIF

    IF ((NVDVAR==4).AND.(ND4SYS==4)) THEN
      DO JLEV=1,KFLEV
        PSPDL9(KSTART:KPROF,JLEV)=PSPDL9(KSTART:KPROF,JLEV) &
         & +_TWO_*PBDT(KSTART:KPROF)*(RCPD/RCVD)*ZHELP(KSTART:KPROF,JLEV) 
      ENDDO
    ENDIF
  

  ENDIF

ENDIF

!*       6.   Anhydrostatic variables equations: "d-hat".

IF (LDNHDYN.AND.(.NOT.LGWADV)) THEN

!   ?????? only valid for ldvercor=false, ldvercor=true to be coded.

  DO JLEV=1,KFLEV
    PVWVSI(KSTART:KPROF,JLEV)=PBT*PLPD0(KSTART:KPROF,JLEV)
    PMOY1VWV(KSTART:KPROF,JLEV)=PDTS2*PTNDVD(KSTART:KPROF,JLEV)
  ENDDO

  IF( .NOT.(LDNHSITER.AND.LPC_NOTR) )THEN

    IF (LDTWOTL) THEN

      CALL LATTEX_DNT(CDCONF,LDFULLIMP &
                    &,KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,KSTEP &
                    &,LDSETTLS &
                    &,KSVDLAG,PESGP,PESGM,PXI,ZXIGP,ZXIGM,ZBC2V,ZBC1V &
                    &,PSVDT0,PSVDT9 &
                    &,PMOY1VWV &
                    &,PVWVSI,PVWVNLT9,PVWVT1,PVWVL0,PVWVL9 &
                    &,PCVWVNLT9,PCVWVNLT99 &
                    &)

      IF (NVDVAR==4) THEN 
        PVWVT1(KSTART:KPROF,1:KFLEV)=PVWVT1(KSTART:KPROF,1:KFLEV) &
         & +PXM(KSTART:KPROF,1:KFLEV)
        PSVDAUXT1(KSTART:KPROF,1:KFLEV)=-PXM(KSTART:KPROF,1:KFLEV)
        PVWVL9(KSTART:KPROF,1:KFLEV)=PVWVL9(KSTART:KPROF,1:KFLEV) &
         & -PX0(KSTART:KPROF,1:KFLEV)
        IF ((ND4SYS == 1).OR.(ND4SYS == 4)) THEN
          PSVDAUXL9(KSTART:KPROF,1:KFLEV)=ZHELP(KSTART:KPROF,1:KFLEV)
        ELSEIF (ND4SYS == 2) THEN
          PSVDAUXL9(KSTART:KPROF,1:KFLEV)=-ZHELP(KSTART:KPROF,1:KFLEV)
        ELSEIF (ND4SYS == 3) THEN
          PVWVL9(KSTART:KPROF,1:KFLEV)=PVWVL9(KSTART:KPROF,1:KFLEV) &
           & +_TWO_*ZHELP(KSTART:KPROF,1:KFLEV)
          PSVDAUXL9(KSTART:KPROF,1:KFLEV)=-ZHELP(KSTART:KPROF,1:KFLEV)
        ENDIF
        IF (.NOT.LPC_NESC.AND..NOT.LLCT) THEN
          PVWVL9(KSTART:KPROF,1:KFLEV)=PVWVL9(KSTART:KPROF,1:KFLEV) &
           & +PXM(KSTART:KPROF,1:KFLEV)-PX0(KSTART:KPROF,1:KFLEV)
          PSVDAUXL9(KSTART:KPROF,1:KFLEV)=PSVDAUXL9(KSTART:KPROF,1:KFLEV) &
           & -PXM(KSTART:KPROF,1:KFLEV)+PX0(KSTART:KPROF,1:KFLEV)
        ENDIF
      ENDIF

    ELSE
   
      DO JLEV=1,KFLEV
        ZVWVSI9(KSTART:KPROF,JLEV)=PBT*PLPD9(KSTART:KPROF,JLEV)
      ENDDO
  
      CALL LATTEX_TNT( KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN &
                    &, KSVDLAG , PESGP , PESGM &
                    &, PSVDT9 &
                    &, PMOY1VWV, ZVWVSI9  &
                    &, PVWVSI  , PVWVT1  ,PVWVL0   ,PVWVL9   &
                    &)

      IF (NVDVAR==4) THEN 
        PVWVT1(KSTART:KPROF,1:KFLEV)=PVWVT1(KSTART:KPROF,1:KFLEV) &
         & +PD3Y0(KSTART:KPROF,1:KFLEV)
        PSVDAUXT1(KSTART:KPROF,1:KFLEV)=-PD3Y0(KSTART:KPROF,1:KFLEV)
        IF ((ND4SYS == 1).OR.(ND4SYS == 4)) THEN
          PVWVL9(KSTART:KPROF,1:KFLEV)=PVWVL9(KSTART:KPROF,1:KFLEV) &
           & +PD3Y0(KSTART:KPROF,1:KFLEV)-_TWO_*PD3Y9(KSTART:KPROF,1:KFLEV) 
          PSVDAUXL9(KSTART:KPROF,1:KFLEV)=PSVDAUXT9(KSTART:KPROF,1:KFLEV) &
           & -PSVDT9(KSTART:KPROF,1:KFLEV)-PD3Y0(KSTART:KPROF,1:KFLEV) &
           & +_TWO_*PD3Y9(KSTART:KPROF,1:KFLEV)
        ELSEIF (ND4SYS == 2) THEN
          PVWVL9(KSTART:KPROF,1:KFLEV)=PVWVL9(KSTART:KPROF,1:KFLEV) &
           & +PD3Y0(KSTART:KPROF,1:KFLEV)-_TWO_*PD3Y9(KSTART:KPROF,1:KFLEV) 
          PSVDAUXL9(KSTART:KPROF,1:KFLEV)=PSVDT9(KSTART:KPROF,1:KFLEV) &
           & -PSVDAUXT9(KSTART:KPROF,1:KFLEV)-PD3Y0(KSTART:KPROF,1:KFLEV)
        ELSEIF (ND4SYS == 3) THEN
          PVWVL9(KSTART:KPROF,1:KFLEV)=PVWVL9(KSTART:KPROF,1:KFLEV) &
           & -_TWO_*PSVDT9(KSTART:KPROF,1:KFLEV) &
           & +_TWO_*PSVDAUXT9(KSTART:KPROF,1:KFLEV) &
           & +PD3Y0(KSTART:KPROF,1:KFLEV)
          PSVDAUXL9(KSTART:KPROF,1:KFLEV)=PSVDT9(KSTART:KPROF,1:KFLEV) &
           & -PSVDAUXT9(KSTART:KPROF,1:KFLEV)-PD3Y0(KSTART:KPROF,1:KFLEV)
        ENDIF
      ENDIF

    ENDIF

  ENDIF

ENDIF

!*       7.   Anhydrostatic variables equations: "gw".

IF (LDNHDYN.AND.LGWADV) THEN

!   ?????? only valid for ldvercor=false, ldvercor=true to be coded.

! To avoid the addition of an extra global 3D array, PVWVSI initially
! holds the SI term for the gw equation. At the end of grid-point
! calculations it will be converted to the SI term for the d_hat equation.
! The SI stage then follows exactly as usual for the d_hat equation.

  DO JLEV=0,KFLEV
    PVWVSI(KSTART:KPROF,JLEV)=PBT*PDPD0(KSTART:KPROF,JLEV)
    PMOY1VWV(KSTART:KPROF,JLEV)=PDTS2*PTNDGW(KSTART:KPROF,JLEV)
  ENDDO

  IF( .NOT.(LDNHSITER.AND.LPC_NOTR) )THEN

    IF (LDTWOTL) THEN

      CALL LATTEX_DNT(CDCONF,LDFULLIMP &
                    &,KPROMA,KSTART,KPROF,KFLEV+1,KFLSA,KFLEN,KSTEP &
                    &,LDSETTLS &
                    &,KSVDLAG,PESGP,PESGM,PXI,ZXIGP,ZXIGM,ZBC2V,ZBC1V &
                    &,PGWT0,PGWT9 &
                    &,PMOY1VWV &
                    &,PVWVSI,PVWVNLT9,PVWVT1,PVWVL0,PVWVL9 &
                    &,PCVWVNLT9,PCVWVNLT99 &
                    &)

      !??? Case NVDVAR=4 noy yet coded.

    ELSE

      DO JLEV=0,KFLEV
        ZVWVSI9(KSTART:KPROF,JLEV)=PBT*PDPD9(KSTART:KPROF,JLEV)
      ENDDO

      CALL LATTEX_TNT(KPROMA,KSTART,KPROF,KFLEV+1,KFLSA,KFLEN &
                    &,KSVDLAG,PESGP,PESGM &
                    &,PGWT9 &
                    &,PMOY1VWV,ZVWVSI9 &
                    &,PVWVSI,PVWVT1,PVWVL0,PVWVL9 &
                    &)

      !??? Case NVDVAR=4 noy yet coded.

    ENDIF

  ENDIF

ENDIF

!*       8.   Rescale nonlinear models for LPC_NOTR scheme.

! ???
! IF( LPC_NOTR )THEN
!   * Quantities always on layers:
!   DO JLEV=1,KFLEV
!     PMOY1U(KSTART:KPROF,JLEV) = &
!      &PMOY1U(KSTART:KPROF,JLEV)*PBT/PDTS2
!     PMOY1V(KSTART:KPROF,JLEV) = &
!      &PMOY1V(KSTART:KPROF,JLEV)*PBT/PDTS2
!     PMOY1T(KSTART:KPROF,JLEV) = &
!      &PMOY1T(KSTART:KPROF,JLEV)*PBDT(KSTART:KPROF)/PDTS2
!     IF( LDNHDYN )THEN
!       PMOY1SPD(KSTART:KPROF,JLEV) = &
!        &PMOY1SPD(KSTART:KPROF,JLEV)*PBDT(KSTART:KPROF)/PDTS2
!     ENDIF
!   ENDDO
!   * Quantities on interlayers or layers according to LGWADV:
!   PMOY1VWV(KSTART:KPROF,KSLEVW:KFLEV) = &
!    &PMOY1VWV(KSTART:KPROF,KSLEVW:KFLEV)*PBT/PDTS2
! ENDIF

!*       9.   Deallocate arrays.

IF(.NOT.LDTWOTL)THEN
  IF( ALLOCATED( ZUSI9 ) ) DEALLOCATE( ZUSI9 )
  IF( ALLOCATED( ZVSI9 ) ) DEALLOCATE( ZVSI9 )
  IF( ALLOCATED( ZTSI9 ) ) DEALLOCATE( ZTSI9 )
  IF( LDNHDYN )THEN
    IF( ALLOCATED( ZVWVSI9 ) ) DEALLOCATE( ZVWVSI9 )
    IF( ALLOCATED( ZSPDSI9 ) ) DEALLOCATE( ZSPDSI9 )
  ENDIF
ENDIF

!  Deallocate aux.array for d4 variable in NH
IF(LDNHDYN.AND.(NVDVAR==4)) THEN
  IF( ALLOCATED( ZHELP ) ) DEALLOCATE( ZHELP )
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LATTEX



