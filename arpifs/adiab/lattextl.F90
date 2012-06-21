SUBROUTINE LATTEXTL(KPROMA,KSTART,KPROF,KFPASS,KFLEV,KFLSA &
                 &,KFLEN,KWLAG,KTLAG &
                 &,LDADVO3,LDCORAN &
                 &,PDTS2,PBT,PBDT,PXI &
                 &,KSTEP,KTRSLTYPE,LDTWOTL,LDSETTLS &
                 &,LDADVF,LD2TLFF,LDRFRIC &
                 &,PESGP,PESGM &
                 &,PGAGT0L,PGAGT0M,PTOD0 &
                 &,PGAGT9L,PGAGT9M,PTOD9 &
                 &,PSGRTL,PSGRTM,PRCORI,POMVRL,POMVRM,PCMSLP0 &
                 &,POROG,POROGL,POROGM,PTSUR,PRD,PCORDIH,PCORDIF &
                 &,PVETAH,PRATAX,PRATAH &
                 &,PKAP,PVVEL,PRDELP,PEVEL,PKRF &
                 &,PUT0,PVT0,PTT0,PQT0,PO3T0,PSVT0 &
                 &,PUT9,PVT9,PTT9,PQT9,PO3T9,PSVT9 &
                 &,PGAGT5L,PGAGT5M,PTOD5 &
                 &,PSGRT5L,PSGRT5M &
                 &,PKAP5,PVVEL5,PRDELP5,PEVEL5 &
                 &,PUT5,PVT5,PTT5,PQT5,PO3T5 &
                 &,PUT95,PVT95,PTT95,PQT95,PO3T95 &
                 &,PUNLT9,PVNLT9,PTNLT9 &
                 &,PUL0,PVL0,PTL0 &
                 &,PUL9,PVL9,PTL9,PQL9,PO3L9,PSVL9 &
                 &,PUT1,PVT1,PTT1 &
                 &,PUSI,PVSI,PTSI &
                 &,PUNLT95,PVNLT95,PTNLT95 &
                 &,PUL05,PVL05,PTL05 &
                 &,PUL95,PVL95,PTL95,PQL95,PO3L95 &
                 &,PUT15,PVT15 )      

#ifdef DOC
!**** *LATTEXTL* Semi-Lagrangian scheme.  (tangent-linear version)
!                Computation of the t and t-dt useful quantities
!                 at grid-points. Equations for tri-dimensional
!                 variables.

!     Purpose.
!     --------
!        * This subroutine computes the equation quantities to be
!          interpolated at each grid-point 
!          of the colocation grid (Gauss grid and poles at all levels), 
!          except for the derivative terms of CUD-5 scheme and the
!          residual vertical advections of non interpolating vertical
!          scheme. The terms considered here are the explicit terms and
!          the explicit part of the semi-implicit scheme (terms
!          previously computed in LASSIE or LANHSI).
!          Equations considered here are equations for tri-dimensional
!          variables: momentum, temperature, moisture, liquid water, ice,
!          cloudiness, passive scalar and anhydrostatic variables
!          (rescaled pressure departure "P-hat" and rescaled pseudo
!          vertical divergence "d") equations.
!        * Remark 1: when an alternate averaging is used for linear terms
!          in the 2TL SL scheme, the first timestep is treated differently
!          (first order uncentering), no uncentering is applied to the
!          total term ("cursive A") and the term saved in P[X]NLT9
!          is [ (Delta t/2) ("cursive A" - (1 + xidt) beta "cursive B") ]
!          instead of [ (Delta t/2) ("cursive A" - beta "cursive B") ].
!        * Remark 2: for lsettls=true, uncentering is applied to
!          the 'stable' extrapolation if vesl > 0 to avoid instability
!          in the momentum equation.


!**   Interface.
!     ----------
!        *CALL* *LATTEXTL(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of work.
!          KPROF   - depth of work.
!          KFPASS  - number of passive scalars in grid-point space.
!          KFLEV   - number of layers.
!          KFLSA   - lower number of layer for arrays with extra-layers.
!          KFLEN   - upper number of layer for arrays with extra-layers.
!          KWLAG   - type of SL discretisation for momentum equation.
!          KTLAG   - type of SL discretisation for temperature equation.
!          LDADVO3 - advection of thermodynamic ozone.
!          LDCORAN - .T.: analytical computation of 2*Omega*Vec*r if LDADVF=.T.
!          PDTS2   - 0.5*time step for the first time-integration step of
!                    a leap-frog scheme or all time-integration steps of
!                    a two-time level scheme; time step for the following
!                    time-integration steps of a leap-frog scheme.
!          PBT     - PDTS2*BETADT (BETADT is in YOMDYN) or zero 
!                    according to the value of CDCONF.
!          PBDT    - PBT if semi-implicit scheme with unreduced
!                    divergence, PBT*(c**2/GM**2) if semi-implicit
!                    scheme with reduced divergence.
!          PXI     - coeff. for "alternative averaging" in 2TL scheme.
!          KSTEP   - Number of the current time-step.
!          KTRSLTYPE - Storage mode for semi-Lag. trajectory (1 or 2)
!          LDTWOTL - .T./.F.: Two-time level/Three-time level SL scheme.
!          LDSETTLS- .T./.F.: Stable/Conventional extrapolations for SL2TL.
!          LDADVF  - .T./.F.: (Rochas implicit)/(No Rochas implicit)
!                    formulation for Coriolis term.
!          LDRFRIC - .T./.F.: Rayleigh friction for zonal wind/no Rayleigh fri.
!          PESGP   - (1 + uncentering factor).
!          PESGM   - (1 - uncentering factor).
!          PGAGT0L - semi-implicit term at time t for U-wind equation.
!          PGAGT0M - semi-implicit term at time t for V-wind equation.
!          PTOD0   - semi-implicit term at time t for temperature equation.
!          PGAGT9L - semi-implicit term at time t-dt for U-wind equation.
!          PGAGT9M - semi-implicit term at time t-dt for V-wind equation.
!          PTOD9   - semi-implicit term at time t-dt for temperature equation.
!          PSGRTL  - zonal component of the pressure force
!                    (grad(phi)+RT grad(p)).
!          PSGRTM  - meridian component of the pressure force.
!          PRCORI  - Coriolis parameter 2.OMEGA .
!          POMVRL  - zonal component of 2.OMEGA vectoriel R.
!          POMVRM  - meridian component of 2.OMEGA vectoriel R.
!          PCMSLP0 - Coefficient for new thermodynamic equation
!          POROG   - orography.
!          POROGL  - zonal component of the orography gradient.
!          POROGM  - meridian component of the orography gradient.
!          PTSUR   - Reference surface temperature (standard atmosphere).
!          PRD     - Dry air constant.
!          PCORDIH - Values for the new thermodynamic eq. at half levels
!          PCORDIF - Values for the new thermodynamic eq. at full levels
!          PVETAH  - Half levels eta values
!          PRATAX  - curvature term Cx = dm/dx (used when plane).
!          PRATAH  - curvature term Cy = dm/dy (used when plane).
!          PKAP    - R/CP at t.
!          PVVEL   - (OMEGA)/P at t.
!          PRDELP  - 1/PDELP0 at t.
!          PEVEL   - ETADOT dP/dETA at t.
!          PKRF    - coefficient of the Rayleigh friction.
!          PUT0    - U-component of the wind at t.
!          PVT0    - V-component of the wind at t.
!          PTT0    - temperature at t.
!          PQT0    - humidity at t.
!          PO3T0   - ozone mixing ratio at t (EC).
!          PSVT0   - passive scalars at t.
!          PUT9    - U-component of the wind at t-dt.
!          PVT9    - V-component of the wind at t-dt.
!          PTT9    - temperature at t-dt.
!          PQT9    - humidity at t-dt.
!          PO3T9   - ozone mixing ratio at t-dt (EC).
!          PSVT9   - passive scalars at t-dt.
! ---------------------- trajectory variables -------------------------
!          PGAGT5L - semi-implicit term at time t for U-wind equation.
!          PGAGT5M - semi-implicit term at time t for V-wind equation.
!          PTOD5   - semi-implicit term at time t for temperature equation.
!          PSGRT5L - zonal component of the pressure force
!          PSGRT5M - meridian component of the pressure force.
!          PKAP5   - R/CP at t.
!          PVVEL5  - (OMEGA)/P at t.
!          PRDELP5 - 1/PDELP0 at t.
!          PEVEL5  - ETADOT dP/dETA at t.
!          PUT5    - U-component of the wind at t.
!          PVT5    - V-component of the wind at t.
!          PTT5    - temperature at t.
!          PQT5    - humidity at t.
!          PO3T5   - ozone mixing ratio at t (EC).
!          PUT95   - U-component of the wind at t-dt.
!          PVT95   - V-component of the wind at t-dt.
!          PTT95   - temperature at t-dt.
!          PQT95   - humidity at t-dt.
!          PO3T95  - ozone mixing ratio at t-dt (EC).
! ---------------------------------------------------------------------

!        INPUT/OUTPUT:
!          PUNLT9  - nonlinear term in U-equn at t-dt.
!          PVNLT9  - nonlinear term in V-equn at t-dt.
!          PTNLT9  - nonlinear term in T-equn at t-dt.
!          PUL0    - semi-lagrangian quantity to be interpolated at the
!                    medium point if KWLAG=1, or second quantity to be
!                    interpolated (linearly) at the origin point if KWLAG=3,
!                    for the U-wind equation.
!          PVL0    - semi-lagrangian quantity to be interpolated at the
!                    medium point if KWLAG=1, or second quantity to be
!                    interpolated (linearly) at the origin point if KWLAG=3,
!                    for the V-wind equation.
!          PTL0    - semi-lagrangian quantity to be interpolated at the
!                    medium point if KTLAG=1, or second quantity to be
!                    interpolated (linearly) at the origin point if KTLAG=3,
!                    for the temperature equation.
!          PUL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the wind equation: U-component.
!          PVL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the wind equation: V-component.
!          PTL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the temperature equation.
!          PQL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the humidity equation.
!          PO3L9   - semi-lagrangian quantity to be interpolated at the
!                    origin point for the ozone mixing ratio (EC).
!          PSVL9   - semi-lagrangian quantity to be interpolated at the
!                    origin point for the passive scalar equations.
!          PUT1    - t+dt term and other final point terms
!                    for the U-wind equation.
!          PVT1    - t+dt term and other final point terms
!                    for the V-wind equation.
!          PTT1    - t+dt term and other final point terms
!                    for the temperature equation.
! ---------------------- trajectory variables -------------------------
!          PUNLT95 - nonlinear term in U-equn at t-dt.
!          PVNLT95 - nonlinear term in V-equn at t-dt.
!          PTNLT95 - nonlinear term in T-equn at t-dt.
!          PUL05   - semi-lagrangian quantity to be interpolated at the
!                    medium point if KWLAG=1, or second quantity to be
!                    interpolated (linearly) at the origin point if KWLAG=3,
!                    for the U-wind equation.
!          PVL05   - semi-lagrangian quantity to be interpolated at the
!                    medium point if KWLAG=1, or second quantity to be
!                    interpolated (linearly) at the origin point if KWLAG=3,
!                    for the V-wind equation.
!          PTL05   - semi-lagrangian quantity to be interpolated at the
!                    medium point if KTLAG=1, or second quantity to be
!                    interpolated (linearly) at the origin point if KTLAG=3,
!                    for the temperature equation.
!          PUL95   - semi-lagrangian quantity to be interpolated at the
!                    origin point for the wind equation: U-component.
!          PVL95   - semi-lagrangian quantity to be interpolated at the
!                    origin point for the wind equation: V-component.
!          PTL95   - semi-lagrangian quantity to be interpolated at the
!                    origin point for the temperature equation.
!          PQL95   - semi-lagrangian quantity to be interpolated at the
!                    origin point for the humidity equation.
!          PO3L95  - semi-lagrangian quantity to be interpolated at the
!                    origin point for the ozone mixing ratio (EC).
!                    origin point for the cloud ice water.
!          PUT15   - t+dt term and other final point terms
!                    for the U-wind equation.
!          PVT15   - t+dt term and other final point terms
!                    for the V-wind equation.
! ---------------------------------------------------------------------

!        OUTPUT:
!          P[X]SI  - Variables P[X]SI (where [X] is U,V,T,SPD,SVD): 
!                    Part of the t semi-implicit term evaluated at the final 
!                    point in the equation for variable [X], match with
!                    the notation [ - beta (Delta t/2) "cursive B" ] of the
!                    documentation.
!                    * PUSI for U-wind equation.
!                    * PVSI for V-wind equation.
!                    * PTSI for temperature equation.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!           none
!           Called by LACDYNTL.

!     Reference.
!     ----------
!             Arpege documentation about semi-Lagrangian scheme.

!     Author.
!     -------
!        C. Temperton (ECMWF) 

!     Modifications.
!     --------------
!        Original : 99/08/10.
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

IMPLICIT NONE


!     INPUT:
INTEGER_M,INTENT(IN) ::  KPROMA
INTEGER_M,INTENT(IN) ::  KSTART
INTEGER_M,INTENT(IN) ::  KPROF
INTEGER_M,INTENT(IN) ::  KFPASS
INTEGER_M,INTENT(IN) ::  KFLEV
INTEGER_M,INTENT(IN) ::  KFLSA
INTEGER_M,INTENT(IN) ::  KFLEN
INTEGER_M,INTENT(IN) ::  KWLAG
INTEGER_M,INTENT(IN) ::  KTLAG
LOGICAL,INTENT(IN) ::  LDADVO3
LOGICAL,INTENT(IN) ::  LDCORAN
REAL_B,INTENT(IN) ::  PDTS2
REAL_B,INTENT(IN) ::  PBT
REAL_B,INTENT(IN) ::  PBDT(KPROMA)
REAL_B,INTENT(IN) ::  PXI
INTEGER_M,INTENT(IN) ::  KSTEP
INTEGER_M,INTENT(IN) ::  KTRSLTYPE
LOGICAL,INTENT(IN) ::  LDTWOTL
LOGICAL,INTENT(IN) ::  LDSETTLS
LOGICAL,INTENT(IN) ::  LDADVF
LOGICAL,INTENT(IN) ::  LD2TLFF
LOGICAL,INTENT(IN) ::  LDRFRIC
REAL_B,INTENT(IN) ::  PESGP
REAL_B,INTENT(IN) ::  PESGM
REAL_B,INTENT(IN) ::  PGAGT0L(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PGAGT0M(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PTOD0  (KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PGAGT9L(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PGAGT9M(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PTOD9  (KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSGRTL (KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSGRTM (KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PRCORI(KPROMA)
REAL_B,INTENT(IN) ::  POMVRL(KPROMA)
REAL_B,INTENT(IN) ::  POMVRM(KPROMA)
REAL_B,INTENT(IN) ::  PCMSLP0
REAL_B,INTENT(IN) ::  POROG(KPROMA)
REAL_B,INTENT(IN) ::  POROGL(KPROMA),POROGM(KPROMA)
REAL_B,INTENT(IN) ::  PTSUR
REAL_B,INTENT(IN) ::  PRD
REAL_B,INTENT(IN) ::  PCORDIH(0:KFLEV),PCORDIF(KFLEV)
REAL_B,INTENT(IN) ::  PVETAH(0:KFLEV)
REAL_B,INTENT(IN) ::  PRATAX(KPROMA)
REAL_B,INTENT(IN) ::  PRATAH(KPROMA)
REAL_B,INTENT(IN) ::  PKAP(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PVVEL(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PRDELP(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PEVEL(KPROMA,0:KFLEV)
REAL_B,INTENT(IN) ::  PKRF(KFLEV)
REAL_B,INTENT(IN) ::  PUT0(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PVT0(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PTT0(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PQT0(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PO3T0(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSVT0(KPROMA,KFLEV,KFPASS)
REAL_B,INTENT(IN) ::  PUT9(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PVT9(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PTT9(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PQT9(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PO3T9(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSVT9(KPROMA,KFLEV,KFPASS)
REAL_B,INTENT(IN) ::  PGAGT5L(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PGAGT5M(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PTOD5  (KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSGRT5L(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSGRT5M(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PKAP5(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PVVEL5(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PRDELP5(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PEVEL5(KPROMA,0:KFLEV)
REAL_B,INTENT(IN) ::  PUT5(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PVT5(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PTT5(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PQT5(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PO3T5(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PUT95(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PVT95(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PTT95(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PQT95(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PO3T95(KPROMA,KFLEV)
!     INPUT/OUTPUT:
REAL_B,INTENT(INOUT) ::  PUNLT9(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PVNLT9(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PTNLT9(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PUL0(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PVL0(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PTL0(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PUL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PVL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PTL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PQL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PO3L9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PSVL9(KPROMA,KFLSA:KFLEN,KFPASS)
REAL_B,INTENT(INOUT) ::  PUT1(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PVT1(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PTT1(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PUNLT95(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PVNLT95(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PTNLT95(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PUL05(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PVL05(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PTL05(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PUL95(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PVL95(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PTL95(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PQL95(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PO3L95(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PUT15(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PVT15(KPROMA,KFLEV)
!     OUTPUT:
REAL_B,INTENT(OUT) ::  PUSI(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PVSI(KPROMA,KFLEV)
REAL_B,INTENT(OUT) ::  PTSI(KPROMA,KFLEV)

!     LOCAL:
!     Variables depending on second-order uncentering "xidt":
!       - first timestep: ZXIGM=1-xidt; ZXIGP=1+xidt
!       - other timesteps: ZXIGM=ZXIGP=1+xidt
!     For a variable X:
!     * ZMOY1[X] is the total RHS term at time t, match with the notation
!       [ (Delta t/2) "cursive" A ] of the documentation.
!     * ZMOY[X]NL (used only for 2TL SL scheme) is the non linear term
!       - extrapolated at t+dt/2 if lsettls=false
!       - a combination of the t and t-dt contributions for interpolation
!         at the origin point if lsettls=true
!     * Z[X]NLT0 (used only for 2TL SL scheme with lsettls=true) is the non
!       linear term at t.
REAL_B :: ZMOY1U(KPROMA)
REAL_B :: ZMOYUNL(KPROMA)
REAL_B :: ZUNLT0(KPROMA)
REAL_B :: ZMOY1V(KPROMA)
REAL_B :: ZMOYVNL(KPROMA)
REAL_B :: ZVNLT0(KPROMA)
REAL_B :: ZMOY1T(KPROMA)
REAL_B :: ZMOYTNL(KPROMA)
REAL_B :: ZTNLT0(KPROMA)
REAL_B :: ZMOY1U5(KPROMA)
REAL_B :: ZMOYUNL5(KPROMA)
REAL_B :: ZUNLT5(KPROMA)
REAL_B :: ZMOY1V5(KPROMA)
REAL_B :: ZMOYVNL5(KPROMA)
REAL_B :: ZVNLT5(KPROMA)
REAL_B :: ZMOY1T5(KPROMA)
REAL_B :: ZMOYTNL5(KPROMA)
REAL_B :: ZTNLT5(KPROMA)
REAL_B :: ZUSI5(KPROMA)
REAL_B :: ZVSI5(KPROMA)
REAL_B :: ZTSI5(KPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF, JVAR

!     LOCAL REAL SCALARS
REAL_B :: ZCMSLP, ZXIGM, ZXIGP


!     ------------------------------------------------------------------

ZCMSLP=PCMSLP0/(PRD*PTSUR)
IF (KSTEP <= 0) THEN
  ZXIGM=(_ONE_-PXI)
  ZXIGP=(_ONE_+PXI)
ELSE
  ZXIGM=(_ONE_+PXI)
  ZXIGP=(_ONE_+PXI)
ENDIF

!*       1.   Momentum equation. 

IF (LDTWOTL) THEN

  DO JLEV=1,KFLEV

    IF (KTRSLTYPE == 1) THEN    ! recompute trajectory 
      ZUSI5(KSTART:KPROF)=PBT*PGAGT5L(KSTART:KPROF,JLEV)
      IF (LDADVF) THEN
        IF(LDRFRIC) THEN
          ZMOY1U5(KSTART:KPROF) = -PDTS2*(PSGRT5L(KSTART:KPROF,JLEV)&
           &+ PKRF(JLEV)*PUT5(KSTART:KPROF,JLEV))
        ELSE
          ZMOY1U5(KSTART:KPROF) = -PDTS2*PSGRT5L(KSTART:KPROF,JLEV)
        ENDIF
      ELSE
        IF(LDRFRIC) THEN
          ZMOY1U5(KSTART:KPROF)=PDTS2*&
           &(PRCORI(KSTART:KPROF)*PVT5(KSTART:KPROF,JLEV)&
           &-PSGRT5L(KSTART:KPROF,JLEV)&
           &-PKRF(JLEV)*PUT5(KSTART:KPROF,JLEV) )
        ELSE
          ZMOY1U5(KSTART:KPROF)=PDTS2*&
           &(PRCORI(KSTART:KPROF)*PVT5(KSTART:KPROF,JLEV)&
           &-PSGRT5L(KSTART:KPROF,JLEV))
        ENDIF
      ENDIF
      IF (KSTEP <= 0) THEN
        ZMOYUNL5(KSTART:KPROF)=ZMOY1U5(KSTART:KPROF)+ZUSI5(KSTART:KPROF)
        ZUNLT5(KSTART:KPROF)=ZMOY1U5(KSTART:KPROF)+ZUSI5(KSTART:KPROF)
      ELSE
        IF (PXI > _ZERO_) THEN
          IF (LDSETTLS) THEN
            ZMOYUNL5(KSTART:KPROF)=_TWO_*(ZMOY1U5(KSTART:KPROF)&
             &+(_ONE_+PXI)*ZUSI5(KSTART:KPROF))&
             &-PUNLT95(KSTART:KPROF,JLEV)
            ZUNLT5(KSTART:KPROF)=ZMOY1U5(KSTART:KPROF)&
             &+(_ONE_+PXI)*ZUSI5(KSTART:KPROF)
          ELSE
            ZMOYUNL5(KSTART:KPROF)=1.5_JPRB*(ZMOY1U5(KSTART:KPROF)&
             &+(_ONE_+PXI)*ZUSI5(KSTART:KPROF))&
             &-_HALF_*PUNLT95(KSTART:KPROF,JLEV)
          ENDIF
        ELSE
          IF (LDSETTLS) THEN
            ZMOYUNL5(KSTART:KPROF)=(_ONE_+PESGM)&
             &*(ZMOY1U5(KSTART:KPROF)+ZUSI5(KSTART:KPROF))&
             &-PUNLT95(KSTART:KPROF,JLEV)
            ZUNLT5(KSTART:KPROF)=ZMOY1U5(KSTART:KPROF)+ZUSI5(KSTART:KPROF)
          ELSE
            ZMOYUNL5(KSTART:KPROF)=&
             &1.5_JPRB*(ZMOY1U5(KSTART:KPROF)+ZUSI5(KSTART:KPROF))&
             &-_HALF_*PUNLT95(KSTART:KPROF,JLEV)
          ENDIF
        ENDIF
      ENDIF
      IF (PXI > _ZERO_) THEN
        PUNLT95(KSTART:KPROF,JLEV)=ZMOY1U5(KSTART:KPROF)&
         &+(_ONE_+PXI)*ZUSI5(KSTART:KPROF)
      ELSE
        PUNLT95(KSTART:KPROF,JLEV)=&
         &ZMOY1U5(KSTART:KPROF)+ZUSI5(KSTART:KPROF)
      ENDIF
    ENDIF

    PUSI(KSTART:KPROF,JLEV)=PBT*PGAGT0L(KSTART:KPROF,JLEV)
    IF (LDADVF) THEN
      IF(LDRFRIC) THEN
        ZMOY1U(KSTART:KPROF) = -PDTS2*(PSGRTL(KSTART:KPROF,JLEV)&
         &+ PKRF(JLEV)*PUT0(KSTART:KPROF,JLEV))
      ELSE
        ZMOY1U(KSTART:KPROF) = -PDTS2*PSGRTL(KSTART:KPROF,JLEV)
      ENDIF
    ELSE
      IF(LDRFRIC) THEN
        ZMOY1U(KSTART:KPROF)=PDTS2*&
         &(PRCORI(KSTART:KPROF)*PVT0(KSTART:KPROF,JLEV)&
         &-PSGRTL(KSTART:KPROF,JLEV)&
         &-PKRF(JLEV)*PUT0(KSTART:KPROF,JLEV) )
      ELSE
        ZMOY1U(KSTART:KPROF)=PDTS2*&
         &(PRCORI(KSTART:KPROF)*PVT0(KSTART:KPROF,JLEV)&
         &-PSGRTL(KSTART:KPROF,JLEV))
      ENDIF
    ENDIF
    IF (KSTEP <= 0) THEN
      ZMOYUNL(KSTART:KPROF)=ZMOY1U(KSTART:KPROF)+PUSI(KSTART:KPROF,JLEV)
      ZUNLT0(KSTART:KPROF)=ZMOY1U(KSTART:KPROF)+PUSI(KSTART:KPROF,JLEV)
    ELSE
      IF (PXI > _ZERO_) THEN
        IF (LDSETTLS) THEN
          ZMOYUNL(KSTART:KPROF)=_TWO_*(ZMOY1U(KSTART:KPROF)&
           &+(_ONE_+PXI)*PUSI(KSTART:KPROF,JLEV))&
           &-PUNLT9(KSTART:KPROF,JLEV)
          ZUNLT0(KSTART:KPROF)=ZMOY1U(KSTART:KPROF)&
           &+(_ONE_+PXI)*PUSI(KSTART:KPROF,JLEV)
        ELSE
          ZMOYUNL(KSTART:KPROF)=1.5_JPRB*(ZMOY1U(KSTART:KPROF)&
           &+(_ONE_+PXI)*PUSI(KSTART:KPROF,JLEV))&
           &-_HALF_*PUNLT9(KSTART:KPROF,JLEV)
        ENDIF
      ELSE
        IF (LDSETTLS) THEN
          ZMOYUNL(KSTART:KPROF)=(_ONE_+PESGM)&
           &*(ZMOY1U(KSTART:KPROF)+PUSI(KSTART:KPROF,JLEV))&
           &-PUNLT9(KSTART:KPROF,JLEV)
          ZUNLT0(KSTART:KPROF)=ZMOY1U(KSTART:KPROF)+PUSI(KSTART:KPROF,JLEV)
        ELSE
          ZMOYUNL(KSTART:KPROF)=&
           &1.5_JPRB*(ZMOY1U(KSTART:KPROF)+PUSI(KSTART:KPROF,JLEV))&
           &-_HALF_*PUNLT9(KSTART:KPROF,JLEV)
        ENDIF
      ENDIF
    ENDIF
    IF (PXI > _ZERO_) THEN
      PUNLT9(KSTART:KPROF,JLEV)=ZMOY1U(KSTART:KPROF)&
       &+(_ONE_+PXI)*PUSI(KSTART:KPROF,JLEV)
    ELSE
      PUNLT9(KSTART:KPROF,JLEV)=ZMOY1U(KSTART:KPROF)+PUSI(KSTART:KPROF,JLEV)
    ENDIF

    IF (KWLAG == 1) THEN     !! T/L NOT DONE !!
      IF (PXI > _ZERO_) THEN
        PUL0(KSTART:KPROF,JLEV)=PUL0(KSTART:KPROF,JLEV)&
         &+_TWO_*ZMOYUNL(KSTART:KPROF)
        PUT1(KSTART:KPROF,JLEV)=PUT1(KSTART:KPROF,JLEV)&
         &-ZXIGP*PUSI(KSTART:KPROF,JLEV)
        PUL9(KSTART:KPROF,JLEV)=PUL9(KSTART:KPROF,JLEV)&
         &+PUT0(KSTART:KPROF,JLEV)&
         &-ZXIGM*PUSI(KSTART:KPROF,JLEV)
        PUSI(KSTART:KPROF,JLEV)=ZXIGP*PUSI(KSTART:KPROF,JLEV)
      ELSE
        PUL0(KSTART:KPROF,JLEV)=PUL0(KSTART:KPROF,JLEV)&
         &+_TWO_*ZMOYUNL(KSTART:KPROF)
        PUT1(KSTART:KPROF,JLEV)=PUT1(KSTART:KPROF,JLEV)&
         &-PESGP*PUSI(KSTART:KPROF,JLEV)
        PUL9(KSTART:KPROF,JLEV)=PUL9(KSTART:KPROF,JLEV)&
         &+PUT0(KSTART:KPROF,JLEV)&
         &-PESGM*PUSI(KSTART:KPROF,JLEV)
        PUSI(KSTART:KPROF,JLEV)=PESGP*PUSI(KSTART:KPROF,JLEV)
      ENDIF
    ELSEIF (KWLAG == 2) THEN     !! T/L NOT DONE !!
      IF (PXI > _ZERO_) THEN
        PUT1(KSTART:KPROF,JLEV)=PUT1(KSTART:KPROF,JLEV)&
         &+ZMOYUNL(KSTART:KPROF)-ZXIGP*PUSI(KSTART:KPROF,JLEV)
        PUL9(KSTART:KPROF,JLEV)=PUL9(KSTART:KPROF,JLEV)&
         &+PUT0(KSTART:KPROF,JLEV)&
         &+ZMOYUNL(KSTART:KPROF)-ZXIGM*PUSI(KSTART:KPROF,JLEV)
        PUSI(KSTART:KPROF,JLEV)=ZXIGP*PUSI(KSTART:KPROF,JLEV)
      ELSE
        PUT1(KSTART:KPROF,JLEV)=PUT1(KSTART:KPROF,JLEV)&
         &+PESGP*ZMOYUNL(KSTART:KPROF)&
         &-PESGP*PUSI(KSTART:KPROF,JLEV)
        PUL9(KSTART:KPROF,JLEV)=PUL9(KSTART:KPROF,JLEV)&
         &+PUT0(KSTART:KPROF,JLEV)&
         &+PESGM*ZMOYUNL(KSTART:KPROF)&
         &-PESGM*PUSI(KSTART:KPROF,JLEV)
        PUSI(KSTART:KPROF,JLEV)=PESGP*PUSI(KSTART:KPROF,JLEV)
      ENDIF
    ELSEIF (KWLAG == 3) THEN
      IF (KTRSLTYPE == 1) THEN   ! recompute trajectory
        IF (PXI > _ZERO_) THEN
          IF (LDSETTLS) THEN
            PUL05(KSTART:KPROF,JLEV)=PUL05(KSTART:KPROF,JLEV)&
             &+ZMOYUNL5(KSTART:KPROF)-ZXIGM*ZUSI5(KSTART:KPROF)
            IF (LD2TLFF) THEN
              PUT15(KSTART:KPROF,JLEV)=PUT15(KSTART:KPROF,JLEV)&
               &+ZUNLT5(KSTART:KPROF)-ZXIGP*ZUSI5(KSTART:KPROF)
            ENDIF
          ELSE
            PUL05(KSTART:KPROF,JLEV)=PUL05(KSTART:KPROF,JLEV)&
             &+ZMOYUNL5(KSTART:KPROF)-ZXIGM*ZUSI5(KSTART:KPROF)
            IF (LD2TLFF) THEN
              PUT15(KSTART:KPROF,JLEV)=PUT15(KSTART:KPROF,JLEV)&
               &+ZMOYUNL5(KSTART:KPROF)-ZXIGP*ZUSI5(KSTART:KPROF)
            ENDIF
          ENDIF
        ELSE
          IF (LDSETTLS) THEN
            PUL05(KSTART:KPROF,JLEV)=PUL05(KSTART:KPROF,JLEV)&
             &+ZMOYUNL5(KSTART:KPROF)-PESGM*ZUSI5(KSTART:KPROF)
            IF (LD2TLFF) THEN
              PUT15(KSTART:KPROF,JLEV)=PUT15(KSTART:KPROF,JLEV)&
               &+PESGP*ZUNLT5(KSTART:KPROF)&
               &-PESGP*ZUSI5(KSTART:KPROF)
            ENDIF
          ELSE
            PUL05(KSTART:KPROF,JLEV)=PUL05(KSTART:KPROF,JLEV)&
             &+PESGM*ZMOYUNL5(KSTART:KPROF)&
             &-PESGM*ZUSI5(KSTART:KPROF)
            IF (LD2TLFF) THEN
              PUT15(KSTART:KPROF,JLEV)=PUT15(KSTART:KPROF,JLEV)&
               &+PESGP*ZMOYUNL5(KSTART:KPROF)&
               &-PESGP*ZUSI5(KSTART:KPROF)
            ENDIF
          ENDIF
        ENDIF
        PUL95(KSTART:KPROF,JLEV)=&
         &PUL95(KSTART:KPROF,JLEV)+PUT5(KSTART:KPROF,JLEV)
      ENDIF
      IF (PXI > _ZERO_) THEN
        IF (LDSETTLS) THEN
          PUL0(KSTART:KPROF,JLEV)=PUL0(KSTART:KPROF,JLEV)&
           &+ZMOYUNL(KSTART:KPROF)-ZXIGM*PUSI(KSTART:KPROF,JLEV)
          PUT1(KSTART:KPROF,JLEV)=PUT1(KSTART:KPROF,JLEV)&
           &+ZUNLT0(KSTART:KPROF)-ZXIGP*PUSI(KSTART:KPROF,JLEV)
        ELSE
          PUL0(KSTART:KPROF,JLEV)=PUL0(KSTART:KPROF,JLEV)&
           &+ZMOYUNL(KSTART:KPROF)-ZXIGM*PUSI(KSTART:KPROF,JLEV)
          PUT1(KSTART:KPROF,JLEV)=PUT1(KSTART:KPROF,JLEV)&
           &+ZMOYUNL(KSTART:KPROF)-ZXIGP*PUSI(KSTART:KPROF,JLEV)
        ENDIF
        PUSI(KSTART:KPROF,JLEV)=ZXIGP*PUSI(KSTART:KPROF,JLEV)
      ELSE
        IF (LDSETTLS) THEN
          PUL0(KSTART:KPROF,JLEV)=PUL0(KSTART:KPROF,JLEV)&
           &+ZMOYUNL(KSTART:KPROF)-PESGM*PUSI(KSTART:KPROF,JLEV)
          PUT1(KSTART:KPROF,JLEV)=PUT1(KSTART:KPROF,JLEV)&
           &+PESGP*ZUNLT0(KSTART:KPROF)&
           &-PESGP*PUSI(KSTART:KPROF,JLEV)
        ELSE
          PUL0(KSTART:KPROF,JLEV)=PUL0(KSTART:KPROF,JLEV)&
           &+PESGM*ZMOYUNL(KSTART:KPROF)&
           &-PESGM*PUSI(KSTART:KPROF,JLEV)
          PUT1(KSTART:KPROF,JLEV)=PUT1(KSTART:KPROF,JLEV)&
           &+PESGP*ZMOYUNL(KSTART:KPROF)&
           &-PESGP*PUSI(KSTART:KPROF,JLEV)
        ENDIF
        PUSI(KSTART:KPROF,JLEV)=PESGP*PUSI(KSTART:KPROF,JLEV)
      ENDIF
      PUL9(KSTART:KPROF,JLEV)=PUL9(KSTART:KPROF,JLEV)+PUT0(KSTART:KPROF,JLEV)
    ENDIF

    IF (KTRSLTYPE == 1) THEN    ! recompute trajectory
      ZVSI5(KSTART:KPROF)=PBT*PGAGT5M(KSTART:KPROF,JLEV)
      IF (LDADVF) THEN
        ZMOY1V5(KSTART:KPROF) = -PDTS2*PSGRT5M(KSTART:KPROF,JLEV)
      ELSE
        ZMOY1V5(KSTART:KPROF)=-PDTS2*&
         &(PRCORI(KSTART:KPROF)*PUT5(KSTART:KPROF,JLEV)&
         &+PSGRT5M(KSTART:KPROF,JLEV))
      ENDIF
      IF (KSTEP <= 0) THEN
        ZMOYVNL5(KSTART:KPROF)=ZMOY1V5(KSTART:KPROF)+ZVSI5(KSTART:KPROF)
        ZVNLT5(KSTART:KPROF)=ZMOY1V5(KSTART:KPROF)+ZVSI5(KSTART:KPROF)
      ELSE
        IF (PXI > _ZERO_) THEN
          IF (LDSETTLS) THEN
            ZMOYVNL5(KSTART:KPROF)=_TWO_*(ZMOY1V5(KSTART:KPROF)&
             &+(_ONE_+PXI)*ZVSI5(KSTART:KPROF))&
             &-PVNLT95(KSTART:KPROF,JLEV)
            ZVNLT5(KSTART:KPROF)=ZMOY1V5(KSTART:KPROF)&
             &+(_ONE_+PXI)*ZVSI5(KSTART:KPROF)
          ELSE
            ZMOYVNL5(KSTART:KPROF)=1.5_JPRB*(ZMOY1V5(KSTART:KPROF)&
             &+(_ONE_+PXI)*ZVSI5(KSTART:KPROF))&
             &-_HALF_*PVNLT95(KSTART:KPROF,JLEV)
          ENDIF
        ELSE
          IF (LDSETTLS) THEN
            ZMOYVNL5(KSTART:KPROF)=(_ONE_+PESGM)&
             &*(ZMOY1V5(KSTART:KPROF)+ZVSI5(KSTART:KPROF))&
             &-PVNLT95(KSTART:KPROF,JLEV)
            ZVNLT5(KSTART:KPROF)=ZMOY1V5(KSTART:KPROF)+ZVSI5(KSTART:KPROF)
          ELSE
            ZMOYVNL5(KSTART:KPROF)=1.5_JPRB &
             &*(ZMOY1V5(KSTART:KPROF)+ZVSI5(KSTART:KPROF))&
             &-_HALF_*PVNLT95(KSTART:KPROF,JLEV)
          ENDIF
        ENDIF
      ENDIF
      IF (PXI > _ZERO_) THEN
        PVNLT95(KSTART:KPROF,JLEV)=ZMOY1V5(KSTART:KPROF)&
         &+(_ONE_+PXI)*ZVSI5(KSTART:KPROF)
      ELSE
        PVNLT95(KSTART:KPROF,JLEV)=&
         &ZMOY1V5(KSTART:KPROF)+ZVSI5(KSTART:KPROF)
      ENDIF
    ENDIF

    PVSI(KSTART:KPROF,JLEV)=PBT*PGAGT0M(KSTART:KPROF,JLEV)
    IF (LDADVF) THEN
      ZMOY1V(KSTART:KPROF) = -PDTS2*PSGRTM(KSTART:KPROF,JLEV)
    ELSE
      ZMOY1V(KSTART:KPROF)=-PDTS2*&
       &(PRCORI(KSTART:KPROF)*PUT0(KSTART:KPROF,JLEV)&
       &+PSGRTM(KSTART:KPROF,JLEV))
    ENDIF
    IF (KSTEP <= 0) THEN
      ZMOYVNL(KSTART:KPROF)=ZMOY1V(KSTART:KPROF)+PVSI(KSTART:KPROF,JLEV)
      ZVNLT0(KSTART:KPROF)=ZMOY1V(KSTART:KPROF)+PVSI(KSTART:KPROF,JLEV)
    ELSE
      IF (PXI > _ZERO_) THEN
        IF (LDSETTLS) THEN
          ZMOYVNL(KSTART:KPROF)=_TWO_*(ZMOY1V(KSTART:KPROF)&
           &+(_ONE_+PXI)*PVSI(KSTART:KPROF,JLEV))&
           &-PVNLT9(KSTART:KPROF,JLEV)
          ZVNLT0(KSTART:KPROF)=ZMOY1V(KSTART:KPROF)&
           &+(_ONE_+PXI)*PVSI(KSTART:KPROF,JLEV)
        ELSE
          ZMOYVNL(KSTART:KPROF)=1.5_JPRB*(ZMOY1V(KSTART:KPROF)&
           &+(_ONE_+PXI)*PVSI(KSTART:KPROF,JLEV))&
           &-_HALF_*PVNLT9(KSTART:KPROF,JLEV)
        ENDIF
      ELSE
        IF (LDSETTLS) THEN
          ZMOYVNL(KSTART:KPROF)=(_ONE_+PESGM)&
           &*(ZMOY1V(KSTART:KPROF)+PVSI(KSTART:KPROF,JLEV))&
           &-PVNLT9(KSTART:KPROF,JLEV)
          ZVNLT0(KSTART:KPROF)=ZMOY1V(KSTART:KPROF)+PVSI(KSTART:KPROF,JLEV)
        ELSE
          ZMOYVNL(KSTART:KPROF)=1.5_JPRB &
           &*(ZMOY1V(KSTART:KPROF)+PVSI(KSTART:KPROF,JLEV))&
           &-_HALF_*PVNLT9(KSTART:KPROF,JLEV)
        ENDIF
      ENDIF
    ENDIF
    IF (PXI > _ZERO_) THEN
      PVNLT9(KSTART:KPROF,JLEV)=ZMOY1V(KSTART:KPROF)&
       &+(_ONE_+PXI)*PVSI(KSTART:KPROF,JLEV)
    ELSE
      PVNLT9(KSTART:KPROF,JLEV)=ZMOY1V(KSTART:KPROF)+PVSI(KSTART:KPROF,JLEV)
    ENDIF

    IF (KWLAG == 1) THEN      !! T/L NOT DONE !!
      IF (PXI > _ZERO_) THEN
        PVL0(KSTART:KPROF,JLEV)=PVL0(KSTART:KPROF,JLEV)&
         &+_TWO_*ZMOYVNL(KSTART:KPROF)
        PVT1(KSTART:KPROF,JLEV)=PVT1(KSTART:KPROF,JLEV)&
         &-ZXIGP*PVSI(KSTART:KPROF,JLEV)
        PVL9(KSTART:KPROF,JLEV)=PVL9(KSTART:KPROF,JLEV)&
         &+PVT0(KSTART:KPROF,JLEV)&
         &-ZXIGM*PVSI(KSTART:KPROF,JLEV)
        PVSI(KSTART:KPROF,JLEV)=ZXIGP*PVSI(KSTART:KPROF,JLEV)
      ELSE
        PVL0(KSTART:KPROF,JLEV)=PVL0(KSTART:KPROF,JLEV)&
         &+_TWO_*ZMOYVNL(KSTART:KPROF)
        PVT1(KSTART:KPROF,JLEV)=PVT1(KSTART:KPROF,JLEV)&
         &-PESGP*PVSI(KSTART:KPROF,JLEV)
        PVL9(KSTART:KPROF,JLEV)=PVL9(KSTART:KPROF,JLEV)&
         &+PVT0(KSTART:KPROF,JLEV)&
         &-PESGM*PVSI(KSTART:KPROF,JLEV)
        PVSI(KSTART:KPROF,JLEV)=PESGP*PVSI(KSTART:KPROF,JLEV)
      ENDIF
    ELSEIF (KWLAG == 2) THEN      !! T/L NOT DONE !!
      IF (PXI > _ZERO_) THEN
        PVT1(KSTART:KPROF,JLEV)=PVT1(KSTART:KPROF,JLEV)&
         &+ZMOYVNL(KSTART:KPROF)-ZXIGP*PVSI(KSTART:KPROF,JLEV)
        PVL9(KSTART:KPROF,JLEV)=PVL9(KSTART:KPROF,JLEV)&
         &+PVT0(KSTART:KPROF,JLEV)&
         &+ZMOYVNL(KSTART:KPROF)-ZXIGM*PVSI(KSTART:KPROF,JLEV)
        PVSI(KSTART:KPROF,JLEV)=ZXIGP*PVSI(KSTART:KPROF,JLEV)
      ELSE
        PVT1(KSTART:KPROF,JLEV)=PVT1(KSTART:KPROF,JLEV)&
         &+PESGP*ZMOYVNL(KSTART:KPROF)&
         &-PESGP*PVSI(KSTART:KPROF,JLEV)
        PVL9(KSTART:KPROF,JLEV)=PVL9(KSTART:KPROF,JLEV)&
         &+PVT0(KSTART:KPROF,JLEV)&
         &+PESGM*ZMOYVNL(KSTART:KPROF)&
         &-PESGM*PVSI(KSTART:KPROF,JLEV)
        PVSI(KSTART:KPROF,JLEV)=PESGP*PVSI(KSTART:KPROF,JLEV)
      ENDIF
    ELSEIF (KWLAG == 3) THEN
      IF (KTRSLTYPE == 1) THEN   ! recompute trajectory
        IF (PXI > _ZERO_) THEN
          IF (LDSETTLS) THEN
            PVL05(KSTART:KPROF,JLEV)=PVL05(KSTART:KPROF,JLEV)&
             &+ZMOYVNL5(KSTART:KPROF)-ZXIGM*ZVSI5(KSTART:KPROF)
            IF (LD2TLFF) THEN
              PVT15(KSTART:KPROF,JLEV)=PVT15(KSTART:KPROF,JLEV)&
               &+ZVNLT5(KSTART:KPROF)-ZXIGP*ZVSI5(KSTART:KPROF)
            ENDIF
          ELSE
            PVL05(KSTART:KPROF,JLEV)=PVL05(KSTART:KPROF,JLEV)&
             &+ZMOYVNL5(KSTART:KPROF)-ZXIGM*ZVSI5(KSTART:KPROF)
            IF (LD2TLFF) THEN
              PVT15(KSTART:KPROF,JLEV)=PVT15(KSTART:KPROF,JLEV)&
               &+ZMOYVNL5(KSTART:KPROF)-ZXIGP*ZVSI5(KSTART:KPROF)
            ENDIF
          ENDIF
        ELSE
          IF (LDSETTLS) THEN
            PVL05(KSTART:KPROF,JLEV)=PVL05(KSTART:KPROF,JLEV)&
             &+ZMOYVNL5(KSTART:KPROF)-PESGM*ZVSI5(KSTART:KPROF)
            IF (LD2TLFF) THEN
              PVT15(KSTART:KPROF,JLEV)=PVT15(KSTART:KPROF,JLEV)&
               &+PESGP*ZVNLT5(KSTART:KPROF)&
               &-PESGP*ZVSI5(KSTART:KPROF)
            ENDIF
          ELSE
            PVL05(KSTART:KPROF,JLEV)=PVL05(KSTART:KPROF,JLEV)&
             &+PESGM*ZMOYVNL5(KSTART:KPROF)&
             &-PESGM*ZVSI5(KSTART:KPROF)
            IF (LD2TLFF) THEN
              PVT15(KSTART:KPROF,JLEV)=PVT15(KSTART:KPROF,JLEV)&
               &+PESGP*ZMOYVNL5(KSTART:KPROF)&
               &-PESGP*ZVSI5(KSTART:KPROF)
            ENDIF
          ENDIF
        ENDIF
        PVL95(KSTART:KPROF,JLEV)=&
         &PVL95(KSTART:KPROF,JLEV)+PVT5(KSTART:KPROF,JLEV)
      ENDIF
      IF (PXI > _ZERO_) THEN
        IF (LDSETTLS) THEN
          PVL0(KSTART:KPROF,JLEV)=PVL0(KSTART:KPROF,JLEV)&
           &+ZMOYVNL(KSTART:KPROF)-ZXIGM*PVSI(KSTART:KPROF,JLEV)
          PVT1(KSTART:KPROF,JLEV)=PVT1(KSTART:KPROF,JLEV)&
           &+ZVNLT0(KSTART:KPROF)-ZXIGP*PVSI(KSTART:KPROF,JLEV)
        ELSE
          PVL0(KSTART:KPROF,JLEV)=PVL0(KSTART:KPROF,JLEV)&
           &+ZMOYVNL(KSTART:KPROF)-ZXIGM*PVSI(KSTART:KPROF,JLEV)
          PVT1(KSTART:KPROF,JLEV)=PVT1(KSTART:KPROF,JLEV)&
           &+ZMOYVNL(KSTART:KPROF)-ZXIGP*PVSI(KSTART:KPROF,JLEV)
        ENDIF
        PVSI(KSTART:KPROF,JLEV)=ZXIGP*PVSI(KSTART:KPROF,JLEV)
      ELSE
        IF (LDSETTLS) THEN
          PVL0(KSTART:KPROF,JLEV)=PVL0(KSTART:KPROF,JLEV)&
           &+ZMOYVNL(KSTART:KPROF)-PESGM*PVSI(KSTART:KPROF,JLEV)
          PVT1(KSTART:KPROF,JLEV)=PVT1(KSTART:KPROF,JLEV)&
           &+PESGP*ZVNLT0(KSTART:KPROF)&
           &-PESGP*PVSI(KSTART:KPROF,JLEV)
        ELSE
          PVL0(KSTART:KPROF,JLEV)=PVL0(KSTART:KPROF,JLEV)&
           &+PESGM*ZMOYVNL(KSTART:KPROF)&
           &-PESGM*PVSI(KSTART:KPROF,JLEV)
          PVT1(KSTART:KPROF,JLEV)=PVT1(KSTART:KPROF,JLEV)&
           &+PESGP*ZMOYVNL(KSTART:KPROF)&
           &-PESGP*PVSI(KSTART:KPROF,JLEV)
        ENDIF
        PVSI(KSTART:KPROF,JLEV)=PESGP*PVSI(KSTART:KPROF,JLEV)
      ENDIF
      PVL9(KSTART:KPROF,JLEV)=PVL9(KSTART:KPROF,JLEV)+PVT0(KSTART:KPROF,JLEV)
    ENDIF

  ENDDO

ELSE         !!! T/L OF THREE-TIME-LEVEL SCHEME NOT DONE !!!

  DO JLEV=1,KFLEV

    IF (LDADVF) THEN
      IF(LDRFRIC) THEN
        ZMOY1U(KSTART:KPROF) = -PDTS2*(PSGRTL(KSTART:KPROF,JLEV)&
         &+PKRF(JLEV)*PUT0(KSTART:KPROF,JLEV))
      ELSE
        ZMOY1U(KSTART:KPROF) = -PDTS2*PSGRTL(KSTART:KPROF,JLEV)
      ENDIF
    ELSE
      IF(LDRFRIC) THEN
        ZMOY1U(KSTART:KPROF)=PDTS2*&
         &(PRCORI(KSTART:KPROF)*PVT0(KSTART:KPROF,JLEV)&
         &-PSGRTL(KSTART:KPROF,JLEV)&
         &-PKRF(JLEV)*PUT0(KSTART:KPROF,JLEV) )
      ELSE
        ZMOY1U(KSTART:KPROF)=PDTS2*&
         &(PRCORI(KSTART:KPROF)*PVT0(KSTART:KPROF,JLEV)&
         &-PSGRTL(KSTART:KPROF,JLEV))
      ENDIF
    ENDIF
    PUSI(KSTART:KPROF,JLEV)=PBT*PGAGT0L(KSTART:KPROF,JLEV)
    IF (KWLAG == 1) THEN
      PUL0(KSTART:KPROF,JLEV)=PUL0(KSTART:KPROF,JLEV)&
       &+_TWO_*ZMOY1U(KSTART:KPROF)
      PUL9(KSTART:KPROF,JLEV)=PUL9(KSTART:KPROF,JLEV)&
       &+PUT9(KSTART:KPROF,JLEV)&
       &+PESGM*PUSI(KSTART:KPROF,JLEV)&
       &+PESGM*(-PBT*PGAGT9L(KSTART:KPROF,JLEV))
    ELSEIF(KWLAG == 2) THEN
      PUT1(KSTART:KPROF,JLEV)=PUT1(KSTART:KPROF,JLEV)&
       &+PESGP*ZMOY1U(KSTART:KPROF)
      PUL9(KSTART:KPROF,JLEV)=PUL9(KSTART:KPROF,JLEV)&
       &+PUT9(KSTART:KPROF,JLEV)&
       &+PESGM*ZMOY1U(KSTART:KPROF)+PESGM*PUSI(KSTART:KPROF,JLEV)&
       &+PESGM*(-PBT*PGAGT9L(KSTART:KPROF,JLEV))
    ELSEIF(KWLAG == 3) THEN
      PUL0(KSTART:KPROF,JLEV)=PUL0(KSTART:KPROF,JLEV)&
       &+PESGM*ZMOY1U(KSTART:KPROF)+PESGM*PUSI(KSTART:KPROF,JLEV)&
       &+PESGM*(-PBT*PGAGT9L(KSTART:KPROF,JLEV))
      PUT1(KSTART:KPROF,JLEV)=PUT1(KSTART:KPROF,JLEV)&
       &+PESGP*ZMOY1U(KSTART:KPROF)
      PUL9(KSTART:KPROF,JLEV)=PUL9(KSTART:KPROF,JLEV)+PUT9(KSTART:KPROF,JLEV)
    ENDIF
    PUSI(KSTART:KPROF,JLEV)=PESGP*PUSI(KSTART:KPROF,JLEV)

    IF (LDADVF) THEN
      ZMOY1V(KSTART:KPROF) = -PDTS2*PSGRTM(KSTART:KPROF,JLEV)
    ELSE
      ZMOY1V(KSTART:KPROF)=-PDTS2*&
       &(PRCORI(KSTART:KPROF)*PUT0(KSTART:KPROF,JLEV)&
       &+PSGRTM(KSTART:KPROF,JLEV))
    ENDIF
    PVSI(KSTART:KPROF,JLEV)=PBT*PGAGT0M(KSTART:KPROF,JLEV)
    IF (KWLAG == 1) THEN
      PVL0(KSTART:KPROF,JLEV)=PVL0(KSTART:KPROF,JLEV)&
       &+_TWO_*ZMOY1V(KSTART:KPROF)
      PVL9(KSTART:KPROF,JLEV)=PVL9(KSTART:KPROF,JLEV)&
       &+PVT9(KSTART:KPROF,JLEV)&
       &+PESGM*PVSI(KSTART:KPROF,JLEV)&
       &+PESGM*(-PBT*PGAGT9M(KSTART:KPROF,JLEV))
    ELSEIF(KWLAG == 2) THEN
      PVT1(KSTART:KPROF,JLEV)=PVT1(KSTART:KPROF,JLEV)&
       &+PESGP*ZMOY1V(KSTART:KPROF)
      PVL9(KSTART:KPROF,JLEV)=PVL9(KSTART:KPROF,JLEV)&
       &+PVT9(KSTART:KPROF,JLEV)&
       &+PESGM*ZMOY1V(KSTART:KPROF)+PESGM*PVSI(KSTART:KPROF,JLEV)&
       &+PESGM*(-PBT*PGAGT9M(KSTART:KPROF,JLEV))
    ELSEIF(KWLAG == 3) THEN
      PVL0(KSTART:KPROF,JLEV)=PVL0(KSTART:KPROF,JLEV)&
       &+PESGM*ZMOY1V(KSTART:KPROF)+PESGM*PVSI(KSTART:KPROF,JLEV)&
       &+PESGM*(-PBT*PGAGT9M(KSTART:KPROF,JLEV))
      PVT1(KSTART:KPROF,JLEV)=PVT1(KSTART:KPROF,JLEV)&
       &+PESGP*ZMOY1V(KSTART:KPROF)
      PVL9(KSTART:KPROF,JLEV)=PVL9(KSTART:KPROF,JLEV)+PVT9(KSTART:KPROF,JLEV)
    ENDIF
    PVSI(KSTART:KPROF,JLEV)=PESGP*PVSI(KSTART:KPROF,JLEV)

  ENDDO

ENDIF

IF(LDADVF.AND.(KTRSLTYPE == 1)) THEN
  IF (LDCORAN) THEN
    IF (LD2TLFF) THEN
      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          PUT15(JROF,JLEV) = PUT15(JROF,JLEV)-POMVRL(JROF)
          PVT15(JROF,JLEV) = PVT15(JROF,JLEV)-POMVRM(JROF)
        ENDDO
      ENDDO
    ENDIF
  ELSE
    DO JLEV=1,KFLEV
      IF (LD2TLFF) THEN
        DO JROF=KSTART,KPROF
          PUT15(JROF,JLEV) = PUT15(JROF,JLEV)-POMVRL(JROF)
          PVT15(JROF,JLEV) = PVT15(JROF,JLEV)-POMVRM(JROF)
        ENDDO
      ENDIF
      DO JROF=KSTART,KPROF
        PUL95(JROF,JLEV) = PUL95(JROF,JLEV)+POMVRL(JROF)
        PVL95(JROF,JLEV) = PVL95(JROF,JLEV)+POMVRM(JROF)
      ENDDO
    ENDDO
  ENDIF
ENDIF

!*       2.   Temperature equation.

IF (LDTWOTL) THEN

  DO JLEV=1,KFLEV

    IF (KTRSLTYPE == 1) THEN   ! recompute trajectory
      ZTSI5(KSTART:KPROF)=PBDT(KSTART:KPROF)*PTOD5(KSTART:KPROF,JLEV)
      ZMOY1T5(KSTART:KPROF)=&
       &PDTS2*PKAP5(KSTART:KPROF,JLEV)*PTT5(KSTART:KPROF,JLEV)&
       &*PVVEL5(KSTART:KPROF,JLEV)&
       &+PDTS2*ZCMSLP*PCORDIF(JLEV)&
       &*PUT5(KSTART:KPROF,JLEV)*POROGL(KSTART:KPROF)&
       &+PDTS2*ZCMSLP*PCORDIF(JLEV)&
       &*PVT5(KSTART:KPROF,JLEV)*POROGM(KSTART:KPROF)    &
       &+PDTS2*ZCMSLP*(PCORDIH(JLEV)-PCORDIH(JLEV-1))*_HALF_ &
       &*(PEVEL5(KSTART:KPROF,JLEV)+PEVEL5(KSTART:KPROF,JLEV-1))&
       &*PRDELP5(KSTART:KPROF,JLEV)*POROG(KSTART:KPROF)
      IF (KSTEP <= 0) THEN
        ZMOYTNL5(KSTART:KPROF)=ZMOY1T5(KSTART:KPROF)+ZTSI5(KSTART:KPROF)
        ZTNLT5(KSTART:KPROF)=ZMOY1T5(KSTART:KPROF)+ZTSI5(KSTART:KPROF)
      ELSE
        IF (PXI > _ZERO_) THEN
          IF (LDSETTLS) THEN
            ZMOYTNL5(KSTART:KPROF)=_TWO_*(ZMOY1T5(KSTART:KPROF)&
             &+(_ONE_+PXI)*ZTSI5(KSTART:KPROF))&
             &-PTNLT95(KSTART:KPROF,JLEV)
            ZTNLT5(KSTART:KPROF)=ZMOY1T5(KSTART:KPROF)&
             &+(_ONE_+PXI)*ZTSI5(KSTART:KPROF)
          ELSE
            ZMOYTNL5(KSTART:KPROF)=1.5_JPRB*(ZMOY1T5(KSTART:KPROF)&
             &+(_ONE_+PXI)*ZTSI5(KSTART:KPROF))&
             &-_HALF_*PTNLT95(KSTART:KPROF,JLEV)
          ENDIF
        ELSE
          IF (LDSETTLS) THEN
            ZMOYTNL5(KSTART:KPROF)=(_ONE_+PESGM)&
             &*(ZMOY1T5(KSTART:KPROF)+ZTSI5(KSTART:KPROF))&
             &-PTNLT95(KSTART:KPROF,JLEV)
            ZTNLT5(KSTART:KPROF)=ZMOY1T5(KSTART:KPROF)+ZTSI5(KSTART:KPROF)
          ELSE
            ZMOYTNL5(KSTART:KPROF)=&
             &1.5_JPRB*(ZMOY1T5(KSTART:KPROF)+ZTSI5(KSTART:KPROF))&
             &-_HALF_*PTNLT95(KSTART:KPROF,JLEV)
          ENDIF
        ENDIF
      ENDIF
      IF (PXI > _ZERO_) THEN
        PTNLT95(KSTART:KPROF,JLEV)=ZMOY1T5(KSTART:KPROF)&
         &+(_ONE_+PXI)*ZTSI5(KSTART:KPROF)
      ELSE
        PTNLT95(KSTART:KPROF,JLEV)=&
         &ZMOY1T5(KSTART:KPROF)+ZTSI5(KSTART:KPROF)
      ENDIF
    ENDIF

    PTSI(KSTART:KPROF,JLEV)=PBDT(KSTART:KPROF)*PTOD0(KSTART:KPROF,JLEV)
    ZMOY1T(KSTART:KPROF)=&
     &PDTS2*(PKAP(KSTART:KPROF,JLEV)*PTT5(KSTART:KPROF,JLEV)&
     &*PVVEL5(KSTART:KPROF,JLEV)&
     &+PKAP5(KSTART:KPROF,JLEV)*PTT0(KSTART:KPROF,JLEV)&
     &*PVVEL5(KSTART:KPROF,JLEV)&
     &+PKAP5(KSTART:KPROF,JLEV)*PTT5(KSTART:KPROF,JLEV)&
     &*PVVEL(KSTART:KPROF,JLEV))&
     &+PDTS2*ZCMSLP*PCORDIF(JLEV)&
     &*PUT0(KSTART:KPROF,JLEV)*POROGL(KSTART:KPROF)&
     &+PDTS2*ZCMSLP*PCORDIF(JLEV)&
     &*PVT0(KSTART:KPROF,JLEV)*POROGM(KSTART:KPROF)    &
     &+PDTS2*ZCMSLP*(PCORDIH(JLEV)-PCORDIH(JLEV-1))*_HALF_ &
     &*((PEVEL(KSTART:KPROF,JLEV)+PEVEL(KSTART:KPROF,JLEV-1))&
     &*PRDELP5(KSTART:KPROF,JLEV)&
     &+(PEVEL5(KSTART:KPROF,JLEV)+PEVEL5(KSTART:KPROF,JLEV-1))&
     &*PRDELP(KSTART:KPROF,JLEV))*POROG(KSTART:KPROF)
    IF (KSTEP <= 0) THEN
      ZMOYTNL(KSTART:KPROF)=ZMOY1T(KSTART:KPROF)+PTSI(KSTART:KPROF,JLEV)
      ZTNLT0(KSTART:KPROF)=ZMOY1T(KSTART:KPROF)+PTSI(KSTART:KPROF,JLEV)
    ELSE
      IF (PXI > _ZERO_) THEN
        IF (LDSETTLS) THEN
          ZMOYTNL(KSTART:KPROF)=_TWO_*(ZMOY1T(KSTART:KPROF)&
           &+(_ONE_+PXI)*PTSI(KSTART:KPROF,JLEV))&
           &-PTNLT9(KSTART:KPROF,JLEV)
          ZTNLT0(KSTART:KPROF)=ZMOY1T(KSTART:KPROF)&
           &+(_ONE_+PXI)*PTSI(KSTART:KPROF,JLEV)
        ELSE
          ZMOYTNL(KSTART:KPROF)=1.5_JPRB*(ZMOY1T(KSTART:KPROF)&
           &+(_ONE_+PXI)*PTSI(KSTART:KPROF,JLEV))&
           &-_HALF_*PTNLT9(KSTART:KPROF,JLEV)
        ENDIF
      ELSE
        IF (LDSETTLS) THEN
          ZMOYTNL(KSTART:KPROF)=(_ONE_+PESGM)&
           &*(ZMOY1T(KSTART:KPROF)+PTSI(KSTART:KPROF,JLEV))&
           &-PTNLT9(KSTART:KPROF,JLEV)
          ZTNLT0(KSTART:KPROF)=ZMOY1T(KSTART:KPROF)+PTSI(KSTART:KPROF,JLEV)
        ELSE
          ZMOYTNL(KSTART:KPROF)=&
           &1.5_JPRB*(ZMOY1T(KSTART:KPROF)+PTSI(KSTART:KPROF,JLEV))&
           &-_HALF_*PTNLT9(KSTART:KPROF,JLEV)
        ENDIF
      ENDIF
    ENDIF
    IF (PXI > _ZERO_) THEN
      PTNLT9(KSTART:KPROF,JLEV)=ZMOY1T(KSTART:KPROF)&
       &+(_ONE_+PXI)*PTSI(KSTART:KPROF,JLEV)
    ELSE
      PTNLT9(KSTART:KPROF,JLEV)=ZMOY1T(KSTART:KPROF)+PTSI(KSTART:KPROF,JLEV)
    ENDIF
    IF (KTLAG == 1) THEN      !! T/L NOT DONE !!
      IF (PXI > _ZERO_) THEN
        PTL0(KSTART:KPROF,JLEV)=PTL0(KSTART:KPROF,JLEV)&
         &+_TWO_*ZMOYTNL(KSTART:KPROF)
        PTT1(KSTART:KPROF,JLEV)=PTT1(KSTART:KPROF,JLEV)&
         &-ZXIGP*PTSI(KSTART:KPROF,JLEV)
        PTL9(KSTART:KPROF,JLEV)=PTL9(KSTART:KPROF,JLEV)&
         &+PTT0(KSTART:KPROF,JLEV)&
         &-ZXIGM*PTSI(KSTART:KPROF,JLEV)
        PTSI(KSTART:KPROF,JLEV)=ZXIGP*PTSI(KSTART:KPROF,JLEV)
      ELSE
        PTL0(KSTART:KPROF,JLEV)=PTL0(KSTART:KPROF,JLEV)&
         &+_TWO_*ZMOYTNL(KSTART:KPROF)
        PTT1(KSTART:KPROF,JLEV)=PTT1(KSTART:KPROF,JLEV)&
         &-PESGP*PTSI(KSTART:KPROF,JLEV)
        PTL9(KSTART:KPROF,JLEV)=PTL9(KSTART:KPROF,JLEV)&
         &+PTT0(KSTART:KPROF,JLEV)&
         &-PESGM*PTSI(KSTART:KPROF,JLEV)
        PTSI(KSTART:KPROF,JLEV)=PESGP*PTSI(KSTART:KPROF,JLEV)
      ENDIF
    ELSEIF (KTLAG == 2) THEN      !! T/L NOT DONE !!
      IF (PXI > _ZERO_) THEN
        PTT1(KSTART:KPROF,JLEV)=PTT1(KSTART:KPROF,JLEV)&
         &+ZMOYTNL(KSTART:KPROF)-ZXIGP*PTSI(KSTART:KPROF,JLEV)
        PTL9(KSTART:KPROF,JLEV)=PTL9(KSTART:KPROF,JLEV)&
         &+PTT0(KSTART:KPROF,JLEV)&
         &+ZMOYTNL(KSTART:KPROF)-ZXIGM*PTSI(KSTART:KPROF,JLEV)
        PTSI(KSTART:KPROF,JLEV)=ZXIGP*PTSI(KSTART:KPROF,JLEV)
      ELSE
        PTT1(KSTART:KPROF,JLEV)=PTT1(KSTART:KPROF,JLEV)&
         &+PESGP*ZMOYTNL(KSTART:KPROF)&
         &-PESGP*PTSI(KSTART:KPROF,JLEV)
        PTL9(KSTART:KPROF,JLEV)=PTL9(KSTART:KPROF,JLEV)&
         &+PTT0(KSTART:KPROF,JLEV)&
         &+PESGM*ZMOYTNL(KSTART:KPROF)&
         &-PESGM*PTSI(KSTART:KPROF,JLEV)
        PTSI(KSTART:KPROF,JLEV)=PESGP*PTSI(KSTART:KPROF,JLEV)
      ENDIF
    ELSEIF (KTLAG == 3) THEN
      IF (KTRSLTYPE == 1) THEN
        IF (PXI > _ZERO_) THEN
          IF (LDSETTLS) THEN
            PTL05(KSTART:KPROF,JLEV)=PTL05(KSTART:KPROF,JLEV)&
             &+ZMOYTNL5(KSTART:KPROF)-ZXIGM*ZTSI5(KSTART:KPROF)
          ELSE
            PTL05(KSTART:KPROF,JLEV)=PTL05(KSTART:KPROF,JLEV)&
             &+ZMOYTNL5(KSTART:KPROF)-ZXIGM*ZTSI5(KSTART:KPROF)
          ENDIF
        ELSE
          IF (LDSETTLS) THEN
            PTL05(KSTART:KPROF,JLEV)=PTL05(KSTART:KPROF,JLEV)&
             &+ZMOYTNL5(KSTART:KPROF)-PESGM*ZTSI5(KSTART:KPROF)
          ELSE
            PTL05(KSTART:KPROF,JLEV)=PTL05(KSTART:KPROF,JLEV)&
             &+PESGM*ZMOYTNL5(KSTART:KPROF)&
             &-PESGM*ZTSI5(KSTART:KPROF)
          ENDIF
        ENDIF
        PTL95(KSTART:KPROF,JLEV)=&
         &PTL95(KSTART:KPROF,JLEV)+PTT5(KSTART:KPROF,JLEV)
      ENDIF
      IF (PXI > _ZERO_) THEN
        IF (LDSETTLS) THEN
          PTL0(KSTART:KPROF,JLEV)=PTL0(KSTART:KPROF,JLEV)&
           &+ZMOYTNL(KSTART:KPROF)-ZXIGM*PTSI(KSTART:KPROF,JLEV)
          PTT1(KSTART:KPROF,JLEV)=PTT1(KSTART:KPROF,JLEV)&
           &+ZTNLT0(KSTART:KPROF)-ZXIGP*PTSI(KSTART:KPROF,JLEV)
        ELSE
          PTL0(KSTART:KPROF,JLEV)=PTL0(KSTART:KPROF,JLEV)&
           &+ZMOYTNL(KSTART:KPROF)-ZXIGM*PTSI(KSTART:KPROF,JLEV)
          PTT1(KSTART:KPROF,JLEV)=PTT1(KSTART:KPROF,JLEV)&
           &+ZMOYTNL(KSTART:KPROF)-ZXIGP*PTSI(KSTART:KPROF,JLEV)
        ENDIF
        PTSI(KSTART:KPROF,JLEV)=ZXIGP*PTSI(KSTART:KPROF,JLEV)
      ELSE
        IF (LDSETTLS) THEN
          PTL0(KSTART:KPROF,JLEV)=PTL0(KSTART:KPROF,JLEV)&
           &+ZMOYTNL(KSTART:KPROF)-PESGM*PTSI(KSTART:KPROF,JLEV)
          PTT1(KSTART:KPROF,JLEV)=PTT1(KSTART:KPROF,JLEV)&
           &+PESGP*ZTNLT0(KSTART:KPROF)&
           &-PESGP*PTSI(KSTART:KPROF,JLEV)
        ELSE
          PTL0(KSTART:KPROF,JLEV)=PTL0(KSTART:KPROF,JLEV)&
           &+PESGM*ZMOYTNL(KSTART:KPROF)&
           &-PESGM*PTSI(KSTART:KPROF,JLEV)
          PTT1(KSTART:KPROF,JLEV)=PTT1(KSTART:KPROF,JLEV)&
           &+PESGP*ZMOYTNL(KSTART:KPROF)&
           &-PESGP*PTSI(KSTART:KPROF,JLEV)
        ENDIF
        PTSI(KSTART:KPROF,JLEV)=PESGP*PTSI(KSTART:KPROF,JLEV)
      ENDIF
      PTL9(KSTART:KPROF,JLEV)=PTL9(KSTART:KPROF,JLEV)+PTT0(KSTART:KPROF,JLEV)
    ENDIF
    IF (KTRSLTYPE == 1) THEN
      PTL95(KSTART:KPROF,JLEV)=PTL95(KSTART:KPROF,JLEV)&
       &+PCORDIF(JLEV)*ZCMSLP*POROG(KSTART:KPROF)
    ENDIF

  ENDDO

ELSE         !!! T/L OF THREE-TIME-LEVEL SCHEME NOT DONE !!!

  DO JLEV=1,KFLEV

    ZMOY1T(KSTART:KPROF)=&
     &PDTS2*PKAP(KSTART:KPROF,JLEV)*PTT0(KSTART:KPROF,JLEV)&
     &*PVVEL(KSTART:KPROF,JLEV)&
     &+PDTS2*ZCMSLP*PCORDIF(JLEV)&
     &*PUT0(KSTART:KPROF,JLEV)*POROGL(KSTART:KPROF)&
     &+PDTS2*ZCMSLP*PCORDIF(JLEV)&
     &*PVT0(KSTART:KPROF,JLEV)*POROGM(KSTART:KPROF)&
     &+PDTS2*ZCMSLP*(PCORDIH(JLEV)-PCORDIH(JLEV-1))*_HALF_ &
     &*(PEVEL(KSTART:KPROF,JLEV)+PEVEL(KSTART:KPROF,JLEV-1))&
     &*PRDELP(KSTART:KPROF,JLEV)*POROG(KSTART:KPROF)
    PTSI(KSTART:KPROF,JLEV)=PBDT(KSTART:KPROF)*PTOD0(KSTART:KPROF,JLEV)
    IF (KTLAG == 1) THEN
      PTL0(KSTART:KPROF,JLEV)=PTL0(KSTART:KPROF,JLEV)&
       &+_TWO_*ZMOY1T(KSTART:KPROF)
      PTT1(KSTART:KPROF,JLEV)=PTT1(KSTART:KPROF,JLEV)&
       &-PCORDIF(JLEV)*ZCMSLP*POROG(KSTART:KPROF)       
      PTL9(KSTART:KPROF,JLEV)=PTL9(KSTART:KPROF,JLEV)&
       &+PTT9(KSTART:KPROF,JLEV)&
       &+PESGM*PTSI(KSTART:KPROF,JLEV)&
       &+PESGM*(-PBDT(KSTART:KPROF)*PTOD9(KSTART:KPROF,JLEV))&
       &+PCORDIF(JLEV)*ZCMSLP*POROG(KSTART:KPROF)       
    ELSEIF (KTLAG == 2) THEN
      PTT1(KSTART:KPROF,JLEV)=PTT1(KSTART:KPROF,JLEV)&
       &+PESGP*ZMOY1T(KSTART:KPROF)&
       &-PCORDIF(JLEV)*ZCMSLP*POROG(KSTART:KPROF)       
      PTL9(KSTART:KPROF,JLEV)=PTL9(KSTART:KPROF,JLEV)&
       &+PTT9(KSTART:KPROF,JLEV)&
       &+PESGM*ZMOY1T(KSTART:KPROF)+PESGM*PTSI(KSTART:KPROF,JLEV)&
       &+PESGM*(-PBDT(KSTART:KPROF)*PTOD9(KSTART:KPROF,JLEV))&
       &+PCORDIF(JLEV)*ZCMSLP*POROG(KSTART:KPROF)       
    ELSEIF (KTLAG == 3) THEN
      PTL0(KSTART:KPROF,JLEV)=PTL0(KSTART:KPROF,JLEV)&
       &+PESGM*ZMOY1T(KSTART:KPROF)+PESGM*PTSI(KSTART:KPROF,JLEV)&
       &+PESGM*(-PBDT(KSTART:KPROF)*PTOD9(KSTART:KPROF,JLEV))
      PTT1(KSTART:KPROF,JLEV)=PTT1(KSTART:KPROF,JLEV)&
       &+PESGP*ZMOY1T(KSTART:KPROF)&
       &-PCORDIF(JLEV)*ZCMSLP*POROG(KSTART:KPROF)       
      PTL9(KSTART:KPROF,JLEV)=PTL9(KSTART:KPROF,JLEV)&
       &+PTT9(KSTART:KPROF,JLEV)&
       &+PCORDIF(JLEV)*ZCMSLP*POROG(KSTART:KPROF)       
    ENDIF
    PTSI(KSTART:KPROF,JLEV)=PESGP*PTSI(KSTART:KPROF,JLEV)

  ENDDO

ENDIF

!*       3.   Other thermodynamic equations: 
!             - Moisture equation.
!             - Prognostic ozone equation (EC).
!             - Liquid water, ice and cloudiness equations.

IF (LDTWOTL) THEN

  IF (KTRSLTYPE == 1) THEN
    PQL95(KSTART:KPROF,1:KFLEV) = PQL95(KSTART:KPROF,1:KFLEV)&
     &+PQT5(KSTART:KPROF,1:KFLEV)
    IF (LDADVO3) THEN
      PO3L95(KSTART:KPROF,1:KFLEV) = PO3L95(KSTART:KPROF,1:KFLEV)&
       &+PO3T5(KSTART:KPROF,1:KFLEV)
    ENDIF
  ENDIF

  PQL9(KSTART:KPROF,1:KFLEV) = PQL9(KSTART:KPROF,1:KFLEV)&
   &+PQT0(KSTART:KPROF,1:KFLEV)
  IF (LDADVO3) THEN
    PO3L9(KSTART:KPROF,1:KFLEV) = PO3L9(KSTART:KPROF,1:KFLEV)&
     &+PO3T0(KSTART:KPROF,1:KFLEV)
  ENDIF

ELSE    !!! T/L OF THREE-TIME-LEVEL SCHEME NOT DONE !!!

! PQL9(KSTART:KPROF,1:KFLEV) = PQL9(KSTART:KPROF,1:KFLEV)&
!  &+PQT9(KSTART:KPROF,1:KFLEV)
! IF (LDADVO3) THEN
!   PO3L9(KSTART:KPROF,1:KFLEV) = PO3L9(KSTART:KPROF,1:KFLEV)&
!    &+PO3T9(KSTART:KPROF,1:KFLEV)
! ENDIF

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

!*       5.   Anhydrostatic variables equations.

                      !!! T/L NOT DONE !!!

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LATTEXTL



