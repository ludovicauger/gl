SUBROUTINE LATTEXAD(KPROMA,KSTART,KPROF,KFPASS,KFLEV,KFLSA &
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
                 &,PKAP5,PVVEL5,PRDELP5,PEVEL5,PTT5 &
                 &,PUNLT9,PVNLT9,PTNLT9 &
                 &,PUL0,PVL0,PTL0 &
                 &,PUL9,PVL9,PTL9,PQL9,PO3L9,PSVL9 &
                 &,PUT1,PVT1,PTT1 &
                 &,PUSI,PVSI,PTSI )

#ifdef DOC
!**** *LATTEXAD* Semi-Lagrangian scheme.  (adjoint version)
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
!        *CALL* *LATTEXAD(..)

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
!          PKRF    - coefficient of the Rayleigh friction.
! ---------------------- trajectory variables -------------------------
!          PKAP5   - R/CP at t.
!          PVVEL5  - (OMEGA)/P at t.
!          PRDELP5 - 1/PDELP0 at t.
!          PEVEL5  - ETADOT dP/dETA at t.
!          PTT5    - temperature at t.
! ---------------------------------------------------------------------

!        INPUT/OUTPUT:
!          PGAGT0L - semi-implicit term at time t for U-wind equation.
!          PGAGT0M - semi-implicit term at time t for V-wind equation.
!          PTOD0   - semi-implicit term at time t for temperature equation.
!          PGAGT9L - semi-implicit term at time t-dt for U-wind equation.
!          PGAGT9M - semi-implicit term at time t-dt for V-wind equation.
!          PTOD9   - semi-implicit term at time t-dt for temperature equation.
!          PSGRTL  - zonal component of the pressure force
!                    (grad(phi)+RT grad(p)).
!          PSGRTM  - meridian component of the pressure force.
!          PKAP    - R/CP at t.
!          PVVEL   - (OMEGA)/P at t.
!          PRDELP  - 1/PDELP0 at t.
!          PEVEL   - ETADOT dP/dETA at t.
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
!          P[X]SI  - Variables P[X]SI (where [X] is U,V,T): 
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
!           Called by LACDYNAD.

!     Reference.
!     ----------
!             Arpege documentation about semi-Lagrangian scheme.

!     Author.
!     -------
!        C. Temperton (ECMWF) 

!     Modifications.
!     --------------
!        Original : 99/10/12.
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
REAL_B,INTENT(IN) ::  PKRF(KFLEV)
REAL_B,INTENT(IN) ::  PKAP5(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PVVEL5(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PRDELP5(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PEVEL5(KPROMA,0:KFLEV)
REAL_B,INTENT(IN) ::  PTT5(KPROMA,KFLEV)
!     INPUT/OUTPUT:
REAL_B,INTENT(INOUT) ::  PGAGT0L(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PGAGT0M(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PTOD0  (KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PGAGT9L(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PGAGT9M(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PTOD9  (KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PSGRTL (KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PSGRTM (KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PKAP(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PVVEL(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PRDELP(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PEVEL(KPROMA,0:KFLEV)
REAL_B,INTENT(INOUT) ::  PUT0(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PVT0(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PTT0(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PQT0(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PO3T0(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PSVT0(KPROMA,KFLEV,KFPASS)
REAL_B,INTENT(INOUT) ::  PUT9(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PVT9(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PTT9(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PQT9(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PO3T9(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PSVT9(KPROMA,KFLEV,KFPASS)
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
REAL_B,INTENT(INOUT) ::  PUSI(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PVSI(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PTSI(KPROMA,KFLEV)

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

    IF (KWLAG == 1) THEN     !! TL/AD NOT DONE !!

    ELSEIF (KWLAG == 2) THEN     !! TL/AD NOT DONE !!

    ELSEIF (KWLAG == 3) THEN

      PUT0(KSTART:KPROF,JLEV)=PUT0(KSTART:KPROF,JLEV)+PUL9(KSTART:KPROF,JLEV)
      IF (PXI > _ZERO_) THEN
        PUSI(KSTART:KPROF,JLEV)=ZXIGP*PUSI(KSTART:KPROF,JLEV)
        IF (LDSETTLS) THEN
          PUSI(KSTART:KPROF,JLEV)=PUSI(KSTART:KPROF,JLEV)&
           &-ZXIGM*PUL0(KSTART:KPROF,JLEV)
          ZMOYUNL(KSTART:KPROF)=PUL0(KSTART:KPROF,JLEV)
          PUSI(KSTART:KPROF,JLEV)=PUSI(KSTART:KPROF,JLEV)&
           &-ZXIGP*PUT1(KSTART:KPROF,JLEV)
          ZUNLT0(KSTART:KPROF)=PUT1(KSTART:KPROF,JLEV)
        ELSE
          PUSI(KSTART:KPROF,JLEV)=PUSI(KSTART:KPROF,JLEV)&
           &-ZXIGM*PUL0(KSTART:KPROF,JLEV)
          ZMOYUNL(KSTART:KPROF)=PUL0(KSTART:KPROF,JLEV)
          PUSI(KSTART:KPROF,JLEV)=PUSI(KSTART:KPROF,JLEV)&
           &-ZXIGP*PUT1(KSTART:KPROF,JLEV)
          ZMOYUNL(KSTART:KPROF)=ZMOYUNL(KSTART:KPROF)&
           &+PUT1(KSTART:KPROF,JLEV)
          ZUNLT0(KSTART:KPROF)=_ZERO_
        ENDIF
      ELSE
        PUSI(KSTART:KPROF,JLEV)=PESGP*PUSI(KSTART:KPROF,JLEV)
        IF (LDSETTLS) THEN
          PUSI(KSTART:KPROF,JLEV)=PUSI(KSTART:KPROF,JLEV)&
           &-PESGM*PUL0(KSTART:KPROF,JLEV)
          ZMOYUNL(KSTART:KPROF)=PUL0(KSTART:KPROF,JLEV)
          PUSI(KSTART:KPROF,JLEV)=PUSI(KSTART:KPROF,JLEV)&
           &-PESGP*PUT1(KSTART:KPROF,JLEV)
          ZUNLT0(KSTART:KPROF)=PESGP*PUT1(KSTART:KPROF,JLEV)
        ELSE
          PUSI(KSTART:KPROF,JLEV)=PUSI(KSTART:KPROF,JLEV)&
           &-PESGM*PUL0(KSTART:KPROF,JLEV)
          ZMOYUNL(KSTART:KPROF)=PESGM*PUL0(KSTART:KPROF,JLEV)
          PUSI(KSTART:KPROF,JLEV)=PUSI(KSTART:KPROF,JLEV)&
           &-PESGP*PUT1(KSTART:KPROF,JLEV)
          ZMOYUNL(KSTART:KPROF)=ZMOYUNL(KSTART:KPROF)&
           &+PESGP*PUT1(KSTART:KPROF,JLEV)
          ZUNLT0(KSTART:KPROF)=_ZERO_
        ENDIF
      ENDIF

    ENDIF

    IF (PXI > _ZERO_) THEN
      PUSI(KSTART:KPROF,JLEV)=PUSI(KSTART:KPROF,JLEV)&
       &+(_ONE_+PXI)*PUNLT9(KSTART:KPROF,JLEV)
      ZMOY1U(KSTART:KPROF)=PUNLT9(KSTART:KPROF,JLEV)
      PUNLT9(KSTART:KPROF,JLEV)=_ZERO_
    ELSE
      PUSI(KSTART:KPROF,JLEV)=PUSI(KSTART:KPROF,JLEV)&
       &+PUNLT9(KSTART:KPROF,JLEV)
      ZMOY1U(KSTART:KPROF)=PUNLT9(KSTART:KPROF,JLEV)
      PUNLT9(KSTART:KPROF,JLEV)=_ZERO_
    ENDIF

    IF (KSTEP <= 0) THEN
      PUSI(KSTART:KPROF,JLEV)=PUSI(KSTART:KPROF,JLEV)&
       &+ZMOYUNL(KSTART:KPROF)+ZUNLT0(KSTART:KPROF)
      ZMOY1U(KSTART:KPROF)=ZMOY1U(KSTART:KPROF)&
       &+ZMOYUNL(KSTART:KPROF)+ZUNLT0(KSTART:KPROF)
    ELSE
      IF (PXI > _ZERO_) THEN
        IF (LDSETTLS) THEN
          PUSI(KSTART:KPROF,JLEV)=PUSI(KSTART:KPROF,JLEV)&
           &+(_ONE_+PXI)*ZUNLT0(KSTART:KPROF)
          ZMOY1U(KSTART:KPROF)=ZMOY1U(KSTART:KPROF)&
           &+ZUNLT0(KSTART:KPROF)
          PUNLT9(KSTART:KPROF,JLEV)=PUNLT9(KSTART:KPROF,JLEV)&
           &-ZMOYUNL(KSTART:KPROF)
          PUSI(KSTART:KPROF,JLEV)=PUSI(KSTART:KPROF,JLEV)&
           &+_TWO_*(_ONE_+PXI)*ZMOYUNL(KSTART:KPROF)
          ZMOY1U(KSTART:KPROF)=ZMOY1U(KSTART:KPROF)&
           &+_TWO_*ZMOYUNL(KSTART:KPROF)
        ELSE
          PUNLT9(KSTART:KPROF,JLEV)=PUNLT9(KSTART:KPROF,JLEV)&
           &-_HALF_*ZMOYUNL(KSTART:KPROF)
          PUSI(KSTART:KPROF,JLEV)=PUSI(KSTART:KPROF,JLEV)&
           &+1.5_JPRB*(_ONE_+PXI)*ZMOYUNL(KSTART:KPROF)
          ZMOY1U(KSTART:KPROF)=ZMOY1U(KSTART:KPROF)&
           &+1.5_JPRB*ZMOYUNL(KSTART:KPROF)
        ENDIF
      ELSE
        IF (LDSETTLS) THEN
          PUSI(KSTART:KPROF,JLEV)=PUSI(KSTART:KPROF,JLEV)&
           &+ZUNLT0(KSTART:KPROF)
          ZMOY1U(KSTART:KPROF)=ZMOY1U(KSTART:KPROF)&
           &+ZUNLT0(KSTART:KPROF)
          PUNLT9(KSTART:KPROF,JLEV)=PUNLT9(KSTART:KPROF,JLEV)&
           &-ZMOYUNL(KSTART:KPROF)
          PUSI(KSTART:KPROF,JLEV)=PUSI(KSTART:KPROF,JLEV)&
           &+(_ONE_+PESGM)*ZMOYUNL(KSTART:KPROF)
          ZMOY1U(KSTART:KPROF)=ZMOY1U(KSTART:KPROF)&
           &+(_ONE_+PESGM)*ZMOYUNL(KSTART:KPROF)
        ELSE
          PUNLT9(KSTART:KPROF,JLEV)=PUNLT9(KSTART:KPROF,JLEV)&
           &-_HALF_*ZMOYUNL(KSTART:KPROF)
          PUSI(KSTART:KPROF,JLEV)=PUSI(KSTART:KPROF,JLEV)&
           &+1.5_JPRB*ZMOYUNL(KSTART:KPROF)
          ZMOY1U(KSTART:KPROF)=ZMOY1U(KSTART:KPROF)&
           &+1.5_JPRB*ZMOYUNL(KSTART:KPROF)
        ENDIF
      ENDIF
    ENDIF

    IF (LDADVF) THEN
      IF(LDRFRIC) THEN
        PUT0(KSTART:KPROF,JLEV)=PUT0(KSTART:KPROF,JLEV)&
         &-PDTS2*PKRF(JLEV)*ZMOY1U(KSTART:KPROF)
        PSGRTL(KSTART:KPROF,JLEV)=PSGRTL(KSTART:KPROF,JLEV)&
         & -PDTS2*ZMOY1U(KSTART:KPROF)
      ELSE
        PSGRTL(KSTART:KPROF,JLEV)=PSGRTL(KSTART:KPROF,JLEV)&
         & -PDTS2*ZMOY1U(KSTART:KPROF)
      ENDIF
    ELSE
      IF(LDRFRIC) THEN
        PUT0(KSTART:KPROF,JLEV)=PUT0(KSTART:KPROF,JLEV)&
         &-PDTS2*PKRF(JLEV)*ZMOY1U(KSTART:KPROF)
        PSGRTL(KSTART:KPROF,JLEV)=PSGRTL(KSTART:KPROF,JLEV)&
         & -PDTS2*ZMOY1U(KSTART:KPROF)
        PVT0(KSTART:KPROF,JLEV)=PVT0(KSTART:KPROF,JLEV)&
         &+PDTS2*PRCORI(KSTART:KPROF)*ZMOY1U(KSTART:KPROF)
      ELSE
        PSGRTL(KSTART:KPROF,JLEV)=PSGRTL(KSTART:KPROF,JLEV)&
         & -PDTS2*ZMOY1U(KSTART:KPROF)
        PVT0(KSTART:KPROF,JLEV)=PVT0(KSTART:KPROF,JLEV)&
         &+PDTS2*PRCORI(KSTART:KPROF)*ZMOY1U(KSTART:KPROF)
      ENDIF
    ENDIF

    PGAGT0L(KSTART:KPROF,JLEV)=PGAGT0L(KSTART:KPROF,JLEV)&
     &+PBT*PUSI(KSTART:KPROF,JLEV)

    IF (KWLAG == 1) THEN     !! TL/AD NOT DONE !!

    ELSEIF (KWLAG == 2) THEN     !! TL/AD NOT DONE !!

    ELSEIF (KWLAG == 3) THEN

      PVT0(KSTART:KPROF,JLEV)=PVT0(KSTART:KPROF,JLEV)+PVL9(KSTART:KPROF,JLEV)
      IF (PXI > _ZERO_) THEN
        PVSI(KSTART:KPROF,JLEV)=ZXIGP*PVSI(KSTART:KPROF,JLEV)
        IF (LDSETTLS) THEN
          PVSI(KSTART:KPROF,JLEV)=PVSI(KSTART:KPROF,JLEV)&
           &-ZXIGM*PVL0(KSTART:KPROF,JLEV)
          ZMOYVNL(KSTART:KPROF)=PVL0(KSTART:KPROF,JLEV)
          PVSI(KSTART:KPROF,JLEV)=PVSI(KSTART:KPROF,JLEV)&
           &-ZXIGP*PVT1(KSTART:KPROF,JLEV)
          ZVNLT0(KSTART:KPROF)=PVT1(KSTART:KPROF,JLEV)
        ELSE
          PVSI(KSTART:KPROF,JLEV)=PVSI(KSTART:KPROF,JLEV)&
           &-ZXIGM*PVL0(KSTART:KPROF,JLEV)
          ZMOYVNL(KSTART:KPROF)=PVL0(KSTART:KPROF,JLEV)
          PVSI(KSTART:KPROF,JLEV)=PVSI(KSTART:KPROF,JLEV)&
           &-ZXIGP*PVT1(KSTART:KPROF,JLEV)
          ZMOYVNL(KSTART:KPROF)=ZMOYVNL(KSTART:KPROF)&
           &+PVT1(KSTART:KPROF,JLEV)
          ZVNLT0(KSTART:KPROF)=_ZERO_
        ENDIF
      ELSE
        PVSI(KSTART:KPROF,JLEV)=PESGP*PVSI(KSTART:KPROF,JLEV)
        IF (LDSETTLS) THEN
          PVSI(KSTART:KPROF,JLEV)=PVSI(KSTART:KPROF,JLEV)&
           &-PESGM*PVL0(KSTART:KPROF,JLEV)
          ZMOYVNL(KSTART:KPROF)=PVL0(KSTART:KPROF,JLEV)
          PVSI(KSTART:KPROF,JLEV)=PVSI(KSTART:KPROF,JLEV)&
           &-PESGP*PVT1(KSTART:KPROF,JLEV)
          ZVNLT0(KSTART:KPROF)=PESGP*PVT1(KSTART:KPROF,JLEV)
        ELSE
          PVSI(KSTART:KPROF,JLEV)=PVSI(KSTART:KPROF,JLEV)&
           &-PESGM*PVL0(KSTART:KPROF,JLEV)
          ZMOYVNL(KSTART:KPROF)=PESGM*PVL0(KSTART:KPROF,JLEV)
          PVSI(KSTART:KPROF,JLEV)=PVSI(KSTART:KPROF,JLEV)&
           &-PESGP*PVT1(KSTART:KPROF,JLEV)
          ZMOYVNL(KSTART:KPROF)=ZMOYVNL(KSTART:KPROF)&
           &+PESGP*PVT1(KSTART:KPROF,JLEV)
          ZVNLT0(KSTART:KPROF)=_ZERO_
        ENDIF
      ENDIF

    ENDIF

    IF (PXI > _ZERO_) THEN
      PVSI(KSTART:KPROF,JLEV)=PVSI(KSTART:KPROF,JLEV)&
       &+(_ONE_+PXI)*PVNLT9(KSTART:KPROF,JLEV)
      ZMOY1V(KSTART:KPROF)=PVNLT9(KSTART:KPROF,JLEV)
      PVNLT9(KSTART:KPROF,JLEV)=_ZERO_
    ELSE
      PVSI(KSTART:KPROF,JLEV)=PVSI(KSTART:KPROF,JLEV)&
       &+PVNLT9(KSTART:KPROF,JLEV)
      ZMOY1V(KSTART:KPROF)=PVNLT9(KSTART:KPROF,JLEV)
      PVNLT9(KSTART:KPROF,JLEV)=_ZERO_
    ENDIF

    IF (KSTEP <= 0) THEN
      PVSI(KSTART:KPROF,JLEV)=PVSI(KSTART:KPROF,JLEV)&
       &+ZMOYVNL(KSTART:KPROF)+ZVNLT0(KSTART:KPROF)
      ZMOY1V(KSTART:KPROF)=ZMOY1V(KSTART:KPROF)&
       &+ZMOYVNL(KSTART:KPROF)+ZVNLT0(KSTART:KPROF)
    ELSE
      IF (PXI > _ZERO_) THEN
        IF (LDSETTLS) THEN
          PVSI(KSTART:KPROF,JLEV)=PVSI(KSTART:KPROF,JLEV)&
           &+(_ONE_+PXI)*ZVNLT0(KSTART:KPROF)
          ZMOY1V(KSTART:KPROF)=ZMOY1V(KSTART:KPROF)&
           &+ZVNLT0(KSTART:KPROF)
          PVNLT9(KSTART:KPROF,JLEV)=PVNLT9(KSTART:KPROF,JLEV)&
           &-ZMOYVNL(KSTART:KPROF)
          PVSI(KSTART:KPROF,JLEV)=PVSI(KSTART:KPROF,JLEV)&
           &+_TWO_*(_ONE_+PXI)*ZMOYVNL(KSTART:KPROF)
          ZMOY1V(KSTART:KPROF)=ZMOY1V(KSTART:KPROF)&
           &+_TWO_*ZMOYVNL(KSTART:KPROF)
        ELSE
          PVNLT9(KSTART:KPROF,JLEV)=PVNLT9(KSTART:KPROF,JLEV)&
           &-_HALF_*ZMOYVNL(KSTART:KPROF)
          PVSI(KSTART:KPROF,JLEV)=PVSI(KSTART:KPROF,JLEV)&
           &+1.5_JPRB*(_ONE_+PXI)*ZMOYVNL(KSTART:KPROF)
          ZMOY1V(KSTART:KPROF)=ZMOY1V(KSTART:KPROF)&
           &+1.5_JPRB*ZMOYVNL(KSTART:KPROF)
        ENDIF
      ELSE
        IF (LDSETTLS) THEN
          PVSI(KSTART:KPROF,JLEV)=PVSI(KSTART:KPROF,JLEV)&
           &+ZVNLT0(KSTART:KPROF)
          ZMOY1V(KSTART:KPROF)=ZMOY1V(KSTART:KPROF)&
           &+ZVNLT0(KSTART:KPROF)
          PVNLT9(KSTART:KPROF,JLEV)=PVNLT9(KSTART:KPROF,JLEV)&
           &-ZMOYVNL(KSTART:KPROF)
          PVSI(KSTART:KPROF,JLEV)=PVSI(KSTART:KPROF,JLEV)&
           &+(_ONE_+PESGM)*ZMOYVNL(KSTART:KPROF)
          ZMOY1V(KSTART:KPROF)=ZMOY1V(KSTART:KPROF)&
           &+(_ONE_+PESGM)*ZMOYVNL(KSTART:KPROF)
        ELSE
          PVNLT9(KSTART:KPROF,JLEV)=PVNLT9(KSTART:KPROF,JLEV)&
           &-_HALF_*ZMOYVNL(KSTART:KPROF)
          PVSI(KSTART:KPROF,JLEV)=PVSI(KSTART:KPROF,JLEV)&
           &+1.5_JPRB*ZMOYVNL(KSTART:KPROF)
          ZMOY1V(KSTART:KPROF)=ZMOY1V(KSTART:KPROF)&
           &+1.5_JPRB*ZMOYVNL(KSTART:KPROF)
        ENDIF
      ENDIF
    ENDIF

    IF (LDADVF) THEN
      PSGRTM(KSTART:KPROF,JLEV)=PSGRTM(KSTART:KPROF,JLEV)&
       & -PDTS2*ZMOY1V(KSTART:KPROF)
    ELSE
      PSGRTM(KSTART:KPROF,JLEV)=PSGRTM(KSTART:KPROF,JLEV)&
       & -PDTS2*ZMOY1V(KSTART:KPROF)
      PUT0(KSTART:KPROF,JLEV)=PUT0(KSTART:KPROF,JLEV)&
       &-PDTS2*PRCORI(KSTART:KPROF)*ZMOY1V(KSTART:KPROF)
    ENDIF

    PGAGT0M(KSTART:KPROF,JLEV)=PGAGT0M(KSTART:KPROF,JLEV)&
     &+PBT*PVSI(KSTART:KPROF,JLEV)

  ENDDO

ELSE         !!! TL/AD OF THREE-TIME-LEVEL SCHEME NOT DONE !!!

ENDIF

!*       2.   Temperature equation.

IF (LDTWOTL) THEN

  DO JLEV=1,KFLEV

    IF (KTLAG == 1) THEN     !! TL/AD NOT DONE !!

    ELSEIF (KTLAG == 2) THEN     !! TL/AD NOT DONE !!

    ELSEIF (KTLAG == 3) THEN

      PTT0(KSTART:KPROF,JLEV)=PTT0(KSTART:KPROF,JLEV)+PTL9(KSTART:KPROF,JLEV)
      IF (PXI > _ZERO_) THEN
        PTSI(KSTART:KPROF,JLEV)=ZXIGP*PTSI(KSTART:KPROF,JLEV)
        IF (LDSETTLS) THEN
          PTSI(KSTART:KPROF,JLEV)=PTSI(KSTART:KPROF,JLEV)&
           &-ZXIGM*PTL0(KSTART:KPROF,JLEV)
          ZMOYTNL(KSTART:KPROF)=PTL0(KSTART:KPROF,JLEV)
          PTSI(KSTART:KPROF,JLEV)=PTSI(KSTART:KPROF,JLEV)&
           &-ZXIGP*PTT1(KSTART:KPROF,JLEV)
          ZTNLT0(KSTART:KPROF)=PTT1(KSTART:KPROF,JLEV)
        ELSE
          PTSI(KSTART:KPROF,JLEV)=PTSI(KSTART:KPROF,JLEV)&
           &-ZXIGM*PTL0(KSTART:KPROF,JLEV)
          ZMOYTNL(KSTART:KPROF)=PTL0(KSTART:KPROF,JLEV)
          PTSI(KSTART:KPROF,JLEV)=PTSI(KSTART:KPROF,JLEV)&
           &-ZXIGP*PTT1(KSTART:KPROF,JLEV)
          ZMOYTNL(KSTART:KPROF)=ZMOYTNL(KSTART:KPROF)&
           &+PTT1(KSTART:KPROF,JLEV)
          ZTNLT0(KSTART:KPROF)=_ZERO_
        ENDIF
      ELSE
        PTSI(KSTART:KPROF,JLEV)=PESGP*PTSI(KSTART:KPROF,JLEV)
        IF (LDSETTLS) THEN
          PTSI(KSTART:KPROF,JLEV)=PTSI(KSTART:KPROF,JLEV)&
           &-PESGM*PTL0(KSTART:KPROF,JLEV)
          ZMOYTNL(KSTART:KPROF)=PTL0(KSTART:KPROF,JLEV)
          PTSI(KSTART:KPROF,JLEV)=PTSI(KSTART:KPROF,JLEV)&
           &-PESGP*PTT1(KSTART:KPROF,JLEV)
          ZTNLT0(KSTART:KPROF)=PESGP*PTT1(KSTART:KPROF,JLEV)
        ELSE
          PTSI(KSTART:KPROF,JLEV)=PTSI(KSTART:KPROF,JLEV)&
           &-PESGM*PTL0(KSTART:KPROF,JLEV)
          ZMOYTNL(KSTART:KPROF)=PESGM*PTL0(KSTART:KPROF,JLEV)
          PTSI(KSTART:KPROF,JLEV)=PTSI(KSTART:KPROF,JLEV)&
           &-PESGP*PTT1(KSTART:KPROF,JLEV)
          ZMOYTNL(KSTART:KPROF)=ZMOYTNL(KSTART:KPROF)&
           &+PESGP*PTT1(KSTART:KPROF,JLEV)
          ZTNLT0(KSTART:KPROF)=_ZERO_
        ENDIF
      ENDIF

    ENDIF

    IF (PXI > _ZERO_) THEN
      PTSI(KSTART:KPROF,JLEV)=PTSI(KSTART:KPROF,JLEV)&
       &+(_ONE_+PXI)*PTNLT9(KSTART:KPROF,JLEV)
      ZMOY1T(KSTART:KPROF)=PTNLT9(KSTART:KPROF,JLEV)
      PTNLT9(KSTART:KPROF,JLEV)=_ZERO_
    ELSE
      PTSI(KSTART:KPROF,JLEV)=PTSI(KSTART:KPROF,JLEV)&
       &+PTNLT9(KSTART:KPROF,JLEV)
      ZMOY1T(KSTART:KPROF)=PTNLT9(KSTART:KPROF,JLEV)
      PTNLT9(KSTART:KPROF,JLEV)=_ZERO_
    ENDIF

    IF (KSTEP <= 0) THEN
      PTSI(KSTART:KPROF,JLEV)=PTSI(KSTART:KPROF,JLEV)&
       &+ZMOYTNL(KSTART:KPROF)+ZTNLT0(KSTART:KPROF)
      ZMOY1T(KSTART:KPROF)=ZMOY1T(KSTART:KPROF)&
       &+ZMOYTNL(KSTART:KPROF)+ZTNLT0(KSTART:KPROF)
    ELSE
      IF (PXI > _ZERO_) THEN
        IF (LDSETTLS) THEN
          PTSI(KSTART:KPROF,JLEV)=PTSI(KSTART:KPROF,JLEV)&
           &+(_ONE_+PXI)*ZTNLT0(KSTART:KPROF)
          ZMOY1T(KSTART:KPROF)=ZMOY1T(KSTART:KPROF)&
           &+ZTNLT0(KSTART:KPROF)
          PTNLT9(KSTART:KPROF,JLEV)=PTNLT9(KSTART:KPROF,JLEV)&
           &-ZMOYTNL(KSTART:KPROF)
          PTSI(KSTART:KPROF,JLEV)=PTSI(KSTART:KPROF,JLEV)&
           &+_TWO_*(_ONE_+PXI)*ZMOYTNL(KSTART:KPROF)
          ZMOY1T(KSTART:KPROF)=ZMOY1T(KSTART:KPROF)&
           &+_TWO_*ZMOYTNL(KSTART:KPROF)
        ELSE
          PTNLT9(KSTART:KPROF,JLEV)=PTNLT9(KSTART:KPROF,JLEV)&
           &-_HALF_*ZMOYTNL(KSTART:KPROF)
          PTSI(KSTART:KPROF,JLEV)=PTSI(KSTART:KPROF,JLEV)&
           &+1.5_JPRB*(_ONE_+PXI)*ZMOYTNL(KSTART:KPROF)
          ZMOY1T(KSTART:KPROF)=ZMOY1T(KSTART:KPROF)&
           &+1.5_JPRB*ZMOYTNL(KSTART:KPROF)
        ENDIF
      ELSE
        IF (LDSETTLS) THEN
          PTSI(KSTART:KPROF,JLEV)=PTSI(KSTART:KPROF,JLEV)&
           &+ZTNLT0(KSTART:KPROF)
          ZMOY1T(KSTART:KPROF)=ZMOY1T(KSTART:KPROF)&
           &+ZTNLT0(KSTART:KPROF)
          PTNLT9(KSTART:KPROF,JLEV)=PTNLT9(KSTART:KPROF,JLEV)&
           &-ZMOYTNL(KSTART:KPROF)
          PTSI(KSTART:KPROF,JLEV)=PTSI(KSTART:KPROF,JLEV)&
           &+(_ONE_+PESGM)*ZMOYTNL(KSTART:KPROF)
          ZMOY1T(KSTART:KPROF)=ZMOY1T(KSTART:KPROF)&
           &+(_ONE_+PESGM)*ZMOYTNL(KSTART:KPROF)
        ELSE
          PTNLT9(KSTART:KPROF,JLEV)=PTNLT9(KSTART:KPROF,JLEV)&
           &-_HALF_*ZMOYTNL(KSTART:KPROF)
          PTSI(KSTART:KPROF,JLEV)=PTSI(KSTART:KPROF,JLEV)&
           &+1.5_JPRB*ZMOYTNL(KSTART:KPROF)
          ZMOY1T(KSTART:KPROF)=ZMOY1T(KSTART:KPROF)&
           &+1.5_JPRB*ZMOYTNL(KSTART:KPROF)
        ENDIF
      ENDIF
    ENDIF

    PKAP(KSTART:KPROF,JLEV)=PKAP(KSTART:KPROF,JLEV)&
     &+PDTS2*PTT5(KSTART:KPROF,JLEV)*PVVEL5(KSTART:KPROF,JLEV)&
     &*ZMOY1T(KSTART:KPROF)
    PTT0(KSTART:KPROF,JLEV)=PTT0(KSTART:KPROF,JLEV)&
     &+PDTS2*PKAP5(KSTART:KPROF,JLEV)*PVVEL5(KSTART:KPROF,JLEV)&
     &*ZMOY1T(KSTART:KPROF)
    PVVEL(KSTART:KPROF,JLEV)=PVVEL(KSTART:KPROF,JLEV)&
     &+PDTS2*PKAP5(KSTART:KPROF,JLEV)*PTT5(KSTART:KPROF,JLEV)&
     &*ZMOY1T(KSTART:KPROF)
    PUT0(KSTART:KPROF,JLEV)=PUT0(KSTART:KPROF,JLEV)&
     &+PDTS2*ZCMSLP*PCORDIF(JLEV)*POROGL(KSTART:KPROF)&
     &*ZMOY1T(KSTART:KPROF)
    PVT0(KSTART:KPROF,JLEV)=PVT0(KSTART:KPROF,JLEV)&
     &+PDTS2*ZCMSLP*PCORDIF(JLEV)*POROGM(KSTART:KPROF)&
     &*ZMOY1T(KSTART:KPROF)
    PEVEL(KSTART:KPROF,JLEV)=PEVEL(KSTART:KPROF,JLEV)&
     &+PDTS2*ZCMSLP*(PCORDIH(JLEV)-PCORDIH(JLEV-1))*_HALF_&
     &*PRDELP5(KSTART:KPROF,JLEV)*POROG(KSTART:KPROF)&
     &*ZMOY1T(KSTART:KPROF)
    PEVEL(KSTART:KPROF,JLEV-1)=PEVEL(KSTART:KPROF,JLEV-1)&
     &+PDTS2*ZCMSLP*(PCORDIH(JLEV)-PCORDIH(JLEV-1))*_HALF_&
     &*PRDELP5(KSTART:KPROF,JLEV)*POROG(KSTART:KPROF)&
     &*ZMOY1T(KSTART:KPROF)
    PRDELP(KSTART:KPROF,JLEV)=PRDELP(KSTART:KPROF,JLEV)&
     &+PDTS2*ZCMSLP*(PCORDIH(JLEV)-PCORDIH(JLEV-1))*_HALF_ &
     &*(PEVEL5(KSTART:KPROF,JLEV)+PEVEL5(KSTART:KPROF,JLEV-1))&
     &*POROG(KSTART:KPROF)*ZMOY1T(KSTART:KPROF)

    PTOD0(KSTART:KPROF,JLEV)=PTOD0(KSTART:KPROF,JLEV)&
     &+PBDT(KSTART:KPROF)*PTSI(KSTART:KPROF,JLEV)

  ENDDO

ELSE         !!! T/L OF THREE-TIME-LEVEL SCHEME NOT DONE !!!

ENDIF

!*       3.   Other thermodynamic equations: 
!             - Moisture equation.
!             - Prognostic ozone equation (EC).
!             - Liquid water, ice and cloudiness equations.

IF (LDTWOTL) THEN

  PQT0(KSTART:KPROF,1:KFLEV) = PQT0(KSTART:KPROF,1:KFLEV)&
   &+PQL9(KSTART:KPROF,1:KFLEV)
  IF (LDADVO3) THEN
    PO3T0(KSTART:KPROF,1:KFLEV) = PO3T0(KSTART:KPROF,1:KFLEV)&
     &+PO3L9(KSTART:KPROF,1:KFLEV)
  ENDIF

ELSE    !!! TL/AD OF THREE-TIME-LEVEL SCHEME NOT DONE !!!

ENDIF

!*       4.   Passive scalars equations.

IF (LDTWOTL) THEN

  DO JVAR=1,KFPASS
    PSVT0(KSTART:KPROF,1:KFLEV,JVAR)=&
     &PSVT0(KSTART:KPROF,1:KFLEV,JVAR)&
     &+PSVL9(KSTART:KPROF,1:KFLEV,JVAR)
  ENDDO

ELSE    !!! TL/AD OF THREE-TIME-LEVEL SCHEME NOT DONE !!!

ENDIF

!*       5.   Anhydrostatic variables equations.

                      !!! T/L NOT DONE !!!

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LATTEXAD



