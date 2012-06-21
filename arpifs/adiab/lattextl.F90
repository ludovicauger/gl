SUBROUTINE LATTEXTL(KPROMA,KSTART,KPROF,KFLEV,KFLSA,&
 & KFLEN,KWLAG,KTLAG,&
 & PDTS2,PBT,PBDT,PXI,&
 & KSTEP,KTRSLTYPE,LDTWOTL,LDSETTLS,&
 & LDADVF,LD2TLFF,&
 & PESGP,PESGM,&
 & PGAGT0L,PGAGT0M,PTOD0,&
 & PSGRTL,PSGRTM,PRCORI,POMVRL,POMVRM,PCMSLP0,&
 & POROG,POROGL,POROGM,PTSUR,PRD,PCORDIH,PCORDIF,&
 & PKAP,PVVEL,PRDELP,PEVEL,&
 & PUT0,PVT0,PTT0,PGFL,&
 & PGAGT5L,PGAGT5M,PTOD5,&
 & PSGRT5L,PSGRT5M,&
 & PKAP5,PVVEL5,PRDELP5,PEVEL5,&
 & PUT5,PVT5,PTT5,PGFLT5,&
 & PUNLT9,PVNLT9,PTNLT9,&
 & PUL0,PVL0,PTL0,&
 & PUL9,PVL9,PTL9,PGFLL9,&
 & PUT1,PVT1,PTT1,&
 & PUSI,PVSI,PTSI,&
 & PUNLT95,PVNLT95,PTNLT95,&
 & PUL05,PVL05,PTL05,&
 & PUL95,PVL95,PTL95,PGFLL95,&
 & PUT15,PVT15,&
 & CDLOCK)  

#ifdef DOC
!**** *LATTEXTL* Semi-Lagrangian scheme.  (tangent-linear version)
!                Computation of the t and t-dt useful quantities
!                 at grid-points. Equations for tri-dimensional
!                 variables.

!     Purpose.
!     --------
!        * This subroutine computes the equation quantities to be
!          interpolated at each grid-point of the colocation grid.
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

!**   Interface.
!     ----------
!        *CALL* *LATTEXTL(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of work.
!          KPROF   - depth of work.
!          KFLEV   - number of layers.
!          KFLSA   - lower number of layer for arrays with extra-layers.
!          KFLEN   - upper number of layer for arrays with extra-layers.
!          KWLAG   - type of SL discretisation for momentum equation.
!          KTLAG   - type of SL discretisation for temperature equation.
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
!          PESGP   - (1 + uncentering factor).
!          PESGM   - (1 - uncentering factor).
!          PGAGT0L - semi-implicit term at time t for U-wind equation.
!          PGAGT0M - semi-implicit term at time t for V-wind equation.
!          PTOD0   - semi-implicit term at time t for temperature equation.
!          PSGRTL  - zonal component of the pressure force term
!                    (grad(phi)+RT grad(p)).
!          PSGRTM  - meridian component of the pressure force term.
!          PRCORI  - Coriolis parameter "f = 2 Omega sin(theta)".
!          POMVRL  - zonal component of "2 Omega vec a k".
!          POMVRM  - meridian component of "2 Omega vec a k".
!          PCMSLP0 - coefficient for Tanguay/Ritchie modification.
!          POROG   - surface orography.
!          POROGL  - zonal component of the surface orography gradient.
!          POROGM  - meridian component of the surface orography gradient.
!          PTSUR   - Reference surface temperature (standard atmosphere).
!          PRD     - Dry air constant.
!          PCORDIH - Values for the new thermodynamic eq. at half levels
!          PCORDIF - Values for the new thermodynamic eq. at full levels
!          PKAP    - "R/cp" on layers at t.
!          PVVEL   - "omega/prehyd" on layers a t.
!          PRDELP  - "1/(pressure depth of layers)" at t.
!          PEVEL   - "etadot (d prehyd/d eta)" on interlayers at t.
!          PUT0    - U-component of the wind on layers at t.
!          PVT0    - V-component of the wind on layers at t.
!          PTT0    - temperature on layers at t.
!          PGFL  - GFL on layers at t.
! ---------------------- trajectory variables -------------------------
!          PGAGT5L - semi-implicit term at time t for U-wind equation.
!          PGAGT5M - semi-implicit term at time t for V-wind equation.
!          PTOD5   - semi-implicit term at time t for temperature equation.
!          PSGRT5L - zonal component of the pressure force term.
!          PSGRT5M - meridian component of the pressure force term.
!          PKAP5   - "R/cp" on layers at t.
!          PVVEL5  - "omega/prehyd" on layers a t.
!          PRDELP5 - "1/(pressure depth of layers)" at t.
!          PEVEL5  - "etadot (d prehyd/d eta)" on interlayers at t.
!          PUT5    - U-component of the wind on layers at t.
!          PVT5    - V-component of the wind on layers at t.
!          PTT5    - temperature on layers at t.
!          PGFLT5  - GFL on layers at t.
! ---------------------------------------------------------------------

!        INPUT/OUTPUT:
!          PUNLT9  - nonlinear term in U-equn at t-dt.
!          PVNLT9  - nonlinear term in V-equn at t-dt.
!          PTNLT9  - nonlinear term in T-equn at t-dt.
!          PUL0    - second SL quantity to be
!                    interpolated (linearly) at O if KWLAG=3,
!                    for the U-wind equation.
!          PVL0    - second SL quantity to be
!                    interpolated (linearly) at O if KWLAG=3,
!                    for the V-wind equation.
!          PTL0    - second SL quantity to be
!                    interpolated (linearly) at O if KTLAG=3,
!                    for the temperature equation.
!          PUL9    - SL quantity to be interpolated at O for U-wind eqn.
!          PVL9    - SL quantity to be interpolated at O for V-wind eqn.
!          PTL9    - SL quantity to be interpolated at O for "T" equation.
!          PGFLL9  - SL quantity to be interpolated at O 
!          PUT1    - t+dt term and other final point terms for U-wind eqn.
!          PVT1    - t+dt term and other final point terms for V-wind eqn.
!          PTT1    - t+dt term and other final point terms for "T" eqn.
! ---------------------- trajectory variables -------------------------
!          PUNLT95 - nonlinear term in U-equn at t-dt.
!          PVNLT95 - nonlinear term in V-equn at t-dt.
!          PTNLT95 - nonlinear term in T-equn at t-dt.
!          PUL05   - second SL quantity to be
!                    interpolated (linearly) at O if KWLAG=3,
!                    for the U-wind equation.
!          PVL05   - second SL quantity to be
!                    interpolated (linearly) at O if KWLAG=3,
!                    for the V-wind equation.
!          PTL05   - second SL quantity to be
!                    interpolated (linearly) at O if KTLAG=3,
!                    for the temperature equation.
!          PUL95   - SL quantity to be interpolated at O for U-wind eqn.
!          PVL95   - SL quantity to be interpolated at O for V-wind eqn.
!          PTL95   - SL quantity to be interpolated at O for "T" equation.
!          PGFLL95 - SL quantity to be interpolated at O 
!          PUT15   - t+dt term and other final point terms for U-wind eqn.
!          PVT15   - t+dt term and other final point terms for V-wind eqn.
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

!        INPUT-TEST:
!          CDLOCK  - contains the name of the current subroutine;
!                    is used to check the number of dummy arguments.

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
!        Modified 2000-11 by A. Untch: vertical finite element scheme
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        A.Untch  June-2005: TL of Rayleigh friction
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCVER  , ONLY : LVERTFE
USE YOM_YGFL , ONLY : YGFL    ,YGFLC
USE YOMCT0   , ONLY : LRFRIC
USE YOMDYN   , ONLY : RKRF

IMPLICIT NONE

! * INPUT:
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLSA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KWLAG 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTLAG 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDTS2 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBDT(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXI 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTRSLTYPE 
LOGICAL           ,INTENT(IN)    :: LDTWOTL 
LOGICAL           ,INTENT(IN)    :: LDSETTLS 
LOGICAL           ,INTENT(IN)    :: LDADVF 
LOGICAL           ,INTENT(IN)    :: LD2TLFF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PESGP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PESGM 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGAGT0L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGAGT0M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTOD0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRTL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRTM(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORI(KPROMA) 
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
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL(KPROMA,KFLEV,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGAGT5L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGAGT5M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTOD5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRT5L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSGRT5M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAP5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVVEL5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVEL5(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLT5(KPROMA,KFLEV,YGFL%NDIM5) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUNLT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVNLT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTNLT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUL0(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVL0(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTL0(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLL9(KPROMA,KFLSA:KFLEN,YGFL%NUMFLDS_SL1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUSI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVSI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTSI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUNLT95(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVNLT95(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTNLT95(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUL05(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVL05(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTL05(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUL95(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVL95(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTL95(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFLL95(KPROMA,KFLSA:KFLEN,YGFL%NUMFLDS_SL1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT15(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT15(KPROMA,KFLEV) 
CHARACTER(LEN=8)  ,INTENT(IN)    :: CDLOCK 
! * INPUT/OUTPUT:
! * OUTPUT:
! * INPUT-TEST:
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
REAL(KIND=JPRB) :: ZMOY1U(KPROMA)
REAL(KIND=JPRB) :: ZMOYUNL(KPROMA)
REAL(KIND=JPRB) :: ZUNLT0(KPROMA)
REAL(KIND=JPRB) :: ZMOY1V(KPROMA)
REAL(KIND=JPRB) :: ZMOYVNL(KPROMA)
REAL(KIND=JPRB) :: ZVNLT0(KPROMA)
REAL(KIND=JPRB) :: ZMOY1T(KPROMA)
REAL(KIND=JPRB) :: ZWT0(KPROMA)
REAL(KIND=JPRB) :: ZMOYTNL(KPROMA)
REAL(KIND=JPRB) :: ZTNLT0(KPROMA)
REAL(KIND=JPRB) :: ZMOY1U5(KPROMA)
REAL(KIND=JPRB) :: ZMOYUNL5(KPROMA)
REAL(KIND=JPRB) :: ZUNLT5(KPROMA)
REAL(KIND=JPRB) :: ZMOY1V5(KPROMA)
REAL(KIND=JPRB) :: ZMOYVNL5(KPROMA)
REAL(KIND=JPRB) :: ZVNLT5(KPROMA)
REAL(KIND=JPRB) :: ZMOY1T5(KPROMA)
REAL(KIND=JPRB) :: ZWT5(KPROMA)
REAL(KIND=JPRB) :: ZMOYTNL5(KPROMA)
REAL(KIND=JPRB) :: ZTNLT5(KPROMA)
REAL(KIND=JPRB) :: ZUSI5(KPROMA)
REAL(KIND=JPRB) :: ZVSI5(KPROMA)
REAL(KIND=JPRB) :: ZTSI5(KPROMA)

INTEGER(KIND=JPIM) :: JLEV,JGFL

REAL(KIND=JPRB) :: ZCMSLP, ZXIGM, ZXIGP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('LATTEXTL',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'LATTEXTL') CALL ABOR1('LATTEXTL: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

ZCMSLP=PCMSLP0/(PRD*PTSUR)
IF (KSTEP <= 0) THEN
  ZXIGM=(1.0_JPRB-PXI)
  ZXIGP=(1.0_JPRB+PXI)
ELSE
  ZXIGM=(1.0_JPRB+PXI)
  ZXIGP=(1.0_JPRB+PXI)
ENDIF

!*       1.   Momentum equation. 

IF (LDTWOTL) THEN

  DO JLEV=1,KFLEV

    IF (KTRSLTYPE == 1) THEN    ! recompute trajectory 
      ZUSI5(KSTART:KPROF)=PBT*PGAGT5L(KSTART:KPROF,JLEV)
      IF (LDADVF) THEN
        ZMOY1U5(KSTART:KPROF) = -PDTS2*PSGRT5L(KSTART:KPROF,JLEV)
      ELSE
        ZMOY1U5(KSTART:KPROF)=PDTS2*&
         & (PRCORI(KSTART:KPROF)*PVT5(KSTART:KPROF,JLEV)&
         & -PSGRT5L(KSTART:KPROF,JLEV))  
      ENDIF
      IF (LRFRIC) THEN
        ZMOY1U5(KSTART:KPROF)=ZMOY1U5(KSTART:KPROF)-PDTS2*RKRF(JLEV)*PUT5(KSTART:KPROF,JLEV)
      ENDIF
      IF (KSTEP <= 0) THEN
        ZMOYUNL5(KSTART:KPROF)=ZMOY1U5(KSTART:KPROF)+ZUSI5(KSTART:KPROF)
        ZUNLT5(KSTART:KPROF)=ZMOY1U5(KSTART:KPROF)+ZUSI5(KSTART:KPROF)
      ELSE
        IF (PXI > 0.0_JPRB) THEN
          IF (LDSETTLS) THEN
            ZMOYUNL5(KSTART:KPROF)=2.0_JPRB*(ZMOY1U5(KSTART:KPROF)&
             & +(1.0_JPRB+PXI)*ZUSI5(KSTART:KPROF))&
             & -PUNLT95(KSTART:KPROF,JLEV)  
            ZUNLT5(KSTART:KPROF)=ZMOY1U5(KSTART:KPROF)&
             & +(1.0_JPRB+PXI)*ZUSI5(KSTART:KPROF)  
          ELSE
            ZMOYUNL5(KSTART:KPROF)=1.5_JPRB*(ZMOY1U5(KSTART:KPROF)&
             & +(1.0_JPRB+PXI)*ZUSI5(KSTART:KPROF))&
             & -0.5_JPRB*PUNLT95(KSTART:KPROF,JLEV)  
          ENDIF
        ELSE
          IF (LDSETTLS) THEN
            ZMOYUNL5(KSTART:KPROF)=(1.0_JPRB+PESGM)&
             & *(ZMOY1U5(KSTART:KPROF)+ZUSI5(KSTART:KPROF))&
             & -PUNLT95(KSTART:KPROF,JLEV)  
            ZUNLT5(KSTART:KPROF)=ZMOY1U5(KSTART:KPROF)+ZUSI5(KSTART:KPROF)
          ELSE
            ZMOYUNL5(KSTART:KPROF)=&
             & 1.5_JPRB*(ZMOY1U5(KSTART:KPROF)+ZUSI5(KSTART:KPROF))&
             & -0.5_JPRB*PUNLT95(KSTART:KPROF,JLEV)  
          ENDIF
        ENDIF
      ENDIF
      IF (PXI > 0.0_JPRB) THEN
        PUNLT95(KSTART:KPROF,JLEV)=ZMOY1U5(KSTART:KPROF)&
         & +(1.0_JPRB+PXI)*ZUSI5(KSTART:KPROF)  
      ELSE
        PUNLT95(KSTART:KPROF,JLEV)=&
         & ZMOY1U5(KSTART:KPROF)+ZUSI5(KSTART:KPROF)  
      ENDIF
    ENDIF

    PUSI(KSTART:KPROF,JLEV)=PBT*PGAGT0L(KSTART:KPROF,JLEV)
    IF (LDADVF) THEN
      ZMOY1U(KSTART:KPROF) = -PDTS2*PSGRTL(KSTART:KPROF,JLEV)
    ELSE
      ZMOY1U(KSTART:KPROF)=PDTS2*&
       & (PRCORI(KSTART:KPROF)*PVT0(KSTART:KPROF,JLEV)&
       & -PSGRTL(KSTART:KPROF,JLEV))  
    ENDIF
    IF (LRFRIC) THEN
      ZMOY1U(KSTART:KPROF)=ZMOY1U(KSTART:KPROF)-PDTS2*RKRF(JLEV)*PUT0(KSTART:KPROF,JLEV)
    ENDIF
    IF (KSTEP <= 0) THEN
      ZMOYUNL(KSTART:KPROF)=ZMOY1U(KSTART:KPROF)+PUSI(KSTART:KPROF,JLEV)
      ZUNLT0(KSTART:KPROF)=ZMOY1U(KSTART:KPROF)+PUSI(KSTART:KPROF,JLEV)
    ELSE
      IF (PXI > 0.0_JPRB) THEN
        IF (LDSETTLS) THEN
          ZMOYUNL(KSTART:KPROF)=2.0_JPRB*(ZMOY1U(KSTART:KPROF)&
           & +(1.0_JPRB+PXI)*PUSI(KSTART:KPROF,JLEV))&
           & -PUNLT9(KSTART:KPROF,JLEV)  
          ZUNLT0(KSTART:KPROF)=ZMOY1U(KSTART:KPROF)&
           & +(1.0_JPRB+PXI)*PUSI(KSTART:KPROF,JLEV)  
        ELSE
          ZMOYUNL(KSTART:KPROF)=1.5_JPRB*(ZMOY1U(KSTART:KPROF)&
           & +(1.0_JPRB+PXI)*PUSI(KSTART:KPROF,JLEV))&
           & -0.5_JPRB*PUNLT9(KSTART:KPROF,JLEV)  
        ENDIF
      ELSE
        IF (LDSETTLS) THEN
          ZMOYUNL(KSTART:KPROF)=(1.0_JPRB+PESGM)&
           & *(ZMOY1U(KSTART:KPROF)+PUSI(KSTART:KPROF,JLEV))&
           & -PUNLT9(KSTART:KPROF,JLEV)  
          ZUNLT0(KSTART:KPROF)=ZMOY1U(KSTART:KPROF)+PUSI(KSTART:KPROF,JLEV)
        ELSE
          ZMOYUNL(KSTART:KPROF)=&
           & 1.5_JPRB*(ZMOY1U(KSTART:KPROF)+PUSI(KSTART:KPROF,JLEV))&
           & -0.5_JPRB*PUNLT9(KSTART:KPROF,JLEV)  
        ENDIF
      ENDIF
    ENDIF
    IF (PXI > 0.0_JPRB) THEN
      PUNLT9(KSTART:KPROF,JLEV)=ZMOY1U(KSTART:KPROF)&
       & +(1.0_JPRB+PXI)*PUSI(KSTART:KPROF,JLEV)  
    ELSE
      PUNLT9(KSTART:KPROF,JLEV)=ZMOY1U(KSTART:KPROF)+PUSI(KSTART:KPROF,JLEV)
    ENDIF

    IF (KWLAG == 2) THEN     !! T/L NOT YET DONE !!

    ELSEIF (KWLAG == 3) THEN
      IF (KTRSLTYPE == 1) THEN   ! recompute trajectory
        IF (PXI > 0.0_JPRB) THEN
          IF (LDSETTLS) THEN
            PUL05(KSTART:KPROF,JLEV)=PUL05(KSTART:KPROF,JLEV)&
             & +ZMOYUNL5(KSTART:KPROF)-ZXIGM*ZUSI5(KSTART:KPROF)  
            IF (LD2TLFF) THEN
              PUT15(KSTART:KPROF,JLEV)=PUT15(KSTART:KPROF,JLEV)&
               & +ZUNLT5(KSTART:KPROF)-ZXIGP*ZUSI5(KSTART:KPROF)  
            ENDIF
          ELSE
            PUL05(KSTART:KPROF,JLEV)=PUL05(KSTART:KPROF,JLEV)&
             & +ZMOYUNL5(KSTART:KPROF)-ZXIGM*ZUSI5(KSTART:KPROF)  
            IF (LD2TLFF) THEN
              PUT15(KSTART:KPROF,JLEV)=PUT15(KSTART:KPROF,JLEV)&
               & +ZMOYUNL5(KSTART:KPROF)-ZXIGP*ZUSI5(KSTART:KPROF)  
            ENDIF
          ENDIF
        ELSE
          IF (LDSETTLS) THEN
            PUL05(KSTART:KPROF,JLEV)=PUL05(KSTART:KPROF,JLEV)&
             & +ZMOYUNL5(KSTART:KPROF)-PESGM*ZUSI5(KSTART:KPROF)  
            IF (LD2TLFF) THEN
              PUT15(KSTART:KPROF,JLEV)=PUT15(KSTART:KPROF,JLEV)&
               & +PESGP*ZUNLT5(KSTART:KPROF)&
               & -PESGP*ZUSI5(KSTART:KPROF)  
            ENDIF
          ELSE
            PUL05(KSTART:KPROF,JLEV)=PUL05(KSTART:KPROF,JLEV)&
             & +PESGM*ZMOYUNL5(KSTART:KPROF)&
             & -PESGM*ZUSI5(KSTART:KPROF)  
            IF (LD2TLFF) THEN
              PUT15(KSTART:KPROF,JLEV)=PUT15(KSTART:KPROF,JLEV)&
               & +PESGP*ZMOYUNL5(KSTART:KPROF)&
               & -PESGP*ZUSI5(KSTART:KPROF)  
            ENDIF
          ENDIF
        ENDIF
        PUL95(KSTART:KPROF,JLEV)=&
         & PUL95(KSTART:KPROF,JLEV)+PUT5(KSTART:KPROF,JLEV)  
      ENDIF
      IF (PXI > 0.0_JPRB) THEN
        IF (LDSETTLS) THEN
          PUL0(KSTART:KPROF,JLEV)=PUL0(KSTART:KPROF,JLEV)&
           & +ZMOYUNL(KSTART:KPROF)-ZXIGM*PUSI(KSTART:KPROF,JLEV)  
          PUT1(KSTART:KPROF,JLEV)=PUT1(KSTART:KPROF,JLEV)&
           & +ZUNLT0(KSTART:KPROF)-ZXIGP*PUSI(KSTART:KPROF,JLEV)  
        ELSE
          PUL0(KSTART:KPROF,JLEV)=PUL0(KSTART:KPROF,JLEV)&
           & +ZMOYUNL(KSTART:KPROF)-ZXIGM*PUSI(KSTART:KPROF,JLEV)  
          PUT1(KSTART:KPROF,JLEV)=PUT1(KSTART:KPROF,JLEV)&
           & +ZMOYUNL(KSTART:KPROF)-ZXIGP*PUSI(KSTART:KPROF,JLEV)  
        ENDIF
        PUSI(KSTART:KPROF,JLEV)=ZXIGP*PUSI(KSTART:KPROF,JLEV)
      ELSE
        IF (LDSETTLS) THEN
          PUL0(KSTART:KPROF,JLEV)=PUL0(KSTART:KPROF,JLEV)&
           & +ZMOYUNL(KSTART:KPROF)-PESGM*PUSI(KSTART:KPROF,JLEV)  
          PUT1(KSTART:KPROF,JLEV)=PUT1(KSTART:KPROF,JLEV)&
           & +PESGP*ZUNLT0(KSTART:KPROF)&
           & -PESGP*PUSI(KSTART:KPROF,JLEV)  
        ELSE
          PUL0(KSTART:KPROF,JLEV)=PUL0(KSTART:KPROF,JLEV)&
           & +PESGM*ZMOYUNL(KSTART:KPROF)&
           & -PESGM*PUSI(KSTART:KPROF,JLEV)  
          PUT1(KSTART:KPROF,JLEV)=PUT1(KSTART:KPROF,JLEV)&
           & +PESGP*ZMOYUNL(KSTART:KPROF)&
           & -PESGP*PUSI(KSTART:KPROF,JLEV)  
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
         & (PRCORI(KSTART:KPROF)*PUT5(KSTART:KPROF,JLEV)&
         & +PSGRT5M(KSTART:KPROF,JLEV))  
      ENDIF
      IF (KSTEP <= 0) THEN
        ZMOYVNL5(KSTART:KPROF)=ZMOY1V5(KSTART:KPROF)+ZVSI5(KSTART:KPROF)
        ZVNLT5(KSTART:KPROF)=ZMOY1V5(KSTART:KPROF)+ZVSI5(KSTART:KPROF)
      ELSE
        IF (PXI > 0.0_JPRB) THEN
          IF (LDSETTLS) THEN
            ZMOYVNL5(KSTART:KPROF)=2.0_JPRB*(ZMOY1V5(KSTART:KPROF)&
             & +(1.0_JPRB+PXI)*ZVSI5(KSTART:KPROF))&
             & -PVNLT95(KSTART:KPROF,JLEV)  
            ZVNLT5(KSTART:KPROF)=ZMOY1V5(KSTART:KPROF)&
             & +(1.0_JPRB+PXI)*ZVSI5(KSTART:KPROF)  
          ELSE
            ZMOYVNL5(KSTART:KPROF)=1.5_JPRB*(ZMOY1V5(KSTART:KPROF)&
             & +(1.0_JPRB+PXI)*ZVSI5(KSTART:KPROF))&
             & -0.5_JPRB*PVNLT95(KSTART:KPROF,JLEV)  
          ENDIF
        ELSE
          IF (LDSETTLS) THEN
            ZMOYVNL5(KSTART:KPROF)=(1.0_JPRB+PESGM)&
             & *(ZMOY1V5(KSTART:KPROF)+ZVSI5(KSTART:KPROF))&
             & -PVNLT95(KSTART:KPROF,JLEV)  
            ZVNLT5(KSTART:KPROF)=ZMOY1V5(KSTART:KPROF)+ZVSI5(KSTART:KPROF)
          ELSE
            ZMOYVNL5(KSTART:KPROF)=1.5_JPRB &
             & *(ZMOY1V5(KSTART:KPROF)+ZVSI5(KSTART:KPROF))&
             & -0.5_JPRB*PVNLT95(KSTART:KPROF,JLEV)  
          ENDIF
        ENDIF
      ENDIF
      IF (PXI > 0.0_JPRB) THEN
        PVNLT95(KSTART:KPROF,JLEV)=ZMOY1V5(KSTART:KPROF)&
         & +(1.0_JPRB+PXI)*ZVSI5(KSTART:KPROF)  
      ELSE
        PVNLT95(KSTART:KPROF,JLEV)=&
         & ZMOY1V5(KSTART:KPROF)+ZVSI5(KSTART:KPROF)  
      ENDIF
    ENDIF

    PVSI(KSTART:KPROF,JLEV)=PBT*PGAGT0M(KSTART:KPROF,JLEV)
    IF (LDADVF) THEN
      ZMOY1V(KSTART:KPROF) = -PDTS2*PSGRTM(KSTART:KPROF,JLEV)
    ELSE
      ZMOY1V(KSTART:KPROF)=-PDTS2*&
       & (PRCORI(KSTART:KPROF)*PUT0(KSTART:KPROF,JLEV)&
       & +PSGRTM(KSTART:KPROF,JLEV))  
    ENDIF
    IF (KSTEP <= 0) THEN
      ZMOYVNL(KSTART:KPROF)=ZMOY1V(KSTART:KPROF)+PVSI(KSTART:KPROF,JLEV)
      ZVNLT0(KSTART:KPROF)=ZMOY1V(KSTART:KPROF)+PVSI(KSTART:KPROF,JLEV)
    ELSE
      IF (PXI > 0.0_JPRB) THEN
        IF (LDSETTLS) THEN
          ZMOYVNL(KSTART:KPROF)=2.0_JPRB*(ZMOY1V(KSTART:KPROF)&
           & +(1.0_JPRB+PXI)*PVSI(KSTART:KPROF,JLEV))&
           & -PVNLT9(KSTART:KPROF,JLEV)  
          ZVNLT0(KSTART:KPROF)=ZMOY1V(KSTART:KPROF)&
           & +(1.0_JPRB+PXI)*PVSI(KSTART:KPROF,JLEV)  
        ELSE
          ZMOYVNL(KSTART:KPROF)=1.5_JPRB*(ZMOY1V(KSTART:KPROF)&
           & +(1.0_JPRB+PXI)*PVSI(KSTART:KPROF,JLEV))&
           & -0.5_JPRB*PVNLT9(KSTART:KPROF,JLEV)  
        ENDIF
      ELSE
        IF (LDSETTLS) THEN
          ZMOYVNL(KSTART:KPROF)=(1.0_JPRB+PESGM)&
           & *(ZMOY1V(KSTART:KPROF)+PVSI(KSTART:KPROF,JLEV))&
           & -PVNLT9(KSTART:KPROF,JLEV)  
          ZVNLT0(KSTART:KPROF)=ZMOY1V(KSTART:KPROF)+PVSI(KSTART:KPROF,JLEV)
        ELSE
          ZMOYVNL(KSTART:KPROF)=1.5_JPRB &
           & *(ZMOY1V(KSTART:KPROF)+PVSI(KSTART:KPROF,JLEV))&
           & -0.5_JPRB*PVNLT9(KSTART:KPROF,JLEV)  
        ENDIF
      ENDIF
    ENDIF
    IF (PXI > 0.0_JPRB) THEN
      PVNLT9(KSTART:KPROF,JLEV)=ZMOY1V(KSTART:KPROF)&
       & +(1.0_JPRB+PXI)*PVSI(KSTART:KPROF,JLEV)  
    ELSE
      PVNLT9(KSTART:KPROF,JLEV)=ZMOY1V(KSTART:KPROF)+PVSI(KSTART:KPROF,JLEV)
    ENDIF

    IF (KWLAG == 2) THEN      !! T/L NOT YET DONE !!

    ELSEIF (KWLAG == 3) THEN
      IF (KTRSLTYPE == 1) THEN   ! recompute trajectory
        IF (PXI > 0.0_JPRB) THEN
          IF (LDSETTLS) THEN
            PVL05(KSTART:KPROF,JLEV)=PVL05(KSTART:KPROF,JLEV)&
             & +ZMOYVNL5(KSTART:KPROF)-ZXIGM*ZVSI5(KSTART:KPROF)  
            IF (LD2TLFF) THEN
              PVT15(KSTART:KPROF,JLEV)=PVT15(KSTART:KPROF,JLEV)&
               & +ZVNLT5(KSTART:KPROF)-ZXIGP*ZVSI5(KSTART:KPROF)  
            ENDIF
          ELSE
            PVL05(KSTART:KPROF,JLEV)=PVL05(KSTART:KPROF,JLEV)&
             & +ZMOYVNL5(KSTART:KPROF)-ZXIGM*ZVSI5(KSTART:KPROF)  
            IF (LD2TLFF) THEN
              PVT15(KSTART:KPROF,JLEV)=PVT15(KSTART:KPROF,JLEV)&
               & +ZMOYVNL5(KSTART:KPROF)-ZXIGP*ZVSI5(KSTART:KPROF)  
            ENDIF
          ENDIF
        ELSE
          IF (LDSETTLS) THEN
            PVL05(KSTART:KPROF,JLEV)=PVL05(KSTART:KPROF,JLEV)&
             & +ZMOYVNL5(KSTART:KPROF)-PESGM*ZVSI5(KSTART:KPROF)  
            IF (LD2TLFF) THEN
              PVT15(KSTART:KPROF,JLEV)=PVT15(KSTART:KPROF,JLEV)&
               & +PESGP*ZVNLT5(KSTART:KPROF)&
               & -PESGP*ZVSI5(KSTART:KPROF)  
            ENDIF
          ELSE
            PVL05(KSTART:KPROF,JLEV)=PVL05(KSTART:KPROF,JLEV)&
             & +PESGM*ZMOYVNL5(KSTART:KPROF)&
             & -PESGM*ZVSI5(KSTART:KPROF)  
            IF (LD2TLFF) THEN
              PVT15(KSTART:KPROF,JLEV)=PVT15(KSTART:KPROF,JLEV)&
               & +PESGP*ZMOYVNL5(KSTART:KPROF)&
               & -PESGP*ZVSI5(KSTART:KPROF)  
            ENDIF
          ENDIF
        ENDIF
        PVL95(KSTART:KPROF,JLEV)=&
         & PVL95(KSTART:KPROF,JLEV)+PVT5(KSTART:KPROF,JLEV)  
      ENDIF
      IF (PXI > 0.0_JPRB) THEN
        IF (LDSETTLS) THEN
          PVL0(KSTART:KPROF,JLEV)=PVL0(KSTART:KPROF,JLEV)&
           & +ZMOYVNL(KSTART:KPROF)-ZXIGM*PVSI(KSTART:KPROF,JLEV)  
          PVT1(KSTART:KPROF,JLEV)=PVT1(KSTART:KPROF,JLEV)&
           & +ZVNLT0(KSTART:KPROF)-ZXIGP*PVSI(KSTART:KPROF,JLEV)  
        ELSE
          PVL0(KSTART:KPROF,JLEV)=PVL0(KSTART:KPROF,JLEV)&
           & +ZMOYVNL(KSTART:KPROF)-ZXIGM*PVSI(KSTART:KPROF,JLEV)  
          PVT1(KSTART:KPROF,JLEV)=PVT1(KSTART:KPROF,JLEV)&
           & +ZMOYVNL(KSTART:KPROF)-ZXIGP*PVSI(KSTART:KPROF,JLEV)  
        ENDIF
        PVSI(KSTART:KPROF,JLEV)=ZXIGP*PVSI(KSTART:KPROF,JLEV)
      ELSE
        IF (LDSETTLS) THEN
          PVL0(KSTART:KPROF,JLEV)=PVL0(KSTART:KPROF,JLEV)&
           & +ZMOYVNL(KSTART:KPROF)-PESGM*PVSI(KSTART:KPROF,JLEV)  
          PVT1(KSTART:KPROF,JLEV)=PVT1(KSTART:KPROF,JLEV)&
           & +PESGP*ZVNLT0(KSTART:KPROF)&
           & -PESGP*PVSI(KSTART:KPROF,JLEV)  
        ELSE
          PVL0(KSTART:KPROF,JLEV)=PVL0(KSTART:KPROF,JLEV)&
           & +PESGM*ZMOYVNL(KSTART:KPROF)&
           & -PESGM*PVSI(KSTART:KPROF,JLEV)  
          PVT1(KSTART:KPROF,JLEV)=PVT1(KSTART:KPROF,JLEV)&
           & +PESGP*ZMOYVNL(KSTART:KPROF)&
           & -PESGP*PVSI(KSTART:KPROF,JLEV)  
        ENDIF
        PVSI(KSTART:KPROF,JLEV)=PESGP*PVSI(KSTART:KPROF,JLEV)
      ENDIF
      PVL9(KSTART:KPROF,JLEV)=PVL9(KSTART:KPROF,JLEV)+PVT0(KSTART:KPROF,JLEV)
    ENDIF

  ENDDO

ELSE         !!! T/L OF THREE-TIME-LEVEL SCHEME NOT DONE !!!

ENDIF

IF(LD2TLFF.AND.LDADVF.AND.(KTRSLTYPE == 1)) THEN
  DO JLEV=1,KFLEV
    PUT15(KSTART:KPROF,JLEV)=PUT15(KSTART:KPROF,JLEV)-POMVRL(KSTART:KPROF)
    PVT15(KSTART:KPROF,JLEV)=PVT15(KSTART:KPROF,JLEV)-POMVRM(KSTART:KPROF)
  ENDDO
ENDIF

!*       2.   Temperature equation.

IF (LDTWOTL) THEN

  DO JLEV=1,KFLEV

    IF (KTRSLTYPE == 1) THEN   ! recompute trajectory
      ZTSI5(KSTART:KPROF)=PBDT(KSTART:KPROF)*PTOD5(KSTART:KPROF,JLEV)
      IF(LVERTFE) THEN
        ZWT5(KSTART:KPROF)=PEVEL5(KSTART:KPROF,JLEV)*PRDELP5(KSTART:KPROF,JLEV)
      ELSE
        ZWT5(KSTART:KPROF)=0.5_JPRB*(PEVEL5(KSTART:KPROF,JLEV)&
         & +PEVEL5(KSTART:KPROF,JLEV-1))*PRDELP5(KSTART:KPROF,JLEV)  
      ENDIF
      ZMOY1T5(KSTART:KPROF)=&
       & PDTS2*PKAP5(KSTART:KPROF,JLEV)*PTT5(KSTART:KPROF,JLEV)&
       & *PVVEL5(KSTART:KPROF,JLEV)&
       & +PDTS2*ZCMSLP*PCORDIF(JLEV)&
       & *PUT5(KSTART:KPROF,JLEV)*POROGL(KSTART:KPROF)&
       & +PDTS2*ZCMSLP*PCORDIF(JLEV)&
       & *PVT5(KSTART:KPROF,JLEV)*POROGM(KSTART:KPROF)    &
       & +PDTS2*ZCMSLP*(PCORDIH(JLEV)-PCORDIH(JLEV-1))&
       & *ZWT5(KSTART:KPROF)*POROG(KSTART:KPROF)  
      IF (KSTEP <= 0) THEN
        ZMOYTNL5(KSTART:KPROF)=ZMOY1T5(KSTART:KPROF)+ZTSI5(KSTART:KPROF)
        ZTNLT5(KSTART:KPROF)=ZMOY1T5(KSTART:KPROF)+ZTSI5(KSTART:KPROF)
      ELSE
        IF (PXI > 0.0_JPRB) THEN
          IF (LDSETTLS) THEN
            ZMOYTNL5(KSTART:KPROF)=2.0_JPRB*(ZMOY1T5(KSTART:KPROF)&
             & +(1.0_JPRB+PXI)*ZTSI5(KSTART:KPROF))&
             & -PTNLT95(KSTART:KPROF,JLEV)  
            ZTNLT5(KSTART:KPROF)=ZMOY1T5(KSTART:KPROF)&
             & +(1.0_JPRB+PXI)*ZTSI5(KSTART:KPROF)  
          ELSE
            ZMOYTNL5(KSTART:KPROF)=1.5_JPRB*(ZMOY1T5(KSTART:KPROF)&
             & +(1.0_JPRB+PXI)*ZTSI5(KSTART:KPROF))&
             & -0.5_JPRB*PTNLT95(KSTART:KPROF,JLEV)  
          ENDIF
        ELSE
          IF (LDSETTLS) THEN
            ZMOYTNL5(KSTART:KPROF)=(1.0_JPRB+PESGM)&
             & *(ZMOY1T5(KSTART:KPROF)+ZTSI5(KSTART:KPROF))&
             & -PTNLT95(KSTART:KPROF,JLEV)  
            ZTNLT5(KSTART:KPROF)=ZMOY1T5(KSTART:KPROF)+ZTSI5(KSTART:KPROF)
          ELSE
            ZMOYTNL5(KSTART:KPROF)=&
             & 1.5_JPRB*(ZMOY1T5(KSTART:KPROF)+ZTSI5(KSTART:KPROF))&
             & -0.5_JPRB*PTNLT95(KSTART:KPROF,JLEV)  
          ENDIF
        ENDIF
      ENDIF
      IF (PXI > 0.0_JPRB) THEN
        PTNLT95(KSTART:KPROF,JLEV)=ZMOY1T5(KSTART:KPROF)&
         & +(1.0_JPRB+PXI)*ZTSI5(KSTART:KPROF)  
      ELSE
        PTNLT95(KSTART:KPROF,JLEV)=&
         & ZMOY1T5(KSTART:KPROF)+ZTSI5(KSTART:KPROF)  
      ENDIF
    ENDIF

    PTSI(KSTART:KPROF,JLEV)=PBDT(KSTART:KPROF)*PTOD0(KSTART:KPROF,JLEV)
    IF(LVERTFE) THEN
      ZWT5(KSTART:KPROF)=PEVEL5(KSTART:KPROF,JLEV)
      ZWT0(KSTART:KPROF)=PEVEL(KSTART:KPROF,JLEV)
    ELSE
      ZWT5(KSTART:KPROF)=0.5_JPRB*(PEVEL5(KSTART:KPROF,JLEV)&
       & +PEVEL5(KSTART:KPROF,JLEV-1))  
      ZWT0(KSTART:KPROF)=0.5_JPRB*(PEVEL(KSTART:KPROF,JLEV)&
       & +PEVEL(KSTART:KPROF,JLEV-1))  
    ENDIF
    ZMOY1T(KSTART:KPROF)=&
     & PDTS2*(PKAP(KSTART:KPROF,JLEV)*PTT5(KSTART:KPROF,JLEV)&
     & *PVVEL5(KSTART:KPROF,JLEV)&
     & +PKAP5(KSTART:KPROF,JLEV)*PTT0(KSTART:KPROF,JLEV)&
     & *PVVEL5(KSTART:KPROF,JLEV)&
     & +PKAP5(KSTART:KPROF,JLEV)*PTT5(KSTART:KPROF,JLEV)&
     & *PVVEL(KSTART:KPROF,JLEV))&
     & +PDTS2*ZCMSLP*PCORDIF(JLEV)&
     & *PUT0(KSTART:KPROF,JLEV)*POROGL(KSTART:KPROF)&
     & +PDTS2*ZCMSLP*PCORDIF(JLEV)&
     & *PVT0(KSTART:KPROF,JLEV)*POROGM(KSTART:KPROF)    &
     & +PDTS2*ZCMSLP*(PCORDIH(JLEV)-PCORDIH(JLEV-1))&
     & *( ZWT0(KSTART:KPROF)*PRDELP5(KSTART:KPROF,JLEV)&
     & +ZWT5(KSTART:KPROF)*PRDELP (KSTART:KPROF,JLEV) )&
     & *POROG(KSTART:KPROF)  
    IF (KSTEP <= 0) THEN
      ZMOYTNL(KSTART:KPROF)=ZMOY1T(KSTART:KPROF)+PTSI(KSTART:KPROF,JLEV)
      ZTNLT0(KSTART:KPROF)=ZMOY1T(KSTART:KPROF)+PTSI(KSTART:KPROF,JLEV)
    ELSE
      IF (PXI > 0.0_JPRB) THEN
        IF (LDSETTLS) THEN
          ZMOYTNL(KSTART:KPROF)=2.0_JPRB*(ZMOY1T(KSTART:KPROF)&
           & +(1.0_JPRB+PXI)*PTSI(KSTART:KPROF,JLEV))&
           & -PTNLT9(KSTART:KPROF,JLEV)  
          ZTNLT0(KSTART:KPROF)=ZMOY1T(KSTART:KPROF)&
           & +(1.0_JPRB+PXI)*PTSI(KSTART:KPROF,JLEV)  
        ELSE
          ZMOYTNL(KSTART:KPROF)=1.5_JPRB*(ZMOY1T(KSTART:KPROF)&
           & +(1.0_JPRB+PXI)*PTSI(KSTART:KPROF,JLEV))&
           & -0.5_JPRB*PTNLT9(KSTART:KPROF,JLEV)  
        ENDIF
      ELSE
        IF (LDSETTLS) THEN
          ZMOYTNL(KSTART:KPROF)=(1.0_JPRB+PESGM)&
           & *(ZMOY1T(KSTART:KPROF)+PTSI(KSTART:KPROF,JLEV))&
           & -PTNLT9(KSTART:KPROF,JLEV)  
          ZTNLT0(KSTART:KPROF)=ZMOY1T(KSTART:KPROF)+PTSI(KSTART:KPROF,JLEV)
        ELSE
          ZMOYTNL(KSTART:KPROF)=&
           & 1.5_JPRB*(ZMOY1T(KSTART:KPROF)+PTSI(KSTART:KPROF,JLEV))&
           & -0.5_JPRB*PTNLT9(KSTART:KPROF,JLEV)  
        ENDIF
      ENDIF
    ENDIF
    IF (PXI > 0.0_JPRB) THEN
      PTNLT9(KSTART:KPROF,JLEV)=ZMOY1T(KSTART:KPROF)&
       & +(1.0_JPRB+PXI)*PTSI(KSTART:KPROF,JLEV)  
    ELSE
      PTNLT9(KSTART:KPROF,JLEV)=ZMOY1T(KSTART:KPROF)+PTSI(KSTART:KPROF,JLEV)
    ENDIF

    IF (KTLAG == 2) THEN      !! T/L NOT YET DONE !!

    ELSEIF (KTLAG == 3) THEN
      IF (KTRSLTYPE == 1) THEN
        IF (PXI > 0.0_JPRB) THEN
          IF (LDSETTLS) THEN
            PTL05(KSTART:KPROF,JLEV)=PTL05(KSTART:KPROF,JLEV)&
             & +ZMOYTNL5(KSTART:KPROF)-ZXIGM*ZTSI5(KSTART:KPROF)  
          ELSE
            PTL05(KSTART:KPROF,JLEV)=PTL05(KSTART:KPROF,JLEV)&
             & +ZMOYTNL5(KSTART:KPROF)-ZXIGM*ZTSI5(KSTART:KPROF)  
          ENDIF
        ELSE
          IF (LDSETTLS) THEN
            PTL05(KSTART:KPROF,JLEV)=PTL05(KSTART:KPROF,JLEV)&
             & +ZMOYTNL5(KSTART:KPROF)-PESGM*ZTSI5(KSTART:KPROF)  
          ELSE
            PTL05(KSTART:KPROF,JLEV)=PTL05(KSTART:KPROF,JLEV)&
             & +PESGM*ZMOYTNL5(KSTART:KPROF)&
             & -PESGM*ZTSI5(KSTART:KPROF)  
          ENDIF
        ENDIF
        PTL95(KSTART:KPROF,JLEV)=&
         & PTL95(KSTART:KPROF,JLEV)+PTT5(KSTART:KPROF,JLEV)  
      ENDIF
      IF (PXI > 0.0_JPRB) THEN
        IF (LDSETTLS) THEN
          PTL0(KSTART:KPROF,JLEV)=PTL0(KSTART:KPROF,JLEV)&
           & +ZMOYTNL(KSTART:KPROF)-ZXIGM*PTSI(KSTART:KPROF,JLEV)  
          PTT1(KSTART:KPROF,JLEV)=PTT1(KSTART:KPROF,JLEV)&
           & +ZTNLT0(KSTART:KPROF)-ZXIGP*PTSI(KSTART:KPROF,JLEV)  
        ELSE
          PTL0(KSTART:KPROF,JLEV)=PTL0(KSTART:KPROF,JLEV)&
           & +ZMOYTNL(KSTART:KPROF)-ZXIGM*PTSI(KSTART:KPROF,JLEV)  
          PTT1(KSTART:KPROF,JLEV)=PTT1(KSTART:KPROF,JLEV)&
           & +ZMOYTNL(KSTART:KPROF)-ZXIGP*PTSI(KSTART:KPROF,JLEV)  
        ENDIF
        PTSI(KSTART:KPROF,JLEV)=ZXIGP*PTSI(KSTART:KPROF,JLEV)
      ELSE
        IF (LDSETTLS) THEN
          PTL0(KSTART:KPROF,JLEV)=PTL0(KSTART:KPROF,JLEV)&
           & +ZMOYTNL(KSTART:KPROF)-PESGM*PTSI(KSTART:KPROF,JLEV)  
          PTT1(KSTART:KPROF,JLEV)=PTT1(KSTART:KPROF,JLEV)&
           & +PESGP*ZTNLT0(KSTART:KPROF)&
           & -PESGP*PTSI(KSTART:KPROF,JLEV)  
        ELSE
          PTL0(KSTART:KPROF,JLEV)=PTL0(KSTART:KPROF,JLEV)&
           & +PESGM*ZMOYTNL(KSTART:KPROF)&
           & -PESGM*PTSI(KSTART:KPROF,JLEV)  
          PTT1(KSTART:KPROF,JLEV)=PTT1(KSTART:KPROF,JLEV)&
           & +PESGP*ZMOYTNL(KSTART:KPROF)&
           & -PESGP*PTSI(KSTART:KPROF,JLEV)  
        ENDIF
        PTSI(KSTART:KPROF,JLEV)=PESGP*PTSI(KSTART:KPROF,JLEV)
      ENDIF
      PTL9(KSTART:KPROF,JLEV)=PTL9(KSTART:KPROF,JLEV)+PTT0(KSTART:KPROF,JLEV)
    ENDIF
    IF (KTRSLTYPE == 1) THEN
      PTL95(KSTART:KPROF,JLEV)=PTL95(KSTART:KPROF,JLEV)&
       & +PCORDIF(JLEV)*ZCMSLP*POROG(KSTART:KPROF)  
    ENDIF

  ENDDO

ELSE         !!! T/L OF THREE-TIME-LEVEL SCHEME NOT DONE !!!

ENDIF

!*       3.   Other thermodynamic equations: 
!             - Moisture equation.
!             - Prognostic ozone equation.
!             - Liquid water, ice and cloudiness equations (TL not yet coded).

IF (LDTWOTL) THEN

  IF (KTRSLTYPE == 1) THEN
    DO JGFL=1,YGFL%NUMFLDS
      IF(YGFLC(JGFL)%LADV) THEN
        PGFLL95(KSTART:KPROF,1:KFLEV,YGFLC(JGFL)%MP_SL1) = &
         & PGFLL95(KSTART:KPROF,1:KFLEV,YGFLC(JGFL)%MP_SL1) +&
         & PGFLT5(KSTART:KPROF,1:KFLEV,YGFLC(JGFL)%MP5)  
      ENDIF
    ENDDO
  ENDIF

  DO JGFL=1,YGFL%NUMFLDS
    IF(YGFLC(JGFL)%LADV) THEN
      PGFLL9(KSTART:KPROF,1:KFLEV,YGFLC(JGFL)%MP_SL1) = &
       & PGFLL9(KSTART:KPROF,1:KFLEV,YGFLC(JGFL)%MP_SL1)&
       & +PGFL(KSTART:KPROF,1:KFLEV,YGFLC(JGFL)%MP)  
    ENDIF
  ENDDO

ELSE    !!! T/L OF THREE-TIME-LEVEL SCHEME NOT DONE !!!

ENDIF

!*       5.   Anhydrostatic variables equations.

                      !!! T/L NOT DONE !!!

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LATTEXTL',1,ZHOOK_HANDLE)
END SUBROUTINE LATTEXTL

