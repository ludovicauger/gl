SUBROUTINE LATTEXAD(KPROMA,KSTART,KPROF,KFLEV,KFLSA,&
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
 & PKAP5,PVVEL5,PRDELP5,PEVEL5,PTT5,&
 & PUNLT9,PVNLT9,PTNLT9,&
 & PUL0,PVL0,PTL0,&
 & PUL9,PVL9,PTL9,PGFLL9,&
 & PUT1,PVT1,PTT1,&
 & PUSI,PVSI,PTSI,&
 & CDLOCK)  

#ifdef DOC
!**** *LATTEXAD* Semi-Lagrangian scheme.  (adjoint version)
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

!        * Additional remark: some options coded in the TL are not yet coded
!          in the AD (for ex. l2tlff=.true.) but the corresponding dummy
!          arguments have been kept even if they are currently useless.

!**   Interface.
!     ----------
!        *CALL* *LATTEXAD(..)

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
! ---------------------- trajectory variables -------------------------
!          PKAP5   - "R/cp" on layers at t.
!          PVVEL5  - "omega/prehyd" on layers a t.
!          PRDELP5 - "1/(pressure depth of layers)" at t.
!          PEVEL5  - "etadot (d prehyd/d eta)" on interlayers at t.
!          PTT5    - temperature on layers at t.
! ---------------------------------------------------------------------

!        INPUT/OUTPUT:
!          PGAGT0L - semi-implicit term at time t for U-wind equation.
!          PGAGT0M - semi-implicit term at time t for V-wind equation.
!          PTOD0   - semi-implicit term at time t for temperature equation.
!          PSGRTL  - zonal component of the pressure force term
!                    (grad(phi)+RT grad(p)).
!          PSGRTM  - meridian component of the pressure force term.
!          PKAP    - "R/cp" on layers at t.
!          PVVEL   - "omega/prehyd" on layers a t.
!          PRDELP  - "1/(pressure depth of layers)" at t.
!          PEVEL   - "etadot (d prehyd/d eta)" on interlayers at t.
!          PUT0    - U-component of the wind on layers at t.
!          PVT0    - V-component of the wind on layers at t.
!          PTT0    - temperature on layers at t.
!          PGFL    - GFL on layers at t.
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
!          PGFLL9  - SL quantity to be interpolated at O for "GFL" equations.
!          PUT1    - t+dt term and other final point terms for U-wind eqn.
!          PVT1    - t+dt term and other final point terms for V-wind eqn.
!          PTT1    - t+dt term and other final point terms for "T" eqn.
!          P[X]SI  - Variables P[X]SI (where [X] is U,V,T): 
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
!        Modified 2000-11 by A. Untch: vertical finite element scheme
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        A.Untch  June-2005: AD of Rayleigh friction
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
INTEGER(KIND=JPIM)               :: KTRSLTYPE ! Argument NOT used
LOGICAL           ,INTENT(IN)    :: LDTWOTL 
LOGICAL           ,INTENT(IN)    :: LDSETTLS 
LOGICAL           ,INTENT(IN)    :: LDADVF 
LOGICAL                          :: LD2TLFF ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PESGP 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PESGM 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGAGT0L(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGAGT0M(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTOD0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSGRTL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSGRTM(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRCORI(KPROMA) 
REAL(KIND=JPRB)                  :: POMVRL(KPROMA) ! Argument NOT used
REAL(KIND=JPRB)                  :: POMVRM(KPROMA) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCMSLP0 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROG(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGL(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: POROGM(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSUR 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRD 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCORDIH(0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCORDIF(KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PKAP(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVVEL(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRDELP(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PEVEL(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTT0(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL(KPROMA,KFLEV,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PKAP5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVVEL5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRDELP5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PEVEL5(KPROMA,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT5(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUNLT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVNLT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTNLT9(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUL0(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVL0(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTL0(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTL9(KPROMA,KFLSA:KFLEN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLL9(KPROMA,KFLSA:KFLEN,YGFL%NUMFLDS_SL1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT1(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUSI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVSI(KPROMA,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTSI(KPROMA,KFLEV) 
CHARACTER(LEN=8)  ,INTENT(IN)    :: CDLOCK 
! * INPUT/OUTPUT:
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
REAL(KIND=JPRB) :: ZMOYTNL(KPROMA)
REAL(KIND=JPRB) :: ZTNLT0(KPROMA)
REAL(KIND=JPRB) :: ZWT0(KPROMA)
REAL(KIND=JPRB) :: ZWT5(KPROMA)

INTEGER(KIND=JPIM) :: JLEV,JGFL

REAL(KIND=JPRB) :: ZCMSLP, ZXIGM, ZXIGP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('LATTEXAD',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'LATTEXAD') CALL ABOR1('LATTEXAD: BAD NUMBER OF ARGUMENTS!')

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

    IF (KWLAG == 2) THEN     !! TL/AD NOT YET DONE !!

    ELSEIF (KWLAG == 3) THEN

      PUT0(KSTART:KPROF,JLEV)=PUT0(KSTART:KPROF,JLEV)+PUL9(KSTART:KPROF,JLEV)
      IF (PXI > 0.0_JPRB) THEN
        PUSI(KSTART:KPROF,JLEV)=ZXIGP*PUSI(KSTART:KPROF,JLEV)
        IF (LDSETTLS) THEN
          PUSI(KSTART:KPROF,JLEV)=PUSI(KSTART:KPROF,JLEV)&
           & -ZXIGM*PUL0(KSTART:KPROF,JLEV)  
          ZMOYUNL(KSTART:KPROF)=PUL0(KSTART:KPROF,JLEV)
          PUSI(KSTART:KPROF,JLEV)=PUSI(KSTART:KPROF,JLEV)&
           & -ZXIGP*PUT1(KSTART:KPROF,JLEV)  
          ZUNLT0(KSTART:KPROF)=PUT1(KSTART:KPROF,JLEV)
        ELSE
          PUSI(KSTART:KPROF,JLEV)=PUSI(KSTART:KPROF,JLEV)&
           & -ZXIGM*PUL0(KSTART:KPROF,JLEV)  
          ZMOYUNL(KSTART:KPROF)=PUL0(KSTART:KPROF,JLEV)
          PUSI(KSTART:KPROF,JLEV)=PUSI(KSTART:KPROF,JLEV)&
           & -ZXIGP*PUT1(KSTART:KPROF,JLEV)  
          ZMOYUNL(KSTART:KPROF)=ZMOYUNL(KSTART:KPROF)&
           & +PUT1(KSTART:KPROF,JLEV)  
          ZUNLT0(KSTART:KPROF)=0.0_JPRB
        ENDIF
      ELSE
        PUSI(KSTART:KPROF,JLEV)=PESGP*PUSI(KSTART:KPROF,JLEV)
        IF (LDSETTLS) THEN
          PUSI(KSTART:KPROF,JLEV)=PUSI(KSTART:KPROF,JLEV)&
           & -PESGM*PUL0(KSTART:KPROF,JLEV)  
          ZMOYUNL(KSTART:KPROF)=PUL0(KSTART:KPROF,JLEV)
          PUSI(KSTART:KPROF,JLEV)=PUSI(KSTART:KPROF,JLEV)&
           & -PESGP*PUT1(KSTART:KPROF,JLEV)  
          ZUNLT0(KSTART:KPROF)=PESGP*PUT1(KSTART:KPROF,JLEV)
        ELSE
          PUSI(KSTART:KPROF,JLEV)=PUSI(KSTART:KPROF,JLEV)&
           & -PESGM*PUL0(KSTART:KPROF,JLEV)  
          ZMOYUNL(KSTART:KPROF)=PESGM*PUL0(KSTART:KPROF,JLEV)
          PUSI(KSTART:KPROF,JLEV)=PUSI(KSTART:KPROF,JLEV)&
           & -PESGP*PUT1(KSTART:KPROF,JLEV)  
          ZMOYUNL(KSTART:KPROF)=ZMOYUNL(KSTART:KPROF)&
           & +PESGP*PUT1(KSTART:KPROF,JLEV)  
          ZUNLT0(KSTART:KPROF)=0.0_JPRB
        ENDIF
      ENDIF

    ENDIF

    IF (PXI > 0.0_JPRB) THEN
      PUSI(KSTART:KPROF,JLEV)=PUSI(KSTART:KPROF,JLEV)&
       & +(1.0_JPRB+PXI)*PUNLT9(KSTART:KPROF,JLEV)  
      ZMOY1U(KSTART:KPROF)=PUNLT9(KSTART:KPROF,JLEV)
      PUNLT9(KSTART:KPROF,JLEV)=0.0_JPRB
    ELSE
      PUSI(KSTART:KPROF,JLEV)=PUSI(KSTART:KPROF,JLEV)&
       & +PUNLT9(KSTART:KPROF,JLEV)  
      ZMOY1U(KSTART:KPROF)=PUNLT9(KSTART:KPROF,JLEV)
      PUNLT9(KSTART:KPROF,JLEV)=0.0_JPRB
    ENDIF

    IF (KSTEP <= 0) THEN
      PUSI(KSTART:KPROF,JLEV)=PUSI(KSTART:KPROF,JLEV)&
       & +ZMOYUNL(KSTART:KPROF)+ZUNLT0(KSTART:KPROF)  
      ZMOY1U(KSTART:KPROF)=ZMOY1U(KSTART:KPROF)&
       & +ZMOYUNL(KSTART:KPROF)+ZUNLT0(KSTART:KPROF)  
    ELSE
      IF (PXI > 0.0_JPRB) THEN
        IF (LDSETTLS) THEN
          PUSI(KSTART:KPROF,JLEV)=PUSI(KSTART:KPROF,JLEV)&
           & +(1.0_JPRB+PXI)*ZUNLT0(KSTART:KPROF)  
          ZMOY1U(KSTART:KPROF)=ZMOY1U(KSTART:KPROF)&
           & +ZUNLT0(KSTART:KPROF)  
          PUNLT9(KSTART:KPROF,JLEV)=PUNLT9(KSTART:KPROF,JLEV)&
           & -ZMOYUNL(KSTART:KPROF)  
          PUSI(KSTART:KPROF,JLEV)=PUSI(KSTART:KPROF,JLEV)&
           & +2.0_JPRB*(1.0_JPRB+PXI)*ZMOYUNL(KSTART:KPROF)  
          ZMOY1U(KSTART:KPROF)=ZMOY1U(KSTART:KPROF)&
           & +2.0_JPRB*ZMOYUNL(KSTART:KPROF)  
        ELSE
          PUNLT9(KSTART:KPROF,JLEV)=PUNLT9(KSTART:KPROF,JLEV)&
           & -0.5_JPRB*ZMOYUNL(KSTART:KPROF)  
          PUSI(KSTART:KPROF,JLEV)=PUSI(KSTART:KPROF,JLEV)&
           & +1.5_JPRB*(1.0_JPRB+PXI)*ZMOYUNL(KSTART:KPROF)  
          ZMOY1U(KSTART:KPROF)=ZMOY1U(KSTART:KPROF)&
           & +1.5_JPRB*ZMOYUNL(KSTART:KPROF)  
        ENDIF
      ELSE
        IF (LDSETTLS) THEN
          PUSI(KSTART:KPROF,JLEV)=PUSI(KSTART:KPROF,JLEV)&
           & +ZUNLT0(KSTART:KPROF)  
          ZMOY1U(KSTART:KPROF)=ZMOY1U(KSTART:KPROF)&
           & +ZUNLT0(KSTART:KPROF)  
          PUNLT9(KSTART:KPROF,JLEV)=PUNLT9(KSTART:KPROF,JLEV)&
           & -ZMOYUNL(KSTART:KPROF)  
          PUSI(KSTART:KPROF,JLEV)=PUSI(KSTART:KPROF,JLEV)&
           & +(1.0_JPRB+PESGM)*ZMOYUNL(KSTART:KPROF)  
          ZMOY1U(KSTART:KPROF)=ZMOY1U(KSTART:KPROF)&
           & +(1.0_JPRB+PESGM)*ZMOYUNL(KSTART:KPROF)  
        ELSE
          PUNLT9(KSTART:KPROF,JLEV)=PUNLT9(KSTART:KPROF,JLEV)&
           & -0.5_JPRB*ZMOYUNL(KSTART:KPROF)  
          PUSI(KSTART:KPROF,JLEV)=PUSI(KSTART:KPROF,JLEV)&
           & +1.5_JPRB*ZMOYUNL(KSTART:KPROF)  
          ZMOY1U(KSTART:KPROF)=ZMOY1U(KSTART:KPROF)&
           & +1.5_JPRB*ZMOYUNL(KSTART:KPROF)  
        ENDIF
      ENDIF
    ENDIF
    IF (LRFRIC) THEN
      PUT0(KSTART:KPROF,JLEV)=PUT0(KSTART:KPROF,JLEV)&
       & -PDTS2*RKRF(JLEV)*ZMOY1U(KSTART:KPROF)
    ENDIF
    IF (LDADVF) THEN
      PSGRTL(KSTART:KPROF,JLEV)=PSGRTL(KSTART:KPROF,JLEV)&
       & -PDTS2*ZMOY1U(KSTART:KPROF)  
    ELSE
      PSGRTL(KSTART:KPROF,JLEV)=PSGRTL(KSTART:KPROF,JLEV)&
       & -PDTS2*ZMOY1U(KSTART:KPROF)  
      PVT0(KSTART:KPROF,JLEV)=PVT0(KSTART:KPROF,JLEV)&
       & +PDTS2*PRCORI(KSTART:KPROF)*ZMOY1U(KSTART:KPROF)  
    ENDIF

    PGAGT0L(KSTART:KPROF,JLEV)=PGAGT0L(KSTART:KPROF,JLEV)&
     & +PBT*PUSI(KSTART:KPROF,JLEV)  

    IF (KWLAG == 2) THEN     !! TL/AD NOT YET DONE !!

    ELSEIF (KWLAG == 3) THEN

      PVT0(KSTART:KPROF,JLEV)=PVT0(KSTART:KPROF,JLEV)+PVL9(KSTART:KPROF,JLEV)
      IF (PXI > 0.0_JPRB) THEN
        PVSI(KSTART:KPROF,JLEV)=ZXIGP*PVSI(KSTART:KPROF,JLEV)
        IF (LDSETTLS) THEN
          PVSI(KSTART:KPROF,JLEV)=PVSI(KSTART:KPROF,JLEV)&
           & -ZXIGM*PVL0(KSTART:KPROF,JLEV)  
          ZMOYVNL(KSTART:KPROF)=PVL0(KSTART:KPROF,JLEV)
          PVSI(KSTART:KPROF,JLEV)=PVSI(KSTART:KPROF,JLEV)&
           & -ZXIGP*PVT1(KSTART:KPROF,JLEV)  
          ZVNLT0(KSTART:KPROF)=PVT1(KSTART:KPROF,JLEV)
        ELSE
          PVSI(KSTART:KPROF,JLEV)=PVSI(KSTART:KPROF,JLEV)&
           & -ZXIGM*PVL0(KSTART:KPROF,JLEV)  
          ZMOYVNL(KSTART:KPROF)=PVL0(KSTART:KPROF,JLEV)
          PVSI(KSTART:KPROF,JLEV)=PVSI(KSTART:KPROF,JLEV)&
           & -ZXIGP*PVT1(KSTART:KPROF,JLEV)  
          ZMOYVNL(KSTART:KPROF)=ZMOYVNL(KSTART:KPROF)&
           & +PVT1(KSTART:KPROF,JLEV)  
          ZVNLT0(KSTART:KPROF)=0.0_JPRB
        ENDIF
      ELSE
        PVSI(KSTART:KPROF,JLEV)=PESGP*PVSI(KSTART:KPROF,JLEV)
        IF (LDSETTLS) THEN
          PVSI(KSTART:KPROF,JLEV)=PVSI(KSTART:KPROF,JLEV)&
           & -PESGM*PVL0(KSTART:KPROF,JLEV)  
          ZMOYVNL(KSTART:KPROF)=PVL0(KSTART:KPROF,JLEV)
          PVSI(KSTART:KPROF,JLEV)=PVSI(KSTART:KPROF,JLEV)&
           & -PESGP*PVT1(KSTART:KPROF,JLEV)  
          ZVNLT0(KSTART:KPROF)=PESGP*PVT1(KSTART:KPROF,JLEV)
        ELSE
          PVSI(KSTART:KPROF,JLEV)=PVSI(KSTART:KPROF,JLEV)&
           & -PESGM*PVL0(KSTART:KPROF,JLEV)  
          ZMOYVNL(KSTART:KPROF)=PESGM*PVL0(KSTART:KPROF,JLEV)
          PVSI(KSTART:KPROF,JLEV)=PVSI(KSTART:KPROF,JLEV)&
           & -PESGP*PVT1(KSTART:KPROF,JLEV)  
          ZMOYVNL(KSTART:KPROF)=ZMOYVNL(KSTART:KPROF)&
           & +PESGP*PVT1(KSTART:KPROF,JLEV)  
          ZVNLT0(KSTART:KPROF)=0.0_JPRB
        ENDIF
      ENDIF

    ENDIF

    IF (PXI > 0.0_JPRB) THEN
      PVSI(KSTART:KPROF,JLEV)=PVSI(KSTART:KPROF,JLEV)&
       & +(1.0_JPRB+PXI)*PVNLT9(KSTART:KPROF,JLEV)  
      ZMOY1V(KSTART:KPROF)=PVNLT9(KSTART:KPROF,JLEV)
      PVNLT9(KSTART:KPROF,JLEV)=0.0_JPRB
    ELSE
      PVSI(KSTART:KPROF,JLEV)=PVSI(KSTART:KPROF,JLEV)&
       & +PVNLT9(KSTART:KPROF,JLEV)  
      ZMOY1V(KSTART:KPROF)=PVNLT9(KSTART:KPROF,JLEV)
      PVNLT9(KSTART:KPROF,JLEV)=0.0_JPRB
    ENDIF

    IF (KSTEP <= 0) THEN
      PVSI(KSTART:KPROF,JLEV)=PVSI(KSTART:KPROF,JLEV)&
       & +ZMOYVNL(KSTART:KPROF)+ZVNLT0(KSTART:KPROF)  
      ZMOY1V(KSTART:KPROF)=ZMOY1V(KSTART:KPROF)&
       & +ZMOYVNL(KSTART:KPROF)+ZVNLT0(KSTART:KPROF)  
    ELSE
      IF (PXI > 0.0_JPRB) THEN
        IF (LDSETTLS) THEN
          PVSI(KSTART:KPROF,JLEV)=PVSI(KSTART:KPROF,JLEV)&
           & +(1.0_JPRB+PXI)*ZVNLT0(KSTART:KPROF)  
          ZMOY1V(KSTART:KPROF)=ZMOY1V(KSTART:KPROF)&
           & +ZVNLT0(KSTART:KPROF)  
          PVNLT9(KSTART:KPROF,JLEV)=PVNLT9(KSTART:KPROF,JLEV)&
           & -ZMOYVNL(KSTART:KPROF)  
          PVSI(KSTART:KPROF,JLEV)=PVSI(KSTART:KPROF,JLEV)&
           & +2.0_JPRB*(1.0_JPRB+PXI)*ZMOYVNL(KSTART:KPROF)  
          ZMOY1V(KSTART:KPROF)=ZMOY1V(KSTART:KPROF)&
           & +2.0_JPRB*ZMOYVNL(KSTART:KPROF)  
        ELSE
          PVNLT9(KSTART:KPROF,JLEV)=PVNLT9(KSTART:KPROF,JLEV)&
           & -0.5_JPRB*ZMOYVNL(KSTART:KPROF)  
          PVSI(KSTART:KPROF,JLEV)=PVSI(KSTART:KPROF,JLEV)&
           & +1.5_JPRB*(1.0_JPRB+PXI)*ZMOYVNL(KSTART:KPROF)  
          ZMOY1V(KSTART:KPROF)=ZMOY1V(KSTART:KPROF)&
           & +1.5_JPRB*ZMOYVNL(KSTART:KPROF)  
        ENDIF
      ELSE
        IF (LDSETTLS) THEN
          PVSI(KSTART:KPROF,JLEV)=PVSI(KSTART:KPROF,JLEV)&
           & +ZVNLT0(KSTART:KPROF)  
          ZMOY1V(KSTART:KPROF)=ZMOY1V(KSTART:KPROF)&
           & +ZVNLT0(KSTART:KPROF)  
          PVNLT9(KSTART:KPROF,JLEV)=PVNLT9(KSTART:KPROF,JLEV)&
           & -ZMOYVNL(KSTART:KPROF)  
          PVSI(KSTART:KPROF,JLEV)=PVSI(KSTART:KPROF,JLEV)&
           & +(1.0_JPRB+PESGM)*ZMOYVNL(KSTART:KPROF)  
          ZMOY1V(KSTART:KPROF)=ZMOY1V(KSTART:KPROF)&
           & +(1.0_JPRB+PESGM)*ZMOYVNL(KSTART:KPROF)  
        ELSE
          PVNLT9(KSTART:KPROF,JLEV)=PVNLT9(KSTART:KPROF,JLEV)&
           & -0.5_JPRB*ZMOYVNL(KSTART:KPROF)  
          PVSI(KSTART:KPROF,JLEV)=PVSI(KSTART:KPROF,JLEV)&
           & +1.5_JPRB*ZMOYVNL(KSTART:KPROF)  
          ZMOY1V(KSTART:KPROF)=ZMOY1V(KSTART:KPROF)&
           & +1.5_JPRB*ZMOYVNL(KSTART:KPROF)  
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
       & -PDTS2*PRCORI(KSTART:KPROF)*ZMOY1V(KSTART:KPROF)  
    ENDIF

    PGAGT0M(KSTART:KPROF,JLEV)=PGAGT0M(KSTART:KPROF,JLEV)&
     & +PBT*PVSI(KSTART:KPROF,JLEV)  

  ENDDO

ELSE         !!! TL/AD OF THREE-TIME-LEVEL SCHEME NOT DONE !!!

ENDIF

!*       2.   Temperature equation.

IF (LDTWOTL) THEN

  DO JLEV=1,KFLEV

    IF (KTLAG == 2) THEN     !! TL/AD NOT YET DONE !!

    ELSEIF (KTLAG == 3) THEN

      PTT0(KSTART:KPROF,JLEV)=PTT0(KSTART:KPROF,JLEV)+PTL9(KSTART:KPROF,JLEV)
      IF (PXI > 0.0_JPRB) THEN
        PTSI(KSTART:KPROF,JLEV)=ZXIGP*PTSI(KSTART:KPROF,JLEV)
        IF (LDSETTLS) THEN
          PTSI(KSTART:KPROF,JLEV)=PTSI(KSTART:KPROF,JLEV)&
           & -ZXIGM*PTL0(KSTART:KPROF,JLEV)  
          ZMOYTNL(KSTART:KPROF)=PTL0(KSTART:KPROF,JLEV)
          PTSI(KSTART:KPROF,JLEV)=PTSI(KSTART:KPROF,JLEV)&
           & -ZXIGP*PTT1(KSTART:KPROF,JLEV)  
          ZTNLT0(KSTART:KPROF)=PTT1(KSTART:KPROF,JLEV)
        ELSE
          PTSI(KSTART:KPROF,JLEV)=PTSI(KSTART:KPROF,JLEV)&
           & -ZXIGM*PTL0(KSTART:KPROF,JLEV)  
          ZMOYTNL(KSTART:KPROF)=PTL0(KSTART:KPROF,JLEV)
          PTSI(KSTART:KPROF,JLEV)=PTSI(KSTART:KPROF,JLEV)&
           & -ZXIGP*PTT1(KSTART:KPROF,JLEV)  
          ZMOYTNL(KSTART:KPROF)=ZMOYTNL(KSTART:KPROF)&
           & +PTT1(KSTART:KPROF,JLEV)  
          ZTNLT0(KSTART:KPROF)=0.0_JPRB
        ENDIF
      ELSE
        PTSI(KSTART:KPROF,JLEV)=PESGP*PTSI(KSTART:KPROF,JLEV)
        IF (LDSETTLS) THEN
          PTSI(KSTART:KPROF,JLEV)=PTSI(KSTART:KPROF,JLEV)&
           & -PESGM*PTL0(KSTART:KPROF,JLEV)  
          ZMOYTNL(KSTART:KPROF)=PTL0(KSTART:KPROF,JLEV)
          PTSI(KSTART:KPROF,JLEV)=PTSI(KSTART:KPROF,JLEV)&
           & -PESGP*PTT1(KSTART:KPROF,JLEV)  
          ZTNLT0(KSTART:KPROF)=PESGP*PTT1(KSTART:KPROF,JLEV)
        ELSE
          PTSI(KSTART:KPROF,JLEV)=PTSI(KSTART:KPROF,JLEV)&
           & -PESGM*PTL0(KSTART:KPROF,JLEV)  
          ZMOYTNL(KSTART:KPROF)=PESGM*PTL0(KSTART:KPROF,JLEV)
          PTSI(KSTART:KPROF,JLEV)=PTSI(KSTART:KPROF,JLEV)&
           & -PESGP*PTT1(KSTART:KPROF,JLEV)  
          ZMOYTNL(KSTART:KPROF)=ZMOYTNL(KSTART:KPROF)&
           & +PESGP*PTT1(KSTART:KPROF,JLEV)  
          ZTNLT0(KSTART:KPROF)=0.0_JPRB
        ENDIF
      ENDIF

    ENDIF

    IF (PXI > 0.0_JPRB) THEN
      PTSI(KSTART:KPROF,JLEV)=PTSI(KSTART:KPROF,JLEV)&
       & +(1.0_JPRB+PXI)*PTNLT9(KSTART:KPROF,JLEV)  
      ZMOY1T(KSTART:KPROF)=PTNLT9(KSTART:KPROF,JLEV)
      PTNLT9(KSTART:KPROF,JLEV)=0.0_JPRB
    ELSE
      PTSI(KSTART:KPROF,JLEV)=PTSI(KSTART:KPROF,JLEV)&
       & +PTNLT9(KSTART:KPROF,JLEV)  
      ZMOY1T(KSTART:KPROF)=PTNLT9(KSTART:KPROF,JLEV)
      PTNLT9(KSTART:KPROF,JLEV)=0.0_JPRB
    ENDIF

    IF (KSTEP <= 0) THEN
      PTSI(KSTART:KPROF,JLEV)=PTSI(KSTART:KPROF,JLEV)&
       & +ZMOYTNL(KSTART:KPROF)+ZTNLT0(KSTART:KPROF)  
      ZMOY1T(KSTART:KPROF)=ZMOY1T(KSTART:KPROF)&
       & +ZMOYTNL(KSTART:KPROF)+ZTNLT0(KSTART:KPROF)  
    ELSE
      IF (PXI > 0.0_JPRB) THEN
        IF (LDSETTLS) THEN
          PTSI(KSTART:KPROF,JLEV)=PTSI(KSTART:KPROF,JLEV)&
           & +(1.0_JPRB+PXI)*ZTNLT0(KSTART:KPROF)  
          ZMOY1T(KSTART:KPROF)=ZMOY1T(KSTART:KPROF)&
           & +ZTNLT0(KSTART:KPROF)  
          PTNLT9(KSTART:KPROF,JLEV)=PTNLT9(KSTART:KPROF,JLEV)&
           & -ZMOYTNL(KSTART:KPROF)  
          PTSI(KSTART:KPROF,JLEV)=PTSI(KSTART:KPROF,JLEV)&
           & +2.0_JPRB*(1.0_JPRB+PXI)*ZMOYTNL(KSTART:KPROF)  
          ZMOY1T(KSTART:KPROF)=ZMOY1T(KSTART:KPROF)&
           & +2.0_JPRB*ZMOYTNL(KSTART:KPROF)  
        ELSE
          PTNLT9(KSTART:KPROF,JLEV)=PTNLT9(KSTART:KPROF,JLEV)&
           & -0.5_JPRB*ZMOYTNL(KSTART:KPROF)  
          PTSI(KSTART:KPROF,JLEV)=PTSI(KSTART:KPROF,JLEV)&
           & +1.5_JPRB*(1.0_JPRB+PXI)*ZMOYTNL(KSTART:KPROF)  
          ZMOY1T(KSTART:KPROF)=ZMOY1T(KSTART:KPROF)&
           & +1.5_JPRB*ZMOYTNL(KSTART:KPROF)  
        ENDIF
      ELSE
        IF (LDSETTLS) THEN
          PTSI(KSTART:KPROF,JLEV)=PTSI(KSTART:KPROF,JLEV)&
           & +ZTNLT0(KSTART:KPROF)  
          ZMOY1T(KSTART:KPROF)=ZMOY1T(KSTART:KPROF)&
           & +ZTNLT0(KSTART:KPROF)  
          PTNLT9(KSTART:KPROF,JLEV)=PTNLT9(KSTART:KPROF,JLEV)&
           & -ZMOYTNL(KSTART:KPROF)  
          PTSI(KSTART:KPROF,JLEV)=PTSI(KSTART:KPROF,JLEV)&
           & +(1.0_JPRB+PESGM)*ZMOYTNL(KSTART:KPROF)  
          ZMOY1T(KSTART:KPROF)=ZMOY1T(KSTART:KPROF)&
           & +(1.0_JPRB+PESGM)*ZMOYTNL(KSTART:KPROF)  
        ELSE
          PTNLT9(KSTART:KPROF,JLEV)=PTNLT9(KSTART:KPROF,JLEV)&
           & -0.5_JPRB*ZMOYTNL(KSTART:KPROF)  
          PTSI(KSTART:KPROF,JLEV)=PTSI(KSTART:KPROF,JLEV)&
           & +1.5_JPRB*ZMOYTNL(KSTART:KPROF)  
          ZMOY1T(KSTART:KPROF)=ZMOY1T(KSTART:KPROF)&
           & +1.5_JPRB*ZMOYTNL(KSTART:KPROF)  
        ENDIF
      ENDIF
    ENDIF

    IF(LVERTFE) THEN
      ZWT5(KSTART:KPROF)=PEVEL5(KSTART:KPROF,JLEV)
    ELSE
      ZWT5(KSTART:KPROF)=0.5_JPRB*(PEVEL5(KSTART:KPROF,JLEV)&
       & +PEVEL5(KSTART:KPROF,JLEV-1))  
    ENDIF

    PKAP(KSTART:KPROF,JLEV)=PKAP(KSTART:KPROF,JLEV)&
     & +PDTS2*PTT5(KSTART:KPROF,JLEV)*PVVEL5(KSTART:KPROF,JLEV)&
     & *ZMOY1T(KSTART:KPROF)  
    PTT0(KSTART:KPROF,JLEV)=PTT0(KSTART:KPROF,JLEV)&
     & +PDTS2*PKAP5(KSTART:KPROF,JLEV)*PVVEL5(KSTART:KPROF,JLEV)&
     & *ZMOY1T(KSTART:KPROF)  
    PVVEL(KSTART:KPROF,JLEV)=PVVEL(KSTART:KPROF,JLEV)&
     & +PDTS2*PKAP5(KSTART:KPROF,JLEV)*PTT5(KSTART:KPROF,JLEV)&
     & *ZMOY1T(KSTART:KPROF)  
    PUT0(KSTART:KPROF,JLEV)=PUT0(KSTART:KPROF,JLEV)&
     & +PDTS2*ZCMSLP*PCORDIF(JLEV)*POROGL(KSTART:KPROF)&
     & *ZMOY1T(KSTART:KPROF)  
    PVT0(KSTART:KPROF,JLEV)=PVT0(KSTART:KPROF,JLEV)&
     & +PDTS2*ZCMSLP*PCORDIF(JLEV)*POROGM(KSTART:KPROF)&
     & *ZMOY1T(KSTART:KPROF)  
    ZWT0(KSTART:KPROF)= &
     & PDTS2*ZCMSLP*(PCORDIH(JLEV)-PCORDIH(JLEV-1))&
     & *PRDELP5(KSTART:KPROF,JLEV)*POROG(KSTART:KPROF)&
     & *ZMOY1T(KSTART:KPROF)  
    PRDELP(KSTART:KPROF,JLEV)=PRDELP(KSTART:KPROF,JLEV)&
     & +PDTS2*ZCMSLP*(PCORDIH(JLEV)-PCORDIH(JLEV-1))&
     & *ZWT5(KSTART:KPROF)*POROG(KSTART:KPROF)*ZMOY1T(KSTART:KPROF)  

    IF(LVERTFE) THEN
      PEVEL(KSTART:KPROF,JLEV)=PEVEL(KSTART:KPROF,JLEV)&
       & +       ZWT0(KSTART:KPROF)  
    ELSE
      PEVEL(KSTART:KPROF,JLEV)=PEVEL(KSTART:KPROF,JLEV)&
       & +0.5_JPRB*ZWT0(KSTART:KPROF)  
      PEVEL(KSTART:KPROF,JLEV-1)=PEVEL(KSTART:KPROF,JLEV-1)&
       & +0.5_JPRB*ZWT0(KSTART:KPROF)  
    ENDIF

    PTOD0(KSTART:KPROF,JLEV)=PTOD0(KSTART:KPROF,JLEV)&
     & +PBDT(KSTART:KPROF)*PTSI(KSTART:KPROF,JLEV)  

  ENDDO

ELSE         !!! T/L OF THREE-TIME-LEVEL SCHEME NOT DONE !!!

ENDIF

!*       3.   Other thermodynamic equations: 
!             - GFL

IF (LDTWOTL) THEN

  DO JGFL=1,YGFL%NUMFLDS
    IF(YGFLC(JGFL)%LADV) THEN
      PGFL(KSTART:KPROF,1:KFLEV,YGFLC(JGFL)%MP) = &
       & PGFL(KSTART:KPROF,1:KFLEV,YGFLC(JGFL)%MP)+&
       & PGFLL9(KSTART:KPROF,1:KFLEV,YGFLC(JGFL)%MP_SL1)  
    ENDIF
  ENDDO

ELSE    !!! TL/AD OF THREE-TIME-LEVEL SCHEME NOT DONE !!!

ENDIF
IF (LHOOK) CALL DR_HOOK('LATTEXAD',1,ZHOOK_HANDLE)

!*       5.   Anhydrostatic variables equations.

                      !!! T/L NOT DONE !!!

!     ------------------------------------------------------------------

END SUBROUTINE LATTEXAD

