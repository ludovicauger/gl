SUBROUTINE LATTESAD(KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN &
                 &,KVLAG,PDTS2,PBDT,PXI &
                 &,PCMSLP0,PTSUR,PRD &
                 &,KSTEP,KTRSLTYPE,LDTWOTL,LDSETTLS &
                 &,PESGP,PESGM &
                 &,PVDELB,POROG,POROGL,POROGM &
                 &,PSDIV0,PEVEL,PDELP0,PRES0 &
                 &,PUT0,PVT0,PDIVT0,PSPT0,PSPT0L,PSPT0M &
                 &,PSPNLT9,PCL9,PX9,PSPT1,PSPSI &
                 &,PEVEL5,PDELP5,PRES5 &
                 &,PUT5,PVT5,PDIVT5,PSPT5,PSPT5L,PSPT5M &
                 &,CDLOCK)

#ifdef DOC
!**** *LATTESAD* Semi-Lagrangian scheme.  (adjoint version)
!                Computation of the t and t-dt useful quantities
!                 at grid-points. Equations for bi-dimensional
!                 variables (continuity equation).

!     Purpose.
!     --------
!        * This subroutine computes the equation quantities to be
!          interpolated at each grid-point of the colocation grid.
!          The terms considered here are the explicit terms and
!          the explicit part of the semi-implicit scheme (terms
!          previously computed in LASSIE or LANHSI).
!          Equations considered here are equations for bi-dimensional
!          variables: continuity equation.
!        * Remark 1: when an alternate averaging is used for linear terms
!          in the 2TL SL scheme, the first timestep is treated differently
!          (first order uncentering), no uncentering is applied to the
!          total term ("cursive A") and the term saved in P[X]NLT9
!          is [ (Delta t/2) ("cursive A" - (1 + xidt) beta "cursive B") ]
!          instead of [ (Delta t/2) ("cursive A" - beta "cursive B") ].
!        * Remark 2: for lsettls=true, uncentering is applied to
!          the 'stable' extrapolation if vesl > 0 to avoid instability
!          in the momentum equation.
!        * Remark 3: for computation of ZSPTB and ZSPTB5, update matching
!          the direct code (use PSDVBC and no recomputation of the
!          divergence integral term here) has to be done in the future.

!        * Additional remark: some options coded in the TL are not yet coded
!          in the AD, but the corresponding dummy
!          arguments have been kept even if they are currently useless.

!**   Interface.
!     ----------
!        *CALL* *LATTESAD(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of work.
!          KPROF   - depth of work.
!          KFLEV   - number of layers.
!          KFLSA   - lower number of layer for arrays with extra-layers.
!          KFLEN   - upper number of layer for arrays with extra-layers.
!          KVLAG   - type of SL discretisation for continuity equation.
!          PDTS2   - 0.5*"pdt", where "pdt"=
!                    time step for the first time-integration step of
!                    a leap-frog scheme or all time-integration steps of
!                    a two-time level scheme; 2*time step for the following
!                    time-integration steps of a leap-frog scheme.
!          PBDT    - zbt if semi-implicit scheme with unreduced
!                    divergence, zbt*(c**2/GM**2) if semi-implicit
!                    scheme with reduced divergence, where zbt
!                    is equal to PDTS2*BETADT (BETADT is in YOMDYN) or zero
!                    according to the value of CDCONF.
!          PXI     - coeff. for "alternative averaging" in 2TL scheme
!          PCMSLP0 - Coefficient for Tanguay/Ritchie modification.
!          PTSUR   - Standard surface temperature.
!          PRD     - Dry air constant.
!          KSTEP   - Number of the current time-step.
!          KTRSLTYPE - Storage mode for semi-Lag. trajectory (1 or 2)
!          LDTWOTL - .T./.F.: Two-time level/Three-time level SL scheme.
!          LDSETTLS- .T./.F.: Stable/Conventional extrapolations for SL2TL.
!          PESGP   - (1 + uncentering factor).
!          PESGM   - (1 - uncentering factor).
!          PVDELB  - (Delta B) on layers (prehyd=A+B*prehyds).
!          POROG   - Surface orography.
!          POROGL  - Zonal derivative of surface orography.
!          POROGM  - Meridian derivative of surface orography.
! ------------------------- trajectory variables ----------------------
!          PEVEL5  - "etadot * d prehyd/d eta" at t.
!          PDELP5  - pressure depths (Delta prehyd) on layers at t.
!          PRES5   - hydrostatic pressure on an interlayer at t.
!          PUT5    - U-component of the wind at t.
!          PVT5    - V-component of the wind at t.
!          PDIVT5  - divergence at t.
!          PSPT5   - ln(prehyds) at t.
!          PSPT5L  - zonal derivative of "ln(prehyds)" at t.
!          PSPT5M  - meridian derivative of "ln(prehyds)" at t.
! ---------------------------------------------------------------------

!        INPUT/OUTPUT:
!          PSPNLT9 - nonlinear term in continuity-equn at t-dt.
!          PCL9    - 3D SL quantity to be interpolated at O
!                    for the continuity equation.
!          PX9     - 2D SL quantity to be interpolated at O
!                    for the continuity equation.
!          PSPT1   - t+dt term and other final point terms
!                    for the continuity equation.
!          PSDIV0  - SI term at time t for continuity equation (Nu*D).
!          PEVEL   - "etadot * d prehyd/d eta" at t.
!          PDELP0  - pressure depths (Delta prehyd) on layers at t.
!          PRES0   - hydrostatic pressure on an interlayer at t.
!          PUT0    - U-component of the wind at t.
!          PVT0    - V-component of the wind at t.
!          PDIVT0  - divergence at t.
!          PSPT0   - ln(prehyds) at t.
!          PSPT0L  - zonal derivative of "ln(prehyds)" at t.
!          PSPT0M  - meridian derivative of "ln(prehyds)" at t.
!          PSPSI   - Part of the t semi-implicit term evaluated at the
!                    final point in the continuity equation, match with
!                    the notation [ - beta (Delta t/2) "cursive B" ] of the
!                    documentation.
! ---------------------------------------------------------------------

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
!        A. Untch 2000-12: modifications for finite element scheme 
!                          in the vertical (LVERTFE)
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        R. El Khatib : 01-08-07 Pruning options
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

USE YOMCVER  , ONLY : LVERTFE
USE YOMGEM   , ONLY : VRDETAH

IMPLICIT NONE


! * INPUT:
INTEGER_M,INTENT(IN) ::  KPROMA
INTEGER_M,INTENT(IN) ::  KSTART
INTEGER_M,INTENT(IN) ::  KPROF
INTEGER_M,INTENT(IN) ::  KFLEV
INTEGER_M,INTENT(IN) ::  KFLSA
INTEGER_M,INTENT(IN) ::  KFLEN
INTEGER_M,INTENT(IN) ::  KVLAG
REAL_B,INTENT(IN) ::  PDTS2
REAL_B,INTENT(IN) ::  PBDT(KPROMA)
REAL_B,INTENT(IN) ::  PXI
REAL_B,INTENT(IN) ::  PCMSLP0
REAL_B,INTENT(IN) ::  PTSUR
REAL_B,INTENT(IN) ::  PRD
INTEGER_M,INTENT(IN) ::  KSTEP
INTEGER_M,INTENT(IN) ::  KTRSLTYPE
LOGICAL,INTENT(IN) ::  LDTWOTL
LOGICAL,INTENT(IN) ::  LDSETTLS
REAL_B,INTENT(IN) ::  PESGP
REAL_B,INTENT(IN) ::  PESGM
REAL_B,INTENT(IN) ::  PVDELB(KFLEV)
REAL_B,INTENT(IN) ::  POROG(KPROMA)
REAL_B,INTENT(IN) ::  POROGL(KPROMA)
REAL_B,INTENT(IN) ::  POROGM(KPROMA)
REAL_B,INTENT(IN) ::  PEVEL5(KPROMA,0:KFLEV)
REAL_B,INTENT(IN) ::  PDELP5(KPROMA,0:KFLEV+1)
REAL_B,INTENT(IN) ::  PRES5(KPROMA,0:KFLEV)
REAL_B,INTENT(IN) ::  PUT5(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PVT5(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PDIVT5(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSPT5(KPROMA)
REAL_B,INTENT(IN) ::  PSPT5L(KPROMA)
REAL_B,INTENT(IN) ::  PSPT5M(KPROMA)

! * INPUT/OUTPUT:
REAL_B,INTENT(INOUT) ::  PSPNLT9(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PCL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PX9(KPROMA)
REAL_B,INTENT(INOUT) ::  PSPT1(KPROMA)
REAL_B,INTENT(INOUT) ::  PSDIV0(KPROMA)
REAL_B,INTENT(INOUT) ::  PEVEL(KPROMA,0:KFLEV)
REAL_B,INTENT(INOUT) ::  PDELP0(KPROMA,0:KFLEV+1)
REAL_B,INTENT(INOUT) ::  PRES0(KPROMA,0:KFLEV)
REAL_B,INTENT(INOUT) ::  PUT0(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PVT0(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PDIVT0(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PSPT0(KPROMA)
REAL_B,INTENT(INOUT) ::  PSPT0L(KPROMA)
REAL_B,INTENT(INOUT) ::  PSPT0M(KPROMA)
REAL_B,INTENT(INOUT) ::  PSPSI(KPROMA)

! * INPUT-TEST:
CHARACTER*8,INTENT(IN) :: CDLOCK

! * LOCAL REAL ARRAYS:
!     Variables depending on second-order uncentering "xidt":
!       - first timestep: ZXIGM=1-xidt; ZXIGP=1+xidt
!       - other timesteps: ZXIGM=ZXIGP=1+xidt
!     For a variable X:
!     * ZMOY1SP is the total RHS term at time t, match with the notation
!       [ (Delta t/2) "cursive" A ] of the documentation.
!     * ZSPNLT0 (used only for 2TL SL scheme with lsettls=true) is the non
!       linear term at t.
!     * ZMOYSPNL (used only for 2TL SL scheme) is the non linear term
!       - extrapolated at t+dt/2 if lsettls=false
!       - a combination of the t and t-dt contributions for interpolation
!         at the origin point if lsettls=true
REAL_B :: ZMOY1SP(KPROMA)
REAL_B :: ZSPNLT0(KPROMA)
REAL_B :: ZSPNLT0FE(KPROMA,KFLEV)
REAL_B :: ZSPT1(KPROMA,KFLEV+1)
REAL_B :: ZMOYSPNL(KPROMA)
REAL_B :: ZSPTB(KPROMA)
REAL_B :: ZSPTBFE(KPROMA,KFLEV)
REAL_B :: ZSPTBOUT(KPROMA,KFLEV+1)
REAL_B :: ZUSPS0(KPROMA)
REAL_B :: ZUSPS5(KPROMA)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: JLEV, JROF

! * LOCAL REAL SCALARS:
REAL_B :: ZCMSLP, ZXIGM, ZXIGP

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LATTESAD') CALL ABOR1('LATTESAD: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       *   Preliminary initialisations.

DO JROF=KSTART,KPROF
  ZSPTB(JROF) = _ZERO_
  ZUSPS0(JROF) = _ZERO_
ENDDO

DO JROF=KSTART,KPROF
  ZUSPS5(JROF)=_ONE_/PRES5(JROF,KFLEV)
ENDDO
ZCMSLP=PCMSLP0/(PRD*PTSUR)

IF (KSTEP <= 0) THEN
  ZXIGM=(_ONE_-PXI)
  ZXIGP=(_ONE_+PXI)
ELSE
  ZXIGM=(_ONE_+PXI)
  ZXIGP=(_ONE_+PXI)
ENDIF

!     ------------------------------------------------------------------

!*       *   Continuity equation.

IF (LDTWOTL) THEN

! * Remark: the computation of "ZSPTB" matches with an old
!   version of the direct code which has been optimised since a couple of
!   cycles (use input array "PSDVBC" in the direct code).

  IF (KVLAG == 2) THEN   !!! TL/AD NOT DONE !!!

  ELSEIF (KVLAG == 3) THEN

!   * compute perturbation terms

    IF (PXI > _ZERO_) THEN
      DO JROF=KSTART,KPROF
        PSPSI(JROF)=ZXIGP*PSPSI(JROF)
        PSPSI(JROF)=PSPSI(JROF)-ZXIGP*PSPT1(JROF)
        PSPT0(JROF)=PSPT0(JROF)+PX9(JROF)
        PX9(JROF)=_ZERO_
      ENDDO
    ELSE
      DO JROF=KSTART,KPROF
        PSPSI(JROF)=PESGP*PSPSI(JROF)
        PSPSI(JROF)=PSPSI(JROF)-PESGP*PSPT1(JROF)
        PSPT0(JROF)=PSPT0(JROF)+PX9(JROF)
        PX9(JROF)=_ZERO_
      ENDDO
    ENDIF

    IF(LVERTFE) THEN
      ZSPT1(:,:)=_ZERO_
      ZSPT1(KSTART:KPROF,KFLEV+1)=PSPT1(KSTART:KPROF)
      PSPT1(KSTART:KPROF)=_ZERO_
      CALL VERINTAD(KPROMA,KSTART,KPROF,KFLEV,ZSPNLT0FE,ZSPT1,0)
      DO JLEV=1,KFLEV
        PSPSI(KSTART:KPROF)=&
         &PSPSI(KSTART:KPROF)-PESGM*PCL9(KSTART:KPROF,JLEV)
        ZMOYSPNL(KSTART:KPROF)=PCL9(KSTART:KPROF,JLEV)
        PSPSI(KSTART:KPROF)=&
         &PSPSI(KSTART:KPROF)+PSPNLT9(KSTART:KPROF,JLEV)
        ZMOY1SP(KSTART:KPROF)=PSPNLT9(KSTART:KPROF,JLEV)
        PSPNLT9(KSTART:KPROF,JLEV)=_ZERO_
        PSPSI(KSTART:KPROF)=PSPSI(KSTART:KPROF)&
         &+ZSPNLT0FE(KSTART:KPROF,JLEV)*PESGP*PVDELB(JLEV)*VRDETAH(JLEV)
        ZMOY1SP(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF)&
         &+ZSPNLT0FE(KSTART:KPROF,JLEV)*PESGP*PVDELB(JLEV)*VRDETAH(JLEV)
        IF (KSTEP <= 0) THEN
          PSPSI(KSTART:KPROF)=PSPSI(KSTART:KPROF)&
           &+ZMOYSPNL(KSTART:KPROF)
          ZMOY1SP(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF)&
           &+ZMOYSPNL(KSTART:KPROF)
        ELSE
          PSPNLT9(KSTART:KPROF,JLEV)=&
           &PSPNLT9(KSTART:KPROF,JLEV)-ZMOYSPNL(KSTART:KPROF)
          PSPSI(KSTART:KPROF)=PSPSI(KSTART:KPROF)&
            &+(_ONE_+PESGM)*ZMOYSPNL(KSTART:KPROF)
          ZMOY1SP(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF)&
            &+(_ONE_+PESGM)*ZMOYSPNL(KSTART:KPROF)
        ENDIF
        ZSPTB(KSTART:KPROF)=ZSPTB(KSTART:KPROF)+ZMOY1SP(KSTART:KPROF)
        PUT0(KSTART:KPROF,JLEV)=PUT0(KSTART:KPROF,JLEV)+PDTS2*&
         &(PSPT5L(KSTART:KPROF)+ZCMSLP*POROGL(KSTART:KPROF))*&
         &ZMOY1SP(KSTART:KPROF)
        PVT0(KSTART:KPROF,JLEV)=PVT0(KSTART:KPROF,JLEV)+PDTS2*&
         &(PSPT5M(KSTART:KPROF)+ZCMSLP*POROGM(KSTART:KPROF))*&
         &ZMOY1SP(KSTART:KPROF)
        PSPT0L(KSTART:KPROF)=PSPT0L(KSTART:KPROF)+PDTS2*&
         &PUT5(KSTART:KPROF,JLEV)*ZMOY1SP(KSTART:KPROF)
        PSPT0M(KSTART:KPROF)=PSPT0M(KSTART:KPROF)+PDTS2*&
         &PVT5(KSTART:KPROF,JLEV)*ZMOY1SP(KSTART:KPROF)

      ENDDO

    ELSE

      DO JLEV=1,KFLEV

        IF (PXI > _ZERO_) THEN
          IF (LDSETTLS) THEN
            ZSPNLT0(KSTART:KPROF)=PVDELB(JLEV)*PSPT1(KSTART:KPROF)
            PSPSI(KSTART:KPROF)=&
             &PSPSI(KSTART:KPROF)-ZXIGM*PCL9(KSTART:KPROF,JLEV)
            ZMOYSPNL(KSTART:KPROF)=PCL9(KSTART:KPROF,JLEV)
          ELSE
            ZSPNLT0(KSTART:KPROF)=_ZERO_
            ZMOYSPNL(KSTART:KPROF)=PVDELB(JLEV)*PSPT1(KSTART:KPROF)
            PSPSI(KSTART:KPROF)=&
             &PSPSI(KSTART:KPROF)-ZXIGM*PCL9(KSTART:KPROF,JLEV)
            ZMOYSPNL(KSTART:KPROF)=&
             &ZMOYSPNL(KSTART:KPROF)+PCL9(KSTART:KPROF,JLEV)
          ENDIF
          PSPSI(KSTART:KPROF)=&
           &PSPSI(KSTART:KPROF)+(_ONE_+PXI)*PSPNLT9(KSTART:KPROF,JLEV)
          ZMOY1SP(KSTART:KPROF)=PSPNLT9(KSTART:KPROF,JLEV)
          PSPNLT9(KSTART:KPROF,JLEV)=_ZERO_
        ELSE
          IF (LDSETTLS) THEN
            ZSPNLT0(KSTART:KPROF)=&
             &PESGP*PVDELB(JLEV)*PSPT1(KSTART:KPROF)
            PSPSI(KSTART:KPROF)=&
             &PSPSI(KSTART:KPROF)-PESGM*PCL9(KSTART:KPROF,JLEV)
            ZMOYSPNL(KSTART:KPROF)=PCL9(KSTART:KPROF,JLEV)
          ELSE
            ZSPNLT0(KSTART:KPROF)=_ZERO_
            ZMOYSPNL(KSTART:KPROF)=&
             &PESGP*PVDELB(JLEV)*PSPT1(KSTART:KPROF)
            PSPSI(KSTART:KPROF)=&
             &PSPSI(KSTART:KPROF)-PESGM*PCL9(KSTART:KPROF,JLEV)
            ZMOYSPNL(KSTART:KPROF)=&
             &ZMOYSPNL(KSTART:KPROF)+PESGM*PCL9(KSTART:KPROF,JLEV)
          ENDIF
          PSPSI(KSTART:KPROF)=&
           &PSPSI(KSTART:KPROF)+PSPNLT9(KSTART:KPROF,JLEV)
          ZMOY1SP(KSTART:KPROF)=PSPNLT9(KSTART:KPROF,JLEV)
          PSPNLT9(KSTART:KPROF,JLEV)=_ZERO_
        ENDIF

        IF (KSTEP <= 0) THEN
          PSPSI(KSTART:KPROF)=PSPSI(KSTART:KPROF)&
           &+ZSPNLT0(KSTART:KPROF)+ZMOYSPNL(KSTART:KPROF)
          ZMOY1SP(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF)&
           &+ZSPNLT0(KSTART:KPROF)+ZMOYSPNL(KSTART:KPROF)
        ELSE
          IF (PXI > _ZERO_) THEN
            IF (LDSETTLS) THEN
              PSPSI(KSTART:KPROF)=&
               &PSPSI(KSTART:KPROF)+(_ONE_+PXI)*ZSPNLT0(KSTART:KPROF)
              ZMOY1SP(KSTART:KPROF)=&
               &ZMOY1SP(KSTART:KPROF)+ZSPNLT0(KSTART:KPROF)
              PSPNLT9(KSTART:KPROF,JLEV)=&
               &PSPNLT9(KSTART:KPROF,JLEV)-ZMOYSPNL(KSTART:KPROF)
              PSPSI(KSTART:KPROF)=PSPSI(KSTART:KPROF)&
               &+_TWO_*(_ONE_+PXI)*ZMOYSPNL(KSTART:KPROF)
              ZMOY1SP(KSTART:KPROF)=&
               &ZMOY1SP(KSTART:KPROF)+_TWO_*ZMOYSPNL(KSTART:KPROF)
            ELSE
              PSPNLT9(KSTART:KPROF,JLEV)=&
               &PSPNLT9(KSTART:KPROF,JLEV)-_HALF_*ZMOYSPNL(KSTART:KPROF)
              PSPSI(KSTART:KPROF)=PSPSI(KSTART:KPROF)&
               &+1.5_JPRB*(_ONE_+PXI)*ZMOYSPNL(KSTART:KPROF)
              ZMOY1SP(KSTART:KPROF)=&
               &ZMOY1SP(KSTART:KPROF)+1.5_JPRB*ZMOYSPNL(KSTART:KPROF)
            ENDIF
          ELSE
            IF (LDSETTLS) THEN
              PSPSI(KSTART:KPROF)=&
               &PSPSI(KSTART:KPROF)+ZSPNLT0(KSTART:KPROF)
              ZMOY1SP(KSTART:KPROF)=&
               &ZMOY1SP(KSTART:KPROF)+ZSPNLT0(KSTART:KPROF)
              PSPNLT9(KSTART:KPROF,JLEV)=&
               &PSPNLT9(KSTART:KPROF,JLEV)-ZMOYSPNL(KSTART:KPROF)
              PSPSI(KSTART:KPROF)=PSPSI(KSTART:KPROF)&
               &+(_ONE_+PESGM)*ZMOYSPNL(KSTART:KPROF)
              ZMOY1SP(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF)&
               &+(_ONE_+PESGM)*ZMOYSPNL(KSTART:KPROF)
            ELSE
              PSPNLT9(KSTART:KPROF,JLEV)=&
               &PSPNLT9(KSTART:KPROF,JLEV)-_HALF_*ZMOYSPNL(KSTART:KPROF)
              PSPSI(KSTART:KPROF)=PSPSI(KSTART:KPROF)&
               &+1.5_JPRB*ZMOYSPNL(KSTART:KPROF)
              ZMOY1SP(KSTART:KPROF)=&
               &ZMOY1SP(KSTART:KPROF)+1.5_JPRB*ZMOYSPNL(KSTART:KPROF)
            ENDIF
          ENDIF
        ENDIF

        ZSPTB(KSTART:KPROF)=ZSPTB(KSTART:KPROF)+ZMOY1SP(KSTART:KPROF)
        PUT0(KSTART:KPROF,JLEV)=PUT0(KSTART:KPROF,JLEV)+PDTS2*&
         &(PSPT5L(KSTART:KPROF)+ZCMSLP*POROGL(KSTART:KPROF))*&
         &ZMOY1SP(KSTART:KPROF)
        PVT0(KSTART:KPROF,JLEV)=PVT0(KSTART:KPROF,JLEV)+PDTS2*&
         &(PSPT5M(KSTART:KPROF)+ZCMSLP*POROGM(KSTART:KPROF))*&
         &ZMOY1SP(KSTART:KPROF)
        PSPT0L(KSTART:KPROF)=PSPT0L(KSTART:KPROF)+PDTS2*&
         &PUT5(KSTART:KPROF,JLEV)*ZMOY1SP(KSTART:KPROF)
        PSPT0M(KSTART:KPROF)=PSPT0M(KSTART:KPROF)+PDTS2*&
         &PVT5(KSTART:KPROF,JLEV)*ZMOY1SP(KSTART:KPROF)

      ENDDO

    ENDIF

  ENDIF

  IF(LVERTFE) THEN
    DO JROF=KSTART,KPROF
      PSDIV0(JROF)=PSDIV0(JROF)+PBDT(JROF)*PSPSI(JROF)
    ENDDO
    ZSPTBOUT(KSTART:KPROF,:)=_ZERO_
    ZSPTBOUT(KSTART:KPROF,KFLEV+1)=ZSPTB(KSTART:KPROF)
    CALL VERINTAD(KPROMA,KSTART,KPROF,KFLEV,ZSPTBFE,ZSPTBOUT,0)
    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        PSPT0M(JROF)=PSPT0M(JROF)-PDTS2*VRDETAH(JLEV)*&
         &PVT5(JROF,JLEV)*PVDELB(JLEV)*ZSPTBFE(JROF,JLEV)
        PVT0(JROF,JLEV)=PVT0(JROF,JLEV)-PDTS2*VRDETAH(JLEV)*&
         & ZSPTBFE(JROF,JLEV)*PVDELB(JLEV)*PSPT5M(JROF)
        PSPT0L(JROF)=PSPT0L(JROF)-PDTS2*VRDETAH(JLEV)*&
         & PUT5(JROF,JLEV)*PVDELB(JLEV)*ZSPTBFE(JROF,JLEV)
        PUT0(JROF,JLEV)=PUT0(JROF,JLEV)-PDTS2*VRDETAH(JLEV)*&
         & ZSPTBFE(JROF,JLEV)*PVDELB(JLEV)*PSPT5L(JROF)
        ZUSPS0(JROF)=ZUSPS0(JROF)-PDTS2*VRDETAH(JLEV)*&
         & PDELP5(JROF,JLEV)*PDIVT5(JROF,JLEV)*ZSPTBFE(JROF,JLEV)
        PDIVT0(JROF,JLEV)=PDIVT0(JROF,JLEV)-PDTS2*VRDETAH(JLEV)*&
         & PDELP5(JROF,JLEV)*ZSPTBFE(JROF,JLEV)*ZUSPS5(JROF)
        PDELP0(JROF,JLEV)=PDELP0(JROF,JLEV)-PDTS2*VRDETAH(JLEV)*&
         & ZSPTBFE(JROF,JLEV)*PDIVT5(JROF,JLEV)*ZUSPS5(JROF)
      ENDDO
    ENDDO

  ELSE

    DO JROF=KSTART,KPROF
      PSDIV0(JROF)=PSDIV0(JROF)+PBDT(JROF)*PSPSI(JROF)
      ZUSPS0(JROF)=ZUSPS0(JROF)-PDTS2*PEVEL5(JROF,KFLEV)*ZSPTB(JROF)
      PEVEL(JROF,KFLEV)=PEVEL(JROF,KFLEV)-PDTS2*ZUSPS5(JROF)*ZSPTB(JROF)
      ZUSPS0(JROF)=ZUSPS0(JROF)+PDTS2*PEVEL5(JROF,0)*ZSPTB(JROF)
      PEVEL(JROF,0)=PEVEL(JROF,0)+PDTS2*ZUSPS5(JROF)*ZSPTB(JROF)
    ENDDO

    DO JLEV=1,KFLEV
      DO JROF=KSTART,KPROF
        PDELP0(JROF,JLEV)=PDELP0(JROF,JLEV)-PDTS2*&
         &PDIVT5(JROF,JLEV)*ZUSPS5(JROF)*ZSPTB(JROF)
        PDIVT0(JROF,JLEV)=PDIVT0(JROF,JLEV)-PDTS2*&
         &PDELP5(JROF,JLEV)*ZUSPS5(JROF)*ZSPTB(JROF)
        ZUSPS0(JROF)=ZUSPS0(JROF)-PDTS2*&
         &PDELP5(JROF,JLEV)*PDIVT5(JROF,JLEV)*ZSPTB(JROF)
        PUT0(JROF,JLEV)=PUT0(JROF,JLEV)-PDTS2*&
         &PVDELB(JLEV)*PSPT5L(JROF)*ZSPTB(JROF)
        PVT0(JROF,JLEV)=PVT0(JROF,JLEV)-PDTS2*&
         &PVDELB(JLEV)*PSPT5M(JROF)*ZSPTB(JROF)
        PSPT0L(JROF)=PSPT0L(JROF)-PDTS2*&
         &PUT5(JROF,JLEV)*PVDELB(JLEV)*ZSPTB(JROF)
        PSPT0M(JROF)=PSPT0M(JROF)-PDTS2*&
         &PVT5(JROF,JLEV)*PVDELB(JLEV)*ZSPTB(JROF)
      ENDDO
    ENDDO

  ENDIF

ELSE         !!! TL/AD NOT DONE FOR THREE-TIME-LEVEL SCHEME !!!

  CALL ABOR1(' LATTES, TL/AD NOT DONE FOR THREE-TIME-LEVEL SCHEME')

ENDIF

DO JROF=KSTART,KPROF
  PRES0(JROF,KFLEV)=&
   &PRES0(JROF,KFLEV)-ZUSPS0(JROF)/(PRES5(JROF,KFLEV)**2)
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LATTESAD



