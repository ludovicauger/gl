SUBROUTINE LATTES(CDCONF,LDFULLIMP &
                 &,KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN &
                 &,KLOSP,KVLAG,PDT,PDTS2,PBDT,PXI,PBCOR_VERT &
                 &,PCMSLP0,PTSUR,PVP00,PRD &
                 &,KSTEP,LDTWOTL,LDDAORG,LDVENIN,LDSETTLS &
                 &,PESGP,PESGM &
                 &,PVDELB,POROG,POROGL,POROGM &
                 &,PSDIV0,PSDIV9,PSDVBC,PDELP0,PRES0 &
                 &,PUT0,PVT0,PDIVT0,PSPT0,PSPT0L,PSPT0M,PSPT9 &
                 &,PSPNLT9,PDACT99,PCL0,PX0,PCL9,PDACL9,PX9 &
                 &,PSPT1,PSPSI &
                 &)

#ifdef DOC
!**** *LATTES*   Semi-Lagrangian scheme.
!                Computation of the t and t-dt useful quantities
!                 at grid-points. Equations for bi-dimensional
!                 variables (continuity equation).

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

!**   Interface.
!     ----------
!        *CALL* *LATTES(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          CDCONF  - Configuration
!          LDFULLIMP - predictor-corrector timestepping activated
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of work.
!          KPROF   - depth of work.
!          KFLEV   - number of layers.
!          KFLSA   - lower number of layer for arrays with extra-layers.
!          KFLEN   - upper number of layer for arrays with extra-layers.
!          KLOSP   - 0 or 1: ln(ps) or ps as prognostic variable in
!                    continuity equation.
!          KVLAG   - type of SL discretisation for continuity equation.
!          PDT     - time step for the first time-integration step of
!                    a leap-frog scheme or all time-integration steps of
!                    a two-time level scheme; 2*time step for the following
!                    time-integration steps of a leap-frog scheme.
!          PDTS2   - 0.5*PDT.
!          PBDT    - zbt if semi-implicit scheme with unreduced
!                    divergence, zbt*(c**2/GM**2) if semi-implicit
!                    scheme with reduced divergence, where zbt
!                    is equal to PDTS2*BETADT (BETADT is in YOMDYN) or zero
!                    according to the value of CDCONF.
!          PXI     - coeff. for "alternative averaging" in 2TL scheme
!          PBCOR_VERT    - decentring parameter
!          PCMSLP0 - Coefficient for Tanguay/Ritchie modification.
!          PTSUR   - Standard surface temperature.
!          PVP00   - Standard surface pressure.
!          PRD     - Dry air constant.
!          KSTEP   - Number of the current time-step.
!          LDTWOTL - .T./.F.: Two-time level/Three-time level SL scheme.
!          LDDAORG - .T./.F.: Doubly spatially averaged orography/no double  
!                    spatial averaging of orography. 
!          LDVENIN - .T./.F.: Vertical non-interpolating/Vertical interpolating
!                    semi-lagrangian scheme.
!          LDSETTLS- .T./.F.: Stable/Conventional extrapolations for SL2TL.
!          PESGP   - (1 + uncentering factor).
!          PESGM   - (1 - uncentering factor).
!          PVDELB  - (Delta B) on layers (p=A+B*ps).
!          POROG   - Orography.
!          POROGL  - Zonal derivative of orography.
!          POROGM  - Meridian derivative of orography.
!          PSDIV0  - semi-implicit term at time t for continuity equation
!                    (Nu*D).
!          PSDIV9  - semi-implicit term at time t-dt for continuity equation
!                    (Nu*D).
!          PSDVBC  - vertical integral of divergence computed in "gpcty",
!                    including the "lrubc" and "delta m=1" contributions
!                    of (ETADOT dP/dETA).
!          PDELP0  - pressure depths (Delta p) on layers at t.
!          PRES0   - pressure on an interlayer at t.
!          PUT0    - U-component of the wind at t.
!          PVT0    - V-component of the wind at t.
!          PDIVT0  - divergence at t.
!          PSPT0   - ps (KLOSP=1) or ln(ps) (KLOSP=0) at t.
!          PSPT0L  - zonal derivative of the pressure
!                    prognostic variable at t (ps or ln(ps)).
!          PSPT0M  - meridian derivative of the pressure
!                    prognostic variable at t (ps or ln(ps)).
!          PSPT9   - ps (KLOSP=1) or ln(ps) (KLOSP=0) at t-dt.

!        INPUT/OUTPUT:
!          PSPNLT9 - nonlinear term in continuity-equn at t-dt.
!          PDACT99 - 3D corrective term for doubly sp.averaged orography 
!                    in continuity equation at t-dt.
!          PCL0    - 3D semi-lagrangian quantity to be interpolated at the
!                    medium point for the continuity equation.
!          PX0     - 2D semi-lagrangian quantity to be interpolated at the
!                    medium point if KVLAG=1, or second quantity to be
!                    interpolated (linearly) at the origin point if KVLAG=3 for
!                    the continuity equation.
!          PCL9    - 3D semi-lagrangian quantity to be interpolated at the
!                    origin point for the continuity equation.
!          PDACL9  - 3D semi-lagrangian quantity to be interpolated at the
!                    origin point for doubly sp.averaged orography 
!                    in the continuity equation.
!          PX9     - 2D semi-lagrangian quantity to be interpolated at the
!                    origin point for the continuity equation.
!          PSPT1   - t+dt term and other final point terms
!                    for the continuity equation.

!        OUTPUT:
!          PSPSI   - Part of the t semi-implicit term evaluated at the
!                    final point in the continuity equation, match with
!                    the notation [ - beta (Delta t/2) "cursive B" ] of the
!                    documentation..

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
!        K. YESSAD (METEO FRANCE/CNRM/GMAP) after old parts 3.3 et 3.4 
!        of LACDYN. 
!        DO loops have been updated according to F90 norms.

!     Modifications.
!     --------------
!        Original : AUGUST 1995.
!        Clive Temperton 96-03-06 : removal of time-filtering in 2TL scheme
!        Clive Temperton 96-04-16 : "alternative averaging" in 2TL scheme
!        Modified OCT 1996 by K. YESSAD: removal of variable uncentering,
!          arrays PESGP, PESGM, PESGA, PESAP, PESAM, PESAA become scalar.
!        C. Temperton 97-02-24: modified first timestep when XIDT>0
!        D. Dvorak    98-03-12: radiative upper boundary condition ("lrubc").
!        K. YESSAD (July 1998): cleaning
!         - rewriting of option "lrubc" in a manner more consistent with
!           the writing of option "ndpsfi=1".
!         - removal of option NODEC=2
!         - merge of VESLA and VESL into VESL
!         - clearer writing of options LSETTLS=T/F
!         - clearer writing of options XIDT>0/VESL>0
!         - add uncentering in the stable extrapolation (under LDSETTLS)
!           when VESL>0 to avoid instability in the momentum equation.
!         - PVIDT0 renamed into PDIVT0.
!         - rewrite code in a more vectorisable way.
!        Modified 99-03-31 by P. SMOLIKOVA: option LRDAORG (double averaging).
!        C. Temperton 00-02-07: removed redundant use of PX0 when NVLAG=3
!        K. YESSAD (Nov 1999): cleaning
!         - PSDIV0 and PSDIV9 have now one dimension.
!         - replace "pevel" by "psdvbc" in "lattes" to avoid the re-computation
!           of a vertical integral of divergence already computed in "gpcty".
!         - recode SL3TL like SL2TL.
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

IMPLICIT NONE


!     INPUT:
CHARACTER*1 CDCONF
LOGICAL,INTENT(IN) :: LDFULLIMP
INTEGER_M,INTENT(IN) ::  KPROMA
INTEGER_M,INTENT(IN) ::  KSTART
INTEGER_M,INTENT(IN) ::  KPROF
INTEGER_M,INTENT(IN) ::  KFLEV
INTEGER_M,INTENT(IN) ::  KFLSA
INTEGER_M,INTENT(IN) ::  KFLEN
INTEGER_M,INTENT(IN) ::  KLOSP
INTEGER_M,INTENT(IN) ::  KVLAG
REAL_B,INTENT(IN) ::  PDT
REAL_B,INTENT(IN) ::  PDTS2
REAL_B,INTENT(IN) ::  PBDT(KPROMA)
REAL_B,INTENT(IN) ::  PXI
REAL_B,INTENT(IN) ::  PBCOR_VERT
REAL_B,INTENT(IN) ::  PCMSLP0
REAL_B,INTENT(IN) ::  PTSUR
REAL_B,INTENT(IN) ::  PVP00
REAL_B,INTENT(IN) ::  PRD
INTEGER_M,INTENT(IN) ::  KSTEP
LOGICAL,INTENT(IN) ::  LDTWOTL
LOGICAL,INTENT(IN) ::  LDDAORG
LOGICAL,INTENT(IN) ::  LDVENIN
LOGICAL,INTENT(IN) ::  LDSETTLS
REAL_B,INTENT(IN) ::  PESGP
REAL_B,INTENT(IN) ::  PESGM
REAL_B,INTENT(IN) ::  PVDELB(KFLEV)
REAL_B,INTENT(IN) ::  POROG(KPROMA)
REAL_B,INTENT(IN) ::  POROGL(KPROMA)
REAL_B,INTENT(IN) ::  POROGM(KPROMA)
REAL_B,INTENT(IN) ::  PSDIV0(KPROMA)
REAL_B,INTENT(IN) ::  PSDIV9(KPROMA)
REAL_B,INTENT(IN) ::  PSDVBC(KPROMA,0:KFLEV)
REAL_B,INTENT(IN) ::  PDELP0(KPROMA,0:KFLEV+1)
REAL_B,INTENT(IN) ::  PRES0(KPROMA,0:KFLEV)
REAL_B,INTENT(IN) ::  PUT0(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PVT0(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PDIVT0(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSPT0(KPROMA)
REAL_B,INTENT(IN) ::  PSPT0L(KPROMA)
REAL_B,INTENT(IN) ::  PSPT0M(KPROMA)
REAL_B,INTENT(IN) ::  PSPT9(KPROMA)

!     INPUT/OUTPUT:
REAL_B,INTENT(INOUT) ::  PSPNLT9(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PDACT99(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PCL0(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PX0(KPROMA)
REAL_B,INTENT(INOUT) ::  PCL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PDACL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PX9(KPROMA)
REAL_B,INTENT(INOUT) ::  PSPT1(KPROMA)

!     OUTPUT:
REAL_B,INTENT(OUT) ::  PSPSI(KPROMA)

!     LOCAL:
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
!     For doubly sp.averaged orography (LDDAORG):
!     * ZDACT0 is the Tanguay-Ritchie term in the continuity equation 
!       at time t, match with the notation [1/4 (Delta t) "cursive" A'] 
!       of the documentation.
REAL_B :: ZDACT0(KPROMA)
REAL_B :: ZMOY1SP(KPROMA)
REAL_B :: ZMOYSPNL(KPROMA)
REAL_B :: ZSPNLT0(KPROMA)
REAL_B :: ZSPTB(KPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF

!     LOCAL REAL SCALARS
REAL_B :: ZCMSLP, ZXIGM, ZXIGP, ZBC1, ZBC2

LOGICAL LLCT,LLCNT


!     ------------------------------------------------------------------

!*       *   Preliminary initialisations.

IF(LDFULLIMP)THEN
  ZBC1=2.-2.*PBCOR_VERT
  ZBC2=2.-ZBC1
  LLCT=CDCONF.EQ.'T'
  LLCNT=CDCONF.NE.'T'
ELSE
  LLCT=.FALSE.
  LLCNT=.FALSE.
ENDIF

IF (KLOSP == 0) THEN
  ZCMSLP=PCMSLP0/(PRD*PTSUR)
  ZSPTB(KSTART:KPROF)=PSDVBC(KSTART:KPROF,KFLEV)/PRES0(KSTART:KPROF,KFLEV)
ELSEIF (KLOSP == 1) THEN
  ZCMSLP=PCMSLP0*PVP00/(PRD*PTSUR)
  ZSPTB(KSTART:KPROF)=PSDVBC(KSTART:KPROF,KFLEV)
ENDIF

IF (KSTEP <= 0) THEN
  ZXIGM=(_ONE_-PXI)
  ZXIGP=(_ONE_+PXI)
ELSE
  ZXIGM=(_ONE_+PXI)
  ZXIGP=(_ONE_+PXI)
ENDIF

!*       *   Continuity equation.

IF (LDTWOTL) THEN

  DO JROF=KSTART,KPROF
    PSPSI(JROF)=PBDT(JROF)*PSDIV0(JROF)
    ZSPTB(JROF)=-PDTS2*ZSPTB(JROF)
  ENDDO

  IF (KVLAG == 1) THEN

    DO JLEV=1,KFLEV
      ZMOY1SP(KSTART:KPROF)=PDTS2*&
       &(PUT0(KSTART:KPROF,JLEV)&
       &*(PSPT0L(KSTART:KPROF)+ZCMSLP*POROGL(KSTART:KPROF))&
       &+PVT0(KSTART:KPROF,JLEV)&
       &*(PSPT0M(KSTART:KPROF)+ZCMSLP*POROGM(KSTART:KPROF)))&
       &+ZSPTB(KSTART:KPROF)
      IF (KSTEP <= 0) THEN
        ZMOYSPNL(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF)+PSPSI(KSTART:KPROF)
      ELSE
        IF (PXI > _ZERO_) THEN
          ZMOYSPNL(KSTART:KPROF)=1.5_JPRB*&
           &(ZMOY1SP(KSTART:KPROF)+(_ONE_+PXI)*PSPSI(KSTART:KPROF))&
           &-_HALF_*PSPNLT9(KSTART:KPROF,JLEV)
        ELSE
          ZMOYSPNL(KSTART:KPROF)=1.5_JPRB*&
           &(ZMOY1SP(KSTART:KPROF)+PSPSI(KSTART:KPROF))&
           &-_HALF_*PSPNLT9(KSTART:KPROF,JLEV)
        ENDIF
      ENDIF
      IF (PXI > _ZERO_) THEN
        PSPNLT9(KSTART:KPROF,JLEV)=ZMOY1SP(KSTART:KPROF)&
         &+(_ONE_+PXI)*PSPSI(KSTART:KPROF)
      ELSE
        PSPNLT9(KSTART:KPROF,JLEV)=ZMOY1SP(KSTART:KPROF)+PSPSI(KSTART:KPROF)
      ENDIF
      PCL0(KSTART:KPROF,JLEV)=PCL0(KSTART:KPROF,JLEV)&
       &+_TWO_*ZMOYSPNL(KSTART:KPROF)
    ENDDO

    IF (PXI > _ZERO_) THEN
      DO JROF=KSTART,KPROF
        PX9(JROF)=PX9(JROF)+PSPT0(JROF)+ZCMSLP*POROG(JROF)&
         &-ZXIGM*PSPSI(JROF)
        PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)-ZXIGP*PSPSI(JROF)
        PSPSI(JROF)=ZXIGP*PSPSI(JROF)
      ENDDO
    ELSE
      DO JROF=KSTART,KPROF
        PX9(JROF)=PX9(JROF)+PSPT0(JROF)+ZCMSLP*POROG(JROF)&
         &-PESGM*PSPSI(JROF)
        PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)-PESGP*PSPSI(JROF)
        PSPSI(JROF)=PESGP*PSPSI(JROF)
      ENDDO
    ENDIF

  ELSEIF (KVLAG == 2) THEN

    DO JLEV=1,KFLEV
      ZMOY1SP(KSTART:KPROF)=PDTS2*&
       &(PUT0(KSTART:KPROF,JLEV)&
       &*(PSPT0L(KSTART:KPROF)+ZCMSLP*POROGL(KSTART:KPROF))&
       &+PVT0(KSTART:KPROF,JLEV)&
       &*(PSPT0M(KSTART:KPROF)+ZCMSLP*POROGM(KSTART:KPROF)))&
       &+ZSPTB(KSTART:KPROF)
      IF (KSTEP <= 0) THEN
        ZMOYSPNL(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF)+PSPSI(KSTART:KPROF)
      ELSE
        IF (PXI > _ZERO_) THEN
          ZMOYSPNL(KSTART:KPROF)=1.5_JPRB*&
           &(ZMOY1SP(KSTART:KPROF)+(_ONE_+PXI)*PSPSI(KSTART:KPROF))&
           &-_HALF_*PSPNLT9(KSTART:KPROF,JLEV)
        ELSE
          ZMOYSPNL(KSTART:KPROF)=1.5_JPRB*&
           &(ZMOY1SP(KSTART:KPROF)+PSPSI(KSTART:KPROF))&
           &-_HALF_*PSPNLT9(KSTART:KPROF,JLEV)
        ENDIF
      ENDIF
      IF (PXI > _ZERO_) THEN
        PSPNLT9(KSTART:KPROF,JLEV)=ZMOY1SP(KSTART:KPROF)&
         &+(_ONE_+PXI)*PSPSI(KSTART:KPROF)
        PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)&
         &+ZMOYSPNL(KSTART:KPROF)
        PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
         &+PVDELB(JLEV)*ZMOYSPNL(KSTART:KPROF)
      ELSE
        PSPNLT9(KSTART:KPROF,JLEV)=ZMOY1SP(KSTART:KPROF)+PSPSI(KSTART:KPROF)
        PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)&
         &+PESGM*ZMOYSPNL(KSTART:KPROF)
        PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
         &+PESGP*PVDELB(JLEV)*ZMOYSPNL(KSTART:KPROF)
      ENDIF
    ENDDO

    IF (PXI > _ZERO_) THEN
      DO JROF=KSTART,KPROF
        PX9(JROF)=PX9(JROF)+PSPT0(JROF)+ZCMSLP*POROG(JROF)&
         &-ZXIGM*PSPSI(JROF)
        PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)-ZXIGP*PSPSI(JROF)
        PSPSI(JROF)=ZXIGP*PSPSI(JROF)
      ENDDO
    ELSE
      DO JROF=KSTART,KPROF
        PX9(JROF)=PX9(JROF)+PSPT0(JROF)+ZCMSLP*POROG(JROF)&
         &-PESGM*PSPSI(JROF)
        PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)-PESGP*PSPSI(JROF)
        PSPSI(JROF)=PESGP*PSPSI(JROF)
      ENDDO
    ENDIF

  ELSEIF (KVLAG == 3) THEN

    DO JLEV=1,KFLEV
      ZMOY1SP(KSTART:KPROF)=PDTS2*&
       &(PUT0(KSTART:KPROF,JLEV)&
       &*(PSPT0L(KSTART:KPROF)+ZCMSLP*POROGL(KSTART:KPROF))&
       &+PVT0(KSTART:KPROF,JLEV)&
       &*(PSPT0M(KSTART:KPROF)+ZCMSLP*POROGM(KSTART:KPROF)))&
       &+ZSPTB(KSTART:KPROF)
      IF (LDDAORG) THEN
        ZDACT0(KSTART:KPROF)=_HALF_*PDTS2*ZCMSLP*&
         &(PUT0(KSTART:KPROF,JLEV)*POROGL(KSTART:KPROF)&
         &+PVT0(KSTART:KPROF,JLEV)*POROGM(KSTART:KPROF))
      ENDIF
      IF (KSTEP <= 0) THEN
        ZMOYSPNL(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF)+PSPSI(KSTART:KPROF)
        ZSPNLT0(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF)+PSPSI(KSTART:KPROF)
      ELSE
        IF (PXI > _ZERO_) THEN
          IF (LDSETTLS) THEN
            ZMOYSPNL(KSTART:KPROF)=_TWO_*&
             &(ZMOY1SP(KSTART:KPROF)+(_ONE_+PXI)*PSPSI(KSTART:KPROF))&
             &-PSPNLT9(KSTART:KPROF,JLEV)
            ZSPNLT0(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF)&
             &+(_ONE_+PXI)*PSPSI(KSTART:KPROF)
          ELSE
            ZMOYSPNL(KSTART:KPROF)=1.5_JPRB*&
             &(ZMOY1SP(KSTART:KPROF)+(_ONE_+PXI)*PSPSI(KSTART:KPROF))&
             &-_HALF_*PSPNLT9(KSTART:KPROF,JLEV)
          ENDIF
        ELSE
          IF (LDSETTLS) THEN
            ZMOYSPNL(KSTART:KPROF)=(_ONE_+PESGM)*&
             &(ZMOY1SP(KSTART:KPROF)+PSPSI(KSTART:KPROF))&
             &-PSPNLT9(KSTART:KPROF,JLEV)
            ZSPNLT0(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF)+PSPSI(KSTART:KPROF)
          ELSE
            ZMOYSPNL(KSTART:KPROF)=1.5_JPRB*&
             &(ZMOY1SP(KSTART:KPROF)+PSPSI(KSTART:KPROF))&
             &-_HALF_*PSPNLT9(KSTART:KPROF,JLEV)
          ENDIF
        ENDIF
      ENDIF
      IF (PXI > _ZERO_) THEN
        PSPNLT9(KSTART:KPROF,JLEV)=ZMOY1SP(KSTART:KPROF)&
         &+(_ONE_+PXI)*PSPSI(KSTART:KPROF)
        IF (LDSETTLS) THEN
          PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)&
           &+ZMOYSPNL(KSTART:KPROF)&
           &-ZXIGM*PSPSI(KSTART:KPROF)
          PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
           &+PVDELB(JLEV)*ZSPNLT0(KSTART:KPROF)
          IF (LDDAORG) THEN
            PDACL9(KSTART:KPROF,JLEV)=PDACL9(KSTART:KPROF,JLEV)&
             &-ZDACT0(KSTART:KPROF)
            IF (KSTEP > 0) THEN
              PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
               &+PVDELB(JLEV)*ZDACT0(KSTART:KPROF)
              PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)&
               &-PDACT99(KSTART:KPROF,JLEV)
            ENDIF
            PDACT99(KSTART:KPROF,JLEV)=ZDACT0(KSTART:KPROF)
          ENDIF
        ELSE
          PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)&
           &+ZMOYSPNL(KSTART:KPROF)&
           &-ZXIGM*PSPSI(KSTART:KPROF)
          PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
           &+PVDELB(JLEV)*ZMOYSPNL(KSTART:KPROF)
        ENDIF
      ELSE
        PSPNLT9(KSTART:KPROF,JLEV)=ZMOY1SP(KSTART:KPROF)+PSPSI(KSTART:KPROF)
        IF (LDSETTLS) THEN
          PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)&
           &+ZMOYSPNL(KSTART:KPROF)&
           &-PESGM*PSPSI(KSTART:KPROF)
          PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
           &+PESGP*PVDELB(JLEV)*ZSPNLT0(KSTART:KPROF)
          IF (LDDAORG) THEN
!           * Uncentering not currently added.
            PDACL9(KSTART:KPROF,JLEV)=PDACL9(KSTART:KPROF,JLEV)&
             &-ZDACT0(KSTART:KPROF)
            IF (KSTEP > 0) THEN
              PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
               &+PVDELB(JLEV)*ZDACT0(KSTART:KPROF)
              PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)&
               &-PDACT99(KSTART:KPROF,JLEV)
            ENDIF
            PDACT99(KSTART:KPROF,JLEV)=ZDACT0(KSTART:KPROF)
          ENDIF
        ELSE
          PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)&
           &+PESGM*ZMOYSPNL(KSTART:KPROF)&
           &-PESGM*PSPSI(KSTART:KPROF)
          PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
           &+PESGP*PVDELB(JLEV)*ZMOYSPNL(KSTART:KPROF)
        ENDIF
      ENDIF

    ENDDO

    IF (PXI > _ZERO_) THEN
      DO JROF=KSTART,KPROF
        PX9(JROF)=PX9(JROF)+PSPT0(JROF)+ZCMSLP*POROG(JROF)
        PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)-ZXIGP*PSPSI(JROF)
        PSPSI(JROF)=ZXIGP*PSPSI(JROF)
      ENDDO
    ELSE
      DO JROF=KSTART,KPROF
        PX9(JROF)=PX9(JROF)+PSPT0(JROF)+ZCMSLP*POROG(JROF)
        PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)-PESGP*PSPSI(JROF)
        PSPSI(JROF)=PESGP*PSPSI(JROF)
      ENDDO
    ENDIF

  ELSEIF (KVLAG == 4) THEN

    DO JLEV=1,KFLEV
      ZMOY1SP(KSTART:KPROF)=PDTS2*&
       &(PUT0(KSTART:KPROF,JLEV)&
       &*(PSPT0L(KSTART:KPROF)+ZCMSLP*POROGL(KSTART:KPROF))&
       &+PVT0(KSTART:KPROF,JLEV)&
       &*(PSPT0M(KSTART:KPROF)+ZCMSLP*POROGM(KSTART:KPROF)))&
       &+ZSPTB(KSTART:KPROF)
      IF(LLCNT) THEN
        PSPNLT9(KSTART:KPROF,JLEV)=ZMOY1SP(KSTART:KPROF)
        PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)&
         &+ ZBC1*ZMOY1SP(KSTART:KPROF)
      ELSE
        PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV) &
         &+ ZBC1*PSPNLT9(KSTART:KPROF,JLEV)
      ENDIF
      PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
       &+PVDELB(JLEV)*ZMOY1SP(KSTART:KPROF)*ZBC2
    ENDDO

    DO JROF=KSTART,KPROF
      IF(LLCNT) THEN
        PX9(JROF)=PSPT0(JROF)+ZCMSLP*POROG(JROF)+PX9(JROF)
      ELSE
        PX9(JROF)=PSPT9(JROF)+ZCMSLP*POROG(JROF)+PX9(JROF)
      ENDIF
      PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)
    ENDDO

  ENDIF

ELSE

  DO JROF=KSTART,KPROF
    PSPSI(JROF)=PBDT(JROF)*PSDIV0(JROF)
    ZSPTB(JROF)=-PDTS2*ZSPTB(JROF)
  ENDDO

  IF (KVLAG == 1) THEN

    DO JLEV=1,KFLEV
      ZMOY1SP(KSTART:KPROF)=PDTS2*&
       &(PUT0(KSTART:KPROF,JLEV)&
       &*(PSPT0L(KSTART:KPROF)+ZCMSLP*POROGL(KSTART:KPROF))&
       &+PVT0(KSTART:KPROF,JLEV)&
       &*(PSPT0M(KSTART:KPROF)+ZCMSLP*POROGM(KSTART:KPROF)))&
       &+ZSPTB(KSTART:KPROF)
      ZMOYSPNL(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF)+PSPSI(KSTART:KPROF)
      PCL0(KSTART:KPROF,JLEV)=PCL0(KSTART:KPROF,JLEV)&
       &+_TWO_*ZMOYSPNL(KSTART:KPROF)
    ENDDO

    DO JROF=KSTART,KPROF
      PX9(JROF)=PX9(JROF)+PSPT9(JROF)+ZCMSLP*POROG(JROF)&
       &-PESGM*PBDT(JROF)*PSDIV9(JROF)
      PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)-PESGP*PSPSI(JROF)
      PSPSI(JROF)=PESGP*PSPSI(JROF)
    ENDDO

  ELSEIF (KVLAG == 2) THEN

    DO JLEV=1,KFLEV
      ZMOY1SP(KSTART:KPROF)=PDTS2*&
       &(PUT0(KSTART:KPROF,JLEV)&
       &*(PSPT0L(KSTART:KPROF)+ZCMSLP*POROGL(KSTART:KPROF))&
       &+PVT0(KSTART:KPROF,JLEV)&
       &*(PSPT0M(KSTART:KPROF)+ZCMSLP*POROGM(KSTART:KPROF)))&
       &+ZSPTB(KSTART:KPROF)
      ZMOYSPNL(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF)+PSPSI(KSTART:KPROF)
      PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)&
       &+PESGM*ZMOYSPNL(KSTART:KPROF)
      PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
       &+PESGP*PVDELB(JLEV)*ZMOYSPNL(KSTART:KPROF)
    ENDDO

    DO JROF=KSTART,KPROF
      PX9(JROF)=PX9(JROF)+PSPT9(JROF)+ZCMSLP*POROG(JROF)&
       &-PESGM*PBDT(JROF)*PSDIV9(JROF)
      PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)-PESGP*PSPSI(JROF)
      PSPSI(JROF)=PESGP*PSPSI(JROF)
    ENDDO

    IF (LDVENIN) THEN
      DO JLEV=1,KFLEV
        DO JROF=KSTART,KPROF
          PCL9(JROF,JLEV)=PCL9(JROF,JLEV)+PX9(JROF)
        ENDDO
      ENDDO
    ENDIF

  ELSEIF (KVLAG == 3) THEN

    DO JLEV=1,KFLEV
      ZMOY1SP(KSTART:KPROF)=PDTS2*&
       &(PUT0(KSTART:KPROF,JLEV)&
       &*(PSPT0L(KSTART:KPROF)+ZCMSLP*POROGL(KSTART:KPROF))&
       &+PVT0(KSTART:KPROF,JLEV)&
       &*(PSPT0M(KSTART:KPROF)+ZCMSLP*POROGM(KSTART:KPROF)))&
       &+ZSPTB(KSTART:KPROF)
      ZMOYSPNL(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF)+PSPSI(KSTART:KPROF)
      PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)&
       &+PESGM*ZMOYSPNL(KSTART:KPROF)&
       &-PESGM*PBDT(KSTART:KPROF)*PSDIV9(KSTART:KPROF)
      PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
       &+PESGP*PVDELB(JLEV)*ZMOYSPNL(KSTART:KPROF)
    ENDDO

    DO JROF=KSTART,KPROF
      PX9(JROF)=PX9(JROF)+PSPT9(JROF)+ZCMSLP*POROG(JROF)
      PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)-PESGP*PSPSI(JROF)
      PSPSI(JROF)=PESGP*PSPSI(JROF)
    ENDDO

  ENDIF

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LATTES

