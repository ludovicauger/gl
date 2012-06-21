SUBROUTINE LATTES(CDCONF,LDFULLIMP,LDVERCOR &
                 &,KPROMA,KPROMVC,KSTART,KPROF,KFLEV,KFLSA,KFLEN &
                 &,KVLAG,PDTS2,PBDT,PXI,PBCOR_VERT &
                 &,PCMSLP0,PTSUR,PRD &
                 &,KSTEP,LDTWOTL &
                 &,LDSETTLS &
                 &,PESGP,PESGM &
                 &,PVCRSSA0F,PVCASRS0F,PVCASRS0H &
                 &,PVDELB,POROG,POROGL,POROGM &
                 &,PSDIV0,PSDIV9,PSDVBC,PRES0 &
                 &,PUT0,PVT0,PSPT0,PSPT0L,PSPT0M,PSPT9 &
                 &,PSPNLT9,PCL9,PX9 &
                 &,PSPT1,PB2VCVWEI,PSPSI &
                 &,CDLOCK)

#ifdef DOC
!**** *LATTES*   Semi-Lagrangian scheme.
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

!**   Interface.
!     ----------
!        *CALL* *LATTES(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          CDCONF      - Configuration
!          LDFULLIMP   - predictor-corrector timestepping activated
!          LDVERCOR    - .T./.F.: thin layer hypothesis relaxed/applied.
!          KPROMA      - horizontal dimension.
!          KPROMVC     - horizontal dim. for arrays used only if "lvercor=T".
!          KSTART      - first element of work.
!          KPROF       - depth of work.
!          KFLEV       - number of layers.
!          KFLSA       - lower number of layer for arrays with extra-layers.
!          KFLEN       - upper number of layer for arrays with extra-layers.
!          KVLAG       - type of SL discretisation for continuity equation.
!          PDTS2       - 0.5*"pdt", where "pdt" =
!                        time step for the first time-integration step of
!                        a leap-frog scheme or all time-integration steps of
!                        a two-time level scheme; 2*time step for the following
!                        time-integration steps of a leap-frog scheme.
!          PBDT        - zbt if semi-implicit scheme with unreduced
!                        divergence, zbt*(c**2/GM**2) if semi-implicit
!                        scheme with reduced divergence, where zbt
!                        is equal to PDTS2*BETADT (BETADT is in YOMDYN) or zero
!                        according to the value of CDCONF.
!          PXI         - coeff. for "alternative averaging" in 2TL scheme
!          PBCOR_VERT  - decentring parameter for predictor-corrector scheme.
!          PCMSLP0     - Coefficient for Tanguay/Ritchie modification.
!          PTSUR       - Standard surface temperature.
!          PRD         - Dry air constant.
!          KSTEP       - Number of the current time-step.
!          LDTWOTL     - .T./.F.: Two-time level/Three-time level SL scheme.
!          LDSETTLS    - .T./.F.: Stable/Conventional extrapolations for SL2TL.
!          PESGP       - (1 + uncentering factor).
!          PESGM       - (1 - uncentering factor).
!          PVCRSSA0F   - "rs/a" on layers at t.
!          PVCASRS0F   - "a/rs" on layers at t.
!          PVCASRS0H   - "a/rs" on interlayers at t.
!          PVDELB      - (Delta B) on layers (prehyd = A+B*prehyds).
!          POROG       - surface orography.
!          POROGL      - zonal component of "rssavnabla(surf orography)"
!          POROGM      - meridian component of "rssavnabla(surf orography)"
!          PSDIV0      - SI term at time t for continuity equation (Nu*D).
!          PSDIV9      - SI term at time t-dt for continuity equation (Nu*D).
!          PSDVBC      - vertical integral of divergence computed in "gpcty",
!                        including the "lrubc" and "delta m=1" contributions
!                        of (etadot d prehyd/d eta).
!          PRES0       - hydrostatic pressure on an interlayer at t.
!          PUT0        - U-component of the wind at t.
!          PVT0        - V-component of the wind at t.
!          PSPT0       - ln(prehyds) at t.
!          PSPT0L      - zonal component of "rssavnabla ln(prehyds)".
!          PSPT0M      - meridian component of "rssavnabla ln(prehyds)".
!          PSPT9       - ln(prehyds) at t-dt.

!        INPUT/OUTPUT:
!          PSPNLT9     - nonlinear term in continuity-equn at t-dt.
!          PCL9        - 3D SL quantity to be interpolated at O
!                        for the continuity equation.
!          PX9         - 2D SL quantity to be interpolated at O
!                        for the continuity equation.
!          PSPT1       - t+dt term and other final point terms
!                        for the continuity equation.
!          PB2VCVWEI   - weight for vertical integrals, at "t", on layers.

!        OUTPUT:
!          PSPSI       - Part of the t semi-implicit term evaluated at the
!                        final point in the continuity equation, match with
!                        the notation [ - beta (Delta t/2) "cursive B" ] of the
!                        documentation.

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
!        Modified 01-06-22 by K. YESSAD:
!         - relaxation of thin layer hypothesis.
!         - correct false or ambiguous comments.
!        Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        R. El Khatib : 01-08-07 Pruning options
!        D.Salmond (15-10-01) FULLIMP mods
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

USE YOMCVER  , ONLY : LVERTFE
USE YOMGEM   , ONLY : VRDETAH

IMPLICIT NONE

! * INPUT:
CHARACTER*1 CDCONF
LOGICAL,INTENT(IN) :: LDFULLIMP
LOGICAL,INTENT(IN) :: LDVERCOR
INTEGER_M,INTENT(IN) ::  KPROMA
INTEGER_M,INTENT(IN) ::  KPROMVC
INTEGER_M,INTENT(IN) ::  KSTART
INTEGER_M,INTENT(IN) ::  KPROF
INTEGER_M,INTENT(IN) ::  KFLEV
INTEGER_M,INTENT(IN) ::  KFLSA
INTEGER_M,INTENT(IN) ::  KFLEN
INTEGER_M,INTENT(IN) ::  KVLAG
REAL_B,INTENT(IN) ::  PDTS2
REAL_B,INTENT(IN) ::  PBDT(KPROMA)
REAL_B,INTENT(IN) ::  PXI
REAL_B,INTENT(IN) ::  PBCOR_VERT
REAL_B,INTENT(IN) ::  PCMSLP0
REAL_B,INTENT(IN) ::  PTSUR
REAL_B,INTENT(IN) ::  PRD
INTEGER_M,INTENT(IN) ::  KSTEP
LOGICAL,INTENT(IN) ::  LDTWOTL
LOGICAL,INTENT(IN) ::  LDSETTLS
REAL_B,INTENT(IN) ::  PESGP
REAL_B,INTENT(IN) ::  PESGM
REAL_B,INTENT(IN) ::  PVCRSSA0F(KPROMVC,KFLEV)
REAL_B,INTENT(IN) ::  PVCASRS0F(KPROMVC,KFLEV)
REAL_B,INTENT(IN) ::  PVCASRS0H(KPROMVC,KFLEV)
REAL_B,INTENT(IN) ::  PVDELB(KFLEV)
REAL_B,INTENT(IN) ::  POROG(KPROMA)
REAL_B,INTENT(IN) ::  POROGL(KPROMA)
REAL_B,INTENT(IN) ::  POROGM(KPROMA)
REAL_B,INTENT(IN) ::  PSDIV0(KPROMA)
REAL_B,INTENT(IN) ::  PSDIV9(KPROMA)
REAL_B,INTENT(IN) ::  PSDVBC(KPROMA,0:KFLEV)
REAL_B,INTENT(IN) ::  PRES0(KPROMA,0:KFLEV)
REAL_B,INTENT(IN) ::  PUT0(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PVT0(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PSPT0(KPROMA)
REAL_B,INTENT(IN) ::  PSPT0L(KPROMA)
REAL_B,INTENT(IN) ::  PSPT0M(KPROMA)
REAL_B,INTENT(IN) ::  PSPT9(KPROMA)

! * INPUT/OUTPUT:
REAL_B,INTENT(INOUT) ::  PSPNLT9(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PCL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PX9(KPROMA)
REAL_B,INTENT(INOUT) ::  PSPT1(KPROMA)
REAL_B,INTENT(INOUT) ::  PB2VCVWEI(KPROMVC,KFLEV)

! * OUTPUT:
REAL_B,INTENT(OUT) ::  PSPSI(KPROMA)

! * INPUT-TEST:
CHARACTER*6,INTENT(IN)    :: CDLOCK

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
REAL_B :: ZMOYSPNL(KPROMA)
REAL_B :: ZSPNLT0(KPROMA)
REAL_B :: ZSPNLT0FE(KPROMA,KFLEV)
REAL_B :: ZSPTB(KPROMA)
REAL_B :: ZSPT1(KPROMA,KFLEV+1)
REAL_B :: ZVWEI(KPROMA,KFLEV)
REAL_B :: ZVWEIM(KPROMA)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: JLEV, JROF

! * LOCAL REAL SCALARS:
REAL_B :: ZBC1, ZBC2, ZCMSLP, ZXIGM, ZXIGP

! * LOCAL LOGICAL SCALARS:
LOGICAL LLCNT

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LATTES') CALL ABOR1('LATTES: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       *   Preliminary initialisations.

IF(LDFULLIMP)THEN
  ZBC1=2.-2.*PBCOR_VERT
  ZBC2=2.-ZBC1
  LLCNT=CDCONF.NE.'T'
ELSE
  LLCNT=.FALSE.
ENDIF

ZCMSLP=PCMSLP0/(PRD*PTSUR)
ZSPTB(KSTART:KPROF)=PSDVBC(KSTART:KPROF,KFLEV)/PRES0(KSTART:KPROF,KFLEV)
IF (LDVERCOR) THEN
! * the vert integral of divergence has to be multiplied by "a**2/rs[surf]**2".
  ZSPTB(KSTART:KPROF)=ZSPTB(KSTART:KPROF)* &
   & PVCASRS0H(KSTART:KPROF,KFLEV)*PVCASRS0H(KSTART:KPROF,KFLEV)
ENDIF

IF (KSTEP <= 0) THEN
  ZXIGM=(_ONE_-PXI)
  ZXIGP=(_ONE_+PXI)
ELSE
  ZXIGM=(_ONE_+PXI)
  ZXIGP=(_ONE_+PXI)
ENDIF

IF (LDVERCOR) THEN
! * [vertical weight]_l =
!   {[delta B]_l (rs**2/a**2)_l} / {sum_k=1_to_k=L [delta B]_k (rs**2/a**2)_k}
  ZVWEIM(KSTART:KPROF)=_ZERO_
  DO JLEV=1,KFLEV
    ZVWEI(KSTART:KPROF,JLEV)=PVDELB(JLEV) &
     & *PVCRSSA0F(KSTART:KPROF,JLEV)*PVCRSSA0F(KSTART:KPROF,JLEV)
    ZVWEIM(KSTART:KPROF)=ZVWEIM(KSTART:KPROF)+ZVWEI(KSTART:KPROF,JLEV)
  ENDDO
  DO JLEV=1,KFLEV
    ZVWEI(KSTART:KPROF,JLEV)=ZVWEI(KSTART:KPROF,JLEV)/ZVWEIM(KSTART:KPROF)
  ENDDO
  PB2VCVWEI(KSTART:KPROF,1:KFLEV)=PB2VCVWEI(KSTART:KPROF,1:KFLEV) &
   & +ZVWEI(KSTART:KPROF,1:KFLEV)
ELSE
! * [vertical weight]_l = [delta B]_l
  DO JLEV=1,KFLEV
    ZVWEI(KSTART:KPROF,JLEV)=PVDELB(JLEV)
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*       *   Continuity equation.

IF (LDTWOTL) THEN

  DO JROF=KSTART,KPROF
    PSPSI(JROF)=PBDT(JROF)*PSDIV0(JROF)
    ZSPTB(JROF)=-PDTS2*ZSPTB(JROF)
  ENDDO

  IF (KVLAG == 2) THEN

    IF(LVERTFE) THEN
      CALL ABOR1(' LATTES: KVLAG=2 and LVERTFE are incompatible')
    ENDIF

    DO JLEV=1,KFLEV
      ZMOY1SP(KSTART:KPROF)=PDTS2*&
       &(PUT0(KSTART:KPROF,JLEV)&
       &*(PSPT0L(KSTART:KPROF)+ZCMSLP*POROGL(KSTART:KPROF))&
       &+PVT0(KSTART:KPROF,JLEV)&
       &*(PSPT0M(KSTART:KPROF)+ZCMSLP*POROGM(KSTART:KPROF)))
      IF (LDVERCOR) THEN
!       * multiply the semi-reduced derivatives by "a/rs".
        ZMOY1SP(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF) &
         &*PVCASRS0F(KSTART:KPROF,JLEV)
      ENDIF
      ZMOY1SP(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF) &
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
         &+ZVWEI(KSTART:KPROF,JLEV)*ZMOYSPNL(KSTART:KPROF)
      ELSE
        PSPNLT9(KSTART:KPROF,JLEV)=ZMOY1SP(KSTART:KPROF)+PSPSI(KSTART:KPROF)
        PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)&
         &+PESGM*ZMOYSPNL(KSTART:KPROF)
        PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
         &+PESGP*ZVWEI(KSTART:KPROF,JLEV)*ZMOYSPNL(KSTART:KPROF)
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

    IF(LVERTFE) THEN

      IF(LDVERCOR) THEN
        CALL ABOR1(' LATTES: LVERTFE not implemented for LDVERCOR')
      ENDIF
      IF(.NOT.LDSETTLS) THEN
        CALL ABOR1(' LATTES: LVERTFE not implemented for .NOT.LSETTLS')
      ENDIF
      IF(PXI > _ZERO_) THEN
        CALL ABOR1(' LATTES: LVERTFE not implemented for XID > _ZERO_')
      ENDIF
      DO JLEV=1,KFLEV
        ZMOY1SP(KSTART:KPROF)=PDTS2*&
         &(PUT0(KSTART:KPROF,JLEV)&
         &*(PSPT0L(KSTART:KPROF)+ZCMSLP*POROGL(KSTART:KPROF))&
         &+PVT0(KSTART:KPROF,JLEV)&
         &*(PSPT0M(KSTART:KPROF)+ZCMSLP*POROGM(KSTART:KPROF)))&
         &+ZSPTB(KSTART:KPROF)
        IF (KSTEP <= 0) THEN
          ZMOYSPNL(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF)+&
           &PSPSI(KSTART:KPROF)
        ELSE
          ZMOYSPNL(KSTART:KPROF)=(_ONE_+PESGM)*&
           &(ZMOY1SP(KSTART:KPROF)+PSPSI(KSTART:KPROF))&
           &-PSPNLT9(KSTART:KPROF,JLEV)
        ENDIF
        ZSPNLT0FE(KSTART:KPROF,JLEV)=(ZMOY1SP(KSTART:KPROF)+&
         &PSPSI(KSTART:KPROF))*PESGP*PVDELB(JLEV)*VRDETAH(JLEV)
        PSPNLT9(KSTART:KPROF,JLEV)=ZMOY1SP(KSTART:KPROF)+PSPSI(KSTART:KPROF)
        PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)&
         &+ZMOYSPNL(KSTART:KPROF)&
         &-PESGM*PSPSI(KSTART:KPROF)
      ENDDO
      CALL VERINT(KPROMA,KSTART,KPROF,KFLEV,ZSPNLT0FE,ZSPT1,0)
      PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)+ZSPT1(KSTART:KPROF,KFLEV+1)

    ELSE

      DO JLEV=1,KFLEV
        ZMOY1SP(KSTART:KPROF)=PDTS2*&
         &(PUT0(KSTART:KPROF,JLEV)&
         &*(PSPT0L(KSTART:KPROF)+ZCMSLP*POROGL(KSTART:KPROF))&
         &+PVT0(KSTART:KPROF,JLEV)&
         &*(PSPT0M(KSTART:KPROF)+ZCMSLP*POROGM(KSTART:KPROF)))
        IF (LDVERCOR) THEN
!         * multiply the semi-reduced derivatives by "a/rs".
          ZMOY1SP(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF) &
           &*PVCASRS0F(KSTART:KPROF,JLEV)
        ENDIF
        ZMOY1SP(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF) &
         &+ZSPTB(KSTART:KPROF)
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
             &+ZVWEI(KSTART:KPROF,JLEV)*ZSPNLT0(KSTART:KPROF)
          ELSE
            PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)&
             &+ZMOYSPNL(KSTART:KPROF)&
             &-ZXIGM*PSPSI(KSTART:KPROF)
            PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
             &+ZVWEI(KSTART:KPROF,JLEV)*ZMOYSPNL(KSTART:KPROF)
          ENDIF
        ELSE
          PSPNLT9(KSTART:KPROF,JLEV)=ZMOY1SP(KSTART:KPROF)+PSPSI(KSTART:KPROF)
          IF (LDSETTLS) THEN
            PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)&
             &+ZMOYSPNL(KSTART:KPROF)&
             &-PESGM*PSPSI(KSTART:KPROF)
            PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
             &+PESGP*ZVWEI(KSTART:KPROF,JLEV)*ZSPNLT0(KSTART:KPROF)
          ELSE
            PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)&
             &+PESGM*ZMOYSPNL(KSTART:KPROF)&
             &-PESGM*PSPSI(KSTART:KPROF)
            PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
             &+PESGP*ZVWEI(KSTART:KPROF,JLEV)*ZMOYSPNL(KSTART:KPROF)
          ENDIF
        ENDIF

      ENDDO

    ENDIF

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
       &*(PSPT0M(KSTART:KPROF)+ZCMSLP*POROGM(KSTART:KPROF)))
      IF (LDVERCOR) THEN
!       * multiply the semi-reduced derivatives by "a/rs".
        ZMOY1SP(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF) &
         &*PVCASRS0F(KSTART:KPROF,JLEV)
      ENDIF
      ZMOY1SP(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF) &
       &+ZSPTB(KSTART:KPROF)
      IF(LLCNT) THEN
        PSPNLT9(KSTART:KPROF,JLEV)=ZMOY1SP(KSTART:KPROF)
        PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)&
         &+ ZBC1*ZMOY1SP(KSTART:KPROF)
      ELSE
        PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV) &
         &+ ZBC1*PSPNLT9(KSTART:KPROF,JLEV)
      ENDIF
      IF (LVERTFE) THEN
!       * valid for ldvercor=false only.
        ZSPNLT0FE(KSTART:KPROF,JLEV)=ZMOY1SP(KSTART:KPROF) &
         &*PVDELB(JLEV)*VRDETAH(JLEV)
      ELSE
        PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
         &+ZVWEI(KSTART:KPROF,JLEV)*ZMOY1SP(KSTART:KPROF)*ZBC2
      ENDIF
    ENDDO
    IF (LVERTFE) THEN
      CALL VERINT(KPROMA,KSTART,KPROF,KFLEV,ZSPNLT0FE,ZSPT1,0)
      PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
       &+ZSPT1(KSTART:KPROF,KFLEV+1)*ZBC2
    ENDIF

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

  IF(LVERTFE) THEN
    CALL ABOR1(' LATTES: LVERTFE only implemented for LTWOTL')
  ENDIF

  DO JROF=KSTART,KPROF
    PSPSI(JROF)=PBDT(JROF)*PSDIV0(JROF)
    ZSPTB(JROF)=-PDTS2*ZSPTB(JROF)
  ENDDO

  IF (KVLAG == 2) THEN

    DO JLEV=1,KFLEV
      ZMOY1SP(KSTART:KPROF)=PDTS2*&
       &(PUT0(KSTART:KPROF,JLEV)&
       &*(PSPT0L(KSTART:KPROF)+ZCMSLP*POROGL(KSTART:KPROF))&
       &+PVT0(KSTART:KPROF,JLEV)&
       &*(PSPT0M(KSTART:KPROF)+ZCMSLP*POROGM(KSTART:KPROF)))
      IF (LDVERCOR) THEN
!       * multiply the semi-reduced derivatives by "a/rs". 
        ZMOY1SP(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF) &
         &*PVCASRS0F(KSTART:KPROF,JLEV)
      ENDIF
      ZMOY1SP(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF) &
       &+ZSPTB(KSTART:KPROF)
      ZMOYSPNL(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF)+PSPSI(KSTART:KPROF)
      PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)&
       &+PESGM*ZMOYSPNL(KSTART:KPROF)
      PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
       &+PESGP*ZVWEI(KSTART:KPROF,JLEV)*ZMOYSPNL(KSTART:KPROF)
    ENDDO

    DO JROF=KSTART,KPROF
      PX9(JROF)=PX9(JROF)+PSPT9(JROF)+ZCMSLP*POROG(JROF)&
       &-PESGM*PBDT(JROF)*PSDIV9(JROF)
      PSPT1(JROF)=PSPT1(JROF)-ZCMSLP*POROG(JROF)-PESGP*PSPSI(JROF)
      PSPSI(JROF)=PESGP*PSPSI(JROF)
    ENDDO

  ELSEIF (KVLAG == 3) THEN

    DO JLEV=1,KFLEV
      ZMOY1SP(KSTART:KPROF)=PDTS2*&
       &(PUT0(KSTART:KPROF,JLEV)&
       &*(PSPT0L(KSTART:KPROF)+ZCMSLP*POROGL(KSTART:KPROF))&
       &+PVT0(KSTART:KPROF,JLEV)&
       &*(PSPT0M(KSTART:KPROF)+ZCMSLP*POROGM(KSTART:KPROF)))
      IF (LDVERCOR) THEN
!       * multiply the semi-reduced derivatives by "a/rs".
        ZMOY1SP(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF) &
         &*PVCASRS0F(KSTART:KPROF,JLEV)
      ENDIF
      ZMOY1SP(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF) &
       &+ZSPTB(KSTART:KPROF)
      ZMOYSPNL(KSTART:KPROF)=ZMOY1SP(KSTART:KPROF)+PSPSI(KSTART:KPROF)
      PCL9(KSTART:KPROF,JLEV)=PCL9(KSTART:KPROF,JLEV)&
       &+PESGM*ZMOYSPNL(KSTART:KPROF)&
       &-PESGM*PBDT(KSTART:KPROF)*PSDIV9(KSTART:KPROF)
      PSPT1(KSTART:KPROF)=PSPT1(KSTART:KPROF)&
       &+PESGP*ZVWEI(KSTART:KPROF,JLEV)*ZMOYSPNL(KSTART:KPROF)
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

