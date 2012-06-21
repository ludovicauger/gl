SUBROUTINE LATTEY(KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN,KYLAG &
                 &,PBT,KSTEP,LDTWOTL,LDSETTLS,PXI              &
                 &,PESGP,PESGM &
                 &,PD3Y0,PD3Y9,PYNLT9,PYL0,PYL9,PYT1 &
                 &)

#ifdef DOC
!**** *LATTEY*   Semi-Lagrangian scheme.
!                Computation of the t and t-dt useful quantities
!                 at grid-points. Equations for tri-dimensional
!                 variable Y for non hydrostatic scheme (non-linear
!                 part of the 3D divergence used in an iterative
!                 algorithm to stabilize the semi-implicit scheme).

!     Purpose.
!     --------
!          This subroutine computes the quantities to be
!          interpolated at each grid-point 
!          of the colocation grid (Gauss grid and poles at all levels). 
!          The quantity here considered is the non-linear part
!          of the 3D divergence used in an iterative
!          algorithm to stabilize the semi-implicit scheme,
!          in the non-hydrostatic scheme.

!          That leads to a way of coding which seems to treat Y like a
!          prognostic variable, like in routine LATTEX, with a t-dt value 
!          (for 3TL SL scheme) or t value (for 2TL SL scheme) equal to zero, 
!          but with the following simplifications and differences:
!          - Explicit adiabatic contribution (term ZMOY1Y) is zero.
!          - There is no physics, so all SI terms are added to PYT1 in
!            this routine and ZYSI is not saved in an array.
!          - Only KYLAG=3 is currently coded. Instructions for KYLAG=1
!            and KYLAG=2 are provisionally commented.
!          - For KYLAG=3, buffer PYL9 is used instead of PYL0 to store
!            terms to be tri-linearly interpolated because PYT0 (resp. PYT9)
!            for 2TL SL scheme (resp. for 3TL SL scheme) and physics are zero.
!          - For a 3TL SL scheme, code is identical for KYLAG=1,2 or 3.
!          - For a 2TL SL scheme, code is identical for KYLAG=2 or 3.

!          The following quantities (after interpolations for quantities,
!          the name of which starts by "PYL") will be necessary in routine
!          GNHSIM to achieve the iterative part of the semi-implicit scheme
!          concerning the non-linear part of the 3D divergence.


!**   Interface.
!     ----------
!        *CALL* *LATTEY(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of work.
!          KPROF   - depth of work.
!          KFLEV   - number of layers.
!          KFLSA   - lower number of layer for arrays with extra-layers.
!          KFLEN   - upper number of layer for arrays with extra-layers.
!          KYLAG   - type of SL discretisation for "Y" equation.
!                    (only KYLAG=3 is currently available).
!          PBT     - ZDTS2*BETADT (BETADT is in YOMDYN) or zero 
!                    according to the value of CDCONF (in LACDYN), 
!                    where ZDTS2 is:
!                    0.5*time step for the first time-integration step of
!                    a leap-frog scheme or all time-integration steps of
!                    a two-time level scheme; time step for the following
!                    time-integration steps of a leap-frog scheme.
!          KSTEP   - Number of the current time-step.
!          LDTWOTL - .T./.F.: Two-time level/Three-time level SL scheme.
!          LDSETTLS- .T./.F.: Stable/Conventional extrapolations for SL2TL
!          PXI     - coeff. for "alternative averaging" in 2TL scheme      
!          PESGP   - (1 + uncentering factor).
!          PESGM   - (1 - uncentering factor).
!          PD3Y0   - semi-implicit term at time t for Y equation.
!          PD3Y9   - semi-implicit term at time t-dt for Y equation.

!        INPUT/OUTPUT:
!          PYNLT9  - nonlinear term in Y-equn at t-dt.

!        OUTPUT:
!          PYL0    - semi-lagrangian quantity to be interpolated at the
!                    medium point if KWLAG=1 and 2TL SL scheme
!                    for the Y equation.
!          PYL9    - semi-lagrangian quantity to be interpolated at the
!                    origin point for the Y equation.
!          PYT1    - t+dt term and other final point terms
!                    for the Y equation.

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
!        K. YESSAD (METEO FRANCE/CNRM/GMAP) after LATTEX and code
!        introduced by M. JANOUSEK and R. BUBNOVA concerning NH scheme. 

!     Modifications.
!     --------------
!        Original : APRIL 1996.
!        Modified OCT 1996 by K. YESSAD: removal of variable uncentering,
!          arrays PESGP, PESGM, PESGA become scalar.
!        Modified JUL 1997 by R. BUBNOVA: introducing XIDT, new treatment
!          for 2TL scheme.
!        Modified June 1998 by Martin Charron: Introduction of 
!              LSETTLS=.T. and correction of an error on the variable PYT1.
!        K. YESSAD (July 1998): cleaning
!         - removal of option NODEC=2
!         - clearer writing of options LSETTLS=T/F
!         - clearer writing of options XIDT>0/VESL>0
!         - add uncentering in the stable extrapolation (under LDSETTLS)
!           when VESL>0 to avoid instability in the momentum equation.
!         - activation of KYLAG=1
!         - rewrite code in a more vectorisable way.
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

IMPLICIT NONE


!     INPUT:
INTEGER_M,INTENT(IN) ::  KPROMA
INTEGER_M,INTENT(IN) ::  KSTART
INTEGER_M,INTENT(IN) ::  KPROF
INTEGER_M,INTENT(IN) ::  KFLEV
INTEGER_M,INTENT(IN) ::  KFLSA
INTEGER_M,INTENT(IN) ::  KFLEN
INTEGER_M,INTENT(IN) ::  KYLAG
REAL_B,INTENT(IN) ::  PBT
INTEGER_M,INTENT(IN) ::  KSTEP
LOGICAL,INTENT(IN) ::  LDTWOTL
LOGICAL,INTENT(IN) ::  LDSETTLS
REAL_B,INTENT(IN) ::  PXI
REAL_B,INTENT(IN) ::  PESGP
REAL_B,INTENT(IN) ::  PESGM
REAL_B,INTENT(IN) ::  PD3Y0(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PD3Y9(KPROMA,KFLEV)

!     INPUT/OUTPUT:
REAL_B,INTENT(INOUT) ::  PYNLT9(KPROMA,KFLEV)

!     OUTPUT:
REAL_B,INTENT(OUT) ::  PYL0(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(OUT) ::  PYL9(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(OUT) ::  PYT1(KPROMA,KFLEV)

!     LOCAL:
REAL_B :: ZYSI(KPROMA)
REAL_B :: ZMOYYNL(KPROMA)
REAL_B :: ZYNLT0(KPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV

!     LOCAL REAL SCALARS
REAL_B :: ZXIGM, ZXIGP


!     ------------------------------------------------------------------

IF (KSTEP <= 0) THEN
  ZXIGM=(_ONE_-PXI)
  ZXIGP=(_ONE_+PXI)
ELSE
  ZXIGM=(_ONE_+PXI)
  ZXIGP=(_ONE_+PXI)
ENDIF

!*       1.   Strange variable "Y" equation.

IF (LDTWOTL) THEN

  DO JLEV=1,KFLEV

    ZYSI(KSTART:KPROF)=PBT*PD3Y0(KSTART:KPROF,JLEV)

    IF (KSTEP <= 0) THEN
      ZMOYYNL(KSTART:KPROF)=ZYSI(KSTART:KPROF)
      ZYNLT0(KSTART:KPROF)=ZYSI(KSTART:KPROF)
    ELSE
      IF (PXI > _ZERO_) THEN
        IF (LDSETTLS) THEN
          ZMOYYNL(KSTART:KPROF)=_TWO_*(_ONE_+PXI)*ZYSI(KSTART:KPROF)&
           &-PYNLT9(KSTART:KPROF,JLEV)
          ZYNLT0(KSTART:KPROF)=(_ONE_+PXI)*ZYSI(KSTART:KPROF)
        ELSE
          ZMOYYNL(KSTART:KPROF)=1.5_JPRB*(_ONE_+PXI)*ZYSI(KSTART:KPROF)&
           &-_HALF_*PYNLT9(KSTART:KPROF,JLEV)
        ENDIF
      ELSE
        IF (LDSETTLS) THEN
          ZMOYYNL(KSTART:KPROF)=(_ONE_+PESGM)*ZYSI(KSTART:KPROF)&
           &-PYNLT9(KSTART:KPROF,JLEV)
          ZYNLT0(KSTART:KPROF)=ZYSI(KSTART:KPROF)
        ELSE
          ZMOYYNL(KSTART:KPROF)=1.5_JPRB*ZYSI(KSTART:KPROF)&
           &-_HALF_*PYNLT9(KSTART:KPROF,JLEV)
        ENDIF
      ENDIF
    ENDIF
    IF (PXI > _ZERO_) THEN
      PYNLT9(KSTART:KPROF,JLEV)=(_ONE_+PXI)*ZYSI(KSTART:KPROF)
    ELSE
      PYNLT9(KSTART:KPROF,JLEV)=ZYSI(KSTART:KPROF)
    ENDIF
    IF (KYLAG == 1) THEN
      IF (PXI > _ZERO_) THEN
        PYL0(KSTART:KPROF,JLEV)=_TWO_*ZMOYYNL(KSTART:KPROF)
        PYT1(KSTART:KPROF,JLEV)=_ZERO_
        PYL9(KSTART:KPROF,JLEV)=-ZXIGM*ZYSI(KSTART:KPROF)
      ELSE
        PYL0(KSTART:KPROF,JLEV)=_TWO_*ZMOYYNL(KSTART:KPROF)
        PYT1(KSTART:KPROF,JLEV)=_ZERO_
        PYL9(KSTART:KPROF,JLEV)=-PESGM*ZYSI(KSTART:KPROF)
      ENDIF
    ELSEIF (KYLAG == 2.OR.KYLAG == 3) THEN
      IF (PXI > _ZERO_) THEN
        IF (LDSETTLS) THEN
          PYL9(KSTART:KPROF,JLEV)=ZMOYYNL(KSTART:KPROF)&
           &-ZXIGM*ZYSI(KSTART:KPROF)
          PYT1(KSTART:KPROF,JLEV)=ZYNLT0(KSTART:KPROF)
        ELSE
          PYL9(KSTART:KPROF,JLEV)=ZMOYYNL(KSTART:KPROF)&
           &-ZXIGM*ZYSI(KSTART:KPROF)
          PYT1(KSTART:KPROF,JLEV)=ZMOYYNL(KSTART:KPROF)
        ENDIF
      ELSE
        IF (LDSETTLS) THEN
          PYL9(KSTART:KPROF,JLEV)=ZMOYYNL(KSTART:KPROF)&
           &-PESGM*ZYSI(KSTART:KPROF)
          PYT1(KSTART:KPROF,JLEV)=PESGP*ZYNLT0(KSTART:KPROF)
        ELSE
          PYL9(KSTART:KPROF,JLEV)=PESGM*(ZMOYYNL(KSTART:KPROF)&
           &-ZYSI(KSTART:KPROF))
          PYT1(KSTART:KPROF,JLEV)=PESGP*ZMOYYNL(KSTART:KPROF)
        ENDIF
      ENDIF
    ENDIF

  ENDDO

ELSE

  DO JLEV=1,KFLEV

    PYL9(KSTART:KPROF,JLEV)=PESGM*PBT &
     &*(PD3Y0(KSTART:KPROF,JLEV)-PD3Y9(KSTART:KPROF,JLEV))
    PYT1(KSTART:KPROF,JLEV)=PESGP*PBT      *PD3Y0(KSTART:KPROF,JLEV)

  ENDDO

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LATTEY



