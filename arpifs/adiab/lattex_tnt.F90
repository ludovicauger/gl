SUBROUTINE LATTEX_TNT( &
                  ! INPUT
                  &  KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN &
                  &, KXLAG , PESGP , PESGM &
                  &, PXT9  &
                  &, PMOY1X, PXSI9  &
                  ! INPUT/OUTPUT
                  &, PXSI0, PXT1  ,PXL0   ,PXL9   &
                  &)

#ifdef DOC
!**** *LATTEX_TNT*   Semi-Lagrangian scheme.
!                Computation of the t and t-dt useful quantities
!                 at grid-points. Equations for tri-dimensional
!                 variables for 3TL scheme

!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *LATTEX_TNT(..)

!        Explicit arguments :
!        --------------------

!        INPUT:

!        INPUT/OUTPUT:

!        OUTPUT:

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
!        J. VIVODA (SHMI/CHMI/LACE) - rationalization of LATTEX

!     Modifications.
!     --------------
!        Original : March 2002
!     ------------------------------------------------------------------
#endif
#include "tsmbkind.h"

IMPLICIT NONE

!      INPUT:
!------------------------------------------
!          KPROMA  - horizontal dimension.
!          KSTART  - first element of work.
!          KPROF   - depth of work.
!          KFLEV   - number of layers.
!          KFLSA   - lower number of layer for arrays with extra-layers.
!          KFLEN   - upper number of layer for arrays with extra-layers.
!          KXLAG       - type of SL discretisation 
!          PESGP       - (1 + uncentering factor).
!          PESGM       - (1 - uncentering factor).
!          PXT9    -   prognostic variable time t-dt
!          PMOY1X  -  full nonlinear model at time t [(Delta t/2) "cursive" A]
!          PXSI9    -   semi-implicit linear model at time t-dt [- (Delta t/2) "cursive" B]
INTEGER_M,INTENT(IN) ::  KPROMA
INTEGER_M,INTENT(IN) ::  KSTART
INTEGER_M,INTENT(IN) ::  KPROF
INTEGER_M,INTENT(IN) ::  KFLEV
INTEGER_M,INTENT(IN) ::  KFLSA
INTEGER_M,INTENT(IN) ::  KFLEN
INTEGER_M,INTENT(IN) ::  KXLAG
REAL_B,INTENT(IN) ::  PESGP
REAL_B,INTENT(IN) ::  PESGM
REAL_B,INTENT(IN)    :: PXT9   (KPROMA,KFLEV)
REAL_B,INTENT(IN)    :: PMOY1X (KPROMA,KFLEV)
REAL_B,INTENT(IN)    :: PXSI9  (KPROMA,KFLEV)

!      INPUT/OUTPUT:
!------------------------------------------
!          PXSI0    -   semi-implicit linear model at time t    [- (Delta t/2) "cursive" B]
!          PXT1    -   t+dt term and other final point terms 
!          PXL0        - second SL quantity to be interpolated (linearly) at O if KXLAG=3
!          PXL9        - SL quantity to be interpolated at O 
REAL_B,INTENT(INOUT) ::  PXSI0(KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PXT1 (KPROMA,KFLEV)
REAL_B,INTENT(INOUT) ::  PXL0 (KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(INOUT) ::  PXL9 (KPROMA,KFLSA:KFLEN)

!     LOCAL REAL ARRAYS
!          ZMOYXNL  - nonlinear residual               
REAL_B    :: ZMOYXNL(KPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF, JVAR

!     ------------------------------------------------------------------

DO JLEV=1,KFLEV

    ZMOYXNL(KSTART:KPROF)=PMOY1X(KSTART:KPROF,JLEV)+PXSI0(KSTART:KPROF,JLEV)
    IF (KXLAG == 2) THEN
      PXT1(KSTART:KPROF,JLEV)=PXT1(KSTART:KPROF,JLEV)&
       &+PESGP*ZMOYXNL(KSTART:KPROF)&
       &-PESGP*PXSI0(KSTART:KPROF,JLEV)
      PXL9(KSTART:KPROF,JLEV)=PXL9(KSTART:KPROF,JLEV)&
       &+PXT9(KSTART:KPROF,JLEV)&
       &+PESGM*ZMOYXNL(KSTART:KPROF)&
       &-PESGM*PXSI9(KSTART:KPROF,JLEV)
    ELSEIF(KXLAG == 3) THEN
      PXL0(KSTART:KPROF,JLEV)=PXL0(KSTART:KPROF,JLEV)&
       &+PESGM*ZMOYXNL(KSTART:KPROF)&
       &-PESGM*PXSI9(KSTART:KPROF,JLEV)
      PXT1(KSTART:KPROF,JLEV)=PXT1(KSTART:KPROF,JLEV)&
       &+PESGP*ZMOYXNL(KSTART:KPROF)&
       &-PESGP*PXSI0(KSTART:KPROF,JLEV)
      PXL9(KSTART:KPROF,JLEV)=PXL9(KSTART:KPROF,JLEV)+PXT9(KSTART:KPROF,JLEV)
    ENDIF
    PXSI0(KSTART:KPROF,JLEV)=PESGP*PXSI0(KSTART:KPROF,JLEV)

ENDDO

RETURN
END SUBROUTINE LATTEX_TNT



