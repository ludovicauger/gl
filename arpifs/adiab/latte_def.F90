SUBROUTINE LATTE_DEF( &
                 ! --- INPUT --------------------------------------------------
                 & KPROMA,KSTART,KPROF,KFLEV,KFLSA,KFLEN &
                 &,PUT0L,PVT0L,PVORT0,PDIVT0 &
                 ! --- OUTPUT -------------------------------------------------
                 &,PB1_DEF0,PB2_DEF0 &
                 ! --- INPUT-TEST ---------------------------------------------
                 &,CDLOCK)

#ifdef DOC
!**** *LATTE_DEF*   Semi-Lagrangian scheme.
!                   Computation of the rescaled horizontal deformation of the flow
!                   to be evaluated at O and F.
!                   Used by SLHD scheme.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *LATTE_DEF(..)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA      - horizontal dimension.
!          KSTART      - first element of work.
!          KPROF       - depth of work.
!          KFLEV       - number of layers.
!          KFLSA       - lower number of layer for arrays with extra-layers.
!          KFLEN       - upper number of layer for arrays with extra-layers.
!          PUT0L       - zonal derivative of U-wind at time t.
!          PVT0L       - zonal derivative of V-wind at time t.
!          PVORT0      - vorticity at time t.
!          PDIVT0      - divergence at t.

!        OUTPUT:
!          PB1_DEF0    - Rescaled horizontal deformation of the flow
!                        evaluated at instant "t",
!                        to be interpolated at the origin point.
!                        Used by SLHD scheme.
!          PB2_DEF0    - cf. PB1_DEF0 but evaluated at the final point F.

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
!        Original (F. VANA and K. YESSAD): AUGUST 2003.

!     Modifications.
!     --------------
!        Modified 03-08-19 by F. Vana : horizontal flow deformation for SLHD
!     ------------------------------------------------------------------
#endif
#include "tsmbkind.h"

USE YOMCT0  , ONLY : LTWOTL
USE YOMDYN  , ONLY : SLHDB    ,SLHDD0

!     ------------------------------------------------------------------

IMPLICIT NONE

! * INPUT:
INTEGER_M,INTENT(IN) ::  KPROMA
INTEGER_M,INTENT(IN) ::  KSTART
INTEGER_M,INTENT(IN) ::  KPROF
INTEGER_M,INTENT(IN) ::  KFLEV
INTEGER_M,INTENT(IN) ::  KFLSA
INTEGER_M,INTENT(IN) ::  KFLEN
REAL_B,INTENT(IN) ::  PUT0L(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PVT0L(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PVORT0(KPROMA,KFLEV)
REAL_B,INTENT(IN) ::  PDIVT0(KPROMA,KFLEV)

! * OUTPUT:
REAL_B,INTENT(OUT) ::  PB1_DEF0(KPROMA,KFLSA:KFLEN)
REAL_B,INTENT(OUT) ::  PB2_DEF0(KPROMA,KFLEV)

! * INPUT-TEST:
CHARACTER*9,INTENT(IN) :: CDLOCK

!     -------------------------------------------------------

! * LOCAL INTEGER SCALARS:
INTEGER_M :: JLEV,JROF

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LATTE_DEF') CALL ABOR1('LATTE_DEF: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.   2D flow field deformation

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    PB1_DEF0(JROF,JLEV)=  SQRT( &
     &(_TWO_ * PUT0L(JROF,JLEV) - PDIVT0(JROF,JLEV))**2 + &
     &(_TWO_ * PVT0L(JROF,JLEV) - PVORT0(JROF,JLEV))**2 &
     & )
    PB1_DEF0(JROF,JLEV)= PB1_DEF0(JROF,JLEV)* &
     & ( MAX(_ONE_,PB1_DEF0(JROF,JLEV)/SLHDD0) )**SLHDB
  ENDDO
ENDDO
IF (.NOT.LTWOTL) THEN
  PB2_DEF0(KSTART:KPROF,1:KFLEV)=PB1_DEF0(KSTART:KPROF,1:KFLEV)
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LATTE_DEF

