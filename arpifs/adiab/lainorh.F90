SUBROUTINE LAINORH( &
          ! --- INPUT ---------------------------------------------------------
          & KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,KBUF &
          &,KSVDLAG,LDQMVD,LDQMHVD &
          &,PVWVL9,PVWVL0 &
          &,KL0H,PDLOH,PDLATH,PCLAH,PDVERH,PVINTWH &
          ! --- OUTPUT --------------------------------------------------------
          &,PVWV9 &
          ! --- INPUT-TEST ----------------------------------------------------
          &,CDLOCK)


#ifdef DOC
!**** *LAINORH - semi-LAgrangian scheme:(Interpolation)
!               INterpolations corresponding to the ORigin.

!     Purpose.
!     --------

!      This subroutine calls a subroutine that performs interpolations
!      at the origin point of the SL trajectory.
!      LAINORH is a version of LAINOR for half-levels quantities.


!**   Interface.
!     ----------
!        *CALL* *LAINORH(...)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KASLB1      - horizontal dimension of SLBUF1.
!          KPROMA      - horizontal dimension.
!          KSTART      - first elt of arrays where computations are performed.
!          KPROF       - depth of work.
!          KFLEV       - vertical dimension.
!          KFLDN       - number of the first field for semi-lag variables.
!          KFLDX       - number of the last field for semi-lag variables.
!          KBUF        - number of buffers.
!          KSVDLAG     - type of interpolations in the RHS of "vwv" equation.
!          LDQM[X]     - Use three-dimensional quasi-monotone interpolation
!                        for field X (Wind,Temp,Pressure,Q,passive Variables,
!                        NH variables).
!          LDQMH[X]    - Use quasi-monotone interpolation in the horizontal
!                        for field X (Wind,Temp,Pressure,Q,passive Variables,
!                        NH variables).
!          PVWVL9      - 3D quantity to interpolate at O in "gw" equation.
!          PVWVL0      - Second quantity to interpolate at O in "gw" eqn.
!                        if KSVDLAG=3.
!          KL0H        - index of the four western points
!                        of the 16 points interpolation grid.
!          PDLOH       - weights (distances) for horizontal interpolation
!                        on a same longitude.
!          PDLATH      - weight (distance) for horizontal interpolation
!                        on a same latitude.
!          PCLAH       - weights (distances) for horizontal cubic interpolation
!                        on a same latitude.
!          PDVERH      - weights (distances) for vertical linear interpolation
!                        on a same vertical.
!          PVINTWH     - Vertical cubic interpolation weights.

!        OUTPUT:
!          PVWV9       - Interpolated 3D quantity at O in the "d-hat" eqn.

!        INPUT-TEST:
!          CDLOCK      - contains the name of the current subroutine;
!                        is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation about semi-Lagrangian scheme.

!     Externals.
!     ----------
!        Calls LARCINHB.
!        Is called by LAPINEB (3D model) 

!     Reference.
!     ----------

!     Author.
!     -------
!        C. SMITH, after the subroutine LAINOR.

!     Modifications.
!     --------------
!        Original : AUGUST 2002.
!        Modifications:
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

IMPLICIT NONE

! * INPUT:
INTEGER_M,INTENT(IN)      :: KASLB1
INTEGER_M,INTENT(IN)      :: KPROMA
INTEGER_M,INTENT(IN)      :: KSTART
INTEGER_M,INTENT(IN)      :: KPROF
INTEGER_M,INTENT(IN)      :: KFLEV
INTEGER_M,INTENT(IN)      :: KFLDN
INTEGER_M,INTENT(IN)      :: KFLDX
INTEGER_M,INTENT(IN)      :: KBUF
INTEGER_M,INTENT(IN)      :: KSVDLAG
LOGICAL,INTENT(IN)        :: LDQMVD
LOGICAL,INTENT(IN)        :: LDQMHVD
REAL_B,INTENT(IN)         :: PVWVL9(KASLB1,KFLDN:KFLDX,KBUF)
REAL_B,INTENT(IN)         :: PVWVL0(KASLB1,KFLDN:KFLDX,KBUF)
INTEGER_M,INTENT(IN)      :: KL0H(KPROMA,0:KFLEV,0:3)
REAL_B,INTENT(IN)         :: PDLOH(KPROMA,0:KFLEV,0:3)
REAL_B,INTENT(IN)         :: PDLATH(KPROMA,0:KFLEV)
REAL_B,INTENT(IN)         :: PCLAH(KPROMA,0:KFLEV,2:4)
REAL_B,INTENT(IN)         :: PDVERH(KPROMA,0:KFLEV)
REAL_B,INTENT(IN)         :: PVINTWH(KPROMA,0:KFLEV,2:4)

! * OUTPUT:
REAL_B,INTENT(OUT)        :: PVWV9(KPROMA,0:KFLEV)

! * INPUT-TEST:
CHARACTER*7,INTENT(IN)    :: CDLOCK

!     ------------------------------------------------------------------

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IWIS

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'LAINORH') CALL ABOR1('LAINORH: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*       1.    CALL OF LARCINHB FOR INTERPOLATIONS.
!              ------------------------------------

IWIS=3

CALL LARCINHB( &
          ! --- INPUT ---------------------------------------------------------
          & KASLB1,KPROMA,KSTART,KPROF,KFLEV,KFLDN,KFLDX,KBUF &
          &,IWIS,KSVDLAG &
          &,LDQMVD,LDQMHVD &
          &,KL0H,PDLOH,PDLATH,PCLAH,PDVERH,PVINTWH &
          &,PVWVL9,PVWVL0 &
          ! --- OUTPUT --------------------------------------------------------
          &,PVWV9 &
          ! --- INPUT-TEST ----------------------------------------------------
          &,'LARCINHB')

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LAINORH

