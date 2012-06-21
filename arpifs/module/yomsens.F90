MODULE YOMSENS


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     --------------------------------------------------

!*    Control for SENSitivity job

!     LMINI   = .T. : OPTIMISATION (821/801)
!     NPSCAL        : COST FUNCTION AND RELATED SCALAR PRODUCT (821)
!                     1 - J = Energy of departures from a reference (DEFAULT)
!                     2 - J = Geopotential at a single point
!                     3 - J = Potential vorticity departures from a reference
!                             < Not yet implemented >
!     NGNMI         : USE OF INITIALIZATION ROUTINES (if LNMIRQ=.T.)
!     RPLON,RPLAT   : COORDINATES OF THE SINGLE POINT FOR NPSCAL=5
!     LGRVOL = .T.  : ACTIVATE GRADIENT NORMALIZATION BY SIDELP TO WRITE
!                        FILES OF 3D DENSITY OF GRADIENT
!     NJROPT        : TYPE OF COST FUNCTION:
!                             1 - QUADRATIC DISTANCE TO A REFERENCE (DEFAULT)
!                             2 - LINEAR INTEGRAL OF PARAMETERS

LOGICAL LGRVOL
INTEGER_M :: NPSCAL
INTEGER_M :: NGNMI
INTEGER_M :: NJROPT
REAL_B :: RPLON
REAL_B :: RPLAT
LOGICAL LMINI

!     --------------------------------------------------
END MODULE YOMSENS
