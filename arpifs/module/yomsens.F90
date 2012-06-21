MODULE YOMSENS


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     --------------------------------------------------

!*    Control for SENSitivity job

!     LMINI   = .T. : OPTIMISATION (821/801)
!     LGRVOL = .T.  : ACTIVATE GRADIENT NORMALIZATION BY SIDELP TO WRITE
!                        FILES OF 3D DENSITY OF GRADIENT
!     NJROPT        : TYPE OF COST FUNCTION:
!                             1 - QUADRATIC DISTANCE TO A REFERENCE (DEFAULT)
!                             2 - LINEAR INTEGRAL OF PARAMETERS

LOGICAL LGRVOL
INTEGER_M :: NJROPT
LOGICAL LMINI

!     --------------------------------------------------
END MODULE YOMSENS
