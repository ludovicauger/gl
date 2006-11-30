MODULE YOMSENS

USE PARKIND1  ,ONLY : JPIM     ,JPRB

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
!     LBSENS        : USE B-matrix in the initial norm

LOGICAL :: LGRVOL
INTEGER(KIND=JPIM) :: NJROPT
LOGICAL :: LMINI
LOGICAL :: LBSENS

!     --------------------------------------------------
END MODULE YOMSENS
