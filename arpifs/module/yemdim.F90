MODULE YEMDIM

#include "tsmbkind.h"

USE PERDIM


IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Dimensions of model working arrays (YEMDIM)

!   NS3DFD :   maximum number of 3D fields to be direct transformed
!                                 meridionally
!   NS2DFD :   number of 2D fields to be direct  transformed meridionally
!   NS3DFI :   number of 3D fields to be inverse transformed meridionally
!   NS2DFI :   number of 2D fields to be inverse transformed meridionally
!   NS3DYX :   number of 3D fields to transfered to the grid-point fields
!   NS2DYX :   number of 2D fields to transfered to the grid-point fields
!   NFTM   :   the third dimension of the temporary working arrays for
!               the meridional FFT-s
!   NDGLSUR:   number of rows of latitudes with overdimensioning
!   NSECPLG:   dimension for the Laplace operator
!   NSECPL :   dimension for the Laplace operator (for one PE)

!   NEDOM   : key: options for file ALADIN :
!                        -1 --- Gridpoint file
!                         1 --- Spectral file (Aladin standard)

!*    Width of coupling/relaxation belts

!   NBZONG :   the half-difference between the size of inner and outer
!              zone in y direction
!   NBZONL :   the half-difference between the size of inner and outer
!              zone in y direction

!*    Number of the lateral boundary variables

!   NG2D3   : number of 2D lateral boundary variables
!   NG3D3   : number of 3D lateral boundary variables

!   NGALFU  : maximum number of fundamental coupled variables
!   NGALEF  : number of different coupling function alpha

!*   Logical for coupling and biperiodicisation
!    LECOBI : logical for coupling and biperiodicisation
!             It is true if NBZONL ne 0 or NBZONG ne 0
!             or NDLUXG ne NDLON or NDGUXG ne NDGL

INTEGER_M :: NS3DFD
INTEGER_M :: NS2DFD
INTEGER_M :: NS3DFI
INTEGER_M :: NS2DFI
INTEGER_M :: NS3DYX
INTEGER_M :: NS2DYX
INTEGER_M :: NFTM
INTEGER_M :: NDGLSUR
INTEGER_M :: NSECPL
INTEGER_M :: NSECPLG
INTEGER_M :: NBZONG
INTEGER_M :: NBZONL
INTEGER_M :: NG3D3
INTEGER_M :: NG2D3
INTEGER_M :: NGALFU
INTEGER_M :: NGALEF
INTEGER_M :: NEDOM
LOGICAL LECOBI

INTEGER_M :: NAS1B(0:JPN1SP)
INTEGER_M :: NAS1E(0:JPN1SP)

!     ------------------------------------------------------------------
END MODULE YEMDIM
