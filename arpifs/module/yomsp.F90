MODULE YOMSP


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Spectral arrays

! -   STATE VARIABLES OF THE MODEL

REAL_B,ALLOCATABLE,TARGET :: SPA3(:,:,:)
REAL_B,ALLOCATABLE,TARGET :: SPA2(:,:)
REAL_B,ALLOCATABLE,TARGET :: SPAUX(:,:,:)

! -   TRAJECTORY

REAL_B,ALLOCATABLE,TARGET:: SP5A3(:,:,:)
REAL_B,ALLOCATABLE,TARGET:: SP5A2(:,:)

! -   STARTING POINT OF THE MINIMIZATION

REAL_B,ALLOCATABLE,TARGET:: SP7A3(:,:,:)
REAL_B,ALLOCATABLE,TARGET:: SP7A2(:,:)

! -   "EXTRA Q FOR SAVING PURPOSES"

REAL_B,ALLOCATABLE:: SPQPRIME(:,:)

! -   "EXTRA SPECTRAL ARRAYS FOR SAVING PURPOSES"

REAL_B,ALLOCATABLE:: SPA3SAVE(:,:,:)
REAL_B,ALLOCATABLE:: SPA2SAVE(:,:)


!     ------------------------------------------------------------------

! -   Splitting of the array SPA3,SP5A3,SP7A3

!  === Momentum variables ===
REAL_B,POINTER:: SPVOR(:,:)
REAL_B,POINTER:: SPDIV(:,:)

REAL_B,POINTER:: SP5VOR(:,:)
REAL_B,POINTER:: SP5DIV(:,:)

REAL_B,POINTER:: SP7VOR(:,:)
REAL_B,POINTER:: SP7DIV(:,:)
!  === Thermodynamical variables ===
REAL_B,POINTER:: SPHV(:,:,:)
REAL_B,POINTER:: SPT(:,:)
REAL_B,POINTER:: SPQ(:,:)
REAL_B,POINTER:: SPO3(:,:)
REAL_B,POINTER:: SPW(:,:)
REAL_B,POINTER:: SPS(:,:)
REAL_B,POINTER:: SPSPD(:,:)
REAL_B,POINTER:: SPSVD(:,:)

REAL_B,POINTER:: SP5HV(:,:,:)
REAL_B,POINTER:: SP5T(:,:)
REAL_B,POINTER:: SP5Q(:,:)
REAL_B,POINTER:: SP5O3(:,:)
REAL_B,POINTER:: SP5W(:,:)
REAL_B,POINTER:: SP5S(:,:)
REAL_B,POINTER:: SP5SPD(:,:)
REAL_B,POINTER:: SP5SVD(:,:)

REAL_B,POINTER:: SP7HV(:,:,:)
REAL_B,POINTER:: SP7T(:,:)
REAL_B,POINTER:: SP7Q(:,:)
REAL_B,POINTER:: SP7O3(:,:)
REAL_B,POINTER:: SP7W(:,:)
REAL_B,POINTER:: SP7S(:,:)
REAL_B,POINTER:: SP7SPD(:,:)
REAL_B,POINTER:: SP7SVD(:,:)
! === Passive scalar variables ===
REAL_B,POINTER:: SPSV(:,:,:)

REAL_B,POINTER:: SP5SV(:,:,:)

REAL_B,POINTER:: SP7SV(:,:,:)

! -   Splitting of the array SPA2

! === 2D dyn. fields and surface pressure ===
REAL_B,POINTER:: SPD2D(:,:)
REAL_B,POINTER:: SPSP(:)

REAL_B,POINTER:: SP5D2D(:,:)
REAL_B,POINTER:: SP5SP(:)

REAL_B,POINTER:: SP7D2D(:,:)
REAL_B,POINTER:: SP7SP(:)

REAL_B,POINTER:: SPEVELT1(:)

REAL_B,POINTER:: SP5VELT1(:)

REAL_B,POINTER:: SP7VELT1(:)
! === Boundary conditions ===
REAL_B,POINTER:: SPC2D(:,:)
REAL_B,POINTER:: SPOR(:)
! These arrays are here for future use of the orography as control
! variable. This cannot be implemented without a modification
! in SUSPEC and CNT3, the grid point values of the orography
! (OROG,OROGL,OROGM) should be computed within CNT3. In
! CNT3TL and CNT3AD the actual value of the orography should
! be put in SP5OR and the gradient with respect to orography
! in SPOR.
REAL_B,POINTER:: SP5C2D(:,:)
REAL_B,POINTER:: SP5OR(:)

REAL_B,POINTER:: SP7C2D(:,:)
REAL_B,POINTER:: SP7OR(:)

! -   



!     ------------------------------------------------------------------
END MODULE YOMSP
