MODULE YEMSP


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Spectral arrays

! -   MEAN VALUES OF THE WIND COMPONENTS

REAL_B,ALLOCATABLE,TARGET :: SPA1(:,:)

! -   TRAJECTORY

REAL_B,ALLOCATABLE,TARGET :: SP5A1(:,:)

! -   STARTING POINT OF MINIMIZATION

REAL_B,ALLOCATABLE,TARGET :: SP7A1(:,:)

! -   Splitting of the array SPA1,SP5A1,SP7A1

REAL_B,POINTER:: SPUB(:)
REAL_B,POINTER:: SPVB(:)
REAL_B,POINTER:: SP5UB(:)
REAL_B,POINTER:: SP5VB(:)
REAL_B,POINTER:: SP7UB(:)
REAL_B,POINTER:: SP7VB(:)

!     ------------------------------------------------------------------
END MODULE YEMSP
