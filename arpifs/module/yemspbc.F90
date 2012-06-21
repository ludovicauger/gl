MODULE YEMSPBC


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
!     *** used for spectral space data storage when LBC treated ***
!*    Spectral arrays

! -   STATE VARIABLES OF THE MODEL

REAL_B,ALLOCATABLE:: SPA3BC(:,:,:)
REAL_B,ALLOCATABLE:: SPA2BC(:,:)
!     ------------------------------------------------------------------

! -   

!     ------------------------------------------------------------------

! -   MEAN VALUES OF THE WIND COMPONENTS

REAL_B,ALLOCATABLE:: SPA1BC(:,:)

! -   

REAL_B :: SPUBBC
REAL_B :: SPVBBC


!     ------------------------------------------------------------------
!     Spectral arrays for radiative upper boundary condition        

REAL_B,ALLOCATABLE:: SPEVELT0(:)
REAL_B,ALLOCATABLE:: SPEVELT9(:)

!     ------------------------------------------------------------------
END MODULE YEMSPBC
