MODULE YOMFPSP


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Full-POS spectral arrays

! SPAFP : underived vertically post-processed fields
! SPBFP : derived vertically post-processed fields for all required subdomains
! SPDFP : derived vertically post-processed fields for one subdomain

REAL_B,ALLOCATABLE:: SPAFP(:,:)
REAL_B,ALLOCATABLE:: SPBFP(:,:)
REAL_B,ALLOCATABLE:: SPDFP(:,:)

! -   


!     ------------------------------------------------------------------
END MODULE YOMFPSP
