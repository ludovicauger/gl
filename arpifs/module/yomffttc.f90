MODULE YOMFFTTC

#include "tsmbkind.h"

IMPLICIT NONE
SAVE

! -------------------------------------------------------------------------

! Basis of sinus-cosinus for slow Fourier transforms of
! transmission coefficients:
! These arrays are DM-local.

! RBASCOTC: cosinus basis.
! RBASSITC: sinus basis.

! -------------------------------------------------------------------------

REAL_B,ALLOCATABLE:: RBASCOTC(:,:)
REAL_B,ALLOCATABLE:: RBASSITC(:,:)

!     -------------------------------------------------------------------------
END MODULE YOMFFTTC
