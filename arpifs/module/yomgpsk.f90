MODULE YOMGPSK


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffers for keeping safe gridpoint fields before post-processing

! GPSUABUF(:)      : buffer for upper air fields
! GPSSUBUF(:)      : buffer for surface fields
! GPSCFBUF(:)      : buffer for cumulated fluxes
! GPSXFBUF(:)      : buffer for instantaneous fluxes

REAL_B,ALLOCATABLE:: GPSUABUF(:)
REAL_B,ALLOCATABLE:: GPSSUBUF(:)
REAL_B,ALLOCATABLE:: GPSCFBUF(:)
REAL_B,ALLOCATABLE:: GPSXFBUF(:)

!      containing pointers


!     ------------------------------------------------------------------
END MODULE YOMGPSK
