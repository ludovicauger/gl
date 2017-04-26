MODULE YOMGPSK

USE PARKIND1, ONLY : JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffers for keeping safe gridpoint fields before post-processing

! GPSCFBUF(:)      : buffer for cumulated fluxes
! GPSXFBUF(:)      : buffer for instantaneous fluxes

REAL (KIND=JPRB), ALLOCATABLE :: GPSCFBUF (:,:,:)
REAL (KIND=JPRB), ALLOCATABLE :: GPSXFBUF (:,:,:)

!     ------------------------------------------------------------------
END MODULE YOMGPSK

