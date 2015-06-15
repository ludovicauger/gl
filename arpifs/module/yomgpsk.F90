MODULE YOMGPSK

USE GRIDPOINT_BUFFERS_MIX , ONLY : GRIDPOINT_BUFFER

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffers for keeping safe gridpoint fields before post-processing

! GPSCFBUF(:)      : buffer for cumulated fluxes
! GPSXFBUF(:)      : buffer for instantaneous fluxes

TYPE(GRIDPOINT_BUFFER) :: GPSCFBUF
TYPE(GRIDPOINT_BUFFER) :: GPSXFBUF

!     ------------------------------------------------------------------
END MODULE YOMGPSK
