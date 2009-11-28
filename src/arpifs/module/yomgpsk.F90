MODULE YOMGPSK

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE GRIDPOINT_BUFFERS_MIX , ONLY : gridpoint_buffer

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffers for keeping safe gridpoint fields before post-processing

! GPSCFBUF(:)      : buffer for cumulated fluxes
! GPSXFBUF(:)      : buffer for instantaneous fluxes

TYPE(gridpoint_buffer) :: GPSCFBUF
TYPE(gridpoint_buffer) :: GPSXFBUF

!     ------------------------------------------------------------------
END MODULE YOMGPSK
