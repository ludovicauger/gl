      MODULE YOMGPSK

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Buffers for keeping safe gridpoint fields before post-processing

! GPSUABUF(:)      : buffer for upper air fields
! GPSSUBUF(:)      : buffer for surface fields
! GPSCFBUF(:)      : buffer for cumulated fluxes
! GPSXFBUF(:)      : buffer for instantaneous fluxes

      REAL,ALLOCATABLE:: GPSUABUF(:) 
      REAL,ALLOCATABLE:: GPSSUBUF(:) 
      REAL,ALLOCATABLE:: GPSCFBUF(:) 
      REAL,ALLOCATABLE:: GPSXFBUF(:) 

!      containing pointers


!     ------------------------------------------------------------------
      END MODULE YOMGPSK
