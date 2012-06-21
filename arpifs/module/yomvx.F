      MODULE YOMVX

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!     SPECTRAL "BRAKE" ARRAYS

!     VMAX(NFLEV)         : MAXIMUM (REAL WIND * MAP FACTOR) FOR EACH LEVEL
!     VMOXM(NFLEV,NVXTSK) : MAXIMUM (REAL WIND * MAP FACTOR)
!                           FOR EACH LEVEL AND EACH TASK
!     VCFL(NFLEV)         : MAXIMUM CFL NUMBER IN THE VERTICAL

      INTEGER NVXTSK 

      REAL,ALLOCATABLE:: VMAX(:) 
      REAL,ALLOCATABLE:: VCFL(:) 
      REAL,ALLOCATABLE:: VMOXM(:,:) 

!      containing pointers


!     ------------------------------------------------------------------
      END MODULE YOMVX
