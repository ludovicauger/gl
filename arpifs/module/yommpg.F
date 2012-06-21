      MODULE YOMMPG

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Global view variables mainly used to handle reading and
!     writing of grib data

! NPOSSP    : Defines partitioning of global spectral fields among PEs
! NPOSCP    : As NPOSSP for NCMAX arrays
! NPOSTP    : As NPOSSP for NTMAX arrays
! NDIM0G    : Defines partitioning of global spectral fields among PEs 


      INTEGER,ALLOCATABLE:: NPOSSP(:) 
      INTEGER,ALLOCATABLE:: NPOSCP(:) 
      INTEGER,ALLOCATABLE:: NPOSTP(:) 
      INTEGER,ALLOCATABLE:: NDIM0G(:) 


      END MODULE YOMMPG
