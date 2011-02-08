MODULE YOMMPG

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Global view variables mainly used to handle reading and
!     writing of grib data

! NPOSSP    : Defines partitioning of global spectral fields among PEs
! NDIM0G    : Defines partitioning of global spectral fields among PEs 

INTEGER(KIND=JPIM),ALLOCATABLE:: NPOSSP(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NDIM0G(:)

END MODULE YOMMPG
