MODULE YOAIOP

USE PARKIND1  ,ONLY : JPRD, JPIM ,JPRB

IMPLICIT NONE

SAVE

!     --------------------------------------------------------------------
!*    *YOAIOP* - reading aerosol inherent optical properties from file
!     L. Rontu 15 July 2018
!     --------------------------------------------------------------------

INTEGER(KIND=JPIM), PARAMETER :: NAEROS = 11, NWAVSW = 14, NWAVLW = 16, NRELHU = 12

REAL(KIND=JPRB), ALLOCATABLE :: RSWAME(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: RLWAME(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: RSWAAS(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: RLWAAS(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: RSWASS(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: RLWASS(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: RSWWL(:),RLWWL(:),RSUNFR(:),RRH(:)

!     -----------------------------------------------------------------
END MODULE YOAIOP
