MODULE YOMRFPB

USE PARKIND1  ,ONLY : JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!     WSXI   : max. surface moisture in input
!     WDXI   : max. deep soil moisture in input
!     WSXO   : max. surface moisture in output
!     WDXO   : max. deep soil moisture in output

REAL(KIND=JPRB) :: WSXI
REAL(KIND=JPRB) :: WDXI
REAL(KIND=JPRB) :: WSXO
REAL(KIND=JPRB) :: WDXO

!*    Buffer for climatology & geometry fields in post processing geometry

REAL(KIND=JPRB), ALLOCATABLE :: RFPBUF(:,:,:)

!     ------------------------------------------------------------------

END MODULE YOMRFPB
