MODULE YOMOMPDIST

USE PARKIND1  ,ONLY : JPRB

IMPLICIT NONE

SAVE

!     GPP         : Grid point array 

REAL(KIND=JPRB), ALLOCATABLE :: GPP(:,:,:)

!     ------------------------------------------------------------------
END MODULE YOMOMPDIST
