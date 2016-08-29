MODULE YOMOPH

USE PARKIND1  ,ONLY : JPIM, JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

! NAGDIO        : to read arpege DM grid point fields
! VALHIO, VBHIO : vertical hybrid coordinate as defined in files headers


INTEGER(KIND=JPIM),ALLOCATABLE:: NAGDIO(:,:)

INTEGER(KIND=JPIM) :: MAXFIELD

REAL(KIND=JPRB),ALLOCATABLE :: VALHIO(:)
REAL(KIND=JPRB),ALLOCATABLE :: VBHIO(:)

!     ------------------------------------------------------------------
END MODULE YOMOPH
