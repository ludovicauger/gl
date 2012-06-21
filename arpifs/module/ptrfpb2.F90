MODULE PTRFPB2

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE PARFPOS, ONLY : JPOSPHY

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Auxilary surface grid point fields used for pre - post-processing

!     MAFPTR : Field pointers (fixed dimension)
!     MFPVT0 : internal codes of auxilary surface grid point fields
!     NFPVT0 : Number of Auxilary 'surface' grid point fields

INTEGER(KIND=JPIM) :: MAFPTR(JPOSPHY)

INTEGER(KIND=JPIM), ALLOCATABLE :: MFPVT0(:)

INTEGER(KIND=JPIM) :: NFPVT0

!     ------------------------------------------------------------------
END MODULE PTRFPB2
