MODULE YOMFPOP

USE PARFPOS, ONLY : JPOSDOM
IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

! CFPFN : pfn for output files
! CFPCA : names of output frames

CHARACTER(LEN=180), ALLOCATABLE :: CFPFN(:)
CHARACTER(LEN=16) :: CFPCA(JPOSDOM) ! not allocatable for now, because needed by IOserver (?)

!     ------------------------------------------------------------------
END MODULE YOMFPOP
