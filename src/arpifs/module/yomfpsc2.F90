MODULE YOMFPSC2

!    Control variables for horizontal post-processing

! NFPSORT  : Location of points in post-processing buffer
! NFPSTART : Start index of points in a working array
! NFPEND   : End index of points in a working array
! NFPROMA  : Size of working arrays for horizontal post-processing
! NFPBLOCS : Number of NFPROMA-sized blocks
! NFPBLOFF : Block offset

USE PARKIND1  ,ONLY : JPIM

IMPLICIT NONE

SAVE

INTEGER(KIND=JPIM),ALLOCATABLE :: NFPSORT(:,:)
INTEGER(KIND=JPIM),ALLOCATABLE :: NFPSTART(:)
INTEGER(KIND=JPIM),ALLOCATABLE :: NFPEND(:)
INTEGER(KIND=JPIM),ALLOCATABLE :: NFPBLOFF(:)


INTEGER(KIND=JPIM) :: NFPROMA
INTEGER(KIND=JPIM) :: NFPBLOCS

!-----------------------------------------------------------------------------

END MODULE YOMFPSC2
