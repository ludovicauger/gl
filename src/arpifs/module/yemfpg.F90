MODULE YEMFPG

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Auxilary arrays needed exclusively for fullpos Aladin

! NFPLOC : location of the bogussed points within the gaussian grid 
!          while post-processing from aladin to arpege

INTEGER(KIND=JPIM),ALLOCATABLE:: NFPLOC(:)

!     ------------------------------------------------------------------
END MODULE YEMFPG
