      MODULE PTRGPNH

      IMPLICIT NONE
      SAVE


!*    Grid point array for non hydrostatic : strangers
!     used in the ALADIN project

      REAL,ALLOCATABLE:: GPNH(:,:) 

! -   Splitting of the array GPNH

!  === Strangers ===

      REAL,ALLOCATABLE:: GPN3Y(:,:) 
      REAL,ALLOCATABLE:: GPNRR(:,:) 
      REAL,ALLOCATABLE:: GPNGL(:,:) 
      REAL,ALLOCATABLE:: GPNGM(:,:) 
      REAL,ALLOCATABLE:: GPNWW(:,:) 

      END MODULE PTRGPNH
