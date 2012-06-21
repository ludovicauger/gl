      MODULE YOMFPSP

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Full-POS spectral arrays

! SPAFP : underived vertically post-processed fields
! SPBFP : derived vertically post-processed fields for all required subdomains
! SPDFP : derived vertically post-processed fields for one subdomain

      REAL,ALLOCATABLE:: SPAFP(:,:) 
      REAL,ALLOCATABLE:: SPBFP(:,:) 
      REAL,ALLOCATABLE:: SPDFP(:,:) 

! -   


!     ------------------------------------------------------------------
      END MODULE YOMFPSP
