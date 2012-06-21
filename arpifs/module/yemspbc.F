      MODULE YEMSPBC

      IMPLICIT NONE

!     ------------------------------------------------------------------
!     *** used for spectral space data storage when LBC treated ***
!*    Spectral arrays

! -   STATE VARIABLES OF THE MODEL

      REAL,ALLOCATABLE:: SPA3BC(:,:,:) 
      REAL,ALLOCATABLE:: SPA2BC(:,:) 
!     ------------------------------------------------------------------

! -   

!     ------------------------------------------------------------------

! -   MEAN VALUES OF THE WIND COMPONENTS

      REAL,ALLOCATABLE:: SPA1BC(:,:) 

! -   

      REAL SPUBBC 
      REAL SPVBBC 


!     ------------------------------------------------------------------
      END MODULE YEMSPBC
