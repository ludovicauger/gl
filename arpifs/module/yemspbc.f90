      MODULE YEMSPBC

      IMPLICIT NONE
      SAVE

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
!     Spectral arrays for radiative upper boundary condition        

      REAL,ALLOCATABLE:: SPEVELT0(:) 
      REAL,ALLOCATABLE:: SPEVELT9(:) 

!     ------------------------------------------------------------------
      END MODULE YEMSPBC
