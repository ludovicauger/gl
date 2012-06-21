      MODULE YOMSP

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Spectral arrays

! -   STATE VARIABLES OF THE MODEL

      REAL,ALLOCATABLE,TARGET :: SPA3(:,:,:) 
      REAL,ALLOCATABLE,TARGET :: SPA2(:,:) 
      REAL,ALLOCATABLE,TARGET :: SPAUX(:,:,:) 

! -   TRAJECTORY

      REAL,ALLOCATABLE,TARGET:: SP5A3(:,:,:) 
      REAL,ALLOCATABLE,TARGET:: SP5A2(:,:) 

! -   STARTING POINT OF THE MINIMIZATION

      REAL,ALLOCATABLE,TARGET:: SP7A3(:,:,:) 
      REAL,ALLOCATABLE,TARGET:: SP7A2(:,:) 

! -   "EXTRA Q FOR SAVING PURPOSES"

      REAL,ALLOCATABLE:: SPQPRIME(:,:) 

! -   "EXTRA SPECTRAL ARRAYS FOR SAVING PURPOSES"

      REAL,ALLOCATABLE:: SPA3SAVE(:,:,:) 
      REAL,ALLOCATABLE:: SPA2SAVE(:,:) 


!     ------------------------------------------------------------------

! -   Splitting of the array SPA3,SP5A3,SP7A3

!  === Momentum variables ===
      REAL,POINTER:: SPVOR(:,:) 
      REAL,POINTER:: SPDIV(:,:) 

      REAL,POINTER:: SP5VOR(:,:) 
      REAL,POINTER:: SP5DIV(:,:) 

      REAL,POINTER:: SP7VOR(:,:) 
      REAL,POINTER:: SP7DIV(:,:) 
!  === Thermodynamical variables ===
      REAL,POINTER:: SPHV(:,:,:) 
      REAL,POINTER:: SPT(:,:) 
      REAL,POINTER:: SPQ(:,:) 
      REAL,POINTER:: SPO3(:,:) 
      REAL,POINTER:: SPW(:,:) 
      REAL,POINTER:: SPS(:,:) 
      REAL,POINTER:: SPSPD(:,:) 
      REAL,POINTER:: SPSVD(:,:) 

      REAL,POINTER:: SP5HV(:,:,:) 
      REAL,POINTER:: SP5T(:,:) 
      REAL,POINTER:: SP5Q(:,:) 
      REAL,POINTER:: SP5O3(:,:) 
      REAL,POINTER:: SP5W(:,:) 
      REAL,POINTER:: SP5S(:,:) 
      REAL,POINTER:: SP5SPD(:,:) 
      REAL,POINTER:: SP5SVD(:,:) 

      REAL,POINTER:: SP7HV(:,:,:) 
      REAL,POINTER:: SP7T(:,:) 
      REAL,POINTER:: SP7Q(:,:) 
      REAL,POINTER:: SP7O3(:,:) 
      REAL,POINTER:: SP7W(:,:) 
      REAL,POINTER:: SP7S(:,:) 
      REAL,POINTER:: SP7SPD(:,:) 
      REAL,POINTER:: SP7SVD(:,:) 
! === Passive scalar variables ===
      REAL,POINTER:: SPSV(:,:,:) 

      REAL,POINTER:: SP5SV(:,:,:) 

      REAL,POINTER:: SP7SV(:,:,:) 

! -   Splitting of the array SPA2

! === 2D dyn. fields and surface pressure ===
      REAL,POINTER:: SPD2D(:,:) 
      REAL,POINTER:: SPSP(:) 

      REAL,POINTER:: SP5D2D(:,:) 
      REAL,POINTER:: SP5SP(:) 

      REAL,POINTER:: SP7D2D(:,:) 
      REAL,POINTER:: SP7SP(:) 

      REAL,POINTER:: SPEVELT1(:) 

      REAL,POINTER:: SP5VELT1(:) 

      REAL,POINTER:: SP7VELT1(:) 
! === Boundary conditions ===
      REAL,POINTER:: SPC2D(:,:) 
      REAL,POINTER:: SPOR(:) 
! These arrays are here for future use of the orography as control
! variable. This cannot be implemented without a modification
! in SUSPEC and CNT3, the grid point values of the orography
! (OROG,OROGL,OROGM) should be computed within CNT3. In
! CNT3TL and CNT3AD the actual value of the orography should
! be put in SP5OR and the gradient with respect to orography
! in SPOR.
      REAL,POINTER:: SP5C2D(:,:) 
      REAL,POINTER:: SP5OR(:) 

      REAL,POINTER:: SP7C2D(:,:) 
      REAL,POINTER:: SP7OR(:) 

! -   



!     ------------------------------------------------------------------
      END MODULE YOMSP
