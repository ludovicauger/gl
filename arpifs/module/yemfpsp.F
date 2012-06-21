      MODULE YEMFPSP

      IMPLICIT NONE

!     ------------------------------------------------------------------

!*    Spectral arrays, FULLPOS

! -   MEAN VALUES OF THE WIND COMPONENTS

      REAL,ALLOCATABLE:: SPUFP(:) 
      REAL,ALLOCATABLE:: SPVFP(:) 

! -   

!LD      /PEMFPSP/ SFPSPU ,SFPSPV

! -   POINTERS

!AB   POINTER (MFPSPU ,SPUFP ),(MFPSPV,SPVFP)

!     ------------------------------------------------------------------
      END MODULE YEMFPSP
