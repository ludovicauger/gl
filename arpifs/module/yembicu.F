      MODULE YEMBICU

      IMPLICIT NONE
      SAVE

!  ----------------------------------------------------------------------

!* Define the relaxation coefficients

!     EALFA :  Relaxation coefficients alpha.

!     NEAL,NNAL, NMAL, REPA :  Constants used to compute relaxation
!                                    coefficients.


!     Arrays for relaxation

      REAL,ALLOCATABLE:: EALFA(:,:) 
      REAL,ALLOCATABLE:: REPA(:) 
      INTEGER,ALLOCATABLE:: NFALFA(:) 
      INTEGER,ALLOCATABLE:: NEAL(:) 
      INTEGER,ALLOCATABLE:: NNAL(:) 
      INTEGER,ALLOCATABLE:: NMAL(:) 

!     POINTER statements :


!      containing pointers :

!  ------------------------------------------------------------------
      END MODULE YEMBICU
