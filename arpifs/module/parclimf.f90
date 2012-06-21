      MODULE PARCLIMF

      USE PARCLI

      IMPLICIT NONE
      SAVE

!------------------------------------------------------------------------------
!     JPNCHS : Number of *N108* fields (depending on JPNMOI).
!     JPNCHF : Number of final  fields (depending on JPNMOI).

      INTEGER, PARAMETER :: JPNCHS=JPNMOS*JPNMOI+JPNFIS 
      INTEGER, PARAMETER :: JPNCHF=JPNMOF*JPNMOI+JPNFIF 

      END MODULE PARCLIMF
