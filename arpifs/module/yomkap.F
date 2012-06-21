      MODULE YOMKAP

      IMPLICIT NONE
      SAVE

!     ---------------------------------------------------------------
!*     YOMKAP
!     Authors : Y.Bouteloup at COMPAS & F.Bouttier at GMAP 02 june 1993
!     ---------------------------------------------------------------
      INTEGER, PARAMETER :: JPARLOC=100 
      INTEGER NPARLOC 
      INTEGER NSPECIF 
      INTEGER MLOCDEF(4,JPARLOC) 
      INTEGER NDIMLOC 
      INTEGER NPARACOV 
      INTEGER NSELTRAJ 
      LOGICAL LVARONLY 
      LOGICAL LEXPCOV 
      LOGICAL LCHKPRO 
      LOGICAL LCHKADJ 


!     ---------------------------------------------------------------
      END MODULE YOMKAP
