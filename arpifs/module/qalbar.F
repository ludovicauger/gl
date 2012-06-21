      MODULE QALBAR

      IMPLICIT NONE
      SAVE

!-----------------------------------------------------------------------
!  CD QALBAR : parametres relatifs au calcul des residus
!  ---------
!-----------------------------------------------------------------------
!  LRESCPL : .T. calcul complet => interp. horizontales et verticales
!  NRESECR : pointeur sur lequel est copie le residu calcule
!-----------------------------------------------------------------------
      LOGICAL LRESCPL 
      INTEGER NRESECR 

!-----------------------------------------------------------------------
      END MODULE QALBAR
