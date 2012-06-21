MODULE QALBAR


#include "tsmbkind.h"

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
INTEGER_M :: NRESECR

!-----------------------------------------------------------------------
END MODULE QALBAR
