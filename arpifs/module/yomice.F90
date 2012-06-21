MODULE YOMICE
!-----------------------------------------------------------------------
! variables de la namelist NAMICE (interne conf 932)
!   RIPORT
!   RIALPHA
! et
!   NREAOBS : nb obs satellite lues
!   RSATLON : longitude des obs satellite
!   RSATLAT : latitude des obs satellite
!   RSATICE : valeur de glace des obs satellite
!   RFICE   : concentrations interpolees aux pts de grille (global)
!   ROBMASK : masque de presence d'obs pour le champ de glace (1 si obs)
!-----------------------------------------------------------------------

#include "tsmbkind.h"

IMPLICIT NONE

REAL_B :: RIPORT, RIALPHA
REAL_B,ALLOCATABLE :: RSATLON(:), RSATLAT(:), RSATICE(:)
REAL_B,ALLOCATABLE :: RFICE(:), ROBMASK(:)
INTEGER_M :: NREAOBS

!-----------------------------------------------------------------------
END MODULE YOMICE
