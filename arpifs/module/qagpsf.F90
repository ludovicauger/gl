MODULE QAGPSF
!****-------------------------------------------------------------------
!****   QAGPSF : CONTIENT DES CHAMPS SPECIFIQUES A CANARI
!****-------------------------------------------------------------------

#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     RSGPHI   : SIGMA PHI calcule par CANARI.
!     RSGHUM   : SIGMA HU calcule par CANARI.

REAL_B,ALLOCATABLE:: RSGPHI(:,:)
REAL_B,ALLOCATABLE:: RSGHUM(:,:)

!****-------------------------------------------------------------------
END MODULE QAGPSF
