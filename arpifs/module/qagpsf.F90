MODULE QAGPSF
!****-------------------------------------------------------------------
!****   QAGPSF : CONTIENT DES CHAMPS SPECIFIQUES A CANARI
!****-------------------------------------------------------------------

#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     RCAPER   : Sigma analyse en vue de la constitution de P0.
!     RSGPHI   : SIGMA PHI calcule par CANARI.
!     RSGHUM   : SIGMA HU calcule par CANARI.

REAL_B,ALLOCATABLE:: RCAPER(:,:,:)
REAL_B,ALLOCATABLE:: RSGPHI(:,:)
REAL_B,ALLOCATABLE:: RSGHUM(:,:)

!****-------------------------------------------------------------------
END MODULE QAGPSF
