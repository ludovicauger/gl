MODULE QARBUR


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!****-------------------------------------------------------------------
!       QARBUR : tableaux speciaux CANARI pour le calcul des residus
!****-------------------------------------------------------------------
!     Tableaux des erreurs du modele aux points d'observation:
!       EMMZ    pour PHI
!       EMMH    pour Hu
!       EMMST   pour SST
!****-------------------------------------------------------------------
REAL_B,ALLOCATABLE:: EMMZ(:,:)
REAL_B,ALLOCATABLE:: EMMH(:,:)
REAL_B,ALLOCATABLE:: EMMST(:)
REAL_B,ALLOCATABLE:: EMMSN(:)
REAL_B,ALLOCATABLE:: EMMT2(:)
REAL_B,ALLOCATABLE:: EMMH2(:)
REAL_B,ALLOCATABLE:: EMMV1(:)
!****-------------------------------------------------------------------
END MODULE QARBUR
