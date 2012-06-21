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
!       EMMST   pour la SST

REAL_B,ALLOCATABLE:: EMMZ(:,:)
REAL_B,ALLOCATABLE:: EMMH(:,:)
REAL_B,ALLOCATABLE:: EMMST(:)
REAL_B,ALLOCATABLE:: EMMSN(:)
REAL_B,ALLOCATABLE:: EMMT2(:)
REAL_B,ALLOCATABLE:: EMMH2(:)
REAL_B,ALLOCATABLE:: EMMV1(:)
!     Tableaux de gestion du passage du nombre et de l'ordre initiaux 
!     des obs a ceux utilises dans CANARI (cause halo + tri)
!       MORDCA(i)=j avec i n° ordre initial et j n° ordre dans CANARI
!       MTYPCA(i)=type obs avec i n° dans l'ordre initial

INTEGER_M,ALLOCATABLE:: MORDCA(:)
INTEGER_M,ALLOCATABLE:: MTYPCA(:)

!****-------------------------------------------------------------------
END MODULE QARBUR
