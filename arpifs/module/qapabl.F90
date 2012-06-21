MODULE QAPABL


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!****-------------------------------------------------------------------
!****   QAPABL : Definition des parametres de dimensionnement maximal
!****   ------   des tableaux du coeur de l'analyse
!****
!****  Auteurs : YD 07/89 + MCP 01/90, VC 03/92, 06/93
!****-------------------------------------------------------------------
!***  JPTASM : nombre maximum de taches en parallele
!***  JPNPM  : nombre maximum de predicteurs selectionnables
!***  JPNPM2 : taille maximale de la matrice
!***  JP3KSE : nombre maximum d'obs. pour la selection geographique
!***  JPKZMA : nombre maximum de predicteurs pour la selection statistique
!****-------------------------------------------------------------------
INTEGER_M, PARAMETER :: JPTASM=8
INTEGER_M, PARAMETER :: JPNPM=1100
INTEGER_M, PARAMETER :: JP3KSE=3000
INTEGER_M, PARAMETER :: JPKZMA=950
INTEGER_M, PARAMETER :: JPNPM2=50
INTEGER_M, PARAMETER :: JPNIV=150
!****-------------------------------------------------------------------
END MODULE QAPABL
