MODULE QAREF

#include "tsmbkind.h"

USE QAPASS


IMPLICIT NONE

SAVE

!***  ------------------------------------------------------------------
!**** CD QAREF : PROFILS DE REFERENCE DES PARAMETRES DU MODELE STATISTIQUE
!***  ------------------------------------------------------------------
!     REF_STAT(x,1) : pression de reference
!     REF_STAT(x,2) : ecart-type d'erreur de reference pour le geopotentiel
!     REF_STAT(x,3) : ecart-type d'erreur de reference pour la temperature
!     REF_STAT(x,4) : ecart-type d'erreur de reference pour le vent
!     REF_STAT(x,5) : portee verticale de reference
!     REF_STAT(x,6) : portee horizontale de reference

!     REF_S_SST     : ecart-type pour la SST
!     REF_S_SN      : ecart-type pour la neige
!     REF_S_T2      : ecart-type pour T2m
!     REF_S_H2      : ecart-type pour Hu2m
!     REF_S_V1      : ecart-type pour V10m

!     REF_A_SST     : portee horizontale de reference pour la SST
!     REF_A_SN      : portee horizontale de reference pour la neige
!     REF_A_T2      : portee horizontale de reference pour T2m
!     REF_A_H2      : portee horizontale de reference pour H2m
!     REF_A_VOR1    : portee horizontale de reference pour la vorticite a 10m
!     REF_A_DIV1    : portee horizontale de reference pour la divergence a 10m

!     REF_NU_BL     : coefficient d'ageostrophisme dans la couche limite
!     REF_KP_BL     : coefficient d'extension verticale pour la couche limite


REAL_B :: REF_STAT(JPNVS,6)
REAL_B :: REF_S_SST, REF_S_SN, REF_S_T2, REF_S_H2, REF_S_V1,&
         &REF_A_SST, REF_A_SN, REF_A_T2, REF_A_H2,&
         &REF_A_VOR1,REF_A_DIV1,REF_NU_BL,REF_KP_BL 
!***  ------------------------------------------------------------------
END MODULE QAREF
