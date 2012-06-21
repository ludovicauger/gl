      MODULE QAREF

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

!     REF_SST       : portee horizontale de reference pour la SST

      REAL REF_STAT(JPNVS,6) 
      REAL REF_SST 
!***  ------------------------------------------------------------------
      END MODULE QAREF
