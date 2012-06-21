      MODULE QAETEO

      USE PARDIMO

      USE QAPASS

      IMPLICIT NONE
      SAVE

!--------------------------------------------------------------------
!  QAETEO : comdeck  contenant  les tableaux  des ecarts-types
!  ------   d'erreurs d'observation

!  Auteur : Ph. Caille   03/91
!--------------------------------------------------------------------
!   JPEOTO : nombre de sous-types d'observations (egal au maximum
!            des nombres de sous-types pour chaque type d'obs.)
!   JPEOPO : nombre  de parametres  (Z, T, etc...)  pour lesquels
!            les ecart-types d'erreur d'obs.  sont disponibles.
!   ECTERO : ecart-types d'erreur d'observation, ranges par types
!            d'observations, sous-types d'observations, parametres
!            et niveaux de pression
!   ETEOST : idem, specifique aux SATEM pour les epaisseurs
!   ETEOHU : idem, specifique aux SATEM pour les humidites

! Pour de plus amples  informations voir les commentaires  dans le
! sous-programme "CABIYO"
!--------------------------------------------------------------qaeteo
      INTEGER, PARAMETER :: JPEOTO=5 
      INTEGER, PARAMETER :: JPEOPO=5 

      REAL ECTERO(JPNOTP,JPEOTO,JPEOPO,JPNVS) 
      REAL ETEOST(JPNVS*(JPNVS-1)/2) 
      REAL ETEOHU(3) 

      END MODULE QAETEO
