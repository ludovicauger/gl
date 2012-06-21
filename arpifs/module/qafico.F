      MODULE QAFICO

      IMPLICIT NONE

!****----------------------------------------------------------------
!**** CD QAFICO : Definition  des  nom,  unite  logique  et  date  du
!**** ---------   fichier  d'observations.  Definition  des  tableaux
!****             speciaux pour les articles d'informations generales
!****  Auteur                : Ph. Caille                  04/04/90
!****  Derniere modification :
!****----------------------------------------------------------------
!***   CNOMFO : nom du fichier d'observations
!***   CARDAT : date du fichier d'observations
!***   CFICPR : nom du fichier d'observations provisoire, utilise si
!***            l'on recopie uniquement les obs. chargees en memoire
!***   CFICOS : nom du fichier d'observations issu de CANARI
!***   NUNITO : unite logique du fichier d'observations
!***   NUNIPR : unite logique d'un fichier provisoire d'observations
!***   NUNICQ : unite  logique du fichier contenant les  informations
!***            necessaires a la reecriture des codes qualite dans la
!***            BDM
!***   MODDR1 : tableau  contenant le premier  article d'informations
!***            generales
!***   MODDR2 : tableau  contenant le  second article  d'informations
!***            generales
!***-----------------------------------------------------------------
      CHARACTER CNOMFO*6 
      CHARACTER CARDAT*11 
      CHARACTER CFICOS*7 
      CHARACTER CFICPR*6 
      INTEGER MODDR1(512) 
      INTEGER MODDR2(512) 
      INTEGER NUNITO 
      INTEGER NUNICQ 
      INTEGER NUNIPR 

      END MODULE QAFICO
