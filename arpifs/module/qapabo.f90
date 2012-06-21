      MODULE QAPABO

      IMPLICIT NONE
      SAVE

!****----------------------------------------------------------------
!****  CD QAPABO : Definition geographique des boites d'observations
!****  ---------
!****  Auteur                : Ph. Caille                  31/07/89
!****  Derniere modification : Ph. Caille                  19/03/91
!****----------------------------------------------------------------
!***
!***  Les latitudes  et longitudes sont exprimees en degres. Dans une
!***  boite, les  bords nord et  ouest appartiennent a  la boite, pas
!***  ceux sud et est.
!***
!***   JPBLAN :  latitude maximale nord autorisee
!***   JPBLAS :  latitude minimale sud autorisee
!***   JPBLOE :  longitude maximale est autorisee
!***   JPBLOW :  longitude minimale ouest autorisee
!***   JPBDLA :  longueur d'une boite sur un meridien
!***   JPBDLO :  longueur d'une boite sur un parallele
!***   JPBNLA :  nombre de boites sur un meridien
!***   JPBNLO :  nombre de boites sur un parallele
!***   JPBNBT :  nombre total de boites
!***   JPBNLB :  ( = JPBNLA + 1 ), utilise pour dimensionner certains
!***             tableaux
!***   JPBNLP :  ( = JPBNLO + 1 ), utilise pour dimensionner certains
!***             tableaux
!***   JPBNBU :  ( = JPBNBT + 1 ), utilise pour dimensionner certains
!***             tableaux
!***
!***-----------------------------------------------------------------
      INTEGER, PARAMETER :: JPBLAN=90 
      INTEGER, PARAMETER :: JPBLAS=-90 
      INTEGER, PARAMETER :: JPBLOE=360 
      INTEGER, PARAMETER :: JPBLOW=0 
      INTEGER, PARAMETER :: JPBDLA=10 
      INTEGER, PARAMETER :: JPBDLO=10 

      INTEGER, PARAMETER :: JPBNLA=(JPBLAN-JPBLAS)/JPBDLA 
      INTEGER, PARAMETER :: JPBNLO=(JPBLOE-JPBLOW)/JPBDLO 
      INTEGER, PARAMETER :: JPBNBT=(JPBNLA-2)*JPBNLO+2 
      INTEGER, PARAMETER :: JPBNLB=JPBNLA+1 
      INTEGER, PARAMETER :: JPBNLP=JPBNLO+1 
      INTEGER, PARAMETER :: JPBNBU=JPBNBT+1 
      END MODULE QAPABO
