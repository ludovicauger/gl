MODULE QAPABO


#include "tsmbkind.h"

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
INTEGER_M, PARAMETER :: JPBLAN=90
INTEGER_M, PARAMETER :: JPBLAS=-90
INTEGER_M, PARAMETER :: JPBLOE=360
INTEGER_M, PARAMETER :: JPBLOW=0
INTEGER_M, PARAMETER :: JPBDLA=10
INTEGER_M, PARAMETER :: JPBDLO=10

INTEGER_M, PARAMETER :: JPBNLA=(JPBLAN-JPBLAS)/JPBDLA
INTEGER_M, PARAMETER :: JPBNLO=(JPBLOE-JPBLOW)/JPBDLO
INTEGER_M, PARAMETER :: JPBNBT=(JPBNLA-2)*JPBNLO+2
INTEGER_M, PARAMETER :: JPBNLB=JPBNLA+1
INTEGER_M, PARAMETER :: JPBNLP=JPBNLO+1
INTEGER_M, PARAMETER :: JPBNBU=JPBNBT+1
END MODULE QAPABO
