MODULE QACOSS

#include "tsmbkind.h"

USE QAPASS


IMPLICIT NONE

SAVE

!****-------------------------------------------------------------------
!**** CD QACOSS : Parametres servant au calcul des covariances d'erreur de
!**** ---------   prevision et niveaux pression sur lesquels ils sont definis
!     modif     : LG 03/00  XPOHSN added
!****-------------------------------------------------------------------
!***  XPPRS  : PRESSION DES JPNVS NIVEAUX
!***  XPLRS  : LOG(XPPRS)
!***  XPOHZ  : PORTEE HORIZONTALE POUR LE GEOPOTENTIEL
!***  XPOHUD : PORTEE HORIZONTALE POUR LE VENT DIVERGENT
!***  XPOSST : PORTEE HORIZONTALE POUR LA SST
!***  XPOHSN : PORTEE HORIZONTALE POUR LA NEIGE SN
!***  XPOHHU : PORTEE HORIZONTALE POUR L'HUMIDITE
!***  XRMU   : COEFFICIENT D'AGEOSTROPHISME
!***  XRNU   : RAPPORT (ECART-TYPE DU VENT ROT / E.-T. DU VENT DIV)
!***  XPOVZ  : PORTEE VERTICALE POUR LE GEOPOTENTIEL
!***  XPOVH  : PORTEE VERTICALE POUR L'HUMIDITE
!****-------------------------------------------------------------------
REAL_B :: XPPRS(JPNVS)
REAL_B :: XPLRS(JPNVS)
REAL_B :: XPOHZ(-JPBLS:JPBLS+1,JPNVS)
REAL_B :: XPOHUD(-JPBLS:JPBLS+1,JPNVS)
REAL_B :: XPOSST(-JPBLS:JPBLS+1)
REAL_B :: XPOHHU(-JPBLS:JPBLS+1,JPNVS)
REAL_B :: XRMU(-JPBLS:JPBLS+1,JPNVS)
REAL_B :: XRNU(-JPBLS:JPBLS+1,JPNVS)
REAL_B :: XPOVZ(-JPBLS:JPBLS+1,JPNVS)
REAL_B :: XPOVH(-JPBLS:JPBLS+1,JPNVS)
REAL_B :: XPOHT2(-JPBLS:JPBLS+1)
REAL_B :: XPOHH2(-JPBLS:JPBLS+1)
REAL_B :: XPOHSN(-JPBLS:JPBLS+1)
REAL_B :: XPOHV1(-JPBLS:JPBLS+1)
REAL_B :: XPOVORBL(-JPBLS:JPBLS+1)
REAL_B :: XPODIVBL(-JPBLS:JPBLS+1)
REAL_B :: XNUBL(-JPBLS:JPBLS+1)
REAL_B :: XKPBL(-JPBLS:JPBLS+1)
!****-------------------------------------------------------------------
END MODULE QACOSS
