MODULE QACOSS

#include "tsmbkind.h"

USE QAPASS


IMPLICIT NONE

SAVE

!****-------------------------------------------------------------------
!**** CD QACOSS : Parametres servant au calcul des covariances d'erreur de
!**** ---------   prevision et niveaux pression sur lesquels ils sont definis
!**** Auteurs : MCP+JH 12/89, PB 10/90, VC 06/93, 04/94
!****-------------------------------------------------------------------
!***  XPPRS  : PRESSION DES JPNVS NIVEAUX
!***  XPLRS  : LOG(XPPRS)
!***  XPOHZ  : PORTEE HORIZONTALE POUR LE GEOPOTENTIEL
!***  XPOHUR : PORTEE HORIZONTALE POUR LE VENT ROTATIONNEL
!***  XPOHUD : PORTEE HORIZONTALE POUR LE VENT DIVERGENT
!***  XPOSST : PORTEE HORIZONTALE POUR LA SST
!***  XPOHHU : PORTEE HORIZONTALE POUR L'HUMIDITE
!***  XRMU   : COEFFICIENT D'AGEOSTROPHISME
!***  XRNU   : RAPPORT (ECART-TYPE DU VENT ROT / E.-T. DU VENT DIV)
!***  XPOVZ  : PORTEE VERTICALE POUR LE GEOPOTENTIEL
!***  XPOVH  : PORTEE VERTICALE POUR L'HUMIDITE
!****-------------------------------------------------------------------
REAL_B :: XPPRS(JPNVS)
REAL_B :: XPLRS(JPNVS)
REAL_B :: XPOHZ(-JPBLS:JPBLS+1,JPNVS)
REAL_B :: XPOHUR(-JPBLS:JPBLS+1,JPNVS)
REAL_B :: XPOHUD(-JPBLS:JPBLS+1,JPNVS)
REAL_B :: XPOSST(-JPBLS:JPBLS+1)
REAL_B :: XPOHHU(-JPBLS:JPBLS+1,JPNVS)
REAL_B :: XRMU(-JPBLS:JPBLS+1,JPNVS)
REAL_B :: XRNU(-JPBLS:JPBLS+1,JPNVS)
REAL_B :: XPOVZ(-JPBLS:JPBLS+1,JPNVS)
REAL_B :: XPOVH(-JPBLS:JPBLS+1,JPNVS)
!****-------------------------------------------------------------------
END MODULE QACOSS
