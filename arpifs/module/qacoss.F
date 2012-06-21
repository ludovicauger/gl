      MODULE QACOSS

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
      REAL XPPRS(JPNVS) 
      REAL XPLRS(JPNVS) 
      REAL XPOHZ(-JPBLS:JPBLS+1,JPNVS) 
      REAL XPOHUR(-JPBLS:JPBLS+1,JPNVS) 
      REAL XPOHUD(-JPBLS:JPBLS+1,JPNVS) 
      REAL XPOSST(-JPBLS:JPBLS+1) 
      REAL XPOHHU(-JPBLS:JPBLS+1,JPNVS) 
      REAL XRMU(-JPBLS:JPBLS+1,JPNVS) 
      REAL XRNU(-JPBLS:JPBLS+1,JPNVS) 
      REAL XPOVZ(-JPBLS:JPBLS+1,JPNVS) 
      REAL XPOVH(-JPBLS:JPBLS+1,JPNVS) 
!****-------------------------------------------------------------------
      END MODULE QACOSS
