MODULE QADOCK

#include "tsmbkind.h"

USE PARDIMO

USE QAPREX


IMPLICIT NONE

SAVE

!****-------------------------------------------------------------------
!****   QADOCK : DONNEES POUR LA RECHERCHE DES OBSERVATIONS
!****   ------   DANS LE CADRE DE L'ANALYSE EN GENERAL.
!****             (CONTRACTION DE "CAPITAINE HADDOCK" OU BIEN
!****              DE DONNEES POUR CKANEVA, AU CHOIX.)
!****  AUTEURS : JH 04/90, PB 12/90, CB 02/91, VC 06/93, VC 08/94, WS 03/99
!****-------------------------------------------------------------------
!*** PARAMETRES D'INITIALISATION AVANT APPEL A CANEVA A PARTIR DE CARTOI
!*** TABLEAUX DE CONTRAINTES GEOGRAPHIQUES ET STATISTIQUES.
!*** ------------------------------------------------------
!**  NMXGBA : NBRE MAX OBS POUR L'EXTRACTION PRIMAIRE (BOITE + BOITES VOIS)
!**  NMXGQA : NBRE MAX D'OBS PAR SECTEUR (CELA PEUT IMPOSER UNE SELECTION)
!**  QDSTRA : DISTANCE MAX DE SELECTION DU NUAGE DE PTS (EN M)
!**  QDSTVA : DISTANCE MAX DE SELECTION EN PRESSION (EN PA)
!**  MINMA  : NBRE DE PREDICTEURS PAR PREDICTAND
!*** -------------------------------------------------------------------
!*** PARAMETRE A REGLER SELON LA REPARTITION DES OBS ET LA LONGUEUR
!***  DU DOMAINE (defaut ARPEGE : 1500 km, defaut ALADIN : 500 km).
!*** --------------------------------------------------------------
!**  QHAANA : DISTANCE AJOUTEE POUR FABRIQUER HALO ANALYSE
!****-------------------------------------------------------------------
INTEGER_M :: NMXGBA(JPNOTP)
INTEGER_M :: NMXGQA(JPNOTP)
REAL_B :: QDSTRA(JPNOTP)
REAL_B :: QDSTVA(JPNOTP)
INTEGER_M :: MINMA(JPANAL)
REAL_B :: QHAANA
REAL_B :: QCORMIN(JPANAL)
REAL_B :: QDELPI(JPANAL)
!****-------------------------------------------------------------------
END MODULE QADOCK
