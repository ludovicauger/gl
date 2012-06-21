!****----------------------------------------------------------------
!****  NA NAIMPO : Gestion de la visualisation des tableaux d'observa
!****  ---------   tions via le sous-programme CAVISO
!****  Auteur                : Ph. Caille                  27/10/92
!****  Derniere modification :
!****----------------------------------------------------------------
#ifdef DOC
!***
!***  LAVISO : .T. visualisation des tableaux d'observations
!***  LAVOLO : .T. visualisation apres la lecture des observations
!***  LAVORO : .T. visualisation apres les residus observes
!***  LAVOCQ : .T. visualisation apres le controle de qualite
!***  LAVOAN : .T. visualisation apres les analyses Ps, T, u, v et Hu
!***
!***  NBSYVO : nombre de SYNOP a visualiser
!***  NBAIVO : nombre d'AIREP a visualiser
!***  NBSBVO : nombre de SATOB a visualiser
!***  NBDRVO : nombre de DRIBU a visualiser
!***  NBTPVO : nombre de TEMP a visualiser
!***  NBPLVO : nombre de PILOT a visualiser
!***  NBSTVO : nombre de SATEM a visualiser
!***  NINDVO : indicateur de transformation de certains parametres
!***            si = 0  visualisation sans aucune modification
!***            si = 1  passage des unites SI aux unites usuelles
!***  NBCLVO : nombre de colonnes pour les impressions (80 ou 132)
!***
!***-----------------------------------------------------------------
#endif
      NAMELIST / NAIMPO /
     &   LAVISO , LAVOLO , LAVORO , LAVOCQ , LAVOAN ,
     &   NBSYVO , NBAIVO , NBSBVO , NBDRVO , NBTPVO , NBPLVO , NBSTVO ,
     &   NINDVO , NBCLVO
