C****----------------------------------------------------------------
C****  NA NAIMPO : Gestion de la visualisation des tableaux d'observa
C****  ---------   tions via le sous-programme CAVISO
C****  Auteur                : Ph. Caille                  27/10/92
C****  Derniere modification :
C****----------------------------------------------------------------
#ifdef DOC
C***
C***  LAVISO : .T. visualisation des tableaux d'observations
C***  LAVOLO : .T. visualisation apres la lecture des observations
C***  LAVORO : .T. visualisation apres les residus observes
C***  LAVOCQ : .T. visualisation apres le controle de qualite
C***  LAVOAN : .T. visualisation apres les analyses Ps, T, u, v et Hu
C***
C***  NBSYVO : nombre de SYNOP a visualiser
C***  NBAIVO : nombre d'AIREP a visualiser
C***  NBSBVO : nombre de SATOB a visualiser
C***  NBDRVO : nombre de DRIBU a visualiser
C***  NBTPVO : nombre de TEMP a visualiser
C***  NBPLVO : nombre de PILOT a visualiser
C***  NBSTVO : nombre de SATEM a visualiser
C***  NINDVO : indicateur de transformation de certains parametres
C***            si = 0  visualisation sans aucune modification
C***            si = 1  passage des unites SI aux unites usuelles
C***  NBCLVO : nombre de colonnes pour les impressions (80 ou 132)
C***
C***-----------------------------------------------------------------
#endif
      NAMELIST / NAIMPO /
     S   LAVISO , LAVOLO , LAVORO , LAVOCQ , LAVOAN ,
     S   NBSYVO , NBAIVO , NBSBVO , NBDRVO , NBTPVO , NBPLVO , NBSTVO ,
     S   NINDVO , NBCLVO
