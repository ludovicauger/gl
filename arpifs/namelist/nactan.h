C****----------------------------------------------------------------
C****  NA NACTAN : contient les parametres definissant le domaine ou
C****  ---------   est effectuee l'analyse
C****  Auteur                : C. Blondin                  27/09/90
C****  Derniere modification :
C****----------------------------------------------------------------
#ifdef DOC
C***
C***  NCAGLN : indice mini de pseudo-latitude du domaine d'analyse
C***  NCAGLS : indice maxi de pseudo-latitude du domaine d'analyse
C***  NCALOW : indice mini de pseudo-longitude du domaine d'analyse
C***  NCALOE : indice maxi de pseudo-longitude du domaine d'analyse
C***  NCANLI : indice mini de niveau modele du domaine d'analyse
C***  NCANLS : indice maxi de niveau modele du domaine d'analyse
C***
C***-----------------------------------------------------------------
#endif
      NAMELIST / NACTAN / NCAGLN,NCAGLS,NCALOW,NCALOE,NCANLI,NCANLS
