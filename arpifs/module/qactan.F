      MODULE QACTAN

      IMPLICIT NONE

!--------------------------------------------------------------------
!  CD QACTAN : contient les parametres definissant le domaine ou
!  ---------   est effectuee l'analyse
!  Auteur        : C. Blondin    09/90
!  Modifications : Ph. Caille    03/96
!--------------------------------------------------------------------
!  LINANA : tableau de logiques sur les points de grilles (id GELAT)
!              si LILANA(J) = .T., le point de grille J est analyse
!  NCANLI : indice mini de niveau modele du domaine d'analyse
!  NCANLS : indice maxi de niveau modele du domaine d'analyse
!--------------------------------------------------------------------
      LOGICAL,ALLOCATABLE:: LINANA(:) 

      INTEGER NCANLI 
      INTEGER NCANLS 

! !!!  rajout obsolete pour debugger CY15T2

      INTEGER NCAGLN 
      INTEGER NCAGLS 
      INTEGER NCALOW 
      INTEGER NCALOE 
      END MODULE QACTAN
