      PROGRAM BATOR
C
C--------------------------------------------------------------------
C  DK BATOR : constitution d'un CMAFOC a partir d'un fichier d'obser-
C  --------   vations idoine, issu de la BDM (via OULAN)
C  Auteur                : Ph. Caille                  04/01/96
C  Derniere modification :
C--------------------------------------------------------------------
C
C  - 0 -  Declaration et initialisations des variables
C         --------------------------------------------
C
#include "bator_yomcsts.h"
C
C
C--------------------------------------------------------------------
C
C  - 1 -  Initialisations generales
C         -------------------------
C
 100  CONTINUE
C
      CALL BATOR_INIT
C
C--------------------------------------------------------------------
C
C  - 2 -  Traitement des observations
C         ---------------------------
C
 200  CONTINUE
C
      CALL BATOR_TICOLI
C
C
C-------------------------------------------------------------------
C
      STOP
      END
