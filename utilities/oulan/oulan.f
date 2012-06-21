      SUBROUTINE OULAN
C
C--------------------------------------------------------------------
C  DK OULAN : constitution des fichiers d'observations pour ARPEGE
C  --------   a partirr de la BDM
C
C  Auteur                : Ph. Caille                  04/01/96
C  Derniere modification :
C--------------------------------------------------------------------
C
C  - 0 -  Declaration et initialisations des variables
C         --------------------------------------------
C

#include "yomcsts_oulan.h"

C
C--------------------------------------------------------------------
C
C  - 1 -  Initialisations generales
C         -------------------------
C
 100  CONTINUE
C
      CALL OULAN_INIT
C
      OPEN (NULOUT,FILE='OULOUTPUT',STATUS='UNKNOWN',FORM='FORMATTED')
C
C--------------------------------------------------------------------
C
C  - 2 -  Lecture des NAMELIST
C         --------------------
C
 200  CONTINUE
C
      CALL OULAN_NAMELIST
C
C--------------------------------------------------------------------
C
C  - 3 -  Extractions
C         -----------
C
 300  CONTINUE
C
      CALL OULAN_EXTRACT
C
C-------------------------------------------------------------------
C
      STOP
      END
