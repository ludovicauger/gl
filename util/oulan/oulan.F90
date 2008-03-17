      PROGRAM OULAN
!
!--------------------------------------------------------------------
!  DK OULAN : constitution des fichiers d'observations pour ARPEGE
!  --------   a partirr de la BDM
!
!  Auteur                : Ph. Caille                  04/01/96
!  Derniere modification :
!--------------------------------------------------------------------
!
!  - 0 -  Declaration et initialisations des variables
!         --------------------------------------------
!

#include "oulan_yomcsts2.h"

!
!--------------------------------------------------------------------
!
!  - 1 -  Initialisations generales
!         -------------------------
!
 100  CONTINUE
 
!
      CALL OULAN_INIT
!
!      OPEN (NULOUT,FILE='OULOUTPUT',STATUS='UNKNOWN',FORM='FORMATTED')
      OPEN (UNIT=NULOUT,FILE='OULOUTPUT')
!
!--------------------------------------------------------------------
!
!  - 2 -  Lecture des NAMELIST
!         --------------------
!
 200  CONTINUE
!
      CALL OULAN_NAMELIST
!
!--------------------------------------------------------------------
!
!  - 3 -  Extractions
!         -----------
!
 300  CONTINUE
!
      CALL OULAN_LAM_EXTRACT 
!
!-------------------------------------------------------------------
!
      STOP
      END
