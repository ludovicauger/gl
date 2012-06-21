
      SUBROUTINE BIAIS_NAMELIST(KCRD)

!=====================================================================
!  Objet : lecture du fichier namelist NAMEBIAIS
!
!  Sortie  : KCRD = 0:ok  1: Pb
!
!  Auteur : Puech D.   CNRM/GMAP/AAD
!  Derniere mise a jour : 03/97
!
!=====================================================================

!  - 0 -  Declaration et initialisation des variables

      USE YOMBIAIS
#include "nabiais.h"

      INTEGER, INTENT(OUT) :: KCRD
      KCRD=1

!  - 1 -  Lecture du fichier namelist NAMEBIAIS

      WRITE(NULOUT,1000)
      OPEN(NULNAM,FILE='NAMEBIAIS',STATUS='OLD',FORM='FORMATTED'
     &,ERR=801)
      READ(NULNAM,NAARG,ERR=901)
      IF(NDATFIN < 0) GOTO 902
      IF(NBRESLU <= 0) GOTO 903
      CLOSE(NULNAM)

      KCRD=0
      RETURN 

!------------------ FORMATS et ERREURS -------------------------------

!  - 2 -  Formats

 1000 FORMAT(/,' Lecture du fichier NAMEBIAIS',/,
     &'----------------------------')
 8001 FORMAT(' ERR : biais_namelist : Pas de namelist NAARG',/)
 9001 FORMAT(' ERR : biais_namelist : Pb de lecture ',/)
 9002 FORMAT(' ERR : biais_namelist : NDATFIN non initialise ',/)
 9003 FORMAT(' ERR : biais_namelist : NBRESLU <= 0 ',/)

!  - 3 -  Erreurs

 801  WRITE(NULOUT,8001)
      RETURN          
 901  WRITE(NULOUT,9001)
      CLOSE(NULNAM)
      RETURN
 902  WRITE(NULOUT,9002)
      CLOSE(NULNAM)
      RETURN
 903  WRITE(NULOUT,9003)
      CLOSE(NULNAM)

!---------------------------------------------------------------------

!  - 4 -  Fin du sous-programme

      RETURN
      
      END SUBROUTINE BIAIS_NAMELIST

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::
