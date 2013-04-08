      SUBROUTINE EXTR_NAMELIST_1C(KCRD)

!=====================================================================
!  Objet : lecture du fichier namelist NAMEEXTR
!
!  Sortie  : KCRD = 0:ok  1: Pb
!
!  Auteur : Puech D.   CNRM/GMAP/AAD
!  Derniere mise a jour : 12/97
!
!=====================================================================

!  - 0 -  Declaration et initialisation des variables

USE EXTR_MODULE_1C
#include "extr_namelist_1c.nam.h"
      INTEGER, INTENT(OUT) :: KCRD

      KCRD=0

!  - 1 -  Lecture du fichier namelist NAMEEXTR

      WRITE(NULOUT,1000)
      OPEN(NULNAM0,FILE='NAMEEXTR',STATUS='OLD',FORM='FORMATTED',ERR=801)
      WRITE(NULOUT,*)'FILE OPENED'
      READ(NULNAM0,NAARG,ERR=901)
      WRITE(NULOUT,*)'FILE READ'
      CLOSE(NULNAM0)
      WRITE(NULOUT,*)'FILE CLOSED'
      WRITE(NULOUT,*)'END of EXTR_NAMELIST_1C'

      RETURN 

!------------------ FORMATS et ERREURS -------------------------------

!  - 2 -  Formats

 1000 FORMAT(/,' Lecture du fichier NAMEEXTR',/,&
      '----------------------------')
 8001 FORMAT('     Pas de namelist NAARG',/)
 9001 FORMAT('     Erreur de lecture sur namelist NAARG',/)

!  - 3 -  Erreurs

 801  WRITE(NULOUT,8001)
      RETURN          
 901  WRITE(NULOUT,9001)
      KCRD=1

!---------------------------------------------------------------------

!  - 4 -  Fin du sous-programme

      RETURN

      END SUBROUTINE EXTR_NAMELIST_1C


