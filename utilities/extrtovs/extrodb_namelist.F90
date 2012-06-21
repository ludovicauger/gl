SUBROUTINE extrodb_namelist(kcrd)

!=====================================================================
!  Objet : lecture du fichier namelist NAMEEXTR
!
!  Sortie  : kcrd = 0:ok  1: Pb
!
!  Auteur : Puech D.   CNRM/GMAP/AAD
!  Derniere mise a jour : 12/97
!
!=====================================================================

!  - 0 -  Declaration et initialisation des variables

#include "tsmbkind.h"
USE EXTRODB_MODULE
implicit none
#include "extrodb_namelist.h"
  INTEGER_M, INTENT(OUT) :: kcrd

  kcrd=0

!  - 1 -  Lecture du fichier namelist NAMEEXTR

  write(NULOUT,1000)
  open(NULNAM0,FILE='NAMEEXTR',STATUS='OLD',FORM='FORMATTED' &
   &,ERR=801)
  read(NULNAM0,NAARG,ERR=901)
  close(NULNAM0)

  RETURN 

!------------------ FORMATS et ERREURS -------------------------------

!  - 2 -  Formats

 1000 format(/,' Lecture du fichier NAMEEXTR',/, &
  &'----------------------------')
 8001 format('     Pas de namelist NAARG',/)
 9001 format('     Erreur de lecture sur namelist NAARG',/)

!  - 3 -  Erreurs

 801  write(NULOUT,8001)
      RETURN          
 901  write(NULOUT,9001)
      kcrd=1
      close(NULNAM0)

!---------------------------------------------------------------------

!  - 4 -  Fin du sous-programme

RETURN
END SUBROUTINE extrodb_namelist


