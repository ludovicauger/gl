
PROGRAM fcqodb

!=====================================================================
!  Objet : lecture xxxxx pour fcq
!
!  Appels : 
!
!  Auteur : Puech D.    CNRM/GMAP/AAD
!---------------------------------------------------------------------
! 16/05/2001 : V01 : re-ecriture pour odb 
!=====================================================================


!---------------------  INITIALISATIONS  -----------------------------

!  - 0 -  Declaration et initialisation des variables
#include "tsmbkind.h"
USE FCQODB_MODULE 
USE YOMDB

implicit none
! definitions odb
  character(len=4) :: nombase = '    '
  INTEGER_M :: info(32), ierr
  REAL_B :: zinfo

!  - 1 - initialisations
!-----------------------------------
  call fcqodb_init_0
  call fcqodb_init_1
  call getenv('ODB_CMA',nombase)

  if (nombase == '    ') then
    call MAN_FCQ_BDM_FUS
  else

!  - 2 -  ouvertures
!-----------------------------------
    call opendb(nombase,'READONLY',info,0)
    open (UNIT=NULCQ,FILE='BDM_CQ',STATUS='NEW',FORM='FORMATTED',IOSTAT=ierr,ERR=901)

    write (NULOUT,501)
    call date_and_time(CLDATE,CLHEUR)

!  - 3 -  calcul des flags
!-----------------------------------
    call fcqodb_synop(nombase)
    call fcqodb_synor(nombase)
    call fcqodb_radome(nombase)
    call fcqodb_ship(nombase)
    if(nombase == 'ECMA') then
      call fcqodb_AIREP
      call fcqodb_SATOB
    endif
    call fcqodb_DRIBU(nombase)
    call fcqodb_TEMP(nombase)
    call fcqodb_PILOT(nombase)

!  - 4 -  Fin de programme
!------------------------------------------------------------------
    call closedb(.false.)
  endif

  STOP

!------------------ FORMATS et ERREURS -------------------------------

!  - 5 -  Formats

 501  format(//,2X,94('*'),/,'  *  Constitution du fichier pour la ', &
        & 'recopie des codes qualite dans la BDM  (s/p MAN_FCQ_BDM)  *',/,2X,94('*'),/)
 9001 format(' Probleme lors de l''ouverture du fichier pour la reecriture des codes ', &
        & 'qualite dans la BDM',//,'   code reponse : ',I14,//)

!  - 6 -  Erreurs

 901  write(NULOUT,9001) ierr

END PROGRAM fcqodb

