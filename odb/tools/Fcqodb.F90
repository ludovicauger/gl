
PROGRAM fcqodb

!=====================================================================
!  Objet : lecture xxxxx pour fcq

!  Appels : 

!  Auteur : Puech D.    CNRM/GMAP/AAD
!---------------------------------------------------------------------
! 16/05/2001 : V01 : re-ecriture pour odb 
! 15/09/2014 : add solomm, tempomm, pilomm subroutines calls
!=====================================================================

!---------------------  INITIALISATIONS  -----------------------------

!  - 0 -  Declaration et initialisation des variables
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE FCQODB_MODULE 
USE YOMDB

implicit none
#include "opendb.h"
#include "getatdb.h"
#include "putatdb.h"
#include "closedb.h"

! definitions odb
character(len=4) :: nombase = '    '
INTEGER(KIND=JPIM) :: info(32), ierr
REAL(KIND=JPRB) :: ZHOOK_HANDLE
character(len=8) :: nomexp

#include "openmp_obs.h"

!  - 1 - initialisations
!-----------------------------------
IF (LHOOK) CALL DR_HOOK('FCQODB',0,ZHOOK_HANDLE)
call fcqodb_init_0
call fcqodb_init_1
call get_environment_variable('ODB_CMA',nombase)

if (nombase == '    ') then
  call MAN_FCQ_BDM_FUS
else

!  - 2 -  ouvertures
!-----------------------------------
  call opendb(nombase,'READONLY',info,0)
  open (UNIT=NULCQ,FILE='BDM_CQ',STATUS='NEW',FORM='FORMATTED',IOSTAT=ierr,ERR=901)

  write (NULOUT,501)
  call date_and_time(CLDATE,CLHEUR)
  info(1) = -1
  call getatdb('@DESC',-1,info,1)  ! allocate ROBDDR
  nomexp=transfer(ROBHDR(1,MDB_EXPVER_AT_DESC),nomexp)
  if (nomexp == '') nomexp='TEST'
  write(NULCQ,'(a8,1x,i8,1x,i2)') nomexp, int(ROBHDR(1,MDB_ANDATE_AT_DESC)), &
    & int(ROBHDR(1,MDB_ANTIME_AT_DESC))
  info(1) = -1
  call putatdb('@DESC',-1,info,1)

!  - 3 -  calcul des flags
!-----------------------------------
  call fcqodb_SYNOP(nombase)
  call fcqodb_SOLOMM(nombase)
  call fcqodb_DRIBU(nombase)
  call fcqodb_TEMPOMM(nombase)
  call fcqodb_TEMP(nombase)
  call fcqodb_PILOMM(nombase)
  call fcqodb_PILOT(nombase)

!  - 4 -  Fin de programme
!------------------------------------------------------------------
  call closedb(.false.)
endif

STOP
IF (LHOOK) CALL DR_HOOK('FCQODB',1,ZHOOK_HANDLE)

!------------------ FORMATS et ERREURS -------------------------------

!  - 5 -  Formats

501  format(//,2X,94('*'),/,'  *  Constitution du fichier pour la ', &
 & 'recopie des codes qualite dans la BDM  (s/p MAN_FCQ_BDM)  *',/,2X,94('*'),/)  
9001 format(' Probleme lors de l''ouverture du fichier pour la reecriture des codes ', &
 & 'qualite dans la BDM',//,'   code reponse : ',I14,//)  

!  - 6 -  Erreurs

901  write(NULOUT,9001) ierr

#include "openmp_obs_undef.h"

END PROGRAM fcqodb

