!#####################################################################
!
!  Objet : Recuperation des donnees CMAFOC utiles
!          Lecture fichier "data_tovs"
!
!  Modules :
!     extrodb_lec          12/97
!     extrodb_lecdata_0    12/97
!     extrodb_lecarch      12/97
!
!  Auteur : Puech D.   CNRM/GMAP/AAD
!
!=====================================================================
!
! Modifications
!  21/05/1999 : V03 : passage a 43 niveaux
!  18/06/1999 : V03 : changement adresse biais =f(IRESUP)
!  09/08/1999 : V03 : lecture predicteurs sur NCM1BCP9-12
!  29/09/1999 : V04 : separation DATA_TOVS et Tb
!  19/04/2000 : V05 : passage a odb
!
!#####################################################################


SUBROUTINE extrodb_lec(KIND,PREF_NEW,PTOVS_NEW,PTB_NEW)

!=====================================================================
!  Objet : Lecture des donnees tovs obs et residus et infos
!
!     Entrees : KIND = indice satellite
!               PREF_NEW = date milieu periode, heure, nb tovs
!               PTOVS_NEW = reseaux tovs
!
!  Appel : 
!      extr_impr.f : EXTR_IMPR_1
!---------------------------------------------------------------------
! 25/10/1999 : V04 : altitude orographie modele
! 19/04/2000 : V05 : passage odb
!=====================================================================

!  - 0 -  Declaration et initialisation des variables
#include "tsmbkind.h"
USE EXTRODB_MODULE
USE YOMCOCTP, ONLY : NGTHR1, NGTHR2
USE YOMVNMB, ONLY : NVNUMB
USE YOMDB
implicit none
#include "extrodb_fonction.h"


  INTEGER_M, INTENT(IN) :: KIND
  type(REF_TOVS), INTENT(OUT) :: PREF_NEW
  type(DATA_TOVS), INTENT (INOUT) :: PTOVS_NEW(NBMOCMA)
  REAL_B, INTENT (INOUT) :: PTB_NEW(NBMOCMA,2,NBCANO)

  INTEGER_M :: jobs, jw, j, iobs, isatid, iscan, ioch, itpm, ibox
  INTEGER_M :: imini, is, ivnm, ic, ip
  INTEGER_M :: iobpnt(NBMOCMA)
  INTEGER_M :: IPOS_CANAL


!  - 1 -  Lecture et impression des donnees generales
!----------------------------------------------------------

  PREF_NEW%ndate  = NDATRESO        ! date milieu periode
  PREF_NEW%nheur  = NHRESO          ! heure  "       "
  PREF_NEW%NBTOVS = NTNBOBSAT(KIND) ! nb obs pour le sat


!  - 2 - recuperation des donnees
!----------------------------------------------------------

  iobs = 0 
  lecobs : do jobs=1,INBOBS
    isatid=ROBHDR(jobs,MDB_ident_AT_hdr)
    if ( isatid /= NTSAT(KIND) ) cycle lecobs  
    iobs=iobs+1
    PTOVS_NEW(iobs)%ndate  = int(ROBHDR(jobs,MDBDAT))
    PTOVS_NEW(iobs)%nheur  = int(ROBHDR(jobs,MDBETM))
    PTOVS_NEW(iobs)%vzsurf = ROBHDR(jobs,MDBMOR)
! position geographique lat, lon
    PTOVS_NEW(iobs)%vlat = ROBHDR(jobs,MDBLAT)*180._JPRB/PI
    PTOVS_NEW(iobs)%vlon = ROBHDR(jobs,MDBLON)*180._JPRB/PI
! indic terrain - nuages - angle - zsurf - ozone
    PTOVS_NEW(iobs)%npos  = INT(ROBHDR(jobs,MDBLSQ))
    PTOVS_NEW(iobs)%nciel = INT(ROBHDR(jobs,MDBDPT))
    iscan = INT(ROBHDR(jobs,MDBSLC))
    ioch = INT(ROBHDR(jobs,MDBOCH))
    itpm = KBITLU(ioch,1,10)
    if ( itpm == NGTHR2) then
      ibox = mod(iscan,1000)/10
      imini = mod(iscan,10)
      PTOVS_NEW(iobs)%nscan = 3*(mod(ibox-1,6))+mod(imini-1,3)+1
      if ((ibox < 1).or.(ibox > 30)) PTOVS_NEW(iobs)%nscan = -999
      if ((imini < 1).or.(imini > 6)) PTOVS_NEW(iobs)%nscan = -999
      is = PTOVS_NEW(iobs)%nscan
      if ((is < 1).or.(is > 18)) PTOVS_NEW(iobs)%nscan = -999
    else if ( itpm == NGTHR1) then
      iscan = mod(iscan,100)
      if ((iscan > 56) .or. (iscan < 1)) then
        PTOVS_NEW(iobs)%nscan = -999
      else
        iscan = max(2,iscan)
        iscan = min(55,iscan)
        PTOVS_NEW(iobs)%nscan = 1 + (iscan -2)/3
      endif
    endif
    PTOVS_NEW(iobs)%vozo = ROBHDR(jobs,MDBOZO)
! lecture directe des predicteurs
    PTOVS_NEW(iobs)%prede(1) = ROBHDR(jobs,MDB1BCP9)
    PTOVS_NEW(iobs)%prede(2) = ROBHDR(jobs,MDB1BCP10)
    PTOVS_NEW(iobs)%prede(3) = ROBHDR(jobs,MDB1BCP11)
    PTOVS_NEW(iobs)%prede(4) = ROBHDR(jobs,MDB1BCP12)
! boucle sur le nb de wagons
    lecwagon : do jw=MLNKH2B(jobs),MLNKH2B(jobs+1)-1
      ivnm = INT(ROBODY(jw,MDBVNM))   ! type d'obs
      if( ivnm == NVNUMB(50)) then  
        ic = INT(ROBODY(jw,MDBPPP))   ! num canal
        ip = IPOS_CANAL(NTSAT(KIND),ic)
        if( ip /= 0) then
          PTB_NEW(iobs,1,ip) = ROBODY(jw,MDBVAR)    ! Tb
          PTB_NEW(iobs,2,ip) = ROBODY(jw,MDBOMF)    ! residus Tb
          PTB_NEW(iobs,2,ip) = PTB_NEW(iobs,2,ip)+ROBODY(jw,MDBTORB)
        endif
      endif
    enddo lecwagon
  enddo lecobs   

return
END SUBROUTINE extrodb_lec

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::


SUBROUTINE extrodb_lecdata_0(KNBRES,PREF_ARCH,KCRD)

!=====================================================================
!
!  Objet : Lecture du fichier "data_tovs" pour initialisations
!
!  Arguments =
! Sorties : KNBRES = nb de reseaux archives
!           PREF_ARCH = date, heure, nb obs des reseaux
!           KCRD = KCRD = 0:ok   
!                         1:pb de lecture ou pas de reseau
!    fichier "data_tovs" ouvert sur NULTOVS
!
!=====================================================================

!  - 0 -  Declaration et initialisation des variables
#include "tsmbkind.h"
USE EXTRODB_MODULE
implicit none

  INTEGER_M, INTENT(OUT) :: KNBRES
  TYPE(REF_TOVS), INTENT(OUT) :: PREF_ARCH(NBRESM)
  INTEGER_M, INTENT(OUT) :: KCRD
 
  INTEGER_M :: j, ival

  KCRD=0
  KNBRES=0

!  - 1 -  Lecture des donnees generales

  read(NULTOVS,ERR=902,END=902) ival, KNBRES                  !article 1
  if (KNBRES == 0) goto 902
  read(NULTOVS,ERR=902,END=902) (PREF_ARCH(j),j=1,KNBRES)     !article 2

!  - 2 -  Traitement des donnees initiales

  NBMOBS= -9999
  do j=1,KNBRES
    NBMOBS = MAX(NBMOBS,PREF_ARCH(j)%nbtovs)
  enddo

  return

!------------------ FORMATS et ERREURS -------------------------------

!  - 3 -  Erreurs

 902  KCRD=1
  return

!  - 4 -  Fin du sous-programme avec PB

return
END SUBROUTINE extrodb_lecdata_0

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::


SUBROUTINE extrodb_lecarch(KNBO,PTOVS_ARCH,PTB_ARCH,KCRD)

!=====================================================================
!
!  Objet : Lecture du fichier "data_tovs" pour initialisations
!
!  Arguments =
! Entree  : KNBO = nb d'obs
! Sorties : PTOVS_ARCH = donnees tovs archives
!           PTB_ARCH = Tb
!           KCRD = KCRD = 0:ok   1:Pb
!
!=====================================================================

!  - 0 -  Declaration et initialisation des variables
#include "tsmbkind.h"
USE EXTRODB_MODULE
implicit none

  INTEGER_M, INTENT(IN) :: KNBO
  type(DATA_TOVS), INTENT(OUT) :: PTOVS_ARCH(NBMOBS)
  REAL_B, INTENT(OUT) :: PTB_ARCH(NBMOBS,2,NBCANO)
  INTEGER_M, INTENT(OUT) :: KCRD

  INTEGER_M :: jobs

  KCRD=1

!  - 1 -  Lecture des donnees
  read(NULTOVS,ERR=901,END=901)  &
 &   (PTOVS_ARCH(jobs),PTB_ARCH(jobs,:,:),jobs=1,KNBO)

  KCRD=0
  return

!------------------ FORMATS et ERREURS -------------------------------

!  - 2 -  Formats

 9001 format(' ERR : extrodb_lecarch : Pb lecture donnees ',/)

!  - 3 -  Erreurs

 901  write(NULOUT,9001)
  return

END SUBROUTINE extrodb_lecarch 

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

