!#####################################################################
!
!  Objet : Archivage sur fichier "data_tovs_*"
!
!  Modules :
!     extrodb_archiv     12/97
!     extrodb_arch_1     12/97
!     extrodb_arch_2     12/97
!     extrodb_arch_3     12/97
!
!  Auteur : Puech D.   CNRM/GMAP/AAD
!
!=====================================================================
!  21/05/1999 : V03 : suppression IOPER remplace par NBRESM
!  29/09/1999 : V04 : separation DATA_TOVS et Tb
!  19/04/2000 : V05 : passage a odb
!#####################################################################


SUBROUTINE extrodb_archiv(KNUMSAT,PREF_NEW,PTOVS_NEW,PTB_NEW,KCRD)

!=====================================================================
!  Objet : Archivage des donnees tovs obs et residus et infos
!
!     Entrees : KNUMSAT = numero satellite
!               PREF_NEW = date milieu periode, heure, nb de tovs
!               PTOVS_NEW = reseaux tovs
!               PTB_NEW = Tb
!     Sortie  : KCRD = KCRD = 0:ok   1:Pb
!
!  Appel : 
!      extr_lecdata.f : extrodb_LECDATA_0
!      extr_lib.f : extrodb_POSRES
!      interne : extrodb_arch_1, extrodb_arch_2, extrodb_arch_3
!
!=====================================================================

!  - 0 -  Declaration et initialisation des variables
#include "tsmbkind.h"
USE EXTRODB_MODULE
USE YOMDB

implicit none
  INTEGER_M, INTENT(IN) :: KNUMSAT
  type(REF_TOVS), INTENT(IN) :: PREF_NEW       
  type(DATA_TOVS), INTENT (IN) :: PTOVS_NEW(NBMOCMA)
  REAL_B, INTENT (IN) :: PTB_NEW(NBMOCMA,2,NBCANO)
  INTEGER_M, INTENT(OUT) :: KCRD

  INTEGER_M :: icrd, inbtovs, iconst, inbres, iposres, iexist, &
   & inbresa
  type(REF_TOVS) :: ref_arch(NBRESM)
  character*15 clfic

  KCRD=1

!  - 1 - ouverture des fichiers

  write(clfic,'(''DATA_TOVS_'',I3)') KNUMSAT
  open(NULTOVS,FILE=clfic,FORM='UNFORMATTED',ERR=901)
  clfic=clfic(1:13)//'.N'
  open(NULARCH,FILE=clfic,FORM='UNFORMATTED',STATUS='NEW',ERR=901)

!  - 2 -  Lecture infos generales du fichier d'archives

  call extrodb_lecdata_0(inbres,ref_arch,icrd)
  inbtovs = PREF_NEW%nbtovs

!  - 3 -  Pas de fichier d'archive ou aucun reseau archive

  if (icrd /= 0) then
    write(NULARCH,ERR=902)  &                                    ! art1
      & KNUMSAT,1,NBCANO,NTNUMCANO(KNUMSAT,1:NBCANO)       
    write(NULARCH,ERR=902) PREF_NEW                              ! art 2
    call extrodb_arch_1(inbtovs,NBMOCMA,PTOVS_NEW,PTB_NEW,icrd)  !art 3++
    if(icrd /= 0) goto 902

!  - 4 - Insertion dans fichier

  else
    iconst=1
    if ( inbres < NBRESM ) iconst=0
    call extrodb_posres(inbres,ref_arch,PREF_NEW,iposres,iexist)
    if(iposres*iconst*iexist == 1) goto 903
    inbresa=inbres+iexist*(1-iconst)
    write(NULARCH,ERR=902)      &         ! article 1
      &   KNUMSAT,inbresa,NBCANO,NTNUMCANO(KNUMSAT,1:NBCANO)       
    call extrodb_arch_2(inbres,ref_arch,PREF_NEW,iposres, &
      &   iexist,iconst,icrd)
    IF(icrd /= 0) return
    call extrodb_arch_3(inbres,ref_arch,inbtovs,PTOVS_NEW, &
      &       PTB_NEW,iposres,iexist,iconst,icrd)
  endif

  KCRD=0
  close(NULTOVS)
  close(NULARCH)

  return

!------------------ FORMATS et ERREURS -------------------------------

!  - 5 -  Formats

 9001 format(' ERR : extrodb_archiv : Pb ouverture ',A15,/)
 9002 format(' ERR : extrodb_archiv : Pb ecriture '/)
 9003 format(' ERR : extrodb_archiv : Date trop ancienne '/)

!  - 6 -  Erreurs

 901  write(NULOUT,9001) clfic
      close(NULTOVS)
      return
 902  write(NULOUT,9002)
      close(NULTOVS)
      return
 903  write(NULOUT,9003)
      return
      close(NULARCH)
      close(NULTOVS)

return
END SUBROUTINE extrodb_archiv

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::


SUBROUTINE extrodb_arch_1(KNBTOVS,KDIM,PTOVS_DATA,PTB,KCRD)

!=====================================================================
!  Objet : Archivage des donnees tovs obs et residus d'un message
!
!     Entrees : KNBTOVS = nb de tovs
!               KDIM = dimension des tableaux
!               PTOVS_DATA = reseau tovs a archiver
!               PTB = Tb
!
!     Sortie  : KCRD = KCRD = 0:ok   1:Pb
!
!=====================================================================

!  - 0 -  Declaration et initialisation des variables
#include "tsmbkind.h"
USE EXTRODB_MODULE
implicit none

  INTEGER_M, INTENT(IN) :: KNBTOVS, KDIM
  type(DATA_TOVS), INTENT (IN) :: PTOVS_DATA(KDIM)
  REAL_B, INTENT (IN) :: PTB(KDIM,2,NBCANO)
  INTEGER_M, INTENT(OUT) :: KCRD

  INTEGER_M :: jobs

  KCRD=1

!  - 1 -  Ecriture de l'article

  write(NULARCH,ERR=901) &
    &     (PTOVS_DATA(jobs),PTB(jobs,:,:),jobs=1,KNBTOVS)

  KCRD=0

 901  return

END SUBROUTINE extrodb_arch_1

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

SUBROUTINE extrodb_arch_2(KNBRES,PREF_ARCH,PREF_NEW,KPOSRES, &
     &     KEXIST,KCONST,KCRD)

!=====================================================================
!  Objet : Archivage article 2 dans un fichier existant
!
!     Entrees : KNBRES = nb de messages tovs
!               PREF_ARCH = date, heure, nb obs par reseau
!               PREF_NEW = date, heure, nb obs du nouveau reseau
!               KPOSRES = position du reseau
!               KEXIST = 0:remplacement  1:ajout
!               KCONST = 0:augmentation  1:fichier constant
!     Sortie  : KCRD = KCRD = 0:ok   1:Pb
!
!=====================================================================

!  - 0 -  Declaration et initialisation des variables
#include "tsmbkind.h"
USE EXTRODB_MODULE
implicit none

  INTEGER_M, INTENT(IN) :: KNBRES, KPOSRES, KEXIST, KCONST
  type(REF_TOVS), INTENT(IN) :: PREF_NEW
  type(REF_TOVS), INTENT(IN) :: PREF_ARCH(NBRESM)  
  INTEGER_M, INTENT(OUT) :: KCRD
  type(REF_TOVS) :: REF_NEWARCH(NBRESM)

  INTEGER_M :: ideb, ja, inbresa, jobs
  KCRD=1

!  - 1 -  Constitution du nouveau tableau de references

! donnees precedentes
  ideb=KPOSRES-1
  if(ideb > KCONST*KEXIST) then
    do ja=1+KCONST*KEXIST,ideb
      REF_NEWARCH(ja-KCONST*KEXIST)=PREF_ARCH(ja)
    enddo
  endif
! nouvelle donnee
  REF_NEWARCH(KPOSRES-KCONST*KEXIST)=PREF_NEW
! donnees suivantes
  inbresa=KNBRES+KEXIST*(1-KCONST)
  do ja=KPOSRES+1-KCONST*KEXIST,inbresa
    REF_NEWARCH(ja)=PREF_ARCH(ja-KEXIST*(1-KCONST))
  enddo


!  - 2 -  Ecriture de l'article

  write(NULARCH,ERR=901) (REF_NEWARCH(jobs),jobs=1,inbresa)
  KCRD=0
  return

!------------------ FORMATS et ERREURS -------------------------------

!  - 3 -  Formats

 9001 format(' ERR : extrodb_archiv_2 : Pb ecriture ',/)

!  - 4 -  Erreurs

 901  write(NULOUT,9001)
      return

END SUBROUTINE extrodb_arch_2

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

SUBROUTINE extrodb_arch_3(KNBRES,PREF_ARCH,KNBTOVS,PTOVS_NEW, &
  &      PTB_NEW,KPOSRES,KEXIST,KCONST,KCRD)

!=====================================================================
!  Objet : Archivage articles de donnees dans un fichier existant
!
!     Entrees : KNBRES = nb de messages tovs
!               PREF_ARCH = date, heure, nb obs par reseau
!               KNBTOVS = nb de tovs
!               PTOVS_NEW = valeurs des tovs
!               PTB_NEW = Tb
!               KPOSRES = position du reseau
!               KEXIST = 0:remplacement  1:ajout
!               KCONST = 0:augmentation  1:fichier constant
!     Sortie  : KCRD = KCRD = 0:ok   1:Pb
!
!  Appel : 
!      extr_lecdata : extrodb_lecarch
!      interne : extrodb_arch_1
!
!=====================================================================

!  - 0 -  Declaration et initialisation des variables
#include "tsmbkind.h"
USE EXTRODB_MODULE
implicit none

  INTEGER_M, INTENT(IN) :: KNBRES, KNBTOVS, KPOSRES, KEXIST, KCONST
  type(REF_TOVS), INTENT(IN) :: PREF_ARCH(NBRESM)
  type(DATA_TOVS), INTENT (IN) :: PTOVS_NEW(NBMOCMA)
  REAL_B, INTENT (IN) :: PTB_NEW(NBMOCMA,2,NBCANO)
  INTEGER_M, INTENT(OUT) :: KCRD

  INTEGER_M :: inbo, jr, icrd, ideb
  type(DATA_TOVS) :: tovs_arch(NBMOBS)
  REAL_B ptb_arch(NBMOBS,2,NBCANO)

  KCRD=1

!  - 1 -  Lecture et ecriture des donnees precedentes

  if( KCONST*KEXIST == 1) then
    inbo=PREF_ARCH(1)%nbtovs
    call extrodb_lecarch(inbo,tovs_arch,ptb_arch,icrd)
  endif
  ideb=KPOSRES-1
  if(ideb > KCONST*KEXIST) then
    do jr=1+KCONST*KEXIST,ideb
      inbo=PREF_ARCH(jr)%nbtovs
      call extrodb_lecarch(inbo,tovs_arch,ptb_arch,icrd)
      if(icrd /= 0) return
      call extrodb_arch_1(inbo,NBMOBS,tovs_arch,ptb_arch,icrd)
      if(icrd /= 0) return
    enddo
  endif

!  - 2 -  Lecture et ecriture des nouvelles donnees

  call extrodb_arch_1(KNBTOVS,NBMOCMA,PTOVS_NEW,PTB_NEW,icrd)
  if(icrd /= 0) return
  if((KEXIST == 0).and.(KNBRES > 1)) then
    inbo=PREF_ARCH(KPOSRES)%nbtovs
    call extrodb_lecarch(inbo,tovs_arch,ptb_arch,icrd)
    if(icrd /= 0) return
  endif

!  - 3 -  Lecture et ecriture des donnees suivantes

  do jr=KPOSRES+1-KEXIST,KNBRES
    inbo=PREF_ARCH(JR)%nbtovs
    call extrodb_lecarch(inbo,tovs_arch,ptb_arch,icrd)
    if(icrd /= 0) return
    call extrodb_arch_1(inbo,NBMOBS,tovs_arch,ptb_arch,icrd)
    if(icrd /= 0) return
  enddo

!  - 3 -  Fin du sous-programme

  KCRD=0

return
END SUBROUTINE extrodb_arch_3

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::

