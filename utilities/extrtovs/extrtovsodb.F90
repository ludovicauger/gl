
PROGRAM extrtovsodb

!=====================================================================
!  Objet : lecture des obs et des ecarts des TOVS sur cmafoc
!
!  Appels : 
!       extrodb_namelist.f : extrodb_namelist
!       extrodb_init : extrodb_init
!       interne : extrodb_tovs
!
!  Auteur : Puech D.    CNRM/GMAP/AAD
!---------------------------------------------------------------------
! 29/09/1999 : V04 : separation DATA_TOVS et Tb
! 27/03/2000 : V05 : passage a odb
! 07/05/2001 : V06 : mise a jour cy24
!=====================================================================


!---------------------  INITIALISATIONS  -----------------------------

!  - 0 -  Declaration et initialisation des variables
#include "tsmbkind.h"
USE EXTRODB_MODULE, ONLY : JP_NBSAT, NBSAT, NTSAT, NBCANO, NTNBCANO, &
 & INBOBS, NBMOCMA, NULOUT, NTNBOBSAT
USE YOMDB

implicit none
! definitions extrtovs
  INTEGER_M :: icrd, jsat, inumsat
  INTEGER_M :: ITNBDATA(JP_NBSAT)
! definitions odb
  character(len=20) :: dbname = 'ECMA'
  INTEGER_M :: info, iret, jw
  REAL_B :: zinfo


!  - 1 -  Initialisations generales et lecture NAMELIST
!         Verification des fichiers data_tovs
!------------------------------------------------------------------
  call extrodb_init_0

  call extrodb_namelist(icrd)
  if(icrd == 1) stop 1


!  - 2 -  Chargement du tableau de donnees (+ initialisations)
!------------------------------------------------------------------
  call opendb(dbname,'READONLY',info,0)

  call extrodb_init_1

!  - 3 -  Lecture/calcul/archivage par satellite
!------------------------------------------------------------------
  info=0; iret=0
  call getdb('EXTRTOVS',0,iret,info,0,zinfo,0,-1,-1,-1,-1,-1)
  INBOBS = iret

  call extrodb_init_2

  do jsat = 1, NBSAT
    if ( NTNBOBSAT(jsat) == 0 ) then
      write(NULOUT,9001) NTSAT(jsat)
      cycle
    else
      NBCANO = NTNBCANO(NTSAT(jsat))
      call extrodb_tovs(jsat)
    endif
  enddo

  200 continue
  call putdb('EXTRTOVS',0,iret,info,0,zinfo,0)


!  - 4 -  Fin de programme
!------------------------------------------------------------------
  call closedb(.false.)


!  - 5 -  formats
!------------------------------------------------------------------
 9001 format(7X,'Warning-',I3,' : pas de donnees TOVS ')

stop
END PROGRAM extrtovsodb

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::



SUBROUTINE extrodb_tovs(KIND)

!=====================================================================
!  Objet : Recuperation des donnees tovs obs et residus
!          Archivage sur fichier
!
!     Entrees : KIND = indice satellite
!
!  Appel : 
!      extr_lecdata.f : extr_lec
!      extr_archiv.f : extr_archiv
!
!  Auteur : Puech D.   CNRM/GMAP/AAD
!
!=====================================================================

!  - 0 -  Declaration et initialisation des variables
#include "tsmbkind.h"
USE EXTRODB_MODULE
USE YOMDB

implicit none
  INTEGER_M, INTENT(IN) :: KIND

  INTEGER_M :: icrd, knumsat
  type(REF_TOVS) :: ref_new
  type(DATA_TOVS) :: tovs_new(NBMOCMA)
  REAL_B ztb_new(NBMOCMA,2,NBCANO)

!  - 1 -  Initialisation des tableaux

  call extrodb_init_3(tovs_new,ztb_new)

!  - 2 -  Recherche des donnees a archiver

  call extrodb_lec(KIND,ref_new,tovs_new,ztb_new)

!  - 3 -  Archivage des donnees

  call extrodb_archiv(NTSAT(KIND),ref_new,tovs_new,ztb_new,icrd)
  if(icrd /=0 ) stop 3

return
END SUBROUTINE extrodb_tovs

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::


