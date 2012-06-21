!#####################################################################
!
!  Objet : utilitaires et modules arpeges
!
!  Modules :
!      EXTR_POSRES         12/97
!      IPOS_CANAL          09/99
!
!  Auteur : Puech D.    CNRM/GMAP/AAD
!
!#####################################################################


SUBROUTINE extrodb_posres(KNBRES,PREF_ARCH,PREF_NEW,KPOSRES,KEXIST)

!=====================================================================
!  Objet : Recherche position du reseau a archiver dans le fichier
!          Archive initial
!
!  Arguments =
! Entree  : KNBRES = nb de messages tovs en archive
!           PREF_ARCH = references des reseaux archives
!           PREF_NEW = reference du reseau a archiver
! Sortie  : KPOSRES = position 
!           KEXIST = 0:remplacement    1:ajout
!=====================================================================

#include "tsmbkind.h"
USE EXTRODB_MODULE
implicit none

  INTEGER_M, INTENT(IN) :: KNBRES
  type(REF_TOVS), INTENT(IN) :: PREF_NEW, PREF_ARCH(NBRESM)
  INTEGER_M, INTENT(OUT) :: KEXIST, KPOSRES

  INTEGER_M :: idh, idhdeb, idhfin, jr, idd1, idd2

  idh=PREF_NEW%ndate*100+PREF_NEW%nheur
  idhdeb=PREF_ARCH(1)%ndate*100+PREF_ARCH(1)%nheur
  idhfin=PREF_ARCH(KNBRES)%ndate*100+PREF_ARCH(KNBRES)%nheur

! test ecriture en fin de fichier
  if(idh > idhfin) then
    KPOSRES=KNBRES+1
    KEXIST=1
    return
  endif
  if(idh == idhfin) then
    KPOSRES=KNBRES
    KEXIST=0
    return
  endif
! test ecriture en debut
  if(idh < idhdeb) then
    KPOSRES=1
    KEXIST=1
    return
  endif

! recherche dans le fichier

  do jr=1,KNBRES-1
    idd1=PREF_ARCH(jr)%ndate*100+PREF_ARCH(jr)%nheur
    idd2=PREF_ARCH(jr+1)%ndate*100+PREF_ARCH(jr+1)%nheur
    if((idh < idd1).OR.(idh >= idd2)) cycle
    if(idh == idd1) then
      KPOSRES=jr
      KEXIST=0
      return
    else
      KPOSRES=jr+1
      KEXIST=1
    endif
  enddo

return
END SUBROUTINE extrodb_posres

!#####################################################################

integer FUNCTION IPOS_CANAL(KNUMSAT,KNUMCANAL)

!=====================================================================
!  Objet : Recherche position du canal dans le tableau d'archive
!
!  Arguments =
!     Entree  : KNUMSAT= numero de satellite
!               KNUMCANAL = numero du canal
!     Sortie  : IPOS_CANAL = prosition dans le tableau
!=====================================================================

#include "tsmbkind.h"
USE EXTRODB_MODULE, ONLY : NBCANO, NTNUMCANO
  INTEGER_M :: jc
  
  IPOS_CANAL=0

  do JC=1,NBCANO
    if( KNUMCANAL == NTNUMCANO(KNUMSAT,jc) ) then
      IPOS_CANAL=jc
      return
    endif
  enddo

return 
END FUNCTION IPOS_CANAL

!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::
