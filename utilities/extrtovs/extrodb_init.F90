!#####################################################################
!
!  Objet : Initialisations
!
!  Modules :
!     extrodb_init_0  : initialisations common et NAMELIST  
!     extrodb_init_1  : decompte des donnees
!     extrodb_init_2  : initialisation des tableaux 
!
!  Auteur : Puech D.   CNRM/GMAP/AAD
!
!====================================================================
!  21/05/1999 : V03 : NBRESM=80 ajout data tant que pas atteint
!                     modifiable en namelist
!                     remplace IOPER
!  25/05/1999 : V03 : passage a 43 niveaux
!                     supression NBNIHU
!                     modif initialisation niveaux de pression
!  29/09/1999 : V04 : elim NBCANO - init liste canaux
!  29/03/2000 : V05 : passage a odb
!#####################################################################

SUBROUTINE extrodb_init_0

!=====================================================================
!  Objet : initialisations generales
!
!=====================================================================

!  - 0 -  Declaration et initialisation des variables
!-------------------------------------------------------
#include "tsmbkind.h"
USE EXTRODB_MODULE
USE YOMCOCTP, ONLY : NSATEM
implicit none
  INTEGER_M :: j

!  - 1 -  initialisation "common" CONST

  NULOUT = 6
  NULNAM0 = 5
  NULTOVS = 10
  NULARCH = 12
  NMDI = 2147483647 
  RMDI = -2147483647_JPRB
  PI = 3.141592654_JPRB

!  - 2 -  Initialisation de la namelist NAARG 
!      contient tous les satellites utilisables

  NBRESM = 80
  NBSAT = 2
  NTSAT(1:2)=(/ 206,207 /)
  NTNBOBSAT(:) = 0

!  - 3 -  initialisation common REFDATA

  NBPRED = JP_NBPRED
! format archivage 
  NTNBCANO(204)=20      ! NOAA12 hirs-msu-ssu
  NTNUMCANO(204,1:NTNBCANO(204)) = &
   &   (/ (j,j=1,8) , (j+1,j=9,14) , (j+7,j=15,20) /)
  NTNBCANO(205)=20      ! NOAA14 hirs-msu-ssu
  NTNUMCANO(205,1:NTNBCANO(205)) = &
   &   (/ (j,j=1,8) , (j+1,j=9,14) , (j+7,j=15,20) /)
  NTNBCANO(206)=25      ! NOAA15 hirs-amsua
  NTNUMCANO(206,1:NTNBCANO(206)) = &
   &   (/ (j,j=1,8) , (j+1,j=9,14) , (j+17,j=15,25) /)
  NTNBCANO(207)=25      ! NOAA16 hirs-amsua
  NTNUMCANO(207,1:NTNBCANO(207)) = &
   &   (/ (j,j=1,8) , (j+1,j=9,14) , (j+17,j=15,25) /)

!  - 4 -  Initialisation niveaux pression

  NBNIMOD=43
  NBVALMOD=7

!  - 5 -  Initialisation yomcoctp

  NSATEM = 7

!  - 6 -  Fin du sous-programme

RETURN
END SUBROUTINE extrodb_init_0

!#####################################################################

SUBROUTINE extrodb_init_1

!=====================================================================
!  Objet : donnees generales
!
!=====================================================================

!  - 0 -  Declaration et initialisation des variables
!-------------------------------------------------------
#include "tsmbkind.h"
USE EXTRODB_MODULE, ONLY : NDATRESO, NHRESO, NULOUT
USE YOMDB
implicit none

  INTEGER_M :: info(2)


!  - 1 -  lecture des donnees de references
!----------------------------------------
  info(1) = -1
  info(2) = 1
  call getatdb('@DESC',-1,info,2) ! allocate ROBHDR
  NDATRESO = int( ROBHDR(1,MDB_andate_AT_desc))
  NHRESO = int( ROBHDR(1,MDB_antime_AT_desc))/10000
  call putatdb('@DESC',-1,info,2) 

return
END SUBROUTINE extrodb_init_1

!#####################################################################

SUBROUTINE extrodb_init_2

!=====================================================================
!  Objet : initialisations liees aux infos cmafoc
!        impressions
!=====================================================================

!  - 0 -  Declaration et initialisation des variables
!-------------------------------------------------------
#include "tsmbkind.h"
USE EXTRODB_MODULE, ONLY : NBSAT, NTSAT, NBMOCMA, INBOBS, &
  &  NDATRESO, NHRESO, NTNBOBSAT, NULOUT
USE YOMDB
implicit none

  INTEGER_M :: jobs, jsa, isatid, inbo, iseq

  NTNBOBSAT(:)=0

!  - 1 -  decompte des donnees
!-------------------------------------------------------
  inbo = 0; iseq = 0
  do jobs=1, INBOBS
    isatid=ROBHDR(jobs,MDB_ident_AT_hdr)
    do jsa = 1, NBSAT
      if ( isatid == NTSAT(jsa) ) NTNBOBSAT(jsa) = NTNBOBSAT(jsa) + 1
    enddo
  enddo
  NBMOCMA=0
  do jsa = 1, NBSAT
    NBMOCMA = max(NBMOCMA,NTNBOBSAT(jsa))
  enddo

!  - 3 -  impressions
!----------------------------------------
  do jsa = 1, NBSAT
    write(NULOUT,1000) NTSAT(jsa)
    write(NULOUT,1010) NDATRESO
    write(NULOUT,1020) NHRESO
    write(NULOUT,1030) NTNBOBSAT(jsa)
  enddo

!  - 4 -  Formats
!----------------------------------------

 1000 format(/,' Extraction des TOVS du CMAFOC - satellite : ',I3,/, &
   & '-------------------------------------------------')
 1010 format(3X,'Date (aaaammjj) : ',I8)
 1020 format(3X,'Heure (hhmmss) : ',I6)
 1030 format(3X,'Nb de messages TOVS : ',I6)

return
END SUBROUTINE extrodb_init_2

!#####################################################################

SUBROUTINE extrodb_init_3(PTOVS_NEW,PTB_NEW)

!=====================================================================
!  Objet : initialisation des tableaux
!
!====================================================================

!  - 0 -  Declaration et initialisation des variables
#include "tsmbkind.h"
USE EXTRODB_MODULE, ONLY : NBTOVS, NBCANO, NMDI, RMDI, NBPRED, &
 &  DATA_TOVS

  type(DATA_TOVS), INTENT (OUT) :: PTOVS_NEW(NBTOVS)
  REAL_B, INTENT(OUT) :: PTB_NEW(NBTOVS,2,NBCANO)
  INTEGER_M :: jpred

!  - 1 -  Initialisation des tableaux

  PTOVS_NEW(:)%ndate = NMDI 
  PTOVS_NEW(:)%nheur = NMDI 
  PTOVS_NEW(:)%nciel = NMDI 
  PTOVS_NEW(:)%npos  = NMDI 
  PTOVS_NEW(:)%nscan = NMDI 
  PTOVS_NEW(:)%vlat  = RMDI 
  PTOVS_NEW(:)%vlon  = RMDI 
  PTOVS_NEW(:)%vozo  = RMDI 
  do jpred=1,NBPRED
    PTOVS_NEW(:)%prede(jpred) = RMDI
  enddo

  PTB_NEW(:,:,:) = RMDI

RETURN
END SUBROUTINE extrodb_init_3

