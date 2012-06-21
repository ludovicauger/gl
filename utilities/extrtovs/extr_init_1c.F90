!#####################################################################
!
!  Objet : Initialisations
!
!  Modules :
!     extr_init_1c_0  : initialisations common et NAMELIST  
!     extr_init_1c_1  : decompte des donnees
!     extr_init_1c_2  : initialisation des tableaux 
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

SUBROUTINE extr_init_1c_0

!=====================================================================
!  Objet : initialisations generales
!
!=====================================================================

!  - 0 -  Declaration et initialisation des variables
!-------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM, JPRB
USE EXTR_MODULE_1C
USE YOMCOCTP, ONLY : NSATEM
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
implicit none
  INTEGER(KIND=JPIM) :: j
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

!  - 1 -  initialisation "common" CONST

  IF (LHOOK) CALL DR_HOOK('EXTR_INIT_1C',0,ZHOOK_HANDLE)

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
  NBSAT = 4
  NTSAT(1:4)=(/ 206,207,208,222 /)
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
  NTNBCANO(208)=25      ! NOAA17 hirs-amsua
  NTNUMCANO(208,1:NTNBCANO(208)) = &
   &   (/ (j,j=1,8) , (j+1,j=9,14) , (j+17,j=15,25) /)
  NTNBCANO(222)=25      ! AQUA amsua
  NTNUMCANO(222,1:NTNBCANO(222)) = &
   &   (/ (j,j=1,8) , (j+1,j=9,14) , (j+17,j=15,25) /)

!  - 4 -  Initialisation niveaux pression

  NBNIMOD=43
  NBVALMOD=7

!  - 5 -  Initialisation yomcoctp

  NSATEM = 7

!  - 6 -  Fin du sous-programme

  IF (LHOOK) CALL DR_HOOK('EXTR_INIT_1C',0,ZHOOK_HANDLE)

RETURN
END SUBROUTINE extr_init_1c_0

!#####################################################################

SUBROUTINE extr_init_1c_1

!=====================================================================
!  Objet : donnees generales
!
!=====================================================================

!  - 0 -  Declaration et initialisation des variables
!-------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM, JPRB
USE EXTR_MODULE_1C, ONLY : NDATRESO, NHRESO, NULOUT
USE YOMDB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
implicit none

  INTEGER(KIND=JPIM) :: info(2)
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "openmp_obs.h"

!  - 1 -  lecture des donnees de references
!----------------------------------------
  IF (LHOOK) CALL DR_HOOK('EXTR_INIT_1C_1',0,ZHOOK_HANDLE)
  info(1) = -1
! info(2) = 1
! call getatdb('@DESC',-1,info,2) ! allocate ROBHDR
  call getatdb('@DESC',-1,info,1) ! allocate ROBHDR
  NDATRESO = int( ROBHDR(1,MDB_ANDATE_AT_DESC))
  NHRESO = int( ROBHDR(1,MDB_ANTIME_AT_DESC))/10000
  info(1) = -1
! call putatdb('@DESC',-1,info,2) 
  call putatdb('@DESC',-1,info,1) 
  IF (LHOOK) CALL DR_HOOK('EXTR_INIT_1C_1',0,ZHOOK_HANDLE)

return
END SUBROUTINE extr_init_1c_1

!#####################################################################

SUBROUTINE extr_init_1c_2

!=====================================================================
!  Objet : initialisations liees aux infos cmafoc
!        impressions
!=====================================================================

!  - 0 -  Declaration et initialisation des variables
!-------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM, JPRB
USE EXTR_MODULE_1C, ONLY : NBSAT, NTSAT, NBMOCMA, INBOBS, &
  &  NDATRESO, NHRESO, NTNBOBSAT, NULOUT
USE YOMDB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
implicit none

  INTEGER(KIND=JPIM) :: jobs, jsa, isatid, inbo, iseq
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "openmp_obs.h"
  IF (LHOOK) CALL DR_HOOK('EXTR_INIT_1C_2',0,ZHOOK_HANDLE)

  NTNBOBSAT(:)=0

!  - 1 -  decompte des donnees
!-------------------------------------------------------
  inbo = 0; iseq = 0
  do jobs=1, INBOBS
    isatid=ROBHDR(jobs,MDB_IDENT_AT_HDR)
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
  IF (LHOOK) CALL DR_HOOK('EXTR_INIT_1C_2',0,ZHOOK_HANDLE)

!  - 4 -  Formats
!----------------------------------------

 1000 format(/,' Extraction des TOVS du CMAFOC - satellite : ',I3,/, &
   & '-------------------------------------------------')
 1010 format(3X,'Date (aaaammjj) : ',I8)
 1020 format(3X,'Heure (hhmmss) : ',I6)
 1030 format(3X,'Nb de messages TOVS : ',I6)

return
END SUBROUTINE extr_init_1c_2

!#####################################################################

SUBROUTINE extr_init_1c_3(KNBMOCMA,KVALSUTI,ROBUTI)

!=====================================================================
!  Objet : initialisation des tableaux
!
!====================================================================

!  - 0 -  Declaration et initialisation des variables
USE PARKIND1, ONLY : JPRB
USE EXTR_MODULE_1C, ONLY : RMDI
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  REAL ROBUTI(KNBMOCMA,KVALSUTI)
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

!  - 1 -  Initialisation des tableaux

  IF (LHOOK) CALL DR_HOOK('EXTR_INIT_1C_3',0,ZHOOK_HANDLE)
  ROBUTI(:,:)=RMDI
  IF (LHOOK) CALL DR_HOOK('EXTR_INIT_1C_3',0,ZHOOK_HANDLE)

RETURN
END SUBROUTINE extr_init_1c_3
