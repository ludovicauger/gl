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
USE PARKIND1  ,ONLY : JPIM, JPRD
USE EXTR_MODULE_1C
USE YOMCOCTP, ONLY : NSATEM
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
implicit none
  INTEGER(KIND=JPIM) :: j
  REAL(KIND=JPRD) :: ZHOOK_HANDLE

!  - 1 -  initialisation "common" CONST

  IF (LHOOK) CALL DR_HOOK('EXTR_INIT_1C',0,ZHOOK_HANDLE)

  NULOUT = 6
  NULNAM0 = 5
  NULTOVS = 10
  NULARCH = 12
  NMDI = 2147483647 
  RMDI = -2147483647_JPRD
  PI = 3.141592654_JPRD

!  - 2 -  Initialisation de la namelist NAARG 
!      contient tous les satellites utilisables

  NBRESM = 80
  NBSAT = 7
  NTSAT(1:7)=(/ 206,207,208,209,222,246,248 /)
  NTNBOBSAT(:) = 0

!  - 3 -  initialisation common REFDATA

  NBPRED = JP_NBPRED

!  - 4 -  Initialisation niveaux pression

  NBNIMOD=43
  NBVALMOD=7

!  - 5 -  Initialisation yomcoctp

!  NSATEM = 7

!  - 6 -  Fin du sous-programme

  IF (LHOOK) CALL DR_HOOK('EXTR_INIT_1C',1,ZHOOK_HANDLE)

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
USE PARKIND1  ,ONLY : JPIM, JPRD
USE EXTR_MODULE_1C, ONLY : NDATRESO, NHRESO, NULOUT
USE YOMDB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
implicit none

  INTEGER(KIND=JPIM) :: info(2)
  REAL(KIND=JPRD) :: ZHOOK_HANDLE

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
  IF (LHOOK) CALL DR_HOOK('EXTR_INIT_1C_1',1,ZHOOK_HANDLE)

return

#include "openmp_obs_undef.h"

END SUBROUTINE extr_init_1c_1

!#####################################################################

SUBROUTINE extr_init_1c_2

!=====================================================================
!  Objet : initialisations liees aux infos cmafoc
!        impressions
!=====================================================================

!  - 0 -  Declaration et initialisation des variables
!-------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM, JPRD
USE EXTR_MODULE_1C, ONLY : NBSAT, NTSAT, NBMOCMA, INBOBS, &
  &  NDATRESO, NHRESO, NTNBOBSAT, NULOUT
USE YOMDB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
implicit none

  INTEGER(KIND=JPIM) :: jobs, jsa, isatid, inbo, iseq
  REAL(KIND=JPRD) :: ZHOOK_HANDLE

#include "openmp_obs.h"
  IF (LHOOK) CALL DR_HOOK('EXTR_INIT_1C_2',0,ZHOOK_HANDLE)

  NTNBOBSAT(:)=0

!  - 1 -  decompte des donnees
!-------------------------------------------------------
  inbo = 0; iseq = 0
  do jobs=1, INBOBS
!*AF    isatid=ROBHDR(jobs,MDB_IDENT_AT_HDR)
    isatid=ROBHDR(jobs,MDB_SATID_AT_SAT)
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
  write(NULOUT,1000)
  write(NULOUT,1010) NDATRESO,NHRESO
  do jsa = 1, NBSAT
    write(NULOUT,1020) NTSAT(jsa),NTNBOBSAT(jsa)
  enddo
  write(NULOUT,1000)

  IF (LHOOK) CALL DR_HOOK('EXTR_INIT_1C_2',1,ZHOOK_HANDLE)

!  - 4 -  Formats
!----------------------------------------

 1000 format(/,'-------------------------------------------------')
 1010 format(' Date ',I8,' ',I2)      
 1020 format(' Extraction of satellite ',I3,', ',I6,' reports')

return

#include "openmp_obs_undef.h"

END SUBROUTINE extr_init_1c_2

!#####################################################################

SUBROUTINE extr_init_1c_3(KNBMOCMA,KVALSUTI,ROBUTI)

!=====================================================================
!  Objet : initialisation des tableaux
!
!====================================================================

!  - 0 -  Declaration et initialisation des variables
USE PARKIND1, ONLY : JPRD
USE EXTR_MODULE_1C, ONLY : RMDI
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  IMPLICIT NONE
  INTEGER :: KNBMOCMA,KVALSUTI
  REAL ROBUTI(KNBMOCMA,KVALSUTI)
  REAL(KIND=JPRD) :: ZHOOK_HANDLE

!  - 1 -  Initialisation des tableaux

  IF (LHOOK) CALL DR_HOOK('EXTR_INIT_1C_3',0,ZHOOK_HANDLE)
  ROBUTI(:,:)=RMDI
  IF (LHOOK) CALL DR_HOOK('EXTR_INIT_1C_3',1,ZHOOK_HANDLE)

RETURN
END SUBROUTINE extr_init_1c_3
