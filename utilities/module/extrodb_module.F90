!=======================================================================
!  Objet : definition du type res_tovs
!
!  Auteur        : D. Puech  CNRM/GMAP/AAD
!
!=======================================================================
! 25/05/1999 : V03 : passage de 40 et 15 niveaux a 43
! 27:03/2000 : V05 : passage odb groupage des yom
!=======================================================================

MODULE EXTRODB_MODULE

#include "tsmbkind.h"
implicit none


!  CD XXXDATA : comdeck des parametres des donnees
!       REFDATA = definitions fixes  (extrodb_init)
!       LOCDATA = reference du fichier CMA
!-----------------------------------------------------------------------
! references donnees
  INTEGER_M, PARAMETER :: JP_NBCANO=25, JP_NBSAT=6
  INTEGER_M NBCANO, NBPRED
  INTEGER_M NTNBCANO(204:207), NTNUMCANO(204:207,JP_NBCANO)
! references modeles
  INTEGER_M NBNIMOD, NBVALMOD
! references fichier CMA
  INTEGER_M INBOBS, NBTOVS, NBMOBS, NBMOCMA, NDATRESO, NHRESO


!  CD ARGPROG : comdeck des arguments du programmes - namelist
!-----------------------------------------------------------------------
  INTEGER_M NBRESM, NBSAT, NTSAT(JP_NBSAT), NTNBOBSAT(JP_NBSAT)


!  CD CONST : comdeck des constantes
!-----------------------------------------------------------------------
  INTEGER_M NULOUT, NULNAM0, NULTOVS, NULARCH, NMDI
  REAL_B RMDI, PI


!  CD REFSAT : comdeck des parametres satellites du CMAFOC
!         NTINDSAT(x,1)="adresse" identifiant 
!         NTINDSAT(x,2)="adresse" nb messages presents
!-----------------------------------------------------------------------
  INTEGER_M NBSATCMA, NTINDSAT(JP_NBSAT,2)


!   Definition du type data_tovs  - donnees tovs
!-----------------------------------------------------------------------
  INTEGER_M, PARAMETER :: JP_NBPRED=4
  TYPE DATA_TOVS
    INTEGER_M :: ndate, nheur, nciel, npos, nscan
    REAL_B :: vzsurf, vlat, vlon
    REAL_B :: vozo, prede(JP_NBPRED)
  END TYPE DATA_TOVS


!   Definition du type ref_reseau  
!-----------------------------------------------------------------------
  TYPE REF_TOVS
    INTEGER_M :: ndate, nheur, nbtovs
  END TYPE REF_TOVS

END MODULE EXTRODB_MODULE
