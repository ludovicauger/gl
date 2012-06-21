!=======================================================================
!  Objet : definition du type res_tovs
!
!  Auteur        : D. Puech  CNRM/GMAP/AAD
!
!=======================================================================
! 25/05/1999 : V03 : passage de 40 et 15 niveaux a 43
! 27:03/2000 : V05 : passage odb groupage des yom
!=======================================================================

MODULE EXTR_MODULE_1C

USE PARKIND1  ,ONLY : JPIM     ,JPRB
implicit none


!  CD XXXDATA : comdeck des parametres des donnees
!       REFDATA = definitions fixes  (extrodb_init)
!       LOCDATA = reference du fichier CMA
!-----------------------------------------------------------------------
! references donnees
INTEGER(KIND=JPIM), PARAMETER :: JP_NBCANO=25, JP_NBSAT=6
INTEGER(KIND=JPIM) :: NBCANO, NBPRED
INTEGER(KIND=JPIM) :: NTNBCANO(204:222), NTNUMCANO(204:222,JP_NBCANO)
! references modeles
INTEGER(KIND=JPIM) :: NBNIMOD, NBVALMOD
! references fichier CMA
INTEGER(KIND=JPIM) :: INBOBS, NBTOVS, NBMOBS, NBMOCMA, NDATRESO, NHRESO

!  CD ARGPROG : comdeck des arguments du programmes - namelist
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM) :: NBRESM, NBSAT, NTSAT(JP_NBSAT), NTNBOBSAT(JP_NBSAT)

!  CD CONST : comdeck des constantes
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM) :: NULOUT, NULNAM0, NULTOVS, NULARCH, NMDI
REAL(KIND=JPRB) :: RMDI, PI

!  CD REFSAT : comdeck des parametres satellites du CMAFOC
!         NTINDSAT(x,1)="adresse" identifiant 
!         NTINDSAT(x,2)="adresse" nb messages presents
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM) :: NBSATCMA, NTINDSAT(JP_NBSAT,2)

!   Definition du type data_tovs  - donnees tovs
!-----------------------------------------------------------------------
INTEGER(KIND=JPIM), PARAMETER :: JP_NBPRED=4
TYPE DATA_TOVS
INTEGER(KIND=JPIM) :: ndate, nheur, nciel, npos, nscan
REAL(KIND=JPRB) :: vzsurf, vlat, vlon
REAL(KIND=JPRB) :: vozo, prede(JP_NBPRED)
END TYPE DATA_TOVS

!   Definition du type ref_reseau  
!-----------------------------------------------------------------------
TYPE REF_TOVS
INTEGER(KIND=JPIM) :: ndate, nheur, nbtovs
END TYPE REF_TOVS

END MODULE EXTR_MODULE_1C
