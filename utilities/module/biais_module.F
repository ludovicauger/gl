
!=======================================================================
!  Objet : definition du type res_tovs
!
!  Auteur        : D. Puech  CNRM/GMAP/AAD
!  Derniere mise a jour : 12/97
!=======================================================================

       MODULE BIAIS_MODULE

!-----------------------------------------------------------------------
!   Definition du type data_tovs  - donnees tovs
!-----------------------------------------------------------------------
       INTEGER, PARAMETER :: JP_MAXNBCANO=27, NBPRED=4
       TYPE DATA_TOVS
           INTEGER :: NDATE, NHEUR, NCIEL, NPOS, NSCAN
           REAL :: VZSURF, VLAT, VLON
           REAL :: VOZO, VTB(2,JP_MAXNBCANO)
           REAL :: PREDE(NBPRED)
       END TYPE DATA_TOVS

!-----------------------------------------------------------------------
!   Definition du type ref_reseau  
!-----------------------------------------------------------------------
       TYPE REF_TOVS
           INTEGER :: NDATE, NHEUR, NBTOVS
       END TYPE REF_TOVS

       END MODULE BIAIS_MODULE
