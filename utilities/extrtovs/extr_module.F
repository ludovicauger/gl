!=======================================================================
!  Objet : definition du type res_tovs
!
!  Auteur        : D. Puech  CNRM/GMAP/AAD
!  Derniere mise a jour : 12/97
!=======================================================================

       MODULE EXTR_MODULE

!-----------------------------------------------------------------------
!   Definition du type data_tovs  - donnees tovs
!-----------------------------------------------------------------------
       INTEGER, PARAMETER :: JP_NBCANO=27, JP_NBPRED=4
       TYPE DATA_TOVS
           INTEGER :: NDATE, NHEUR, NCIEL, NPOS, NSCAN
           REAL :: VZSURF, VLAT, VLON
           REAL :: VOZO, VTB(2,JP_NBCANO)
           REAL :: PREDE(JP_NBPRED)
       END TYPE DATA_TOVS

!-----------------------------------------------------------------------
!   Definition du type ref_reseau  
!-----------------------------------------------------------------------
       TYPE REF_TOVS
           INTEGER :: NDATE, NHEUR, NBTOVS
       END TYPE REF_TOVS

!-----------------------------------------------------------------------
!   Definition du type val_modele  
!-----------------------------------------------------------------------
       TYPE VAL_MODELE
           REAL :: P(40), T(40), HU(15), TS
       END TYPE VAL_MODELE

       END MODULE EXTR_MODULE
