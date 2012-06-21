!=======================================================================
!  Objet : definition du type res_tovs
!
!  Auteur        : D. Puech  CNRM/GMAP/AAD
!
!=======================================================================
! 25/05/1999 : V03 : passage de 40 et 15 niveaux a 43
!=======================================================================

       MODULE EXTR_MODULE

!-----------------------------------------------------------------------
!   Definition du type data_tovs  - donnees tovs
!-----------------------------------------------------------------------
       INTEGER, PARAMETER :: JP_NBPRED=4
       TYPE DATA_TOVS
           INTEGER :: NDATE, NHEUR, NCIEL, NPOS, NSCAN
           REAL :: VZSURF, VLAT, VLON
           REAL :: VOZO, PREDE(JP_NBPRED)
       END TYPE DATA_TOVS

!-----------------------------------------------------------------------
!   Definition du type ref_reseau  
!-----------------------------------------------------------------------
       TYPE REF_TOVS
           INTEGER :: NDATE, NHEUR, NBTOVS
       END TYPE REF_TOVS

       END MODULE EXTR_MODULE
