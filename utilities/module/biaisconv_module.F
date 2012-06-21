
!=======================================================================
!  Objet : definition du type res_tovs
!
!  Auteur        : D. Puech  CNRM/GMAP/AAD
!  Derniere mise a jour : 12/97
!=======================================================================

       MODULE BIAISCONV_MODULE

!-----------------------------------------------------------------------
! Initialisation des variables
!-----------------------------------------------------------------------
       INTEGER :: NTNBCANO(16)
       INTEGER, PARAMETER :: NMAXCANO=47, NBPRED=4
       INTEGER, PARAMETER :: NBSCAN=18, NBBAND=18
       INTEGER, PARAMETER :: NULOUT=6,NULSCAN=10,NULCOEF=20
       INTEGER, PARAMETER :: NULNAM=50
       INTEGER, PARAMETER :: NULBCOR=30,NULBNEW=40

       END MODULE BIAISCONV_MODULE
