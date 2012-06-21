      MODULE QASSET

      IMPLICIT NONE

!****-------------------------------------------------------------------
!     CD QASSET : TABLEAUX D'ECART-TYPES DE PHI ET HU.
!        ------   TABLEAUX D'ECART-TYPES DE SST.

!        CES TABLEAUX SONT INITIALISES DANS LE GROUPE EBAUCHE
!      - DANS LE S/P CABANE SI LES STAT. ASSIMILEES SONT ABSENTES
!      - DANS LE S/P CAISSE DANS LE CAS CONTRAIRE (CAS GENERAL).

!  Auteur                :  JH  LE 20/05/90
!  Derniere modification :  PB  LE 24/10/90
!                        :  PM  LE 17/12/90
!                        :  FT  LE 20/06/94
!****-------------------------------------------------------------------

!    EPHI   : ECART-TYPE D'ERREUR DE PREVISION DE PHI.
!    EHU    : ECART-TYPE D'ERREUR DE PREVISION DE HU.

!    ESST   : ECART-TYPE D'ERREUR DE PREVISION DE SST.

      REAL,ALLOCATABLE:: EPHI(:,:,:) 
      REAL,ALLOCATABLE:: EHU(:,:,:) 

      REAL,ALLOCATABLE:: ESST(:,:) 

!****--------------------------------------------------------------
      END MODULE QASSET
