MODULE QASSET

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!****-------------------------------------------------------------------
!      QASSET : TABLEAU D'ECART-TYPES DE PHI, HU ET SST.
!      ------

!        CE TABLEAU EST INITIALISE DANS LE GROUPE EBAUCHE
!      - DANS LE S/P CABANE SI LES STAT. ASSIMILEES SONT ABSENTES
!      - DANS LE S/P CAISSE DANS LE CAS CONTRAIRE (CAS GENERAL).

!  Auteur                :  JH  LE 20/05/90
!  Derniere modification :  PB  LE 24/10/90
!                        :  PM  LE 17/12/90
!                        :  FT  LE 20/06/94   03/11/97
!****-------------------------------------------------------------------

REAL(KIND=JPRB),ALLOCATABLE:: ESIG(:,:)

!****--------------------------------------------------------------
END MODULE QASSET
