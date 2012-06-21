
!=======================================================================
!  Objet : definitions des commons de extrtovs.f
!
!  Auteur        : D. Puech  CNRM/GMAP/AAD
!=======================================================================
! 29/09/1999 : V04 : nb canaux, liste canaux par satellite
! 03/04/2001 : Add NOAA16 (satid 207) - E. Gerard
!=======================================================================

      MODULE YOMEXTR

!-----------------------------------------------------------------------
!   Definitions communes
!-----------------------------------------------------------------------
      IMPLICIT LOGICAL(L)

!-----------------------------------------------------------------------
!  CD ARGPROG : comdeck des arguments du programmes
!-----------------------------------------------------------------------
      INTEGER NBRESM, NBSAT, NTSAT(6)

!-----------------------------------------------------------------------
!  CD XXXDATA : comdeck des parametres des donnees
!       REFDATA = definitions fixes  (extrs_init)
!       LOCDATA = reference du fichier CMA
!-----------------------------------------------------------------------
! references donnees
      INTEGER, PARAMETER :: JP_NBCANO=25
      INTEGER NBCANO, NBPRED
      INTEGER NTNBCANO(205:207), NTNUMCANO(205:207,JP_NBCANO)
! references modeles
      INTEGER NBNIMOD, NBVALMOD
! references fichier CMA
      INTEGER NBMOBS, NBMOCMA

!-----------------------------------------------------------------------
!  CD CONST : comdeck des constantes
!-----------------------------------------------------------------------
      INTEGER NULNAM0, NULTOVS, NULARCH
      REAL PI

!-----------------------------------------------------------------------
!  CD REFSAT : comdeck des parametres satellites du CMAFOC
!         NTINDSAT(x,1)="adresse" identifiant 
!         NTINDSAT(x,2)="adresse" nb messages presents
!-----------------------------------------------------------------------
      INTEGER NBSATCMA, NTINDSAT(6,2)

      END MODULE YOMEXTR
