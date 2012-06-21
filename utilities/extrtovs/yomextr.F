
!=======================================================================
!  Objet : definitions des commons de extrtovs.f
!
!  Auteur        : D. Puech  CNRM/GMAP/AAD
!  Derniere mise a jour : 
!=======================================================================

      MODULE YOMEXTR

!-----------------------------------------------------------------------
!   Definitions communes
!-----------------------------------------------------------------------
      IMPLICIT LOGICAL(L)

!-----------------------------------------------------------------------
!  CD ARGPROG : comdeck des arguments du programmes
!-----------------------------------------------------------------------
      INTEGER IOPER,NBSAT, NTSAT(6)

!-----------------------------------------------------------------------
!  CD XXXDATA : comdeck des parametres des donnees
!       REFDATA = definitions fixes  (extrs_init)
!       LOCDATA = reference du fichier CMA
!-----------------------------------------------------------------------
! references donnees
      INTEGER NBCANO, NBRESM, NBPRED
! references modeles
      INTEGER NBNIMOD, NBNIHU
      REAL QTPNIV(40), QTDLOGP(39), QTDP(39)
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
