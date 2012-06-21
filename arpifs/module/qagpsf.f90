      MODULE QAGPSF

      IMPLICIT NONE
      SAVE

!****-------------------------------------------------------------------
!****   QAGPSF : CONTIENT DES CHAMPS SPECIFIQUES A CANARI
!****   ------
!****  Auteurs :    CB 90-91, PM et FT 11/92, VC 05/93,08/94,
!****               FT 12/95,01/98
!****-------------------------------------------------------------------
!     RCAPER   : Sigma analyse en vue de la constitution de P0.
!     RSGPHI   : SIGMA PHI calcule par CANARI.
!     RSGHUM   : SIGMA HU calcule par CANARI.
!     RSGSST   : SIGMA SST calcule par CANARI.

      REAL,ALLOCATABLE:: RSGHUM(:,:) 
      REAL,ALLOCATABLE:: RCAPER(:,:,:) 
      REAL,ALLOCATABLE:: RSGPHI(:,:) 
      REAL,ALLOCATABLE:: RSGSST(:) 

!****-------------------------------------------------------------------
      END MODULE QAGPSF
