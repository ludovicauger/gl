      MODULE QAGPSF

      IMPLICIT NONE

!****-------------------------------------------------------------------
!**** CD QAGPSF : CONTIENT DES CHAMPS SPECIFIQUES A CANARI
!****    ------
!****  Auteurs :    CB 90-91, PM et FT 11/92, VC 05/93,08/94, FT 12/95
!****-------------------------------------------------------------------
!     RT2M5    : TEMPERATURE A 2M DE L'EBAUCHE.
!     RH2M5    : HUMIDITE SPECIFIQUE A 2M DE L'EBAUCHE.
!     RU10M5   : COMPOSANTE EN X A 10M DE L'EBAUCHE.
!     RV10M5   : COMPOSANTE EN Y A 10M DE L'EBAUCHE.
!     RCAPER   : Sigma analysee en vue de la constitution de P0.
!     RSGPHI   : SIGMA PHI calcule par CANARI.
!     RSGHUM   : SIGMA HU calcule par CANARI.
!     RSGSST   : SIGMA SST calcule par CANARI.
!     RH2HIS   : INCREMENT HISTORIQUE HU2m pour LISSAGE DIURNE Ws

      REAL,ALLOCATABLE:: RT2M5(:,:) 
      REAL,ALLOCATABLE:: RH2M5(:,:) 
      REAL,ALLOCATABLE:: RU10M5(:,:) 
      REAL,ALLOCATABLE:: RV10M5(:,:) 
      REAL,ALLOCATABLE:: RSGHUM(:,:,:) 
      REAL,ALLOCATABLE:: RCAPER(:,:,:,:) 
      REAL,ALLOCATABLE:: RSGPHI(:,:,:) 
      REAL,ALLOCATABLE:: RSGSST(:,:) 
      REAL,ALLOCATABLE:: RH2HIS(:,:) 

!****-------------------------------------------------------------------
      END MODULE QAGPSF
