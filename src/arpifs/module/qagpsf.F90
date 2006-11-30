MODULE QAGPSF
!****-------------------------------------------------------------------
!****   QAGPSF : CONTIENT DES CHAMPS SPECIFIQUES A CANARI
!****-------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     RSGPHI   : SIGMA PHI calcule par CANARI.
!     RSGHUM   : SIGMA HU calcule par CANARI.

REAL(KIND=JPRB),ALLOCATABLE:: RSGPHI(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: RSGHUM(:,:)

!****-------------------------------------------------------------------
END MODULE QAGPSF
