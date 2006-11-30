MODULE QARBUR

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!****-------------------------------------------------------------------
!       QARBUR : tableaux speciaux CANARI pour le calcul des residus
!****-------------------------------------------------------------------
!     Tableaux des erreurs du modele aux points d'observation:
!       EMMZ    pour PHI
!       EMMH    pour Hu
!       EMMST   pour SST
!****-------------------------------------------------------------------
REAL(KIND=JPRB),ALLOCATABLE:: EMMZ(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: EMMH(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: EMMST(:)
REAL(KIND=JPRB),ALLOCATABLE:: EMMSN(:)
REAL(KIND=JPRB),ALLOCATABLE:: EMMT2(:)
REAL(KIND=JPRB),ALLOCATABLE:: EMMH2(:)
REAL(KIND=JPRB),ALLOCATABLE:: EMMV1(:)
!****-------------------------------------------------------------------
END MODULE QARBUR
