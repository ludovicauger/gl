MODULE QAVARA

USE PARKIND1  ,ONLY : JPIM

USE VARNO_MODULE, ONLY : NVNUMAX

IMPLICIT NONE

SAVE

!****----------------------------------------------------------------
!****  CD QAVARA : NVXINV  indique quel modele statistique utiliser
!****
!****  Auteurs : V.Casse 08/94
!****----------------------------------------------------------------
INTEGER(KIND=JPIM) :: NVXINV(NVNUMAX)
INTEGER(KIND=JPIM) :: NCLPAR(NVNUMAX)
!****----------------------------------------------------------------
END MODULE QAVARA
