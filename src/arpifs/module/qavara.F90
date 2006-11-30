MODULE QAVARA

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE QAPAVU

IMPLICIT NONE

SAVE

!****----------------------------------------------------------------
!****  CD QAVARA : NVXINV  indique quel modele statistique utiliser
!****  ---------   NVMXINV inverse de NVNUMB
!****
!****  Auteurs : V.Casse 08/94
!****----------------------------------------------------------------
INTEGER(KIND=JPIM) :: NVXINV(JPNINV)
INTEGER(KIND=JPIM) :: NVMXINV(JPNINV)
!****----------------------------------------------------------------
END MODULE QAVARA
