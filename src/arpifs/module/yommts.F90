MODULE YOMMTS
!
USE PARKIND1  ,ONLY : JPIM     ,JPRB
!
IMPLICIT NONE
!
SAVE
!
! LMTS : Switch d'activation de la production de temperatures de brillance
! IF LMTS and LMTSCL production of clear sky TB
! NHLIM : max hour  (production for hour of forecast < -NHLIM)

INTEGER(KIND=JPIM) :: NSAT,NTYPE,NHLIM

LOGICAL :: LMTS,LMTSCL

!
END MODULE YOMMTS
