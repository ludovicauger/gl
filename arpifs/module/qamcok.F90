MODULE QAMCOK
!****-------------------------------------------------------------------
!**** QAMCOK : Definition des coefficients de rejet utilises lors
!**** ------   des differents controles des observations
!     RCOEFK : coefficients de rejet pour les differents controles
!****-------------------------------------------------------------------

USE PARKIND1, ONLY : JPRB
USE PARDIMO,  ONLY : JPNOTP
USE QAPAVU,   ONLY : JPNVX

IMPLICIT NONE

SAVE

REAL(KIND=JPRB) :: RCOEFK(JPNOTP,0:JPNVX)
!****-------------------------------------------------------------------
END MODULE QAMCOK
