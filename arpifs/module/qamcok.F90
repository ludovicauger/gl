MODULE QAMCOK
!****-------------------------------------------------------------------
!**** QAMCOK : Definition des coefficients de rejet utilises lors
!**** ------   des differents controles des observations
!     RCOEFK : coefficients de rejet pour les differents controles
!****-------------------------------------------------------------------

#include "tsmbkind.h"

USE PARDIMO
USE QAPAVU

IMPLICIT NONE

SAVE

REAL_B :: RCOEFK(JPNOTP,0:JPNVX)
!****-------------------------------------------------------------------
END MODULE QAMCOK
