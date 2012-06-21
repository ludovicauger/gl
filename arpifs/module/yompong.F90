MODULE YOMPONG


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!===========   SPONGE FUNCTION  ==========================

!  REPONGF(NFLEV)  : SPONGE AT FULL LEVELS
!  REPONGH(0:NFLEV)  : SPONGE AT HALF LEVELS

!===========   SPONGE COEFFICIENTS =======================

!  REPONCO         : DIMENSIONLESS SPONGE INTENSITY
!  REPONTP         : TOP OF THE SPONGE LAYER (in metres)
!  REPONBT         : BOTTOM OF THE SPONGE LAYER (in metres)

!===========   PARAMETERS OF THE BELL-SHAPE MOUNTAIN =====

!  RWIDTH          : HALF-WITH (Usually equal to 5 * delta x)
!  RAGNESI         : HEIGHT   (also in metres)

!===========   PARAMETERS OF THE ACADEMIC EXPERIMENT =====

!  RU00            : WIND REFERENCE ATMOSPHERE U-component (0 usually)
!  RV00            : WIND REFERENCE ATMOSPHERE V-component
!  RT00            : TEMPERATURE OF ISOTERM. REFERENCE ATMOSPHERE
!  RSV00           : PASSIVE SCALAR BACKGROUND REFERENCE ATMOSPHERE
!  RBRVAF          : BRUNT-VAISALA FREQUENCY (calculated from RT00)
!  RNTOK           : NORMALIZATION FLUX (Initialized)

!===========   SPONGE ACTIVATION =========================

!  LEPONGE         : SPONGE ACTIVE IF TRUE


LOGICAL LEPONGE
REAL_B ::    REPONCO
REAL_B ::    REPONTP, REPONBT
REAL_B ::    RWIDTH , RAGNESI
REAL_B ::    RU00   , RBRVAF , RNTOK
REAL_B ::    RT00   , RV00   ,RSV00

REAL_B, ALLOCATABLE :: REPONGF(:)
REAL_B, ALLOCATABLE :: REPONGH(:)

!     ------------------------------------------------------------------
END MODULE YOMPONG
