      SUBROUTINE VSLOG(PA,PLOG,N)

*   COMPUTES THE LOGARITHM

#include "impnone.h"

      INTEGER N
      REAL PA(N), PLOG(N)

      INTEGER J

      DO J=1,N
        PLOG(J) = LOG(PA(J))
      END DO

      END
