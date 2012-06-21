      FUNCTION SNRM2 (KN,PA,KINCR)
C
#include "precision.h"
C
      REAL (KIND=JPDBLR) SNRM2
C
      INTEGER KN, KINCR
C
      REAL PA((KN-1)*KINCR+1)
C
      INTEGER JN
C
      REAL (KIND=JPDBLR) ZSUM

      IF (KINCR.LE.0) CALL ABOR2 (' SNRM2 : KINCR .le. 0')
      ZSUM=0.

      DO JN=1,KN
        ZSUM=ZSUM+PA((JN-1)*KINCR+1)**2
      ENDDO

      SNRM2=SQRT (ZSUM)
      
      END
