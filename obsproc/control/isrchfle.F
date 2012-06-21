#if defined(NONCRAYF) || defined(T3D)
      FUNCTION ISRCHFLE(N,ARRAY,INC,TARGET)
#include "implic.h"
      REAL(8) ARRAY(1+INC*(N-1))
      INTEGER ISRCHFLE

      IF (N.LE.0) THEN
        ISRCHFLE=0
        RETURN
      ELSE
        DO I=1,N
          IF ( ARRAY(1+INC*(I-1)).LE.TARGET ) THEN
            ISRCHFLE=I
            RETURN
          ENDIF
        ENDDO
        ISRCHFLE=N+1
      ENDIF
      END
#else
      SUBROUTINE dummy_ISRCHFLE_for_CRAY_PVP()
      print *,"dummy_ISRCHFLE_for_CRAY_PVP: You shouldn't call this"
      STOP
      END SUBROUTINE dummy_ISRCHFLE_for_CRAY_PVP
#endif


