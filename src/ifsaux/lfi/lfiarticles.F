      SUBROUTINE LFIARTICLES(CARTICLES,KARTICLES)

#include "precision.h"
#include "lficomt.h"
#include "lficom0.h"
#include "lficom1.h"


      INTEGER I,KARTICLES
      CHARACTER*(JPNCPN) CARTICLES(KARTICLES)
      DO I=1,KARTICLES

      CARTICLES(I)=CNOMAR(I)
      IF (CNOMAR(I)=="**FIN D'INDEX**") EXIT
      END DO

      END SUBROUTINE LFIARTICLES
      SUBROUTINE LFINARTICLES(KARTICLES)

#include "precision.h"
#include "lficomt.h"
#include "lficom0.h"
#include "lficom1.h"


      INTEGER I,KARTICLES
      DO I=1,JPNXNA*JPNXPI
      IF (CNOMAR(I)=="**FIN D'INDEX**") EXIT
      END DO
      KARTICLES=I-1

      END SUBROUTINE LFINARTICLES
