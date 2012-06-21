C.....................................................................
C        
        SUBROUTINE JSAT( X, XBSAT, JCOST, JCOSTG, JCOSTH )
C
C       Compute the cost for supersaturation
C.....................................................................
C
        IMPLICIT NONE
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "dimens.h"
#include "level.h"
#include "scale.h"
C        
        REAL X(JPNXQ), XBSAT(JPNXQ) 
        REAL JCOST, JCOSTG(JPNXQ), JCOSTH(JPNXQ)       
C
C       Local        
        INTEGER I
        REAL A(JPNXQ)       
C.....................................................................
C
        JCOST=0.
        DO I=1,JPNXQ
          A(I)=8000.*SCAX(I)**3
          IF (X(I).GT.XBSAT(I)) THEN
            JCOST=JCOST+ A(I)*(X(I)-XBSAT(I))**3
            JCOSTG(I)=3.*A(I)*(X(I)-XBSAT(I))**2
            JCOSTH(I)=6.*A(I)*(X(I)-XBSAT(I))
          ELSE
            JCOSTG(I)=0.
            JCOSTH(I)=0.
          ENDIF
        ENDDO
C
        RETURN
        END          
C.....................................................................
