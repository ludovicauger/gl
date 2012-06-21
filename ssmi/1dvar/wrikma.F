C..................................................................
C
      SUBROUTINE WRIKMA ( NCALL, JCOSTG, JCOS )
C
C Print the cost function, K MATRIX and gradient
C
C...................................................................
      USE YOMCHAN
      IMPLICIT NONE
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "dimens.h"
#include "level.h"
#include "kmatrix.h"
#include "debug.h"
#include "monitor.h"
C
      REAL JCOSTG(*),JCOS
      INTEGER NCALL
C
C Local
      INTEGER I,J      
C...................................................................
C
C     NBITER is the number of iteration
C     NBSIMU is the number of call to SIMUL BUT it is updated only
C            at each new iteration (not during the line search)
C            in fact each time monitor is called.
C     NCALL is the number of call to SIMUL updated for each call
C     (at the end of an iteration NCALL must equal NBSIMU)
C
      IF (DEBUG.GE.0) THEN      
        WRITE(6,'(A10,A6,I3,A6,I3,A7,I3,A7,E12.4,A7,E12.4)')
     .  '***WRIKMA ',        
     .  'Iter:',NBITER, 'Simu:',NBSIMU,
     .  'Call:',NCALL,   'Cost:',JCOS
      ENDIF
C      
      IF (DEBUG.GE.2) THEN      
          WRITE(6,*) '***WRIKMA:  K matrix and gradient:'
          DO J=1,JPNX
            WRITE(6,'(I3,E12.3,9F12.3)')
     .        J,JCOSTG(J),(KMAT(I,J),I=1,NCHAN)
          ENDDO
       ENDIF
       RETURN
       END
