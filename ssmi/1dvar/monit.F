C.....................................................................
C
      SUBROUTINE MONIT ( N, X, FC, GC, ISTATE, GPJNRM,
     .                   COND, POSDEF, NITER, NF, IW, LIW, W, LW )
C.....................................................................
C
C L. Phalippou 05/05/94
C 
C Routine for diagnostic of NAG E04LBE minimization routine
C The routine update the common/monitor/ and print results.
C
C.....................................................................
C
      IMPLICIT NONE
C
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "monitor.h"
#include "debug.h"
C      
      INTEGER N, NITER, NF, LIW, LW
      INTEGER ISTATE(N), IW(LIW)
      REAL  X(N), FC, GC(N), GPJNRM, COND, W(LW)
      LOGICAL POSDEF
C
C Local      
      INTEGER I
C.....................................................................
C
C Fill the common /MONITOR/
      NBITER=NITER
      NBSIMU=NF
      GRADNORM=GPJNRM
C
      IF (DEBUG.GE.1) THEN
        WRITE (6,'(A10,A6,I3,A6,I3,A6,E12.4,A10,E12.4,A6,E9.2,A6,L3)')
     .  '***MONIT  ',
     .  'Iter:',NITER, 'Simu:',NF,
     .  'Jcos:', FC, 'Pro grad:',GPJNRM,
     .  'Cond:', COND, 'Posi:', POSDEF
C      
        IF (DEBUG.GE.2) THEN
          DO I=1,N
            IF (ISTATE(I).GT.0) THEN
              WRITE (6,1000)I,ISTATE(I),X(I),GC(I)
            ELSEIF (ISTATE(I).EQ.-1) THEN
              WRITE (6,1001)I,ISTATE(I),X(I),GC(I)
            ELSEIF (ISTATE(I).EQ.-2) THEN
              WRITE (6,1002)I,ISTATE(I),X(I),GC(I)
            ELSEIF (ISTATE(I).EQ.-3) THEN
              WRITE (6,1003)I,ISTATE(I),X(I),GC(I)
            ENDIF
          ENDDO
        ENDIF
C        
      ENDIF
C      
      IF(DEBUG.GE.0) WRITE (6,*)' '
C      
1000  FORMAT ('I=',I3,'  IST=',I3,'  X=',F8.3,'  G=',E10.3)
1001  FORMAT ('I=',I3,'  IST=',I3,'  X=',F8.3,'  G=',E10.3,
     .        '  set to Upper Bound')
1002  FORMAT ('I=',I3,'  IST=',I3,'  X=',F8.3,'  G=',E10.3,
     .        '  set to Lower Bound')
1003  FORMAT ('I=',I3,'  IST=',I3,'  X=',F8.3,'  G=',E10.3,
     .        '  set to constant')
C      
      RETURN
      END
