C.....................................................................
C
      SUBROUTINE SIMUL ( INDIC, NX, X, JCOST, JCOSTG,
     .                   IWNAG, LIWNAG, WNAG, LWNAG )
C
C.....................................................................
C
C L. Phalippou 05/05/94
C              07/11/94 The logic is simplified (ex JACOB)
C              06/06/95 FAST MODEL INTERFACE
C              12/12/95 Passive/1dvar mode is added
C E. Gerard    15/01/98 Save first guess brightness temperatures
C E. Gerard    28/07/98 JPCHAN is used instead of KNCHPF 
C                       TBOBS is a 2-dimension array
C 
C Compute the cost function and its derivative (gradient)
C The interface is compatible with the NAG routine E04LBF 
C and is very similar to the simulator interface needed by 
C the minimization package M1NQN3 (INDIC has a different 
C meaning in NAG and M1QN3 and the working arrays 
C WNAG(LWNAG) and IWNAG(LIWNAG) are added )
C
C.....................................................................
      USE YOMCHAN
      IMPLICIT NONE
      EXTERNAL JSAT, DMTRANS, DMPRODS, WRIKMA
C 
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "dimens.h"
#include "level.h"
#include "obs.h"
#include "modtb.h"
#include "xback.h"
#include "xbsat.h"
#include "rtpara.h"
#include "covar.h"
#include "kmatrix.h"
#include "debug.h"
#include "satcos.h"
#include "monitor.h"
#include "dvmode.h"
C     
C Interface:          
C     Input      
      INTEGER NX, LIWNAG, LWNAG
      INTEGER IWNAG(LIWNAG)
      REAL X(NX), WNAG(LWNAG) 
C     Input/Output
      INTEGER INDIC      
C     Output      
      REAL JCOST, JCOSTG(NX) 
C     
C Local
      REAL DX(JPNX), DY(JPCHAN), ZDTB(JPCHAN)
      REAL W1(JPCHAN), W2(JPNX)
      REAL JBACK, JOBS
      REAL JCSAT, JCSATG(JPNXQ),JCSATH(JPNXQ)
      INTEGER NCALL
C
C     Loop variable
      INTEGER ICHAN, I, J, K      
C
      SAVE NCALL
C.....................................................................
C
C Check dimension
      IF ( NX .NE. JPNX ) THEN
        WRITE (6,*) 'NX .NE. JPNX in SIMUL'
        STOP
      ENDIF
C
C Check the mode and set flag
      IF ( MODEDV.EQ.0 ) INDIC=-1
C      
C Update the number of call to SIMUL
      IF ((NBITER.EQ.0).AND.(NBSIMU.EQ.0)) THEN
        NCALL=1
      ELSE
        NCALL=NCALL+1
      ENDIF
C      
C Compute Tb's and KMAT
      DO I=1,NCHAN
        ZDTB(I)=1.
      ENDDO
      CALL SACLEAR (KTMAT,JPCHAN*JPNX)
      CALL SSSMINTK(KTMAT,X,
     *             KNPF,NX,ANGI,ANGA,
     *             KCHAN,KPROF,JPCHAN,
     *             TA,QUP,CLS,CLSS,CLT,CLB,
     *             SP,ST,STA,SQ,KSAT,
     *             ZDTB,TBMOD)
C
      IF ((NBITER.EQ.0).AND.(NBSIMU.EQ.0).AND.
     *    (NCALL.EQ.1)) THEN
        DO I=1,NCHAN
          TBMOD0(I)=TBMOD(I)
        ENDDO
      ENDIF
C
C Transpose the jacobian
      CALL DMTRANS(KTMAT(1:JPNX,1:NCHAN),KMAT(1:NCHAN,1:JPNX),
     .             JPNX,NCHAN)
C        
C Compute the response of the system
C      CALL DELTAXY ( KMAT(1:NCHAN,1:JPNX), KTMAT(1:JPNX,1:NCHAN) )
C       
C Compute the gradient of the cost function
        DO I=1,NCHAN
          DY(I)=TBOBS(NUMOBS,I)-TBMOD(I)
        ENDDO
        DO I=1,JPNX
          DX(I)=X(I)-XB(I)  
        ENDDO
        CALL DMPRODS(E1(1:NCHAN,1:NCHAN),DY(1:NCHAN),
     .               W1(1:NCHAN),NCHAN,NCHAN,1)
C         W1 = E(-1).(YOBS-Y(Xn))
C
        CALL DMPRODS(C1,DX,W2,JPNX,JPNX,1)
C         W2 = C(-1).(Xn-XB)
C
        CALL DMPRODS(KTMAT(1:JPNX,1:NCHAN),W1(1:NCHAN),
     .               JCOSTG(1:JPNX),JPNX,NCHAN,1)
C         JCOSTG=KT.E(-1).(YOBS-Y(Xn)
C
        DO I=1,JPNX
          JCOSTG(I)=W2(I)-JCOSTG(I)
        ENDDO
C                       
C Compute the cost function
        JCOST=0.
        JBACK=0.
        JOBS=0.
C       Observation term        
        DO I=1,NCHAN
          JOBS=JOBS+W1(I)*DY(I)
        ENDDO
        JOBS=JOBS*0.5
C        
C       Background term        
        DO I=1,JPNX
          JBACK=JBACK+W2(I)*DX(I)
        ENDDO
        JBACK=JBACK*0.5
C
C       Add the saturation term if required
        JCSAT=0.
        DO I=1,JPNXQ
          JCSATG(I)=0.
          JCSATH(I)=0.
        ENDDO
        IF ( LADDSAT ) THEN
          CALL JSAT( X, XBQSAT, JCSAT, JCSATG, JCSATH )
          DO I=1,JPNXQ
            JCOSTG(I)=JCOSTG(I)+JCSATG(I)
          ENDDO
        ENDIF            
C
C       Total cost function
        JCOST=JBACK+JOBS+JCSAT
C
C Diagnostics:
      IF (DEBUG.GE.0) THEN      
        WRITE(6,'(A10,A6,I3,A6,I3,A7,I3,A12,I4)')
     .  '***SIMUL  ',        
     .  'Iter:',NBITER, 'Simu:',NBSIMU,
     .  'Call:',NCALL,  ' Call from:',IWNAG(1)
        WRITE (6,1000) JBACK,JOBS,JCSAT,JCOST
      ENDIF
C      
      IF (DEBUG.GE.2) THEN
        CALL WRIKMA ( NCALL, JCOSTG, JCOST )
      ENDIF
C      
      IF (DEBUG.GE.1) THEN
        CALL WRIPRO(X)
      ENDIF
C      
1000  FORMAT('***SIMUL  JBack=',E12.5,' JObs=',E12.5,' JSat='
     .       ,E12.5,' Jo=',E12.5)  
C        
      RETURN
      END 
