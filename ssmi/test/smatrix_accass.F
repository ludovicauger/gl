C.....................................................................
C
      SUBROUTINE SMATRIX_ACCASS (X,TPW,WINDSP,CLW)
C
C.....................................................................
C
C L. Phalippou 05/05/94
C Revised 20/01/94 Compute the a posteriori error cov matrix
C                  and the equivalent TPW's
C
C Compute  (Hessian)**(-1) of the cost function 
C
C.....................................................................
      IMPLICIT NONE
      EXTERNAL DMPRODS,DMADDS,DMINV
C      
#include "dimens.h"
#include "level.h"
#include "covar.h"
#include "kmatrix.h"
#include "debug.h"
#include "scale.h"
#include "obs.h"
#include "rtpara.h"
C     
C Interface:
      REAL X(JPNX)
C          
C Local:
      REAL W1(JPCHAN,JPNX), W2(JPNX,JPNX)
      REAL W3(JPNX), W4(JPNX), W5(JPNXQ), W6(JPNXQ)
      REAL COVQBK(JPNXQ,JPNXQ)
      REAL COVQRE(JPNXQ,JPNXQ)
      REAL TPWBKV, TPWREV
      REAL TPW, WINDSP, CLW
C      
      REAL WEIGHT(JPNXQ)
      REAL DET
      REAL GRAV, TPWERROR
C
C     Loop variable
      INTEGER I, J, IAUX
C
C.....................................................................
C
      IF (DEBUG.GE.0) THEN
        write (6,*) '*** From routine SMATRIX'
      ENDIF
C      
C     Gravity
      GRAV=9.81
C
C Compute the Hessian of the cost function
        CALL DMPRODS(E1,KMAT,W1,JPCHAN,JPCHAN,JPNX)
C         W1 = E(-1).K
C
        CALL DMPRODS(KTMAT,W1,W2,JPNX,JPCHAN,JPNX)
C         W2 = KT.E(-1).K
C
        CALL DMADDS(W2,C1,JPNX,JPNX)
C         W2=C(-1)+ KT.E(-1).K
C
C       Add the saturation term if required
C        IF ( LADDSAT ) THEN
C          CALL JSAT( X, XBQSAT, JCSAT, JCSATG, JCSATH )
C          DO I=1,JPNXQ
C            W2(I,I)=W2(I,I)+JCSATH(I)
C          ENDDO
C        ENDIF            
C 
C                 
        CALL DMINV (W2,JPNX,DET,W3,W4)
C        
        IF (DEBUG.GE.1) THEN
          write (6,*) 'S MATRIX at the end of minimization *10:'
          DO J=1,JPNX
            write (6,'(40F5.1)') (W2(I,J)*SCAX(I)*SCAX(J)*10,I=1,JPNX)
          ENDDO
        ENDIF
C
C Integrate TPW errors:
C       Form the covariance matrix for of Q only. Start from Ln(Q)
C       and transform to Q
        DO J=1,JPNXQ
          DO I=1,JPNXQ
            COVQRE(I,J)=W2(I,J)*(EXP(X(I))*EXP(X(J)))
            COVQBK(I,J)=CX(I,J)*(EXP(X(I))*EXP(X(J)))
          ENDDO
        ENDDO
C
C       Compute the weighting of each layer
C       100. is for transforming mB in Pa
        DO I=2,JPNXQ-1
          IAUX=JPTOPQ+I-1
          WEIGHT(I)=0.5/GRAV*(PF(IAUX+1)-PF(IAUX-1))*100.
        ENDDO
        WEIGHT(1)=0.5/GRAV*(PF(JPTOPQ+1)-PF(JPTOPQ))*100.
        WEIGHT(JPNXQ)=0.5/GRAV*(PF(JPFIXL)-PF(JPFIXL-1))*100.
C
C       Transform the cov matrices to total precipitable water error:
C       using (WEIGHT)T.C.(WEIGHT)
        CALL DMPRODS(COVQBK,WEIGHT,W5,JPNXQ,JPNXQ,1)
        CALL DMPRODS(COVQRE,WEIGHT,W6,JPNXQ,JPNXQ,1)
        TPWBKV=0.
        TPWREV=0.
        DO I=1,JPNXQ
          TPWBKV=TPWBKV+WEIGHT(I)*W5(I)
          TPWREV=TPWREV+WEIGHT(I)*W6(I)
        ENDDO
C        
        IF (DEBUG.GE.0) THEN
        write (6,*) 'Standard deviation of X background'
        write (6,'(40F5.2)') (SDX(I),I=1,JPNX)
        write (6,*) 'Standard deviation of X at end of minimization'
        write (6,*) '(=Square root of diagonal elem. of 1/Hessian)'
        write (6,'(40F5.2)') (SQRT(W2(I,I))*SCAX(I),I=1,JPNX)
        write (6,'(A30,F5.2)') 'TPW Background error : ',SQRT(TPWBKV)
        write (6,'(A30,F5.2)') 'TPW 1Dvar      error : ',SQRT(TPWREV)
        ENDIF
        
        WRITE(6,*) 'TPW,WINDSP,CLW',TPW,WINDSP,CLW
        write (21,1000) TPW,SQRT(TPWREV),
     .   SQRT(TPWBKV),SQRT(TPWBKV/TPWREV)
        write (22,1000) TPW,SQRT(W2(JPNX-1,JPNX-1))*SCAX(JPNX-1)
        write (23,1000) TPW,SQRT(W2(JPNX,JPNX))*SCAX(JPNX)

        write (31,1000) WINDSP,SQRT(TPWREV)
        write (32,1000) WINDSP,SQRT(W2(JPNX-1,JPNX-1))*SCAX(JPNX-1),
     .   SDX(JPNX-1),SDX(JPNX-1)/SQRT(W2(JPNX-1,JPNX-1))*SCAX(JPNX-1)
        write (33,1000) WINDSP,SQRT(W2(JPNX,JPNX))*SCAX(JPNX)

        write (41,1000) CLW,SQRT(TPWREV)
        write (42,1000) CLW,SQRT(W2(JPNX-1,JPNX-1))*SCAX(JPNX-1)
        write (43,1000) CLW,SQRT(W2(JPNX,JPNX))*SCAX(JPNX),
     .   SDX(JPNX),SDX(JPNX)/SQRT(W2(JPNX,JPNX))*SCAX(JPNX)

1000    FORMAT (5F12.5)

        RETURN
        END       
