C.....................................................................
C
      SUBROUTINE HESSI ( INDIC, NX, X, FHESL, LH, FHESD,
     .                   IWNAG, LIWNAG, WNAG, LWNAG )
C
C.....................................................................
C
C L. Phalippou 05/05/94
C E. Gerard    28/07/98 - Use of JPCHAN instead of KNCHPF.
C 
C Compute the Hessian of the cost function 
C The interface is compatible with the NAG routine E04LBF 
C
C.....................................................................
      USE YOMCHAN
      IMPLICIT NONE
      EXTERNAL COPYX, JSAT
C      
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "dimens.h"
#include "level.h"
#include "profil.h"
#include "obs.h"
#include "modtb.h"
#include "xback.h"
#include "xbsat.h"
#include "rtpara.h"
#include "covar.h"
#include "kmatrix.h"
#include "debug.h"
#include "satcos.h"
C     
C Interface:          
C     Input      
      INTEGER NX, LH, LIWNAG, LWNAG 
      INTEGER IWNAG(LIWNAG)
      REAL X(NX), WNAG(LWNAG) 
C     Input/Output
      INTEGER INDIC
      REAL FHESD(NX)      
C     Output      
      REAL FHESL(LH)
C     
C Local
      REAL ZDTB(JPCHAN)
      REAL W1(JPCHAN,JPNX), W2(JPNX,JPNX)
      REAL JCSAT, JCSATG(JPNXQ),JCSATH(JPNXQ)
      LOGICAL JACOB
C
C     Loop variable
      INTEGER ICHAN, I, J, K      
C
C.....................................................................
C
C     Check dimension
      IF ( NX .NE. JPNX ) THEN
        WRITE (6,*) 'NX .NE. JPNX in HESSI'
        STOP
      ENDIF
C
C Check if the KMAT has been computed for this X
C If it is the case JACOB=.FALSE. (no need to recompute KMAT)
      JACOB=.FALSE.
      DO I=1,JPNX
        IF (XSAVE(I).NE.X(I)) THEN
          JACOB=.TRUE.
          GOTO 100
        ENDIF
      ENDDO
100   CONTINUE      
C
      IF (DEBUG.EQ.1)
     .  WRITE(6,'(A10,A10,L3)')'***HESSI  ','JACOB:',JACOB
C
      IF (JACOB) THEN        
C       Compute Tb's and KMAT
        DO I=1,NCHAN
          ZDTB(I)=1.
        ENDDO
        CALL SACLEAR (KTMAT,JPCHAN*JPNX)
        CALL SSSMINTK(KTMAT,X,
     *               KNPF,NX,ANGI,ANGA,
     *               KCHAN,KPROF,JPCHAN,
     *               TA,QUP,CLS,CLSS,CLT,CLB,
     *               SP,ST,STA,SQ,KSAT,
     *               ZDTB,TBMOD)
C       Transpose the jacobian
        CALL DMTRANS(KTMAT(1:JPNX,1:NCHAN),KMAT(1:NCHAN,1:JPNX),
     .               JPNX,NCHAN)
C        
        DO I=1,JPNX
          XSAVE(I)=X(I)
        ENDDO
      ENDIF
C
C Compute the Hessian of the cost function
        CALL DMPRODS(E1(1:NCHAN,1:NCHAN),KMAT(1:NCHAN,1:NX),
     .               W1(1:NCHAN,1:NX),NCHAN,NCHAN,NX)
C         W1 = E(-1).K
C
        CALL DMPRODS(KTMAT(1:NX,1:NCHAN),W1(1:NCHAN,1:NX),
     .               W2(1:NX,1:NX),NX,NCHAN,NX)
C         W2 = KT.E(-1).K
C
        CALL DMADDS(W2,C1,NX,NX)
C         W2=C(-1)+ KT.E(-1).K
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
            W2(I,I)=W2(I,I)+JCSATH(I)
          ENDDO
        ENDIF            
C 
C Fill in the ouput arrays
        DO I=1,NX
          FHESD(I)=W2(I,I)
        ENDDO
C
        DO I=2,NX
          DO J=1,I-1
            K=((I-1)*(I-2))/2+J
            FHESL(K)= W2(I,J)
          ENDDO
        ENDDO         
C                 
        RETURN
        END       

