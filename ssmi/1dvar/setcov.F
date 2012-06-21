C......................................................................
C
      SUBROUTINE SETCOV (KIO)
C      
C......................................................................
C
C     Initialize the error covariance of the background and obs
C     These matrices are in COMMON 
C
C L. Phalippou 27/09/94
C  Revised: 13/03/96 data are read from files (L.P.)
C
C INPUT:
C KIO: FORTRAN LOGICAL UNIT FOR OPENING FILES
C
C......................................................................
C
      USE YOMCHAN
      IMPLICIT NONE
C      
      EXTERNAL DMINV
C
C*    *COMMON*
C          SEE *COMMON* DECK.
#include "dimens.h"
#include "level.h"
#include "covar.h"
#include "debug.h"
#include "scale.h"
#include "files.h"
C
C Interface 
      INTEGER KIO
C      
C     Local variable
      REAL CRX(JPNX,JPNX)      
      INTEGER I, J, IAUX, JAUX
      REAL W1(JPNX), W2(JPNX), DET, PROOF(JPNX,JPNX)
C
C......................................................................
C
      IF (DEBUG.GE.3) WRITE(6,*) '*** Enter in SETCOV ...'      
C      
C Set the covariance matrices
C ---------------------------
C
C Initialize the X cov matrix
      DO J=1,JPNX
        DO I=1,JPNX
          CX(I,J)=0.
          CRX(I,J)=0.
        ENDDO
      ENDDO
      DO I=1,JPNX
        CRX(I,I)=1.
      ENDDO
C      
C Read background errors/correlations 
      OPEN (KIO,FILE=FILCOVB,FORM='FORMATTED', STATUS='OLD')
C     Skip header
      DO I=1,5
        READ (KIO,*) 
      ENDDO
C     Read standard deviation errors      
      READ (KIO,*) (SDX(I),I=1,JPNX)
      DO I=1,JPNXQ
        SDX(I)=SDX(I)/100.
      ENDDO
      DO I=1,JPNX
        SDX2(I)=SDX(I)*SDX(I)
      ENDDO
C     Read the humidity correlation
      DO J=1,JPNXQ
        READ (KIO,'(5E16.8)') (CRX(I,J),I=1,JPNXQ)
      ENDDO
      CLOSE (KIO)
C      
C Form the background covariance matrix
      DO J=1,JPNX
        DO I=1,JPNX
          CX(I,J)=CRX(I,J)*SDX(I)*SDX(J)/(SCAX(I)*SCAX(J))
        ENDDO
      ENDDO
C      
      IF (DEBUG.GE.3) THEN
        WRITE(6,*) ' Dimension of the Cov Matrix :',JPNX,'*',JPNX
        WRITE(6,*) ' Background error Covariance matrix :'
        DO J=1,JPNX
          WRITE(6,'(40F4.1)') (CX(I,J),I=1,JPNX)
        ENDDO
        DO J=1+JPNXQ,JPNX
         WRITE(6,'(40F10.6)') (CX(I,J),I=1+JPNXQ,JPNX)
        ENDDO
        WRITE(6,*) ' Standard deviation/variance of Background error:'
        DO I=1,JPNX
          WRITE(6,*) I, SDX(I), SDX2(I)
        ENDDO
      ENDIF
C       
C Read observations/forward opeartor errors 
      OPEN (KIO,FILE=FILCOVO,FORM='FORMATTED', STATUS='OLD')
C     Skip header
      READ (KIO,*) 
C     Read standard deviation errors      
      READ (KIO,*) (SDE(I),I=1,NCHAN)
      CLOSE (KIO)
      DO J=1,NCHAN
        DO I=1,NCHAN
          E1(I,J)=0.
        ENDDO
      ENDDO
      DO I=1,NCHAN
        SDE2(I)=SDE(I)*SDE(I)
        E1(I,I)=1./SDE2(I)
      ENDDO
      IF (DEBUG.GE.3) THEN
        WRITE(6,*) ' Standard deviation/variance of measurement error:'
        DO I=1,NCHAN
          WRITE(6,'(I3,2F8.3)') I, SDE(I), SDE2(I)
        ENDDO
      ENDIF
C
C Invert the background cov matrix
      DO J=1,JPNX
        DO I=1,JPNX
          C1(I,J)=CX(I,J)
        ENDDO
      ENDDO
      IF (DEBUG.GE.3) print*,'invert CX ...'
      CALL DMINV (C1,JPNX,DET,W1,W2)
C      
      IF (DEBUG.GE.3) THEN
        print*,'C-1'
        DO J=1,JPNX
          WRITE(6,'(40F4.1)') (C1(I,J),I=1,JPNX)
        ENDDO
        CALL DMPRODS(C1,CX,PROOF,JPNX,JPNX,JPNX)
        print*,'C.C-1'
        DO J=1,JPNX
         WRITE(6,'(40F4.2)') (proof(I,J),I=1,JPNX)
        ENDDO
        print*,'det',det
      ENDIF
C      
      IF (DEBUG.GE.3) WRITE(6,*) '*** End of SETCOV '      
C      
      RETURN
      END
