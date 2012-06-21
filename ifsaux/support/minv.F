      SUBROUTINE MINV(AB,N,LDBA,ZSCRA,DET1,TOL,M,MODE)
      IMPLICIT LOGICAL (L)
      INTEGER N,LDBA,M,MODE
      REAL TOL,DET1
      REAL AB(LDBA,N+M),ZSCRA(  2*N   )
c     internal variables
      REAL RCOND,SCRATCH(  2*N   ),ZMAT(LDBA,N),DET(2)
      REAL ALPHA,beta,  X(N),Y(LDBA)
      CHARACTER*1        TRANS
      INTEGER IPVT(  N   ),incx
c
c
      IF (LDBA.NE.N) THEN
           write(6,*) '  ERROR IN MINV -- Matrix MUST be square'
           RETURN
      ENDIF
c
c
      IF (M.LT.0) THEN
           write(6,*) '  ERROR -- M MUST BE >= 0  '
           RETURN
      ENDIF
C  
C    Extraction de la matrice ZMAT a factoriser
C  
      DO JL = 1,LDBA
        DO JC = 1,N
          ZMAT(JL,JC) = AB(JL,JC)
        ENDDO
      ENDDO
      CALL SGECO (ZMAT,LDBA,N,IPVT,RCOND,SCRATCH)
      IF(RCOND.LE.TOL) THEN
          WRITE(6,*)'MINV : MATRIX IS SINGULAR  '
          RETURN
      ENDIF
C  
C    Inversion de ZMAT
C  
      CALL SGEDI (ZMAT,LDBA,N,IPVT,DET,SCRATCH,11)
C  
      DET1 = DET(1) * 10.0 ** DET(2)
c
C    Remplacement de A (ou ZMAT) par son inverse:
C  
      IF (MODE.NE.0) THEN
      DO JL = 1,LDBA
        DO JC = 1,N
          AB(JL,JC) = ZMAT(JL,JC)
        ENDDO
      ENDDO
      ENDIF
C  
C    Resolution des differents systemes lineaires
C  
      IF (M.GT.0) THEN
      TRANS = 'N'
      alpha = 1.
      beta  = 0.
      incx = 1
      DO ISYS = 1,M
C  
C    Extraction du second membre X
C  
      DO JL = 1,LDBA
          X(JL) = AB(JL,N+ISYS)
      ENDDO
      y = 0.
      CALL sgemv(trans,ldba,n,alpha,zmat,ldba,x,incx,beta,y,incx)
C  
C    Sauvegarde de la solution
C  
      DO JL = 1,LDBA
         AB(JL,N+ISYS) = y(JL)
      ENDDO
C  
      ENDDO
C  
      ENDIF
C  
c
      RETURN
      END
