C Basic matrix operations
C
C ***         DMPRODS: MATRIX PRODUCT: F=A.B
      SUBROUTINE DMPRODS(A,B,F,NI,NJ,NK)
      REAL A(NI,NJ),B(NJ,NK),F(NI,NK),SUM,D(NJ,NI),X(NI,NJ)
C
      DO K=1,NK
        DO I=1,NI
          F(I,K)=0.0
        ENDDO
      ENDDO
      DO J=1,NJ
        DO K=1,NK
          DO I=1,NI
            F(I,K)=F(I,K)+A(I,J)*B(J,K)
          ENDDO
        ENDDO
      ENDDO
      RETURN
C
C ***         DMTRANS: MATRIX TRANSPOSE: D = A-TRANSPOSE
      ENTRY DMTRANS(A,D,NI,NJ)
      DO 11 J=1,NJ
      DO 11 I=1,NI
11       D(J,I)=A(I,J)
      RETURN
C
C ***         DMADDS: MATRIX ADDITION: A = A + X
      ENTRY DMADDS(A,X,NI,NJ)
      DO 21 J=1,NJ
      DO 21 I=1,NI
21       A(I,J)=A(I,J)+X(I,J)
      RETURN
C
C ***         DMSUBS: MATRIX SUBTRACTION: A = A - X
      ENTRY DMSUBS(A,X,NI,NJ)
      DO 31 J=1,NJ
      DO 31 I=1,NI
31       A(I,J)=A(I,J)-X(I,J)
      RETURN
C
C ***         DMCOPYS: MATRIX COPY: X = A
      ENTRY DMCOPYS(A,X,NI,NJ)
      DO 41 J=1,NJ
      DO 41 I=1,NI
41       X(I,J)=A(I,J)
      RETURN
      END
C
      SUBROUTINE DMINV(A,N,D,L,M)
      real      A(*),L(*),M(*),d,biga,hold
C ROUTINE          DMINV   SUBROUTINE  *****  [EYRE.RETCOF]
C
C PURPOSE          TO INVERT A DOUBLE PRECISION MATRIX
C
C VERSION          3.00,150385,J.R.EYRE
C
C DESCRIPTION      ROUITNE TO INVERT A DOUBLE PRECISION MATRIX.
C                  METHOD: THE STANDARD GAUSS-JORDAN METHOD IS USED.
C                  THE DETERMINANT IS ALSO CALCULATED. A DETERMINANT
C                  OF ZERO INDICATES THAT THE MATRIX IS SINGULAR.
C
C ARGUMENTS        A      R*8 INPUT MATRIX, DESTROYED IN COMPUTATION AND
C                             REPLACED BY RESULTANT INVERSE.
C                  N      I*4 ORDER OF MATRIX A
C                  D      R*8 RESULTANT DETERMINANT
C                  L      R*8 WORK VECTOR OF LENGTH N
C                  M      R*8 WORK VECTOR OF LENGTH N
C
C     ..................................................................
C
C
C        ...............................................................
C
C        IF A DOUBLE PRECISION VERSION OF THIS ROUTINE IS DESIRED, THE
C        C IN COLUMN 1 SHOULD BE REMOVED FROM THE DOUBLE PRECISION
C        STATEMENT WHICH FOLLOWS.
C
c       real A,D,BIGA,HOLD
C
C        THE C MUST ALSO BE REMOVED FROM DOUBLE PRECISION STATEMENTS
C        APPEARING IN OTHER ROUTINES USED IN CONJUNCTION WITH THIS
C        ROUTINE.
C
C        THE DOUBLE PRECISION VERSION OF THIS SUBROUTINE MUST ALSO
C        CONTAIN DOUBLE PRECISION FORTRAN FUNCTIONS.  ABS IN STATEMENT
C        10 MUST BE CHANGED TO abs.
C
C        ...............................................................
C
C        SEARCH FOR LARGEST ELEMENT
C
      D=1.0
      NK=-N
      DO 80 K=1,N
      NK=NK+N
      L(K)=K
      M(K)=K
      KK=NK+K
      BIGA=A(KK)
      DO 20 J=K,N
      IZ=N*(J-1)
      DO 20 I=K,N
      IJ=IZ+I
   10 IF(abs(BIGA)-abs(A(IJ))) 15,20,20
   15 BIGA=A(IJ)
      L(K)=I
      M(K)=J
   20 CONTINUE
C
C        INTERCHANGE ROWS
C
      J=L(K)
      IF(J-K) 35,35,25
   25 KI=K-N
      DO 30 I=1,N
      KI=KI+N
      HOLD=-A(KI)
      JI=KI-K+J
      A(KI)=A(JI)
   30 A(JI) =HOLD
C
C        INTERCHANGE COLUMNS
C
   35 I=M(K)
      IF(I-K) 45,45,38
   38 JP=N*(I-1)
      DO 40 J=1,N
      JK=NK+J
      JI=JP+J
      HOLD=-A(JK)
      A(JK)=A(JI)
   40 A(JI) =HOLD
C
C        DIVIDE COLUMN BY MINUS PIVOT (VALUE OF PIVOT ELEMENT IS
C        CONTAINED IN BIGA)
C
   45 IF(BIGA) 48,46,48
   46 D=0.0
      RETURN
   48 DO 55 I=1,N
      IF(I-K) 50,55,50
   50 IK=NK+I
      A(IK)=A(IK)/(-BIGA)
   55 CONTINUE
C
C        REDUCE MATRIX
C
      DO 65 I=1,N
      IK=NK+I
      HOLD=A(IK)
      IJ=I-N
      DO 65 J=1,N
      IJ=IJ+N
      IF(I-K) 60,65,60
   60 IF(J-K) 62,65,62
   62 KJ=IJ-I+K
      A(IJ)=HOLD*A(KJ)+A(IJ)
   65 CONTINUE
C
C        DIVIDE ROW BY PIVOT
C
      KJ=K-N
      DO 75 J=1,N
      KJ=KJ+N
      IF(J-K) 70,75,70
   70 A(KJ)=A(KJ)/BIGA
   75 CONTINUE
C
C        PRODUCT OF PIVOTS
C
      D=D*BIGA
C
C        REPLACE PIVOT BY RECIPROCAL
C
      A(KK)=1.0/BIGA
   80 CONTINUE
C
C        FINAL ROW AND COLUMN INTERCHANGE
C
      K=N
  100 K=(K-1)
      IF(K) 150,150,105
  105 I=L(K)
      IF(I-K) 120,120,108
  108 JQ=N*(K-1)
      JR=N*(I-1)
      DO 110 J=1,N
      JK=JQ+J
      HOLD=A(JK)
      JI=JR+J
      A(JK)=-A(JI)
  110 A(JI) =HOLD
  120 J=M(K)
      IF(J-K) 100,100,125
  125 KI=K-N
      DO 130 I=1,N
      KI=KI+N
      HOLD=A(KI)
      JI=KI-K+J
      A(KI)=-A(JI)
  130 A(JI) =HOLD
      GO TO 100
  150 RETURN
      END
