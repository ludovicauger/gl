      FUNCTION OPTD(K,N,M)

      IMPLICIT NONE

      REAL(KIND=8) :: OPTD
      INTEGER :: K,N,M

      INTEGER :: IEXT,J,L,NFCNS,NGRID
      REAL(KIND=8) :: ALPHA,DES,GRID,WT

      COMMON /x3x/ PI2,AD,DEV,X,Y,GRID,DES,WT,ALPHA,IEXT,NFCNS,NGRID
      DIMENSION IEXT(181),AD(181),ALPHA(181),X(181),Y(181)
      DIMENSION DES(1045),GRID(1045),WT(1045)
      REAL(KIND=8) :: AD,DEV,X,Y
      REAL(KIND=8) :: Q
      REAL(KIND=8) :: PI2
      OPTD = 1.0
      Q = X(K)
      DO 3 L = 1,M
      DO 2 J = L,N,M
            IF(J-K) 1,2,1
 1                 OPTD = 2.0*OPTD*(Q-X(J))
 2     CONTINUE
 3     CONTINUE
      OPTD = 1.0/OPTD
      RETURN
      END
