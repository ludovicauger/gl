      FUNCTION OPTGEE(K,N)

      IMPLICIT NONE

      INTEGER :: K,N
      REAL(KIND=8) :: OPTGEE

      INTEGER :: IEXT,J,NFCNS,NGRID
      REAL(KIND=8) :: ALPHA,DES,GRID,WT

      COMMON /x3x/ PI2,AD,DEV,X,Y,GRID,DES,WT,ALPHA,IEXT,NFCNS,NGRID
      DIMENSION IEXT(181),AD(181),ALPHA(181),X(181),Y(181)
      DIMENSION DES(1045),GRID(1045),WT(1045)
      REAL(KIND=8) :: AD,DEV,X,Y
      REAL(KIND=8) ::  P,C,D,XF
      REAL(KIND=8) :: PI2
      P = 0.0
      XF = GRID(K)
      XF = COS(PI2*XF)
      D = 0.0
      DO 1 J =1,N
            C = XF-X(J)
            C = AD(J)/C
            D = D+C
            P = P+C*Y(J)
 1     CONTINUE
      OPTGEE = P/D
      RETURN
      END
