      FUNCTION OPTGEE(K,N)
!
      USE PARKIND1 , ONLY : JPIM, JPRB
!
      IMPLICIT NONE
!
      INTEGER(KIND=JPIM) :: K
      INTEGER(KIND=JPIM) :: N
      REAL(KIND=JPRB) :: OPTGEE
!
      INTEGER(KIND=JPIM) :: IEXT(181)
      INTEGER(KIND=JPIM) :: J,NFCNS,NGRID
      REAL(KIND=JPRB) :: ALPHA(181)
      REAL(KIND=JPRB) :: DES(1045)
      REAL(KIND=JPRB) :: GRID(1045)
      REAL(KIND=JPRB) :: WT(1045)
!
      COMMON /X3X/ PI2,AD,DEV,X,Y,GRID,DES,WT,ALPHA,IEXT,NFCNS,NGRID
      REAL(KIND=JPRB) :: AD(181)
      REAL(KIND=JPRB) :: DEV
      REAL(KIND=JPRB) :: X(181)
      REAL(KIND=JPRB) :: Y(181)
      REAL(KIND=JPRB) ::  P,C,D,XF
      REAL(KIND=JPRB) :: PI2
      P = 0.0_JPRB
      XF = GRID(K)
      XF = COS(PI2*XF)
      D = 0.0_JPRB
      DO 1 J =1,N
            C = XF-X(J)
            C = AD(J)/C
            D = D+C
            P = P+C*Y(J)
 1     CONTINUE
      OPTGEE = P/D
      RETURN
      ENDFUNCTION OPTGEE
