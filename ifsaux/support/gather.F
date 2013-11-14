      SUBROUTINE GATHER(N,A,B,IND)

      IMPLICIT NONE
      INTEGER      :: N, IND(N)
      INTEGER      :: I
      REAL(KIND=8) :: A(N),B(*)
!
!  GATHER - Gathers a vector from a source vector
!
      DO 100 I=1,N
      A(I)=B(IND(I))
 100  CONTINUE

      END
