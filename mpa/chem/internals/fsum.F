!     ######spl
      FUNCTION fsum(n,x)


      IMPLICIT NONE

C input:
      INTEGER n
      REAL x(n)

C function value:
      REAL fsum

C local:
      INTEGER i
C_______________________________________________________________________

      fsum = 0.
      DO 10, i = 1, n
         fsum=fsum+x(i)
   10 CONTINUE
C_______________________________________________________________________

      RETURN
      END
