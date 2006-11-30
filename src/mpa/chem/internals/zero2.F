!     ######spl
      subroutine zero2(x,m,n)


      implicit none
C m,n : dimensions of x, exactly as specified in the calling program
      integer i, j, m, n
      real x(m,n)
      do 1 j = 1, n
         do 2 i = 1, m
            x(i,j) = 0.
 2       continue
 1    continue
      return
      end
