!     ######spl
      subroutine zero1(x,m)


      implicit none
      integer i, m
      real x(m)
      do 1 i = 1, m
         x(i) = 0.
 1    continue
      return
      end
