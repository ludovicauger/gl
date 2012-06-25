      subroutine ctonb_1dv (n,u,v)

      implicit none
    
      integer n
      real    u(n),v(n)
c
      integer i
c
      do 1 i=1,n
          v(i)=u(i)
 1    continue
      return
      end
c
c-----------------------------------------------------------------------
c
