      subroutine euclid_1dv (n,x,y,ps)
      
      implicit none
    
      integer n
      real    x(1),y(1)
      double precision ps
c
      integer i
c
      ps=0.d0
      do 10 i=1,n
   10 ps=ps+dble(x(i))*dble(y(i))
      return
      end
