C     ###### spl f77
      subroutine sset(n,sa,sx,incx)

      implicit real*8 (a-h,o-z)

      dimension sx(incx,n)

      do 100 i=1,n
         sx(1,i) = sa
100   continue

      return
      end
