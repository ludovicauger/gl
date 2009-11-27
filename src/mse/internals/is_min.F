C     ###### spl f77
      function is_min(n,sx,incx)

      implicit real*8 (a-h,o-z)

      dimension sx(incx,n)

      is_min=1
      do 100 i=1,n
         if(sx(1,i).lt.sx(1,is_min))is_min=i
 100  continue

      return
      end
