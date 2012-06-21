      function rsum(n,x,incx)
      real x(n*incx)
      zsum=0.0
      i=1
      do j=1,n
        zsum=zsum+x(i)
        i=i+incx
      enddo
      rsum=zsum
      return
      end
