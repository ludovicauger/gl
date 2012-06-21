      function sdot(n,x,incx,y,incy)
      real x(n*incx),y(n*incy)
      zdot=0.0
      ix=1
      iy=1
      do j=1,n
        zdot=zdot+x(ix)*y(iy)
        ix=ix+incx
        iy=iy+incy
      enddo
      sdot=zdot
      return
      end
