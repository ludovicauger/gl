      function rdot(n,x,incx,y,incy)
      IMPLICIT NONE
      INTEGER :: N,INCX,INCY
      REAL(KIND=8) :: x(n*incx),y(n*incy),RDOT
      INTEGER :: IX,IY,J
      REAL(KIND=8) :: ZDOT
      zdot=0.0_8
      ix=1
      iy=1
      do j=1,n
        zdot=zdot+x(ix)*y(iy)
        ix=ix+incx
        iy=iy+incy
      enddo
      rdot=zdot
      return
      end
