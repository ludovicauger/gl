      function rsum(n,x,incx)
      IMPLICIT NONE
      INTEGER :: N, INCX
      REAL(KIND=8) :: x(n*incx), RSUM
      INTEGER :: I, J
      REAL(KIND=8) :: ZSUM
      
      zsum=0.0_8
      i=1
      do j=1,n
        zsum=zsum+x(i)
        i=i+incx
      enddo
      rsum=zsum
      return
      end
