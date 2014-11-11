      function rsum(n,x,incx)
      USE PARKIND1, ONLY : JPIM, JPRB
      IMPLICIT NONE
      INTEGER(KIND=JPIM) :: N
      INTEGER(KIND=JPIM) :: INCX
      REAL(KIND=JPRB) :: x(n*incx)
      REAL(KIND=JPRB) :: RSUM
      INTEGER(KIND=JPIM) :: I, J
      REAL(KIND=JPRB) :: ZSUM
!
      zsum=0.0_JPRB
      i=1
      do j=1,n
        zsum=zsum+x(i)
        i=i+incx
      enddo
      rsum=zsum
      return
      endfunction rsum
