      function rdot(n,x,incx,y,incy)
      USE PARKIND1, ONLY : JPIM, JPRB
      IMPLICIT NONE
      INTEGER(KIND=JPIM) :: N
      INTEGER(KIND=JPIM) :: INCX
      INTEGER(KIND=JPIM) :: INCY
      REAL(KIND=JPRB) :: x(n*incx)
      REAL(KIND=JPRB) :: y(n*incy)
      REAL(KIND=JPRB) :: RDOT
      INTEGER :: IX,IY,J
      REAL(KIND=JPRB) :: ZDOT
      zdot=0.0_JPRB
      ix=1
      iy=1
      do j=1,n
        zdot=zdot+x(ix)*y(iy)
        ix=ix+incx
        iy=iy+incy
      enddo
      rdot=zdot
      return
      endfunction rdot
