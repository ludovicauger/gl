SUBROUTINE zint(nlon,nlat,nlev,zw,zi,nz,xin,xout)

 IMPLICIT NONE

 INTEGER, INTENT( IN) :: nlon,nlat,nlev,nz,    &
                          zi(nlon,nlat,nz)
 REAL,    INTENT( IN) ::  zw(nlon,nlat,nz),    &
                         xin(nlon,nlat,nlev)

 REAL,    INTENT(OUT) :: xout(nlon,nlat,nz)

 ! Local

 INTEGER :: i,j,k,l
 REAL    :: w

 !-------------------------------------------------

 xout = -9999.

 DO l=1,nz
 DO j=1,nlat
 DO i=1,nlon

    IF ( zi(i,j,l) == -1 ) CYCLE

    k = zi(i,j,l)
    w = zw(i,j,l)
    IF ( k == nlev ) THEN
       xout(i,j,l) = xin(i,j,k) 
    ELSE
       xout(i,j,l) = xin(i,j,k) * w + xin(i,j,k+1) * (1.-w)
    ENDIF

 ENDDO
 ENDDO
 ENDDO

 RETURN

END SUBROUTINE zint
