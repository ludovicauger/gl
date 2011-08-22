#ifdef NOTYETFIXED
SUBROUTINE zint(nlon,nlat,nlev,zw,zi,nz,xin,xout)

 USE glkind, ONLY: jpim,jprb
 IMPLICIT NONE

 INTEGER(KIND=jpim), INTENT( IN) :: nlon,nlat,nlev,nz,    &
                          zi(nlon,nlat,nz)
 REAL(KIND=jprb),    INTENT( IN) ::  zw(nlon,nlat,nz),    &
                         xin(nlon,nlat,nlev)

 REAL(KIND=jprb),    INTENT(OUT) :: xout(nlon,nlat,nz)

 ! Local

 INTEGER(KIND=jpim) :: i,j,k,l
 REAL(KIND=jprb)    :: w

 !-------------------------------------------------

 xout = -9999._jprb

 DO l=1,nz
 DO j=1,nlat
 DO i=1,nlon

    IF ( zi(i,j,l) == -1 ) CYCLE

    k = zi(i,j,l)
    w = zw(i,j,l)
    IF ( k == nlev ) THEN
       xout(i,j,l) = xin(i,j,k) 
    ELSE
       xout(i,j,l) = xin(i,j,k) * w + xin(i,j,k+1) * (1._jprb-w)
    ENDIF

 ENDDO
 ENDDO
 ENDDO

 RETURN

END SUBROUTINE zint
#endif
