	FUNCTION nrsplint(xa,ya,y2a,x)
	USE mod_kons, only : jpim, jprb 
	IMPLICIT NONE
	REAL(kind=jprb), DIMENSION(:), INTENT(IN) :: xa,ya,y2a
	REAL(kind=jprb), INTENT(IN) :: x
	REAL(kind=jprb) :: nrsplint
	INTEGER(kind=jpim) :: khi,klo,n
	REAL(kind=jprb) :: a,b,h

        INTERFACE
        FUNCTION nrlocate(xx,x)
        USE mod_kons, only : jpim, jprb 
        REAL(kind=jprb), DIMENSION(:), INTENT(IN) :: xx
        REAL(kind=jprb), INTENT(IN) :: x
        INTEGER(kind=jpim) :: nrlocate
        END FUNCTION nrlocate
        END INTERFACE

	if ( size(xa) /= size(ya) .or. size(xa) /= size(y2a) ) then
        print*,'nrsplint: size(xa) /= size(ya) .or. size(xa) /= size(y2a) ',size(xa),size(ya),size(y2a)
        call abort
        endif       
        n=size(xa)

	klo=max(min(nrlocate(xa,x),n-1),1)
	khi=klo+1
	h=xa(khi)-xa(klo)
	if (h == 0.0) then
        print*,'bad xa input in nrsplint '
        call abort 
        endif
	a=(xa(khi)-x)/h
	b=(x-xa(klo))/h
	nrsplint=a*ya(klo)+b*ya(khi)+((a**3-a)*y2a(klo)+(b**3-b)*y2a(khi))*(h**2)/6.0_jprb
	END FUNCTION nrsplint 
