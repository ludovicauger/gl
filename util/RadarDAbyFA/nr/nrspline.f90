	SUBROUTINE nrspline(x,y,yp1,ypn,y2)

    use mod_kons, only : jpim, jprb 
    use mod_intf, only : nrtridag

    IMPLICIT NONE

    REAL(kind=jprb), DIMENSION(:), INTENT(IN) :: x,y
	REAL(kind=jprb), INTENT(IN) :: yp1,ypn
	REAL(kind=jprb), DIMENSION(:), INTENT(OUT) :: y2
	INTEGER(kind=jpim) :: n
	REAL(kind=jprb), DIMENSION(size(x)) :: a,b,c,r

        if ( size(x) /=size(y) .or. size(x) /= size(y2) ) then
        print*,'nrspline: size(x) /=size(y) .or. size(x) /= size(y2) ',size(x),size(y),size(y2)
        call abort
        endif

    n=size(x) 
    c(1:n-1)=x(2:n)-x(1:n-1)
	r(1:n-1)=6.0_jprb*((y(2:n)-y(1:n-1))/c(1:n-1))
	r(2:n-1)=r(2:n-1)-r(1:n-2)
	a(2:n-1)=c(1:n-2)
	b(2:n-1)=2.0_jprb*(c(2:n-1)+a(2:n-1))
	b(1)=1.0
	b(n)=1.0
	if (yp1 > 0.99e30_jprb) then
		r(1)=0.0
		c(1)=0.0
	else
		r(1)=(3.0_jprb/(x(2)-x(1)))*((y(2)-y(1))/(x(2)-x(1))-yp1)
		c(1)=0.5
	end if
	if (ypn > 0.99e30_jprb) then
		r(n)=0.0
		a(n)=0.0
	else
		r(n)=(-3.0_jprb/(x(n)-x(n-1)))*((y(n)-y(n-1))/(x(n)-x(n-1))-ypn)
		a(n)=0.5
	end if
	call nrtridag(a(2:n),b(1:n),c(1:n-1),r(1:n),y2(1:n))
	END SUBROUTINE nrspline
