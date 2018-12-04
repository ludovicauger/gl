	SUBROUTINE nrtidag_ser(a,b,c,r,u)
    USE mod_kons, only : jprb, jpim 
    IMPLICIT NONE
    REAL(kind=jprb), DIMENSION(:), INTENT(IN) :: a,b,c,r
    REAL(kind=jprb), DIMENSION(:), INTENT(OUT) :: u
    REAL(kind=jprb), DIMENSION(size(b)) :: gam
    INTEGER(kind=jpim) :: n,j
    REAL(kind=jprb) :: bet

    if ( size(a)+1 /= size(b) .or. size(a)+1 /= size(c)+1 .or. size(a)+1 /= size(r) .or. size(a)+1 /= size(u) ) then
    print*,'nrtidag_ser: wrong array dimensions ',size(a),size(b),size(c),size(r),size(u)
    call abort
    endif

    n=size(a)+1
    bet=b(1)
    if (bet == 0.0) then
    print*,'tridag_ser: Error at code stage 1'
    call abort
    endif

    u(1)=r(1)/bet
    do j=2,n
           gam(j)=c(j-1)/bet
           bet=b(j)-a(j-1)*gam(j)
           if (bet == 0.0) then
           print*,'tridag_ser: Error at code stage 2'
           call abort
           endif
           u(j)=(r(j)-a(j-1)*u(j-1))/bet
    end do
    do j=n-1,1,-1
    u(j)=u(j)-gam(j+1)*u(j+1)
    end do
    END SUBROUTINE nrtidag_ser

        RECURSIVE SUBROUTINE nrtridag(a,b,c,r,u)
	    USE mod_kons, only : jprb, jpim 
        IMPLICIT NONE
        REAL(kind=jprb), DIMENSION(:), INTENT(IN) :: a,b,c,r
        REAL(kind=jprb), DIMENSION(:), INTENT(OUT) :: u

        INTEGER(kind=jpim), PARAMETER :: NPAR_TRIDAG=4
        INTEGER(kind=jpim) :: n,n2,nm,nx
        REAL(kind=jprb), DIMENSION(size(b)/2) :: y,q,piva
        REAL(kind=jprb), DIMENSION(size(b)/2-1) :: x,z
        REAL(kind=jprb), DIMENSION(size(a)/2) :: pivc

        INTERFACE
        SUBROUTINE nrtidag_ser(a,b,c,r,u)
        USE mod_kons, only : jprb 
        REAL(kind=jprb), DIMENSION(:), INTENT(IN) :: a,b,c,r
        REAL(kind=jprb), DIMENSION(:), INTENT(OUT) :: u
        END SUBROUTINE nrtidag_ser
        END INTERFACE


        if ( size(a)+1 /= size(b) .or. size(a)+1 /= size(c)+1 .or. size(a)+1 /= size(r) .or. size(a)+1 /= size(u) ) then
        print*,'nrtridag: wrong array dimensions'
        call abort
        endif

        n=size(a)+1

	if (n < NPAR_TRIDAG) then
		call nrtidag_ser(a,b,c,r,u)
	else
		if (maxval(abs(b(1:n))) == 0.0) then
		print*,'nrtridag: possible singular matrix'
        call abort
        endif

		n2=size(y)
		nm=size(pivc)
		nx=size(x)
		piva = a(1:n-1:2)/b(1:n-1:2)
		pivc = c(2:n-1:2)/b(3:n:2)
		y(1:nm) = b(2:n-1:2)-piva(1:nm)*c(1:n-2:2)-pivc*a(2:n-1:2)
		q(1:nm) = r(2:n-1:2)-piva(1:nm)*r(1:n-2:2)-pivc*r(3:n:2)
		if (nm < n2) then
			y(n2) = b(n)-piva(n2)*c(n-1)
			q(n2) = r(n)-piva(n2)*r(n-1)
		end if
		x = -piva(2:n2)*a(2:n-2:2)
		z = -pivc(1:nx)*c(3:n-1:2)
		call nrtridag(x,y,z,q,u(2:n:2))
		u(1) = (r(1)-c(1)*u(2))/b(1)
		u(3:n-1:2) = (r(3:n-1:2)-a(2:n-2:2)*u(2:n-2:2) &
			-c(3:n-1:2)*u(4:n:2))/b(3:n-1:2)
		if ( nm == n2) u(n)=(r(n)-a(n-1)*u(n-1))/b(n)
	end if
	END SUBROUTINE nrtridag
