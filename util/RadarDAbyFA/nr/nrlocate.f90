	FUNCTION nrlocate(xx,x)
	USE mod_kons, only : jprb, jpim 
	IMPLICIT NONE
	REAL(kind=jprb), DIMENSION(:), INTENT(IN) :: xx
	REAL(kind=jprb), INTENT(IN) :: x
	INTEGER(kind=jpim) :: nrlocate
	INTEGER(kind=jpim) :: n,jl,jm,ju
	LOGICAL :: ascnd
	n=size(xx)
	ascnd = (xx(n) >= xx(1))
	jl=0
	ju=n+1
	do
		if (ju-jl <= 1) exit
		jm=(ju+jl)/2
		if (ascnd .eqv. (x >= xx(jm))) then
			jl=jm
		else
			ju=jm
		end if
	end do
	if ( x == xx(1) ) then
		nrlocate=1
	else
		nrlocate=jl
	end if
	END FUNCTION nrlocate
