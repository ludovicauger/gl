SUBROUTINE print_vlev(nlev,a,b)

 USE glkind,           ONLY : jpim,jprb

 IMPLICIT NONE

 INTEGER(KIND=jpim), INTENT(IN) :: nlev
 REAL(KIND=jprb)   , INTENT(IN) :: a(nlev),b(nlev)

 INTEGER(KIND=jpim) :: i

 IF ( (b(nlev) - 1.0_jprb) < 1.e-6 ) THEN
    WRITE(6,*)'Vertical half levels'
 ELSE
    WRITE(6,*)'Vertical full levels'
 ENDIF

 DO i=1,nlev
    WRITE(6,*)i,a(i),b(i)
 ENDDO

 WRITE(6,*)'-------------'

END SUBROUTINE print_vlev
