 SUBROUTINE print_allkeys(n,key)

 USE glkind, ONLY : jpim
 USE typez, ONLY : grib_api_key

 IMPLICIT NONE

 INTEGER(KIND=jpim), INTENT(IN   ) :: n 
 TYPE(grib_api_key), INTENT(INOUT) :: key(n)

 INTEGER :: k

 !-------------------------------------------------------------

 DO k=1,n
    CALL print_grib_api_key('',key(k))
 ENDDO 

 WRITE(6,*)

 RETURN

END SUBROUTINE print_allkeys
