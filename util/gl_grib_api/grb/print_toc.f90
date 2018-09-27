 SUBROUTINE print_toc(gid)

 USE glkind,           ONLY : jpim
 USE grib_api_list,    ONLY : glist,print_grib_api_key

 IMPLICIT NONE

 INTEGER, INTENT(IN) :: gid   ! GRIB header ID

 INTEGER(KIND=jpim) :: k

 !-------------------------------------------------------------

 WRITE(6,*)'Number of records in file:',glist(gid)%nkey
 WRITE(6,*)

 DO k=1,glist(gid)%nkey
    CALL print_grib_api_key('',glist(gid)%key(k))
 ENDDO 

 WRITE(6,*)

 RETURN

END SUBROUTINE print_toc
