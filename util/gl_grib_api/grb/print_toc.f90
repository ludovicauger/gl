 SUBROUTINE print_toc(gid)

 USE grib_api_list

 IMPLICIT NONE

 INTEGER, INTENT(IN) :: gid   ! GRIB header ID

 INTEGER :: k

 !-------------------------------------------------------------

 WRITE(6,*)'Number of records in file:',glist(gid)%nkey
 WRITE(6,*)

 DO k=1,glist(gid)%nkey
    CALL print_grib_api_key('',glist(gid)%key(k))
 ENDDO 

 WRITE(6,*)

 RETURN

END SUBROUTINE print_toc
