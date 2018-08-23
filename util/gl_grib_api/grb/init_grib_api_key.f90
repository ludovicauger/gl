SUBROUTINE init_grib_api_key(n,key)

 USE glkind, ONLY : jpim,jprb
 USE typez, ONLY : grib_api_key

 IMPLICIT NONE
 
 INTEGER,            INTENT(IN   ) :: n
 TYPE(grib_api_key), INTENT(INOUT) :: key(n)

 INTEGER :: i

 !--------------------------------------------------

 DO i=1,n
 
  key(i) = grib_api_key('#','#','#','#','#', &
                        '#','#',             &
                        -1,-1,-1,-1,-1,      &
                        -1,-1,-1,-1,-1,      &
                        -1,-1,-1,-1, 0,      &
                        -1,0,0,              &
                        0._jprb,0._jprb,     &
                        0._jprb,0._jprb,     &
                        .TRUE.,.FALSE.)

 ENDDO

 RETURN

END SUBROUTINE init_grib_api_key
