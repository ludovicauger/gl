SUBROUTINE get_shortname(gid,key)

 !
 ! Get the shortname for a set of GRIB parameters
 ! Ulf Andrae, SMHI, 2013
 !

 USE glkind,           ONLY : jpim
 USE typez,            ONLY : grib_api_key
 USE grib_api, ONLY : grib_success,grib_get,grib_set

 IMPLICIT NONE 

 INTEGER(KIND=jpim), INTENT(IN   ) :: gid
 TYPE(grib_api_key), INTENT(INOUT) :: key

 ! Local

 INTEGER(KIND=jpim) :: ierr

 !---------------------------------------------------

 ! Set parameters important for the shortname
 IF ( key%pid > 0 ) THEN
   CALL grib_get(gid,'editionNumber'       ,key%gv      )
   IF ( key%gv /= 1 ) THEN
    WRITE(6,*)'This grib message is not in GRIB1, abort'
    CALL abort
   ENDIF
   CALL grib_set(gid,'table2Version'       ,key%t2v     )
   CALL grib_set(gid,'indicatorOfParameter',key%pid     )
   CALL grib_set(gid,'level'               ,key%level   )
   CALL grib_set(gid,'typeOfLevel'         ,key%levtype )
   CALL grib_set(gid,'timeRangeIndicator'  ,key%tri     )

   ! Get the shortname
   CALL grib_get(gid,'shortName',key%shortname,ierr)

   IF ( ierr /= grib_success .OR. &
        TRIM(key%shortname) == 'unknown' ) &
      key%shortname = '#'

   ! Get unit and description at the same time
   CALL grib_get(gid,'units',key%unit)
   CALL grib_get(gid,'name',key%desc)
 ELSE
   key%shortname = '#'
   key%unit = '#'
   key%desc = '#'
 ENDIF

END SUBROUTINE get_shortname
