SUBROUTINE get_pid(maxkey,nrkey,npkey,key,geo)

 !
 ! Get the pid for a set of GRIB parameters
 ! Ulf Andrae, SMHI, 2013
 !

 USE glkind,           ONLY : jpim
 USE typez,            ONLY : geometry,grib_api_key
 USE grib_api, ONLY : grib_success, grib_get,grib_new_from_samples, &
                      grib_set,grib_release

 IMPLICIT NONE 

 INTEGER(KIND=jpim), INTENT(IN   ) :: maxkey,nrkey,npkey
 TYPE(grib_api_key), INTENT(INOUT) :: key(maxkey)
 TYPE(geometry),     INTENT(IN)    :: geo

 ! Local

 INTEGER(KIND=jpim) :: ierr,i,gid

 !---------------------------------------------------

 ! Clone a GRIB1 message from a suitable example
 CALL grib_new_from_samples(gid,'GRIB1')
 CALL grib_set(gid,'centre',geo%center)

 DO i=nrkey+1,nrkey+npkey

   IF ( key(i)%shortname == '#' .OR. &
        key(i)%gv > 1           .OR. &
        key(i)%pid /= -1       ) CYCLE

   ! Set parameters important for the shortname
   CALL grib_set(gid,'table2Version' ,key(i)%t2v       )
   CALL grib_set(gid,'level'         ,key(i)%level     )
   CALL grib_set(gid,'typeOfLevel'   ,key(i)%levtype   )
   CALL grib_set(gid,'shortName'     ,key(i)%shortname,ierr )
   IF ( ierr /= 0 ) THEN
    WRITE(6,*)'FAIL',ierr
    CALL abort
   ENDIF

   ! Get the pid
   CALL grib_get(gid,'indicatorOfParameter',key(i)%pid,ierr )

   IF ( ierr /= grib_success ) key(i)%pid = -1

 ENDDO

 CALL grib_release(gid)

END SUBROUTINE get_pid
