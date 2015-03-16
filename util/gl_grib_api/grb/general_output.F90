SUBROUTINE general_output(oid,okey,ofld,otype)
 
 !
 ! Output to GRIB
 !
 ! Ulf Andrae, 2004-2005, SMHI
 !

 ! Modules

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key
 USE namelist_control, ONLY : lmisval,rmisval,stepUnits
 USE output_control
 USE grib_api

 IMPLICIT NONE

 REAL(KIND=jprb), PARAMETER :: gmisval = -9999._JPRB

 ! Input
 INTEGER(KIND=jpim), INTENT(INOUT) :: oid
 TYPE (grib_api_key),     INTENT(INOUT) :: okey
 REAL(KIND=jprb),    INTENT(IN   ) :: ofld(glist(oid)%geo%nlon*glist(oid)%geo%nlat)
 CHARACTER(LEN=*),   INTENT(IN)    :: otype


 LOGICAL, SAVE :: call_prep = .TRUE.
 INTEGER, SAVE :: gid
 REAL(KIND=jprb)    :: tmp(glist(oid)%geo%nlon*glist(oid)%geo%nlat)
 TYPE(grib_api_key) :: key

 ! ----------------------------------------------------------------

 SELECT CASE(TRIM(otype))

  CASE('GRIB')

   IF ( (okey%shortname /= '#' .AND.      &
         okey%pid        > 0 ) .AND.      &
         okey%lwrite         ) THEN

    WRITE(6,*)'WRITE',okey%faname,okey%shortname,gid,call_prep

    key = okey

    IF ( call_prep ) THEN

      !
      ! Set all constant variables for this file
      !

      key%t2v       = okey%t2v

      CALL grib_new_from_samples(gid,'GRIB1')
      CALL prep_grib1(gid,key,glist(oid)%geo)
      call_prep = .FALSE.

    ENDIF

    IF ( key%shortname /= 'unknown' .AND. &
         key%shortname /= '#'       ) CALL grib_set(gid,'shortName'  ,key%shortname)
    IF ( key%pid       /= -1 )        CALL grib_set(gid,'indicatorOfParameter',key%pid)

    CALL grib_set(gid,'typeOfLevel'         ,key%levtype  )
    CALL grib_set(gid,'level'               ,key%level    )

    CALL grib_set(gid,'dataDate'            ,key%date     )
    CALL grib_set(gid,'dataTime'            ,key%time     )
    CALL grib_set(gid,'timeRangeIndicator'  ,key%tri      )
    CALL grib_set(gid,'stepUnits'           ,stepUnits      )
    CALL grib_set(gid,'startStep'           ,key%startstep)
    CALL grib_set(gid,'endStep'             ,key%endstep  )
    CALL grib_set(gid,'bitsPerValue'        ,key%nbit     )

    ! Set bitmap on/off
    tmp(:) = ofld(:)
    IF ( ANY(ABS(ofld(:)-rmisval)<1.e-6_jprb)) THEN
      WHERE ( ABS(ofld(:)-rmisval)<1.e-6_jprb) & 
      tmp(:) = gmisval
      CALL grib_set(gid,'missingValue',gmisval)
      CALL grib_set(gid,'bitmapPresent',1)
    ELSE
      CALL grib_set(gid,'bitmapPresent',0)
    ENDIF

    ! Set the data
    CALL grib_set(gid,'values',ofld)

    CALL print_grib_api_key('WRITE: ',key)
    CALL grib_write(gid,glist(oid)%unit)

   ENDIF

  CASE DEFAULT

   WRITE(6,*)'This option is not implemented',TRIM(otype)
   CALL abort

 END SELECT

 RETURN

END SUBROUTINE general_output
