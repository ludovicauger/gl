SUBROUTINE general_output(ounit,okey,ofld,otype)
 
 !
 ! Output to GRIB
 !
 ! Ulf Andrae, 2004-2005, SMHI
 !

 ! Modules

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key
 USE namelist_control, ONLY : lmisval,rmisval
 USE output_control

 IMPLICIT NONE

 ! Input
 INTEGER(KIND=jpim), INTENT(INOUT) :: ounit
 TYPE (grib_api_key),     INTENT(INOUT) :: okey
 REAL(KIND=jprb),    INTENT(IN   ) :: ofld(ohead%geo%nlon,ohead%geo%nlat)
 CHARACTER(LEN=*),   INTENT(IN)    :: otype

 ! ----------------------------------------------------------------

 SELECT CASE(TRIM(otype))

 CASE('GRIB')

    IF ( okey%shortname /= '#' .AND. okey%lwrite ) THEN
       
       IF ( .NOT. lmisval ) THEN
          ! Turn on bitmap if necessary
          lmisval = ( ANY(ABS(ofld-rmisval)<1.e-6_jprb))
       ENDIF
!      CALL gwrite(ounit,ohead%geo,okey,ofld)
       ounit = -666

    ENDIF

 CASE DEFAULT
    WRITE(6,*)'This option is not implemented',TRIM(otype)
    CALL abort
 END SELECT

 RETURN

END SUBROUTINE general_output
