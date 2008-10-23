SUBROUTINE general_output(ounit,okey,ofld,otype)
 
 !
 ! Output to GRIB
 !
 ! Ulf Andrae, 2004-2005, SMHI
 !

 ! Modules

 USE types,            ONLY : geometry,gribkey
 USE output_control

 IMPLICIT NONE

 ! Input
 INTEGER,          INTENT(INOUT) :: ounit
 TYPE (gribkey),   INTENT(INOUT) :: okey
 REAL,             INTENT(IN   ) :: ofld(ohead%geo%nlon,ohead%geo%nlat)
 CHARACTER(LEN=*), INTENT(IN)    :: otype

 ! Local

 INTEGER :: i,j,iret
 
 ! ----------------------------------------------------------------

 SELECT CASE(TRIM(otype))

 CASE('GRIB')

    IF ( okey%ppp /= 0 .AND. okey%lwrite ) &
    CALL gwrite(ounit,ohead%geo,okey,ofld)

 CASE DEFAULT
    WRITE(6,*)'This option is not implemented',TRIM(otype)
    CALL abort
 END SELECT

 RETURN

END SUBROUTINE general_output
