SUBROUTINE aopen(lunit,name)

 !
 ! General interface for a grib/fa/lfi file
 !
 ! Ulf Andrae, SMHI 2006
 !

 USE glkind, ONLY: jpim,jprb
 USE namelist_control, ONLY : input_format

 IMPLICIT NONE

 INTEGER(KIND=jpim) :: lunit
 CHARACTER(LEN=*) :: name

 lunit=30

 SELECT CASE(TRIM(input_format))
 CASE('GRIB')
     CALL gropen(lunit,name)
#ifdef ALADIN
 CASE('FA','LFI')
     CALL fa_or_lfi(name,lunit)
#endif
 CASE DEFAULT
     WRITE(6,*)'This should not happen in aopen'
     CALL abort
 END SELECT
 
 RETURN
END SUBROUTINE aopen
