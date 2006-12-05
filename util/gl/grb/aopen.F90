SUBROUTINE aopen(lunit,name)

 !
 ! General interface for a grib/fa/lfi file
 !
 ! Ulf Andrae, SMHI 2006
 !

 USE namelist_control, ONLY : lread_grib,lread_fa,lread_lfi

 IMPLICIT NONE

 INTEGER :: lunit
 CHARACTER(LEN=*) :: name

 IF (lread_grib) THEN
     CALL gropen(lunit,name)
#ifdef ALADIN
  ELSEIF(lread_fa .OR. lread_lfi) THEN
     CALL fa_or_lfi(name,lunit)
#endif
  ELSE
     WRITE(6,*)'This should not happen in aopen'
     CALL abort
  ENDIF
 
 RETURN
END SUBROUTINE aopen
