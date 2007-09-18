SUBROUTINE aclose(lunit,ierr) 

 !
 ! General interface for a grib/fa/lfi file
 !
 ! Ulf Andrae, SMHI 2006
 !

 USE namelist_control, ONLY : input_format

 IMPLICIT NONE

 INTEGER :: lunit,ierr

 SELECT CASE(TRIM(input_format))
 
    CASE('GRIB')
        CALL pbclose(lunit,ierr)
#ifdef ALADIN
    CASE('FA')
        CALL fairme(ierr,lunit,'CLOSE')
    CASE('LFI')
        CALL lfifer(ierr,lunit,'CLOSE')
#endif
    CASE DEFAULT
        WRITE(6,*)'This should not happen in aclose'
        CALL abort

 END SELECT
 
 RETURN

END SUBROUTINE aclose
