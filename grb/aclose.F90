SUBROUTINE aclose(lunit,ierr) 

 !
 ! General interface for a grib/fa/lfi file
 !
 ! Ulf Andrae, SMHI 2006
 !

 USE namelist_control, ONLY : lread_grib,lread_fa,lread_lfi

 IMPLICIT NONE

 INTEGER :: lunit,ierr

 IF (lread_grib) THEN
     CALL pbclose(lunit,ierr)
#ifdef ALADIN
  ELSEIF(lread_fa) THEN
     CALL fairme(ierr,lunit,'CLOSE')
  ELSEIF(lread_lfi) THEN
     CALL lfifer(ierr,lunit,'CLOSE')
#endif
  ELSE
     WRITE(6,*)'This should not happen in aclose'
     CALL abort
  ENDIF
 
 RETURN
END SUBROUTINE aclose
