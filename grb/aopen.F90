SUBROUTINE aopen(fid,filename)

 !
 ! General interface for a grib/fa/lfi file
 !
 ! Ulf Andrae, SMHI 2006
 !

 USE glkind,           ONLY : jpim
 USE namelist_control, ONLY : input_format

 IMPLICIT NONE

 INTEGER(KIND=jpim) :: fid
 CHARACTER(LEN=*) :: filename

 SELECT CASE(TRIM(input_format))
 CASE('GRIB','GRIB1','GRIB2')
     CALL gropen(fid,filename)
#ifdef ALADIN
 CASE('FA','LFI')
     CALL fa_or_lfi(fid,filename)
#endif
 CASE DEFAULT
     WRITE(6,*)'This should not happen in aopen'
     CALL abort
 END SELECT
 
 RETURN
END SUBROUTINE aopen
