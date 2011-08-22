SUBROUTINE aread(lunit,nlon,nlat,key,fld)
 
 !
 ! General read interface for a grib/fa/lfi file
 !
 ! Ulf Andrae, 2006, SMHI
 !

 ! Modules

 USE glkind, ONLY: jpim,jprb
 USE typez,            ONLY : grib_api_key
 USE namelist_control, ONLY : input_format

 IMPLICIT NONE

 ! Input

 INTEGER(KIND=jpim)       :: lunit,nlon,nlat
 TYPE(grib_api_key) :: key
 REAL(KIND=jprb)          :: fld(nlon,nlat)

 !-----------------------------------------------------

 SELECT CASE(TRIM(input_format))
    CASE('GRIB')
       CALL gread(lunit,nlon,nlat,key,fld)
#ifdef ALADIN
    CASE('FA')
       CALL fread(lunit,nlon,nlat,key,fld)
    CASE('LFI')
       CALL lfiread(lunit,nlon,nlat,key,fld)
#endif
    CASE DEFAULT
       WRITE(6,*)'This should not happen when reading in aread'
       CALL abort
 END SELECT 

 RETURN

END SUBROUTINE aread
