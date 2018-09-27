SUBROUTINE aread(fid,nlon,nlat,key,fld)
 
 !
 ! General read interface for a grib/fa/lfi file
 !
 ! Ulf Andrae, 2006, SMHI
 !

 ! Modules

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : grib_api_key
 USE namelist_control, ONLY : input_format
 USE grib_api_list,    ONLY : glist

 IMPLICIT NONE

 ! Input

 INTEGER(KIND=jpim)       :: fid,nlon,nlat
 TYPE(grib_api_key) :: key
 REAL(KIND=jprb)          :: fld(nlon,nlat)

 !-----------------------------------------------------

 SELECT CASE(TRIM(input_format))
    CASE('GRIB','GRIB1','GRIB2')
       CALL gread(fid,nlon,nlat,key,fld)
#ifdef ALADIN
    CASE('FA')
       CALL fread(fid,nlon,nlat,key,fld)
    CASE('LFI')
       CALL lfiread(glist(fid)%unit,fid,nlon,nlat,key,fld)
#endif
    CASE DEFAULT
       WRITE(6,*)'This should not happen when reading in aread'
       CALL abort
 END SELECT 

 RETURN

END SUBROUTINE aread
