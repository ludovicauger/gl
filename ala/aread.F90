SUBROUTINE aread(lunit,nlon,nlat,key,fld)
 
 !
 ! General read interface for a grib/fa/lfi file
 !
 ! Ulf Andrae, 2006, SMHI
 !

 ! Modules

 USE types,            ONLY : gribkey
 USE namelist_control, ONLY : lread_grib,lread_fa,lread_lfi

 IMPLICIT NONE

 ! Input

 INTEGER       :: lunit,nlon,nlat
 TYPE(gribkey) :: key
 REAL          :: fld(nlon,nlat)

 !-----------------------------------------------------

    IF (lread_grib) THEN
       CALL gread(lunit,nlon,nlat,key,fld)
    ELSEIF(lread_fa) THEN
#ifdef ALADIN
       CALL fread(lunit,nlon,nlat,key,fld)
    ELSEIF(lread_lfi) THEN
       CALL lfiread(lunit,nlon,nlat,key,fld)
#endif
    ELSE
       WRITE(6,*)'This should not happen when reading in aread'
       CALL abort
    ENDIF

 RETURN

END SUBROUTINE aread
