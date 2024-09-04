SUBROUTINE aclose(fid,file_format,oper,ierr) 

 !
 ! General interface for a grib/fa/lfi file
 !
 ! Ulf Andrae, SMHI 2006
 !

 USE glkind,           ONLY : jpim
 USE grib_api_list,    ONLY : glist,clear_grib_api_head
 USE grib_api, ONLY : grib_close_file,grib_index_release
#ifdef USE_NETCDF
 USE nc_stuff, ONLY : check_fg_an
 USE netcdf, ONLY : nf90_close
#endif

 IMPLICIT NONE

 INTEGER(KIND=jpim), INTENT(INOUT) :: fid,ierr
 CHARACTER(LEN=*),   INTENT(IN   ) :: file_format,oper

 SELECT CASE(TRIM(oper))

 CASE('WRITE')

    SELECT CASE(TRIM(file_format))
 
    CASE('MEMORY')
    CASE('GRIB','GRIB1','GRIB2')
        CALL grib_close_file(glist(fid)%unit,ierr)
#ifdef USE_NETCDF
    CASE('NC')
        CALL check_fg_an(nf90_close(glist(fid)%unit))
#endif
#ifdef ALADIN
    CASE('FA')
        CALL fairme(ierr,glist(fid)%unit,'keep')
#endif
    CASE DEFAULT
        WRITE(6,*)'This should not happen in aclose '//TRIM(oper)//' '//TRIM(file_format)
        CALL abort
    END SELECT

 CASE('READ')

    SELECT CASE(TRIM(file_format))
 
    CASE('MEMORY')
#ifdef USE_NETCDF
    CASE('NC')
        CALL check_fg_an(nf90_close(glist(fid)%unit))
#endif
    CASE('GRIB','GRIB1','GRIB2')
       CALL grib_close_file(glist(fid)%unit,ierr)
       CALL grib_index_release(glist(fid)%idx)
#ifdef ALADIN
    CASE('MUSC_ATM_ASCII')
        CLOSE(glist(fid)%unit)
    CASE('FA')
        CALL fairme(ierr,glist(fid)%unit,'CLOSE')
    CASE('LFI')
        CALL lfifer(ierr,glist(fid)%unit,'CLOSE')
#endif
    CASE DEFAULT
        WRITE(6,*)'This should not happen in aclose '//TRIM(oper)//' '//TRIM(file_format)
        CALL abort
    END SELECT

 CASE DEFAULT
        WRITE(6,*)'This should not happen in aclose '//TRIM(oper)//' '//TRIM(file_format)
        CALL abort

 END SELECT

 RETURN

END SUBROUTINE aclose
