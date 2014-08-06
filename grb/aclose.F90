SUBROUTINE aclose(lunit,file_format,oper,ierr) 

 !
 ! General interface for a grib/fa/lfi file
 !
 ! Ulf Andrae, SMHI 2006
 !

 USE glkind, ONLY: jpim,jprb
 USE namelist_control, ONLY : clear_mem_buf
 USE griblist, ONLY : mem,clear_gribhead
 IMPLICIT NONE

 INTEGER(KIND=jpim),          INTENT(INOUT) :: lunit,ierr
 CHARACTER(LEN=*), INTENT(IN   ) :: file_format,oper

 SELECT CASE(TRIM(oper))

 CASE('WRITE')

    SELECT CASE(TRIM(file_format))
 
    CASE('MEMORY')
    CASE('GRIB')
        CALL pbclose(lunit,ierr)
#ifdef ALADIN
    CASE('FA')
        CALL fairme(ierr,lunit,'keep')
#endif
    CASE DEFAULT
        WRITE(6,*)'This should not happen in aclose'
        CALL abort
    END SELECT

 CASE('READ')

    SELECT CASE(TRIM(file_format))
 
    CASE('MEMORY')
        IF(clear_mem_buf) CALL clear_gribhead(mem)
    CASE('GRIB')
        CALL pbclose(lunit,ierr)
#ifdef ALADIN
    CASE('MUSC_ATM_ASCII')
        CLOSE(lunit)
    CASE('FA')
        CALL fairme(ierr,lunit,'CLOSE')
    CASE('LFI')
        CALL lfifer(ierr,lunit,'CLOSE')
#endif
    CASE DEFAULT
        WRITE(6,*)'This should not happen in aclose'
        CALL abort
    END SELECT

 CASE DEFAULT
        WRITE(6,*)'This should not happen in aclose'
        CALL abort

 END SELECT

 RETURN

END SUBROUTINE aclose
