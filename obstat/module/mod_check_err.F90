MODULE mod_check_err
!-------------------------------------------------------------------------------
PUBLIC check_err
!-------------------------------------------------------------------------------
CONTAINS
!-------------------------------------------------------------------------------
! Subroutine for errors
!-------------------------------------------------------------------------------
SUBROUTINE check_err(iret)
  INTEGER iret ! error flag
  INCLUDE 'netcdf.inc'
  IF (iret .ne. NF_NOERR) then
    print *, nf_strerror(iret)
    ierr=1
    CALL EXIT(1)
  ENDIF
RETURN
END SUBROUTINE check_err
!-------------------------------------------------------------------------------
END MODULE mod_check_err
