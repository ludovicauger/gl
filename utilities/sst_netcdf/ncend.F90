      subroutine ncend(ncid)
      use netcdf
      IMPLICIT NONE
      integer, INTENT(IN) :: ncid
      INTEGER :: ICODR
!     CLOSE  NETCDF FILES
      icodr=nf90_close(ncid)
      return
      endsubroutine ncend
