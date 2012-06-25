      subroutine ncend(ncid)
      use netcdf
      integer, INTENT(IN) :: ncid
!     CLOSE  NETCDF FILES
      icodr=nf90_close(ncid)
      return
      end
