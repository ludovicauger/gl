!****************************************************************************
MODULE NC_STUFF

#if defined(ALADIN) && defined(USE_NETCDF)

 CONTAINS
 
 subroutine check_fg_an(status,ierr)
  use netcdf, only : nf90_noerr, nf90_strerror
  implicit none
  integer, intent (in) :: status
  integer, intent (out), optional :: ierr

  if (present(ierr)) ierr = 0

  if (status /= nf90_noerr) then 
   if (present(ierr)) then
    ierr = -1
   else 
    print *, trim(nf90_strerror(status))
    call abort()
   endif
  endif
  
 end subroutine check_fg_an

#endif

END MODULE NC_STUFF

