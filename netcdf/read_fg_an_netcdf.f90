subroutine getnc(geo,fis,t2m,rh2m,mask)

  use glkind,  only: jpim,jprb
  use typez,   only: geometry
  use konstants, only: gravit

  implicit none 

  type(geometry),     intent(in) :: geo
  real(kind=jprb), dimension(geo%nlon, geo%nlat), intent(out) :: fis,t2m,rh2m
  logical        , dimension(geo%nlon, geo%nlat), intent(out) :: mask

  call  read_fg_an_netcdf('an_t2m.nc',geo,fis,'land_area_fraction')
  mask = ( fis > 0.5 )
  call  read_fg_an_netcdf('an_t2m.nc',geo,fis,'altitude')
  fis = fis * gravit
  call  read_fg_an_netcdf('an_t2m.nc',geo,t2m,'air_temperature_2m')
  call  read_fg_an_netcdf('an_rh2m.nc',geo,rh2m,'relative_humidity_2m')
 
  return

end subroutine getnc

subroutine read_fg_an_netcdf(filename, geo, field, varname)
  USE typez,  only : geometry
  use glkind, only: jprb
  use namelist_control, only: rmisval
  use netcdf, only : nf90_nowrite, nf90_open, nf90_close, nf90_inq_varid,  &
                     nf90_get_var,nf90_get_att
  implicit none

  type(geometry), intent(in)   :: geo
  real(kind=jprb), dimension(geo%nlon, geo%nlat), intent(out) :: field
  character(len=*), intent(in) :: filename
  character(len=*), intent(in) :: varname
  integer :: ncid, varid
  real :: misval

  ! Open file.
  call check_fg_an(nf90_open(filename, nf90_nowrite, ncid))

  ! Get the varid of the data variable, based on its name.
  call check_fg_an(nf90_inq_varid(ncid, varname, varid))

  print *,"Read:",TRIM(varname)

  ! Read the data.
  call check_fg_an(nf90_get_var(ncid,varid,field))
  call check_fg_an(nf90_get_att(ncid,varid,'_FillValue',misval))
  where( abs(field-misval)<1.e-6_jprb ) field = rmisval

  ! Close the file, freeing all resources.
  call check_fg_an(nf90_close(ncid))

end subroutine read_fg_an_netcdf

subroutine check_fg_an(status)
  use netcdf, only : nf90_noerr, nf90_strerror
  implicit none
  integer, intent (in) :: status
    
  if (status /= nf90_noerr) then 
    print *, trim(nf90_strerror(status))
    call abort()
  endif
end subroutine check_fg_an
