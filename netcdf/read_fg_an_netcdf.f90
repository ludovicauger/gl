subroutine getnc(geo,fis,t2m,rh2m,sd,mask)

  use glkind,  only: jpim,jprb
  use typez,   only: geometry
  use konstants, only: gravit
  use nc_stuff, only : check_fg_an

  implicit none 

  type(geometry),     intent(in) :: geo
  real(kind=jprb), dimension(geo%nlon, geo%nlat), intent(out) :: fis,t2m,rh2m,sd
  logical        , dimension(geo%nlon, geo%nlat), intent(out) :: mask

  call  read_fg_an_netcdf('an_t2m.nc',geo,fis,'land_area_fraction',.TRUE.)
  mask = ( fis > 0.5 )
  call  read_fg_an_netcdf('an_t2m.nc',geo,fis,'altitude',.TRUE.)
  fis = fis * gravit
  call  read_fg_an_netcdf('an_t2m.nc',geo,t2m,'air_temperature_2m',.TRUE.)
  call  read_fg_an_netcdf('an_rh2m.nc',geo,rh2m,'relative_humidity_2m',.TRUE.)
  call  read_fg_an_netcdf('an_sd.nc',geo,sd,'surface_snow_thickness',.FALSE.)
 
  return

end subroutine getnc

subroutine read_fg_an_netcdf(filename, geo, field, varname,demand)
  USE typez,  only : geometry
  use glkind, only: jprb
  use namelist_control, only: rmisval
  use netcdf, only : nf90_nowrite, nf90_open, nf90_close, nf90_inq_varid,  &
                     nf90_get_var,nf90_get_att
  use nc_stuff, only : check_fg_an

  implicit none

  type(geometry), intent(in)   :: geo
  real(kind=jprb), dimension(geo%nlon, geo%nlat), intent(out) :: field
  character(len=*), intent(in) :: filename
  character(len=*), intent(in) :: varname
  logical, intent(in) :: demand
  integer :: ncid, varid,ierr
  real :: misval

  ! Open file.
  if ( demand ) then
    call check_fg_an(nf90_open(filename, nf90_nowrite, ncid))
  else
    call check_fg_an(nf90_open(filename, nf90_nowrite, ncid),ierr)
    if ( ierr /= 0 ) then
      write(6,*)'WARNING: Could not open ',TRIM(filename)
      field = rmisval
      return
    endif
  endif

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
