

subroutine read_geo_fg_an_netcdf(filename, varname, geo)
  use glkind,    only: jpim,jprb
  use typez,     only: geometry
  use rotations, only: reglambert2
  use netcdf,   only : nf90_open, nf90_close, nf90_nowrite, nf90_inq_dimid, nf90_inquire_dimension, &
                       nf90_global, nf90_get_att
  implicit none

  character(len=*), intent(in) :: varname, filename
  type(geometry), intent(out)  :: geo  
  integer                      :: ncid, lonid, latid, varid
  character(len=30)            :: gridtype
  integer(kind=jpim) :: nlon,nlat,nlev
  integer(kind=jpim) :: center,subcenter,process
  integer(kind=jpim) :: scani_pos,scanj_pos
  ! General
  real(kind=jprb)    :: west,south,east,north
  real(kind=jprb)    :: dlon,dlat
  real(kind=jprb)    :: polat,polon
  real(kind=jprb)    :: lonc,latc
  real(kind=jprb)    :: projlat,projlat2,projlon
  real(kind=jprb)    :: wx, wy, wxc, wyc, wx0, wy0

  ! Open file.
  call check_fg_an(nf90_open(filename, nf90_nowrite, ncid))

  ! Get the varid of the data variable, based on its name.
  call check_fg_an(nf90_inq_dimid(ncid, "x", lonid))
  call check_fg_an(nf90_inquire_dimension(ncid, lonid, len = nlon))
  call check_fg_an(nf90_inq_dimid(ncid, "y", latid))
  call check_fg_an(nf90_inquire_dimension(ncid, latid, len = nlat))
 
  call check_fg_an(nf90_get_att(ncid, nf90_global, "gridtype", gridtype))
  call check_fg_an(nf90_get_att(ncid, nf90_global, "dlon", dlon))
  call check_fg_an(nf90_get_att(ncid, nf90_global, "dlat", dlat))

  ! Need to read projection info from file
  if ( gridtype == "lambert" ) then
    call check_fg_an(nf90_get_att(ncid, nf90_global, "latc", latc))
    call check_fg_an(nf90_get_att(ncid, nf90_global, "lonc", lonc))
    call check_fg_an(nf90_get_att(ncid, nf90_global, "projlon", projlon))
    call check_fg_an(nf90_get_att(ncid, nf90_global, "projlat", projlat))
    call check_fg_an(nf90_get_att(ncid, nf90_global, "projlat2", projlat2))
  else
     call abort()
  endif

  ! Close the file, freeing all resources.
  call check_fg_an( nf90_close(ncid) )

  ! Set geometry
  geo%center     = -1
  geo%subcenter  = -1
  geo%process    = -1
  geo%nlon       = nlon
  geo%nlat       = nlat
  geo%dlon       = dlon
  geo%dlat       = dlat
  geo%nlev       = 0_jpim
  geo%gridtype   = gridtype

  if ( gridtype == "lambert" ) then

    geo%lonc     = lonc
    geo%latc     = latc
    geo%projlon  = projlon
    geo%projlat  = projlat
    geo%projlat2 = projlat2

    ! Find cartessian position of centre point
    call reglambert2(geo%lonc,geo%latc,     &
                     wxc,wyc,               &
                     geo%projlon,           &
                     geo%projlat,           &
                     geo%projlat2,          &
                     1)

    ! Find geographic position of ll corner
    wx0 = wxc - (0.5_jprb * (geo%nlon - 1_jpim) * geo%dlon)
    wy0 = wyc - (0.5_jprb * (geo%nlat - 1_jpim) * geo%dlat)
    ! wx0 = wxc - (0.5_jprb * (geo%nlon) * geo%dlon)
    ! wy0 = wyc - (0.5_jprb * (geo%nlat) * geo%dlat)


    call reglambert2(geo%west,geo%south, &
                     wx0,wy0,            &
                     geo%projlon,        &
                     geo%projlat,        &
                     geo%projlat2,       &
                    -1)

    !write(*,*) geo%west, geo%south

    ! Find geographic position of ur corner
    ! wx = wx0 + (geo%dlon * (geo%nlon - 1_jpim))
    ! wy = wy0 + (geo%dlat * (geo%nlat - 1_jpim))
    wx = wx0 + (geo%dlon * (geo%nlon))
    wy = wy0 + (geo%dlat * (geo%nlat))


    call reglambert2(geo%east,geo%north, &
                     wx,wy,              &
                     geo%projlon,        &
                     geo%projlat,        &
                     geo%projlat2,       &
                    -1)
    !write(*,*) geo%east, geo%north

  endif

  geo%cie     = 0_jpim
  geo%nlon_e  = 0_jpim
  geo%nlat_e  = 0_jpim
  geo%nlon_i  = 0_jpim
  geo%nlat_i  = 0_jpim
  geo%truncx  = 0_jpim
  geo%truncy  = 0_jpim

  call print_geo(geo)


end subroutine read_geo_fg_an_netcdf

subroutine read_fg_an_netcdf(filename, geo, field, varname)
  USE typez,     ONLY : geometry
  use netcdf, only : nf90_nowrite, nf90_open, nf90_close, nf90_inq_varid, nf90_get_var
  implicit none

  type(geometry), intent(in)   :: geo
  real, dimension(geo%nlon, geo%nlat), intent(out) :: field
  character(len=*), intent(in) :: filename
  character(len=*), intent(in) :: varname
  integer :: ncid, varid

  ! Open file.
  call check_fg_an(nf90_open(filename, nf90_nowrite, ncid))

  ! Get the varid of the data variable, based on its name.
  call check_fg_an(nf90_inq_varid(ncid, varname, varid))

  ! Read the data.
  call check_fg_an(nf90_get_var(ncid, varid, field))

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
