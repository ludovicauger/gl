subroutine read_props_netcdf(filename,geo,key)

  use glkind,    only: jpim,jprb
  use typez,     only: geometry,grib_api_key
  use rotations, only: reglambert2
  use netcdf,   only : nf90_open, nf90_close, nf90_nowrite, nf90_inq_dimid, nf90_inquire_dimension, &
                       nf90_global, nf90_get_att,nf90_inq_varid,nf90_get_var
  use nc_stuff, only : check_fg_an

  implicit none

  character(len=*),   intent(in ) :: filename
  type(geometry),     intent(out) :: geo  
  type(grib_api_key), intent(out) :: key  

  ! Local
  integer            :: ncid, lonid, latid,t,date,time,tid
  real(kind=jprb)    :: wx, wy, wxc, wyc, wx0, wy0

  ! Open file.
  call check_fg_an(nf90_open(filename, nf90_nowrite, ncid))

  ! Get date and time info
  call check_fg_an(nf90_inq_varid(ncid, 'time', tid))
  call check_fg_an(nf90_get_var(ncid, tid, t))
  call adddtg(19700101,0,t,key%date,key%time)
  key%time      = key%time / 100
  key%endstep   = 0
  key%startstep = 0

  ! Get the varid of the data variable, based on its name.
  call check_fg_an(nf90_inq_dimid(ncid, "x", lonid))
  call check_fg_an(nf90_inquire_dimension(ncid, lonid, len = geo%nlon))
  call check_fg_an(nf90_inq_dimid(ncid, "y", latid))
  call check_fg_an(nf90_inquire_dimension(ncid, latid, len = geo%nlat))

  geo%nlev = 0
 
  call check_fg_an(nf90_get_att(ncid, nf90_global, "gridtype", geo%gridtype))

  ! Need to read projection info from file
  if ( geo%gridtype == "lambert" ) then
    call check_fg_an(nf90_get_att(ncid, nf90_global, "dlon", geo%dlon))
    call check_fg_an(nf90_get_att(ncid, nf90_global, "dlat", geo%dlat))
    call check_fg_an(nf90_get_att(ncid, nf90_global, "latc", geo%latc))
    call check_fg_an(nf90_get_att(ncid, nf90_global, "lonc", geo%lonc))
    call check_fg_an(nf90_get_att(ncid, nf90_global, "projlon", geo%projlon))
    call check_fg_an(nf90_get_att(ncid, nf90_global, "projlat", geo%projlat))
    call check_fg_an(nf90_get_att(ncid, nf90_global, "projlat2", geo%projlat2))
  else
     call abort()
  endif

  ! Close the file, freeing all resources.
  call check_fg_an( nf90_close(ncid) )

  ! Set geometry
  geo%center     = -1
  geo%subcenter  = -1
  geo%process    = -1

  if ( geo%gridtype == "lambert" ) then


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

    call reglambert2(geo%west,geo%south, &
                     wx0,wy0,            &
                     geo%projlon,        &
                     geo%projlat,        &
                     geo%projlat2,       &
                    -1)

    ! Find geographic position of ur corner
    wx = wx0 + (geo%dlon * (geo%nlon - 1_jpim))
    wy = wy0 + (geo%dlat * (geo%nlat - 1_jpim))


    call reglambert2(geo%east,geo%north, &
                     wx,wy,              &
                     geo%projlon,        &
                     geo%projlat,        &
                     geo%projlat2,       &
                    -1)

  endif

  geo%cie     = 0_jpim
  geo%nlon_e  = 0_jpim
  geo%nlat_e  = 0_jpim
  geo%nlon_i  = 0_jpim
  geo%nlat_i  = 0_jpim
  geo%truncx  = 0_jpim
  geo%truncy  = 0_jpim

end subroutine read_props_netcdf
