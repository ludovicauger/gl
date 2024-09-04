SUBROUTINE ncopen(handle,filename)

  !
  ! Open NetCDF file and build a table of content
  ! Note the not so correct usage of nmiss for holding the varid
  ! to be fixed!
  !
  ! This has only been tested for gridpp output files and does not 
  ! claim to work for any NetCDF file
  !
  ! Ulf Andrae, SMHI, 2022
  !

  USE glkind,    ONLY: jpim,jprb
  USE grib_api_list,    ONLY : glist,lgribprint, init_grib_api_key
  USE typez,     ONLY: geometry,grib_api_key,init_geo
  USE rotations, ONLY: reglambert2
  USE netcdf,   ONLY : nf90_open, nf90_close, nf90_nowrite, nf90_inq_dimid, nf90_inquire_dimension, &
                       nf90_global, nf90_get_att,nf90_inq_varid,nf90_get_var,nf90_inquire, &
                       nf90_inq_varids,nf90_inquire_variable,NF90_MAX_NAME
  USE nc_stuff, ONLY : check_fg_an
  USE namelist_control, ONLY : default_t2v,printlev,maxkey

  IMPLICIT NONE

  INTEGER,            INTENT(INOUT) :: handle
  CHARACTER(LEN=*),   INTENT(IN   ) :: filename

  ! Local
  INTEGER            :: ncid, lonid, latid,t,date,time,tid,i,varlen,vid
  INTEGER ::       nDimensions, nVariables, nAttributes, &
                   unlimitedDimId, formatNum,nvars,ii
  INTEGER, ALLOCATABLE :: varids(:)
  REAL(KIND=jprb)    :: wx, wy, wxc, wyc, wx0, wy0
  TYPE(grib_api_key) :: key
  TYPE(geometry), POINTER :: geo => null()
  CHARACTER(LEN=NF90_MAX_NAME) :: varname

  !----------------------------------

  CALL init_grib_api_key(key)

  ! Open file.
  CALL check_fg_an(nf90_open(filename, nf90_nowrite, ncid))

  ! Allocate header
  IF ( handle <= 0 ) CALL allocate_grib_api_head(handle)
  i = handle
  glist(i)%fname = TRIM(filename)
  glist(i)%unit  = ncid
  WRITE(6,'(1X,2A)')'Open:', TRIM(glist(i)%fname)

  ! Get date and time info
  CALL check_fg_an(nf90_inq_varid(ncid, 'time', tid))
  CALL check_fg_an(nf90_get_var(ncid, tid, t))
  CALL adddtg(19700101,0,t,key%date,key%time)
  key%time      = key%time / 100
  key%endstep   = 0
  key%startstep = 0


  CALL check_fg_an(NF90_INQUIRE(ncid, &
         nDimensions, nVariables, nAttributes, &
         unlimitedDimId, formatNum))

  ALLOCATE(varids(nVariables))
  CALL check_fg_an(nf90_inq_varids(ncid, nvars, varids))
  ii=0

  key%t2v = default_t2v
  key%tri = 0
  key%gv = 1

  DO i=1,nvars
   CALL check_fg_an(nf90_inquire_variable(ncid, varids(i), varname))
   SELECT CASE(TRIM(varname))
    CASE('time','longitude','latitude','x','y')
    CASE('relative_humidity_2m')
      ii = ii + 1 
      key%desc = TRIM(varname)
      key%shortname = 'r'
      key%level     = 2
      key%levtype   = 'heightAboveGround'
      key%nmiss     = varids(i)
      glist(handle)%key(ii) = key
    CASE('air_temperature_2m')
      ii = ii + 1 
      key%desc = TRIM(varname)
      key%shortname = 't'
      key%level     = 2
      key%levtype   = 'heightAboveGround'
      key%nmiss     = varids(i)
      glist(handle)%key(ii) = key
    CASE('surface_snow_thickness')
      ii = ii + 1 
      key%desc = TRIM(varname)
      key%shortname = 'sde'
      key%level     = 0
      key%levtype   = 'heightAboveGround'
      key%nmiss     = varids(i)
      glist(handle)%key(ii) = key
    CASE('altitude')
      ii = ii + 1 
      key%desc = TRIM(varname)
      key%shortname = 'h'
      key%level     = 0
      key%levtype   = 'heightAboveGround'
      key%nmiss     = varids(i)
      glist(handle)%key(ii) = key
    CASE('land_area_fraction')
      ii = ii + 1 
      key%desc = TRIM(varname)
      key%shortname = 'lsm'
      key%level     = 2
      key%levtype   = 'heightAboveGround'
      key%nmiss     = varids(i)
      glist(handle)%key(ii) = key
    CASE('cloud_base')
      ii = ii + 1 
      key%desc = TRIM(varname)
      key%shortname = 'cb'
      key%level     = 0
      key%levtype   = 'entireAtmosphere'
      key%nmiss     = varids(i)
      glist(handle)%key(ii) = key
    CASE DEFAULT
      WRITE(6,*)'Unknown varname:',TRIM(varname)
   END SELECT
  ENDDO
  DEALLOCATE(varids)
  glist(handle)%nkey = ii

  ! Set geometry
  geo => glist(handle)%geo
  CALL init_geo(geo)
  geo%nlev = 0
  geo%arakawa = 'A'

  ! Get the varid of the data variable, based on its name.
  CALL check_fg_an(nf90_inq_dimid(ncid, "x", lonid))
  CALL check_fg_an(nf90_inquire_dimension(ncid, lonid, len = geo%nlon))
  CALL check_fg_an(nf90_inq_dimid(ncid, "y", latid))
  CALL check_fg_an(nf90_inquire_dimension(ncid, latid, len = geo%nlat))
 
  CALL check_fg_an(nf90_get_att(ncid, nf90_global, "gridtype", geo%gridtype))

  ! Need to read projection info from file
  if ( geo%gridtype == "lambert" ) then
    CALL check_fg_an(nf90_get_att(ncid, nf90_global, "dlon", geo%dlon))
    CALL check_fg_an(nf90_get_att(ncid, nf90_global, "dlat", geo%dlat))
    CALL check_fg_an(nf90_get_att(ncid, nf90_global, "latc", geo%latc))
    CALL check_fg_an(nf90_get_att(ncid, nf90_global, "lonc", geo%lonc))
    CALL check_fg_an(nf90_get_att(ncid, nf90_global, "projlon", geo%projlon))
    CALL check_fg_an(nf90_get_att(ncid, nf90_global, "projlat", geo%projlat))
    CALL check_fg_an(nf90_get_att(ncid, nf90_global, "projlat2", geo%projlat2))
  else
     CALL abort()
  endif

  IF ( geo%gridtype == "lambert" ) THEN


    ! Find cartessian position of centre point
    CALL reglambert2(geo%lonc,geo%latc,     &
                     wxc,wyc,               &
                     geo%projlon,           &
                     geo%projlat,           &
                     geo%projlat2,          &
                     1)

    ! Find geographic position of ll corner
    wx0 = wxc - (0.5_jprb * (geo%nlon - 1_jpim) * geo%dlon)
    wy0 = wyc - (0.5_jprb * (geo%nlat - 1_jpim) * geo%dlat)

    CALL reglambert2(geo%west,geo%south, &
                     wx0,wy0,            &
                     geo%projlon,        &
                     geo%projlat,        &
                     geo%projlat2,       &
                    -1)

    ! Find geographic position of ur corner
    wx = wx0 + (geo%dlon * (geo%nlon - 1_jpim))
    wy = wy0 + (geo%dlat * (geo%nlat - 1_jpim))


    CALL reglambert2(geo%east,geo%north, &
                     wx,wy,              &
                     geo%projlon,        &
                     geo%projlat,        &
                     geo%projlat2,       &
                    -1)

  ENDIF

  CALL get_pid(maxkey,0,glist(handle)%nkey,glist(handle)%key,geo)

  IF ( lgribprint ) THEN
    CALL print_toc(handle)
    CALL print_geo(geo)
  ENDIF

  NULLIFY(geo)

  RETURN

END SUBROUTINE ncopen
