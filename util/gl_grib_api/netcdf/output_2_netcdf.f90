SUBROUTINE output_2_netcdf(inkey,         &
                           nreadkey,      &
                           outfile,       &
                           allfld)
 
 !
 ! Output to NETCDF
 !
 ! David Lindstedt, 2011, SMHI
 !

 ! Modules
 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key,trans,nctrans
 USE namelist_control, ONLY : readkey,outgeo,printlev,   &
                              rmisval,imisval,out_int,   &
                              start_date,end_date,       &
                              luse_full_name
 !USE grib_api_list,       I#ONLY  : print_gribkey
 USE interpol,         ONLY : lat,lon,setup_interpol,clear_interpol
 USE fa_and_grib,      ONLY : find_grb,find_nc
 USE netcdf, ONLY : nf90_char,nf90_clobber,nf90_double, &
     nf90_max_var_dims,nf90_real,nf90_unlimited, &
     nf90_close,nf90_create,nf90_def_dim,nf90_def_var,nf90_enddef, &
     nf90_inq_varid,nf90_inquire_dimension,nf90_inquire_variable, &
     nf90_open,nf90_put_att,nf90_put_var,nf90_write

 IMPLICIT NONE

 ! Input
 TYPE (grib_api_key),INTENT(INOUT) :: inkey
 INTEGER(KIND=jpim), INTENT(IN   ) :: nreadkey
 CHARACTER(LEN=*),   INTENT(INOUT) :: outfile
 REAL(KIND=jprb),    INTENT(IN   ) :: allfld(outgeo%nlon,outgeo%nlat,nreadkey)

 ! Local
 LOGICAL                           :: lbitmap,outfile_exists,leapflag
 INTEGER(KIND=jpim)                :: i,j
 CHARACTER(len=30)                 :: proj_type
 REAL(KIND=jprb)                   :: proj_lat1
 REAL(KIND=jprb)                   :: proj_lonc
 REAL(KIND=jprb)                   :: proj_latc
 DOUBLE PRECISION                  :: day_fraction,fld_time
 INTEGER(KIND=jpim)                :: newdate,newtime,valid_time,valid_date,step
 INTEGER(KIND=jpim)                :: start_time
 INTEGER(KIND=jpim)                :: end_time
 INTEGER(KIND=jpim)                :: difftime
 CHARACTER(len=6)                  :: strtmp
 INTEGER(KIND=jpim),external       :: difdtg

 TYPE(nctrans) :: t
 TYPE(trans)   :: tt

 ! netcdf
 INTEGER(KIND=jpim)                :: ncid

 ! Dimensions
 INTEGER(KIND=jpim), PARAMETER     :: NDIMS = 3
 INTEGER(KIND=jpim)                :: NLATS
 INTEGER(KIND=jpim)                :: NLONS
 INTEGER(KIND=jpim), PARAMETER     :: NVERT = 4
 CHARACTER(len=*),   PARAMETER     :: X_NAME = "x"
 CHARACTER(len=*),   PARAMETER     :: Y_NAME = "y"
 CHARACTER(len=*),   PARAMETER     :: REC_NAME = "time" 
 CHARACTER(len=*),   PARAMETER     :: VERT_NAME = "vertices" 
 INTEGER(KIND=jpim)                :: y_dimid, x_dimid, rec_dimid, vert_dimid

 ! The start and count arrays will tell the netCDF library where to
 ! write our data.
 INTEGER(KIND=jpim)                :: start(NDIMS), count(NDIMS)
 REAL(kind=jprb)                   :: lon_bnds(NVERT,outgeo%nlon,outgeo%nlat)
 REAL(kind=jprb)                   :: lat_bnds(NVERT,outgeo%nlon,outgeo%nlat)

 
 ! The program variables lat,lon (from setup_interpol) hold the 
 ! latitudes and longitudes. x and y hold the size of the resp. dim.
 REAL(KIND=jprb)                   :: y(outgeo%nlat)
 REAL(KIND=jprb)                   :: x(outgeo%nlon)
 INTEGER(KIND=jpim)                :: x_varid,y_varid,rec_varid

 ! netCDF varibles
 CHARACTER(len=*),   PARAMETER     :: LON_NAME  = "lon"
 CHARACTER(len=*),   PARAMETER     :: LAT_NAME  = "lat" 
 CHARACTER(len=*),   PARAMETER     :: PROJ_NAME = "Lambert_Conformal"
 CHARACTER(len=*),   PARAMETER     :: LONBNDS_NAME = "lon_bnds"
 CHARACTER(len=*),   PARAMETER     :: LATBNDS_NAME = "lat_bnds"
 CHARACTER(len=20)                 :: fld_name
 INTEGER(KIND=jpim)                :: lon_varid
 INTEGER(KIND=jpim)                :: lat_varid
 INTEGER(KIND=jpim)                :: fld_varid
 INTEGER(KIND=jpim)                :: lonbnds_varid, latbnds_varid
 INTEGER(KIND=jpim)                :: proj_varid
 INTEGER(KIND=jpim)                :: dimids(NDIMS)
 INTEGER(KIND=jpim),DIMENSION(2)   :: xy_dimids
 INTEGER(KIND=jpim),DIMENSION(NF90_MAX_VAR_DIMS) :: rec_dimids
 INTEGER(KIND=jpim),DIMENSION(3)   :: bnd_dimids
 INTEGER(KIND=jpim)                :: times
 INTEGER(KIND=jpim)                :: num_times


 ! Units
 CHARACTER(len = *), PARAMETER     :: UNITS = "units"
 CHARACTER(len = *), PARAMETER     :: LAT_UNITS = "degrees_north"
 CHARACTER(len = *), PARAMETER     :: LON_UNITS = "degrees_east"
 CHARACTER(len = *), PARAMETER     :: X_UNITS = "m"
 CHARACTER(len = *), PARAMETER     :: Y_UNITS = "m"
! CHARACTER(len = *), PARAMETER     :: REC_UNITS = "YYYYMMDD.frac of day"
 CHARACTER(len = 20)               :: fld_units
 CHARACTER(len =100)               :: fld_sname, fld_lname
 CHARACTER(len = 20)               :: fld_coord
 CHARACTER(len = 20)               :: fld_grid

 ! Attributes
 CHARACTER(len = *), PARAMETER     :: MAP  = "grid_mapping_name"
 CHARACTER(len = *), PARAMETER     :: GRID  = "grid_mapping"
 CHARACTER(len = *), PARAMETER     :: PAR1 = "standard_parallel"
 CHARACTER(len = *), PARAMETER     :: LONC = "longitude_of_central_meridian"
 CHARACTER(len = *), PARAMETER     :: LATC = "latitude_of_projection_origin"
! CHARACTER(len = *), PARAMETER     :: DESCR = "description"
 CHARACTER(len = *), PARAMETER     :: COORD = "coordinates"
 CHARACTER(len = *), PARAMETER     :: SNAME = "standard_name"
 CHARACTER(len = *), PARAMETER     :: LNAME = "long_name"
 CHARACTER(len = *), PARAMETER     :: BNDS = "bounds"
 CHARACTER(len = *), PARAMETER     :: AXISTYPE = "_CoordinateAxisType"
 CHARACTER(len = *), PARAMETER     :: LAT_STANDARD_NAME = "latitude"
 CHARACTER(len = *), PARAMETER     :: LAT_LONG_NAME = "latitude"
 CHARACTER(len = *), PARAMETER     :: LON_STANDARD_NAME = "longitude"
 CHARACTER(len = *), PARAMETER     :: LON_LONG_NAME = "longitude"
 CHARACTER(len = *), PARAMETER     :: LON_AXISTYPE = "Lon"
 CHARACTER(len = *), PARAMETER     :: LAT_AXISTYPE = "Lat"
 CHARACTER(len = *), PARAMETER     :: X_LNAME = "x coordinate of projection"
 CHARACTER(len = *), PARAMETER     :: X_SNAME = "projection_x_coordinate"
 CHARACTER(len = *), PARAMETER     :: Y_LNAME = "y coordinate of projection"
 CHARACTER(len = *), PARAMETER     :: Y_SNAME = "projection_y_coordinate"

 ! Program variables
 REAL(KIND=jprb), DIMENSION(:,:,:), ALLOCATABLE  :: fld_out

 ! ----------------------------------------------------------------

 lbitmap        = .FALSE.
 outfile_exists = .FALSE.
 leapflag       = .FALSE. 

 ! Setup interpolation to get lat/lon field                                                           
 CALL setup_interpol(outgeo,outgeo)

 ! calculates 4 vertices for every gridpoint
 CALL bounds(outgeo,lon_bnds,lat_bnds)

 ! Dimension values
 NLONS = outgeo%nlon
 NLATS = outgeo%nlat
 
 IF ( inkey%date /=-1 ) THEN
    ! make a reference to date according to YYYYMMDD
    valid_date = inkey%date
    valid_time = inkey%time
    step = inkey%endstep * 3600

    ! calculate newdate, step is added to valid_date
    CALL adddtg(valid_date,valid_time,step,newdate,newtime)   
     
    ! fraction of day
    day_fraction = mod(inkey%endstep,24) / 24.0
    fld_time = newdate + day_fraction

    start_time = 0
    end_time = 0
          
    ! calculate difference in start to end of forecast  
    ! start_date and end_date are defined in namelist
    IF ( start_date /= -1 .AND. end_date /= -1 ) THEN
      difftime = difdtg(start_date,start_time,end_date,end_time)    
    ELSE
      difftime = 0
    ENDIF

    ! nr of out_ints in current month +1 is for 0000-file
    times = ( difftime/(3600 * out_int)) +1
    IF ( times < 0 ) THEN
        WRITE(6,*)'Error in namelist, number of outputs are negative'
        RETURN 
    ENDIF
 ENDIF

 ! Field variables to hold the data we will write out.
 ALLOCATE(fld_out(NLONS,NLATS,times))

 ! calculates a vector x,y that contains lon, lat in meters
 i=0
 j=0
 
 DO i = 1, NLONS
   x(i) = outgeo%dlon * (i-1)
 END DO
 DO j = 1, NLATS
   y(j) = outgeo%dlat * (j-1)
 END DO

! write(6,*)'DEBUG projection: ',outgeo%gridtype
! write(6,*)'DEBUG latc: ',outgeo%latc
! write(6,*)'DEBUG projlon: ',outgeo%projlon


 ! Projection attributes
 SELECT CASE ( outgeo%gridtype ) 
 CASE('mercator')
   ! Mercator
   proj_type = "Mercator"
   proj_latc = outgeo%latc
   proj_lonc = outgeo%lonc
   proj_lat1 = outgeo%projlat
   fld_grid  = "Mercator"
 CASE('lambert')
   ! lambert conformal
   proj_type = "lambert_conformal_conic"
   proj_latc = outgeo%latc
   proj_lonc = outgeo%lonc
   proj_lat1 = outgeo%projlat
   fld_grid  = "Lambert_Conformal"
 END SELECT

 fld_coord = "lon lat"

 DO j=1,nreadkey

   IF ( .NOT. readkey(j)%lwrite ) CYCLE

   IF ( readkey(j)%faname == '#' ) THEN
     CALL find_grb(readkey(j),tt,1)
     IF ( tt%full_name == '#' ) THEN
       CALL print_grib_api_key('No translation for',readkey(j))
     ELSE
       readkey(j)%faname = tt%full_name
     ENDIF
   ENDIF

   IF (luse_full_name) THEN
     IF ( readkey(j)%faname == '#' ) THEN
       WRITE(6,*)'No FA name to be used for NETCDF conversion'
       CYCLE
     ENDIF
     fld_name  = readkey(j)%faname
     fld_units = '-'
     fld_sname = '-'
     fld_lname = '-'
   ELSE
     CALL find_nc(readkey(j)%faname,t)
     IF ( t%ncname == '#' ) THEN
       CALL print_grib_api_key('No NETCDF conversion for:',readkey(j))
       CYCLE
     ENDIF
     fld_name  = t%ncname
   ENDIF

   fld_units  = t%unit
   fld_sname  = t%s_name
   fld_lname  = t%l_name

   ! outfile name
   IF ( inkey%date > 1 ) THEN
     WRITE(strtmp,'(i4,i2.2)')inkey%date/10000,MOD(inkey%date/100,100)
   ELSE
     strtmp =''
   ENDIF
 

   IF ( t%lev_type == 'P' .OR. t%lev_type == 'H') THEN
       outfile = trim(fld_name) // "_" // trim(t%lev_type) // t%full_name(2:6) //  "_" // TRIM(strtmp) // ".nc"
   ELSE IF ( t%lev_type == 'S') THEN
       outfile = trim(fld_name) // "_" // trim(t%lev_type) // t%full_name(2:4) //  "_" // TRIM(strtmp) // ".nc"
   ELSE IF ( t%full_name(1:2) == 'X0' ) THEN
       ! Patch fields
       outfile = trim(fld_name) // "_P" // trim(t%full_name(3:4)) // "_" // TRIM(strtmp) // ".nc"
   ELSE
       outfile = trim(fld_name) // "_" // TRIM(strtmp) // ".nc"
   ENDIF

   IF ( ALL(readkey(1:nreadkey)%pos == -1 )) THEN
      WRITE(6,*)'No fields found, no output file written'
      RETURN
   ENDIF

   !Assign values
   fld_out(:,:,1) = allfld(:,:,j) 

   ! Check for file existens
   INQUIRE(FILE=outfile, EXIST=outfile_exists)

   IF (outfile_exists) THEN        
      ! Add values in existing file
      CALL check( nf90_open( outfile, nf90_write, ncid) )
      CALL check( nf90_inq_varid(ncid, "time", rec_varid) )
      CALL check( nf90_inquire_variable(ncid, rec_varid, dimids = rec_dimids ) )
      CALL check( nf90_inquire_dimension(ncid, rec_dimids(1), len = num_times) )
      CALL check( nf90_put_var(ncid, rec_varid, fld_time, start=(/ num_times+1 /)) ) 
      CALL check( nf90_inq_varid(ncid, fld_name, fld_varid) )
      IF (printlev > 0 ) WRITE(6,*)'Writing to:',TRIM(outfile)
      CALL check( nf90_put_var(ncid, fld_varid, fld_out, start=(/ 1,1,num_times+1 /), count=(/ NLONS,NLATS,1 /)) )    
   ELSE
      ! Create new netcdf file
      WRITE(6,*)'OUTFILE',outfile
      CALL check( nf90_create( outfile, nf90_clobber, ncid) )

      !define dimensions
      CALL check( nf90_def_dim(ncid, Y_NAME, NLATS, y_dimid) )
      CALL check( nf90_def_dim(ncid, X_NAME, NLONS, x_dimid) )
      CALL check( nf90_def_dim(ncid, REC_NAME, NF90_UNLIMITED, rec_dimid) )
      CALL check( nf90_def_dim(ncid, VERT_NAME, NVERT, vert_dimid) )

      ! Define the coordinate variables
      CALL check( nf90_def_var(ncid, Y_NAME, NF90_REAL, y_dimid, y_varid) )
      CALL check( nf90_def_var(ncid, X_NAME, NF90_REAL, x_dimid, x_varid) )

      ! Assign attributes to coordinate variables.                           
      CALL check( nf90_put_att(ncid, y_varid, UNITS, Y_UNITS) )
      CALL check( nf90_put_att(ncid, y_varid, LNAME, Y_LNAME) )
      CALL check( nf90_put_att(ncid, y_varid, SNAME, Y_SNAME) )
      CALL check( nf90_put_att(ncid, x_varid, UNITS, X_UNITS) )
      CALL check( nf90_put_att(ncid, x_varid, LNAME, X_LNAME) )
      CALL check( nf90_put_att(ncid, x_varid, SNAME, X_SNAME) ) 

      ! The dimids array is used to pass the dimids of the dimensions of           
      ! the netCDF variables.
      xy_dimids  = (/ x_dimid, y_dimid /)
      dimids     = (/ x_dimid, y_dimid, rec_dimid /)
      bnd_dimids = (/ vert_dimid, x_dimid, y_dimid /)

      ! Define the netCDF variables
      CALL check( nf90_def_var(ncid, LON_NAME,  NF90_REAL,    xy_dimids,  lon_varid) )
      CALL check( nf90_def_var(ncid, LAT_NAME,  NF90_REAL,    xy_dimids,  lat_varid) ) 
      CALL check( nf90_def_var(ncid, REC_NAME,  NF90_DOUBLE,  rec_dimid,  rec_varid) )
      CALL check( nf90_def_var(ncid, PROJ_NAME, NF90_CHAR,    proj_varid) )
      CALL check( nf90_def_var(ncid, LONBNDS_NAME, NF90_REAL, bnd_dimids, lonbnds_varid) )
      CALL check( nf90_def_var(ncid, LATBNDS_NAME, NF90_REAL, bnd_dimids, latbnds_varid) )
      CALL check( nf90_def_var(ncid, fld_name,  NF90_REAL,    dimids,     fld_varid) )

      ! Assign attributes to the netCDF variables.   
      CALL check( nf90_put_att(ncid, fld_varid,  UNITS, fld_units) )
      CALL check( nf90_put_att(ncid, fld_varid,  SNAME, fld_sname) )
      CALL check( nf90_put_att(ncid, fld_varid,  LNAME, fld_lname) )
      CALL check( nf90_put_att(ncid, fld_varid,  COORD, fld_coord) )
      CALL check( nf90_put_att(ncid, fld_varid,  GRID,  fld_grid) )
      call check( nf90_put_att(ncid, fld_varid,  "_FillValue", 1.0E20_4 ) )

      CALL check( nf90_put_att(ncid, lon_varid,  LNAME, LON_LONG_NAME) )
      CALL check( nf90_put_att(ncid, lon_varid,  UNITS, LON_UNITS) )
      CALL check( nf90_put_att(ncid, lon_varid,  SNAME, LON_STANDARD_NAME) )
      CALL check( nf90_put_att(ncid, lon_varid,  AXISTYPE, LON_AXISTYPE) )
      CALL check( nf90_put_att(ncid, lon_varid,  BNDS, LONBNDS_NAME) )
      CALL check( nf90_put_att(ncid, lat_varid,  LNAME, LAT_LONG_NAME) )
      CALL check( nf90_put_att(ncid, lat_varid,  UNITS, LAT_UNITS) )
      CALL check( nf90_put_att(ncid, lat_varid,  SNAME, LAT_STANDARD_NAME) )
      CALL check( nf90_put_att(ncid, lat_varid,  AXISTYPE, LAT_AXISTYPE) )
      CALL check( nf90_put_att(ncid, lat_varid,  BNDS, LATBNDS_NAME) )
      CALL check( nf90_put_att(ncid, lonbnds_varid,  UNITS, LON_UNITS) )
      CALL check( nf90_put_att(ncid, latbnds_varid,  UNITS, LAT_UNITS) )
      CALL check( nf90_put_att(ncid, proj_varid, MAP,   proj_type) )
      CALL check( nf90_put_att(ncid, proj_varid, PAR1,  proj_lat1) )
      CALL check( nf90_put_att(ncid, proj_varid, LONC,  proj_lonc) )
      CALL check( nf90_put_att(ncid, proj_varid, LATC,  proj_latc) )

      ! End define mode.                                                           
      CALL check( nf90_enddef(ncid) )

      ! These settings tell netcdf to write one timestep of data. 
      start = (/ 1, 1, 1 /)
      count = (/ NLONS, NLATS, 1/)

      ! Write the coordinate variable data. This will put the latitudes            
      ! and longitudes of our data grid into the netCDF file.                      
      CALL check( nf90_put_var(ncid, lat_varid, lat, start=start, count=count) )
      CALL check( nf90_put_var(ncid, lon_varid, lon, start=start, count=count) )
      CALL check( nf90_put_var(ncid, y_varid, y) )
      CALL check( nf90_put_var(ncid, x_varid, x) )
      CALL check( nf90_put_var(ncid, lonbnds_varid, lon_bnds ) )
      CALL check( nf90_put_var(ncid, latbnds_varid, lat_bnds ) )
      CALL check( nf90_put_var(ncid, rec_varid, fld_time) )

      IF (printlev > 0 ) WRITE(6,*)'Writing to:',TRIM(outfile)

      !
      ! Check if we have any missing data
      !

      ! IF ( ANY(ABS(allfld(:,:,j)-rmisval)<1.e-6_jprb)) THEN
      !    lbitmap = .TRUE.
      !    WRITE(6,*)'Bitmap is on and missing data set to',rmisval
      !    EXIT
      ! ENDIF

      !Write field to file
      CALL check( nf90_put_var(ncid, fld_varid, fld_out, start=start, count=count) )
   ENDIF

   ! Close the File
   CALL check( nf90_close(ncid) )
ENDDO

 ! Deallocate memory
 CALL clear_interpol()
 DEALLOCATE(fld_out)

CONTAINS

 SUBROUTINE check(status)
  use netcdf, only : nf90_noerr,nf90_strerror
  implicit none

  integer, intent ( in) :: status

  if(status /= nf90_noerr) then
     WRITE(6,*)TRIM(nf90_strerror(status))
     CALL FLUSH(6)
     call abort 
  end if
 END SUBROUTINE check

END SUBROUTINE output_2_netcdf
