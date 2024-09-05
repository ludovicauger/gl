SUBROUTINE output_2_netcdf(fid,inkey,     &
                           nreadkey,      &
                           outfile,       &
                           allfld)

 !------------------------------------------------------------------------------
 !
 ! Output to NETCDF
 !
 ! David Lindstedt, 2011, SMHI
 !
 !------------------------------------------------------------------------------
 ! Modifications
 !    Feb 2017: Bert van Ulft, KNMI
 !            : Many changes to make conversion more CF compliant
 !            : and more flexible
 !------------------------------------------------------------------------------
 ! Modules
 !------------------------------------------------------------------------------
 USE glkind,               ONLY : jpim, jpib, jprm, jprb
 USE typez,                ONLY : grib_api_key, nctrans, netcdf_att_type
 USE namelist_control,     ONLY : infile, readkey, outgeo, printlev,    &
                                  lcheck_misval, rmisval,               &
                                  lacc2flux, lmergelevs,                &
                                  lclimate_fields, lvertices, lhistory, &
                                  ikindnc,                              &
                                  ref_date, ref_hour, ctimeis,          &
                                  csep, cdatefname, cfiden, cfreq,      &
                                  chm_rev, cdomain, cexperiment,        &
                                  cinstitute, chostmod,                 &
                                  luse_full_name,                       &
                                  outkey,                               &
                                  plevlist, hlevlist,                   &
                                  nplevlist, nhlevlist, maxl,           &
                                  user_nctrans
 USE grib_api_list,        ONLY : print_grib_api_key, glist
 USE interpol,             ONLY : lat, lon,                             &
                                  setup_interpol, clear_interpol,       &
                                  done_setup
 USE netcdf
 USE fa_and_grib
 USE cadre,                ONLY : issurfex

 !------------------------------------------------------------------------------
 ! Options
 !------------------------------------------------------------------------------
 IMPLICIT NONE

 !------------------------------------------------------------------------------
 ! Dummy variables
 !------------------------------------------------------------------------------
 INTEGER(KIND=jpim), INTENT(INOUT) :: fid
 TYPE (grib_api_key),INTENT(INOUT) :: inkey
 INTEGER(KIND=jpim), INTENT(IN   ) :: nreadkey
 CHARACTER(LEN=*),   INTENT(INOUT) :: outfile
 REAL(KIND=jprb),    INTENT(IN   ) :: allfld(outgeo%nlon, outgeo%nlat, nreadkey)

 !------------------------------------------------------------------------------
 ! Local variables
 !------------------------------------------------------------------------------
 CHARACTER(LEN=*),   PARAMETER     :: MYNAME    = "output_2_netcdf"             ! name of routine/function

 ! Netcdf and grib translation types
 TYPE(nctrans)                     :: t
 TYPE(trans)                       :: tt

 ! Netcdf
 INTEGER(KIND=jpim)                :: ncid
 INTEGER(KIND=jpim)                :: nshuffle, ndeflate, ndeflate_level        ! compression variables for netcdf 4

 ! Dimensions
 INTEGER(KIND=jpim)                :: ndims
 INTEGER(KIND=jpim)                :: nlats
 INTEGER(KIND=jpim)                :: nlons
 INTEGER(KIND=jpim)                :: nz                                        ! number of levels in the vertical (model levels or height)
 INTEGER(KIND=jpim), PARAMETER     :: NBND      = 2                             ! number of time bounds, must be 2 otherwise parts of time_bnds code will not work
 INTEGER(KIND=jpim), PARAMETER     :: NVERT     = 4                             ! number of vertices (corner points)
 CHARACTER(LEN=*),   PARAMETER     :: X_NAME    = "x"
 CHARACTER(LEN=*),   PARAMETER     :: Y_NAME    = "y"
 CHARACTER(LEN=*),   PARAMETER     :: MLEV_NAME = "lev"                         ! full model levels
 CHARACTER(LEN=*),   PARAMETER     :: PLEV_NAME = "plev"                        ! pressure levels
 CHARACTER(LEN=*),   PARAMETER     :: HLEV_NAME = "height"                      ! height levels
 CHARACTER(LEN=*),   PARAMETER     :: REC_NAME  = "time"                        ! record dimension
 CHARACTER(LEN=*),   PARAMETER     :: BND_NAME  = "bnds"                        ! time bounds
 CHARACTER(LEN=*),   PARAMETER     :: VERT_NAME = "nv"                          ! vertices
 CHARACTER(LEN=NF90_MAX_NAME)      :: z_name                                    ! name of vertical dimension and variable
 INTEGER(KIND=jpim)                :: y_dimid   , x_dimid   , z_dimid   , &     ! dimension ids
                                   &  rec_dimid , vert_dimid, bnd_dimid
 INTEGER(KIND=jpim)                :: xy_dimids(2)
 INTEGER(KIND=jpim)                :: llbnd_dimids(3)                           ! dimensions for lat/lon bounds
 INTEGER(KIND=jpim)                :: dimids(NF90_MAX_VAR_DIMS)

 ! The start and count arrays will tell the netCDF library where to write our data.
 INTEGER(KIND=jpim)                :: start(NF90_MAX_VAR_DIMS)
 INTEGER(KIND=jpim)                :: count(NF90_MAX_VAR_DIMS)
 REAL(KIND=jprb)                   :: lon_bnds(NVERT, outgeo%nlon, outgeo%nlat)
 REAL(KIND=jprb)                   :: lat_bnds(NVERT, outgeo%nlon, outgeo%nlat)

 ! The program variables lat,lon (from setup_interpol) hold the
 ! latitudes and longitudes. x and y hold the size of the resp. dim.
 REAL(KIND=jprb)                   :: y(outgeo%nlat)
 REAL(KIND=jprb)                   :: x(outgeo%nlon)
 INTEGER(KIND=jpim)                :: x_varid, y_varid, z_varid, rec_varid

 ! NetCDF variables
 CHARACTER(LEN=*),   PARAMETER     :: LON_NAME     = "lon"
 CHARACTER(LEN=*),   PARAMETER     :: LAT_NAME     = "lat"
 CHARACTER(LEN=*),   PARAMETER     :: LONBNDS_NAME = "lon_bnds"
 CHARACTER(LEN=*),   PARAMETER     :: LATBNDS_NAME = "lat_bnds"
 CHARACTER(LEN=*),   PARAMETER     :: RECBNDS_NAME = "time_bnds"
 CHARACTER(LEN=NF90_MAX_NAME)      :: fld_name
 CHARACTER(LEN=NF90_MAX_NAME)      :: fld_grid                                  ! grid mapping / projection name, also of corresponding variable
 INTEGER(KIND=jpim)                :: lon_varid, lat_varid
 INTEGER(KIND=jpim)                :: fld_varid
 INTEGER(KIND=jpim)                :: lonbnds_varid, latbnds_varid
 INTEGER(KIND=jpim)                :: recbnds_varid
 INTEGER(KIND=jpim)                :: proj_varid
 INTEGER(KIND=jpim)                :: num_times

 ! Attribute names
 CHARACTER(LEN = *), PARAMETER     :: GRID         = "grid_mapping"
 CHARACTER(LEN = *), PARAMETER     :: COORD        = "coordinates"
 CHARACTER(LEN = *), PARAMETER     :: SNAME        = "standard_name"
 CHARACTER(LEN = *), PARAMETER     :: LNAME        = "long_name"
 CHARACTER(LEN = *), PARAMETER     :: FANAME       = "FA_name"
 CHARACTER(LEN = *), PARAMETER     :: UNITS        = "units"
 CHARACTER(LEN = *), PARAMETER     :: BNDS         = "bounds"
 CHARACTER(LEN = *), PARAMETER     :: AXIS         = "axis"
 CHARACTER(LEN = *), PARAMETER     :: AXISTYPE     = "_CoordinateAxisType"
 CHARACTER(LEN = *), PARAMETER     :: CALENDAR     = "calendar"
 CHARACTER(LEN = *), PARAMETER     :: FILL         = "_FillValue"
 CHARACTER(LEN = *), PARAMETER     :: MISS         = "missing_value"
 CHARACTER(LEN = *), PARAMETER     :: UVRELTOGRID  = "uvRelativeToGrid"
 CHARACTER(LEN = *), PARAMETER     :: POSITIVE     = "positive"
 CHARACTER(LEN = *), PARAMETER     :: CELLM        = "cell_methods"

 ! Units
 CHARACTER(LEN = *), PARAMETER     :: LAT_UNITS    = "degrees_north"
 CHARACTER(LEN = *), PARAMETER     :: LON_UNITS    = "degrees_east"
 CHARACTER(LEN = *), PARAMETER     :: X_UNITS      = "m"
 CHARACTER(LEN = *), PARAMETER     :: Y_UNITS      = "m"
 CHARACTER(LEN = *), PARAMETER     :: PLEV_UNITS   = "Pa"
 CHARACTER(LEN = *), PARAMETER     :: HGHT_UNITS   = "m"
 CHARACTER(LEN =100)               :: rec_units

 ! Attribute values
 CHARACTER(LEN = *), PARAMETER     :: REC_SNAME    = "time"
 CHARACTER(LEN = *), PARAMETER     :: REC_LNAME    = "Time"
 CHARACTER(LEN = *), PARAMETER     :: REC_AXISTYPE = "Time"
 CHARACTER(LEN = *), PARAMETER     :: LAT_SNAME    = "latitude"
 CHARACTER(LEN = *), PARAMETER     :: LAT_LNAME    = "Latitude"
 CHARACTER(LEN = *), PARAMETER     :: LAT_AXISTYPE = "Lat"
 CHARACTER(LEN = *), PARAMETER     :: LON_SNAME    = "longitude"
 CHARACTER(LEN = *), PARAMETER     :: LON_LNAME    = "Longitude"
 CHARACTER(LEN = *), PARAMETER     :: LON_AXISTYPE = "Lon"
 CHARACTER(LEN = *), PARAMETER     :: X_LNAME      = "X Coordinate Of Projection"
 CHARACTER(LEN = *), PARAMETER     :: X_SNAME      = "projection_x_coordinate"
 CHARACTER(LEN = *), PARAMETER     :: X_AXIS       = "X"
 CHARACTER(LEN = *), PARAMETER     :: Y_LNAME      = "Y Coordinate Of Projection"
 CHARACTER(LEN = *), PARAMETER     :: Y_SNAME      = "projection_y_coordinate"
 CHARACTER(LEN = *), PARAMETER     :: Y_AXIS       = "Y"
 CHARACTER(LEN = *), PARAMETER     :: PLEV_SNAME   = "air_pressure"
 CHARACTER(LEN = *), PARAMETER     :: PLEV_LNAME   = "Pressure Level"
 CHARACTER(LEN = *), PARAMETER     :: PLEV_AXISTYPE= "Pressure"
 CHARACTER(LEN = *), PARAMETER     :: HGHT_SNAME   = "height"
 CHARACTER(LEN = *), PARAMETER     :: HGHT_LNAME   = "Height"
 CHARACTER(LEN = *), PARAMETER     :: HGHT_AXISTYPE= "Height"
 CHARACTER(LEN = *), PARAMETER     :: Z_AXIS       = "Z"
 CHARACTER(LEN = *), PARAMETER     :: GRIBPAR      = "par"
 CHARACTER(LEN = *), PARAMETER     :: GRIBLVT      = "lvt"
 CHARACTER(LEN = *), PARAMETER     :: GRIBLEV      = "lev"
 CHARACTER(LEN = *), PARAMETER     :: GRIBTRI      = "tri"
 CHARACTER(LEN = *), PARAMETER     :: CELLM_POINT  = "time: point"
 CHARACTER(LEN = *), PARAMETER     :: CELLM_MAX    = "time: maximum"
 CHARACTER(LEN = *), PARAMETER     :: CELLM_MIN    = "time: minimum"
 CHARACTER(LEN = *), PARAMETER     :: CELLM_MEAN   = "time: mean"
 CHARACTER(LEN = *), PARAMETER     :: CELLM_SUM    = "time: sum"
 CHARACTER(LEN =  32)              :: calendar_name
 CHARACTER(LEN =  32)              :: fld_coord

 ! Projection attributes
 INTEGER(KIND=jpim), PARAMETER     :: MXPROJATTS   = 8                          ! maximum number of global attributes
 INTEGER(KIND=jpim)                :: nprojatts                                 ! actual number of projection attributes
 TYPE(netcdf_att_type)             :: projatts(MXPROJATTS)                      ! projection attributes

 ! Global attributes, history treated separately because it can be very long
 INTEGER(KIND=jpim), PARAMETER     :: NGLATT       = 10                         ! number of global attributes
 INTEGER(KIND=jpim)                :: histlen                                   ! length of history global attribute in file
 CHARACTER(LEN = *), PARAMETER     :: HISTNAME     = "history"                  ! name of history attribute
 CHARACTER(LEN = 1000000)          :: cglatthist                                ! history global attribute
 TYPE(netcdf_att_type)             :: globatts(NGLATT)                          ! global  attributes

 ! Variables values
 INTEGER(KIND=jpim), PARAMETER     :: MXTIMES      = 100000                     ! maximum number of time steps we expect
 INTEGER(KIND=jpim)                :: in_date, in_hms                           ! date (YYYYMMDD) and time (HHMMSS) from file (or set by namelist)
 DOUBLE PRECISION                  :: f0_time, ff_time, fld_time                ! time (days since reference) at start (F0), end of interval (FF) and the one actually used as time variable
 DOUBLE PRECISION                  :: file_times(MXTIMES)                       ! time values currently in file (days since reference)
 DOUBLE PRECISION                  :: file_recbnds(NBND)                        ! time bounds in file for current time step
 REAL(KIND=jprb)                   :: z_vals(maxl)                              ! values of levels (e.g. height)
 REAL(KIND=jprb), ALLOCATABLE      :: fld_out(:,:)

 ! Functions that are called
 LOGICAL                           :: lget_flux_props                           ! to derive new netcdf names and units for flux fields from accumulated fields
 LOGICAL                           :: lget_proj_atts                            ! to derive projection attributes for outgeo
 INTEGER(KIND=jpib)                :: difdtg                                    ! to calculate difference between 2 DTGs in seconds
 CHARACTER(LEN =  24)              :: fdate                                     ! to get date

 ! Remaining local variables
 TYPE(nctrans)                     :: wrtnct                                    ! copy of nctrans t, or user_nctrans (if available)
 TYPE (grib_api_key)               :: wrtkey                                    ! copy of readkey, which can be modified before writing
 TYPE (grib_api_key)               :: timekey                                   ! Use namelist outkey time settings if it is set.
 LOGICAL                           :: lok                                       ! did the routine complete successfully?
 LOGICAL                           :: lbitmap, outfile_exists
 LOGICAL                           :: ltime_exists
 LOGICAL                           :: lrecbnds                                  ! time bounds required for this field
 LOGICAL                           :: ldoa2f                                    ! calculate flux from accumulated field for the present field
 LOGICAL                           :: lrestmiss                                 ! restore missing values after calculations
 LOGICAL                           :: lnew_zvar, lnew_recbnds                   ! has vertical, time_bounds variable been added in this loop cycle
 LOGICAL                           :: ltestbed                                  ! is this a HARMONIE testbed run?
 INTEGER(KIND=jpib)                :: ref2in                                    ! number of seconds between reference DTG (from namelist) and file DTG (inkey)
 INTEGER(KIND=jpim)                :: j, jkey, jtim, jz                         ! counters
 INTEGER(KIND=jpim)                :: iatt                                      ! to read attribrute
 INTEGER(KIND=jpim)                :: ierr                                      ! error flag
 INTEGER(KIND=jpim)                :: f0_step, ff_step, fld_step                ! step in seconds calculated from F0, FF and the one actually used as time variable
 INTEGER(KIND=jpim)                :: ff_min_f0                                 ! interval between F0 and and FF, or 1 if they are equal
 INTEGER(KIND=jpim)                :: nhistflist                                ! keep track of position in histflist
 INTEGER(KIND=jpim)                :: levfac                                    ! factor to go from level to coordinate variable, relevant for pressure levels (hPa to Pa)
 CHARACTER(LEN=100)                :: cluconv                                   ! unit conversion string
 CHARACTER(LEN=256)                :: clatt                                     ! to read attribute
 CHARACTER(LEN=256)                :: clexp                                     ! a local copy of cexperiment, can be modified for testbed runs
 CHARACTER(LEN=256)                :: cltmp                                     ! temporary string
 CHARACTER(LEN=256)                :: this_outfile, prev_outfile
 CHARACTER(LEN=256)                :: histflist(1000)                           ! list with files to which the current command has been written as history ! global attribute
 CHARACTER(LEN=1000)               :: clcmd                                     ! command string, routine used to get it is Fortran 2003, so may not always be available
 CHARACTER(LEN=2560)               :: clerr                                     ! error message/traceback

 !------------------------------------------------------------------------------

 IF (printlev > 1) THEN
    WRITE(6,*) '+++ Entering ' // MYNAME
 ENDIF

 ! Initialize
 lok            = .FALSE.
 lbitmap        = .FALSE.
 outfile_exists = .FALSE.
 calendar_name  = 'standard'                      ! assume standard calendar
 prev_outfile   = ''
 ncid           = -1
 nshuffle       = 1
 ndeflate       = 1
 ndeflate_level = 1
 nhistflist     = 0
 clerr          = ''

 ! Stop here if there are no fields
 IF (nreadkey == 0) THEN
    IF (printlev > 0) THEN
       WRITE(6,*) 'No fields to be written to NetCDF file'
    ENDIF
    lok = .TRUE.
    GOTO 9999
 ELSEIF (ALL(readkey(1:nreadkey)%pos == -1)) THEN
    IF (printlev > 0) THEN
       WRITE(6,*) 'No fields found, no output file written'
    ENDIF
    lok = .TRUE.
    GOTO 9999
 ENDIF
 
 ! If the experiment name ends in _child, assume it is a Harmonie testbed run &
 ! use fixed attribute values (e.g. creation_date) so a binary diff can be done
 ! Also change experiment name locally
 ltestbed = .FALSE.
 clexp = cexperiment
 IF (LEN_TRIM(cexperiment) > 6) THEN
   IF (cexperiment(LEN_TRIM(cexperiment)-5:LEN_TRIM(cexperiment)) == "_child") THEN
     ltestbed = .TRUE.
     chm_rev = "testbed model_id"
     clexp = "testbed_experiment"
     WRITE(6,*) 'Experiment name ends in _child, assuming it is a testbed run'
   ENDIF
 ENDIF

 ! Setup global attributes as far as possible here, all are of character type
 ! (creation date and title updated in key loop)
 globatts(:)%itype  = NF90_CHAR
 globatts( 1)%cname = "Conventions"
 globatts( 1)%cval  = "CF-1.4"
 globatts( 2)%cname = "institute_id"
 globatts( 2)%cval  = cinstitute
 globatts( 3)%cname = "model_id"
 globatts( 3)%cval  = chm_rev
 globatts( 4)%cname = "experiment_id"
 globatts( 4)%cval  = clexp
 globatts( 5)%cname = "domain"
 globatts( 5)%cval  = cdomain
 globatts( 6)%cname = "frequency"
 globatts( 6)%cval  = cfreq
 globatts( 7)%cname = "driving_model_id"
 globatts( 7)%cval  = chostmod
 globatts( 8)%cname = "creation_date"
 IF (ltestbed) THEN
   globatts( 8)%cval= "testbed run, not set"
 ELSE
   globatts( 8)%cval= fdate()                         ! creation date, more or less
 ENDIF
 globatts( 9)%cname = "title"
 globatts( 9)%cval  = ""
 globatts(10)%cname = "comment"
 globatts(10)%cval  = "Created with gl/xtool"

 ! create command string to append to history global attribute
 IF (lhistory) THEN
    CALL get_command(clcmd)
    clcmd = TRIM(globatts(8)%cval) // ": " // TRIM(clcmd)
 ENDIF

 ! Setup interpolation to get lat/lon field
 IF (done_setup) THEN
    CALL clear_interpol()
 ENDIF
 CALL setup_interpol(outgeo, outgeo)

 ! calculates 4 vertices for every gridpoint
 IF (lvertices) THEN
    CALL bounds(outgeo, lon_bnds, lat_bnds)
 ENDIF

 ! Dimension values
 nlons = outgeo%nlon
 nlats = outgeo%nlat

 ! Calculates a vector x,y that contains lon, lat in meters
 DO j = 1, nlons
    x(j) = outgeo%dlon * (j-1)
 END DO
 DO j = 1, nlats
    y(j) = outgeo%dlat * (j-1)
 END DO

 ! Get projection attributes
 IF (.NOT. lget_proj_atts(outgeo, MXPROJATTS, projatts, nprojatts, fld_grid, clerr)) THEN
    GOTO 9999
 ENDIF

 ! Derive time units
 WRITE(rec_units, '("days since ",I4.4,"-",I2.2,"-",I2.2,1X,I2.2,":00:00.0")') &
    & INT(ref_date/10000), MOD(ref_date/100,100),  MOD(ref_date,100), ref_hour

 ! If outkey has been set in the namelist, use its settings.
 timekey = inkey
 IF ( outkey%date /= -1 ) THEN
    timekey%date = outkey%date
    timekey%time = outkey%time
    timekey%endstep = outkey%endstep
    timekey%startstep = outkey%startstep
 ENDIF

 ! Derive file start date and time, and number of seconds between ref and file
 IF (.NOT. lclimate_fields) THEN
    IF (timekey%date /= -1) THEN
       in_date = timekey%date
       in_hms  = timekey%time * 100
    ELSE
       WRITE(clerr, '(a, i3)') ' ERROR: timekey%date has an invalid value: ', timekey%date
       GOTO 9999
    ENDIF
    ref2in = difdtg(ref_date, ref_hour, in_date, in_hms)
 ELSE
    ref2in = huge(ref2in)
 ENDIF

 ! Field variables to hold the data we will write out.
 ALLOCATE(fld_out(nlons, nlats))

 ! Loop over variables
 DO jkey=1, nreadkey
    IF (.NOT. readkey(jkey)%lwrite) CYCLE

    ! Reset some variables
    lnew_zvar = .FALSE.
    lnew_recbnds = .FALSE.

    IF (readkey(jkey)%faname == '#') THEN
       CALL find_grb(readkey(jkey),tt,1)
       IF (TRIM(tt%full_name) == '#' .OR. TRIM(tt%full_name) == "not_found") THEN
          CALL print_grib_api_key('No translation for',readkey(jkey))
       ELSE
          readkey(jkey)%faname = tt%full_name
       ENDIF
    ENDIF

    ! Make scratch copy of readkey
    wrtkey = readkey(jkey)

    ! Find nc name, and check if a user defined nctrans is available
    CALL find_nc(readkey(jkey),t)
    wrtnct = t
    DO j=1, UBOUND(user_nctrans,1)
       IF (user_nctrans(j)%full_name == '') THEN
          EXIT
       ELSEIF (user_nctrans(j)%full_name == t%full_name) THEN
          IF (user_nctrans(j)%uvrelativetogrid /= -1) wrtnct%uvrelativetogrid = user_nctrans(j)%uvrelativetogrid
          IF (user_nctrans(j)%ncname           /= '') wrtnct%ncname           = user_nctrans(j)%ncname
          IF (user_nctrans(j)%unit             /= '') wrtnct%unit             = user_nctrans(j)%unit  
          IF (user_nctrans(j)%s_name           /= '') wrtnct%s_name           = user_nctrans(j)%s_name
          IF (user_nctrans(j)%l_name           /= '') wrtnct%l_name           = user_nctrans(j)%l_name
          IF (user_nctrans(j)%positive         /= '') wrtnct%positive         = user_nctrans(j)%positive
          IF (printlev > 0) THEN
             WRITE(6,*) "Using user-defined nc properties for " //  trim(t%full_name)
             WRITE(6,*) "  ", wrtnct
          ENDIF
       ENDIF
    ENDDO

    IF (luse_full_name) THEN
       ! Use FA name
       IF (readkey(jkey)%faname == '#') THEN
          WRITE(6,*) 'No FA name to be used for NETCDF conversion'
          CYCLE
       ENDIF
       fld_name = readkey(jkey)%faname
    ELSE
       IF (wrtnct%ncname == '#') THEN
          CALL print_grib_api_key('No NETCDF conversion for:',readkey(jkey))
          CYCLE
       ENDIF
       ! Use netcdf name from nc_tab
       fld_name = wrtnct%ncname
       IF (.NOT. lmergelevs) THEN
          ! append level for multilevel fields
          WRITE(cltmp,'(i5)') readkey(jkey)%level
          IF (wrtnct%lev_type == 'S') THEN
             fld_name = TRIM(fld_name) // "L" // TRIM(ADJUSTL(cltmp))
          ELSEIF (wrtnct%lev_type == 'P') THEN
             fld_name = TRIM(fld_name) // TRIM(ADJUSTL(cltmp))
          ELSEIF (wrtnct%lev_type == 'H') THEN
             fld_name = TRIM(fld_name) // TRIM(ADJUSTL(cltmp)) // "m"
          ENDIF
       ENDIF
       IF (wrtnct%full_name(1:2) == 'X0') THEN
          ! Patch fields, add patch number to variable name
          fld_name = TRIM(fld_name) // "_P" // wrtnct%full_name(3:4)
       ENDIF
    ENDIF

    ! Derive output file name, if it hasn't been supplied
    IF (LEN_TRIM(outfile) == 0) THEN
       this_outfile = TRIM(fld_name)

       IF (wrtnct%lev_type == 'S' .OR. wrtnct%lev_type == 'P' .OR. wrtnct%lev_type == 'H') THEN
          IF (lmergelevs) THEN
             this_outfile = TRIM(this_outfile) // csep // wrtnct%full_name(1:1) // "lev"
          ENDIF
       ENDIF
       IF (LEN_TRIM(cfiden) /= 0) THEN
          this_outfile = TRIM(this_outfile) // csep // TRIM(cfiden)
       ENDIF
       IF (LEN_TRIM(cdomain) /= 0) THEN
          this_outfile = TRIM(this_outfile) // csep // TRIM(cdomain)
       ENDIF
       IF (LEN_TRIM(clexp) /= 0) THEN
          this_outfile = TRIM(this_outfile) // csep // TRIM(clexp)
       ENDIF
       IF (LEN_TRIM(cfreq) /= 0) THEN
          this_outfile = TRIM(this_outfile) // csep // TRIM(cfreq)
       ENDIF
       IF (timekey%date > 1 .AND. .NOT. lclimate_fields) THEN
          ! Derive date/time for filename, if not recognized as format, then use whatever is passed
          SELECT CASE (TRIM(cdatefname))
             CASE ("YYYYMMDDHH")
                WRITE(cltmp,'(i8.8,i2.2)') timekey%date, timekey%time/100
             CASE ("YYYYMMDD")
                WRITE(cltmp,'(i8.8)') timekey%date
             CASE ("YYYYMM")
                WRITE(cltmp,'(i6.6)') timekey%date / 100
             CASE ("YYYY")
                WRITE(cltmp,'(i4.4)') timekey%date/ 10000
             CASE DEFAULT
                cltmp = TRIM(cdatefname)
          END SELECT
          this_outfile = TRIM(this_outfile) // csep // TRIM(cltmp)
       ENDIF
       this_outfile = TRIM(this_outfile) // ".nc"
    ELSE
       ! Output file name has been supplied as argument, copy it
       this_outfile = TRIM(outfile)
    ENDIF

    ! Set dimensions
    IF (lclimate_fields) THEN
       ndims = 2 ! (lon, lat)
    ELSE
       ndims = 3 ! (lon, lat, time)
    ENDIF

    ! Do we need to convert units, check before possible change for fluxes
    IF (t%unit /= wrtnct%unit) THEN
       cluconv = TRIM(t%unit) // ' to ' // TRIM(wrtnct%unit)
    ELSE
       cluconv = '#'
    ENDIF

    ! Is this an accumulated field that should be converted to a flux, then adapt names, units and tri
    IF (lacc2flux .AND. wrtkey%tri == 4) THEN
       ldoa2f = .TRUE.
       wrtkey%tri = 3
       IF (.NOT. lget_flux_props(t     , clerr)) THEN
          GOTO 9999
       ENDIF
       IF (.NOT. lget_flux_props(wrtnct, clerr)) THEN
          GOTO 9999
       ENDIF
    ELSE
       ldoa2f = .FALSE.
    ENDIF

    ! Is this a field that needs time bounds? Note that this is the only time
    ! validity of the time range indicator tri is checked
    lrecbnds = .FALSE.
    IF (.NOT. lclimate_fields) THEN
       SELECT CASE (wrtkey%tri)
          CASE (0)
             lrecbnds = .FALSE.
          CASE (2:4)
             lrecbnds = .TRUE.
          CASE DEFAULT
             clerr = ' ERROR: Unknown time range indicator value for ' // TRIM(wrtkey%faname)
             GOTO 9999
       END SELECT
    ELSE
       lrecbnds = .FALSE.
    ENDIF

    ! Set vertical level info
    nz = 0
    z_name = ""
    levfac = 1
    IF (TRIM(wrtnct%lev_type) == 'S') THEN
       z_name = MLEV_NAME
       IF (lmergelevs) THEN
          ndims    = ndims + 1 ! (lon, lat, lev[, time])
          nz       = glist(fid)%geo%nlev
          start(3) = wrtkey%level
          IF (wrtkey%level > glist(fid)%geo%nlev) THEN
             clerr = ' ERROR: more vertical levels than allowed check code'
             GOTO 9999
          ENDIF
       ENDIF
    ELSEIF (TRIM(wrtnct%lev_type) == 'P') THEN
       z_name = PLEV_NAME
       levfac = 100
       IF (lmergelevs) THEN
          ndims    = ndims + 1 ! (lon, lat, height[, time])
          nz       = nplevlist
          start(3) = -1
          DO JZ = 1, nz
             IF (wrtkey%level*levfac == plevlist(jz)) THEN
                start(3) = jz
                EXIT
             ENDIF
          ENDDO
          IF (start(3) == -1) THEN
             clerr = ' ERROR: pressure level of field ' // TRIM(wrtkey%faname) // &
                   & 'not found in namelist variable plevlist'
             GOTO 9999
          ENDIF
       ENDIF
    ELSEIF (TRIM(wrtnct%lev_type) == 'H') THEN
       z_name = HLEV_NAME
       IF (lmergelevs) THEN
          ndims    = ndims + 1 ! (lon, lat, height[, time])
          nz       = nhlevlist
          start(3) = -1
          DO JZ = 1, nz
             IF (wrtkey%level == hlevlist(jz)) THEN
                start(3) = jz
                EXIT
             ENDIF
          ENDDO
          IF (start(3) == -1) THEN
             clerr = ' ERROR: height of field ' // TRIM(wrtkey%faname) // 'not found in namelist variable hlevlist'
             GOTO 9999
          ENDIF
       ENDIF
    ELSEIF (wrtkey%levtype == 'heightAboveGround' .AND. wrtkey%level /= 0) THEN
       ! For SURFEX, exclude strange levels (like 800) from getting a height coordinate
       IF (issurfex .AND. wrtkey%level >= 300) THEN
          IF (printlev > 0) THEN
             WRITE(6,*) 'Not adding height coordinate to ', TRIM(wrtkey%faname), &
                        ' because it comes from a SURFEX file and level = ', wrtkey%level
          ENDIF
       ELSE
          z_name = HLEV_NAME
       ENDIF
    ENDIF

    ! Derive start and count arrays for writing the variable, start for time can only be determined later
    start(1:2) = 1
    count(1:2) = (/ nlons, nlats/)
    IF (ndims >= 3) THEN
       count(3:ndims) = 1
    ENDIF

    ! Create or open output file, if it isn't the same one as for the previous field
    IF (this_outfile == prev_outfile) THEN
       ! Keep working in the same file
       IF (printlev > 0) THEN
          WRITE(6,*) 'Re-using open output file ', TRIM(this_outfile)
       ENDIF
       outfile_exists = .TRUE.
    ELSE
       IF (ncid /= -1) THEN
          CALL check( nf90_close(ncid) )
       ENDIF

       ! Check for file existence
       INQUIRE(FILE=this_outfile, EXIST=outfile_exists)
       IF (.NOT. outfile_exists) THEN
          ! Create new netcdf file, with all dimensions and variables that are always required
          IF (printlev > 0) THEN
             WRITE(6,*) 'Creating output file ', TRIM(this_outfile)
          ENDIF
          IF (ikindnc == 3) THEN
             CALL check( nf90_create(path=this_outfile, cmode=nf90_clobber, ncid=ncid) )
          ELSEIF (ikindnc == 4) THEN
             CALL check( nf90_create(path=this_outfile, cmode=(nf90_clobber+nf90_classic_model+nf90_hdf5), ncid=ncid) )
          ELSE
             WRITE (clerr,'(a, i3)') ' ERROR: unsupported netcdf version specified: ', ikindnc
             GOTO 9999
          ENDIF

          ! Define dimensions, no time for climate fields
          CALL check( nf90_def_dim(ncid, X_NAME,    nlons, x_dimid) )
          CALL check( nf90_def_dim(ncid, Y_NAME,    nlats, y_dimid) )
          xy_dimids  = (/ x_dimid, y_dimid /)
          IF (.NOT. lclimate_fields) THEN
             CALL check( nf90_def_dim(ncid, REC_NAME,  NF90_UNLIMITED, rec_dimid) )
          ENDIF
          IF (lvertices) THEN
             CALL check( nf90_def_dim(ncid, VERT_NAME, NVERT, vert_dimid) )
             llbnd_dimids = (/ vert_dimid, x_dimid, y_dimid /)
          ENDIF

          ! Define the coordinate variables, no time for climate fields
          CALL check( nf90_def_var(ncid, Y_NAME,    NF90_DOUBLE,  y_dimid,   y_varid) )
          CALL check( nf90_def_var(ncid, X_NAME,    NF90_DOUBLE,  x_dimid,   x_varid) )
          IF (.NOT. lclimate_fields) THEN
             CALL check( nf90_def_var(ncid, REC_NAME,  NF90_DOUBLE, rec_dimid, rec_varid) )
          ENDIF

          ! Assign attributes to coordinate variables, no time atts for climate fields
          CALL check( nf90_put_att(ncid, y_varid,   AXIS,     Y_AXIS) )
          CALL check( nf90_put_att(ncid, y_varid,   SNAME,    Y_SNAME) )
          CALL check( nf90_put_att(ncid, y_varid,   LNAME,    Y_LNAME) )
          CALL check( nf90_put_att(ncid, y_varid,   UNITS,    Y_UNITS) )
          CALL check( nf90_put_att(ncid, x_varid,   AXIS,     X_AXIS) )
          CALL check( nf90_put_att(ncid, x_varid,   SNAME,    X_SNAME) )
          CALL check( nf90_put_att(ncid, x_varid,   LNAME,    X_LNAME) )
          CALL check( nf90_put_att(ncid, x_varid,   UNITS,    X_UNITS) )
          IF (.NOT. lclimate_fields) THEN
             CALL check( nf90_put_att(ncid, rec_varid, SNAME,    REC_SNAME) )
             CALL check( nf90_put_att(ncid, rec_varid, LNAME,    REC_LNAME) )
             CALL check( nf90_put_att(ncid, rec_varid, UNITS,    rec_units) )
             CALL check( nf90_put_att(ncid, rec_varid, AXISTYPE, REC_AXISTYPE) )
             CALL check( nf90_put_att(ncid, rec_varid, CALENDAR, calendar_name) )
          ENDIF

          ! Define the netCDF variables, no date/time for climate fields
          CALL check( nf90_def_var(ncid, LON_NAME,     NF90_DOUBLE, xy_dimids,  lon_varid) )
          CALL check( nf90_def_var(ncid, LAT_NAME,     NF90_DOUBLE, xy_dimids,  lat_varid) )
          CALL check( nf90_def_var(ncid, fld_grid,     NF90_CHAR,  proj_varid) )
          IF (lvertices) THEN
             CALL check( nf90_def_var(ncid, LONBNDS_NAME, NF90_DOUBLE, llbnd_dimids, lonbnds_varid) )
             CALL check( nf90_def_var(ncid, LATBNDS_NAME, NF90_DOUBLE, llbnd_dimids, latbnds_varid) )
          ENDIF

          ! Assign attributes to the netCDF variables.
          CALL check( nf90_put_att(ncid, lon_varid,  SNAME, LON_SNAME) )
          CALL check( nf90_put_att(ncid, lon_varid,  LNAME, LON_LNAME) )
          CALL check( nf90_put_att(ncid, lon_varid,  UNITS, LON_UNITS) )
          CALL check( nf90_put_att(ncid, lon_varid,  AXISTYPE, LON_AXISTYPE) )
          CALL check( nf90_put_att(ncid, lat_varid,  SNAME, LAT_SNAME) )
          CALL check( nf90_put_att(ncid, lat_varid,  LNAME, LAT_LNAME) )
          CALL check( nf90_put_att(ncid, lat_varid,  UNITS, LAT_UNITS) )
          CALL check( nf90_put_att(ncid, lat_varid,  AXISTYPE, LAT_AXISTYPE) )
          IF (lvertices) THEN
             CALL check( nf90_put_att(ncid, lon_varid,  BNDS, LONBNDS_NAME) )
             CALL check( nf90_put_att(ncid, lat_varid,  BNDS, LATBNDS_NAME) )
             CALL check( nf90_put_att(ncid, lonbnds_varid, UNITS, LON_UNITS) )
             CALL check( nf90_put_att(ncid, latbnds_varid, UNITS, LAT_UNITS) )
          ENDIF
          DO j = 1, nprojatts, 1
             SELECT CASE (projatts(j)%itype)
                CASE (NF90_CHAR)
                   CALL check( nf90_put_att(ncid, proj_varid, projatts(j)%cname, projatts(j)%cval) )
                CASE (NF90_INT)
                   CALL check( nf90_put_att(ncid, proj_varid, projatts(j)%cname, projatts(j)%ival) )
                CASE (NF90_FLOAT)
                   CALL check( nf90_put_att(ncid, proj_varid, projatts(j)%cname, projatts(j)%zval) )
                CASE DEFAULT
                   WRITE (clerr,'(a, 2i3)') ' ERROR: Unsupported attribute type: ', j,projatts(j)%itype
                   GOTO 9999
             END SELECT
          ENDDO

          ! Set some and write all global attributes, assumed all are character attributes
          globatts(9)%cval=wrtnct%l_name
          DO j = 1, NGLATT, 1
             CALL check( nf90_put_att(ncid, nf90_global, globatts(j)%cname, globatts(j)%cval) )
          ENDDO
          IF (lhistory) THEN
             cglatthist = TRIM(clcmd)
             CALL check( nf90_put_att(ncid, nf90_global, HISTNAME, TRIM(cglatthist)) )
             nhistflist = nhistflist + 1
             IF (nhistflist > UBOUND(histflist, 1)) THEN
                clerr = ' ERROR: Too many output files to fit in histflist array. Increase its size in the code.'
                GOTO 9999
             ENDIF
             histflist(nhistflist) = TRIM(this_outfile)
          ENDIF

          IF (ikindnc == 4) THEN
             ! Compress all fields
             CALL check( nf90_def_var_deflate(ncid = ncid, varID = x_varid, &
                & shuffle = nshuffle , deflate = ndeflate, deflate_level = ndeflate_level) )
             CALL check( nf90_def_var_deflate(ncid = ncid, varID = y_varid, &
                & shuffle = nshuffle , deflate = ndeflate, deflate_level = ndeflate_level) )
             IF (.NOT. lclimate_fields) THEN
                CALL check( nf90_def_var_deflate(ncid = ncid, varID = rec_varid, &
                   & shuffle = nshuffle , deflate = ndeflate, deflate_level = ndeflate_level) )
             ENDIF
             CALL check( nf90_def_var_deflate(ncid = ncid, varID = lon_varid, &
                & shuffle = nshuffle , deflate = ndeflate, deflate_level = ndeflate_level) )
             CALL check( nf90_def_var_deflate(ncid = ncid, varID = lat_varid, &
                & shuffle = nshuffle , deflate = ndeflate, deflate_level = ndeflate_level) )
             IF (lvertices) THEN
                CALL check( nf90_def_var_deflate(ncid = ncid, varID = lonbnds_varid, &
                   & shuffle = nshuffle , deflate = ndeflate, deflate_level = ndeflate_level) )
                CALL check( nf90_def_var_deflate(ncid = ncid, varID = latbnds_varid, &
                   & shuffle = nshuffle , deflate = ndeflate, deflate_level = ndeflate_level) )
             ENDIF
             CALL check( nf90_def_var_deflate(ncid = ncid, varID = proj_varid, &
               & shuffle = nshuffle , deflate = ndeflate, deflate_level = ndeflate_level) )
          ENDIF

          ! End define mode.
          CALL check( nf90_enddef(ncid) )

          ! Write the coordinate variable data. This will put the latitudes
          ! and longitudes of our data grid into the netCDF file.
          CALL check( nf90_put_var(ncid, lat_varid, lat) )
          CALL check( nf90_put_var(ncid, lon_varid, lon) )
          CALL check( nf90_put_var(ncid, y_varid, y) )
          CALL check( nf90_put_var(ncid, x_varid, x) )
          IF (lvertices) THEN
             CALL check( nf90_put_var(ncid, lonbnds_varid, lon_bnds ) )
             CALL check( nf90_put_var(ncid, latbnds_varid, lat_bnds ) )
          ENDIF
       ELSE
          ! Add values to existing file, open it
          IF (printlev > 0) THEN
             WRITE(6,*) 'Opening output file ', TRIM(this_outfile)
          ENDIF
          CALL check( nf90_open( this_outfile, nf90_write, ncid) )

          ! Get some time info from the file
          IF (.NOT. lclimate_fields) THEN
             CALL check( nf90_inq_dimid(ncid, REC_NAME, rec_dimid) )
             CALL check( nf90_inq_varid(ncid, REC_NAME, rec_varid) )
             CALL check( nf90_get_att(ncid, rec_varid, UNITS, cltmp) )

             ! Ensure derived time units are the same as those from the namelist
             IF (TRIM(cltmp) /= TRIM(rec_units)) THEN
                clerr = ' ERROR: ' // TRIM(REC_NAME) // ' ' // UNITS // ' attribute in file ' // &
                      & TRIM(this_outfile) // ' differs from derived one:' // &
                      & TRIM(cltmp) // ' <-> ' // TRIM(rec_units)
                GOTO 9999
             ENDIF
          ENDIF

          ! Add command to history global attribute, check that it wasn't written to this file already
          IF (lhistory .AND. .NOT. ANY(histflist == this_outfile)) THEN
             IF (nf90_inquire_attribute(ncid, nf90_global, HISTNAME, len = histlen) == nf90_noerr) THEN
                IF (histlen + LEN_TRIM(clcmd) + 3 > LEN(cglatthist)) THEN
                   clerr = ' ERROR: string cglatthist is too short to append ' // &
                         & 'another history item. Increase its length in the code.'
                   GOTO 9999
                ENDIF
                CALL check( nf90_get_att(ncid, nf90_global, HISTNAME, cglatthist) )
             ENDIF

             cglatthist = TRIM(cglatthist) // ACHAR(10) // ", " // TRIM(clcmd)
             CALL check( nf90_redef(ncid) )
             CALL check( nf90_put_att(ncid, nf90_global, HISTNAME, TRIM(cglatthist)) )
             CALL check( nf90_enddef(ncid) )
             nhistflist = nhistflist + 1
             IF (nhistflist > UBOUND(histflist, 1)) THEN
                clerr = ' ERROR: Too many output files to fit in histflist array. ' // &
                      & 'Increase its size in the code.'
                GOTO 9999
             ENDIF

             histflist(nhistflist) = TRIM(this_outfile)
          ENDIF
       ENDIF
    ENDIF

    ! Check if variable already exists, define it otherwise
    IF (nf90_inq_varid(ncid, fld_name, fld_varid) == nf90_noerr) THEN
       ! Yes it exists, just check a few things to ensure it is really the same variable
       ! FA name
       CALL check( nf90_get_att(ncid, fld_varid, FANAME, cltmp) )
       IF (TRIM(wrtkey%faname(7:)) /= TRIM(cltmp(7:)) .OR. &
       (.NOT. lmergelevs .AND. TRIM(wrtkey%faname) /= TRIM(cltmp))) THEN
          clerr = ' ERROR: FA names of field ' // TRIM(fld_name) // ' in input file and output file do not match: ' // &
                & TRIM(cltmp) // ' vs. ' // TRIM(wrtkey%faname)
          GOTO 9999
       ENDIF
       ! parameter code
       CALL check( nf90_get_att(ncid, fld_varid, GRIBPAR, iatt) )
       IF (wrtkey%pid /= iatt) THEN
          WRITE(clerr, '(a, a, a, i4, a, i4)') ' ERROR: parameter codes of field ', &
             & TRIM(fld_name), ' in input file and output file do not match: ', &
             & iatt, ' vs. ', wrtkey%pid
          GOTO 9999
       ENDIF
       ! level type
       CALL check( nf90_get_att(ncid, fld_varid, GRIBLVT, cltmp) )
       IF (wrtkey%levtype /= cltmp) THEN
          WRITE(clerr, '(a, a, a, a, a, a)') ' ERROR: level types of field ', &
             & TRIM(fld_name), ' in input file and output file do not match: ', &
             & TRIM(cltmp), ' vs. ', TRIM(wrtkey%levtype)
          GOTO 9999
       ENDIF
       ! time range indicator
       CALL check( nf90_get_att(ncid, fld_varid, GRIBTRI, iatt) )
       IF (wrtkey%tri /= iatt) THEN
          WRITE(clerr, '(a, a, a, i4, a, i4)') ' ERROR: time range indicators of field ', &
             & TRIM(fld_name), ' in input file and output file do not match: ', &
             & iatt, ' vs. ', wrtkey%tri
          GOTO 9999
       ENDIF
       ! uvRelativeToGrid
       ierr = nf90_get_att(ncid, fld_varid, UVRELTOGRID, iatt)
       IF (wrtnct%uvrelativetogrid == -1) THEN
          ! Not relevant for this key, must not be set
          IF (ierr == 0) THEN
             WRITE(clerr, '(a, a, a, a, a, i2, a)') ' ERROR: "', UVRELTOGRID, '" attributes of field ', &
                & TRIM(fld_name), ' in input file and output file do not match: ', &
                & iatt, ' vs. irrelevant'
             GOTO 9999
          ENDIF
       ELSE
          ! Relevant for this key, must be set and be equal
          IF (ierr /= 0) THEN
             WRITE(clerr, '(a, a, a, a, a, a, i2)') ' ERROR: "', UVRELTOGRID, '" attributes of field ', &
                & TRIM(fld_name), ' in input file and output file do not match: ', &
                & '"not set" vs. ', wrtnct%uvrelativetogrid
             GOTO 9999
          ELSEIF (iatt /= wrtnct%uvrelativetogrid) THEN
             WRITE(clerr, '(a, a, a, a, a, i2, a, i2)') ' ERROR: "', UVRELTOGRID, '" attributes of field ', &
                & TRIM(fld_name), ' in input file and output file do not match: ', &
                & iatt, ' vs. ', wrtnct%uvrelativetogrid
             GOTO 9999
          ENDIF
       ENDIF
       ! direction for fluxes
       ierr = nf90_get_att(ncid, fld_varid, POSITIVE, clatt)
       IF (ierr /= 0 .AND. LEN_TRIM(wrtnct%positive) /= 0) THEN
          WRITE(clerr, '(a, a, a, a, a, a, a)') ' ERROR: "', POSITIVE, '" attributes of field ', &
             & TRIM(fld_name), ' in input file and output file do not match: ', &
             & '"not set" vs. ', wrtnct%positive
          GOTO 9999
       ELSEIF (clatt(1:1) /= wrtnct%positive) THEN
          WRITE(clerr, '(a, a, a, a, a, a, a, a)') ' ERROR: "', POSITIVE, '" attributes of field ', &
             & TRIM(fld_name), ' in input file and output file do not match: ', &
             & clatt(1:1), ' vs. ', wrtnct%positive
          GOTO 9999
       ENDIF
    ELSE
       ! No, get additional dimension ids
       CALL check( nf90_redef(ncid) )
       CALL check( nf90_inq_dimid(ncid, Y_NAME, y_dimid) )
       CALL check( nf90_inq_dimid(ncid, X_NAME, x_dimid) )
       dimids(1:2) = (/ x_dimid, y_dimid /)
       fld_coord = "lon lat"
       IF (nz /= 0) THEN
          IF (nf90_inq_dimid(ncid, TRIM(z_name), z_dimid) /= nf90_noerr) THEN
             ! Vertical dimension doesn't exist yet
             CALL check( nf90_def_dim(ncid, TRIM(z_name), nz, z_dimid) )
          ENDIF
          dimids(3) = z_dimid
       ENDIF
       IF (.NOT. lclimate_fields) THEN
          dimids(ndims) = rec_dimid
       ENDIF

       ! Add a time bounds dimension and variable, if required and they don't exist
       IF (lrecbnds) THEN
          IF (nf90_inq_dimid(ncid, BND_NAME, bnd_dimid) /= nf90_noerr) THEN
             ! Bounds dimension doesn't exist yet
             CALL check( nf90_def_dim(ncid, BND_NAME, NBND, bnd_dimid) )
          ENDIF
          IF (nf90_inq_varid(ncid, RECBNDS_NAME, recbnds_varid) /= nf90_noerr) THEN
             lnew_recbnds = .TRUE.
             CALL check( nf90_def_var(ncid, RECBNDS_NAME, NF90_DOUBLE, &
                & (/bnd_dimid, rec_dimid/), recbnds_varid) )
             CALL check( nf90_put_att(ncid, rec_varid, BNDS, RECBNDS_NAME) )
          ENDIF
       ENDIF

       ! For variables on height and pressure levels, always add a height/plev (coordinate) variable
       IF (TRIM(z_name) == PLEV_NAME .OR. TRIM(z_name) == HLEV_NAME) THEN
          fld_coord = TRIM(fld_coord) // " " // TRIM(z_name)
          IF (nf90_inq_varid(ncid, TRIM(z_name), z_varid) /= nf90_noerr) THEN
             ! No, add it
             lnew_zvar = .TRUE.
             IF (nz == 0) THEN
                CALL check( nf90_def_var(ncid, TRIM(z_name), NF90_DOUBLE, z_varid) )
             ELSE
                CALL check( nf90_def_var(ncid, TRIM(z_name), NF90_DOUBLE, z_dimid, z_varid) )
             ENDIF
             IF (TRIM(z_name) == PLEV_NAME) THEN
                CALL check( nf90_put_att(ncid, z_varid, AXIS,     Z_AXIS) )
                CALL check( nf90_put_att(ncid, z_varid, SNAME,    PLEV_SNAME) )
                CALL check( nf90_put_att(ncid, z_varid, LNAME,    PLEV_LNAME) )
                CALL check( nf90_put_att(ncid, z_varid, UNITS,    PLEV_UNITS) )
                CALL check( nf90_put_att(ncid, z_varid, AXISTYPE, PLEV_AXISTYPE) )
                CALL check( nf90_put_att(ncid, z_varid, POSITIVE, "down") )
             ELSEIF (TRIM(z_name) == HLEV_NAME) THEN
                CALL check( nf90_put_att(ncid, z_varid, AXIS,     Z_AXIS) )
                CALL check( nf90_put_att(ncid, z_varid, SNAME,    HGHT_SNAME) )
                CALL check( nf90_put_att(ncid, z_varid, LNAME,    HGHT_LNAME) )
                CALL check( nf90_put_att(ncid, z_varid, UNITS,    HGHT_UNITS) )
                CALL check( nf90_put_att(ncid, z_varid, AXISTYPE, HGHT_AXISTYPE) )
                CALL check( nf90_put_att(ncid, z_varid, POSITIVE, "up") )
             ENDIF
          ENDIF
       ENDIF

       ! Add the focal variable
       CALL check( nf90_def_var(ncid, fld_name, NF90_FLOAT, dimids(1:ndims), fld_varid) )

       ! Add attributes
       CALL check( nf90_put_att(ncid, fld_varid, SNAME,   wrtnct%s_name) )
       CALL check( nf90_put_att(ncid, fld_varid, LNAME,   wrtnct%l_name) )
       CALL check( nf90_put_att(ncid, fld_varid, UNITS,   wrtnct%unit) )
       IF (wrtnct%positive == "d") THEN
          CALL check( nf90_put_att(ncid, fld_varid, POSITIVE, "down") )
       ELSEIF (wrtnct%positive == "u") THEN
          CALL check( nf90_put_att(ncid, fld_varid, POSITIVE, "up") )
       ENDIF
       CALL check( nf90_put_att(ncid, fld_varid, FANAME,  wrtkey%faname) )
       CALL check( nf90_put_att(ncid, fld_varid, GRIBPAR, wrtkey%pid) )
       CALL check( nf90_put_att(ncid, fld_varid, GRIBLVT, wrtkey%levtype) )
       IF (nz == 0) THEN
          CALL check( nf90_put_att(ncid, fld_varid, GRIBLEV, wrtkey%level) )
       ENDIF
       CALL check( nf90_put_att(ncid, fld_varid, GRIBTRI, wrtkey%tri) )
       IF (wrtnct%uvrelativetogrid /= -1) THEN
          CALL check( nf90_put_att(ncid, fld_varid, UVRELTOGRID, wrtnct%uvrelativetogrid) )
       ENDIF
       CALL check( nf90_put_att(ncid, fld_varid, COORD,   fld_coord) )
       CALL check( nf90_put_att(ncid, fld_varid, GRID,    fld_grid) )
       IF (.NOT. lclimate_fields) THEN
          SELECT CASE (wrtkey%tri)
             CASE (0)
                CALL check( nf90_put_att(ncid, fld_varid, CELLM, CELLM_POINT) )
             CASE (2)
                ! Assume it is a minimum value if "MIN" is in the name, a maximum value otherwise, this seems to hold at the moment
                IF (INDEX(wrtkey%faname, "MIN") /= 0) THEN
                   CALL check( nf90_put_att(ncid, fld_varid, CELLM, CELLM_MIN) )
                ELSE
                   CALL check( nf90_put_att(ncid, fld_varid, CELLM, CELLM_MAX) )
                ENDIF
             CASE (3)
                CALL check( nf90_put_att(ncid, fld_varid, CELLM, CELLM_MEAN) )
             CASE (4)
                CALL check( nf90_put_att(ncid, fld_varid, CELLM, CELLM_SUM) )
          END SELECT
       ENDIF
       IF (lcheck_misval) THEN
          ! Add missing value attribute, not sure if this is correct in all cases
          CALL check( nf90_put_att(ncid, fld_varid, FILL, REAL(rmisval, jprm)) )
          CALL check( nf90_put_att(ncid, fld_varid, MISS, REAL(rmisval, jprm)) )
       ENDIF

       ! Compress fields
       IF (ikindnc == 4) THEN
          IF (lnew_zvar) THEN
             CALL check( nf90_def_var_deflate(ncid = ncid, varID = z_varid, &
                & shuffle = nshuffle , deflate = ndeflate, deflate_level = ndeflate_level) )
          ENDIF
          IF (lnew_recbnds) THEN
             CALL check( nf90_def_var_deflate(ncid = ncid, varID = recbnds_varid, &
                & shuffle = nshuffle , deflate = ndeflate, deflate_level = ndeflate_level) )
          ENDIF
          CALL check( nf90_def_var_deflate(ncid = ncid, varID = fld_varid, &
             & shuffle = nshuffle , deflate = ndeflate, deflate_level = ndeflate_level) )
       ENDIF

       ! if the output file already exists, but the variable not, then the title
       ! global attribute isn't cannot contain a variable name, so remove it
       IF (outfile_exists) THEN
          ierr = nf90_del_att(ncid, nf90_global, globatts(9)%cname)
       ENDIF

       ! End definition mode
       CALL check( nf90_enddef(ncid) )
    ENDIF

    ! Calculate field time and check if current time step is already in the file
    IF (.NOT. lclimate_fields) THEN
       ! Calculate seconds since start of forecast from FF (end of interval)
       ff_step = timekey%endstep*3600

       ! Decide to what time refers, start, middle or end of interval
       SELECT CASE (wrtkey%tri)
          CASE (0)
             ! instantaneous, always refer to current step
             fld_step = ff_step
             f0_step = -999       ! irrelevant for instantaneous fields
          CASE (2:4)
             ! Calculate seconds since start of forecast from F0 (start of interval)
             IF (wrtkey%startstep == timekey%startstep) THEN
                f0_step = timekey%startstep*3600
             ELSEIF (wrtkey%startstep == 0) THEN
                ! outkey%F0 has been set in namelist
                f0_step = timekey%startstep*3600
             ELSEIF (timekey%startstep == 0) THEN
                ! fstart has been set in namelist
                f0_step = wrtkey%startstep*3600
             ELSE
                WRITE(clerr, '(a, i4, a)') ' ERROR: F0 seems to have been set in namelist as ' // &
                   & 'outkey%startstep and as fstart(', wrtkey%pid, &
                   & '), but to a different value. Unknown which to pick. Please fix this.'
                GOTO 9999
             ENDIF

             ! Use start, middle or end of interval
             SELECT CASE (TRIM(ctimeis))
                CASE("start")
                   fld_step = f0_step
                CASE("middle")
                   fld_step = (f0_step + ff_step)/2
                CASE("end")
                   fld_step = ff_step
             END SELECT

             ! Calculate time bounds (days since reference)
             f0_time = (ref2in + f0_step)/86400.0_jprb
             ff_time = (ref2in + ff_step)/86400.0_jprb
       END SELECT

       ! Calculate days since reference
       fld_time = (ref2in + fld_step)/86400.0_jprb

       ! Check if this time step exists
       CALL check( nf90_inquire_dimension(ncid, rec_dimid, len = num_times) )
       IF (num_times > MXTIMES) THEN
          clerr = ' ERROR: too many time steps in netcdf file, increase parameter MXTIMES'
          GOTO 9999
       ENDIF
       CALL check( nf90_get_var(ncid, rec_varid, file_times(1:num_times)) )
       ltime_exists = .FALSE.
       DO jtim = num_times, 1, -1
          IF ( ABS(fld_time - file_times(jtim))*86400.0_jprb < 1 ) THEN
             ltime_exists = .TRUE.
             start(ndims) = jtim
             EXIT
          ENDIF
       ENDDO

       ! Add time step if it doesn't exist
       IF (.NOT. ltime_exists) THEN
          CALL check( nf90_put_var(ncid, rec_varid, fld_time, start=(/num_times+1/)) )
          start(ndims) = num_times+1
       ENDIF

       ! Add time bounds or check they are consistent
       IF (lrecbnds) THEN
          CALL check( nf90_inq_varid(ncid, RECBNDS_NAME, recbnds_varid) )
          IF (ltime_exists .AND. .NOT. lnew_recbnds) THEN
             ! check consistency
             CALL check( nf90_get_var(ncid, recbnds_varid, file_recbnds, &
                & start=(/1, start(ndims)/), count=(/NBND,1/)) )
             IF ( ABS(f0_time - file_recbnds(1))*86400.0 >= 1 .OR. &
                & ABS(ff_time - file_recbnds(NBND))*86400.0 >= 1) THEN
                WRITE(clerr, '(a, a, a, f12.4, a, f12.4, a, f12.4, a, f12.4)') &
                   & ' ERROR: time bounds calculated for ', TRIM(wrtkey%faname), &
                   & ' do not match those already in file: ', &
                   & f0_time, ' - ' , ff_time, ' vs. ', file_recbnds(1), ' - ' , file_recbnds(NBND)
                GOTO 9999
             ENDIF
          ELSE
             CALL check( nf90_put_var(ncid, recbnds_varid, (/f0_time, ff_time/), &
                & start=(/1, start(ndims)/), count=(/NBND,1/)) )
          ENDIF
       ENDIF
    ENDIF

    ! Write height/plev variable if it was defined in this cycle, read it otherwise
    IF (lnew_zvar) THEN
       ! Write plev/height variable
       IF (nz == 0) THEN
          z_vals(1) = wrtkey%level*levfac
          CALL check( nf90_put_var(ncid, z_varid, z_vals(1)) )
       ELSE
          IF (TRIM(z_name) == PLEV_NAME) THEN
             z_vals(1:nz) = plevlist(1:nz)
          ELSEIF (TRIM(z_name) == HLEV_NAME) THEN
             z_vals(1:nz) = hlevlist(1:nz)
          ENDIF
          CALL check( nf90_put_var(ncid, z_varid, z_vals(1:nz)) )
       ENDIF
    ELSEIF (TRIM(z_name) == PLEV_NAME .OR. TRIM(z_name) == HLEV_NAME) THEN
       ! Read plev/height variable and check consistency with plev/heights of current field, assuming integers!
       CALL check( nf90_inq_varid(ncid, TRIM(z_name), z_varid) )
       IF (nz == 0) THEN
          CALL check( nf90_get_var(ncid, z_varid, z_vals(1)) )
          IF (NINT(z_vals(1)) /= wrtkey%level*levfac) THEN
             WRITE(clerr, '(a, i8, a, i8)') &
                & ' ERROR: plev/height in file not consistent with that of current variable: ', &
                & NINT(z_vals(1)), ' vs. ', wrtkey%level*levfac
             GOTO 9999
          ENDIF
       ELSE
          CALL check( nf90_get_var(ncid, z_varid, z_vals(1:nz)) )
          IF (TRIM(z_name) == PLEV_NAME) THEN
             DO jz = 1, nz
                IF (NINT(z_vals(jz)) /= plevlist(jz)) THEN
                   WRITE(clerr, '(a, i8, a, i8)') &
                      & ' ERROR: pressure levels in file not consistent with those in namelist variable plevlist: ', &
                      & NINT(z_vals(jz)), ' vs. ', plevlist(jz)
                   GOTO 9999
                ENDIF
             ENDDO
          ELSEIF (TRIM(z_name) == HLEV_NAME) THEN
             DO jz = 1, nz
                IF (NINT(z_vals(jz)) /= hlevlist(jz)) THEN
                   WRITE(clerr, '(a, i8, a, i8)') &
                      & ' ERROR: heights in file not consistent with those in namelist variable hlevlist: ', &
                      & NINT(z_vals(jz)), ' vs. ', hlevlist(jz)
                   GOTO 9999
                ENDIF
             ENDDO
          ENDIF
       ENDIF
    ENDIF

    ! Make a local copy of the values
    fld_out(:,:) = allfld(:,:,jkey)
    lrestmiss = .FALSE.

    ! Convert accumulated value to flux
    IF (ldoa2f) THEN
       ! Calculate flux, divide by number of seconds between FF and F0, avoid div by 0 the first time step
       IF (ff_step == f0_step) THEN
          IF (f0_step == 0) THEN
             ff_min_f0 = 1
          ELSE
             clerr = ' ERROR: F0 and FF are the same, cannot calculate flux from accumulated field for ' // &
                   & TRIM(wrtkey%faname)
             GOTO 9999
          ENDIF
       ELSE
          ff_min_f0 = ff_step - f0_step
       ENDIF

       ! Divide
       fld_out(:,:) = fld_out(:,:) / ff_min_f0
       lrestmiss = .TRUE.
    ENDIF

    ! Change direction from down to up, if required
    IF (wrtnct%positive == "u") THEN
       fld_out(:,:) = -1 * fld_out(:,:)
       lrestmiss = .TRUE.
    ENDIF
    
    ! Change units, if required
    IF (cluconv /= '#') THEN
       SELECT CASE (cluconv)
          CASE ('kg kg-1 to 1', 'kg m-1 s-1 to Pa s')
             ! units change, values not
          CASE ('1 to %', 's to % s')
             ! fraction to percent
             fld_out(:,:) = 100.0 * fld_out(:,:)
             lrestmiss = .TRUE.
          CASE DEFAULT
             clerr = ' ERROR: unit conversion from ' // TRIM(cluconv) // ' is not supported'
             GOTO 9999
       END SELECT
       IF (printlev > 0) THEN
          WRITE(6,*) 'Units converted for ' // TRIM(wrtnct%full_name) // ' from ' // TRIM(cluconv)
       ENDIF
    ENDIF

    ! Set missing values back to missing, if any
    IF (lcheck_misval .AND. lrestmiss) THEN
       WHERE (ABS(allfld(:,:,jkey) - rmisval) < 1.e-6_jprb)
          fld_out(:,:) = rmisval
       ENDWHERE
    ENDIF

    ! Write field to file
    IF (printlev > 0) THEN
       WRITE(6,*) 'Writing ', TRIM(wrtkey%faname), ' to ', TRIM(this_outfile), " as ", TRIM(fld_name)
    ENDIF
    CALL check( nf90_put_var(ncid, fld_varid, fld_out, start=start(1:ndims), count=count(1:ndims)) )

    ! Next field
    prev_outfile = this_outfile
 ENDDO

 ! We reached the end successfully
 lok = .TRUE.

9999 CONTINUE
 ! Close the output file
 IF (ncid /= -1) THEN
    CALL check( nf90_close(ncid) )
 ENDIF

 ! Deallocate memory
 CALL clear_interpol()
 IF (ALLOCATED(fld_out)) THEN
    DEALLOCATE(fld_out)
 ENDIF

 ! Print messages, if any
 IF (LEN_TRIM(clerr) > 0) THEN
    clerr = "output_2_netcdf -> " // TRIM(clerr)
    WRITE(6,*) TRIM(clerr)
 ENDIF
 CALL FLUSH(6)

 ! Abort if the end wasn't reached
 IF (.NOT. lok) THEN
    CALL abort
 ENDIF
 IF (printlev > 1) THEN
    WRITE(6,*) '--- Exiting ' // MYNAME
 ENDIF
END SUBROUTINE output_2_netcdf

!-------------------------------------------------------------------------------

SUBROUTINE check(status)
 USE netcdf
 IMPLICIT NONE

 INTEGER, INTENT (IN) :: status

 IF (status /= nf90_noerr) THEN
    WRITE(6,*)TRIM(nf90_strerror(status))
    CALL FLUSH(6)
    CALL abort
 ENDIF
END SUBROUTINE check
