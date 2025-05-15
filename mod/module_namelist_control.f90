MODULE namelist_control

 USE glkind,           ONLY : jpim,jprb
 USE typez,            ONLY : geometry,grib_api_key,shortkey,trans,nctrans, &
                              map_over_lima

 IMPLICIT NONE

 SAVE

 INTEGER(KIND=jpim), PARAMETER :: maxkey     = 30000  ! Maximum number of fields in readkey
 INTEGER(KIND=jpim), PARAMETER :: maxekey    = 100    ! Maximum number of fields in exclkey
 INTEGER(KIND=jpim), PARAMETER :: maxxkey    = 10     ! Maximum number extra fields in xtool
 INTEGER(KIND=jpim), PARAMETER :: maxl       = 200    ! Maximum number of levels to be read from namelist
 INTEGER(KIND=jpim), PARAMETER :: maxplev    = 100    ! Maximum number of pressure levels to be read from namelist
 INTEGER(KIND=jpim), PARAMETER :: maxp       = 10000  ! Maximum number of points to be read from namelist
 INTEGER(KIND=jpim), PARAMETER :: max_atmkey = 26     ! Maximum number of extra fields in the
                                                      ! atmosphere
 INTEGER(KIND=jpim), PARAMETER :: max_lima_vars = 10  ! Maximum of lima fields to map to
 INTEGER(KIND=jpim), PARAMETER :: default_t2v= 253    ! Default table2Version, non negotiable

 ! Main prog
 CHARACTER(LEN=10) :: main_prog = 'gl'

 ! Namelist
 INTEGER(KIND=jpim) :: order                          ! Interpolation order, 0 is nearest ,1 is bilinear
 INTEGER(KIND=jpim) :: vint_z_order                   ! Vertical interpolation to z levels
                                                      ! 0 is nearest, 1 is bilinear
 INTEGER(KIND=jpim) :: printlev                       ! Print level 0,1,2
 INTEGER(KIND=jpim) :: istart,istop,jstart,jstop      ! Start and end points of sub area
 INTEGER(KIND=jpim) :: mlevlist(maxl)                 ! List of selected model levels if 
                                                      ! readkey%ttt=109 and readkey%lll=-1, or name starts with SNNN
 INTEGER(KIND=jpim) :: plevlist(maxl)                 ! List of selected pressure levels if name starts with PNNNNN
 INTEGER(KIND=jpim) :: hlevlist(maxl)                 ! List of selected height levels if name starts with HNNNNN
 INTEGER(KIND=jpim) :: nplevlist                      ! actual number of pressure levels in plevlist
 INTEGER(KIND=jpim) :: nhlevlist                      ! actual number of heights in hlevlist

 INTEGER(KIND=jpim) :: mars_oro_param(3)              ! GRIB (PAR,TYPE,LEV) parameters used for
                                                      ! IFS orography extracted from MARS
 INTEGER(KIND=jpim):: bdmember                        ! IFSENS member

 INTEGER(KIND=jpim):: ne2ealg                         ! ETAETA algorithm number (def = 1)

 ! NetCDF
 LOGICAL            :: lacc2flux                      ! if true, convert accumulated fields (tri=4) to fluxes, with adapted names, units and tri
 LOGICAL            :: lmergelevs                     ! if false, write each level to a separate file; if true, write all levs of a variable to the same file
 LOGICAL            :: lclimate_fields                ! fields are constant in time, don't add time as dimension for these fields
 LOGICAL            :: lvertices                      ! if true, add vertices (corner points) to netcdf file, only possible for newly created files
 LOGICAL            :: lhistory                       ! if true, add history global attribute  to netcdf file
 INTEGER(KIND=jpim) :: ikindnc                        ! netcdf version (3|4), nc4 is smaller, but writing much slower. It is more efficient to convert them afterwards with nccopy
 INTEGER(KIND=jpim) :: ref_date,ref_hour              ! reference date (yyyymmdd) and hour (0-23) for netcdf
 CHARACTER(LEN=  8) :: ctimeis                        ! time refers to "start", "middle", or "end" of interval for non-instantaneous fields.
                                                      ! Using end is the only safe option when writing instantaneous and accum/min-max fields to the same file!
 CHARACTER(LEN=  1) :: csep                           ! separator in derived file name
 CHARACTER(LEN= 32) :: cdatefname                     ! format for date in file name, if not recognized as format, then use string itself
 CHARACTER(LEN= 32) :: cfiden                         ! used in file name to indicate origin (e.g. his, sfx, fp)
 CHARACTER(LEN= 32) :: cfreq                          ! output frequency, used in file name and global attribute (e.g. 1hr, 6hr, day, mon)
 CHARACTER(LEN=200) :: chm_rev,cdomain,cexperiment,&  ! used for global attributes
            cinstitute,chostmod

 CHARACTER(LEN=200) :: infile = '#'
 CHARACTER(LEN=200) :: outfile = ' '
 CHARACTER(LEN=30)  :: translation = 'STD'            ! Which FA translation mode to use, STD: Standard old style gl
                                                      !                                   DIRECT_FA2_GRIB2 : New style using
                                                      !                                   EcCodes directly

 INTEGER(KIND=jpim) :: time_unit                      ! Time unit according to GRIB1 table 4
 CHARACTER(LEN=10) :: stepUnits = '#'                 ! Time unit according to GRIB1 table 4

 ! Namelist variables for generating offline surfex forcing
 INTEGER(KIND=jpim) :: forc_interv=1                ! Forcing interval in hours or timesteps (depending on lffmin)
 REAL(KIND=jprb)    :: forc_tstep=3600.             ! Timestep for forcing
 CHARACTER(LEN=6)   :: YFORCING_FILETYPE="NETCDF"   ! output file type:'ASCII ', 'BINARY', 'NETCDF'

 INTEGER(KIND=jpim) :: cape_version                   ! Method of CAPE to be computed

 REAL(KIND=jprb)    :: afull(maxl),bfull(maxl),    &
            ahalf(maxl),bhalf(maxl),               &
            gplat(maxp),gplon(maxp),               &
            sfis(maxp),                            &
            polster_projlat

 REAL(KIND=jprb)    :: rvalue              ! Percentile value for SAL verification
 REAL(KIND=jprb)    :: thres_scale         ! Thereshold scaling number for SAL verification
                                           ! thresh_scale>0, 
                                           ! threshold=("rvalue" percentile of maxval)/thresh_scale
                                           ! thresh_scale<=0, 
                                           ! threshold=abs(thresh_scale) 

 INTEGER(KIND=jpim) :: typeofgp = 2        ! TypeOfGeneratingProcess (GRIB2 code tables 4.3)
 INTEGER(KIND=jpim) :: nobits_default = 16 ! Default number of bits for encoding GRIB
 INTEGER(KIND=jpim) :: imisval             ! Missing value number for bitmap (en)coding
 REAL(KIND=jprb)    :: rmisval =-99999._jprb  ! Missing value number for bitmap (en)coding
 REAL(KIND=jprb)    :: misval              ! Missing value number for SAL verification
 INTEGER(KIND=jpim) :: salff               ! Forecast length for SAL verification, 
                                           ! if GRIB file does not contain proper information. 
 INTEGER(KIND=jpim) :: salmaxobj           ! Maximum objects for SAL
 LOGICAL :: lmisval                        ! Use misval as missing value for basic 
                                           ! xtool operators 
                                           ! (statistics is not calculated in misval points)
 LOGICAL :: lbiper                         ! perform biperiodization when writing FA files
 INTEGER(KIND=jpim) :: nvgrib_nl           ! Compression of FA files:
                                           !   -1: not set (default in code used), 0: none, 2: v0mod GRIB

 CHARACTER(LEN=20)  :: force(10) = '#'     ! Forcing mapping
 INTEGER            :: iforce(10) = -1     ! Forcing mapping
 INTEGER(KIND=jpim) :: fstart(-1:256) = -1 ! Start forecast length for accumulated or max/min values

 INTEGER(jpim)     :: maxfl = 0            ! Maximum number of field lines

 INTEGER(jpim)     :: npts_coast_ex        ! Number of points to exclude along
                                           ! coastlines in case of ECMWF data and usage of LSM.
                                           ! Check merge_ifs.f90 for details

 INTEGER(KIND=jpim) :: uvrelativetogrid=1  ! Output winds relative to projection grid(1) 
                                           ! or geographical coordinates(0)
 INTEGER(KIND=jpim) :: plev(maxplev),nplev ! Input pressure levels to be used for 
                                           ! interpolation to model levels
 LOGICAL :: lfind_plev                     ! Search for pressure levels in the input file

 LOGICAL :: lpp_2d        = .FALSE.        ! Postprocess 2D academic fields
 LOGICAL :: lwrite_pponly = .FALSE.        ! Write only fields from pppkey
 LOGICAL :: linterp_field = .TRUE.         ! Interpolation is done to a field,
                                           ! not to a point
 LOGICAL :: lphys_area    = .FALSE.        ! Only write out the physical model
                                           ! domain nlon - nlon_e 
 LOGICAL :: lnhdyn        = .FALSE.        ! Create and aladin file for NH runs
                                           ! NB !!!! Pressure departure and
                                           ! Vertical divergence are set to zero
 LOGICAL :: lqgp          = .FALSE.        ! Write q in gridpoint space instead of spectral
 LOGICAL :: write_gmt     = .FALSE.        ! 2D postprocessing to .gmt files
 LOGICAL :: ldemand_inside= .TRUE.         ! Demand that all points in the output domain
                                           ! should fit inside the input domain on 
                                           ! interpolation
 LOGICAL :: lcheck_misval = .FALSE.        ! Check input data for missing values
 LOGICAL :: lresample          = .FALSE.   ! Resample to output grid
 CHARACTER(LEN=6) :: lupscale_type = '#'   ! Resample upscale type (MIN/MEAN/MAX)
 LOGICAL :: lignore_duplicates = .FALSE.   ! Ignore duplicated fields
 LOGICAL :: cignore_duplicates = .FALSE.   ! Ignore duplicated fields command-line option
 LOGICAL :: lignore_shortname  = .FALSE.   ! Do not use shortnames at all but stick to indicatorOfParameter
 LOGICAL :: luse_full_name     = .FALSE.   ! Do not use full_name for NETCDF output
 LOGICAL :: lswiconv           = .TRUE.    ! Force soil moisture conversion via
                                           ! Soil Wetness Index
 LOGICAL :: loldtessel         = .FALSE.   ! Host model uses TESSEL instead of HTESSEL (constant wilting point and field capacity)
 LOGICAL :: luse_any_sfc_time  = .FALSE.   ! Copy date/time information for surface fields 
                                           ! from the input file. Allows more flexibility
 LOGICAL :: lskip_surface                  ! Skip surface fields in ECMWF boundary interpolation
 LOGICAL :: latmkey_only                   ! Only output fields given in atmkey namelist part, for aerosol
 LOGICAL :: ldemand_all_levels             ! Allow missing top levels in ECMWF input file 
 LOGICAL :: lpert                          ! Prepare and add perturbation
 LOGICAL :: lpert_fail                     ! Fail if something goes wrong in
                                           ! pert calculations
 LOGICAL :: lmassage                       ! Offer massage on values before output
 LOGICAL :: lincr_to_bg = .FALSE.          ! Prepare BG-AN + BG with possibly different E-zone

 REAL(KIND=jprb)  :: slafk = 1.0           ! Weights for SLAF perturbations
 REAL(KIND=jprb)  :: pert_smooth = 0.0     ! Smoothing factor for SLAF perturbations

 LOGICAL :: change_keys   = .FALSE.
 LOGICAL :: qgropen

 LOGICAL :: do_shp                         ! Correct ps for station height difference

 LOGICAL :: clear_mem_buf                  ! Clear the memory buffer mem when
                                           ! "closing" the buffer with a call to aclose

 LOGICAL :: lclear_mem =.FALSE.            ! Release data stored in the mem buffer
 LOGICAL :: lmakemean_output=.FALSE.       ! Calc stats at output

 LOGICAL :: skipsurfex                     ! Skip conversion of the surfex
                                           ! fields in a combined FA file
 LOGICAL :: lpgdfile = .FALSE.             ! This is a PGD file so do not rotate anything that 
                                           ! looks like a wind field
                                           ! This is due to dirty SURFEX grib1 conventions
! LOGICAL :: lsurfex_single = .FALSE.       ! Assume SURFEX data is double precision

 LOGICAL :: modify_lakes = .FALSE.

 LOGICAL :: use_saved_cadre = .FALSE.

 LOGICAL :: adjust_sst_under_ice

 CHARACTER(len=8) :: sst_is_lsm = 'auto'   ! Specify sst or lsm from input file as land sea mask 
                                           ! or set auto to use sst if the field is from an analysis.

 LOGICAL :: letkf = .FALSE.                ! When true force a grib infile to have a 
 CHARACTER(LEN=20) :: outgeofile           ! given output geometry 

 LOGICAL :: outgeo_from_file               ! Set outgeo from climate_file,
                                           ! override namelist settings

 LOGICAL :: ext_bd_oro = .FALSE.           ! Read orography from an external file in boundary interpolation
 LOGICAL :: lclear_spectral = .TRUE.       ! Clear spectral setup at the end of any2any
                                           ! Set to F will increase speed for multi FA input

 LOGICAL :: lmap2lima = .FALSE.            ! CALL map2lima for aerosol output

 CHARACTER(LEN=16) :: tosp_names(100) = '#'               ! FA names to be identified for statistical processing period
 INTEGER(KIND=JPIM) :: tosp_start = 0                     ! Initial step for the processing period, in the same unit as 
                                                          ! the FA file returns

 CHARACTER(LEN=50) :: climate_file = 'climate_aladin'     ! Name of climate file when creating LBC
 CHARACTER(LEN=20) :: input_format  = 'GRIB'              ! Format of input file
 CHARACTER(LEN=20) :: output_format = 'GRIB2'             ! Format of output file
 CHARACTER(LEN=20) :: output_type = 'NEW'                 ! Type of output, NEW or APPEND
 CHARACTER(LEN=10) :: operator = 'DIFF'                   ! Operation to perform in difference file
 CHARACTER(LEN=20) :: input_source = '#'                  ! Data source for LBC generation ( ECMWF/HIRLAM )
 CHARACTER(LEN=20) :: packingtype = 'grid_ccsds'
 CHARACTER(LEN=50) :: ext_bd_oro_file = 'ext_oro'         ! File name for external boundary orography

 CHARACTER(LEN=1024),DIMENSION(5)  :: merge_ocean_files   ! File names of the ocean models to merge
 CHARACTER(LEN=20),DIMENSION(5)    :: merge_ocean_models  ! Name of the ocean models to merge
 TYPE (geometry) :: outgeo ! Output geometry

 TYPE (grib_api_key), TARGET :: readkey(maxkey)
 TYPE (grib_api_key)  :: exclkey(maxekey)
 TYPE (grib_api_key)  ::  pppkey(maxkey)
 TYPE (grib_api_key)  ::    xkey(maxxkey,2:3)
 TYPE (shortkey) ::  atmkey(max_atmkey)
 TYPE (shortkey) :: mlevkey(max_atmkey)

 TYPE (grib_api_key)  :: outkey
 TYPE (trans)    :: user_trans(maxekey)
 TYPE (nctrans)  :: user_nctrans(maxekey)                 ! Can be used to modify properties, full_name is used as identifier

 TYPE (map_over_lima) :: limap(max_lima_vars)

 namelist /naminterp/outgeo,order,                 &
           printlev,                               &
           lacc2flux, lmergelevs,                  &
           lclimate_fields,lvertices,lhistory,     &
           ikindnc,                                &
           ref_date,ref_hour,ctimeis,              &
           csep,cdatefname,cfiden,cfreq,           &
           chm_rev,cdomain,cexperiment,cinstitute, &
           chostmod,                               &
           istart,istop,jstart,jstop,              &
           climate_file,                           &
           input_format,output_format,             &
           output_type,                            &
           clear_mem_buf,lclear_mem,               &
           lmakemean_output,                       &
           skipsurfex,                             &
           linterp_field,                          &
           lpp_2d,lbiper,nvgrib_nl,                &
           lwrite_pponly,                          &
           lphys_area,                             &
           ldemand_inside,                         &
           lcheck_misval,                          &
           lignore_duplicates,                     &
           lignore_shortname,                      &
           luse_full_name,                         &
           lswiconv,                               &
           loldtessel,                             &
           luse_any_sfc_time,                      &
           lskip_surface,                          &
           latmkey_only,                           &
           ldemand_all_levels,                     &
           lpert,lpert_fail,                       &
           lmassage,lincr_to_bg,                   &
           slafk,pert_smooth,                      &
           lresample,                              &
           lupscale_type,                          &
           lnhdyn,lqgp,                            &
           afull,bfull,ahalf,bhalf,                &
           gplat,gplon,                            &
           readkey,pppkey,atmkey,xkey,             &
           exclkey,                                &
           time_unit,                              &
           stepunits,                              &
           polster_projlat,                        &
           vint_z_order,                           &
           operator,                               &
           thres_scale,rvalue,                     &
           imisval,rmisval,                        &
           nobits_default,packingtype,typeofgp,    &
           outkey,misval,salff,salmaxobj,          &
           mars_oro_param,lmisval,                 &
           change_keys,do_shp,sfis,                &
           user_trans,user_nctrans,input_source,   &
           mlevlist,plevlist,hlevlist,             &
           forc_interv,forc_tstep,                 &
           yforcing_filetype,fstart,maxfl,         &
           npts_coast_ex,                          &
           uvrelativetogrid,                       &
           force,iforce,                           &
           infile,outfile,                         &
           plev,nplev,lfind_plev,                  &
           modify_lakes,use_saved_cadre,           &
           merge_ocean_files, merge_ocean_models,  &
           outgeo_from_file,                       &
           ext_bd_oro,ext_bd_oro_file,             &
           adjust_sst_under_ice,sst_is_lsm,        &
           cape_version,lclear_spectral,           &
           tosp_names,tosp_start,                  &
           letkf,outgeofile,bdmember,ne2ealg,      &
           lmap2lima,limap
 
 ! --------------------------------------------------------
 ! --------------------------------------------------------
 ! --------------------------------------------------------

 CONTAINS
 
 ! --------------------------------------------------------
 ! --------------------------------------------------------
 ! --------------------------------------------------------

 SUBROUTINE init_naminterp
  USE typez,            ONLY : init_geo
  USE grib_api_list,    ONLY : init_grib_api_key

  IMPLICIT NONE

  CALL init_geo(outgeo)

  order    = 0 
  printlev = 1 

  istart   = 0
  istop    = 0
  jstart   = 0
  jstop    = 0

  time_unit = 1
  bdmember  = -1

  ne2ealg   = 1

  polster_projlat = 60._jprb
  
  rvalue      = 0.95_jprb
  thres_scale = 15._jprb

  vint_z_order    = 1

  afull = 0._jprb
  bfull = 0._jprb
  ahalf = 0._jprb
  bhalf = 0._jprb

  CALL init_grib_api_key(outkey)
  CALL init_grib_api_key(maxkey,readkey)
  CALL init_grib_api_key(maxkey,pppkey)
  CALL init_grib_api_key(maxekey,exclkey)
   atmkey = shortkey('#','#',-1,-1,0,.FALSE.,.TRUE.)
  mlevkey = shortkey('#','#',-1,-1,0,.FALSE.,.TRUE.)

  mlevlist = -1
  plevlist = -1
  hlevlist = -1

 !user_trans = trans('#','#','#',0,-1,-1,-1,-1,'#')

  linterp_field  = .TRUE.
  lphys_area     = .FALSE.
  lnhdyn         = .FALSE.
  lqgp           = .FALSE.
  lpp_2d         = .FALSE.
  lbiper         = .TRUE.
  nvgrib_nl      = -1
  lwrite_pponly  = .FALSE.
  write_gmt      = .FALSE.
  ldemand_inside = .TRUE.
  lcheck_misval  = .FALSE.
  lresample      = .FALSE.
  lupscale_type  = '#'
  qgropen        = .FALSE.

  luse_any_sfc_time  = .FALSE.
  lskip_surface      = .FALSE.
  latmkey_only       = .FALSE.
  ldemand_all_levels = .TRUE.
  lpert              = .FALSE.
  lpert_fail         = .TRUE.
  lmassage           = .FALSE.
  lignore_duplicates = .FALSE.
  IF ( cignore_duplicates ) lignore_duplicates = .TRUE.
  luse_full_name     = .FALSE.
  outgeo_from_file   = .FALSE.
  ext_bd_oro         = .FALSE.

  climate_file  = 'climate_aladin'
  input_format  = 'GRIB'
  output_format = 'GRIB2'
  output_type   = 'NEW'
  operator      = 'DIFF'
  input_source  = '#'
  ext_bd_oro_file = 'ext_oro'

  lmisval       = .FALSE.
  clear_mem_buf = .FALSE.
  skipsurfex    = .FALSE.
  lpgdfile      = .FALSE.

  ! SAL settings
  imisval   = -99999
  misval    = -99._jprb
  salff     = -1
  salmaxobj = 500

  !
  ! Extra keys
  !
  change_keys = .FALSE.

  !
  ! Station height correction
  !

  do_shp = .FALSE.
  sfis   = rmisval

  force  = '#'
  iforce = -1
  maxfl  =  0
  npts_coast_ex = 0
  uvrelativetogrid = 1

  ! NETCDF output
  lacc2flux       = .FALSE.
  lmergelevs      = .FALSE.
  lclimate_fields = .FALSE.
  lvertices       = .FALSE.
  lhistory        = .FALSE.
  ikindnc         = 3
  ref_date        = 19500101
  ref_hour        = 0
  ctimeis         = "end"
  csep            = "_"
  cfiden          = ""
  cfreq           = ""
  cdatefname      = "YYYYMMDDHH"
  chm_rev         = ""
  cdomain         = ""
  cexperiment     = ""
  cinstitute      = ""
  chostmod        = ""

  ! SLAF
  slafk = 1.0

  ! Pressure level interpolation
  plev(:) = -1 
  nplev = 0
  lfind_plev = .FALSE.

  modify_lakes = .FALSE.
  use_saved_cadre = .FALSE.

  adjust_sst_under_ice = .TRUE.
  sst_is_lsm = 'auto'

  merge_ocean_files=(/"#","#","#","#","#"/)
  merge_ocean_models=(/"#","#","#","#","#"/)

  !Default CAPE version
  cape_version=0

  letkf = .FALSE.
  outgeofile = '#'  

  RETURN

 END SUBROUTINE init_naminterp
 
 ! --------------------------------------------------------
 ! --------------------------------------------------------
 ! --------------------------------------------------------

 SUBROUTINE check_namelist

 ! Check namelist consistency
 ! This is a very incomplete subroutine
 !

 IMPLICIT NONE

 LOGICAL :: usesub,usegeo

 INTEGER(KIND=jpim ) :: j

 !-------------------------------------

 ! 
 usesub = ( ANY( (/istart,istop,jstart,jstop/) /= 0 ) )

 usegeo = ( ABS(outgeo%south) > 1.e-6_jprb   .OR.  &
            ABS(outgeo%west ) > 1.e-6_jprb   .OR.  &
            ABS(outgeo%north) > 1.e-6_jprb   .OR.  &
            ABS(outgeo%east ) > 1.e-6_jprb               )

 IF ( usesub .AND. usegeo ) THEN
    WRITE(6,*)'Give only geo boundaries or subarea in namelist'
    CALL abort
 ENDIF
 
 IF ( usesub  .AND. lphys_area ) THEN
    WRITE(6,*)'Give only subarea or lphys_area ( -p ) in namelist'
    CALL abort
 ENDIF
 
 ! FA compression
 SELECT CASE (nvgrib_nl)
    CASE(-1)
       ! Not set
    CASE (0, 2)
       ! These are OK
    CASE DEFAULT
       WRITE(6,*) 'Invalid value set for nvgrib_nl: ', nvgrib_nl
       WRITE(6,*) '  Allowed values: 0, 2'
       CALL abort
 ENDSELECT

 ! Count number of pressure levels in plevlist, stop counting at first -1
 nplevlist = 0
 DO j=1, maxl
    IF ( plevlist(j) == -1 ) THEN
       EXIT
    ENDIF
    nplevlist = nplevlist + 1
 ENDDO

 ! Count number of heights in hlevlist, stop counting at first -1
 nhlevlist = 0
 DO j=1, maxl
    IF ( hlevlist(j) == -1 ) THEN
       EXIT
    ENDIF
    nhlevlist = nhlevlist + 1
 ENDDO

 ! Check reference date for netcdf is valid
 IF ( output_format == 'NETCDF' ) THEN
    IF ( ref_date < 10000000 .OR. ref_date > 99991231) THEN
       WRITE(6,*) 'Invalid ref_date (yyyymmdd) set in namelist: ', ref_date
       CALL abort
    ENDIF
    IF ( ref_hour < 0 .OR. ref_hour > 23) THEN
       WRITE(6,*) 'Invalid ref_hour (0-23) set in namelist: ', ref_hour
       CALL abort
    ENDIF
 ENDIF

 ! Does time indicate start, middle or end of interval
 SELECT CASE (TRIM(ctimeis))
    CASE("start", "middle", "end")
       ! These are OK
    CASE DEFAULT
       WRITE(6,*) 'Unsupported ctimeis set in namelist: ', TRIM(ctimeis)
       WRITE(6,*) '  Allowed values: start, middle, end'
       CALL abort
 END SELECT

 ! Has sst_is_lsm a valid default value
 SELECT CASE (TRIM(sst_is_lsm))
    CASE("sst", "lsm", "auto")
       ! These are OK
    CASE DEFAULT
       WRITE(6,*) 'Unsupported value for sst_is_lsm set in namelist: ', TRIM(sst_is_lsm)
       WRITE(6,*) '  Allowed values: sst, lsm, auto'
       CALL abort
 END SELECT

 !
 ! Make input and output format uppercase
 !

 CALL low2up(input_format )
 CALL low2up(output_format)

 IF ( lignore_shortname .AND. output_format == 'GRIB2' ) THEN
    output_format = 'GRIB'
 ENDIF

 END SUBROUTINE check_namelist
 
 ! --------------------------------------------------------
 ! --------------------------------------------------------
 ! --------------------------------------------------------

 SUBROUTINE low2up(s)

  IMPLICIT NONE

  ! Input
  CHARACTER(LEN=*), INTENT(INOUT) :: s

  ! Output
  INTEGER(KIND=jpim) :: i,j
  CHARACTER(LEN=26) :: lc='abcdefghijklmnopqrstuvwxyz'
  CHARACTER(LEN=26) :: uc='ABCDEFGHIJKLMNOPQRSTUVWXYZ'

  !----------------------------------------

  !
  ! Make lowercase uppercase
  !

  DO i=1,LEN(TRIM(s))
  DO j=1,26
     IF ( s(i:i) == lc(j:j) ) THEN
        s(i:i) = uc(j:j)
        EXIT
     ENDIF
  ENDDO
  ENDDO
 
  RETURN

 END SUBROUTINE low2up
 
 ! --------------------------------------------------------
 ! --------------------------------------------------------
 ! --------------------------------------------------------

END MODULE namelist_control
