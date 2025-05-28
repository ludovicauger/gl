MODULE typez

 USE glkind, ONLY: jpim,jprb
#ifdef USE_NETCDF
 USE netcdf
#else
#endif

 INTEGER(KIND=jpim), PARAMETER :: max_map_vars = 5

 !
 ! Definition of types use glkind, only: jpim,jprb
 ! Definition of types used in the gl software
 !

 TYPE levels
    REAL(KIND=jprb), POINTER ::  af(:),bf(:),ah(:),bh(:)
 END TYPE levels

 TYPE point
    REAL(KIND=jprb)    :: ilat,ilon
    REAL(KIND=jprb)    :: lat,lon
    LOGICAL :: inside = .false.
 END TYPE point

 TYPE points
    INTEGER(KIND=jpim) :: maxpoint
    LOGICAL :: nearest   = .true.
    LOGICAL :: calculate = .true.
    LOGICAL :: allocated = .false.
    TYPE (point), POINTER :: p(:)
 END TYPE points

 TYPE map_over_lima
   CHARACTER(LEN=16)  :: faname = '#'
   CHARACTER(LEN=16)  :: use_shortname(max_map_vars) = '#'
   REAL(KIND=jprb)    :: rho,md,sigma
   INTEGER(KIND=jpim) :: n = 0
 END TYPE map_over_lima

 TYPE geometry

    !
    ! Geometry definition
    !

    INTEGER(KIND=jpim) :: nlon,nlat,nlev
    INTEGER(KIND=jpim) :: center,subcenter,process
    INTEGER(KIND=jpim) :: scani_pos,scanj_pos
    INTEGER(KIND=jpim) :: scani_neg

    ! General
    REAL(KIND=jprb)    :: west,south,east,north
    REAL(KIND=jprb)    :: dlon,dlat
    REAL(KIND=jprb)    :: polat,polon
    REAL(KIND=jprb)    :: lonc,latc
    REAL(KIND=jprb)    :: projlat,projlat2,projlon

    ! 
    CHARACTER(LEN=30)  :: gridtype = ''
    CHARACTER(LEN=30)  :: gridtype_output = ''

    ! Staggering

    CHARACTER(LEN=1) :: arakawa ='#'

    !
    ! HARMONIE specific
    !

    INTEGER(KIND=jpim) :: truncx,truncy   ! Spectral truncation
    INTEGER(KIND=jpim) :: cie             ! Flag fort CI (0), CIE gridpoint (1)
                               ! or CIE spectral (-1)
    INTEGER(KIND=jpim) :: nlat_i,nlon_i   ! I length in Y and X direction
    INTEGER(KIND=jpim) :: nlat_e ,nlon_e  ! E length in Y and X direction

    ! Flag 

    LOGICAL :: do_geo = .true.

 END TYPE geometry

 TYPE shortkey

    !
    ! Very short version of gribkey
    ! used for namelist options
    !

    CHARACTER(LEN=30)            :: shortname ! Parameter name
    CHARACTER(LEN=16)            :: faname    ! FA name
    INTEGER(KIND=jpim)           :: pid       ! grib1 parameter id
    INTEGER(KIND=jpim)           :: nnn       ! Gridpoint or spectral field 0 = gridpoint, 1 = spectral
    INTEGER(KIND=jpim)           :: intpm     ! Vertical interpolation method (interpolation/integration)

    LOGICAL :: loptional = .FALSE.
    LOGICAL :: lwrite    = .TRUE.

 END TYPE shortkey

 TYPE grib_api_key

    !
    ! Internal bookkeeping for GRIB/FA/LFI files
    !

    CHARACTER(LEN=35) :: levtype   ! Level type
    CHARACTER(LEN=30) :: shortname ! shortName
    CHARACTER(LEN=16) :: faname    ! FA/lfi name
    CHARACTER(LEN=30) :: unit      ! Parameter unit
    CHARACTER(LEN=99) :: desc      ! Parameter description
    CHARACTER(LEN=70) :: steptype  ! Step type (inst,ave,...)
    CHARACTER(LEN=70) :: stepunits ! Unit of time step

    INTEGER(KIND=jpim) :: pid       ! indicator of Parameter
    INTEGER(KIND=jpim) :: gv        ! Grib version
    INTEGER(KIND=jpim) :: t2v       ! Table 2 version
    INTEGER(KIND=jpim) :: level     ! Level
    INTEGER(KIND=jpim) :: date      ! Date yyyymmdd
    INTEGER(KIND=jpim) :: time      ! Time hhmmss
    INTEGER(KIND=jpim) :: startstep ! Starting forecast step
    INTEGER(KIND=jpim) :: endstep   ! End forecast step
    INTEGER(KIND=jpim) :: nacc      ! Number of accumulated fields
    INTEGER(KIND=jpim) :: miss      ! Number of missing fields
    INTEGER(KIND=jpim) :: pos       ! Position in gribfile ( sort of )
    INTEGER(KIND=jpim) :: nnn       ! Gridpoint or spectral field 0 = gridpoint, 1 = spectral
    INTEGER(KIND=jpim) :: nbit      ! Precision
    INTEGER(KIND=jpim) :: marsType  ! marsType
    INTEGER(KIND=jpim) :: tri       ! TimeRangeIndicator
    INTEGER(KIND=jpim) :: pdtn      ! productDefinitionTemplateNumber
    INTEGER(KIND=jpim) :: member    ! Ensemble member
    INTEGER(KIND=jpim) :: nmember   ! Number of members in the ensemble
    INTEGER(KIND=jpim) :: tmember   ! Type of ensemble forecast
    INTEGER(KIND=jpim) :: nmiss     ! Number of missing values in the field
    INTEGER(KIND=jpim) :: uvrelativetogrid   ! U/V orientation convention 1 relative to grid, 0 relative to true North

    REAL(KIND=jprb)    :: fmin,fmen,fmax,fstd

    LOGICAL :: lwrite    = .TRUE.
    LOGICAL :: loptional = .FALSE.

 END TYPE grib_api_key   

 TYPE fldline
   INTEGER(KIND=jpim)      :: ks,ke                 ! Start and end pointer in the full readkey book keeping
   REAL(KIND=jprb), POINTER :: fld(:,:,:) => NULL() ! Data
 END TYPE fldline

 TYPE grib_api_head

    !
    ! Grib header
    !

    INTEGER(KIND=jpim) :: nkey  = 0, &        ! Number of fields in the file
                          unit  = 0, &        ! grib_api grib file handle
                          idx   = 0, &        ! grib_api index handle
                          u_ind = 0, &        ! Pointer to arbitrary u field
                          v_ind = 0, &        ! Pointer to arbitrary v field
                          o_ind = 0, &        ! Pointer to arbitrary field
                          gh    = 0           ! Copy of the grib message in o_ind

    ! Vertical levels
    REAL(KIND=jprb), POINTER :: ahalf(:) => NULL(),   &
                                bhalf(:) => NULL(),   &
                                afull(:) => NULL(),   &
                                bfull(:) => NULL()

    INTEGER(KIND=jpim) :: iseq  = 0           ! Set to nhead_allocs at allocation so the last allocated field can be found
    LOGICAL :: allocated    = .FALSE.
    LOGICAL :: key_filled   = .FALSE.
    LOGICAL :: get_vlev     = .TRUE.

    CHARACTER(LEN=200) :: fname     = '#'              ! file name

    CHARACTER(LEN=20 ) :: file_type = '#',     &       ! file type
                          framework = 'GL'             ! FA framework
                          
    TYPE(geometry) :: geo,geo_u,geo_v
    TYPE(grib_api_key), POINTER :: key(:) => NULL()

    REAL(KIND=jprb),    POINTER :: fld(:,:,:) => NULL()

    INTEGER(KIND=jpim)          :: ml = 0          ! Max number of lines of fields
    INTEGER(KIND=jpim)          :: nl = 0          ! field line pointer
    INTEGER(KIND=jpim), POINTER :: kl(:) => NULL() ! Pointer from key to fl
    TYPE(fldline),      POINTER :: fl(:) => NULL()

 END TYPE grib_api_head


 ! FA 2 GRIB translation

 INTEGER(KIND=jpim), PARAMETER :: full_name_len = 100
 INTEGER(KIND=jpim), PARAMETER :: clen          = 16

 TYPE trans 
         CHARACTER(LEN=clen) :: full_name = '#'
         CHARACTER(LEN=clen) :: cpar      = '#'
         CHARACTER(LEN=clen) :: ctyp      = '#'
         INTEGER(KIND=jpim)  :: flev      = 1
         INTEGER(KIND=jpim)  :: t2v       = 0
         INTEGER(KIND=jpim)  :: pid       = -1
         INTEGER(KIND=jpim)  :: level     = 0
         CHARACTER(LEN=30)   :: levtype   = '#'
         INTEGER(KIND=jpim)  :: tri       = 0
         CHARACTER(LEN=full_name_len) :: txt =' '
         CHARACTER(LEN=clen) :: unit =' '
 END TYPE trans 
 
 ! FA 2 NETCDF translation

 TYPE nctrans 
         CHARACTER(LEN=clen)          :: full_name =' '          ! Full FA name
         INTEGER(KIND=jpim)           :: uvrelativetogrid = -1   ! valid for output winds relative to projection grid(1), geographical coordinates(0) or irrelevant (-1)
         CHARACTER(LEN=clen)          :: ncname =' '             ! NETCDF name
         CHARACTER(LEN=clen)          :: unit =' '               ! Unit as given in NETCDF file
         CHARACTER(LEN=full_name_len) :: s_name =' '             ! NETCDF short name
         CHARACTER(LEN=full_name_len) :: l_name =' '             ! NETCDF long name
         CHARACTER(LEN=1)             :: lev_type =' '           ! NETCDF level and type
         CHARACTER(LEN=1)             :: positive =' '           ! NETCDF direction of fluxes on output (d|u), when u, flux is multiplied by -1
 END TYPE nctrans 

#ifdef USE_NETCDF
 TYPE netcdf_att_type
         CHARACTER(LEN=NF90_MAX_NAME) :: cname                   ! attribute name
         INTEGER                      :: itype                   ! attribute type, using netcdf types
         CHARACTER(LEN=256)           :: cval                    ! attribute value, character string
         INTEGER(KIND=jpim)           :: ival                    ! attribute value, integer
         REAL(KIND=jprb)              :: zval                    ! attribute value, real
 END TYPE netcdf_att_type
#endif

 TYPE lfi_conf_type
   CHARACTER(LEN=100) :: txt
   CHARACTER(LEN=100) :: com
   INTEGER(KIND=8), POINTER :: val(:) => NULL()
   LOGICAL :: is_written = .FALSE.
 END TYPE lfi_conf_type

 TYPE lfi_header_type
   INTEGER                      :: nc 
   TYPE(lfi_conf_type), POINTER :: conf(:)
 END TYPE lfi_header_type


 CONTAINS 

 !
 !------------------------------------------------------
 !------------------------------------------------------
 !------------------------------------------------------
 !

 SUBROUTINE init_geo(geo)

    !
    ! Clear a geometry type
    !

    IMPLICIT NONE

    TYPE(geometry), INTENT(OUT) :: geo

    geo%nlon       = 0
    geo%nlat       = 0
    geo%nlev       = -1
    geo%gridtype   = '#'
    geo%gridtype_output   = '#'
    geo%center     = 233
    geo%subcenter  = 255
    geo%process    = 40

    geo%scani_pos  = 1
    geo%scanj_pos  = 1
    geo%scani_neg  = 0

    geo%latc    = 999._jprb
    geo%lonc    = 999._jprb
    geo%west    = 0._jprb
    geo%south   = 0._jprb
    geo%east    = 0._jprb
    geo%north   = 0._jprb
    geo%dlon    = 0._jprb
    geo%dlat    = 0._jprb
    geo%polon   = 0._jprb
    geo%polat   = 0._jprb
    geo%projlon = 0._jprb
    geo%projlat = 0._jprb
    geo%projlat2= 0._jprb

    geo%nlon_e  = -1
    geo%nlat_e  = -1
    geo%nlon_i  = -1
    geo%nlat_i  = -1

    geo%truncx  = 0
    geo%truncy  = 0
    geo%cie     = 0
    geo%arakawa = '#'
    
    geo%do_geo = .TRUE.
      
 END SUBROUTINE init_geo

 !
 !------------------------------------------------
 !

END MODULE typez
