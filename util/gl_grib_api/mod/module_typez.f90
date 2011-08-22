MODULE typez

 USE glkind, ONLY: jpim,jprb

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

 TYPE geometry

    !
    ! Geometry definition
    !

    INTEGER(KIND=jpim) :: nlon,nlat,nlev
    INTEGER(KIND=jpim) :: center,subcenter,process
    INTEGER(KIND=jpim) :: scani_pos,scanj_pos

    ! General
    REAL(KIND=jprb)    :: west,south,east,north
    REAL(KIND=jprb)    :: dlon,dlat
    REAL(KIND=jprb)    :: polat,polon
    REAL(KIND=jprb)    :: lonc,latc
    REAL(KIND=jprb)    :: projlat,projlat2,projlon

    ! 
    CHARACTER(LEN=20)  :: gridtype = ''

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

    CHARACTER(LEN=20)            :: shortname ! Parameter name
    CHARACTER(LEN=16)            :: faname    ! FA name
    INTEGER(KIND=jpim)           :: pid       ! grib1 parameter id
    INTEGER(KIND=jpim)           :: nnn       ! Gridpoint or spectral field 0 = gridpoint, 1 = spectral
    INTEGER(KIND=jpim)           :: intpm     ! Vertical interpolation method (interpolation/integration)

    LOGICAL :: loptional = .FALSE.

 END TYPE shortkey

 TYPE grib_api_key

    !
    ! Internal bookkeeping for GRIB/FA/LFI files
    !

    CHARACTER(LEN=25) :: levtype   ! Level type
    CHARACTER(LEN=20) :: shortname ! shortName
    CHARACTER(LEN=16) :: faname    ! FA/lfi name

    INTEGER(KIND=jpim) :: pid       ! indicator of Parameter
    INTEGER(KIND=jpim) :: gv        ! Grib version
    INTEGER(KIND=jpim) :: t2v       ! Table 2 version
    INTEGER(KIND=jpim) :: level     ! Level
    INTEGER(KIND=jpim) :: date      ! Date
    INTEGER(KIND=jpim) :: time      ! Time
    INTEGER(KIND=jpim) :: startstep ! Starting forecast step
    INTEGER(KIND=jpim) :: endstep   ! End forecast step
    INTEGER(KIND=jpim) :: nacc      ! Number of accumulated fields
    INTEGER(KIND=jpim) :: miss      ! Number of missing fields
    INTEGER(KIND=jpim) :: pos       ! Position in gribfile ( sort of )
    INTEGER(KIND=jpim) :: nnn       ! Gridpoint or spectral field 0 = gridpoint, 1 = spectral
    INTEGER(KIND=jpim) :: nbit      ! Precision
    INTEGER(KIND=jpim) :: marsType  ! marsType

    REAL(KIND=jprb)    :: fmin,fmen,fmax,fstd

    LOGICAL :: lwrite    = .TRUE.
    LOGICAL :: loptional = .FALSE.

 END TYPE grib_api_key   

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
    REAL(KIND=jprb), POINTER :: ahalf(:),bhalf(:),     &
                                afull(:),bfull(:)

    LOGICAL :: allocated    = .FALSE.
    LOGICAL :: key_filled   = .FALSE.
    LOGICAL :: get_vlev     = .TRUE.

    CHARACTER(LEN=200) :: fname     = '#'              ! file name

    CHARACTER(LEN=20 ) :: file_type = '#',     &       ! file type
                          framework = 'ALD'            ! FA framework
                          
    TYPE(geometry),     POINTER :: geo,geo_u,geo_v
    TYPE(grib_api_key), POINTER :: key(:)

    !REAL(KIND=jprb),    POINTER :: fld(:,:,:)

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
         CHARACTER(LEN=20)   :: shortname = '#'
         CHARACTER(LEN=20)   :: levtype   = '#'
         INTEGER(KIND=jpim)  :: level     = 0
         CHARACTER(LEN=full_name_len) :: txt =' '
 END TYPE trans 

END MODULE typez
