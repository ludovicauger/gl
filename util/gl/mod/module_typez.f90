MODULE typez

 USE glkind, ONLY: jpim,jprb

 !
 ! Definition of types use glkind, only: jpim,jprb
 ! Definition of types used in the gl software
 !

 TYPE levels
    REAL(KIND=jprb), POINTER ::  af(:) => NULL(), &
                                 bf(:) => NULL(), &
                                 ah(:) => NULL(), &
                                 bh(:) => NULL()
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

    INTEGER(KIND=jpim) :: nlon,nlat,nlev,projection
    INTEGER(KIND=jpim) :: center,subcenter,process

    ! General
    REAL(KIND=jprb)    :: west,south,east,north
    REAL(KIND=jprb)    :: dlon,dlat
    REAL(KIND=jprb)    :: polat,polon
    REAL(KIND=jprb)    :: lonc,latc
    REAL(KIND=jprb)    :: projlat,projlat2,projlon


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

    INTEGER(KIND=jpim)           :: PPP !  2._jprb Parameter
    INTEGER(KIND=jpim)           :: NNN ! 12._jprb Gridpoint or spectral field 0 = gridpoint, 1 = spectral
    INTEGER(KIND=jpim)           :: INTPM
    CHARACTER(LEN=16) :: name

    LOGICAL :: loptional = .FALSE.

 END TYPE shortkey

 TYPE gribkey

    !
    ! Gribkey
    !

    INTEGER(KIND=jpim) :: GGG    !  1 Table
    INTEGER(KIND=jpim) :: PPP    !  2 Parameter
    INTEGER(KIND=jpim) :: LLL    !  3 Level
    INTEGER(KIND=jpim) :: TTT    !  4 Level type
    INTEGER(KIND=jpim) :: YY     !  5 Year
    INTEGER(KIND=jpim) :: MM     !  6 Month
    INTEGER(KIND=jpim) :: DD     !  7 Day
    INTEGER(KIND=jpim) :: HH     !  8 Hour
    INTEGER(KIND=jpim) :: MN     !  9 Minute
    INTEGER(KIND=jpim) :: FF     ! 10 Time range two
    INTEGER(KIND=jpim) :: F0     ! 11 Time range one, normally = 0
    INTEGER(KIND=jpim) :: NNN    ! 12 Gridpoint or spectral field 0 = gridpoint, 1 = spectral
    INTEGER(KIND=jpim) :: POS    ! 13 Position in gribfile
    INTEGER(KIND=jpim) :: NACC   ! 14 Number of accumulated fields
    INTEGER(KIND=jpim) :: NMISS  ! 15 Number of missing fields
    INTEGER(KIND=jpim) :: NOBITS ! 16 Number of bits in GRIB
    INTEGER(KIND=jpim) :: TRI    ! 17 Time range indicator


    REAL(KIND=jprb)    :: fmin,fmen,fmax,fstd

    CHARACTER(LEN=16) :: name

    LOGICAL :: lwrite    = .TRUE.
    LOGICAL :: loptional = .FALSE.


 END TYPE gribkey   

 TYPE fldline
   INTEGER(KIND=jpim)      :: ks,ke       ! Start and end pointer in the full readkey book keeping
   REAL(KIND=jprb), POINTER :: fld(:,:,:) => NULL() ! Data
 END TYPE fldline

 TYPE gribhead

    !
    ! Grib header
    !

    INTEGER(KIND=jpim) :: nkey = 0
    INTEGER(KIND=jpim) :: unit = 0

    REAL(KIND=jprb), POINTER :: ahalf(:) => NULL(),bhalf(:) => NULL(),     &
                                afull(:) => NULL(),bfull(:) => NULL()

    LOGICAL :: allocated    = .FALSE.
    LOGICAL :: key_filled   = .FALSE.
    LOGICAL :: get_vlev     = .TRUE.

    CHARACTER(LEN=200) :: file =' '

    TYPE(geometry)         :: geo
    TYPE(gribkey), POINTER :: key(:) => NULL()

    REAL(KIND=jprb), POINTER :: fld(:,:,:) => NULL()

    INTEGER(KIND=jpim)          :: ml = 0       ! Max number of lines of fields
    INTEGER(KIND=jpim)          :: nl = 0       ! field line pointer
    INTEGER(KIND=jpim), POINTER :: kl(:) => NULL()        ! Pointer from key to fl
    TYPE(fldline),      POINTER :: fl(:) => NULL()

 END TYPE gribhead


 ! FA 2 GRIB translation

 INTEGER(KIND=jpim), PARAMETER :: full_name_len = 100
 INTEGER(KIND=jpim), PARAMETER :: clen          = 16

 TYPE trans 
         CHARACTER(LEN=clen) :: full_name =' '       ! Full FA name
         CHARACTER(LEN=clen) :: cpar =' '
         CHARACTER(LEN=clen) :: ctyp =' '
         INTEGER(KIND=jpim)             :: flev = 1  ! FA level indicator
         INTEGER(KIND=jpim)             :: tab = 0   ! Table
         INTEGER(KIND=jpim)             :: par = 0   ! Parameter
         INTEGER(KIND=jpim)             :: lev = 0   ! Level
         INTEGER(KIND=jpim)             :: typ = 0   ! Level type
         INTEGER(KIND=jpim)             :: tri = 0   ! Time range indicator
         CHARACTER(LEN=full_name_len)   :: txt =' '
         CHARACTER(LEN=clen)            :: unit =' '

 END TYPE trans 
 
 ! FA 2 NETCDF translation

 TYPE nctrans 
         CHARACTER(LEN=clen) :: full_name =' '             ! Full FA name
         CHARACTER(LEN=clen) :: ncname =' '                ! NETCDF name
         CHARACTER(LEN=clen) :: unit =' '                  ! Unit as given in NETCDF file
         CHARACTER(LEN=full_name_len) :: s_name =' '       ! NETCDF short name
         CHARACTER(LEN=full_name_len) :: l_name =' '       ! NETCDF long name
         CHARACTER(LEN=1)             :: lev_type =' '     ! NETCDF level and type
 END TYPE nctrans 

 TYPE lfi_conf_type
   CHARACTER(LEN=100) :: txt
   CHARACTER(LEN=100) :: com
   INTEGER(KIND=8), POINTER :: val(:) => NULL()
   LOGICAL :: is_written = .FALSE.
 END TYPE lfi_conf_type

 TYPE lfi_header_type
   INTEGER                      :: nc 
   TYPE(lfi_conf_type), POINTER :: conf(:) => NULL()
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
    geo%projection = -1
    geo%center     = -1
    geo%subcenter  = -1
    geo%process    = -1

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
