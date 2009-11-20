MODULE types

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
    ! Aladin specific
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

    INTEGER(KIND=jpim)           :: PPP !  2. Parameter
    INTEGER(KIND=jpim)           :: NNN ! 12. Gridpoint or spectral field 0 = gridpoint, 1 = spectral
    INTEGER(KIND=jpim)           :: INTPM
    CHARACTER(LEN=16) :: name

 END TYPE shortkey

 TYPE gribkey

    !
    ! Gribkey
    !

    INTEGER(KIND=jpim) :: GGG !  1. Table
    INTEGER(KIND=jpim) :: PPP !  2. Parameter
    INTEGER(KIND=jpim) :: LLL !  3. Level
    INTEGER(KIND=jpim) :: TTT !  4. Level type
    INTEGER(KIND=jpim) :: YY  !  5. Year
    INTEGER(KIND=jpim) :: MM  !  6. Month
    INTEGER(KIND=jpim) :: DD  !  7. Day
    INTEGER(KIND=jpim) :: HH  !  8. Hour
    INTEGER(KIND=jpim) :: MN  !  9. Minute
    INTEGER(KIND=jpim) :: FF  ! 10. Time range two
    INTEGER(KIND=jpim) :: F0  ! 11. Time range one, normally = 0
    INTEGER(KIND=jpim) :: NNN ! 12. Gridpoint or spectral field 0 = gridpoint, 1 = spectral
    INTEGER(KIND=jpim) :: POS ! 13. Position in gribfile
    INTEGER(KIND=jpim) :: NACC! 14. Number of accumulated fields
    INTEGER(KIND=jpim) :: NMISS! 15. Number of missing fields

    REAL(KIND=jprb)    :: fmin,fmen,fmax

    CHARACTER(LEN=16) :: name

    LOGICAL :: lwrite = .TRUE.

 END TYPE gribkey   

 TYPE gribhead

    !
    ! Grib header
    !

    INTEGER(KIND=jpim) :: nkey = 0
    INTEGER(KIND=jpim) :: unit = 0

    REAL(KIND=jprb), POINTER :: ahalf(:),bhalf(:),     &
                     afull(:),bfull(:)

    LOGICAL :: allocated    = .FALSE.
    LOGICAL :: key_filled   = .FALSE.
    LOGICAL :: get_vlev     = .TRUE.

    CHARACTER(LEN=200) :: file =' '

    TYPE(geometry)         :: geo
    TYPE(gribkey), POINTER :: key(:)

    REAL(KIND=jprb), POINTER          :: fld(:,:,:)

 END TYPE gribhead


 ! FA 2 GRIB translation

 INTEGER(KIND=jpim), PARAMETER :: full_name_len = 100
 INTEGER(KIND=jpim), PARAMETER :: clen          = 16

 TYPE trans 
         CHARACTER(LEN=clen) :: full_name =' '
         CHARACTER(LEN=clen) :: cpar =' '
         CHARACTER(LEN=clen) :: ctyp =' '
         INTEGER(KIND=jpim)             :: flev = 1
         INTEGER(KIND=jpim)             :: tab = 0
         INTEGER(KIND=jpim)             :: par = 0
         INTEGER(KIND=jpim)             :: lev = 0
         INTEGER(KIND=jpim)             :: typ = 0
         CHARACTER(LEN=full_name_len) :: txt =' '

 END TYPE trans 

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

    geo%latc    = 999.
    geo%lonc    = 999.
    geo%west    = 0.
    geo%south   = 0.
    geo%east    = 0.
    geo%north   = 0.
    geo%dlon    = 0.
    geo%dlat    = 0.
    geo%polon   = 0.
    geo%polat   = 0.
    geo%projlon = 0.
    geo%projlat = 0.
    geo%projlat2= 0.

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
 !------------------------------------------------
 !------------------------------------------------
 !

 SUBROUTINE copy_key(inkey,outkey)

    IMPLICIT NONE

    TYPE(gribkey) :: inkey,outkey

    outkey%ggg = inkey%ggg
    outkey%ppp = inkey%ppp
    outkey%lll = inkey%lll
    outkey%ttt = inkey%ttt
    outkey%yy  = inkey%yy 
    outkey%mm  = inkey%mm 
    outkey%dd  = inkey%dd 
    outkey%hh  = inkey%hh 
    outkey%ff  = inkey%ff 
    outkey%f0  = inkey%f0 
    outkey%nnn = inkey%nnn
    outkey%pos = inkey%pos
    outkey%fmin= inkey%fmin
    outkey%fmen= inkey%fmen
    outkey%fmax= inkey%fmax
    outkey%name= inkey%name

    RETURN

 END SUBROUTINE copy_key

 !
 !------------------------------------------------
 !


END MODULE types
