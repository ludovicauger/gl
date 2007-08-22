MODULE namelist_control

 USE types
 USE griblist, ONLY : maxkey

 IMPLICIT NONE

 SAVE

 INTEGER, PARAMETER :: maxl       = 200  ! Maximum number of levels to be read from namelist
 INTEGER, PARAMETER :: maxp       = 1000 ! Maximum number of points to be read from namelist
 INTEGER, PARAMETER :: max_atmkey = 10   ! Maximum number of extra fields in the
                                         ! atmosphere

 ! Namelist
 INTEGER :: order                          ! Interpolation order, 0 is nearest ,1 is bilinear
 INTEGER :: printlev                       ! Print level 0,1,2
 INTEGER :: istart,istop,jstart,jstop      ! Start and end points of sub area

 ! LFI files does not (yet) contain start time of forecast
 !
 LOGICAL :: lffmin       = .FALSE.         ! Time unit in minutes 
 INTEGER :: lfiyy                          ! lfi year
 INTEGER :: lfimm                          ! lfi month
 INTEGER :: lfidd                          ! lfi day
 INTEGER :: lfihh                          ! lfi hour
 INTEGER :: lfimn                          ! lfi minute
 INTEGER :: lfill                          ! lfi forecast length in hours
 INTEGER :: ffmin                          ! lfi forecast length in minutes used if lffmin = .TRUE.

 REAL    :: afull(maxl),bfull(maxl),    &
            ahalf(maxl),bhalf(maxl),    &
            gplat(maxp),gplon(maxp)

 LOGICAL :: lread_grib    = .TRUE.         ! Input file is a gribfile
 LOGICAL :: lread_fa      = .FALSE.        ! Input file is a FA file
 LOGICAL :: lread_lfi     = .FALSE.        ! Input file is a lfi file
 LOGICAL :: lwrite_grib   = .TRUE.         ! Output file is a gribfile
 LOGICAL :: lwrite_ascii  = .FALSE.        ! Output file is an asciifile
 LOGICAL :: laladin       = .FALSE.        ! Create an aladin file
 LOGICAL :: lecmwf        = .FALSE.        ! Create an aladin file with ECMWF data
 LOGICAL :: lacademic     = .FALSE.        ! Handle academic FA files
 LOGICAL :: lpp_2d        = .FALSE.        ! Postprocess 2D academic fields
 LOGICAL :: lwrite_pponly = .FALSE.        ! Write only fields from pppkey
 LOGICAL :: linterp_field = .TRUE.         ! Interpolation is done to a field,
                                           ! not to a point
 LOGICAL :: lphys_area    = .FALSE.        ! Only write out the physical model
                                           ! domain nlon - nlon_e 
 LOGICAL :: lnhdyn        = .FALSE.        ! Create and aladin file for NH runs
                                           ! NB !!!! Pressure departure and
                                           ! Vertical divergence are set to zero
 LOGICAL :: write_gmt     = .FALSE.        ! 2D postprocessing to .gmt files
 LOGICAL :: lnew_vint     = .FALSE.        ! Use the old vertical interpolation
 LOGICAL :: ldemand_inside= .TRUE.         ! Demand that all points in the output domain
                                           ! should fit inside the input domain on 
                                           ! interpolation
 LOGICAL :: lresample     = .FALSE.        ! Resample to output grid

 CHARACTER(LEN=50) :: climate_file = 'climate_aladin'

 TYPE (geometry) :: outgeo ; SAVE outgeo   ! Output geometry

 TYPE (gribkey)  :: readkey(maxkey)     ; SAVE readkey
 TYPE (gribkey)  ::  pppkey(maxkey)     ; SAVE pppkey
 TYPE (gribkey)  ::  atmkey(max_atmkey) ; SAVE atmkey


 namelist /naminterp/outgeo,order,                 &
           printlev,                               &
           istart,istop,jstart,jstop,              &
           climate_file,                           &
           lwrite_grib,lread_grib,                 &
           lwrite_ascii,                           &
           lread_fa,lread_lfi,                     &
           laladin,lecmwf,                         &
           linterp_field,                          &
           lacademic,lpp_2d,                       &
           lwrite_pponly,                          &
           lphys_area,                             &
           ldemand_inside,                         &
           lresample,                              &
           lnhdyn,lnew_vint,                       &
           afull,bfull,ahalf,bhalf,                &
           gplat,gplon,                            &
           readkey,pppkey,atmkey,                  &
           lfihh,lfimn,                            &
           lfiyy,lfimm,lfidd,lfill,                &
           lffmin,ffmin
 
 ! --------------------------------------------------------
 ! --------------------------------------------------------
 ! --------------------------------------------------------

 CONTAINS
 
 ! --------------------------------------------------------
 ! --------------------------------------------------------
 ! --------------------------------------------------------

 SUBROUTINE init_naminterp
  
  IMPLICIT NONE

  CALL init_geo(outgeo)

  order    = 0 
  printlev = 1 

  istart   = 0
  istop    = 0
  jstart   = 0
  istop    = 0

  lfiyy    = 1111
  lfimm    = 01
  lfidd    = 01
  lfihh    = 00
  lfimn    = 00
  lfill    = 00

  lffmin       = .FALSE.
  ffmin        = 0

  afull = 0.
  bfull = 0.
  ahalf = 0.
  bhalf = 0.

  readkey = gribkey(-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,0,-1,0.,0.,0.,'#',.TRUE.)
   pppkey = gribkey(-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,0,-1,0.,0.,0.,'#',.TRUE.)
   atmkey = gribkey(-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,0,-1,0.,0.,0.,'#',.TRUE.)

  lread_grib     = .TRUE.
  lread_fa       = .FALSE.
  lread_lfi      = .FALSE.
  lwrite_grib    = .TRUE.
  lwrite_ascii   = .FALSE.
  laladin        = .FALSE.
  lecmwf         = .FALSE.
  linterp_field  = .TRUE.
  lphys_area     = .FALSE.
  lnhdyn         = .FALSE.
  lacademic      = .FALSE.
  lpp_2d         = .FALSE.
  lwrite_pponly  = .FALSE.
  write_gmt      = .FALSE.
  lnew_vint      = .FALSE.
  ldemand_inside = .TRUE.
  lresample      = .FALSE.

  climate_file = 'climate_aladin'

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

 !-------------------------------------

 ! 
 usesub = ( ANY( (/istart,istop,jstart,jstop/) /= 0 ) ) 

 usegeo = ( ABS(outgeo%south) > 1.e-6   .OR.  &
            ABS(outgeo%west ) > 1.e-6   .OR.  &
            ABS(outgeo%north) > 1.e-6   .OR.  &
            ABS(outgeo%east ) > 1.e-6               )

 IF ( usesub .AND. usegeo ) THEN
    WRITE(6,*)'Give only geo boundaries or subarea in namelist'
    CALL abort
 ENDIF
 
 IF ( usesub  .AND. lphys_area ) THEN
    WRITE(6,*)'Give only subarea or lphys_area ( -p ) in namelist'
    CALL abort
 ENDIF

 IF ( lwrite_ascii ) lwrite_grib  = .FALSE.
 
 END SUBROUTINE check_namelist
 
 ! --------------------------------------------------------
 ! --------------------------------------------------------
 ! --------------------------------------------------------

END MODULE namelist_control
