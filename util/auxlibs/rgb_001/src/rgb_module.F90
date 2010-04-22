MODULE RGB_MODULE

IMPLICIT NONE

SAVE

!**** *RGB_MODULE*  - MODULE OF THE RGB SOFTWARE (Read_Grib_Bdap)
!

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE

!     EXTERNALS.
!     ----------
!     NONE

!     AUTHOR.
!     -------
!        Denis Paradis Meteo France, DSI/DEV

!     MODIFICATIONS.
!     --------------
!        ORIGINAL      :2003-02-04
!                      :2004-02-13  gaussian, spectral and spaceview grids
!                                   introduction (NGRIDDES 2nd dim -> 13)
!
!     ------------------------------------------------------------------


!
!     Integer Kind
!     ------------
!
INTEGER, PARAMETER :: JPIM = SELECTED_INT_KIND(9)
INTEGER, PARAMETER :: JPIB = SELECTED_INT_KIND(12)

!
!     Real Kind
!     ----------
!
INTEGER, PARAMETER :: JPRM = SELECTED_REAL_KIND(6,37)
!
! Attention, si JPRB<8, modifier la valeur de bourrage en cas
!        de presence d'un masque (cf XMASK ci-dessous)
INTEGER, PARAMETER :: JPRB = SELECTED_REAL_KIND(13,300)

!
!
!     The value used at missing data points
!          (for GRIBEX decoding)
!     -------------------------------------
! Integer case (ISEC3(2)):
!
INTEGER          :: MMASK = 2*(2**30-1) + 1
!
! Real case (PSEC3(2)):
REAL (KIND=JPRB) :: XMASK = 1.E100_JPRB

!*
!     ------------------------------------------------------------------
!
!     CONFIGURATION VARIABLES OF THE READ_GRIB_BDAP SOFTWARE
!
!     ------------------------------------------------------------------
!
!     Some parameters
!     ---------------
 
INTEGER, PARAMETER :: JPMAXNFICH =  30 !  Max number of GRIB files to be opened
INTEGER, PARAMETER :: JPMAXNGRID = 100 !  Max number of grids
INTEGER, PARAMETER :: JPMAXNMODE =  50 !  Max number of models
INTEGER, PARAMETER :: JPMAXNPARA =  50 !  Max number of parameters
INTEGER, PARAMETER :: JPXNTABPAR =   4 !  Max number of couples (paramemeter nb,
                                       !  table nb) for one symbolic parameter
INTEGER, PARAMETER :: JPMAXNLEVE =  20 !  Max number of level types
INTEGER, PARAMETER :: JPMAXLFINA =  90 !  Max length of the GRIB files names
                                       !   (with the pathname)
INTEGER, PARAMETER :: JPMAXLGRINA = 12 !  Max length of the symbolic grid name
INTEGER, PARAMETER :: JPMAXLMODNA = 12 !  Max length of the model name
INTEGER, PARAMETER :: JPMAXLPARNA = 12 !  Max length of the parameter name
INTEGER, PARAMETER :: JPMAXLLEVNA = 12 !  Max length of the level type name

! Grid description
INTEGER, PARAMETER :: JPXLAT = 650000  !  Max number of latitudes or max number
!                                      !  of values (Gauss grid/spectral field)
INTEGER, PARAMETER :: JPXLON = 2000    !  Max number of longitudes
INTEGER, PARAMETER :: JPXNIV = 200     !  Max number of levels

!
!     Configuration file (config_rgb) content
 
INTEGER(KIND=JPIM) :: NBFICH                  ! GRIB files number to be opened
INTEGER(KIND=JPIM) :: NBGRID                  ! Grids number
INTEGER(KIND=JPIM) :: NBMODE                  ! Models number
INTEGER(KIND=JPIM) :: NBPARA                  ! Parameters number
INTEGER(KIND=JPIM) :: NBLEVE                  ! Level types number
INTEGER(KIND=JPIM) :: NGRIDDES(JPMAXNGRID,13) ! Description of each grid:
!
! Note that latitudes, longitudes and increments are
!      in millidegrees for all grids.
!
! A/ lat-lon grid,
!   1/ 0 or 10 (rotated) or 20 (stretched) or 30 (rot. and stret.)
!          data representation type (KSEC2(1) in GRIB)
!   2/ latitudes number (Nj)
!   3/ longitudes number (Ni)
!   4/ southest latitude
!   5/ northest latitude
!   6/ westest longitude
!   7/ eastest longitude
!   8/ South-North increment
!   9/ West-East increment
!  10/ Latitude of the southern pole of rotation
!  11/ Longitude of the southern pole of rotation
!  12/ Latitude of the pole of stretching
!  13/ Longitude of the pole of stretching
!
! B/ gaussian grid,
!   1/ 4 or 14 (rotated) or 24 (stretched) or 34 (rot. and stret.)
!      data representation type (KSEC2(1) in GRIB)
!   2/ latitudes number (Nj) for regular grid,
!      total number of grid points for reduced grid
!   3/ longitudes number (Ni) for regular grid,
!      1 for reduced grid
!   4/ southest latitude
!   5/ northest latitude
!   6/ westest longitude
!   7/ eastest longitude
!   8/ Gaussian grid number
!      (nb of parallels between a pole and the Equator)
!   9/ 0 for regular grid, 1 for reduced grid (KSEC2(17))
!  10/ Latitude of the southern pole of rotation
!  11/ Longitude of the southern pole of rotation
!  12/ Latitude of the pole of stretching
!  13/ Longitude of the pole of stretching
!
! C/ spherical harmonic coefficients
!   1/ 50 or 60 (rotated) or 70 (stretched) or 80 (rot. and stret.)
!      data representation type (KSEC2(1) in GRIB)
!   2/ total number of spectral coefficients
!      (T+1)*(T+2)
!   3/ 1
!   4/ truncation number (T)
!   5/ set to 0 (unused)
!   6/ set to 0 (unused)
!   7/ set to 0 (unused)
!   8/ set to 0 (unused)
!   9/ set to 0 (unused)
!  10/ Latitude of the southern pole of rotation
!  11/ Longitude of the southern pole of rotation
!  12/ Latitude of the pole of stretching
!  13/ Longitude of the pole of stretching
!
! D/ space view perspective
!   1/ 90 : data representation type (KSEC2(1) in GRIB)
!   2/ Number of points along the x-axis
!   3/ Number of points along the y-axis
!   4/ latitude of the sub-satellite point (millidegree)
!   5/ longitude of the sub-satellite point (millidegree)
!   6/ X-coordinate of the sub-satellite point
!   7/ Y-coordinate of the sub-satellite point
!   8/ X-coordinate of the origin of the sector image
!   9/ Y-coordinate of the origin of the sector image
!  10/ set to 0 (unused)
!  11/ set to 0 (unused)
!  12/ set to 0 (unused)
!  13/ set to 0 (unused)
!
INTEGER(KIND=JPIM) :: NMODEDES(JPMAXNMODE,6)  ! Description of each model:
                                              ! 1/ identification of center
                                              !    KSEC1(2) in GRIB
                                              ! 2/ sub-center identifier
                                              !    KSEC1(22) in GRIB
                                              ! 3/ min of first interval
                                              ! 4/ max of first interval
                                              ! 5/ min of second interval
                                              !    (not mandatory)
                                              ! 6/ max of second interval
                                              !    (not mandatory)
                                              ! The 2 intervals describe the
                                              ! acceptable values for
                                              ! generating process id number
                                              !    KSEC1(3) in GRIB
INTEGER(KIND=JPIM) :: NPARATIM(JPMAXNPARA)    ! Time range indicator of each
                                              ! symbolic parameter: see
                                              ! KSEC1(18) in GRIBEX (0:forecast;
                                              ! 4:accumulation ...)
INTEGER(KIND=JPIM) :: NPARADES(JPMAXNPARA,2,JPXNTABPAR)
                      ! Description of each symbolic parameter:
                      ! dim2:    1/ version number of the code table2
                      !          2/ parameter indicator
                      ! dim3:    suitable couples (parameter,table) number;
                      !   the 2 values in dim 2 have a sense only if .ne. -1
                      ! (This last dim allows to search the same symb. parameter
                      ! with different parameter number or table number)
INTEGER(KIND=JPIM) :: NLEVEDES(JPMAXNLEVE)    ! Level type indicator

CHARACTER(LEN=JPMAXLFINA)  :: CCNFICH(JPMAXNFICH)    ! GRIB files names
CHARACTER(LEN=JPMAXLGRINA) :: CCNGRID(JPMAXNGRID)    ! symbolic grid names
CHARACTER(LEN=JPMAXLMODNA) :: CCNMODE(JPMAXNMODE)    ! symbolic model names
CHARACTER(LEN=JPMAXLPARNA) :: CCNPARA(JPMAXNPARA)    ! parameter names
CHARACTER(LEN=JPMAXLLEVNA) :: CCNLEVE(JPMAXNLEVE)    ! level type names


!
!          Some GRIB sections lengths
!            (for GRIBEX decoding)
!     -------------------------------------
!
INTEGER, PARAMETER :: JPSEC1=200, JPSEC2=22+JPXLAT
INTEGER, PARAMETER :: JPSEC4=42
!
!     ------------------------------------------------------------------
END MODULE RGB_MODULE
