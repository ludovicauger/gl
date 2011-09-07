SUBROUTINE WRITE_FORCING(YFORCING_FILETYPE,YEAR,MONTH,DAY,TIME,NPOINTS,NTIMES,ZTSTEPFRC,& 
                         ZCO2, ZDIR_SW, ZSCA_SW, ZLW, ZWINDSPEED, ZWINDDIR,&
                         ZRAIN, ZSNOW, ZTA, ZQA, ZPS, ZZREF, ZUREF, ZZS,&
                         ZLON, ZLAT)

!----------------------------
!!
!!    PURPOSE
!!    -------
!!   This subroutine writes the input files for offline run
!!
!!    METHOD
!!    ------
!!   
!!
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!
!!    P. LeMoigne                  Meteo-France
!!
!!    MODIFICATION
!!    ------------
!!
!!    Original     06/06
!!                 04/11 T. Aspelien  Separated in stand alone routine and adjusted to be used for gl
!!
!----------------------------------------------------------------------------
!
USE MODD_CSTS
USE MODD_TYPE_DATE_SURF, ONLY : DATE_TIME
USE MODE_POS_SURF
USE glkind, only: jpim,jprb

!
USE MODD_SURF_CONF, ONLY : CPROGNAME
USE MODI_CREATE_FILE
USE MODN_IO_OFFLINE
USE MODI_SUNPOS
USE MODI_WRITE_SURF
USE MODI_WRITE_NETCDF
!
!----------------------------------------------------------------------------
!
!*    0.     Declaration of parameters
!            -------------------------
!      
IMPLICIT NONE
!
#ifdef SFX_NETCDF
include 'netcdf.inc'
#endif
!----------------------------------------------------------------------------
!
CHARACTER(LEN=6)  ,INTENT(IN)           :: YFORCING_FILETYPE     ! output file type:'ASCII ', 'BINARY', 'NETCDF'
INTEGER(KIND=JPIM),INTENT(IN)           :: YEAR
INTEGER(KIND=JPIM),INTENT(IN)           :: MONTH
INTEGER(KIND=JPIM),INTENT(IN)           :: DAY
REAL(KIND=JPRB)   ,INTENT(IN)           :: TIME
INTEGER(KIND=JPIM),INTENT(IN)           :: NPOINTS               ! number of forcing points
INTEGER(KIND=JPIM),INTENT(IN)           :: NTIMES                ! number of forcing time-step in input file
REAL(KIND=JPRB)  ,INTENT(IN)            :: ZTSTEPFRC             ! time step of atmospheric forcing (s)
!
REAL(KIND=JPRB), DIMENSION(NTIMES,NPOINTS),INTENT(IN)    :: ZCO2      ! CO2 concentration (kg/m3) 
REAL(KIND=JPRB), DIMENSION(NTIMES,NPOINTS),INTENT(IN)    :: ZDIR_SW   ! Solar direct   radiation (W/m2)
REAL(KIND=JPRB), DIMENSION(NTIMES,NPOINTS),INTENT(IN)    :: ZSCA_SW   ! Solar diffused radiation (W/m2)
REAL(KIND=JPRB), DIMENSION(NTIMES,NPOINTS),INTENT(IN)    :: ZLW       ! Longwave radiation (W/m2)
REAL(KIND=JPRB), DIMENSION(NTIMES,NPOINTS),INTENT(IN)    :: ZWINDSPEED! Wind speed (m/s)
REAL(KIND=JPRB), DIMENSION(NTIMES,NPOINTS),INTENT(IN)    :: ZWINDDIR  ! Wind dir. (deg. from N, clockwise)
REAL(KIND=JPRB), DIMENSION(NTIMES,NPOINTS),INTENT(IN)    :: ZRAIN     ! rain rate (kg/m2/s)
REAL(KIND=JPRB), DIMENSION(NTIMES,NPOINTS),INTENT(IN)    :: ZSNOW     ! snow rate (kg/m2/s)
REAL(KIND=JPRB), DIMENSION(NTIMES,NPOINTS),INTENT(IN)    :: ZTA       ! temperature (K)
REAL(KIND=JPRB), DIMENSION(NTIMES,NPOINTS),INTENT(IN)    :: ZQA       ! humidity (kg/m3)
REAL(KIND=JPRB), DIMENSION(NTIMES,NPOINTS),INTENT(IN)    :: ZPS       ! pressure (Pa)
REAL(KIND=JPRB), DIMENSION(NPOINTS),INTENT(IN)   :: ZZREF     ! height of temperature forcing (m)
REAL(KIND=JPRB), DIMENSION(NPOINTS),INTENT(IN)   :: ZUREF     ! height of wind forcing (m)
REAL(KIND=JPRB), DIMENSION(NPOINTS),INTENT(IN)   :: ZZS       ! orography (m)
REAL(KIND=JPRB), DIMENSION(NPOINTS),INTENT(IN)   :: ZLON      ! longitude (degrees)
REAL(KIND=JPRB), DIMENSION(NPOINTS),INTENT(IN)   :: ZLAT      ! latitude  (degrees)
!
!----------------------------------------------------------------------------
!      
!*    1.     Declaration of variables
!            ------------------------
!
CHARACTER(LEN=9), PARAMETER                  :: YFILE_PARA    = 'PARAMS.nc'
CHARACTER(LEN=10), PARAMETER                 :: YFILE_FORCING_OUT = 'FORCING.nc'
!
CHARACTER(LEN=6)                             :: YPROG = 'OFFLIN'
!
CHARACTER(LEN=100)                           :: YCOMMENT = ' '
CHARACTER(LEN=100)                           :: OUT_FORMAT=""
CHARACTER(LEN=100)                           :: OUT_FORMAT2=""
!
TYPE (DATE_TIME)                             :: TDTCUR
!
INTEGER(KIND=JPIM)                           :: IFILE_ID
INTEGER(KIND=JPIM)                           :: IVAR_ID
INTEGER(KIND=JPIM)                           :: IRES
INTEGER(KIND=JPIM)                           :: IRET
INTEGER(KIND=JPIM),DIMENSION(3)              :: JDIM,IDDIM,IDIMS,IDATE
INTEGER(KIND=JPIM),DIMENSION(2)              :: KDDIM,KDIMS
INTEGER(KIND=JPIM),DIMENSION(1)              :: JDDIM
CHARACTER(LEN=100) ,DIMENSION(3)             :: YNAME_DIM
CHARACTER(LEN=100) ,DIMENSION(2)             :: YATT_TITLE,YATT
!
!
REAL(KIND=JPRB), DIMENSION(:),  ALLOCATABLE  :: ZZENITH, ZAZIM, ZTSUN
!
INTEGER(KIND=JPIM)                           :: JT ! loop counter on times
REAL(KIND=4), DIMENSION(:), ALLOCATABLE      :: ZF ! field to write
INTEGER(KIND=JPIM)                           :: ILUNAM, ILUOUT
LOGICAL                                      :: GFOUND

TDTCUR%TDATE%YEAR=YEAR
TDTCUR%TDATE%MONTH=MONTH
TDTCUR%TDATE%DAY=DAY
TDTCUR%TIME=TIME

WRITE(OUT_FORMAT,'(A,I10.10,A)')  '(',NPOINTS,'(F15.8))'
WRITE(OUT_FORMAT2,'(A,I10.10,A)') '(',NPOINTS,'(F20.5))'

!      
!        solar time computation
!               ----------------------

CPROGNAME="OFFLINE"

CALL ALLOC_SURFEX(1)
CALL GOTO_SURFEX(1,.TRUE.)
CALL OPEN_NAMELIST("OFFLINE",ILUNAM)

CALL INI_CSTS
! 
ALLOCATE(ZTSUN(NPOINTS))
ALLOCATE(ZZENITH(NPOINTS))
ALLOCATE(ZAZIM(NPOINTS))
!
CALL SUNPOS ( TDTCUR%TDATE%YEAR, TDTCUR%TDATE%MONTH, TDTCUR%TDATE%DAY, TDTCUR%TIME, ZLON, ZLAT, ZTSUN, ZZENITH, ZAZIM)
CALL CLOSE_NAMELIST("OFFLINE",ILUNAM)
!
!----------------------------------------------------------------------------
!
IF (YFORCING_FILETYPE == 'BINARY') THEN
  !      
  !*    Writing in binary files
  !     -----------------------
  !
  ALLOCATE(ZF(NPOINTS))
  !
  CALL OPEN_CLOSE_BIN_ASC_FORC('CONF ','BINARY',NPOINTS,'W')
  CALL OPEN_CLOSE_BIN_ASC_FORC('OPEN ','BINARY',NPOINTS,'W')
  !* configuration file is written for both BINARY and ASCII forcing file types
  WRITE(261,*) 'N' !for the forcing swap: set Y to swap, N not to swap
  WRITE(261,*) NPOINTS
  WRITE(261,*) NTIMES
  WRITE(261,*) ZTSTEPFRC
  WRITE(261,*) TDTCUR%TDATE%YEAR
  WRITE(261,*) TDTCUR%TDATE%MONTH
  WRITE(261,*) TDTCUR%TDATE%DAY
  WRITE(261,*) TDTCUR%TIME
  WRITE(261,FMT=TRIM(OUT_FORMAT)) ZLON
  WRITE(261,FMT=TRIM(OUT_FORMAT)) ZLAT
  WRITE(261,FMT=TRIM(OUT_FORMAT)) ZZS
  WRITE(261,FMT=TRIM(OUT_FORMAT)) ZZREF
  WRITE(261,FMT=TRIM(OUT_FORMAT)) ZUREF
  !

  DO JT=1,NTIMES
    ZF = ZTA(JT,:)
    WRITE(250,REC=JT) ZF(:)
    ZF = ZQA(JT,:)
    WRITE(251,REC=JT) ZF(:)
    ZF = ZWINDSPEED(JT,:)
    WRITE(252,REC=JT) ZF(:)
    ZF = ZLW(JT,:)
    WRITE(253,REC=JT) ZF(:)
    ZF = ZDIR_SW(JT,:)
    WRITE(254,REC=JT) ZF(:)
    ZF = ZSCA_SW(JT,:)
    WRITE(255,REC=JT) ZF(:)
    ZF = ZRAIN(JT,:)
    WRITE(256,REC=JT) ZF(:)
    ZF = ZSNOW(JT,:)
    WRITE(257,REC=JT) ZF(:)
    ZF = ZPS(JT,:)
    WRITE(258,REC=JT) ZF(:)
    ZF = ZWINDDIR(JT,:)
    WRITE(259,REC=JT) ZF(:)
    ZF = ZCO2(JT,:)
    WRITE(260,REC=JT) ZF(:)
  END DO
  CALL OPEN_CLOSE_BIN_ASC_FORC('CLOSE','BINARY',NPOINTS,'W')
  !
  DEALLOCATE(ZF)
  !
  !----------------------------------------------------------------------------
  !
ELSE IF (YFORCING_FILETYPE == 'ASCII ') THEN
  !      
  !*    5.     Writing in ASCII files
  !            ----------------------
  !
  CALL OPEN_CLOSE_BIN_ASC_FORC('CONF ','ASCII ',NPOINTS,'W')
  CALL OPEN_CLOSE_BIN_ASC_FORC('OPEN ','ASCII ',NPOINTS,'W')
  !* configuration file is written for both BINARY and ASCII forcing file types
  WRITE(261,*) NPOINTS
  WRITE(261,*) NTIMES
  WRITE(261,*) ZTSTEPFRC
  WRITE(261,*) TDTCUR%TDATE%YEAR
  WRITE(261,*) TDTCUR%TDATE%MONTH
  WRITE(261,*) TDTCUR%TDATE%DAY
  WRITE(261,*) TDTCUR%TIME
  WRITE(261,FMT=TRIM(OUT_FORMAT)) ZLON
  WRITE(261,FMT=TRIM(OUT_FORMAT)) ZLAT
  WRITE(261,FMT=TRIM(OUT_FORMAT)) ZZS
  WRITE(261,FMT=TRIM(OUT_FORMAT)) ZZREF
  WRITE(261,FMT=TRIM(OUT_FORMAT)) ZUREF
  !
  !* writes forcing in ASCII files
  DO JT=1,NTIMES
    WRITE(UNIT=250,FMT=TRIM(OUT_FORMAT2)) ZTA(JT,:)
    WRITE(UNIT=251,FMT=TRIM(OUT_FORMAT2)) ZQA(JT,:)
    WRITE(UNIT=252,FMT=TRIM(OUT_FORMAT2)) ZWINDSPEED(JT,:)
    WRITE(UNIT=253,FMT=TRIM(OUT_FORMAT2)) ZLW(JT,:)
    WRITE(UNIT=254,FMT=TRIM(OUT_FORMAT2)) ZDIR_SW(JT,:)
    WRITE(UNIT=255,FMT=TRIM(OUT_FORMAT2)) ZSCA_SW(JT,:)
    WRITE(UNIT=256,FMT=TRIM(OUT_FORMAT2)) ZRAIN(JT,:)
    WRITE(UNIT=257,FMT=TRIM(OUT_FORMAT2)) ZSNOW(JT,:)
    WRITE(UNIT=258,FMT=TRIM(OUT_FORMAT2)) ZPS(JT,:)
    WRITE(UNIT=259,FMT=TRIM(OUT_FORMAT2)) ZWINDDIR(JT,:)
    WRITE(UNIT=260,FMT=TRIM(OUT_FORMAT2)) ZCO2(JT,:)
  END DO
  CALL OPEN_CLOSE_BIN_ASC_FORC('CLOSE','ASCII ',NPOINTS,'W')
  !
  !----------------------------------------------------------------------------
  !
ELSE IF (YFORCING_FILETYPE == 'NETCDF') THEN
#ifdef SFX_NETCDF
  !      
  !*    4.     Writing of PARAMS.nc file
  !            -------------------------
  !
  !----------------------------------------------------------------------------
  !      
  !        4.1    define dimensions
  !               -----------------
  !
  IDIMS(1) = NPOINTS
  IDIMS(2) = 100
  IDIMS(3) = 3  
  !
  !----------------------------------------------------------------------------
  !      
  !        4.2    define dimension names
  !               ----------------------
  !
  YNAME_DIM(1) = 'Number_of_points'
  YNAME_DIM(2) = 'Character_dimension'
  YNAME_DIM(3) = 'Date_dimension'
  !
  !----------------------------------------------------------------------------
  !      
  !        4.3    create file
  !               -----------
  !
  CALL CREATE_FILE(YFILE_PARA,IDIMS,YNAME_DIM,IFILE_ID,IDDIM) 
  !
  !----------------------------------------------------------------------------
  ! 
  !        4.4    Write file 
  !               -----------
  !
  
  ! Set date in integer array   
  IDATE(1)=TDTCUR%TDATE%YEAR
  IDATE(2)=TDTCUR%TDATE%MONTH
  IDATE(3)=TDTCUR%TDATE%DAY

  CALL WRITE_NETCDF(IFILE_ID,'DIM_FULL','full_dimension ',NPOINTS)
  CALL WRITE_NETCDF(IFILE_ID,'DTCUR-TDATE','Current_date',IDATE,IDDIM(3))
  CALL WRITE_NETCDF(IFILE_ID,'DTCUR-TIME','Current_time',TDTCUR%TIME)
  CALL WRITE_NETCDF(IFILE_ID,'ZREF','Reference_Height         ',ZZREF,IDDIM(1))
  CALL WRITE_NETCDF(IFILE_ID,'UREF','Reference_Height_for_Wind',ZUREF,IDDIM(1))

  IRET=NF_CLOSE(IFILE_ID)
  !
  !----------------------------------------------------------------------------
  !      
  !----------------------------------------------------------------------------
  !      
  !*       5.     Writing of FORCING.nc file
  !               --------------------------
  !
  !----------------------------------------------------------------------------
  !      
  !        5.1    define dimensions
  !               -----------------
  !
  KDIMS(1) = NTIMES    ! time dimension
  KDIMS(2) = NPOINTS   ! space dimension
  JDDIM(1) = 0      
  !
  !----------------------------------------------------------------------------
  !      
  !        5.2    define dimension names
  !               ----------------------
  !
  YNAME_DIM(1) = 'number_of_time_steps'
  YNAME_DIM(2) = 'number_of_grid_points'
  !
  !----------------------------------------------------------------------------
  !      
  !        5.3    create file
  !               -----------
  !
  CALL CREATE_FILE(YFILE_FORCING_OUT,KDIMS,YNAME_DIM(1:2),IFILE_ID,IDDIM)
  !
  !----------------------------------------------------------------------------
  !      
  !        5.4    Write into forcing file
  !               -----------------------
  !
  !
  ! SCALAR VARIABLES
  !
  YATT_TITLE(1) = 'unit'
  YATT      (1) = '-'
  !

  CALL WRITE_NETCDF(IFILE_ID,'NB_TIMESTP','number_of_time_step',NTIMES)
  !
  YATT      (1) = 's'
  !
  CALL WRITE_NETCDF(IFILE_ID,'FORC_TIME_STEP','forcing time step',ZTSTEPFRC)
  !
  ! 1D VARIABLES WITH 1 COMMENT
  !
  CALL WRITE_NETCDF(IFILE_ID,'TSUN','current sun time',ZTSUN , IDDIM(2))
  CALL WRITE_NETCDF(IFILE_ID,'ZS','surface orography' ,ZZS   , IDDIM(2))
  CALL WRITE_NETCDF(IFILE_ID,'LON','longitudes'       ,ZLON  , IDDIM(2))
  CALL WRITE_NETCDF(IFILE_ID,'LAT','latitudes'        ,ZLAT  , IDDIM(2))
  !
  !
  ! 2D VARIABLES WITH 2 COMMENTS
  !
  YATT_TITLE(1) = 'measurement height' 
  YATT      (1) = '2m'
  YATT_TITLE(2) = 'unit'
  YATT      (2) = 'K'
  CALL WRITE_NETCDF(IFILE_ID,'TA','air temperature',ZTA,IDDIM(1),IDDIM(2),YATT_TITLE(1:2),YATT(1:2))
  !
  YATT_TITLE(1) = 'measurement height' 
  YATT      (1) = '2m'
  YATT_TITLE(2) = 'unit'
  YATT      (2) = 'Kg/Kg'
  CALL WRITE_NETCDF(IFILE_ID,'QA','air specific humidity',ZQA,IDDIM(1),IDDIM(2),YATT_TITLE(1:2),YATT(1:2))
  !
  YATT_TITLE(1) = 'measurement height' 
  YATT      (1) = '10m'
  YATT_TITLE(2) = 'unit'
  YATT      (2) = 'm/s'
  CALL WRITE_NETCDF(IFILE_ID,'WIND','wind speed',ZWINDSPEED,IDDIM(1),IDDIM(2),YATT_TITLE(1:2),YATT(1:2))
  !
  !
  ! 2D VARIABLES WITH 1 COMMENT
  !
  YATT_TITLE(1) = 'unit' 
  YATT      (1) = 'W/m2'
  CALL WRITE_NETCDF(IFILE_ID,'DIR_SW','downward direct shortwave radiation',ZDIR_SW,IDDIM(1),IDDIM(2),YATT_TITLE(1:1),YATT(1:1))
  !
  YATT_TITLE(1) = 'unit' 
  YATT      (1) = 'W/m2'
  CALL WRITE_NETCDF(IFILE_ID,'SCA_SW','downward diffuse shortwave radiation',ZSCA_SW,IDDIM(1),IDDIM(2),YATT_TITLE(1:1),YATT(1:1))
  !
  YATT_TITLE(1) = 'unit' 
  YATT      (1) = 'W/m2'
  CALL WRITE_NETCDF(IFILE_ID,'LW','downward longwave radiation',ZLW,IDDIM(1),IDDIM(2),YATT_TITLE(1:1),YATT(1:1))
  !
  YATT_TITLE(1) = 'UNIT' 
  YATT      (1) = 'Pa'
  CALL WRITE_NETCDF(IFILE_ID,'PS','surface pressure',ZPS,IDDIM(1),IDDIM(2),YATT_TITLE(1:1),YATT(1:1))
  !
  YATT_TITLE(1) = 'UNIT' 
  YATT      (1) = 'Kg/m2/s'
  CALL WRITE_NETCDF(IFILE_ID,'RAIN','rainfall rate',ZRAIN,IDDIM(1),IDDIM(2),YATT_TITLE(1:1),YATT(1:1))
  !
  YATT_TITLE(1) = 'UNIT' 
  YATT      (1) = 'Kg/m2/s'
  CALL WRITE_NETCDF(IFILE_ID,'SNOW','snowfall rate',ZSNOW,IDDIM(1),IDDIM(2),YATT_TITLE(1:1),YATT(1:1))
  !
  YATT_TITLE(1) = 'UNIT' 
  YATT      (1) = 'Kg/m3'
  CALL WRITE_NETCDF(IFILE_ID,'CO2','CO2 concentration',ZCO2,IDDIM(1),IDDIM(2),YATT_TITLE(1:1),YATT(1:1))
  YATT_TITLE(1) = 'UNIT' 
  YATT      (1) = 'deg'
  CALL WRITE_NETCDF(IFILE_ID,'DIR','wind direction',ZWINDDIR,IDDIM(1),IDDIM(2),YATT_TITLE(1:1),YATT(1:1))
  !
  !              2.4 closing file
  !                  ------------
  !
  IRET=NF_CLOSE(IFILE_ID)
#else
  WRITE(*,*) 'NETCDF interface is not compiled. You must compile with -DSFX_NETCDF to enable this.'
  STOP
#endif
ELSE
  WRITE(*,*) ' ABORT: CHECK YFORCING_FILETYPE '
  STOP
ENDIF

DEALLOCATE(ZTSUN)
DEALLOCATE(ZZENITH)
DEALLOCATE(ZAZIM)

END SUBROUTINE WRITE_FORCING

