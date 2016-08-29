MODULE MW_CLEARSKY_OBERROR_MOD
!
! Purpose.
! --------
!
! Define situation-dependent and satellite-dependent observation errors
! for clear-sky microwave observations.

! Author.
! -------
!
! H. Lawrence *ECMWF* 19-Dec-2014 

! Modifications.
! --------------

!----------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE RTTOV_CONST, ONLY: INST_ID_AMSUA, PLATFORM_NAME,  NPLATFORMS 
USE YOMANCS  , ONLY : RMDI
USE YOMLUN    , ONLY: NULOUT
USE YOMSATS   , ONLY: MSENSOR_CHANCOUNT
USE YOMCOSJO  , ONLY: ROERR_RAD1C
USE YOMMP0    , ONLY: MYPROC
USE MPL_MODULE, ONLY: MPL_BROADCAST

IMPLICIT NONE

SAVE
PRIVATE

TYPE T_AMSUA_OBERR
  INTEGER (KIND=JPIM) :: ISERIES 
  INTEGER (KIND=JPIM) :: ISATID
  REAL    (KIND=JPRB),POINTER :: OBERR(:) ! noise term for observation error

END TYPE T_AMSUA_OBERR

TYPE (T_AMSUA_OBERR), ALLOCATABLE :: AMSUA_OBERR (:)  ! Sensor Information Array


PUBLIC MW_CLEARSKY_OBERROR_INIT, MW_CLEARSKY_OBERROR_CALC

CONTAINS

! -------------------------------------------------------------
! Initialise satellite-dependent observation errors
! -------------------------------------------------------------
SUBROUTINE MW_CLEARSKY_OBERROR_INIT(KSERIES_AMSUA,KRTID_AMSUA)

! Set default observation errors to values set in defrun
! Read AMSU-A observation error files and store observation error values to the amsua_oberr structure

! in/out variables
INTEGER(KIND=JPIM), INTENT(IN) :: KSERIES_AMSUA(:) ! array of satellite series ids for all AMSU-A's 
                                                   ! (=1 noaa, = 10 metop, =9 eos)
INTEGER(KIND=JPIM), INTENT(IN) :: KRTID_AMSUA(:) ! array of satellite numbers for all AMSU-A's (=15 for noaa-15 etc.)

! local variables
 INTEGER(KIND=JPIM) :: INAMSUA ! number of AMSUA instruments
INTEGER (KIND=JPIM) :: INCHAN_AMSUA ! number of channels on AMSUA (= 15) 
INTEGER(KIND=JPIM) :: ISERIES ! satellite series id for a given instrument, used in a loop
INTEGER(KIND=JPIM) :: ISATID  ! satellite number of a given instrument, used in a loop
INTEGER(KIND=JPIM) :: I, J ! loop variables

! variables for constructing the filename
CHARACTER (LEN=2)  :: CL_SATID ! satellite number converted to a string
CHARACTER (LEN=256):: CL_FILENAME 

! variables for reading the files
INTEGER(KIND=JPIM) :: IOERR ! variable set to 1 if ob error file can not be read, 0 if it can
INTEGER(KIND=JPIM) :: IFILEID ! integer allocated to the filename
CHARACTER(LEN=120) :: CLRECORD 
INTEGER(KIND=JPIM) :: IOS, ITAG
INTEGER(KIND=JPIM) :: ICHAN_AMSUA ! an AMSU-A channel number, read from the file
REAL(KIND=JPRB)    :: ZERR_NOISE ! corresponding noise value, read from the file

REAL(KIND=JPRB)    :: ZHOOK_HANDLE


IF (LHOOK) CALL DR_HOOK('MW_CLEARSKY_OBERROR_INIT',0,ZHOOK_HANDLE)

IFILEID = 78
INCHAN_AMSUA = MSENSOR_CHANCOUNT(INST_ID_AMSUA) ! number of channels for AMSUA
INAMSUA = SIZE(KSERIES_AMSUA) ! number of AMSUA instruments

! Assign observation error defaults from values defined in defrun

ALLOCATE(AMSUA_OBERR(INAMSUA))

DO I = 1, INAMSUA ! loop over all amsu-a instruments

  ISERIES = KSERIES_AMSUA(I)
  ISATID = KRTID_AMSUA(I)

   
  AMSUA_OBERR(I)%ISERIES = ISERIES
  AMSUA_OBERR(I)%ISATID = ISATID
  ALLOCATE(AMSUA_OBERR(I)%OBERR(INCHAN_AMSUA))
ENDDO


! read observation error files on processor 1

IF(MYPROC.EQ.1) THEN  

  WRITE(NULOUT,'(A,i3,A)') 'Reading ', INAMSUA,' observation error files for AMSUA...'

  DO I = 1, INAMSUA ! loop over all AMSU-A instruments

    ISERIES = KSERIES_AMSUA(I)
    ISATID = KRTID_AMSUA(I)
    AMSUA_OBERR(I)%OBERR(1:INCHAN_AMSUA) = ROERR_RAD1C(INST_ID_AMSUA,1:INCHAN_AMSUA)

    ! construct filename for the given satellite

    ! Test isatid and convert to string 
    IF( ISATID < 10 .AND. ISATID > 0 ) THEN
      ! one digit
      WRITE(CL_SATID,'(i1)') ISATID
    ELSEIF( ISATID >= 10 .AND. ISATID < 99 ) THEN
      ! two digits
      WRITE(CL_SATID,'(i2)') ISATID
    ELSE
      ! ERROR and exit
      WRITE(NULOUT,"('invalid isatid: ', i4)") ISATID
      WRITE (NULOUT,*) ' Error in constructing Satellite Error File Name! Using defaults'
      CYCLE
    ENDIF

    ! Test platform number
    IF( ISERIES <= 0 .OR. ISERIES > NPLATFORMS ) THEN
      ! ERROR and exit
      WRITE(NULOUT,"('invalid platform number: ', i4)") ISERIES
      WRITE (NULOUT,*) ' Error in constructing Satellite Error File Name! Using defaults'
      CYCLE
    ENDIF

    ! if satid and series are ok create the file name "mw_clearsky_error_platformname_satellitenumber_amsua"
    CL_FILENAME = 'mw_clearsky_error_' // &
          & TRIM(PLATFORM_NAME(ISERIES)) // &
          & '_'                           // &
          & TRIM(CL_SATID)         // &
          & '_amsua'

    ! check the file exists   
    OPEN (IFILEID, FILE = TRIM(CL_FILENAME), STATUS = 'old', IOSTAT = IOERR)

    IF (IOERR /= 0) THEN
      WRITE (NULOUT,*) ' No amsua observation error file ' // TRIM(CL_FILENAME) // ' found! Using defaults'  
      CYCLE
    ENDIF

    ! if file exists, open file and read input values to the amsua_oberr structure

    WRITE(NULOUT,*) 'Reading AMSUA observation error file ', CL_FILENAME
    READ (IFILEID,*) ! read header line
    IOS=0
    DO WHILE (IOS == 0)
      READ(IFILEID,'(a120)',IOSTAT=IOS) CLRECORD
      IF(IOS == 0) THEN
        READ(CLRECORD,*,IOSTAT=IOS) ICHAN_AMSUA, ZERR_NOISE
        AMSUA_OBERR(I)%OBERR(ICHAN_AMSUA) = ZERR_NOISE
      ENDIF
    ENDDO

    CLOSE(IFILEID)

  ENDDO

ENDIF

! broadcast new observation errors from processor 1 to other processors
DO I = 1, INAMSUA ! loop over all amsu-a instruments
  ITAG = 34579 + I
  CALL MPL_BROADCAST(AMSUA_OBERR(I)%OBERR(:), KTAG=ITAG,CDSTRING="MW_CLEARSKY_OBERROR_MOD:MW_CLEARSKY_OBERROR_INIT:oberr")
ENDDO

! display observation error noise terms for each AMSU-A instrument in the output

DO I = 1, INAMSUA

  WRITE(NULOUT,*) 'Chan Obs_error_noise_term'
  DO J = 1, INCHAN_AMSUA
    WRITE(NULOUT,'(i4,1x,f7.3)') J, AMSUA_OBERR(I)%OBERR(J)
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('MW_CLEARSKY_OBERROR_INIT',1,ZHOOK_HANDLE)
END SUBROUTINE MW_CLEARSKY_OBERROR_INIT
! --------------------------------------------------------------

! -------------------------------------------------------------
! Compute the situation-dependent observation errors
! -------------------------------------------------------------
SUBROUTINE MW_CLEARSKY_OBERROR_CALC(KCHAN, KAMSUA, PLS5, PCI5, PTS5, PLWP_OBS, PTAUSFC, PSNOW_DEPTH, PERR_FINAL, PERR_SIT)

! calculate the situation-dependent terms of the observation errors for AMSU-A channels 5 - 8 and combine with noise terms

INTEGER(KIND=JPIM), INTENT(IN) :: KCHAN ! AMSU-A channel number of the input observation
INTEGER(KIND=JPIM), INTENT(IN) :: KAMSUA ! id for the AMSU-A instrument of the input observation (defined in surad.F90)
REAL(KIND=JPRB), INTENT(IN)    :: PLS5 ! land fraction
REAL(KIND=JPRB), INTENT(IN)    :: PCI5 ! sea-ice fraction
REAL(KIND=JPRB), INTENT(IN)    :: PTS5 ! skin temperature
REAL(KIND=JPRB), INTENT(IN)    :: PLWP_OBS ! liquid water path
REAL(KIND=JPRB), INTENT(IN)    :: PTAUSFC ! surface-to-space transmittance
REAL(KIND=JPRB), INTENT(IN)    :: PSNOW_DEPTH ! snow depth (cm)
REAL(KIND=JPRB), INTENT(OUT)   :: PERR_FINAL ! final observation error
REAL(KIND=JPRB), INTENT(OUT)   :: PERR_SIT ! situation-dependent observation error term including emissivity and cloud terms

REAL(KIND=JPRB)    :: ZERR_SURF, ZERR_LWP ! emissivity and cloud liquid water path error terms
REAL(KIND=JPRB)    :: ZERR_NOISE ! instrument noise term of the observation error
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('MW_CLEARSKY_OBERROR_CALC',0,ZHOOK_HANDLE)


PERR_SIT = 0.0_JPRB ! situation-dependent terms are set to zero for channels 1-4, 6 - 14

ZERR_NOISE = AMSUA_OBERR(KAMSUA)%OBERR(KCHAN)

! calculate situation-dependent observation error terms (emissivity and liquid water path errors) for channels 5 - 8
! see EUMETSAT fellowship report no. 34 for derivations

IF ( KCHAN>=5 .AND. KCHAN<9 ) THEN

  IF( PLS5 /= RMDI .AND. PCI5 /= RMDI ) THEN
  ! lsm and seaice not null

    ! lwp and surface emissivity error terms
    IF(PLS5 < 0.01_JPRB .AND. PCI5 < 0.01_JPRB) THEN
      IF(PTS5 >= 271.45_JPRB) THEN
          ! open sea with no seaice

        ZERR_SURF = 0.015_JPRB ! estimated uncertainty in emissivity for sea
                                    
        ! calculate liquid water path error
        ! relationship determined empirically from standard deviation of first guess departures
        IF( PLWP_OBS /= RMDI .AND. PLWP_OBS > 0.00_JPRB ) THEN
          IF(KCHAN==5) THEN
            ZERR_LWP = 2.00_JPRB*(PLWP_OBS**2) + 0.79_JPRB*PLWP_OBS ! error due to undetected cloud/precipitation
          ELSEIF(KCHAN==6) THEN
            ZERR_LWP = 0.54_JPRB*(PLWP_OBS**2) + 0.30_JPRB*PLWP_OBS
          ELSEIF(KCHAN==7) THEN
            ZERR_LWP = 0.20_JPRB*PLWP_OBS
          ELSE
            ZERR_LWP = 0.00_JPRB
          ENDIF
        ELSE
          ZERR_LWP = 0.00_JPRB
        ENDIF

      ELSE
        ! open sea with possible undetected sea ice
        ZERR_LWP = 0.00_JPRB
        ZERR_SURF = 0.050_JPRB ! estimated uncertainty in emissivity for seaice
      ENDIF
    ELSEIF(PCI5 < 0.01_JPRB .AND. PLS5 >= 0.01_JPRB) THEN
      ! land and coast with no seaice
      ZERR_LWP = 0.00_JPRB
      IF(PSNOW_DEPTH /= RMDI .AND. PSNOW_DEPTH < 1.00_JPRB) THEN
        ZERR_SURF = 0.022_JPRB ! estimated uncertainty in emissivity for snow-free land
      ELSE
        ZERR_SURF = 0.050_JPRB  ! estimated uncertainty in emissivity for snow-covered land
      ENDIF
    ELSE
      ! seaice or seaice/sea mix or seaice/land mix
      ZERR_LWP = 0.00_JPRB
      ZERR_SURF = 0.05_JPRB ! use estimated uncertainty in emissivity for seaice (highest value)
    ENDIF

  ELSE ! lsm or tsfc not available
    ZERR_LWP = 0.00_JPRB
    ZERR_SURF = 0.05_JPRB ! use estimated uncertainty in emissivity for seaice (highest value)

  ENDIF! lsm and tsfc not rmdi

  ! combine emissivity errors and lwp errors 
  ! emissivity error term derived from simplified radiative transfer equations eg see English et al IEEE TGRS 2008
  PERR_SIT = SQRT((ZERR_SURF*PTS5*(PTAUSFC**2))**2 + ZERR_LWP**2)

ENDIF

! combine noise and situation-dependent terms

PERR_FINAL = SQRT(ZERR_NOISE**2 + PERR_SIT**2)



IF (LHOOK) CALL DR_HOOK('MW_CLEARSKY_OBERROR_CALC',1,ZHOOK_HANDLE)
END SUBROUTINE MW_CLEARSKY_OBERROR_CALC
! --------------------------------------------------------------

END MODULE MW_CLEARSKY_OBERROR_MOD
