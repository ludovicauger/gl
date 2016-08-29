PROGRAM eda_rad_scale
! 
! Program to convert "ES" fields to "SES" fields for
! radiances, ie scale EDA-based standard-deviations of
! radiances according to statistics derived from FG-departures.
! The program requires the ES fields as input, together with a
! file specifying the scaling (output from eda_rad_coefs).
! 
! The scaling file (ccalfile) determines the sophistication of the
! scaling. If columns with lat_south and lat_north are provided,
! then these are used to specify zones with different scaling
! (with a 2*lat_halo transition zone). If a column lsm (land/sea
! mask) is given, different scaling by land/sea values is done
! (and an input land sea mask file clsmfile consistent with the input ES
! file is required). Both can be combined.
!
! The min_scale and max_scale values provide minimum and maximum values
! for allowed scaling. default_scale is used for channels for which nothing
! is defined. general_scale is a general scale applied to everything
! in addition to the scaling defined through the scaling file.
!
! If lsm is used for different scaling the scaling actually used is selected
! as follows: If something (land or sea) is specified in the scaling file
! for one channel then these values are used, subject to min_scale and 
! max_scale. If only one of land or sea are giving a value larger than 
! min_scale then this value is also applied to the other area (as these 
! values tend to be similar). If no values are found (neither land nor sea)
! for a particular channel are region, the default scale is used.
!
! For consistency with calc_radiance_fields, the mapping between
! channel numbers and sensors/channels is done through the namelist
! "INPUT" in the namelist input file scale_eda_radiances.inp, in blocks like:
! req(1)%satid = 209        ! BUFR satellite ID, here NOAA-18
! req(1)%sensor = 3         ! RTTOV sensor ID, here AMSU-A
! req(1)%channel = 5,6,7    ! Channel numbers (optional - if ommitted all 
!                           ! channels are calculated)
! req(1)%outchannel = 1,2,3 ! Channel numbers in output GRIB file (optional),
!                           ! If present, channel/outchannel need to be
!                           ! specified for all instruments

! Niels Bormann, July 2012
!------------------------------------------------------------------

USE grib_api

USE parkind1, Only : jpim, jprb
USE eda_rad_aux,  Only : maxchans, rad_request, data_frame,      &
 &                   read_data_frame, dealloc_data_frame
USE yomhook,  Only : lhook, dr_hook

IMPLICIT none

! Some parameters


INTEGER(KIND=jpim), PARAMETER  :: lun = 15
INTEGER(KIND=jpim), PARAMETER  :: maxinst = 100 ! Maximum number of 
                                ! instruments this program can handle
INTEGER(KIND=jpim), PARAMETER  :: maxlat = 10   ! Maximum number of 
                                ! latitude bands

REAL(KIND=jprb), PARAMETER     :: minland = 0.5_jprb
REAL(KIND=jprb), PARAMETER     :: missing_scale = -999.99_jprb

INTEGER(KIND=jpim)  :: numberOfPoints, numberOfPoints_lsm, idx, igrib
INTEGER(KIND=jpim)  :: ifile, ifileout
INTEGER(KIND=jpim)  :: paramid

INTEGER(KIND=jpim)  :: ninst ! Number of sensors used
INTEGER(KIND=jpim)  :: iinst, jchan
INTEGER(KIND=jpim)  :: maxoutchan
INTEGER(KIND=jpim)  :: i
INTEGER(KIND=jpim)  :: j, jrow, jlat, jlatinc
INTEGER(KIND=jpim)  :: nlat
INTEGER(KIND=jpim)  :: nrows
INTEGER(KIND=jpim)  :: iret
INTEGER(KIND=jpim)  :: ichan, isensor, iscale, ilsm, ilat_south, ilat_north
INTEGER(KIND=jpim)  :: outchannel
INTEGER(KIND=JPIM)                            :: plpresent, nb_pl
INTEGER(KIND=JPIM), DIMENSION(:), ALLOCATABLE :: pl
REAL(KIND=jprb) :: latitudeoffirstgridpointindegrees
REAL(KIND=jprb) :: scalej, scalejp
LOGICAL :: litem

! Land sea mask
REAL(KIND=jprb), DIMENSION(:), ALLOCATABLE:: lsms

! Spread values
REAL(KIND=jprb), DIMENSION(:), ALLOCATABLE:: tbes

! Latitude values
REAL(KIND=jprb), DIMENSION(:), ALLOCATABLE:: lats

! Calibration/scaling values
TYPE(data_frame)   :: stats

! Latitudes defining the latitude bands used for scaling
REAL(KIND=jprb), DIMENSION(maxlat)  :: lat_north, lat_south

REAL(KIND=jprb) :: zhook_handle

CHARACTER(LEN=256)  :: header

TYPE channel_sensor_lut
  INTEGER(KIND=jpim)  :: satid 
  INTEGER(KIND=jpim)  :: sensor
  INTEGER(KIND=jpim)  :: chan
  REAL(KIND=jprb)     :: default_scale
  REAL(KIND=jprb), DIMENSION(:), POINTER :: scale_land
  REAL(KIND=jprb), DIMENSION(:), POINTER :: scale_sea
END TYPE channel_sensor_lut
TYPE(channel_sensor_lut), DIMENSION(:), ALLOCATABLE :: cslut

! Namelist variables
TYPE(rad_request), DIMENSION(maxinst) :: req
CHARACTER(LEN=256)  :: cesfile     ! Input file with unscaled spread
CHARACTER(LEN=256)  :: clsmfile    ! Input file with land sea mask
CHARACTER(LEN=256)  :: ccalfile    ! Input file with scaling coefficients
CHARACTER(LEN=256)  :: coutput     ! Output file with scaled spread
REAL(KIND=jprb)     :: general_scale = 1.3_jprb ! Appied everywhere on top
REAL(KIND=jprb)     :: min_scale = 1.3_jprb ! Minimum scaling to be used
REAL(KIND=jprb)     :: max_scale = 3.0_jprb ! Maximum scaling to be used
REAL(KIND=jprb)     :: default_scale = 1.5_jprb ! Used if nothing specified
REAL(KIND=jprb)     :: lat_halo = 5.0_jprb  ! Perform linear transition between
CHARACTER(LEN=25)   :: char1
                                       ! scaling models over +-lat_halo

NAMELIST /input/ cesfile, clsmfile, ccalfile, coutput, req, &
 &               min_scale, max_scale, lat_halo

!===============================================================

IF (LHOOK) CALL DR_HOOK('SCALE_EDA_RADIANCES',0,ZHOOK_HANDLE)

!----------------------------------------------------------------------
!                  1. Define channel look up table 
!                     (as in calc_radiance_field)
!                 ---------------------------------------
!----------------------------------------------------------------------

req(:)%satid      = -9
req(:)%sensor     = -9
req(:)%platformid = -9
req(:)%satno      = -9
req(:)%rtidx      = -9
req(:)%zenith     = 0.0_JPRB
req(:)%lcloud     = .False.
req(:)%laerosol   = .False.
DO iinst = 1, maxinst
  req(iinst)%channel    = -9
  req(iinst)%outchannel = -9
  req(iinst)%default_scale = default_scale
END DO
coutput      = "ses.grb"
clsmfile     = "none"

OPEN(Unit = lun, File = 'eda_rad_scale.inp', Form = 'FORMATTED', &
     Status = 'OLD')
READ(lun,input)
CLOSE(lun)

min_scale = min_scale/general_scale
max_scale = max_scale/general_scale

! ninst is the highest index with a valid Satid/sensor request
! Also check whether any output channel is given
ninst = 0
maxoutchan = 0
DO iinst = 1, maxinst
  IF(req(iinst)%sensor /= -9)THEN
    ninst = iinst
    DO jchan = 1, maxchans
      IF(req(iinst)%channel(jchan) /= -9 .AND.   &
       & req(iinst)%outchannel(jchan) <= 0)THEN
        PRINT*, 'Incomplete channel mapping channel -> outchannel '
        PRINT*, 'for instrument',iinst
        PRINT*, 'Please check.'
        STOP
      END IF
    END DO
    IF(maxoutchan < MAXVAL(req(iinst)%outchannel, DIM=1))THEN
      maxoutchan = MAXVAL(req(iinst)%outchannel, DIM=1)
    ENDIF 
  END IF
END DO

IF(maxoutchan <= 0)THEN
  PRINT*, 'No sensible output channels specified.'
  PRINT*, 'Please review req structure.'
  STOP
ENDIF

! Channel look-up structure

ALLOCATE(cslut(maxoutchan))
cslut%sensor = -9; cslut%satid = -9; cslut%chan = -9

DO iinst = 1, ninst
  DO jchan = 1, maxchans
    IF(req(iinst)%channel(jchan) /= -9 )THEN
      cslut(req(iinst)%outchannel(jchan))%satid  = req(iinst)%satid
      cslut(req(iinst)%outchannel(jchan))%sensor = req(iinst)%sensor
      cslut(req(iinst)%outchannel(jchan))%chan   = req(iinst)%channel(jchan)
      cslut(req(iinst)%outchannel(jchan))%default_scale = req(iinst)%default_scale(jchan)/general_scale
    ENDIF
  END DO
END DO

!----------------------------------------------------------------------
!                  2. Read scaling file
!                 ----------------------
!----------------------------------------------------------------------

Print*, 'Reading scaling data from ',TRIM(ccalfile)

CALL read_data_frame(ccalfile, stats)

IF(stats%ncol ==0)THEN
  PRINT*, 'WARNING: File not found - using default scaling for everything!'
ENDIF

ichan = -1; isensor = -1; ilsm = -1; iscale = -1
ilat_south = -1; ilat_north = -1
DO i = 1, stats%ncol
  char1=stats%col_names(i)
! SELECT CASE(stats%col_names(i))
!   CASE ('chan')
IF(char1(1:4)=='chan')THEN
      ichan = i
!   CASE ('sensor','sensor@hdr')
ELSEIF(char1(1:6)=='sensor')THEN
      isensor = i
!   CASE ('lsm')
ELSEIF(char1(1:3)=='lsm')THEN
      ilsm = i
!   CASE ('lat_south')
ELSEIF(char1(1:9)=='lat_south')THEN
      ilat_south = i
!   CASE ('lat_north')
ELSEIF(char1(1:9)=='lat_north')THEN
      ilat_north = i
!   CASE ('scale')
ELSEIF(char1(1:5)=='scale')THEN
      iscale = i
! END SELECT
ENDIF
END DO
IF(stats%ncol > 0 .AND. ANY((/ichan,isensor,iscale/) == -1))THEN
  PRINT*, 'Required column not provided in '//TRIM(ccalfile)
  STOP
ENDIF
! ilsm = -1 indicates that land/sea mask not required

!----------------------------------------------------------------------
!                  3. Work out sorted list of latitude bands given
!                 ------------------------------------------------
!----------------------------------------------------------------------

IF(ilat_south > 0 .AND. ilat_north > 0)THEN   ! Zones provided
  nlat = 0
  DO i = 1, stats%nrow
    IF(nlat > 0)THEN
      IF(ALL(lat_south(1:nlat) /= stats%val(ilat_south,i)))THEN
        IF(ANY(lat_south(1:nlat) < stats%val(ilat_south,i)))THEN
          jlat = MAXLOC(lat_south(1:nlat), &
           &   MASK = lat_south(1:nlat) < stats%val(ilat_south,i), DIM = 1)
        ELSE
          jlat = 0
        ENDIF
        DO j = nlat+1, jlat+2, -1
          lat_south(j) = lat_south(j-1)
          lat_north(j) = lat_north(j-1)
        END DO
        lat_south(jlat+1) =  stats%val(ilat_south,i)
        lat_north(jlat+1) =  stats%val(ilat_north,i)
        nlat = nlat + 1
      ENDIF
    ELSE
      nlat = 1
      lat_south(nlat) = stats%val(ilat_south,i)
      lat_north(nlat) = stats%val(ilat_north,i)
    ENDIF
  END DO

  ! Add bands if poles are not covered
  IF(lat_south(1) > -90.0_JPRB)THEN
    DO j = nlat+1, 2, -1
      lat_south(j) = lat_south(j-1)
      lat_north(j) = lat_north(j-1)
    END DO
    lat_south(1) = -90.0_JPRB
    lat_north(1) = lat_south(2)
    nlat = nlat + 1
  ENDIF
  IF(lat_north(nlat) < 90.0_JPRB)THEN
    lat_north(nlat+1) = 90.0_JPRB
    lat_south(nlat+1) = lat_north(nlat)
    nlat = nlat + 1
  ENDIF
ELSE
  ! Use one global zone
  nlat = 1
  lat_south(1) = -90.0_JPRB
  lat_north(1) = 90.0_JPRB
ENDIF

! Allocate scaling arrays, and set to missing
DO jchan = 1, maxoutchan
  ALLOCATE(cslut(jchan)%scale_land(nlat))
  ALLOCATE(cslut(jchan)%scale_sea(nlat))
  cslut(jchan)%scale_land = missing_scale
  cslut(jchan)%scale_sea  = missing_scale
END DO

!----------------------------------------------------------------------
!                  4. Fill scale data LUT
!                 -------------------------------------------
!----------------------------------------------------------------------

! The following will pick the last channel/sensor it finds.
! As the scaling-values are the same for different satellites,
! it doesn't matter which one gets picked.
DO jchan = 1, maxoutchan
  IF(cslut(jchan)%sensor /= -9)THEN
    DO jrow = 1, stats%nrow
      IF(       INT(stats%val(isensor,jrow)) == cslut(jchan)%sensor  &
       &  .AND. INT(stats%val(ichan,jrow))   == cslut(jchan)%chan)THEN
        jlat = -1
        DO j = 1, nlat
          IF(       stats%val(ilat_south,jrow) == lat_south(j) &
           &  .AND. stats%val(ilat_north,jrow) == lat_north(j))THEN 
            jlat = j
            EXIT
          ENDIF
        END DO
        IF( jlat > 0 )THEN
          IF( ilsm > 0)THEN
            IF( stats%val(ilsm,jrow) < minland)THEN
              cslut(jchan)%scale_sea(jlat) = &
               &     Min(stats%val(iscale,jrow), max_scale)
            ELSE
              cslut(jchan)%scale_land(jlat) = &
               &     Min(stats%val(iscale,jrow), max_scale)
            ENDIF
          ELSE
            cslut(jchan)%scale_sea(jlat) = &
             &     Min(stats%val(iscale,jrow), max_scale)
          ENDIF
        ENDIF
      ENDIF
    END DO
    ! Scales can often be too small, especially when the spread-skill
    ! relationship is not good, so these cases need to be excluded.
    ! If a sensible scale is provided each for land and sea, then
    ! apply to land/sea, respectively. If only one of them is
    ! sensible, apply everywhere, regardless of land or sea. 
    ! If none are sensible, use minimum scaling value.
    WHERE(      cslut(jchan)%scale_land /= missing_scale &
     &    .AND. cslut(jchan)%scale_land < min_scale )
      cslut(jchan)%scale_land = min_scale
    ENDWHERE
    WHERE(      cslut(jchan)%scale_sea /= missing_scale &
     &    .AND. cslut(jchan)%scale_sea < min_scale )
      cslut(jchan)%scale_sea = min_scale
    ENDWHERE
    WHERE(      cslut(jchan)%scale_land >= min_scale &
     &    .AND. cslut(jchan)%scale_sea < min_scale)
      cslut(jchan)%scale_sea = cslut(jchan)%scale_land
    ENDWHERE
    WHERE(      cslut(jchan)%scale_sea >= min_scale &
     &    .AND. cslut(jchan)%scale_land < min_scale)
      cslut(jchan)%scale_land = cslut(jchan)%scale_sea
    ENDWHERE
  ENDIF
  ! Default scale for anything that hasn't been filled
  WHERE( cslut(jchan)%scale_land == missing_scale)
    cslut(jchan)%scale_land = cslut(jchan)%default_scale
  ENDWHERE
  WHERE( cslut(jchan)%scale_sea == missing_scale)
    cslut(jchan)%scale_sea = cslut(jchan)%default_scale
  ENDWHERE
  ! General inflation
  cslut(jchan)%scale_land = cslut(jchan)%scale_land * general_scale
  cslut(jchan)%scale_sea  = cslut(jchan)%scale_sea * general_scale
END DO


!----------------------------------------------------------------------
!                  5. Read land sea mask
!                     (if required)
!                 ----------------------
!----------------------------------------------------------------------

IF(ilsm > 0)THEN
  ! Land-sea mask - select lsm=172
  PRINT*, 'Reading lsm=172'
  CALL grib_index_create(idx,clsmfile,'paramId,level')
  CALL grib_index_select(idx,'paramId',172)
  CALL grib_index_select(idx,'level',0)
  CALL grib_new_from_index(idx,igrib)
  CALL grib_get_size(igrib,'values',numberOfPoints_lsm)
  ALLOCATE(lsms(numberOfPoints_lsm))
  CALL grib_get(igrib,'values',lsms)
ELSE
  PRINT*, 'No land/sea mask used.'
ENDIF

!----------------------------------------------------------------------
!                  6. Loop through spread data and scale
!                 --------------------------------------
!----------------------------------------------------------------------

CALL grib_open_file(ifileout,coutput,'w')

CALL grib_open_file(ifile, cesfile,'r')
CALL grib_new_from_file(ifile,igrib, iret)
CALL grib_get_size(igrib,'values',numberOfPoints)
IF(ilsm > 0)THEN
  IF(numberOfPoints /= numberOfPoints_lsm)THEN
    PRINT*, 'Number of grid points in LSM file does not match' 
    PRINT*, 'spread file.'
    STOP
  ENDIF
ELSE
  ALLOCATE(lsms(numberOfPoints))
  lsms = 0.0_JPRB
ENDIF
ALLOCATE(lats(numberOfPoints))
ALLOCATE(tbes(numberOfPoints))

! Work out latitudes
!-------------------
! The number of points per parallel
CALL grib_get(igrib,'PLPresent',plpresent)

IF(plpresent /= 1)THEN
  PRINT*, 'Cannot work out latitudes: PL not present in spread file.'
  STOP
ENDIF
CALL grib_get_size(igrib,'pl',nb_pl)
ALLOCATE(pl(nb_pl))
CALL grib_get(igrib,'pl',pl)
CALL grib_get(igrib,'latitudeOfFirstGridPointInDegrees',latitudeOfFirstGridPointInDegrees)

! Calculate latitude values
j = 1
DO i = 1, nb_pl
  lats(j:j+pl(i)-1) = latitudeOfFirstGridPointInDegrees &
   &                  * (1.0_JPRB - 2.0_JPRB*(i-1)/float(nb_pl-1))
  j = j + pl(i)
ENDDO

DEALLOCATE(pl)

Print*, 'Using the following scaling values:'
Print*, 'General scale ', general_scale

IF(ilsm > 0)THEN
  WRITE(*,*) 'GribChannel Sensor Channel Lat_south Lat_north Scale_sea Scale_land'
ELSE
  WRITE(*,*) 'GribChannel Sensor Channel Lat_south Lat_north Scale'
ENDIF

! Loop through gribs
!-------------------
DO WHILE (iret /= GRIB_END_OF_FILE)

  CALL grib_get(igrib,'paramId',paramId)
  IF(paramId /= 194)THEN
    PRINT*, 'Data is not brightness temperature.'
    PRINT*, 'Something is wrong.'
    STOP
  ENDIF

  CALL grib_get(igrib,'channelNumber',outchannel)
  CALL grib_get_size(igrib,'values',numberOfPoints)
  IF(numberOfPoints /= Size(tbes))THEN
    PRINT*, 'Unexpected number of points'
    PRINT*, numberOfPoints, Size(tbes)
    STOP
  ENDIF
  CALL grib_get(igrib,'values',tbes(:))

! Write out what is being used
  DO jlat = 1, nlat
write(0,*)ilsm,outchannel, cslut(outchannel)%sensor, cslut(outchannel)%chan, &
       &   lat_south(jlat), lat_north(jlat), cslut(outchannel)%scale_sea(jlat)
    IF(ilsm > 0)THEN
      WRITE(*,'(I12,1x,I6,1x,I7,1x,2(f9.2,1x),2(f6.3,1x))') &
       &   outchannel, cslut(outchannel)%sensor, cslut(outchannel)%chan, &
       &   lat_south(jlat), lat_north(jlat), cslut(outchannel)%scale_sea(jlat),&
       &   cslut(outchannel)%scale_land(jlat)
    ELSE
      WRITE(*,'(I12,1x,I6,1x,I7,1x,2(f9.2,1x),f6.3,1x)') &
       &   outchannel, cslut(outchannel)%sensor, cslut(outchannel)%chan, &
       &   lat_south(jlat), lat_north(jlat), cslut(outchannel)%scale_sea(jlat)
    ENDIF
  END DO

! Now do scaling...

  DO i = 1, numberOfPoints
    ! Work out which latitude band
    DO jlat =1, nlat
      IF(lat_south(jlat) <= lats(i) .AND. lat_north(jlat) >= lats(i))THEN
        EXIT
      ENDIF
    END DO
    scalej  = 1.0_JPRB; scalejp = 0.0_JPRB
    ! Deal with transition zones, using linear interpolation
    IF(jlat < nlat)THEN
      IF(lats(i) > lat_north(jlat) - lat_halo)THEN
        scalej   = 1.0_JPRB &
         &         - (lats(i) - lat_north(jlat) + lat_halo)/(2.0_JPRB*lat_halo)
        scalejp  = 1.0_JPRB - scalej
        jlatinc  = 1
      ENDIF
    ENDIF
    IF(jlat > 1)THEN
      IF(lats(i) < lat_south(jlat) + lat_halo)THEN
        scalej   = 1.0_JPRB &
         &         - (lat_south(jlat) + lat_halo - lats(i))/(2.0_JPRB*lat_halo)
        scalejp  = 1.0_JPRB - scalej
        jlatinc  = -1
      ENDIF
    ENDIF
    ! If in a transition zone, use models from neighbouring zone...
    IF(scalejp /= 0.0_JPRB)THEN
      IF(ilsm > 0 .AND. lsms(i) > minland)THEN
        tbes(i) = tbes(i) * (  cslut(outchannel)%scale_land(jlat)   * scalej &
         &             + cslut(outchannel)%scale_land(jlat+jlatinc) * scalejp)
      ELSE
        tbes(i) = tbes(i) * (  cslut(outchannel)%scale_sea(jlat)   * scalej &
         &             + cslut(outchannel)%scale_sea(jlat+jlatinc) * scalejp)
      ENDIF
    ELSE
    ! ...otherwise just one zone.
      IF(ilsm > 0 .AND. lsms(i) > minland)THEN
        tbes(i) = tbes(i) * cslut(outchannel)%scale_land(jlat)
      ELSE
        tbes(i) = tbes(i) * cslut(outchannel)%scale_sea(jlat)
      ENDIF
    ENDIF
  END DO

! And write out...
  CALL grib_set(igrib,'values',tbes(:))
  CALL grib_set(igrib,'type','ses')
  CALL grib_write(igrib,ifileout)

! Try to get next one
  CALL grib_new_from_file(ifile,igrib, iret)

END DO
DEALLOCATE(tbes)
DO jchan = 1, maxoutchan
  DEALLOCATE(cslut(jchan)%scale_land)
  DEALLOCATE(cslut(jchan)%scale_sea)
END DO
DEALLOCATE(cslut)
DEALLOCATE(lats, lsms)
CALL dealloc_data_frame(stats)

CALL grib_close_file(ifileout)

!IF (LHOOK) CALL DR_HOOK('SCALE_EDA_RADIANCES',1,ZHOOK_HANDLE)
 
END PROGRAM eda_rad_scale
