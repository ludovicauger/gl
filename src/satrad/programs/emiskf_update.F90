!**** *EMISKF_UPDATE*
!
!     Purpose.
!     --------
!       This program reads dynamic emissivities calculated
!       in uptraj_0->ifstraj and uses them to update Kalman
!       Filter emissivity atlas.
!
!     Author.
!     -------
!        Blazej KRZEMINSKI  *ECMWF*
!
!     Modifications.
!     --------------
!        Original : 08-02-10
!
!    28 January 2014    Niels Bormann    Revised Kalman Filter atlas



PROGRAM EMISKF_UPDATE

USE PARKIND1
USE MOD_EMISKF, ONLY: LUT_EMISCHAN, EMISKF_OBS_NROWS, &
 &   EMISKF_OBS, IOBS_SATID, IOBS_SENSOR, IOBS_CHAN, &
 &   IOBS_LAT, IOBS_LON, IOBS_ZENITH, IOBS_EMIS, &
 &   EMISKF_OBS_NCOLS
USE MOD_EMISKF_STATS
USE YOMANCS

IMPLICIT NONE

INTEGER (KIND=JPIM) :: I
CHARACTER(LEN=12)   :: VIEWS(5)

!==================================================

VIEWS(1) = 'emiskf_amsua'
VIEWS(2) = 'emiskf_amsub'
VIEWS(3) = 'emiskf_mhs'
VIEWS(4) = 'emiskf_atms'
VIEWS(5) = 'emiskf_mwts2'

! initialize atlas module

CALL EMISKF_INIT (-1,2,3,.FALSE.,1)


! read atlas(es) from file(s) or coldstart

DO I = 1, SIZE(LUT_EMISCHAN)
  CALL EMISKF_CONFIG(LUT_EMISCHAN(I)%SENSOR, 1, &
   &                 LUT_EMISCHAN(I:I)%EMISCHAN, &
   &                 LUT_EMISCHAN(I:I)%EMISCHAN)
END DO

CALL EMISKF_INIT_ATLAS

DO I = 1, SIZE(VIEWS)

! read dynamic emissivities

  CALL EMISKF_ALLOC_READ_INPUT (TRIM(VIEWS(I)),I==1,SIZE(VIEWS)==1)

  ! calculate situation-dependent statistics

  IF(EMISKF_OBS_NROWS > 0)THEN
    CALL EMISKF_MSG("Screening with "//TRIM(VIEWS(I)))
    CALL EMISKF_TRAJ ("FG",EMISKF_OBS_NROWS,                   &
     &     NINT(EMISKF_OBS(:,IOBS_SATID)),                     &
     &     NINT(EMISKF_OBS(:,IOBS_SENSOR)),                    &
     &     EMISKF_OBS(:,IOBS_LON), EMISKF_OBS(:,IOBS_LAT),     &
     &     NINT(EMISKF_OBS(:,IOBS_CHAN)),                      &
     &     EMISKF_OBS(:,IOBS_ZENITH),                          &
     &     EMISKF_OBS(:,IOBS_EMIS))
  ENDIF
ENDDO

! predict evolution of covariances 12 hours ahead

CALL EMISKF_PREDICT

! update atlas with data

DO I = 1, SIZE(VIEWS)

! read dynamic emissivities

  IF(SIZE(VIEWS) > 1) CALL EMISKF_ALLOC_READ_INPUT (TRIM(VIEWS(I)),.FALSE.,.FALSE.)

  IF(EMISKF_OBS_NROWS > 0)THEN
    CALL EMISKF_MSG("Updating with "//TRIM(VIEWS(I)))
    CALL EMISKF_UPDATE_ATLAS (EMISKF_OBS_NROWS, &
     &     NINT(EMISKF_OBS(:,IOBS_SATID)),                     &
     &     NINT(EMISKF_OBS(:,IOBS_SENSOR)),                    &
     &     EMISKF_OBS(:,IOBS_LON), EMISKF_OBS(:,IOBS_LAT),     &
     &     NINT(EMISKF_OBS(:,IOBS_CHAN)),                      &
     &     EMISKF_OBS(:,IOBS_ZENITH),                          &
     &     EMISKF_OBS(:,IOBS_EMIS))
  ENDIF
ENDDO

DO I = 1, SIZE(VIEWS)
  IF(SIZE(VIEWS) > 1) CALL EMISKF_ALLOC_READ_INPUT (TRIM(VIEWS(I)),.FALSE.,I==SIZE(VIEWS))
  IF(EMISKF_OBS_NROWS > 0)THEN
    CALL EMISKF_MSG("Analysis statistics with "//TRIM(VIEWS(I)))
    CALL EMISKF_TRAJ ("AN",EMISKF_OBS_NROWS,                   &
     &     NINT(EMISKF_OBS(:,IOBS_SATID)),                     &
     &     NINT(EMISKF_OBS(:,IOBS_SENSOR)),                    &
     &     EMISKF_OBS(:,IOBS_LON), EMISKF_OBS(:,IOBS_LAT),     &
     &     NINT(EMISKF_OBS(:,IOBS_CHAN)),                      &
     &     EMISKF_OBS(:,IOBS_ZENITH),                          &
     &     EMISKF_OBS(:,IOBS_EMIS))
  ENDIF
ENDDO

! output statistics from update

CALL EMISKF_PRINT_STATS ('EMISSIVITY ATLAS UPDATE FINISHED. SOME STATISTICS:')

! write back updated emissivity atlas(es)

CALL EMISKF_WRITE_ATLAS

END PROGRAM
