!**** *MOD_EMISKF_STATS* - DIAGNOSTIC STATISTIC FOR EMISSIVITY ATLASES

!     Purpose.
!     --------
!       Calculate and print statistics from emissivity atlas update cycle.

!     Author.
!     -------
!       Blazej KRZEMINSKI  *ECMWF*

!     Modifications.
!     --------------
!       Original : 08-02-10
!
!     ------------------------------------------------------------------


MODULE MOD_EMISKF_STATS


USE PARKIND1, ONLY: JPIM, JPRB
USE RTTOV_CONST, ONLY: NINST

IMPLICIT NONE

SAVE

PUBLIC EMISKF_UPDATE_STATS
PUBLIC EMISKF_PRINT_STATS



PRIVATE


! ==========
! PARAMETERS
! ==========


! max number of statistics per satellite
INTEGER (KIND=JPIM), PARAMETER :: MAXSTATS = 60

! max number of satellites
INTEGER (KIND=JPIM), PARAMETER :: MAXSATS = 60

! max satellite ID / channel number
INTEGER (KIND=JPIM), PARAMETER :: MAXSAT  = 1023
INTEGER (KIND=JPIM), PARAMETER :: MAXCHAN = 20

! max number of zenith angles
!INTEGER (KIND=JPIM), PARAMETER :: MAXZEN = 40
!REAL    (KIND=JPRB), PARAMETER :: DZEN = 0.005_JPRB
INTEGER (KIND=JPIM), PARAMETER :: MAXZEN = 6
REAL    (KIND=JPRB), PARAMETER :: DZEN = 10.0_JPRB



! =============
! DERIVED TYPES
! =============

TYPE STAT_TYPE
  ! stores statistics for single channel
  INTEGER (KIND=JPIM) :: SATID
  INTEGER (KIND=JPIM) :: SENSOR
  INTEGER (KIND=JPIM) :: CHAN
  REAL    (KIND=JPRB) :: ZENITH

  INTEGER (KIND=JPIM) :: N         !valid input data counter (N = N_POUT + N_NOUT + N_OK)
  INTEGER (KIND=JPIM) :: N_POUT    !positive outliers counter
  INTEGER (KIND=JPIM) :: N_NOUT    !negative outliers counter
  INTEGER (KIND=JPIM) :: N_OK      !counter for data that passed QC
  INTEGER (KIND=JPIM) :: N_INVALID !counter for invalid input data
  INTEGER (KIND=JPIM) :: N_FIRST   !counter for initial data

  INTEGER (KIND=JPIM) :: AN        !number of a posteriori estimations
  REAL    (KIND=JPRB) :: AMEAN     !mean (Hx)
  REAL    (KIND=JPRB) :: AVAR      !var  (Hx)
  REAL    (KIND=JPRB) :: ASTD      !std  (Hx)
  REAL    (KIND=JPRB) :: ARMS      !RMS  (Hx)
  REAL    (KIND=JPRB) :: AM2       !aux. variable

  INTEGER (KIND=JPIM) :: OBN       !number of a priori departures
  REAL    (KIND=JPRB) :: OBMEAN    !mean
  REAL    (KIND=JPRB) :: OBVAR     !variance
  REAL    (KIND=JPRB) :: OBSTD     !standard deviation
  REAL    (KIND=JPRB) :: OBRMS     !RMS
  REAL    (KIND=JPRB) :: OBM2      !aux. variable

  INTEGER (KIND=JPIM) :: OAN       !number of a posteriori departures
  REAL    (KIND=JPRB) :: OAMEAN    !mean
  REAL    (KIND=JPRB) :: OAVAR     !variance
  REAL    (KIND=JPRB) :: OASTD     !standard deviation
  REAL    (KIND=JPRB) :: OARMS     !RMS
  REAL    (KIND=JPRB) :: OAM2      !aux. variable
END TYPE

TYPE STATS_PTR_TYPE
  TYPE (STAT_TYPE), POINTER :: P
END TYPE



TYPE SAT_TYPE
  TYPE (STATS_PTR_TYPE) :: STATS   (1:MAXSTATS)
  INTEGER (KIND=JPIM)   :: NSTATS
  INTEGER (KIND=JPIM)   :: STATLUT (1:MAXCHAN)
END TYPE

TYPE SAT_PTR_TYPE
  TYPE (SAT_TYPE), POINTER :: P
END TYPE




! ================
! MODULE VARIABLES
! ================


! table of satellites
TYPE (SAT_PTR_TYPE) :: SATS(1:MAXSATS)

! actual number of satellites
INTEGER (KIND=JPIM) :: NSATS = 0

! satellite lookup table
INTEGER (KIND=JPIM) :: SAT_SENS_LUT(0:NINST-1,0:MAXSAT,0:MAXZEN) = -1


CONTAINS


! ===============
! PUBLIC ROUTINES
! ===============


SUBROUTINE EMISKF_UPDATE_STATS (WHAT, SATID, SENSOR, CHAN, ZENITH, EMIS, ATEMIS, QC)

  USE MOD_EMISKF
  USE YOMANCS, ONLY: RMDI

  IMPLICIT NONE

  CHARACTER(LEN=2), INTENT(IN)    :: WHAT     ! FG or AN
  INTEGER (KIND=JPIM), INTENT(IN) :: SATID    ! satellite ID
  INTEGER (KIND=JPIM), INTENT(IN) :: SENSOR   ! sensor ID
  INTEGER (KIND=JPIM), INTENT(IN) :: CHAN     ! emissivity channel
  REAL    (KIND=JPRB), INTENT(IN) :: ZENITH   ! zenith angle
  REAL    (KIND=JPRB), INTENT(IN) :: EMIS     ! dynamic emissivity
  REAL    (KIND=JPRB), INTENT(IN) :: ATEMIS   ! atlas emissivity
  INTEGER (KIND=JPIM), INTENT(IN) :: QC       ! quality control flag

  TYPE (SAT_TYPE),  POINTER :: SAT
  TYPE (STAT_TYPE), POINTER :: STAT
  INTEGER (KIND=JPIM)       :: IZEN
  REAL (KIND=JPRB) :: D, OB, OA, NEWEMIS, BGEMIS

  IF (CHAN > MAXCHAN) THEN
    CALL ABOR1 ("EMISKF_UPDATE_STAT(): CHANNEL NUMBER TOO LARGE, INCREASE MAXCHAN!")
  ENDIF

  IF(WHAT == "FG")THEN
    BGEMIS = ATEMIS
    NEWEMIS = RMDI
  ENDIF
  IF(WHAT == "AN")THEN
    BGEMIS = RMDI
    NEWEMIS = ATEMIS
  ENDIF

  IZEN = MIN(MAXZEN,MAX(0,NINT(ZENITH/DZEN)))

  IF (SAT_SENS_LUT(SENSOR,SATID,IZEN) == -1) THEN
    ! this satellite doesn't exist yet, create it
    ALLOCATE (SAT)
    SAT%STATLUT(:) = -1
    SAT%NSTATS = 0
    NSATS = NSATS + 1
    IF (NSATS > MAXSATS) &
       & CALL ABOR1("EMISKF_UPDATE_STAT(): TOO MANY SATELLITES. INCREASE MAXSATS!")
    SATS(NSATS)%P => SAT
    SAT_SENS_LUT(SENSOR,SATID,IZEN) = NSATS
  ENDIF

  SAT => SATS(SAT_SENS_LUT(SENSOR,SATID,IZEN))%P

  IF (SAT% STATLUT(CHAN) == -1) THEN
    ! this statistics doesn't exist yet; create it
    ALLOCATE (STAT)
    CALL INIT_STAT (STAT)
    SAT% NSTATS = SAT%NSTATS + 1
    IF (SAT%NSTATS > MAXSTATS) &
       & CALL ABOR1("EMISKF_UPDATE_STAT(): TOO MANY ATLASES. INCREASE MAXSTATS!")
    SAT% STATS( SAT%NSTATS )%P => STAT
    SAT% STATLUT( CHAN ) = SAT% NSTATS
    STAT% SATID  = SATID
    STAT% SENSOR = SENSOR
    STAT% CHAN = CHAN
    STAT% ZENITH = NINT(ZENITH/DZEN)*DZEN
  ENDIF

  STAT => SAT%STATS(SAT%STATLUT(CHAN))%P

  ! now we have access to statistics structure through STAT pointer

  ! update statistics for this satellite / channel
  ! (one-pass Knuth algorithm for variance is used here)

  ! count invalid input data

  IF(WHAT == "FG")THEN
    IF (QC == EMISKF_QC_INVALID_INPUT) THEN
      STAT%N_INVALID = STAT%N_INVALID + 1
      RETURN
    ENDIF

    ! count valid input data

    STAT% N = STAT% N + 1

    ! count data that passed QC

    IF (QC == EMISKF_QC_OK) THEN
      STAT% N_OK = STAT% N_OK + 1
    ENDIF

    ! count number of initial data

    IF (QC==EMISKF_QC_OK .AND. BGEMIS==RMDI) THEN
      STAT%N_FIRST = STAT%N_FIRST + 1
    ENDIF
  ENDIF

  IF (WHAT == "FG" .AND. BGEMIS /= RMDI) THEN

    OB = EMIS - BGEMIS

    IF (QC /= EMISKF_QC_OUTLIER) THEN

      ! a priori departure statistics

      STAT% OBN = STAT%OBN + 1
      D = OB - STAT%OBMEAN
      STAT% OBMEAN = STAT%OBMEAN + (D / STAT%OBN)
      STAT% OBM2  = STAT%OBM2 + D * (OB - STAT%OBMEAN)

    ELSE

      ! count outliers

      IF (OB > 0.0_JPRB) THEN
        STAT%N_POUT = STAT%N_POUT + 1
      ELSE
        STAT%N_NOUT = STAT%N_NOUT + 1
      ENDIF

    ENDIF

  ENDIF

  IF (WHAT == "AN" .AND. NEWEMIS /= RMDI .AND. QC == EMISKF_QC_OK) THEN

    ! a posteriori departure statistics

    OA = EMIS - NEWEMIS
    STAT% OAN = STAT%OAN + 1
    D = OA - STAT%OAMEAN
    STAT% OAMEAN = STAT%OAMEAN + (D / STAT%OAN)
    STAT% OAM2 = STAT%OAM2 + D * (OA - STAT%OAMEAN)

    !  a posteriori emissivity statistics

    STAT%AN = STAT%AN + 1
    D = NEWEMIS - STAT%AMEAN
    STAT% AMEAN = STAT%AMEAN + (D / STAT%AN)
    STAT% AM2 = STAT%AM2 + D * (NEWEMIS - STAT%AMEAN)
  ENDIF


END SUBROUTINE



SUBROUTINE EMISKF_PRINT_STATS (S)

  IMPLICIT NONE

  CHARACTER (LEN=*), INTENT(IN) :: S

  INTEGER (KIND=JPIM) :: I, J, ISAT, ISENS, IZEN
  TYPE (SAT_TYPE), POINTER :: SAT
  TYPE (STAT_TYPE), POINTER :: STAT

  CALL POSTPROC_STATS

  WRITE (*,*) ''
  WRITE (*,*) TRIM(S)
  WRITE (*,'(A139)') '----------------------  ------------------------- used dynamic emissiv' // &
                   & 'ities ------------------------------  --- rejected dynamic emis. ----'
  WRITE (*,'(A139)') 'SATID SENSOR CHAN  ZEN   MEAN_ATLAS  MEAN_FGDEP   RMS_FGDEP  MEAN_ANDEP' // &
                   & '   RMS_ANDEP  GOOD_DATA   (INITIAL)  -OUTLIERS  +OUTLIERS    INVALID'
  WRITE (*,'(A139)') '----------------------  ----------------------------------------------' // &
                   & '------------------------------------  -------------------------------'
  DO ISENS = LBOUND(SAT_SENS_LUT, DIM=1), UBOUND(SAT_SENS_LUT, DIM=1) 
    DO ISAT = LBOUND(SAT_SENS_LUT, DIM=2), UBOUND(SAT_SENS_LUT, DIM=2) 
      DO IZEN = LBOUND(SAT_SENS_LUT, DIM=3), UBOUND(SAT_SENS_LUT, DIM=3) 
        IF(SAT_SENS_LUT(ISENS,ISAT,IZEN) > 0)THEN
          SAT => SATS(SAT_SENS_LUT(ISENS,ISAT,IZEN))%P
          DO J = 1, SAT%NSTATS
            STAT => SAT%STATS(J)%P
            WRITE (*,'(I5,I7,I5,F4.0,A3,1E11.3,4E12.3,2I11,A2,1I10,2I11)') STAT%SATID, STAT%SENSOR, STAT%CHAN, &
!            WRITE (*,'(I5,I7,I5,F7.0,A3,1E11.3,4E12.3,2I11,A2,1I10,2I11)') STAT%SATID, STAT%SENSOR, STAT%CHAN, &
                   & STAT%ZENITH,'   ', &
                   & STAT%AMEAN, STAT%OBMEAN, STAT%OBRMS, STAT%OAMEAN, STAT%OARMS,      &
                   & STAT%N_OK, STAT%N_FIRST, '  ', STAT%N_NOUT, STAT%N_POUT, STAT%N_INVALID
          ENDDO
        ENDIF
      ENDDO
    ENDDO
  ENDDO
  WRITE (*,'(A139)') '----------------------  ----------------------------------------------' // &
                   & '------------------------------------  -------------------------------'
  WRITE (*,*) ''

END SUBROUTINE



! ================
! PRIVATE ROUTINES
! ================

SUBROUTINE INIT_STAT (STAT)
  TYPE (STAT_TYPE), INTENT(INOUT) :: STAT
  STAT% SATID = 0
  STAT% SENSOR = -1
  STAT% CHAN  = 0
  STAT% ZENITH  = -10._JPRB
  STAT% N     = 0
  STAT% N_OK  = 0
  STAT% N_POUT = 0
  STAT% N_NOUT = 0
  STAT% N_INVALID = 0
  STAT% N_FIRST = 0
  STAT% AN    = 0
  STAT% AMEAN = 0.0_JPRB
  STAT% AVAR  = 0.0_JPRB
  STAT% ASTD  = 0.0_JPRB
  STAT% ARMS  = 0.0_JPRB
  STAT% AM2   = 0.0_JPRB
  STAT% OBN   = 0
  STAT% OBMEAN= 0.0_JPRB
  STAT% OBVAR = 0.0_JPRB
  STAT% OBSTD = 0.0_JPRB
  STAT% OBRMS = 0.0_JPRB
  STAT% OBM2  = 0.0_JPRB
  STAT% OAN   = 0
  STAT% OAMEAN= 0.0_JPRB
  STAT% OAVAR = 0.0_JPRB
  STAT% OASTD = 0.0_JPRB
  STAT% OARMS = 0.0_JPRB
  STAT% OAM2  = 0.0_JPRB
END SUBROUTINE


SUBROUTINE POSTPROC_STATS
  INTEGER (KIND=JPIM) :: I, J
  TYPE (SAT_TYPE), POINTER :: SAT
  TYPE (STAT_TYPE), POINTER :: STAT
  DO I = 1, NSATS
    SAT => SATS(I)%P
    DO J = 1, SAT%NSTATS
      STAT => SAT%STATS(J)%P
      IF (STAT%OBN > 1) THEN
        STAT%OBVAR = STAT%OBM2 / (STAT%OBN - 1.0)
        STAT%OBSTD = SQRT (STAT%OBVAR)
        STAT%OBRMS = SQRT (STAT%OBVAR + STAT%OBMEAN**2)
      ENDIF
      IF (STAT%OAN > 1) THEN
        STAT%OAVAR = STAT%OAM2 / (STAT%OAN - 1.0)
        STAT%OASTD = SQRT (STAT%OAVAR)
        STAT%OARMS = SQRT (STAT%OAVAR + STAT%OAMEAN**2)
      ENDIF
      IF (STAT%AN > 1) THEN
        STAT%AVAR = STAT%AM2 / (STAT%AN - 1.0)
        STAT%ASTD = SQRT (STAT%AVAR)
        STAT%ARMS = SQRT (STAT%AVAR + STAT%AMEAN**2)
      ENDIF
    ENDDO
  ENDDO
END SUBROUTINE



END MODULE
