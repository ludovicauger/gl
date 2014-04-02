!**** *EMISKF_UPDATE_AMSUA*
!
!     Purpose.
!     --------
!       This program reads ATMS dynamic emissivities calculated
!       in uptraj_0->ifstraj and uses them to update the ATMS Kalman
!       Filter emissivity atlas.
!
!     Author.
!     -------
!        Niels BORMANN  *ECMWF*
!
!     Modifications.
!     --------------
!        Original : 15-02-12



PROGRAM EMISKF_UPDATE_ATMS

USE PARKIND1
USE YOMSATS
USE MOD_EMISKF
USE MOD_EMISKF_STATS
USE YOMANCS

IMPLICIT NONE

INTEGER (KIND=JPIM) :: I
INTEGER (KIND=JPIM) :: EMISCHAN(22)
REAL (KIND=JPRB)    :: LON, LAT, EMIS, FGDEP, FG, BGEMIS, NEWEMIS
INTEGER (KIND=JPIM) :: SATID, CHAN, DATE, TIME, FOV, QC


! initialize atlas module

CALL EMISKF_INIT (-1,2,3,.FALSE.,1)


! read atlas(es) from file(s) or coldstart

EMISCHAN(1:15)  = 3
EMISCHAN(16:22) = 16

CALL EMISKF_INIT_SENSOR (MSENSOR_ATMS, SIZE(EMISCHAN), EMISCHAN)


! update atlas with dynamic emissivities

CALL EMISKF_ALLOC_READ_INPUT ('emiskf_atms')

DO I = 1, EMISKF_OBS_NROWS

  SATID = EMISKF_OBS(I,1) + 0.1
  CHAN  = EMISKF_OBS(I,2) + 0.1
  DATE  = EMISKF_OBS(I,3) + 0.1
  TIME  = EMISKF_OBS(I,4) + 0.1
  LON   = EMISKF_OBS(I,5)
  LAT   = EMISKF_OBS(I,6)
  FOV   = EMISKF_OBS(I,7) + 0.1
  EMIS  = EMISKF_OBS(I,8)
  FGDEP = EMISKF_OBS(I,9)

  IF (FGDEP == RMDI) CYCLE
  IF (EMIS <  0.01_JPRB) CYCLE
  IF (EMIS >= 1.00_JPRB) CYCLE
  IF (ALL(CHAN /= EMISCHAN)) CYCLE

  CALL EMISKF_UPDATE_ATLAS (MSENSOR_ATMS, LON, LAT, CHAN, EMIS, FOV, BGEMIS, NEWEMIS, QC)

  CALL EMISKF_UPDATE_STATS (SATID, CHAN, EMIS, BGEMIS, NEWEMIS, QC)

ENDDO

CALL EMISKF_PRINT_STATS ('ATMS EMISSIVITY ATLAS UPDATE FINISHED. SOME STATISTICS:')

! write back updated emissivity atlas(es)

CALL EMISKF_WRITE_SENSOR (MSENSOR_ATMS)

END PROGRAM
