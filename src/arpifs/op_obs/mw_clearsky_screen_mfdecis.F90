SUBROUTINE MW_CLEARSKY_SCREEN_MFDECIS(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, & 
                                    & KOBS,KSENSOR,PLAT,PLS5,PCI5,PTS5, &
                                    & PFGDEP, PGSCAT, PBIAS, POBS, KREJECT)

!**** * - MW_CLEARSKY_SCREEN_ECDECIS: 
!              Performs the QC of AMSU-A, -B, MHS, and ATMS (window channel
!              check, LWP, ...).
!              To be used at Meteo-France only.

!  Niels Bormann        ECMWF   11/11/2011


!**   INTERFACE/ARGUMENTS:
!     --------------------
!
!     KOBS    - Observation number
!     KSENSOR - Sensor ID
!     PLAT    - Lattitude
!     PLS5    - Land/sea mask
!     PCI5    - Sea-ice mask
!     PTS5    - Surface temperature
!     PFGDEP  - First Guess departures (bias corrected)
!     PBIAS   - Bias correction
!     POBS    - Observation value
!     KREJECT - Rejection flag (OUT)
!
!**   MODIFICATIONS
!     -------------
!     LF. Meunier    5-Sep-2012 Change in ATMS thresholds
!     LF. Meunier   26-Aug-2013 Derived from MW_CLEARSKY_SCREEN and adapted to
!                               Meteo-France
!     LF. Meunier   27-Nov-2013 New FALG_* routines
!     LF. Meunier   27-Nov-2013 Add AMSU-A/AMSU-B/MHS/SSMIS/SAPHIR
!     P. Chambon, LF. Meunier  04-Apr-2014 Add fixed bias corr. coef. for SAPHIR quality control  
!     LF. Meunier   23-Jul-2014 Now we are also flagging the window channels
!     LF. Meunier   30-Apr-2015 Update for SSMI/S
!     P. Chambon 17-Sept-2015 Add GMI
!     F. Suzat   12-Fev-2016 Add MWHS2
!     F. Suzat   25-Sep-2018 Add MWRI and AMSR2
!     F. Duruisseau 26-sep-2018 Improve clearsky test with first guess scatt use in BAYRAD
!----------------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM, JPRB, JPRD
<<<<<<< HEAD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
=======
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK
>>>>>>> mf-CY46T1_bf.02
USE YOMANCS  , ONLY : RMDI
USE YOMEMIS  , ONLY : RTSTH_ICE, RISTH, RLSTH_EMIS
USE YOMNMEV  , ONLY : ND1EVENT
USE RTTOV_CONST, ONLY: INST_ID_ATMS, INST_ID_AMSUA, INST_ID_AMSUB, INST_ID_MHS, &
                    & INST_ID_SSMIS, INST_ID_SAPHIR, INST_ID_GMI, INST_ID_MWHS2,&
                    & INST_ID_AMSR2, INST_ID_MTVZAGY,INST_ID_MWRI
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW
USE YOMSCC   , ONLY : BC_QCSAPHIR,BC_QCMTVZAGY,BC_QCAMSR2
USE SATS_MIX , ONLY : BAYRAD_TABLE
!----------------------------------------------------------------------

IMPLICIT NONE

! Arguments

TYPE(IFS_DBASE_VIEW), INTENT(INOUT) :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
INTEGER(KIND=JPIM), INTENT(IN) :: KOBS     ! Observation index
INTEGER(KIND=JPIM), INTENT(IN) :: KSENSOR  ! Sensor ID
REAL(KIND=JPRB), INTENT(IN)    :: PLAT     ! Latitude (degrees)
REAL(KIND=JPRB), INTENT(IN)    :: PLS5     ! Land/sea mask
REAL(KIND=JPRB), INTENT(IN)    :: PCI5     ! Sea-ice mask
REAL(KIND=JPRB), INTENT(IN)    :: PTS5     ! Surface temperature
REAL(KIND=JPRB), INTENT(IN)    :: PFGDEP(:)! First guess departures
REAL(KIND=JPRB), INTENT(IN)    :: PGSCAT(:)! First guess scatt
REAL(KIND=JPRB), INTENT(IN)    :: PBIAS(:) ! Bias correction
REAL(KIND=JPRB), INTENT(IN)    :: POBS(:)  ! Observation value
INTEGER(KIND=JPIM), INTENT(OUT):: KREJECT(:)  ! Rejection flag (output)

!----------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

REAL(KIND=JPRB)     :: ZLWP_T1, ZLWP_T1B, ZLWP_T1C, ZLWP_T2
REAL(KIND=JPRB)     :: ZWIN1_T, ZWIN2_T, ZWIN1_TQC, ZWIN2_TQC
REAL(KIND=JPRB)     :: ZSCATT_SEA, ZSCATT_LAND
INTEGER(KIND=JPIM)  :: IWIN1_CH, IWIN2_CH
INTEGER(KIND=JPIM)  :: IREJECT(SIZE(KREJECT)), ISOFT(SIZE(KREJECT))
INTEGER(KIND=JPIM)  :: IDX_SCATTERINDEX_89_157
LOGICAL             :: LLSCATSCREEN
 
#define OPENSEA(LSM, SIM, TS) ((LSM < RLSTH_EMIS) .AND. (SIM < RISTH) .AND. (TS > RTSTH_ICE))
#define LAND(LSM) (LSM >= RLSTH_EMIS)
#define SEAICE(LSM, SIM, TS) ((LSM < RLSTH_EMIS) .AND. (SIM >= RISTH) .AND. (TS <= RTSTH_ICE)))

! Flag used locally. They will be transformed in real world flag at the end by
! the KFINAL_FLAG function.
#define MF_REJECT 0
#define MF_CLOUD 1
#define MF_RAIN 2
#define MF_BAD 3

#define MF_IREJECT (2_JPIM ** MF_REJECT)
#define MF_ICLOUD (2_JPIM ** MF_CLOUD)
#define MF_IRAIN (2_JPIM ** MF_RAIN)
#define MF_IBAD (2_JPIM ** MF_BAD)

! Macro used to update flags
#define MF_FLAG(REJ, FLAG, HARD) (IOR(IBSET(REJ, FLAG), HARD))

#include "fcobs.func.h"

!----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('MW_CLEARSKY_SCREEN_MFDECIS',0,ZHOOK_HANDLE)

IREJECT = 0

LLSCATSCREEN = .FALSE.
IF (BAYRAD_TABLE(KSENSOR)%LSCATTQC) THEN
  IF ((ALL(PGSCAT(:) > 1._JPRB)) .AND. (PLS5 < 0.01_JPRB)) LLSCATSCREEN = .TRUE.
ENDIF

SELECT CASE (KSENSOR)

  ! AMSU-A------------------------------------
  !================================================

  CASE (INST_ID_AMSUA)

    ! Quality control: cloud/rain

    ZLWP_T1 = 0.12_JPRB  ! LWP Threshold for clouds
    ZLWP_T2 = 0.3_JPRB   ! LWP Threshold for rain
    IWIN1_CH = 4         ! Window channel number
    ZWIN1_T = 0.7_JPRB   ! Window channel first guess threshold

    ! Reject if window channel first guess dep is too big
    CALL FLAG_WINCH(IREJECT, PFGDEP, IWIN1_CH, ZWIN1_T, &
                  & (/ 1, 2, 3, 4, 5, 6, 7, 15 /))
    ! Reject if LWP is too large (over open sea)
    CALL FLAG_LWP(SATHDR, & 
                & IREJECT, KOBS, PLS5, PCI5, PTS5, ZLWP_T1, ZLWP_T2, &
                & (/ 1, 2, 3, 4, 5, 6, 7, 15 /))
    ! Idem for ch8 but only in the Tropics
    IF (ABS(PLAT) <= 30.) THEN
      CALL FLAG_WINCH(IREJECT, PFGDEP, IWIN1_CH, ZWIN1_T, (/ 8 /))
      CALL FLAG_LWP(SATHDR, & 
                  & IREJECT, KOBS, PLS5, PCI5, PTS5, ZLWP_T1, ZLWP_T2, &
                  & (/ 8 /))
    ENDIF

    ! Over land
    IF(PLS5 > 0.5_JPRB)THEN
      ! The following lines are adapted from the old surface classifications,
      ! and are intended to identify snow-free surfaces
      IF(POBS(1) /= RMDI .AND. POBS(2) /= RMDI .AND. POBS(15) /= RMDI &
       &  .AND. ( POBS(1) - POBS(2) <= 1.0_JPRB .OR. POBS(15) >= 230.0_JPRB) &
       &  .AND. ( POBS(1) - POBS(15) <= 1.0_JPRB .OR. POBS(1) >= 258.0_JPRB) &
       &  .AND. SATHDR%RADIANCE%SCATTERINDEX_23_89(KOBS) > 3.0_JPRB)THEN
        CALL FLAG_BASIC(IREJECT, MF_CLOUD, (/ 1, 2, 3, 4, 5, 6, 15 /))
      ENDIF
    ENDIF

  ! AMSU-B and MHS ---------------------------
  !================================================

  CASE (INST_ID_AMSUB, INST_ID_MHS)

    ! Quality control: cloud/rain

    IWIN1_CH = 2         ! Window channel number
    ZWIN1_T = 5.0_JPRB   ! Window channel first guess threshold

    ! Reject if window channel first guess dep is too big
    CALL FLAG_WINCH(IREJECT, PFGDEP, IWIN1_CH, ZWIN1_T, (/ 1, 2, 3, 4, 5 /))

    !Reject if TB_clear-TB_scatt is too big
    IF (LLSCATSCREEN) THEN
      CALL FLAG_WINCH(IREJECT, POBS-PFGDEP-PGSCAT, IWIN1_CH, ZWIN1_T, &
                      & (/ 1, 2, 3, 4, 5 /))
    ENDIF

  ! SAPHIR -----------------------------------
  !================================================

  CASE (INST_ID_SAPHIR)

    ! Quality control: cloud/rain

    IWIN1_CH = 6         ! Window channel number
    ZWIN1_T = 5.0_JPRB   ! Window channel first guess threshold

    ! Reject if window channel first guess dep is too big
    CALL FLAG_WINCH_B(IREJECT, PFGDEP, PBIAS-BC_QCSAPHIR, IWIN1_CH, ZWIN1_T, &
                    & (/ 1, 2, 3, 4, 5, 6 /))

    !Reject if TB_clear-TB_scatt is too big
    IF (LLSCATSCREEN) &
      & CALL FLAG_WINCH_B(IREJECT, POBS-PFGDEP-PGSCAT-PBIAS, PBIAS, IWIN1_CH, ZWIN1_T, &
                    & (/ 1, 2, 3, 4, 5, 6 /))

  ! ATMS--------------------------------------
  !================================================

  CASE (INST_ID_ATMS)

    ! Quality control: cloud/rain

    ZLWP_T1 = 0.12_JPRB  ! LWP Threshold for clouds (very-low peaking channels)
    ZLWP_T1B = 0.15_JPRB ! LWP Threshold for clouds (     low peaking channels)
    ZLWP_T2 = 0.3_JPRB   ! LWP Threshold for rain
    IWIN1_CH = 5         ! Window channel number (temperature channels)
    ZWIN1_T = 0.7_JPRB   ! Window channel first guess threshold
    IWIN2_CH = 17        ! Window channel number (humidity channels)
    ZWIN2_T = 5.0_JPRB   ! Window channel first guess threshold
    ZSCATT_SEA = 10.0_JPRB  ! Scatt index thres. for 89-165Ghz over sea
    ZSCATT_LAND = 5.0_JPRB  ! Scatt index thres. for 89-165Ghz over land/sea-ice

    ! Reject if window channel first guess dep is too big
    CALL FLAG_WINCH(IREJECT, PFGDEP, IWIN1_CH, ZWIN1_T, &
                  & (/ 1, 2, 3, 4, 5, 6, 7 /), KSOFT=(/ 1, 2, 3, 4, 5 /))

    !Reject if TB_clear-TB_scatt is too big
    IF (LLSCATSCREEN) &
      & CALL FLAG_WINCH(IREJECT, POBS-PFGDEP-PGSCAT, IWIN1_CH, ZWIN1_T, &
                  & (/ 1, 2, 3, 4, 5, 6, 7 /), KSOFT=(/ 1, 2, 3, 4, 5 /))

    ! For ch 8, only in the Tropics
    IF (ABS(PLAT) <= 30.) THEN
      CALL FLAG_WINCH(IREJECT, PFGDEP, IWIN1_CH, ZWIN1_T, (/ 8 /))
      IF (LLSCATSCREEN) &
        & CALL FLAG_WINCH(IREJECT, POBS-PFGDEP-PGSCAT, IWIN1_CH, ZWIN1_T, (/ 8 /))
    ENDIF
    CALL FLAG_WINCH(IREJECT, PFGDEP, IWIN2_CH, ZWIN2_T, &
                  & (/ 16, 17, 18, 19, 20, 21, 22 /), KSOFT=(/ 16, 17 /))

    IF (LLSCATSCREEN) &
      & CALL FLAG_WINCH(IREJECT, POBS-PFGDEP-PGSCAT, IWIN2_CH, ZWIN2_T, & 
                  & (/ 16, 17, 18, 19, 20, 21, 22 /), KSOFT=(/ 16, 17 /))

    ! Reject if LWP is too large (over open sea)
    CALL FLAG_LWP(SATHDR, & 
                & IREJECT, KOBS, PLS5, PCI5, PTS5, ZLWP_T1, ZLWP_T2, &
                & (/ 1, 2, 3, 4, 5, 6, 7, 16, 17, 18 /))
    CALL FLAG_LWP(SATHDR, & 
                & IREJECT, KOBS, PLS5, PCI5, PTS5, ZLWP_T1B, ZLWP_T2, &
                & (/ 8, 19, 20 /))

    ! Reject if scatter index is too large 
    IDX_SCATTERINDEX_89_157 = SATHDR%GET_COLUMN_INDEX("scatterindex_89_157@radiance")
    IF(OPENSEA(PLS5, PCI5, PTS5)) THEN
      ! Over open-sea
      CALL FLAG_SCATTIDX(SATHDR, & 
                       & IREJECT, KOBS, IDX_SCATTERINDEX_89_157, ZSCATT_SEA, &
                       & (/ 16, 17, 18, 19, 20, 21, 22 /))
    ELSE
      ! Over land or sea-ice
      ! CALL FLAG_SCATTIDX(IREJECT, KOBS, IDX_SCATTERINDEX_89_157, ZSCATT_LAND, &
                       ! & (/ 1, 2, 3, 4, 5, 6, 7, 8, 16, 17, 18, 19, 20, 21, 22 /))
      CALL FLAG_SCATTIDX(SATHDR, & 
                       & IREJECT, KOBS, IDX_SCATTERINDEX_89_157, ZSCATT_LAND, &
                       & (/ 6, 7, 8, 16, 17, 18, 19, 20, 21, 22 /))
    ENDIF

  ! SSMIS ------------------------------------
  !================================================

  CASE (INST_ID_SSMIS)

    ! Quality control: cloud/rain

    ZLWP_T1 = 0.015_JPRB  ! LWP Threshold for clouds (very-low peaking channels)
    ZLWP_T1B = 0.12_JPRB  ! LWP Threshold for clouds (T    low peaking channels)
    ZLWP_T1C = 0.10_JPRB  ! LWP Threshold for clouds (HU               channels)
    ZLWP_T2 = 0.3_JPRB    ! LWP Threshold for rain
    IWIN1_CH = 2          ! Window channel number (temperature channels)
    ZWIN1_T = 0.7_JPRB    ! Window channel first guess threshold
    ZWIN1_TQC = 1.5_JPRB  ! Window channel first guess threshold for QC
    IWIN2_CH = 8          ! Window channel number (humidity channels)
    ZWIN2_T = 5.0_JPRB    ! Window channel first guess threshold
    ZWIN2_TQC = 3.0_JPRB  ! Window channel first guess threshold
    ZSCATT_SEA = 50.0_JPRB  ! Scatt index thres. for 37v-37h over sea

    ! Reject if window channel first guess dep is too big
    CALL FLAG_WINCH(IREJECT, PFGDEP, IWIN1_CH, ZWIN1_T, (/ 1, 2, 3, 4, 5 /), &
                  & KSOFT=(/ 1, 2 /))

    IF (LLSCATSCREEN) &
      & CALL FLAG_WINCH(IREJECT, POBS-PFGDEP-PGSCAT, IWIN1_CH, ZWIN1_T, (/ 1, 2, 3, 4, 5 /), &
                  & KSOFT=(/ 1, 2 /))

    ! Over land/sea-ice use Ch8 for HU sounding
    IF(OPENSEA(PLS5, PCI5, PTS5)) THEN
      CALL FLAG_WINCH(IREJECT, PFGDEP, IWIN1_CH, ZWIN1_T, (/ 8, 9, 10, 11/), &
                    & KSOFT=(/ 8 /))
      IF (LLSCATSCREEN) &
        & CALL FLAG_WINCH(IREJECT, POBS-PFGDEP-PGSCAT, IWIN1_CH, ZWIN1_T, (/ 8, 9, 10, 11/), &
                    & KSOFT=(/ 8 /))
    ELSE
      CALL FLAG_WINCH(IREJECT, PFGDEP, IWIN2_CH, ZWIN2_T, (/ 8, 9, 10, 11/), &
                    & KSOFT=(/ 8 /))
      IF (LLSCATSCREEN) &
        & CALL FLAG_WINCH(IREJECT, POBS-PFGDEP-PGSCAT, IWIN2_CH, ZWIN2_T, (/ 8, 9, 10, 11/), &
                    & KSOFT=(/ 8 /))
    ENDIF

    ! Apply threshold without any bias correction for the 2 QC channels
    CALL FLAG_WINCH_B(IREJECT, PFGDEP, PBIAS, IWIN1_CH, ZWIN1_TQC, (/ 2 /))
    CALL FLAG_WINCH_B(IREJECT, PFGDEP, PBIAS, IWIN2_CH, ZWIN2_TQC, (/ 8 /))

    IF (LLSCATSCREEN) &
      & CALL FLAG_WINCH_B(IREJECT, POBS-PFGDEP-PGSCAT-PBIAS, PBIAS, IWIN1_CH, ZWIN1_TQC, (/ 2 /))
    IF (LLSCATSCREEN) &
      & CALL FLAG_WINCH_B(IREJECT, POBS-PFGDEP-PGSCAT-PBIAS, PBIAS, IWIN2_CH, ZWIN2_TQC, (/ 8 /))

    ! Reject if LWP is too large (over open sea)
    CALL FLAG_LWP(SATHDR, & 
                & IREJECT, KOBS, PLS5, PCI5, PTS5, ZLWP_T1B, ZLWP_T2, &
                & (/ 1, 2, 3, 4, 5 /))
    CALL FLAG_LWP(SATHDR, & 
                & IREJECT, KOBS, PLS5, PCI5, PTS5, ZLWP_T1C, ZLWP_T2, &
                & (/ 8, 9, 10, 11 /))
    CALL FLAG_LWP(SATHDR, & 
                & IREJECT, KOBS, PLS5, PCI5, PTS5, ZLWP_T1, ZLWP_T2, &
                & (/ 12, 13, 14, 15, 16, 17, 18 /))

    ! Reject if 37v - 37h scatter index is too small (over open sea)
    IF(OPENSEA(PLS5, PCI5, PTS5)) THEN
      IF((POBS(15) /= RMDI) .AND. (POBS(16) /= RMDI))THEN
        IF(POBS(16) - POBS(15) < ZSCATT_SEA)THEN
          CALL FLAG_BASIC(IREJECT, MF_RAIN, &
                        & (/ 1, 2, 3, 4, 5, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18 /))
        ENDIF
      ELSE
        CALL FLAG_BASIC(IREJECT, MF_BAD, &
                      & (/ 1, 2, 3, 4, 5, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18 /))
      ENDIF 
    ENDIF

  ! GMI ------------------------------------
  !================================================

  CASE (INST_ID_GMI)

    ! Quality control: cloud/rain

    IWIN1_CH = 7          ! Window channel number (low frequency channels < 89 GHz)
    ZWIN1_T = 5.0_JPRB    ! Window channel first guess threshold
    IWIN2_CH = 11         ! Window channel number (high frequency channels > 166 GHz)
    ZWIN2_T = 5.0_JPRB    ! Window channel first guess threshold

    ! Reject if window channel first guess dep is too big
    CALL FLAG_WINCH(IREJECT, PFGDEP, IWIN1_CH, ZWIN1_T, (/ 1, 2, 3, 4, 5, 6, 7, 8, 9/))
    
    CALL FLAG_WINCH(IREJECT, PFGDEP, IWIN2_CH, ZWIN2_T, (/ 10, 11, 12, 13/))

    !Reject if TB_clear-TB_scatt is too big
    IF (LLSCATSCREEN) &
      & CALL FLAG_WINCH(IREJECT, POBS-PFGDEP-PGSCAT, IWIN1_CH, ZWIN1_T, (/ 1, 2, 3, 4, 5, 6, 7, 8, 9/))
    
    IF (LLSCATSCREEN) &
      & CALL FLAG_WINCH(IREJECT, POBS-PFGDEP-PGSCAT, IWIN2_CH, ZWIN2_T, (/ 10, 11, 12, 13/))

  ! MWHS2 ------------------------------------
  !================================================

  CASE (INST_ID_MWHS2)

    ! Quality control: cloud/rain

    IWIN1_CH = 1        ! Window channel number (mid frequency channels  118 GHz)
    ZWIN1_T = 5.0_JPRB    ! Window channel first guess threshold
    IWIN2_CH = 10         ! Window channel number (high frequency channels > 166 GHz)
    ZWIN2_T = 5.0_JPRB    ! Window channel first guess threshold

    ! Reject if window channel first guess dep is too big
    CALL FLAG_WINCH(IREJECT, PFGDEP, IWIN1_CH, ZWIN1_T, (/1,2,3,4,5,6,7,8,9,10,11,12,13,14,15/))
    CALL FLAG_WINCH(IREJECT, PFGDEP, IWIN2_CH, ZWIN2_T, (/1,2,3,4,5,6,7,8,9,10,11,12,13,14,15/))
<<<<<<< HEAD
=======

    !Reject if TB_clear-TB_scatt is too big
    IF (LLSCATSCREEN) &
      & CALL FLAG_WINCH(IREJECT, POBS-PFGDEP-PGSCAT, IWIN1_CH, ZWIN1_T, (/2,3,4,5,6,7,8,9,11,12,13,14,15/))
    IF (LLSCATSCREEN) &
      & CALL FLAG_WINCH(IREJECT, POBS-PFGDEP-PGSCAT, IWIN2_CH, ZWIN2_T, (/2,3,4,5,6,7,8,9,11,12,13,14,15/))

  ! MTVZAGY ------------------------------------
  !================================================

  CASE (INST_ID_MTVZAGY)

    ! Quality control: cloud/rain

    IWIN1_CH = 10        ! Window channel number (mid frequency channels  91 GHz pol H)
    ZWIN1_T = 3.0_JPRB    ! Window channel first guess threshold
    BC_QCMTVZAGY(1:29) = 0 
    BC_QCMTVZAGY(10) = -18.00_JPRB 
    ! Reject if window channel first guess dep is too big
!    CALL FLAG_WINCH(IREJECT, PFGDEP, IWIN1_CH, ZWIN1_T, (/1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29/))
    CALL FLAG_WINCH_B(IREJECT, PFGDEP, PBIAS-BC_QCMTVZAGY,IWIN1_CH, ZWIN1_T, (/1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29/))

  ! AMSR2 ------------------------------------
  !================================================

  CASE (INST_ID_AMSR2)

    ! Low Freq channels is used to remove some pixels along coastlines of the Mediterraneans 
    CALL FLAG_WINCH(IREJECT, PFGDEP, 1, 5.0_JPRB, (/ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14/))
    ! Other filters are on the 36 and 89 GHz channels as well as on the 22GHz channel
    CALL FLAG_WINCH(IREJECT, PFGDEP, 9, 5.0_JPRB, (/ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14/))
    CALL FLAG_WINCH(IREJECT, PFGDEP, 11, 5.0_JPRB, (/ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14/))
    CALL FLAG_WINCH(IREJECT, PFGDEP, 12, 5.0_JPRB, (/ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14/))
    CALL FLAG_WINCH(IREJECT, PFGDEP, 13, 5.0_JPRB, (/ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14/))
    CALL FLAG_WINCH(IREJECT, PFGDEP, 14, 5.0_JPRB, (/ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14/))

    ! Reject if 37v - 37h scatter index is too small (over open sea)
    IF(OPENSEA(PLS5, PCI5, PTS5)) THEN
      IF((POBS(12) /= RMDI) .AND. (POBS(11) /= RMDI))THEN
        IF(POBS(11) - POBS(12) < 65.0_JPRB)THEN
          CALL FLAG_BASIC(IREJECT, MF_RAIN, &
                        & (/ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14 /))
        ENDIF
      ELSE
        CALL FLAG_BASIC(IREJECT, MF_BAD, &
                        & (/ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14 /))
      ENDIF
    ENDIF

  ! MWRI ------------------------------------
  !================================================

  CASE (INST_ID_MWRI)

    CALL FLAG_WINCH(IREJECT, PFGDEP, 2, 20.0_JPRB, (/ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10/))
    CALL FLAG_WINCH(IREJECT, PFGDEP, 4, 15.0_JPRB, (/ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10/))
    CALL FLAG_WINCH(IREJECT, PFGDEP, 6, 15.0_JPRB, (/ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10/))
    CALL FLAG_WINCH(IREJECT, PFGDEP, 8, 5.0_JPRB, (/ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10/))
    CALL FLAG_WINCH(IREJECT, PFGDEP, 10,20.0_JPRB, (/ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10/))
>>>>>>> mf-CY46T1_bf.02

END SELECT

! Compute the final flag that will be used in MW_CLEARSKY_SCREEN
CALL KFINAL_FLAG(IREJECT, KREJECT)

IF (LHOOK) CALL DR_HOOK('MW_CLEARSKY_SCREEN_MFDECIS',1,ZHOOK_HANDLE)

! Subroutines for common checks -----------------
!================================================
CONTAINS

  SUBROUTINE KSOFT_PROCESS(KCHANNELS, KHARD, KSOFT)
  ! !!! DO NOT ADD A DR_HOOK CALL HERE: IT WOULD PREVENT INLINING !!!
    INTEGER(KIND=JPIM), INTENT(IN)  :: KCHANNELS(:)
    INTEGER(KIND=JPIM), INTENT(OUT) :: KHARD(:)
    INTEGER(KIND=JPIM), INTENT(IN)  :: KSOFT(:)
   
    INTEGER(KIND=JPIM)  :: JCH, JCH2

    DO JCH = 1, SIZE(KSOFT)
      DO JCH2 = 1, SIZE(KCHANNELS)
        IF (KSOFT(JCH) == KCHANNELS(JCH2)) KHARD(JCH2) = 0_JPIM
      ENDDO
    ENDDO

  END SUBROUTINE KSOFT_PROCESS

  SUBROUTINE KFINAL_FLAG(KREJECT, KFINAL)
  ! !!! DO NOT ADD A DR_HOOK CALL HERE: IT WOULD PREVENT INLINING !!!
    INTEGER(KIND=JPIM), INTENT(IN)  :: KREJECT(:)
    INTEGER(KIND=JPIM), INTENT(OUT) :: KFINAL(:)

    INTEGER(KIND=JPIM)  :: JCH

    DO JCH = 1, SIZE(KREJECT)
      KFINAL(JCH) = 0
      IF (IAND(KREJECT(JCH),MF_ICLOUD) /= 0) KFINAL(JCH) = ND1EVENT%CONTAM_CLD_FLAG
      IF (IAND(KREJECT(JCH),MF_IRAIN) /= 0) KFINAL(JCH) = ND1EVENT%CONTAM_RAIN_FLAG
      IF (IAND(KREJECT(JCH),MF_IBAD) /= 0) KFINAL(JCH) = ND1EVENT%BAD_PRACTICE
      IF (IAND(KREJECT(JCH),MF_IREJECT) == 0) KFINAL(JCH) = - KFINAL(JCH)
    ENDDO

  END SUBROUTINE KFINAL_FLAG

  ! Flag KCHANNELS with the flag given in ARGUMENT
  SUBROUTINE FLAG_BASIC(KREJECT, KFLAG, KCHANNELS, KSOFT)
  ! !!! DO NOT ADD A DR_HOOK CALL HERE: IT WOULD PREVENT INLINING !!!
    INTEGER(KIND=JPIM), INTENT(INOUT)         :: KREJECT(:)
    INTEGER(KIND=JPIM), INTENT(IN)            :: KFLAG
    INTEGER(KIND=JPIM), INTENT(IN)            :: KCHANNELS(:)
    INTEGER(KIND=JPIM), OPTIONAL, INTENT(IN)  :: KSOFT(:)

    INTEGER(KIND=JPIM)  :: JCH
    INTEGER(KIND=JPIM)  :: IHARD(SIZE(KCHANNELS))
       
    IHARD = MF_IREJECT
    IF (PRESENT(KSOFT)) CALL KSOFT_PROCESS(KCHANNELS, IHARD, KSOFT)

    DO JCH = 1, SIZE(KCHANNELS)
      KREJECT(KCHANNELS(JCH)) = MF_FLAG(KREJECT(KCHANNELS(JCH)), KFLAG, IHARD(JCH))
    ENDDO

  END SUBROUTINE FLAG_BASIC

  ! Flag KCHANNELS :
  !   Could flag if lwp > PLWP1
  !   Rain  flag if lwp > PLWP2
  SUBROUTINE FLAG_LWP(SATHDR, & 
                    & KREJECT, KOBS, PLS5, PCI5, PTS5, PLWP1, PLWP2, KCHANNELS, &
                    & KSOFT)
  ! !!! DO NOT ADD A DR_HOOK CALL HERE: IT WOULD PREVENT INLINING !!!
    TYPE(IFS_DBASE_VIEW), INTENT(INOUT)           :: SATHDR 
    INTEGER(KIND=JPIM), INTENT(INOUT)         :: KREJECT(:)
    INTEGER(KIND=JPIM), INTENT(IN)            :: KOBS
    REAL(KIND=JPRB), INTENT(IN)               :: PLS5, PCI5, PTS5, PLWP1, PLWP2
    INTEGER(KIND=JPIM), INTENT(IN)            :: KCHANNELS(:)
    INTEGER(KIND=JPIM), OPTIONAL, INTENT(IN)  :: KSOFT(:)

    INTEGER(KIND=JPIM)  :: JCH
    INTEGER(KIND=JPIM)  :: IHARD(SIZE(KCHANNELS))

    IF(OPENSEA(PLS5, PCI5, PTS5)) THEN
       
      IHARD = MF_IREJECT
      IF (PRESENT(KSOFT)) CALL KSOFT_PROCESS(KCHANNELS, IHARD, KSOFT)

      IF(SATHDR%RADIANCE%LWP_OBS(KOBS) /= RMDI)THEN
        IF(SATHDR%RADIANCE%LWP_OBS(KOBS) > PLWP1 )THEN
          DO JCH = 1, SIZE(KCHANNELS)
            KREJECT(KCHANNELS(JCH)) = MF_FLAG(KREJECT(KCHANNELS(JCH)), MF_CLOUD, IHARD(JCH))
          ENDDO
        ENDIF
        IF(SATHDR%RADIANCE%LWP_OBS(KOBS) > PLWP2 )THEN
          DO JCH = 1, SIZE(KCHANNELS)
            KREJECT(KCHANNELS(JCH)) = MF_FLAG(KREJECT(KCHANNELS(JCH)), MF_RAIN, IHARD(JCH))
          ENDDO
        ENDIF
      ELSE
        DO JCH = 1, SIZE(KCHANNELS)
          KREJECT(KCHANNELS(JCH)) = MF_FLAG(KREJECT(KCHANNELS(JCH)), MF_BAD, IHARD(JCH))
        ENDDO
      ENDIF
    ENDIF

  END SUBROUTINE FLAG_LWP

  ! Flag KCHANNELS :
  !   Could flag if scatt_index > PIDX_TH
  !   (The index to look for is given by KMDBID
  SUBROUTINE FLAG_SCATTIDX(SATHDR, & 
                         & KREJECT, KOBS, KMDBID, PIDX_TH, KCHANNELS, KSOFT)
  ! !!! DO NOT ADD A DR_HOOK CALL HERE: IT WOULD PREVENT INLINING !!!
    TYPE(IFS_DBASE_VIEW), INTENT(INOUT)           :: SATHDR 
    INTEGER(KIND=JPIM), INTENT(INOUT)         :: KREJECT(:)
    INTEGER(KIND=JPIM), INTENT(IN)            :: KOBS, KMDBID
    REAL(KIND=JPRB), INTENT(IN)               :: PIDX_TH
    INTEGER(KIND=JPIM), INTENT(IN)            :: KCHANNELS(:)
    INTEGER(KIND=JPIM), OPTIONAL, INTENT(IN)  :: KSOFT(:)

    INTEGER(KIND=JPIM)  :: JCH
    INTEGER(KIND=JPIM)  :: IHARD(SIZE(KCHANNELS))
       
    IHARD = MF_IREJECT
    IF (PRESENT(KSOFT)) CALL KSOFT_PROCESS(KCHANNELS, IHARD, KSOFT)

    IF(SATHDR%DATA(KOBS,KMDBID) /= RMDI)THEN
      IF(SATHDR%DATA(KOBS,KMDBID) > PIDX_TH)THEN
        DO JCH = 1, SIZE(KCHANNELS)
          KREJECT(KCHANNELS(JCH))= MF_FLAG(KREJECT(KCHANNELS(JCH)), MF_CLOUD, IHARD(JCH))
        ENDDO
      ENDIF
    ELSE
      DO JCH = 1, SIZE(KCHANNELS)
        KREJECT(KCHANNELS(JCH)) = MF_FLAG(KREJECT(KCHANNELS(JCH)), MF_BAD, IHARD(JCH))
      ENDDO
    ENDIF 
    
  END SUBROUTINE FLAG_SCATTIDX

  ! Flag KCHANNELS :
  !   Could flag if abs(fg_depar(ch=KCH)) > PMAXDEP
  SUBROUTINE FLAG_WINCH(KREJECT, PFGDEP, KCH, PMAXDEP, KCHANNELS, KSOFT)
  ! !!! DO NOT ADD A DR_HOOK CALL HERE: IT WOULD PREVENT INLINING !!!
    INTEGER(KIND=JPIM), INTENT(INOUT)         :: KREJECT(:)
    REAL(KIND=JPRB), INTENT(IN)               :: PFGDEP(:)
    INTEGER(KIND=JPIM), INTENT(IN)            :: KCH
    REAL(KIND=JPRB), INTENT(IN)               :: PMAXDEP
    INTEGER(KIND=JPIM), INTENT(IN)            :: KCHANNELS(:)
    INTEGER(KIND=JPIM), OPTIONAL, INTENT(IN)  :: KSOFT(:)

    INTEGER(KIND=JPIM)  :: JCH
    INTEGER(KIND=JPIM)  :: IHARD(SIZE(KCHANNELS))

    IF(ABS(PFGDEP(KCH)) > PMAXDEP)THEN

      IHARD = MF_IREJECT
      IF (PRESENT(KSOFT)) CALL KSOFT_PROCESS(KCHANNELS, IHARD, KSOFT)

      DO JCH = 1, SIZE(KCHANNELS)
        KREJECT(KCHANNELS(JCH)) = MF_FLAG(KREJECT(KCHANNELS(JCH)), MF_CLOUD, IHARD(JCH))
      ENDDO

    ENDIF
    
  END SUBROUTINE FLAG_WINCH

  ! Flag KCHANNELS :
  !   Could flag if abs(fg_depar(ch=KCH) + biascorr(ch=KCH)) > PMAXDEP
  SUBROUTINE FLAG_WINCH_B(KREJECT, PFGDEP, PBIAS, KCH, PMAXDEP, KCHANNELS, &
                        & KSOFT)
  ! !!! DO NOT ADD A DR_HOOK CALL HERE: IT WOULD PREVENT INLINING !!!
    INTEGER(KIND=JPIM), INTENT(INOUT)         :: KREJECT(:)
    REAL(KIND=JPRB), INTENT(IN)               :: PFGDEP(:), PBIAS(:)
    INTEGER(KIND=JPIM), INTENT(IN)            :: KCH
    REAL(KIND=JPRB), INTENT(IN)               :: PMAXDEP
    INTEGER(KIND=JPIM), INTENT(IN)            :: KCHANNELS(:)
    INTEGER(KIND=JPIM), OPTIONAL, INTENT(IN)  :: KSOFT(:)

    INTEGER(KIND=JPIM)  :: JCH
    INTEGER(KIND=JPIM)  :: IHARD(SIZE(KCHANNELS))

    IF(ABS(PFGDEP(KCH)+PBIAS(KCH)) > PMAXDEP)THEN

      IHARD = MF_IREJECT
      IF (PRESENT(KSOFT)) CALL KSOFT_PROCESS(KCHANNELS, IHARD, KSOFT)
      
      DO JCH = 1, SIZE(KCHANNELS)
        KREJECT(KCHANNELS(JCH)) = MF_FLAG(KREJECT(KCHANNELS(JCH)), MF_CLOUD, IHARD(JCH))
      ENDDO

    ENDIF
    
  END SUBROUTINE FLAG_WINCH_B


END SUBROUTINE MW_CLEARSKY_SCREEN_MFDECIS
