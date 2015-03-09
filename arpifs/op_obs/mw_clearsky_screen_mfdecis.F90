SUBROUTINE MW_CLEARSKY_SCREEN_MFDECIS(KOBS,KSENSOR,PLAT,PLS5,PCI5,PTS5, &
                                    & PFGDEP, PBIAS, POBS, KREJECT)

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
!
!----------------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDB
USE YOMANCS  , ONLY : RMDI
USE YOMEMIS  , ONLY : RTSTH_ICE, RISTH, RLSTH_EMIS
USE YOMNMEV  , ONLY : ND1EVENT
USE RTTOV_CONST, ONLY: INST_ID_ATMS, INST_ID_AMSUA, INST_ID_AMSUB, INST_ID_MHS, &
                    & INST_ID_SSMIS, INST_ID_SAPHIR
USE YOMSCC   , ONLY : BC_QCSAPHIR
!----------------------------------------------------------------------

IMPLICIT NONE

! Arguments

INTEGER(KIND=JPIM), INTENT(IN) :: KOBS     ! Observation index
INTEGER(KIND=JPIM), INTENT(IN) :: KSENSOR  ! Sensor ID
REAL(KIND=JPRB), INTENT(IN)    :: PLAT     ! Latitude (degrees)
REAL(KIND=JPRB), INTENT(IN)    :: PLS5     ! Land/sea mask
REAL(KIND=JPRB), INTENT(IN)    :: PCI5     ! Sea-ice mask
REAL(KIND=JPRB), INTENT(IN)    :: PTS5     ! Surface temperature
REAL(KIND=JPRB), INTENT(IN)    :: PFGDEP(:)! First guess departures
REAL(KIND=JPRB), INTENT(IN)    :: PBIAS(:) ! Bias correction
REAL(KIND=JPRB), INTENT(IN)    :: POBS(:)  ! Observation value
INTEGER(KIND=JPIM), INTENT(OUT):: KREJECT(:)  ! Rejection flag (output)

!----------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

REAL(KIND=JPRB)     :: ZLWP_T1, ZLWP_T1b, ZLWP_T2, ZWIN1_T, ZWIN2_T
REAL(KIND=JPRB)     :: ZSCATT_SEA, ZSCATT_LAND
INTEGER(KIND=JPIM)  :: IWIN1_CH, IWIN2_CH

#define OPENSEA(LSM, SIM, TS) ((LSM < RLSTH_EMIS) .AND. (SIM < RISTH) .AND. (TS > RTSTH_ICE))

#include "fcobs.func.h"
#include "openmp_obs.h"

!----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('MW_CLEARSKY_SCREEN_MFDECIS',0,ZHOOK_HANDLE)

KREJECT = -1

SELECT CASE (KSENSOR)

  ! AMSU-A------------------------------------
  !================================================

  CASE (INST_ID_AMSUA)

    ! Quality control: cloud/rain

    ZLWP_T1 = 0.12_JPRB  ! LWP Threshold for clouds
    ZLWP_T2 = 0.3_JPRB   ! LWP Threshold for rain
    IWIN1_CH = 4         ! Window channel number
    ZWIN1_T = 0.7_JPRB   ! Window channel first guess threshold

    ! Reject if LWP is too large (over open sea)
    CALL FLAG_LWP(KREJECT, KOBS, PLS5, PCI5, PTS5, ZLWP_T1, ZLWP_T2, &
                & (/ 5, 6, 7 /))
    ! Reject if window channel first guess dep is too big
    CALL FLAG_WINCH(KREJECT, PFGDEP, IWIN1_CH, ZWIN1_T, (/ 5, 6, 7 /))
    ! Idem for ch8 but only in the Tropics
    IF (ABS(PLAT) <= 30.) THEN
      CALL FLAG_LWP(KREJECT, KOBS, PLS5, PCI5, PTS5, ZLWP_T1, ZLWP_T2, &
                  & (/ 8 /))
      CALL FLAG_WINCH(KREJECT, PFGDEP, IWIN1_CH, ZWIN1_T, (/ 8 /))
    ENDIF

    ! Over land
    IF(PLS5 > 0.5_JPRB)THEN
      ! The following lines are adapted from the old surface classifications,
      ! and are intended to identify snow-free surfaces
      IF(POBS(1) /= RMDI .AND. POBS(2) /= RMDI .AND. POBS(15) /= RMDI &
       &  .AND. ( POBS(1) - POBS(2) <= 1.0_JPRB .OR. POBS(15) >= 230.0_JPRB) &
       &  .AND. ( POBS(1) - POBS(15) <= 1.0_JPRB .OR. POBS(1) >= 258.0_JPRB) &
       &  .AND. SATHDR(KOBS,MDB_SCATTERINDEX_23_89) > 3.0_JPRB)THEN
        KREJECT(5:6) = ND1EVENT%CONTAM_CLD_FLAG
      ENDIF
    ENDIF

  ! AMSU-B and MHS ---------------------------
  !================================================

  CASE (INST_ID_AMSUB, INST_ID_MHS)

    ! Quality control: cloud/rain

    IWIN1_CH = 2         ! Window channel number
    ZWIN1_T = 5.0_JPRB   ! Window channel first guess threshold

    ! Reject if window channel first guess dep is too big
    CALL FLAG_WINCH(KREJECT, PFGDEP, IWIN1_CH, ZWIN1_T, (/ 3, 4, 5 /))

  ! SAPHIR -----------------------------------
  !================================================

  CASE (INST_ID_SAPHIR)

    ! Quality control: cloud/rain

    IWIN1_CH = 6         ! Window channel number
    ZWIN1_T = 5.0_JPRB   ! Window channel first guess threshold

    ! Reject if window channel first guess dep is too big
    CALL FLAG_WINCH_B(KREJECT, PFGDEP, PBIAS-BC_QCSAPHIR, IWIN1_CH, ZWIN1_T, &
                    & (/ 1, 2, 3, 4, 5, 6 /))

  ! ATMS--------------------------------------
  !================================================

  CASE (INST_ID_ATMS)

    ! Quality control: cloud/rain

    ZLWP_T1 = 0.12_JPRB  ! LWP Threshold for clouds (very-low peaking channels)
    ZLWP_T1b = 0.15_JPRB ! LWP Threshold for clouds (     low peaking channels)
    ZLWP_T2 = 0.3_JPRB   ! LWP Threshold for rain
    IWIN1_CH = 5         ! Window channel number (temperature channels)
    ZWIN1_T = 0.7_JPRB   ! Window channel first guess threshold
    IWIN2_CH = 17        ! Window channel number (humidity channels)
    ZWIN2_T = 5.0_JPRB   ! Window channel first guess threshold
    ZSCATT_SEA = 10.0_JPRB  ! Scatt index thres. for 89-165Ghz over sea
    ZSCATT_LAND = 5.0_JPRB  ! Scatt index thres. for 89-165Ghz over land/sea-ice

    ! Reject if LWP is too large (over open sea)
    CALL FLAG_LWP(KREJECT, KOBS, PLS5, PCI5, PTS5, ZLWP_T1, ZLWP_T2, &
                & (/ 1, 2, 3, 4, 5, 6, 7, 16, 17, 18 /))
    CALL FLAG_LWP(KREJECT, KOBS, PLS5, PCI5, PTS5, ZLWP_T1b, ZLWP_T2, &
                & (/ 8, 19, 20 /))

    ! Reject if scatter index is too large 
    IF(OPENSEA(PLS5, PCI5, PTS5)) THEN
      ! Over open-sea
      CALL FLAG_SCATTIDX(KREJECT, KOBS, MDB_SCATTERINDEX_89_157, ZSCATT_SEA, &
                       & (/ 16, 17, 18, 19, 20, 21, 22 /))
    ELSE
      ! Over land or sea-ice
      CALL FLAG_SCATTIDX(KREJECT, KOBS, MDB_SCATTERINDEX_89_157, ZSCATT_LAND, &
                       & (/ 6, 7, 8, 16, 17, 18, 19, 20, 21, 22 /))
    ENDIF

    ! Reject if window channel first guess dep is too big
    CALL FLAG_WINCH(KREJECT, PFGDEP, IWIN1_CH, ZWIN1_T, (/ 6, 7 /))
    ! For ch 8, only in the Tropics
    IF (ABS(PLAT) <= 30.) THEN
      CALL FLAG_WINCH(KREJECT, PFGDEP, IWIN1_CH, ZWIN1_T, (/ 8 /))
    ENDIF
    CALL FLAG_WINCH(KREJECT, PFGDEP, IWIN2_CH, ZWIN2_T, (/ 18, 19, 20, 21, 22 /))

  ! SSMIS ------------------------------------
  !================================================

  CASE (INST_ID_SSMIS)

    ! Quality control: cloud/rain

    ZLWP_T1 = 0.015_JPRB  ! LWP Threshold for clouds (very-low peaking channels)
    ZLWP_T1b = 0.3_JPRB   ! LWP Threshold for clouds (     low peaking channels)
    ZLWP_T2 = 0.3_JPRB    ! LWP Threshold for rain
    IWIN1_CH = 2          ! Window channel number (temperature channels)
    ZWIN1_T = 0.7_JPRB    ! Window channel first guess threshold
    IWIN2_CH = 8          ! Window channel number (humidity channels)
    ZWIN2_T = 5.0_JPRB    ! Window channel first guess threshold
    ZSCATT_SEA = 40.0_JPRB  ! Scatt index thres. for 37v-37h over sea

    ! Reject if LWP is too large (over open sea)
    CALL FLAG_LWP(KREJECT, KOBS, PLS5, PCI5, PTS5, ZLWP_T1b, ZLWP_T2, &
                & (/ 1, 2, 3, 4 /))
    CALL FLAG_LWP(KREJECT, KOBS, PLS5, PCI5, PTS5, ZLWP_T1, ZLWP_T2, &
                & (/ 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18 /))

    ! Reject if 37v - 37h scatter index is too small (over open sea)
    IF(OPENSEA(PLS5, PCI5, PTS5)) THEN
      IF((POBS(15) /= RMDI) .AND. (POBS(16) /= RMDI))THEN
        IF(POBS(16) - POBS(15) < ZSCATT_SEA)THEN
          KREJECT(8:18) = ND1EVENT%CONTAM_RAIN_FLAG
        ENDIF
      ELSE
        KREJECT(8:18)   = ND1EVENT%BAD_PRACTICE
      ENDIF 
    ENDIF

    ! Reject if window channel first guess dep is too big
    CALL FLAG_WINCH(KREJECT, PFGDEP, IWIN1_CH, ZWIN1_T, (/ 3, 4, 5, 6, 7 /))
    CALL FLAG_WINCH(KREJECT, PFGDEP, IWIN2_CH, ZWIN2_T, (/ 9, 10, 11 /))

END SELECT

IF (LHOOK) CALL DR_HOOK('MW_CLEARSKY_SCREEN_MFDECIS',1,ZHOOK_HANDLE)

! Subroutines for common checks -----------------
!================================================
CONTAINS

  ! Flag KCHANNELS :
  !   Could flag if lwp > PLWP1
  !   Rain  flag if lwp > PLWP2
  SUBROUTINE FLAG_LWP(KREJECT, KOBS, PLS5, PCI5, PTS5, PLWP1, PLWP2, KCHANNELS)
    INTEGER(KIND=JPIM), INTENT(INOUT) :: KREJECT(:)
    INTEGER(KIND=JPIM), INTENT(IN) :: KOBS
    REAL(KIND=JPRB), INTENT(IN)       :: PLS5, PCI5, PTS5, PLWP1, PLWP2
    INTEGER(KIND=JPIM), INTENT(IN)    :: KCHANNELS(:)

    INTEGER(KIND=JPIM)  :: JCH, INCH

    IF(OPENSEA(PLS5, PCI5, PTS5)) THEN
      INCH = SIZE(KCHANNELS)
      IF(SATHDR(KOBS,MDB_LWP_OBS) /= RMDI)THEN
        IF(SATHDR(KOBS,MDB_LWP_OBS) > PLWP1 )THEN
          DO JCH = 1, INCH
            KREJECT(KCHANNELS(JCH)) = ND1EVENT%CONTAM_CLD_FLAG
          ENDDO
        ENDIF
        IF(SATHDR(KOBS,MDB_LWP_OBS) > PLWP2 )THEN
          DO JCH = 1, INCH
            KREJECT(KCHANNELS(JCH)) = ND1EVENT%CONTAM_RAIN_FLAG
          ENDDO
        ENDIF
      ELSE
        DO JCH = 1, INCH
          KREJECT(KCHANNELS(JCH))   = ND1EVENT%BAD_PRACTICE
        ENDDO
      ENDIF
    ENDIF

  END SUBROUTINE FLAG_LWP

  ! Flag KCHANNELS :
  !   Could flag if scatt_index > PIDX_TH
  !   (The index to look for is given by KMDBID
  SUBROUTINE FLAG_SCATTIDX(KREJECT, KOBS, KMDBID, PIDX_TH, KCHANNELS)
    INTEGER(KIND=JPIM), INTENT(INOUT) :: KREJECT(:)
    INTEGER(KIND=JPIM), INTENT(IN)    :: KOBS, KMDBID
    REAL(KIND=JPRB), INTENT(IN)       :: PIDX_TH
    INTEGER(KIND=JPIM), INTENT(IN)    :: KCHANNELS(:)

    INTEGER(KIND=JPIM)  :: JCH, INCH

    INCH = SIZE(KCHANNELS)
    IF(SATHDR(KOBS,KMDBID) /= RMDI)THEN
      IF(SATHDR(KOBS,KMDBID) > PIDX_TH)THEN
        DO JCH = 1, INCH
          KREJECT(KCHANNELS(JCH)) = ND1EVENT%CONTAM_CLD_FLAG
        ENDDO
      ENDIF
    ELSE
      DO JCH = 1, INCH
        KREJECT(KCHANNELS(JCH))   = ND1EVENT%BAD_PRACTICE
      ENDDO
    ENDIF 
    
  END SUBROUTINE FLAG_SCATTIDX

  ! Flag KCHANNELS :
  !   Could flag if abs(fg_depar(ch=KCH)) > PMAXDEP
  SUBROUTINE FLAG_WINCH(KREJECT, PFGDEP, KCH, PMAXDEP, KCHANNELS)
    INTEGER(KIND=JPIM), INTENT(INOUT) :: KREJECT(:)
    REAL(KIND=JPRB), INTENT(IN)       :: PFGDEP(:)
    INTEGER(KIND=JPIM), INTENT(IN)    :: KCH
    REAL(KIND=JPRB), INTENT(IN)       :: PMAXDEP
    INTEGER(KIND=JPIM), INTENT(IN)    :: KCHANNELS(:)

    INTEGER(KIND=JPIM)  :: JCH, INCH

    INCH = SIZE(KCHANNELS)
    IF(ABS(PFGDEP(KCH)) > PMAXDEP)THEN
      DO JCH = 1, INCH
        KREJECT(KCHANNELS(JCH)) = ND1EVENT%CONTAM_CLD_FLAG
      ENDDO
    ENDIF
    
  END SUBROUTINE FLAG_WINCH

  ! Flag KCHANNELS :
  !   Could flag if abs(fg_depar(ch=KCH) + biascorr(ch=KCH)) > PMAXDEP
  SUBROUTINE FLAG_WINCH_B(KREJECT, PFGDEP, PBIAS, KCH, PMAXDEP, KCHANNELS)
    INTEGER(KIND=JPIM), INTENT(INOUT) :: KREJECT(:)
    REAL(KIND=JPRB), INTENT(IN)       :: PFGDEP(:), PBIAS(:)
    INTEGER(KIND=JPIM), INTENT(IN)    :: KCH
    REAL(KIND=JPRB), INTENT(IN)       :: PMAXDEP
    INTEGER(KIND=JPIM), INTENT(IN)    :: KCHANNELS(:)

    INTEGER(KIND=JPIM)  :: JCH, INCH

    INCH = SIZE(KCHANNELS)
    IF(ABS(PFGDEP(KCH)+PBIAS(KCH)) > PMAXDEP)THEN
      DO JCH = 1, INCH
        KREJECT(KCHANNELS(JCH)) = ND1EVENT%CONTAM_CLD_FLAG
      ENDDO
    ENDIF
    
  END SUBROUTINE FLAG_WINCH_B

#include "openmp_obs_undef.h"

END SUBROUTINE MW_CLEARSKY_SCREEN_MFDECIS
