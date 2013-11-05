SUBROUTINE MW_CLEARSKY_SCREEN_MFDECIS(KOBS,KSENSOR,PZENANG,PLAT,PLS5,PCI5,PTS5, &
                                    & PFGDEP, POBS, KREJECT)

!**** * - MW_CLEARSKY_SCREEN_ECDECIS: 
!              Performs the QC of AMSU-A, -B, MHS, and ATMS (window channel
!              check, LWP, ...).
!              To be used at Meteo-France only.

!  Niels Bormann        ECMWF   11/11/2011


!**   INTERFACE/ARGUMENTS:
!     --------------------
!
!     KOBS - Observation number
!     KSENSOR - Sensor ID
!     PZEANG - Zenith angle [deg]
!     PLS5 - Land/sea mask
!
!**   MODIFICATIONS
!     -------------
!     LF. Meunier    5-Sep-2012 Change in ATMS thresholds
!     LF. Meunier   26-Aug-2013 Derived from MW_CLEARSKY_SCREEN and adapted to
!                               Meteo-France
!
!----------------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDB
USE YOMANCS  , ONLY : RMDI
USE YOMEMIS  , ONLY : RTSTH_ICE, RISTH, RLSTH_EMIS
USE YOMNMEV  , ONLY : ND1EVENT
USE YOMSATS  , ONLY : MSENSOR_ATMS, MSENSOR_AMSUA

!----------------------------------------------------------------------

IMPLICIT NONE

! Arguments

INTEGER(KIND=JPIM), INTENT(IN) :: KOBS     ! Observation index
INTEGER(KIND=JPIM), INTENT(IN) :: KSENSOR  ! Sensor ID
REAL(KIND=JPRB), INTENT(IN)    :: PZENANG  ! Zenith angle (degrees)
REAL(KIND=JPRB), INTENT(IN)    :: PLAT     ! Latitude (degrees)
REAL(KIND=JPRB), INTENT(IN)    :: PLS5     ! Land/sea mask
REAL(KIND=JPRB), INTENT(IN)    :: PCI5     ! Sea-ice mask
REAL(KIND=JPRB), INTENT(IN)    :: PTS5     ! Surface temperature
REAL(KIND=JPRB), INTENT(IN)    :: PFGDEP(:)! First guess departures
REAL(KIND=JPRB), INTENT(IN)    :: POBS(:)  ! Observation value
INTEGER(KIND=JPIM), INTENT(OUT):: KREJECT(:)  ! Rejection flag

!----------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcobs.func.h"
#include "openmp_obs.h"

!----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('MW_CLEARSKY_SCREEN_MFDECIS',0,ZHOOK_HANDLE)

KREJECT = -1

SELECT CASE (KSENSOR)

  ! AMSU-A------------------------------------
  !================================================

  CASE (MSENSOR_AMSUA)

    ! Quality control: cloud/rain

    ! Reject if scatter index is too large 

    IF(PLS5 < 0.01_JPRB .AND. PCI5 < 0.01_JPRB)THEN
      ! Over open-sea

      ! Reject if LWP is too large (over open sea)
  
      ! Might seem redundant but the blacklist is bugged !
      IF(SATHDR(KOBS,MDB_LWP_OBS) /= RMDI)THEN
        IF(SATHDR(KOBS,MDB_LWP_OBS) > 0.3_JPRB )THEN
          KREJECT(5:6) = ND1EVENT%CONTAM_CLD_FLAG
          ! KREJECT(1:6) = ND1EVENT%CONTAM_CLD_FLAG
          ! KREJECT(15)  = ND1EVENT%CONTAM_CLD_FLAG
        ENDIF
      ENDIF

    ELSE
      ! Over land or sea-ice

      IF(PLS5 > 0.5_JPRB)THEN
        ! The following lines are adapted from the old surface classifications,
        ! and are intended to identify snow-free surfaces
        IF(POBS(1) /= RMDI .AND. POBS(2) /= RMDI .AND. POBS(15) /= RMDI &
         &  .AND. ( POBS(1) - POBS(2) <= 1.0_JPRB .OR. POBS(15) >= 230.0_JPRB) &
         &  .AND. ( POBS(1) - POBS(15) <= 1.0_JPRB .OR. POBS(1) >= 258.0_JPRB) &
         &  .AND. SATHDR(KOBS,MDB_SCATTERINDEX_23_89) > 3.0_JPRB)THEN
          KREJECT(5:6) = ND1EVENT%CONTAM_CLD_FLAG
          ! KREJECT(1:6) = ND1EVENT%CONTAM_CLD_FLAG
          ! KREJECT(15)  = ND1EVENT%CONTAM_CLD_FLAG
        ENDIF
      ENDIF

    ENDIF


  ! ATMS--------------------------------------
  !================================================

  CASE (MSENSOR_ATMS)

    ! Quality control: cloud/rain

    ! Reject if LWP is too large (over open sea)

    IF(PLS5 < 0.01_JPRB .AND. PCI5 < 0.01_JPRB)THEN
      IF(SATHDR(KOBS,MDB_LWP_OBS) /= RMDI)THEN
        IF(SATHDR(KOBS,MDB_LWP_OBS) > 0.12_JPRB )THEN
          KREJECT(1:7) = ND1EVENT%CONTAM_CLD_FLAG
          KREJECT(16:18) = ND1EVENT%CONTAM_CLD_FLAG
        ENDIF
        IF(SATHDR(KOBS,MDB_LWP_OBS) > 0.15_JPRB )THEN
          KREJECT(8) = ND1EVENT%CONTAM_CLD_FLAG
          KREJECT(19:20) = ND1EVENT%CONTAM_CLD_FLAG
        ENDIF
        IF(SATHDR(KOBS,MDB_LWP_OBS) > 0.3_JPRB )THEN
          KREJECT(1:8) = ND1EVENT%CONTAM_RAIN_FLAG
          KREJECT(16:20) = ND1EVENT%CONTAM_RAIN_FLAG
        ENDIF
      ELSE
        KREJECT(1:8)   = ND1EVENT%BAD_PRACTICE
        KREJECT(16:20) = ND1EVENT%BAD_PRACTICE
      ENDIF
    ENDIF

    ! Reject if scatter index is too large 

    IF(PLS5 < 0.01_JPRB .AND. PCI5 < 0.01_JPRB)THEN
      ! Over open-sea
      IF(SATHDR(KOBS,MDB_SCATTERINDEX_89_157) /= RMDI)THEN
        IF(SATHDR(KOBS,MDB_SCATTERINDEX_89_157) > 10.0_JPRB)THEN
          KREJECT(16:22) = ND1EVENT%CONTAM_CLD_FLAG
        ENDIF
      ELSE
        KREJECT(16:22) = ND1EVENT%BAD_PRACTICE
      ENDIF 
    ELSE
      ! Over land or sea-ice
      IF(SATHDR(KOBS,MDB_SCATTERINDEX_89_157) /= RMDI)THEN
        IF(SATHDR(KOBS,MDB_SCATTERINDEX_89_157) > 5.0_JPRB)THEN
          KREJECT(6:8)   = ND1EVENT%CONTAM_CLD_FLAG
          KREJECT(16:22) = ND1EVENT%CONTAM_CLD_FLAG
        ENDIF
      ELSE
        KREJECT(6:8)   = ND1EVENT%BAD_PRACTICE
        KREJECT(16:22) = ND1EVENT%BAD_PRACTICE
      ENDIF 
    ENDIF

END SELECT

IF (LHOOK) CALL DR_HOOK('MW_CLEARSKY_SCREEN_MFDECIS',1,ZHOOK_HANDLE)

END SUBROUTINE MW_CLEARSKY_SCREEN_MFDECIS
