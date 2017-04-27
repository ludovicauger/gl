SUBROUTINE MW_CLEARSKY_SCREEN_ECDECIS(SATHDR, & 
                                    & KOBS,KSENSOR,PLAT,PLS5,PCI5,PTS5, &
                                    & PFGDEP, POBS, KREJECT)

!**** * - MW_CLEARSKY_SCREEN_ECDECIS: 
!              Performs the QC of AMSU-A, -B, MHS, and ATMS (window channel
!              check, LWP, ...).
!              To be used at ECMWF only.

!  Niels Bormann        ECMWF   11/11/2011


!**   INTERFACE/ARGUMENTS:
!     --------------------
!
!     KOBS - Observation number
!     KSENSOR - Sensor ID
!     PLAT    - Lattitude
!     PLS5    - Land/sea mask
!     PCI5    - Sea-ice mask
!     PTS5    - Surface temperature
!     PFGDEP  - First Guess departures (bias corrected)
!     POBS    - Observation value
!     KREJECT - Rejection flag (OUT)
!
!**   MODIFICATIONS
!     -------------
!     LF. Meunier    5-Sep-2012 Change in ATMS thresholds
!     LF. Meunier   26-Aug-2013 Derived from MW_CLEARSKY_SCREEN
!     H. Lawrence   12-Feb-2014 ATMS over land
!     C. Lupu      19-Nov-2011 Updates to sensors and platform lists from rttov_consts
!     P. Weston     25-Oct-2016 Treat missing AMSU-A channels 1,2 or 15 properly
!     P. Weston     06-Dec-2016 Treat missing cloud lwp properly
!
!----------------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM, JPRB, JPRD
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK

USE YOMANCS  , ONLY : RMDI
USE YOMEMIS  , ONLY : RTSTH_ICE, RISTH, RLSTH_EMIS
USE YOMNMEV  , ONLY : ND1EVENT
USE DBASE_VIEW_MOD, ONLY: DBASE_VIEW
USE RTTOV_CONST  , ONLY : INST_ID_AMSUA, INST_ID_ATMS, INST_ID_AMSUB, INST_ID_MHS,&
 &                    INST_ID_MWHS, INST_ID_MWTS, INST_ID_MWTS2

!----------------------------------------------------------------------

IMPLICIT NONE

! Arguments

TYPE(DBASE_VIEW), INTENT(INOUT) :: SATHDR 
INTEGER(KIND=JPIM), INTENT(IN) :: KOBS     ! Observation index
INTEGER(KIND=JPIM), INTENT(IN) :: KSENSOR  ! Sensor ID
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

!----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('MW_CLEARSKY_SCREEN_ECDECIS',0,ZHOOK_HANDLE)

KREJECT = 0

SELECT CASE (KSENSOR)

  ! AMSUA
  !================================================

  CASE (INST_ID_AMSUA)


    ! Quality control: cloud/rain

    ! Rejections if FG departure in window channel is too large
    ! Channel 3 is used for this over sea, channel 4 over land/sea-ice

    IF(      PLS5 >= RLSTH_EMIS .OR. PCI5 >= RISTH &
     & .OR. (PLS5 < RLSTH_EMIS .AND. PTS5 < RTSTH_ICE))THEN
      ! Over land/seaice
      IF(ABS(PLAT) > 30.0_JPRB)THEN
        IF(ABS(PFGDEP(4)) > 0.7_JPRB)THEN
          KREJECT(1:7) = ND1EVENT%CONTAM_CLD_FLAG
          KREJECT(15)  = ND1EVENT%CONTAM_CLD_FLAG
        ENDIF
      ELSE
        IF(ABS(PFGDEP(4)) > 0.7_JPRB)THEN
          KREJECT(1:8) = ND1EVENT%CONTAM_CLD_FLAG
          KREJECT(15)  = ND1EVENT%CONTAM_CLD_FLAG
        ENDIF
      ENDIF
    ELSE
      ! Over sea/water

      ! channels 1 - 5, 15
      IF(ABS(PFGDEP(3)) > 3.0_JPRB)THEN
          KREJECT(1:5) = ND1EVENT%CONTAM_CLD_FLAG
          KREJECT(15)  = ND1EVENT%CONTAM_CLD_FLAG
      ENDIF

      ! channels 6 -8
      IF(SATHDR%DATA(KOBS,SATHDR%SCATTERINDEX_23_89_AT_RADIANCE) /= RMDI .AND. &
         SATHDR%DATA(KOBS,SATHDR%LWP_OBS_AT_RADIANCE) /= RMDI ) THEN
    
        ! use scatterindex combined with lwp filter if available
        IF(ABS(PLAT) > 30.0_JPRB)THEN
          IF(SATHDR%DATA(KOBS,SATHDR%SCATTERINDEX_23_89_AT_RADIANCE) > 5_JPRB)THEN
            KREJECT(6:7) = ND1EVENT%CONTAM_CLD_FLAG
          ENDIF
        ELSE
          IF(SATHDR%DATA(KOBS,SATHDR%SCATTERINDEX_23_89_AT_RADIANCE) > 5_JPRB)THEN
            KREJECT(6:8) = ND1EVENT%CONTAM_CLD_FLAG
          ENDIF
        ENDIF

      ELSE 
        ! use old fg dep screening if no scatterindex or lwp
        IF(ABS(PLAT) > 30.0_JPRB)THEN
          IF(ABS(PFGDEP(3)) > 3.0_JPRB)THEN
              KREJECT(6:7) = ND1EVENT%CONTAM_CLD_FLAG
          ENDIF
        ELSE
          IF(ABS(PFGDEP(3)) > 3.0_JPRB)THEN
              KREJECT(6:8) = ND1EVENT%CONTAM_CLD_FLAG
          ENDIF
        ENDIF

      ENDIF

      ! Reject if LWP is too large (over open sea)

      IF(SATHDR%DATA(KOBS,SATHDR%LWP_OBS_AT_RADIANCE) /= RMDI)THEN
        IF(SATHDR%DATA(KOBS,SATHDR%LWP_OBS_AT_RADIANCE) > 0.3_JPRB )THEN
          KREJECT(1:6) = ND1EVENT%CONTAM_CLD_FLAG
          KREJECT(15)  = ND1EVENT%CONTAM_CLD_FLAG
        ENDIF
      ELSE
        KREJECT(5:6)   = ND1EVENT%BAD_PRACTICE
      ENDIF
       
    ENDIF

    ! Reject if scatter index is too large (over snow-free land)    

    IF(PLS5 > 0.5_JPRB)THEN
      ! The following lines are adapted from the old surface classifications,
      ! and are intended to identify snow-free surfaces
      ! LFM                                    Bug here ? | should be POBS(15) ?
      IF(POBS(1) /= RMDI .AND. POBS(2) /= RMDI .AND. POBS(15) /= RMDI) THEN
        IF(( POBS(1) - POBS(2) <= 1.0_JPRB .OR. POBS(15) >= 230.0_JPRB) &
      ! LFM       | I think there is a .OR. statement missing (see mw_clearsky_screen_mfdecis.F90)
       &  .AND. ( POBS(1) >= 258.0_JPRB) &
       &  .AND. SATHDR%DATA(KOBS,SATHDR%SCATTERINDEX_23_89_AT_RADIANCE) > 3.0_JPRB)THEN
          KREJECT(1:6) = ND1EVENT%CONTAM_CLD_FLAG
          KREJECT(15)  = ND1EVENT%CONTAM_CLD_FLAG
        ENDIF
      ELSE
        KREJECT(5:6)   = ND1EVENT%BAD_PRACTICE
      ENDIF
    ENDIF

  ! MHS/AMSUB
  !================================================

  CASE (INST_ID_MHS, INST_ID_AMSUB)

    ! Quality control: cloud/rain

    ! Rejections if FG departure in window channel is too large

    IF(      (PLS5 < RLSTH_EMIS .OR. PCI5 >= PLS5) &
     & .AND. (PTS5 < RTSTH_ICE .OR. PCI5 >= RISTH))THEN
      ! Use channel 1 for QC over sea-ice
      IF(ABS(PFGDEP(1)) > 5.0_JPRB)THEN
        KREJECT(1:5) = ND1EVENT%CONTAM_CLD_FLAG
      ENDIF
    ELSE
      ! Otherwise channel 2
      IF(ABS(PFGDEP(2)) > 5.0_JPRB)THEN
        KREJECT(1:5) = ND1EVENT%CONTAM_CLD_FLAG
      ENDIF      
    ENDIF

  ! ATMS--------------------------------------
  !================================================

  CASE (INST_ID_ATMS)

    ! Quality control: cloud/rain

    ! Rejections if FG departure in window channel is too large
    IF(      PLS5 >= RLSTH_EMIS .OR. PCI5 >= RISTH &
     & .OR. (PLS5 < RLSTH_EMIS .AND. PTS5 < RTSTH_ICE))THEN
      ! Over land or seaice
      ! Temperature-sounding channels
      IF(PFGDEP(5) /= RMDI)THEN
        IF(ABS(PFGDEP(5)) > 0.7_JPRB)THEN
          KREJECT(1:8) = ND1EVENT%CONTAM_CLD_FLAG
        ENDIF
      ELSE
        KREJECT(1:8)   = ND1EVENT%BAD_PRACTICE
      ENDIF
      ! Humidity-sounding channels
      IF(      (PLS5 < RLSTH_EMIS .OR. PCI5 >= PLS5) &
       & .AND. (PTS5 < RTSTH_ICE .OR. PCI5 >= RISTH))THEN
        ! Use channel 16 for QC over sea-ice
        IF(PFGDEP(16) /= RMDI)THEN
          IF(ABS(PFGDEP(16)) > 5.0_JPRB)THEN
            KREJECT(16:22) = ND1EVENT%CONTAM_CLD_FLAG
          ENDIF
        ELSE
          KREJECT(16:22)   = ND1EVENT%BAD_PRACTICE
        ENDIF
      ELSE
        ! Otherwise channel 17
        IF(PFGDEP(17) /= RMDI)THEN
          IF(ABS(PFGDEP(17)) > 5.0_JPRB)THEN
            KREJECT(16:22) = ND1EVENT%CONTAM_CLD_FLAG
          ENDIF
        ELSE
          KREJECT(16:22)   = ND1EVENT%BAD_PRACTICE
        ENDIF
      ENDIF
    ELSE
      ! Over sea/water
      IF(PFGDEP(3) /= RMDI)THEN
        IF(ABS(PFGDEP(3)) > 3.0_JPRB)THEN
          KREJECT(1:5)   = ND1EVENT%CONTAM_CLD_FLAG
          KREJECT(16:17) = ND1EVENT%CONTAM_CLD_FLAG
        ENDIF
        IF(ABS(PFGDEP(3)) > 5.0_JPRB)THEN
          KREJECT(6:8)   = ND1EVENT%CONTAM_CLD_FLAG
          KREJECT(18:22) = ND1EVENT%CONTAM_CLD_FLAG
        ENDIF
      ELSE
        KREJECT(1:8)   = ND1EVENT%BAD_PRACTICE
        KREJECT(16:22) = ND1EVENT%BAD_PRACTICE     
      ENDIF
    ENDIF

    ! Reject if LWP is too large (over open sea)

    IF(PLS5 < 0.01_JPRB .AND. PCI5 < 0.01_JPRB)THEN
      IF(SATHDR%DATA(KOBS,SATHDR%LWP_OBS_AT_RADIANCE) /= RMDI)THEN
        IF(SATHDR%DATA(KOBS,SATHDR%LWP_OBS_AT_RADIANCE) > 0.12_JPRB )THEN
          KREJECT(1:7) = ND1EVENT%CONTAM_CLD_FLAG
          KREJECT(16:18) = ND1EVENT%CONTAM_CLD_FLAG
        ENDIF
        IF(SATHDR%DATA(KOBS,SATHDR%LWP_OBS_AT_RADIANCE) > 0.15_JPRB )THEN
          KREJECT(8) = ND1EVENT%CONTAM_CLD_FLAG
        ENDIF
      ELSE
        KREJECT(1:8)   = ND1EVENT%BAD_PRACTICE
        KREJECT(16:18) = ND1EVENT%BAD_PRACTICE
      ENDIF
    ENDIF

    ! Reject if scatter index is too large 

    IF(PLS5 < 0.01_JPRB .AND. PCI5 < 0.01_JPRB)THEN
      IF(SATHDR%DATA(KOBS,SATHDR%SCATTERINDEX_89_157_AT_RADIANCE) /= RMDI)THEN
        IF(SATHDR%DATA(KOBS,SATHDR%SCATTERINDEX_89_157_AT_RADIANCE) > 10.0_JPRB)THEN
          KREJECT(16:22) = ND1EVENT%CONTAM_CLD_FLAG
        ENDIF
      ELSE
        KREJECT(16:22) = ND1EVENT%BAD_PRACTICE
      ENDIF 
    ENDIF

    ! Reject if scatter index is too large (over snow-free land)    

    IF(PLS5 > 0.01_JPRB)THEN
      ! The following lines are adapted from the old AMSU-A surface 
      ! classifications, and are intended to identify snow-free surfaces
      ! LFM: I still think there is a bug (see remarks for AMSU-A)
      IF(POBS(1) /= RMDI .AND. POBS(2) /= RMDI .AND. POBS(3) /= RMDI &
       &  .AND. SATHDR%DATA(KOBS,SATHDR%SCATTERINDEX_23_89_AT_RADIANCE) /= RMDI)THEN
        IF(       ( POBS(1) - POBS(2) <= 1.0_JPRB .OR. POBS(16) >= 230.0_JPRB) &
         &  .AND. ( POBS(1) >= 258.0_JPRB) &
         &  .AND. SATHDR%DATA(KOBS,SATHDR%SCATTERINDEX_23_89_AT_RADIANCE) > 3.0_JPRB)THEN
          KREJECT(1:7) = ND1EVENT%CONTAM_CLD_FLAG
          KREJECT(16)  = ND1EVENT%CONTAM_CLD_FLAG
        ENDIF
      ELSE
        KREJECT(1:7) = ND1EVENT%BAD_PRACTICE
        KREJECT(16)  = ND1EVENT%BAD_PRACTICE
      ENDIF
    ENDIF

  ! MWTS
  !================================================

  CASE (INST_ID_MWTS)

    ! Quality control: cloud/rain

    ! Rejections if FG departure in window channel is too large

    IF(PFGDEP(1) /= RMDI)THEN
    IF(ABS(PFGDEP(1)) > 2.2_JPRB)THEN
      KREJECT(1:3) = ND1EVENT%CONTAM_CLD_FLAG
    ENDIF
    ELSE
      KREJECT(1:3)   = ND1EVENT%BAD_PRACTICE
    ENDIF

  ! MWHS
  !================================================

  CASE (INST_ID_MWHS)

    ! Quality control: cloud/rain

    ! Rejections if FG departure in window channel is too large

    IF(PFGDEP(1) /= RMDI)THEN
    IF(ABS(PFGDEP(1)) > 5.0_JPRB)THEN
      KREJECT(1:5) = ND1EVENT%CONTAM_CLD_FLAG
    ENDIF
    ELSE
      KREJECT(1:5)   = ND1EVENT%BAD_PRACTICE
    ENDIF

  ! MWTS2
  !================================================

  CASE (INST_ID_MWTS2)

    ! Quality control: cloud/rain

    ! Rejections if FG departure in window channel is too large
    ! Not much choice for doing anything else for now...

    IF(      PLS5 >= RLSTH_EMIS .OR. PCI5 >= RISTH &
     & .OR. (PLS5 < RLSTH_EMIS .AND. PTS5 < RTSTH_ICE))THEN
      ! Over land or seaice
      ! Temperature-sounding channels
      IF(PFGDEP(3) /= RMDI)THEN
        IF(ABS(PFGDEP(3)) > 0.7_JPRB)THEN
          KREJECT(1:6) = ND1EVENT%CONTAM_CLD_FLAG
        ENDIF
      ELSE
        KREJECT(1:6)   = ND1EVENT%BAD_PRACTICE
      ENDIF
    ELSE
      ! Over sea
      IF(PFGDEP(1) /= RMDI)THEN
        IF(ABS(PFGDEP(1)) > 3.0_JPRB)THEN
          KREJECT(1:6) = ND1EVENT%CONTAM_CLD_FLAG
        ENDIF
      ELSE
        KREJECT(1:6)   = ND1EVENT%BAD_PRACTICE
      ENDIF
    ENDIF

END SELECT

IF (LHOOK) CALL DR_HOOK('MW_CLEARSKY_SCREEN_ECDECIS',1,ZHOOK_HANDLE)


END SUBROUTINE MW_CLEARSKY_SCREEN_ECDECIS
