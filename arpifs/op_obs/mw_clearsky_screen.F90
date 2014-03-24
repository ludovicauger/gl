SUBROUTINE MW_CLEARSKY_SCREEN(KOBS,KSENSOR,PZENANG,PLAT,PLS5,PCI5,PTS5)

!**** * - MW_CLEARSKY_SCREEN: Fill observation-derived screening
!              parameters for microwave sounders.
!
!              The routine fills ODB columns like lwp_obs or scatterindex
!              columns for AMSU-A, -B, MHS, and ATMS, but for now it 
!              performs quality control (ie data rejections) only for ATMS.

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
!     H. Lawrence   12-Feb-2014 ATMS over land
!
!----------------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDB

USE YOMANCS  , ONLY : RMDI, RADIANS
USE YOMCT0   , ONLY : LECMWF
USE YOMEMIS  , ONLY : RTSTH_ICE, RISTH, RLSTH_EMIS
USE YOMVNMB  , ONLY : NVNUMB
USE YOMNMEV  , ONLY : ND1EVENT
USE YOMSATS  , ONLY : MSENSOR_AMSUA, MSENSOR_ATMS, MSENSOR_AMSUB, MSENSOR_MHS,&
 &                    MSENSOR_MWHS, MSENSOR_MWTS, MSENSOR_CHANCOUNT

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

!----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JREJECT(MSENSOR_CHANCOUNT(KSENSOR))
INTEGER(KIND=JPIM) :: JBODY
INTEGER(KIND=JPIM) :: ICHAN
REAL(KIND=JPRB) :: ZOBS(MSENSOR_CHANCOUNT(KSENSOR))
REAL(KIND=JPRB) :: ZFGDEP(MSENSOR_CHANCOUNT(KSENSOR))
REAL(KIND=JPRB) :: ZD0, ZD1, ZD2
REAL(KIND=JPRB) :: ZCTHETA

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcobs.func.h"
#include "openmp_obs.h"

!----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('MW_CLEARSKY_SCREEN',0,ZHOOK_HANDLE)

ZOBS    = RMDI
ZFGDEP  = RMDI
JREJECT = -1

! Put observations in handy array

DO JBODY = MLNKH2B(KOBS),MLNKH2B(KOBS+1)-1
  IF(ROBODY(JBODY,MDBVNM) /= NVNUMB(50)) CYCLE
  ICHAN=NINT(ROBODY(JBODY,MDBPPP))
  IF(ICHAN > 0 .AND. ICHAN <= MSENSOR_CHANCOUNT(KSENSOR))THEN
    ZOBS(ICHAN)   = ROBODY(JBODY,MDBVAR)
    ZFGDEP(ICHAN) = ROBODY(JBODY,MDBOMF)
  ENDIF
ENDDO

! The coefficients for the scatter indices have been derived on the 
! basis of simulated clear-sky data (sea) or observations (land). 
! The rejection thresholds have been derived from stdev(FG-dep) vs
! scatter index plots. 
! The LWP regression for AMSU-A/ATMS is taken from Grody et al 2001, JGR.

SATHDR(KOBS,MDB_SCATTERINDEX_23_89) = RMDI
SATHDR(KOBS,MDB_SCATTERINDEX_89_157) = RMDI
SATHDR(KOBS,MDB_SCATTERINDEX_23_165) = RMDI
SATHDR(KOBS,MDB_LWP_OBS) = RMDI

SELECT CASE (KSENSOR)

  ! AMSUA
  !================================================

  CASE (MSENSOR_AMSUA)

    ! Calculate scatter index

    IF(ZOBS(1) /= RMDI .AND. ZOBS(15) /= RMDI)THEN
      SATHDR(KOBS,MDB_SCATTERINDEX_23_89) = ZOBS(1)-ZOBS(15)
    ENDIF

    ! Calculate liquid water path over open sea

    IF(PLS5 < 0.01_JPRB .AND. PCI5 < 0.01_JPRB)THEN
      IF(      ZOBS(1) /= RMDI      .AND. ZOBS(2) /= RMDI &
       & .AND. ZOBS(1) < 285.0_JPRB .AND. ZOBS(2) < 285.0_JPRB)THEN

        ZCTHETA=COS(PZENANG * RADIANS)
        ZD0  =  8.240_JPRB - (2.622_JPRB - 1.846_JPRB * ZCTHETA) * ZCTHETA
        ZD1  =  0.754_JPRB
        ZD2  = -2.265_JPRB

        SATHDR(KOBS,MDB_LWP_OBS) = &
         &                 ZCTHETA * (ZD0 + ZD1 * LOG(285.0_JPRB - ZOBS(1)) &
         &                               + ZD2 * LOG(285.0_JPRB - ZOBS(2)))

      ENDIF
    ENDIF

    ! Quality control: cloud/rain

    ! Rejections if FG departure in window channel is too large
    ! Channel 3 is used for this over sea, channel 4 over land/sea-ice

    IF(      PLS5 >= RLSTH_EMIS .OR. PCI5 >= RISTH &
     & .OR. (PLS5 < RLSTH_EMIS .AND. PTS5 < RTSTH_ICE))THEN
      ! Over land/seaice
      IF(ABS(PLAT) > 30.0_JPRB)THEN
        IF(ABS(ZFGDEP(4)) > 0.7_JPRB)THEN
          JREJECT(1:7) = ND1EVENT%CONTAM_CLD_FLAG
          JREJECT(15)  = ND1EVENT%CONTAM_CLD_FLAG
        ENDIF
      ELSE
        IF(ABS(ZFGDEP(4)) > 0.7_JPRB)THEN
          JREJECT(1:8) = ND1EVENT%CONTAM_CLD_FLAG
          JREJECT(15)  = ND1EVENT%CONTAM_CLD_FLAG
        ENDIF
      ENDIF
    ELSE
      ! Over sea/water
      IF(ABS(PLAT) > 30.0_JPRB)THEN
        IF(ABS(ZFGDEP(3)) > 3.0_JPRB)THEN
          JREJECT(1:7) = ND1EVENT%CONTAM_CLD_FLAG
          JREJECT(15)  = ND1EVENT%CONTAM_CLD_FLAG
        ENDIF
      ELSE
        IF(ABS(ZFGDEP(3)) > 3.0_JPRB)THEN
          JREJECT(1:8) = ND1EVENT%CONTAM_CLD_FLAG
          JREJECT(15)  = ND1EVENT%CONTAM_CLD_FLAG
        ENDIF
      ENDIF
    ENDIF

    ! Reject if LWP is too large (over open sea)

    IF(SATHDR(KOBS,MDB_LWP_OBS) /= RMDI)THEN
      IF(SATHDR(KOBS,MDB_LWP_OBS) > 0.3_JPRB )THEN
        JREJECT(1:6) = ND1EVENT%CONTAM_CLD_FLAG
        JREJECT(15)  = ND1EVENT%CONTAM_CLD_FLAG
      ENDIF
    ENDIF

    ! Reject if scatter index is too large (over snow-free land)    

    IF(PLS5 > 0.5_JPRB)THEN
      ! The following lines are adapted from the old surface classifications,
      ! and are intended to identify snow-free surfaces
      IF(ZOBS(1) /= RMDI .AND. ZOBS(2) /= RMDI .AND. ZOBS(3) /= RMDI &
       &  .AND. ( ZOBS(1) - ZOBS(2) <= 1.0_JPRB .OR. ZOBS(15) >= 230.0_JPRB) &
       &  .AND. ( ZOBS(1) >= 258.0_JPRB) &
       &  .AND. SATHDR(KOBS,MDB_SCATTERINDEX_23_89) > 3.0_JPRB)THEN
        JREJECT(1:6) = ND1EVENT%CONTAM_CLD_FLAG
        JREJECT(15)  = ND1EVENT%CONTAM_CLD_FLAG
      ENDIF
    ENDIF


  ! MHS/AMSUB
  !================================================

  CASE (MSENSOR_MHS, MSENSOR_AMSUB)

    ! Calculate scatter index (not currently used for QC)

    IF(ZOBS(1) /= RMDI .AND. ZOBS(2) /= RMDI)THEN
      IF(PLS5 < 0.01_JPRB .AND. PCI5 < 0.01_JPRB)THEN
        ! Open water
        SATHDR(KOBS,MDB_SCATTERINDEX_89_157) = ZOBS(1)-ZOBS(2) &
         &   - (-46.94_JPRB + 0.248_JPRB * PZENANG)

      ELSE 
        ! Land or sea-ice (coefs still to be calculated)
        SATHDR(KOBS,MDB_SCATTERINDEX_89_157) = ZOBS(1)-ZOBS(2)
      ENDIF
    ENDIF

    ! Quality control: cloud/rain

    ! Rejections if FG departure in window channel is too large

    IF(      (PLS5 < RLSTH_EMIS .OR. PCI5 >= PLS5) &
     & .AND. (PTS5 < RTSTH_ICE .OR. PCI5 >= RISTH))THEN
      ! Use channel 1 for QC over sea-ice
      IF(ABS(ZFGDEP(1)) > 5.0_JPRB)THEN
        JREJECT(1:5) = ND1EVENT%CONTAM_CLD_FLAG
      ENDIF
    ELSE
      ! Otherwise channel 2
      IF(ABS(ZFGDEP(2)) > 5.0_JPRB)THEN
        JREJECT(1:5) = ND1EVENT%CONTAM_CLD_FLAG
      ENDIF      
    ENDIF

  ! ATMS--------------------------------------
  !================================================

  CASE (MSENSOR_ATMS)

    ! Deal with lunar intrusions

    DO JBODY = MLNKH2B(KOBS),MLNKH2B(KOBS+1)-1
      IF(ROBODY(JBODY,MDBVNM) /= NVNUMB(50)) CYCLE
      ICHAN=NINT(ROBODY(JBODY,MDBPPP))
      ! Bit 3 of 12-bit field indicates lunar intrusion
      IF(BTEST(NINT(SATBODY(JBODY,MDB_CHANNEL_QC_AT_RADIANCE_BODY)),12-3))THEN  
        ROBODY(JBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(JBODY,MDBDSTA))
        ROBODY(JBODY,MDBDEV1) = &
         &        ZCHEV1( ROBODY(JBODY,MDBDEV1),ND1EVENT%BAD_PRACTICE)
        ZOBS(ICHAN)    = RMDI  ! For QC-channels this will prompt rejection
        ZFGDEP(ICHAN)  = RMDI  ! of data QC-ed with these channels
      ENDIF
    ENDDO

    ! Note!! From now on ZOBS or ZFGDEP can be missing values due to 
    ! intrusion flagging.

    ! Calculate scatter indeces

    ! 23 vs 165 GHz
    IF(ZOBS(1) /= RMDI .AND. ZOBS(17) /= RMDI)THEN
      IF(PLS5 < 0.01_JPRB .AND. PCI5 < 0.01_JPRB)THEN 
        SATHDR(KOBS,MDB_SCATTERINDEX_23_165) = ZOBS(1)-ZOBS(17) &
         &  - (-101.7_JPRB + 0.465_JPRB * PZENANG)
      ELSE
        SATHDR(KOBS,MDB_SCATTERINDEX_23_165) = ZOBS(1)-ZOBS(17)
      ENDIF
    ELSE
      SATHDR(KOBS,MDB_SCATTERINDEX_23_165) = RMDI
    ENDIF

    ! 88 vs 165 GHz
    IF(ZOBS(16) /= RMDI .AND. ZOBS(17) /= RMDI)THEN
      IF(PLS5 < 0.01_JPRB .AND. PCI5 < 0.01_JPRB)THEN
        SATHDR(KOBS,MDB_SCATTERINDEX_89_157) = ZOBS(16)-ZOBS(17) &
         &   - (-46.94_JPRB + 0.248_JPRB * PZENANG)
      ELSE
        SATHDR(KOBS,MDB_SCATTERINDEX_89_157) = ZOBS(16)-ZOBS(17)
      ENDIF
    ELSE
      SATHDR(KOBS,MDB_SCATTERINDEX_89_157) = RMDI
    ENDIF

    ! 23 vs 88 GHz
    IF(ZOBS(1) /= RMDI .AND. ZOBS(16) /= RMDI)THEN
      SATHDR(KOBS,MDB_SCATTERINDEX_23_89) = ZOBS(1)-ZOBS(16)
    ELSE
      SATHDR(KOBS,MDB_SCATTERINDEX_23_89) = RMDI
    ENDIF

    ! Calculate liquid water path over open sea

    IF(PLS5 < 0.01_JPRB .AND. PCI5 < 0.01_JPRB)THEN
      IF(      ZOBS(1) /= RMDI      .AND. ZOBS(2) /= RMDI &
       & .AND. ZOBS(1) < 285.0_JPRB .AND. ZOBS(2) < 285.0_JPRB)THEN

        ZCTHETA=COS(PZENANG * RADIANS)
        ZD0  =  8.240_JPRB - (2.622_JPRB - 1.846_JPRB * ZCTHETA) * ZCTHETA
        ZD1  =  0.754_JPRB
        ZD2  = -2.265_JPRB

        SATHDR(KOBS,MDB_LWP_OBS) = &
         &                 ZCTHETA * (ZD0 + ZD1 * LOG(285.0_JPRB - ZOBS(1)) &
         &                               + ZD2 * LOG(285.0_JPRB - ZOBS(2)))

      ENDIF
    ENDIF


    ! Quality control: cloud/rain

    ! Rejections if FG departure in window channel is too large.
    IF(      PLS5 >= RLSTH_EMIS .OR. PCI5 >= RISTH &
     & .OR. (PLS5 < RLSTH_EMIS .AND. PTS5 < RTSTH_ICE))THEN
      ! Over land or seaice
      ! Temperature-sounding channels
      IF(ZFGDEP(5) /= RMDI)THEN
        IF(ABS(ZFGDEP(5)) > 0.7_JPRB)THEN
          JREJECT(1:8) = ND1EVENT%CONTAM_CLD_FLAG
        ENDIF
      ELSE
        JREJECT(1:8)   = ND1EVENT%BAD_PRACTICE
      ENDIF
      ! Humidity-sounding channels
      IF(      (PLS5 < RLSTH_EMIS .OR. PCI5 >= PLS5) &
       & .AND. (PTS5 < RTSTH_ICE .OR. PCI5 >= RISTH))THEN
        ! Use channel 16 for QC over sea-ice
        IF(ZFGDEP(16) /= RMDI)THEN
          IF(ABS(ZFGDEP(16)) > 5.0_JPRB)THEN
            JREJECT(16:22) = ND1EVENT%CONTAM_CLD_FLAG
          ENDIF
        ELSE
          JREJECT(16:22)   = ND1EVENT%BAD_PRACTICE
        ENDIF
      ELSE
        ! Otherwise channel 17
        IF(ZFGDEP(17) /= RMDI)THEN
          IF(ABS(ZFGDEP(17)) > 5.0_JPRB)THEN
            JREJECT(16:22) = ND1EVENT%CONTAM_CLD_FLAG
          ENDIF
        ELSE
          JREJECT(16:22)   = ND1EVENT%BAD_PRACTICE
        ENDIF
      ENDIF
    ELSE
      ! Over sea/water
      IF(ZFGDEP(3) /= RMDI)THEN
        IF(ABS(ZFGDEP(3)) > 3.0_JPRB)THEN
          JREJECT(1:5)   = ND1EVENT%CONTAM_CLD_FLAG
          JREJECT(16:17) = ND1EVENT%CONTAM_CLD_FLAG
        ENDIF
        IF(ABS(ZFGDEP(3)) > 5.0_JPRB)THEN
          JREJECT(6:8)   = ND1EVENT%CONTAM_CLD_FLAG
          JREJECT(18:22) = ND1EVENT%CONTAM_CLD_FLAG
        ENDIF
      ELSE
        JREJECT(1:8)   = ND1EVENT%BAD_PRACTICE
        JREJECT(16:22) = ND1EVENT%BAD_PRACTICE     
      ENDIF
    ENDIF



    ! Reject if LWP is too large (over open sea)

    IF(PLS5 < 0.01_JPRB .AND. PCI5 < 0.01_JPRB)THEN
      IF(SATHDR(KOBS,MDB_LWP_OBS) /= RMDI)THEN
        IF(SATHDR(KOBS,MDB_LWP_OBS) > 0.12_JPRB )THEN
          JREJECT(1:7) = ND1EVENT%CONTAM_CLD_FLAG
          JREJECT(16:18) = ND1EVENT%CONTAM_CLD_FLAG
        ENDIF
        IF(SATHDR(KOBS,MDB_LWP_OBS) > 0.15_JPRB )THEN
          JREJECT(8) = ND1EVENT%CONTAM_CLD_FLAG
          IF(.NOT.LECMWF)THEN
            JREJECT(19:20) = ND1EVENT%CONTAM_CLD_FLAG
          ENDIF
        ENDIF
      ELSE
        JREJECT(1:8)   = ND1EVENT%BAD_PRACTICE
        JREJECT(16:18) = ND1EVENT%BAD_PRACTICE
        IF(.NOT.LECMWF)THEN
          JREJECT(19:20) = ND1EVENT%BAD_PRACTICE
        ENDIF
      ENDIF
    ENDIF

    ! Reject if scatter index is too large 

    IF(PLS5 < 0.01_JPRB .AND. PCI5 < 0.01_JPRB)THEN
      IF(SATHDR(KOBS,MDB_SCATTERINDEX_89_157) /= RMDI)THEN
        IF(SATHDR(KOBS,MDB_SCATTERINDEX_89_157) > 10.0_JPRB)THEN
          JREJECT(16:22) = ND1EVENT%CONTAM_CLD_FLAG
        ENDIF
      ELSE
        JREJECT(16:22) = ND1EVENT%BAD_PRACTICE
      ENDIF 
    ELSEIF(.NOT.LECMWF)THEN
      IF(SATHDR(KOBS,MDB_SCATTERINDEX_89_157) /= RMDI)THEN
        IF(SATHDR(KOBS,MDB_SCATTERINDEX_89_157) > 5.0_JPRB)THEN
          JREJECT(6:8)   = ND1EVENT%CONTAM_CLD_FLAG
          JREJECT(16:22) = ND1EVENT%CONTAM_CLD_FLAG
        ENDIF
      ELSE
        JREJECT(6:8)   = ND1EVENT%BAD_PRACTICE
        JREJECT(16:22) = ND1EVENT%BAD_PRACTICE
      ENDIF 
    ENDIF

    ! Reject if scatter index is too large (over snow-free land)    

    IF(PLS5 > 0.01_JPRB)THEN
      ! The following lines are adapted from the old AMSU-A surface 
      ! classifications, and are intended to identify snow-free surfaces
      IF(ZOBS(1) /= RMDI .AND. ZOBS(2) /= RMDI .AND. ZOBS(3) /= RMDI &
       &  .AND. SATHDR(KOBS,MDB_SCATTERINDEX_23_89) /= RMDI)THEN
        IF(       ( ZOBS(1) - ZOBS(2) <= 1.0_JPRB .OR. ZOBS(16) >= 230.0_JPRB) &
         &  .AND. ( ZOBS(1) >= 258.0_JPRB) &
         &  .AND. SATHDR(KOBS,MDB_SCATTERINDEX_23_89) > 3.0_JPRB)THEN
          JREJECT(1:7) = ND1EVENT%CONTAM_CLD_FLAG
          JREJECT(16)  = ND1EVENT%CONTAM_CLD_FLAG
        ENDIF
      ELSE
        JREJECT(1:7) = ND1EVENT%BAD_PRACTICE
        JREJECT(16)  = ND1EVENT%BAD_PRACTICE
      ENDIF
    ENDIF

  ! MWTS
  !================================================

  CASE (MSENSOR_MWTS)

    ! Quality control: cloud/rain

    ! Rejections if FG departure in window channel is too large

    IF(ABS(ZFGDEP(1)) > 2.2_JPRB)THEN
      JREJECT(1:3) = ND1EVENT%CONTAM_CLD_FLAG
    ENDIF

  ! MWHS
  !================================================

  CASE (MSENSOR_MWHS)

    ! Quality control: cloud/rain

    ! Rejections if FG departure in window channel is too large

    IF(ABS(ZFGDEP(1)) > 5.0_JPRB)THEN
      JREJECT(1:5) = ND1EVENT%CONTAM_CLD_FLAG
    ENDIF


END SELECT


! Actual rejection, setting of flags
!===================================

DO JBODY = MLNKH2B(KOBS),MLNKH2B(KOBS+1)-1
  IF(ROBODY(JBODY,MDBVNM) /= NVNUMB(50)) CYCLE
  ICHAN=NINT(ROBODY(JBODY,MDBPPP))
  IF(JREJECT(ICHAN) > 0)THEN
    ROBODY(JBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(JBODY,MDBDSTA))
    ROBODY(JBODY,MDBDEV1) = ZCHEV1( ROBODY(JBODY,MDBDEV1),JREJECT(ICHAN))
  ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK('MW_CLEARSKY_SCREEN',1,ZHOOK_HANDLE)

END SUBROUTINE MW_CLEARSKY_SCREEN
