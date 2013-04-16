SUBROUTINE MW_SCREEN_CLOUD_AND_RAIN(KOBS,KSENSOR,PZENANG,PLS5,PCI5)

!**** * - MW_SCREEN_CLOUD_AND_RAIN: Fill observation-derived screening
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
!
!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDB

USE YOMANCS  , ONLY : RMDI, RADIANS
USE YOMVNMB  , ONLY : NVNUMB
USE YOMNMEV  , ONLY : ND1EVENT
USE YOMSATS  , ONLY : MSENSOR_AMSUA, MSENSOR_ATMS, MSENSOR_AMSUB, MSENSOR_MHS,&
 &                    MSENSOR_CHANCOUNT

!----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KOBS     ! Observation index
INTEGER(KIND=JPIM), INTENT(IN) :: KSENSOR  ! Sensor ID
REAL(KIND=JPRB), INTENT(IN)    :: PZENANG  ! Zenith angle (degrees)
REAL(KIND=JPRB), INTENT(IN)    :: PLS5     ! Land/sea mask
REAL(KIND=JPRB), INTENT(IN)    :: PCI5     ! Sea-ice mask

!----------------------------------------------------------------------
 
INTEGER(KIND=JPIM) :: JBODY
INTEGER(KIND=JPIM) :: ICHAN
REAL(KIND=JPRB) :: ZOBS(MSENSOR_CHANCOUNT(KSENSOR))
REAL(KIND=JPRB) :: ZSI23_89_THRESHOLD(MSENSOR_CHANCOUNT(KSENSOR))
REAL(KIND=JPRB) :: ZSI89_157_THRESHOLD(MSENSOR_CHANCOUNT(KSENSOR))
REAL(KIND=JPRB) :: ZLWP_RAIN(MSENSOR_CHANCOUNT(KSENSOR))
REAL(KIND=JPRB) :: ZLWP_CLOUD(MSENSOR_CHANCOUNT(KSENSOR))
REAL(KIND=JPRB) :: ZD0, ZD1, ZD2
REAL(KIND=JPRB) :: ZCTHETA

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!----------------------------------------------------------------------

#include "fcobs.func.h"
#include "openmp_obs.h"

!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MW_SCREEN_CLOUD_AND_RAIN',0,ZHOOK_HANDLE)
!----------------------------------------------------------------------

ZOBS               = RMDI
ZSI23_89_THRESHOLD = RMDI
ZSI89_157_THRESHOLD = RMDI
ZLWP_RAIN       = RMDI
ZLWP_CLOUD      = RMDI

! Put observations in handy array

DO JBODY = MLNKH2B(KOBS),MLNKH2B(KOBS+1)-1
  IF(ROBODY(JBODY,MDBVNM) /= NVNUMB(50)) CYCLE
  ICHAN=NINT(ROBODY(JBODY,MDBPPP))
  IF(ICHAN > 0 .AND. ICHAN <= MSENSOR_CHANCOUNT(KSENSOR))THEN
    ZOBS(ICHAN) = ROBODY(JBODY,MDBVAR)
  ENDIF
ENDDO

! Perform calculations:
! The coefficients for the scatter indices have been derived on the 
! basis of simulated clear-sky data (sea) or observations (land). 
! The rejection thresholds have been derived from stdev(FG-dep) vs
! scatter index plots. 
! The LWP regression for AMSU-A is taken from Grody et al 2001, JGR.

SATHDR(KOBS,MDB_SCATTERINDEX_23_89) = RMDI
SATHDR(KOBS,MDB_SCATTERINDEX_89_157) = RMDI
SATHDR(KOBS,MDB_SCATTERINDEX_23_165) = RMDI
SATHDR(KOBS,MDB_LWP_OBS) = RMDI

SELECT CASE (KSENSOR)

  ! AMSUA------------------------------------

  CASE (MSENSOR_AMSUA)

    IF(ZOBS(1) /= RMDI .AND. ZOBS(15) /= RMDI)THEN
      SATHDR(KOBS,MDB_SCATTERINDEX_23_89) = ZOBS(1)-ZOBS(15)
    ENDIF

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
        ZLWP_CLOUD(1:6) = 0.12_JPRB ! Thresholds for cloud/precip classification
        ZLWP_CLOUD(7)   = 0.15_JPRB ! over sea
        ZLWP_RAIN(1:7)  = 0.3_JPRB  

        ! Reject data

        DO JBODY = MLNKH2B(KOBS),MLNKH2B(KOBS+1)-1
          IF(ROBODY(JBODY,MDBVNM) /= NVNUMB(50)) CYCLE
          ICHAN=NINT(ROBODY(JBODY,MDBPPP))
          IF(SATHDR(KOBS,MDB_LWP_OBS) /= RMDI)THEN
            IF(ZLWP_CLOUD(ICHAN) /= RMDI)THEN
              IF(SATHDR(KOBS,MDB_LWP_OBS) > ZLWP_CLOUD(ICHAN))THEN
!               ROBODY(JBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(JBODY,MDBDSTA))
                ROBODY(JBODY,MDBDEV1) = ZCHEV1( ROBODY(JBODY,MDBDEV1),ND1EVENT%CONTAM_CLD_FLAG)
              ENDIF
            ENDIF
            IF(ZLWP_RAIN(ICHAN) /= RMDI)THEN
              IF(SATHDR(KOBS,MDB_LWP_OBS) > ZLWP_RAIN(ICHAN))THEN
!               ROBODY(JBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(JBODY,MDBDSTA))
                ROBODY(JBODY,MDBDEV1) = ZCHEV1( ROBODY(JBODY,MDBDEV1),ND1EVENT%CONTAM_RAIN_FLAG)
              ENDIF
            ENDIF
          ENDIF
        ENDDO
      ENDIF
    ELSEIF(PLS5 > 0.5_JPRB)THEN

      ! Land 

      ZSI23_89_THRESHOLD(1:5) =  5.0_JPRB ! Thresholds for precip over land
      ZSI23_89_THRESHOLD(6:7) = 15.0_JPRB

      DO JBODY = MLNKH2B(KOBS),MLNKH2B(KOBS+1)-1
        IF(ROBODY(JBODY,MDBVNM) /= NVNUMB(50)) CYCLE
        ICHAN=NINT(ROBODY(JBODY,MDBPPP))
        IF(      ZSI23_89_THRESHOLD(ICHAN) /= RMDI &
         & .AND. SATHDR(KOBS,MDB_SCATTERINDEX_23_89) /= RMDI)THEN
          IF(SATHDR(KOBS,MDB_SCATTERINDEX_23_89) > ZSI23_89_THRESHOLD(ICHAN))THEN
!           ROBODY(JBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(JBODY,MDBDSTA))
            ROBODY(JBODY,MDBDEV1) = ZCHEV1( ROBODY(JBODY,MDBDEV1),ND1EVENT%CONTAM_RAIN_FLAG)
          ENDIF
        ENDIF
      ENDDO

    ENDIF

  ! MHS/AMSUB---------------------------------

  CASE (MSENSOR_MHS, MSENSOR_AMSUB)

    IF(ZOBS(1) /= RMDI .AND. ZOBS(2) /= RMDI)THEN
      IF(PLS5 < 0.01_JPRB .AND. PCI5 < 0.01_JPRB)THEN
        ! Open water
        SATHDR(KOBS,MDB_SCATTERINDEX_89_157) = ZOBS(1)-ZOBS(2) &
         &   - (-46.94_JPRB + 0.248_JPRB * PZENANG)

        ZSI89_157_THRESHOLD(1:5) = 10.0_JPRB ! Thresholds for precip

      ELSE 
        ! Land or sea-ice
        SATHDR(KOBS,MDB_SCATTERINDEX_89_157) = ZOBS(1)-ZOBS(2)

        IF(PLS5 >= 0.5_JPRB)THEN
          ZSI89_157_THRESHOLD(1:5) = 0.0_JPRB ! Thresholds for precip
        ENDIF
        ! Sea-ice screening still to do
      ENDIF

      ! Reject data

      DO JBODY = MLNKH2B(KOBS),MLNKH2B(KOBS+1)-1
        IF(ROBODY(JBODY,MDBVNM) /= NVNUMB(50)) CYCLE
        ICHAN=NINT(ROBODY(JBODY,MDBPPP))
        IF(       ZSI89_157_THRESHOLD(ICHAN) /= RMDI &
         &  .AND. SATHDR(KOBS,MDB_SCATTERINDEX_89_157) /= RMDI )THEN
          IF(SATHDR(KOBS,MDB_SCATTERINDEX_89_157) > ZSI89_157_THRESHOLD(ICHAN))THEN
!           ROBODY(JBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(JBODY,MDBDSTA))
            ROBODY(JBODY,MDBDEV1) = ZCHEV1( ROBODY(JBODY,MDBDEV1),ND1EVENT%CONTAM_RAIN_FLAG)
          ENDIF
        ENDIF
      ENDDO
    ENDIF

  ! ATMS--------------------------------------
 
  CASE (MSENSOR_ATMS)
    IF(PLS5 < 0.01_JPRB .AND. PCI5 < 0.01_JPRB  &
       & .AND. ZOBS(1) /= RMDI      .AND. ZOBS(2) /= RMDI &
       & .AND. ZOBS(1) < 285.0_JPRB .AND. ZOBS(2) < 285.0_JPRB)THEN

      ZCTHETA=COS(PZENANG * RADIANS)
      ZD0  =  8.240_JPRB - (2.622_JPRB - 1.846_JPRB * ZCTHETA) * ZCTHETA
      ZD1  =  0.754_JPRB
      ZD2  = -2.265_JPRB

      SATHDR(KOBS,MDB_LWP_OBS) = ZCTHETA * (ZD0 + ZD1 * LOG(285.0_JPRB - ZOBS(1)) &
       &                                       + ZD2 * LOG(285.0_JPRB - ZOBS(2)))

      ZLWP_CLOUD(1:7) = 0.12_JPRB  ! Thresholds for cloud/precip classification
      ZLWP_CLOUD(8)   = 0.15_JPRB
      ZLWP_RAIN(1:8)   = 0.3_JPRB
      ZLWP_CLOUD(16:18)= 0.12_JPRB
      ZLWP_CLOUD(19:20)= 0.15_JPRB
      ZLWP_RAIN(16:20) = 0.3_JPRB

      ! Reject data

      DO JBODY = MLNKH2B(KOBS),MLNKH2B(KOBS+1)-1
        IF(ROBODY(JBODY,MDBVNM) /= NVNUMB(50)) CYCLE
        ICHAN=NINT(ROBODY(JBODY,MDBPPP))
        IF(ZLWP_CLOUD(ICHAN) /= RMDI)THEN
          IF(SATHDR(KOBS,MDB_LWP_OBS) > ZLWP_CLOUD(ICHAN))THEN
            ROBODY(JBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(JBODY,MDBDSTA))
            ROBODY(JBODY,MDBDEV1) = ZCHEV1( ROBODY(JBODY,MDBDEV1),ND1EVENT%CONTAM_CLD_FLAG)
          ENDIF
        ENDIF
        IF(ZLWP_RAIN(ICHAN) /= RMDI)THEN
          IF(SATHDR(KOBS,MDB_LWP_OBS) > ZLWP_RAIN(ICHAN))THEN
            ROBODY(JBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(JBODY,MDBDSTA))
            ROBODY(JBODY,MDBDEV1) = ZCHEV1( ROBODY(JBODY,MDBDEV1),ND1EVENT%CONTAM_RAIN_FLAG)
          ENDIF
        ENDIF
      ENDDO

    ENDIF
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
    IF(ZOBS(16) /= RMDI .AND. ZOBS(17) /= RMDI)THEN
      IF(PLS5 < 0.01_JPRB .AND. PCI5 < 0.01_JPRB)THEN
        SATHDR(KOBS,MDB_SCATTERINDEX_89_157) = ZOBS(16)-ZOBS(17) &
         &   - (-46.94_JPRB + 0.248_JPRB * PZENANG)

        ZSI89_157_THRESHOLD(16:22) = 10.0_JPRB ! Thresholds for precip over sea
      ELSE
        SATHDR(KOBS,MDB_SCATTERINDEX_89_157) = ZOBS(16)-ZOBS(17)
        
        ZSI89_157_THRESHOLD(6:8) = 5.0_JPRB    ! Thresholds for precip over lands and sea-ice
        ZSI89_157_THRESHOLD(16:22) = 5.0_JPRB 
      ENDIF

      DO JBODY = MLNKH2B(KOBS),MLNKH2B(KOBS+1)-1
        IF(ROBODY(JBODY,MDBVNM) /= NVNUMB(50)) CYCLE
        ICHAN=NINT(ROBODY(JBODY,MDBPPP))
        IF(ZSI89_157_THRESHOLD(ICHAN) /= RMDI)THEN
          IF(SATHDR(KOBS,MDB_SCATTERINDEX_89_157) > ZSI89_157_THRESHOLD(ICHAN))THEN
            ROBODY(JBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(JBODY,MDBDSTA))
            ROBODY(JBODY,MDBDEV1) = ZCHEV1( ROBODY(JBODY,MDBDEV1),ND1EVENT%CONTAM_RAIN_FLAG)
          ENDIF
        ENDIF
      ENDDO

    ELSE
      SATHDR(KOBS,MDB_SCATTERINDEX_89_157) = RMDI
    ENDIF
    IF(ZOBS(1) /= RMDI .AND. ZOBS(16) /= RMDI)THEN
      SATHDR(KOBS,MDB_SCATTERINDEX_23_89) = ZOBS(1)-ZOBS(16)
    ELSE
      SATHDR(KOBS,MDB_SCATTERINDEX_23_89) = RMDI
    ENDIF

END SELECT

!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('MW_SCREEN_CLOUD_AND_RAIN',1,ZHOOK_HANDLE)
END SUBROUTINE MW_SCREEN_CLOUD_AND_RAIN
