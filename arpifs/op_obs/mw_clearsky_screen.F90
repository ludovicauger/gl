SUBROUTINE MW_CLEARSKY_SCREEN(KOBS,KSENSOR,PZENANG,PLAT,PLS5,PCI5,PTS5)

!**** * - MW_CLEARSKY_SCREEN: Fill observation-derived screening
!              parameters for microwave sounders.
!
!              The routine fills ODB columns like lwp_obs or scatterindex
!              columns for AMSU-A, -B, MHS, and ATMS. At the end, calls the
!              QC subroutines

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
!     LF. Meunier   26-Aug-2012 QC decisions moved to other routines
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

#include "mw_clearsky_screen_ecdecis.intfb.h"
#include "mw_clearsky_screen_mfdecis.intfb.h"

#include "fcobs.func.h"
#include "openmp_obs.h"

!----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('MW_CLEARSKY_SCREEN',0,ZHOOK_HANDLE)

ZOBS    = RMDI
ZFGDEP  = RMDI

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

END SELECT


! Take rejection decisions
!===================================
IF (LECMWF) THEN
  CALL MW_CLEARSKY_SCREEN_ECDECIS(KOBS,KSENSOR,PZENANG,PLAT,PLS5,PCI5,PTS5, &
                                & ZFGDEP, ZOBS, JREJECT)
ELSE
  CALL MW_CLEARSKY_SCREEN_MFDECIS(KOBS,KSENSOR,PZENANG,PLAT,PLS5,PCI5,PTS5, &
                                & ZFGDEP, ZOBS, JREJECT)
ENDIF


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
