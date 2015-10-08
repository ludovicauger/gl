SUBROUTINE SAT_AVG_STDEV_FILTER(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, & 
                              & KLEN,KSENSOR)
! Purpose :
! -------
!   *SAT_AVG_STDEV_FILTER* : For averaged observations, reject data if
!     standard deviation is to high

! Interface :
! ---------
!   *CALL* SAT_AVG_STDEV_FILTER(KLEN,KSENSOR)

! Input :
! -----
!   KLEN      : Number of reports
!   KSENSOR   : Sensor ID

! Output :
! ------
!   None.

! Externals :
! ---------
!   None.

! Method :
! ------
!   For a given sensor, check if the data has been averaged. If so, check wether
!   the standard deviation of the observation is above a threshold or not.
!   If the standard deviation exceed the threshold reject the observation.

! Author :
! ------
!   05-Sep-2012 Meunier Louis-Francois  *METEO-FRANCE*

! Modifications :
! -------------
!   09-Dec-2014 LF Meunier  - Restrict the check to a few surface sensitive channels
!   30-Apr-2015 LF Meunier  - Add suport for SSMI/S

! End Modifications
! ----------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM,   JPRB
USE YOMHOOK  , ONLY : LHOOK,  DR_HOOK

USE YOMANCS  , ONLY : NMDI
USE YOMVNMB  , ONLY : NVNUMB
USE YOMNMEV  , ONLY : ND1EVENT
USE YOMSATS  , ONLY : MSENSOR_CHANCOUNT
USE VARNO_MODULE, ONLY : VARNO
USE ODB_INTERFACE, ONLY: AVIEW
USE RTTOV_CONST  , ONLY : INST_ID_ATMS, INST_ID_SSMIS

! ----------------------------------------------------------------------------

IMPLICIT NONE

! Arguments
TYPE(AVIEW), INTENT(INOUT)      :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
INTEGER(KIND=JPIM), INTENT(IN)  :: KLEN
INTEGER(KIND=JPIM), INTENT(IN)  :: KSENSOR  ! Sensor ID

! Local variables
INTEGER(KIND=JPIM)    :: JHDR, JBODY, JBODY2
INTEGER(KIND=JPIM)    :: IMIN_BODY, IMAX_BODY, ICH_QC
REAL(KIND=JPRB)       :: ZSTDEV_THRESHOLD(MSENSOR_CHANCOUNT(KSENSOR))
LOGICAL               :: LLAPPLY_THRESHOLD(MSENSOR_CHANCOUNT(KSENSOR), &
                                         & MSENSOR_CHANCOUNT(KSENSOR))
REAL(KIND=JPRB)       :: ZHUGE_THRES
LOGICAL, ALLOCATABLE  :: LL_AVG_RAD(:)

! ----------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ----------------------------------------------------------------------------

#include "abor1.intfb.h"
#include "fcobs.func.h"

! ----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SAT_AVG_STDEV_FILTER',0,ZHOOK_HANDLE)

! ----------------------------------------------------------------------------

ZHUGE_THRES = HUGE(ZHUGE_THRES)

SELECT CASE (KSENSOR)

! ----------------------------------------------------------------------------

  !* 1.  ATMS Thresholds

  CASE (INST_ID_ATMS)

    ZSTDEV_THRESHOLD(:)     = ZHUGE_THRES
    ZSTDEV_THRESHOLD(1)     = 3.5_JPRB
    ZSTDEV_THRESHOLD(16)    = 4.0_JPRB

    LLAPPLY_THRESHOLD(:,:) = .FALSE.
    ! Channel 1 threshold applied to channel 1-8 and 16-22
    LLAPPLY_THRESHOLD(1:8, 1) = .TRUE.
    LLAPPLY_THRESHOLD(16:22, 1) = .TRUE.
    ! Channel 16 threshold applied to channel 1-8 and 16-22
    LLAPPLY_THRESHOLD(1:8, 16) = .TRUE.
    LLAPPLY_THRESHOLD(16:22, 16) = .TRUE.

! ----------------------------------------------------------------------------

  !* 2.  SSMIS Thresholds

  CASE (INST_ID_SSMIS)

    ZSTDEV_THRESHOLD(:)     = ZHUGE_THRES
    ZSTDEV_THRESHOLD(15)    = 4.5_JPRB ! Channel 37H
    ZSTDEV_THRESHOLD(17)    = 6.0_JPRB ! Channel 91V

    LLAPPLY_THRESHOLD(:,:) = .FALSE.
    ! Channel 15 threshold applied to channel 1-5 and 8-18
    LLAPPLY_THRESHOLD(1:5, 15) = .TRUE.
    LLAPPLY_THRESHOLD(8:18, 15) = .TRUE.
    ! Channel 17 threshold applied to channel 1-5 and 8-18
    LLAPPLY_THRESHOLD(1:5, 17) = .TRUE.
    LLAPPLY_THRESHOLD(8:18, 17) = .TRUE.

! ----------------------------------------------------------------------------

  !* 3.  Default

  CASE DEFAULT

    CALL ABOR1("Unknown sensor. Please modify SAT_AVG_STDEV_FILTER !")

END SELECT

! ----------------------------------------------------------------------------

!* Final step. Reject the data if needed.

! Work only on averaged radiances
ALLOCATE(LL_AVG_RAD(ROBODY%MLNKH2B(KLEN+1) - 1))
DO JBODY = 1, ROBODY%MLNKH2B(KLEN+1) - 1
  LL_AVG_RAD(JBODY) = (ROBODY%DATA(JBODY,ROBODY%VARNO_AT_BODY) == VARNO%RAWBT) .AND. &
                    & (SATBODY%DATA(JBODY,SATBODY%NOBS_AVERAGED_AT_RADIANCE_BODY) /=NMDI .AND. &
                    &  SATBODY%DATA(JBODY,SATBODY%NOBS_AVERAGED_AT_RADIANCE_BODY) > 0)
ENDDO

DO JHDR = 1, KLEN
  IMIN_BODY = ROBODY%MLNKH2B(JHDR)
  IMAX_BODY = ROBODY%MLNKH2B(JHDR+1) - 1
  DO JBODY = IMIN_BODY, IMAX_BODY
    IF (LL_AVG_RAD(JBODY)) THEN
      ICH_QC = NINT(ROBODY%DATA(JBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY))
      IF (SATBODY%DATA(JBODY,SATBODY%STDEV_AVERAGED_AT_RADIANCE_BODY) > &
        & ZSTDEV_THRESHOLD(ICH_QC)) THEN
        DO JBODY2 = IMIN_BODY, IMAX_BODY
          IF (LL_AVG_RAD(JBODY2)) THEN
            IF (LLAPPLY_THRESHOLD(NINT(ROBODY%DATA(JBODY2,ROBODY%VERTCO_REFERENCE_1_AT_BODY)), ICH_QC)) THEN
              ROBODY%DATA(JBODY2,ROBODY%DATUM_STATUS_AT_BODY) = ZCHSTAT_REJECT(ROBODY%DATA(JBODY2,ROBODY%DATUM_STATUS_AT_BODY))
              ROBODY%DATA(JBODY2,ROBODY%DATUM_EVENT1_AT_BODY) = ZCHEV1(ROBODY%DATA(JBODY2,ROBODY%DATUM_EVENT1_AT_BODY), &
                                            & ND1EVENT%OBS_ERROR2BIG)
            ENDIF
          ENDIF
        ENDDO
      ENDIF
    ENDIF
  ENDDO
ENDDO

DEALLOCATE(LL_AVG_RAD)

! ----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SAT_AVG_STDEV_FILTER',1,ZHOOK_HANDLE)


END SUBROUTINE SAT_AVG_STDEV_FILTER
