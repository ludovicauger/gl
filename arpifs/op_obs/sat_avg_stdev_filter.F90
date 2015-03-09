SUBROUTINE SAT_AVG_STDEV_FILTER(KLEN,KSENSOR)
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
!   05-Sep-2002 Meunier Louis-Francois  *METEO-FRANCE*

! Modifications :
! -------------

! End Modifications
! ----------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM,   JPRB
USE YOMHOOK  , ONLY : LHOOK,  DR_HOOK
USE YOMDB

USE YOMVNMB  , ONLY : NVNUMB
USE YOMNMEV  , ONLY : ND1EVENT
USE YOMSATS  , ONLY : MSENSOR_CHANCOUNT
USE RTTOV_CONST  , ONLY : INST_ID_ATMS

! ----------------------------------------------------------------------------

IMPLICIT NONE

! Arguments
INTEGER(KIND=JPIM), INTENT(IN)  :: KLEN
INTEGER(KIND=JPIM), INTENT(IN)  :: KSENSOR  ! Sensor ID

! Local variables
INTEGER(KIND=JPIM)  :: JBODY
REAL(KIND=JPRB)     :: ZSTDEV_THRESHOLD(MSENSOR_CHANCOUNT(KSENSOR))

! ----------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

! ----------------------------------------------------------------------------

#include "fcobs.func.h"
#include "openmp_obs.h"

! ----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SAT_AVG_STDEV_FILTER',0,ZHOOK_HANDLE)

! ----------------------------------------------------------------------------

SELECT CASE (KSENSOR)

! ----------------------------------------------------------------------------

  !* 1.  ATMS Thresholds

  CASE (INST_ID_ATMS)

    ZSTDEV_THRESHOLD(1:3)   = 3.0_JPRB
    ZSTDEV_THRESHOLD(4)     = 2.0_JPRB
    ZSTDEV_THRESHOLD(5)     = 1.0_JPRB
    ZSTDEV_THRESHOLD(6)     = 0.9_JPRB
    ZSTDEV_THRESHOLD(7:11)  = 0.7_JPRB
    ZSTDEV_THRESHOLD(12)    = 0.8_JPRB
    ZSTDEV_THRESHOLD(13)    = 1.5_JPRB
    ZSTDEV_THRESHOLD(14)    = 2.0_JPRB
    ZSTDEV_THRESHOLD(15)    = 3.0_JPRB
    ZSTDEV_THRESHOLD(16)    = 4.5_JPRB
    ZSTDEV_THRESHOLD(17)    = 3.5_JPRB
    ZSTDEV_THRESHOLD(18)    = 2.5_JPRB
    ZSTDEV_THRESHOLD(19:22) = 2.0_JPRB

! ----------------------------------------------------------------------------

  !* 2.  Default

  CASE DEFAULT

    ZSTDEV_THRESHOLD(:) = 1._JPRB

END SELECT

! ----------------------------------------------------------------------------

!* Final step. Reject the data if needed.

!CDIR NODEP
DO JBODY = 1, MLNKH2B(KLEN+1) - 1
  IF (ROBODY(JBODY,MDBVNM) == NVNUMB(50) .AND. &
    & SATBODY(JBODY,MDB_NOBS_AVERAGED) > 0) THEN
    ! N.B NINT(ROBODY(JBODY,MDBPPP)) is the channel number
    IF (SATBODY(JBODY,MDB_STDEV_AVERAGED) > &
      & ZSTDEV_THRESHOLD(NINT(ROBODY(JBODY,MDBPPP))) ) THEN
      ROBODY(JBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(JBODY,MDBDSTA))
      ROBODY(JBODY,MDBDEV1) = ZCHEV1( ROBODY(JBODY,MDBDEV1),ND1EVENT%OBS_ERROR2BIG)
    ENDIF
  ! ELSE
    ! PRINT *,'JBODY=',JBODY,'NOBS_AVERAGED=',SATBODY(JBODY,MDB_NOBS_AVERAGED),&
      ! &'STDEV_AVERAGED=',SATBODY(JBODY,MDB_STDEV_AVERAGED)
  ENDIF
ENDDO

! ----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SAT_AVG_STDEV_FILTER',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE SAT_AVG_STDEV_FILTER
