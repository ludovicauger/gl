MODULE YOM_REO3_THIN

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!  Module containing structures and parameters used for thinning
!  of ozone data (reo3)

!  August 2004      Antje Dethof
!======================================================================

TYPE REO3_THIN_INFO           ! Structure for o3 thinning info
  INTEGER(KIND=JPIM)          :: SENSOR   ! Sensor ID
  INTEGER(KIND=JPIM)          :: VARNO    ! variable number
  REAL(KIND=JPRB)             :: RMIND    ! size of first thinning box in degrees
  REAL(KIND=JPRB)             :: RFIND    ! size of 2nd thinning box in degrees
END TYPE REO3_THIN_INFO

TYPE(REO3_THIN_INFO), ALLOCATABLE, DIMENSION(:)       :: O3THIN_INFO
  ! Array containing the bcor info to be used

INTEGER(KIND=JPIM)            :: N_REO3_THIN_INFO  ! Number of thinning infos to be used

END MODULE YOM_REO3_THIN
