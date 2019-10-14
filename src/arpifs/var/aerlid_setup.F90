SUBROUTINE AERLID_SETUP(YDEAERLID)

!**** *AERLID_SETUP* - SET UPS PARAMETERS FOR AEROSOL LIDAR BACKSCATTERING ASSIMILATION

!     AUTHOR: ANGELA BENEDETTI 
!     DATE  : 2010-08-23

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOEAERLID, ONLY : TEAERLID
!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TEAERLID),INTENT(INOUT):: YDEAERLID
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AERLID_SETUP',0,ZHOOK_HANDLE)
ASSOCIATE(NAELID=>YDEAERLID%NAELID, RLIDDZ=>YDEAERLID%RLIDDZ)
!     ------------------------------------------------------------------
! For now - but will have to be read from ODB!!!
     NAELID = 335        ! number of vertical levels
     RLIDDZ =60._JPRB ! lidar vertical resolution in m
!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('AERLID_SETUP',1,ZHOOK_HANDLE)
END SUBROUTINE AERLID_SETUP
