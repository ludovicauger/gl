SUBROUTINE GBRAD_SETUP(YDEPHY,YDPHY2)

!**** Set up constants for radar precipitation assimilation

!     P. Lopez   ECMWF    December 2008

!     GBRAD_SETUP is called from SUOBS

!     Modifications:
!     F. Vana   24-Oct-2013  Moving trajectory to TRAJ_PHYS_TLAD

!**** Modules

!* kind     
USE PARKIND1, ONLY : JPRB

!* others
USE YOMHOOK , ONLY : LHOOK,   DR_HOOK
USE YOMGBRAD, ONLY : RLIMIT_SD, RR_MIN, REPSLOG
USE YOMPHY2 , ONLY : TPHY2
USE YOEPHY  , ONLY : TEPHY
USE YOMLUN  , ONLY : NULOUT

IMPLICIT NONE      

TYPE(TEPHY),INTENT(INOUT):: YDEPHY
TYPE(TPHY2),INTENT(INOUT):: YDPHY2
REAL (KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK ('GBRAD_SETUP',0,ZHOOK_HANDLE)
ASSOCIATE(TSPHY=>YDPHY2%TSPHY)
!* Set default constants
RLIMIT_SD = 10000.0_JPRB  !  Grid point to obs maximum distance
RR_MIN    = 0.001_JPRB    !  Precipitation minimum threshold for screening
REPSLOG   = 1.0_JPRB      !  Constant offset in precip logarithmic transform

! check accumulation length
IF (MOD(YDEPHY%NPRACCL,NINT(TSPHY)) /= 0) THEN
  CALL ABOR1('NPRACCL should be an exact multiple of physics time step TSPHY')
ENDIF
 
WRITE (NULOUT,*) ' GBRAD set-up'
WRITE (NULOUT,*) ' Grid point-Obs. max. dist. [m]     :  ', RLIMIT_SD                   
WRITE (NULOUT,*) ' Precipitation Threshold [mm/h]     :  ', RR_MIN                     
WRITE (NULOUT,*) ' Offset in RR log transform         :  ', REPSLOG                   
  
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK ('GBRAD_SETUP',1,ZHOOK_HANDLE)

END SUBROUTINE GBRAD_SETUP
