MODULE YOM_AMV_OBERROR

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

! Structure for specifying errors in the height assignment and tracking
TYPE T_AMV_ERROR_TABLE
 INTEGER(KIND=JPIM)      :: SATELLITE_IDENTIFIER   ! Satellite ID
 INTEGER(KIND=JPIM)      :: COMP_METHOD            ! AMV comp. method
 INTEGER(KIND=JPIM)      :: HEIGHT_ASSIGNMENT_METHOD ! Height assignment method
 REAL(KIND=JPRB)         :: UPPER_P         ! Pressure [Pa] at upper boundary  
 REAL(KIND=JPRB)         :: LOWER_P         ! Pressure [Pa] at lower boundary  
 REAL(KIND=JPRB)         :: P_ERROR         ! Assumed pressure error [Pa]
 REAL(KIND=JPRB)         :: TRACKING_ERROR         ! Assumed tracking error [m/s]
END TYPE T_AMV_ERROR_TABLE

TYPE(T_AMV_ERROR_TABLE), ALLOCATABLE   :: AMV_ERROR_TABLE(:)

END MODULE YOM_AMV_OBERROR
