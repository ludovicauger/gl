MODULE YOM_AMV_OBERROR

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

! Structure for specifying errors in the height assignment and tracking
TYPE t_amv_error_table
 INTEGER(KIND=JPIM)      :: satellite_identifier   ! Satellite ID
 INTEGER(KIND=JPIM)      :: comp_method            ! AMV comp. method
 INTEGER(KIND=JPIM)      :: height_assignment_method ! Height assignment method
 REAL(KIND=JPRB)         :: upper_p         ! Pressure [Pa] at upper boundary  
 REAL(KIND=JPRB)         :: lower_p         ! Pressure [Pa] at lower boundary  
 REAL(KIND=JPRB)         :: p_error         ! Assumed pressure error [Pa]
 REAL(KIND=JPRB)         :: tracking_error         ! Assumed tracking error [m/s]
END TYPE t_amv_error_table

TYPE(t_amv_error_table), ALLOCATABLE   :: amv_error_table(:)

END MODULE YOM_AMV_OBERROR
