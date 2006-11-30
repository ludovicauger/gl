MODULE YOMTS
USE PARKIND1  ,ONLY : JPIM      ,JPRB
                                                                                
                                                                                
IMPLICIT NONE
                                                                                
SAVE
                                                                                
!*
                                                                                
!       /YOMTS/  L. AUGER
                                                                                
                                                                                
!       TABLES DEFINING ALL THE LOGISTICS FOR INCLUDING TS IN CONTROL VARIABLE
                                                                                
!   COMMENTS:
!   --------
!       TSCVX(:) SURFACE TEMPERATURE AT OBSERVATION POINTS !       TSCVX5(:) SURFACE TEMPERATURE AT OBSERVATION POINTS : TRAJECTORY PART
                                                                                
REAL(KIND=JPRB),ALLOCATABLE :: TSCVX(:)
REAL(KIND=JPRB) :: TSCVER
REAL(KIND=JPRB),ALLOCATABLE :: TSCVBG(:)
REAL(KIND=JPRB),ALLOCATABLE :: TSCVX5(:)
INTEGER(KIND=JPIM),ALLOCATABLE :: NVATSOFF(:)
                                                                                
                                                                                
!       ------------------------------------------------------------------
                                                                                
END MODULE YOMTS
