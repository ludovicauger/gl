SUBROUTINE QNEGTL(KPROMA,KIDIA,KFDIA,KFLEV,PQ5,PQ,PQN)

!**** *QNEGTL* - TANGENT LINEAR OF QNEG

!     PURPOSE
!     -------
!          TAKES AWAY ALL THE NEGATIVE VALUES
!          OF THE SPECIFIC HUMIDITY MODEL VARIABLE

!        EXPLICIT ARGUMENTS
!        ------------------

!        KPROMA            - HORIZONTAL DIMENSION.                  (INPUT-C)
!        KIDIA             - INDEX OF START POINT                   (INPUT-C)
!        KFDIA             - INDEX OF END   POINT                   (INPUT-C)
!        KFLEV             - NUMBER OF INPUT PRESSURE LEVELS        (INPUT-C)
!        PQ (KPROMA)       - SPECIFIC HUMIDITY ON THE LOWER
!                            LEVEL.                         Kg/Kg   (INPUT)
!        PQN(KPROMA)       - POSITIVE SPECIFIC HUMIDITY
!                            ON THE LOWER LEVEL.            Kg/Kg   (OUTPUT)

!     AUTHOR.
!     -------
!        CARLA CARDINALI *ECMWF*

!        ORIGINAL : 92-05-27
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM)               :: KFLEV ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQ5(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQ(KPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQN(KPROMA) 
INTEGER(KIND=JPIM) :: JL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('QNEGTL',0,ZHOOK_HANDLE)
DO JL=KIDIA,KFDIA
  IF(PQ5(JL) > 0.0_JPRB) THEN
    PQN(JL)=PQ(JL)
  ELSE
    PQN(JL)=0.0_JPRB
  ENDIF
ENDDO

! ---------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('QNEGTL',1,ZHOOK_HANDLE)
END SUBROUTINE QNEGTL

