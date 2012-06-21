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


#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KFLEV
INTEGER_M :: KIDIA
INTEGER_M :: KPROMA

REAL_B :: PQ5(KPROMA)
REAL_B :: PQ(KPROMA)
REAL_B :: PQN(KPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JL

DO JL=KIDIA,KFDIA
  IF(PQ5(JL) > _ZERO_) THEN
    PQN(JL)=PQ(JL)
  ELSE
    PQN(JL)=_ZERO_
  ENDIF
ENDDO

! ---------------------------------------------------------

RETURN
END SUBROUTINE QNEGTL




