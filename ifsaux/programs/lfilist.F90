#include "lfisuffix.h"
      SUBROUTINE LFILIST
      
      ! List all fields in a LFI file
      
      USE PARKIND1, ONLY : JPIM, JPRB
      USE LFI_PRECISION
      IMPLICIT NONE
      
      CHARACTER(LEN=256) :: CLFI
      CHARACTER(LEN=256) :: CLNOMA
      
      INTEGER(KIND=JPLIKB) :: IREP
      INTEGER(KIND=JPLIKB) :: INBARI
      INTEGER(KIND=JPLIKB) :: ILONG, IPOSEX
      INTEGER(KIND=JPLIKB), PARAMETER :: ILUNI = 9_JPIM
      
      
#define TESTIREP(M) IF(IREP/=0)THEN;PRINT*,M;STOP 1;ENDIF
      
      CALL GETARG(2,CLFI)
      
      CALL LFIOUV_BB &
     &           (IREP,ILUNI,.TRUE.,TRIM(CLFI),'OLD',.TRUE., &
     &            .FALSE.,0_JPLIKB ,200_JPLIKB ,INBARI)
      TESTIREP("CANNOT OPEN "//TRIM(CLFI))
      
      DO
      
        CALL LFICAS_BB &
     &             (IREP,ILUNI,CLNOMA,ILONG,IPOSEX,.TRUE.)
        TESTIREP("CANNOT READ "//TRIM(CLFI))
      
        IF (ILONG.EQ.0) EXIT
      
        WRITE (*, '("[ ",A50,", ",I15,", ",I15," ],")')  &
     &   "'"//TRIM(CLNOMA)//"'", ILONG, IPOSEX
      
      ENDDO
      
      CALL LFIFER_BB &
     &          (IREP,ILUNI,'KEEP')
      TESTIREP("CANNOT CLOSE "//TRIM(CLFI))

#undef TESTIREP

      END SUBROUTINE LFILIST
