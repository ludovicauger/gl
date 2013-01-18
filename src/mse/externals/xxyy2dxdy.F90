      SUBROUTINE XXYY2DXDY (PFIELD, PV, HREC, NEXTI, NI, NEXTJ, NJ, NIU, NJU, NIB, NJB, NIE, NJE)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK


      IMPLICIT NONE
      REAL,          INTENT (IN)  :: PFIELD (:)
      REAL,          INTENT (OUT) :: PV (:)
      CHARACTER*(*), INTENT (IN)  :: HREC
      INTEGER, INTENT (IN) :: NEXTI, NI, NEXTJ, NJ
      INTEGER, OPTIONAL, INTENT (IN) :: NIU, NJU, NIB, NJB, NIE, NJE

#include "xxyy2lfi.h"

      INTEGER :: ILEN
      INTEGER :: JI, JJ
      REAL, ALLOCATABLE :: PFIELD2 (:,:)

      REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

      IF (LHOOK) CALL DR_HOOK('FXXYY2V',0,ZHOOK_HANDLE)

      IF (HREC=='XX') THEN
        ILEN = NIU
      ELSEIF (HREC=='YY') THEN
        ILEN = NJU
      END IF

! Basic check on field size

      IF (SIZE (PFIELD) /= (NI+NEXTI)*(NJ+NEXTJ)) &
        & CALL ABOR1 ('FXXYY2V: FIELD SIZE MISMATCH')

      ALLOCATE (PFIELD2 (NI, NJ))

! Keep only C area

      DO JJ = 1, NJ
        DO JI = 1, NI
          PFIELD2 (JI,JJ) = PFIELD ((JJ-1)*(NI+NEXTI)+JI)
        END DO
      END DO

! Transform XX/YY data

      CALL XXYY2LFI (PFIELD2, PV (1:ILEN), HREC, NIB, NIE, NIU, NJB, NJE, NJU)

! All other data set to average field

      PV (ILEN+1:) = SUM (PV (1:ILEN)) / ILEN

      DEALLOCATE(PFIELD2)

      IF (LHOOK) CALL DR_HOOK('FXXYY2V',1,ZHOOK_HANDLE)

      END SUBROUTINE XXYY2DXDY
