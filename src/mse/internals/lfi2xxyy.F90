SUBROUTINE LFI2XXYY (PFIELD, PWORK1D, HREC, NIB, NIE, NIU, NJB, NJE, NJU, NMASDEV)

!**** *LFI2XXYY*  - Convert LFI data to XX/YY for SURFEX

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO FRANCE*
!      Original : 11-09-2012

USE YOMHOOK, ONLY : DR_HOOK, LHOOK
USE PARKIND1, ONLY : JPRB


USE MODD_SURF_PAR,     ONLY : XUNDEF

IMPLICIT NONE

REAL,              INTENT (OUT) :: PFIELD (NIU-NIB,NJU-NJB)
REAL,              INTENT (IN)  :: PWORK1D (:)
CHARACTER*(*),     INTENT (IN)  :: HREC
INTEGER,           INTENT (IN)  :: NIB
INTEGER,           INTENT (IN)  :: NIE
INTEGER,           INTENT (IN)  :: NIU
INTEGER,           INTENT (IN)  :: NJB
INTEGER,           INTENT (IN)  :: NJE
INTEGER,           INTENT (IN)  :: NJU
INTEGER,           INTENT (IN)  :: NMASDEV

REAL                :: ZDECAL               ! decalage a retrancher pour paraitre modele pere
REAL                :: ZWORK1D (SIZE (PWORK1D))
INTEGER             :: JI, JJ               ! loop counters

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('LFI2XXYY',0,ZHOOK_HANDLE)

ZWORK1D = PWORK1D

IF (NMASDEV<=45) THEN
 ZDECAL=0.5*(ZWORK1D(1)+ZWORK1D(2))
 ZWORK1D=ZWORK1D-ZDECAL
ENDIF

PFIELD(:,:) = 0.

SELECT CASE(HREC)
  CASE('XX                  ')
    DO JJ = 1,NJU-NJB
      PFIELD(:,JJ) = 0.5 * ZWORK1D(NIB:NIE) + 0.5 * ZWORK1D(NIB+1:NIE+1)
    END DO
  CASE('DX                  ')
    DO JJ = 1,NJU-NJB
      PFIELD(:,JJ) = - ZWORK1D(NIB:NIE) + ZWORK1D(NIB+1:NIE+1)
    END DO
  CASE('YY                  ')
    DO JI = 1,NIU-NIB
      PFIELD(JI,:) = 0.5 * ZWORK1D(NJB:NJE) + 0.5 * ZWORK1D(NJB+1:NJE+1)
    END DO
  CASE('DY                  ')
    DO JI = 1,NIU-NIB
      PFIELD(JI,:) = - ZWORK1D(NJB:NJE) + ZWORK1D(NJB+1:NJE+1)
    END DO
END SELECT

IF (LHOOK) CALL DR_HOOK('LFI2XXYY',1,ZHOOK_HANDLE)

END SUBROUTINE LFI2XXYY
