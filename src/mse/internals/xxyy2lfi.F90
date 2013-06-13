SUBROUTINE XXYY2LFI (PFIELD, ZWORK1D, HREC, NIB, NIE, NIU, NJB, NJE, NJU)

!**** *XXYY2LFI*  - Convert XX//YY for storage in LFI

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO FRANCE*
!      Original : 01-01-2011

!      Modifications :
!      P.Marguinaud : 11-09-2012 : Make arguments optional


USE YOMHOOK, ONLY : DR_HOOK, LHOOK
USE PARKIND1, ONLY : JPRB


USE MODD_SURF_PAR,     ONLY : XUNDEF

IMPLICIT NONE

REAL,              INTENT (IN)  :: PFIELD (NIU-NIB,NJU-NJB)
REAL,              INTENT (OUT) :: ZWORK1D (:)
CHARACTER*(*),     INTENT (IN)  :: HREC
INTEGER,           INTENT (IN)  :: NIB
INTEGER,           INTENT (IN)  :: NIE
INTEGER,           INTENT (IN)  :: NIU
INTEGER,           INTENT (IN)  :: NJB
INTEGER,           INTENT (IN)  :: NJE
INTEGER,           INTENT (IN)  :: NJU

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('XXYY2LFI',0,ZHOOK_HANDLE)

ZWORK1D(:) = 0.

IF (ANY (PFIELD == XUNDEF)) &
  & CALL ABOR1 ('XXYY2LFI: UNDEF VALUES IN PFIELD')

SELECT CASE (TRIM (HREC))

  CASE('XX')
    IF (NIB==NIE) THEN
      ZWORK1D(1) = PFIELD(1,1) - 1.5  ! 1D case : horizontal grid mesh set equal to 1m
      ZWORK1D(2) = PFIELD(1,1) - 0.5
      ZWORK1D(3) = PFIELD(1,1) + 0.5
    ELSE
      ZWORK1D(NIB+1:NIE) = 0.5 * PFIELD(1:SIZE(PFIELD,1)-1,1) + 0.5 * PFIELD(2:SIZE(PFIELD,1),1)
      ZWORK1D(NIB)       = 1.5 * PFIELD(1                 ,1) - 0.5 * PFIELD(2               ,1)
      ZWORK1D(1)   = 2. * ZWORK1D(2)     - ZWORK1D(3)
      ZWORK1D(NIU) = 2. * ZWORK1D(NIU-1) - ZWORK1D(NIU-2)
    END IF

  CASE('YY')
    IF (NJB==NJE) THEN
      ZWORK1D(1) = PFIELD(1,1) - 1.5  ! 1D case : horizontal grid mesh set equal to 1m
      ZWORK1D(2) = PFIELD(1,1) - 0.5
      ZWORK1D(3) = PFIELD(1,1) + 0.5
    ELSE
      ZWORK1D(NJB+1:NJE) = 0.5 * PFIELD(1,1:SIZE(PFIELD,2)-1) + 0.5 * PFIELD(1,2:SIZE(PFIELD,2))
      ZWORK1D(NJB)       = 1.5 * PFIELD(1,1                 ) - 0.5 * PFIELD(1,2               )
      ZWORK1D(1)   = 2. * ZWORK1D(2)     - ZWORK1D(3)
      ZWORK1D(NJU) = 2. * ZWORK1D(NJU-1) - ZWORK1D(NJU-2)
    END IF

END SELECT

IF (LHOOK) CALL DR_HOOK('XXYY2LFI',1,ZHOOK_HANDLE)

END SUBROUTINE XXYY2LFI
