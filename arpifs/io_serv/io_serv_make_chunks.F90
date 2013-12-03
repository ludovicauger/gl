SUBROUTINE IO_SERV_MAKE_CHUNKS (KNVG_B, KNVG_A, KVAL_B, KNVL_B, P1VG_B, P2VG_B)

!**** *IO_SERV_MAKE_CHUNKS*  - Plan field distribution among IO server tasks

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO FRANCE*
!      Original : 11-09-2012

!      Modifications :
!      P. Marguinaud : 10-10-2013 : Re-write from scratch using a more sensible
!                                   algorithm

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK, ONLY : LHOOK, DR_HOOK
USE YOMLUN, ONLY : NULOUT

IMPLICIT NONE

! Arguments may be, for instance :
! KNVG_B Number of IO tasks
! KNVG_A Global number of fields
! KNVL_A Number of fields on this processor
! KOFL_A Offset of fields for this processor
! KVAL_B Ranks of IO processors to send to
! KNVL_B Number of fields to send to IO processors

INTEGER (KIND=JPIM), INTENT (IN)           :: KNVG_B
INTEGER (KIND=JPIM), INTENT (IN)           :: KNVG_A
INTEGER (KIND=JPIM), POINTER               :: KVAL_B (:)
INTEGER (KIND=JPIM), POINTER               :: KNVL_B (:)
REAL (KIND=JPRB),    INTENT (IN), OPTIONAL :: P1VG_B
REAL (KIND=JPRB),    INTENT (IN), OPTIONAL :: P2VG_B

#include "abor1.intfb.h"

REAL (KIND=JPRB)    :: Z1VG_B, Z2VG_B
REAL (KIND=JPRB)    :: ZA2B (KNVG_A)
INTEGER (KIND=JPIM) :: IB2A (KNVG_B)
INTEGER (KIND=JPIM) :: IB1X (KNVG_B)
INTEGER (KIND=JPIM) :: IA, IB, JB


REAL (KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK ('IO_SERV_MAKE_CHUNKS',0,ZHOOK_HANDLE)

Z1VG_B = 0._JPRB
IF (PRESENT (P1VG_B)) Z1VG_B = P1VG_B

Z2VG_B = 1._JPRB
IF (PRESENT (P2VG_B)) Z2VG_B = P2VG_B

IF (.NOT. ((0._JPRB <= Z1VG_B) .AND. (Z1VG_B < Z2VG_B) .AND. (Z2VG_B <= 1._JPRB))) THEN
  WRITE (NULOUT, '(" Z1VG_B = ",F12.5," Z2VG_B = ",F12.5)') Z1VG_B, Z2VG_B
  CALL ABOR1 ('IO_SERV_MAKE_CHUNKS: EXPECTED 0. <= Z1VG_B < Z2VG_B <= 1.')
ENDIF

IB1X = (/ (IB, IB = 1, KNVG_B) /)

DO IA = 1, KNVG_A
  ZA2B (IA) = 1._JPRB + (REAL (IA-1, JPRB) * REAL (KNVG_B, JPRB)) / REAL (KNVG_A, JPRB) ! 1 <= ZA2B < KNVG_B
ENDDO

ZA2B = 1._JPRB + Z1VG_B * KNVG_B + (Z2VG_B-Z1VG_B) * (ZA2B-1._JPRB) ! rescale

IB2A = 0
DO IA = 1, KNVG_A
  IB = INT (ZA2B (IA))
  IB2A (IB) = IB2A (IB) + 1
ENDDO

JB = COUNT (IB2A /= 0)

ALLOCATE (KVAL_B (JB), KNVL_B (JB))
KVAL_B = PACK (IB1X, MASK=IB2A(IB1X) /= 0)
KNVL_B = PACK (IB2A, MASK=IB2A /= 0)

IF (SUM (KNVL_B) /= KNVG_A) THEN
  CALL ABOR1 ('IO_SERV_MAKE_CHUNKS: INTERNAL ERROR')
ENDIF

IF (LHOOK) CALL DR_HOOK ('IO_SERV_MAKE_CHUNKS',1,ZHOOK_HANDLE)

END SUBROUTINE IO_SERV_MAKE_CHUNKS

