SUBROUTINE MVECTR(KN,KLEV,PU,PB0,PALP,PAA,PD)

!   Purpose: 
!   -------
!      Solution of  2x2 block tridiagonal matrix equation

!   Author:
!   -------
!     M. Tolstykh

!     Modifications.
!     --------------
!        Original  : 04/1996 
!        M. Tolstykh (02/2002): Some optimizations
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!  INPUT:

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PU(2,KLEV,KN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PB0(KLEV,4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALP(KLEV,8,KN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAA(KN) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PD(KLEV,KN) 
!  OUTPUT:
REAL(KIND=JPRB) :: ZBT(2,KLEV,KN)

INTEGER(KIND=JPIM) :: JJ, JK

REAL(KIND=JPRB) :: ZDET, ZV1, ZV2
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('MVECTR',0,ZHOOK_HANDLE)
DO JK = 1, KLEV
  ZDET = 1.0_JPRB/(PB0(JK,1)*PB0(JK,4)-PB0(JK,2)*PB0(JK,3))
  ZBT(1,JK,1) = PB0(JK,4)*PD(JK,1) * ZDET
  ZBT(2,JK,1) = -PB0(JK,3)*PD(JK,1) * ZDET
ENDDO

DO JJ = 2, KN-1
  DO JK = 1, KLEV
    ZV1 = -PAA(JJ)*ZBT(1,JK,JJ-1) + PD(JK,JJ)
    ZV2 = -PAA(JJ)*ZBT(2,JK,JJ-1)
    ZBT(1,JK,JJ) = PALP(JK,8,JJ)*ZV1 - PALP(JK,6,JJ)*ZV2
    ZBT(2,JK,JJ) = -PALP(JK,7,JJ)*ZV1 + PALP(JK,5,JJ)*ZV2
  ENDDO
ENDDO

DO JK = 1, KLEV
  ZV1 = -PAA(KN)*ZBT(1,JK,KN-1) + PD(JK,KN)
  ZV2 = -PAA(KN)*ZBT(2,JK,KN-1)
  PU(1,JK,KN) = PALP(JK,8,KN)*ZV1 - PALP(JK,6,KN)*ZV2
  PU(2,JK,KN) = -PALP(JK,7,KN)*ZV1 + PALP(JK,5,KN)*ZV2
ENDDO

DO JJ = KN-1, 1, -1
  DO JK = 1, KLEV
    PU(1,JK,JJ) = PALP(JK,1,JJ)*PU(1,JK,JJ+1)&
     & + PALP(JK,2,JJ)*PU(2,JK,JJ+1) + ZBT(1,JK,JJ)  
    PU(2,JK,JJ) = PALP(JK,3,JJ)*PU(1,JK,JJ+1)&
     & + PALP(JK,4,JJ)*PU(2,JK,JJ+1) + ZBT(2,JK,JJ)  
  ENDDO
ENDDO

! ----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('MVECTR',1,ZHOOK_HANDLE)
END SUBROUTINE MVECTR

