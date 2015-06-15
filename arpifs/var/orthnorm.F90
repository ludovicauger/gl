SUBROUTINE ORTHNORM (PVECS,KLEN,KVECS)

!-----------------------------------------------------------------------
!   ORTHNORM - orthonormalize vectors

!   Purpose. Orthonormalize pvecs using Householder transformations.
!   -------- This is more stable than the usual modified Gramm-Schmidt
!            method (see Walker J., 1988, SIAM J.Sci.Stat.Comp.,
!            pp 152-163).

!   Interface.
!   ----------
!      CALL ORTHNORM (pvecs,klen,kvecs)

!      Explicit arguments:

!      Inputs:  klen  -- nuumber of elements in each vector
!               kvecs -- number of vectors
!               pvecs -- vectors to be orthonormalized

!      Outputs: pvecs -- orthonormalized vectors

!   Reference.   Walker J., 1988, SIAM J.Sci.Stat.Comp., pp 152-163
!   ----------

!   Author.
!   -------
!       Mike Fisher  *ECMWF*

!   Modifications.
!   --------------
!       Original      96/08/27
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KVECS 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVECS(KLEN,KVECS) 
REAL(KIND=JPRB) :: ZSIGN(KVECS)

INTEGER(KIND=JPIM) :: JJ, JK, JL

REAL(KIND=JPRB) :: ZDOT, ZUK
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!--- calculate Householder vectors

IF (LHOOK) CALL DR_HOOK('ORTHNORM',0,ZHOOK_HANDLE)
DO JK=1,KVECS
  ZDOT = 0.0_JPRB
  DO JJ=JK+1,KLEN
    ZDOT = ZDOT + PVECS(JJ,JK)*PVECS(JJ,JK)
  ENDDO

  IF (PVECS(JK,JK) < 0.0_JPRB) THEN
    ZSIGN(JK) = 1.0_JPRB
    PVECS(JK,JK) = PVECS(JK,JK)-SQRT(ZDOT + PVECS(JK,JK)*PVECS(JK,JK))
  ELSE
    ZSIGN(JK) = -1.0_JPRB
    PVECS(JK,JK) = PVECS(JK,JK)+SQRT(ZDOT + PVECS(JK,JK)*PVECS(JK,JK))
  ENDIF

  DO JJ=1,JK-1
    PVECS(JJ,JK) = 0.0_JPRB
  ENDDO

  ZDOT = ZDOT + PVECS(JK,JK)*PVECS(JK,JK)

  DO JJ=JK,KLEN
    PVECS(JJ,JK) = PVECS(JJ,JK)*SQRT(2.0_JPRB/ZDOT)
  ENDDO

  DO JJ=JK+1,KVECS
    ZDOT = 0.0_JPRB
    DO JL=JK,KLEN
      ZDOT = ZDOT + PVECS(JL,JK)*PVECS(JL,JJ)
    ENDDO
    DO JL=JK,KLEN
      PVECS(JL,JJ) = PVECS(JL,JJ) - ZDOT*PVECS(JL,JK)
    ENDDO
  ENDDO
ENDDO

!--- apply to the identity matrix

DO JK=KVECS,1,-1
  DO JL=JK+1,KVECS
    ZDOT = 0.0_JPRB
    DO JJ=JK,KLEN
      ZDOT = ZDOT + PVECS(JJ,JL)*PVECS(JJ,JK)
    ENDDO

    DO JJ=JK,KLEN
      PVECS(JJ,JL) = PVECS(JJ,JL) - ZDOT*PVECS(JJ,JK)
    ENDDO
  ENDDO

  ZUK = -ZSIGN(JK)*PVECS(JK,JK)
  DO JJ=JK,KLEN
    PVECS(JJ,JK) = PVECS(JJ,JK)*ZUK
  ENDDO

  PVECS(JK,JK) = PVECS(JK,JK) + ZSIGN(JK)
ENDDO

IF (LHOOK) CALL DR_HOOK('ORTHNORM',1,ZHOOK_HANDLE)
END SUBROUTINE ORTHNORM

