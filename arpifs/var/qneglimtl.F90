SUBROUTINE QNEGLIMTL (PQ,PQ5,K1DIM1,K1DIM2,K2DIM1,K2DIM2,&
 & K1IST,K1END,K2IST,K2END)  

! *QNEGLIM* - limits specific humidity - tangent linear and adjoint

!**   Interface.
!     ----------

!        call qneglimtl (pq,pq5,k1dim,k2dim,k1ist,k1end,k2ist,k2end)

!        Explicit arguments :
!        --------------------

!           pq     = humidity field departures or gradient
!           pq5    = humidity field reference
!           k1dim1 = lower bound of first dimension of pq
!           k1dim2 = upper bound of first dimension of pq
!           k2dim1 = lower bound of second dimension of pq
!           k2dim2 = upper bound of second dimension of pq
!           k1ist  = first column to be limited
!           k1end  = last column to be limited
!           k2ist  = first row to be limited
!           k2end  = last row to be limited

!     Method.
!     -------

!        pq is replaced by:
!               0.5*(tanh(a*(pq5-b))) + 1.)*pq
!        where:
!               a = QNLCURV
!               b = QNLMINQ

!     Externals.
!     ----------
!        none

!     Reference.
!     --------------
!        none

!     Modifications.
!     --------------
!        96-03-13 Mike Fisher - Original.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!     ------------------------------------------------------------------

!--- globals

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMRINC  , ONLY : QNLMINQ  ,QNLCURV

!--- arguments

IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(IN)    :: K1DIM1 
INTEGER(KIND=JPIM),INTENT(IN)    :: K1DIM2 
INTEGER(KIND=JPIM),INTENT(IN)    :: K2DIM1 
INTEGER(KIND=JPIM),INTENT(IN)    :: K2DIM2 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQ(K1DIM1:K1DIM2,K2DIM1:K2DIM2) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQ5(K1DIM1:K1DIM2,K2DIM1:K2DIM2) 
INTEGER(KIND=JPIM),INTENT(IN)    :: K1IST 
INTEGER(KIND=JPIM),INTENT(IN)    :: K1END 
INTEGER(KIND=JPIM),INTENT(IN)    :: K2IST 
INTEGER(KIND=JPIM),INTENT(IN)    :: K2END 
!--- locals

INTEGER(KIND=JPIM) :: J1,J2
REAL(KIND=JPRB) ::    ZQ5
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('QNEGLIMTL',0,ZHOOK_HANDLE)
DO J2=K2IST,K2END
  DO J1=K1IST,K1END
    ZQ5 = QNLCURV*(PQ5(J1,J2)-QNLMINQ)

    IF      (ZQ5 >  17._JPRB) THEN
      PQ(J1,J2) = PQ(J1,J2)
    ELSEIF (ZQ5 < -17._JPRB) THEN
      PQ(J1,J2) = 0.0_JPRB
    ELSE
      PQ(J1,J2) = 0.5_JPRB*( TANH(ZQ5) + 1.0_JPRB )*PQ(J1,J2)
    ENDIF
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('QNEGLIMTL',1,ZHOOK_HANDLE)
END SUBROUTINE QNEGLIMTL
