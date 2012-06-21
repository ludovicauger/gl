SUBROUTINE PRSPL2(KN,YD_PA,YD_PB,PS)

!**** *PRSPL2*

!     PURPOSE.
!     --------

!       External of the minimisation routine *M1GC2* : calculates the scalar
!     product.

!**   INTERFACE.
!     ----------

!     *CALL* *PRSPL2(KN,PA,PB,PS)*

!         *KN*     - Size of the vectors (input)
!         *PA*     - Vector 1 (input)
!         *PB*     - Vector 2 (input)
!         *PS*     - Value of the scalar product

!     METHOD.
!     -------

!       Sums the spectral coefficients (when n is not 0, multiplication by 2).

!     EXTERNALS.
!     ----------

!           NONE.

!     AUTHOR.
!     -------

!         Y. BOUTELOUP and M. DEQUE   1 FEB 91.
!         Modified by P. Le Moigne: 98-01-22, scalar product in LAM case.
!         Modified by P. Le Moigne: 98-09-29, minimization parallelized.

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NSMAX
USE YOMCT0   , ONLY : LELAM
USE CONTROL_VECTORS_COMM
USE CONTROL_VECTORS

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KN 
TYPE(CONTROL_VECTOR),INTENT(IN)    :: YD_PA 
TYPE(CONTROL_VECTOR),INTENT(IN)    :: YD_PB 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PS 
REAL(KIND=JPRB) :: ZPA(KN),ZPB(KN)

INTEGER(KIND=JPIM) :: IJI, JI
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*    1. PROCESSING.
!        -----------

IF (LHOOK) CALL DR_HOOK('PRSPL2',0,ZHOOK_HANDLE)
IF (.NOT.LELAM) THEN
  PS = 0.0_JPRB
  CALL ALLGATHER_CTLVEC(YD_PA, ZPA)
  CALL ALLGATHER_CTLVEC(YD_PB, ZPB)
  DO JI=1,KN
    PS = PS + 2.0_JPRB*ZPA(JI)*ZPB(JI)
  ENDDO
  DO JI=0,NSMAX
    IJI=1+JI*(JI+1)
    PS=PS-ZPA(IJI)*ZPB(IJI)
  ENDDO
ELSE
  PS=DOT_PRODUCT(YD_PA,YD_PB)
ENDIF

IF (LHOOK) CALL DR_HOOK('PRSPL2',1,ZHOOK_HANDLE)
END SUBROUTINE PRSPL2
