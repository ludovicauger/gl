SUBROUTINE SUVFE_CPSPLINES(KORDER,KBASIS,PTM,PKNOT,PSPLINE)

!**** *SUVFE_CPSPLINES*  - compute coefficients
!                          of splines of given order above given
!                          sequence of knots
!                          Use in setup of VFE scheme.

!**   Interface.
!     ----------

!     *CALL* SUVFE_CPSPLINES

!     Explicit arguments :
!     --------------------
!      * INPUT:
!        KORDER  - order of splines 
!        KBASIS  - number of splines to be computed
!        PTM     - transformation matrix (from sampled values to local coordinate)
!        PKNOT   - sequence of nondecreasing data with dimention KORDER+KBASIS
!                  * splines consists of piecewise polynomial of order KORDER 
!                    ( linear spline has order 2 and cubis one has order 4)
!                    and these polynomials connect at PKNOT points
!                  * PKNOT are expressed in global coordinate eta

!      * OUTPUT:
!        PSLINE  - coefficients of computed splines on intervals  <knot(i),knot(i+1)>
!                  the corresponding value of i-th spline
!                  and its j-th piecewise polynomial as   
!                  S(i,j) = SUM(K,1,KORDER) PSPLINE(I,J,K)*t^(K-1)

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        Jozef Vivoda SHMU/LACE

!     Modifications.
!     --------------
!        Original : 2009-10

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE SUVFE_HLP ,ONLY : SAMPLE_VALUE

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KORDER
INTEGER(KIND=JPIM),INTENT(IN) :: KBASIS
REAL(KIND=JPRB),INTENT(IN)    :: PTM    (KORDER,KORDER)
REAL(KIND=JPRB),INTENT(IN)    :: PKNOT  (KBASIS + KORDER)
REAL(KIND=JPRB),INTENT(OUT)   :: PSPLINE(KBASIS,KORDER,KORDER)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IKNOT, JI, IJ, JK
REAL(KIND=JPRB)    :: ZT     (KORDER)
REAL(KIND=JPRB)    :: ZSAMPLE(KORDER,KBASIS)
REAL(KIND=JPRB)    :: ZEPS, ZD, ZETA
LOGICAL            :: LLOCAL_COORDINATE
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "suvfe_basis.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUVFE_CPSPLINES',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

! T - local coordinate is used on each non-zero interval of union
! F - global coordinate use (this may lead to rounding problems)
LLOCAL_COORDINATE = .TRUE.

! amount of knots
IKNOT = KBASIS + KORDER

! very small value
ZEPS = 100.0_JPRB*TINY(1.0_JPRB)

! set all polynomials to 0.0
PSPLINE = 0.0D0

! ZT = uniformly sampled local coordinate on interval <0,1>
DO JI=1,KORDER
  ZT(JI) = SAMPLE_VALUE(KORDER,JI)
ENDDO

! compute polynomial coefficients above each interval (i,i+1),i=1,IKNOT-1
! the polynomial coefficient are set to 0 for intervals
! with zero length (multiple nodes)
DO JK = 1, IKNOT-1  ! JK - k-th interval of domain, JK=1,IKNOT-1

  ! distance of knots at k-th interval
  ZD = PKNOT(JK+1) - PKNOT(JK)

  ! skip intervals with zero size
  IF( ZD > ZEPS )THEN

    ! sample interval (JK,JK+1) with KORDER values
    ! determined by ZT array
    DO JI = 1,KORDER

      ! transform local interval coordinate ZT (t=<0,1>)
      ! into global variable eta
      ZETA = ZT(JI)*ZD + PKNOT(JK)

      ! evaluate splines only at nonzero intervals
      IF( ZD > ZEPS )THEN
        ! evalute all splines on domain in global coordinate ZETA
        CALL SUVFE_BASIS(KORDER,ZETA,KBASIS,PKNOT,ZSAMPLE(JI,:))
      ELSE
        ZSAMPLE(JI,:) = 0.0_JPRB
      ENDIF

    ENDDO

    DO JI = MAX(1,JK-KORDER+1),MIN(KBASIS,JK)  ! JI - i-th basis spline function
      IJ = JK + 1 - JI      ! IJ - i-th segment of piecewise spline basis function
      PSPLINE(JI,IJ,:) = MATMUL(PTM,ZSAMPLE(:,JI))
    ENDDO

  ENDIF

ENDDO

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUVFE_CPSPLINES',1,ZHOOK_HANDLE)
END SUBROUTINE SUVFE_CPSPLINES
