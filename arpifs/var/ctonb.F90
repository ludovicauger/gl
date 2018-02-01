SUBROUTINE CTONB(KDUM,YD_PU,YD_PV)

!***  *CTONB* - change to orthonormal basis

!**   Purpose.
!     --------
!            go from the initial basis to the orthonormal basis
!            (with respect to the inner product).

!**   Interface.
!     *CALL* *CTONB(...)* (from M1QN3A)

!        Explicit arguments :
!        --------------------
!        KDUM   : dimension of the problem (not used)
!        YD_PU  : in initial basis
!        YD_PV  : in final basis

!        Implicit arguments :
!        --------------------
!        SCALP  : from YOMCVA

!     Method.
!     -------
!        See documentation : The modules M1QN2,N1QN2,M1QN3,N1QN3
!                            version 1.1.b (February 1989)
!                            J.C Gilbert and C. Lemarechal

!     Externals.
!     ----------
!      none

!     Reference.
!     ----------
!        ECMWF research department documentation of the IFS

!     Author.
!     -------
!      Jean-Noel Thepaut *ECMWF*
!      Original : 91-09-19

!     Modifications.
!     --------------
!      M.Fisher    : 02-07-15 - Don't call PRECOND if LAVCGL.OR.LCONGRAD
!      Y.Tremolet  : 02-08-05 - Use control_vectors.
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.FIsher      15-Feb-2013 SCALP_STRUCT
!      LF.Meunier    05-Mar-2015 Add some OpenMP
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCVA   , ONLY : SCALP_STRUCT
USE YOMVAR   , ONLY : LMPCGL, LAVCGL, LCONGRAD
USE CONTROL_VECTORS_MOD

IMPLICIT NONE

INTEGER(KIND=JPIM)               :: KDUM ! Argument NOT used
TYPE(CONTROL_VECTOR),INTENT(IN)    :: YD_PU 
TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YD_PV 
REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: JUM

#include "precond.intfb.h"

!     --------------------------------------------------

!*    1.  CHANGE BASIS
!         ------------

IF (LHOOK) CALL DR_HOOK('CTONB',0,ZHOOK_HANDLE)

!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JUM)
DO JUM=1, YD_PV%NSIZEL
  YD_PV%DATA(JUM) = SCALP_STRUCT%YSCALPSQRT%DATA(JUM) * YD_PU%DATA(JUM)
ENDDO
!$OMP END PARALLEL DO

IF (LMPCGL .AND. .NOT.(LAVCGL .OR. LCONGRAD)) CALL PRECOND(YD_PV,2)

!     --------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CTONB',1,ZHOOK_HANDLE)
END SUBROUTINE CTONB
