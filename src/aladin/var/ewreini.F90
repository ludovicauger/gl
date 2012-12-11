SUBROUTINE EWREINI(SIMUL,YD_PX,YD_PG,PDX)

!********  EWREINI

!       Purpose
!       -------
!       Write perturbed inital file

!       Explicit arguments
!       ------------------
!       PX   - state variable
!       PG   - precomputed gradient
!       PDX  - initial perturbation

!       Externals - SIM4D,  STEPO
!       ---------

!       Author
!       ------
!          Cornel Soci *INMH-Romania*

!       Modifications
!       -------------
!          Original : 98-09-30
!          Modified 02-03-13 by C. Fischer: merge ecain* into cain*
!          C. Fischer 03-04-07: implement control_vector type
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT3   , ONLY : NSTEP
USE YOMVAR   , ONLY : LTWGRA, LGRASCAL
USE CONTROL_VECTORS ,ONLY : CONTROL_VECTOR,                    &
     &                      ALLOCATE_CTLVEC, DEALLOCATE_CTLVEC

!     ------------------------------------------------------------------

IMPLICIT NONE

EXTERNAL SIMUL
TYPE(CONTROL_VECTOR),INTENT(IN)    :: YD_PX
TYPE(CONTROL_VECTOR),INTENT(IN)    :: YD_PG
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDX

!     ------------------------------------------------------------------

TYPE(control_vector) :: YL_ZX
TYPE(control_vector) :: YL_ZG
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "cain.intfb.h"
#include "stepo.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EWREINI',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!        1. Initialization

CALL ALLOCATE_CTLVEC(YL_ZX)
CALL ALLOCATE_CTLVEC(YL_ZG)

!        2. Compute f at the new point X=Xini-alpha.Grad(J)

YL_ZG%data(:)=-YD_PG%data(:)
YL_ZX%data(:)=YD_PX%data(:)+PDX*YL_ZG%data(:)

!        3. Write perturbed initial file

LTWGRA=.FALSE.
LGRASCAL=.FALSE.
NSTEP=0

CALL CAIN(YL_ZX)
CALL STEPO('A00000000')

!        4. Deallocate

CALL DEALLOCATE_CTLVEC(YL_ZX)
CALL DEALLOCATE_CTLVEC(YL_ZG)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EWREINI',1,ZHOOK_HANDLE)
END SUBROUTINE EWREINI
