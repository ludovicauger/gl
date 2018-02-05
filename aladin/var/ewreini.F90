SUBROUTINE EWREINI(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,SIMUL,YD_PX,YD_PG,PDX,YDVARBC)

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
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE TYPE_MODEL   , ONLY : MODEL
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT3   , ONLY : NSTEP
USE YOMVAR   , ONLY : LTWGRA, LGRASCAL
USE CONTROL_VECTORS_MOD
USE VARBC_CLASS,ONLY: CLASS_VARBC

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)         :: YDGEOMETRY
TYPE(FIELDS), INTENT(INOUT)        :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)         :: YDMTRAJ
TYPE(MODEL)    ,INTENT(INOUT)         :: YDMODEL
TYPE(CONTROL_VECTOR),INTENT(IN)    :: YD_PX 
TYPE(CONTROL_VECTOR),INTENT(IN)    :: YD_PG 
TYPE(CLASS_VARBC), INTENT(INOUT) :: YDVARBC
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDX 
!     ------------------------------------------------------------------
EXTERNAL SIMUL
TYPE(CONTROL_VECTOR) :: YL_ZX
TYPE(CONTROL_VECTOR) :: YL_ZG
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

YL_ZG%DATA(:)=-YD_PG%DATA(:)
YL_ZX%DATA(:)=YD_PX%DATA(:)+PDX*YL_ZG%DATA(:)

!        3. Write perturbed initial file

LTWGRA=.FALSE.
LGRASCAL=.FALSE.
NSTEP=0

CALL CAIN(YDGEOMETRY,YDFIELDS,YDMODEL%YRML_GCONF,YL_ZX,YDVARBC)
CALL STEPO(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,'A00000000',YDVARBC)

!        4. Deallocate

CALL DEALLOCATE_CTLVEC(YL_ZX)
CALL DEALLOCATE_CTLVEC(YL_ZG)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EWREINI',1,ZHOOK_HANDLE)
END SUBROUTINE EWREINI
