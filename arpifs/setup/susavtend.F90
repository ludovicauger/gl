SUBROUTINE SUSAVTEND

!**** *SUSAVTEND*   - Initialize pointers for SAVTEND

!     Purpose.
!     --------
!           Initialize pointers for SAVTEND

!**   Interface.
!     ----------
!        *CALL* *SUSAVTEND()

!        Explicit arguments :
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Called by SUDYN.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!         K.Yessad
!         Original : 10-Feb-2006

!     Modifications
!     -------------
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : NUNDEFLD, LPC_FULL
USE YOMLUN   , ONLY : NULOUT
USE YOMSLPHY , ONLY : LSLPHY, NVTEND, &
 & MU_SAVTEND, MV_SAVTEND, MT_SAVTEND, MSAT_SAVTEND, &
 & MU_SAVTEND_S, MV_SAVTEND_S, MT_SAVTEND_S, MSAVTEND_S, MSAT_SAVTEND_S

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUSAVTEND',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

! Calculation of NVTEND.

IF( LSLPHY ) THEN
  IF(LPC_FULL)THEN
    NVTEND=8
  ELSE
    NVTEND=4
  ENDIF
ELSE
  NVTEND=0
ENDIF

! Calculation of M.._SAVTEND and MSAVTEND_S.

MU_SAVTEND=NUNDEFLD
MV_SAVTEND=NUNDEFLD
MT_SAVTEND=NUNDEFLD
MSAT_SAVTEND=NUNDEFLD

MU_SAVTEND_S=NUNDEFLD
MV_SAVTEND_S=NUNDEFLD
MT_SAVTEND_S=NUNDEFLD

MSAVTEND_S=0

IF(LSLPHY)THEN

  MU_SAVTEND=1
  MU_SAVTEND_S=1
  MV_SAVTEND=2
  MV_SAVTEND_S=2
  MT_SAVTEND=3
  MT_SAVTEND_S=3
  MSAT_SAVTEND=4
  MSAT_SAVTEND_S=4
   
  MSAVTEND_S=0

  IF(NVTEND < 4)CALL ABOR1('INSUFFICIENT VALUE OF NVTEND')

ENDIF

! Printings.

WRITE(NULOUT,*) ' -- YOMSLPHY CONTENT: '
WRITE(NULOUT,*) ' NVTEND= ',NVTEND

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUSAVTEND',1,ZHOOK_HANDLE)

END SUBROUTINE SUSAVTEND

