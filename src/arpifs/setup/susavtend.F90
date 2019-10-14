SUBROUTINE SUSAVTEND(LDSLPHY,YDSLPHY)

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
!      K. Yessad (July 2014): Move some variables.
!      F. Vana  11-Nov-2014: Fix for Eulerian advection
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : NUNDEFLD
USE YOMDYNA  , ONLY : LPC_FULL
USE YOMLUN   , ONLY : NULOUT
USE YOMSLPHY , ONLY : TSLPHY

!     ------------------------------------------------------------------

IMPLICIT NONE

LOGICAL,INTENT(IN) :: LDSLPHY
TYPE(TSLPHY),INTENT(INOUT):: YDSLPHY
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUSAVTEND',0,ZHOOK_HANDLE)
ASSOCIATE(MSAT_SAVTEND=>YDSLPHY%MSAT_SAVTEND, &
 & MSAT_SAVTEND_S=>YDSLPHY%MSAT_SAVTEND_S, MSAVTEND_S=>YDSLPHY%MSAVTEND_S, &
 & MT_SAVTEND=>YDSLPHY%MT_SAVTEND, MT_SAVTEND_S=>YDSLPHY%MT_SAVTEND_S, &
 & MU_SAVTEND=>YDSLPHY%MU_SAVTEND, MU_SAVTEND_S=>YDSLPHY%MU_SAVTEND_S, &
 & MV_SAVTEND=>YDSLPHY%MV_SAVTEND, MV_SAVTEND_S=>YDSLPHY%MV_SAVTEND_S, &
 & NVTEND=>YDSLPHY%NVTEND)
!     ------------------------------------------------------------------

! Calculation of NVTEND.

IF( LDSLPHY ) THEN
  IF(LPC_FULL)THEN
    NVTEND=8
  ELSE
    NVTEND=4
  ENDIF
ELSE
  NVTEND=1
ENDIF

! Calculation of M.._SAVTEND and MSAVTEND_S.

MU_SAVTEND=NUNDEFLD
MV_SAVTEND=NUNDEFLD
MT_SAVTEND=NUNDEFLD
MSAT_SAVTEND=1  ! At lest for LEPHYS=.t. this deserves to be defined

! Are the MSAVTEND_S used anywhere?
MU_SAVTEND_S=NUNDEFLD
MV_SAVTEND_S=NUNDEFLD
MT_SAVTEND_S=NUNDEFLD

MSAVTEND_S=0

IF(LDSLPHY)THEN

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
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUSAVTEND',1,ZHOOK_HANDLE)
END SUBROUTINE SUSAVTEND

