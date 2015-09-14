SUBROUTINE SURCOFTC(YDGEOMETRY)

!**** *SURCOFTC - Computation of a basis of sinus-cosinus for independant
!                 Fourier transforms for truncation NTCMAX.

!     Purpose.
!     --------

!     Computation of a basis of sinus-cosinus for independant
!     Fourier transforms for truncation NTCMAX.
!     Is currently used to transform transmission coefficients
!     from Fourier space to grid-point space (or the inverse)
!     inside the grid-point calculations.

!**   Interface.
!     ----------
!        *CALL* *SURCOFTC(...)

!        Explicit arguments : none
!        --------------------

!        Implicit arguments : none.
!        --------------------

!     Method.
!     -------
!        See documentation about spectral transforms.

!     Externals.
!     ----------
!       Calls SURCOF 

!     Reference.
!     ----------

!     Author.
!     -------
!        K. YESSAD (CNRM/GMAP).
!        Original : FEB 1999

!     Modifications.
!     --------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad (July 2014): Move some variables.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP0   , ONLY : NPRINTLEV
USE YOMCT0   , ONLY : LALLOPR
USE YOMLUN   , ONLY : NULOUT
USE YOMFFTTC , ONLY : RBASCOTC ,RBASSITC

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
INTEGER(KIND=JPIM) :: IU

LOGICAL :: LLP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "surcof.intfb.h"

! ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SURCOFTC',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NTCMAX=>YDDIM%NTCMAX, &
 & NGPTOT=>YDGEM%NGPTOT)
! ------------------------------------------------------------------

!*  1. ALLOCATIONS.
!   ---------------

LLP = NPRINTLEV >= 1 .OR. LALLOPR
IU = NULOUT

IF (ALLOCATED(RBASCOTC)) THEN
  IF(LLP)WRITE(IU,8) 'RBASCOTC  '
  CALL ABOR1(' SURCOFTC: ABOR1 CALLED.')
ELSE
  ALLOCATE(RBASCOTC(NTCMAX,NGPTOT))
  IF(LLP)WRITE(IU,9) 'RBASCOTC ',SIZE(RBASCOTC ),SHAPE(RBASCOTC )
ENDIF

IF (ALLOCATED(RBASSITC)) THEN
  IF(LLP)WRITE(IU,8) 'RBASSITC  '
  CALL ABOR1(' SURCOFTC: ABOR1 CALLED.')
ELSE
  ALLOCATE(RBASSITC(NTCMAX,NGPTOT))
  IF(LLP)WRITE(IU,9) 'RBASSITC ',SIZE(RBASSITC ),SHAPE(RBASSITC )
ENDIF

8 FORMAT(1X,'ARRAY ',A10,' IS ALREADY ALLOCATED ')
9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

! ------------------------------------------------------------------

!*  2. COMPUTATION.
!   ---------------

CALL SURCOF(YDGEOMETRY,NTCMAX,RBASCOTC,RBASSITC)

! ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SURCOFTC',1,ZHOOK_HANDLE)
END SUBROUTINE SURCOFTC
