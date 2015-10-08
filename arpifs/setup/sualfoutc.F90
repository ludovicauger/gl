SUBROUTINE SUALFOUTC(YDGEOMETRY)

!**** *SUALFOUTC - Allocations of arrays used for transmission coefficients.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SUALFOUTC(...)

!        Explicit arguments : none
!        --------------------

!        Implicit arguments : none.
!        --------------------

!     Method.
!     -------
!        See documentation about spectral transforms.

!     Externals.
!     ----------
!        none 

!     Reference.
!     ----------

!     Author.
!     -------
!        K. YESSAD (CNRM/GMAP).
!        Original : FEB 1999

!     Modifications.
!     --------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        K.Yessad (Feb 2010): use array RFORADTC
!        T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!        K. Yessad (July 2014): Move some variables.
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LALLOPR
USE YOMLUN   , ONLY : NULOUT
USE MODULE_RADTC_MIX, ONLY : YM_RADTC, RFORADTC, RFOAC
USE YOMMP0   , ONLY : NPRINTLEV, MY_REGION_NS

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
INTEGER(KIND=JPIM) :: IFLEVG, INDGLL, IU
LOGICAL :: LLP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUALFOUTC',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NTCMAX=>YDDIM%NTCMAX, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & NFRSTLAT=>YDMP%NFRSTLAT, NLSTLAT=>YDMP%NLSTLAT)
!     ------------------------------------------------------------------

!*  1. ALLOCATIONS.
!   ---------------

LLP = NPRINTLEV >= 1 .OR. LALLOPR
IU = NULOUT
INDGLL=NLSTLAT(MY_REGION_NS)+1-NFRSTLAT(MY_REGION_NS)

! ** Fourier representation of transmission coefficients.

! * Radiation transmission coefficients other than Curtis matrix.
IF (ALLOCATED(RFORADTC)) THEN
  IF(LLP)WRITE(IU,8) 'RFORADTC  '
  CALL ABOR1(' SUALFOUTC: ABOR1 CALLED.')
ELSE
  ALLOCATE(RFORADTC(NFLEVG,0:2*NTCMAX,YM_RADTC%NDIM,INDGLL))
  IF(LLP)WRITE(IU,9) 'RFORADTC  ',SIZE(RFORADTC ),SHAPE(RFORADTC )
ENDIF

! * Curtis matrix for thermal radiation for clear sky.
IF (ALLOCATED(RFOAC)) THEN
  IF(LLP)WRITE(IU,8) 'RFOAC     '
  CALL ABOR1(' SUALFOUTC: ABOR1 CALLED.')
ELSE
  IFLEVG=(NFLEVG+1)*(NFLEVG+1)
  ALLOCATE(RFOAC(IFLEVG,0:2*NTCMAX,INDGLL))
  IF(LLP)WRITE(IU,9) 'RFOAC     ',SIZE(RFOAC    ),SHAPE(RFOAC    )
ENDIF

! ------------------------------------------------------------------

8 FORMAT(1X,'ARRAY ',A10,' IS ALREADY ALLOCATED ')
9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

! ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUALFOUTC',1,ZHOOK_HANDLE)
END SUBROUTINE SUALFOUTC
