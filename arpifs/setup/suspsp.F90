SUBROUTINE SUSPSP(YDGEOMETRY,PSPSP)

!**** *SUSPSP*  - Setup spectral surface pressure

!     Purpose.
!     --------
!         To possibly change spectral surface pressure in order to be Ln(Ps)

!**   Interface.
!     ----------
!        *CALL* *SUSPSP(.....)*

!        Explicit arguments :
!        --------------------
!        PSPSP : spectral surface pressure

!        Implicit arguments :
!        --------------------
!        See modules above.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!        Ryad El Khatib *METEO-FRANCE*
!        Original : 99-04-23 (from suspecasm/dm)

!     Modifications.
!     --------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        E. Bazile 29-08-2011: threshold value for pressure.
!        T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ----------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LELAM
USE YOMMP0   , ONLY : NPROC, MYPROC
USE MPL_MODULE, ONLY : MPL_BROADCAST

!     ----------------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPSP(YDGEOMETRY%YRDIM%NSPEC2) 

!     ----------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: ISETW0   ! Set-W processor owning wavenumber 0
INTEGER(KIND=JPIM) :: IPRSPW0  ! processor owning Surface pressure wavenumber 0
REAL(KIND=JPRB)    :: ZSPW0(1) ! mean value of surface pressure
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ----------------------------------------------------------------------------

#include "esp2lnsp.intfb.h"
#include "set2pe.intfb.h"
#include "sp2lnsp.intfb.h"

!     ----------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUSPSP',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NSPEC2=>YDDIM%NSPEC2, &
 & NBSETSP=>YDMP%NBSETSP)
!     ----------------------------------------------------------------------------

!*  1. Broadcast mean value of surface pressure

ISETW0=1
CALL SET2PE(IPRSPW0,0,0,ISETW0,NBSETSP)

IF (MYPROC == IPRSPW0) THEN
  ZSPW0(1)=PSPSP(1)
ENDIF
IF (NPROC > 1) THEN
  CALL MPL_BROADCAST(ZSPW0,KROOT=IPRSPW0,KTAG=1,&
   & CDSTRING='SUSPSP')
ENDIF

!*  2. Change surface pressure if needed

IF (ZSPW0(1) > 5.E+4_JPRB) THEN
  WRITE(NULOUT,*) ' *** SUSPSP PS ----> LN(PS) ***'
  IF (LELAM) THEN
    CALL ESP2LNSP(YDGEOMETRY,PSPSP)
  ELSE
    CALL SP2LNSP(YDGEOMETRY,PSPSP)
  ENDIF
ENDIF

!     ----------------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUSPSP',1,ZHOOK_HANDLE)
END SUBROUTINE SUSPSP
