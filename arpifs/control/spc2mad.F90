SUBROUTINE SPC2MAD(YDGEOMETRY,CDCONF,YDLAP,YDSPEC)
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLAP   , ONLY : TLAP
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

!**** *SPC2MAD* - Multi tasking interface to SPC2AD

!     Purpose.
!     --------
!        Multi tasking interface (also calls SPC2AD single-tasked if
!        multi-tasking not requested).

!**   Interface.
!     ----------
!        *CALL* *SPC2MAD(...)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)

!        Implicit arguments :
!        --------------------
!                            NONE.
!     Method.
!     -------

!     Externals.   SPC2AD - Adjoint of spectral space computations - 2-D case
!     ----------   Called by SPCHAD.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-11-24

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad 15-May-2006: memory optimisations for stretched geometry
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)       :: YDGEOMETRY
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
TYPE(TLAP)        ,INTENT(IN)    :: YDLAP
TYPE(SPECTRAL_FIELD), INTENT(INOUT) :: YDSPEC

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JM, IM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "spc2ad.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPC2MAD',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NUMP=>YDDIM%NUMP)

!     ------------------------------------------------------------------

!*       1.    LOOP OVER ZONAL WAVENUMBER M.
!              -----------------------------

DO JM=1,NUMP
  IM=YDLAP%MYMS(JM)
  CALL SPC2AD(YDGEOMETRY,CDCONF,IM,JM,YDLAP,YDSPEC)
ENDDO

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SPC2MAD',1,ZHOOK_HANDLE)
END SUBROUTINE SPC2MAD
