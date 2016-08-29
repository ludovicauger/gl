SUBROUTINE SUVERTDLR(YDGEOMETRY)

!**** *SUVERTDLR*  - Routine to initialize vertical coordinate

!     Purpose.
!     --------
!      Initialize the hybrid-cordinate system of the model.
!      Complementary calculations for LRWSDLR=T:
!      convert file A and B into model A and B
!      redo necessary computations to take account of model A and B

!**   Interface.
!     ----------

!     *CALL* SUVERTDLR

!     Explicit arguments :
!     --------------------
!      None

!     Implicit arguments :
!     --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!      ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      K. Yessad (May 2011) after SUVERT

!     Modifications.
!     --------------
!      K. Yessad (Apr 2012): re-use SUVERT
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
! End Modifications
!-------------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK

!-------------------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
INTEGER(KIND=JPIM) :: JLEV
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "suvert.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUVERTDLR',0,ZHOOK_HANDLE)
ASSOCIATE(YDVAB=>YDGEOMETRY%YRVAB,YDVETA=>YDGEOMETRY%YRVETA,YDVFE=>YDGEOMETRY%YRVFE,YDSTA=>YDGEOMETRY%YRSTA, &
 & YDSTADLR=>YDGEOMETRY%YRSTADLR, &
 & YDLAP=>YDGEOMETRY%YRLAP,YDCSGLEG=>YDGEOMETRY%YRCSGLEG,YDVSPLIP=>YDGEOMETRY%YRVSPLIP,YDVSLETA=>YDGEOMETRY%YRVSLETA, &
 & YDHSLMER=>YDGEOMETRY%YRHSLMER, &
 & YDCSGEOM=>YDGEOMETRY%YRCSGEOM,YDCSGEOM_NB=>YDGEOMETRY%YRCSGEOM_NB,YDGSGEOM=>YDGEOMETRY%YRGSGEOM, &
 & YDGSGEOM_NB=>YDGEOMETRY%YRGSGEOM_NB, YDSPGEOM=>YDGEOMETRY%YSPGEOM)
ASSOCIATE(NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG, &
  & YDDIMV=>YDGEOMETRY%YRDIMV)
!*         1. RECOMPUTE VAH, VALH, VBH
!          ---------------------------

! File values are replaced by model ones.

DO JLEV=1,NFLEVG
  YDVAB%VAH(JLEV)=YDVAB%VAH(JLEV)*YDSTADLR%STPRESIMH(JLEV)/YDSTADLR%STPREHYDH(JLEV)
  YDVAB%VALH(JLEV)=YDVAB%VAH(JLEV)/YDSTADLR%STPRESIMH(NFLEVG)
  YDVAB%VBH(JLEV)=YDVAB%VBH(JLEV)*YDSTADLR%STPRESIMH(JLEV)*YDSTADLR%STPREHYDH(NFLEVG)&
   & /(YDSTADLR%STPREHYDH(JLEV)*YDSTADLR%STPRESIMH(NFLEVG))
ENDDO

!     ------------------------------------------------------------------

!*            2. RESET UP VERTICAL SYSTEM.
!             ----------------------------

CALL SUVERT(YDGEOMETRY)

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUVERTDLR',1,ZHOOK_HANDLE)
END SUBROUTINE SUVERTDLR
