SUBROUTINE SUVERTDLR(YDDIMV)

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
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
! End Modifications
!-------------------------------------------------------------------------------

USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMVERT  , ONLY : YRVAB
USE YOMSTADLR, ONLY : YRSTADLR

!-------------------------------------------------------------------------------

IMPLICIT NONE

TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
INTEGER(KIND=JPIM) :: JLEV
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "suvert.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUVERTDLR',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG)
!     ------------------------------------------------------------------

!*         1. RECOMPUTE VAH, VALH, VBH
!          ---------------------------

! File values are replaced by model ones.

DO JLEV=1,NFLEVG
  YRVAB%VAH(JLEV)=YRVAB%VAH(JLEV)*YRSTADLR%STPRESIMH(JLEV)/YRSTADLR%STPREHYDH(JLEV)
  YRVAB%VALH(JLEV)=YRVAB%VAH(JLEV)/YRSTADLR%STPRESIMH(NFLEVG)
  YRVAB%VBH(JLEV)=YRVAB%VBH(JLEV)*YRSTADLR%STPRESIMH(JLEV)*YRSTADLR%STPREHYDH(NFLEVG)&
   & /(YRSTADLR%STPREHYDH(JLEV)*YRSTADLR%STPRESIMH(NFLEVG))
ENDDO

!     ------------------------------------------------------------------

!*            2. RESET UP VERTICAL SYSTEM.
!             ----------------------------

CALL SUVERT(YDDIMV)

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUVERTDLR',1,ZHOOK_HANDLE)
END SUBROUTINE SUVERTDLR
