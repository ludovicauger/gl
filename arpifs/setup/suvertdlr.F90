SUBROUTINE SUVERTDLR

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
! End Modifications
!-------------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG
USE YOMGEM   , ONLY : YRVAB    ,YRVETA
USE EINT_MOD , ONLY : YRVSLETA
USE YOMCVER  , ONLY : LVERTFE
USE YOMDYNA  , ONLY : LVSPLIP  ,LGWADV   ,LSLHD    ,LSLHDQUAD,SLHDEPSV
USE YOMSTADLR, ONLY : STPREHYDH,STPRESIMH

!-------------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: JLEV
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "suvert.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUVERTDLR',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*         1. RECOMPUTE VAH, VALH, VBH
!          ---------------------------

! File values are replaced by model ones.

DO JLEV=1,NFLEVG
  YRVAB%VAH(JLEV)=YRVAB%VAH(JLEV)*STPRESIMH(JLEV)/STPREHYDH(JLEV)
  YRVAB%VALH(JLEV)=YRVAB%VAH(JLEV)/STPRESIMH(NFLEVG)
  YRVAB%VBH(JLEV)=YRVAB%VBH(JLEV)*STPRESIMH(JLEV)*STPREHYDH(NFLEVG) &
   & /(STPREHYDH(JLEV)*STPRESIMH(NFLEVG))
ENDDO

!     ------------------------------------------------------------------

!*            2. RESET UP VERTICAL SYSTEM.
!             ----------------------------

CALL SUVERT(.FALSE.)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUVERTDLR',1,ZHOOK_HANDLE)
END SUBROUTINE SUVERTDLR
