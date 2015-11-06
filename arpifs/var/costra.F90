SUBROUTINE COSTRA(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)

!**** *COSTRA*  - SIMULATED COST FUNCTION

!     Purpose.
!     --------
!     EVALUATE THE COST-FUNCTION AND THE GRADIENT

!**   Interface.
!     ----------
!        *CALL* *COSTRA

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-10-15

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      A. Geer      27-Jul-2015   VarBC is now an object passed by argument, for OOPS
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMF  , ONLY : YRDIMF
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NCONF, LELAM
USE YOMSENS  , ONLY : NJROPT
USE YOM_YGFL , ONLY : YGFL
USE VARBC_CLASS, ONLY : CLASS_VARBC

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)   :: YDGEOMETRY
TYPE(FIELDS), INTENT(INOUT)  :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)   :: YDMTRAJ
TYPE(CLASS_VARBC), INTENT(INOUT) :: YDVARBC

LOGICAL :: LL3DHYD_SPQ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "cosens.intfb.h"
#include "cosjl.intfb.h"
#include "cosjr.intfb.h"
#include "ecosjr.intfb.h"

!      -----------------------------------------------------------
!     ZFSPALT(.,.,.) : CONTRIBUTION FOR THE COST FUNCTION OF EACH SET
!                      OF OBSERVATIONS (BY WAVE NUMBER)

!      --------------------------------------------------------------

!*       1. Select cost-function
!           --------------------

! * LL3DHYD_SPQ=T =>
!   3D primitive equation model, with spectral specific humidity
!   and no other spectral GFL variable.
IF (LHOOK) CALL DR_HOOK('COSTRA',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5,YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, &
 & YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, &
 & YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)

ASSOCIATE(NUMSPFLDS=>YGFL%NUMSPFLDS, YQ=>YGFL%YQ, &
 & LSPT=>YRDIMF%LSPT, NFTHER=>YRDIMF%NFTHER)
LL3DHYD_SPQ=(NFTHER == 1 .AND. LSPT).AND.(NUMSPFLDS == 1 .AND. YQ%LSP)

IF(NCONF == 801.AND.LL3DHYD_SPQ)THEN
  IF(NJROPT == 1)THEN
!           Usual 3D quadratic spectral cost-function
    WRITE(NULOUT,*) ' COSTRA ====       '
    IF (LELAM) THEN
      CALL ECOSJR(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
    ELSE
      CALL COSJR(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
    ENDIF
  ELSEIF(NJROPT == 2)THEN
!         Linear 3D spectral cost-function for sensitivity studies
    WRITE(NULOUT,*) ' COSTRA ==== LINEAR COST-FUNCTION '
    IF (LELAM) THEN
      CALL ABOR1('ECOSJL IS NOT YET CODED FOR ALADIN')
    ELSE
      CALL COSJL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
    ENDIF
  ELSEIF(NJROPT == 3)THEN
!         enstrophy cost-function for sensitivity studies
    WRITE(NULOUT,*) ' COSTRA ==== ENSTROPHY COST-FUNCTION '
    IF (LELAM) THEN
      CALL ABOR1('ECOSENS IS NOT YET CODED FOR ALADIN')
    ELSE
      CALL COSENS(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)
    ENDIF
  ELSE
    CALL ABOR1('ERROR COSTRA - NJROPT CASE NOT IMPLEMENTED')
  ENDIF
ELSE
  CALL ABOR1('ERROR COSTRA - NCONF NOT IMPLEMENTED')
ENDIF

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('COSTRA',1,ZHOOK_HANDLE)
END SUBROUTINE COSTRA
