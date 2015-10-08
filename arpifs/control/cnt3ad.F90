SUBROUTINE CNT3AD(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)

!**** *CNT3AD*  - LEVEL 3 CONTROL ROUTINE OF THE ADJOINT MODEL

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *CNT3AD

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
!      Called by SU3YOM, CDSTA, CNT4AD, COSJG, SPNORM, FLTRGAD,
!                COSJC.
!      Called by TESADJ, ...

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
!      G. Radnoti:   12-08-2004: fix Eulerian COSJC
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      A. Geer       27 Jul 2015 More OOPS cleaning: VARBC by argument
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NCONF, LSLAG, LTWOTL
USE YOMVAR   , ONLY : LJC
USE YOMLCZ   , ONLY : LFORCE, YSPFORCE
USE YOEPHY   , ONLY : YREPHY
USE YOEPHLI  , ONLY : YREPHLI
USE TESTVAR_MIX  , ONLY : LTESTADJM
USE GFL_SUBS_MOD , ONLY : DEACT_CLOUD_GFL
USE GMV_SUBS_MOD , ONLY : SETUP_GMV
USE VARBC_CLASS, ONLY: CLASS_VARBC

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)   :: YDGEOMETRY
TYPE(FIELDS), INTENT(INOUT)  :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)   :: YDMTRAJ
TYPE(CLASS_VARBC), INTENT(INOUT) :: YDVARBC
LOGICAL :: LLSLAG, LLTWOTL
LOGICAL :: LLPHYLIN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cain.intfb.h"
#include "cdsta.intfb.h"
#include "cnt4ad.intfb.h"
#include "cosjc.intfb.h"
#include "su3yom.intfb.h"

!      -----------------------------------------------------------

!*       1.    Initialize LEVEL 3 COMMONS, check and start.
!              --------------------------------------------

IF (LHOOK) CALL DR_HOOK('CNT3AD',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, &
  & YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(LPHYLIN=>YREPHLI%LPHYLIN, &
 & LEPHYS=>YREPHY%LEPHYS)
WRITE(UNIT=NULOUT,FMT='('' START CNT3AD'')')
CALL SU3YOM
IF (LEPHYS) THEN
  CALL DEACT_CLOUD_GFL(YDDIMV)
ENDIF

!IF (YGFL%NUMGPFLDS>0) &
! & CALL ABOR1('ERROR CNT3AD - upper air GP fields not yet supported by AD model')  

IF (.NOT.LTESTADJM) CALL CDSTA(YDGEOMETRY,YDMTRAJ,YDGFL,YDVARBC)
LLPHYLIN=LPHYLIN
LPHYLIN=.TRUE.
!      -----------------------------------------------------------

!*       5.    ADJOINT INTEGRATION.
!              --------------------

CALL CNT4AD(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)

!      -----------------------------------------------------------

!*       4.    FILTERING
!              ---------

!*       4.4   Forcing.
!              ---------------

IF(LFORCE) THEN
  CALL CAIN(YDGEOMETRY,YDGFL,YSPFORCE,YDVARBC)
ENDIF

!*       4.3   Jc COMPUTATION.
!              ---------------

IF (NCONF == 131) THEN
  IF (LJC) THEN

!   Force eulerian
    LLSLAG =LSLAG
    LLTWOTL=LTWOTL

    LSLAG  =.FALSE.
    LTWOTL =.FALSE.
    CALL SETUP_GMV(YDGEOMETRY,YDFIELDS%YRGMV)

    CALL COSJC(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDVARBC)

!   Reset
    LSLAG  =LLSLAG
    LTWOTL =LLTWOTL
    CALL SETUP_GMV(YDGEOMETRY,YDFIELDS%YRGMV)
  ENDIF
ENDIF

!*       4.2   HOUGH FILTERING OF INCREMENTS
!              -----------------------------

!        moved up to SIM4D.

!      -----------------------------------------------------------

LPHYLIN=LLPHYLIN
WRITE(UNIT=NULOUT,FMT='('' END CNT3AD'')')
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CNT3AD',1,ZHOOK_HANDLE)

END SUBROUTINE CNT3AD
