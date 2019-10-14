SUBROUTINE CNT3AD(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,YDVARBC,YDTCV5,YDGOM,YDTCV,YDGOM5,YDODB)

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
!      A. Geer       27 Jul 2015 More OOPS cleaning: VARBC by argument

!     ------------------------------------------------------------------

<<<<<<< HEAD
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NCONF, LSLAG, LTWOTL,  LELAM
USE YOMVAR   , ONLY : LJC
USE YOMLCZ   , ONLY : LFORCE, YSPFORCE
USE YOEPHY   , ONLY : YREPHY
USE YOEPHLI  , ONLY : YREPHLI
USE TESTVAR_MIX  , ONLY : LTESTADJM
USE GFL_SUBS_MOD , ONLY : DEACT_CLOUD_GFL
USE GMV_SUBS_MOD , ONLY : SETUP_GMV
USE VARBC_CLASS, ONLY: CLASS_VARBC
=======
USE TYPE_MODEL    , ONLY : MODEL
USE GEOMETRY_MOD  , ONLY : GEOMETRY
USE FIELDS_MOD    , ONLY : FIELDS
USE MTRAJ_MOD     , ONLY : MTRAJ
USE PARKIND1      , ONLY : JPRB
USE YOMHOOK       , ONLY : LHOOK,   DR_HOOK
USE YOMLUN        , ONLY : NULOUT
USE JO_TABLE_MOD  , ONLY : JO_TABLE
USE YOMCT0        , ONLY : NCONF, LSLAG, LTWOTL
USE YOMVAR        , ONLY : LJC
USE YOMLCZ        , ONLY : LFORCE, YSPFORCE
USE TESTVAR_MIX   , ONLY : LTESTADJM
USE GFL_SUBS_MOD  , ONLY : DEACT_CLOUD_GFL
USE GMV_SUBS_MOD  , ONLY : SETUP_GMV
USE VARBC_CLASS   , ONLY : CLASS_VARBC
USE TOVSCV_MOD    , ONLY : TOVSCV
USE SUPERGOM_CLASS, ONLY : CLASS_SUPERGOM
USE DBASE_MOD     , ONLY : DBASE
>>>>>>> mf-CY46T1_bf.02

IMPLICIT NONE

TYPE(GEOMETRY)      , INTENT(INOUT) :: YDGEOMETRY  !! INOUT needed for call to CNT4AD
TYPE(FIELDS)        , INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)         , INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)          ,INTENT(INOUT) :: YDMODEL
TYPE(JO_TABLE)      , INTENT(INOUT), OPTIONAL :: YDJOT
TYPE(CLASS_VARBC)   , INTENT(INOUT), OPTIONAL :: YDVARBC
TYPE(TOVSCV)        , INTENT(IN)   , OPTIONAL :: YDTCV5
TYPE(CLASS_SUPERGOM), INTENT(INOUT), OPTIONAL :: YDGOM
TYPE(TOVSCV)        , INTENT(INOUT), OPTIONAL :: YDTCV
TYPE(CLASS_SUPERGOM), INTENT(IN)   , OPTIONAL :: YDGOM5
CLASS(DBASE)        , INTENT(INOUT), OPTIONAL :: YDODB

LOGICAL :: LLSLAG, LLTWOTL
LOGICAL :: LLPHYLIN
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cain.intfb.h"
#include "cdsta.intfb.h"
#include "cnt4ad.intfb.h"
#include "cosjc.intfb.h"
#include "su3yom.intfb.h"
#include "lcnorad.intfb.h"
#include "spnorm.intfb.h"
#include "gpnorm_gfl.intfb.h"

!      -----------------------------------------------------------

!*       1.    Initialize LEVEL 3 COMMONS, check and start.
!              --------------------------------------------

IF (LHOOK) CALL DR_HOOK('CNT3AD',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, &
  & YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, &
  & YDMP=>YDGEOMETRY%YRMP, YDEPHY=>YDMODEL%YRML_PHY_EC%YREPHY,YDEPHLI=>YDMODEL%YRML_PHY_SLIN%YREPHLI)

ASSOCIATE(LPHYLIN=>YDEPHLI%LPHYLIN, &
 & LEPHYS=>YDEPHY%LEPHYS)
WRITE(UNIT=NULOUT,FMT='('' START CNT3AD'')')
CALL SU3YOM
IF (LEPHYS) THEN
  CALL DEACT_CLOUD_GFL(YDDIMV,YDMODEL)
ENDIF

!IF (YGFL%NUMGPFLDS>0) &
! & CALL ABOR1('ERROR CNT3AD - upper air GP fields not yet supported by AD model')  

IF (.NOT.LTESTADJM) CALL CDSTA(YDGEOMETRY,YDMTRAJ,YDGFL,YDMODEL%YRML_GCONF,YDFIELDS%YRSPEC,YDVARBC,YDTCV)
LLPHYLIN=LPHYLIN
LPHYLIN=.TRUE.
!      -----------------------------------------------------------

!*       5.    ADJOINT INTEGRATION.
!              --------------------

CALL CNT4AD(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,YDVARBC,YDTCV5,YDGOM,YDTCV,YDGOM5,YDODB)

!      -----------------------------------------------------------

!*       4.    FILTERING
!              ---------

!*       4.4   Forcing.
!              ---------------

IF(LFORCE) THEN
  CALL CAIN(YDGEOMETRY,YDFIELDS,YDMODEL%YRML_GCONF,YSPFORCE,YDVARBC)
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
    CALL SETUP_GMV(YDGEOMETRY,YDFIELDS%YRGMV,YDEPHY,YDMODEL%YRML_GCONF%YRDIMF,YDMODEL%YRML_PHY_MF%YRPHY)

    CALL COSJC(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL)

!   Reset
    LSLAG  =LLSLAG
    LTWOTL =LLTWOTL
    CALL SETUP_GMV(YDGEOMETRY,YDFIELDS%YRGMV,YDEPHY,YDMODEL%YRML_GCONF%YRDIMF,YDMODEL%YRML_PHY_MF%YRPHY)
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
