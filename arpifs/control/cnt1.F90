SUBROUTINE CNT1(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,YDVARBC,YDTCV,YDODB,YDFPOS)

!**** *CNT1*  - Controls integration job at level 1.

!     Purpose.
!     --------
!           Controls the integration job at level 1.

!**   Interface.
!     ----------
!        *CALL* *CNT1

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
!        SU1YOM  - initialize level 1 commons
!        SUOBS   - initialize obs processing
!        CNT2    - control integration job at level 2
!        SCREEN  - observation screening
!        SACMAC1 - save CMA files and evaluate cost function 
!        PERTOBS - perturb observations

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-10-15

!     Modifications.
!     --------------
!      R. El Khatib: 02-11-12  Pruning LREFFP
!      D. Dee     : 04-03-03  Variational bias correction
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-Dec-2003 CY28R1 Cleaning
!      M.Fisher : 21-10-04  Perturb observations
!      P.Burton :  29-09-04 P.Burton LVARBC cleanup
!      Dick Dee : 01-03-08  New VarBC setup
!      Y.Tremolet    17-Nov-2008 Jc-DFI diagnostics in outer loop
!      R. El Khatib: 09-08-28  Disable call to  deallocate subroutines  when NFPCT0>0  
!      R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
!      A. Geer      27-Jul-2015   VarBC is now an object, for OOPS
!      A. Geer      11-Feb-2016 Supergom object for model<->observation space interpolation
!      P. Lean      16-Aug-2016 ODB is now an object, for OOPS
!      P. Lean      22-Mar-2017 Jo-table is now an object, for OOPS
!     ------------------------------------------------------------------

USE TYPE_MODEL    , ONLY : MODEL
USE GEOMETRY_MOD  , ONLY : GEOMETRY
USE FIELDS_MOD    , ONLY : FIELDS
USE MTRAJ_MOD     , ONLY : MTRAJ
USE PARKIND1      , ONLY : JPRB
USE YOMHOOK       , ONLY : LHOOK,   DR_HOOK
USE JO_TABLE_MOD  , ONLY : JO_TABLE
USE YOMCT0        , ONLY : LOBS, LOBSC1, LSCREEN, L_SCREEN_CALL
USE YOMVAR        , ONLY : LVARBC, LJCDFI
USE YOMDIMO       , ONLY : NOBTOT, NACTIM, NOBPROF, NOBPROFG
USE YOMSCC        , ONLY : LPERTURB
USE YOMLUN        , ONLY : NULOUT
USE VARBC_CLASS   , ONLY : CLASS_VARBC
USE TOVSCV_MOD    , ONLY : TOVSCV
USE SUPERGOM_CLASS, ONLY : CLASS_SUPERGOM
USE YOMVRTL       , ONLY : LOBSTL
USE YOMLOCS       , ONLY : TOBSLOCS,OBSLOCS_CREATE,OBSLOCS_DESTROY
USE DBASE_MOD     , ONLY : DBASE
USE FULLPOS       , ONLY : TFPOS

IMPLICIT NONE

TYPE(GEOMETRY)   ,INTENT(INOUT) :: YDGEOMETRY !! INOUT needed for call to CNT2
TYPE(FIELDS)     ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)      ,INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)      ,INTENT(INOUT) :: YDMODEL
TYPE(JO_TABLE)   ,INTENT(INOUT) :: YDJOT
TYPE(CLASS_VARBC),INTENT(INOUT) :: YDVARBC
TYPE(TOVSCV)     ,INTENT(IN)    :: YDTCV
CLASS(DBASE)     ,INTENT(INOUT) :: YDODB
TYPE(TFPOS)      ,INTENT(IN), OPTIONAL :: YDFPOS

TYPE(CLASS_SUPERGOM) :: YGOM
TYPE(CLASS_SUPERGOM) :: YGOM5
TYPE(TOBSLOCS) :: YOBSLOCS

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "cnt2.intfb.h"
#include "dealxmo.intfb.h"
#include "atlas_deallo.intfb.h"
#include "pertobs.intfb.h"
#include "sacmac1.intfb.h"
#include "screen.intfb.h"
#include "su1yom.intfb.h"
#include "suobs.intfb.h"
#include "suobs_legacy.intfb.h"
#include "suobsb.intfb.h"
#include "sualldfi.intfb.h"
#include "suprepjcdfi.intfb.h"
#include "evjcdfi.intfb.h"

!      -----------------------------------------------------------------

!*       1.    Initialize YOMCT1.
!              ------------------

IF (LHOOK) CALL DR_HOOK('CNT1',0,ZHOOK_HANDLE)
CALL SU1YOM(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,YDVARBC)
!      -----------------------------------------------------------------
!*       2.    set up observations (LOBSC1)
!              ----------------------------

IF (LOBSC1 .AND. LOBS) THEN
  CALL SUOBS(YDGEOMETRY,YDODB,YDJOT)
  CALL SUOBS_LEGACY(YDGEOMETRY,YDMODEL%YRML_PHY_EC%YREPHY,YDMODEL%YRML_PHY_AER%YREAERLID,YDMODEL%YRML_GCONF,YDMODEL%YRML_PHY_MF%YRPHY2, &
 & YDODB)

  CALL OBSLOCS_CREATE(YOBSLOCS,YDGEOMETRY,NACTIM,NOBPROF,NOBPROFG,NOBTOT)

  ! Make the GOM arrays (model-to-observation space interpolation)
  IF (LECFIO) THEN
    IF (.NOT.LOBSTL) THEN
      CALL YGOM5%CREATE(YDGEOMETRY,YDMODEL,YOBSLOCS,.FALSE.)
    ELSE
      CALL YGOM5%CREATE(YDGEOMETRY,YDMODEL,YOBSLOCS,.FALSE.)
      CALL YGOM%CREATE(YDGEOMETRY,YDMODEL,YOBSLOCS,.TRUE.)
    ENDIF
  ENDIF

  CALL SUOBSB(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL%YRML_GCONF%YRRIP,YDVARBC)

ENDIF

IF (LJCDFI) THEN
  CALL SUPREPJCDFI(YDGEOMETRY,YDMODEL%YRML_GCONF,YDMODEL%YRML_DYN%YRDYN,NULOUT)
  CALL SUALLDFI(YDGEOMETRY,YDMODEL%YRML_GCONF%YRDIMF,NULOUT)
ENDIF

!      -----------------------------------------------------------------
!*       2.5   set up VarBC (LOBSC1)
!              ---------------------

IF(LOBSC1 .AND. LVARBC) THEN
  CALL YDVARBC%SETUP_TRAJ()
ENDIF

!      -----------------------------------------------------------------

!*       3.    Call level 2 control routine.
!              -----------------------------

CALL CNT2(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,YDVARBC,YDTCV,YGOM5,YDODB,YDFPOS=YDFPOS)
CALL DEALXMO(YDFIELDS%YRGFL,YDFIELDS%YRGMV)

! Free as much memory as possible
IF (LSCREEN) THEN
  CALL ATLAS_DEALLO()
ENDIF

!      -----------------------------------------------------------------
!*       3.5   perturb observations (LOBSC1)
!              ----------------------------

IF (LOBSC1 .AND. LPERTURB) THEN
  CALL PERTOBS(YDMODEL%YRML_GCONF%YRRIP,YDODB,YDGEOMETRY)
ENDIF

!      -----------------------------------------------------------------

!*       4.    Observation screening (LSCREEN)
!              -------------------------------

IF (LSCREEN.AND.L_SCREEN_CALL) THEN
  CALL GSTATS(45,0)
  CALL SCREEN(YDMODEL,YDODB,YGOM5,YDJOT)
  CALL GSTATS(45,1)
ENDIF

!      -----------------------------------------------------------------

!*       5.    Save VarBC information for cycling
!              ----------------------------------

IF (LOBS .AND. LVARBC) CALL YDVARBC%FINALISE_TRAJ()

!      -----------------------------------------------------------------

!*       6.    save CMA files and evaluate cost function (LOBSC1)
!              --------------------------------------------------

IF(LSCREEN.OR.LOBSC1) CALL GSTATS(46,0)

IF (LJCDFI) CALL EVJCDFI(YDGEOMETRY,YDMODEL%YRML_GCONF%YRDIMF,YDMODEL%YRML_DYN%YRDYN,NULOUT,.TRUE.)

IF (LOBSC1) THEN
  CALL SACMAC1(YDMODEL%YRML_GCONF%YRDIMF,YDODB,YDGEOMETRY,YDVARBC%AFJPCOST,YDJOT)
ENDIF

IF (LOBSC1 .AND. LOBS) CALL OBSLOCS_DESTROY(YOBSLOCS)

IF(LSCREEN.OR.LOBSC1) CALL GSTATS(46,1)

!      -----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CNT1',1,ZHOOK_HANDLE)
END SUBROUTINE CNT1
