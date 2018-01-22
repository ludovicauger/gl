SUBROUTINE SU1YOM(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,YDVARBC,YDTCV,YDTCV_BGC)

!**** *SU1YOM*  - Initialize level 1 commons and some higher

!     Purpose.
!     --------
!           Initialize level 1 commons
!            and some higher level commons.
!**   Interface.
!     ----------
!        *CALL* *SU1YOM

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :   Common YOMCT1
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        SUSPEC   -
!        SUVAZX   - INITIALSE CONTROL VARIABLE
!        SUCNTVVA - INITIALSE CONTROL VARIABLE
!        SUCOS    - INITIALISE COST FUNCTION (SIMULATED OBS.)
!        ABORT

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-10-15

!     Modifications.
!     --------------
!      P.Smolikova 02-09-30 -  Interface to SUSPEC for d4 in NH
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!      M.Hamrud      01-Dec-2005 Generalized IO scheme
!      K.Yessad  : June 2006   Possibility to read purely gp ARPEGE files
!      R. El Khatib  26-Nov-2008  Cleaning
!      A. Alias : 07-Aug-2009 N1SFXHIS added
!      K. Yessad (Jan 2010): remove useless variables.
!        R. El Khatib  09-Aug-2011 LWRSPEC
!      M. Fisher 15-Feb-2013 Introduce CVA_STRUCT
!      K. Yessad (July 2014): Move some variables.
!      R. El Khatib  02-Apr-2015 SUCT1
!      A. Geer      27-Jul-2015   VarBC is now an object passed by argument, for OOPS
!      O. Marsden   Aug 2016  Removed use of SPA3
!     ------------------------------------------------------------------

USE TYPE_MODEL   , ONLY : MODEL
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMMP0   , ONLY : NPRINTLEV
USE JO_TABLE_MOD , ONLY : JO_TABLE
USE YOMCT0   , ONLY : NCONF, LSIMOB, LARPEGEF_RDGP_INIT
USE YOMVRTLX , ONLY : L801TL
USE YOMCVA   , ONLY : CVA_STRUCT
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)
USE VARBC_CLASS, ONLY : CLASS_VARBC
USE TOVSCV_MOD,ONLY : TOVSCV
USE TOVSCV_BGC_MOD,ONLY : TOVSCV_BGC
USE YOMJG, ONLY : JB_STRUCT

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY),    INTENT(INOUT) :: YDGEOMETRY
TYPE(FIELDS),      INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ),       INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)       ,INTENT(INOUT) :: YDMODEL
TYPE(JO_TABLE),    INTENT(INOUT) :: YDJOT
TYPE(CLASS_VARBC), INTENT(INOUT) :: YDVARBC
TYPE(TOVSCV),OPTIONAL    ,INTENT(INOUT) :: YDTCV
TYPE(TOVSCV_BGC),OPTIONAL,INTENT(IN)    :: YDTCV_BGC

INTEGER(KIND=JPIM) :: ICONF

LOGICAL :: LLINOR, LLSPOR
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "suct1.intfb.h"
#include "sucos.intfb.h"
#include "sugridf.intfb.h"
#include "sugridu.intfb.h"
#include "suinif.intfb.h"
#include "suspec.intfb.h"
#include "suvazx.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SU1YOM',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL=>YDFIELDS%YRGFL, &
 & YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, &
 & YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, &
 & YGFL=>YDMODEL%YRML_GCONF%YGFL)

ASSOCIATE(NUMGPFLDS=>YGFL%NUMGPFLDS)
!     ------------------------------------------------------------------

!*       1.    Initialize control variable (first step of the descent)
!              -------------------------------------------------------

ICONF=NCONF/100
IF (ANY(SPREAD(ICONF,1,5) == (/1,4,5,6,8/))) THEN

  IF (.NOT.LSIMOB) THEN  ! REAL observations

    IF (NCONF/=131) THEN
      ! ky: for the time being LDRDGRIDSP is let to F in this call to SUINIF
      !     (not called in conf 1 or 131).
      CALL SUINIF(YDGEOMETRY,YDFIELDS%YRGFL,YDFIELDS%YRSURF,YDFIELDS%YRSPEC,YDFIELDS%YRCFU,YDFIELDS%YRXFU,YDMODEL,0)
      IF (NPRINTLEV >=2) THEN
        WRITE(NULOUT,*) ' SU1YOM: SUINIF(0) called '
        CALL FLUSH(NULOUT)
      ENDIF
      ALLOCATE(CVA_STRUCT)
      CALL SUVAZX(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,CVA_STRUCT,YDVARBC,JB_STRUCT,YDTCV,YDTCV_BGC)
      IF (NPRINTLEV >=2) THEN
        WRITE(NULOUT,*) ' SU1YOM: SUVAZX (case .NOT.LSIMOB) called '
        CALL FLUSH(NULOUT)
      ENDIF
    ELSE
      WRITE(NULOUT,*)'MODEL FIELDS ARE INITIALIZED BY SU1YOM'
      CALL SUINIF(YDGEOMETRY,YDFIELDS%YRGFL,YDFIELDS%YRSURF,YDFIELDS%YRSPEC,YDFIELDS%YRCFU,YDFIELDS%YRXFU,YDMODEL,1, &
 &                LDRDGRIDSP=LARPEGEF_RDGP_INIT)
      IF (NPRINTLEV >=2) THEN
        WRITE(NULOUT,*) ' SU1YOM: SUINIF(1) called '
        CALL FLUSH(NULOUT)
      ENDIF
      ALLOCATE(CVA_STRUCT)
      CALL SUVAZX(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,CVA_STRUCT,YDVARBC,JB_STRUCT,YDTCV,YDTCV_BGC)
    ENDIF

  ELSE
    ALLOCATE(CVA_STRUCT)
    CALL SUVAZX(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,CVA_STRUCT,YDVARBC,JB_STRUCT,YDTCV,YDTCV_BGC)
    IF (NPRINTLEV >=2) THEN
      WRITE(NULOUT,*) ' SU1YOM: SUVAZX (case LSIMOB) called '
      CALL FLUSH(NULOUT)
    ENDIF

    LLINOR=.TRUE.
    IF (.NOT.L801TL) THEN
      CALL SUSPEC(YDGEOMETRY,YDFIELDS%YRGFL,YDMODEL%YRML_GCONF,YDMODEL%YRML_DYN%YRDYN,YDMODEL%YRML_LC%YRELBC0B, &
 &                YDFIELDS%YRSPEC,KFILE=0,LDRDGRIDSP=LARPEGEF_RDGP_INIT,LDINOR=LLINOR,LDSPOR=LLSPOR)
      IF (NPRINTLEV >=2) THEN
        WRITE(NULOUT,*) ' SU1YOM: SUSPEC called '
        CALL FLUSH(NULOUT)
      ENDIF
    ENDIF

    IF(.NOT.LLSPOR) THEN
      CALL SUGRIDF(YDGEOMETRY,YDFIELDS%YRSURF,YDMODEL,0,YDFIELDS%YRSPEC%OROG,LLSPOR)
    ENDIF
    IF( NUMGPFLDS>0 ) THEN
      CALL SUGRIDU(YDGEOMETRY,YDMODEL%YRML_PHY_SLIN%YREPHLI,YDMODEL%YRML_GCONF,YDMODEL%YRML_LC%YRELBC0B, &
 &                 YDFIELDS%YRSPEC,YDFIELDS%YRGFL,0)
    ENDIF
  ENDIF
ENDIF
!     ------------------------------------------------------------------

!*       2.    Initialize YOMCT1.
!              ------------------

CALL SUCT1(YDMODEL%YRML_DIAG%YRLDDH,YDMODEL%YRML_PHY_MF%YRARPHY)

!     ------------------------------------------------------------------

!*       3.    Initialize cost-function.
!              -------------------------

IF(NCONF/100 == 1.OR.NCONF/100 == 7.OR.NCONF/100 == 8)THEN
  CALL SUCOS(YDMP,YDMODEL%YRML_GCONF%YRDIMF,YDJOT)
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SU1YOM',1,ZHOOK_HANDLE)
END SUBROUTINE SU1YOM
