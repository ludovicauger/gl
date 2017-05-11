SUBROUTINE ERLBC(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,KFILE)

!**** *ERLBC* - Read LBC
!     Purpose :  read lateral boundary data and write them to the
!     -------    compacted file within a time-step (level CNT4)

!** Interface :
!   ----------
!              *CALL* *ERLBC
!              Explicit arguments :   None
!              -------------------
!              Implicit arguments :  None
!              -------------------
!     Method.
!     ------

!     Externals.
!     ---------
!            SUEINIF   : Read  data from Aladin files
!            ELSWA3   : Write lateral boundary compacted file

!     Reference.
!     ---------
!     Documentation of ARPEGE/ALADIN

!     Author.
!     ------
!      R. Bubnova    *CNRM/GMAP/EXT*  METEO-FRANCE
!      Original : 95-02-14

!     Modifications.
!     -------------
!      Modified : 03-05-07  R. Brozkova, upper air data
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      Modified : 07-Sept-2004 Jm Audoin store GFL
!      Modified : 07-Octt-2004 A. Bogatchev rm empty interface block
!      R. El Khatib 03-Jul-2009 Bugfix for vertical distribution
!      K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!      A.Bogatchev 11-04-2013 phasing cy40, coherence with modified modules
!                             and renamed namelists and functions
!      B. Bochenek (Oct 2013): cubic interpolation added
!      P.Marguinaud(Oct 2014): Read coupling files with IO server
!      B. Bochenek (Apr 2015): Phasing: move some variables.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!----------------------------------------------------------------------

USE TYPE_MODEL   , ONLY : MODEL
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE ELBC0A_MOD,ONLY : LCCPL
USE ERLBC_MOD, ONLY : ERLBC_CTX, ERLBC_SAVE_CTX, ERLBC_LOAD_CTX
USE ELBC0B_MOD,ONLY : YRELBC0B
USE YOMCT3   , ONLY : NSTEP

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
TYPE(FIELDS), INTENT(INOUT)      :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)       :: YDMTRAJ
TYPE(MODEL)    ,INTENT(INOUT)    :: YDMODEL
INTEGER (KIND=JPIM), INTENT (IN) :: KFILE
#include "sueinif.intfb.h"
#include "elswa3.intfb.h"

TYPE (ERLBC_CTX) :: YLCTX

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('ERLBC',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5, &
 & YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF, &
 & YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, &
 & YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YDRIP=>YDMODEL%YRML_GCONF%YRRIP)

ASSOCIATE( &
 & NSTOP=>YDRIP%NSTOP)
CALL ERLBC_SAVE_CTX(YDGEOMETRY,YDFIELDS%YRGFL,YDMODEL%YRML_GCONF,YDFIELDS%YRSPEC,YLCTX)

IF ((LCCPL).AND.(NSTEP>=(NSTOP-YRELBC0B%NEFRCL))) THEN
  CALL ELSWA3(YDGEOMETRY,YDMTRAJ,YDGFL,YDGMV,YDMODEL%YRML_DYN%YRDYN,YDMODEL%YRML_DIAG,YDMODEL%YRML_GCONF,0,YDFIELDS%YRSPEC)
ELSE 
  CALL SUEINIF(YDGEOMETRY,YDFIELDS%YRGFL,YDFIELDS%YRSURF,YDMODEL,KFILE,.FALSE.,YDFIELDS%YRSPEC,YDFIELDS%YRCFU,YDFIELDS%YRXFU)
  CALL ELSWA3(YDGEOMETRY,YDMTRAJ,YDGFL,YDGMV,YDMODEL%YRML_DYN%YRDYN,YDMODEL%YRML_DIAG,YDMODEL%YRML_GCONF,0,YDFIELDS%YRSPEC)
ENDIF

CALL ERLBC_LOAD_CTX(YDGEOMETRY,YDFIELDS%YRGFL,YDMODEL%YRML_GCONF%YGFL,YDFIELDS%YRSPEC,YLCTX)

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ERLBC',1,ZHOOK_HANDLE)

END SUBROUTINE ERLBC

