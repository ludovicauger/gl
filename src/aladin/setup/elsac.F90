SUBROUTINE ELSAC(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDVARBC,KINITMONTH)

!**** *ELSAC* - LAM Initialization
!     Purpose :  Read initial and lateral boundary data
!     -------    to start the integration. Write LBC to the GT3BUF
!                and optionally launch DFI or NNMI on initial data.

!** Interface :
!   ----------
!              *CALL* *ELSAC
!              Explicit arguments :  None
!              -------------------
!              Implicit arguments :  None
!              -------------------
!     Method.
!     ------

!     Externals.
!     ---------

!     Reference.
!     ---------
!     Documentation of ARPEGE/ALADIN

!     Author.
!     ------
!      V. Ducrocq    *CNRM/GMAP*  METEO-FRANCE
!      Original : 92-06-25

!     Modifications.
!     -------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!      K. Yessad (Oct 2011): in-line former ELSIN + cleanings.
!      A. Bogatchev 11-04-2014 phasing cy40, coherence with modidied modules
!                              and renamed namelists and functions
!      B. Bochenek (Oct 2013): cubic interpolation - read 3 LBC
!      R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
!      B. Bochenek (Apr 2015): Phasing: move some variables.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      P. Marguinaud: June 2016; Read LBC files on restart
!     ----------------------------------------------------------------------

USE TYPE_MODEL   , ONLY : MODEL
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NCONF    ,LOBSC1   ,LSCREEN
USE YOMLUN   , ONLY : NULOUT  
USE YOMINI   , ONLY : LDFI     
USE YEMLBC_INIT,ONLY : LEREADINI, LRFIRST
USE YOMSP_PTRS, ONLY : MSPTR_SP
USE VARBC_CLASS, ONLY : CLASS_VARBC
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), ALLOCATE_SPEC, &
                              & DEALLOCATE_SPEC, SPECTRAL_FIELD

!     ----------------------------------------------------------------------

IMPLICIT NONE


TYPE(GEOMETRY),           INTENT(INOUT) :: YDGEOMETRY
TYPE(FIELDS),             INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ),              INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL),              INTENT(INOUT) :: YDMODEL
TYPE(CLASS_VARBC),        INTENT(INOUT) :: YDVARBC
INTEGER(KIND=JPIM),       INTENT(IN),    OPTIONAL :: KINITMONTH

TYPE(SPECTRAL_FIELD):: ZSPA7

LOGICAL :: LLCOPY_3_TO_7, LLREAD_INITIAL_DATA

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ----------------------------------------------------------------------

#include "dfi.intfb.h"
#include "sueinif.intfb.h"
#include "upspec.intfb.h"
#include "elsac_rdbc.intfb.h"

LOGICAL :: LLSLOW

IF (LHOOK) CALL DR_HOOK('ELSAC',0,ZHOOK_HANDLE)

LLSLOW = ((NCONF == 501).AND.(.NOT.LEREADINI)) .OR. (&
       & LOBSC1 .AND. .NOT. LSCREEN) .OR.&
       & LDFI .OR. LRFIRST 

IF (LLSLOW) THEN
  CALL ELSAC_SLOW
ELSE
  CALL ELSAC_FAST
ENDIF

IF (LHOOK) CALL DR_HOOK('ELSAC',1,ZHOOK_HANDLE)

CONTAINS

SUBROUTINE ELSAC_FAST
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

USE ERLBC_MOD, ONLY : ERLBC_CTX, ERLBC_SAVE_CTX, ERLBC_LOAD_CTX

TYPE (ERLBC_CTX) :: YLCTX

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('ELSAC:ELSAC_FAST',0,ZHOOK_HANDLE)

CALL SUEINIF(YDGEOMETRY,YDFIELDS%YRGFL,YDFIELDS%YRSURF,YDMODEL,1,.TRUE.,YDFIELDS%YRSPEC,YDFIELDS%YRCFU,YDFIELDS%YRXFU, &
   & YDMCUF=YDFIELDS%YMCUF,KINITMONTH=KINITMONTH)

CALL ERLBC_SAVE_CTX(YDGEOMETRY,YDFIELDS%YRGFL,YDMODEL%YRML_GCONF,YDFIELDS%YRSPEC,YLCTX)

! Avoid reading first coupling file (same as initial conditions file)

CALL ELSAC_RDBC(.TRUE.,YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDVARBC,0)

CALL ERLBC_LOAD_CTX(YDGEOMETRY,YDFIELDS%YRGFL,YDMODEL%YRML_GCONF%YGFL,YDFIELDS%YRSPEC,YLCTX)

IF (LHOOK) CALL DR_HOOK('ELSAC:ELSAC_FAST',1,ZHOOK_HANDLE)

END SUBROUTINE ELSAC_FAST

SUBROUTINE ELSAC_SLOW
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ----------------------------------------------------------------------
!*    1. Save coupling values needed for classical temporal loop
!    -------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ELSAC:ELSAC_SLOW',0,ZHOOK_HANDLE)
!     ----------------------------------------------------------------------

LLCOPY_3_TO_7=.FALSE.
IF ((NCONF == 501).AND.(.NOT.LEREADINI)) THEN
  CALL ALLOCATE_SPEC(ZSPA7,YDFIELDS%YRSPEC)
  ZSPA7 = YDFIELDS%YRSPEC
  LLCOPY_3_TO_7=.TRUE.
ENDIF

CALL ELSAC_RDBC(.FALSE.,YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDVARBC,0)

!----------------------------------------------------------------------
!*    4. Initial state :
!    -------------------

LLREAD_INITIAL_DATA=(NCONF /= 501).OR.LEREADINI

! * read initial conditions:
IF (LLREAD_INITIAL_DATA) THEN
  CALL SUEINIF(YDGEOMETRY,YDFIELDS%YRGFL,YDFIELDS%YRSURF,YDMODEL,1,.TRUE.,YDFIELDS%YRSPEC,YDFIELDS%YRCFU,YDFIELDS%YRXFU, &
   & YDMCUF=YDFIELDS%YMCUF,KINITMONTH=KINITMONTH)
  IF (NCONF == 501) LEREADINI=.FALSE.
ENDIF
IF (LOBSC1 .AND. .NOT. LSCREEN) CALL UPSPEC(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL)


!*         4.2 Initialisation of initial conditions (DFI):

IF (LDFI) CALL DFI(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDVARBC)

!----------------------------------------------------------------------
!*    5. Restore coupling values needed for classical temporal loop
!    -----------------------------------------------------------

IF ((NCONF == 501).AND.LLCOPY_3_TO_7) THEN
  YDFIELDS%YRSPEC = ZSPA7
  CALL DEALLOCATE_SPEC(ZSPA7)
ENDIF


!     ----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ELSAC:ELSAC_SLOW',1,ZHOOK_HANDLE)

END SUBROUTINE ELSAC_SLOW

END SUBROUTINE ELSAC

