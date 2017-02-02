MODULE OBS_SPACE_MOD

    USE GEOMETRY_MOD,   ONLY : GEOMETRY
    USE PARKIND1,       ONLY : JPRB, JPIM
    USE YOMHOOK,        ONLY : LHOOK, DR_HOOK
    USE YOMCT0,         ONLY : LECMWF, LCANARI, LOBS, LSIMOB, NCONF
    USE YOMLUN,         ONLY : NULERR, NULOUT
    USE OBSOP_SETS,     ONLY : CLASS_OBSOP_SETS
    USE DBASE_MOD,      ONLY : DBASE
    USE YOMDIMO,        ONLY : NOBTOT, NOBPROF, NOBPROFG, NACTIM

IMPLICIT NONE

! ------------------------------------------------------------------------------

    TYPE OBS_SPACE
        CLASS(DBASE),ALLOCATABLE  :: ODB
        INTEGER(KIND=JPIM)        :: NOBTOT
        INTEGER(KIND=JPIM)        :: NOBPROF
        INTEGER(KIND=JPIM)        :: NOBPROFG
        INTEGER(KIND=JPIM)        :: NWINLEN
        INTEGER(KIND=JPIM)        :: NACTIM
    CONTAINS
        PROCEDURE                 :: SETUP
    END TYPE OBS_SPACE

! ------------------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------------------

SUBROUTINE SETUP(THIS, YDGEOM, KWINLEN)

USE YOMDB, ONLY : JPMAXSIMDB, NHANDLEDB, COPENDB
USE ODB1_DBASE_MOD, ONLY : ODB1_DBASE
IMPLICIT NONE

CLASS(OBS_SPACE), INTENT(INOUT) :: THIS
TYPE(GEOMETRY),   INTENT(IN)    :: YDGEOM
INTEGER(KIND=JPIM), INTENT(IN)  :: KWINLEN

REAL(KIND=JPRB)    :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: IHANDLE, IRC, IREQ_INDEX, IX
CHARACTER(LEN=20)  :: CL_DBNAME

#include "sudimo.intfb.h"
#include "suoaf.intfb.h"
#include "sualobs.intfb.h"
#include "suobs.intfb.h"
#include "surinc.intfb.h"
#include "getactivedb.h"

IF (LHOOK) CALL DR_HOOK('OBS_SPACE%SETUP',0,ZHOOK_HANDLE)

    NCONF=131
    LCANARI=.FALSE.
    LOBS=.TRUE.
    LSIMOB=.FALSE.
    ALLOCATE(ODB1_DBASE :: THIS%ODB)
    CALL SUDIMO(YDGEOM,NULOUT,THIS%ODB)
    CALL SUOAF
    CALL SUALOBS
    CALL SURINC
    CALL SUOBS(YDGEOM,THIS%ODB)
    write(0,*)'NOBTOT',NOBTOT,NOBPROF,NOBPROFG
    THIS%NOBTOT=NOBTOT
    THIS%NOBPROF=NOBPROF
    THIS%NOBPROFG=NOBPROFG
    THIS%NWINLEN = KWINLEN
    THIS%NACTIM = NACTIM  ! Set in OBADAT, itself called from SUDIMO above

IF (LHOOK) CALL DR_HOOK('OBS_SPACE%SETUP',1,ZHOOK_HANDLE)
END SUBROUTINE SETUP
    
! ------------------------------------------------------------------------------

END MODULE OBS_SPACE_MOD
