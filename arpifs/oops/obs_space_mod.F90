MODULE OBS_SPACE_MOD

    USE GEOMETRY_MOD,   ONLY : GEOMETRY
    USE PARKIND1,       ONLY : JPRB, JPRD, JPIM
    USE YOMHOOK,        ONLY : LHOOK, DR_HOOK
    USE JO_TABLE_MOD,   ONLY : JO_TABLE
    USE YOMCT0,         ONLY : LECMWF, LCANARI, LOBS, LSIMOB, NCONF
    USE YOMLUN,         ONLY : NULERR, NULOUT
    USE OBSOP_SETS,     ONLY : CLASS_OBSOP_SETS, TYPE_SET_INFO
    USE DBASE_MOD,      ONLY : DBASE
    USE YOMDIMO,        ONLY : NOBTOT, NOBPROF, NOBPROFG, NACTIM
    USE YOMMP0,         ONLY : MYPROC
    USE YOMANCS,        ONLY : RMDI

IMPLICIT NONE

! ------------------------------------------------------------------------------

    TYPE OBS_SPACE
        CLASS(DBASE),ALLOCATABLE  :: ODB
        TYPE(CLASS_OBSOP_SETS)    :: YLOBSET
        TYPE(JO_TABLE)            :: YLJOT
        INTEGER(KIND=JPIM)        :: NOBTOT
        INTEGER(KIND=JPIM)        :: NOBPROF
        INTEGER(KIND=JPIM)        :: NOBPROFG
        INTEGER(KIND=JPIM)        :: NWINLEN
        INTEGER(KIND=JPIM)        :: NACTIM
    CONTAINS
        PROCEDURE                 :: SETUP
        PROCEDURE                 :: PRINTJO
    END TYPE OBS_SPACE

! ------------------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------------------

SUBROUTINE SETUP(THIS,YDGEOM,KWINLEN,CDNAMELIST)

USE YOMDB         , ONLY : JPMAXSIMDB, NHANDLEDB, COPENDB
USE ODB1_DBASE_MOD, ONLY : ODB1_DBASE
USE YOMLUN        , ONLY : NULNAM, NULOUT
IMPLICIT NONE

CLASS(OBS_SPACE)  , INTENT(INOUT) :: THIS
TYPE(GEOMETRY)    , INTENT(IN)    :: YDGEOM
INTEGER(KIND=JPIM), INTENT(IN)    :: KWINLEN
CHARACTER(LEN=*)  , INTENT(IN)    :: CDNAMELIST

REAL(KIND=JPRB)    :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: IHANDLE, IRC, IREQ_INDEX, IX,IOS
CHARACTER(LEN=20)  :: CL_DBNAME
LOGICAL :: LLOPENED

#include "sudimo.intfb.h"
#include "suoaf.intfb.h"
#include "sualobs.intfb.h"
#include "suobs.intfb.h"

#include "getactivedb.func.h"

IF (LHOOK) CALL DR_HOOK('OBS_SPACE%SETUP',0,ZHOOK_HANDLE)

INQUIRE(NULNAM,OPENED=LLOPENED)
IF (LLOPENED) CLOSE(NULNAM)
OPEN(NULNAM,FILE=CDNAMELIST,ACTION='READ',IOSTAT=IOS)
IF (IOS /= 0)&
  & CALL ABOR1("OBS_SPACE%SETUP failed to open namelist "//TRIM(CDNAMELIST))

!NCONF=131
LCANARI=.FALSE.
LOBS=.TRUE.
LSIMOB=.FALSE.
ALLOCATE(ODB1_DBASE :: THIS%ODB)
CALL SUDIMO(YDGEOM,KWINLEN,NULOUT,THIS%ODB)
CALL SUOAF
CALL SUALOBS
CALL SUOBS(YDGEOM,THIS%ODB,THIS%YLJOT)
THIS%NOBTOT=NOBTOT
THIS%NOBPROF=NOBPROF
THIS%NOBPROFG=NOBPROFG
THIS%NWINLEN = KWINLEN
THIS%NACTIM = NACTIM  ! Set in OBADAT, itself called from SUDIMO above

CLOSE(NULNAM)

IF (LHOOK) CALL DR_HOOK('OBS_SPACE%SETUP',1,ZHOOK_HANDLE)
END SUBROUTINE SETUP
    
! ------------------------------------------------------------------------------

SUBROUTINE PRINTJO(THIS, YDY, YGRAD)
   USE LL_MOD, ONLY : LL
   USE IFS_DBASE_VIEW_MOD, ONLY : IFS_DBASE_VIEW

   IMPLICIT NONE

   CLASS(OBS_SPACE), INTENT(INOUT)         :: THIS
   REAL(KIND=JPRB), POINTER,   INTENT(IN)  :: YDY(:)    ! Departures
   REAL(KIND=JPRB), POINTER,   INTENT(IN)  :: YGRAD(:)  ! Normalised departures

   INTEGER(KIND=JPIM)                :: RC
   INTEGER(KIND=JPIM)                :: I
   INTEGER(KIND=JPIM)                :: NSETOT
   INTEGER(KIND=JPIM)                :: IDX
   INTEGER(KIND=JPIM)                :: JSET
   INTEGER(KIND=JPIM)                :: I_START
   TYPE(LL)                          :: WHERE_CONDS
   REAL(KIND=JPRB), ALLOCATABLE      :: ZJO_PER_DATUM(:)
   REAL(KIND=JPRD), POINTER          :: ZVARNOS(:)
   REAL(KIND=JPRD), POINTER          :: ZFINAL_OBS_ERRORS(:)
   REAL(KIND=JPRD), POINTER          :: ZFG_ERRORS(:)
   REAL(KIND=JPRB), ALLOCATABLE      :: ZCODETYPES(:)
   TYPE(IFS_DBASE_VIEW)              :: ROBSU
   TYPE(TYPE_SET_INFO)               :: YSET

#include "abor1.intfb.h"

   ! Check that two obs vectors are the same size
   IF(SIZE(YDY,DIM=1) /= SIZE(YGRAD,DIM=1))  CALL ABOR1('OBS_SPACE_MOD: Input obs vectors must have same dimensions')

   ! Zero the Jo-table before filling
   CALL THIS%YLJOT%RESET()

   ! Update Jo-table with data provided (set by set)
   !   -requires picking up info needed for categorisation (varno, codetype etc) from ODB (set by set)
   NSETOT=THIS%YLOBSET%NUMBER_OF_SETS()

   I_START = 0
   DO JSET=1,NSETOT
      YSET=THIS%YLOBSET%INFORM(JSET)

      CALL WHERE_CONDS%APPEND('$kset', REAL(JSET,JPRB))
      RC = THIS%ODB%SELECT("get_jo_categories", ROBSU, PARAMS_LL=WHERE_CONDS)

      ALLOCATE(ZCODETYPES(ROBSU%NROWS))
      ALLOCATE(ZJO_PER_DATUM(ROBSU%NROWS))
      ZJO_PER_DATUM=RMDI
      DO I=1,ROBSU%NROWS
         IF(YDY(I_START + I) /= RMDI .AND. YGRAD(I_START + I) /= RMDI)THEN
           ZJO_PER_DATUM(I) = 0.5 * YDY(I_START + I) * YGRAD(I_START + I)
         ENDIF
      ENDDO

      ! Pick up values from database view
      IDX = ROBSU%GET_COLUMN_INDEX("codetype@hdr")
      ZCODETYPES(:)      = ROBSU%DATA(:,IDX)
      ZVARNOS           => ROBSU%GET_COLUMN_PTR("varno@body")
      ZFINAL_OBS_ERRORS => ROBSU%GET_COLUMN_PTR("final_obs_error@errstat")
      ZFG_ERRORS        => ROBSU%GET_COLUMN_PTR("fg_error@errstat")

      ! Update Jo-table for this set
      CALL THIS%YLJOT%UPDATE(ZJO_PER_DATUM,YSET,ZVARNOS,ZFINAL_OBS_ERRORS,ZFG_ERRORS,ZCODETYPES,LLCOMBINED_UV=.FALSE.)
            
      ! Tidy up
      DEALLOCATE(ZCODETYPES)
      DEALLOCATE(ZJO_PER_DATUM)
      NULLIFY(ZVARNOS)
      NULLIFY(ZFINAL_OBS_ERRORS)
      NULLIFY(ZFG_ERRORS)
      CALL WHERE_CONDS%DESTROY()

      I_START = I_START + ROBSU%NROWS

   ENDDO

   ! Check dimensions are as expected
   IF(I_START /= SIZE(YDY,DIM=1)) CALL ABOR1('OBS_SPACE_MOD: dimension mismatch after set loop')

   ! Global MPI gather of Jo-table
   CALL THIS%YLJOT%GATHER()

   ! Print the Jo-table
   IF(MYPROC == 1) CALL THIS%YLJOT%PRINT_JO(9999_JPIM)

   ! Tidy up
   IF(ALLOCATED(ZJO_PER_DATUM)) DEALLOCATE(ZJO_PER_DATUM)

END SUBROUTINE PRINTJO

! ------------------------------------------------------------------------------


END MODULE OBS_SPACE_MOD
