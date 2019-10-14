SUBROUTINE SHUFFLE_ODB(YDODB, YDGEOMETRY,LOG_IO, DBASE_IN, DBASE_OUT,&
                     & FORCE_WRITABLE, FORCE_SWAPOUT,&
                     & KANDAT, KANTIM, KNMXUPD,&
                     & KTBMAR, KTFMAR,&
                     & NUM_TIME_SLOTS,&
                     & KPROCA, KPROCB,&
                     & KWTMETHOD, LDWTINDEP, LDWTREMAP, LIFS, KOBS_AVERAGED,&
                     & FORCE_ALL) 

!== The main driver to shuffle observational data using ODB software
!  R. El Khatib 21-Jan-2011 Env.variable force_all <=> force selection of all observations
!  V. Guidard   12-Jun-2012 Properly initialize new variable LL_ecmwf

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY   : JPIM     ,JPRD
USE YOMHOOK   ,ONLY   : LHOOK,   DR_HOOK

USE YOMANCS, ONLY     : NMDI
USE YOMWT, ONLY       : NWTMETHOD, LWTINDEP, LWTREMAP
USE YOMDB
USE YOMSTDIN, ONLY    : MIN_YEAR, WRITE_MAP
USE YOMSTDIN , ONLY   : CLUSTER_CHECK, CLUSTER_TOL
USE YOMPARALLEL, ONLY : COLLECT_NODE, MYPROC
USE YOMVIRT  , ONLY   : VNPROC, VNPROCA, VNPROCB
USE YOMSTDIN , ONLY   : NULOUT, DUPLICATE_CHECK, PRINT_NFIRST_OBS
USE YOMVAR, ONLY      : NUPTRA
USE MPL_MODULE, ONLY  : MPL_MYRANK, MPL_NPROC
USE YOMCT0, ONLY      : LECMWF

USE ODB_MODULE
USE ODBUTIL, ONLY     : ODB_POOLINFO
USE ODBMP, ONLY       : ODBMP_MYPROC
USE DBASE_MOD, ONLY   : DBASE

IMPLICIT NONE

#include "getactivedb.func.h"

#include "getatdb.intfb.h"
#include "putatdb.intfb.h"
#include "opendb.intfb.h"
#include "ctxinitdb.intfb.h"
#include "update_obsdb.intfb.h"
#include "getdb.intfb.h"
#include "putdb.intfb.h"
#include "shuffledb.intfb.h"
#include "setactivedb.intfb.h"
#include "closedb.intfb.h"
#include "swapoutdb.intfb.h"
#include "sort_prepare_odb.intfb.h"
#include "obs_sort_odb.intfb.h"
#include "ref_time.intfb.h"
#include "create_averaged_values.intfb.h"
#include "create_averaged_values_over_angles.intfb.h"
#include "obsproc_init.intfb.h"
#include "gather4poolmask.intfb.h"
#include "gen_timeslot_data.intfb.h"
#include "init_odb_tables.intfb.h"
#include "updcal2.intfb.h"
#include "update_ddr_odb.intfb.h"

CLASS(DBASE), INTENT(INOUT) :: YDODB
TYPE(GEOMETRY), INTENT(IN) :: YDGEOMETRY
INTERFACE SETPARAM_OBSORT
#include "int_setparam_obsort.h"
#include "intarr_setparam_obsort.h"
#include "bool_setparam_obsort.h"
END INTERFACE

INTEGER(KIND=JPIM) :: INFO(7), IVERSION, IPES
INTEGER(KIND=JPIM), EXTERNAL :: ISOPENDB
INTEGER(KIND=JPIM), INTENT(IN) :: LOG_IO, KPROCA, KPROCB
INTEGER(KIND=JPIM), INTENT(INOUT) :: KANDAT, KANTIM, NUM_TIME_SLOTS  !XXX num_time_slots (out)
INTEGER(KIND=JPIM), INTENT(IN) :: KTBMAR, KTFMAR, KNMXUPD
INTEGER(KIND=JPIM), INTENT(IN) :: KWTMETHOD
LOGICAL  , INTENT(IN) :: FORCE_WRITABLE, FORCE_SWAPOUT, LDWTINDEP, LDWTREMAP, LIFS
LOGICAL  , INTENT(IN), OPTIONAL :: FORCE_ALL
CHARACTER(LEN=*), INTENT(IN) :: DBASE_IN, DBASE_OUT
INTEGER(KIND=JPIM), OPTIONAL, INTENT(IN) :: KOBS_AVERAGED
INTEGER(KIND=JPIM) :: IALL, IRET, NPOOLS, J, IUPTRA, IMXUPD, NB_OBS_PER_POOLS
INTEGER(KIND=JPIM) :: I_HOUR, I_MIN, I_SEC, IOBS_AVERAGED
INTEGER(KIND=JPIM) :: I_START_TIME, I_START_DATE, I_TIME_DELTA
INTEGER(KIND=JPIM) :: I_YYYY,     I_MM,     I_DAY,     I_DAY_INCR
INTEGER(KIND=JPIM) :: I_YYYY_NEW, I_MM_NEW, I_DAY_NEW
INTEGER(KIND=JPIM) :: IHANDLE, IHANDLE_OUT, IMXUPD_DB, IMXENKF_DB, IMXENDA_DB, IMXFCDIAG_DB, INUMTSL
INTEGER(KIND=JPIM) :: INIT_REF_TIME, I_END_TIME, I_END_DATE, IEND_REF_TIME  
INTEGER(KIND=JPIM) :: NMYPOOLS, IROWS, IPOOLNO, JPOOL
INTEGER(KIND=JPIM) :: IDISTRIBTYPE_DB
INTEGER(KIND=JPIM), ALLOCATABLE :: MYPOOLS(:)
LOGICAL :: OPENED_HERE, IS_WRITABLE, LLTRANSFORM, LLSHUFFLE, LLDDR_INIT, LLMAKE_TSLOTINDEX
LOGICAL :: LLFEEDBACK
<<<<<<< HEAD:src/odb/cma2odb/shuffle_odb.F90
LOGICAL :: LL_ECMWF
REAL(KIND=JPRB) :: ZINFO(0)
=======
LOGICAL :: LL_LOADBALANCE_OUTDB
>>>>>>> mf-CY46T1_bf.02:src/arpifs/cma2odb/shuffle_odb.F90
CHARACTER(LEN=30) :: CLTRANSMODE
CHARACTER(LEN=64) ::  CDNAME
CHARACTER(LEN=100) :: ENV
REAL(KIND=JPRD) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM), ALLOCATABLE :: ITNUMTSL(:)
INTEGER(KIND=JPIM), allocatable :: mypoolids(:)
INTEGER(KIND=JPIM)              :: i_loadbalance
REAL (KIND=JPRD), ALLOCATABLE :: STAT_HDR(:), STAT_BODY(:) ! *dp*

#include "openmp_obs.h"

!== The following database combinations are valid
!   Valid for : ECMASCR --> ECMA  (everything will be shuffled)
!               ECMA    --> CCMA  (only the active ones are shuffled)
!               ECMA    --> ECMA  (no shuffle performed; ECMA only updated)


IF (LHOOK) CALL DR_HOOK('SHUFFLE_ODB',0,ZHOOK_HANDLE)

CALL GSTATS(1773,0)

<<<<<<< HEAD:src/odb/cma2odb/shuffle_odb.F90
LL_ECMWF= .TRUE.
=======
LL_loadbalance_outdb = .true.
CALL util_igetenv('ODB_LOADBALANCE_CCMA', 1, i_loadbalance)
LL_loadbalance_outdb = (i_loadbalance == 1)
>>>>>>> mf-CY46T1_bf.02:src/arpifs/cma2odb/shuffle_odb.F90

!===================================================================
WRITE (LOG_IO,*) 'shuffle_odb called with kandat=',KANDAT,&
             & ' kantim=',KANTIM,&
             & ' ktbmar=',KTBMAR,&
             & ' ktfmar=',KTFMAR,&
             & ' num_time_slots=',NUM_TIME_SLOTS
IF (PRESENT(KOBS_AVERAGED)) WRITE (LOG_IO,*) ' kobs_averaged=', KOBS_AVERAGED
!===================================================================
CLTRANSMODE = TRIM(DBASE_IN)//' --> '//TRIM(DBASE_OUT)
LLSHUFFLE = (DBASE_IN /= DBASE_OUT)
IS_WRITABLE = FORCE_WRITABLE
IVERSION=0
LLTRANSFORM = .FALSE.
IDISTRIBTYPE_DB = NMDI
IF(PRESENT(FORCE_ALL))THEN
  IF(FORCE_ALL)THEN
    IALL=1
  ELSE
    IALL=0
  ENDIF
ENDIF
IF (L_SETACTIVE) THEN
!*AF I do not want to change the original ECMA
  IS_WRITABLE=.FALSE.
ENDIF
IF (.NOT.LECMWF) THEN
  IF (DBASE_OUT == 'CCMA') THEN
    IF (.NOT.L_CANARI) THEN
      IALL = 0  
    ELSE
      IVERSION = 1
      IALL = 1
      IF (L_CANALT) IALL = 2
    ENDIF
  ENDIF
  IF (.NOT.LLSHUFFLE) IALL=0   !XXXX ecma-> ecma
ENDIF

MYPROC = MPL_MYRANK()
IF (MYPROC == 1) WRITE(0,*) 'Entering SHUFFLE_ODB for '//TRIM(CLTRANSMODE)

!== Open input database (if not already open)  

IUPTRA = NUPTRA
NUPTRA = -9999 ! Turn translator mode on

J = ISOPENDB(DBASE_IN)
L_SWAPOUT = FORCE_SWAPOUT

IMXUPD = KNMXUPD

IF (J == 0) THEN
  INFO(1) = 0  ! The actual no. of pools upon return
  IF (IS_WRITABLE) THEN
    CALL OPENDB(DBASE_IN, 'OLD', INFO, 2)
  ELSE
    CALL OPENDB(DBASE_IN, 'READONLY', INFO, 2)
  ENDIF
  IF (KNMXUPD == -1) IMXUPD = INFO(2)
  NPOOLS = INFO(1)
  OPENED_HERE = .TRUE.
  IF((.NOT.LLSHUFFLE).OR.(.NOT.LIFS)) CALL INIT_ODB_TABLES(YDGEOMETRY%YRDIMV)  ! *DP*  ECMA->ECMA
ELSE
  IHANDLE = GETACTIVEDB()
  IMXUPD_DB = ODB_GETVAL(IHANDLE, '$nmxupd')
  IMXENKF_DB = ODB_GETVAL(IHANDLE, '$nmxenkf')
  IMXENDA_DB = ODB_GETVAL(IHANDLE, '$nmxenda')
  IMXFCDIAG_DB = ODB_GETVAL(IHANDLE, '$nmxfcdiag')
  IF (IMXUPD == -1) IMXUPD = IMXUPD_DB        ! Got it right now ... uh ?
  CALL CTXINITDB(DBASE_IN, ' ', 0, IMXUPD_DB, IMXENKF_DB, IMXENDA_DB, IMXFCDIAG_DB) ! Need *TRUE* $NMXUPD here ?!
  NPOOLS = NPOOLSDB(J)
  OPENED_HERE = .FALSE.
ENDIF

IOBS_AVERAGED=0
IF (L_SETACTIVE .AND. DBASE_OUT == 'CCMA') THEN
!*AF compute averaged values
  IF (PRESENT(KOBS_AVERAGED)) THEN
    IOBS_AVERAGED=KOBS_AVERAGED
  ELSE
    IOBS_AVERAGED=0
  ENDIF
  DUPLICATE_CHECK=.FALSE.
  LLTRANSFORM=.TRUE.
  IF (MYPROC == 1) THEN
    WRITE(0,*) 'LECMWF = ', LECMWF, ' L_setactive = ', L_SETACTIVE, ' dbase_out = ', DBASE_OUT, ' iobs_averaged = ',&
 & IOBS_AVERAGED
  ENDIF
  IF (IOBS_AVERAGED <0) THEN
    CALL CREATE_AVERAGED_VALUES_OVER_ANGLES()
  ELSE
    CALL CREATE_AVERAGED_VALUES(MYPROC, IOBS_AVERAGED)
  ENDIF
  IRET = 0 
  IF (IOBS_AVERAGED<0) THEN
    IVERSION=1
  ELSE
    IVERSION=0
  ENDIF
  CALL GETDB('SET_ACTIVE',IVERSION,IRET,INFO,0,-1,-1,-1,-1,-1,-1)

!*AF set active data of obsvalue!=true_obsvalue to keep new obsvalue only
  IF (IRET > 0) THEN
    IDISTRIBTYPE_DB = ROBHDR(1,MDB_DISTRIBTYPE_AT_HDR) ! we assume they all have the same distribtype (we do not mix in a given database)
    DO J=1,IRET
     ROBHDR(J,MDBDSTA) = IBSET(INT(ROBHDR(J,MDBDSTA)),0) ! *dp*
     ROBHDR(J,MDBRST) = IBSET(INT(ROBHDR(J,MDBRST)),0) ! *dp*
     ROBHDR(J, MDB_DISTRIBTYPE_AT_HDR) = 0
    ENDDO
  ENDIF
  CALL PUTDB('SET_ACTIVE',IVERSION,IRET,INFO,0)
 
IF(IALL==1 .OR. IOBS_AVERAGED /= 0)THEN
  IHANDLE = GETACTIVEDB()
  NMYPOOLS = ODB_POOLINFO(IHANDLE)
  ALLOCATE(MYPOOLS(NMYPOOLS))
  NMYPOOLS = ODB_POOLINFO(IHANDLE, MYPOOLS)

  DO JPOOL=1,NMYPOOLS
    IPOOLNO = MYPOOLS(JPOOL)

    IRET = 0
    IVERSION = 0
    CALL GETDB('SIZE_HDR', IVERSION, IRET, INFO, 0, MDIDB, MDIDB, IPOOLNO, MDIDB, MDIDB, MDIDB)

    IROWS = IRET
    CALL PUTDB('SIZE_HDR', IVERSION, IRET, INFO, 0)
!
! How many rows in index table for this pool? --> same than in hdr table
! create table @index to be able to set distribtype = 1 for SSMI RAIN
!-- Index (initial & unsorted) --
    IRET = ODB_REMOVE(IHANDLE, '@index', POOLNO=IPOOLNO)
    INFO(1) = IROWS
    INFO(2) = IPOOLNO
    INFO(3) = -1  ! means we do not want to sort data by tslot_at_index
    INFO(4) = 1  ! means we want to set links
    CALL GETATDB('@INDEX', -1, INFO, 2)
    DO J=1,IROWS
      ROBHDR(J,MDB_PROCID_AT_INDEX) = IPOOLNO
      ROBHDR(J,MDB_ABNOB_AT_INDEX) = -ABS(MDIDB)
      ROBHDR(J,MDB_MAPOMM_AT_INDEX) = -ABS(MDIDB)
      ROBHDR(J,MDB_MAPTOVSCV_AT_INDEX) = -ABS(MDIDB)
      ROBHDR(J,MLNK_INDEX2HDR(1)) = 0  ! initialise offset to 0; will be rest in putatdb
      ROBHDR(J,MLNK_INDEX2HDR(2)) = 1
    ENDDO
    CALL PUTATDB('@INDEX', -1, INFO, 4)
  END DO
  DEALLOCATE(MYPOOLS)
ENDIF

ENDIF

!== Initialize obsproc (routine is in ODB-lib)

CALL OBSPROC_INIT(LOG_IO)

!== Set virtual no. of procs

IF (MYPROC == 1) THEN
  WRITE(0,'(1x,a,5i12)')'SHUFFLE_ODB: KWTMETHOD,kprocA,kprocB=',&
       &                              KWTMETHOD,KPROCA,KPROCB
ENDIF

VNPROCA = KPROCA
IF (KPROCB /= 0) THEN
  VNPROCB = KPROCB
  VNPROC  = VNPROCA * VNPROCB
  COLLECT_NODE = -1
ELSE
  VNPROCB = 1
  VNPROC  = 1
  COLLECT_NODE = 1
ENDIF

IF (TRIM(DBASE_OUT) == 'CCMA') THEN
  IPES = MPL_NPROC()
ELSE
  IPES = VNPROC
ENDIF

IF (MYPROC == 1) THEN
  WRITE(0,'(1x,a,5i12)')'SHUFFLE_ODB: vnprocA,vnprocB,vnproc,ipes,COLLECT_NODE=',&
       &                              VNPROCA,VNPROCB,VNPROC,IPES,COLLECT_NODE
ENDIF

NULOUT = LOG_IO
PRINT_NFIRST_OBS = 0
WRITE_MAP = .FALSE.

!==   Calculate start time & date to be supplied for OBSORT

I_TIME_DELTA=0
IF (LL_ECMWF) THEN   !  internal read on DDRS if parameter not present
!-- this will fail, if DDRs are not yet present, as just after ECMWF/bufr2odb
!   therefore under LECMWF = true  (see shuffle.F90) kandat & num_time_slots must be defined
!   otherwise we abort already in shuffle.F90
  IF ((KANDAT == 0).OR.(NUM_TIME_SLOTS <= 0)) THEN
    IRET=0
!*AF BEGIN CHANGES 13/04/2010
    CALL GETDB('TIME_INFO',0,IRET,INFO,0,-1,-1,-1,-1,-1,-1)
    IF (KANDAT == 0) THEN
      KANDAT = INT(ROBDDR(1, MDB_ANDATE_AT_DESC))  ! because andate@desc is the same for all rows
      KANTIM = INT(ROBDDR(1, MDB_ANTIME_AT_DESC))
    ENDIF
    I_START_DATE=INT(ROBDDR(1, MDB_INIDATE_AT_DESC))
    I_START_TIME=INT(ROBDDR(1, MDB_INITIME_AT_DESC))
    NUM_TIME_SLOTS=INT(ROBDDR(1, MDB_NUMTSL_AT_DESC))
    CALL PUTDB('TIME_INFO',0,IRET,INFO,0)
    IRET=0
    CALL GETDB('TIME_INFO',1,IRET,INFO,0,-1,-1,-1,-1,-1,-1)
    IF (IRET > 0) THEN
      IF (NUM_TIME_SLOTS <= 0) THEN
         CALL REF_TIME(I_START_DATE,I_START_TIME,INIT_REF_TIME)
         I_END_DATE=INT(ROBHDR(IRET, MDB_ENDDATE_AT_TIMESLOT_INDEX)) ! last row contains last timeslot because it is ordered in time_info.sql
         I_END_TIME=INT(ROBHDR(IRET, MDB_ENDTIME_AT_TIMESLOT_INDEX))
         CALL REF_TIME(I_END_DATE,I_END_TIME,IEND_REF_TIME)
         IF (NUM_TIME_SLOTS > 1) THEN
            I_TIME_DELTA = (IEND_REF_TIME - INIT_REF_TIME)/(NUM_TIME_SLOTS-1)
         ELSE
            I_TIME_DELTA = IEND_REF_TIME - INIT_REF_TIME
         ENDIF
      ENDIF

    CALL PUTDB('TIME_INFO',1,IRET,INFO,0)
    ENDIF
  ENDIF
ELSE ! .not.LECMWF
  IRET=0
!*AF BEGIN CHANGES 13/04/2010
  CALL GETDB('TIME_INFO',0,IRET,INFO,0,-1,-1,-1,-1,-1,-1)
  KANDAT = INT(ROBDDR(1, MDB_ANDATE_AT_DESC))  ! because andate@desc is the same for all rows
  KANTIM = INT(ROBDDR(1, MDB_ANTIME_AT_DESC))
  I_START_DATE=INT(ROBDDR(1, MDB_INIDATE_AT_DESC))
  I_START_TIME=INT(ROBDDR(1, MDB_INITIME_AT_DESC))
  NUM_TIME_SLOTS=INT(ROBDDR(1, MDB_NUMTSL_AT_DESC))
  CALL PUTDB('TIME_INFO',0,IRET,INFO,0)
  IRET=0
  CALL GETDB('TIME_INFO',1,IRET,INFO,0,-1,-1,-1,-1,-1,-1)
  IF (IRET > 0) THEN
    IF (NUM_TIME_SLOTS <= 0) THEN
!MTO  num_time_slots=int(maxval(ROBHDR(:, MDB_TIMESLOT_AT_TIMESLOT_INDEX))) !PB ???
      ALLOCATE(ITNUMTSL(IRET)) 
        ITNUMTSL(:)=INT(ROBHDR(1:IRET,MDB_TIMESLOT_AT_TIMESLOT_INDEX))
        NUM_TIME_SLOTS=MAXVAL(ITNUMTSL) ; DEALLOCATE(ITNUMTSL)
      CALL REF_TIME(I_START_DATE,I_START_TIME,INIT_REF_TIME)
      I_END_DATE=INT(ROBHDR(IRET, MDB_ENDDATE_AT_TIMESLOT_INDEX)) ! last row contains last timeslot because it is ordered in time_info.sql
      I_END_TIME=INT(ROBHDR(IRET, MDB_ENDTIME_AT_TIMESLOT_INDEX))
      CALL REF_TIME(I_END_DATE,I_END_TIME,IEND_REF_TIME)
      IF (NUM_TIME_SLOTS > 1) THEN
        I_TIME_DELTA = (IEND_REF_TIME - INIT_REF_TIME)/(NUM_TIME_SLOTS-1)
      ELSE
        I_TIME_DELTA = IEND_REF_TIME - INIT_REF_TIME
      ENDIF
    ENDIF

    CALL PUTDB('TIME_INFO',1,IRET,INFO,0)
  ENDIF
  INFO(1)=-1
  CALL GETATDB('@DESC', -1, INFO, 1)
  ENV=TRANSFER(ROBHDR(1,MDB_EXPVER_AT_DESC),ENV)
  CALL CODB_PUTENV('EXPVER='//TRIM(ENV))
  INFO(1)=-1
  CALL PUTATDB('@DESC',-1,INFO,1)
ENDIF

IF (LL_ECMWF.AND.(KANDAT == 0)) THEN
  INFO(1)=-1
  CALL GETATDB('@DESC', -1, INFO, 1)
  KANDAT=ROBHDR(1,MDB_ANDATE_AT_DESC)
  KANTIM=ROBHDR(1,MDB_ANTIME_AT_DESC)
  INFO(1)=-1
  CALL PUTATDB('@DESC', -1, INFO, 1)
ENDIF

IF (LL_ECMWF.OR.(I_TIME_DELTA==0)) THEN
  I_HOUR = KANTIM/10000 - ABS(KTBMAR)/60
  I_MIN  = MOD(KANTIM/100,100) - MOD(ABS(KTBMAR),60)
  I_SEC  = MOD(KANTIM,100)

  DO WHILE (I_MIN < 0)
    I_MIN = I_MIN + 60
    I_HOUR = I_HOUR - 1
  ENDDO

  I_YYYY = KANDAT/10000
  I_MM   = MOD(KANDAT/100,100)
  I_DAY  = MOD(KANDAT,100)

  DO WHILE (I_HOUR < 0)
    I_HOUR = I_HOUR + 24

    I_DAY_INCR = -1
    CALL UPDCAL2(&
     & I_DAY,     I_MM,     I_YYYY,&
     & I_DAY_INCR,&
     & I_DAY_NEW, I_MM_NEW, I_YYYY_NEW) 

    I_DAY  = I_DAY_NEW
    I_MM   = I_MM_NEW
    I_YYYY = I_YYYY_NEW
  ENDDO

  I_START_TIME = I_HOUR * 10000 + I_MIN * 100 + I_SEC
  I_START_DATE = I_YYYY * 10000 + I_MM  * 100 + I_DAY

  IF (ABS(NUM_TIME_SLOTS) > 1) THEN
    I_TIME_DELTA = (KTFMAR - KTBMAR)/(ABS(NUM_TIME_SLOTS)-1)
  ELSE
    I_TIME_DELTA = (KTFMAR - KTBMAR)
  ENDIF
!===================================================================
WRITE (LOG_IO,*) 'shuffle_odb sets: i_start_date=',I_START_DATE,&
               & ' i_start_time=',I_START_TIME,&
               & ' num_time_slots=',NUM_TIME_SLOTS,&
               & ' i_time_delta=',I_TIME_DELTA
!===================================================================
ELSE
  I_YYYY = KANDAT/10000
ENDIF

MIN_YEAR = I_YYYY  ! Needed in REF_TIME-subroutine

CALL SETPARAM_OBSORT(LOG_IO,'TIME_INIT_YYYYMMDD',I_START_DATE,IRET)
CALL SETPARAM_OBSORT(LOG_IO,'TIME_INIT_HHMMSS',I_START_TIME,IRET)
CALL SETPARAM_OBSORT(LOG_IO,'NUM_TIME_SLOTS',ABS(NUM_TIME_SLOTS),IRET)
CALL SETPARAM_OBSORT(LOG_IO,'TIME_DELTA_4DVAR',I_TIME_DELTA,IRET)
CALL SETPARAM_OBSORT(LOG_IO,'TIMERANGE_CHECK',.TRUE.,IRET)

CALL CODB_GETENV('ODB_ANALYSIS_DATE',ENV)
IF (ENV == ' ') THEN
  WRITE(ENV,'("ODB_ANALYSIS_DATE=",i8.8)') KANDAT
  CALL CODB_PUTENV(ENV)
  WRITE(ENV,'("ODB_ANALYSIS_TIME=",i6.6)') KANTIM
  CALL CODB_PUTENV(ENV)
ENDIF

!== And now generate timeslots

CALL GEN_TIMESLOT_DATA(LOG_IO)

!== Has this been a database created from feedback BUFR ?

LLFEEDBACK=.FALSE.
CALL CODB_GETENV("FEEDBACK_INPUT",ENV)
LLFEEDBACK = (ENV=="yes" .OR. ENV=="YES")

!== Weighting parameters (now hardcoded to avoid unexpected results)

DUPLICATE_CHECK = .TRUE. 

!!NWTMETHOD = 107      ! Special handling for obstypes #7
!!LWTINDEP  = .true.   ! Every obstype treated separately (needed for #107 & #207) ?
!!LWTREMAP  = .true.   ! Remap (Randomize) obs. after logical partitioning ?

NWTMETHOD = KWTMETHOD
LWTINDEP = LDWTINDEP
LWTREMAP = LDWTREMAP

CLUSTER_CHECK = .FALSE. ! Spatial cluster checking across proc. boundaries
!CLUSTER_CHECK = .true. ! Spatial cluster checking across proc. boundaries
CLUSTER_TOL = 10000    ! Spatial cluster checking tolerance in microdegrees

!== If input database was 'ECMASCR' or 'ECMA', and output is the same as input database,
!   then check whether BUFR-data was present.
!   If present, then we must initialize & fill some tables
!   (this is for bufr2odb-mode)

IF ((DBASE_IN == 'ECMASCR' .OR. DBASE_IN == 'ECMA') .AND.&
   & (DBASE_OUT == DBASE_IN)) THEN 
  LLTRANSFORM = .FALSE.
  CALL UPDATE_OBSDB(YDODB,YDGEOMETRY,LOG_IO, DBASE_IN, DBASE_OUT, LLTRANSFORM,&
   & FORCE_WRITABLE, FORCE_SWAPOUT, KANDAT, KANTIM, IMXUPD, NUM_TIME_SLOTS, LLFEEDBACK, LIFS) 
ENDIF


!== Perform OBS_SORT if applicable

IF (.NOT.LLSHUFFLE) GOTO 100

IF (L_SETACTIVE .AND. DBASE_OUT == 'CCMA') THEN
  !*AF data is in degrees
  IF (IALL==1) THEN
    LLTRANSFORM = .TRUE.
    DUPLICATE_CHECK=.FALSE.
  ENDIF
ENDIF

!== Open output database

! *** A puzzle: What if vnproc < ODBMP_nproc ? 
!     The answer: ODB now allocates more pools (up to ODBMP_nproc) automatically !!

!!write(0,*)'SHUFFLE/DEBUG: vnproc=',vnproc
if (LECMWF .and. .not.L_setactive .and. iall /= 1 ) then
  info(1) = 0  ! The actual no. of pools upon return
  CALL OPENDB(dbase_out, 'OLD', info, 1)
else
  if(.not.LIFS) info(1)=vnproc  ! MTO
  CALL OPENDB(dbase_out, 'NEW', info, 1)
end if

CALL setactivedb(dbase_out)
ihandle_out = getactivedb()
CALL setactivedb(dbase_in)

!== Establish destination processors
INFO(:) =  0
INFO(1) =  0
INFO(2) = -1
INFO(6) = IALL
INFO(7) = IPES
IF(.NOT.LL_LOADBALANCE_OUTDB) INFO(7) = 0

IRET = 0
INFO(4) = 1 ! distribtype = 1 i.e. set target column equal to MPI task which owns the grid point for that obs location
CALL GETDB('OBSORT', 0, IRET, INFO(4), 4, -1, MDIDB, -1, MDIDB, MDIDB, MDIDB) 

IF (IRET > 0) THEN
  ! MTO  ROBSU(:, MDB_TARGET_AT_INDEX) = ROBSU(:, MDB_DISTRIBID_AT_HDR) + MPL_NPROC()
  DO J=1,IRET
      ROBSU(j, MDB_TARGET_AT_INDEX) = ROBSU(j, MDB_DISTRIBID_AT_HDR) + MPL_NPROC()
  ENDDO
  CALL PUTDB('OBSORT', 0, IRET, INFO, 0)
ENDIF

IF (LL_LOADBALANCE_OUTDB.OR.(.NOT.LECMWF)) THEN
    IRET = 0
    INFO(4) = 0
    INFO(6) = IALL
    INFO(7) = IPES
    CALL GETDB('OBSORT', 0, IRET, INFO(4), 4, -1, MDIDB, -1, MDIDB, MDIDB, MDIDB) 

    IF (IRET > 0) THEN
     CALL SORT_PREPARE_ODB(LOG_IO, LLTRANSFORM)
     IF (NUM_TIME_SLOTS < 0) THEN
        INUMTSL = 1
     ELSE
        INUMTSL = NUM_TIME_SLOTS
     ENDIF
     CALL OBS_SORT_ODB(LOG_IO, INUMTSL)
     CALL PUTDB('OBSORT', 0, IRET, INFO, 0)
    ENDIF

    IRET = 0
    INFO(4) = 2  ! allsky observations have now a different distribtype
    INFO(6) = IALL

    CALL GETDB('OBSORT', IVERSION, IRET, INFO(4), 3, -1, MDIDB, -1, MDIDB, MDIDB, MDIDB)

    IF (IRET > 0) THEN
     NB_OBS_PER_POOLS = IRET/VNPROCA
     IPOOLNO = 1
     ROBSU(:, MDB_TARGET_AT_INDEX) = VNPROCA
     DO IROWS=1, IRET
        ROBSU(IROWS, MDB_TARGET_AT_INDEX) = IPOOLNO
        IF (NB_OBS_PER_POOLS > 0 .AND. MOD(IROWS, NB_OBS_PER_POOLS) == 0 .AND. IPOOLNO < VNPROCA) IPOOLNO = IPOOLNO + 1
     ENDDO
   
     CALL PUTDB('OBSORT', IVERSION, IRET, INFO, 0)
    ENDIF
ELSE  ! Not load-balancing CCMA.obs, so setting target pool equal to current pool
    NMYPOOLS = ODB_POOLINFO(IHANDLE_OUT)
    ALLOCATE(MYPOOLIDS(NMYPOOLS))
    NMYPOOLS = ODB_POOLINFO(IHANDLE_OUT, MYPOOLIDS)

    ! distribtype = 0
    IRET = 0
    INFO(4) = 0
    INFO(6) = IALL
    INFO(7) = 0
    CALL GETDB('OBSORT', 0, IRET, INFO(4), 4, -1, MDIDB, -1, MDIDB, MDIDB, MDIDB)

    IF (IRET > 0) THEN
     IPOOLNO = MYPOOLIDS(1) ! the CCMA.obs pool owned by this MPI task (assuming npools in CCMA.obs equals number of MPI tasks)
     ROBSU(:, MDB_TARGET_AT_INDEX) = ipoolno

     CALL PUTDB('OBSORT', 0, iret, info, 0)
    ENDIF

    ! distribtype = 2
    IRET = 0
    INFO(4) = 2  ! allsky observations have now a different distribtype
    INFO(6) = IALL

    CALL GETDB('OBSORT', IVERSION, IRET, INFO(4), 3, -1, MDIDB, -1, MDIDB, MDIDB, MDIDB)

    IF (IRET > 0) THEN
     IPOOLNO = MYPOOLIDS(1) ! the CCMA.obs pool owned by this MPI task (assuming npools in CCMA.obs equals number of MPI tasks)
     ROBSU(:, MDB_TARGET_AT_INDEX) = ipoolno

     CALL PUTDB('OBSORT', iversion, iret, info, 0)
    ENDIF
ENDIF

!   Here we need the *TRUE* '$NMXUPD' as defined in data layout
!   (... before we go genuinely dynamic ...)

IHANDLE = GETACTIVEDB()
IMXUPD_DB = ODB_GETVAL(IHANDLE, '$nmxupd')
IMXENKF_DB = ODB_GETVAL(IHANDLE, '$nmxenkf')
IMXENDA_DB = ODB_GETVAL(IHANDLE, '$nmxenda')
IMXFCDIAG_DB = ODB_GETVAL(IHANDLE, '$nmxfcdiag')
CALL GSTATS(1773,2)
CALL GSTATS(535,0)
CALL SHUFFLEDB(DBASE_IN, DBASE_OUT, IALL, KANDAT, KANTIM, IMXUPD_DB, IPES, LL_LOADBALANCE_OUTDB)
CALL GSTATS(535,1)
CALL GSTATS(1773,3)

!== Handle the remaining tables

LLDDR_INIT = .FALSE.    
LLMAKE_TSLOTINDEX = .FALSE. ! ... since @index already done in SHUFFLEDB
CALL UPDATE_DDR_ODB(LOG_IO, DBASE_IN, DBASE_OUT,&
 & KANDAT, KANTIM, -1, IMXUPD,&
 & LLTRANSFORM, LLDDR_INIT, LLMAKE_TSLOTINDEX) 

!== Gather information for poolmask-table & save outgoing DB

CALL SETACTIVEDB(DBASE_OUT)
CALL GATHER4POOLMASK(L_SWAPOUT)
IF (L_SETACTIVE .AND. DBASE_OUT == 'CCMA') THEN
  IF (IOBS_AVERAGED<0) THEN
    IVERSION=1
  ELSE
    IVERSION=0
  ENDIF
  CALL GETDB('SET_ACTIVE',IVERSION,IRET,INFO,0,-1,-1,-1,-1,-1,-1)
!*AF reset datum_status to 0 for further "standard" processing
    DO J=1,IRET
      ROBHDR(J,MDBDSTA) = IBCLR(INT(ROBHDR(J,MDBDSTA)),0) ! *dp*
      ROBHDR(J,MDBRST) = IBCLR(INT(ROBHDR(J,MDBRST)),0) ! *dp*
      ROBHDR(J, MDB_DISTRIBTYPE_AT_HDR) = IDISTRIBTYPE_DB
    ENDDO
  CALL PUTDB('SET_ACTIVE',IVERSION,IRET,INFO,0)
ENDIF
CALL CLOSEDB(.TRUE.)

!== Switch back to source (in) database and update "target@index" (if allowed)

100 CONTINUE

IF (.NOT.LLSHUFFLE) THEN
  !== Gather information for poolmask-table
  CALL SETACTIVEDB(DBASE_OUT)
  CALL GATHER4POOLMASK(L_SWAPOUT)
ENDIF

CALL SETACTIVEDB(DBASE_IN)

IF (LLSHUFFLE .AND. IS_WRITABLE) THEN
  CDNAME = '@index' 
  CALL SWAPOUTDB(CDNAME, -1,.TRUE.) ! Save physically the modified "target@index"
ENDIF

!== Close source (in) database

IF (OPENED_HERE) THEN
  CALL CLOSEDB(IS_WRITABLE) ! Do not attempt to save anything (else than "target@index" above)
ENDIF

!== Restore non-translator (or whatever was the previous) mode
NUPTRA = IUPTRA

IF (MYPROC == 1) WRITE(0,*) 'Leaving SHUFFLE_ODB for '//TRIM(CLTRANSMODE)

CALL GSTATS(1773,1)

IF (LHOOK) CALL DR_HOOK('SHUFFLE_ODB',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE SHUFFLE_ODB
