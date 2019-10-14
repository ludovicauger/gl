SUBROUTINE READOBA(YDGEOMETRY,YDODB)

!*    ROUTINE TO READ AND EXTRACT OBSERVATIONS FROM OBS. (CMA) ARRAY
!     FILE

!          PER UNDEN         ECMWF          11/4 1989
!          DRASKO VASILJEVIC                06/03/1990

!**   METHOD
!     ------

!      THE OBS. (CMA) ARRAY FILE IS READ.

!**   INTERFACE
!     ---------

!     CALL READOBA()

!**   EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!        D.Dent        00-09-01 : convert from MPE to MPL
!        C. Payan      13/04/07 : LMKCMARPL becomes a 2D array
!        R. El khatib  21/01/11 : LLFULL arg to merge (neutral)
!        V Guidard     12/06/11 : Properly initialize new variable LL_ecmwf
!        P.Marguinaud  07/11/12 : Fix uninitialized variable
!        T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!        K. Yessad (July 2014): Move some variables.
!        P.Lean        17/09/16 : Add ifsobs dbase object
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM, JPRB
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK
USE YOMCOCTP
USE YOMCT0   , ONLY : LECMWF, LALLOPR, LSCREEN, LCANARI
USE YOMOBA   , ONLY : ROBDD1, ROBDD2, MOBDD1, MOBDD2, COBDD1, COBDD2  
USE YOMCMDDR
USE YOMLUN   , ONLY : NULOUT, NULERR
USE YOMDB
USE YOMCMA   , ONLY : NRESUPD
USE MPL_MODULE
USE YOMMP0   , ONLY : NPRINTLEV, MYPROC, NPROC
USE YOMOBS   , ONLY : LMKCMARPL, LRPLSWAPOUT
USE YOMVAR   , ONLY : LMONITOR_OBSTATFC
USE YOMGRIB  , ONLY : NENSFNB
USE DBASE_MOD, ONLY : DBASE

!     ------------------------------------------------------------------

IMPLICIT NONE

<<<<<<< HEAD
TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
REAL(KIND=JPRD) :: ZDDRS (NLENCD1+NLENCD2)
=======
TYPE(GEOMETRY), INTENT(IN)  :: YDGEOMETRY
CLASS(DBASE), INTENT(INOUT) :: YDODB
REAL(KIND=JPRB) :: ZDDRS (NLENCD1+NLENCD2)
>>>>>>> mf-CY46T1_bf.02
INTEGER(KIND=JPIM) :: INFO(2)
LOGICAL :: LLP, LLSCREEN
INTEGER(KIND=JPIM) :: IRET,ILENDDRS
INTEGER(KIND=JPIM) :: IU
INTEGER(KIND=JPIM) :: J
CHARACTER(LEN=20) ::  CL_DBNAME, CL_DBMODE
CHARACTER(LEN=200) ::  CL_MEMBER
CHARACTER(LEN=1) ::  CL_PRINT_DDRS
INTEGER(KIND=JPIM) :: IMXUPD, INANTIM, INANDAT
INTEGER(KIND=JPIM) :: ITSLOTS, ILEFT_MARGIN, IRIGHT_MARGIN
INTEGER(KIND=JPIM) :: I_DATE, I_TIME, IREF0 , IREF
CHARACTER(LEN=20) ::  CLENV
LOGICAL   :: LLSAVE, LLSWAPOUT, LLFULL
INTEGER(KIND=JPIM) :: INPROCA, INPROCB, IDUMMY, IENV
INTEGER(KIND=JPIM) :: II, IOBSTYPE, ICODETYPE, INMXUPD
LOGICAL :: LLDUMMY
LOGICAL :: LL_ECMWF
LOGICAL :: LLFINTRAJ_ECMA, LLSINK
INTEGER(KIND=JPIM) :: I_HANDLE
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "getactivedb.func.h"

#include "getdb.intfb.h"
#include "putdb.intfb.h"
#include "opendb.intfb.h"
#include "shuffle_odb.intfb.h"
#include "matchupdb.intfb.h"
#include "grid_nearest.intfb.h"
#include "distribute_odb.intfb.h"
#include "abor1.intfb.h"
#include "convddr.intfb.h"
#include "ref_time.intfb.h"

#include "openmp_obs.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READOBA',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1.       INITIAL DEFINITIONS
!                 -------------------

LL_ECMWF = .TRUE.
LLSCREEN= LSCREEN .AND. .NOT.LMONITOR_OBSTATFC
!--ODB
CALL GET_ENVIRONMENT_VARIABLE('NENSFNB', CL_MEMBER)
NENSFNB=0
IF (CL_MEMBER /= ' ') THEN
  READ(CL_MEMBER,*) NENSFNB
ENDIF
CALL GET_ENVIRONMENT_VARIABLE('ODB_CMA', CL_DBNAME)
IF (CL_DBNAME /= ' ') THEN
  CALL GET_ENVIRONMENT_VARIABLE('ODB_CMA_MODE', CL_DBMODE)
  IF (CL_DBMODE == ' ') CL_DBMODE = 'OLD' ! Could be 'READONLY', too; for testing etc. purposes

  IF (ANY(LMKCMARPL) .AND. LRPLSWAPOUT .AND.&
     & (CL_DBMODE == 'READONLY' .OR. CL_DBMODE == 'readonly')) THEN  
    LRPLSWAPOUT = .FALSE.
  ENDIF

  CALL GSTATS(1791,0)
  INFO=0
  CALL OPENDB(TRIM(CL_DBNAME), TRIM(CL_DBMODE), INFO, SIZE(INFO))
  CALL GSTATS(1791,1)
  IF (MYPROC == 1) THEN
    WRITE(NULERR,*) 'READOBA: Opened ODB-database="'//TRIM(CL_DBNAME)//&
     & ' with mode="'//TRIM(CL_DBMODE)//'" : npools & $NMXUPD are ',INFO(1:2)
  ENDIF

  ! Attach dbase object to existing ODB handle:
  !  until ifsobs rollout is complete and OPENDB can be replaced with ifsobs %OPEN()
  I_HANDLE = GETACTIVEDB()
  YDODB%HANDLE = I_HANDLE
  YDODB%FILENAME = TRIM(CL_DBNAME)
  YDODB%READONLY = .FALSE.
  YDODB%INUSE    = .TRUE.

  INMXUPD = INFO(2)
!  write(0,*) 'READOBA LECMWF = ', LECMWF, ' LLSCREEN = ', LLSCREEN, ' CL_dbname = ', trim(CL_dbname), LMONITOR_OBSTATFC
  IF (LECMWF .AND. .NOT. LLSCREEN .AND. CL_DBNAME == 'CCMA' .OR. LMONITOR_OBSTATFC) THEN
    !-- Reserved no. of updates from MXUP_TRAJ or rely on $NMXUPD in database layout
    CALL GSTATS(1778,0)
    CALL GRID_NEAREST(YDGEOMETRY,.FALSE.) !LDtransform = .FALSE. 
    CALL GSTATS(1778,1)
    LLSAVE    = .TRUE.
    LLSWAPOUT = .FALSE. ! to avoid I/O-burst
    IRET=0
!*AF BEGIN CHANGES 13/04/2010
    CALL GSTATS(1791,0)
    CALL GETDB('TIME_INFO',0,IRET,INFO,0,-1,-1,-1,-1,-1,-1)
    INANDAT = INT(ROBDDR(1, MDB_ANDATE_AT_DESC))  ! because andate@desc is the same for all rows
    INANTIM = INT(ROBDDR(1, MDB_ANTIME_AT_DESC))
    I_DATE=INT(ROBDDR(1, MDB_INIDATE_AT_DESC))
    I_TIME=INT(ROBDDR(1, MDB_INITIME_AT_DESC))
    ITSLOTS=INT(ROBDDR(1,MDB_NUMTSL_AT_DESC))
    CALL PUTDB('TIME_INFO',0,IRET,INFO,0)
    CALL GSTATS(1791,1)
    IRET=0
    CALL GETDB('TIME_INFO',1,IRET,INFO,0,-1,-1,-1,-1,-1,-1)
    IF (IRET > 0) THEN
      CALL REF_TIME(INANDAT,INANTIM,IREF0)
      CALL REF_TIME(I_DATE,I_TIME,IREF)
      ILEFT_MARGIN = IREF - IREF0
      I_DATE=INT(ROBHDR(IRET, MDB_ENDDATE_AT_TIMESLOT_INDEX)) 
! last row contains last timeslot because it is ordered in time_info.sql
      I_TIME=INT(ROBHDR(IRET, MDB_ENDTIME_AT_TIMESLOT_INDEX))
      CALL REF_TIME(I_DATE,I_TIME,IREF)
      IRIGHT_MARGIN = IREF - IREF0
      CALL GSTATS(1791,0)
      CALL PUTDB('TIME_INFO',1,IRET,INFO,0)
      CALL GSTATS(1791,1)
    ENDIF
  
   IF (.NOT. LMONITOR_OBSTATFC) THEN
     IMXUPD = -1
      CALL GSTATS(1774,0)
      CALL DISTRIBUTE_ODB(NULOUT, CL_DBNAME,&
         & LLSAVE, LLSWAPOUT,&
         & INANDAT, INANTIM, IMXUPD,&
         & ILEFT_MARGIN, IRIGHT_MARGIN,&
         & ITSLOTS)
      CALL GSTATS(1774,1)
    ENDIF
!*AF    CALL CLOSEDB(.TRUE.)  
  ELSEIF (.NOT. LLSCREEN .AND. .NOT. LCANARI .AND. CL_DBNAME == 'ECMA') THEN
!*AF Add matchup in the last trajectory only if ODB_MATCHUP_DIRECT=1
    CALL GET_ENVIRONMENT_VARIABLE('ODB_MATCHUP_DIRECT', CLENV)
    IENV = 0
    IF (CLENV /= ' ') READ(CLENV,*) IENV

    IF (IENV == 1) THEN ! perform incore matchusink and keep database open
      CALL GET_ENVIRONMENT_VARIABLE('MXUP_TRAJ', CLENV)
      IF (CLENV /= ' ') READ(CLENV,*) IMXUPD  !Max number of update
      LLFINTRAJ_ECMA = .TRUE. ! use ECMA for the last trajectory
      LLSINK = .TRUE. 
      WRITE(0,*) 'Last trajectory matchup'
      CALL GSTATS(1777,0)
      CALL MATCHUPDB(-1, LLFINTRAJ_ECMA, .FALSE., LLSINK, IMXUPD)
      CALL GSTATS(1777,1)
    ENDIF

!*AF last trajectory 
  ELSEIF ((LLSCREEN .OR. LCANARI) .AND. CL_DBNAME == 'ECMA') THEN ! To reduce I/O ...
    CALL GET_ENVIRONMENT_VARIABLE('ODB_MERGEODB_DIRECT', CLENV)
    IENV = 0
    IF (CLENV /= ' ') READ(CLENV,*) IENV

    IF (IENV == 1) THEN ! perform incore MERGEODB and keep database open
      LLSAVE    = .TRUE.
      LLSWAPOUT = .FALSE. ! to avoid I/O-burst
      LLFULL = .FALSE. ! default value to make it neutral (anyway useless for merge)

    !-- Reserved no. of updates from MXUP_TRAJ or rely on $NMXUPD in database layout
      CALL GET_ENVIRONMENT_VARIABLE('MXUP_TRAJ', CLENV)
      NRESUPD = INFO(2) ! from OPENDB; the best we can offer as an initial value
      IMXUPD = -1
      IF (CLENV /= ' ') THEN
        READ(CLENV,*) IMXUPD
        NRESUPD = IMXUPD
      ENDIF
  
      !-- Share some settings from CCMA (small change to ifstraj-script required)
      CALL GET_ENVIRONMENT_VARIABLE('ODB_CCMA_TSLOTS', CLENV)
      ITSLOTS = 1
      IF (CLENV /= ' ') READ(CLENV,*) ITSLOTS
      
      CALL GET_ENVIRONMENT_VARIABLE('ODB_CCMA_LEFT_MARGIN', CLENV)
      ILEFT_MARGIN = 0
      IF (CLENV /= ' ') READ(CLENV,*) ILEFT_MARGIN
  
      CALL GET_ENVIRONMENT_VARIABLE('ODB_CCMA_RIGHT_MARGIN', CLENV)
      IRIGHT_MARGIN = 0
      IF (CLENV /= ' ') READ(CLENV,*) IRIGHT_MARGIN
  
      !-- Analysis date & time (note: NANTIM & NANDAT not available at this stage yet !!)
      IF (LL_ECMWF) THEN
        CALL GET_ENVIRONMENT_VARIABLE('BASETIME', CLENV) ! Format: YYYYMMDDHH --> dat=YYYYMMDD, tim=HH * 10000
        IF (CLENV /= ' ') THEN
          READ(CLENV,'(i8,i2)') INANDAT, INANTIM
          INANTIM = INANTIM * 10000
        ELSE
          WRITE(NULERR,*) 'READOBA: Warning : BASETIME environment variable not defined !'
          INANDAT = -1
          INANTIM = -1
        ENDIF
      ELSE  ! meteo-france lecture directe sur la base
        IRET=0
        CALL GSTATS(1791,0)
        CALL GETDB('TIME_INFO',0,IRET,INFO,0,-1,-1,-1,-1,-1,-1)
        INANDAT = INT(ROBDDR(1, MDB_ANDATE_AT_DESC))  ! because andate@desc is the same for all rows
        INANTIM = INT(ROBDDR(1, MDB_ANTIME_AT_DESC))
        I_DATE=INT(ROBDDR(1, MDB_INIDATE_AT_DESC))
        I_TIME=INT(ROBDDR(1, MDB_INITIME_AT_DESC))
        ITSLOTS= INT(ROBDDR(1,MDB_NUMTSL_AT_DESC))
        CALL PUTDB('TIME_INFO',0,IRET,INFO,0)
        CALL GSTATS(1791,1)
        IRET=0
        CALL GETDB('TIME_INFO',1,IRET,INFO,0,-1,-1,-1,-1,-1,-1)
        IF (IRET > 0) THEN
          IF (ILEFT_MARGIN == 0) THEN
            CALL REF_TIME(INANDAT,INANTIM,IREF0)
            CALL REF_TIME(I_DATE,I_TIME,IREF)
            ILEFT_MARGIN = IREF - IREF0
            I_DATE=INT(ROBHDR(IRET, MDB_ENDDATE_AT_TIMESLOT_INDEX)) 
! last row contains last timeslot because it is ordered in time_info.sql
            I_TIME=INT(ROBHDR(IRET, MDB_ENDTIME_AT_TIMESLOT_INDEX))
            CALL REF_TIME(I_DATE,I_TIME,IREF)
            IRIGHT_MARGIN = IREF - IREF0
          ENDIF
        ENDIF
        CALL GSTATS(1791,0)
        CALL PUTDB('TIME_INFO',1,IRET,INFO,0)
        CALL GSTATS(1791,1)
      ENDIF

      !-- dummies --
      INPROCA = NPROC
      INPROCB = 1
      LLDUMMY = .FALSE.
      IDUMMY = 0

      !-- Run incore MERGEODB on already opened ECMA-database
      !   (compare with ../var/writeoba.F90 for CCMA direct creation procedure)
      CALL SHUFFLE_ODB(YDODB,YDGEOMETRY,NULOUT, 'ECMA', 'ECMA',&
       & LLSAVE, LLSWAPOUT,&
       & INANDAT, INANTIM, IMXUPD,&
       & ILEFT_MARGIN, IRIGHT_MARGIN,&
       & ITSLOTS,&
       & INPROCA, INPROCB,&
       & IDUMMY, LLDUMMY, LLDUMMY, .TRUE.) !*AF last argument is true because run in IFS (to call grid_nearest) 

    ENDIF ! if (ienv == 1) then ...
  ENDIF  
ELSE
  CALL ABOR1('READOBA: Undefined ODB_CMA')
ENDIF

LLP = NPRINTLEV >= 1.OR. LALLOPR
IU = NULOUT
ILENDDRS = NLENCD1+NLENCD2

ZDDRS(1:ILENDDRS) = 0
ZDDRS(NCD1NPU)  = INMXUPD  ! We need to initialise NCD1NPU even if empty pool...
IF (LLSCREEN) THEN
  ZDDRS(NCD1NUP) = -1
ELSE
  ZDDRS(NCD1NUP) = 0
ENDIF

CALL GETDB('EXP_INFO', 1, IRET, INFO, 0, -1, -1, -1, -1, -1, -1)  

IF (IRET > 0) THEN
  ZDDRS(NCD1OD)   = ROBHDR(1, MDB_ANDATE_AT_DESC)
  ZDDRS(NCD1OT)   = ROBHDR(1, MDB_ANTIME_AT_DESC)
  ZDDRS(NCD1TSL_NUMSLOTS) = ROBHDR(1, MDB_NUMTSL_AT_DESC)  ! to get the total number of timeslots
  IF (CL_DBNAME == 'ECMA') THEN
    ZDDRS(NCD1NPU)  = ROBHDR(1, MDB_MXUP_TRAJ_AT_DESC) ! to get the number of planned updates 
  ELSE
    ZDDRS(NCD1NPU)  = INMXUPD   ! for CCMA max number of update from ODB was used
  ENDIF
  IRET=0
  CALL PUTDB('EXP_INFO', 1, IRET, INFO, 0)
ENDIF

CALL GETDB('STAT_OBS', 1, IRET, INFO, 0, -1, -1, -1, -1, -1, -1)  

IF (IRET > 0) THEN
  
  ZDDRS(NCD1DR)   = IRET ! total number of reports for the pools of the PE
  ZDDRS(NCD1MOT)  = MAXVAL(ROBHDR(1:IRET,MDBOTP))            ! max(obstype)
  ZDDRS(NCD1TO)   = ZDDRS(NCD1DR)
  DO II=1, IRET
    IOBSTYPE = ROBHDR(II, MDBOTP) 
    IF (IOBSTYPE == NSYNOP)  ZDDRS(NCD1NSY)  =  ZDDRS(NCD1NSY) + 1
    IF (IOBSTYPE == NAIREP)  ZDDRS(NCD1NAI)  =  ZDDRS(NCD1NAI) + 1
    IF (IOBSTYPE == NSATOB)  ZDDRS(NCD1NSA)  =  ZDDRS(NCD1NSA) + 1
    IF (IOBSTYPE == NDRIBU)  ZDDRS(NCD1NDB)  =  ZDDRS(NCD1NDB) + 1
    IF (IOBSTYPE == NTEMP)   ZDDRS(NCD1NTE)  =  ZDDRS(NCD1NTE) + 1
    IF (IOBSTYPE == NPILOT)  ZDDRS(NCD1NPI)  =  ZDDRS(NCD1NPI) + 1
    IF (IOBSTYPE == NPAOB)   ZDDRS(NCD1NPA)  =  ZDDRS(NCD1NPA) + 1
    IF (IOBSTYPE == NSCATT)  ZDDRS(NCD1SC)   =  ZDDRS(NCD1SC)  + 1
    IF (IOBSTYPE == NLIMB)   ZDDRS(NCD1NLM)  =  ZDDRS(NCD1NLM) + 1
    IF (IOBSTYPE == NRALT)   ZDDRS(NCD1NRAL) =  ZDDRS(NCD1NRAL)+ 1
! SATEM obstype
    IF (IOBSTYPE == NSATEM .OR. IOBSTYPE == NALLSKY) THEN
      ICODETYPE = ROBHDR(II,MDB_CODETYPE_AT_HDR)
      IF (ICODETYPE == NSTMCD .OR. ICODETYPE == NSTOVS) THEN
        ZDDRS(NCD1NSM)  =  ZDDRS(NCD1NSM) + 1
      ELSEIF (ICODETYPE == NGTHR2.OR. ICODETYPE == NGTHR1) THEN
        ZDDRS(NCD1NT)   =  ZDDRS(NCD1NT) + 1
      ELSEIF (ICODETYPE == NGTHRB)                     THEN
        ZDDRS(NCD1NAT)  =  ZDDRS(NCD1NAT) + 1
      ELSEIF (ICODETYPE == NSSMI.OR. ICODETYPE == NSMOS .OR. ICODETYPE == NTCWC) THEN
        ZDDRS(NCD1NSSM) =  ZDDRS(NCD1NSSM) + 1
      ELSEIF (ICODETYPE == NSTRESAT )                    THEN
        ZDDRS(NCD1NRO3) =  ZDDRS(NCD1NRO3) + 1
      ENDIF
    ENDIF
  ENDDO
ENDIF

IRET=0
CALL PUTDB('STAT_OBS', 1, IRET, INFO, 0)

IF(.NOT.ALLOCATED(MOBDD1)) THEN
  ALLOCATE(MOBDD1(NLEND1I))
  IF(LLP)WRITE(IU,9) 'MOBDD1   ',SIZE(MOBDD1   ),SHAPE(MOBDD1   )
  ALLOCATE(MOBDD2(NLEND2I))
  IF(LLP)WRITE(IU,9) 'MOBDD2   ',SIZE(MOBDD2   ),SHAPE(MOBDD2   )
  ALLOCATE(ROBDD1(NLEND1R))
  IF(LLP)WRITE(IU,9) 'ROBDD1   ',SIZE(ROBDD1   ),SHAPE(ROBDD1   )
  ALLOCATE(ROBDD2(NLEND2R))
  IF(LLP)WRITE(IU,9) 'ROBDD2   ',SIZE(ROBDD2   ),SHAPE(ROBDD2   )
ENDIF

CALL GET_ENVIRONMENT_VARIABLE('ODB_PRINT_DDRS', CL_PRINT_DDRS)
IF (CL_PRINT_DDRS == '1') THEN
  WRITE(NULOUT,*) '*** READOBA: print of ddrs on pe#',MYPROC,' ***'
  WRITE(NULOUT,*) 'start of ddr#1:'
  DO J=1,NLENCD1
    WRITE(NULOUT,'(1x,i4,2x,g25.15)') J,ZDDRS(J)
  ENDDO
  WRITE(NULOUT,*) 'start of ddr#2:'
  DO J=NLENCD1+1,NLENCD1+NLENCD2
    WRITE(NULOUT,'(1x,i4,2x,g25.15)') J-NLENCD1,ZDDRS(J)
  ENDDO
  WRITE(NULOUT,*) '*** READOBA: end of print of ddrs on pe#',MYPROC,' ***'
ENDIF

CALL CONVDDR(1,ZDDRS,&
 & MOBDD1(1),ROBDD1(1),COBDD1,&
 & MOBDD2(1),ROBDD2(1),COBDD2)  
!  WRITE(NULOUT,*) 'READOBA: ALLOCATING ZERO LENGTH ROBSAR FOR ODB'

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
!    -------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('READOBA',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE READOBA
