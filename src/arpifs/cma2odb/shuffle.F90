SUBROUTINE SHUFFLE(YDODB,YDGEOMETRY,MYPROC, NPROC, PID)
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE MPL_MODULE
USE YOMDB
USE PARCMA, ONLY : JPMXUP
USE YOMCT0, ONLY : LECMWF
USE YOMCMA
USE YOMVAR, ONLY : LMONITOR_OBSTATFC
USE DBASE_MOD, ONLY : DBASE

!== This program will, depending on given parameters,
!   shuffle observations across processors to obtain
!   better load balance in subsequent obs. calculations

!   Works for ECMASCR  ==> ECMA (all obs.)
!             ECMA     ==> CCMA (only active obs.)
!             CCMA     ==> ECMA (matchup)
!             CCMA     ==> ECMA (matchup, -s : sink variables only [atovs_pred])
!             ECMA     ==> CCMA (reverse matchup ; if option -m given)
!             ECMA     ==> ECMA    (mergeodb of bufr2odb)
!             ECMASCR  ==> ECMASCR (mergeodb of bufr2odb)

!  If -M (Mandalay) option given, then open input databases
!  here in READONLY mode

!  R. El Khatib 21-Jan-2011 Env.variable TO_ODB_FULL=1 <=> force the selection
!  of all observations in shuffle ECMA->CCMA

IMPLICIT NONE

#include "getactivedb.func.h"

#include "abortdb.intfb.h"
#include "shuffle_odb.intfb.h"
#include "opendb.intfb.h"
#include "setactivedb.intfb.h"
#include "closedb.intfb.h"
#include "matchupdb.intfb.h"
#include "revmatchupdb.intfb.h"
#include "sucmaf.intfb.h"
#include "init_odb_tables.intfb.h"

CLASS(DBASE), INTENT(INOUT)    :: YDODB
TYPE(GEOMETRY), INTENT(IN)     :: YDGEOMETRY
INTEGER(KIND=JPIM), INTENT(IN) :: MYPROC, NPROC, PID
INTEGER(KIND=JPIM) :: NPROCA, NPROCB, LOG_IO
CHARACTER(LEN=20) ::  INBASE, OUTBASE
CHARACTER(LEN=10) ::  CBASETIME
CHARACTER(LEN=4) ::  CFINTRAJ
INTEGER(KIND=JPIM) :: BASEDATE, BASETIME
INTEGER(KIND=JPIM) :: LMARGIN, RMARGIN, NUMTSL, MXUP_TRAJ
INTEGER(KIND=JPIM) :: NUMARGS, J, RC, ERRFLG
LOGICAL :: LLSCREEN, LLMINIM, LLMATCHUP, LLFINTRAJ_ECMA, LLMANDALAY, LLINIT_ODB_TABLES
LOGICAL :: LLINPUTDB_WRITABLE, LL_INTERNAL_ODB2ECMA
LOGICAL :: LLSWAPOUT, LLBUFR2ODB, LLREVMATCHUP, LLSINK, LLIFS
CHARACTER(LEN=256) :: ENV, ARG
INTEGER(KIND=JPIM) :: INFO(2), IRESUPD
INTEGER(KIND=JPIM) :: IWTMETHOD, INUMSUBWIN         ! AF [31/10/2008] inumsubwin - number of subwindows
INTEGER(KIND=JPIM) :: IOBS_AVERAGED
INTEGER(KIND=JPIM) :: I_HANDL
INTEGER(KIND=JPIM) :: I_HANDLE
LOGICAL :: LL_FULLDB  ! =.T. <=> force selection of all observations in shuffle ECMA->CCMA
LOGICAL :: LLWTINDEP, LLWTREMAP, LLIGNORE_TIMESLOTS
REAL(KIND=JPRD) :: ZHOOK_HANDLE

!-- Initialize

IF (LHOOK) CALL DR_HOOK('SHUFFLE',0,ZHOOK_HANDLE)
ERRFLG = 0
NPROCA = NPROC
NPROCB = 1
INBASE = 'none'
OUTBASE = 'none'
CBASETIME = '0000000000' ; BASETIME=0 ! Invalid basetime
LMARGIN = -180
RMARGIN = +180
NUMTSL = -1 ! Means: not defined
CFINTRAJ = 'ECMA'
LLMANDALAY=.FALSE.
MXUP_TRAJ = -1 ! Means: not defined
CALL CODB_GETENV('MXUP_TRAJ',ENV)
IF (ENV /= ' ') READ(ENV,*) MXUP_TRAJ ! a better initial value
LL_INTERNAL_ODB2ECMA = .FALSE.
IWTMETHOD = 107
LLWTINDEP = .TRUE.
LLWTREMAP = .FALSE.
LLIGNORE_TIMESLOTS = .FALSE.
BASEDATE=0
LLREVMATCHUP = .FALSE.
LLSINK = .FALSE.
LLINIT_ODB_TABLES=.FALSE.

NUMARGS = MPL_IARGC()
DO J=1,NUMARGS
  CALL MPL_GETARG(J,ARG)
  IF (ARG(1:2) == '-i') THEN
    INBASE = ARG(3:)
  ELSE IF (ARG(1:2) == '-o') THEN
    OUTBASE = ARG(3:)
  ELSE IF (ARG(1:2) == '-r') THEN
    LLWTREMAP = .TRUE.
  ELSE IF (ARG(1:2) == '-a') THEN
    READ(ARG(3:),*,ERR=99,END=99) NPROCA
  ELSE IF (ARG(1:2) == '-b') THEN
    READ(ARG(3:),*,ERR=99,END=99) NPROCB
  ELSE IF (ARG(1:2) == '-B') THEN
    CBASETIME = ARG(2+1:2+10) ! Extract YYYYMMDDHH only
    READ(CBASETIME(1:8),*,ERR=99,END=99) BASEDATE
    READ(CBASETIME(9:10),*,ERR=99,END=99) BASETIME
    BASETIME = 10000 * BASETIME  ! HH ==> HHmmss i.e. HH0000
  ELSE IF (ARG(1:2) == '-L') THEN
    READ(ARG(3:),*,ERR=99,END=99) LMARGIN
  ELSE IF (ARG(1:2) == '-R') THEN
    READ(ARG(3:),*,ERR=99,END=99) RMARGIN
  ELSE IF (ARG(1:2) == '-T') THEN
    READ(ARG(3:),*,ERR=99,END=99) NUMTSL
  ELSE IF (ARG(1:2) == '-F') THEN
    CFINTRAJ = ARG(3:)
  ELSE IF (ARG(1:2) == '-M') THEN
    LLMANDALAY=.TRUE.
  ELSE IF (ARG(1:2) == '-m') THEN
    LLREVMATCHUP=.TRUE.
  ELSE IF (ARG(1:2) == '-s') THEN
    LLSINK=.TRUE.
  ELSE IF (ARG(1:2) == '-u') THEN
    READ(ARG(3:),*,ERR=99,END=99) MXUP_TRAJ
  ELSE IF (ARG(1:2) == '-P') THEN
    LL_INTERNAL_ODB2ECMA=.TRUE.
  ELSE IF (ARG(1:2) == '-w') THEN
    READ(ARG(3:),*,ERR=99,END=99) IWTMETHOD
  ELSE IF (ARG(1:2) == '-c') THEN          ! AF [31/10/2008] subwindows which means revmatchupdb would have to revert seqno / subseqno
    READ(ARG(3:),*,ERR=99,END=99) INUMSUBWIN
  ELSE IF (ARG(1:2) == '-n') THEN          ! AF [23/06/2011] numberof observations to average (iobs_averaged x iobs_averaged)
    READ(ARG(3:),*,ERR=99,END=99) IOBS_AVERAGED
  ELSE IF (ARG(1:2) == '-t') THEN
    LLINIT_ODB_TABLES=.TRUE.
  ELSE IF (ARG(1:2) == '-f') THEN
    LMONITOR_OBSTATFC = .TRUE.
    WRITE(0,*) 'Shuffle LMONITOR_OBSTATFC is TRUE'
  ELSE
    ERRFLG = ERRFLG + 1
  ENDIF
  CYCLE
  99 CONTINUE
  ERRFLG = ERRFLG + 1
ENDDO

LLIGNORE_TIMESLOTS = (NUMTSL < 0)

LLWTINDEP = (MOD(IWTMETHOD,100) == 7) ! "7" stands for NSATEM number (hist.reasons)

LLFINTRAJ_ECMA = (CFINTRAJ=='ECMA') ! Final trajectory was performed with ECMA ?

L_SWAPOUT = .TRUE.
CALL CODB_GETENV('TO_ODB_SWAPOUT',ENV)
IF (ENV /= ' ') L_SWAPOUT = (TRIM(ENV) == '1')
LLSWAPOUT = L_SWAPOUT

L_CANARI = .FALSE.
CALL CODB_GETENV('TO_ODB_CANARI',ENV)
IF (ENV /= ' ') L_CANARI = (TRIM(ENV) == '1')

L_SETACTIVE = .FALSE.
CALL CODB_GETENV('TO_ODB_SETACTIVE',ENV)
IF (ENV /= ' ') L_SETACTIVE = (TRIM(ENV) == '1')

L_CANALT = .FALSE.
CALL CODB_GETENV('TO_ODB_CANALT',ENV)
IF (ENV /= ' ') L_CANALT = (TRIM(ENV) == '1')

LL_FULLDB = .FALSE.
CALL CODB_GETENV('TO_ODB_FULL',ENV)
IF (ENV /= ' ') LL_FULLDB = (TRIM(ENV) == '1')

LLSCREEN  = (INBASE == 'ECMASCR' .AND. OUTBASE == 'ECMA')
LLMINIM   = (INBASE == 'ECMA'    .AND. OUTBASE == 'CCMA')
IF (LLMINIM .AND. LLREVMATCHUP) LLMINIM = .FALSE. ! ... Just to make it clearer
LLMATCHUP = (INBASE == 'CCMA'    .AND. OUTBASE == 'ECMA')
LLBUFR2ODB =(INBASE == 'ECMA'    .AND. OUTBASE == 'ECMA'   ) .OR.&
           &(INBASE == 'ECMASCR' .AND. OUTBASE == 'ECMASCR') 

IF (LECMWF) THEN
  IF (LLBUFR2ODB) THEN
    IF (NUMTSL < 0) ERRFLG = ERRFLG + 1   ! An attempt to run without -T option ?
  ENDIF
ENDIF

IF (ERRFLG > 0) THEN
  CALL ABORTDB('SHUFFLE','Usage: shuffle'//CHAR(10)//&
   & ' -iinbase -oout_base -anprocA -bnprocB [-uMXUP_TRAJ]'//CHAR(10)//&
   & ' -Bbasetime_in_YYYYMMDDHH -Lleft_margin -Rright_margin'//CHAR(10)//&
   & ' -Tnumber_of_timeslots  (if < 0, then ignore timeslotting in certain processing)'//CHAR(10)//&
   & ' -r(andomize_obs_distribution)'//CHAR(10)//&
   & ' -M  (perform Mandalay-run flavour)'//CHAR(10)//&
   & ' -m  (perform reverse-matchup)'//CHAR(10)//&
   & ' -s  (matchup of sink-variables [atovs_pred] only)'//CHAR(10)//&
   & ' -P(erform internal ECMA-file create)'//CHAR(10)//&
   & ' -F[ECMA|CCMA] (final traj. was done with ECMA or CCMA)'//CHAR(10)//&
   & ' -w <n> (weighting method; default <n>=107)'//CHAR(10)//&
   & ' -t (init_odb_table is called)'//CHAR(10)//&
   & ' -f (forecast diagnostic)'//CHAR(10)//&
   & ' ',ERRFLG) 
ENDIF

IF (MYPROC == 1) THEN
  LOG_IO = 0
ELSE
  LOG_IO = 10
  OPEN(LOG_IO, FILE='/dev/null', STATUS='unknown')
ENDIF

IRESUPD = NRESUPD

IF (MXUP_TRAJ > 0) THEN
  NRESUPD = MIN(MXUP_TRAJ,JPMXUP)
  IF (MYPROC == 1) THEN
    WRITE(LOG_IO,*) 'No. of reserved updates (NRESUPD) temporarely set to ',NRESUPD
  ENDIF
ENDIF

IF (MYPROC == 1) THEN
  WRITE(LOG_IO,*) 'inbase="'//TRIM(INBASE)//'"'
  WRITE(LOG_IO,*) 'outbase="'//TRIM(OUTBASE)//'"'
  WRITE(LOG_IO,*) 'No. of timeslots=',NUMTSL,', mxup_traj=',MXUP_TRAJ
  IF (LLSCREEN .OR. LLMINIM .OR. LLMANDALAY) THEN
    WRITE(LOG_IO,*) 'nprocA, nprocB=',NPROCA,NPROCB
    WRITE(LOG_IO,*) 'randomize obs=',LLWTREMAP
    WRITE(LOG_IO,*) 'ignore timeslots=',LLIGNORE_TIMESLOTS
    WRITE(LOG_IO,*) 'weighting method=',IWTMETHOD
    WRITE(LOG_IO,'(1x,a,i8.8,2x,i6.6)') 'basedate, basetime=', BASEDATE, BASETIME
    WRITE(LOG_IO,*) 'left and right margins=',LMARGIN,  RMARGIN
  ELSE IF (LLMATCHUP) THEN
    WRITE(LOG_IO,*) 'Final trajectory was performed with ECMA [True/False] ? ',&
     & LLFINTRAJ_ECMA 
  ENDIF
ENDIF

LTOVSOH  = .TRUE.
LTOPASS  = .TRUE.
LTO1DVA  = .TRUE.
LTO1DSL  = .TRUE.
LTO1DUL  = .TRUE.
LTOBICO  = .TRUE.
LSSMIOH  = .TRUE.
LSSPASS  = .TRUE.
LSS1DVA  = .TRUE.
LSS1DSL  = .TRUE.
LSS1DUL  = .TRUE.
LATOVOH  = .TRUE.
LATPASS  = .TRUE.
LAT1DVA  = .TRUE.
LAT1DSL  = .TRUE.
LAT1DUL  = .TRUE.
LATBICO  = .TRUE.

CALL SUCMAF(+ABS(MDIDB))

LLIFS = .FALSE. !*AF Standalone tool; not called from IFS ; to forbid call to grid_nearest in shuffle_odb (update_obsdb)
IF (LLMINIM) THEN
  IF (MYPROC == 1) THEN
    IF (LL_FULLDB) THEN
      WRITE(LOG_IO,*) '== *CMA reshuffle (i.e. ALL obs.)'
    ELSE
      WRITE(LOG_IO,*) '== ECMA  ==> CCMA (i.e. only active obs.)'
    ENDIF
  ENDIF
  LLINPUTDB_WRITABLE = .TRUE.
  CALL SHUFFLE_ODB(YDODB, YDGEOMETRY,LOG_IO, INBASE, OUTBASE, LLINPUTDB_WRITABLE, LLSWAPOUT,&
   & BASEDATE, BASETIME, MXUP_TRAJ,&
   & LMARGIN,  RMARGIN,&
   & NUMTSL,&
   & NPROCA, NPROCB,&
   & IWTMETHOD, LLWTINDEP, LLWTREMAP, LLIFS, IOBS_AVERAGED,&
   & FORCE_ALL=LL_FULLDB )
ELSE IF (LLMANDALAY) THEN
  IF (MYPROC == 1) WRITE(LOG_IO,*) '== ECMASCR  ==> ECMA (all obs.; Mandalay-way)'
  INFO(1) = 0 ! The actual no. of pools upon return from OPENDB
  INFO(2) = MXUP_TRAJ ! The actual no. of $NMXUPD as seen by the database
  CALL OPENDB('ECMASCR', 'READONLY', INFO, 2)
  ! Attach dbase object to existing ODB handle:
  !  until ifsobs rollout is complete and OPENDB can be replaced with ifsobs %OPEN()
  I_HANDLE = GETACTIVEDB()
  YDODB%HANDLE = I_HANDLE
  YDODB%FILENAME = "ECMASCR"
  YDODB%READONLY = .FALSE.
  YDODB%INUSE    = .TRUE.

  IF (MXUP_TRAJ == -1 .OR. MXUP_TRAJ > INFO(2)) MXUP_TRAJ = INFO(2)
  IF (MYPROC == 1) WRITE(LOG_IO,*)&
   & '== Mandalay execution: No. of pools upon input (ECMASCR) = ',INFO(1) 
  LLINPUTDB_WRITABLE = .FALSE.
  CALL SHUFFLE_ODB(YDODB, YDGEOMETRY,LOG_IO, INBASE, OUTBASE, LLINPUTDB_WRITABLE, LLSWAPOUT,&
   & BASEDATE, BASETIME, MXUP_TRAJ,&
   & LMARGIN,  RMARGIN,&
   & NUMTSL,&
   & NPROCA, NPROCB,&
   & IWTMETHOD, LLWTINDEP, LLWTREMAP, LLIFS,&
   & FORCE_ALL=LL_FULLDB)
  CALL SETACTIVEDB('ECMASCR')
  CALL CLOSEDB(.FALSE.)
ELSE IF (LLBUFR2ODB) THEN
  IF (MYPROC == 1) WRITE(LOG_IO,*) '== ECMA  ==> ECMA (update all obs.)'
  LLINPUTDB_WRITABLE = .TRUE.
   INFO(1) = 0  ! The actual no. of pools upon return
  CALL OPENDB(INBASE, 'OLD', INFO, 2)
  ! Attach dbase object to existing ODB handle:
  !  until ifsobs rollout is complete and OPENDB can be replaced with ifsobs %OPEN()
  I_HANDLE = GETACTIVEDB()
  YDODB%HANDLE = I_HANDLE
  YDODB%FILENAME = TRIM(INBASE)
  YDODB%READONLY = .FALSE.
  YDODB%INUSE    = .TRUE.

  IF (MXUP_TRAJ == -1) MXUP_TRAJ = INFO(2)

  CALL SHUFFLE_ODB(YDODB,YDGEOMETRY,LOG_IO, INBASE, OUTBASE, LLINPUTDB_WRITABLE, LLSWAPOUT,&
   & BASEDATE, BASETIME, MXUP_TRAJ,&
   & LMARGIN,  RMARGIN,&
   & NUMTSL,&
   & NPROCA, NPROCB,&
   & IWTMETHOD, LLWTINDEP, LLWTREMAP, LLIFS,&
   & FORCE_ALL=LL_FULLDB)
  
  IF (LLINIT_ODB_TABLES) THEN
    CALL INIT_ODB_TABLES(YDGEOMETRY%YRDIMV)
  ENDIF
  CALL CLOSEDB(LLINPUTDB_WRITABLE)

ELSE IF (LLMATCHUP) THEN
  IF (MYPROC == 1) THEN
    WRITE(LOG_IO,*) '== Matchup from CCMA ==> ECMA : LLsink = ',LLSINK
    IF (LL_INTERNAL_ODB2ECMA)&
     & WRITE(LOG_IO,*) '   Matchup follows internal ECMA-file create' 
  ENDIF
  CALL MATCHUPDB(NUMTSL, LLFINTRAJ_ECMA, LL_INTERNAL_ODB2ECMA, LLSINK, MXUP_TRAJ)
ELSE IF (LLREVMATCHUP) THEN
  IF (MYPROC == 1) THEN
    WRITE(LOG_IO,*) '== Reverse matchup from ECMA ==> CCMA'
  ENDIF
  CALL REVMATCHUPDB(NUMTSL)
ELSE
  CALL ABORTDB('SHUFFLE','Invalid input and/or output database(s)',-1)
ENDIF

NRESUPD = IRESUPD
IF (LHOOK) CALL DR_HOOK('SHUFFLE',1,ZHOOK_HANDLE)

END SUBROUTINE SHUFFLE
