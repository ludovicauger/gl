SUBROUTINE WRITEOBA(YDODB,YDGEOMETRY)

!**** SUBROUTINE WRITEOBA - WRITE-OUT OF OBS. 

!     PURPOSE
!     -------

!        WRITE-OUT OF CMA ARRAY

!**   INTERFACE
!     ---------

!        CALL WRITEOBA

!        WRITEOBA IS CALLED FROM SUBROUTINE CVA1 ETC.

!     METHOD
!     ------

!     EXTERNALS
!     ---------

!     AUTHOR.
!     -------
!      D. VASILJEVIC   ECMWF     20/01/1992

!**   MODIFICATIONS
!     -------------
!      D.Dent          00-09-01 : MPE to MPL conversion
!      S. Saarinen     02/02/2001 : CCMA can now be created if LSCREEN
!      R. El Khatib    21/01/11 : LLFULL arg to shuffle
!      LF Meunier      14/08/12 : Change in shuffle_odb interface
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LSCREEN, LECMWF
USE YOMMP0   , ONLY : NPROC
USE YOMANA   , ONLY : NANDAT, NANTIM
USE YOMCMA   , ONLY : NRESUPD
USE YOMVAR   , ONLY : LMONITOR_OBSTATFC, LENDA, NUPTRA, MUPTRA
USE YOMDB
USE YOMCMDDR
USE DBASE_MOD, ONLY : DBASE

IMPLICIT NONE

CLASS(DBASE), INTENT(INOUT)  :: YDODB
TYPE(GEOMETRY), INTENT(IN)   :: YDGEOMETRY
INTEGER(KIND=JPIM) :: J
INTEGER(KIND=JPIM) :: IMXUPD
INTEGER(KIND=JPIM) ::   IENV
INTEGER(KIND=JPIM) :: ITSLOTS, ILEFT_MARGIN, IRIGHT_MARGIN, IGNORE_TSL
CHARACTER(LEN=20) ::  CLENV
CHARACTER(LEN=64) ::  CLNAME
CHARACTER(LEN=20) ::  CL_DBNAME
LOGICAL, SAVE :: LLFLPCHECK = .FALSE.
LOGICAL, SAVE :: LLFIRST_TIME = .TRUE.
LOGICAL   :: LLSAVE, LLSWAPOUT, LLFULL
INTEGER(KIND=JPIM) :: INPROCA, INPROCB, IWTMETHOD, INPES_CCMA
LOGICAL :: LLWTINDEP, LLWTREMAP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "getdb.intfb.h"
#include "putdb.intfb.h"
#include "abortdb.intfb.h"
#include "closedb.intfb.h"
#include "swapoutdb.intfb.h"
#include "revmatchupdb.intfb.h"
#include "store_enda.intfb.h"
#include "shuffle_odb.intfb.h"
#include "storedb.intfb.h"

#include "openmp_obs.h"

!     ------------------------------------------------------------------

!*       1.       INITIAL DEFINITIONS

IF (LHOOK) CALL DR_HOOK('WRITEOBA',0,ZHOOK_HANDLE)

CALL GET_ENVIRONMENT_VARIABLE('ODB_CMA', CL_DBNAME)
IF (CL_DBNAME == ' ') THEN
  CALL ABOR1('WRITEOBA: Undefined ODB_CMA')
ENDIF

!*          1.0   CLOSE OBS. FILE

!--ODB
LLSAVE = .TRUE.
LLFULL=.FALSE.

!== fce-calc : do NOT update into the file <-- this is obsolete...
! if (LAVCGL .and. .NOT. (LANOBS)) LLSAVE = .FALSE.

1000 FORMAT(I20) ! 20 is the length of the clenv

IF (LSCREEN .AND. .NOT.LMONITOR_OBSTATFC) THEN
!-- Create CCMA directly while in Screening & ECMA is still 
!   (partially perhaps) in memory

  CALL GET_ENVIRONMENT_VARIABLE('ODB_CCMA_CREATE_DIRECT', CLENV)
  IENV = 0
  IF (CLENV /= ' ') READ(CLENV,1000) IENV

  IF (IENV == 1) THEN
!--   Do create CCMA

    CALL GET_ENVIRONMENT_VARIABLE('ODB_CCMA_TSLOTS', CLENV)
    ITSLOTS = 1
    IF (CLENV /= ' ') READ(CLENV,1000) ITSLOTS
    
    CALL GET_ENVIRONMENT_VARIABLE('ODB_CCMA_IGNORE_TSLOTS', CLENV)
    IGNORE_TSL = 0
    IF (CLENV /= ' ') READ(CLENV,1000) IGNORE_TSL
    IF (IGNORE_TSL /= 0) ITSLOTS = -ABS(ITSLOTS)
    
    CALL GET_ENVIRONMENT_VARIABLE('ODB_CCMA_LEFT_MARGIN', CLENV)
    ILEFT_MARGIN = 0
    IF (CLENV /= ' ') READ(CLENV,1000) ILEFT_MARGIN
    
    CALL GET_ENVIRONMENT_VARIABLE('ODB_CCMA_RIGHT_MARGIN', CLENV)
    IRIGHT_MARGIN = 0
    IF (CLENV /= ' ') READ(CLENV,1000) IRIGHT_MARGIN

    CALL GET_ENVIRONMENT_VARIABLE('ODB_CCMA_WTMETHOD', CLENV)
    IWTMETHOD = 407 ! Changed from 107 for CY33R1/CY32R4 on 7/11/2007 by SS 
    IF (CLENV /= ' ') READ(CLENV,1000) IWTMETHOD
    
    CALL GET_ENVIRONMENT_VARIABLE('ODB_CCMA_OBS_RANDOMIZE', CLENV)
    LLWTREMAP = (CLENV == '1')

    CALL GET_ENVIRONMENT_VARIABLE('TO_ODB_FULL', CLENV)
    LLFULL = (CLENV == '1') ! Expected to be currently .FALSE.

    CALL GET_ENVIRONMENT_VARIABLE('NPES_CCMA', CLENV)
    INPES_CCMA = 0
    IF (CLENV /= ' ') READ(CLENV,1000) INPES_CCMA

    !-- When NPES_CCMA is set, then that number of pools will be created
    !   for CCMA.
    !   This allows to run traj0 will less MPI-tasks, and more OpenMP-threads 
    !   (say 2X less & more, respectively)

    IF (INPES_CCMA > 0) THEN
      INPROCA = INPES_CCMA
      INPROCB = 1
    ELSE
      CALL GET_ENVIRONMENT_VARIABLE('NPROCA', CLENV)
      INPROCA = NPROC
      IF (CLENV /= ' ') READ(CLENV,1000) INPROCA
      
      CALL GET_ENVIRONMENT_VARIABLE('NPROCB', CLENV)
      INPROCB = 1
      IF (CLENV /= ' ') READ(CLENV,1000) INPROCB
    ENDIF
    
    CALL GSTATS(1792,0)
    CALL STOREDB(-1) ! Save ECMA (whatever was still in memory; all pools)
    CALL GSTATS(1792,1)

    LLSAVE    = .TRUE.
    LLSWAPOUT = .TRUE.
    IMXUPD = NRESUPD
    LLWTINDEP = (MOD(IWTMETHOD,100) == 7) ! "7" stands for NSATEM number (hist.reasons)

    CALL SHUFFLE_ODB(YDODB,YDGEOMETRY,NULOUT, 'ECMA', 'CCMA', &
     & LLSAVE, LLSWAPOUT,&
     & NANDAT, NANTIM, IMXUPD,&
     & ILEFT_MARGIN, IRIGHT_MARGIN,&
     & ITSLOTS,&
     & INPROCA, INPROCB,&
     & IWTMETHOD, LLWTINDEP, LLWTREMAP, .TRUE.,&
     & FORCE_ALL=LLFULL) !*AF last argument is true because run from IFS

  ENDIF
ELSEIF (LECMWF .AND. CL_DBNAME == 'ECMA') THEN ! must be in the last trajectory
!*AF Add revmatchup in the last trajectory if ECMWF...
   CALL GET_ENVIRONMENT_VARIABLE('ODB_REVMATCHUP_DIRECT', CLENV)
   IENV = 0
   IF (CLENV /= ' ') READ(CLENV,*) IENV

   IF (IENV == 1) THEN ! perform incore revmatchup (update CCMA)
     WRITE(0,*) 'Last trajectory revmatchup' ! remove printouts after debug...
     CALL GSTATS(1775,0)
     CALL REVMATCHUPDB(-1)
     CALL GSTATS(1775,1)
   ENDIF

ENDIF! if (LSCREEN) then ...

IF (LENDA .AND. NUPTRA == MUPTRA) THEN
  ! Keep all the columns we need to keep (to be archived) in every enda table
  CALL STORE_ENDA()
ENDIF

!-- Always SAVE DB (unless database opened as READONLY ;-) by S.Saarinen 12/03/2003
CLNAME='*'

CALL GSTATS(1792,0)
CALL SWAPOUTDB(CLNAME,-1,.TRUE.)
CALL CLOSEDB(LLSAVE)  
CALL GSTATS(1792,1)
WRITE(NULOUT,'('' *** WRITEOBA; DB IS CLOSED '')')
CALL FLUSH(NULOUT)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WRITEOBA',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE WRITEOBA
