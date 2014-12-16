SUBROUTINE WRITEOBA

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
IMPLICIT NONE

INTEGER(KIND=JPIM) :: J
INTEGER(KIND=JPIM) :: imxupd
INTEGER(KIND=JPIM) ::   ienv
INTEGER(KIND=JPIM) :: itslots, ileft_margin, iright_margin, ignore_tsl
character(len=20) ::  clenv
CHARACTER(LEN=64) ::  CLNAME
character(len=20) ::  CL_dbname
logical, save :: LLflpcheck = .FALSE.
logical, save :: LLfirst_time = .TRUE.
LOGICAL   :: LLSAVE, LLSWAPOUT, LLFULL
INTEGER(KIND=JPIM) :: inproca, inprocb, iWTMETHOD, inpes_ccma
logical :: LLWTINDEP, LLWTREMAP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "getdb.h"
#include "putdb.h"
#include "abortdb.h"
#include "closedb.h"
#include "swapoutdb.h"
#include "revmatchupdb.h"
#include "store_enda.h"
#include "shuffle_odb.h"
#include "storedb.h"

#include "openmp_obs.h"

!     ------------------------------------------------------------------

!*       1.       INITIAL DEFINITIONS

IF (LHOOK) CALL DR_HOOK('WRITEOBA',0,ZHOOK_HANDLE)

CALL get_environment_variable('ODB_CMA', CL_dbname)
if (CL_dbname == ' ') then
  CALL ABOR1('WRITEOBA: Undefined ODB_CMA')
endif

!*          1.0   CLOSE OBS. FILE

!--ODB
LLSAVE = .TRUE.
LLFULL=.FALSE.

!== fce-calc : do NOT update into the file <-- this is obsolete...
! if (LAVCGL .and. .NOT. (LANOBS)) LLSAVE = .FALSE.

1000 format(i20) ! 20 is the length of the clenv

if (LSCREEN .AND. .NOT.LMONITOR_OBSTATFC) then
!-- Create CCMA directly while in Screening & ECMA is still 
!   (partially perhaps) in memory

  CALL get_environment_variable('ODB_CCMA_CREATE_DIRECT', clenv)
  ienv = 0
  if (clenv /= ' ') read(clenv,1000) ienv

  if (ienv == 1) then
!--   Do create CCMA

    CALL get_environment_variable('ODB_CCMA_TSLOTS', clenv)
    itslots = 1
    if (clenv /= ' ') read(clenv,1000) itslots
    
    CALL get_environment_variable('ODB_CCMA_IGNORE_TSLOTS', clenv)
    ignore_tsl = 0
    if (clenv /= ' ') read(clenv,1000) ignore_tsl
    if (ignore_tsl /= 0) itslots = -abs(itslots)
    
    CALL get_environment_variable('ODB_CCMA_LEFT_MARGIN', clenv)
    ileft_margin = 0
    if (clenv /= ' ') read(clenv,1000) ileft_margin
    
    CALL get_environment_variable('ODB_CCMA_RIGHT_MARGIN', clenv)
    iright_margin = 0
    if (clenv /= ' ') read(clenv,1000) iright_margin

    CALL get_environment_variable('ODB_CCMA_WTMETHOD', clenv)
    iwtmethod = 407 ! Changed from 107 for CY33R1/CY32R4 on 7/11/2007 by SS 
    if (clenv /= ' ') read(clenv,1000) iwtmethod
    
    CALL get_environment_variable('ODB_CCMA_OBS_RANDOMIZE', clenv)
    LLWTREMAP = (clenv == '1')

    CALL get_environment_variable('TO_ODB_FULL', clenv)
    LLFULL = (clenv == '1') ! Expected to be currently .FALSE.

    CALL get_environment_variable('NPES_CCMA', clenv)
    inpes_ccma = 0
    if (clenv /= ' ') read(clenv,1000) inpes_ccma

    !-- When NPES_CCMA is set, then that number of pools will be created
    !   for CCMA.
    !   This allows to run traj0 will less MPI-tasks, and more OpenMP-threads 
    !   (say 2X less & more, respectively)

    if (inpes_ccma > 0) then
      inproca = inpes_ccma
      inprocb = 1
    else
      CALL get_environment_variable('NPROCA', clenv)
      inproca = NPROC
      if (clenv /= ' ') read(clenv,1000) inproca
      
      CALL get_environment_variable('NPROCB', clenv)
      inprocb = 1
      if (clenv /= ' ') read(clenv,1000) inprocb
    endif
    
    CALL GSTATS(1792,0)
    CALL STOREDB(-1) ! Save ECMA (whatever was still in memory; all pools)
    CALL GSTATS(1792,1)

    LLSAVE    = .TRUE.
    LLSWAPOUT = .TRUE.
    imxupd = NRESUPD
    LLWTINDEP = (mod(iwtmethod,100) == 7) ! "7" stands for NSATEM number (hist.reasons)

    CALL SHUFFLE_ODB(NULOUT, 'ECMA', 'CCMA', &
     & LLSAVE, LLSWAPOUT, &
     & NANDAT, NANTIM, imxupd, &
     & ileft_margin, iright_margin, &
     & itslots, &
     & inproca, inprocb, &
     & iWTMETHOD, LLWTINDEP, LLWTREMAP, .TRUE., &
     & force_all=LLFULL) !*AF last argument is true because run from IFS

  endif
elseif (LECMWF .and. CL_dbname == 'ECMA') then ! must be in the last trajectory
!*AF Add revmatchup in the last trajectory if ECMWF...
   CALL get_environment_variable('ODB_REVMATCHUP_DIRECT', clenv)
   ienv = 0
   if (clenv /= ' ') read(clenv,*) ienv

   if (ienv == 1) then ! perform incore revmatchup (update CCMA)
     write(0,*) 'Last trajectory revmatchup' ! remove printouts after debug...
     CALL GSTATS(1775,0)
     CALL revmatchupdb(-1)
     CALL GSTATS(1775,1)
   endif

endif! if (LSCREEN) then ...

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
