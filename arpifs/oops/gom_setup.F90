!-----------------------------------------------------------------------

SUBROUTINE GOM_SETUP(GOM)

USE PARKIND1
use yomhook,    only : lhook, dr_hook
USE GOM_MOD, ONLY : TYPE_GOM
!---------USE for rd_obs_boxes---------
USE YOMDIMO,  ONLY : NACTIM, NOBNTVBP, NOBTOVBP
USE YOMCT0,   ONLY : NCONF
USE YOMMP0,   ONLY : NPROC
!---------USE for sugoms---------
USE YOMVAR,   ONLY : LAEOLUSAMD
!---------USE for suobb and suobb_tlad---------
USE YOMOBS,   ONLY : NOBSHOR
USE YOMDB

!--------------------------------
IMPLICIT NONE
!
TYPE(TYPE_GOM), INTENT(INOUT) :: GOM
INTEGER(KIND=JPIM) :: IRET,INFO(1)
REAL(KIND=JPRB) :: ZINFO(1)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "getdb.h"
#include "putdb.h"
#include "abortdb.h"

#include "rd_obs_boxes.intfb.h"
#include "suobsaddr.intfb.h"
#include "sugoms.intfb.h"
#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('GOM_SETUP',0,ZHOOK_HANDLE)

CALL GETDB('TIME_INFO', 0, IRET, INFO, 0, ZINFO,0,&
 & -1, -1, -1, -1, -1, -1)

!RJ: not compatible with yomdb_defs.h; told ya this will start one day
!RJ write(0,*)'IRET=',IRET,MDB_numtsl_AT_desc,ROBDDR(1,1:)
write(0,*)'IRET=',IRET,MDB_NUMTSL_AT_DESC,ROBDDR(1,1:)
NACTIM=ROBDDR(1,5)
write(0,*)'NACTIM=',NACTIM

CALL PUTDB('TIME_INFO', 0, IRET, INFO, 0, ZINFO, 0)

!---------RD_OBS_BOXES Section--------------
IF(.NOT.ALLOCATED(NOBNTVBP)) allocate(NOBNTVBP(NPROC))  ! allocated in sudimo in IFS
IF(.NOT.ALLOCATED(NOBTOVBP)) allocate(NOBTOVBP(NPROC))  ! allocated in sudimo in IFS
!YT  LTOVSCV=.true.             ! set =T in suvar for NCONF=1 in IFS
CALL RD_OBS_BOXES()        ! called from obadat in IFS
!-----------------------------------------------

!---------SUOBSADDR Section--------------
CALL SUOBSADDR(-1)         ! called from obadat in IFS)
!-------------------------------------

!AJGDB !J  SUGOMS needs to be called twice with GOM for YGOM and YGOM5, but currently only
!AJGDB !J  seems to be called once with YGOM5 from OBSTRAJ_SETUP in oops/obtraj_mod.F90 

!---------SUGOMS Section--------------
IF(NCONF==  1) LAEOLUSAMD=.true.  ! for Traj: Set by suvar from NAMVAR in namelist?
IF(NCONF==131) LAEOLUSAMD=.false. ! for Min: Set by suvar from NAMVAR in namelist
CALL SUGOMS(GOM,.FALSE.) 

IF (LHOOK) CALL DR_HOOK('GOM_SETUP',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE GOM_SETUP

!-----------------------------------------------------------------------
