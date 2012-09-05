!-----------------------------------------------------------------------

SUBROUTINE GOM_SETUP(GOM)

USE PARKIND1
use yomhook,    only : lhook, dr_hook
USE GOM_MOD, ONLY : TYPE_GOM
!---------USE for rd_obs_boxes---------
USE YOMDIMO,  ONLY : NACTIM, NOBNTVBP, NOBTOVBP
USE YOMCT0,   ONLY : NPROC
!---------USE for mkglobstab---------
USE YOMGLOBS, ONLY : TGLOBS
!---------USE for sugoms---------
USE YOMCT0,   ONLY : NCONF
USE YOMVAR,   ONLY : LAEOLUSAMD
!---------USE for suobb and suobb_tlad---------
USE YOMOBS,   ONLY : NOBSHOR
!--------------------------------

TYPE(TYPE_GOM), INTENT(INOUT) :: GOM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "rd_obs_boxes.intfb.h"
#include "mkglobstab.intfb.h"
#include "suobsaddr.intfb.h"
#include "sugoms.intfb.h"

IF (LHOOK) CALL DR_HOOK('GOM_SETUP',0,ZHOOK_HANDLE)

!yt write(0,*)'GREPYT: entering GOM_SETUP'

!---------RD_OBS_BOXES Section--------------
NACTIM=13                  ! set in obadat in IFS
IF(.NOT.ALLOCATED(NOBNTVBP)) allocate(NOBNTVBP(NPROC))  ! allocated in sudimo in IFS
IF(.NOT.ALLOCATED(NOBTOVBP)) allocate(NOBTOVBP(NPROC))  ! allocated in sudimo in IFS
!YT  LTOVSCV=.true.             ! set =T in suvar for NCONF=1 in IFS
CALL RD_OBS_BOXES()        ! called from obadat in IFS
!-----------------------------------------------

ALLOCATE(GOM%GLOB)

!---------MKGLOBSTAB Section--------------
CALL MKGLOBSTAB(GOM%GLOB,LDOOPS=.TRUE.)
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
END SUBROUTINE GOM_SETUP

!-----------------------------------------------------------------------
