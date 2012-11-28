MODULE FIELDS_INTERP_MOD

USE PARKIND1
use yomhook,    only : lhook, dr_hook
use fields_mod, only : fields, fields_set, fields_save
use locations_mod
use variables_mod

IMPLICIT NONE
PRIVATE
PUBLIC :: FIELDS_INTERP, FIELDS_INTERP_TL, FIELDS_INTERP_AD

!-----------------------------------------------------------------------
CONTAINS
!-----------------------------------------------------------------------

SUBROUTINE FIELDS_INTERP(FLD, LOCS, GOM)

USE YOMECTAB, ONLY : YECVAR
USE GOM_MOD, ONLY : TYPE_GOM
USE YOMVAR,   ONLY : NUPTRA, LMODERR
USE YOMOBS,   ONLY : LSLREJ
USE YOMCT0,   ONLY : LOBSC1, LOBSREF, NCONF
USE YOMGFL,   ONLY : GFL
USE YOMOBS,   ONLY : NOBSHOR
USE YOMGMV,   ONLY : GMV, GMVS, NDIMGMV
USE SURFACE_FIELDS_MIX, ONLY : &
    & SP_SB, SP_SG, SP_RR, SP_X2, SP_CI, SP_CL, &
    & SD_VX, SD_VV, SD_VF, SD_VD, SD_WS

type(fields), intent(inout)      :: fld
type(locations), intent(in)      :: locs
TYPE(TYPE_GOM), INTENT(INOUT) :: GOM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM) :: I 

#include "cobsall.intfb.h"

IF (LHOOK) CALL DR_HOOK('FIELDS_INTERP_MOD:FIELDS_INTERP',0,ZHOOK_HANDLE)

call fields_set(fld)

NOBSHOR=201
YECVAR%NTSLOTNO=2
YECVAR%NTSLOTNOS=1
YECVAR%NTSLOTNOE=2
LSLREJ=.true.
LMODERR=.false.
NUPTRA=0
LOBSC1=.true.
LOBSREF=.false.
CALL GSTATS(8,0) ! Enables "CALL GSTATS(8,2) in COBSALL

DO I=1,2
  ! In the IFS now, COBSALL needs to be called twice
  CALL COBSALL(NDIMGMV,GOM,YECVAR,GFL,GMV,GMVS,&
    & SP_SB,SP_SG,SP_RR,SP_CL,SP_X2,SP_CI,&
    & SD_VF,SD_VV,SD_VD,SD_WS,SD_VX,&
    & LDGP_DONE=(I==2),LDAFTER_GP_MODEL=(I==2))
ENDDO

CALL GSTATS(8,1) ! Enables "CALL GSTATS(8,2) in COBSALL

call fields_save(fld)

IF (LHOOK) CALL DR_HOOK('FIELDS_INTERP_MOD:FIELDS_INTERP',1,ZHOOK_HANDLE)
END SUBROUTINE FIELDS_INTERP

!-----------------------------------------------------------------------

SUBROUTINE FIELDS_INTERP_TL(FLD, LOCS, YDGOM)

USE YOMECTAB, ONLY : YECVAR
USE GOM_MOD , ONLY : TYPE_GOM
USE YOMVAR,   ONLY : NUPTRA, LMODERR
USE YOMOBS,   ONLY : LSLREJ, NOBSHOR
USE YOMCT0,   ONLY : LOBSC1, LOBSREF, NCONF
USE YOMVRTL,  ONLY : LOBSTL
USE YOMGFL,   ONLY : GFL
USE YOMGMV,   ONLY : GMV,GMVS
USE SURFACE_FIELDS_MIX, ONLY : SD_VD

type(fields), intent(inout)      :: fld
type(locations), intent(in)      :: locs
TYPE(TYPE_GOM)   , INTENT(INOUT) :: YDGOM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM) :: I 

#include "cobsalltl.intfb.h"

IF (LHOOK) CALL DR_HOOK('FIELDS_INTERP_MOD:FIELDS_INTERP_TL',0,ZHOOK_HANDLE)

call fields_set(fld)

YECVAR%NTSLOTNO=1
YECVAR%NTSLOTNOS=1
YECVAR%NTSLOTNOE=1
LSLREJ=.true.
LMODERR=.false.
NOBSHOR=201  
NUPTRA=0
LOBSC1=.false.       ! to set LL5=true in cobsall
LOBSREF=.false.      ! ----ditto-------
LOBSTL=.true.

DO I=1,2
  ! In the IFS now, COBSALL needs to be called twice
  CALL COBSALLTL(YDGOM,YECVAR,GFL,GMV,GMVS,SD_VD,&
    & LDGP_DONE=(I==2),LDAFTER_GP_MODEL=(I==2)) 
ENDDO

call fields_save(fld)

IF (LHOOK) CALL DR_HOOK('FIELDS_INTERP_MOD:FIELDS_INTERP_TL',1,ZHOOK_HANDLE)
END SUBROUTINE FIELDS_INTERP_TL

!---------------------------------------------------------------------

SUBROUTINE FIELDS_INTERP_AD(FLD, LOCS, YDGOM)

USE YOMECTAB, ONLY : YECVAR
USE GOM_MOD , ONLY : TYPE_GOM
USE YOMVAR,   ONLY : NUPTRA, LMODERR
USE YOMOBS,   ONLY : LSLREJ
USE YOMCT0,   ONLY : LOBSC1, LOBSREF, NCONF
USE YOMVRTL,  ONLY : LOBSTL
USE YOMOBS,   ONLY : NOBSHOR
USE YOMGFL,   ONLY : GFL
USE YOMGMV,   ONLY : GMV, GMVS
USE SURFACE_FIELDS_MIX, ONLY : SD_VD

type(fields), intent(inout)      :: fld
type(locations), intent(in)      :: locs
TYPE(TYPE_GOM)   , INTENT(INOUT) :: YDGOM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM) :: I 

#include "cobsallad.intfb.h"

IF (LHOOK) CALL DR_HOOK('FIELDS_INTERP_MOD:FIELDS_INTERP_AD',0,ZHOOK_HANDLE)

call fields_set(fld)

LSLREJ=.true.
LMODERR=.false.
NOBSHOR=201  
NUPTRA=0
LOBSC1=.false.       ! to set LL5=true in cobsall
LOBSREF=.false.      ! ----ditto-------
LOBSTL=.true.
YECVAR%NTSLOTNO=1
YECVAR%NTSLOTNOS=1
YECVAR%NTSLOTNOE=1

DO I=2,1,-1
  ! In the IFS now, COBSALL needs to be called twice
  CALL COBSALLAD(YDGOM,YECVAR,GFL,GMV,GMVS,SD_VD,&
    & LDAFTER_GP_MODEL=(I==2)) 
ENDDO

call fields_save(fld)

IF (LHOOK) CALL DR_HOOK('FIELDS_INTERP_MOD:FIELDS_INTERP_AD',1,ZHOOK_HANDLE)
END SUBROUTINE FIELDS_INTERP_AD

!-----------------------------------------------------------------------

END MODULE FIELDS_INTERP_MOD
