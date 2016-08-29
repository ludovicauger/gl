SUBROUTINE prtarraydb(kio)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE odbmp, only : ODBMP_myproc
USE yomdb
implicit none
INTEGER(KIND=JPIM),        intent(in) :: kio
REAL(KIND=JPRB) :: ZHOOK_HANDLE
#include "openmp_obs.h"
1000 format(i4,a,8i12)
IF (LHOOK) CALL DR_HOOK('PRTARRAYDB',0,ZHOOK_HANDLE)
if (associated(ROBSU)) then
  write(kio,1000) ODBMP_myproc,': ROBSU         : ',size(ROBSU), shape(ROBSU)
endif
if (associated(ROBHDR)) then
  write(kio,1000) ODBMP_myproc,': ROBHDR        : ',size(ROBHDR), shape(ROBHDR)
endif
if (associated(ROBODY)) then
  write(kio,1000) ODBMP_myproc,': ROBODY        : ',size(ROBODY), shape(ROBODY)
endif
if (associated(SATHDR)) then
  write(kio,1000) ODBMP_myproc,': SATHDR        : ',size(SATHDR), shape(SATHDR)
endif
if (associated(SATPRED)) then
  write(kio,1000) ODBMP_myproc,': SATPRED       : ',size(SATPRED), shape(SATPRED)
endif
if (associated(SATBODY)) then
  write(kio,1000) ODBMP_myproc,': SATBODY       : ',size(SATBODY), shape(SATBODY)
endif
if (associated(MLNKH2B)) then
  write(kio,1000) ODBMP_myproc,': MLNKH2B       : ',size(MLNKH2B), shape(MLNKH2B)
endif
IF (LHOOK) CALL DR_HOOK('PRTARRAYDB',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE prtarraydb
