PROGRAM MASTER

USE PARKIND1   ,ONLY : JPIM, JPIB, JPRB
USE YOMHOOK    ,ONLY : LHOOK,   DR_HOOK
USE OML_MOD    ,ONLY : OML_INIT_LOCK, OML_MAX_THREADS
USE STACK_MIX  ,ONLY : INIT_STACK
USE YOMABRT    ,ONLY : MAB_LOCK
USE YOMIO_SERV ,ONLY : IO_SERV_C001
#ifdef RS6K
USE YOMERRTRAP ,ONLY : SET_ERR_TRAP
#endif

IMPLICIT NONE

! P. Marguinaud : 01-Jan-2001 : Support for IO server
! R. El Khatib  : 22-Mar-2011 : conditional support for IBM high perf monitoring
! P. Marguinaud : 10-Oct-2013 : Change IO server init & exit routines

REAL(KIND=JPRB) :: ZHOOK_HANDLE
LOGICAL :: LLHOOK_SAVE

#ifdef RS6K
INTEGER(KIND=JPIB) :: IRTC,JI
#endif
LOGICAL :: LLNEMOIO, LLNEMOIOSERVER
INTEGER(KIND=JPIM) :: INEMOCOMM

#include "cnt0.intfb.h"
!#include "couplo4_inimpi.intfb.h"
!#include "couplo4_endmpi.intfb.h"
#include "io_serv_init.intfb.h"
#include "io_serv_exit.intfb.h"
#include "io_serv_run.intfb.h"
#include "ininemoio.intfb.h"
#include "ininemoio2.intfb.h"
#include "endnemoio.intfb.h"

LLHOOK_SAVE = LHOOK
LHOOK = .FALSE.
LLNEMOIOSERVER = .FALSE.
LLNEMOIO = .FALSE.

! OASIS3 or OASIS4 interface must be initialized before any DR_HOOK call.
!CALL COUPLO4_INIMPI

#ifdef WITH_OASIS
CALL INIOASIS3
#endif

#ifdef WITH_NEMO
CALL ININEMOIO(LLNEMOIO,LLNEMOIOSERVER)
#endif

! IO_SERV has to be initialized before any DR_HOOK call.
CALL IO_SERV_INIT (IO_SERV_C001,LLNEMOIOSERVER,INEMOCOMM)

#ifdef WITH_NEMO
IF (.NOT.IO_SERV_C001%LIO_SERV.AND.LLNEMOIO) THEN
   CALL ININEMOIO2(INEMOCOMM)
ENDIF
#endif

#ifdef RS6K
! Must be first for signal handlers
!$OMP PARALLEL DO PRIVATE(JI),SCHEDULE(STATIC,1)
DO JI=1,OML_MAX_THREADS()
  CALL SET_ERR_TRAP
ENDDO
!$OMP END PARALLEL DO 
#endif

LHOOK = LLHOOK_SAVE

IF (IO_SERV_C001%LIO_SERV) THEN

  CALL IO_SERV_RUN (IO_SERV_C001)

ELSEIF(.NOT.LLNEMOIOSERVER) THEN

  IF (LHOOK) CALL DR_HOOK('MASTER',0,ZHOOK_HANDLE)
  CALL INIT_STACK(1)
  
  CALL OML_INIT_LOCK(MAB_LOCK(1))
  
#ifdef IBM_HPM
  CALL HPM_BEGT(99)
#endif

#ifdef RS6K
WRITE(0,'(A,I20)') "JIO1 SYNC time=",IRTC()
#endif

  CALL CNT0
  
#ifdef IBM_HPM
  CALL HPM_ENDT(99)
  CALL HPM_PRNT(99)
#endif
  
  IF (LHOOK) CALL DR_HOOK('MASTER',1,ZHOOK_HANDLE)

ENDIF

! OASIS3 or OASIS4 interface must be finalised after last DR_HOOK call.

IF (.NOT.LLNEMOIOSERVER) THEN

  CALL IO_SERV_EXIT (IO_SERV_C001)

#ifdef WITH_NEMO
  IF(IO_SERV_C001%NPROC_IO==0) CALL ENDNEMOIO
#endif

#ifdef WITH_OASIS
  CALL ENDOASIS3
#endif

!  CALL COUPLO4_ENDMPI

ENDIF

END PROGRAM MASTER
