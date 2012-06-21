SUBROUTINE init_odbtools()

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE yomvar, only : NUPTRA
USE YOMCT0B, ONLY : LECMWF

implicit none

character(len=256) :: env
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-- Set NUPTRA to a large negative number to indicate that a translator
!   is in concern.
!   This number is then used in ctxinitdb() as a trigger

IF (LHOOK) CALL DR_HOOK('INIT_ODBTOOLS',0,ZHOOK_HANDLE)
NUPTRA = -9999

!-- Set LECMWF-flag, since we don't have access to NAMELISTs here

LECMWF=.true.
call codb_getenv('TO_ODB_ECMWF',env)
if (env /= ' ') LECMWF = (trim(env) == '1')
IF (LHOOK) CALL DR_HOOK('INIT_ODBTOOLS',1,ZHOOK_HANDLE)

END SUBROUTINE init_odbtools
