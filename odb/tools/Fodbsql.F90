PROGRAM fodbsql
USE PARKIND1  ,ONLY : JPIM, JPRB
USE YOMHOOK   ,ONLY : LHOOK, DR_HOOK
implicit none
INTEGER(KIND=JPIM)               :: iret = 0
REAL(KIND=JPRB)                  :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('FODBSQL',0,ZHOOK_HANDLE)
CALL odbsql(iret) ! aux/odbsql.c
IF (LHOOK) CALL DR_HOOK('FODBSQL',1,ZHOOK_HANDLE)
call ec_exit(iret)
END PROGRAM fodbsql
