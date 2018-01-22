SUBROUTINE abortdb(cdroutine, cdmsg, kcode)
USE PARKIND1  ,ONLY : JPIM     ,JPRD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE odbmp, only : ODBMP_locking
USE odbshared , only : ODB_abort
implicit none
character(len=*), intent(in) :: cdroutine, cdmsg
INTEGER(KIND=JPIM),        intent(in) :: kcode
INTEGER(KIND=JPIM) :: idlock, iret
REAL(KIND=JPRD) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('ABORTDB',0,ZHOOK_HANDLE)
idlock = 2
iret = ODBMP_locking(idlock, 1) ! Whoever comes here first will issue an abort
!!CALL prtarraydb(0)
CALL ODB_abort(cdroutine, cdmsg, kcode, really_abort=.TRUE.)
iret = ODBMP_locking(idlock, 0) ! Never actually released ...
IF (LHOOK) CALL DR_HOOK('ABORTDB',1,ZHOOK_HANDLE)
END SUBROUTINE abortdb
