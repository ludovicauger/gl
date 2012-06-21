!-- Turn off DEBUG(UNDEF)-action, even if supplied via -Dux flag
!   To have any effect one must compile with -Ao on VPP
!OPTIONS NODEBUG
SUBROUTINE UNMAPDB()
!*** Unmap dynamic MDB-pointers
#include "tsmbkind.h"
USE odbmp   , ONLY : ODBMP_myproc
USE YOMDB   , ONLY : UNDEFDB, LUNMAPDB_DO
IMPLICIT NONE
INTEGER_M :: IRETCODE
INTEGER_M, SAVE :: IUNDEF = 0
IF (.not.LUNMAPDB_DO) RETURN
IF (IUNDEF == 0) THEN
  CALL util_igetenv('ODB_UNDEF', UNDEFDB, IUNDEF)
  if (ODBMP_myproc == 1) then
    write(0,1000)'UNMAPDB: ODB_UNDEF from ',UNDEFDB,' to ',IUNDEF
  endif
 1000 format(1x,a,"0x",z8.8,a,"0x",z8.8)
ENDIF
CALL cmdb_reset('*', IUNDEF, IRETCODE)
END SUBROUTINE UNMAPDB
