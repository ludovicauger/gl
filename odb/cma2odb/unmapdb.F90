!-- Turn off DEBUG(UNDEF)-action, even if supplied via -Dux flag
!   To have any effect one must compile with -Ao on VPP
!OPTIONS NODEBUG
SUBROUTINE UNMAPDB(it)
!*** Unmap dynamic MDB-pointers
#include "tsmbkind.h"
USE odbmp   , ONLY : ODBMP_myproc
USE odbshared, ONLY : UNDEFDB_actual
USE YOMDB
IMPLICIT NONE
INTEGER_M, intent(in) :: it
INTEGER_M :: IRETCODE
INTEGER_M :: IUNDEF
logical, save :: first_time = .TRUE.

IF (.not.LUNMAPDB_DO) RETURN
IF (first_time) THEN
  CALL util_igetenv('ODB_UNDEF', UNDEFDB_actual, IUNDEF)
  if (ODBMP_myproc == 1 .and. it == 1) then
 1000 format(1x,a,"0x",z8.8," = ",i12,a,"0x",z8.8," = ",i12)
    write(0,1000)'UNMAPDB: ODB_UNDEF from ',&
                  UNDEFDB_actual,UNDEFDB_actual,&
                 ' to ',IUNDEF,IUNDEF
  endif
  UNDEFDB_actual = IUNDEF
  first_time=.false.
ENDIF
CALL cmdb_reset('*', UNDEFDB_actual, it, IRETCODE)
END SUBROUTINE UNMAPDB
