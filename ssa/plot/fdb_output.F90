SUBROUTINE FDB_OUTPUT

#include "tsmbkind.h"

USE YOMSSA   , ONLY : C_FDB_OUTPUT,L_FDB
use yomiod,    ONLY : NOUT


IMPLICIT NONE


! === END OF INTERFACE BLOCK ===
INTERFACE
#include "output.h"
END INTERFACE


if (.not. L_fdb) then
  write(NOUT,*)'FDB_OUTPUT: No FDB-output requested'
  return
endif

write(NOUT,*)'FDB_OUTPUT: Filename="'//trim(adjustl(C_fdb_output))//'"'
call OUTPUT(.TRUE., C_fdb_output)

END SUBROUTINE FDB_OUTPUT
