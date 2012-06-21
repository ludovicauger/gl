SUBROUTINE cODB_idistribute(s, slen, with, rc)
#include "tsmbkind.h"
USE odbmp, only : ODBMP_distribute
implicit none
INTEGER_M, intent(in)    :: slen, with
INTEGER_M, intent(inout) :: s(slen)
INTEGER_M, intent(out)   :: rc
CALL ODBMP_distribute(s, slen, with, rc)
END SUBROUTINE cODB_idistribute

SUBROUTINE codb_distribute_str(s, func, with, rc)
#include "tsmbkind.h"
USE odbshared, only : ODB_SIZEOF_INT
implicit none
INTEGER_M, intent(in)  :: with
INTEGER_M, intent(out) :: rc
character(len=*), intent(inout) :: s
external func
INTEGER_M, parameter :: sizeof_int = ODB_SIZEOF_INT
INTEGER_M :: slen, xlen
INTEGER_M, allocatable :: x(:)
slen = len(s)
xlen = (slen+sizeof_int-1)/sizeof_int
allocate(x(xlen))
call ctransfer(1,1,s,x)
CALL func(x, xlen, with, rc)
call ctransfer(-1,1,s,x)
deallocate(x)
if (rc == xlen) rc = slen
END SUBROUTINE codb_distribute_str

SUBROUTINE codb_distribute_vecstr(s, func, with, dim2len, rc)
#include "tsmbkind.h"
USE odbshared, only : ODB_SIZEOF_INT
implicit none
INTEGER_M, intent(in)  :: with, dim2len
INTEGER_M, intent(out) :: rc
character(len=*), intent(inout) :: s(dim2len)
external func
INTEGER_M, parameter :: sizeof_int = ODB_SIZEOF_INT
INTEGER_M :: slen, xlen
INTEGER_M, allocatable :: x(:)
slen = len(s) * dim2len
xlen = (slen+sizeof_int-1)/sizeof_int
allocate(x(xlen))
call ctransfer(1,dim2len,s,x)
CALL func(x, xlen, with, rc)
call ctransfer(-1,dim2len,s,x)
deallocate(x)
if (rc == xlen) rc = slen
END SUBROUTINE codb_distribute_vecstr
