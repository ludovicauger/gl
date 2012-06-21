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
implicit none
INTEGER_M, intent(in)  :: with
INTEGER_M, intent(out) :: rc
character(len=*), intent(inout) :: s
external func
INTEGER_M, parameter :: sizeof_int = 4
INTEGER_M :: slen, xlen
INTEGER_M, allocatable :: x(:)
slen = len(s)
xlen = (slen+sizeof_int-1)/sizeof_int
allocate(x(xlen))
#if defined(SUN4) || defined(LINUX)
call ctransfer(1,1,s,x)
#else
x = transfer(s,x)
#endif
CALL func(x, slen, with, rc)
#if defined(SUN4) || defined(LINUX)
call ctransfer(-1,1,s,x)
#else
s = transfer(x,s)
#endif
deallocate(x)
END SUBROUTINE codb_distribute_str

SUBROUTINE codb_distribute_vecstr(s, func, with, dim2len, rc)
#include "tsmbkind.h"
implicit none
INTEGER_M, intent(in)  :: with, dim2len
INTEGER_M, intent(out) :: rc
character(len=*), intent(inout) :: s(dim2len)
external func
INTEGER_M, parameter :: sizeof_int = 4
INTEGER_M :: slen, xlen
INTEGER_M, allocatable :: x(:)
slen = len(s) * dim2len
xlen = (slen+sizeof_int-1)/sizeof_int
allocate(x(xlen))
#if defined(SUN4) || defined(LINUX)
call ctransfer(1,dim2len,s,x)
#else
x = transfer(s,x)
#endif
CALL func(x, slen, with, rc)
#if defined(SUN4) || defined(LINUX)
call ctransfer(-1,dim2len,s,x)
#else
s = transfer(x,s)
#endif
deallocate(x)
END SUBROUTINE codb_distribute_vecstr
