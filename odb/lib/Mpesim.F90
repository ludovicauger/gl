
!--   Dummy MPE-lib to resolve unsatisfied externals in 1-proc simulations


subroutine mpe_init(ltrace, rc)
#include "tsmbnice.h"
implicit none
logical ltrace
INTEGER_M :: rc
rc = 0
end subroutine mpe_init

subroutine mpe_send(v, len_v, datatype,to, msgtag,comm, sync, block,rc)
#include "tsmbnice.h"
implicit none
INTEGER_M :: len_v, v(len_v), datatype, to, msgtag
INTEGER_M :: comm, sync, block
INTEGER_M :: rc
rc = 0
end subroutine mpe_send

subroutine mpe_broadcast(v, len_v, datatype,&
           &root, msgtag,&
           &comm, sync, block,&
           &rc)
#include "tsmbnice.h"
implicit none
INTEGER_M :: len_v, v(len_v), datatype, root, msgtag
INTEGER_M :: comm, sync, block
INTEGER_M :: rc
rc = 0
end subroutine mpe_broadcast

subroutine mpe_recv(v, len_v, datatype,&
           &from, msgtag,&
           &comm, sync, block,&
           &recv_count, recv_from, recv_tag,&
           &rc)
#include "tsmbnice.h"
implicit none
INTEGER_M :: len_v, v(len_v), datatype, from, msgtag
INTEGER_M :: comm, sync, block
INTEGER_M :: recv_count, recv_from, recv_tag
INTEGER_M :: rc
recv_count = len_v
recv_from = from
recv_tag = msgtag
rc = 0
end subroutine mpe_recv

function mpe_nproc()
#include "tsmbnice.h"
implicit none
INTEGER_M :: mpe_nproc
mpe_nproc = 1
end function mpe_nproc

function mpe_myrank()
#include "tsmbnice.h"
implicit none
INTEGER_M :: mpe_myrank
mpe_myrank = 1
end function mpe_myrank

subroutine mpe_barrier(rc)
#include "tsmbnice.h"
implicit none
INTEGER_M :: rc
rc = 0
end subroutine mpe_barrier

subroutine mpe_end(rc)
#include "tsmbnice.h"
implicit none
INTEGER_M :: rc
rc = 0
end subroutine mpe_end

subroutine mpei_abort(str)
#include "tsmbnice.h"
implicit none
character(len=*) str
write(0,*) 'Simulated MPEI_ABORT called'
call exit(1)
end subroutine mpei_abort

subroutine mpe_lock(id,rc)
#include "tsmbnice.h"
implicit none
INTEGER_M :: id, rc
rc = 0
end subroutine mpe_lock

subroutine mpe_unlock(id,rc)
#include "tsmbnice.h"
implicit none
INTEGER_M :: id, rc
rc = 0
end subroutine mpe_unlock
