MODULE odbmp
#include "tsmbkind.h"

USE str, only : sadjustl, sadjustr

IMPLICIT NONE
SAVE
PRIVATE

INTEGER_M, parameter :: ntree = 2

INTEGER_M, parameter :: Success = 0

INTEGER_M, parameter :: rootPE = 1
INTEGER_M, parameter :: comm = 0
INTEGER_M, parameter :: sync = 0
INTEGER_M, parameter :: block = 0

INTEGER_M :: nproc  = 0
INTEGER_M :: myproc = 0
INTEGER_M :: ODBMP_nproc  = 0
INTEGER_M :: ODBMP_myproc = 0
logical :: mp_trace = .FALSE.

INTERFACE ODBMP_global
MODULE PROCEDURE &
     &ODBMP_iglobal       , ODBMP_dglobal       , ODBMP_rglobal       ,&
     &ODBMP_iglobal_2d    , ODBMP_dglobal_2d    , ODBMP_rglobal_2d    ,&
     &ODBMP_iglobal_3d    , ODBMP_dglobal_3d    , ODBMP_rglobal_3d    ,&
     &ODBMP_iglobal_scalar, ODBMP_dglobal_scalar, ODBMP_rglobal_scalar
END INTERFACE

INTERFACE ODBMP_exchange
MODULE PROCEDURE & 
  & ODBMP_iexchange, ODBMP_dexchange, ODBMP_rexchange
END INTERFACE

INTERFACE ODBMP_distribute
MODULE PROCEDURE &
  ODBMP_idistribute, ODBMP_ddistribute, ODBMP_rdistribute
END INTERFACE

PUBLIC :: ODBMP_nproc, ODBMP_myproc
PUBLIC :: ODBMP_abort
PUBLIC :: ODBMP_init
PUBLIC :: ODBMP_end
PUBLIC :: ODBMP_global
PUBLIC :: ODBMP_sync
PUBLIC :: ODBMP_exchange
PUBLIC :: ODBMP_distribute
PUBLIC :: ODBMP_testready
PUBLIC :: ODBMP_locking
PUBLIC :: ODBMP_trace

#define trimadjL(x) trim(sadjustl(x))
#define trimadjR(x) trim(sadjustr(x))

CONTAINS

!---  Private routines ---

!---  Public routines ---

SUBROUTINE ODBMP_trace(trace_on)
implicit none
logical, intent(in) :: trace_on
mp_trace = trace_on
END SUBROUTINE ODBMP_trace

FUNCTION ODBMP_locking(lockid, onoff) RESULT(rc)
USE MPL_MODULE
implicit none
INTEGER_M, intent(in) :: lockid, onoff
INTEGER_M rc, info(2), i
INTEGER_M, parameter :: maxlocks = 64
logical, save :: locks(0:maxlocks) = (/(.FALSE., i=0,maxlocks)/)
INTEGER_M id
rc = 0
if (onoff /= -1) then
  id = lockid
else
  id = 13
endif
if (mp_trace) then
  info(1) = id
  info(2) = onoff
  CALL cODB_trace(-1, 2,'ODBMP_locking', info, size(info))
endif
if (onoff == 1) then
  if (id >= 0 .and. id <= maxlocks) then
    if (.not.locks(id)) CALL mpe_lock(id, rc)
  else
    CALL mpe_lock(id, rc)
  endif
  if (id >= 0 .and. id <= maxlocks) locks(id) = .TRUE.
else if (onoff == 0) then
  if (id >= 0 .and. id <= maxlocks) then
    if (locks(id)) CALL mpe_unlock(id, rc)
  else
    CALL mpe_unlock(id, rc)
  endif  
  if (id >= 0 .and. id <= maxlocks) locks(id) = .FALSE.
else if (onoff == -1) then
!-- A special case: enforce locking/unlocking using lock#13
  if (locks(id)) then  ! Already locked ==> then unlock
    CALL mpe_unlock(id, rc)
    locks(id) = .FALSE.
  else
    CALL mpe_lock(id, rc)
    locks(id) = .TRUE.
  endif
endif
END FUNCTION ODBMP_locking


SUBROUTINE ODBMP_abort(routine, s, code, really_abort)
USE MPL_MODULE
implicit none
character(len=*), intent(in) :: routine
character(len=*), intent(in), optional :: s
INTEGER_M,          intent(in), optional :: code
logical,          intent(in), optional :: really_abort
logical do_abort
character(len=20) errwarn
INTEGER_M :: idummy

errwarn = '*** Error'
do_abort = .TRUE.

if (present(really_abort)) then
  if (.not. really_abort) errwarn = '*** Warning'
  do_abort = really_abort
endif

write(0,*)trim(errwarn)//' in routine "'//trimadjL(routine)//'"'

if (present(s))    write(0,*) trimadjL(s)
if (present(code)) write(0,*) 'Message code =',code

if (do_abort) then
  if (mp_trace) then
    if (present(code)) then
      CALL cODB_trace(-1, 2,'ODBMP_abort:'//trim(routine), idummy, 0)
    else
      CALL cODB_trace(-1, 2,'ODBMP_abort:'//trim(routine), code, 1)
    endif

    CALL cODB_trace_end()
  endif

  if (present(s)) then
    CALL cODB_abort_func(trim(routine)//' : '//trim(s)//char(0))
  else
    CALL cODB_abort_func(trim(routine)//' : '//char(0))
  endif
endif
END SUBROUTINE ODBMP_abort



SUBROUTINE ODBMP_init()
USE MPL_MODULE
implicit none
INTEGER_M :: rc
CALL mpl_init
nproc  = mpl_nproc()
myproc = mpl_myrank()
ODBMP_nproc = nproc
ODBMP_myproc = myproc
CALL  mpl_barrier
END SUBROUTINE ODBMP_init



FUNCTION ODBMP_end() RESULT(rc)
USE MPL_MODULE
implicit none
INTEGER_M :: rc
INTEGER_M, parameter :: iperform = 1
if (mp_trace) then
  CALL cODB_trace(-1, 2,'ODBMP_end',iperform, 1)
endif
CALL mpl_end(KERROR=rc)
END FUNCTION ODBMP_end



SUBROUTINE ODBMP_sync()
USE MPL_MODULE
implicit none
INTEGER_M :: rc
!      write(0,*)'ODBMP_sync: On PE#',myproc
if (nproc > 1) then
  if (mp_trace) then
    CALL cODB_trace(-1, 2,'ODBMP_sync',nproc,1)
  endif
  CALL mpl_barrier
endif
END SUBROUTINE ODBMP_sync



FUNCTION ODBMP_testready(with) RESULT(is_ready)
USE MPL_MODULE
implicit none
INTEGER_M, intent(in) :: with
INTEGER_M :: rc
INTEGER_M, parameter :: msgtag = 1996
INTEGER_M, parameter :: msglen = 1
INTEGER_M :: target, msg, info(4)
INTEGER_M :: recv_count, recv_from, recv_tag
logical is_ready

is_ready = .TRUE.
target = max(1,min(abs(with),nproc))
!      write(0,*)'ODBMP_testready: On PE#',myproc,
!     $     ':',target,':',with
if (target /= myproc) then
  if (with > 0) then
!--   I'll send() an acknowledgement that I'm ready now
    msg = myproc
    if (mp_trace) then
      info(1) = target
      info(2) = msglen
      info(3) = msgtag
      CALL cODB_trace(-1, 2,'ODBMP_testready:send',info,3)
    endif
    CALL mpl_send(msg,kdest=target,ktag=msgtag)
  else if (with < 0) then
!--   I'll wait in recv() until the recipient is ready
    if (mp_trace) then
      info(1) = target
      info(2) = msglen
      info(3) = msgtag
      CALL cODB_trace(-1, 1,'ODBMP_testready:recv',info,3)
    endif
    CALL mpl_recv(msg,ksource=target,ktag=msgtag,&
     &kount=recv_count,kfrom=recv_from,krecvtag=recv_tag,kerror=rc)
    if (mp_trace) then
      info(1) = recv_from
      info(2) = recv_count
      info(3) = recv_tag
      info(4) = rc
      CALL cODB_trace(-1, 0,'ODBMP_testready:recv',info,4)
    endif
    if (rc == Success) rc = recv_count
    is_ready = (&
     &msg == target .and. &
     &recv_from == target .and.&
     &recv_tag == msgtag .and.&
     &rc == 1)
  endif
endif
END FUNCTION ODBMP_testready

#undef INT_VERSION
#undef REAL_VERSION

#define INT_VERSION 4
#include "fodbmp.h"
#undef INT_VERSION

#define REAL_VERSION 8
#include "fodbmp.h"
#undef REAL_VERSION

#define REAL_VERSION 4
#include "fodbmp.h"
#undef REAL_VERSION

END MODULE odbmp
