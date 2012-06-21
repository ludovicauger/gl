MODULE odbmp
USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE str, only : sadjustl, sadjustr

IMPLICIT NONE
SAVE
PRIVATE

#ifndef USE_CTRIM
#define ctrim(x) x
#define CTRIM(x) x
#endif

INTEGER(KIND=JPIM), parameter :: ntree = 2

INTEGER(KIND=JPIM), parameter :: Success = 0

INTEGER(KIND=JPIM), parameter :: rootPE = 1
INTEGER(KIND=JPIM), parameter :: comm = 0
INTEGER(KIND=JPIM), parameter :: sync = 0
INTEGER(KIND=JPIM), parameter :: block = 0

INTEGER(KIND=JPIM) :: ODBMP_nproc  = 0
INTEGER(KIND=JPIM) :: ODBMP_myproc = 0
logical :: mp_trace = .FALSE.

INTERFACE ODBMP_global
MODULE PROCEDURE &
     &ODBMP_iglobal       , ODBMP_dglobal       , &
     &ODBMP_iglobal_2d    , ODBMP_dglobal_2d    , &
     &ODBMP_iglobal_3d    , ODBMP_dglobal_3d    , &
     &ODBMP_iglobal_scalar, ODBMP_dglobal_scalar
END INTERFACE

INTERFACE ODBMP_exchange1
MODULE PROCEDURE & 
  & ODBMP_iexchange1, ODBMP_dexchange1
END INTERFACE

INTERFACE ODBMP_exchange2
MODULE PROCEDURE & 
  & ODBMP_iexchange2, ODBMP_dexchange2
END INTERFACE

INTERFACE ODBMP_distribute
MODULE PROCEDURE &
  ODBMP_idistribute, ODBMP_ddistribute
END INTERFACE

PUBLIC :: ODBMP_nproc, ODBMP_myproc
PUBLIC :: ODBMP_abort
PUBLIC :: ODBMP_init
PUBLIC :: ODBMP_end
PUBLIC :: ODBMP_global
PUBLIC :: ODBMP_sync
PUBLIC :: ODBMP_exchange1
PUBLIC :: ODBMP_exchange2
PUBLIC :: ODBMP_distribute
PUBLIC :: ODBMP_testready
PUBLIC :: ODBMP_locking
PUBLIC :: ODBMP_trace
PUBLIC :: ODBMP_physproc
PUBLIC :: ODBMP_setup_exchange
PUBLIC :: ODBMP_HELBER

#define trimadjL(x) trim(sadjustl(x))
#define trimadjR(x) trim(sadjustr(x))

CONTAINS

!---  Private routines ---

!---  Public routines ---

SUBROUTINE ODBMP_HELBER(C)
!- A helper routine (with mispelling ;-)
IMPLICIT NONE
CHARACTER(LEN=*),INTENT(IN) :: C
CHARACTER*10 CTIME
LOGICAL, SAVE :: FIRST_CALL = .TRUE.
LOGICAL, SAVE :: FIRST_TIME = .TRUE.
INTEGER(KIND=JPIM), SAVE :: HELBER_ON = 0
REAL(KIND=JPRB), SAVE :: LAST = 0
INTEGER(KIND=JPIM), SAVE :: MONITOR = 999
REAL(KIND=JPRB) THIS, DELTA
INTEGER(KIND=JPIM) HH, MM
IF (FIRST_CALL) THEN
  CALL ODBMP_init(LDsync=.FALSE.)
  CALL UTIL_IGETENV('ODB_HELBER', 0, HELBER_ON)
  IF (HELBER_ON == -1) HELBER_ON = ODBMP_MYPROC
  IF (HELBER_ON == ODBMP_MYPROC) THEN
    CALL UTIL_IGETENV('ODB_HELBER_MONITOR', 999, MONITOR)
    write(0,*)'ODBMP_HELBER: Activated on PE#',HELBER_ON,&
              ' : MONITOR-threshold=',MONITOR,' sec'
  ENDIF
  FIRST_CALL = .FALSE.
ENDIF
IF (HELBER_ON == ODBMP_MYPROC) THEN
  CALL DATE_AND_TIME (TIME=CTIME)
  READ(CTIME,'(I2,I2,F6.0)') HH, MM, THIS
  THIS = HH * 3600 + MM * 60 + THIS
  IF (FIRST_TIME) THEN
    LAST = THIS
    FIRST_TIME = .FALSE.
  ENDIF
  DELTA = THIS - LAST
  WRITE(0,'(I4,":",A,F7.3,A)') &
      ODBMP_MYPROC, 'HELBER: ['//CTIME//':',DELTA,'] '//C
#ifdef RS6K
  IF (DELTA > MONITOR) CALL XL__TRBK()
#endif
  LAST = THIS
ENDIF
END SUBROUTINE ODBMP_HELBER

FUNCTION ODBMP_physproc(x) RESULT(physproc)
INTEGER(KIND=JPIM), intent(in) :: x
INTEGER(KIND=JPIM) :: physproc
!physproc = min(max(1,mod(x-1,ODBMP_nproc)+1),ODBMP_nproc)
physproc = mod(x-1,ODBMP_nproc)+1
END FUNCTION ODBMP_physproc


FUNCTION ODBMP_setup_exchange(opponent, start_proc) &
         RESULT(n)
!-- Setup tournament table approach in order to exchange
!   messages with pairs of processors simultaneously
USE MPL_MODULE
implicit none
INTEGER(KIND=JPIM), intent(out) :: opponent(:)
INTEGER(KIND=JPIM), intent(in), OPTIONAL :: start_proc
INTEGER(KIND=JPIM) :: k, n, istart_proc

CALL MPL_TOUR_TABLE(opponent,KEVEN=n)

if (present(start_proc)) then
  istart_proc = start_proc
else
  istart_proc = 0
endif

do k=1,n
  if (opponent(k) > 0 .and. opponent(k) <= ODBMP_nproc) then
    opponent(k) = opponent(k) + istart_proc
  else
    opponent(k) = -1
  endif
enddo
END FUNCTION ODBMP_setup_exchange


SUBROUTINE ODBMP_trace(trace_on)
implicit none
logical, intent(in) :: trace_on
mp_trace = trace_on
END SUBROUTINE ODBMP_trace

FUNCTION ODBMP_locking(lockid, onoff) RESULT(rc)
USE MPL_MODULE
implicit none
INTEGER(KIND=JPIM), intent(in) :: lockid, onoff
INTEGER(KIND=JPIM) rc, info(2), i
INTEGER(KIND=JPIM), parameter :: maxlocks = 64
logical, save :: locks(0:maxlocks) = (/(.FALSE., i=0,maxlocks)/)
INTEGER(KIND=JPIM) id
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
INTEGER(KIND=JPIM),          intent(in), optional :: code
logical,          intent(in), optional :: really_abort
logical do_abort
character(len=20) errwarn
INTEGER(KIND=JPIM) :: idummy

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
      CALL cODB_trace(-1, 2,'ODBMP_abort:'//routine, idummy, 0)
    else
      CALL cODB_trace(-1, 2,'ODBMP_abort:'//routine, code, 1)
    endif

    CALL cODB_trace_end()
  endif

#ifdef RS6K
  CALL XL__TRBK()
#endif

  if (present(s)) then
    CALL cODB_abort_func(trim(routine)//' : '//trim(s)//char(0))
  else
    CALL cODB_abort_func(trim(routine)//' : '//char(0))
  endif
endif
END SUBROUTINE ODBMP_abort



SUBROUTINE ODBMP_init(LDsync)
USE MPL_MODULE
implicit none
logical, intent(in), optional :: LDsync
INTEGER(KIND=JPIM) :: rc
logical, save :: first_time = .TRUE.
if (first_time) then
  CALL mpl_init
  ODBMP_nproc = mpl_nproc()
  ODBMP_myproc = mpl_myrank()
  if (present(LDsync)) then
    if (LDsync) CALL ODBMP_sync()
  else
    CALL ODBMP_sync()
  endif
  first_time = .FALSE.
endif
END SUBROUTINE ODBMP_init



FUNCTION ODBMP_end() RESULT(rc)
USE MPL_MODULE
implicit none
INTEGER(KIND=JPIM) :: rc
INTEGER(KIND=JPIM), parameter :: iperform = 1
if (mp_trace) then
  CALL cODB_trace(-1, 2,'ODBMP_end',iperform, 1)
endif
CALL mpl_end(KERROR=rc)
END FUNCTION ODBMP_end



SUBROUTINE ODBMP_sync(where)
USE MPL_MODULE
implicit none
INTEGER(KIND=JPIM), intent(in), optional :: where
INTEGER(KIND=JPIM) :: rc, trace_data(2), trace_len
!      write(0,*)'ODBMP_sync: On PE#',ODBMP_myproc
if (ODBMP_nproc > 1) then
  if (mp_trace) then
    trace_len = 0
    trace_len = trace_len + 1
    trace_data(trace_len) = ODBMP_nproc
    if (present(where)) then
      trace_len = trace_len + 1
      trace_data(trace_len) = where
    endif
    CALL cODB_trace(-1, 2,'ODBMP_sync',trace_data,trace_len)
  endif
  CALL mpl_barrier
endif
END SUBROUTINE ODBMP_sync



FUNCTION ODBMP_testready(with) RESULT(is_ready)
USE MPL_MODULE
implicit none
INTEGER(KIND=JPIM), intent(in) :: with
INTEGER(KIND=JPIM) :: rc
INTEGER(KIND=JPIM), parameter :: msgtag = 1996
INTEGER(KIND=JPIM), parameter :: msglen = 1
INTEGER(KIND=JPIM) :: target, msg, info(4)
INTEGER(KIND=JPIM) :: recv_count, recv_from, recv_tag
logical is_ready

is_ready = .TRUE.
target = max(1,min(abs(with),ODBMP_nproc))
!      write(0,*)'ODBMP_testready: On PE#',ODBMP_myproc,
!     $     ':',target,':',with
if (target /= ODBMP_myproc) then
  if (with > 0) then
!--   I'll send() an acknowledgement that I'm ready now
    msg = ODBMP_myproc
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
#include "fodbmp1.h"
#include "fodbmp2.h"
#undef INT_VERSION

#define REAL_VERSION 8
#include "fodbmp.h"
#include "fodbmp1.h"
#include "fodbmp2.h"
#undef REAL_VERSION

END MODULE odbmp
