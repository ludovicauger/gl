#ifdef RS6K
@PROCESS NOOPTIMIZE NOEXTCHK
#endif
MODULE odb

#include "tsmbkind.h"

USE odbshared ! The shared (mainly internal) stuff
USE odbmp ! The message passing module
USE odbutil ! Misc utilities
USE str, only : toupper, sadjustl, sadjustr
USE odbsort, only : keysort

IMPLICIT NONE
SAVE
PRIVATE

#ifndef USE_CTRIM
#define ctrim(x) x
#define CTRIM(x) x
#endif

#define trimadjL(x) trim(sadjustl(x))
#define trimadjR(x) trim(sadjustr(x))

INTERFACE ODB_put
MODULE PROCEDURE &
  & ODB_dput, ODB_iput
END INTERFACE

INTERFACE ODB_get
MODULE PROCEDURE &
  & ODB_dget, ODB_iget
END INTERFACE

INTERFACE ODB_distribute
MODULE PROCEDURE & 
  & ODB_distribute_str  , ODB_distribute_vecstr, &
  & ODB_distribute_int  , ODB_distribute_vecint, &
  & ODB_distribute_real8, ODB_distribute_vecreal8
END INTERFACE

INTERFACE ODB_ctrlw_sort
MODULE PROCEDURE &
  & ODB_ictrlw_sort, &
  & ODB_dctrlw_sort
END INTERFACE


public :: ODB_open
public :: ODB_load
public :: ODB_store
public :: ODB_select
public :: ODB_cancel
public :: ODB_getsize
public :: ODB_get
public :: ODB_put
public :: ODB_close
public :: ODB_swapout
public :: ODB_addview
public :: ODB_init
public :: ODB_end
public :: ODB_print
public :: ODB_distribute
public :: ODB_pack
public :: ODB_unpack
public :: ODB_gethandle
public :: ODB_get_update_info
public :: ODB_ctrlw_sort
public :: ODB_addpools
public :: ODB_remove

!-- Very dangerous routines; avoid using these two unless you know
!   what you're doing; especially true with ODB_putindices !!
public :: ODB_getindices
public :: ODB_putindices

CONTAINS

SUBROUTINE ODB_getindices(handle, view, table, &
      nrows, ncols, nstart_pos, &
      poolno, indices)
implicit none
INTEGER_M, intent(in) :: handle
character(len=*), intent(in) :: view, table
INTEGER_M, intent(out) :: nrows, ncols
INTEGER_M, intent(in) :: nstart_pos
INTEGER_M, intent(in) :: poolno
INTEGER_M, intent(out), OPTIONAL :: indices(:,:)
INTEGER_M :: idxlen, ipoolno
character(len=maxvarlen), allocatable :: tablez(:)
logical :: is_table, all_tables
INTEGER_M :: ntables, rc, jt
INTEGER_M :: info(8)
character(len=256) clinfo

nrows = 0
ncols = 0

if (check(handle,'ODB_getindices')) then
  is_table = .FALSE.
  if (len(view) >= 1) is_table = (view(1:1) == '@')
  if (is_table) return

  ipoolno = get_poolno(handle, poolno)

  if (ipoolno == -1) then
    CALL ODB_abort('ODB_getindices',&
      &'Specific pool number is missing for '//&
      &'view="'//trim(view)//'", table="'//trim(table)//'"',&
      &ipoolno)
    rc = -1
    return
  endif

  all_tables = .TRUE.
  if (len(table) >= 1) all_tables = (table == '*')

  if (all_tables) then
    ntables = ODB_getnames(handle, view, 'table')
  else
    ntables = 1
  endif

!-- Get minimal dimensions for indices(:,:)-array : nrows x ncols

  rc = ODB_getsize(handle, view, nrows, ncols, poolno=ipoolno)
  ncols = ntables ! ncols re-set (has here a different meaning than usually)

  if (nrows == 0 .or. .not.present(indices)) return

  allocate(tablez(ntables))

  if (all_tables) then
    ntables = ODB_getnames(handle, view, 'table', tablez)
    do jt=1,ntables
      if (tablez(jt)(1:1) == '@') tablez(jt) = tablez(jt)(2:)
    enddo
  else
    if (len(table) >= 2) then
      if (table(1:1) == '@') then
        tablez(1) = table(2:)
      else
        tablez(1) = table
      endif
    else
      tablez(1) = table
    endif
   endif

  idxlen = min(nrows,size(indices, dim=1)-nstart_pos+1)
  ntables = min(ntables,size(indices, dim=2))

  if (db_trace) then
    info(1) = ipoolno
    info(2) = nrows
    info(3) = ncols
    info(4) = nstart_pos
    info(5) = idxlen
    info(6) = ntables
    info(7) = size(indices, dim=1)
    info(8) = size(indices, dim=2)
    clinfo = 'ODB_getindices:'//view
    CALL cODB_trace(handle, -1, clinfo, info, size(info))
  endif

  indices(:,:) = UNDEFDB_actual
  do jt=1,ntables
    CALL codb_getindex( &
      handle, ipoolno, &
      ctrim(view), ctrim(tablez(jt)), &
      idxlen, indices(nstart_pos,jt), &
      rc)
    if (db_trace) then
      info(1) = ipoolno
      info(2) = nstart_pos
      info(3) = idxlen
      info(4) = rc
      info(5) = jt
      clinfo = 'ODB_getindices:'//trim(view)//'['//trim(tablez(jt))//']'
      CALL cODB_trace(handle, -1, clinfo, info, 5)
    endif
    if (rc == -2) cycle
    if (rc /= idxlen) then
      CALL ODB_abort('ODB_getindices',&
        &'codb_getindex failed for '//&
        &'view="'//trim(view)//'", table="'//trim(tablez(jt))// &
        &'"; poolno in message code.',&
        &ipoolno)
      return
    endif
  enddo

  deallocate(tablez)
endif
END SUBROUTINE ODB_getindices


SUBROUTINE ODB_putindices(handle, view, table, &
      nrows, ncols, nstart_pos, &
      poolno, indices)
implicit none
INTEGER_M, intent(in) :: handle
character(len=*), intent(in) :: view, table
INTEGER_M, intent(in) :: nrows, ncols, nstart_pos
INTEGER_M, intent(in) :: poolno
INTEGER_M, intent(in) :: indices(:,:)
INTEGER_M :: idxlen, ipoolno
character(len=maxvarlen), allocatable :: tablez(:)
logical :: is_table, all_tables
INTEGER_M :: ntables, rc, jt
INTEGER_M :: info(8)
character(len=256) clinfo

if (check(handle,'ODB_putindices')) then
  is_table = .FALSE.
  if (len(view) >= 1) is_table = (view(1:1) == '@')
  if (is_table) return

  ipoolno = get_poolno(handle, poolno)

  if (ipoolno == -1) then
    CALL ODB_abort('ODB_putindices',&
      &'Specific pool number is missing for '//&
      &'view="'//trim(view)//'", table="'//trim(table)//'"',&
      &ipoolno)
    rc = -1
    return
  endif

  all_tables = .TRUE.
  if (len(table) >= 1) all_tables = (table == '*')

  if (all_tables) then
    ntables = ODB_getnames(handle, view, 'table')
  else
    ntables = 1
  endif

  allocate(tablez(ntables))

  if (all_tables) then
    ntables = ODB_getnames(handle, view, 'table', tablez)
    do jt=1,ntables
      if (tablez(jt)(1:1) == '@') tablez(jt) = tablez(jt)(2:)
    enddo
  else
    if (len(table) >= 2) then
      if (table(1:1) == '@') then
        tablez(1) = table(2:)
      else
        tablez(1) = table
      endif
    else
      tablez(1) = table
    endif
  endif

  idxlen = min(nrows,size(indices, dim=1)-nstart_pos+1)
  ntables = min(ncols,ntables,size(indices, dim=2))

  if (db_trace) then
    info(1) = ipoolno
    info(2) = nrows
    info(3) = ncols
    info(4) = nstart_pos
    info(5) = idxlen
    info(6) = ntables
    info(7) = size(indices, dim=1)
    info(8) = size(indices, dim=2)
    clinfo = 'ODB_putindices:'//view
    CALL cODB_trace(handle, -1, clinfo, info, size(info))
  endif

  do jt=1,ntables
    CALL codb_putindex( &
      handle, ipoolno, &
      ctrim(view), ctrim(tablez(jt)), &
      idxlen, indices(nstart_pos,jt), &
      rc)
    if (db_trace) then
      info(1) = ipoolno
      info(2) = nstart_pos
      info(3) = idxlen
      info(4) = rc
      info(5) = jt
      clinfo = 'ODB_putindices:'//trim(view)//'['//trim(tablez(jt))//']'
      CALL cODB_trace(handle, -1, clinfo, info, 5)
    endif
    if (rc == 0) cycle
    if (rc /= idxlen) then
      CALL ODB_abort('ODB_putindices',&
        &'codb_putindex failed for '//&
        &'view="'//trim(view)//'", table="'//trim(tablez(jt))//&
        &'"; poolno in message code.',&
        &ipoolno)
      return
    endif
  enddo

  deallocate(tablez)
endif
END SUBROUTINE ODB_putindices


FUNCTION ODB_init(myproc, nproc, pid, ntid, tid) RESULT(rc)
implicit none
INTEGER_M, intent(out), optional :: myproc, nproc, pid
INTEGER_M, intent(out), optional :: ntid, tid
INTEGER_M, external :: get_max_threads, get_thread_id
INTEGER_M :: rc
rc = 0
if (.not. db_initialized) CALL init_db()
if (present(myproc)) myproc = ODBMP_myproc
if (present(nproc)) nproc = ODBMP_nproc
if (present(pid)) CALL cODB_getpid(pid)
if (present(ntid)) ntid = get_max_threads()
if (present(tid)) tid = get_thread_id()
END FUNCTION ODB_init



FUNCTION ODB_end() RESULT(rc)
implicit none
INTEGER_M :: rc
rc = ODBMP_end()
END FUNCTION ODB_end




FUNCTION ODB_close(handle, save) RESULT(rc)
implicit none
INTEGER_M, intent(in)           :: handle
logical, intent(in), optional :: save
INTEGER_M :: rc
INTEGER_M :: j, k, npoolidx
INTEGER_M :: iounit, ntables, glbNpools, locNpools
character(len=maxvarlen), allocatable :: ctable(:)
INTEGER_M :: isave(1), tmp
character(len=dbnamelen) dbname

rc = 0
if (check(handle, 'ODB_close')) then
  isave = 0              ! By default: Do NOT save
  if (present(save)) then
    if (save) isave = 1
  endif
  if (db(handle)%readonly) isave = 0

  dbname = db(handle)%name

  CALL cODB_trace(handle, 1,'ODB_close:'//dbname, isave, 1)

  if (isave(1) == 1) then
    rc = ODB_store(handle)
  endif

!--   Database files altered on any PEs ?
  if (db(handle)%readonly) then
    db(handle)%altered = .FALSE.
  else
    tmp = 0
    if (db(handle)%altered) tmp = 1
    CALL ODBMP_global('MAX', tmp)
    db(handle)%altered = (tmp == 1)
  endif

  if (db(handle)%altered) then
!--   Message-pass obs. data backward, if applicable
    CALL msgpass_obsdata(handle, -1, rc)
!--   Update metadata (on PE#1)
    glbNpools = db(handle)%glbNpools
    ntables   = db(handle)%ntables

    if (ODBMP_myproc == 1) then
!--   Open and write part#1
      CALL cma_open(iounit, dbname, 'w', rc)
      if (rc < 1) then
        CALL ODB_abort('ODB_close',&
         &'Cannot open metadata for DB="'//&
         &trim(dbname)//'"',&
         &rc)
        rc = -1
        return
      endif

      CALL cODB_write_metadata(&
       &handle, iounit, glbNpools, &
       &db(handle)%CreationDT, db(handle)%AnalysisDT,&
       &db(handle)%io_method,&
       &rc)
      if (rc /= ntables) then
        CALL ODB_abort('ODB_close',&
         &'Unable to write metadata (part#1) for DB="'//&
         &trim(dbname)//'"',&
         &rc)
        rc = -2
        return
      endif
    endif

!--   Gather TABLE filesizes (on every PE) and communicate
!     the local contributions to PE#1
    rc = ODB_getnames(handle, '*', 'table')
    if (rc /= ntables) then
      CALL ODB_abort('ODB_close',&
       &'Invalid no. of tables found in DB="'//&
       &trim(dbname)//'"',&
       &rc)
      rc = -3
    endif

!!    allocate(ctable(ntables))
!!    rc = ODB_getnames(handle, '*', 'table', ctable)

!!    do j=1,glbNpools
!!      if (ODBMP_physproc(j) /= ODBMP_myproc) then
!!        db(handle)%fsize(j,:) = 0
!!      endif
!!    enddo

    locNpools = db(handle)%locNpools
!!    do j=1,locNpools
!!      npoolidx = db(handle)%poolidx(j)
!!      do k=1,ntables
!!        CALL cODB_tablesize(&
!!         &trim(dbname), trim(ctable(k)(2:)), npoolidx, rc)
!!        if (rc >= 0) db(handle)%fsize(npoolidx,k) = rc
!!      enddo
!!    enddo

!!    deallocate(ctable)

!!    CALL ODBMP_global('MAX', db(handle)%fsize)

    if (ODBMP_myproc == 1) then
!--   Write part#2 
      CALL cODB_write_metadata2(&
       &handle, iounit, glbNpools, ntables,&
!!       &db(handle)%fsize(1,1), &
       &rc)
      if (rc /= ntables) then
        CALL ODB_abort('ODB_close',&
         &'Unable to write metadata (part#2) for DB="'//&
         &trim(dbname)//'"',&
         &rc)
        rc = -4
        return
      endif
!--   Write part#3 (set variables)
      CALL cODB_write_metadata3(handle, iounit, rc)
      if (rc < 0) then
        CALL ODB_abort('ODB_close',&
         &'Unable to write metadata (part#3) for DB="'//&
         &trim(dbname)//'"',&
         &rc)
        rc = -5
        return
      endif
!-- Close
      CALL cma_close(iounit, rc)
    endif
  endif                  ! if (db(handle)%altered)

  CALL cODB_close(handle, 0, rc)

  if (rc < 0) then
    CALL ODB_abort('ODB_close(cODB_close)',&
     &'Unable to close DB="'//&
     &trim(dbname)//'"',&
     &rc)
    return
  endif

  CALL newio_end32(handle, rc)
  if (rc < 0) then
    CALL ODB_abort('ODB_close(newio_end32)',&
     &'Error in finishing DB-I/O="'//&
     &trim(dbname)//'"',&
     &rc)
    return
  endif

  db(handle)%altered = .FALSE.
  db(handle)%inuse = .FALSE.

  CALL cODB_trace(handle, 0,'ODB_close:'//dbname, isave, 1)
endif
END FUNCTION ODB_close



FUNCTION ODB_open(dbname, status, npools, old_npools, maxpoolno) RESULT(handle)
implicit none
character(len=*), intent(in)    :: dbname
character(len=*), intent(in)    :: status
INTEGER_M, intent(inout)        :: npools
! old_npools: Existing npools in the database before ODB_open
INTEGER_M, intent(out), OPTIONAL:: old_npools
!  maxpoolno: The actual maximum poolno to be used 
!             == "npools", if updatable database
!     Can be  <= "npools", if read/only database
INTEGER_M, intent(out), OPTIONAL:: maxpoolno
INTEGER_M :: rc, handle
INTEGER_M :: iret
character(len=len(status)) CL_status
INTEGER_M :: j, iounit, prev_npools, max_poolno, io_method
INTEGER_M :: shared_info(3) ! 1=newdb, 2=readonly, 3=io_method
logical newdb, okay
logical readonly
character(len=len(dbname) + 40) :: srcpath, datapath
character(len=1024)             :: pwd, env_srcpath, env_datapath
INTEGER_M :: idummy, idummy_arr(1), ilen
character(len=2048) clinfo

handle = get_handle()
okay = check(handle, 'ODB_open')

!-- removed on 13/10/2000 by SS, since dbname now intent(in) only
!if (ODBMP_myproc /= 1) dbname = ' '
!rc = ODB_distribute(dbname)

if (db_trace) then
  clinfo = 'ODB_open:'//trim(dbname)//':'//trim(status)
  CALL cODB_trace(handle, 1, clinfo, idummy_arr, 0)
endif

if (.not. okay) return

call util_cgetenv('PWD', '.', pwd, idummy)
srcpath = 'ODB_SRCPATH_'//trim(dbname)
ilen = len_trim(srcpath)
call util_cgetenv(srcpath(1:ilen), ' ', env_srcpath, idummy)
datapath = 'ODB_DATAPATH_'//trim(dbname)
call util_cgetenv(trim(datapath), ' ', env_datapath, idummy)
if (env_srcpath  == ' ') then
  clinfo = trim(srcpath)//'='//trim(pwd)
  call codb_putenv(clinfo)
endif
if (env_datapath == ' ') then
  clinfo = trim(datapath)//'='//trim(pwd)
  call codb_putenv(clinfo)
endif

CL_status = trim(sadjustl(status))
CALL toupper(CL_status)

io_method = -1 ! undefined
readonly = .FALSE.
rc = 1
iounit = -1
shared_info(:) = 0

if (ODBMP_myproc == 1) then ! Only PE#1 does this

! more sophistication later on ...
CALL util_igetenv('ODB_IO_METHOD_'//trim(dbname), -1, io_method)
if (io_method == -1) then ! i.e. still undefined; try another env-variable
  CALL util_igetenv('ODB_IO_METHOD', def_io_method, io_method)
endif

100 continue
rc = 1
iounit = -1

select case (CL_status)

case ('NEW', 'CREATE')
  CALL cma_open(iounit, dbname, 'w', rc)
  if (rc < 1) then
    CALL ODB_abort('ODB_open',&
     &'Cannot create DB="'//&
     &trimadjL(dbname)//'"',&
     &rc)
    rc = -1
    goto 9999
  endif
  newdb = .TRUE.

case ('OLD', 'R/W', 'READ WRITE', 'READWRITE', 'READ/WRITE')
  CALL cma_open(iounit, dbname, 'r', rc)
  if (rc < 1) then
    CALL ODB_abort('ODB_open',&
     &'Cannot open DB="'//&
     &trimadjL(dbname)//'"',&
     &rc)
    CALL cODB_remove_file(dbname) ! remove zero-length file, typically points to /path/<dbname>.dd
    rc = -2
    goto 9999
  endif
  newdb = .FALSE.

case ('R/O','READONLY','READ','READ ONLY','READ/ONLY','R')
  readonly = .TRUE.
  CL_status = 'OLD'
  goto 100

case ('*', 'UNKNOWN', 'UPDATE', 'APPEND', 'ADD', 'WRITE', 'W', 'A')
  CALL cma_open(iounit, dbname, 'r', rc)
  if (rc == -1) then
    CL_status = 'NEW'
    goto 100
  else if (rc < 1) then
    CALL ODB_abort('ODB_open',&
     &'Error in opening DB="'//&
     &trimadjL(dbname)//'"',&
     &rc)
    rc = -3
    goto 9999
  endif
  newdb = .FALSE.

case default
  CALL ODB_abort(&
        &'ODB_open',&
        &'Unknown status flag="'//trimadjL(status)//&
        &'" for DB-name="'//&
        &trimadjL(dbname)//'"')
  rc = -4
  goto 9999
end select

if (newdb)    shared_info(1) = 1
if (readonly) shared_info(2) = 1
shared_info(3) = io_method

endif ! if (ODBMP_myproc == 1) then ...

CALL ODBMP_global('SUM', shared_info)
newdb    = (shared_info(1) == 1)
readonly = (shared_info(2) == 1)
io_method = shared_info(3)

iret = 0
if (rc == 1) then
  CALL open_db(handle, dbname, &
               npools, prev_npools, max_poolno, &
               iounit, newdb, readonly, io_method, rc)
  if (rc > 0) then
    if (present(old_npools)) old_npools = prev_npools
    if (present(maxpoolno))  maxpoolno = max_poolno
    if (ODBMP_myproc == 1) then
      CALL cma_close(iounit, iret)
      if (iret /= 0) then
        CALL ODB_abort('ODB_open: cma_close', dbname, iret)
        rc = -6
        goto 9999
      endif
    endif
  endif
endif

if (rc <= 0) then
  CALL ODB_abort('ODB_open', dbname, rc)
  rc = -5
  goto 9999
endif

!--   Common exit path
9999 continue

if (rc <= 0) handle = rc

if (db_trace) then
  clinfo = 'ODB_open:'//trim(dbname)//':'//trim(status)
  idummy_arr(1) = npools
  CALL cODB_trace(handle, 0, clinfo, idummy_arr, 1)
endif
END FUNCTION ODB_open



FUNCTION ODB_store(handle, poolno) RESULT(rc)
implicit none
INTEGER_M, intent(in)  :: handle
INTEGER_M, intent(in), optional :: poolno
INTEGER_M :: rc, ipoolno, iret
INTEGER_M :: idummy_arr(1)
INTEGER_M, parameter :: enforce = 0

rc = 0
if (check(handle, 'ODB_store')) then
  if (db(handle)%readonly) return
  ipoolno = get_poolno(handle, poolno)
  idummy_arr = ipoolno
  CALL cODB_trace(handle, 1, 'ODB_store', idummy_arr, 1)
  CALL cODB_store(handle, ipoolno, rc)
  CALL newio_flush32(handle, ipoolno, enforce, -1, '*', rc) ! puts ALL tables to disk, if not already
  idummy_arr = rc
  CALL cODB_trace(handle, 0, 'ODB_store', idummy_arr, 1)
  if (rc < 0) then
    CALL ODB_abort('ODB_store',&
     &'Cannot store DB="'//trim(db(handle)%name)//'"',&
     &rc)
    return
  endif
  db(handle)%altered = db(handle)%altered .or. (rc > 0)
endif
END FUNCTION ODB_store



FUNCTION ODB_load(handle, poolno) RESULT(rc)
implicit none
INTEGER_M, intent(in)  :: handle
INTEGER_M, intent(in), optional :: poolno
INTEGER_M :: rc, ipoolno, iret
INTEGER_M :: idummy_arr(1)

rc = 0
if (check(handle, 'ODB_load')) then
  ipoolno = get_poolno(handle, poolno)
  idummy_arr = ipoolno
  CALL cODB_trace(handle, 1, 'ODB_load', idummy_arr, 1)
  CALL cODB_load(handle, ipoolno, rc)
  idummy_arr = rc
  CALL cODB_trace(handle, 0, 'ODB_load', idummy_arr, 1)
  if (rc < 0) then
    CALL ODB_abort('ODB_load',&
     &'Cannot load DB="'//trim(db(handle)%name)//'"',&
     &rc)
    return
  endif
endif
END FUNCTION ODB_load



FUNCTION ODB_addview(handle, dtname,&
     &viewfile,&
     &select, uniqueby, from, where, orderby, sortby,&
     &query, &
     &set) RESULT(rc)
INTEGER_M, intent(in)          :: handle
character(len=*), intent(in) :: dtname
character(len=*), intent(in),optional :: viewfile
character(len=*), intent(in),optional :: select, uniqueby
character(len=*), intent(in),optional :: from, where
character(len=*), intent(in),optional :: orderby, sortby
character(len=*), intent(in),optional :: query
character(len=*), intent(in),optional :: set(:)
INTEGER_M :: idummy, idummy_arr(1)
INTEGER_M :: rc, nset, j
logical on_error, recreate, is_table, fromfile
character(len=maxstrlen) CL_where, CL_orderby
character(len=maxstrlen) CL_uniqueby, CL_set
character(len=maxstrlen) CL_query

is_table = .FALSE.
if (len(dtname) >= 1) then
  is_table = (dtname(1:1) == '@')
endif

CALL cODB_trace(handle, 1,'ODB_addview:'//dtname, idummy_arr, 0)

rc = 0

if (is_table) then
  CALL ODB_abort('ODB_addview',&
   &'Only VIEWs can be added dynamically; TABLE="'//&
   &trim(dtname)//'"')
  rc = -1
  return
endif

fromfile = present(viewfile)

on_error = .not. check(handle, 'ODB_addview', abort=.FALSE.)
on_error = on_error .or.&
     &(fromfile .and.&
     &(present(select) .or. present(from) .or. present(where)))
on_error = on_error .or. (present(select) .and. .not. present(from))
on_error = on_error .or. (.not. present(select) .and. present(from))
on_error = on_error .or.&
     &(present(where) .and.&
     &(.not. present(select) .and. .not. present(from)))
on_error = on_error .or.(present(orderby) .and. present(sortby))
on_error = on_error .or. &
     &(fromfile .and.&
     &present(query))
on_error = on_error .or. &
     &((present(select) .or. present(from) .or. present(where)).and.&
     &present(query))

if (on_error) then
  CALL ODB_abort('ODB_addview',&
   &'Conflicting or ambiguous arguments in VIEW="'//&
   &trim(dtname)//'"')
  rc = -2
  return
else
  recreate = (present(select) .and. present(from))
  recreate = recreate .or. present(query)
  if (ODBMP_myproc == 1) then
    if (recreate) then

      if (present(uniqueby)) then
        CL_uniqueby = trim(sadjustl(uniqueby))
      else
        CL_uniqueby = ' '
      endif

      if (present(where)) then
        CL_where = trim(sadjustl(where))
      else
        CL_where = ' '
      endif

      if (present(orderby)) then
        CL_orderby = trim(sadjustl(orderby))
      else if (present(sortby)) then
        CL_orderby = trim(sadjustl(sortby))
      else
        CL_orderby = ' '
      endif

      nset = 0
      if (present(set)) nset = size(set)
      CL_set = ' '
      do j=1,nset
        CL_set = trim(CL_set)//'SET '//trimadjL(set(j))//';'//char(10)
      enddo

      if (present(query)) then
        CL_query = trim(sadjustl(query))
      else
        CL_query = ' '
      endif

      CALL cODB_makeview(&
       &handle,&
       &dtname,&
       &'',&
       &trimadjL(select),&
       &trim(CL_uniqueby),&
       &trimadjL(from),&
       &trim(CL_where), &
       &trim(CL_orderby), &
       &trim(CL_set),&
       &trim(CL_query),&
       &rc)  

      if (rc < 0) then
        CALL ODB_abort('ODB_addview',&
         &'Compilation failed for VIEW="'//&
         &trim(dtname)//'"')
        return
      endif

    else if (fromfile) then

      CALL cODB_makeview(&
       &handle, &
       &dtname,&
       &trimadjL(viewfile),&
       &'',&
       &'',&
       &'',&
       &'', &
       &'', &
       &'',&
       &'',&
       &rc)

      if (rc < 0) then
        CALL ODB_abort('ODB_addview',&
         &'Compilation failed for VIEW="'//&
         &trim(dtname)//'", viewfile="'//&
         &trim(viewfile)//'"')
        return
      endif

    endif
  endif

  if (recreate .or. fromfile) CALL ODBMP_sync()

  CALL cODB_linkview(handle, dtname, rc)

  if (rc < 0) then
    CALL ODB_abort('ODB_addview',&
     &'Linking failed for VIEW="'//&
     &trim(dtname)//'"')
    return
  endif

  rc = ODB_gethandle(handle, dtname)
endif

idummy_arr = rc
CALL cODB_trace(handle, 0,'ODB_addview:'//dtname, idummy_arr, 1)

END FUNCTION ODB_addview


FUNCTION ODB_remove(handle, dtname, poolno) RESULT(rc)
INTEGER_M, intent(in)         :: handle
character(len=*), intent(in)  :: dtname
INTEGER_M, intent(in), optional :: poolno
logical LLcheck, is_table
INTEGER_M ipoolno, rc
is_table = .FALSE.
if (len(dtname) >= 1) then
  is_table = (dtname(1:1) == '@')
endif
rc = 0
LLcheck = check(handle, 'ODB_remove')
if (LLcheck .and. is_table) then
  if (.NOT.db(handle)%readonly) then
    ipoolno = get_poolno(handle, poolno)
    CALL cODB_remove(handle, ipoolno, ctrim(dtname), rc)
    if (rc < 0) then
      CALL ODB_abort('ODB_remove',&
       &'Removal of TABLE="'//&
       &trim(dtname)//'" has failed',&
       &rc)
      return
    endif
  endif
endif
END FUNCTION ODB_remove


FUNCTION ODB_select(handle, dtname, nrows, ncols, nra,&
     &poolno,&
     &setvars, values,&
     &PEvar, replicate_PE)&
     &RESULT(rc)
INTEGER_M, intent(in)           :: handle
INTEGER_M, intent(out)          :: nrows, ncols
INTEGER_M, intent(out), optional:: nra
character(len=*), intent(in)  :: dtname
INTEGER_M, intent(in), optional :: poolno, replicate_PE
character(len=*), intent(in), optional :: PEvar
character(len=*), intent(in), optional :: setvars(:)
REAL_B            , intent(in), optional :: values(:)
logical has_PEvar, has_vars, is_table, LLcheck, is_replicate
logical present_PEvar, present_replicate_PE
INTEGER_M :: rc, ipoolno, npes, j, info(4)
INTEGER_M, allocatable :: nrowvec(:)
character(len=maxvarlen) CL_PEvar
INTEGER_M :: nvars, ireplicate, vhandle
REAL_B :: dummy
REAL_B, allocatable :: oldvalues(:)
INTEGER_M :: glbNpools
INTEGER_M :: idummy, idummy_arr(0)
character(len=256) clinfo

is_table = .FALSE.
if (len(dtname) >= 1) then
  is_table = (dtname(1:1) == '@')
endif

rc = 0
nrows = 0
ncols = 0
ireplicate = 0
is_replicate = .FALSE.

present_PEvar = .FALSE.
if (present(PEvar)) then
  present_PEvar = (len_trim(PEvar) > 0)
endif

present_replicate_PE = .FALSE.
if (present(replicate_PE)) then
  present_replicate_PE = (replicate_PE == -1 .or. replicate_PE >= 1)
endif

!--   Mutually exclusive, thus can't co-exist ...
if (present_PEvar .and. present_replicate_PE) then
  CALL ODB_abort('ODB_select',&
   &'PEvar and replicate_PE mutually exclusive'//&
   &' in VIEW/TABLE="'//trim(dtname)//'"')
  return
endif

LLcheck = check(handle, 'ODB_select')

has_PEvar = .FALSE.
if (present_PEvar .and. .not. is_table) then
  glbNpools = db(handle)%glbNpools
  npes = glbNpools
  CL_PEvar = PEvar
  has_PEvar = .TRUE.
else if (present_replicate_PE) then
  is_replicate = .TRUE.
  CL_PEvar = 'dummy'
  npes = 1
  ireplicate = replicate_PE
  if (ireplicate >= 1) then
    ireplicate = min(ireplicate,ODBMP_nproc)
  endif
  has_PEvar = .TRUE.
endif

if (.not.has_PEvar) then
  npes = 0
  ireplicate = 0
endif

if (db_trace) then
  if (has_PEvar) then
    info(1) = npes
    info(2) = ireplicate
    info(3) = ODB_getval(handle, CL_PEvar, dtname)
    clinfo = 'ODB_select:'//trim(dtname)//'; npes, ireplicate, '//trim(CL_PEvar)//'='
    CALL cODB_trace(handle, 1, clinfo, info, 3)
  else
    CALL cODB_trace(handle, 1,'ODB_select:'//dtname, idummy_arr, 0)
  endif
endif

nvars = 0
if (present(setvars) .and. present(values)) then
  nvars = min(size(setvars), size(values))
endif

has_vars = (nvars > 0)

if (LLcheck) then
  ipoolno = get_poolno(handle, poolno)

  if (has_vars) then
    allocate(oldvalues(nvars))
    do j=1,nvars
      if (is_table) then
        oldvalues(j) = ODB_setval(handle, setvars(j), values(j))
      else
        oldvalues(j) = ODB_setval(handle, setvars(j), values(j), viewname=dtname)
      endif
    enddo
  endif

  if (has_PEvar) then
    allocate(nrowvec(npes))

    vhandle = ODB_gethandle(handle, dtname)
    CALL cODB_save_peinfo(vhandle, ireplicate, npes)

    CALL cODB_mp_select(handle, ipoolno,&
     &ctrim(dtname), nrowvec, ncols, rc,&
     &ctrim(CL_PEvar), npes, ireplicate)

    if (rc >= 0) then
      if (is_replicate) then
        CALL ODBMP_global('SUM', nrowvec)
        nrows = sum(nrowvec(:))
      else
        CALL ODBMP_global('SUM', nrowvec)
        nrows = 0
        do j=1,npes
          if (ODBMP_physproc(j) == ODBMP_myproc) then
            nrows = nrows + nrowvec(j)
          endif
        enddo
      endif
    else
      CALL ODB_abort('ODB_select',&
       &'Multiprocessor SELECT failed in VIEW="'//&
       &trim(dtname)//'"',&
       &rc)
      return
    endif

    deallocate(nrowvec)
  else
    CALL cODB_select(handle, ipoolno, ctrim(dtname), nrows, ncols, rc)
  endif

  if (rc < 0) then
    CALL ODB_abort('ODB_select',&
     &'Cannot select VIEW/TABLE="'//trim(dtname)//'"',&
     &rc)
    return
  endif

  if (has_vars) then
    do j=1,nvars
      if (is_table) then
        dummy = ODB_setval(handle, setvars(j), oldvalues(j))
      else
        dummy = ODB_setval(handle, setvars(j), oldvalues(j), viewname=dtname)
      endif
    enddo
    deallocate(oldvalues)
  endif
endif

if (present(nra)) then
  nra = ODB_lda(nrows)
endif

if (db_trace) then
  info(1) = -nrows
  if (present(nra)) info(1) = nra
  info(2) = nrows
  info(3) = ncols
  CALL cODB_trace(handle, 0,'ODB_select:'//dtname, info, 3)
endif
END FUNCTION ODB_select



FUNCTION ODB_cancel(handle, dtname, poolno) RESULT(rc)
INTEGER_M, intent(in)           :: handle
character(len=*), intent(in)  :: dtname
INTEGER_M, intent(in), optional :: poolno
INTEGER_M :: rc, ipoolno, info(2)

rc = 0
if (check(handle, 'ODB_cancel')) then
  ipoolno = get_poolno(handle, poolno)
  CALL cODB_cancel(handle, ipoolno, ctrim(dtname), rc)
  if (db_trace) then
    info(1) = ipoolno
    info(2) = rc
    CALL cODB_trace(handle, -1,'ODB_cancel:'//dtname, info, 2)
  endif
  if (rc < 0) then
    CALL ODB_abort('ODB_cancel',&
     &'Cannot cancel request on VIEW/TABLE="'//&
     &trim(dtname)//'"',&
     &rc)
    return
  endif
endif
END FUNCTION ODB_cancel



FUNCTION ODB_swapout(handle, dtname, poolno, save) RESULT(rc)
implicit none
INTEGER_M, intent(in)           :: handle
character(len=*), intent(in)  :: dtname
INTEGER_M, intent(in), optional :: poolno
logical, intent(in), optional :: save
INTEGER_M :: rc, rctot, j, ntables
INTEGER_M :: ipoolno, isave, info(2), idummy_arr(1), ilen, ilen_table
logical is_table, LLslow
character(len=maxvarlen), allocatable :: cltable(:)
character(len=maxvarlen) CLname
character(len=maxstrlen) CL_str
INTEGER_M, parameter :: enforce = 0

is_table = .FALSE.
if (len(dtname) >= 1) then
  is_table = (dtname(1:1) == '@')
endif

rc = 0
!if (.not. is_table) return

if (check(handle, 'ODB_swapout')) then
  ipoolno = get_poolno(handle, poolno)
  isave = 0              ! By default: Do NOT save
  if (present(save)) then
    if (save) isave = 1
  endif
  if (db(handle)%readonly) isave = 0 ! Prevent saving, but proceed with memory release
  if (db_trace) then
    info(1) = isave
    info(2) = ipoolno
    CALL cODB_trace(handle, 1, 'ODB_swapout:'//dtname,&
     &info, size(info))
  endif

  rctot = 0
  if (is_table) then
    CALL cODB_swapout(handle, ipoolno, ctrim(dtname), isave, rc)
    if (isave == 1) then
      CALL newio_flush32(handle, ipoolno, enforce, 1, trim(dtname), rc) ! puts THIS table to disk, if not already
    endif
    rctot = rc
  else if (dtname == '*') then ! Get ALL the tables
    ntables = ODB_getnames(handle, '*', 'table')
    allocate(cltable(ntables))
    ntables = ODB_getnames(handle, '*', 'table', cltable)
    do j=1,ntables
      CALL cODB_swapout(handle, ipoolno, ctrim(cltable(j)), isave, rc)
      if (rc < 0) then
        CLname = cltable(j)
        goto 99
      endif
      rctot = rctot + rc
    enddo
    if (isave == 1) then
      CALL newio_flush32(handle, ipoolno, enforce, -1, '*', rc) ! puts ALL tables to disk, if not already
    endif
  else ! Get all tables associated with this view
    ntables = ODB_getnames(handle, dtname, 'table')
    allocate(cltable(ntables))
    ntables = ODB_getnames(handle, dtname, 'table', cltable)
    do j=1,ntables
      CALL cODB_swapout(handle, ipoolno, ctrim(cltable(j)), isave, rc)
      if (rc < 0) then
        CLname = cltable(j)
        goto 99
      endif
      rctot = rctot + rc
    enddo
    if (isave == 1) then
      LLslow = .FALSE.
!! overkill; we don't need this --> CALL codb_strblank(CL_str) ! faster initialization
      CL_str(1:1) = '/'
      ilen = 1
      do j=1,ntables
        ilen_table = len_trim(cltable(j))
        if (ilen+ilen_table+1 > maxstrlen) then
          LLslow = .TRUE.
          exit
        endif
        CL_str(ilen+1:ilen+ilen_table+1) = cltable(j)(1:ilen_table)//'/'
        ilen = ilen + ilen_table + 1
      enddo
      if (LLslow) then ! Adopt one-by-one method, since CL_str was too short
        do j=1,ntables
          CALL newio_flush32(handle, ipoolno, enforce, 1, trim(cltable(j)), rc) ! puts THIS table to disk, if not already
        enddo
      else
        CALL newio_flush32(handle, ipoolno, enforce, ntables, CL_str(1:ilen), rc) ! puts THESE tables to disk, if not already
      endif
    endif ! if (isave == 1) then
  endif
99 continue
  if (allocated(cltable)) deallocate(cltable)
  if (rc < 0) then
    idummy_arr = rc
    CALL cODB_trace(handle, 0, 'ODB_swapout:'//dtname, idummy_arr, 1)
    CALL ODB_abort('ODB_swapout',&
     &'Unable to swapout TABLE="'//&
     &trim(CLname)//'"',&
     &rc)
    return
  else
    idummy_arr = rctot
    CALL cODB_trace(handle, 0, 'ODB_swapout:'//dtname, idummy_arr, 1)
  endif
  db(handle)%altered = db(handle)%altered .or. (isave == 1.and. rctot > 0)
  rc = rctot
endif
END FUNCTION ODB_swapout


FUNCTION ODB_getsize(handle, dtname, nrows, ncols, nra, poolno) RESULT(rc)
INTEGER_M, intent(in)           :: handle
INTEGER_M, intent(out)          :: nrows, ncols
character(len=*), intent(in)  :: dtname
INTEGER_M, intent(out), optional:: nra
INTEGER_M, intent(in), optional :: poolno
INTEGER_M :: rc, ipoolno, info(5)

rc = 0
nrows = 0
ncols = 0
if (check(handle, 'ODB_getsize')) then
  ipoolno = get_poolno(handle, poolno)
  CALL cODB_getsize(handle, ipoolno, ctrim(dtname), nrows, ncols, rc)
  if (db_trace) then
    info(1) = ipoolno
    info(2) = rc
    info(3) = nrows
    info(4) = ncols
    info(5) = ODB_lda(nrows)
    CALL cODB_trace(handle, -1,'ODB_getsize:'//dtname, info, 5)
  endif
  if (rc < 0) then
    CALL ODB_abort('ODB_getsize',&
     &'Cannot get sizes of VIEW/TABLE="'//&
     &trim(dtname)//'"',&
     &rc)
    return
  endif
endif
if (present(nra)) then
  nra = ODB_lda(nrows)
endif
END FUNCTION ODB_getsize


#undef INT_VERSION
#undef REAL_VERSION

#define INT_VERSION 4
#include "fodb.h"
#undef INT_VERSION

#define REAL_VERSION 8
#include "fodb.h"
#undef REAL_VERSION


FUNCTION ODB_print(handle, dtname,&
     &file, poolno,&
     &setvars, values,&
     &PEvar, replicate_PE,&
     &show_DB_index) RESULT(rc)
INTEGER_M, intent(in)           :: handle
character(len=*), intent(in)  :: dtname
character(len=*), intent(in), optional :: file
character(len=*), intent(in), optional :: setvars(:)
REAL_B            , intent(in), optional :: values(:)
INTEGER_M, intent(in), optional :: poolno, replicate_PE
logical, intent(in), optional :: show_DB_index
character(len=*), intent(in), optional :: PEvar

INTEGER_M :: nrows, ncols, nalloc, ilow
INTEGER_M :: iret, ilen, j, pe, ipoolno
INTEGER_M :: rc, pemin, pemax
INTEGER_M :: nglb_rows(ODBMP_nproc)
logical is_table
REAL_B, allocatable :: d(:,:)
INTEGER_M, allocatable :: itype(:)
character(len=maxvarlen), allocatable :: names(:), types(:), ftntypes(:)
character(len=maxstrlen)     CL_file
INTEGER_M :: idummy, idummy_arr(0)

is_table = .FALSE.
if (len(dtname) >= 1) then
  is_table = (dtname(1:1) == '@')
endif

CALL cODB_trace(handle, 1, 'ODB_print:'//dtname,idummy_arr, 0)

if (showdbidx == 0) then
  ilow = 1
else
  ilow = 0
endif

if (present(show_DB_index)) then
  if (show_DB_index) ilow = 0
endif

rc = 0

!      if (present(file)) then
!         CALL cODB_envtransf(
!     $        trim(file),
!     $        CL_file, iret)
!      else
CL_file = trim(dtname)//'.rpt'
!      endif

if (check(handle, 'ODB_print')) then
!         write(0,*)'ODB_print>select('//trim(dtname)//'): PE#',
!     $        ODBMP_myproc

  ipoolno = get_poolno(handle, poolno)

  iret = ODB_select(handle, dtname, nrows, ncols,&
   &poolno=ipoolno, nra=nalloc,&
   &setvars=setvars, values=values,&
   &PEvar=PEvar, replicate_PE=replicate_PE)

  rc = nrows

!         write(0,*)'ODB_print<select('//trim(dtname)//'): PE#',
!     $        ODBMP_myproc,':',nrows,':',ncols

  allocate(d(nalloc, 0:ncols))
  allocate(itype(ilow:ncols))
  allocate(names(ilow:ncols))
  allocate(types(ilow:ncols))
  allocate(ftntypes(ilow:ncols))

  ilen = 1 ! Space for initial blank (or colon)
  ilen = ilen + ncols ! Space for ncols newlines (just if wrapcol = 1)
  if (ilow == 0) then
    itype(ilow) = pdbidx%id
    if (is_table) then
      names(ilow) = '#DB-idx@T='//trim(dtname(2:))
    else
      names(ilow) = '#DB-idx@V='//trim(dtname(1:))
    endif
    types(ilow) = 'int'
    ftntypes(ilow) = 'INTEGER(4)'
    ilen = ilen + pint%len
  endif

  iret = ODB_getnames(handle, dtname,'name', names(1:ncols))
  iret = ODB_getnames(handle, dtname,'type', types(1:ncols))
  iret = ODB_getnames(handle, dtname,'ftntype', ftntypes(1:ncols))

  do j=1,ncols
    if ( ftntypes(j)(1:7) == 'REAL(8)' .and.&
     &types(j)(1:7) == 'string ') then
      itype(j) = pstring%id
      ilen = ilen + pstring%len
    else if (ftntypes(j)(1:5) == 'REAL(') then
      itype(j) = preal%id
      ilen = ilen + preal%len
    else if (ftntypes(j)(1:8) == 'INTEGER(' .and.(&
     &types(j)(1:3) == 'hex'&
     &.or. types(j)(1:4) == 'bufr'&
     &.or. types(j)(1:4) == 'grib'&
     &)) then
      itype(j) = phex%id
      ilen = ilen + phex%len
    else if (ftntypes(j)(1:8) == 'INTEGER(' .and.&
     &types(j)(1:8) == 'yyyymmdd') then
      itype(j) = pyyyymmdd%id
      ilen = ilen + pyyyymmdd%len
    else if (ftntypes(j)(1:8) == 'INTEGER(' .and.&
     &types(j)(1:8) == 'hhmmss') then
      itype(j) = phhmmss%id
      ilen = ilen + phhmmss%len
    else if (ftntypes(j)(1:8) == 'INTEGER(' .and.&
     &types(j)(1:8) == 'Bitfield' ) then
      if (index(names(j),'.') == 0) then
        itype(j) = pbitf%id
        ilen = ilen + pbitf%len
      else
        itype(j) = puint%id
        ilen = ilen + puint%len
      endif
    else if (ftntypes(j)(1:8) == 'INTEGER(') then
      itype(j) = pint%id
      ilen = ilen + pint%len
    else
      itype(j) = punknown%id
      ilen = ilen + punknown%len
    endif
  enddo

  ilen = max(80,ilen)
  ilen = ilen + mod(ilen+1,2)

  deallocate(types)
  deallocate(ftntypes)

  iret = ODB_get(handle, dtname, d, nrows, poolno=ipoolno)

  iret = ODB_cancel(handle, dtname, poolno=ipoolno)

  nglb_rows(:) = 0
  nglb_rows(ODBMP_myproc) = nrows
  CALL ODBMP_global('SUM',nglb_rows)

  if (ODBMP_myproc == 1) then
    if (.not.present(replicate_PE)) then
      pemin = 1
      pemax = ODBMP_nproc
    else
      if (replicate_PE == -1) then
        pemin = 1
      else
        pemin = replicate_PE
      endif
      pemax = pemin
    endif
    do pe=pemin,pemax
      CALL prtdata(&
       &handle,&
       &dtname, pe,&
       &trim(CL_file), itype, names, d, &
       &ilow, nglb_rows(pe), ncols, ilen,&
       &nglb_rows,&
       &(pe == pemin), (pe == pemax))
    enddo
  else
    pe = 0
    if (.not.present(replicate_PE)) then
      pe = ODBMP_myproc
    else
      if (replicate_PE == ODBMP_myproc) then
        pe = ODBMP_myproc
      endif
    endif
    if (pe > 0) then
      CALL prtdata(&
       &handle,&
       &dtname, pe,&
       &trim(CL_file), itype, names, d, &
       &ilow, nglb_rows(pe), ncols, ilen,&
       &nglb_rows,&
       &.FALSE., .FALSE.)
    endif
  endif

  deallocate(d)
  deallocate(itype)
  deallocate(names)

  if (ODBMP_myproc == 1.and. .not.present(file)) then
    call flush(0)
    call flush(6)
    call codb_system('cat '//trim(CL_file))
    call util_remove_file(trim(CL_file), iret)
  endif

  CALL ODBMP_sync()
endif

CALL cODB_trace(handle, 0, 'ODB_print:'//dtname,idummy_arr, 0)
END FUNCTION ODB_print



FUNCTION ODB_distribute_vecreal8(s, target) RESULT(rc)
REAL_B, intent(inout) :: s(:)
INTEGER_M, intent(in), optional :: target
INTEGER_M :: rc, recip
if (.not. db_initialized) CALL init_db()
if (present(target)) then
!--   target == 0 : PE#1 distributes to all other PEs
!             < 0 : I'll receive from abs(target)
!             > 0 : I'll send to target
  recip = target
else
!--   PE#1 distributes to all other PEs
  recip = 0
endif
CALL ODBMP_distribute(s,size(s),recip,rc)
if (rc /= size(s)) then
  CALL ODB_abort('ODB_distribute_vecreal8','Data delivery failed',rc)
  return
endif
rc = size(s)
END FUNCTION ODB_distribute_vecreal8

FUNCTION ODB_distribute_real8(s, target) RESULT(rc)
REAL_B, intent(inout) :: s
INTEGER_M, intent(in), optional :: target
INTEGER_M :: rc
REAL_B tmp(1)
tmp(1) = s
rc = ODB_distribute(tmp, target)
s = tmp(1)
END FUNCTION ODB_distribute_real8


FUNCTION ODB_distribute_vecint(s, target) RESULT(rc)
INTEGER_M, intent(inout) :: s(:)
INTEGER_M, intent(in), optional :: target
INTEGER_M :: rc, recip
if (.not. db_initialized) CALL init_db()
if (present(target)) then
!--   target == 0 : PE#1 distributes to all other PEs
!             < 0 : I'll receive from abs(target)
!             > 0 : I'll send to target
  recip = target
else
!--   PE#1 distributes to all other PEs
  recip = 0
endif
CALL ODBMP_distribute(s,size(s),recip,rc)
if (rc /= size(s)) then
  CALL ODB_abort('ODB_distribute_vecint','Data delivery failed',rc)
  return
endif
rc = size(s)
END FUNCTION ODB_distribute_vecint


FUNCTION ODB_distribute_int(s, target) RESULT(rc)
INTEGER_M, intent(inout) :: s
INTEGER_M, intent(in), optional :: target
INTEGER_M :: rc
INTEGER_M itmp(1)
itmp(1) = s
rc = ODB_distribute(itmp, target)
s = itmp(1)
END FUNCTION ODB_distribute_int

FUNCTION ODB_distribute_str(s, target) RESULT(rc)
character(len=*), intent(inout) :: s
INTEGER_M, intent(in), optional :: target
INTEGER_M :: rc, recip, lens
external cODB_idistribute
if (.not. db_initialized) CALL init_db()
if (present(target)) then
!--   target == 0 : PE#1 distributes to all other PEs
!             < 0 : I'll receive from abs(target)
!             > 0 : I'll send to target
  recip = target
else
!--   PE#1 distributes to all other PEs
  recip = 0
endif
lens = len(s)
CALL cODB_distribute_str(s,cODB_idistribute,recip,rc)
if (rc /= lens) then
  CALL ODB_abort('ODB_distribute_str','Data delivery failed',rc)
  return
endif
END FUNCTION ODB_distribute_str

FUNCTION ODB_distribute_vecstr(s, target) RESULT(rc)
character(len=*), intent(inout) :: s(:)
INTEGER_M, intent(in), optional :: target
INTEGER_M :: rc, recip, lens
external cODB_idistribute
if (.not. db_initialized) CALL init_db()
if (present(target)) then
!--   target == 0 : PE#1 distributes to all other PEs
!             < 0 : I'll receive from abs(target)
!             > 0 : I'll send to target
  recip = target
else
!--   PE#1 distributes to all other PEs
  recip = 0
endif
lens = len(s) * size(s)
CALL cODB_distribute_vecstr(s,cODB_idistribute,recip,size(s),rc)
if (rc /= lens) then
  CALL ODB_abort('ODB_distribute_vecstr','Data delivery failed',rc)
  return
endif
END FUNCTION ODB_distribute_vecstr

!-- Private routines




SUBROUTINE open_db(handle, dbname, &
                 npools, old_npools, maxpoolno, &
                 iounit, newdb, readonly, io_method, rc)
implicit none
INTEGER_M, intent(in)  :: handle, iounit, io_method
logical, intent(in)  :: newdb, readonly
INTEGER_M, intent(inout) :: npools
INTEGER_M, intent(out) :: old_npools, maxpoolno
character(len=*), intent(in) :: dbname
INTEGER_M, intent(out) :: rc
INTEGER_M :: j, npoolidx, is_new, is_readonly
INTEGER_M :: glbNpools, locNpools, ntables
INTEGER_M :: tmp(2)
INTEGER_M :: pool_excess, io_method_updated

rc = 0

call cODB_static_init(dbname, ODBMP_myproc, rc)

if (rc < 0) then
  CALL ODB_abort('open_db','Unrecognized database DB="'//trim(dbname)//'"',rc)
  return
endif

call cODB_linkDB(dbname, rc)

if (rc < 0) then
  CALL ODB_abort('open_db','Unable to link DB="'//trim(dbname)//'"',rc)
  return
endif

ntables = rc

db(handle)%name = dbname
db(handle)%ntables = ntables
io_method_updated = io_method

if (.not. newdb) then
  if (ODBMP_myproc == 1) then
    CALL cODB_read_metadata(&
     &handle, iounit, glbNpools, &
     &db(handle)%CreationDT, db(handle)%AnalysisDT,&
     &io_method_updated,&
     &rc)
    if (rc /= ntables) then
      CALL ODB_abort('open_db',&
       &'Inconsistent no. of tables (part#1), DB="'//&
       &trim(dbname)//'"',&
       &rc)
      rc = -2
      return
    endif
    npools = glbNpools
  endif
else
  CALL cODB_datetime(db(handle)%CreationDT(0), db(handle)%CreationDT(1))
!         db(handle)%AnalysisDT(0) = 19700101 ! For the moment
!         db(handle)%AnalysisDT(1) =        0 ! For the moment
  CALL cODB_analysis_datetime(&
   &db(handle)%AnalysisDT(0), db(handle)%AnalysisDT(1))
  if (ODBMP_myproc == 1) npools = max(npools, ODBMP_nproc) ! Make sure it is >= ODBMP_nproc at least
endif

if (ODBMP_myproc == 1) then
  tmp(1) = npools
  tmp(2) = io_method_updated
else
  tmp(:) = 0
endif

CALL ODBMP_global('SUM',tmp)
npools = tmp(1)
glbNpools = npools
old_npools = 0
if (.not. newdb) old_npools = npools
io_method_updated = tmp(2)
db(handle)%io_method = io_method_updated

npoolidx = 0
do j=1,npools
  if (ODBMP_physproc(j) == ODBMP_myproc) npoolidx = npoolidx + 1
enddo

locNpools = npoolidx
allocate(db(handle)%poolidx(locNpools))
db(handle)%glbNpools = glbNpools
db(handle)%glbMaxpoolno = glbNpools
db(handle)%locNpools = locNpools

npoolidx = 0
do j=1,glbNpools
  if (ODBMP_physproc(j) == ODBMP_myproc) then
    npoolidx = npoolidx + 1
    db(handle)%poolidx(npoolidx) = j
  endif
enddo

is_new = 0
if (newdb) is_new = 1

CALL codb_init_poolmask(handle, glbNpools)

do j=1,locNpools
  npoolidx = db(handle)%poolidx(j)
  CALL cODB_create_pool(handle, db(handle)%name, npoolidx, is_new, rc)
  if (rc /= npoolidx) then
    rc = -(1000 + abs(npoolidx))
    return
  endif
enddo

!!allocate(db(handle)%fsize(glbNpools,ntables))

if (.not. newdb .and. .not. readonly) then
  if (ODBMP_myproc == 1) then
    CALL cODB_read_metadata2(&
     &handle, iounit, glbNpools, ntables,&
!!     &db(handle)%fsize(1,1),&
     &rc)
    if (rc /= ntables) then
      CALL ODB_abort('open_db',&
       &'Inconsistent no. of tables (part#2), DB="'//&
       &trim(dbname)//'"',&
       &rc)
      rc = -4
      return
    endif
!!  else
!!    db(handle)%fsize(:,:) = 0
  endif
!!else
!!  db(handle)%fsize(:,:) = 0
endif

!!if (.not. readonly) then
!!  CALL ODBMP_global('SUM', db(handle)%fsize)
!!endif


!     Internal key (user column#0) : Formula to be satisfied:

!     a) npools * scalef + maxrows = rmaxint
!     b) maxrows = scalef - 1

!     ==> scalef = (rmaxint + 1)/(npools + 1)


#ifndef DEBUG
db(handle)%scalef = int((rmaxint + 1)/max(2,npools + 1))
#else
!--   For testing ... we do not expect more than 100 million entries per pool
if (npools <= 21) then
  db(handle)%scalef = 100000000
else if (npools <= 210) then
  db(handle)%scalef = 10000000
else if (npools <= 2100) then
  db(handle)%scalef = 1000000
else if (npools <= 21000) then
  db(handle)%scalef = 100000
else if (npools <= 210000) then
  db(handle)%scalef = 10000
endif
#endif
db(handle)%maxrows = db(handle)%scalef - 1
db(handle)%inuse = .TRUE.
db(handle)%newdb = newdb
db(handle)%altered = .FALSE.
db(handle)%iounit = iounit
db(handle)%readonly = readonly

is_readonly = 0
if (readonly) is_readonly = 1

if (ODBMP_myproc == 1) then
  write(0,*) 'OPEN_DB: handle=',handle
  write(0,*) 'DataBase-name="'//trim(db(handle)%name)//'"'
  write(0,*) 'inuse ? ',db(handle)%inuse
  write(0,*) 'newdb ? ',db(handle)%newdb
  write(0,*) 'readonly ? ',db(handle)%readonly
  write(0,*) 'no. of global pools = ',db(handle)%glbNpools
  write(0,*) 'global max poolno = ',db(handle)%glbMaxpoolno
  write(0,*) 'no. of local pools = ',db(handle)%locNpools
  write(0,*) 'sequence no. scaling factor = ',db(handle)%scalef
  write(0,*) 'max. no. of rows per pool = ',db(handle)%maxrows
  write(0,*) 'I/O-method = ',db(handle)%io_method
  write(0,*) 'iounit = ',iounit
  write(0,*) 'ntables = ',ntables
!         do j=1,db(handle)%locNpools
!            write(0,*) 'Local pool index#',j,' = ',db(handle)%poolidx(j)
!         enddo
endif

CALL newio_start32(db(handle)%name, &
                   handle, maxhandle, db(handle)%io_method, &
                   db(handle)%ntables, is_new, is_readonly, &
                   db(handle)%glbNpools, db(handle)%locNpools, db(handle)%poolidx, &
                   rc)

if (rc < 0) then
  CALL ODB_abort('ODB_open(open_db(newio_start32))',&
   &'Error in initializing DB-I/O structures="'//&
   &trim(db(handle)%name)//'"',&
   &rc)
  return
endif

!-- If running with more processors than no. of pools, it used to fail
!   Now (26/9/2001) we add some pools and update the db(handle)% -structure

if (ODBMP_nproc > glbNpools) then
  pool_excess = ODBMP_nproc - npools
  npools = ODB_addpools(handle, pool_excess)
endif

maxpoolno = db(handle)%glbMaxpoolno

CALL metaddl_write(handle, iounit)

!--   Message-pass obs. data forward, if applicable
CALL msgpass_obsdata(handle, 1, rc)

if (ODBMP_myproc == 1) then
  write(0,*)'END of OPEN_DB'
endif

rc = db(handle)%locNpools
END SUBROUTINE open_db


SUBROUTINE metaddl_write(handle, iounit)
implicit none
INTEGER_M, intent(in) :: handle, iounit
INTEGER_M :: ioddl, rc
character(len=256) clinfo
if (db(handle)%newdb .AND. ODBMP_myproc == 1) then
  CALL cODB_write_metadata(&
   &handle, iounit, &
   &db(handle)%glbNpools,&
   &db(handle)%CreationDT, db(handle)%AnalysisDT,&
   &db(handle)%io_method,&
   &rc)
  if (rc /= db(handle)%ntables) then
    CALL ODB_abort('open_db',&
     &'Unable to write metadata (part#1) for DB="'//&
     &trim(db(handle)%name)//'"',&
     &rc)
    rc = -5
    return
  endif
  CALL cODB_write_metadata2(&
   &handle, iounit, &
   &db(handle)%glbNpools,&
   &db(handle)%ntables,&
!!   &db(handle)%fsize(1,1),&
   &rc)
  if (rc /= db(handle)%ntables) then
    CALL ODB_abort('open_db',&
     &'Unable to write metadata (part#2) for DB="'//&
     &trim(db(handle)%name)//'"',&
     &rc)
    rc = -6
    return
  endif
  CALL cODB_write_metadata3(handle, iounit, rc)
  if (rc < 0) then
    CALL ODB_abort('open_db',&
     &'Unable to write metadata (part#3) for DB="'//&
     &trim(db(handle)%name)//'"',&
     &rc)
     rc = -7
     return
  endif

  clinfo = trim(db(handle)%name)//'.sch'
  CALL cma_open(ioddl, clinfo, 'w', rc)
  if (rc < 0) then
    CALL ODB_abort('open_db',&
      &'Unable to open SCHEMA/DDL-file '//trim(db(handle)%name)//'.sch for DB="'//&
     &trim(db(handle)%name)//'"',&
     &rc)
     rc = -8
     return
  endif
  CALL write_ddl(handle, ioddl, rc)
  if (rc < 0) then
    CALL ODB_abort('open_db',&
      &'Unable to write SCHEMA/DDL-file '//trim(db(handle)%name)//'.sch for DB="'//&
     &trim(db(handle)%name)//'"',&
     &rc)
     rc = -9
     return
  endif
  CALL cma_close(ioddl, rc)
  if (rc < 0) then
    CALL ODB_abort('open_db',&
      &'Unable to close SCHEMA/DDL-file '//trim(db(handle)%name)//'.sch for DB="'//&
     &trim(db(handle)%name)//'"',&
     &rc)
     rc = -10
     return
  endif
endif
END SUBROUTINE metaddl_write


FUNCTION ODB_addpools(handle, pool_excess,old_npools,maxpoolno) RESULT(rc)
!== Adds more pools on-the-fly
!   Please make sure NO OUTSTANDING QUERIES are present
!   i.e. no ODB_select() + ODB_get() processed and ODB_put() being waited
implicit none
INTEGER_M, intent(in) :: handle, pool_excess
INTEGER_M, intent(out), OPTIONAL :: old_npools,maxpoolno
INTEGER_M :: npools, j, npoolidx, ntables, rc
INTEGER_M :: glbNpools, locNpools, excess, is_new, is_readonly
INTEGER_M :: old_glbNpools, old_locNpools
logical ldummy
INTEGER_M, allocatable :: tmp2(:,:)

ldummy = check(handle, 'ODB_addpools')

!-- Initialize
rc = db(handle)%glbNpools
if (present(old_npools)) old_npools = db(handle)%glbNpools
if (present(maxpoolno))  maxpoolno = db(handle)%glbMaxpoolno

!== PE#1 rules !!
if (ODBMP_myproc == 1) then
  excess = pool_excess
else
  excess = 0
endif

CALL ODBMP_global('SUM',excess)! Every processor must participate 

if (excess <= 0) return

if (ODBMP_myproc == 1) then
  write(0,*) 'ODB_addpools: (handle,dbname)=',handle,trim(db(handle)%name), &
             ' : adding ',excess,' pools'
  write(0,*) '              Old no. of global pools = ',db(handle)%glbNpools
  write(0,*) '              Old global max. poolno = ',db(handle)%glbMaxpoolno
  write(0,*) '              Old no. of local pools = ',db(handle)%locNpools
endif

old_glbNpools = db(handle)%glbNpools
old_locNpools = db(handle)%locNpools

npools = db(handle)%glbNpools + excess

glbNpools = npools
db(handle)%glbNpools = glbNpools
if (.NOT.db(handle)%readonly) db(handle)%glbMaxpoolno = glbNpools

npoolidx = 0
do j=1,npools
  if (ODBMP_physproc(j) == ODBMP_myproc) npoolidx = npoolidx + 1
enddo

locNpools = npoolidx
db(handle)%locNpools = locNpools
if (associated(db(handle)%poolidx)) deallocate(db(handle)%poolidx)
allocate(db(handle)%poolidx(locNpools))
db(handle)%glbNpools = glbNpools
db(handle)%locNpools = locNpools

npoolidx = 0
do j=1,glbNpools ! re-create
  if (ODBMP_physproc(j) == ODBMP_myproc) then
    npoolidx = npoolidx + 1
    db(handle)%poolidx(npoolidx) = j
  endif
enddo

CALL codb_init_poolmask(handle, glbNpools)  ! Right ?

is_new = 1
do j=old_locNpools+1,locNpools ! ... just for the NEW local pools
  npoolidx = db(handle)%poolidx(j)
  CALL cODB_create_pool(handle, db(handle)%name, npoolidx, is_new, rc)
  if (rc /= npoolidx) then
    rc = -(1000 + abs(npoolidx))
    return
  endif
enddo

ntables = db(handle)%ntables

!!if (associated(db(handle)%fsize)) then
!!  allocate(tmp2(old_glbNpools,ntables))
!!  tmp2 = db(handle)%fsize
!!  deallocate(db(handle)%fsize)
!!endif

!!allocate(db(handle)%fsize(glbNpools,ntables))

!!if (allocated(tmp2)) then
!!  db(handle)%fsize(1:old_glbNpools,:) = tmp2
!!  db(handle)%fsize(old_glbNpools+1:glbNpools,:) = 0
!!  deallocate(tmp2)
!!else
!!  db(handle)%fsize(:,:) = 0
!!endif

!     Internal key (user column#0) : Formula to be satisfied:

!     a) npools * scalef + maxrows = rmaxint
!     b) maxrows = scalef - 1

!     ==> scalef = (rmaxint + 1)/(npools + 1)


#ifndef DEBUG
db(handle)%scalef = int((rmaxint + 1)/max(2,npools + 1))
#else
!--   For testing ... we do not expect more than 100 million entries per pool
if (npools <= 21) then
  db(handle)%scalef = 100000000
else if (npools <= 210) then
  db(handle)%scalef = 10000000
else if (npools <= 2100) then
  db(handle)%scalef = 1000000
else if (npools <= 21000) then
  db(handle)%scalef = 100000
else if (npools <= 210000) then
  db(handle)%scalef = 10000
endif
#endif
db(handle)%maxrows = db(handle)%scalef - 1

if (ODBMP_myproc == 1) then
  write(0,*) 'DataBase-name="'//trim(db(handle)%name)//'" : Situation after ODB_addpools()'
  write(0,*) 'New no. of global pools = ',db(handle)%glbNpools
  write(0,*) 'New global max poolno = ',db(handle)%glbMaxpoolno
  write(0,*) 'New no. of local pools = ',db(handle)%locNpools
  write(0,*) 'sequence no. scaling factor = ',db(handle)%scalef
  write(0,*) 'max. no. of rows per pool = ',db(handle)%maxrows
endif

if (present(maxpoolno))  maxpoolno = db(handle)%glbMaxpoolno

is_readonly = 0
if (db(handle)%readonly) is_readonly = 1
is_new = 0
if (db(handle)%newdb) is_new = 1

!- Just update, or if initialization wasn't done before this call, then do it now
CALL newio_start32(db(handle)%name, &
                   handle, maxhandle, db(handle)%io_method, &
                   db(handle)%ntables, is_new, is_readonly, &
                   db(handle)%glbNpools, db(handle)%locNpools, db(handle)%poolidx, &
                   rc)

if (rc < 0) then
  CALL ODB_abort('ODB_addpools(newio_start32)',&
   &'Error in updating DB-I/O structures="'//&
   &trim(db(handle)%name)//'"',&
   &rc)
  return
endif

rc = npools
END FUNCTION ODB_addpools


SUBROUTINE prtdata(&
     &handle,&
     &dtname, target,&
     &filename, itype, names, d, &
     &ilow, nrows, ncols, ilen,&
     &nglb_rows,&
     &open_file, close_file)
implicit none
INTEGER_M, intent(in)          :: handle, nrows, ncols, ilow
INTEGER_M, intent(in)          :: ilen
INTEGER_M, intent(in)          :: itype(ilow:), target
character(len=*), intent(in) :: dtname, filename, names(ilow:)
REAL_B, intent(in)             :: d(:,0:)
INTEGER_M, intent(in)          :: nglb_rows(:)
logical, intent(in)            :: open_file, close_file
character(len=40) buf
INTEGER_M, parameter :: idata_col_def = 7 ! Bits == 111
INTEGER_M :: idata_col
INTEGER_M, parameter :: rootPE = 1
INTEGER_M :: i, j, jj, idot, iret, iexp, ipar, iat, tmp
INTEGER_M :: jc, jsta, jend, recip
INTEGER_M :: k, kinc(ilow:ncols), ib, ich, iline
INTEGER_M :: idate, itime
logical is_table, has_members, ok
logical LLio, LLsend, LLrecv, LLfill
character(len= 6) cmyproc
character(len= 8) cdate
character(len=10) ctime
character(len= 5) clabel
character(len=20) crows, ccols, ctmp
character(len=maxstrlen) cinfo
character(len=*), parameter :: colon   = ':'
character(len=*), parameter :: space   = ' '
character(len=*), parameter :: null    = char(0)
character(len=*), parameter :: newline = char(10)
character(len=ilen) cline(6+nrows)
INTEGER_M :: nlines, trace_info(6)
logical, allocatable :: LLskip_this(:)
INTEGER_M, allocatable :: ctrlw(:), intd(:)
INTEGER_M, parameter :: iprint_mdi_def = 0 ! print NULL=1, print value=0
INTEGER_M iprint_mdi
logical LLprint_mdi

!--   (a) Only PE#1 does I/O
!     (b) All other PEs send data to PE#1

!      write(0,*)'prtdata('//trim(dtname)//') : PE#',
!     $     ODBMP_myproc,':',target

if (ODBMP_myproc /= rootPE .and. ODBMP_myproc /= target) return

if (db_trace) then
  trace_info(:) = (/target, ilow, nrows, ncols, ilen, 0/)
  CALL cODB_trace(handle, 1,'prtdata:'//filename, &
                  trace_info, size(trace_info))
endif

LLio = (ODBMP_myproc == rootPE)

if (target == rootPE .and. LLio) then
  LLsend = .FALSE.
  LLrecv = .FALSE.
  LLfill = .TRUE.
else if (target == ODBMP_myproc) then
  LLsend = .TRUE.
  LLrecv = .FALSE.
  LLfill = .TRUE.
else
  LLsend = .FALSE.
  LLrecv = .TRUE.
  LLfill = .FALSE.
endif

if (LLio .and. open_file) then
  CALL cODB_openprt(trim(filename), iret)
endif

if (LLio) then
  recip = target
else
  recip = -rootPE
endif

if (.not. LLfill) goto 9999

write(cmyproc,'(i6)') ODBMP_myproc
cmyproc = trim(sadjustl(cmyproc))
!CALL DATE_AND_TIME(cdate, ctime)
CALL cODB_datetime(idate, itime)
cdate= ' '
write(cdate(1:8),'(i8.8)') idate
ctime=' '
write(ctime(1:6),'(i6.6)') itime

is_table = (dtname(1:1) == '@')
clabel = 'VIEW'
if (is_table) clabel = 'TABLE'

write(crows,*) nrows
write(ccols,*) ncols

iline = 1
write(cline(iline),'(a)')&
     &colon//space//trim(clabel)//'="'//&
     &trimadjL(dtname)//&
     &'" on '//trim(cdate)//' at '//trim(ctime(1:6))

iline = 2
write(cline(iline),'(a)')&
     &colon//' PE#'//trim(cmyproc)//', size = '//&
     &trimadjL(crows)//&
     &' x '//&
     &trimadjL(ccols)

has_members = .FALSE.

if (ilow == 0) then
  jsta = 1
  jend = ncols + 1
  allocate(ctrlw(nrows))
  ctrlw(:) = 0
  allocate(intd(nrows))
  intd(1:nrows) = d(1:nrows,ilow)
  CALL cODB_get_control_word(intd,0,nrows,0,ctrlw)
  deallocate(intd)
else
  jsta = 1
  jend = ncols
endif

CALL util_igetenv('ODB_PRINT_DATA_COL', idata_col_def, idata_col)
allocate(LLskip_this(jsta:jend))
LLskip_this(jsta:jend) = .FALSE.

CALL util_igetenv('ODB_PRINT_MDI', iprint_mdi_def , iprint_mdi)
LLprint_mdi = (iprint_mdi == 1)

!--   Print variable names (w/o member names, though)
iline = 3
cline(iline) = colon
k = 1
do jc=jsta,jend
  j = jc
  if (jc > ncols) j = ilow
  if (itype(j) == pdbidx%id) then
    kinc(j) = pdbidx%len
  else if (itype(j) == pint%id) then
    kinc(j) = pint%len
  else if (itype(j) == puint%id) then
    kinc(j) = puint%len
  else if (itype(j) == preal%id) then
    kinc(j) = preal%len
  else if (itype(j) == pstring%id) then
    kinc(j) = pstring%len
  else if (itype(j) == pbitf%id) then
    kinc(j) = pbitf%len
    if (IAND(idata_col,8) /= 8) then ! Check for 4th bit = 1 ?
      LLskip_this(jc) = .TRUE.
      cycle
    endif
  else if (itype(j) == phex%id) then
    kinc(j) = phex%len
  else if (itype(j) == pyyyymmdd%id) then
    kinc(j) = pyyyymmdd%len
  else if (itype(j) == phhmmss%id) then
    kinc(j) = phhmmss%len
  else
    kinc(j) = punknown%len
  endif
  buf = trimadjL(names(j))
  iat = index(buf,'@')
  if (iat > 0) buf(iat:) = space
  if (itype(j) == puint%id) then
    idot = index(buf,'.')
    if (idot > 0) buf(idot:) = space
    has_members = has_members .or. (idot > 0)
  endif
  if (buf(1:11) == 'LINKOFFSET(') then
    if (IAND(idata_col,4) /= 4) then ! Check for 3rd bit = 1 ?
      LLskip_this(jc) = .TRUE.
      cycle
    endif
    buf(1:11) = space
    ipar = index(buf,')')
    if (ipar > 0) buf(ipar:) = space
    buf = 'OFF_'//trimadjL(buf)
  else if (buf(1:8) == 'LINKLEN(') then
    if (IAND(idata_col,2) /= 2) then ! Check for 2nd bit = 1 ?
      LLskip_this(jc) = .TRUE.
      cycle
    endif
    buf(1:8) = space
    ipar = index(buf,')')
    if (ipar > 0) buf(ipar:) = space
    buf = 'LEN_'//trimadjL(buf)
  endif
  if (IAND(idata_col,1) /= 1) then ! Check for 1st bit = 1 ?
    LLskip_this(jc) = .TRUE.
    cycle
  endif
  cline(iline)(k+1:k+kinc(j)) = space//trim(buf)
  cline(iline)(k+1:k+kinc(j)) = sadjustr(cline(iline)(k+1:k+kinc(j)))
  k = k + kinc(j)
enddo

iline = 4
if (has_members) then
!--   Bitfield members present ==> print member names
  cline(iline) = colon
  k = 1
  do jc=jsta,jend
    if (LLskip_this(jc)) cycle
    j = jc
    if (jc > ncols) j = ilow
    if (itype(j) == puint%id) then
      buf = trimadjL(names(j))
      idot = index(buf,'.')
      if (idot > 0) then
        buf(:idot) = space
        buf = '.'//trimadjL(buf)
        iat = index(buf,'@')
        if (iat > 0) buf(iat:) = space
      else
        buf = space
      endif
    else
      buf = space
    endif
    cline(iline)(k+1:k+kinc(j)) = space//trim(buf)
    cline(iline)(k+1:k+kinc(j)) = sadjustr(cline(iline)(k+1:k+kinc(j)))
    k = k + kinc(j)
  enddo
else
  cline(iline) = null ! ==> This line will not be printed at all
endif

!--   Print TABLE names the variables belong to
iline = 5
cline(iline) = colon
k = 1
do jc=jsta,jend
  if (LLskip_this(jc)) cycle
  j = jc
  if (jc > ncols) j = ilow
  buf = trimadjL(names(j))
  iat = index(buf,'@')
  if (iat > 0) then
    buf(:iat) = space
    buf = '@'//trimadjL(buf)
  endif
  cline(iline)(k+1:k+kinc(j)) = space//trim(buf)
  cline(iline)(k+1:k+kinc(j)) = sadjustr(cline(iline)(k+1:k+kinc(j)))
  k = k + kinc(j)
enddo

!--   Handle underline
iline = 6
cline(iline) = cline(iline-1)
do j=2,ilen
  if (cline(iline)(j:j) /= space) cline(iline)(j:j) = '='
enddo

!-flop-OMP PARALLEL PRIVATE(i,iline)
!-flop-OMP DO SCHEDULE(DYNAMIC,1)
do i=1,nrows
  iline = 6 + i
  cline(iline) = space
enddo
!-flop-OMP END DO
!-flop-OMP END PARALLEL

#ifndef SGI
!-flop-OMP PARALLEL PRIVATE(i,iline,jc,j,buf,idot,iexp,jj,ib,ich,k,tmp,ok)
!-flop-OMP DO SCHEDULE(DYNAMIC,1)
#endif
do i=1,nrows
  iline = 6 + i
  k = 1
  cline(iline) = space
  do jc=jsta,jend
    if (LLskip_this(jc)) cycle
    j = jc
    if (jc > ncols) j = ilow
    buf = space
    if (itype(j) == pdbidx%id) then
       write(buf,fmt=pdbidx%fmt) ctrlw(i)
    else if (itype(j) == pint%id) then
      if (LLprint_mdi .and. abs(d(i,j)) == ODB_NMDI) then
        buf(1:4) = 'NULL'
      else
        write(buf(1:20), '(f20.0)') d(i,j)
        idot = index(buf, '.')
        if (idot > 0) buf(idot:) = space
      endif
    else if (itype(j) == puint%id) then
      if (LLprint_mdi .and. abs(d(i,j)) == ODB_NMDI) then
        buf(1:4) = 'NULL'
      else
        write(buf(1:20), '(f20.0)') d(i,j)
        idot = index(buf, '.')
        if (idot > 0) buf(idot:) = space
      endif
    else if (itype(j) == preal%id) then
      if (LLprint_mdi .and. abs(d(i,j)) == ODB_NMDI) then
        buf(1:4) = 'NULL'
      else
        write(buf, fmt=preal%fmt) d(i,j)
        buf = trim(sadjustl(buf))
        iexp = scan(trim(buf),'eE')
        if (iexp == 0) then
          do jj=len_trim(buf),1,-1
            if ( buf(jj:jj) /= '0' ) exit
            buf(jj:jj) = space
          enddo
          buf = trim(sadjustl(buf))
          idot = index(buf,'. ')
          if (idot > 0) buf(idot:) = space
        endif
      endif
    else if (itype(j) == pstring%id) then
      write(buf, fmt=pstring%fmt) d(i,j)
      do ib=1,kinc(j)
        ich = ichar(buf(ib:ib))
        ok = (ich >= 32 .and. ich <= 126) ! ASCII-range of accepted printables
        if (.not. ok) buf(ib:ib) = '?'
      enddo
    else if (itype(j) == pbitf%id) then
      CALL cODB_d2u(d(i,j), tmp)
      write(buf, fmt=pbitf%fmt) tmp
    else if (itype(j) == phex%id) then
      CALL cODB_d2u(d(i,j), tmp)
      write(buf, fmt=phex%fmt) tmp
    else if (itype(j) == pyyyymmdd%id) then
      if (LLprint_mdi .and. abs(d(i,j)) == ODB_NMDI) then
        buf(1:4) = 'NULL'
      else
        write(buf, fmt=pyyyymmdd%fmt) int(d(i,j))
      endif
    else if (itype(j) == phhmmss%id) then
      if (LLprint_mdi .and. abs(d(i,j)) == ODB_NMDI) then
        buf(1:4) = 'NULL'
      else
        write(buf, fmt=phhmmss%fmt) int(d(i,j))
      endif
    else
      write(buf, fmt=punknown%fmt)
    endif

!cc!-- are these two thread safe ?? or should they be under lock()/critical region ?
    cline(iline)(k+1:k+kinc(j)) = trim(sadjustl(buf))
    cline(iline)(k+1:k+kinc(j)) = sadjustr(cline(iline)(k+1:k+kinc(j)))

    k = k + kinc(j)
    if (jc < jend .and. mod(jc,wrapcol) == 0) then
      cline(iline)(k+1:k+1) = newline
      k = k + 1
    endif
  enddo ! do jc=jsta,jend
enddo ! do i=1,nrows
#ifndef SGI
!-flop-OMP END DO
!-flop-OMP END PARALLEL
#endif

9999 continue

if (ODBMP_testready(recip)) then
  if (LLsend) then
    iret = ODB_distribute(cline, rootPE)
  else if (LLrecv) then
    iret = ODB_distribute(cline, -target)
  endif
endif

if (LLio) then
  if (target == rootPE) then
    write(ccols,*) count(.not.LLskip_this(:))
    write(ctmp,*) size(nglb_rows)
    cinfo = colon//space//trimadjL(ccols)//space//trimadjL(ctmp)
    do j=1,size(nglb_rows)
      write(ctmp,*) nglb_rows(j)
      cinfo = trimadjL(cinfo)//space//trimadjL(ctmp)
    enddo
    CALL cODB_lineprt(trim(cinfo)//newline, iret)
  endif
  if (.not.is_table .and. target == rootPE) then
    CALL cODB_sqlprint(handle, dtname, iret)
  endif
  nlines = 0
  do iline=1,size(cline)
    if (cline(iline)(1:1) /= null) then
      CALL cODB_lineprt(trim(cline(iline))//newline, iret)
      nlines = nlines + 1
    endif
  enddo
endif

if (allocated(LLskip_this)) deallocate(LLskip_this)
if (allocated(ctrlw))       deallocate(ctrlw)

if (LLio .and. close_file) then
  CALL cODB_closeprt(iret)
endif

if (db_trace) then
  trace_info(:) = (/target, ilow, nrows, ncols, ilen, nlines/)
  CALL cODB_trace(handle, 0,'prtdata:'//filename, &
                  trace_info, size(trace_info))
endif
END SUBROUTINE prtdata

FUNCTION ODB_pack(handle, dtname, poolno) RESULT(rc)
INTEGER_M, intent(in)           :: handle
character(len=*), intent(in)    :: dtname
INTEGER_M, intent(in), optional :: poolno
INTEGER_M :: rc, ipoolno, ipack
rc = 0
ipack = 1
if (check(handle, 'ODB_pack')) then
  ipoolno = get_poolno(handle, poolno)
  ipack = 1
  CALL cODB_packer(handle, ipoolno, ctrim(dtname), ipack, rc)
  if (rc < 0) then
    CALL ODB_abort('ODB_packer',&
     &'Cannot pack TABLE="'//trim(dtname)//'"',&
     &rc)
    return
  endif
endif
END FUNCTION ODB_pack



FUNCTION ODB_unpack(handle, dtname, poolno) RESULT(rc)
INTEGER_M, intent(in)           :: handle
character(len=*), intent(in)    :: dtname
INTEGER_M, intent(in), optional :: poolno
INTEGER_M :: rc, ipoolno, ipack
rc = 0
if (check(handle, 'ODB_unpack')) then
  ipoolno = get_poolno(handle, poolno)
  ipack = 0
  CALL cODB_packer(handle, ipoolno, ctrim(dtname), ipack, rc)
  if (rc < 0) then
    CALL ODB_abort('ODB_packer',&
     &'Cannot unpack TABLE="'//trim(dtname)//'"',&
     &rc)
    return
  endif
endif
END FUNCTION ODB_unpack


FUNCTION ODB_gethandle(handle, dtname) RESULT(rc)
INTEGER_M, intent(in)           :: handle
character(len=*), intent(in)    :: dtname
INTEGER_M :: rc
rc = 0
if (check(handle, 'ODB_gethandle')) then
  CALL cODB_gethandle(handle, ctrim(dtname), rc)
  if (rc <= 0) then
    CALL ODB_abort('ODB_gethandle',&
     &'Invalid VIEW/TABLE-handle for "'//trim(dtname)//'"',&
     &rc)
    return
  endif
endif
END FUNCTION ODB_gethandle


FUNCTION ODB_get_update_info(handle, dtname, colput) RESULT(rc)
INTEGER_M, intent(in)         :: handle
character(len=*), intent(in)  :: dtname
logical, intent(out)          :: colput(:)
INTEGER_M :: can_update(size(colput))
INTEGER_M :: rc, ncols
rc = 0
colput(:) = .FALSE. ! be conservative on this
if (check(handle, 'ODB_get_update_info')) then
  ncols = size(colput)
  can_update(:) = 0
  CALL cODB_update_info(handle, ctrim(dtname), ncols, can_update, rc)
  if (ncols >=1 .and. ncols <= size(colput)) then
    colput(1:ncols) = (can_update(1:ncols) == 1)
  endif
endif
END FUNCTION ODB_get_update_info

END MODULE odb
