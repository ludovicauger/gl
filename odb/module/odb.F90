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

#define trimadjL(x) trim(sadjustl(x))
#define trimadjR(x) trim(sadjustr(x))

INTERFACE ODB_put
MODULE PROCEDURE &
  & ODB_dput, ODB_iput, ODB_rput
END INTERFACE

INTERFACE ODB_get
MODULE PROCEDURE &
  & ODB_dget, ODB_iget, ODB_rget
END INTERFACE

INTERFACE ODB_distribute
MODULE PROCEDURE & 
  & ODB_distribute_str  , ODB_distribute_vecstr, &
  & ODB_distribute_int  , ODB_distribute_vecint, &
  & ODB_distribute_real8, ODB_distribute_vecreal8, &
  & ODB_distribute_real4, ODB_distribute_vecreal4
END INTERFACE

INTERFACE ODB_ctrlw_sort
MODULE PROCEDURE &
  & ODB_ictrlw_sort, &
  & ODB_rctrlw_sort, &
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
public :: ODB_ctrlw_sort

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
    CALL cODB_trace(handle, -1,'ODB_getindices:'//trim(view), info, size(info))
  endif

  indices(:,:) = -1953789045 ! the same as 0x8B8B8B8B
  do jt=1,ntables
    CALL codb_getindex( &
      handle, ipoolno, &
      view, tablez(jt), &
      idxlen, indices(nstart_pos,jt), &
      rc)
    if (db_trace) then
      info(1) = ipoolno
      info(2) = nstart_pos
      info(3) = idxlen
      info(4) = rc
      info(5) = jt
      CALL cODB_trace(handle, -1,'ODB_getindices:'//trim(view)//&
                     '['//trim(tablez(jt))//']', info, 5)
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
    CALL cODB_trace(handle, -1,'ODB_putindices:'//trim(view), info, size(info))
  endif

  do jt=1,ntables
    CALL codb_putindex( &
      handle, ipoolno, &
      view, tablez(jt), &
      idxlen, indices(nstart_pos,jt), &
      rc)
    if (db_trace) then
      info(1) = ipoolno
      info(2) = nstart_pos
      info(3) = idxlen
      info(4) = rc
      info(5) = jt
      CALL cODB_trace(handle, -1,'ODB_putindices:'//trim(view)//&
                     '['//trim(tablez(jt))//']', info, 5)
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


FUNCTION ODB_init(myproc, nproc, pid) RESULT(rc)
implicit none
INTEGER_M, intent(out), optional :: myproc, nproc, pid
INTEGER_M :: rc, getpid
external getpid
rc = 0
if (.not. db_initialized) CALL init_db()
if (present(myproc)) myproc = ODBMP_myproc
if (present(nproc)) nproc = ODBMP_nproc
if (present(pid)) pid = getpid()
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
INTEGER_M :: isave, tmp
character(len=dbnamelen) dbname

rc = 0
if (check(handle, 'ODB_close')) then
  isave = 0              ! By default: Do NOT save
  if (present(save)) then
    if (save) isave = 1
  endif
  if (db(handle)%readonly) isave = 0

  dbname = db(handle)%name

  CALL cODB_trace(handle, 1,'ODB_close:'//trim(dbname), isave, 1)

  if (isave == 1) then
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

    allocate(ctable(ntables))
    rc = ODB_getnames(handle, '*', 'table', ctable)

    do j=1,glbNpools
      if (ODBMP_physproc(j) /= ODBMP_myproc) then
        db(handle)%fsize(j,:) = 0
      endif
    enddo

    locNpools = db(handle)%locNpools
    do j=1,locNpools
      npoolidx = db(handle)%poolidx(j)
      do k=1,ntables
        CALL cODB_tablesize(&
         &trim(dbname), trim(ctable(k)(2:)), npoolidx, rc)
        if (rc >= 0) db(handle)%fsize(npoolidx,k) = rc
      enddo
    enddo

    deallocate(ctable)

    CALL ODBMP_global('MAX', db(handle)%fsize)

    if (ODBMP_myproc == 1) then
!--   Write part#2 
      CALL cODB_write_metadata2(&
       &handle, iounit, glbNpools, ntables,&
       &db(handle)%fsize(1,1), rc)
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
    CALL ODB_abort('ODB_close',&
     &'Unable to close DB="'//&
     &trim(dbname)//'"',&
     &rc)
    return
  endif

  db(handle)%altered = .FALSE.
  db(handle)%inuse = .FALSE.

  CALL cODB_trace(handle, 0,'ODB_close:'//trim(dbname), isave, 1)
endif
END FUNCTION ODB_close



FUNCTION ODB_open(dbname, status, npools) RESULT(handle)
implicit none
character(len=*), intent(in)    :: dbname
character(len=*), intent(in)    :: status
INTEGER_M, intent(inout)        :: npools
INTEGER_M :: rc, handle
INTEGER_M :: iret
character(len=len(status)) CL_status
INTEGER_M :: j, iounit
logical newdb, okay
logical readonly
character(len=len(dbname) + 40) :: srcpath, datapath
character(len=1024)             :: env, env_srcpath, env_datapath

handle = get_handle()
okay = check(handle, 'ODB_open')

!-- removed on 13/10/2000 by SS, since dbname now intent(in) only
!if (ODBMP_myproc /= 1) dbname = ' '
!rc = ODB_distribute(dbname)

if (db_trace) then
  CALL cODB_trace(handle, 1,&
   &'ODB_open:'//trim(dbname)//':'//trim(status), &
   &idummy, 0)
endif

if (.not. okay) return

call getenv('PWD', env)
srcpath = 'ODB_SRCPATH_'//trim(dbname)
call getenv(trim(srcpath), env_srcpath)
datapath = 'ODB_DATAPATH_'//trim(dbname)
call getenv(trim(datapath), env_datapath)
if (env_srcpath  == ' ') call putenv(trim(srcpath)//'='//trim(env))
if (env_datapath == ' ') call putenv(trim(datapath)//'='//trim(env))

CL_status = trim(sadjustl(status))
CALL toupper(CL_status)

readonly = .FALSE.

100 continue
rc = 1
iounit = -1

select case (CL_status)

case ('NEW', 'CREATE')
if (ODBMP_myproc == 1) then
  CALL cma_open(iounit, dbname, 'w', rc)
  if (rc < 1) then
    CALL ODB_abort('ODB_open',&
     &'Cannot create DB="'//&
     &trimadjL(dbname)//'"',&
     &rc)
    rc = -1
    goto 9999
  endif
endif
newdb = .TRUE.

case ('OLD', 'R/W', 'READ WRITE', 'READWRITE', 'READ/WRITE')
if (ODBMP_myproc == 1) then
  CALL cma_open(iounit, dbname, 'r', rc)
  if (rc < 1) then
    CALL ODB_abort('ODB_open',&
     &'Cannot open DB="'//&
     &trimadjL(dbname)//'"',&
     &rc)
    rc = -2
    goto 9999
  endif
endif
newdb = .FALSE.

case ('R/O','READONLY','READ','READ ONLY','READ/ONLY','R')
readonly = .TRUE.
CL_status = 'OLD'
goto 100

case ('*', 'UNKNOWN', 'UPDATE', 'APPEND', 'ADD', 'WRITE', 'W', 'A')
if (ODBMP_myproc == 1) then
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

iret = 0
if (rc == 1) then
  CALL open_db(handle, dbname, npools, iounit, newdb, readonly, rc)
  if (rc > 0) then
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
  CALL cODB_trace(handle, 0,&
   &'ODB_open:'//trim(dbname)//':'//trim(status), &
   &npools, 1)
endif
END FUNCTION ODB_open



FUNCTION ODB_store(handle, poolno) RESULT(rc)
implicit none
INTEGER_M, intent(in)  :: handle
INTEGER_M, intent(in), optional :: poolno
INTEGER_M :: rc, ipoolno, iret

rc = 0
if (check(handle, 'ODB_store')) then
  if (db(handle)%readonly) return
  ipoolno = get_poolno(handle, poolno)
  CALL cODB_trace(handle, 1, 'ODB_store', ipoolno, 1)
  CALL cODB_store(handle, ipoolno, rc)
  CALL cODB_trace(handle, 0, 'ODB_store', rc, 1)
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

rc = 0
if (check(handle, 'ODB_load')) then
  ipoolno = get_poolno(handle, poolno)
  CALL cODB_trace(handle, 1, 'ODB_load', ipoolno, 1)
  CALL cODB_load(handle, ipoolno, rc)
  CALL cODB_trace(handle, 0, 'ODB_load', rc, 1)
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

INTEGER_M :: rc, nset, j
logical on_error, recreate, is_table, fromfile
character(len=maxstrlen) CL_where, CL_orderby
character(len=maxstrlen) CL_uniqueby, CL_set
character(len=maxstrlen) CL_query

is_table = .FALSE.
if (len(dtname) >= 1) then
  is_table = (dtname(1:1) == '@')
endif

CALL cODB_trace(handle, 1,'ODB_addview:'//trim(dtname), idummy, 0)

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

CALL cODB_trace(handle, 0,'ODB_addview:'//trim(dtname), rc, 1)

END FUNCTION ODB_addview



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
    CALL cODB_trace(handle, 1,&
       &'ODB_select:'//trim(dtname)//':'//trim(CL_PEvar), &
       &info, 2)
  else
    CALL cODB_trace(handle, 1,'ODB_select:'//trim(dtname), idummy, 0)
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
     &dtname, nrowvec, ncols, rc,&
     &CL_PEvar, npes, ireplicate)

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
    CALL cODB_select(handle, ipoolno, dtname, nrows, ncols, rc)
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
  nra = nrows + mod(nrows+1,2)
endif

if (db_trace) then
  info(1) = 0
  if (present(nra)) info(1) = nra
  info(2) = nrows
  info(3) = ncols
  CALL cODB_trace(handle, 0,'ODB_select:'//trim(dtname), info, 3)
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
  CALL cODB_cancel(handle, ipoolno, dtname, rc)
  if (db_trace) then
    info(1) = ipoolno
    info(2) = rc
    CALL cODB_trace(handle, -1,'ODB_cancel:'//trim(dtname), info, 2)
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
INTEGER_M :: ipoolno, isave, info(2)
logical is_table
character(len=maxvarlen), allocatable :: cltable(:)
character(len=maxvarlen) CLname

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
    CALL cODB_trace(handle, 1, 'ODB_swapout:'//trim(dtname),&
     &info, size(info))
  endif

  rctot = 0
  if (is_table) then
    CALL cODB_swapout(handle, ipoolno, dtname, isave, rc)
    rctot = rc
  else if (dtname == '*') then ! Get ALL the tables
    ntables = ODB_getnames(handle, '*', 'table')
    allocate(cltable(ntables))
    ntables = ODB_getnames(handle, '*', 'table', cltable)
    do j=1,ntables
      CALL cODB_swapout(handle, ipoolno, cltable(j), isave, rc)
      if (rc < 0) then
        CLname = cltable(j)
        goto 99
      endif
      rctot = rctot + rc
    enddo
  else ! Get all tables associated with this view
    ntables = ODB_getnames(handle, dtname, 'table')
    allocate(cltable(ntables))
    ntables = ODB_getnames(handle, dtname, 'table', cltable)
    do j=1,ntables
      CALL cODB_swapout(handle, ipoolno, cltable(j), isave, rc)
      if (rc < 0) then
        CLname = cltable(j)
        goto 99
      endif
      rctot = rctot + rc
    enddo
  endif
99 continue
  if (allocated(cltable)) deallocate(cltable)
  if (rc < 0) then
    CALL cODB_trace(handle, 0, 'ODB_swapout:'//trim(dtname), rc, 1)
    CALL ODB_abort('ODB_swapout',&
     &'Unable to swapout TABLE="'//&
     &trim(CLname)//'"',&
     &rc)
    return
  else
    CALL cODB_trace(handle, 0, 'ODB_swapout:'//trim(dtname), rctot, 1)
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
  CALL cODB_getsize(handle, ipoolno,dtname, nrows, ncols, rc)
  if (db_trace) then
    info(1) = ipoolno
    info(2) = rc
    info(3) = nrows
    info(4) = ncols
    info(5) = nrows + mod(nrows+1,2)
    CALL cODB_trace(handle, -1,'ODB_getsize:'//trim(dtname), info, 5)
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
  nra = nrows + mod(nrows+1,2)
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

#define REAL_VERSION 4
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

is_table = .FALSE.
if (len(dtname) >= 1) then
  is_table = (dtname(1:1) == '@')
endif

CALL cODB_trace(handle, 1, 'ODB_print:'//trim(dtname),idummy, 0)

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
    call system('cat '//trim(CL_file))
    call util_remove_file(trim(CL_file), iret)
  endif

  CALL ODBMP_sync()
endif

CALL cODB_trace(handle, 0, 'ODB_print:'//trim(dtname),idummy, 0)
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


FUNCTION ODB_distribute_vecreal4(s, target) RESULT(rc)
REAL_M, intent(inout) :: s(:)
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
  CALL ODB_abort('ODB_distribute_vecreal4','Data delivery failed',rc)
  return
endif
rc = size(s)
END FUNCTION ODB_distribute_vecreal4


FUNCTION ODB_distribute_real8(s, target) RESULT(rc)
REAL_B, intent(inout) :: s
INTEGER_M, intent(in), optional :: target
INTEGER_M :: rc
REAL_B tmp(1)
tmp(1) = s
rc = ODB_distribute(tmp, target)
s = tmp(1)
END FUNCTION ODB_distribute_real8


FUNCTION ODB_distribute_real4(s, target) RESULT(rc)
REAL_M, intent(inout) :: s
INTEGER_M, intent(in), optional :: target
INTEGER_M :: rc
REAL_M tmp(1)
tmp(1) = s
rc = ODB_distribute(tmp, target)
s = tmp(1)
END FUNCTION ODB_distribute_real4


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




SUBROUTINE open_db(handle, dbname, npools, iounit, newdb, readonly, rc)
implicit none
INTEGER_M, intent(in)  :: handle, iounit
logical, intent(in)  :: newdb, readonly
INTEGER_M, intent(inout) :: npools
character(len=*), intent(in) :: dbname
INTEGER_M, intent(out) :: rc
INTEGER_M :: j, npoolidx, is_new
INTEGER_M :: glbNpools, locNpools, ntables
INTEGER_M :: tmp
INTEGER_M :: ioddl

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

if (.not. newdb) then
  if (ODBMP_myproc == 1) then
    CALL cODB_read_metadata(&
     &handle, iounit, glbNpools, &
     &db(handle)%CreationDT, db(handle)%AnalysisDT,&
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
endif

if (ODBMP_myproc == 1) then
  tmp = npools
else
  tmp = 0
endif

CALL ODBMP_global('SUM',tmp)
npools = tmp
glbNpools = npools

if (ODBMP_nproc > glbNpools) then
!--   Hopefully this "little-silly" restriction could go one day ...
  CALL ODB_abort('open_db',&
   &'Global no. of pools less than NPROC in DB="'//&
   &trim(dbname)//'"',&
   &glbNpools)
  rc = -3
  return
endif

npoolidx = 0
do j=1,npools
  if (ODBMP_physproc(j) == ODBMP_myproc) npoolidx = npoolidx + 1
enddo

locNpools = npoolidx
allocate(db(handle)%poolidx(locNpools))
db(handle)%glbNpools = glbNpools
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

do j=1,locNpools
  npoolidx = db(handle)%poolidx(j)
  CALL cODB_create_pool(handle, dbname, npoolidx, is_new, rc)
  if (rc /= npoolidx) then
    rc = -(1000 + abs(npoolidx))
    return
  endif
enddo

allocate(db(handle)%fsize(glbNpools,ntables))

if (.not. newdb .and. .not. readonly) then
  if (ODBMP_myproc == 1) then
    CALL cODB_read_metadata2(&
     &handle, iounit, glbNpools, ntables,&
     &db(handle)%fsize(1,1), rc)
    if (rc /= ntables) then
      CALL ODB_abort('open_db',&
       &'Inconsistent no. of tables (part#2), DB="'//&
       &trim(dbname)//'"',&
       &rc)
      rc = -4
      return
    endif
  else
    db(handle)%fsize(:,:) = 0
  endif
else
  db(handle)%fsize(:,:) = 0
endif

if (.not. readonly) then
  CALL ODBMP_global('SUM', db(handle)%fsize)
endif


!     Internal key (user column#0) : Formula to be satisfied:

!     a) npools * scalef + maxrows = rmaxint
!     b) maxrows = scalef - 1

!     ==> scalef = (rmaxint + 1)/(npools + 1)


#ifndef DEBUG
db(handle)%scalef = int((rmaxint + 1)/(npools + 1))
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

if (ODBMP_myproc == 1) then
  write(0,*) 'OPEN_DB: handle=',handle
  write(0,*) 'DataBase-name="'//trim(db(handle)%name)//'"'
  write(0,*) 'inuse ? ',db(handle)%inuse
  write(0,*) 'newdb ? ',db(handle)%newdb
  write(0,*) 'readonly ? ',db(handle)%readonly
  write(0,*) 'no. of global pools = ',db(handle)%glbNpools
  write(0,*) 'no. of local pools = ',db(handle)%locNpools
  write(0,*) 'sequence no. scaling factor = ',db(handle)%scalef
  write(0,*) 'max. no. of rows per pool = ',db(handle)%maxrows
  write(0,*) 'iounit = ',iounit
  write(0,*) 'ntables = ',ntables
!         do j=1,db(handle)%locNpools
!            write(0,*) 'Local pool index#',j,' = ',db(handle)%poolidx(j)
!         enddo
  write(0,*)'END of OPEN_DB'
endif

if (newdb .AND. ODBMP_myproc == 1) then
  CALL cODB_write_metadata(&
   &handle, iounit, glbNpools,&
   &db(handle)%CreationDT, db(handle)%AnalysisDT,&
   &rc)
  if (rc /= ntables) then
    CALL ODB_abort('open_db',&
     &'Unable to write metadata (part#1) for DB="'//&
     &trim(dbname)//'"',&
     &rc)
    rc = -5
    return
  endif
  CALL cODB_write_metadata2(&
   &handle, iounit, glbNpools, ntables,&
   &db(handle)%fsize(1,1), rc)
  if (rc /= ntables) then
    CALL ODB_abort('open_db',&
     &'Unable to write metadata (part#2) for DB="'//&
     &trim(dbname)//'"',&
     &rc)
    rc = -6
    return
  endif
  CALL cODB_write_metadata3(handle, iounit, rc)
  if (rc < 0) then
    CALL ODB_abort('open_db',&
     &'Unable to write metadata (part#3) for DB="'//&
     &trim(dbname)//'"',&
     &rc)
     rc = -7
     return
  endif
  CALL cma_open(ioddl, trim(db(handle)%name)//'.sch', 'w', rc)
  if (rc < 0) then
    CALL ODB_abort('open_db',&
      &'Unable to open DDL-file '//trim(db(handle)%name)//'.sch for DB="'//&
     &trim(dbname)//'"',&
     &rc)
     rc = -8
     return
  endif
  CALL write_ddl(handle, ioddl, rc)
  if (rc < 0) then
    CALL ODB_abort('open_db',&
      &'Unable to write DDL-file '//trim(db(handle)%name)//'.sch for DB="'//&
     &trim(dbname)//'"',&
     &rc)
     rc = -9
     return
  endif
  CALL cma_close(ioddl, rc)
  if (rc < 0) then
    CALL ODB_abort('open_db',&
      &'Unable to close DDL-file '//trim(db(handle)%name)//'.sch for DB="'//&
     &trim(dbname)//'"',&
     &rc)
     rc = -10
     return
  endif
endif

rc = db(handle)%locNpools
END SUBROUTINE open_db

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
logical, intent(in)          :: open_file, close_file
!c      character(len=ilen) prev
character(len=40) buf
INTEGER_M, parameter :: idata_col_def = 7 ! Bits == 111
INTEGER_M :: idata_col
INTEGER_M, parameter :: rootPE = 1
INTEGER_M :: i, j, jj, idot, iret, iexp, ipar, iat, tmp
INTEGER_M :: jc, jsta, jend, recip
INTEGER_M :: k, kinc(ilow:ncols), ib, ich, iline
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
INTEGER_M, allocatable :: ctrlw(:)

!--   (a) Only PE#1 does I/O
!     (b) All other PEs send data to PE#1

!      write(0,*)'prtdata('//trim(dtname)//') : PE#',
!     $     ODBMP_myproc,':',target

if (ODBMP_myproc /= rootPE .and. ODBMP_myproc /= target) return

if (db_trace) then
  trace_info(:) = (/target, ilow, nrows, ncols, ilen, 0/)
  CALL cODB_trace(handle, 1,'prtdata:'//trim(filename), &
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
CALL DATE_AND_TIME(cdate, ctime)

is_table = (dtname(1:1) == '@')
clabel = 'VIEW'
if (is_table) clabel = 'TABLE'

write(crows,*) nrows
write(ccols,*) ncols

iline = 1
write(cline(iline),'(a)')&
     &colon//' '//trim(clabel)//'="'//&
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
  CALL cODB_get_control_word(&
       d(1,ilow),ODB_SIZEOF_REAL8/ODB_SIZEOF_INT,&
       nrows,0,ctrlw)
else
  jsta = 1
  jend = ncols
endif

CALL util_igetenv('ODB_PRINT_DATA_COL', idata_col_def, idata_col)
allocate(LLskip_this(jsta:jend))
LLskip_this(jsta:jend) = .FALSE.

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
  if (iat > 0) buf(iat:) = ' '
  if (itype(j) == puint%id) then
    idot = index(buf,'.')
    if (idot > 0) buf(idot:) = ' '
    has_members = has_members .or. (idot > 0)
  endif
  if (buf(1:11) == 'LINKOFFSET(') then
    if (IAND(idata_col,4) /= 4) then ! Check for 3rd bit = 1 ?
      LLskip_this(jc) = .TRUE.
      cycle
    endif
    buf(1:11) = ' '
    ipar = index(buf,')')
    if (ipar > 0) buf(ipar:) = ' '
    buf = 'OFF_'//trimadjL(buf)
  else if (buf(1:8) == 'LINKLEN(') then
    if (IAND(idata_col,2) /= 2) then ! Check for 2nd bit = 1 ?
      LLskip_this(jc) = .TRUE.
      cycle
    endif
    buf(1:8) = ' '
    ipar = index(buf,')')
    if (ipar > 0) buf(ipar:) = ' '
    buf = 'LEN_'//trimadjL(buf)
  endif
  if (IAND(idata_col,1) /= 1) then ! Check for 1st bit = 1 ?
    LLskip_this(jc) = .TRUE.
    cycle
  endif
  cline(iline)(k+1:k+kinc(j)) = ' '//trim(buf)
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
        buf(:idot) = ' '
        buf = '.'//trimadjL(buf)
        iat = index(buf,'@')
        if (iat > 0) buf(iat:) = ' '
      else
        buf = ' '
      endif
    else
      buf = ' '
    endif
    cline(iline)(k+1:k+kinc(j)) = ' '//trim(buf)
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
    buf(:iat) = ' '
    buf = '@'//trimadjL(buf)
  endif
  cline(iline)(k+1:k+kinc(j)) = ' '//trim(buf)
  cline(iline)(k+1:k+kinc(j)) = sadjustr(cline(iline)(k+1:k+kinc(j)))
  k = k + kinc(j)
enddo

!--   Handle underline
iline = 6
cline(iline) = cline(iline-1)
do j=2,ilen
  if (cline(iline)(j:j) /= ' ') cline(iline)(j:j) = '='
enddo

do i=1,nrows
  iline = iline + 1
  k = 1
  cline(iline) = space
  do jc=jsta,jend
    if (LLskip_this(jc)) cycle
    j = jc
    if (jc > ncols) j = ilow
    buf = ' '
    if (itype(j) == pdbidx%id) then
       write(buf,fmt=pdbidx%fmt) ctrlw(i)
    else if (itype(j) == pint%id) then
      if (abs(d(i,j)) == ODB_NMDI) then
        buf(1:4) = 'NULL'
      else
        write(buf(1:20), '(f20.0)') d(i,j)
        idot = index(buf, '.')
        if (idot > 0) buf(idot:) = ' '
      endif
    else if (itype(j) == puint%id) then
      if (abs(d(i,j)) == ODB_NMDI) then
        buf(1:4) = 'NULL'
      else
        write(buf(1:20), '(f20.0)') d(i,j)
        idot = index(buf, '.')
        if (idot > 0) buf(idot:) = ' '
      endif
    else if (itype(j) == preal%id) then
      if (abs(d(i,j)) == ODB_NMDI) then
        buf(1:4) = 'NULL'
      else
        write(buf, fmt=preal%fmt) d(i,j)
        buf = trim(sadjustl(buf))
        iexp = scan(trim(buf),'eE')
        if (iexp == 0) then
          do jj=len_trim(buf),1,-1
            if ( buf(jj:jj) /= '0' ) exit
            buf(jj:jj) = ' '
          enddo
          buf = trim(sadjustl(buf))
          idot = index(buf,'. ')
          if (idot > 0) buf(idot:) = ' '
        endif
      endif
    else if (itype(j) == pstring%id) then
      write(buf, fmt=pstring%fmt) d(i,j)
      do ib=1,kinc(j)
        ich = ichar(buf(ib:ib))
        ok = (ich >= 32.and. ich <= 126)
        if (.not. ok) buf(ib:ib) = '?'
      enddo
    else if (itype(j) == pbitf%id) then
      CALL cODB_d2u(d(i,j), tmp)
      write(buf, fmt=pbitf%fmt) tmp
    else if (itype(j) == phex%id) then
      CALL cODB_d2u(d(i,j), tmp)
      write(buf, fmt=phex%fmt) tmp
    else if (itype(j) == pyyyymmdd%id) then
      if (abs(d(i,j)) == ODB_NMDI) then
        buf(1:4) = 'NULL'
      else
        write(buf, fmt=pyyyymmdd%fmt) int(d(i,j))
      endif
    else if (itype(j) == phhmmss%id) then
      if (abs(d(i,j)) == ODB_NMDI) then
        buf(1:4) = 'NULL'
      else
        write(buf, fmt=phhmmss%fmt) int(d(i,j))
      endif
    else
      write(buf, fmt=punknown%fmt)
    endif

    cline(iline)(k+1:k+kinc(j)) = trim(sadjustl(buf))
    cline(iline)(k+1:k+kinc(j)) = sadjustr(cline(iline)(k+1:k+kinc(j)))

    k = k + kinc(j)
    if (jc < jend .and. mod(jc,wrapcol) == 0) then
      cline(iline)(k+1:k+1) = newline
      k = k + 1
    endif
  enddo
enddo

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
  CALL cODB_trace(handle, 0,'prtdata:'//trim(filename), &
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
  CALL cODB_packer(handle, ipoolno, dtname, ipack, rc)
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
  CALL cODB_packer(handle, ipoolno, dtname, ipack, rc)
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
  CALL cODB_gethandle(handle, dtname, rc)
  if (rc <= 0) then
    CALL ODB_abort('ODB_gethandle',&
     &'Invalid VIEW/TABLE-handle for "'//trim(dtname)//'"',&
     &rc)
    return
  endif
endif
END FUNCTION ODB_gethandle

END MODULE odb
