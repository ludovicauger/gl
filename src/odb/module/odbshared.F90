MODULE odbshared

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE odbmp ! The message passing module
USE str, only : toupper, tolower, sadjustl, sadjustr

IMPLICIT NONE
SAVE
PUBLIC

#ifndef USE_CTRIM
#define ctrim(x) x
#define CTRIM(x) x
#endif

#define trimadjL(x) trim(sadjustl(x))
#define trimadjR(x) trim(sadjustr(x))

TYPE prt_t
SEQUENCE
INTEGER(KIND=JPIM) :: id
INTEGER(KIND=JPIM) :: len
character(len=40) :: fmt
character(len=40) :: cfmt
END TYPE prt_t

INTEGER(KIND=JPIM), parameter :: ODB_MAXBITS = 32
INTEGER(KIND=JPIM), parameter :: ODB_MAXROWS = 2147483647
INTEGER(KIND=JPIM), parameter :: ODB_SIZEOF_INT   = 4
INTEGER(KIND=JPIM), parameter :: ODB_SIZEOF_REAL4 = 4
INTEGER(KIND=JPIM), parameter :: ODB_SIZEOF_REAL8 = 8

TYPE(prt_t)&
     &pint, puint, preal, pstring, &
     &pbitf, &! (ODB_MAXBITS), 
     &punknown, phex,&
     &pyyyymmdd, phhmmss, &
     &pdbidx, &
     &plinkoffset_t, plinklen_t

INTEGER(KIND=JPIM), parameter :: flag_update = 1
INTEGER(KIND=JPIM), parameter :: flag_pack   = 2
INTEGER(KIND=JPIM), parameter :: flag_get    = flag_update
INTEGER(KIND=JPIM), parameter :: flag_put    = flag_update
INTEGER(KIND=JPIM), parameter :: def_flag    = flag_update ! i.e. GET all, PUT all cols

INTEGER(KIND=JPIM), parameter :: maxstrlen = 32767 ! 65536
INTEGER(KIND=JPIM), parameter :: maxvarlen = 64
INTEGER(KIND=JPIM), parameter :: maxfilen  = 256
INTEGER(KIND=JPIM), parameter :: dbnamelen = 80
REAL(KIND=JPRB),    parameter :: rmaxint = 2147483647.0_JPRB

!-- Note: UNDEFDB brought over from /cc/rd/ifs/module/yomdb.F90 on 20-Mar-2002 by SS
#ifdef RS6K
!-- in the following if 0x7FF7FFFF is used as 4-byte initialization string, would enable better
!   error detection for automatic arrays
!   Use also -qinitauto=7FF7FFFF (Fortran)
INTEGER(KIND=JPIM), parameter :: UNDEFDB =  2146959359 ! "ODB_UNDEF" ; the same as 0x7FF7FFFF
#else
!-- in the following if 0x8B8B8B8B used as an index value on FUJITSU, it triggers SIGBUS error
INTEGER(KIND=JPIM), parameter :: UNDEFDB = -1953789045 ! "ODB_UNDEF" ; the same as 0x8B8B8B8B
#endif
INTEGER(KIND=JPIM) :: UNDEFDB_actual = UNDEFDB

INTEGER(KIND=JPIM), parameter :: ODB_NMDI =  2147483647
REAL(KIND=JPRB),    parameter :: ODB_RMDI = -2147483647.0_JPRB

!--   Newline after certain no. of columns (in prtdata)
INTEGER(KIND=JPIM), parameter :: def_wrapcol = 2147483647
INTEGER(KIND=JPIM)            ::     wrapcol = def_wrapcol

!--   Show database index
INTEGER(KIND=JPIM), parameter :: def_showdbidx = 0
INTEGER(KIND=JPIM)            ::     showdbidx = 0

!--   I/O locking
INTEGER(KIND=JPIM), parameter :: def_haveiolock = 0
INTEGER(KIND=JPIM)            ::     haveiolock = 0

!--   Max no. of simultaneously open DBs
INTEGER(KIND=JPIM), parameter :: def_maxhandle = 3
INTEGER(KIND=JPIM)            :: maxhandle = 0

!--   Determine the leading dimension calculation method
#if defined(RS6K) || defined(SGI)
INTEGER(KIND=JPIM), parameter :: def_lda_method = 2 ! i.e. ld = n, but not power of 2 (which case n+1)
#else
INTEGER(KIND=JPIM), parameter :: def_lda_method = 0 ! i.e. ld = n + mod(n+1,2)
#endif
INTEGER(KIND=JPIM)            ::     lda_method = def_lda_method 

!-- Used in odb_*array_dump()-routines
INTEGER(KIND=JPIM)            :: max_dump_count = 100 ! Redefine via env. ODB_ARRAY_MAX_DUMP_COUNT
INTEGER(KIND=JPIM)            ::     dump_count = 0

!-- Default I/O-method
INTEGER(KIND=JPIM)            :: def_io_method = 1

!-- Default OpenMP I/O choice (0=off, 1=on)
INTEGER(KIND=JPIM)            :: def_io_openmp = 0

TYPE db_t
logical :: inuse
logical :: newdb
logical :: altered
logical :: readonly
INTEGER(KIND=JPIM) :: io_method
INTEGER(KIND=JPIM) :: glbNpools
! glbMaxpoolno: if NOT readonly, then == glbNpools
!               otherwise up to glbNpools before (the first) ODB_addpools()
INTEGER(KIND=JPIM) :: glbMaxpoolno
INTEGER(KIND=JPIM) :: locNpools
INTEGER(KIND=JPIM) :: iounit
INTEGER(KIND=JPIM) :: ntables
INTEGER(KIND=JPIM) :: naid  ! 0 or 5 for io_method=4
INTEGER(KIND=JPIM) :: nfileblocks ! ... of nested iomap-files
INTEGER(KIND=JPIM) :: CreationDT(0:1)
INTEGER(KIND=JPIM) :: AnalysisDT(0:1)
REAL(KIND=JPRB) :: Version_Major, Version_Minor
character(len=dbnamelen) :: name
INTEGER(KIND=JPIM), pointer :: poolidx(:)
INTEGER(KIND=JPIM), pointer :: ioaid(:,:,:) ! glbNpools x ntables x naid
INTEGER(KIND=JPIM), pointer :: grpsize(:)   ! IO_GRPSIZE per each ciomap-file ; maxsize <= glbNpools
character(len=maxvarlen), pointer :: ctables(:) ! cached tablenames; size=ntables
character(len=maxfilen) , pointer :: ciomap(:) ! Aux. FBLOCK I/O-map files; maxsize <= glbNpools
REAL(KIND=JPRB), pointer :: io_volume(:)  ! used with IO_OPENMP=1 upon write; size=ntables
END TYPE db_t

TYPE(db_t), allocatable :: db(:)
logical :: db_initialized = .FALSE.
logical :: db_trace = .FALSE.

CONTAINS


#ifdef USE_CTRIM
FUNCTION ctrim(c) result(s)
character(len=*), intent(in) :: c
character(len=len_trim(c)+1) s
s = c(1:len(s)-1)//char(0)
END FUNCTION ctrim
#endif


FUNCTION ODB_lda(n, method) RESULT(lda)
!-- Leading dimension
INTEGER(KIND=JPIM), intent(in) :: n
INTEGER(KIND=JPIM), intent(in), OPTIONAL :: method
INTEGER(KIND=JPIM) :: lda, m, use_method, iarg
logical :: isPowerOfTwo
isPowerOfTwo(iarg) = (IAND(iarg,-iarg) == iarg)

m = max(1,n) ! make sure at least one row gets allo-gated

if (present(method)) then
  use_method = method
else
  use_method = lda_method
endif

if (use_method == 0) then
  lda = m + mod(m+1,2)
else if (use_method == 1) then
  lda = m
else if (use_method == 2) then
!-- the same as #1, but also checks that m is not a power of 2 
!   i.e. 2**int_x, int_x = [1..31] ; otherwise bad on some RISC-machines
!  if (ANY(m == (/2,4,8,16,32,64,128,256,512,&
!          &1024,2048,4096,8192,16384,32768,65536,131072,262144,&
!          &524288,1048576,2097152,4194304,8388608,16777216,33554432,67108864,&
!          &134217728,268435456,536870912,1073741824/))) m = m + 1
!-- Hey, the following is much better (09/03/2005 by SS) !!
  if (isPowerOfTwo(m)) m = m + 1
  lda = m
else
  lda = m
endif
END FUNCTION ODB_lda


SUBROUTINE ODB_abort(routine, s, code, really_abort)
implicit none
character(len=*), intent(in) :: routine
character(len=*), intent(in), optional :: s
INTEGER(KIND=JPIM),        intent(in), optional :: code
logical,          intent(in), optional :: really_abort
CALL ODBMP_abort(routine, s, code, really_abort)
END SUBROUTINE ODB_abort


SUBROUTINE dummy_load(func, cond)
implicit none
external func
logical, optional :: cond
if (present(cond)) then
  if (cond) call func()
endif
END SUBROUTINE dummy_load


FUNCTION free_iounit() RESULT(kunit)
implicit none
INTEGER(KIND=JPIM) :: j, kunit
logical LLopened
kunit = -1
do j=99, 0, -1
  INQUIRE(unit=j, opened=LLopened)
  if (.not.LLopened) then
    kunit = j
    return
  endif
enddo
END FUNCTION free_iounit



FUNCTION check(handle, routine, abort) RESULT(okay)
implicit none
INTEGER(KIND=JPIM), intent(in)           :: handle
character(len=*), intent(in)  :: routine
logical, intent(in), optional :: abort
logical okay
okay = (handle > 0 .and. handle <= maxhandle)
if (.not.okay) then
  CALL ODB_abort(routine,'Invalid handle',handle,abort)
endif
END FUNCTION check



FUNCTION get_poolno(handle, poolno) RESULT(ipoolno)
implicit none
INTEGER(KIND=JPIM), intent(in)           :: handle
INTEGER(KIND=JPIM), intent(in), optional :: poolno
INTEGER(KIND=JPIM) :: ipoolno, j, locNpools
logical valid

ipoolno = -1 ! By default: Any pool that "ODBMP_myproc" is responsible for

if (present(poolno)) then
  if (poolno > 0) then
    if (ODBMP_physproc(poolno) == ODBMP_myproc) then
      ipoolno = poolno ! It's mine
    else
      ipoolno = 0      ! Not mine
    endif
    if (ipoolno > db(handle)%glbMaxpoolno) ipoolno = 0
  else
    ipoolno = poolno
  endif
endif

if (handle > 0 .and. handle <= maxhandle) then
  locNpools = db(handle)%locNpools
  if (ipoolno > 0) then ! Check validity
    valid = .FALSE.
    LOOP: do j=1,locNpools
      if (ipoolno == db(handle)%poolidx(j)) then
        valid = .TRUE.
        exit LOOP
      endif
    enddo LOOP
    if (.not. valid) ipoolno = -2
  else if (ipoolno == -1) then ! If "-1", check if only one pool for this PE
    if (locNpools == 1) ipoolno = db(handle)%poolidx(1) ! Set exactly to this poolno for performance
  endif
endif

END FUNCTION get_poolno



FUNCTION valid_pool(poolno) RESULT(valid)
implicit none
INTEGER(KIND=JPIM), intent(in) :: poolno
logical valid
valid = (poolno == -1 .or. poolno > 0)
END FUNCTION valid_pool



SUBROUTINE no_abort()
implicit none
return
END SUBROUTINE no_abort



FUNCTION get_handle() RESULT(rc)
implicit none
INTEGER(KIND=JPIM) :: j, rc
if (.not. db_initialized) CALL init_db()
rc = -1
do j=1,maxhandle
  if (.not.db(j)%inuse) then
    rc = j
    return
  endif
enddo
END FUNCTION get_handle



SUBROUTINE init_db()
implicit none
INTEGER(KIND=JPIM) :: j, trace_on, rc, idummy(1), ilen, ibytes
INTEGER(KIND=JPIM), allocatable :: ioassign(:)
external odb_inlist, odb_notinlist, odb_debug_print
external cma_open, cma_close, cma_readb, cma_writeb
external codb_twindow, codb_tdiff
external codb_trace, codb_filesize, codb_datetime
external codb_abort_func
external cmpl_abort
external codb_putenv, codb_pause, codb_system, codb_getpid
external codb_getenv, codb_set_entrypoint
!      external abort

if (db_initialized) return

CALL cODB_register_abort_func('cmpl_abort')
!      CALL cODB_register_abort_func('abort')

CALL ODBMP_init()

if (ODBMP_myproc < 1 .or. ODBMP_nproc < 1) then
  CALL ODB_abort('init_db','Invalid myproc and/or nproc')
  return
endif

CALL cODB_init_omp_locks()

CALL codb_putenv('IOASSIGN_INCORE=0')
if (ODBMP_nproc > 1) then
!-- Make sure that only one MPI-task reads the IOASSIGN
!   and then replicates the contents to other tasks
  CALL ODBMP_trace(.FALSE.)
  if (ODBMP_myproc == 1) then
    CALL get_incore_ioassign(idummy,0,rc) ! rc = # of bytes in IOASSIGN-file
  else
    rc = 0
  endif
  CALL ODBMP_global('MAX',rc)
  ibytes = rc
  ilen = (ibytes + ODB_SIZEOF_INT - 1) / ODB_SIZEOF_INT
  if (ilen > 0) then
    allocate(ioassign(ilen))
    ioassign(:) = 0
    if (ODBMP_myproc == 1) then
      CALL get_incore_ioassign(ioassign,ibytes,rc)
    endif
    CALL ODBMP_distribute(ioassign,ilen,0,rc)
    CALL put_incore_ioassign(ioassign,ibytes,rc)
    deallocate(ioassign)
    CALL codb_putenv('IOASSIGN_INCORE=1')
  endif
endif

trace_on = 0
CALL cODB_trace_init(trace_on)
db_trace = (trace_on > 0)

CALL ODBMP_trace(db_trace)

CALL cODB_set_signals()

CALL util_igetenv('ODB_WRAPCOL', def_wrapcol, wrapcol)
if (wrapcol <= 0) wrapcol = def_wrapcol

CALL util_igetenv('ODB_SHOWDBIDX', def_showdbidx, showdbidx)
if (showdbidx > 0) then
  showdbidx = 1
else
  showdbidx = 0
endif

CALL util_igetenv('ODB_IO_LOCK', def_haveiolock, haveiolock)
if (showdbidx <= 0) haveiolock = 0

CALL util_igetenv('ODB_LDA_METHOD', def_lda_method, lda_method)

CALL util_igetenv('ODB_MAXHANDLE', def_maxhandle, maxhandle)
if (maxhandle <= 0) maxhandle = def_maxhandle
CALL cODB_alloc_poolmask(maxhandle)

allocate(db(maxhandle))

do j=1,maxhandle
  db(j)%inuse = .FALSE.
  db(j)%newdb = .TRUE.
  db(j)%altered = .FALSE.
  db(j)%readonly = .FALSE.
  db(j)%io_method = 1
  db(j)%glbNpools = 0
  db(j)%locNpools = 0
  db(j)%iounit = -1
  db(j)%ntables = 0
  db(j)%naid = 0
  db(j)%nfileblocks = 0
  db(j)%CreationDT(:) = 0
  db(j)%AnalysisDT(:) = 0
  db(j)%name = '(not defined)'
  nullify(db(j)%poolidx)
  nullify(db(j)%ioaid)
  nullify(db(j)%grpsize)
  nullify(db(j)%ctables)
  nullify(db(j)%ciomap)
  nullify(db(j)%io_volume)
enddo

pint      = prt_t( 1, 13, '(1x,a12)', "%s%*lld"//char(0))
puint     = prt_t( 2, 13, '(1x,a12)', "%s%*llu"//char(0))
preal     = prt_t( 3, 20, '(1x,1p,g19.12)', "%s%*.12g"//char(0))
pstring   = prt_t( 4, 12, "(2x,'''',a8,'''')", "%s%*s'%8s'"//char(0))
pbitf     = prt_t( 5, 34, '(2x,b32.32)', 'N/A')
phex      = prt_t( 6, 12, '(2x,"0x",z8.8)', "%s%*s0x%8.8llx"//char(0))
pyyyymmdd = prt_t( 7, 12, '(4x,i8.8)', "%s%*.8lld"//char(0))
phhmmss   = prt_t( 8, 12, '(6x,i6.6)', "%s%*.6lld"//char(0))
pdbidx    = prt_t( 9, 13, '(1x,i12)', "%s%*llu"//char(0))
plinkoffset_t = prt_t( 1, 13, '(1x,a12)', "%s%*lld"//char(0))
plinklen_t    = prt_t( 1, 13, '(1x,a12)', "%s%*lld"//char(0))
punknown  = prt_t(-1, 12, '(6x,"<what>")','N/A')

#ifdef DYNAMIC_LINKING
!-- Enforce some routines into executable even if they
!   were not directly called.
!   They may be used by the dynamically linked objects.
!   These externals will in turn bring more code in.

CALL dummy_load(odb_inlist)
CALL dummy_load(odb_notinlist)
CALL dummy_load(odb_debug_print)
CALL dummy_load(cma_open)
CALL dummy_load(cma_close)
CALL dummy_load(cma_readb)
CALL dummy_load(cma_writeb)
CALL dummy_load(codb_twindow)
CALL dummy_load(codb_tdiff)
CALL dummy_load(codb_trace)
CALL dummy_load(codb_filesize)
CALL dummy_load(codb_datetime)
CALL dummy_load(codb_abort_func)
CALL dummy_load(codb_putenv)
CALL dummy_load(codb_getenv)
CALL dummy_load(codb_pause)
CALL dummy_load(codb_system)
CALL dummy_load(codb_getpid)
CALL dummy_load(codb_set_entrypoint)

CALL cdummy_load()
#endif

db_initialized = .TRUE.
END SUBROUTINE init_db

END MODULE odbshared
