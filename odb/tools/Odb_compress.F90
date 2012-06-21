PROGRAM odb_compress

!
! odb_compress.x -i INPUT_DATABASE_NAME -o OUTPUT_DATABASE_NAME [-a]
!
! Copies all matching tables/column entries found in OUTPUT_DATABASE_NAME
! from INPUT_DATABASE_NAME to OUTPUT_DATABASE_NAME
!
! The idea is in the script level that you 
! - copy <INPUT_DATABASE_NAME>.sch into <OUTPUT_DATABASE_NAME>.ddl
! - copy <INPUT_DATABASE_NAME>.flags into <OUTPUT_DATABASE_NAME>.flags
! - edit <OUTPUT_DATABASE_NAME>.ddl to remove undesired tables/col.entries
! - compile <OUTPUT_DATABASE_NAME>.ddl into lib<OUTPUT_DATABASE_NAME>.a
! - link Odb_compress.o with libs lib<INPUT_DATABASE_NAME>.a &  lib<OUTPUT_DATABASE_NAME>.a
! - and run !!
!
! Does not filter out any rows (i.e. no SQL will be executed)
! Also, keeps the same number of pools as in the originating database,
! unless -a option is used, which enables append-mode i.e.
! as many new pools will be added as there are in the INPUT_DATABASE_NAME
! (= enables incremental creation timeseries database)
!
! Poolmask (for input database) can be used to define more fine grained input/output of pools
!
! 02-Dec-2005 : Initial version by Sami Saarinen
!

USE PARKIND1  ,ONLY : JPIM,JPRB
USE odb_module

IMPLICIT NONE

INTEGER(KIND=JPIM) :: myproc, nproc, jtbl, errflg, ntbl, nra, jp, jcol, ntbl_in
INTEGER(KIND=JPIM) :: iargc, j, numargs, rc, nrows, old_npools_out, jp_out
INTEGER(KIND=JPIM) :: h_in , ncols_in , npools_in , npools_more, poolmask_set
INTEGER(KIND=JPIM) :: h_out, ncols_out, npools_out
REAL(KIND=JPRB), allocatable :: x(:,:), z(:,:)
character(len=8)   :: open_mode
character(len=256) :: a_out, arg, input_db, output_db
character(len=256), allocatable :: in_names(:), out_names(:), table(:), table_in(:)
logical :: LLappend
logical, allocatable :: LLtaken(:), LL_poolmask(:), LLcommon(:)
INTEGER(KIND=JPIM), allocatable :: take_this(:), pool_list(:)

rc = ODB_init(myproc=myproc,nproc=nproc)

! -i input_db
! -o output_db
! -a                    output database will be opened in append_mode

errflg = 0
numargs = iargc()
call getarg(0,a_out)

input_db = ' '
output_db = ' '
LLappend = .FALSE.
j = 0

do while (j < numargs)
  j = j + 1
  call getarg(j,arg)
  if (arg == '-a') then
    LLappend = .TRUE.
  else if (arg == '-i' .and. j < numargs) then
    j = j + 1
    call getarg(j,arg)
    input_db = arg
  else if (arg == '-o' .and. j < numargs) then
    j = j + 1
    call getarg(j,arg)
    output_db = arg
  else
    write(0,*)'***Error: Unrecognized argument "'//trim(arg)//'"'
    errflg = errflg + 1
  endif
enddo

if (input_db == ' ')  then
  write(0,*)'***Error: No input database (-i option) given'
  errflg = errflg + 1
endif

if (output_db == ' ') then
  write(0,*)'***Error: No output database (-o option) given'
  errflg = errflg + 1
endif

if (errflg > 0) then ! Abort
  write(0,*)'***Error(s) in argument list : rc=',errflg
  CALL ODB_abort(trim(a_out),'Error(s) in argument list', errflg)
endif

h_in = ODB_open(input_db, 'READONLY', npools_in)

!-- Input pool selection
allocate(pool_list(npools_in))
pool_list(:) = 0
CALL cODB_get_poolmask(h_in, npools_in, pool_list, poolmask_set, rc)

npools_more = 0
allocate(LL_poolmask(npools_in))
if (rc == 0 .or. poolmask_set == 0) then
!-- by default all pools
  LL_poolmask(:) = .TRUE. ! i.e. do process ALL pools
  npools_more = npools_in
else
!-- be more selective
  LL_poolmask(:) = .FALSE. ! i.e. do NOT process any pools by default
  do jp=1,npools_in
    if (pool_list(jp) == 1) then
      LL_poolmask(jp) = .TRUE.
      npools_more = npools_more + 1
    endif
  enddo
endif
deallocate(pool_list)

npools_out = npools_more
open_mode = 'NEW'
if (LLappend) open_mode = 'APPEND'

old_npools_out = 0
h_out = ODB_open(output_db, open_mode, npools_out, old_npools=old_npools_out)

if (old_npools_out > 0) then
  npools_out = ODB_addpools(h_out, npools_more)
endif

ntbl = ODB_getnames(h_out, '*', 'table')
allocate(table(ntbl))
ntbl = ODB_getnames(h_out, '*', 'table', table)

ntbl_in = ODB_getnames(h_in, '*', 'table')
allocate(table_in(ntbl_in))
ntbl_in = ODB_getnames(h_in, '*', 'table', table_in)

allocate(LLcommon(ntbl_in))
LLcommon(:) = .FALSE.
do j=1,ntbl
  do jtbl=1,ntbl_in
    if (LLcommon(jtbl)) cycle
    if (table_in(jtbl) == table(j)) then
      LLcommon(jtbl) = .TRUE.
      exit
    endif
  enddo
enddo

deallocate(table)

jp_out = old_npools_out
do jp=1,npools_in ! Loop over input pools
  if (.not.LL_poolmask(jp)) cycle
  jp_out = jp_out + 1
  write(0,*)'odb_compress: input pool#',jp,' goes to output pool#',jp_out

  TABLE_LOOP: do jtbl=1,ntbl_in 
    ! Note: We loop over the table-names that are common for INPUT *and* OUTPUT databases.
    !    Otherwise (if only OUTPUT/INPUT-table names were used) we could get error messages, like:
    !       get_forfunc: Unregistered (handle,poolno,it,dataname)=(1,1,0,'@poolmask')

    if (.not.LLcommon(jtbl)) cycle TABLE_LOOP

    rc = ODB_select(h_in, table_in(jtbl), nrows, ncols_in, nra=nra, poolno=jp)

    if (nrows <= 0) cycle TABLE_LOOP

    allocate(in_names(ncols_in))
    rc = ODB_getnames(h_in, table_in(jtbl), 'name', in_names)

    ncols_out = ODB_getnames(h_out, table_in(jtbl), 'name')
    allocate(out_names(ncols_out))
    rc = ODB_getnames(h_out, table_in(jtbl), 'name', out_names)

    allocate(take_this(ncols_out))
    take_this(:) = 0

    allocate(LLtaken(ncols_in))
    LLtaken(:) = .FALSE.

    OUTER: do jcol=1,ncols_out
      INNER: do j=1,ncols_in
        if (LLtaken(j)) cycle INNER
        if (out_names(jcol) == in_names(j)) then
          take_this(jcol) = j
          LLtaken(j) = .TRUE.
          exit INNER
        endif
      enddo INNER
    enddo OUTER

    deallocate(in_names)
    deallocate(out_names)

    allocate(x(nra,0:ncols_in))
    rc = ODB_get(h_in, table_in(jtbl), x, nrows, ncols_in, colget=LLtaken, poolno=jp)
    deallocate(LLtaken)

    if (ODB_io_method(h_in) /= 4) then
      rc = ODB_swapout(h_in, table_in(jtbl), poolno=jp)
    endif

    allocate(z(nra,0:ncols_out))
    do jcol=1,ncols_out
      if (take_this(jcol) > 0) then
        j = take_this(jcol)
        z(1:nrows,jcol) = x(1:nrows,j)
      else
        z(1:nrows,jcol) = 0 ! usual default; could be NMDI or RMDI ! need to know the type, anyway
      endif
    enddo
    deallocate(x)

    deallocate(take_this)
    
    rc = ODB_put(h_out, table_in(jtbl), z, nrows, ncols_out, poolno=jp_out)
    deallocate(z)
    
    rc = ODB_pack(h_out, table_in(jtbl), poolno=jp_out)

  enddo TABLE_LOOP ! do jtbl=1,ntbl_in

  if (ODB_io_method(h_out) /= 4) then
    rc = ODB_swapout(h_out, '*', save = .TRUE., poolno=jp_out)
  endif

  rc = ODB_release(h_in, poolno=jp)
enddo

deallocate(table_in)
deallocate(LLcommon)
deallocate(LL_poolmask)

write(0,*)'odb_compress: closing databases ...'

rc = ODB_close(h_out, save = .TRUE.)
rc = ODB_close(h_in)

write(0,*)'odb_compress: all processing done'

rc = ODB_end()

END PROGRAM odb_compress
