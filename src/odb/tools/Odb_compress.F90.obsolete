PROGRAM odb_compress

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE odb_module

IMPLICIT NONE

INTEGER(KIND=JPIM) :: rc, nrows, nra, errflg, nque, nlinks, jrange
INTEGER(KIND=JPIM) :: h_in , npools_in, ncols_in
INTEGER(KIND=JPIM) :: h_out, npools_out, ncols_out
INTEGER(KIND=JPIM) :: npools, itmp, jp, jp_out, jque, jcol, j, jj, jlinks, jalias
INTEGER(KIND=JPIM) :: iargc, myproc, nproc, numargs, nrange, merge_poolno, nalias
REAL(KIND=JPRB), allocatable :: x(:,:), z(:,:)
logical :: LLmerge_pools, LLcreate_links, LLappend, LLsave
logical, allocatable :: LLtaken(:), LLpool(:), LLmatch(:)
INTEGER(KIND=JPIM), allocatable :: take_this(:)
character(len=128), allocatable :: out_names(:), in_names(:), query(:)
character(len=128), allocatable :: linkquery(:,:), aliasmap(:,:)
character(len=128) :: tmpstr
character(len=256) :: arg, input_db, output_db, parent, child, keycol, a_out
INTEGER(KIND=JPIM) :: nrows_hdr, ncols_hdr, nra_hdr, ioffset, ilen, idummy_arr(0)
INTEGER(KIND=JPIM) :: nrows_body, ncols_body, nra_body, npermcnt
REAL(KIND=JPRB), allocatable :: hdr(:,:), body(:,:)
INTEGER(KIND=JPIM), allocatable :: lnkh2b(:), pool_range(:,:), perm_list(:)
character(len=10) :: open_mode

rc = ODB_init(myproc=myproc,nproc=nproc)

! -i input_db
! -o output_db
! -l parent,child,keycolname
! -q query_name_1 (== table_name_of_the_output_db)
! -q query_name_2 etc...
! -p input_pool_1-input_pool_2 (pool range)
! -p input_pool_3-input_pool_4 etc...
! -m specific_poolno    merge all input pools into a single output pool
! -a                    output database will be opened in append_mode

errflg = 0
numargs = iargc()
call getarg(0,a_out)
allocate(query(numargs))        ! a clear upper bound allocation
allocate(linkquery(3,numargs))  ! a clear upper bound allocation
allocate(pool_range(2,numargs)) ! a clear upper bound allocatio
allocate(aliasmap(2,numargs))   ! a clear upper bound allocatio
jque = 0
jlinks = 0
jrange = 0
jalias = 0
input_db = ' '
output_db = ' '
merge_poolno = 1
LLmerge_pools = .FALSE.
LLcreate_links = .FALSE.
LLappend = .FALSE.
j = 0
do while (j < numargs)
  j = j + 1
  call getarg(j,arg)
  if (arg == '-a') then
    LLappend = .TRUE.
  else if (arg == '-m' .and. j < numargs) then
    LLmerge_pools = .TRUE.
    j = j + 1
    call getarg(j,arg)
    read(arg,*) merge_poolno
  else if (arg == '-q' .and. j < numargs) then
    j = j + 1
    call getarg(j,arg)
    jque = jque + 1
    query(jque) = arg
  else if (arg == '-i' .and. j < numargs) then
    j = j + 1
    call getarg(j,arg)
    input_db = arg
  else if (arg == '-o' .and. j < numargs) then
    j = j + 1
    call getarg(j,arg)
    output_db = arg
  else if (arg == '-l' .and. j < numargs) then
    LLcreate_links = .TRUE.
    j = j + 1
    call getarg(j,arg)
    jlinks = jlinks + 1
    parent = arg
    itmp = scan(arg,',')
    if (itmp > 0) parent = arg(1:itmp-1)
    child = arg(itmp+1:)
    itmp = scan(child,',')
    if (itmp > 0) child = child(1:itmp-1)
    keycol = ' '
    itmp = scan(arg,',',back=.TRUE.)
    if (itmp > 0) keycol = arg(itmp+1:)
    linkquery(1,jlinks) = trim(parent)//'_2_'//trim(child)
    linkquery(2,jlinks) = trim(child)//'_2_'//trim(parent)
    linkquery(3,jlinks) = trim(keycol)
  else if (arg == '-A' .and. j < numargs) then
    j = j + 1
    call getarg(j,arg)
    itmp = index(arg,'=');
    if (itmp > 0) then
      jalias = jalias + 1
      aliasmap(1,jalias) = arg(1:itmp)  ! fully qualified old database column name
      aliasmap(2,jalias) = arg(itmp+1:) ! fully qualified new database column name
    endif
  else if (arg == '-p' .and. j < numargs) then
    j = j + 1
    call getarg(j,arg)
    itmp = index(arg,'-');
    if (itmp > 0) then
      arg(itmp:itmp) = ' '
      jrange = jrange + 1
      read(arg,*) pool_range(1:2,jrange)
    endif
  else
    write(0,*)'***Error: Unrecognized argument "'//trim(arg)//'"'
    errflg = errflg + 1
  endif
enddo
nque = jque
nlinks = jlinks
nrange = jrange
nalias = jalias

if (input_db == ' ')  then
  write(0,*)'***Error: No input database (-i option)'
  errflg = errflg + 1
endif
if (output_db == ' ') then
  write(0,*)'***Error: No output database (-o option)'
  errflg = errflg + 1
endif
if (nque == 0)        then
  write(0,*)'***Error: No filtering queries (-q option)'
  errflg = errflg + 1
endif

if (errflg > 0) then ! Abort
  write(0,*)'***Error(s) in argument list : rc=',errflg
  CALL ODB_abort(trim(a_out),'Error(s) in argument list', errflg)
endif

h_in = ODB_open(input_db, 'READONLY', npools_in)
allocate(LLpool(npools_in))
if (nrange == 0) then
  LLpool(:) = .TRUE.
else
  LLpool(:) = .FALSE.
endif
do jrange=1,nrange
  do j=pool_range(1,jrange),min(pool_range(2,jrange),npools_in)
    LLpool(j) = .TRUE.
  enddo
enddo
do jque=1,nque
  rc = ODB_addview(h_in, query(jque))
enddo

npools_out = npools_in
if (LLmerge_pools) npools_out = max(1,merge_poolno)
open_mode = 'NEW'
if (LLappend) open_mode = 'APPEND'
h_out = ODB_open(output_db, open_mode, npools_out)
if (LLappend .and. LLmerge_pools .and. npools_out < merge_poolno) then
  npools_out = ODB_addpools(h_out, merge_poolno - npools_out)
endif
do jlinks=1,nlinks
  rc = ODB_addview(h_out, linkquery(1,jlinks))
  rc = ODB_addview(h_out, linkquery(2,jlinks))
enddo

do jp=1,npools_in
  if (.not.LLpool(jp)) cycle
  jp_out = jp
  if (LLmerge_pools) jp_out = merge_poolno
  write(0,*)'odb_compress: input pool#',jp,' goes to output pool#',jp_out
  do jque=1,nque
    rc = ODB_select(h_in, query(jque), nrows, ncols_in, nra=nra, poolno=jp)
    if (nrows > 0) then
      allocate(x(nra,0:ncols_in))
      rc = ODB_get(h_in, query(jque), x, nrows, ncols_in, poolno=jp)

      allocate(in_names(ncols_in))
      rc = ODB_getnames(h_in, query(jque), 'name', in_names)

      do jcol=1,ncols_in
        itmp = index(in_names(jcol),'@')
        if (itmp > 0) in_names(jcol)(itmp:) = ' '
      enddo

      rc = ODB_getsize(h_out, '@'//query(jque), itmp, ncols_out, poolno=jp_out)
      allocate(out_names(ncols_out))
      rc = ODB_getnames(h_out, '@'//query(jque), 'name', out_names)

      do jcol=1,ncols_out
        itmp = index(out_names(jcol),'@')
        if (itmp > 0) out_names(jcol)(itmp:) = ' '
        itmp = index(out_names(jcol),'__dot__')
        if (itmp > 0) then
          tmpstr = out_names(jcol)(1:itmp-1)//'.'
          tmpstr = trim(tmpstr)//out_names(jcol)(itmp+len('__dot__'):)
          out_names(jcol) = tmpstr
        endif
      enddo

      if (nalias > 0) then ! matching columns in terms of old database column names
        allocate(LLmatch(nalias))
        do jalias=1,nalias
          LLmatch(jalias) = .FALSE.
          do jcol=1,ncols_out
            if (LLmatch(jalias)) cycle
            if (trim(out_names(jcol))//'@'//query(jque) == aliasmap(2,jalias)) then
              out_names(jcol) = aliasmap(1,jalias)
              itmp = index(out_names(jcol),'@')
              if (itmp > 0) out_names(jcol)(itmp:) = ' '
              LLmatch(jalias) = .TRUE.
            endif
          enddo
        enddo
        deallocate(LLmatch)
      endif

      allocate(take_this(ncols_out))
      take_this(:) = 0
      allocate(LLtaken(ncols_in))
      LLtaken(:) = .FALSE.
      do jcol=1,ncols_out
        if (out_names(jcol)(1:4) == 'LINK') cycle
        do j=1,ncols_in
          if (.not.LLtaken(j) .and. out_names(jcol) == in_names(j)) then
            take_this(jcol) = j
            LLtaken(j) = .TRUE.
            exit
          endif
        enddo
      enddo

      deallocate(in_names)
      deallocate(out_names)

      allocate(z(nra,0:ncols_out))
      do jcol=1,ncols_out
        if (take_this(jcol) > 0) then
          j = take_this(jcol)
          z(1:nrows,jcol) = x(1:nrows,j)
        else
          z(1:nrows,jcol) = 0
        endif
      enddo
      deallocate(x)

      deallocate(take_this)
      deallocate(LLtaken)
      
      rc = ODB_put(h_out, '@'//query(jque), z, nrows, ncols_out, poolno=jp_out)
      deallocate(z)
      
      if (.not.LLmerge_pools) rc = ODB_pack(h_out, '@'//query(jque), poolno=jp_out)
    endif
    rc = ODB_cancel(h_in, query(jque), poolno=jp)
  enddo
  if (.not.LLmerge_pools .and. ODB_io_method(h_out) /= 4) then
    rc = ODB_swapout(h_out, '*', save = .TRUE., poolno=jp_out)
  endif
  rc = ODB_release(h_in, poolno=jp)
enddo

write(0,*)'odb_compress: closing databases ...'

rc = ODB_close(h_out, save = .TRUE.)
rc = ODB_close(h_in)

if (LLcreate_links) then
  write(0,*)'odb_compress: creating link(s) between tables'
  h_out = ODB_open(output_db, 'OLD', npools_out)
  do jlinks=1,nlinks
    rc = ODB_addview(h_out, linkquery(1,jlinks))
    rc = ODB_addview(h_out, linkquery(2,jlinks))
  enddo

  deallocate(LLpool)
  allocate(LLpool(npools_out))

  CALL cODB_get_permanent_poolmask(h_out, 0, idummy_arr, npermcnt)
  npermcnt = abs(npermcnt)
  if (npermcnt > 0) then
    LLpool(:) = .FALSE.
    allocate(perm_list(npermcnt))
    CALL cODB_get_permanent_poolmask(h_out, npermcnt, perm_list, rc)
    do j=1,npermcnt
      jj = perm_list(j)
      if (jj >= 1 .and. jj <= npools_out)  LLpool(jj) = .TRUE.
    enddo
    deallocate(perm_list)
  else
    LLpool(:) = .TRUE.
  endif

  do jp_out=1,npools_out
    if (.not.LLpool(jp_out)) cycle
    LLsave = .FALSE.
    write(0,*)'odb_compress: links for output pool#',jp_out
    do jlinks=1,nlinks
      rc = ODB_select(h_out, linkquery(1,jlinks), nrows_hdr, ncols_hdr, nra=nra_hdr, poolno=jp_out)
      if (nrows_hdr > 0 .and. ncols_hdr == 3) then
        rc = ODB_select(h_out, linkquery(2,jlinks), nrows_body, ncols_body, nra=nra_body, poolno=jp_out)
        if (nrows_body > 0 .and. ncols_body == 1) then
          allocate(hdr(nra_hdr,0:ncols_hdr))
          rc = ODB_get(h_out, linkquery(1,jlinks), hdr, nrows_hdr, ncols_hdr, poolno=jp_out)
        
          allocate(body(nra_body,0:ncols_body))
          rc = ODB_get(h_out, linkquery(2,jlinks), body, nrows_body, ncols_body, poolno=jp_out)
          
          allocate(lnkh2b(nrows_hdr+1))
          CALL rlnkdb(hdr(1,1), nrows_hdr, body(1,1), nrows_body, lnkh2b(1), rc)
        
          deallocate(body)
          ioffset = 0
          do j=1,nrows_hdr
            hdr(j,2) = ioffset
            ilen = lnkh2b(j+1) - lnkh2b(j)
            hdr(j,3) = ilen
            ioffset = ioffset + ilen
          enddo
          deallocate(lnkh2b)

          rc = ODB_put(h_out, linkquery(1,jlinks), hdr, nrows_hdr, ncols_hdr, poolno=jp_out)
          deallocate(hdr)
          LLsave = .TRUE.
        endif
        rc = ODB_cancel(h_out, linkquery(2,jlinks), poolno=jp_out)
      endif
      rc = ODB_cancel(h_out, linkquery(1,jlinks), poolno=jp_out)
    enddo

    if (ODB_io_method(h_out) /= 4) then
      rc = ODB_swapout(h_out, '*', save = LLsave, poolno=jp_out)
    endif
  enddo

  rc = ODB_close(h_out, save = .TRUE.)
endif

write(0,*)'odb_compress: all processing done'

rc = ODB_end()

END PROGRAM odb_compress
