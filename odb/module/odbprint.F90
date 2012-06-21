#ifdef RS6K
@PROCESS NOOPTIMIZE NOEXTCHK
#endif

MODULE odbprint

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE odbshared
USE odbmp
USE odbutil
USE odb

implicit none

SAVE
PRIVATE

#define trimadjL(x) trim(sadjustl(x))
#define trimadjR(x) trim(sadjustr(x))

public :: ODB_print

CONTAINS

FUNCTION ODB_print(handle, dtname,&
     &file, poolno,&
     &setvars, values,&
     &PEvar, replicate_PE,&
     &show_DB_index) RESULT(rc)
INTEGER(KIND=JPIM), intent(in)           :: handle
character(len=*), intent(in)  :: dtname
character(len=*), intent(in), optional :: file
character(len=*), intent(in), optional :: setvars(:)
REAL(KIND=JPRB)            , intent(in), optional :: values(:)
INTEGER(KIND=JPIM), intent(in), optional :: poolno, replicate_PE
logical, intent(in), optional :: show_DB_index
character(len=*), intent(in), optional :: PEvar

INTEGER(KIND=JPIM) :: nrows, ncols, nalloc, ilow
INTEGER(KIND=JPIM) :: iret, ilen, j, pe, ipoolno
INTEGER(KIND=JPIM) :: rc, pemin, pemax
INTEGER(KIND=JPIM) :: nglb_rows(ODBMP_nproc)
logical is_table
REAL(KIND=JPRB), allocatable :: d(:,:)
INTEGER(KIND=JPIM), allocatable :: itype(:)
character(len=maxvarlen), allocatable :: names(:), types(:), ftntypes(:)
character(len=maxstrlen)     CL_file
INTEGER(KIND=JPIM) :: idummy, idummy_arr(0)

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


SUBROUTINE prtdata(&
     &handle,&
     &dtname, target,&
     &filename, itype, names, d, &
     &ilow, nrows, ncols, ilen,&
     &nglb_rows,&
     &open_file, close_file)
implicit none
INTEGER(KIND=JPIM), intent(in)          :: handle, nrows, ncols, ilow
INTEGER(KIND=JPIM), intent(in)          :: ilen
INTEGER(KIND=JPIM), intent(in)          :: itype(ilow:), target
character(len=*), intent(in) :: dtname, filename, names(ilow:)
REAL(KIND=JPRB), intent(in)             :: d(:,0:)
INTEGER(KIND=JPIM), intent(in)          :: nglb_rows(:)
logical, intent(in)            :: open_file, close_file
character(len=40) buf
INTEGER(KIND=JPIM), parameter :: idata_col_def = 7 ! Bits == 111
INTEGER(KIND=JPIM) :: idata_col
INTEGER(KIND=JPIM), parameter :: rootPE = 1
INTEGER(KIND=JPIM) :: i, j, jj, idot, iret, iexp, ipar, iat, tmp
INTEGER(KIND=JPIM) :: jc, jsta, jend, recip
INTEGER(KIND=JPIM) :: k, kinc(ilow:ncols), ib, ich, iline
INTEGER(KIND=JPIM) :: idate, itime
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
INTEGER(KIND=JPIM) :: nlines, trace_info(6)
logical, allocatable :: LLskip_this(:)
INTEGER(KIND=JPIM), allocatable :: ctrlw(:), intd(:)
INTEGER(KIND=JPIM), parameter :: iprint_mdi_def = 0 ! print NULL=1, print value=0
INTEGER(KIND=JPIM) iprint_mdi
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

END MODULE odbprint

