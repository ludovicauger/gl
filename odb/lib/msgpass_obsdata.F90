SUBROUTINE msgpass_obsdata(khandle, cdmode, kpoolno, cdtables, kret)

! A routine to exchange ODB-data between processors
! Called from module ODB: ODB_open():open_db & ODB_close()
! ... and could also be called from 
!     ODB_store() & ODB_load() & indirectly from ODB_swapout(), 
!          - if sync-flag TRUE
!          - ALL pools involved
!     or
!          - NPES/NPROC/ODBMP_NPROC == 1 (sync doesn't matter)
!          - pool accessed in ascending order 1 .. npools


USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE odb_module
USE mpl_module

implicit none

INTEGER(KIND=JPIM), intent(in)  :: khandle ! database handle
character(len=*), intent(in) :: cdmode  ! "r" or "read"  --> load database into incore
                                        ! "w" or "write" --> store database into diskmedia
                                        ! "a" or "append" --> same as "w"
                                        ! ; all case insensitive e.q. "R" == "r"
INTEGER(KIND=JPIM), intent(in)  :: kpoolno ! -1 means all pools; particular pool = 1 .. npools
character(len=*), intent(in) :: cdtables ! tables in concern; '*' -> ALL; ' ' -> check environment
INTEGER(KIND=JPIM), intent(out) :: kret    ! return code
INTEGER(KIND=JPIM) :: io_method, jt, j, jj, ntables, iret, j1, j2, maxbytes, iwrite_empty
INTEGER(KIND=JPIM) :: nw, nwmax, nbytes, nrows, ncols, npad, igrpsize, ipoolno, npools
INTEGER(KIND=JPIM) :: itag, itag_offset, pe, destPE, io, isendreq, max_iope, iprev
INTEGER(KIND=JPIM), allocatable :: iope_map(:,:)
character(len=maxvarlen), allocatable :: cltable(:)
logical, allocatable :: LL_mypool(:), LL_include_tbl(:), LL_has_backup(:,:)
logical :: LL_load, LL_store, LL_allpools
logical, save :: LL_first_time = .TRUE.
logical, save :: LL_write_empty = .FALSE.
INTEGER(KIND=JPIM), parameter :: io_filesize_default = 32 ! in megabytes; see ../aux/newio.c, too
INTEGER(KIND=JPIM), save :: io_filesize = 1
INTEGER(KIND=JPIM), save :: io_grpsize = -1
INTEGER(KIND=JPIM), parameter :: io_trace_default = 0
INTEGER(KIND=JPIM), save :: io_trace = 0
logical, save :: LLiotrace = .FALSE.
character(len=1) ::  CLmode
character(len=maxvarlen) ::  dbname, CLtbl, CLbytes
character(len=4096) ::  clenv, filename, CLdirname, CLbasename
character(len=4096), save :: consider_tables = '*'
INTEGER(KIND=JPIM), parameter   :: sizeof_int = ODB_SIZEOF_INT
INTEGER(KIND=JPIM), parameter   :: maxsize_mb = 1000 ! Maximum filesize in megabytes for HC32-file
INTEGER(KIND=JPIM) ::  nwrite, nread, nfileno
INTEGER(KIND=JPIM), parameter   :: nstat = 4
INTEGER(KIND=JPIM), parameter   :: ISTAT_NBYTES  = 1
INTEGER(KIND=JPIM), parameter   :: ISTAT_NROWS   = 2
INTEGER(KIND=JPIM), parameter   :: ISTAT_NCOLS   = 3
INTEGER(KIND=JPIM), parameter   :: ISTAT_UPDATED = 4
INTEGER(KIND=JPIM), allocatable :: istat(:,:,:) ! nstat x npools x nactive_tables
INTEGER(KIND=JPIM), parameter   :: NHDR = 6
INTEGER(KIND=JPIM) :: ihdr(NHDR), idum(1), this_io_grpsize, itables, ilen, cur_io_grpsize
INTEGER(KIND=JPIM) :: nactive_tables, jtact, iope, iscale, icnt_not_active
INTEGER(KIND=JPIM) :: itime(8),imsgpass_Time,imsgpass_Date,i_consider,jsta
INTEGER(KIND=JPIM), allocatable :: incore(:)
INTEGER(KIND=JPIM), parameter   :: reset_updated_flag = 1
INTEGER(KIND=JPIM), POINTER :: ioaid(:,:,:) ! Shorthand
REAL(KIND=JPRB), allocatable :: data_bytes(:) ! nactive_tables
REAL(KIND=JPRB) :: datavolume(0:ODBMP_nproc), waltim(2), sum_datavolume
INTEGER(KIND=JPIM) :: nfiles
REAL(KIND=JPRB), external    :: util_walltime  ! from ../aux/util_ccode.c
INTEGER(KIND=JPIM) :: fast_physproc, xfast
REAL(KIND=JPRB) :: ZHOOK_HANDLE
fast_physproc(xfast) = mod(xfast-1,ODBMP_nproc)+1

IF (LHOOK) CALL DR_HOOK('MSGPASS_OBSDATA',0,ZHOOK_HANDLE)
kret = 0
itables = 0

if (.NOT.db(khandle)%inuse .AND. LHOOK) CALL DR_HOOK('MSGPASS_OBSDATA',1,ZHOOK_HANDLE)
if (.NOT.db(khandle)%inuse) return

io_method = db(khandle)%io_method
if (io_method /= 4 .AND. LHOOK) CALL DR_HOOK('MSGPASS_OBSDATA',1,ZHOOK_HANDLE)
if (io_method /= 4) return ! only applicable for ODB_IO_METHOD=4

if (len(cdmode) < 1 .AND. LHOOK) CALL DR_HOOK('MSGPASS_OBSDATA',1,ZHOOK_HANDLE)
if (len(cdmode) < 1) return ! ... or error ?? 

CLmode = cdmode(1:1)
LL_load  = (CLmode == 'r' .OR. CLmode == 'R')
LL_store = (CLmode == 'w' .OR. CLmode == 'W' &
 & .OR. CLmode == 'a' .OR. CLmode == 'A') 

if (.not.LL_load .AND. .not.LL_store .AND. LHOOK) CALL DR_HOOK('MSGPASS_OBSDATA',1,ZHOOK_HANDLE)
if (.not.LL_load .AND. .not.LL_store) return

if (db(khandle)%readonly .AND. LL_store .AND. LHOOK) CALL DR_HOOK('MSGPASS_OBSDATA',1,ZHOOK_HANDLE)
if (db(khandle)%readonly .AND. LL_store) return

dbname = db(khandle)%name

CALL ODBMP_sync()

waltim(1) = util_walltime()

if (ODBMP_myproc == 1) then
  call date_and_time (values=itime)
  imsgpass_time=itime(5)*10000+itime(6)*100+itime(7)
  imsgpass_date=itime(1)*10000+itime(2)*100+itime(3)
  write(0,'(1x,a,i8.8,2x,i6.6)') &
   & '=== MSGPASS_OBSDATA of db="'//trim(dbname)// &
   & '" for mode='//CLmode//' started on ',imsgpass_date,imsgpass_time 
endif

datavolume(:) = 0
nfiles = 0 ! no. of opened files on this PE

if (LL_first_time) then
  !-- I/O tracing
  CALL util_igetenv('ODB_IO_TRACE', io_trace_default, io_trace)
  LLiotrace = (io_trace /= 0)
  !-- Make sure these stay consistent with the ones obtained in ../aux/newio.c !
  CALL util_igetenv('ODB_IO_FILESIZE', io_filesize_default, io_filesize) ! in megabytes
  if (io_filesize <= 0) io_filesize = io_filesize_default
  if (io_filesize > maxsize_mb) io_filesize = maxsize_mb ! never exceed this many megabytes
  CALL util_igetenv('ODB_IO_GRPSIZE', 0, io_grpsize)
  if (io_grpsize <= 0) then ! try $NPES_AN
    CALL util_igetenv('NPES_AN', 0, io_grpsize)
  endif
  if (io_grpsize <= 0) io_grpsize = ODBMP_nproc
  CALL codb_getenv('ODB_CONSIDER_TABLES', clenv)
  if (clenv /= ' ') consider_tables = clenv
  if (consider_tables == ' ') consider_tables = '*'
  CALL util_igetenv('ODB_WRITE_EMPTY_FILES', 0, iwrite_empty)
  LL_write_empty = (iwrite_empty /= 0)
  if (ODBMP_myproc == 1) then
    write(0,*)'=== MSGPASS_OBSDATA ==='
    write(0,*)'         ODB_IO_TRACE=',io_trace
    write(0,*)'      ODB_IO_FILESIZE=',io_filesize,' MBytes'
    write(0,*)'       ODB_IO_GRPSIZE=',io_grpsize
    write(0,*)'  ODB_CONSIDER_TABLES="'//trim(consider_tables)//'"'
    write(0,*)'ODB_WRITE_EMPTY_FILES=',iwrite_empty
  endif
  LL_first_time = .FALSE.
endif

if (ODBMP_myproc == 1) then
  write(0,*) ODBMP_myproc,&
   & ': MSGPASS_OBSDATA() khandle, cdmode, kpoolno, cdtables=',&
   & khandle, trim(cdmode), kpoolno, trim(cdtables) 
endif

npools = db(khandle)%glbNpools
this_io_grpsize = min(npools,io_grpsize) 
if (kpoolno == -1) then
  j1 = 1
  j2 = npools
else
  j1 = min(max(1,kpoolno),npools)
  j2 = j1
endif
LL_allpools = (j1 == 1 .AND. j2 == npools)

!if (ODBMP_myproc == 1) write(0,*) 'this_io_grpsize, j1, j2, npools, LL_allpools=',&
!                                   this_io_grpsize, j1, j2, npools, LL_allpools

if (.not.LL_allpools) then
  CALL ODB_abort('MSGPASS_OBSDATA()', 'All pools/PEs must currently participate', -1)
endif

CALL comm_iomap(khandle, 1, iret) ! Get up to date IOAID

ioaid => db(khandle)%ioaid

ntables = ODB_getnames(khandle, '*', 'table')
allocate(cltable(ntables))
ntables = ODB_getnames(khandle, '*', 'table', cltable)

allocate(LL_mypool(npools))
allocate(LL_include_tbl(ntables))

do j=j1,j2
  pe = fast_physproc(j)
  LL_mypool(j) = (pe == ODBMP_myproc)
enddo

if (len(cdtables) == 0 .OR. cdtables == '*' .OR. cdtables == ' ') then
  !-- Use defaults or override(s) supplied via ODB_CONSIDER_TABLES
  ilen = len_trim(consider_tables)
  if (consider_tables(1:1) == '*') then
    LL_include_tbl(:) = .TRUE.
    if (ilen > 1) then
      do jt=1,ntables ! Exceptions : "* except /tb1/tb2/" or "* /tb1/tb2/" or "* but /tb1/tb2/"
        if (index(consider_tables(1:ilen), '/'//trim(cltable(jt)(2:))//'/') > 0) then
          LL_include_tbl(jt) = .FALSE.
        endif
      enddo
    endif
  else
    do jt=1,ntables
      LL_include_tbl(jt) = &
       & (index(consider_tables(1:ilen), '/'//trim(cltable(jt)(2:))//'/') > 0) 
    enddo
  endif
else 
  !-- Do *NOT* honour ODB_CONSIDER_TABLES
  ilen = len_trim(cdtables)
  do jt=1,ntables
    LL_include_tbl(jt) = ( &
     & (cdtables(1:ilen) == cltable(jt)(2:)) .OR. &
     & (index(cdtables(1:ilen), '/'//trim(cltable(jt)(2:))//'/') > 0)) 
  enddo
endif

icnt_not_active = COUNT(.not.LL_include_tbl(:))
nactive_tables = ntables - icnt_not_active
if (ODBMP_myproc == 1) then
  write(0,*)'***WARNING: Considering the following ',&
   & nactive_tables,' tables for database="'//trim(dbname)//'" :' 
  do jt=1,ntables
    if (LL_include_tbl(jt)) write(0,*)'  '//trim(cltable(jt))
  enddo
  if (icnt_not_active == 0) then
    write(0,*)'***WARNING: All tables considered'
  endif
endif

if (LL_load) then
  do jt=1,ntables
    i_consider = 1
    if (.not.LL_include_tbl(jt)) i_consider = 0
    CALL cODB_consider_table(khandle, trim(cltable(jt)), i_consider, iret)
  enddo
endif

if (nactive_tables <= 0) then
  if (ODBMP_myproc == 1) write(0,*)'***WARNING: No active tables'
  kret = 0
  goto 9999
endif

allocate(istat(nstat,npools,nactive_tables))

if (LL_store) then
  allocate(iope_map(npools+1,1))
  allocate(LL_has_backup(npools,ntables))
  LL_has_backup(:,:) = .FALSE.
else
  allocate(iope_map(npools+1,nactive_tables))
endif

allocate(data_bytes(nactive_tables))

!-- Scaling factor for itag_offset used in send/recv's
!   itag_offset = table_iterator x iscale
!   for example, if npools = 128, then iscale will be 1000
!                   npools =  64, then iscale will be  100
!   table_iterator is jtact
iscale = log10(dble(max(1,npools))) + 1
iscale = 10**iscale

!-- Get current status of incore items
istat(:,:,:) = 0
jtact = 0
STAT_LOOP: do jt=1,ntables
  if (.not.LL_include_tbl(jt)) cycle STAT_LOOP 
  jtact = jtact + 1

!-- Strip off the leading '@'-character
  CLtbl = cltable(jt)(2:)

!-- Gather size information of incore items for memory allocations
  do j=j1,j2
    if (LL_mypool(j)) then
      CALL newio_status_incore32(khandle, j, istat(1,j,jtact), nstat, CLtbl, iret)
    endif
  enddo
enddo STAT_LOOP

!-- Make istat-information globally available
CALL ODBMP_global('MAX', istat)

!-- A procedure for storing data to disk (horizontal concatenation; io_method=4)
if (LL_store) then
  jtact = 0
  STORE_TABLE: do jt=1,ntables
    if (.not.LL_include_tbl(jt)) cycle STORE_TABLE
    jtact = jtact + 1

!-- Strip off the leading '@'-character
    CLtbl = cltable(jt)(2:)

!-- No updates found ==> bail out & continue with the next table
    if (MAXVAL(istat(ISTAT_UPDATED,j1:j2,jtact)) <= 0) then
      if (ODBMP_myproc == 1) write(0,*) &
       & '***Warning: STOREing table="'//trim(CLtbl)//'" skipped since not updated' 
      cycle STORE_TABLE
    endif

!-- To start with : *rename* any existing table-files into backup file
    do j=j1,j2
!! The following call to codb_remove_tablefile() has been removed since
!! if job finished/aborted before updated version has been written to disk
!! the whole database would be corrupt (SS/4-Jul-2003)
!! Instead, backup files will be created and then removed at the very end
!!      if (LL_mypool(j)) CALL codb_remove_tablefile(dbname, CLtbl, j, iret)
      if (LL_mypool(j)) then ! More failsafe
        CALL makefilename(dbname, CLtbl, j, filename)
        CALL true_dirname_and_basename(trim(filename), CLdirname, CLbasename)
        CALL codb_rename_file(trim(filename), trim(CLdirname)//'/'//trim(CLbasename)//'.BACKUP', iret)
        LL_has_backup(j,jt) = (iret == 0)
      endif
      ioaid(j,jt,IOAID_FILENO) = 0
      ioaid(j,jt,IOAID_OFFSET) = 0
      ioaid(j,jt,IOAID_LENGTH) = 0
      if (ioaid(j,jt,IOAID_GRPSIZE) == 0) ioaid(j,jt,IOAID_GRPSIZE) = this_io_grpsize
      ioaid(j,jt,IOAID_NROWS)  = 0
    enddo

!-- If no. of bytes to be stored never > 0, then bail out & continue with the next table
    maxbytes = MAXVAL(istat(ISTAT_NBYTES,j1:j2,jtact))
    if (.not. LL_write_empty .AND. maxbytes <= 0) then
      if (ODBMP_myproc == 1) write(0,*) &
       & '***Warning: STOREing table="'//trim(CLtbl)//'" skipped since empty' 
      cycle STORE_TABLE
    endif

!-- Synchronize to prevent any MPI-task to get too much ahead and then start paging on its own
    if (kpoolno == -1) CALL ODBMP_sync()

!-- Allocate data buffer
    nwmax = NHDR + max(1,(maxbytes + sizeof_int - 1)/sizeof_int)
    CALL allocate_incore(nwmax, iret)

!-- Determine I/O-PEs
    CALL make_iopes(io_filesize, this_io_grpsize)

!-- Gather total no. of bytes information in advance
    data_bytes(jtact) = 0
    do j=j1,j2
      nw = 0
      cur_io_grpsize = ioaid(j,jt,IOAID_GRPSIZE)
      nbytes = istat(ISTAT_NBYTES,j,jtact)
      if (nbytes > 0 .OR. (nbytes <= 0 .AND. LL_write_empty)) then
        nw = NHDR + (nbytes + sizeof_int - 1)/sizeof_int
      endif
      if (iope_map(j,1) /= iope_map(j+1,1) .OR. &
         & mod(j, cur_io_grpsize) == 0      .OR. &
         & j == j2) then 
        !-- Account for yet another file ending and allocate space for "HC32" 
        !   i.e. 4 bytes which was so far unaccounted for when file was "opened"
        nw = nw + 1
      endif
      data_bytes(jtact) = data_bytes(jtact) + nw * sizeof_int
    enddo

    if (ODBMP_myproc == 1) then
      write(CLbytes,'(f20.1)') data_bytes(jtact)
      jj = index(CLbytes,'.')
      if (jj > 0) CLbytes(jj:) = ' '
      write(0,'(1x,a)')'STOREing table="'//trim(CLtbl)//'" total = '//&
       & trim(CLbytes)//' bytes' 
    endif

!-- Worker-loop: send/recv data and perform write-I/O
    nwrite = 0
    nfileno = 0
    io = -1
    CALL codb_strblank(filename)
    itag_offset = jtact * iscale
    STORE_LOOP: do j=j1,j2
      itag = itag_offset + j
      iope = fast_physproc(iope_map(j,1))
      pe = fast_physproc(j)
      nw = 0
      cur_io_grpsize = ioaid(j,jt,IOAID_GRPSIZE)
      nbytes = istat(ISTAT_NBYTES,j,jtact)

      if (nbytes > 0 .OR. (nbytes <= 0 .AND. LL_write_empty)) then
        if (LL_mypool(j)) then ! This is my pool
          nrows = istat(ISTAT_NROWS,j,jtact)
          ncols = istat(ISTAT_NCOLS,j,jtact)
          npad = 1
          nw = NHDR + (nbytes + sizeof_int - 1)/sizeof_int
          if (mod(nbytes,sizeof_int) /= 0) incore(nw) = 0 ! make sure the last word is FULLY zeroed first
          ipoolno = mod(j-1,cur_io_grpsize) + 1 ! Pool# relative to the beginning of this IO_GRP
          incore(1) = ipoolno
          incore(2) = cur_io_grpsize
          incore(3) = nbytes
          incore(4) = nrows
          incore(5) = ncols
          incore(6) = npad ! Data padded to the nearest INTEGER*4 word boundary
          CALL newio_get_incore32(khandle, j, incore(NHDR + 1), maxbytes, &
           & reset_updated_flag, CLtbl, iret) 
          if (iret /= nbytes) then
            CALL io_error('Unable to get_incore() correct no. of bytes', iret, nbytes, j, &
             & kdata=incore(1:NHDR)) 
          endif

          nw = NHDR + (nbytes + sizeof_int - 1)/sizeof_int

          if (iope /= ODBMP_myproc) then ! I am *not* an I/O-PE ==> send to the I/O-PE
            destPE = iope
            CALL mpl_send(incore(1:nw), KDEST=destPE, KTAG=itag, &
             & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=ISENDREQ, &
             & CDSTRING='STORE: Send data to I/O-PE; table=@'//trim(CLtbl)) 
            CALL mpl_wait(incore, KREQUEST=ISENDREQ)
          endif
        else                   ! Other PE owns this pool
          if (iope == ODBMP_myproc) then
            CALL mpl_recv(incore, KSOURCE=pe, KTAG=itag, KOUNT=nw, &
             & CDSTRING='STORE: Recv data for I/O-PE; table=@'//trim(CLtbl)) 
          endif
        endif
      endif ! if (nbytes > 0 .OR. (nbytes <= 0 .AND. ...

      if (nw > 0 .AND. iope == ODBMP_myproc) then 
        !-- I am an I/O-PE, but not necessarely the owner of the pool;
        !   however, I know the file offsets & lengths, so I should record them in ioaid

        CALL io_checkopen(io, j, nwrite, cur_io_grpsize, LDread=.FALSE.)

        nrows = incore(4)
        ncols = incore(5)

        CALL cma_writei(io, incore(1), NHDR, iret) ! writeI; prepare for be2le conversion
        if (iret /= NHDR) CALL io_error('Unable to write data header', iret, NHDR, j, &
         & kdata=incore(1:NHDR)) 

        CALL cma_writeb(io, incore(NHDR+1), (nw - NHDR) * sizeof_int, iret) ! writeB; raw data xfer
        if (iret /= (nw - NHDR) * sizeof_int) then
          CALL io_error('Unable to write actual data', iret, (nw - NHDR) * sizeof_int, j)
        endif

        ioaid(j,jt,IOAID_FILENO) = nfileno
        ioaid(j,jt,IOAID_OFFSET) = nwrite
        ioaid(j,jt,IOAID_LENGTH) = nw * sizeof_int
        ioaid(j,jt,IOAID_NROWS)  = nrows
        ioaid(j,jt,IOAID_NCOLS)  = ncols

        nwrite = nwrite + nw * sizeof_int
      endif

      if (io /= -1 .AND. &
         & (iope_map(j,1) /= iope_map(j+1,1) .OR. mod(j, cur_io_grpsize) == 0)) then 
        CALL io_close(io, nwrite, j)
      endif
    enddo STORE_LOOP

    CALL io_close(io, nwrite, j2)

    itables = itables + 1
  enddo STORE_TABLE
endif

!-- Get iope_map for ALL applicable tables in one go
if (LL_load) then
  iope_map(:,:) = -1 ! Means: Any PE
  jtact = 0
  LOAD_IOPES: do jt=1,ntables
    if (.not.LL_include_tbl(jt)) cycle LOAD_IOPES
    jtact = jtact + 1
    data_bytes(jtact) = 0

!-- If any bytes have been loaded, then prevent overwriting existing incore-structures from disk
    maxbytes = MAXVAL(istat(ISTAT_NBYTES,j1:j2,jtact))
    if (maxbytes > 0) cycle LOAD_IOPES  ! already loaded --> skip

!-- Strip off the leading '@'-character
    CLtbl = cltable(jt)(2:)

!-- Determine which pools have files present ==> pool owner-PEs become I/O-PEs
    do j=j1,j2
      if (LL_mypool(j)) then
        CALL codb_tablesize(dbname, CLtbl, j, iret)
        if (iret > 0) then
          iope_map(j,jtact) = ODBMP_myproc
          data_bytes(jtact) = data_bytes(jtact) + iret
        endif
      endif
    enddo
  enddo LOAD_IOPES

!-- Make iope-information globally available
  call ODBMP_global('MAX', iope_map)

!-- Make data_bytes-information available for PE#1
  CALL ODBMP_global('SUM', data_bytes, LDREPROD=.false., root=1)
endif

!-- A procedure for loading data from disk (horizontal concatenation; io_method=4)
if (LL_load) then
  jtact = 0
  LOAD_TABLE: do jt=1,ntables
    if (.not.LL_include_tbl(jt)) cycle LOAD_TABLE
    jtact = jtact + 1

!-- Strip off the leading '@'-character
    CLtbl = cltable(jt)(2:)

!-- If all PEs in the receiving end, then there is obviously no data behind any PE !
    max_iope = MAXVAL(iope_map(j1:j2,jtact))
    if (max_iope == -1) then
      if (ODBMP_myproc == 1) write(0,*) &
       & '***Warning: LOADing table="'//trim(CLtbl)//'" skipped since empty (or already loaded)' 
      cycle LOAD_TABLE
    endif

    if (ODBMP_myproc == 1) then
      write(CLbytes,'(f20.1)') data_bytes(jtact)
      jj = index(CLbytes,'.')
      if (jj > 0) CLbytes(jj:) = ' '
      write(0,'(1x,a)')'LOADing table="'//trim(CLtbl)//'" total = '//&
       & trim(CLbytes)//' bytes' 
    endif

!-- Worker-loop: perform read-I/O & send/recv data
    isendreq=0
    nread = 0
    io = -1
    iprev = -1
    CALL codb_strblank(filename)
    itag_offset = jtact * iscale
    jj = j1
    LOAD_LOOP: do while (jj <= j2)
      itag = itag_offset + jj
      nw = 0

      if (iope_map(jj,jtact) == ODBMP_myproc) then
        jsta = jj

        j = jj
        cur_io_grpsize = ioaid(j,jt,IOAID_GRPSIZE)

        nread = 0
        CALL io_checkopen(io, j, nread, cur_io_grpsize, LDread=.TRUE.)

        iprev = -1
        IO_LOOP: DO
          itag = itag_offset + j

          if (ioaid(j,jt,IOAID_LENGTH) > 0) then
            ihdr(:) = 0
            CALL cma_readi(io, ihdr(1), NHDR, iret) ! readI ==> prepare for be2le conversion
            if (iret == -1) then ! Unexpected EOF encountered
              CALL io_error('Unexpected EOF encountered while reading file', &
               & iret, NHDR, j, kdata=ioaid(jsta:j,jt,IOAID_OFFSET)) 
            endif          

            if (iret /= NHDR) CALL io_error('Unable to read header data', iret, NHDR, j, &
             & kdata=ihdr(1:NHDR)) 
          
            ipoolno = ihdr(1)
            igrpsize = ihdr(2)
            nbytes = ihdr(3)
            nrows = ihdr(4)
            ncols = ihdr(5)
            npad = ihdr(6) ! ... not used for anything (else) yet ...
            nw = NHDR + (nbytes + sizeof_int - 1)/sizeof_int

            if (ioaid(j,jt,IOAID_LENGTH) /= nw * sizeof_int) then
              CALL io_error('Inconsistent no. of bytes', &
               & nw * sizeof_int, ioaid(j,jt,IOAID_LENGTH), j, &
               & kdata=ioaid(jsta:j,jt,IOAID_LENGTH)) 
            endif

            if (ioaid(j,jt,IOAID_OFFSET) /= nread) then
              CALL io_error('Data expected from different byte-offset', &
               & nread, ioaid(j,jt,IOAID_OFFSET), j, &
               & kdata=ioaid(jsta:j,jt,IOAID_OFFSET)) 
            endif

            nread = nread + iret * sizeof_int

            destPE = fast_physproc(j)

            CALL allocate_incore(nw + 1, iret)
            incore(1:NHDR) = ihdr(1:NHDR)
            CALL cma_readb(io, incore(NHDR+1), (nw - NHDR) * sizeof_int, iret) ! readB; raw data xfer
            if (iret /= (nw - NHDR) * sizeof_int) then
              CALL io_error('Unable to read data', iret, (nw - NHDR) * sizeof_int, j)
            endif
            nread = nread + iret

            if (LL_mypool(j)) then ! Copy-to-myself
              CALL newio_put_incore32(khandle, j, incore(NHDR+1), nbytes, &
               & nrows, ncols, CLtbl, iret) 
              if (iret /= nbytes) then
                CALL io_error('Unable to [1]put_incore() correct no. of bytes', &
                 & iret, nbytes, j) 
              endif
            else
              CALL mpl_send(incore(1:nw), KDEST=destPE, KTAG=itag, &
               & KMP_TYPE=JP_NON_BLOCKING_STANDARD,KREQUEST=ISENDREQ, &
               & CDSTRING='LOAD: Send data to data-owner PE; table=@'//trim(CLtbl)) 
              CALL mpl_wait(incore, KREQUEST=ISENDREQ)
            endif
            iprev = ioaid(j,jt,IOAID_OFFSET)
          endif ! if (ioaid(j,jt,IOAID_LENGTH) > 0)

          j = j + 1
          jj = j
          if (j > j2) exit IO_LOOP

          if (ioaid(j,jt,IOAID_FBLOCK) /= ioaid(j-1,jt,IOAID_FBLOCK)) exit IO_LOOP

          if (ioaid(j,jt,IOAID_LENGTH) > 0 .AND. &
           & ioaid(j,jt,IOAID_OFFSET) <= iprev) exit IO_LOOP 
        ENDDO IO_LOOP

        CALL io_close(io, nread, j-1)
        cycle LOAD_LOOP

      ELSEIF (LL_mypool(jj)) then
        j = jj
        pe = iope_map(j,jtact)
        nw = ioaid(j,jt,IOAID_LENGTH)/sizeof_int

        if (nw > 0) then
          CALL allocate_incore(nw + 1, iret)
          if (pe == -1) then ! "ANY"-source : at present KSOURCE-parameter must be left out
            CALL mpl_recv(incore(1:nw), KTAG=itag, KOUNT=iret, &
             & KFROM=pe,   &! Upon return the "pe" contains the actual "from-PE"
             & CDSTRING='LOAD: Recv data from I/O-PE; table=@'//trim(CLtbl)) 
          else
            CALL mpl_recv(incore(1:nw), KSOURCE=pe, KTAG=itag, KOUNT=iret, &
             & CDSTRING='LOAD: Recv data from I/O-PE; table=@'//trim(CLtbl)) 
          endif

          if (iret /= nw) then
            CALL io_error('Unable to receive correct amount of data from I/O-PE', &
             & iret, nw, j) 
          endif

          nbytes = incore(3)
          nrows = incore(4)
          ncols = incore(5)
          CALL newio_put_incore32(khandle, j, incore(NHDR+1), nbytes, &
           & nrows, ncols, CLtbl, iret) 
          if (iret /= nbytes) then
            CALL io_error('Unable to [2]put_incore() correct no. of bytes', iret, nbytes, j)
          endif
        endif ! if (nw > 0)
      endif ! if (iope_map(jj,jtact) == ODBMP_myproc) then ... else if (LL_mypool(jj)) ...

      jj = jj + 1
    enddo LOAD_LOOP

    CALL io_close(io, nread, j2)

    itables = itables + 1
  enddo LOAD_TABLE
endif

kret = itables ! No. of tables stored/loaded

if (LL_store) then
  CALL comm_iomap(khandle, 2, iret) ! Propagate up to date IOAID's

!-- Remove backup files where created
  jtact = 0
  REMOVE_BACKUPS: do jt=1,ntables
    if (.not.LL_include_tbl(jt)) cycle REMOVE_BACKUPS
    jtact = jtact + 1

!-- Strip off the leading '@'-character
    CLtbl = cltable(jt)(2:)

    do j=j1,j2
      if (LL_has_backup(j,jt)) then
        CALL makefilename(dbname, CLtbl, j, filename)
        CALL true_dirname_and_basename(trim(filename), CLdirname, CLbasename)
        CALL codb_remove_file(trim(CLdirname)//'/'//trim(CLbasename)//'.BACKUP', iret)
      endif
    enddo
  enddo REMOVE_BACKUPS
endif

datavolume(0) = nfiles
CALL ODBMP_global('SUM', datavolume, LDREPROD=.false., root=1)
nfiles = datavolume(0)

waltim(2) = util_walltime()

if (ODBMP_myproc == 1) then
  call date_and_time (values=itime)
  imsgpass_time=itime(5)*10000+itime(6)*100+itime(7)
  imsgpass_date=itime(1)*10000+itime(2)*100+itime(3)
  sum_datavolume = sum(datavolume(:))/(1024 * 1024)

  write(0,'(1x,a,i8.8,2x,i6.6)') &
   & '=== MSGPASS_OBSDATA of db="'//trim(dbname)// &
   & '" for mode='//CLmode//'   ended on ',imsgpass_date,imsgpass_time 
  write(0,'(1x,a,f8.1,a,i5,a,f7.2,a,f8.1,a)') &
   & '=== MSGPASS_OBSDATA : ',sum_datavolume,' MBytes (',&
   & nfiles,' files) in ',waltim(2) - waltim(1),&
   & ' secs (',sum_datavolume/(waltim(2) - waltim(1) + epsilon(waltim(1))),&
   & ' MB/s)' 
endif

9999 continue

if (allocated(iope_map))        deallocate(iope_map)
if (allocated(LL_has_backup))   deallocate(LL_has_backup)
if (allocated(LL_mypool))       deallocate(LL_mypool)
if (allocated(LL_include_tbl))  deallocate(LL_include_tbl)
if (allocated(incore))          deallocate(incore)
if (allocated(istat))           deallocate(istat)
if (allocated(data_bytes))      deallocate(data_bytes)
if (allocated(cltable))         deallocate(cltable)

nullify(ioaid)
IF (LHOOK) CALL DR_HOOK('MSGPASS_OBSDATA',1,ZHOOK_HANDLE)

CONTAINS

SUBROUTINE io_error(cdmsg, krc, kexpected, kpoolno, kdata)
implicit none
character(len=*), intent(in) :: cdmsg
INTEGER(KIND=JPIM), intent(in)  :: krc, kexpected, kpoolno
INTEGER(KIND=JPIM), intent(in),optional :: kdata(:)
INTEGER(KIND=JPIM) :: isize
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('IO_ERROR',0,ZHOOK_HANDLE)
write(0,*) ODBMP_myproc,': ***MSGPASS_OBSDATA(io_error): '//cdmsg
ilen = len_trim(filename)
if (ilen > 0) write(0,*) ODBMP_myproc,': filename="'//filename(1:ilen)//'"'
write(0,*) ODBMP_myproc,': krc, kexpected, kpoolno=',krc, kexpected, kpoolno
if (present(kdata)) then
  isize = size(kdata)
  if (isize > 0) then
    write(0,*) ODBMP_myproc,': kdata(1:',isize,')=',kdata(:)
  endif
endif
CALL ODB_abort('MSGPASS_OBSDATA(io_error)', cdmsg, krc)
IF (LHOOK) CALL DR_HOOK('IO_ERROR',1,ZHOOK_HANDLE)
END SUBROUTINE io_error

SUBROUTINE allocate_incore(kw, kretcode)
implicit none
INTEGER(KIND=JPIM), intent(in)  :: kw
INTEGER(KIND=JPIM), intent(out) :: kretcode
INTEGER(KIND=JPIM) :: isize
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('ALLOCATE_INCORE',0,ZHOOK_HANDLE)
isize = 0
if (allocated(incore)) isize = size(incore)
if (isize == 0 .OR. isize < kw) then
  if (allocated(incore)) deallocate(incore)
  allocate(incore(kw))
  isize = size(incore)
endif
kretcode = isize
IF (LHOOK) CALL DR_HOOK('ALLOCATE_INCORE',1,ZHOOK_HANDLE)
END SUBROUTINE allocate_incore

SUBROUTINE make_iopes(kfilesize, kgrpsize)
implicit none
INTEGER(KIND=JPIM), intent(in) :: kfilesize  ! suggested max filesize ; in megabytes
INTEGER(KIND=JPIM), intent(in) :: kgrpsize   ! max. no. of consecutive PEs' data, that
                                    ! can be concatenated into one file
INTEGER(KIND=JPIM) :: pe, jm
REAL(KIND=JPRB) :: rfsize, rsum
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-- threshold filesize in bytes
IF (LHOOK) CALL DR_HOOK('MAKE_IOPES',0,ZHOOK_HANDLE)
rfsize = kfilesize
rfsize = rfsize * (1024 * 1024)
iope_map(:,1) = 0
pe = j1
rsum = 0.0_JPRB
do jm=j1,j2
  rsum = rsum + istat(ISTAT_NBYTES,jm,jtact)
  if (mod(jm,kgrpsize) == 1 .OR.  &! groupsize limit exceeded
     & rsum > rfsize) then         ! total filesize reached threshold 
    pe = jm
    rsum = istat(ISTAT_NBYTES,jm,jtact)
  endif
  iope_map(jm,1) = pe  ! ... actually the poolno, where the I/O starts / switches over ;
                       ! before use the iope_map(jm,1) is converted to iope via fastphysproc()
enddo
IF (LHOOK) CALL DR_HOOK('MAKE_IOPES',1,ZHOOK_HANDLE)
END SUBROUTINE make_iopes

SUBROUTINE makefilename(CD_dbname, CD_table, kpool, CD_filename)
implicit none
character(len=*), intent(in)  :: CD_dbname, CD_table
INTEGER(KIND=JPIM), intent(in)         :: kpool
character(len=*), intent(out) :: CD_filename
character(len=20) ::  CLpool
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MAKEFILENAME',0,ZHOOK_HANDLE)
write(CLpool,*) kpool
CD_filename = trim(CD_dbname)//'.'//trim(CD_table)//'.'//trim(adjustl(CLpool))
IF (LHOOK) CALL DR_HOOK('MAKEFILENAME',1,ZHOOK_HANDLE)
END SUBROUTINE makefilename

SUBROUTINE true_dirname_and_basename(CD_filein, CD_dirname, CD_basename)
implicit none
character(len=*), intent(in)  :: CD_filein
character(len=*), intent(out) :: CD_dirname, CD_basename
character(len=len(CD_dirname) + len(CD_basename)) CLname
INTEGER(KIND=JPIM) :: ipos, iretcode
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('TRUE_DIRNAME_AND_BASENAME',0,ZHOOK_HANDLE)
CALL codb_truename(CD_filein, CLname, iretcode)
ipos = SCAN(CLname(1:iretcode),'/',back=.TRUE.) ! Get the last '/' (if any)
if (ipos <= 0) then
  CD_dirname = '.'
  CD_basename = CLname(1:iretcode)
else
  CD_dirname = CLname(1:ipos-1)
  CD_basename = CLname(ipos+1:iretcode)
endif
IF (LHOOK) CALL DR_HOOK('TRUE_DIRNAME_AND_BASENAME',1,ZHOOK_HANDLE)
END SUBROUTINE true_dirname_and_basename

SUBROUTINE io_checkopen(kio, kpool, kupdval, kgrpsize, LDread)
implicit none
INTEGER(KIND=JPIM), parameter     :: hcat = 1212363570 ! Big-endian string "HC32"
INTEGER(KIND=JPIM), intent(inout) :: kio, kupdval
INTEGER(KIND=JPIM), intent(in)    :: kpool, kgrpsize
logical, intent(in)      :: LDread
character(len=maxvarlen) ::  CLpool
INTEGER(KIND=JPIM) :: icat
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('IO_CHECKOPEN',0,ZHOOK_HANDLE)
if (kio == -1) then
  CALL makefilename(dbname, CLtbl, kpool, filename)
  if (LDread) then
    if (LLiotrace) write(0,*) ODBMP_myproc,': Opening file="'//trim(filename)//'" for reading'
    CALL cma_open(kio, trim(filename), "r", iret)
    kupdval = 0
    if (iret /= 1) CALL io_error('Unable to open file for reading', iret, 1, kpool)
    CALL cma_readi(kio, icat, 1, iret) ! readI; prepare for be2le conversion
    if (iret /= 1) CALL io_error('Unable to read file-format entry', iret, 1, kpool)
    if (icat /= hcat) CALL io_error('Invalid file format', icat, hcat, kpool)
    kupdval = kupdval + iret * sizeof_int
  else
    if (LLiotrace) write(0,*) ODBMP_myproc,': Opening file="'//trim(filename)//'" for writing'
    nfileno = mod(kpool-1, kgrpsize) + 1
    CALL cma_open(kio, trim(filename), "w", iret)
    kupdval = 0
    CALL cma_writei(kio, hcat, 1, iret) ! writeI; prepare for be2le conversion
    if (iret /= 1) CALL io_error('Unable to write file-format entry', iret, 1, kpool)
    kupdval = kupdval + iret * sizeof_int
  endif
endif
IF (LHOOK) CALL DR_HOOK('IO_CHECKOPEN',1,ZHOOK_HANDLE)
END SUBROUTINE io_checkopen

SUBROUTINE io_close(kio, kupdval, kpool)
implicit none
INTEGER(KIND=JPIM), intent(inout) :: kio, kupdval
INTEGER(KIND=JPIM), intent(in) :: kpool
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('IO_CLOSE',0,ZHOOK_HANDLE)
if (kio /= -1) then
  datavolume(ODBMP_myproc) = datavolume(ODBMP_myproc) + kupdval
  nfiles = nfiles + 1
  if (LLiotrace) then
    write(0,*) ODBMP_myproc,': Closing file="'//trim(filename)//'" at position ',&
     & kupdval,' bytes @ pool#',kpool 
  endif
  CALL cma_close(kio, iret)
  kio = -1
  kupdval = 0
  CALL codb_strblank(filename)
endif
IF (LHOOK) CALL DR_HOOK('IO_CLOSE',1,ZHOOK_HANDLE)
END SUBROUTINE io_close
      
END SUBROUTINE msgpass_obsdata

