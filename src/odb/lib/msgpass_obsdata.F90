SUBROUTINE msgpass_obsdata(khandle, cdmode, kpoolno, cdtables, kret, &
                          & LDopenmp, Pdatavolume, Kconsider)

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
use oml_mod, only : oml_set_lock, oml_unset_lock, oml_my_thread
USE odb_module
USE mpl_module
USE str, ONLY : sadjustl 
USE MPL_MODULE

implicit none

INTEGER(KIND=JPIM), intent(in)  :: khandle ! database handle
character(len=*), intent(in) :: cdmode  ! "r" or "read"  --> load database into incore
                                        ! "w" or "write" --> store database into diskmedia
                                        ! "a" or "append" --> same as "w"
                                        ! ; all case insensitive e.q. "R" == "r"
INTEGER(KIND=JPIM), intent(in)  :: kpoolno ! -1 means all pools; particular pool = 1 .. npools
character(len=*), intent(in) :: cdtables ! tables in concern; '*' -> ALL; ' ' -> check environment
INTEGER(KIND=JPIM), intent(out) :: kret    ! return code
logical, intent(in), optional :: LDopenmp
REAL(KIND=JPRB), intent(out), optional :: Pdatavolume
INTEGER(KIND=JPIM), intent(out), optional :: Kconsider

INTEGER(KIND=JPIM) io_method, jt, j, jj, ntables, iret, j1, j2, maxbytes, iopenmp
INTEGER(KIND=JPIM) nw, nwmax, nbytes, nrows, ncols, npad, igrpsize, ipoolno, npools
INTEGER(KIND=JPIM) itag, itag_offset, pe, destPE, io, isendreq, max_iope, iprev, idx
INTEGER(KIND=JPIM) iexpect_len
INTEGER(KIND=JPIM), allocatable :: iope_map(:,:)
character(len=maxvarlen), allocatable :: cltable(:)
logical, allocatable :: LL_mypool(:), LL_include_tbl(:), LL_write_tbl(:), LL_has_backup(:,:)
logical LL_load, LL_store, LL_allpools, LL_readonly
logical :: LL_star, LL_print, LL_openmp, LL_check_len
logical, save :: LL_first_time = .TRUE.
logical, save :: LL_write_empty = .FALSE.
INTEGER(KIND=JPIM), save :: iwrite_empty = 0
INTEGER(KIND=JPIM), parameter :: io_filesize_default = 32 ! in megabytes; see ../aux/newio.c, too
INTEGER(KIND=JPIM), save :: io_filesize = 1
INTEGER(KIND=JPIM), save :: io_grpsize = -1
INTEGER(KIND=JPIM), save :: io_backup_enable = 0 ! By default do *NOT* enable back ups (thanks Bob C.!!)
INTEGER(KIND=JPIM), parameter :: io_trace_default = 0
INTEGER(KIND=JPIM), save :: io_trace = 0
INTEGER(KIND=JPIM), parameter :: io_msgpass_trace_default = 0
INTEGER(KIND=JPIM), save :: io_msgpass_trace = 0
logical, save :: LLiotrace = .FALSE.
logical, save :: LLiomsgpasstrace = .FALSE.
character(len=1), parameter :: CLtab = char(9)
character(len=1) :: CLmode, CLtmp
character(len=maxvarlen) :: dbname, CLtbl, CLbytes
character(len=4096) :: clenv, filename, CLdirname, CLbasename

INTEGER(KIND=JPIM), parameter   :: sizeof_int = ODB_SIZEOF_INT
INTEGER(KIND=JPIM), parameter   :: maxsize_mb = 1000 ! Maximum filesize in megabytes for HC32-file
INTEGER(KIND=JPIM) ::  nwrite, nread, nfileno
INTEGER(KIND=JPIM) ::  jmin, jmax, it, is_compressed
INTEGER(KIND=JPIM), parameter   :: nstat = 4
INTEGER(KIND=JPIM), parameter   :: ISTAT_NBYTES  = 1
INTEGER(KIND=JPIM), parameter   :: ISTAT_NROWS   = 2
INTEGER(KIND=JPIM), parameter   :: ISTAT_NCOLS   = 3
INTEGER(KIND=JPIM), parameter   :: ISTAT_UPDATED = 4
INTEGER(KIND=JPIM), allocatable :: istat(:,:,:) ! nstat x npools x nactive_tables
INTEGER(KIND=JPIM), parameter   :: NHDR = 6
INTEGER(KIND=JPIM) :: ihdr(NHDR), idum(1), this_io_grpsize, itables, ilen, cur_io_grpsize
INTEGER(KIND=JPIM) :: nactive_tables, jtact, iope, iscale, icnt_not_active
INTEGER(KIND=JPIM) :: itime(8),imsgpass_Time,imsgpass_Date,i_consider,jsta, i_write
INTEGER(KIND=JPIM), allocatable :: incore(:)
!J---Start---
INTEGER(KIND=JPIM), parameter :: MMSGSND = 1000
INTEGER(KIND=JPIM), allocatable :: jncore(:)
INTEGER(KIND=JPIM) :: MJNCORE = 10000000
INTEGER(KIND=JPIM) :: msgoff, msgsnd, njmax
INTEGER(KIND=JPIM) :: jsendreq(MMSGSND)
!J---End---
INTEGER(KIND=JPIM), save        :: hc32(0:1) = (/0,0/) ! "HC32" & its reverse/byteswap (to be filled) 
INTEGER(KIND=JPIM), parameter   :: reset_updated_flag = 1
INTEGER(KIND=JPIM), POINTER :: ioaid(:,:,:) ! A shorthand notation
REAL(KIND=JPRB), allocatable :: data_bytes(:) ! nactive_tables
REAL(KIND=JPRB) datavolume(0:ODBMP_nproc), waltim(2), sum_datavolume
INTEGER(KIND=JPIM) nfiles, idummy_arr, npermcnt
INTEGER(KIND=JPIM), allocatable :: perm_list(:), global_pool_offset(:)
logical, allocatable :: LL_poolmask(:), LL_filemask(:), LL_lastpool(:)
REAL(KIND=JPRB), external     :: util_walltime  ! now [23/1/04] from ifsaux/support/drhook.c
INTEGER(KIND=JPIM) :: fast_physproc, xfast, nfblk, irefblk
INTEGER(KIND=JPIM) :: imp_type
LOGICAL :: L2,L3,L4
REAL(KIND=JPRB) :: ZHOOK_HANDLE
fast_physproc(xfast) = mod(xfast-1,ODBMP_nproc)+1
IF (LHOOK) CALL DR_HOOK('MSGPASS_OBSDATA',0,ZHOOK_HANDLE)
call MPL_barrier(cdstring='MSGPASS_OBSDATA')

if (ODBMP_myproc == 1) write(0,*)'=== MSGPASS_OBSDATA : Begin'
kret = 0
itables = 0
it = oml_my_thread()

if (present(Pdatavolume)) Pdatavolume = 0
if (present(Kconsider))   Kconsider = 0

if (.NOT.db(khandle)%inuse) goto 99999

io_method = db(khandle)%io_method
if (io_method /= 4) goto 99999 ! only applicable for ODB_IO_METHOD=4

if (len(cdmode) < 1) goto 99999 ! ... or error ?? 

CLmode = cdmode(1:1)
LL_load  = (CLmode == 'r' .OR. CLmode == 'R')
LL_store = (CLmode == 'w' .OR. CLmode == 'W' &
       .OR. CLmode == 'a' .OR. CLmode == 'A')
LL_readonly = db(khandle)%readonly

if (.not.LL_load .AND. .not.LL_store) goto 99999

if (LL_readonly .AND. LL_store) goto 99999

#if defined(NECSX) && defined(BOM)
imp_type = JP_BLOCKING_STANDARD
#else
imp_type = JP_NON_BLOCKING_STANDARD
#endif

LL_star = (len(cdtables) == 0 .OR. cdtables == '*' .OR. cdtables == ' ')
LL_print = .TRUE.
LL_openmp = .FALSE.
if (present(LDopenmp)) LL_openmp = LDopenmp
if (LL_openmp) LL_print = .FALSE.

dbname = db(khandle)%name

if (.not.LL_openmp) CALL ODBMP_sync()

waltim(1) = util_walltime()

if (LL_print .and. ODBMP_myproc == 1) then
  call date_and_time (values=itime)
  imsgpass_time=itime(5)*10000+itime(6)*100+itime(7)
  imsgpass_date=itime(1)*10000+itime(2)*100+itime(3)
  write(0,'(1x,a,i8.8,2x,i6.6)') &
  '=== MSGPASS_OBSDATA of db="'//trim(dbname)// &
  '" for mode='//CLmode//' started on ',imsgpass_date,imsgpass_time
endif

datavolume(:) = 0
nfiles = 0 ! no. of opened files on this PE

if (LL_print .and. ODBMP_myproc == 1) write(0,*)'=== MSGPASS_OBSDATA ==='
if (LL_first_time) then
!$ CALL OML_SET_LOCK()
!$OMP FLUSH(LL_first_time)
 if (LL_first_time) then
  !-- HC32-magic number
  CALL get_magic_hc32(0, hc32(0))
  !-- HC32-magic number byteswap i.e. reverse
  CALL get_magic_hc32(1, hc32(1))
  !-- I/O tracing
  CALL util_igetenv('ODB_IO_TRACE', io_trace_default, io_trace)
  LLiotrace = (io_trace /= 0)
  !-- Message pass tracing
  CALL util_igetenv('ODB_IO_MSGPASS_TRACE', io_msgpass_trace_default, io_msgpass_trace)
  LLiomsgpasstrace = (io_msgpass_trace /= 0)
  !-- Make sure these stay consistent with the ones obtained in ../aux/newio.c !
  CALL util_igetenv('ODB_IO_FILESIZE', io_filesize_default, io_filesize) ! in megabytes
  if (io_filesize <= 0) io_filesize = io_filesize_default
  if (io_filesize > maxsize_mb) io_filesize = maxsize_mb ! never exceed this many megabytes
  CALL util_igetenv('ODB_IO_GRPSIZE', 0, io_grpsize)
  if (io_grpsize <= 0) then ! try $NPES_AN
    CALL util_igetenv('NPES_AN', 0, io_grpsize)
  endif
  if (io_grpsize <= 0) io_grpsize = ODBMP_nproc
  CALL util_igetenv('ODB_IO_BACKUP_ENABLE', 0, io_backup_enable)
  CALL util_igetenv('ODB_IO_OPENMP', 0, iopenmp)
  CALL util_igetenv('ODB_WRITE_EMPTY_FILES', 0, iwrite_empty)
!*AF  LL_write_empty = (iwrite_empty /= 0)
  LL_write_empty = (iwrite_empty == 1)
  if (ODBMP_myproc == 1) then
    write(0,*)'                 HC32=',hc32
    write(0,*)'         ODB_IO_TRACE=',io_trace
    write(0,*)' ODB_IO_MSGPASS_TRACE=',io_msgpass_trace
    write(0,*)'      ODB_IO_FILESIZE=',io_filesize,' MBytes'
    write(0,*)'       ODB_IO_GRPSIZE=',io_grpsize
    write(0,*)'        ODB_IO_OPENMP=',iopenmp
    write(0,*)'ODB_WRITE_EMPTY_FILES=',iwrite_empty, LL_write_empty
    write(0,*)' ODB_IO_BACKUP_ENABLE=',io_backup_enable
  endif
  LL_first_time = .FALSE.
!$OMP FLUSH(LL_first_time)
 endif
!$ CALL OML_UNSET_LOCK()
endif

if (LL_print .and. ODBMP_myproc == 1) then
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

allocate(LL_poolmask(npools))
LL_poolmask(:)     = .FALSE. 
LL_poolmask(j1:j2) =  .TRUE. ! true means that take all these pools

allocate(LL_filemask(npools))
allocate(LL_lastpool(npools))
if (LL_readonly .AND. LL_load) then
  CALL cODB_get_permanent_poolmask(khandle, 0, idummy_arr, npermcnt)
  npermcnt = abs(npermcnt)
  if (npermcnt > 0) then
    allocate(perm_list(npermcnt))
    perm_list(:) = 0
    CALL cODB_get_permanent_poolmask(khandle, npermcnt, perm_list, iret)
    LL_poolmask(j1:j2) = .FALSE. ! By default: do *not* take these pools
    do j=1,npermcnt
      jj = perm_list(j)
      if (jj >= j1 .and. jj <= j2)  LL_poolmask(jj) = .TRUE.
    enddo
    deallocate(perm_list)
  endif
endif

if (LL_print .and. ODBMP_myproc == 1) then
  if (ALL(LL_poolmask(j1:j2))) then
    write(0,'(1x,a,i5,a,i5,a)') &
      & 'MSGPASS_OBSDATA: All pools in range [',j1,'..',j2,'] will processed'
  else
    write(0,*)'MSGPASS_OBSDATA: Only the following pools will be processed:'
    jj = 0
    do j=j1,j2
      if (LL_poolmask(j)) then
        write(0,'(1x,i7)',advance='no') j
        jj = jj + 1
        if (mod(jj,10) == 0 .AND. j < j2) write(0,*)
      endif
    enddo
    if (jj > 0) write(0,*)
  endif
endif

if (.not.LL_openmp) CALL comm_iomap(khandle, 1, iret) ! Get up to date IOAID

ioaid => db(khandle)%ioaid

allocate(global_pool_offset(npools))
global_pool_offset(:) = 0
nfblk = db(khandle)%nfileblocks
ipoolno = 0 
irefblk = 0
do j=1,npools
  if (ioaid(j,1,IOAID_FBLOCK) /= irefblk) then
    irefblk = ioaid(j,1,IOAID_FBLOCK)
    ipoolno = j - 1
  endif
  global_pool_offset(j) = ipoolno
enddo

ntables = ODB_getnames(khandle, '*', 'table')
allocate(cltable(ntables))
ntables = ODB_getnames(khandle, '*', 'table', cltable)

allocate(LL_mypool(npools))
allocate(LL_include_tbl(ntables))
allocate(LL_write_tbl(ntables))

do j=j1,j2
  pe = fast_physproc(j)
  LL_mypool(j) = (pe == ODBMP_myproc)
enddo

!-- New approach (5-Sep-2006/SS)
do jt=1,ntables
  CALL cODB_table_is_considered(cltable(jt), i_consider)
  LL_include_tbl(jt) = (i_consider == 1)
enddo

!-- Anne Fouilloux (23/02/10)
do jt=1,ntables
  CALL cODB_table_is_writable(cltable(jt), i_write)
  LL_write_tbl(jt) = (i_write == 1)
enddo

if (.not.LL_star) then
  !-- Do *ALSO* honour ODB_CONSIDER_TABLES
  !-- Now "evaluate" the cdtables-argument
  ilen = len_trim(cdtables)
!!  write(0,*)'cdtables(1:ilen)="'//cdtables(1:ilen)//'" : ilen=',ilen
  do jt=1,ntables
!GM workaround V11 compiler bug
!   LL_include_tbl(jt) = LL_include_tbl(jt) .AND. ( &
!    & (cdtables(1:ilen) == trim(cltable(jt)(1:))) .OR. &
!    & (cdtables(1:ilen) == trim(cltable(jt)(2:))) .OR. & ! for convenience
!    & (index(cdtables(1:ilen), '/'//trim(cltable(jt)(2:))//'/') > 0)) 
    L2=cdtables(1:ilen) == trim(cltable(jt)(1:))
    L3=cdtables(1:ilen) == trim(cltable(jt)(2:))
    L4=index(cdtables(1:ilen), '/'//trim(cltable(jt)(2:))//'/') > 0
    LL_include_tbl(jt) = LL_include_tbl(jt) .AND. ( &
     & L2 .OR. &
     & L3 .OR. & ! for convenience
     & L4)

    LL_write_tbl(jt) = LL_write_tbl(jt) .AND. ( &
     & L2 .OR. &
     & L3 .OR. & ! for convenience
     & L4)

!!    write(0,*)jt,': trim(cltable(jt)(1:)))="'//trim(cltable(jt)(1:))//'" : LL_include_tbl(jt)=',&
!!             & LL_include_tbl(jt)
  enddo
endif

icnt_not_active = COUNT(.not.LL_include_tbl(:))
nactive_tables = ntables - icnt_not_active
if (LL_print .and. ODBMP_myproc == 1) then
  write(0,*)'***WARNING: Considering the following ',&
   & nactive_tables,' tables for database="'//trim(dbname)//'" :' 
  do jt=1,ntables
    if (LL_include_tbl(jt)) write(0,*)'  '//trim(cltable(jt))
  enddo
  if (icnt_not_active == 0) then
    write(0,*)'***WARNING: All tables considered'
  endif
endif

if (LL_load .and. .not.LL_openmp) then
  do jt=1,ntables
    i_consider = 1
    if (.not.LL_include_tbl(jt)) i_consider = 0
    CALL cODB_consider_table(khandle, trim(cltable(jt)), i_consider, iret)
  enddo
endif ! if (LL_load)

if (nactive_tables <= 0) then
  if (LL_print .and. ODBMP_myproc == 1) write(0,*)'***WARNING: No active tables'
  kret = 0
  goto 99999
endif

if (present(Kconsider) .and. nactive_tables == 1 .and. LL_load .and. LL_openmp) then
  Kconsider = 1
endif

allocate(istat(nstat,npools,nactive_tables))

if (LL_store) then
  allocate(iope_map(npools+1,1))
  if (io_backup_enable /= 0) then
    allocate(LL_has_backup(npools,ntables))
    LL_has_backup(:,:) = .FALSE.
  endif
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
  if (LL_store .and. .not.LL_write_tbl(jt)) cycle STAT_LOOP  ! do not proceed if the table is not writable (store only)
  jtact = jtact + 1

!-- Strip off the leading '@'-character
  CLtbl = cltable(jt)(2:)

!-- Gather size information of incore items for memory allocations
  do j=j1,j2
    if (LL_mypool(j)) then
      CALL newio_status_incore32(khandle, j, istat(1,j,jtact), nstat, CLtbl, iret)
!*AF      write(0,*) 'msgpass_obsdata table = ', trim(CLtbl), ' pool = ', j, ' nrows = ', istat(2,j,jtact), ' ncols = ', istat(3,j,jtact), &
!*AF                 'updated = ', istat(4,j,jtact)
    endif
  enddo
enddo STAT_LOOP

!-- Make istat-information globally available
CALL ODBMP_global('MAX', istat)

!J---Start----
!-- Initialisation for NON BLOCKING message passing------------
call allocate_jncore(MJNCORE,iret)
njmax=MJNCORE
msgsnd = 0
msgoff = 0
!J---End---

!-- A procedure for storing data to disk (horizontal concatenation; io_method=4)
if (LL_store) then
  jtact = 0
  STORE_TABLE: do jt=1,ntables
    if (.not.LL_include_tbl(jt)) cycle STORE_TABLE
    if (.not.LL_write_tbl(jt)) cycle STORE_TABLE ! do not proceed if table is not writable
    jtact = jtact + 1

!-- Strip off the leading '@'-character
    CLtbl = cltable(jt)(2:)

!-- No updates found ==> bail out & continue with the next table
    if (MAXVAL(istat(ISTAT_UPDATED,j1:j2,jtact)) <= 0) then
!     if (LL_print .and. ODBMP_myproc == 1) write(0,*) &
!      & '***Warning: STOREing table="'//trim(CLtbl)//'" skipped since not updated' 
      cycle STORE_TABLE
    endif

!-- To start with : *rename* any existing table-files into backup file
    do j=j1,j2
!! The following call to codb_remove_tablefile() has been removed since
!! if job finished/aborted before updated version has been written to disk
!! the whole database would be corrupt (SS/4-Jul-2003)
!! Instead, backup files will be created and then removed at the very end
!!      if (LL_mypool(j)) CALL codb_remove_tablefile(dbname, CLtbl, j, iret)
      if (io_backup_enable /= 0) then
        if (LL_mypool(j)) then ! More failsafe
          CALL makefilename(dbname, CLtbl, j, filename)
          CALL true_dirname_and_basename(trim(filename), CLdirname, CLbasename)
          CALL codb_rename_file(trim(filename), trim(CLdirname)//'/'//trim(CLbasename)//'.BACKUP', iret)
          LL_has_backup(j,jt) = (iret == 0)
        endif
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
!     if (LL_print .and. ODBMP_myproc == 1) write(0,*) &
!      & '***Warning: STOREing table="'//trim(CLtbl)//'" skipped since empty' 
      cycle STORE_TABLE
    endif

!-- Synchronize to prevent any MPI-task to get too much ahead and then start paging on its own
!    if (kpoolno == -1 .and. .not.LL_openmp) CALL ODBMP_sync()

!-- Allocate data buffer
    nwmax = NHDR + max(1,(maxbytes + sizeof_int - 1)/sizeof_int)
    CALL allocate_incore(nwmax, iret)

!-- Determine I/O-PEs
    if (iwrite_empty == 2) then
      CALL make_iopesj(io_filesize, this_io_grpsize)
    else
      CALL make_iopesj(io_filesize, this_io_grpsize)
!     CALL make_iopes(io_filesize, this_io_grpsize)
    end if

!-- Gather total no. of bytes information in advance
    data_bytes(jtact) = 0
    do j=j1,j2
      nw = 0
      cur_io_grpsize = ioaid(j,jt,IOAID_GRPSIZE)
      nbytes = istat(ISTAT_NBYTES,j,jtact)
      nrows = istat(ISTAT_NROWS,j,jtact)
!*AF  if ODB_WRITE_EMPTY_FILES=2 we do not really write...
      if ((nbytes > 0 .and. (iwrite_empty /= 2 .or. nrows > 0)) .OR. (nbytes <= 0 .AND. LL_write_empty)) then
        nw = NHDR + (nbytes + sizeof_int - 1)/sizeof_int
      endif
      if (iope_map(j,1) /= iope_map(j+1,1) .OR. &
         & mod(j-global_pool_offset(j), cur_io_grpsize) == 0 .OR. &
         & j == j2) then 
        !-- Account for yet another file ending and allocate space for "HC32" 
        !   i.e. 4 bytes which was so far unaccounted for when file was "opened"
        nw = nw + 1
      endif
      data_bytes(jtact) = data_bytes(jtact) + nw * sizeof_int
    enddo

    if (LL_print .and. ODBMP_myproc == 1) then
      write(CLbytes,'(f20.1)') data_bytes(jtact)
      jj = index(CLbytes,'.')
      if (jj > 0) CLbytes(jj:) = ' '
      write(0,'(1x,a)')'STOREing table="'//trim(CLtbl)//'" total = '//&
       & trim(CLbytes)//' bytes' 
    endif

!-- Worker-loop: send/recv data and perform write-I/O
    isendreq=0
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
      nrows = istat(ISTAT_NROWS,j,jtact)
!*AF  if ODB_WRITE_EMPTY_FILES=2 we do not really write...
      if ((nbytes > 0 .and. (iwrite_empty /= 2 .or. nrows > 0)) .OR. (nbytes <= 0 .AND. LL_write_empty)) then
!*AF        write(0,*) 'pool = ', j, ' LL_mypool(j) = ', LL_mypool(j), ' nrows = ', nrows, iwrite_empty, nbytes
        if (LL_mypool(j)) then ! This is my pool
          nrows = istat(ISTAT_NROWS,j,jtact)
          ncols = istat(ISTAT_NCOLS,j,jtact)
          npad = 1
          nw = NHDR + (nbytes + sizeof_int - 1)/sizeof_int
          if (mod(nbytes,sizeof_int) /= 0) incore(nw) = 0 ! make sure the last word is FULLY zeroed first
          ipoolno = mod(j-1-global_pool_offset(j),cur_io_grpsize) + 1 ! Pool# relative to the beginning of this IO_GRP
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
            if (LLiomsgpasstrace) &
              & write(0,'(i5,a,i5,a,2i12)') &
              & ODBMP_myproc,':STORE: Sending to ',destPE,', tag,nw=',itag,nw
!J---Start----
!J          if (iwrite_empty == 2) then
!J            CALL mpl_send(incore(1:nw), KDEST=destPE, KTAG=itag, &
!J               & CDSTRING='STORE: Send data to I/O-PE; table=@'//trim(CLtbl)) 
!J          else 
!J            CALL mpl_send(incore(1:nw), KDEST=destPE, KTAG=itag, &
!J               & KMP_TYPE=imp_type,KREQUEST=ISENDREQ, &
!J               & CDSTRING='STORE: Send data to I/O-PE; table=@'//trim(CLtbl)) 
!J          end if
            if(msgoff+nw > njmax .or. msgsnd .eq. MMSGSND) then
              if(msgsnd .gt. 0) then
                CALL mpl_wait(jncore, KREQUEST=JSENDREQ(1:msgsnd),CDSTRING="MSGPASS_OBSDATA Wait")
              endif
              if(nw .gt. njmax) then
                njmax=nw
                CALL allocate_jncore(njmax, iret)
              endif 
              msgsnd=0
              msgoff=0
            endif
            msgsnd=msgsnd+1
            jncore(msgoff+1:msgoff+nw)=incore(1:nw)
            CALL mpl_send(jncore(msgoff+1:msgoff+nw), KDEST=destPE, KTAG=itag, &
               & KMP_TYPE=imp_type,KREQUEST=JSENDREQ(msgsnd), &
               & CDSTRING='STORE: Send data to I/O-PE; table=@'//trim(CLtbl)) 
            msgoff=msgoff+nw
!J---End----
            if (LLiomsgpasstrace) &
              & write(0,'(i5,a,i5,a,2i12)') &
              & ODBMP_myproc,':STORE: Sent to ',destPE,', tag,isendreq=',itag,isendreq
!J          if (iwrite_empty /= 2 .and. imp_type == JP_NON_BLOCKING_STANDARD) CALL mpl_wait(incore, KREQUEST=ISENDREQ)
            if (LLiomsgpasstrace) &
              & write(0,'(i5,a,i12)') &
              & ODBMP_myproc,':STORE: Wait finished on isendreq=',ISENDREQ
          endif
        else                   ! Other PE owns this pool
          if (iope == ODBMP_myproc) then
            if (LLiomsgpasstrace) &
              & write(0,'(i5,a,i5,a,2i12)') &
              & ODBMP_myproc,':STORE: Receiving from ',pe,', tag,nw(max)=',itag,size(incore)
            CALL mpl_recv(incore, KSOURCE=pe, KTAG=itag, KOUNT=nw, &
             & CDSTRING='STORE: Recv data for I/O-PE; table=@'//trim(CLtbl)) 
            if (LLiomsgpasstrace) &
              & write(0,'(i5,a,i5,a,2i12)') &
              & ODBMP_myproc,':STORE: Received from ',pe,', tag,nw=',itag,nw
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
         & (iope_map(j,1) /= iope_map(j+1,1) .OR. &
         & mod(j-global_pool_offset(j), cur_io_grpsize) == 0)) then 
        CALL io_close(io, nwrite, j)
      endif
    enddo STORE_LOOP
!J---Start----
    if(msgsnd.ge.1) then
      CALL mpl_wait(jncore, KREQUEST=JSENDREQ(1:msgsnd),CDSTRING="MSGPASS_OBSDATA Wait")
      msgsnd=0
      msgoff=0
    endif
!J---End----

    CALL io_close(io, nwrite, j2)

    itables = itables + 1
  enddo STORE_TABLE
endif ! if (LL_store)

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
      !-- ipoolno below is LOCAL (not global) poolno with respect to fileblock ioaid(j,jt,IOAID_FBLOCK) in concern
      if (ioaid(j,jt,IOAID_GRPSIZE) > 0) then
        ipoolno = mod(ioaid(j,jt,IOAID_POOLNO)-1,ioaid(j,jt,IOAID_GRPSIZE)) + 1 
      else
        ipoolno = 0
      endif
      if ( LL_mypool(j) .and. ipoolno > 0 .and. &
         & ipoolno == ioaid(j,jt,IOAID_FILENO) ) then

!-- The expected length in bytes can be calculated as follows :
        jmin = max(j,1)
        jmax = min(j+ioaid(j,jt,IOAID_GRPSIZE)-1,size(ioaid,dim=1))
        iexpect_len = SUM(  ioaid(jmin:jmax,jt,IOAID_LENGTH), &
                    & mask=(ioaid(jmin:jmax,jt,IOAID_FILENO) == ipoolno .and. &
                    &       ioaid(jmin:jmax,jt,IOAID_FBLOCK) == ioaid(j,jt,IOAID_FBLOCK)))

        LL_check_len = .TRUE.
        if (iexpect_len > 0) then
          iexpect_len = iexpect_len + sizeof_int   ! Plus length of the MAGIC-word (HC32)
          CALL codb_tablesize(dbname, CLtbl, j, iret)
          if (iret > 0 .and. iret /= iexpect_len) then
             CALL makefilename(dbname, CLtbl, j, filename)
             CALL cma_is_externally_compressed(trim(filename), 'r', is_compressed)
!             write(0,*)'msgpass_obsdata: filename='//trim(filename)//' : is_compressed=',is_compressed
!             write(0,*)'msgpass_obsdata: iret,iexpect_len=',iret,iexpect_len
             LL_check_len = (is_compressed == 0)
          endif
        else
          iret = 0
        endif

        if (LLiotrace .or. LLiomsgpasstrace) then 
          write(0,'(1x,i5,a,2i12,5i7)') &
          & ODBMP_myproc,': tablesize for "'//trim(CLtbl)//'" & poolno=',&
          & iret,ioaid(j,jt,IOAID_LENGTH),j,ioaid(j,jt,IOAID_POOLNO),&
          & ioaid(j,jt,IOAID_FILENO),jtact,ipoolno
        endif

        if (iret == iexpect_len .or. .not.LL_check_len) then
          if (iret > 0) then
            iope_map(j,jtact) = ODBMP_myproc
            data_bytes(jtact) = data_bytes(jtact) + iret
          endif
        else
          write(0,*) ODBMP_myproc,': Expected length disagrees with the actual'
          write(0,'(1x,i5,a,3i12)') ODBMP_myproc,': table, poolno, iret, iexpect_len : "'// &
          &                                   trim(CLtbl)//'"', j, iret, iexpect_len
          CALL ODB_abort('MSGPASS_OBSDATA', &
                        &'Expected length disagrees with the actual', &
                        & iret)
        endif
      endif
    enddo
  enddo LOAD_IOPES

!-- Make iope-information globally available
  call ODBMP_global('MAX', iope_map)

!-- Make data_bytes-information available for PE#1
  CALL ODBMP_global('SUM', data_bytes, LDREPROD=.false., root=1)

!-- Debug output
  if ( (LLiotrace .or. LLiomsgpasstrace) .and. ODBMP_myproc == 1) then 
    jtact = 0
    do jt=1,ntables
      if (.not.LL_include_tbl(jt)) cycle
      if (LL_store .and. .not.LL_include_tbl(jt)) cycle ! do not proceed if store and table is not writable
      jtact = jtact + 1
      CLtbl = cltable(jt)(2:)
      write(0,'(1x,2(a,i5),a,f20.1,a)') &
      & 'I/O-pe map for table "'//trim(CLtbl)//'", pool range=[',j1,',',j2,'], total ',&
      & data_bytes(jtact),' bytes :'
      write(0,'((10(1x,i5)))' ) (iope_map(j,jtact),j=j1,j2)
    enddo
  endif

endif ! if (LL_load)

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
!     if (LL_print .and. ODBMP_myproc == 1) write(0,*) &
!      & '***Warning: LOADing table="'//trim(CLtbl)//'" skipped since empty (or already loaded)' 
      cycle LOAD_TABLE
    endif

    if (LL_print .and. ODBMP_myproc == 1) then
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

    LL_filemask(:) = .FALSE. ! .TRUE. only if file is to be processed at all
    LL_lastpool(:) = .FALSE. ! .TRUE. only if pool is beyond the last to be processed in its file

    j = j1
    jj = j1
    iprev = 0
    FILEMASK_LOOP: do while (j <= j2)
      if (LL_poolmask(j)) then
        LL_filemask(jj) = .TRUE.
        LL_filemask(j) = .TRUE.
        iprev = j ! last pool so far which we care about for this file #jj
      endif
      if (j < j2) then
        !-- detect the change of file: next chunk will be read from different file
        if ( ioaid(j+1,jt,IOAID_FBLOCK) /= ioaid(j,jt,IOAID_FBLOCK) .OR. &
            (ioaid(j+1,jt,IOAID_LENGTH)  > 0 .AND. &
             ioaid(j+1,jt,IOAID_OFFSET) <= ioaid(j,jt,IOAID_OFFSET))) then
          if (iprev > 0) LL_lastpool(iprev+1:j) = .TRUE. ! skip the reading these pools
          iprev = 0
          jj = j + 1
        endif
      endif
      j = j + 1
    enddo FILEMASK_LOOP
    j=min(npools,j)
    if (iprev > 0) LL_lastpool(iprev+1:j) = .TRUE. ! skip the reading these pools

    if ( (LLiotrace .or. LLiomsgpasstrace) .AND. ODBMP_myproc == 1) then
      write(0,*)'LL_filemask='
      write(0,'((32(1x,L1)))') (LL_filemask(j),j=j1,j2)
      write(0,*)'LL_poolmask='
      write(0,'((32(1x,L1)))') (LL_poolmask(j),j=j1,j2)
      write(0,*)'LL_lastpool='
      write(0,'((32(1x,L1)))') (LL_lastpool(j),j=j1,j2)
    endif

    jj = j1
    LOAD_LOOP: do while (jj <= j2)
     if (LL_filemask(jj) .AND. .not.LL_lastpool(jj)) then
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

            if (LL_poolmask(j)) then
              CALL allocate_incore(nw + 1, iret)
              incore(1:NHDR) = ihdr(1:NHDR)
              CALL cma_readb(io, incore(NHDR+1), (nw - NHDR) * sizeof_int, iret) ! readB; raw data xfer
              if (iret /= (nw - NHDR) * sizeof_int) then
                CALL io_error('Unable to read data', iret, (nw - NHDR) * sizeof_int, j)
              endif
            else ! just seek forward [=1] (should work for gzip'ped files, too; don't rewind though!)
              CALL cma_seekb(io, (nw - NHDR) * sizeof_int, 1, iret)
              if (iret /= 0) then
                CALL io_error('Unable to seek past data', iret, (nw - NHDR) * sizeof_int, j)
              endif
              iret = (nw - NHDR) * sizeof_int
            endif
            nread = nread + iret

            if (LL_poolmask(j)) then ! care only about poolmask'ed ones
              if (LL_mypool(j)) then ! Copy-to-myself
                CALL newio_put_incore32(khandle, j, incore(NHDR+1), nbytes, &
                                        nrows, ncols, CLtbl, iret)
                if (iret /= nbytes) then
                  CALL io_error('Unable to [1]put_incore() correct no. of bytes', &
                                iret, nbytes, j)
                endif
              else
                if (LLiomsgpasstrace) &
                  & write(0,'(i5,a,i5,a,2i12)') &
                  & ODBMP_myproc,':LOAD: Sending to ',destPE,', tag,nw=',itag,nw
!J---Start----
!J              if (iwrite_empty == 2) then
!J                CALL mpl_send(incore(1:nw), KDEST=destPE, KTAG=itag, &
!J                   & CDSTRING='LOAD: Send data to data-owner PE; table=@'//trim(CLtbl))
!j              else
!J                CALL mpl_send(incore(1:nw), KDEST=destPE, KTAG=itag, &
!J                   & KMP_TYPE=imp_type, KREQUEST=ISENDREQ, &
!J                   & CDSTRING='LOAD: Send data to data-owner PE; table=@'//trim(CLtbl))
!J              end if
                if(msgoff+nw > njmax .or. msgsnd .eq. MMSGSND) then
                  if(msgsnd > 0 ) then
!                   write(0,*)'msgsnd,MMSGSND',msgsnd,MMSGSND
                    CALL mpl_wait(jncore, KREQUEST=JSENDREQ(1:msgsnd),CDSTRING="MSGPASS_OBSDATA Wait")
                  endif
                  if(nw .gt. njmax) then
                    njmax=nw
                    CALL allocate_jncore(njmax, iret)
                  endif
                  msgsnd=0
                  msgoff=0
                endif
                jncore(msgoff+1:msgoff+nw)=incore(1:nw)
                msgsnd=msgsnd+1
                CALL mpl_send(jncore(msgoff+1:msgoff+nw), KDEST=destPE, KTAG=itag, &
                    & KMP_TYPE=imp_type, KREQUEST=JSENDREQ(msgsnd), &
                    & CDSTRING='LOAD: Send data to data-owner PE; table=@'//trim(CLtbl))
                msgoff=msgoff+nw
!J---End----
                if (LLiomsgpasstrace) &
                  & write(0,'(i5,a,i5,a,2i12)') &
                  & ODBMP_myproc,':LOAD: Sent to ',destPE,', tag,isendreq=',itag,isendreq
!J              if (iwrite_empty /=2 .and. imp_type == JP_NON_BLOCKING_STANDARD) CALL mpl_wait(incore, KREQUEST=ISENDREQ)
                if (LLiomsgpasstrace) &
                  & write(0,'(i5,a,i12)') &
                  & ODBMP_myproc,':LOAD: Wait finished on isendreq=',ISENDREQ
              endif
!            else
!              if (LL_mypool(j) .AND. LLiotrace) &
!                write(0,*) ODBMP_myproc,': Rejecting pool#',j,' due to permanent poolmask'
            endif
            iprev = ioaid(j,jt,IOAID_OFFSET)
          endif ! if (ioaid(j,jt,IOAID_LENGTH) > 0)

          j = j + 1
          jj = j
          if (j > j2) exit IO_LOOP

          if (LL_lastpool(j)) exit IO_LOOP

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

        if (LL_poolmask(j) .AND. nw > 0) then
          CALL allocate_incore(nw + 1, iret)
          if (LLiomsgpasstrace) &
            & write(0,'(i5,a,i5,a,2i12)') &
            & ODBMP_myproc,':LOAD: Receiving from ',pe,', tag,nw=',itag,nw
          if (pe == -1) then ! "ANY"-source : at present KSOURCE-parameter must be left out
            CALL mpl_recv(incore(1:nw), KTAG=itag, KOUNT=iret, &
             & KFROM=pe,   &! Upon return the "pe" contains the actual "from-PE"
             & CDSTRING='LOAD: Recv data from I/O-PE; table=@'//trim(CLtbl)) 
          else
            CALL mpl_recv(incore(1:nw), KSOURCE=pe, KTAG=itag, KOUNT=iret, &
             & CDSTRING='LOAD: Recv data from I/O-PE; table=@'//trim(CLtbl)) 
          endif
          if (LLiomsgpasstrace) &
            & write(0,'(i5,a,i5,a,2i12)') &
            & ODBMP_myproc,':LOAD: Received from ',pe,', tag,iret=',itag,iret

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
!        else if (.not.LL_poolmask(j) .AND. nw > 0) then
!          if (LLiotrace) &
!            write(0,*) ODBMP_myproc,': Rejecting pool#',j,' due to permanent poolmask'
        endif ! if (LL_poolmask(j) .AND. nw > 0) else if ...
      endif ! if (iope_map(jj,jtact) == ODBMP_myproc) then ... else if (LL_mypool(jj)) ...

     endif ! if (LL_filemask(jj)) then ...
     jj = jj + 1
    enddo LOAD_LOOP
!J---Start----
    if(msgsnd > 0 ) then
      CALL mpl_wait(jncore, KREQUEST=JSENDREQ(1:msgsnd),CDSTRING="MSGPASS_OBSDATA Wait")
    endif
    msgsnd=0
    msgoff=0
!J---End----

    CALL io_close(io, nread, j2)

    itables = itables + 1
  enddo LOAD_TABLE
endif ! if (LL_load)

kret = itables ! No. of tables stored/loaded

if (LL_store) then
  if (.not.LL_openmp) CALL comm_iomap(khandle, 2, iret) ! Propagate up to date IOAID's

!-- Remove backup files where created
  jtact = 0
  REMOVE_BACKUPS: do jt=1,ntables
    if (.not.LL_include_tbl(jt)) cycle REMOVE_BACKUPS
    if (.not.LL_write_tbl(jt)) cycle REMOVE_BACKUPS ! do not proceed if table is not writable
    jtact = jtact + 1

!-- Strip off the leading '@'-character
    CLtbl = cltable(jt)(2:)

    if (io_backup_enable /= 0) then
      do j=j1,j2
        if (LL_has_backup(j,jt)) then
          CALL makefilename(dbname, CLtbl, j, filename)
          CALL true_dirname_and_basename(trim(filename), CLdirname, CLbasename)
          CALL codb_remove_file(trim(CLdirname)//'/'//trim(CLbasename)//'.BACKUP', iret)
        endif
      enddo
    endif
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
  sum_datavolume = sum(datavolume(1:ODBMP_nproc))/(1024 * 1024)

  if (present(Pdatavolume)) Pdatavolume = sum_datavolume

  write(0,'(1x,a,i8.8,2x,i6.6,/, &
   &        1x,a,f8.1,a,i5,a,f7.2,a,f8.1,a,i3,a)') &
   & '=== MSGPASS_OBSDATA of db="'//trim(dbname)// &
   & '" for mode='//CLmode//' on table(s)='//cdtables//'   ended on ',imsgpass_date,imsgpass_time,&
   & '=== MSGPASS_OBSDATA : ',sum_datavolume,' MBytes (',&
   & nfiles,' files) in ',waltim(2) - waltim(1),&
   & ' secs (',sum_datavolume/(waltim(2) - waltim(1) + epsilon(waltim(1))),&
   & ' MB/s) (it#',it ,')'
else
  if (present(Pdatavolume)) Pdatavolume = 0
endif

99999 continue

if (allocated(iope_map))           deallocate(iope_map)
if (allocated(LL_has_backup))      deallocate(LL_has_backup)
if (allocated(LL_mypool))          deallocate(LL_mypool)
if (allocated(LL_include_tbl))     deallocate(LL_include_tbl)
if (allocated(LL_write_tbl))     deallocate(LL_write_tbl)
if (allocated(incore))             deallocate(incore)
!J---Start---
if (allocated(jncore))             deallocate(jncore)
!J---End---
if (allocated(istat))              deallocate(istat)
if (allocated(data_bytes))         deallocate(data_bytes)
if (allocated(cltable))            deallocate(cltable)
if (allocated(LL_poolmask))        deallocate(LL_poolmask)
if (allocated(LL_filemask))        deallocate(LL_filemask)
if (allocated(LL_lastpool))        deallocate(LL_lastpool)
if (allocated(global_pool_offset)) deallocate(global_pool_offset)

nullify(ioaid)
if (ODBMP_myproc == 1) write(0,*)'=== MSGPASS_OBSDATA : End'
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

!J---Start----
SUBROUTINE allocate_jncore(kw, kretcode)
implicit none
INTEGER(KIND=JPIM), intent(in)  :: kw
INTEGER(KIND=JPIM), intent(out) :: kretcode
INTEGER(KIND=JPIM) :: isize
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('ALLOCATE_JNCORE',0,ZHOOK_HANDLE)
isize = 0
if (allocated(jncore)) isize = size(jncore)
if (isize == 0 .OR. isize < kw) then
  if (allocated(jncore)) deallocate(jncore)
  allocate(jncore(kw))
  isize = size(jncore)
endif
kretcode = isize
IF (LHOOK) CALL DR_HOOK('ALLOCATE_JNCORE',1,ZHOOK_HANDLE)
END SUBROUTINE allocate_jncore
!J---End----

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
  if (mod(jm-global_pool_offset(jm),kgrpsize) == 1 .OR.  &! groupsize limit exceeded
     & rsum > rfsize) then         ! total filesize reached threshold 
    pe = jm
    rsum = istat(ISTAT_NBYTES,jm,jtact)
  endif
  iope_map(jm,1) = pe  ! ... actually the poolno, where the I/O starts / switches over ;
                       ! before use the iope_map(jm,1) is converted to iope via fastphysproc()
enddo
IF (LHOOK) CALL DR_HOOK('MAKE_IOPES',1,ZHOOK_HANDLE)
END SUBROUTINE make_iopes

SUBROUTINE make_iopesj(kfilesize, kgrpsize)
implicit none
INTEGER(KIND=JPIM), intent(in) :: kfilesize  ! suggested max filesize ; in megabytes
INTEGER(KIND=JPIM), intent(in) :: kgrpsize   ! max. no. of consecutive PEs' data, that
                                    ! can be concatenated into one file
INTEGER(KIND=JPIM) :: pe, jm
REAL(KIND=JPRB) :: rfsize, rsum
REAL(KIND=JPRB) :: ZHOOK_HANDLE
integer(kind=jpim), save  :: istart = 0
!-- threshold filesize in bytes
IF (LHOOK) CALL DR_HOOK('MAKE_IOPES',0,ZHOOK_HANDLE)
rfsize = kfilesize
rfsize = rfsize * (1024 * 1024)
iope_map(:,1) = 0
istart = mod(istart,kgrpsize)
pe = j1+istart
istart=istart+1
rsum = 0.0_JPRB
do jm=j1,j2
  rsum = rsum + istat(ISTAT_NBYTES,jm,jtact)
  if (mod(jm-global_pool_offset(jm),kgrpsize) == 1 .OR.  &! groupsize limit exceeded
     & rsum > rfsize) then         ! total filesize reached threshold 
    pe = pe+1
    rsum = istat(ISTAT_NBYTES,jm,jtact)
  endif
  iope_map(jm,1) = pe  ! ... actually the poolno, where the I/O starts / switches over ;
                       ! before use the iope_map(jm,1) is converted to iope via fastphysproc()
enddo
IF (LHOOK) CALL DR_HOOK('MAKE_IOPES',1,ZHOOK_HANDLE)
END SUBROUTINE make_iopesj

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
    if (LLiotrace) write(0,*) ODBMP_myproc,': kpool, kgrpsize=',kpool, kgrpsize
    CALL cma_open(kio, trim(filename), "r", iret)
    kupdval = 0
    if (iret /= 1) CALL io_error('Unable to open file for reading', iret, 1, kpool)
    CALL cma_readi(kio, icat, 1, iret) ! readI; prepare for be2le conversion
    if (iret /= 1) CALL io_error('Unable to read file-format entry', iret, 1, kpool)
    if (icat /= hc32(0) .and. icat /= hc32(1)) then
      CALL io_error('Invalid file format', icat, hc32(0), kpool, hc32)
    else if (icat == hc32(1)) then ! Apparently streams byteswapping need to be reversed
      CALL cma_set_byteswap(kio, 1, iret)
      iret = 1 
    endif
    kupdval = kupdval + iret * sizeof_int
  else
    if (LLiotrace) write(0,*) ODBMP_myproc,': Opening file="'//trim(filename)//'" for writing'
    nfileno = mod(kpool-1-global_pool_offset(kpool), kgrpsize) + 1 ! Probably a bug here (fix asap)
!-- The most likely version ?
!   nfileno = mod(kpool-1-global_pool_offset(kpool), kgrpsize) + kpool ???
    if (LLiotrace) write(0,'(i5,a,4i12)') &
         & ODBMP_myproc,': nfileno, kpool, kgrpsize, global_pool_offset(kpool)=',&
         &                 nfileno, kpool, kgrpsize, global_pool_offset(kpool)
    CALL cma_open(kio, trim(filename), "w", iret)
    kupdval = 0
    CALL cma_writei(kio, hc32(0), 1, iret) ! writeI; prepare for be2le conversion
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
    write(0,'(i5,a,i12,a,i10)') &
     & ODBMP_myproc,': Closing file="'//trim(filename)//'" at position ',&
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

