MODULE odbio_msgpass
! A module used by both msgpass_loaddata and msgpass_storedata 

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE odb_module
USE MPL_MODULE

implicit none

SAVE
PUBLIC
INTEGER(KIND=JPIM), parameter   :: nstat = 4
INTEGER(KIND=JPIM), parameter   :: ISTAT_NBYTES  = 1
INTEGER(KIND=JPIM), parameter   :: ISTAT_NROWS   = 2
INTEGER(KIND=JPIM), parameter   :: ISTAT_NCOLS   = 3
INTEGER(KIND=JPIM), parameter   :: ISTAT_UPDATED = 4

INTEGER(KIND=JPIM), parameter   :: sizeof_int = ODB_SIZEOF_INT

CONTAINS

SUBROUTINE io_error(cdmsg, krc, kexpected, kpoolno, filename, kdata)
implicit none
character(len=*), intent(in)            :: cdmsg
INTEGER(KIND=JPIM), intent(in)          :: krc, kexpected, kpoolno
INTEGER(KIND=JPIM), intent(in),optional :: kdata(:)
INTEGER(KIND=JPIM)                      :: isize, ilen
character(len=4096)                     :: filename
REAL(KIND=JPRB)                         :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('IO_ERROR',0,ZHOOK_HANDLE)
write(0,*) ODBMP_myproc,': '//cdmsg
ilen = len_trim(filename)
if (ilen > 0) write(0,*) ODBMP_myproc,': filename="'//filename(1:ilen)//'"'
write(0,*) ODBMP_myproc,': krc, kexpected, kpoolno=',krc, kexpected, kpoolno
if (present(kdata)) then
  isize = size(kdata)
  if (isize > 0) then
    write(0,*) ODBMP_myproc,': kdata(1:',isize,')=',kdata(:)
  endif
endif
CALL ODB_abort('ODBIO_MSGPASS(io_error)', cdmsg, krc)
IF (LHOOK) CALL DR_HOOK('IO_ERROR',1,ZHOOK_HANDLE)
END SUBROUTINE io_error

SUBROUTINE allocate_incore(incore, kw, kretcode)
implicit none
INTEGER(KIND=JPIM), intent(in)               :: kw
INTEGER(KIND=JPIM), intent(out)              :: kretcode
! Can't have INTENT on NEC for POINTER
! INTEGER(KIND=JPIM), pointer, intent(out)     :: incore(:)
INTEGER(KIND=JPIM), pointer     :: incore(:)

INTEGER(KIND=JPIM)                           :: isize
REAL(KIND=JPRB)                              :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('ALLOCATE_INCORE',0,ZHOOK_HANDLE)
isize = 0
if (associated(incore)) isize = size(incore)
if (isize == 0 .OR. isize < kw) then
  if (associated(incore)) deallocate(incore)
  allocate(incore(kw))
  isize = size(incore)
endif
kretcode = isize
IF (LHOOK) CALL DR_HOOK('ALLOCATE_INCORE',1,ZHOOK_HANDLE)
END SUBROUTINE allocate_incore

!J---Start----
SUBROUTINE allocate_jncore(jncore, kw, kretcode)
implicit none
INTEGER(KIND=JPIM), intent(in)               :: kw
INTEGER(KIND=JPIM), intent(out)              :: kretcode
! Can't have INTENT on NEC for POINTER
! INTEGER(KIND=JPIM), pointer, intent(out) :: jncore(:)
INTEGER(KIND=JPIM), pointer :: jncore(:)

INTEGER(KIND=JPIM)                           :: isize
REAL(KIND=JPRB)                              :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('ALLOCATE_JNCORE',0,ZHOOK_HANDLE)
isize = 0
if (associated(jncore)) isize = size(jncore)
if (isize == 0 .OR. isize < kw) then
  if (associated(jncore)) deallocate(jncore)
  allocate(jncore(kw))
  isize = size(jncore)
endif
kretcode = isize
IF (LHOOK) CALL DR_HOOK('ALLOCATE_JNCORE',1,ZHOOK_HANDLE)
END SUBROUTINE allocate_jncore
!J---End----

SUBROUTINE make_iopes(iope_map, kjtact, kfilesize, kgrpsize, knpools, &
                      global_pool_offset, istat)
implicit none
INTEGER(KIND=JPIM), intent(in) :: kfilesize  ! suggested max filesize ; in megabytes
INTEGER(KIND=JPIM), intent(in) :: kgrpsize   ! max. no. of consecutive PEs' data, that
                                             ! can be concatenated into one file
INTEGER(KIND=JPIM), intent(in) :: knpools    ! no. of pools
INTEGER(KIND=JPIM), intent(in) :: kjtact      
INTEGER(KIND=JPIM), intent(out):: iope_map(:,:)
INTEGER(KIND=JPIM), intent(in) :: istat(:,:,:) ! nstat x npools x nactive_tables
INTEGER(KIND=JPIM), intent(in) :: global_pool_offset(:)
INTEGER(KIND=JPIM)             :: pe, jm
REAL(KIND=JPRB)                :: rfsize, rsum
REAL(KIND=JPRB)                :: ZHOOK_HANDLE
integer(kind=jpim), save       :: istart = 0
!-- threshold filesize in bytes

IF (LHOOK) CALL DR_HOOK('MAKE_IOPES',0,ZHOOK_HANDLE)
rfsize = kfilesize
rfsize = rfsize * (1024 * 1024)
iope_map(:,1) = 0
istart = mod(istart,kgrpsize)
pe = 1+istart
istart=istart+1
rsum = 0.0_JPRB
do jm=1,knpools
  rsum = rsum + istat(ISTAT_NBYTES,jm,kjtact)
  if (mod(jm-global_pool_offset(jm),kgrpsize) == 1 .OR.  &! groupsize limit exceeded
     & rsum > rfsize) then         ! total filesize reached threshold 
    pe = pe+1
    rsum = istat(ISTAT_NBYTES,jm,kjtact)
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

SUBROUTINE io_checkopen(CD_dbname, CD_filename, CLtbl, kio, kpool, kupdval, &
                        kgrpsize, LDread, LLiotrace, hc32, global_pool_offset, &
                        kfileno, kret)
implicit none
character(len=*), intent(in)      :: CD_dbname, CLtbl
character(len=*), intent(out)     :: CD_filename
INTEGER(KIND=JPIM), intent(inout) :: kio, kupdval
INTEGER(KIND=JPIM), intent(out)   :: kfileno, kret
INTEGER(KIND=JPIM), intent(in)    :: kpool, kgrpsize
INTEGER(KIND=JPIM), intent(in)    :: global_pool_offset(:)
logical, intent(in)               :: LDread, LLiotrace
character(len=maxvarlen)          :: CLpool
INTEGER(KIND=JPIM)                :: icat
INTEGER(KIND=JPIM), intent(in)    :: hc32(0:1)  ! "HC32" & its reverse/byteswap 

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('IO_CHECKOPEN',0,ZHOOK_HANDLE)
if (kio == -1) then
  CALL makefilename(CD_dbname, CLtbl, kpool, CD_filename)
  if (LDread) then
    if (LLiotrace) write(0,*) ODBMP_myproc,': Opening file="'//trim(CD_filename)//'" for reading'
    if (LLiotrace) write(0,*) ODBMP_myproc,': kpool, kgrpsize=',kpool, kgrpsize
    CALL cma_open(kio, trim(CD_filename), "r", kret)
    kupdval = 0
    if (kret /= 1) CALL io_error('Unable to open file for reading', kret, 1, kpool, CD_filename)
    CALL cma_readi(kio, icat, 1, kret) ! readI; prepare for be2le conversion
    if (kret /= 1) CALL io_error('Unable to read file-format entry', kret, 1, kpool, CD_filename)
    if (icat /= hc32(0) .and. icat /= hc32(1)) then
      CALL io_error('Invalid file format', icat, hc32(0), kpool, CD_filename, hc32)
    else if (icat == hc32(1)) then ! Apparently streams byteswapping need to be reversed
      CALL cma_set_byteswap(kio, 1, kret)
      kret = 1 
    endif
    kupdval = kupdval + kret * sizeof_int
  else
    if (LLiotrace) write(0,*) ODBMP_myproc,': Opening file="'//trim(CD_filename)//'" for writing'
    kfileno = mod(kpool-1-global_pool_offset(kpool), kgrpsize) + 1 ! Probably a bug here (fix asap)
!-- The most likely version ?
!   kfileno = mod(kpool-1-global_pool_offset(kpool), kgrpsize) + kpool ???
    if (LLiotrace) write(0,'(i5,a,4i12)') &
         & ODBMP_myproc,': kfileno, kpool, kgrpsize, global_pool_offset(kpool)=',&
         &                 kfileno, kpool, kgrpsize, global_pool_offset(kpool)
    CALL cma_open(kio, trim(CD_filename), "w", kret)
    kupdval = 0
    CALL cma_writei(kio, hc32(0), 1, kret) ! writeI; prepare for be2le conversion
    if (kret /= 1) CALL io_error('Unable to write file-format entry', kret, 1, kpool, CD_filename)
    kupdval = kupdval + kret * sizeof_int
  endif
endif
IF (LHOOK) CALL DR_HOOK('IO_CHECKOPEN',1,ZHOOK_HANDLE)
END SUBROUTINE io_checkopen

SUBROUTINE io_close(CD_filename, kio, kupdval, kpool, knfiles, datavolume, LLiotrace, kret)
implicit none
character(len=*), intent(in)      :: CD_filename
INTEGER(KIND=JPIM), intent(inout) :: kio, kupdval, knfiles
INTEGER(KIND=JPIM), intent(out)   :: kret
INTEGER(KIND=JPIM), intent(in)    :: kpool
REAL(KIND=JPRB), intent(inout)    :: datavolume(0:ODBMP_nproc)
logical, intent(in)               :: LLiotrace

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('IO_CLOSE',0,ZHOOK_HANDLE)
if (kio /= -1) then
  datavolume(ODBMP_myproc) = datavolume(ODBMP_myproc) + kupdval
  knfiles = knfiles + 1
  if (LLiotrace) then
    write(0,'(i5,a,i12,a,i10)') &
     & ODBMP_myproc,': Closing file="'//trim(CD_filename)//'" at position ',&
     & kupdval,' bytes @ pool#',kpool 
  endif
  CALL cma_close(kio, kret)
  kio = -1
  kupdval = 0
  CALL codb_strblank(CD_filename)
endif
IF (LHOOK) CALL DR_HOOK('IO_CLOSE',1,ZHOOK_HANDLE)
END SUBROUTINE io_close
      
END MODULE odbio_msgpass

