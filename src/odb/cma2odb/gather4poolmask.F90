SUBROUTINE gather4poolmask(LDswapout)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE yomdb
USE odb_module
USE yomnumc, only : NMDI
USE MPL_MODULE, ONLY : MPL_allgatherv

implicit none
INTERFACE
#include "getactivedb.h"
#include "getdb.h"
#include "putdb.h"
#include "getatdb.h"
#include "putatdb.h"
END INTERFACE

logical, INTENT(IN) :: LDswapout

TYPE g4p_t
  ! packed buffer:
  ! Entry#1: No. of data rows (nrows)
  ! Entry#2: Pool number (poolno)
  ! Entries# 2 + 0xnrows + (1..nrows)   : Packed data set#1: obstype + 100 * sensor + 100000 * codetype
  ! Entries# 2 + 1xnrows + (1..nrows)   : Packed data set#2: bufrtype + 1000 * subtype + 1000000 * tslot
  ! Entries# 2 + 2xnrows + (1..nrows)   :        Data set#3: hdr count per set#1 & set#2
  ! Entries# 2 + 3xnrows + (1..nrows)   :        Data set#4: body count per set#1 & set#2
  ! Entries# 2 + 4xnrows + (1..nrows)   :        Data set#5: max bodylen in set#1 & set#2
  ! Entries# 2 + 5xnrows + (1..nrows)   :        Data set#6: satinst (i.e. BUFR/WMO "sensor")
  INTEGER(KIND=JPIM), pointer :: packbuf(:) 
  TYPE(g4p_t), pointer :: next
END TYPE g4p_t

TYPE(g4p_t), pointer :: g4p, new, next

INTEGER(KIND=JPIM), parameter :: ioffset = 1
INTEGER(KIND=JPIM), parameter :: ilength = 2
INTEGER(KIND=JPIM) :: iversion, info(2), iret
INTEGER(KIND=JPIM) :: isensor, iobstype, icodetype, itslot, ibufrtype, isubtype, isatinst
INTEGER(KIND=JPIM) :: locnlist, glbnlist, locrows, glbrows, j, jj, jjj, nrows
INTEGER(KIND=JPIM) :: shared_info(ODBMP_nproc + 2), mkey(8)
REAL(KIND=JPRB) :: zinfo(0)
INTEGER(KIND=JPIM), pointer :: send_buffer(:)
logical :: avoid_copying
INTEGER(KIND=JPIM), allocatable :: recv_buffer(:)
INTEGER(KIND=JPIM) :: send_buflen, recv_buflen
INTEGER(KIND=JPIM) :: recv_count(ODBMP_nproc)
INTEGER(KIND=JPIM), allocatable :: mypools(:), poolno_refcount(:), empty_poolnos(:)
INTEGER(KIND=JPIM) :: ihandle, jpool, nmypools, ipoolno, maxpools, ip, empty_poolnos_len
character(len=8), allocatable :: CLHDR(:)
INTEGER(KIND=JPIM), allocatable :: icache(:,:)
INTEGER(KIND=JPIM), parameter :: def_create_poolmask = 1 ! Changed from don't create=0 to create=1 on 5/3/2003/SS
INTEGER(KIND=JPIM) :: do_create_poolmask
INTEGER(KIND=JPIM), allocatable :: numhdr(:), numbody(:) ! count information about # of hdr's & # of bodies
INTEGER(KIND=JPIM), allocatable :: maxbody(:) ! max bodylen
INTEGER(KIND=JPIM) :: offset, jb, nrows_body, jset
logical :: LL_create_poolmask
logical, allocatable :: LLmask(:)
character(len=64) :: ENVNAME
character(len=256) :: poolmask_file
character(len=64) :: fmt
INTEGER(KIND=JPIM) :: iu(2), iulen, ju

INTEGER(KIND=JPIM), parameter :: nhead = 2
INTEGER(KIND=JPIM), parameter :: nsets = 6
REAL(KIND=JPRB) :: ZHOOK_HANDLE, vmin, vmax, vsum

#include "activedb.h"
#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('GATHER4POOLMASK',0,ZHOOK_HANDLE)
ihandle = getactivedb()

ENVNAME = 'ODB_'//trim(COPENDB(NACTIVEDB))//'_CREATE_POOLMASK'
call util_igetenv(trim(ENVNAME), def_create_poolmask, do_create_poolmask)
LL_create_poolmask = (do_create_poolmask >= 1)

if (.not.LL_create_poolmask) then
  if (ODBMP_myproc == 1) then
    write(0,*)'***GATHER4POOLMASK: Poolmask will NOT created for db='//trim(COPENDB(NACTIVEDB))
    write(0,*)'   To activate creation : export '//trim(ENVNAME)//'=1'
  endif
  IF (LHOOK) CALL DR_HOOK('GATHER4POOLMASK',1,ZHOOK_HANDLE)
  return
endif

ENVNAME = 'ODB_'//trim(COPENDB(NACTIVEDB))//'_POOLMASK_FILE'
call codb_getenv(trim(ENVNAME), poolmask_file)
iulen = 1
iu(iulen) = 0 ! denotes stderr
if (poolmask_file /= ' ') then
  if (ODBMP_myproc == 1) then
    ju = free_iounit() ! from ../module/odbshared.F90
    if (ju > 0) then
      open(ju, file=trim(poolmask_file), status='unknown', err=99)
      rewind(ju)
      write(0,*)'***GATHER4POOLMASK: Poolmask-info for db='//&
           & trim(COPENDB(NACTIVEDB))// &
           & ' will be written to file='//trim(poolmask_file) 
      iulen = iulen + 1
      iu(iulen) = ju
99    continue
    else
      ju = 0 ! denotes (still) stderr
    endif
  endif
endif


!== Pool information

maxpools = db(ihandle)%glbNpools
allocate(poolno_refcount(maxpools))
allocate(empty_poolnos(maxpools))

nmypools = ODB_poolinfo(ihandle)
allocate(mypools(nmypools))
nmypools = ODB_poolinfo(ihandle, mypools)

!== Obtain information and store in a linked list "g4p"

locnlist = 0
locrows = 0
nullify(g4p)

do jpool=1,nmypools
  ipoolno = mypools(jpool)

  iversion = 0
  iret = 0
  CALL getdb('GATHER4POOLMASK', iversion, iret, &
             info, size(info), zinfo, size(zinfo), &
             -1, -1, ipoolno, -1, -1, -1) !-- allocates ROBHDR & ROBODY

  if (iret > 0) then
    nrows = NROWS_ROBHDR
    nrows_body = NROWS_ROBODY

    locnlist = locnlist + 1
    locrows = locrows + nrows

    allocate(new)
    allocate(new%packbuf(nhead + nsets * nrows))
    new%packbuf(:) = -999999

!   #-- The header words

    new%packbuf(1) = nrows
    new%packbuf(2) = ipoolno

!   #-- set#1

    jset = 1    
    offset = nhead + (jset-1)*nrows
    do j=1,nrows
      iobstype = ROBHDR(j, MDBOTP)
      icodetype = ROBHDR(j, MDB_CODETYPE_AT_HDR)
      isensor = ROBHDR(j, MDBSSIA)
      if (isensor < 0 .or. abs(isensor) == abs(NMDI)) isensor = 0
      ROBHDR(j, MDBSSIA) = isensor
      !-- There is space for 2 digits in obstype [00..99]
      !                      4 digits in sensor  [0000..9999]
      !                  ca. 4 digits in codetype [0000..1023]
      new%packbuf(offset+j) = min(99,max(0,iobstype))  + &
                        100 * min(9999,max(0,isensor)) + &
                    1000000 * min(1023,max(0,icodetype))
    enddo

!   #-- set#2

    jset = 2
    offset = nhead + (jset-1)*nrows
    do j=1,nrows
      itslot = ROBHDR(j, MDB_TSLOT_AT_INDEX)
      if (itslot < 0) itslot = 0
      ROBHDR(j, MDB_TSLOT_AT_INDEX) = itslot
      isubtype = ROBHDR(j, MDB_SUBTYPE_AT_HDR)
      ibufrtype = ROBHDR(j, MDB_BUFRTYPE_AT_HDR)
      isatinst = ROBHDR(j, MDB_SATINST_AT_HDR)
      if (isatinst < 0 .or. abs(isatinst) == abs(NMDI)) isatinst = 0
      ROBHDR(j, MDB_SATINST_AT_HDR) = isatinst
      !-- There is space for 3 digits in bufrtype [000..999]
      !                      3 digits in subtype  [000..999]
      !                  ca. 4 digits in tslot    [0000..1023]
      new%packbuf(offset+j) =  min(999,max(0,ibufrtype)) + &
                        1000 * min(999,max(0,isubtype))  + &
                     1000000 * min(1023,max(0,itslot))
    enddo

!   #-- Prepare for sets 3 .. 6

    do jb=1,nrows_body
      itslot = ROBODY(jb, MDB_TSLOT_AT_INDEX)
      if (itslot < 0) itslot = 0
      ROBODY(jb, MDB_TSLOT_AT_INDEX) = itslot
      isensor = ROBODY(jb, MDBSSIA)
      if (isensor < 0 .or. abs(isensor) == abs(NMDI)) isensor = 0
      ROBODY(jb, MDBSSIA) = isensor
      isatinst = ROBODY(jb, MDB_SATINST_AT_HDR)
      if (isatinst < 0 .or. abs(isatinst) == abs(NMDI)) isatinst = 0
      ROBODY(jb, MDB_SATINST_AT_HDR) = isatinst
    enddo

    allocate(numhdr(nrows))
    allocate(numbody(nrows_body))
    allocate(maxbody(nrows_body))

    allocate(LLmask(nrows_body))
    do j=1,nrows
      itslot = ROBHDR(j, MDB_TSLOT_AT_INDEX)
      iobstype = ROBHDR(j, MDBOTP)
      icodetype = ROBHDR(j, MDB_CODETYPE_AT_HDR)
      isensor = ROBHDR(j, MDBSSIA)

      LLmask(1:nrows_body) = &
       (ROBODY(1:nrows_body, MDB_TSLOT_AT_INDEX) == itslot)               .AND. &
       (ROBODY(1:nrows_body, MDBOTP) == iobstype)                         .AND. &
       (ROBODY(1:nrows_body, MDB_CODETYPE_AT_HDR) == icodetype) .AND. &
       (ROBODY(1:nrows_body, MDBSSIA) == isensor)

      isubtype = ROBHDR(j, MDB_SUBTYPE_AT_HDR)
      ibufrtype = ROBHDR(j, MDB_BUFRTYPE_AT_HDR)
      isatinst = ROBHDR(j, MDB_SATINST_AT_HDR)
      LLmask(1:nrows_body) = LLmask(1:nrows_body) .AND. & 
        (ROBODY(1:nrows_body, MDB_SUBTYPE_AT_HDR)  == isubtype) .AND. &
        (ROBODY(1:nrows_body, MDB_BUFRTYPE_AT_HDR) == ibufrtype).AND. &
        (ROBODY(1:nrows_body, MDB_SATINST_AT_HDR) == isatinst)

      numhdr(j)  = count(LLmask(1:nrows_body))
      numbody(j) = sum(ROBODY(1:nrows_body, MLNK_HDR2BODY(2)), &
       & mask=LLmask(1:nrows_body)) 
      if (numbody(j) > 0) then
        maxbody(j) = my_maxval(ROBODY(1:nrows_body, MLNK_HDR2BODY(2)), &
         & mask=LLmask(1:nrows_body)) 
        maxbody(j) = max(0,maxbody(j))
      else
        maxbody(j) = 0
      endif
    enddo
    
    deallocate(LLmask)

!   #-- set#3

    jset = 3
    offset = nhead + (jset-1)*nrows
    do j=1,nrows
      new%packbuf(offset+j) = numhdr(j)
    enddo
    deallocate(numhdr)

!   #-- set#4

    jset = 4
    offset = nhead + (jset-1)*nrows
    do j=1,nrows
      new%packbuf(offset+j) = numbody(j)
    enddo
    deallocate(numbody)

!   #-- set#5

    jset = 5
    offset = nhead + (jset-1)*nrows
    do j=1,nrows
      new%packbuf(offset+j) = maxbody(j)
    enddo
    deallocate(maxbody)

!   #-- set#6

    jset = 6
    offset = nhead + (jset-1)*nrows
    do j=1,nrows
      isatinst = ROBHDR(j, MDB_SATINST_AT_HDR)
      new%packbuf(offset+j) = isatinst
    enddo

    new%next => g4p
    g4p => new
  else
!   write(0,*)'***Warning in GATHER4POOLMASK: Pool#',ipoolno,&
!    & ' on PE#',ODBMP_myproc,' is empty: iret=',iret 
  endif

  CALL putdb('GATHER4POOLMASK', iversion, iret, &
   & info, size(info), zinfo, size(zinfo))  !-- deallocates ROBHDR & ROBODY 

!!  if (LDswapout) then
!!    iret = ODB_swapout(ihandle, '@index', poolno=ipoolno, save=.TRUE.)
!!    iret = ODB_swapout(ihandle, '@hdr', poolno=ipoolno, save=.TRUE.)
!!  endif
enddo

send_buflen = nhead * locnlist + nsets * locrows ! nhead info-words per list; nsets sets per list

shared_info(:) = 0
shared_info(ODBMP_myproc) = send_buflen
shared_info(ODBMP_nproc + 1) = locrows
shared_info(ODBMP_nproc + 2) = locnlist


!-- Fill in send buffer


avoid_copying = (locnlist == 1)

if (avoid_copying) then
  send_buffer => g4p%packbuf
else
  allocate(send_buffer(send_buflen))
  j = 0
  new => g4p
  do while (associated(new))
    nrows = new%packbuf(1)
    ipoolno = new%packbuf(2)
    send_buffer(j+1:j+nhead+nsets*nrows) = new%packbuf(1:nhead+nsets*nrows)
    j = j + nhead + nsets*nrows
    deallocate(new%packbuf) ; nullify(new%packbuf)
    next => new%next
    deallocate(new) ; nullify(new)
    new => next    
  enddo
  nullify(g4p)
endif


! Message passing


CALL ODBMP_global('SUM', shared_info)

glbrows = shared_info(ODBMP_nproc + 1)
glbnlist = shared_info(ODBMP_nproc + 2)

recv_buflen = nhead * glbnlist + nsets * glbrows ! nhead info-words per list; nsets sets per list
recv_count(1:ODBMP_nproc) = shared_info(1:ODBMP_nproc)
allocate(recv_buffer(recv_buflen))

CALL MPL_allgatherv(send_buffer, recv_buffer, recv_count, cdstring='GATHER4POOLMASK')

if (avoid_copying) then
  new => g4p
  deallocate(new%packbuf) ; nullify(new%packbuf)
  deallocate(new) ; nullify(new)
  nullify(g4p)
else
  deallocate(send_buffer)
endif
nullify(send_buffer)


!-- Take data out from recv buffer and pass it to EVERY pool


do jpool=1,nmypools
  ipoolno = mypools(jpool)
  iret = ODB_remove(ihandle, '@poolmask', poolno=ipoolno)
  INFO(1) = glbrows
  INFO(2) = ipoolno
  CALL getatdb('@POOLMASK', -1, info, 2) ! ROBSU is now available

  if (jpool > 1) goto 100 ! Since ROBSU already in icache from jpool == 1

  j = 0
  jj = 0
  do jb=1,glbnlist
    nrows = recv_buffer(j+1)
    ipoolno = recv_buffer(j+2)

!   #-- set#1
    j = j + nhead
    ROBSU(jj+1:jj+nrows, MDB_POOLNO_AT_POOLMASK) = ipoolno
    ROBSU(jj+1:jj+nrows, MDB_OBSTYPE_AT_POOLMASK) = mod(recv_buffer(j+1:j+nrows),100)
    ROBSU(jj+1:jj+nrows, MDB_SENSOR_AT_POOLMASK) = mod(recv_buffer(j+1:j+nrows)/100,10000)
    ROBSU(jj+1:jj+nrows, MDB_CODETYPE_AT_POOLMASK) = recv_buffer(j+1:j+nrows)/1000000

!   #-- set#2
    j = j + nrows
    ROBSU(jj+1:jj+nrows, MDB_TSLOT_AT_POOLMASK) = recv_buffer(j+1:j+nrows)/1000000
    ROBSU(jj+1:jj+nrows, MDB_BUFRTYPE_AT_POOLMASK) = mod(recv_buffer(j+1:j+nrows),1000)
    ROBSU(jj+1:jj+nrows, MDB_SUBTYPE_AT_POOLMASK) = mod(recv_buffer(j+1:j+nrows)/1000,1000)

!   #-- set#3
    j = j + nrows
    ROBSU(jj+1:jj+nrows, MDB_HDR_COUNT_AT_POOLMASK) = recv_buffer(j+1:j+nrows)

!   #-- set#4
    j = j + nrows
    ROBSU(jj+1:jj+nrows, MDB_BODY_COUNT_AT_POOLMASK) = recv_buffer(j+1:j+nrows)

!   #-- set#5
    j = j + nrows
    ROBSU(jj+1:jj+nrows, MDB_MAX_BODYLEN_AT_POOLMASK) = recv_buffer(j+1:j+nrows)

!   #-- set#6
    j = j + nrows
    ROBSU(jj+1:jj+nrows, MDB_SATINST_AT_POOLMASK) = recv_buffer(j+1:j+nrows)

    j = j + nrows
    jj = jj + nrows
  enddo  

  deallocate(recv_buffer)

  mkey(1) = MDB_TSLOT_AT_POOLMASK
  mkey(2) = MDB_OBSTYPE_AT_POOLMASK
  mkey(3) = MDB_CODETYPE_AT_POOLMASK
  mkey(4) = MDB_SENSOR_AT_POOLMASK
  mkey(5) = MDB_SUBTYPE_AT_POOLMASK
  mkey(6) = MDB_BUFRTYPE_AT_POOLMASK
  mkey(7) = MDB_SATINST_AT_POOLMASK
  mkey(8) = MDB_POOLNO_AT_POOLMASK
  jj = 8

  CALL keysort(iret, ROBSU(:, 1:), glbrows, multikey=mkey(1:jj))

  100  continue

  if (jpool == 1) then
    if (nmypools > 1) then
      allocate(icache(size(ROBSU,dim=1),size(ROBSU,dim=2)))
      icache = ROBSU
    endif
  else ! ROBSU is available via copying
    ROBSU = icache
  endif

  ipoolno = mypools(jpool) ! reset
  INFO(1) = glbrows
  INFO(2) = ipoolno

  if (ipoolno == 1) then
    allocate(CLHDR(NCOLS_ROBSU))
    do jjj=1,iulen
      ju = iu(jjj)
      write(ju,*)'=== Summary of observations and global poolmask for db='//&
       & trim(COPENDB(NACTIVEDB))//' ===' 
      CLHDR(MDB_TSLOT_AT_POOLMASK)      = '   TSLOT'
      CLHDR(MDB_OBSTYPE_AT_POOLMASK)    = ' OBSTYPE'
      CLHDR(MDB_CODETYPE_AT_POOLMASK)   = 'CODETYPE'
      CLHDR(MDB_SENSOR_AT_POOLMASK)     = '  SENSOR'
      CLHDR(MDB_SUBTYPE_AT_POOLMASK)    = ' SUBTYPE'
      CLHDR(MDB_BUFRTYPE_AT_POOLMASK)   = 'BUFRTYPE'
      CLHDR(MDB_SATINST_AT_POOLMASK)    = ' SATINST'
      CLHDR(MDB_POOLNO_AT_POOLMASK)     = '  POOLNO'

      CLHDR(MDB_HDR_COUNT_AT_POOLMASK)  = ' HDR-cnt'
      CLHDR(MDB_BODY_COUNT_AT_POOLMASK) = 'BODY-cnt'
      CLHDR(MDB_MAX_BODYLEN_AT_POOLMASK)= '  MMXBDY'
  
      jj = NCOLS_ROBSU
      if (jjj > 1) then ! stderr i.e. iu(1) is suppressed for *all* databases
        write(fmt,'("(",i2,"(5x,a8))")') jj
        write(ju,fmt) CLHDR(1:jj)
        write(fmt,'("(",i2,"(1x,i12))")') jj
        do j=1,glbrows
          write(ju,fmt) int(ROBSU(j, 1:jj))
        enddo
      else
        write(ju,*)'*** Please look at the details from poolmask file='//trim(poolmask_file)
      endif

      poolno_refcount(:) = 0
      do j=1,glbrows
        ip = ROBSU(j,MDB_POOLNO_AT_POOLMASK)
        if (ip >= 1 .and. ip <= maxpools) then
          poolno_refcount(ip) = poolno_refcount(ip) + 1
        endif
      enddo

      empty_poolnos(:) = 0
      j = 0
      do ip=1,maxpools
        if (poolno_refcount(ip) == 0) then
          j = j + 1
          empty_poolnos(j) = ip
        endif
      enddo
      empty_poolnos_len = j

      if (glbrows > 0) then
        vmin=minval(ROBSU(1:glbrows,MDB_POOLNO_AT_POOLMASK))
        vmax=maxval(ROBSU(1:glbrows,MDB_POOLNO_AT_POOLMASK))
        write(ju,'(1x,a,2i10)')'> Min & max pool number referred  :',int(vmin),int(vmax)
      else
        write(ju,'(1x,a,2i10)')'> Min & max pool number referred  :',0,0
      endif

      write(ju,'(1x,a, i10)')'> Max. no. of pools in allocated  :',&
       & maxpools 

      if (empty_poolnos_len > 0) then
        write(ju,'(1x,a, i10)')'> No. of pools without obs. data  :',&
         & empty_poolnos_len 
        write(ju,'(1x,a,10i5,:,/,(1x,10i5))')&
         & '> List of empty pools             :',&
         & empty_poolnos(1:empty_poolnos_len) 
      endif

      if (glbrows > 0) then
        vmin=minval(ROBSU(1:glbrows,MDB_TSLOT_AT_POOLMASK))
        vmax=maxval(ROBSU(1:glbrows,MDB_TSLOT_AT_POOLMASK))
        write(ju,'(1x,a,2i10)')'> Minimum and maximum time slot   :',int(vmin),int(vmax)
      else
        write(ju,'(1x,a,2i10)')'> Minimum and maximum time slot   :',0,0
      endif

      if (glbrows > 0) then
        vmin=minval(ROBSU(1:glbrows,MDB_HDR_COUNT_AT_POOLMASK))
        vmax=maxval(ROBSU(1:glbrows,MDB_HDR_COUNT_AT_POOLMASK))
        write(ju,'(1x,a,2i10)')'> Minimum and maximum hdr-count   :',int(vmin),int(vmax)
      else
        write(ju,'(1x,a,2i10)')'> Minimum and maximum hdr-count   :',0,0
      endif

      if (glbrows > 0) then
        vmin=minval(ROBSU(1:glbrows,MDB_BODY_COUNT_AT_POOLMASK))
        vmax=maxval(ROBSU(1:glbrows,MDB_BODY_COUNT_AT_POOLMASK)) 
        write(ju,'(1x,a,2i10)')'> Minimum and maximum body-count  :',int(vmin),int(vmax)
      else
        write(ju,'(1x,a,2i10)')'> Minimum and maximum body-count  :',0,0
      endif

      vsum=sum(ROBSU(1:glbrows,MDB_HDR_COUNT_AT_POOLMASK))
      write(ju,'(1x,a, i10)')'> Grand total no. of  hdr-entries :',int(vsum)

      vsum=sum(ROBSU(1:glbrows,MDB_BODY_COUNT_AT_POOLMASK))
      write(ju,'(1x,a, i10)')'> Grand total no. of body-entries :',int(vsum)

      if (glbrows > 0) then
        vmax=maxval(ROBSU(1:glbrows,MDB_MAX_BODYLEN_AT_POOLMASK))
        write(ju,'(1x,a, i10)')'> Grand total maximum body-length :',int(vmax)
      else
        write(ju,'(1x,a, i10)')'> Grand total maximum body-length :',0
      endif

      write(ju,*)'=== End of summary of observations and global poolmask ==='
    enddo
    deallocate(CLHDR)
    if (iulen > 1) then
      do jjj=2,iulen
        ju = iu(jjj)
        close(ju)
      enddo
    endif
  endif

  CALL putatdb('@POOLMASK', -1, info, 2) ! Save ROBSU into database

!!  iret = ODB_swapout(ihandle, '@poolmask', poolno=ipoolno, save=.TRUE.)
enddo

if (allocated(icache)) deallocate(icache)
if (allocated(recv_buffer)) deallocate(recv_buffer)


!-- Update LINKLEN in @desc (all pools in one go)


ipoolno = -1
iversion = 1
iret = 0
CALL getdb('UPDATE_DESC', iversion, iret, &
 & info, 0, zinfo, 0, &
 & -1, -1, ipoolno, -1, -1, -1) !-- Get into ROBSU 

ROBSU(1:NROWS_ROBSU,MLNK_DESC2POOLMASK(ioffset)) = 0
ROBSU(1:NROWS_ROBSU,MLNK_DESC2POOLMASK(ilength)) = glbrows

CALL putdb('UPDATE_DESC', iversion, iret, &
 & info, 0, zinfo, 0) 

!!iret = ODB_swapout(ihandle, '@desc', poolno=ipoolno, save=.TRUE.)

deallocate(mypools)
deallocate(poolno_refcount)
deallocate(empty_poolnos)

IF (LHOOK) CALL DR_HOOK('GATHER4POOLMASK',1,ZHOOK_HANDLE)

contains

!-- 14/10/2002 by SS: maxval on IBM RS6K didn't sometimes work with mask-vector and parr-length == 1
FUNCTION my_maxval(parr,mask) RESULT(ival)
REAL(KIND=JPRB), intent(in) :: parr(:)
logical, intent(in)   :: mask(:)
INTEGER(KIND=JPIM) :: ival, jes
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MY_MAXVAL',0,ZHOOK_HANDLE)
ival = 0
ival = -huge(ival)
do jes=1,size(parr)
  if (mask(jes)) then
    if (parr(jes) > ival) ival = parr(jes)
  endif
enddo
IF (LHOOK) CALL DR_HOOK('MY_MAXVAL',1,ZHOOK_HANDLE)
end function my_maxval

END SUBROUTINE gather4poolmask
