PROGRAM to_prescreen

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE str, only : toupper, sadjustl, sadjustr
USE yomdb
USE odb, only : ODB_init, ODB_end
USE odb, only : ODB_distribute
USE odbshared, only : ODB_sizeof_int
USE odbmp, only : ODBMP_sync

implicit none

INTEGER(KIND=JPIM), parameter :: root = 1

INTEGER(KIND=JPIM) :: rc, npools, io, iobufr
INTEGER(KIND=JPIM) :: poolno, ihandle, nfiles
INTEGER(KIND=JPIM) :: nmsgs, lenbufr_max, lenbufr_actual
INTEGER(KIND=JPIM) :: filesize, myproc, nproc, pid
INTEGER(KIND=JPIM) :: jf, jmsgs

INTEGER(KIND=JPIM), allocatable :: bufr(:)
INTEGER(KIND=JPIM), allocatable :: bufrlen(:)

TYPE :: bufrmsgs_t
   INTEGER(KIND=JPIM) :: nmsgs, lenbufr
   INTEGER(KIND=JPIM), POINTER :: bufr(:)
   INTEGER(KIND=JPIM), POINTER :: bufrlen(:)
   INTEGER(KIND=JPIM), POINTER :: bufrptr(:)
   INTEGER(KIND=JPIM), POINTER :: msgno(:)
END TYPE bufrmsgs_t

TYPE(bufrmsgs_t), allocatable :: lcmsgs(:)

INTEGER(KIND=JPIM) :: iargc, numargs, iret, jmsg, mynmsgs
INTEGER(KIND=JPIM) :: idest, mylenbufr, iptr_in, iptr_out, icount
character(len=256) env
character(len=256) :: dbname = 'PRESCREEN'

INTEGER(KIND=JPIM) :: info(32)
character(len=256), allocatable :: bufrfile(:)
character(len=20) :: status = 'NEW'

INTEGER(KIND=JPIM), external :: getactivedb

rc = ODB_init(myproc, nproc, pid)

io = 0

!**   Get number of args in the command line

!     Usage: to_prescreen bufrfile

numargs = 0
if (myproc == root) then
  numargs = iargc()
  if (numargs >= 1) then
    allocate(bufrfile(numargs))
    do jf=1,numargs
      CALL getarg(jf, bufrfile(jf))
      bufrfile(jf) = trim(sadjustl(bufrfile(jf)))
    enddo
  else
    CALL abortdb(&
     &'MAIN(to_prescreen)',&
     &'Usage: to_prescreen bufrfile(s)',&
     &numargs)
  endif
endif

write(0,*) myproc, nproc, pid !, '.. sleeping ...'
!==call sleep(120)

nfiles = numargs
rc = ODB_distribute(nfiles)
if (rc /= 1) then
  CALL abortdb('MAIN','Cannot distribute nfiles',rc)
endif

write(0,*) myproc, nproc, pid, nfiles

!**   Open ODB-database

!call getenv('PWD', env)
!call putenv('ODB_SRCPATH_'//trim(dbname)//'='//trim(env))
!call putenv('ODB_DATAPATH_'//trim(dbname)//'='//trim(env))

dbname = 'PRESCREEN'
status = 'new'
npools = nproc

info(1) = npools
CALL opendb(dbname, status, info, size(info))
npools = info(1)

ihandle = getactivedb()

!-- Get some environment variables

L_swapout = .TRUE.
!==L_swapout = .FALSE.   ! Since we have to refer to hdr-again
call getenv('TO_PRESCREEN_SWAPOUT',env)
if (env /= ' ') L_swapout = (trim(env) == '1')

call getenv('TO_PRESCREEN_DEBUG', env)
L_debug = (trim(env) == '1')


!-- Initialize OBSPROC

CALL obsproc_init(0)

!**   Read BUFR-data into the memory and distribute data to other PEs
!     I/O is performed by PE#1 only

allocate(lcmsgs(nfiles))

do jf=1,nfiles
!  write(0,*) '*** ',myproc,jf,' ***'
  if (myproc == root) then
    write(io,*)'Opening BUFR-file #',jf,' of ',nfiles,' : "'//trim(bufrfile(jf))//'" ...'

    CALL OLDBUFR_open(iobufr, trim(bufrfile(jf)), 'rB', info, size(info), rc)
    !      write(io,*)'OLDBUFR_open: rc=',rc
    if (rc < 0) then
      CALL abortdb('OLDBUFR_open',&
         &'Unable to open BUFR-file "'//trim(bufrfile(jf))//'"',rc)
    endif

    filesize = info(1)
    write(io,*)'filesize=',filesize,' bytes'

    CALL util_numprod(iobufr, 'BUFR', rc)
    write(io,*)'util_numprod: rc=',rc
    if (rc < 0) then
      CALL abortdb('util_numprod',&
         &'Unable to calculate no. of BUFR-products',rc)
    endif
    nmsgs = rc
  endif

  rc = ODB_distribute(nmsgs)
  if (rc /= 1) then
    CALL abortdb('MAIN','Cannot distribute nmsgs',jf)
  endif
  allocate(bufrlen(nmsgs))

  if (myproc == root) then
    lenbufr_max = filesize/ODB_sizeof_int + nmsgs + 1 ! Upper bound of BUFR-array length
    allocate(bufr(lenbufr_max))

    bufrlen(:) = 0
    CALL OLDBUFR_read(iobufr, bufr(1), lenbufr_max, bufrlen(1), nmsgs, -1, rc)
    !      write(io,*)'OLDBUFR_read: rc=',rc,', lenbufr_max=',lenbufr_max
    if (rc < 0) then
      CALL abortdb('OLDBUFR_read','Unable to read BUFR-data',rc)
    endif

    CALL OLDBUFR_close(iobufr, rc)
    !      write(io,*)'OLDBUFR_close: rc=',rc
    if (rc < 0) then
      CALL abortdb('OLDBUFR_close','Unable to close BUFR-file',rc)
    endif

    lenbufr_actual = sum(bufrlen(1:nmsgs))
    write(io,*)'lenbufr_max    =',lenbufr_max
    write(io,*)'lenbufr_actual =',lenbufr_actual
  endif

  rc = ODB_distribute(bufrlen, 0)
  if (rc /= size(bufrlen)) then
    CALL abortdb('MAIN','Cannot send/receive BUFRLENs',jf)
  endif

!=== Distribute messages in a round-robin fashion

  mylenbufr = 0
  mynmsgs = 0
  do jmsg=1,nmsgs
    idest = mod(jmsg-1,nproc) + 1
    if (idest == myproc) then
      mynmsgs = mynmsgs + 1
      mylenbufr = mylenbufr + bufrlen(jmsg)
    endif
  enddo

  lcmsgs(jf)%nmsgs   = mynmsgs
  lcmsgs(jf)%lenbufr = mylenbufr
  allocate(lcmsgs(jf)%bufr(mylenbufr))
  allocate(lcmsgs(jf)%bufrlen(mynmsgs))
  allocate(lcmsgs(jf)%bufrptr(mynmsgs))
  allocate(lcmsgs(jf)%msgno(mynmsgs))

  icount = 0
  iptr_in  = 0
  iptr_out = 0

  write(0,*) myproc,jf,': >> mynmsgs,     icount=', mynmsgs, icount
  write(0,*) myproc,jf,': >> mylenbufr, iptr_out=', mylenbufr, iptr_out

  do jmsg=1,nmsgs
    idest = mod(jmsg-1,nproc) + 1
    if (myproc == root) then
!== PE#1
      if (idest == myproc) then
         lcmsgs(jf)%bufr(iptr_out+1:iptr_out+bufrlen(jmsg)) = &
                    bufr(iptr_in +1:iptr_in +bufrlen(jmsg))
         icount = icount + 1
         lcmsgs(jf)%bufrlen(icount) = bufrlen(jmsg)
         lcmsgs(jf)%bufrptr(icount) = iptr_out
         lcmsgs(jf)%msgno(icount) = jmsg
         iptr_out = iptr_out + bufrlen(jmsg)
      else
         rc = ODB_distribute(bufr(iptr_in+1:iptr_in+bufrlen(jmsg)), idest)
         if (rc /= bufrlen(jmsg)) then
           CALL abortdb('MAIN','Cannot send BUFR-msg',jmsg*10000 + jf*100 + idest)
         endif
      endif
      iptr_in = iptr_in + bufrlen(jmsg)
    else 
!== PE# > 1
      if (idest == myproc) then
        rc = ODB_distribute(lcmsgs(jf)%bufr(iptr_out+1:iptr_out+bufrlen(jmsg)), -root)
        if (rc /= bufrlen(jmsg)) then
          CALL abortdb('MAIN','Cannot receive BUFR-msg',jmsg*10000 + jf*100 + idest)
        endif
        icount = icount + 1
        lcmsgs(jf)%bufrlen(icount) = bufrlen(jmsg)
        lcmsgs(jf)%bufrptr(icount) = iptr_out
        lcmsgs(jf)%msgno(icount) = jmsg
        iptr_out = iptr_out + bufrlen(jmsg)
      endif
    endif
  enddo

  write(0,*) myproc,jf,': << mynmsgs, icount=', mynmsgs, icount
  write(0,*) myproc,jf,': << mylenbufr, iptr_out=', mylenbufr, iptr_out

  if (myproc == root) deallocate(bufr)
  deallocate(bufrlen)

!  write(0,*) myproc,jf,': >> Sync(IN)'
  CALL ODBMP_sync()
!  write(0,*) myproc,jf,': << Sync(OUT)'
enddo


!** Crack local BUFR-msgs and put them to PRESCREEN database

poolno = myproc
CALL bufr2prescreen(poolno,lcmsgs,size(lcmsgs))

!..   Finish up

CALL closedb(.TRUE.)

!**   Finish up

9999 continue
iret = ODB_end()

END PROGRAM to_prescreen
