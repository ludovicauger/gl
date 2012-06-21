PROGRAM to_bufrbase

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE str, only : toupper, sadjustl, sadjustr
USE yomdb
USE yomcmddr
USE yomcma
USE odb, only : ODB_init, ODB_end

implicit none

INTEGER(KIND=JPIM), parameter :: sizeof_int = 4

INTEGER(KIND=JPIM) :: rc, npools, io, iobufr
INTEGER(KIND=JPIM) :: poolno, lenrobsar, lenddrs, ihandle
INTEGER(KIND=JPIM) :: nmsgs, lenbufr_max, lenbufr_actual
INTEGER(KIND=JPIM) :: filesize, myproc, nproc

INTEGER(KIND=JPIM), allocatable :: bufr(:)
INTEGER(KIND=JPIM), allocatable :: bufrlen(:)
REAL(KIND=JPRB), allocatable :: ddrs(:), robsar(:)

INTEGER(KIND=JPIM) :: iargc, numargs
character(len=256) env
character(len=256) :: dbname = 'BUFRBASE'

INTEGER(KIND=JPIM) :: info(32)
character(len=256) cmafile
character(len=256) bufrfile
character(len=20) :: status = 'NEW'

INTEGER(KIND=JPIM), external :: getactivedb

rc = ODB_init(myproc, nproc)

io = 0

!**   Get number of args in the command line

!     Usage: to_bufrbase cmafile bufrfile


numargs = iargc()
if (numargs == 2) then
  CALL getarg(1, cmafile)
  cmafile = trim(sadjustl(cmafile))

  CALL getarg(2, bufrfile)
  bufrfile = trim(sadjustl(bufrfile))
else
  CALL abortdb(&
   &'MAIN(to_bufrbase)',&
   &'Usage: to_bufrbase cmafile bufrfile',&
   &numargs)
endif


!**   Open ODB-database

!call getenv('PWD', env)
!call putenv('ODB_SRCPATH_'//trim(dbname)//'='//trim(env))
!call putenv('ODB_DATAPATH_'//trim(dbname)//'='//trim(env))

dbname = 'BUFRBASE'
status = 'new'
npools = nproc

CALL opendb(dbname, status, npools)

ihandle = getactivedb()

!-- Get some environment variables

L_swapout = .TRUE.
call getenv('TO_BUFRBASE_SWAPOUT',env)
if (env /= ' ') L_swapout = (trim(env) == '1')

call getenv('TO_BUFRBASE_DEBUG', env)
L_debug = (trim(env) == '1')


!-- Initialize OBSPROC

CALL obsproc_init(0)

!-- Read CMA into memory

lenddrs = NLENCD1 + NLENCD2
allocate(ddrs(lenddrs))

write(io,*)'Opening CMA-file "'//trim(cmafile)//'" ...'

call cma_open(io, trim(cmafile), 'r', rc)
!      write(io,*)'cma_open: rc=',rc
if (rc < 0) then
  CALL abortdb('cma_open',&
   &'Unable to open CMA-file "'//trim(cmafile)//'"',&
   &rc)
endif

call cma_read(io, ddrs, lenddrs, rc)
!      write(io,*)'cma_read(ddrs): rc=',rc
if (rc < 0) then
  CALL abortdb('cma_read',&
   &'Unable to read DDRs from CMA-file "'//trim(cmafile)//'"',&
   &rc)
endif

lenrobsar = ddrs(NCD1AL)
nmsgs = ddrs(NCD1TO)

write(io,*)'lenrobsar, nmsgs=',lenrobsar, nmsgs

allocate(robsar(lenrobsar))

call cma_read(io, robsar, lenrobsar, rc)
!      write(io,*)'cma_read(robsar): rc=',rc
if (rc < 0) then
  CALL abortdb('cma_read',&
   &'Unable to read ROBSAR from CMA-file "'//trim(cmafile)//'"',&
   &rc)
endif

call cma_close(io, rc)
!      write(io,*)'cma_close: rc=',rc
if (rc < 0) then
  CALL abortdb('cma_close',&
   &'Unable to close CMA-file "'//trim(cmafile)//'"',&
   &rc)
endif

!**   Read BUFR-data into the memory

write(io,*)'Opening BUFR-file "'//trim(bufrfile)//'" ...'

CALL OLDBUFR_open(iobufr, trim(bufrfile), 'rB', info, size(info), rc)
!      write(io,*)'OLDBUFR_open: rc=',rc
if (rc < 0) then
  CALL abortdb('OLDBUFR_open',&
   &'Unable to open BUFR-file "'//trim(bufrfile)//'"',&
   &rc)
endif

filesize = info(1)
write(io,*)'filesize=',filesize,' bytes'

CALL util_numprod(iobufr, 'BUFR', rc)
write(io,*)'util_numprod: rc=',rc
if (rc < 0) then
  CALL abortdb('util_numprod',&
   &'Unable to calculate no. of BUFR-products',&
   &rc)
endif
nmsgs = rc

allocate(bufrlen(nmsgs))

lenbufr_max = filesize/sizeof_int + nmsgs + 1 ! Upper bound of BUFR-array length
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


!-- Add reports/msgs to BUFRBASE

poolno = 1
CALL cmabufr2bufrbase(poolno,&
     robsar, lenrobsar, &
     bufr, lenbufr_actual, &
     bufrlen, nmsgs)

deallocate(ddrs)
deallocate(robsar)
deallocate(bufr)
deallocate(bufrlen)

!..   Finish up

CALL closedb(.TRUE.)

!**   Finish up

9999 continue

END PROGRAM to_bufrbase
