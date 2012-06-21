PROGRAM to_preodb

#include "tsmbkind.h"

USE str, only : toupper, sadjustl, sadjustr
USE yomdb, only    : MDIDB, L_swapout, L_debug, JP_MAXDESC
USE yomcmddr
USE yomcma
USE yomglp, only : NANDAT, NANTIM
USE odbutil, only : ODB_analysis_datetime

implicit none

INTEGER_M, parameter :: sizeof_int = 4

INTEGER_M :: rc, npools, io, iobufr
INTEGER_M :: poolno, lenrobsar, lenddrs, ihandle
INTEGER_M :: nmsgs, lenbufr_max, lenbufr_actual
INTEGER_M :: filesize

INTEGER_M, allocatable :: bufr(:)
INTEGER_M, allocatable :: bufrlen(:)
REAL_B, allocatable :: ddrs(:), robsar(:)

INTEGER_M :: iargc, numargs
character(len=20) cversion, cacl
character(len=256) env
character(len=256) :: dbname = 'PREODB'
character(len=jp_maxdesc * 8)  fulldesc

! Access Control List -bits (up to 32)
!   0 = no restrictions applied
!   <bitpattern>: where bit==1 then restrict
INTEGER_M :: version, acl

INTEGER_M :: info(32)
character(len=256) cmafile
character(len=256) bufrfile
character(len=20) status

character(len=8) source, bywhom

INTEGER_M, external :: getactivedb

io = 0

!**   Get number of args in the command line

!     Usage: to_preodb cmafile bufrfile DB_open_status "full description"


numargs = iargc()
if (numargs == 4) then
  CALL getarg(1, cmafile)
  cmafile = trim(sadjustl(cmafile))

  CALL getarg(2, bufrfile)
  bufrfile = trim(sadjustl(bufrfile))

  CALL getarg(3, status)
  status = trim(sadjustl(status))

  CALL getarg(4, fulldesc)
  fulldesc = trim(sadjustl(fulldesc))
  CALL toupper(fulldesc)
else
  CALL abortdb(&
   &'MAIN(to_preodb)',&
   &'Usage: to_preodb cmafile bufrfile DB_open_status "full description"',&
   &numargs)
endif


!**   Open ODB-database : can be new or existing one; thus status UNKNOWN

!call getenv('PWD', env)
!call putenv('ODB_SRCPATH_'//trim(dbname)//'='//trim(env))
!call putenv('ODB_DATAPATH_'//trim(dbname)//'='//trim(env))

npools = 1
info(1) = npools

CALL opendb(dbname, status, info, size(info))

npools = info(1)

if (npools > 1) then
  CALL abortdb(&
   &'MAIN(to_preodb)',&
   &'Program is designed to run on a single pool only',&
   &npools)
endif

ihandle = getactivedb()

!-- Get some environment variables

CALL getenv('PRIMESRC', source)
!--CALL toupper(source)
source = trim(sadjustl(source))
source = sadjustr(source)
if (source == ' ') then
  CALL abortdb('MAIN(to_preodb)', 'The primary source (PRIMESRC) not defined',-1)
endif

CALL getenv('LOGNAME', bywhom)
if (bywhom == ' ') CALL getenv('USER', bywhom)
if (bywhom == ' ') bywhom = ' UNKNOWN'
bywhom = trim(sadjustl(bywhom))
bywhom = sadjustr(bywhom)

CALL getenv('VERSION', cversion)
version = 1
if (cversion /= ' ') then
  read(cversion,*,end=991,err=991) version
 991  continue
  version = max(1,version)
endif

CALL getenv('ACL', cacl)
acl = 0
if (cacl /= ' ') then
  read(cacl,*,end=992,err=992) acl
 992  continue
endif

write(io,*) 'STATUS  ="'//trim(status)//'"'
write(io,*) 'FULLDESC="'//trim(fulldesc)//'"'
write(io,*) 'PRIMESRC="'//trim(source)//'"'
write(io,*) 'VERSION =',version
write(io,*) 'ACL     =',acl
write(io,*) 'BY WHOM ="'//trim(bywhom)//'"'

L_swapout = .TRUE.
call getenv('TO_PREODB_SWAPOUT',env)
if (env /= ' ') L_swapout = (trim(env) == '1')

call getenv('TO_PREODB_DEBUG', env)
L_debug = (trim(env) == '1')


!-- Initialize OBSPROC

CALL obsproc_init(0, .TRUE.)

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

NANDAT = ddrs(NCD1OD)
NANTIM = ddrs(NCD1OT)
if (L_debug) then
  write(io,'(1x,a,i8.8,2x,i6.6)')&
  &'Analysis date/time : ',NANDAT,NANTIM
endif
CALL ODB_analysis_datetime(ihandle, NANDAT, NANTIM)

!..   Perform a quick cross-checking to prevent the same BUFR-file
!     to enter into the DB

CALL preodb_xcheck(ihandle,  NANDAT, NANTIM, nmsgs, source, version, rc)

if (rc /= 0) then
  write(io,*)'*** Warning: This case has already been fed into the database'
  goto 9999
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


!-- Add reports/msgs to PREODB

poolno = 1
CALL cmabufr2preodb(poolno,&
     robsar, lenrobsar, &
     bufr, lenbufr_actual, &
     bufrlen, nmsgs, &
     NANDAT, NANTIM, &
     version, acl, &
     bywhom, source, trim(fulldesc))

deallocate(ddrs)
deallocate(robsar)
deallocate(bufr)
deallocate(bufrlen)

!..   Finish up

CALL closedb(.TRUE.)

!**   Finish up

9999 continue

END PROGRAM to_preodb
