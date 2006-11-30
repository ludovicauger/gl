PROGRAM to_preodb

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE str, only : toupper, sadjustl, sadjustr
USE yomdb
USE yomcmddr
USE yomcma
USE yomglp, only : NANDAT, NANTIM
USE odbutil, only : ODB_analysis_datetime

implicit none

INTEGER(KIND=JPIM), parameter :: sizeof_int = 4

INTEGER(KIND=JPIM) :: rc, npools, io, iobufr
INTEGER(KIND=JPIM) :: poolno, lenrobsar, lenddrs, ihandle
INTEGER(KIND=JPIM) :: nmsgs, lenbufr_max, lenbufr_actual
INTEGER(KIND=JPIM) :: filesize

INTEGER(KIND=JPIM), allocatable :: bufr(:)
INTEGER(KIND=JPIM), allocatable :: bufrlen(:)
REAL(KIND=JPRB), allocatable :: ddrs(:), robsar(:)

INTEGER(KIND=JPIM) :: iargc, numargs
character(len=20) cversion, cacl
character(len=256) env
character(len=256) :: dbname = 'PREODB'
character(len=jp_maxdesc * 8)  fulldesc
! Access Control List -bits (up to 32)
!   0 = no restrictions applied
!   <bitpattern>: where bit==1 then restrict
INTEGER(KIND=JPIM) :: version, acl

INTEGER(KIND=JPIM) :: info(32)
character(len=256) cmafile
character(len=256) bufrfile
character(len=20) status

character(len=8) source, bywhom

INTEGER(KIND=JPIM), external :: getactivedb

INTERFACE
#include "opendb.h"
#include "closedb.h"
#include "abortdb.h"
END INTERFACE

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

SUBROUTINE CMABUFR2PREODB(KPOOLNO,&
  POBSAR,KSIZE,&
  KBUFR, KBUFRSIZE,&
  KBUFRLEN, KBUFRMSGS,&
  KANDAT, KANTIM, &
  KVERSION, KACL, &
  CDBYWHOM, CDSOURCE, CDFULLDESC)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMDB
USE YOMVNMB , ONLY : NVNUMB
USE YOMNUMC
USE YOMCMHDR
USE YOMCMBDY
USE YOMCMA
USE YOMCOCTP
USE COMBUFR, ONLY : NPSUP, NPKEY, NPSEC0, NPSEC1, NPSEC2
USE COMSUP, ONLY : NSP002
USE COMSEC1, ONLY : NS1005, NS1006, NS1007
USE COMKEY, ONLY : NKYTYP
USE str, only : sadjustl, sadjustr
USE MPL_MODULE

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN)  :: KPOOLNO, KSIZE, KANDAT, KANTIM
INTEGER(KIND=JPIM), INTENT(IN)  :: KVERSION, KACL
REAL(KIND=JPRB),    INTENT(IN)  :: POBSAR(KSIZE)
INTEGER(KIND=JPIM), INTENT(IN)  :: KBUFRSIZE, KBUFRMSGS
INTEGER(KIND=JPIM), INTENT(IN)  :: KBUFR(KBUFRSIZE), KBUFRLEN(KBUFRMSGS)
CHARACTER(len=*), INTENT(IN) :: CDBYWHOM, CDSOURCE, CDFULLDESC

INTEGER(KIND=JPIM), parameter :: jplatform = 19 ! = 17 on BUFR edition 2

INTEGER(KIND=JPIM) :: ISUP(NPSUP), IKEY(NPKEY),&
             ISEC0(NPSEC0), ISEC1(NPSEC1), ISEC2(NPSEC2)
INTEGER(KIND=JPIM), DIMENSION(KBUFRMSGS) :: IPTR, IPTRBUFR, ILEV
INTEGER(KIND=JPIM), DIMENSION(KBUFRMSGS) :: IOBSTYPE, ICODETYPE
INTEGER(KIND=JPIM), DIMENSION(KBUFRMSGS) :: IRDBTYPE, ISUBTYPE, IBUFRTYPE
INTEGER(KIND=JPIM), DIMENSION(KBUFRMSGS) :: IDATE, ITIME, I2NDSRC
INTEGER(KIND=JPIM) :: I, J, JLEV, JS, ITYPE, IADDR, IOFF, IOFFBUFR
INTEGER(KIND=JPIM) :: IRLEN, IHLEN, IBLEN, IREP, ILEN, IVARNO, IRET
INTEGER(KIND=JPIM) :: IMYPROC, IVERTCO
INTEGER(KIND=JPIM) :: INFO(2), maxlev, numlev, icnt
INTEGER(KIND=JPIM) :: ICMRLN, ICMFHL, ICMRBLN, ICMFBL
INTEGER(KIND=JPIM) :: IHH, IMM, ISS
INTEGER(KIND=JPIM) :: iidate, iitime
REAL(KIND=JPRB), allocatable :: press(:,:)
character(len= 8) cltmp
character(len= 8) cldate
character(len=10) cltime
character(len=JP_MAXDESC*8) clfulldesc
REAL(KIND=JPRB) :: ztmp, zvalue
CHARACTER(LEN=8) :: CLSTATID
INTEGER(KIND=JPIM) :: boxid
REAL(KIND=JPRB) :: zlat, zlon
REAL(KIND=JPRB) :: RAD2DEG, ZARG, ZU, ZV, ZFORCE, ZDIR
LOGICAL :: LL_has_sec2
! RAD2DEG(ZARG) = 57.295779513082323_JPRB * ZARG
  RAD2DEG(ZARG) = RDEGREE * ZARG
boxid(zlat,zlon) = &
  min(180,max(1,nint(90_JPRB-zlat))) * &
  min(360,max(1,nint(zlon+180_JPRB)))

INTERFACE
#include "getatdb.h"
#include "putatdb.h"
#include "abortdb.h"
END INTERFACE

#include "openmp_obs.h"

!-- Prepare --
ICMRLN = NCMRLN
IMYPROC = MPL_MYRANK()
INFO(:) = 0

IREP = 0
IOFF = 0
DO WHILE (IOFF < KSIZE)
  IREP  = IREP + 1
  IRLEN = POBSAR(IOFF+ICMRLN)
  IOFF  = IOFF + IRLEN
ENDDO

IF (IREP /= KBUFRMSGS) THEN
  CALL ABORTDB('CMABUFR2PREODB',&
       'No. of BUFR-messages differs from no. of CMA-reports',&
       KBUFRMSGS-IREP)
ENDIF

IOFFBUFR = 0
DO J=1,KBUFRMSGS
  IPTRBUFR(J) = IOFFBUFR
  IOFFBUFR = IOFFBUFR + KBUFRLEN(J)
ENDDO

!-- Setup ROBSAR pointers --
IOFF = 0
DO J=1,IREP
  IPTR(J) = IOFF
  IRLEN = POBSAR(IOFF+ICMRLN)
  IOFF  = IOFF + IRLEN
ENDDO

!-- Cross-check dates & create IDATE/ITIME-arrays --
DO J=1,IREP
  IOFF = IPTR(J)
  IDATE(J)  = POBSAR(IOFF+NCMDAT)
  ITIME(J)  = POBSAR(IOFF+NCMETM)
ENDDO

!-- the following "60 sec"-test detection is deferred (29-Oct-1999)
!DO J=1,IREP
!  IF (MOD(ITIME(J),100) == 60) THEN
!    ISS = 00
!    IMM = MOD(ITIME(J)/100,100) + 1
!    IHH = ITIME(J)/10000
!    IF (IMM == 60) THEN
!      IMM = 00
!      IHH = IHH + 1
!    ENDIF
!    ITIME(J) = IHH*10000 + IMM*100 + ISS
!  ENDIF
!ENDDO

!-- Handle obscode counts --
DO J=1,IREP
  IOFF = IPTR(J)
  ITYPE = POBSAR(IOFF+NCMOTP)
  IOBSTYPE(J) = ITYPE
  ITYPE = POBSAR(IOFF+NCMOCH)
  ITYPE = IBITS(ITYPE,NCDTBP,NCDTOC)
  ICODETYPE(J) = ITYPE
  ILEV(J) = POBSAR(IOFF+NCMNLV)
ENDDO

!-- Get from BUFR-message: (rdbtype,subtype,bufrtype)
DO J=1,IREP
  IOFFBUFR = IPTRBUFR(J)
  CALL BUS012(KBUFRLEN(J), KBUFR(IOFFBUFR+1),ISUP,ISEC0,ISEC1,ISEC2,iret)
  ibufrtype(J) = ISEC1(NS1006) ! BUFR Table A
  isubtype(J)  = ISEC1(NS1007)
!  if (cdsource == '   coads') then
!    print *, j,',ISEC1(16:18)=',ISEC1(16:18)
!  endif
  I2NDSRC(J)   = IAND(ISEC1(jplatform),255) ! Byte#8: Platform ID for COADS, etc.
  LL_has_sec2 = (IAND(ISEC1(NS1005),128) == 128.and.ISUP(NSP002) > 0)
  if (LL_has_sec2) then
    ikey(:) = 0
    CALL BUUKEY(ISEC1,ISEC2,ikey,ISUP,iret)
    irdbtype(J) = ikey(NKYTYP)
  else
    irdbtype(J) = 0
  endif
ENDDO

!-- Desc --
INFO(1) = 1
INFO(2) = KPOOLNO

CALL GETATDB('@DESC', -1, INFO, 2)

ROBHDR(1,MDB_ANDATE_AT_DESC) = KANDAT
ROBHDR(1,MDB_ANTIME_AT_DESC) = KANTIM

ROBHDR(1,MDB_VERSION_AT_DESC) = KVERSION
ROBHDR(1,MDB_ACL_AT_DESC) = KACL

cltmp = trim(sadjustl(cdsource))
cltmp = sadjustr(cltmp)
ztmp = transfer(cltmp, ztmp)
ROBHDR(1,MDB_SOURCE_AT_DESC) = ztmp

cltmp = trim(sadjustl(cdbywhom))
cltmp = sadjustr(cltmp)
ztmp = transfer(cltmp, ztmp)
ROBHDR(1,MDB_CREABY_AT_DESC) = ztmp
ROBHDR(1,MDB_MODBY_AT_DESC) = ztmp

CALL DATE_AND_TIME(cldate, cltime)
read(cldate,*) iidate
read(cltime(1:6),*) iitime
ROBHDR(1,MDB_CREADATE_AT_DESC) = iidate
ROBHDR(1,MDB_CREATIME_AT_DESC) = iitime
ROBHDR(1,MDB_MODDATE_AT_DESC) = iidate
ROBHDR(1,MDB_MODTIME_AT_DESC) = iitime

ROBHDR(1,MLNK_DESC2HDR(2)) = KBUFRMSGS

clfulldesc = trim(sadjustl(cdfulldesc))
i = 0
do j=1,JP_MAXDESC
  ztmp = transfer(clfulldesc(i+1:i+8), ztmp)
  ROBHDR(1,MDB_FULLDESC_AT_DESC(j)) = ztmp
  i = i + 8
enddo

CALL PUTATDB('@DESC', -1, INFO, 2)

!-- Header: Get STATID --
INFO(1) = IREP
INFO(2) = KPOOLNO
CALL GETATDB('@HDR', -1, INFO, 2)
ILEN = INFO(1)
write(0,*)'No. of HDR-rows upon input : ',ilen
IADDR = 0
DO J=1,IREP
  IOFF = IPTR(J)
  DO JS=1,8
    CLSTATID(JS:JS) = CHAR(INT(POBSAR(IOFF+NCMSID+JS-1)))
  ENDDO
  IADDR = IADDR + 1
  ROBHDR(IADDR,MDBSID)=TRANSFER(CLSTATID,ROBHDR(IADDR,MDBSID))
ENDDO

!-- Header: The rest --
IADDR = 0
DO J=1,IREP
  IOFF = IPTR(J)
  ICMFHL = POBSAR(IOFF + NCMHFLN)
  IADDR = IADDR + 1
  ROBHDR(IADDR,MLNK_HDR2BODY(2)) = ILEV(J)
  ROBHDR(IADDR,MLNK_HDR2BUFR(2)) = KBUFRLEN(J)
  ROBHDR(IADDR,MDBONM) = ILEN + J ! PREODB unique sequence number within 6h window
  ROBHDR(IADDR,MDBOTP) = POBSAR(IOFF+NCMOTP)
  ROBHDR(IADDR,MDBOCH) = POBSAR(IOFF+NCMOCH)
  ROBHDR(IADDR,MDBDAT) = IDATE(J)
  ROBHDR(IADDR,MDBETM) = ITIME(J)
  ROBHDR(IADDR,MDBLAT) = RAD2DEG(POBSAR(IOFF+NCMLAT))
  ROBHDR(IADDR,MDBLON) = RAD2DEG(POBSAR(IOFF+NCMLON))
  ROBHDR(IADDR,MDBALT) = POBSAR(IOFF+NCMALT)
  ROBHDR(IADDR,MDBBOX) = +abs(MDIDB)
  ROBHDR(IADDR,MDB_SUBCLASS_AT_HDR) = I2NDSRC(J)
  ROBHDR(IADDR,MDB_RDBTYPE_AT_HDR) = irdbtype(J)
  ROBHDR(IADDR,MDB_SUBTYPE_AT_HDR) = isubtype(J)
  ROBHDR(IADDR,MDB_BUFRTYPE_AT_HDR) = ibufrtype(J)
ENDDO

!-- Create 1x1-degree grid box id straight away from (lat,lon)
IADDR = 0
DO J=1,IREP
  IADDR = IADDR + 1
  zlat = ROBHDR(IADDR,MDBLAT)
  zlon = ROBHDR(IADDR,MDBLON)
  ROBHDR(IADDR,MDBBOX) = boxid(zlat,zlon)
ENDDO

!-- Count effective no. of pressure/geopotential heights

maxlev = maxval(ILEV(:))
allocate(press(2,maxlev))

IADDR = 0
DO J=1,IREP
  IOFF = IPTR(J)
  IHLEN = POBSAR(IOFF+NCMHLN)
  IBLEN = POBSAR(IOFF+NCMBLN)
  ICNT = 0
  DO JLEV=1,ILEV(J)
    IOFF = IPTR(J)+IHLEN+(JLEV-1)*IBLEN
    IVARNO  = POBSAR(IOFF+NCMVNM)
    IVERTCO = POBSAR(IOFF+NCMVCO)
    ZVALUE  = POBSAR(IOFF+NCMPPP)
    IF (    IVARNO  /= NVNUMB( 47) .AND. &  ! Surface pressure
        abs(ZVALUE) /= abs(MDIDB)  .AND. &
           (IVERTCO == 1 .OR. IVERTCO == 2)) THEN
      ICNT = ICNT + 1
      PRESS(1,ICNT) = ZVALUE
      PRESS(2,ICNT) = IVERTCO
    ENDIF
  ENDDO
  CALL UNIQUENUMDB(PRESS, size(press,dim=1), 2, ICNT, NUMLEV)
  IADDR = IADDR + 1
  ROBHDR(IADDR,MDB_NUMLEV_AT_HDR) = NUMLEV
ENDDO

deallocate(press)

INFO(1) = IREP
CALL PUTATDB('@HDR', -1, INFO, 2)

!-- Body --
INFO(1) = SUM(ILEV(1:IREP))
INFO(2) = KPOOLNO
CALL GETATDB('@BODY', -1, INFO, 2)
IADDR = 0
DO J=1,IREP
  IOFF = IPTR(J)
  IHLEN = POBSAR(IOFF+NCMHLN)
  IBLEN = POBSAR(IOFF+NCMBLN)
  ICMFBL = POBSAR(IOFF+NCMBFL)
  ICMRBLN = POBSAR(IOFF+NCMBRL)
  DO JLEV=1,ILEV(J)
    IOFF = IPTR(J)+IHLEN+(JLEV-1)*IBLEN
    IADDR = IADDR + 1
    ROBODY(IADDR,MDBVNM) = POBSAR(IOFF+NCMVNM)
    IVARNO               = POBSAR(IOFF+NCMVNM)
    IF (JLEV < ILEV(J) .AND. &
        (IVARNO == NVNUMB( 1) .OR. &
         IVARNO == NVNUMB(56) .OR. &
         IVARNO == NVNUMB(62))) THEN
      ZU = POBSAR(IOFF+NCMVAR)
      ZV = POBSAR(IOFF+IBLEN+NCMVAR)
      ZFORCE = SQRT(ZU*ZU+ZV*ZV)
      ROBODY(IADDR,MDB_AUX1_AT_BODY) = ZFORCE
    ELSE IF (JLEV > 1 .AND. &
        (IVARNO == NVNUMB( 2) .OR. &
         IVARNO == NVNUMB(57) .OR. &
         IVARNO == NVNUMB(61))) THEN
      ZU = POBSAR(IOFF-IBLEN+NCMVAR)
      ZV = POBSAR(IOFF+NCMVAR)
      ZDIR = ATAN2(ZU,ZV)
      ZDIR = RAD2DEG(ZDIR)
      ROBODY(IADDR,MDB_AUX1_AT_BODY) = ZDIR
    ELSE
      ROBODY(IADDR,MDB_AUX1_AT_BODY) = -abs(MDIDB)
    ENDIF
    ROBODY(IADDR,MDBVCO) = POBSAR(IOFF+NCMVCO)
    ROBODY(IADDR,MDBPPP) = POBSAR(IOFF+NCMPPP)
    ROBODY(IADDR,MDBVAR) = POBSAR(IOFF+NCMVAR)
    IF (IOBSTYPE(J) == NSYNOP) THEN
      ROBODY(IADDR,MDBSYPC) = POBSAR(IOFF+ICMFBL+ICMRBLN+NCMSYPC)
    ELSE
      ROBODY(IADDR,MDBSYPC) = +abs(MDIDB)
    ENDIF
!=    IF (IOBSTYPE(J) == NTEMP) THEN
!=      ROBODY(IADDR,MDBTELID) =POBSAR(IOFF+ICMFBL+ICMRBLN+NCMTELID)
!=    ENDIF
!=    IF (IOBSTYPE(J) == NPILOT) THEN
!=      ROBODY(IADDR,MDBPILID) =POBSAR(IOFF+ICMFBL+ICMRBLN+NCMPILID)
!=    ENDIF
  ENDDO
ENDDO
CALL PUTATDB('@BODY', -1, INFO, 2)

!-- BUFR --
ILEN = SUM(KBUFRLEN(:))
INFO(1) = ILEN
INFO(2) = KPOOLNO
CALL GETATDB('@BUFR', -1, INFO, 2)
IADDR = 0
DO J=1,KBUFRMSGS
  IOFFBUFR = IPTRBUFR(J)
  MOBHDR(IADDR+1:IADDR+KBUFRLEN(J),MDB_MSG_AT_BUFR) = &
   KBUFR(IOFFBUFR+1:IOFFBUFR+KBUFRLEN(J))
  IADDR = IADDR + KBUFRLEN(J)
ENDDO
CALL PUTATDB('@BUFR', -1, INFO, 2)

END SUBROUTINE CMABUFR2PREODB
