program fetchbufr
use odb
implicit none
!
! This program will pull down BUFR-messages
! based on a given criteria
!
character(len=6) :: dbname = 'PREODB'
integer npools, h, rc, poolno, io, numargs, j
character(len=255) a_out, param, sqlfile, bufrfile
character(len=255) viewname, tstamp, sviewname
integer nrows, ncols, nra, errflg
integer iodbg, iptr
integer nsrows, nscols, nsra, slen
integer, allocatable :: msg(:,:)
integer maxmsglen
integer iargc, andate, antime
logical recompile
real(8), allocatable :: source(:,:)
character(len=30) cvar(2)
real(8) zvar(size(cvar))
character(len=1) cmangle_id
logical mangle_id

numargs = iargc()
call getarg(0,a_out)

h = ODB_open(dbname, 'READONLY', npools)

sqlfile = 'sqlfile'
bufrfile = 'bufrfile'
viewname = 'bufrmsg'
recompile = .FALSE.
tstamp = ' '
errflg = 0
if (numargs == 0) errflg = errflg + 1
j = 1
do while (j <= numargs)
   call getarg(j,param)
   if (param(1:2) == '-i') then
     call parse_arg(0, param, j, numargs, errflg, rc)
     if (rc == 0) sqlfile = trim(param)
   else if (param(1:2) == '-o') then
     call parse_arg(0, param, j, numargs, errflg, rc)
     if (rc == 0) bufrfile = trim(param)
   else if (param(1:2) == '-v') then
     call parse_arg(0, param, j, numargs, errflg, rc)
     if (rc == 0) viewname = trim(param)
   else if (param(1:2) == '-t') then
     call parse_arg(0, param, j, numargs, errflg, rc)
     if (rc == 0) tstamp = trim(param)
   else if (param(1:2) == '-r') then
     recompile = .TRUE.
   else
     write(0,*)'***Error: Unrecognized argument "'//trim(param)//'"'
     errflg = errflg + 1
   endif
   j = j + 1
enddo

andate = 0
antime = 0
if (tstamp /= ' ') then
  read(tstamp,'(i8,i2)',err=888,end=888) andate, antime
  antime = antime * 10000
  goto 889
 888  continue
  write(0,*)'***Error: Invalid timestamp (-t option)'
  errflg = errflg + 1
 889  continue
endif

write(0,'(a,i8.8,a,i6.6)') &
  ' tstamp="'//trim(tstamp)//'", ANDATE=',andate,', ANTIME=',antime

if (errflg > 0) then
  write(0,*)'Usage: '//trim(a_out)
  write(0,*)'       -i input_SQL_file'
  write(0,*)'       -o output_BUFR_file'
  write(0,*)'       -v viewname'
  write(0,*)'       -t YYYYMMDDHH'
  write(0,*)'       -r(ecompile_view)'
  call exit(1)
endif

if (recompile) then
  rc = ODB_addview(h, viewname, viewfile=sqlfile)
else
  rc = ODB_addview(h, viewname)
endif

sviewname = 's'//viewname
rc = ODB_addview(h, sviewname)

cvar(1:2) = (/'$andate', '$antime'/)
zvar(1:2) = (/  andate ,   antime/)
rc = ODB_select(h, sviewname, nsrows, nscols, nsra, &
                replicate_PE=1, &
                setvars=cvar(1:2), values=zvar(1:2))
write(0,*)'nsrows, nscols, nsra=',nsrows, nscols, nsra

slen = 0
maxmsglen = 0
if (nsrows > 0 .and. nscols == 2) then
  allocate(source(nsra, 0:nscols))
  rc = ODB_get(h, sviewname, source, nsrows)
  slen = sum(source(1:nsrows,2))
  maxmsglen = maxval(source(1:nsrows,2))
endif
rc = ODB_cancel(h, sviewname)

write(0,*)'slen, maxmsglen=',slen,maxmsglen
if (nsrows > 0 .and. nscols == 2) then
  rc = ODB_select(h, viewname, nrows, ncols, nra, &
                  replicate_PE=1, &
                  setvars=cvar(1:2), values=zvar(1:2))
else
  nrows = 0
  ncols = 0
  nra = 0
endif
write(0,*)'nrows, ncols, nra=',nrows, ncols, nra

call getenv('MANGLE_ID', cmangle_id)
mangle_id = (cmangle_id == '1' .or. cmangle_id == ' ')

if (nrows > 0 .and. ncols == 1 .and. nrows == slen) then
  allocate(msg(nra,0:ncols))
  rc = ODB_get(h, viewname, msg, nrows)
  rc = ODB_cancel(h, viewname)
  write(0,*)'Writing BUFR-messages to "'//trim(bufrfile)//'"'
  write(0,*)'  mangle_id=',mangle_id
  if (.not.mangle_id) then
    CALL pbopen(iodbg, bufrfile, 'w', rc)
    CALL pbwrite(iodbg, msg(1,1), nrows * 4, rc)
    CALL pbclose(iodbg, rc)
  else
    CALL pbopen(io, bufrfile, 'w', rc)
    iptr = 0
    do j=1,nsrows
      CALL mangle(io, msg(iptr+1,1), int(source(j,2)), source(j,1))
      iptr = iptr + int(source(j,2))
    enddo 
    CALL pbclose(io, rc)
    deallocate(msg)
  endif
else
  if (nrows > 0) rc = ODB_cancel(h, viewname)
  write(0,*)'***Warning: No BUFR-messages written to "'//trim(bufrfile)//'"'
  CALL pbopen(io, bufrfile, 'w', rc)
  CALL pbclose(io, rc)
endif

rc = ODB_close(h)

end program fetchbufr

subroutine mangle(&
      io, inmsg, msglen, source)
implicit none
integer, intent(in) :: io, msglen
real(8), intent(in) :: source
integer , intent(in) :: inmsg(msglen)
INTEGER, PARAMETER  :: kdlen = 200000
integer outmsg(kdlen)
integer truelen, rc, j
integer KK, IPOS, ICHAR, I, N, IN
integer, save :: isrc = 0
integer, parameter :: nsrcs = 24
character(len=8), save :: srcs(0:nsrcs) = (/&
      '   mars2', &
      '   coads', 'jmaera15', 'jmaera40' , ' jma_gms', 'antrctic', &
      'winantrc', 'ussrsnow', ' cansnow' , '    paob', 'bom_ship', &
      'bom_surf', 'bom_temp', ' ncepsfc' , ' ncepupa', 'ncepcrft', &
      'ncepacar', ' ncepcmw', ' us_navy' , ' subduct', ' taobuoy' , &
      ' toga_ds', 'toga_bds', ' toga_rs' , '  fgge2b'/)
INTEGER, PARAMETER  :: kelem = 20000
INTEGER, PARAMETER  :: kvals = 80000
INTEGER, PARAMETER  :: kwork = 80000
INTEGER :: ksup(9), ksec0(3), ksec1(40), ksec2(64), ksec3(4), ksec4(2)
INTEGER :: ktdlst(kelem), ktdexp(kelem), kdata(kdlen)
INTEGER :: ktdexl, ktdlen, idlen
INTEGER :: KEL, ICOMPRESS
CHARACTER(LEN=64)   :: cnames (kelem)
CHARACTER(LEN=24)   :: cunits (kelem)
REAL(4)             :: zvalues (kvals), value(kvals)
CHARACTER(LEN=80)   :: cvals (kvals), cval(kvals)
character(len=8) csource

csource = transfer(source, csource)
if (srcs(isrc) /= csource) then
  isrc = -1
  do j=0,nsrcs
    if (srcs(j) == csource) then
      isrc = j
      exit
    endif
  enddo
  if (isrc == -1) write(0,*)'***Warning: Unrecognized source "'//csource//'"'
endif

!write(0,*)'--> mangle: source="'//csource//'" : isrc=',isrc

KSEC1(:) = 0
CALL BUS012(msglen, inmsg,&
            KSUP,KSEC0,KSEC1,KSEC2,rc)

if (rc /= 0) then
  write(0,*)'***Error in BUS012: rc=',rc
  call exit(1)
endif

!write(0,'(1x,a,/,(5i12))')'< KSEC1(1:KSEC1(1))=',KSEC1(1:KSEC1(1))

KEL = kelem
IF(KSUP(6) > 1) KEL=KWORK/KSUP(6)

CALL BUFREX(msglen, inmsg, &
            KSUP, KSEC0, KSEC1, KSEC2, KSEC3, KSEC4, &
            KEL, CNAMES, CUNITS,                   &
            kvals, ZVALUES, CVALS,                   &
            rc)
if (rc /= 0) then
  write(0,*)'***Error in BUFREX: rc=',rc
  call exit(1)
endif

!write(0,*)'KSUP(5:7), KEL, kelem, KSEC3(4)=',KSUP(5:7), KEL, kelem, KSEC3(4)

CALL BUSEL (ktdlen, ktdlst, ktdexl, ktdexp, rc)

if (rc /= 0) then
  write(0,*)'***Error in BUSEL: rc=',rc
  call exit(1)
endif

IF (KSEC1(1) < 21) KSEC1(1) = 21
KSEC1(21) = isrc

ICOMPRESS = 0
IF (KSEC3(4) == 192) ICOMPRESS = 1

IF (ICOMPRESS == 0) THEN
   KK = 0
   N = 1
   DO I=1,KSUP(5)
     IN=I+(N-1)*KSUP(5)
     IF(CUNITS(I).EQ.'CCITTIA5') THEN
       IPOS =ZVALUES(I)/1000.
       ICHAR=NINT(ZVALUES(I)-IPOS*1000)
       KK=KK+1
       VALUE(IN)=KK*1000+ICHAR
       CVAL(KK)=CVALS(IPOS)
     ELSE
       VALUE(IN)=ZVALUES(I)
     ENDIF
   ENDDO
ENDIF

KK=0
DO I=1,KSUP(5)
   IF(CNAMES(I)(1:5).EQ.'DELAY'.OR. &
      CNAMES(I)(1:5).EQ.'EXTEN') THEN
      KK=KK+1
      KDATA(KK)=NINT(ZVALUES(I))
   ENDIF
ENDDO

idlen = 2
if (kk > 0) idlen = KK

truelen = size(outmsg)

!write(0,*)'< msglen,size(outmsg),idlen=',msglen,size(outmsg),idlen

IF (ICOMPRESS == 1) THEN
   CALL BUFREN(KSEC0,KSEC1,KSEC2,KSEC3,KSEC4, &
               KTDlen,KTDlst,idlen,KDATA,ksup(5),&
               KVALS,VALUE,CVAL,&
               truelen, outmsg, rc)
ELSE
   CALL BUFREN(KSEC0,KSEC1,KSEC2,KSEC3,KSEC4, &
               KTDexl,KTDexp,idlen,KDATA,ksup(5), &
               KVALS,VALUE,CVAL, &
               truelen, outmsg, rc)
ENDIF

!write(0,'(1x,a,/,(5i12))')'> KSEC1(1:KSEC1(1))=',KSEC1(1:KSEC1(1))

if (rc /= 0) then
  write(0,*)'***Error in BUFREN: rc=',rc
  call exit(1)
endif

!write(0,*)'> truelen,size(outmsg),idlen=',truelen,size(outmsg),idlen

CALL pbwrite(io, outmsg(1), truelen * 4, rc)

if (isrc == -1) isrc = 0
end subroutine mangle

