program fetchdupl
#include "tsmbnice.h"
use odb
implicit none
!
! After performing duplicate checking, 
! this program will pull down BUFR-messages
! based on a given criteria
!
character(len=*), parameter :: nl = char(10)
character(len=6) :: dbname = 'PREODB'
INTEGER_M npools, h, rc, poolno, io, numargs, j
character(len=255) a_out, param, sqlfile, bufrfile
character(len=255) viewname, tstamp, sviewname
character(len=255) srcstr, notsrcstr, add
INTEGER_M nrows, ncols, nra, errflg
INTEGER_M iodbg, iptr
INTEGER_M nsrows, nscols, nsra, slen
INTEGER_M, allocatable :: msg(:,:)
INTEGER_M maxmsglen, outmode
INTEGER_M iargc, andate, antime
logical recompile, mangle_id, chkdupl
REAL_B, allocatable :: source(:,:)
REAL_B, allocatable :: array(:,:)
character(len=30) cvar(2)
REAL_B zvar(size(cvar))
character(len=1) perplot

numargs = iargc()
call getarg(0,a_out)

h = ODB_open(dbname, 'READONLY', npools)

sqlfile = 'sqlfile'
bufrfile = 'bufrfile'
viewname = 'bufrmsg'
recompile = .FALSE.
mangle_id = .FALSE.
chkdupl = .FALSE.
outmode=1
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
   else if (param(1:2) == '-l') then
     call parse_arg(0, param, j, numargs, errflg, rc)
     if (rc == 0) read(trim(param),*,end=999,err=999) outmode
   else if (param(1:2) == '-r') then
     recompile = .TRUE.
   else if (param(1:2) == '-m') then
     mangle_id = .TRUE.
   else if (param(1:2) == '-d') then
     chkdupl = .TRUE.
   else if (param(1:2) == '-s') then
     call parse_arg(0, param, j, numargs, errflg, rc)
     if (rc == 0) srcstr = trim(param)
   else if (param(1:2) == '-S') then
     call parse_arg(0, param, j, numargs, errflg, rc)
     if (rc == 0) notsrcstr = trim(param)
   else if (param(1:2) == '-a') then
     call parse_arg(0, param, j, numargs, errflg, rc)
     if (rc == 0) add = trim(param)
   else
     write(0,*)'***Error: Unrecognized argument "'//trim(param)//'"'
     errflg = errflg + 1
   endif
 999  continue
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
  write(0,*)'       -r(ecompile view)'
  write(0,*)'       -m(angle source id into BUFR-messages)'
  write(0,*)'       -d(uplicate checking will be performed)'
  write(0,*)'       -s "source string"'
  write(0,*)'       -S "not source string"'
  write(0,*)'       -a "additional SQL"'
  write(0,*)'       -l [0|1|2]  (amount of output: 0=little, 1=default, 2=full)'
  call exit(1)
endif

call src_init()

if (chkdupl) CALL duplchk(0, outmode, h, npools, recompile, &
                          trim(srcstr), trim(notsrcstr), trim(add))

call getenv('PERPLOT',perplot)
if (perplot == '1') then
  if (recompile) then
    rc=ODB_ADDVIEW(h,'perplot_1', &
       select='statid,date,time,lat,lon,source,obstype,subtype', &
       from='desc,hdr', &
       where=trim(srcstr)// &
           nl//trim(notsrcstr)// &
           nl//'duplseqno[1] == 0')
  else
    rc=ODB_ADDVIEW(h,'perplot_1')
  endif
else if (perplot == '2') then
  if (recompile) then
    rc=ODB_ADDVIEW(h,'perplot_2', &
       select='statid,date,time,lat,lon,obsvalue', &
       from='desc,hdr,body', &
       where=trim(srcstr)// &
           nl//trim(notsrcstr)// &
           nl//'duplseqno[1] == 0 AND subtype=21 AND varno=110')
  else
    rc=ODB_ADDVIEW(h,'perplot_2')
  endif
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
if (outmode >= 1) write(0,*)'nsrows, nscols, nsra=',nsrows, nscols, nsra

slen = 0
maxmsglen = 0
if (nsrows > 0 .and. nscols == 2) then
  allocate(source(nsra, 0:nscols))
  rc = ODB_get(h, sviewname, source, nsrows)
  slen = sum(source(1:nsrows,2))
  maxmsglen = maxval(source(1:nsrows,2))
endif
rc = ODB_cancel(h, sviewname)

if (outmode >= 1) write(0,*)'slen, maxmsglen=',slen,maxmsglen
if (nsrows > 0 .and. nscols == 2) then
  rc = ODB_select(h, viewname, nrows, ncols, nra, &
                  replicate_PE=1, &
                  setvars=cvar(1:2), values=zvar(1:2))
else
  nrows = 0
  ncols = 0
  nra = 0
endif
if (outmode >= 1) write(0,*)'nrows, ncols, nra=',nrows, ncols, nra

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
      CALL mangle(io, outmode, msg(iptr+1,1), int(source(j,2)), source(j,1))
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

if (perplot == '1') then
  write(io,*)"Creating auxiliary plotfile 'perplot_1.txt' ..."
  rc = ODB_SELECT(h,'perplot_1',nrows,ncols,nra=nra)
  allocate(array(nra,0:ncols))
  rc = ODB_GET(h,'perplot_1',array,nrows)
  open(unit=16,file='perplot_1.txt',status='unknown',position='append')
  do j=1,nrows
    write(16,'(a8,2f10.0,2f8.2,1x,a8,2f5.0)') array(j,1:ncols)
  enddo
  rc = ODB_CANCEL(h,'perplot_1')
else if (perplot == '2') then
  write(io,*)"Creating auxiliary plotfile 'perplot_2.txt' ..."
  rc = ODB_SELECT(h,'perplot_2',nrows,ncols,nra=nra)
  allocate(array(nra,0:ncols))
  rc = ODB_GET(h,'perplot_2',array,nrows)
  open(unit=16,file='perplot_2.txt',status='unknown',position='append')
  do j=1,nrows
    write(16,'(a8,2f10.0,2f8.2,f8.0)')(array(j,1:ncols))
  enddo
  rc = ODB_CANCEL(h,'perplot_2')
endif
if (allocated(array)) deallocate(array)

rc = ODB_close(h,save=.FALSE.) ! ... just to make it clear: we are *NOT* saving anything

if (mangle_id) call mangle_stat(0)

end program fetchdupl

!--------------------------------------------------------------------------

subroutine src_init()
implicit none
#include "srcs.h"
src_count(-1:nsrcs) = 0
src_actual(-1:nsrcs) = 0
srcs(-1:nsrcs) = (/&
      ' UNKNOWN',&
      '   mars2', &
      '   coads', 'jmaera15', 'jmaera40' , ' jma_gms', 'antrctic', &
      'winantrc', 'ussrsnow', ' cansnow' , '    paob', 'bom_ship', &
      'bom_surf', 'bom_temp', ' ncepsfc' , ' ncepupa', 'ncepcrft', &
      'ncepacar', ' ncepcmw', ' us_navy' , ' subduct', ' taobuoy' , &
      ' toga_ds', 'toga_bds', ' toga_rs' , '  fgge2b'/)
duplis(:,:) = 0
duplismap(:,:,:) = 0
subtypenames(:) = '*** Unrecognized subtype ***'
subtypenames(  1) = "SYNOP LAND"
subtypenames(  2) = "SYNOP LAND RECORD 2"
subtypenames(  3) = "SYNOP LAND (AUTO)"
subtypenames(  4) = "SYNOP LAND (AUTO) 2"
subtypenames(  7) = "SOIL TEMPERATURES"
subtypenames(  9) = "SYNOP SHIP ABBR."
subtypenames( 11) = "SYNOP SHIP"
subtypenames( 12) = "SYNOP SHIP RECORD 2"
subtypenames( 13) = "SYNOP SHIP (AUTO)"
subtypenames( 14) = "SYNOP SHIP (AUTO) 2"
subtypenames( 19) = "SYNOP SHIP REDUCED"
subtypenames( 21) = "SURFACE BUOY"
subtypenames( 22) = "SURFACE BATHY"
subtypenames( 23) = "SURFACE RESAC"
subtypenames( 31) = "TROPICAL STORM"
subtypenames( 51) = "80 KM"
subtypenames( 53) = "RTOVS"
subtypenames( 54) = "TOVS1B"
subtypenames( 55) = "ATOVS"
subtypenames( 56) = "ATOVS PRODUCT (USA)"
subtypenames( 61) = "500 KM LOW LEVEL"
subtypenames( 62) = "500 KM WATER"
subtypenames( 63) = "500 KM HIGH LEVEL"
subtypenames( 71) = "250 KM LOW LEVEL"
subtypenames( 72) = "250 KM WATER"
subtypenames( 73) = "250 KM HIGH LEVEL"
subtypenames( 82) = "SATOB SECTION 2"
subtypenames( 83) = "SATOB SECTION3"
subtypenames( 84) = "SATOB SECTION 4"
subtypenames( 85) = "SATOB SECTION 5"
subtypenames( 86) = "HR WIND"
subtypenames( 87) = "HR WIND + QC"
subtypenames( 88) = "RADIANCES (GEOSTAT)"
subtypenames( 89) = "RADIANCES (GEOSTAT)"
subtypenames( 91) = "PILOT"
subtypenames( 92) = "PILOT SHIP"
subtypenames( 95) = "WIND PROFILER (USA)"
subtypenames( 96) = "WIND PROFILER (EUROPE)"
subtypenames( 97) = "WIND PROFILER (EUROPE)"
subtypenames(101) = "TEMP"
subtypenames(102) = "TEMP SHIP"
subtypenames(103) = "TEMP DROP"
subtypenames(104) = "ROCOB"
subtypenames(105) = "ROCOB SHIP"
subtypenames(106) = "TEMP MOBILE"
subtypenames(107) = "CLIMATE TEMP"
subtypenames(108) = "CLIMAT SYNOP"
subtypenames(116) = "SOIL TEMPERATURES USA"
subtypenames(121) = "UWA"
subtypenames(122) = "UWI"
subtypenames(123) = "URA"
subtypenames(124) = "UAT"
subtypenames(126) = "SSMI (MAPPED)"
subtypenames(127) = "SSBT (SSMI BRIGHTNESS T)"
subtypenames(129) = "TRMM BT"
subtypenames(131) = "DRIBU/BUOY"
subtypenames(132) = "BATHY"
subtypenames(133) = "TESAC"
subtypenames(136) = "NWI (NSQAT)"
subtypenames(137) = "QWI (QSCAT)"
subtypenames(140) = "METAR"
subtypenames(141) = "CODAR"
subtypenames(142) = "AIREP"
subtypenames(143) = "COLBA"
subtypenames(144) = "AMDAR"
subtypenames(145) = "ACAR"
subtypenames(157) = "SURFACE OZONE"
subtypenames(158) = "SURFACE OZONE AVERAGE"
subtypenames(159) = "VERTICAL SOUNDING OZONE"
subtypenames(164) = "PAOB"
sum_subtype_count(:) = 0
subtype_count(:,:) = 0
end subroutine src_init

subroutine mangle_stat(io)
implicit none
INTEGER_M, intent(in) :: io
#include "srcs.h"
INTEGER_M i,j,k
REAL_B pc
write(io,*)'*** Breakdown per source per BUFR-message :'
if (any(sum_subtype_count(:) > 0)) then
  do i=0,nsubtypes
    if (sum_subtype_count(i) > 0) then
      write(io,'(10x,a,i10,a,i3,a)') &
        '   Total ',sum_subtype_count(i),' of subtype ',i,&
        ' ('//trim(subtypenames(i))//')'
      do j=-1,nsrcs
        if (subtype_count(i,j) > 0) then
          write(io,'(15x,a,i10)') &
          ' >> for '//srcs(j)//' the count is ',subtype_count(i,j)
        endif
      enddo
    endif
  enddo
endif
if (any(src_count(:) > 0)) then
  do j=-1,nsrcs
    if (src_actual(j) <= 0) then
       write(io,'(1x,i10," : ",a10,i12," of ",i12)') &
       j,srcs(j),src_count(j),src_actual(j)
    else
       pc = (100.0d0 * src_count(j))/src_actual(j)
       write(io,'(1x,i10," : ",a10,i12," of ",i12," (",f5.1,"%)",)') &
       j,srcs(j),src_count(j),src_actual(j),pc
    endif
    if (any(duplis(:,j) > 0)) then
      do i=0,nsubtypes
        if (duplis(i,j) > 0) then
          write(io,'(15x,a,i10,a,i4,a)') &
            '= No. of duplicates is ',duplis(i,j),' in BUFR-subtype ',i,&
            ' ('//trim(subtypenames(i))//')'
          do k=-1,nsrcs
             if (duplismap(i,j,k) > 0) then
                write(io,'(20x,a,i2,a,i10)') &
                '... with the source "'//srcs(k)//'" ( ',k,&
                ' ) the count is ',duplismap(i,j,k)
             endif
          enddo
        endif
      enddo
    endif
  enddo
  write(io,'(1x,a,3i12)')'*** Total no. of duplicates: ',&
      sum(duplis(:,:)), sum(src_actual(:)-src_count(:)), &
      sum(duplismap(:,:,:))
endif
write(io,*)'*** End of breakdown ***'
end subroutine mangle_stat

subroutine mangle(&
      io, outmode, inmsg, msglen, source)
implicit none
INTEGER_M, intent(in) :: io, outmode, msglen
REAL_B, intent(in) :: source
#include "srcs.h"
INTEGER_M , intent(in) :: inmsg(msglen)
INTEGER_M, PARAMETER  :: kdlen = 200000
INTEGER_M outmsg(kdlen)
INTEGER_M truelen, rc, j, isubtype
INTEGER_M, save :: lastlen = kdlen
INTEGER_M KK, IPOS, ICHAR, I, N, IN
INTEGER_M, save :: isrc = -1
logical, save :: printed(-1:nsrcs) = .FALSE.
INTEGER_M, PARAMETER  :: kelem = 20000
INTEGER_M, PARAMETER  :: kvals = 80000
INTEGER_M, PARAMETER  :: kwork = 80000
INTEGER_M :: ksup(9), ksec0(3), ksec1(40), ksec2(64), ksec3(4), ksec4(2)
INTEGER_M :: ktdlst(kelem), ktdexp(kelem), kdata(kdlen)
INTEGER_M :: ktdexl, ktdlen, idlen
INTEGER_M :: KEL, ICOMPRESS
CHARACTER(LEN=64)   :: cnames (kelem)
CHARACTER(LEN=24)   :: cunits (kelem)
REAL_B             :: zvalues (kvals), value(kvals)
CHARACTER(LEN=80)   :: cvals (kvals), cval(kvals)
character(len=8) csource
INTEGER_M, external :: source_index

csource = transfer(source, csource)
if (srcs(isrc) /= csource) then
  isrc = source_index(csource)
  if (isrc == -1) write(0,*)'***Warning: Unrecognized source "'//csource//'"'
endif

if (outmode >= 3) write(0,*)'--> mangle: source="'//csource//'" : isrc=',isrc

src_count(isrc) = src_count(isrc) + 1

KSUP(:) = 0
KSEC1(:) = 0
CALL BUS012(msglen, inmsg,&
            KSUP,KSEC0,KSEC1,KSEC2,rc)

if (rc /= 0) then
  write(0,*)'***Error in BUS012: rc=',rc
  call exit(1)
endif

!-- subtype --
isubtype = ksec1(7)
if (isubtype >= 0 .and. isubtype <= nsubtypes) then
  sum_subtype_count(isubtype) = sum_subtype_count(isubtype) + 1
      subtype_count(isubtype,isrc)= subtype_count(isubtype,isrc) + 1
endif

if (outmode >= 3) write(0,'(1x,a,/,(5i12))')'< KSEC1(1:KSEC1(1))=',KSEC1(1:KSEC1(1))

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

if (outmode >= 3) write(0,*)'KSUP(5:7), KEL, kelem, KSEC3(4)=',KSUP(5:7), KEL, kelem, KSEC3(4)

if (outmode >= 1) then
  if (.not.printed(isrc)) then
    write(0,'(1x,a,i2,a,i4,/,(5i12))') '>> Source "'//srcs(isrc)//'" ; KSEC1(1:',&
                                       size(KSEC1),') upon input: >KSUP(1)=', KSUP(1),KSEC1(:)
  endif
endif

CALL BUSEL (ktdlen, ktdlst, ktdexl, ktdexp, rc)

if (rc /= 0) then
  write(0,*)'***Error in BUSEL: rc=',rc
  call exit(1)
endif

IF (KSEC1(1) < 40) KSEC1(1) = 40
!if (isrc >= 0) then
  KSEC1(21) = isrc
!else
!  KSEC1(21) = 127 * 256 * 256 * 256
!endif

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
outmsg(1:lastlen) = 0

if (outmode >= 3) write(0,*)'< msglen,size(outmsg),idlen=',msglen,size(outmsg),idlen

!IF (ICOMPRESS == 1) THEN
   CALL BUFREN(KSEC0,KSEC1,KSEC2,KSEC3,KSEC4, &
               KTDlen,KTDlst,idlen,KDATA,ksup(5),&
               KVALS,VALUE,CVAL,&
               truelen, outmsg, rc)
!ELSE
!   CALL BUFREN(KSEC0,KSEC1,KSEC2,KSEC3,KSEC4, &
!               KTDexl,KTDexp,idlen,KDATA,ksup(5), &
!               KVALS,VALUE,CVAL, &
!               truelen, outmsg, rc)
!ENDIF

if (outmode >= 3) write(0,'(1x,a,/,(5i12))')'> KSEC1(1:KSEC1(1))=',KSEC1(1:KSEC1(1))

if (rc == -28) then
  write(0,*)'***Warning in BUFREN: rc=',rc
else if (rc /= 0) then
  write(0,*)'***Error in BUFREN: rc=',rc
  call exit(1)
endif

if (outmode >= 3) write(0,*)'> truelen,size(outmsg),idlen=',truelen,size(outmsg),idlen

CALL pbwrite(io, outmsg(1), truelen * 4, rc)
lastlen = truelen

if (outmode >= 1) then
  if (.not.printed(isrc)) then
    write(0,'(1x,a,i2,a,i4,/,(5i12))') '<< Source "'//srcs(isrc)//'" ; KSEC1(1:',&
                                    size(KSEC1),') upon output: >isrc=', isrc, KSEC1(:)
    KSUP(:) = 0
    KSEC1(:) = 0
    CALL BUS012(truelen, outmsg,&
                KSUP,KSEC0,KSEC1,KSEC2,rc)
    write(0,'(1x,a,i2,a,i4,/,(5i12))') '## Source "'//srcs(isrc)//'" ; KSEC1(1:',&
                                    size(KSEC1),') upon re-extract: >KSUP(1)=', KSUP(1),KSEC1(:)
    write(0,*)'==================================================='
    printed(isrc) = .TRUE.
  endif
endif

if (isrc == -1) isrc = 0
end subroutine mangle

!--------------------------------------------------------------------------

subroutine duplchk(io, outmode, h, npools, recompile, srcstr, notsrcstr, add)
use odb
use odbmp, only : ODBMP_nproc, ODBMP_myproc
implicit none
!
! This program will find duplicate BUFR-messages
! from PREODB based on various criterias
!
! Duplicates are found from one pool at a time
!

#define physproc(x) mod(x-1,ODBMP_nproc)+1

INTEGER_M, intent(in) :: io, outmode, h, npools
logical, intent(in) :: recompile
character(len=*), intent(in) :: srcstr, notsrcstr, add

character(len=6) :: dbname = 'PREODB'
INTEGER_M rc, j, poolno
character(len=20) :: outfile

! Add view only
CALL duplobs(io,outmode,.TRUE.,recompile,srcstr,notsrcstr,add,h,0)

! Perform duplicate checking 

do j=1,npools
  poolno = j
  if (physproc(poolno) == ODBMP_myproc) then
    CALL duplobs(io,outmode,.FALSE.,.FALSE.,' ',' ',' ',h,poolno)
  endif
enddo

end subroutine duplchk

!--------------------------------------------------------------------------

subroutine duplobs(io,outmode,addview,recompile,srcstr,notsrcstr,add,h,poolno)
use odb
use odbutil, only : ODB_duplchk, ODB_varindex, ODB_tdiff
use odbsort, only : keysort
implicit none
#include "srcs.h"
INTEGER_M, parameter :: mdi = 2147483647
logical, intent(in) :: addview,recompile
INTEGER_M, intent(in) :: io,outmode,h, poolno
character(len=*), intent(in) :: srcstr,notsrcstr,add
INTEGER_M rc, nrows, ncols, nra, i, j, k, ndupl, master, kk, jj, ii
INTEGER_M seqno, idate, itime, numlev, iobt, icdt, nbodies
INTEGER_M subtype, bufrtype, rdbtype, subclass, nbufr, prec
INTEGER_M duplseqno, nbra, nbrows, nbcols, varno, isrc, isrcmaster
REAL_B zlat, zlon, stalt, press
REAL_B aux1, obsvalue, tol_press(2)
INTEGER_M ppcode, vertco, kdupl, ref_seqno, ref_master
INTEGER_M jjlen, numlev_count, nbodies_count
REAL_B, allocatable :: ref_press(:)
INTEGER_M, allocatable :: ref_varno(:), ref_ppcode(:), ref_vertco(:)
REAL_B, allocatable :: d(:,:), b(:,:)
INTEGER_M, allocatable :: dupl_with(:), idx(:), index_tp(:), jjsave(:)
INTEGER_M, parameter :: ntypes = 7
INTEGER_M            :: obstype(2,ntypes)
logical            :: temp_pilot_case, change, different, use_statid, use_wmo
logical            :: takethis_mask(ntypes), update_d, reactivate, synop_case
logical            :: same_source, same_statid, warning, reprint
REAL_B            :: tol_time(ntypes), tol_latlon(ntypes), tol_stalt(ntypes)
character(len=10)  :: cnames(ntypes)
character(len=32)  :: cvars(2)
REAL_B            :: zvalues(size(cvars))
INTEGER_M, parameter :: npkcols = 9
INTEGER_M, parameter :: jpcol_statid    = 1
INTEGER_M, parameter :: jpcol_codetype  = 2
INTEGER_M, parameter :: jpcol_lat       = 3
INTEGER_M, parameter :: jpcol_lon       = 4
INTEGER_M, parameter :: jpcol_time      = 5
INTEGER_M, parameter :: jpcol_stalt     = 6
INTEGER_M, parameter :: jpcol_date      = 7
INTEGER_M, parameter :: jpcol_subtype   = 8
INTEGER_M, parameter :: jpcol_duplseqno = 9
character(len=32)  :: colname(npkcols), units(npkcols)
INTEGER_M            :: colidx(npkcols)
REAL_B            :: tol(npkcols)
logical, allocatable   :: lcolput(:)
character(len=8) source, statid, new_statid
character(len=8) ref_source, ref_statid
character(len=6) cstr
character(len=2) env
character(len=*), parameter :: nl = char(10)
INTEGER_M ncols_duplchk
INTEGER_M mkey(8), ienv, version, creadate, creatime
INTEGER_M ref_numlev, ref_nbodies, ref_version
INTEGER_M ref_creadate, ref_creatime, ref_iobt
INTEGER_M ipkcols_start, ipkcols_end
INTEGER_M andate, antime, target_date, target_time
type set_t
  SEQUENCE
  logical :: special
  logical :: temp_pilot
  INTEGER_M :: size
  INTEGER_M :: next
! col=1 : index
! col=2 : prec(edence)
! col=3 : number of distinct pressure levels
! col=4 : number of bodies
! col=5 : sequence number
! col=6 : version number
! col=7 : creation date
! col=8 : creation time
! col=9 : statid
!-- The following 2 are important/used for TEMP/PILOT -cases only:
! col=10 : obstype
! col=11 : source
  INTEGER_M, pointer :: items(:,:) 
end type set_t
INTEGER_M, parameter :: set_t_size = 11
type(set_t), allocatable :: set(:)
REAL_B ::  PLAT,  PLON
INTEGER_M :: IPLAT, IPLON
character(len=1) star
logical check_regions, in_region
character(len=255) wmo_regions
INTEGER_M, external :: source_index
INTEGER_M ioreg, iblk, ishared, ireg, ident
INTEGER_M, save :: numreg = 0
INTEGER_M, save :: blkreg_lo = 0
INTEGER_M, save :: blkreg_hi = -1
INTEGER_M, save :: maxreg_shared = 0
INTEGER_M, allocatable, save :: wmoreg(:,:)
INTEGER_M, allocatable, save :: wmoreg_count(:)
character(len=30), allocatable, save :: wmoreg_name(:)
REAL_B, allocatable, save :: latreg1(:), lonreg1(:), latreg2(:), lonreg2(:)
logical inreg
inreg(ireg, zlat, zlon) = ( &
   zlat <= latreg1(ireg) .AND. zlat >= latreg2(ireg) .AND. ( &
  (zlon >= lonreg1(ireg) .AND. zlon <= lonreg2(ireg)) .OR. &
  (zlon+360d0 >= lonreg1(ireg) .AND. zlon+360d0 <= lonreg2(ireg)) .OR. &
  (zlon-360d0 >= lonreg1(ireg) .AND. zlon-360d0 <= lonreg2(ireg)) ) )

if (addview) then
  write(io,*)'duplobs: Adding view "sdupl_obs"'
  if (recompile) then
    rc = ODB_addview(h, 'sdupl_obs', &
         select='source, andate, antime, hdr.len', &
         from='desc', &
         where='source <> " "')
  else
    rc = ODB_addview(h, 'sdupl_obs')
  endif

  write(io,*)'duplobs: Adding view "bdupl_obs"'
  cvars(1) = '$duplseqno = -1'
  if (recompile) then
    rc = ODB_addview(h, 'bdupl_obs', &
         set=cvars(1:1), &
         select='source, seqno, lat, lon, '//&
            nl//'press, varno, duplseqno[1], obsvalue, '// &
            nl//'obstype, obschar.codetype, subtype, '// &
            nl//'ppcode, vertco_type, stalt, statid, aux1', &
         from='desc,hdr,body', &
         where='(seqno = $duplseqno OR duplseqno[1] = $duplseqno) '// &
           nl//'AND vertco_type IN (1,2)', &
         orderby='duplseqno[1], statid, seqno DESC, varno')
  else
    rc = ODB_addview(h, 'bdupl_obs')
  endif

  write(io,*)'duplobs: Adding view "dupl_obs"'
  cvars(1) = '$obstype1 = -1'
  cvars(2) = '$obstype2 = -1'
  if (recompile) then
    rc = ODB_addview(h, 'dupl_obs', &
         set=cvars(1:2), &
         select='source, statid, subclass, seqno, '// &
                nl//'date, time, numlev, body.len, bufr.len,'// &
                nl//'obstype, obschar.codetype, subtype, bufrtype, rdbtype, '//&
                nl//'version, creadate, creatime, duplseqno[1], lat, lon, stalt', &
         from='desc, hdr', &
         where=srcstr// &
               nl//notsrcstr// &
               nl//' source NOT IN (" ", "cansnow" , "ussrsnow") '// &
               nl//'AND obstype IN ($obstype1, $obstype2) '//&
               nl//add)
  else
    rc = ODB_addview(h, 'dupl_obs')
  endif

  !-- Get a rough list of WMO-block regions
  call getenv('WMO_REGIONS',wmo_regions)
  if (wmo_regions /= ' ') then
    ioreg = 40
    write(io,*)'Opening WMO-block ident regions file "'//trim(wmo_regions)//'" ...'
    open(ioreg,file=trim(wmo_regions),status='old')
    read(ioreg,*) numreg
    allocate(latreg1(numreg), lonreg1(numreg), latreg2(numreg), lonreg2(numreg))
    allocate(wmoreg_name(numreg))
    do j=1,numreg
      read(ioreg,*) ireg, &
        latreg1(ireg), lonreg1(ireg), latreg2(ireg), lonreg2(ireg), &
        wmoreg_name(ireg)
    enddo
    read(ioreg,*) blkreg_lo, blkreg_hi
    read(ioreg,*) maxreg_shared
    allocate(wmoreg(blkreg_lo:blkreg_hi,maxreg_shared))
    allocate(wmoreg_count(blkreg_lo:blkreg_hi))
    wmoreg(:,:) = 0
    wmoreg_count(:) = 0
 4444 continue
    read(ioreg,*,end=4445) iblk, ishared, (wmoreg(iblk,j),j=1,ishared)
    wmoreg_count(iblk) = ishared
    goto 4444
 4445 continue
    close(ioreg)
    do iblk=blkreg_lo,blkreg_hi
      write(io,'(a,i2.2)') ' == Block#',iblk
      do ii=1,wmoreg_count(iblk)
         ireg = wmoreg(iblk,ii)
         write(io,'(12x,a,i1,a,a,2(" :  (",2f8.2,")"))') '  Region#',ireg,' ==> ',&
           wmoreg_name(ireg), &
           latreg1(ireg), lonreg1(ireg), latreg2(ireg), lonreg2(ireg)
      enddo
    enddo
  endif

  return
endif

!-- obstypes, tolerances for duplicate checking, etc.

cnames(1) = 'SYNOP'
  obstype(:,1) = 1
  tol_time(1) = 3599d0
  tol_latlon(1) = 1.01d0
  tol_stalt(1) = 10d0
cnames(2) = 'AIREP'
  obstype(:,2) = 2
  tol_time(2) =  300d0
  tol_latlon(2) = 0.01d0
  tol_stalt(2) = 1d0
cnames(3) = 'DRIBU'
  obstype(:,3) = 4
  tol_time(3) =  900d0
  tol_latlon(3) = 0.1d0
  tol_stalt(3) = 1d0
cnames(4) = 'TEMP/PILOT'
  obstype(:,4) = (/5,6/)
  tol_time(4) = 6*3600d0
  tol_latlon(4) = 0.3d0
  tol_stalt(4) = 100000d0
cnames(5) = 'PAOB'
  obstype(:,5) = 8
  tol_time(5) = 3599d0
  tol_latlon(5) = 0.1d0
  tol_stalt(5) = 1d0
cnames(6) = 'SATOB'
  obstype(:,6) = 3
  tol_time(6) =  900d0
  tol_latlon(6) = 0.1d0
  tol_stalt(6) = 100000d0
cnames(7) = 'SATEM'
  obstype(:,7) = 7
  tol_time(7) =  900d0
  tol_latlon(7) = 0.1d0
  tol_stalt(7) = 100000d0

takethis_mask(:) = .TRUE.
do i=1,ntypes
  CALL getenv('DUPLMASK_'//trim(cnames(i)),env)
  if (env /= ' ') then
    read(env,*,end=999,err=999) ienv
    takethis_mask(i) = (ienv > 0)
  endif
 999  continue
enddo

rc = ODB_select(h, 'sdupl_obs', &
                nrows, ncols, nra, poolno=poolno)
if (outmode >= 2) write(io,*)'sdupl_obs: nrows, ncols, nra=',nrows, ncols, nra
andate = -1
antime = -1
if (nrows > 0) then
  allocate(d(nra,0:ncols))
  rc = ODB_get(h, 'sdupl_obs', d, nrows, poolno=poolno)
  do j=1,nrows
    write(io,'(2x,a8,2x,i8.8,2x,i6.6,2x,i10)') &
      d(j,1), int(d(j,2)), int(d(j,3)), int(d(j,4))
  enddo
  j = 1
  andate = d(j,2)
  antime = d(j,3)
  do j=1,nrows
    source = transfer(d(j,1),source)
    isrc = source_index(source)
    src_actual(isrc) = src_actual(isrc) + int(d(j,4))
  enddo
  deallocate(d)
endif
rc = ODB_cancel(h, 'sdupl_obs', poolno=poolno)

do i=1,ntypes
  write(io,*)'Processing obstype(s) ',obstype(:,i), ' : '//trim(cnames(i))
  if (.not. takethis_mask(i)) then
    write(io,*)'---> skipped due to DUPLMASK_'//trim(cnames(i))//' > 0'
    cycle
  endif

  colidx(:) = 0
  tol(:) = -1d0
  units(:) = ' '
  colname(jpcol_statid)    = 'statid@hdr'           ; tol(jpcol_statid)   = 0d0
  colname(jpcol_codetype)  = 'obschar.codetype@hdr' ; tol(jpcol_codetype) = 0d0
  colname(jpcol_lat)       = 'lat@hdr'              ; units(jpcol_lat)   = 'deg'
  colname(jpcol_lon)       = 'lon@hdr'              ; units(jpcol_lon)   = 'deg'
  colname(jpcol_time)      = 'time@hdr'             ; units(jpcol_time)  = 'sec'
  colname(jpcol_stalt)     = 'stalt@hdr'            ; units(jpcol_stalt) = 'm'
  colname(jpcol_date)      = 'date@hdr'             ; units(jpcol_date)  = 'days'
  colname(jpcol_subtype)   = 'subtype@hdr'
  colname(jpcol_duplseqno) = 'duplseqno_1@hdr'

  tol(jpcol_lat)   = tol_latlon(i)
  tol(jpcol_lon)   = tol_latlon(i)
  tol(jpcol_time)  = tol_time(i)
  tol(jpcol_stalt) = tol_stalt(i)

  temp_pilot_case = .FALSE.
  synop_case = .FALSE.
  use_statid = .FALSE.
  use_wmo = .FALSE.
  check_regions = .FALSE.

  if (cnames(i) == 'TEMP/PILOT') then
    temp_pilot_case = .TRUE.
    use_statid = .TRUE.
    use_wmo = .TRUE.
    check_regions = .TRUE.
    tol(jpcol_codetype) = 100000d0 ! Effectively ignore the codetype 
    ipkcols_start = 1         ! Use 'statid' as WMO-block number where possible
    ipkcols_end = npkcols - 4 ! disregard 'stalt', 'date', 'subtype', 'duplseqno[1]'
  else if (cnames(i) == 'DRIBU') then
    use_statid = .TRUE.
    use_wmo = .FALSE.
    check_regions = .FALSE.
    tol(jpcol_codetype) = 100000d0 ! Effectively ignore the codetype 
    ipkcols_start = 1         ! Use 'statid' as station id (not as WMO-block number)
    ipkcols_end = npkcols - 3 ! disregard 'date', 'subtype', 'duplseqno[1]'
  else if (cnames(i) == 'SYNOP') then
    synop_case = .TRUE.
    use_statid = .TRUE.
    use_wmo = .TRUE.
    check_regions = .TRUE.    ! But only land synops (subtype = 1 or 3)
    ipkcols_start = 1         ! Use 'statid' as WMO-block number for land synops
    ipkcols_end = npkcols - 4 ! disregard 'stalt', 'date', 'subtype', 'duplseqno[1]'
  else if (cnames(i) == 'SATOB') then
    ipkcols_start = 2         ! disregard 'statid' in dupl. set determination
    ipkcols_end = npkcols - 4 ! disregard 'stalt', 'date', 'subtype', 'duplseqno[1]'
  else if (cnames(i) == 'SATEM') then
    ipkcols_start = 2         ! disregard 'statid' in dupl. set determination
    ipkcols_end = npkcols - 4 ! disregard 'stalt', 'date', 'subtype', 'duplseqno[1]'
  else
    ipkcols_start = 2         ! disregard 'statid' in dupl. set determination
    ipkcols_end = npkcols - 3 ! disregard 'date', 'subtype', 'duplseqno[1]'
  endif

  rc = ODB_varindex(h, 'dupl_obs', colname(1:npkcols), colidx(1:npkcols))

!  do k=ipkcols_start,ipkcols_end
  do k=1,npkcols
    star = '>'
    if (k < ipkcols_start .or. k > ipkcols_end) star = ' '
    write(io,'(1x,i3,2x,a,1x,a,2x,i4,2x,f12.3,1x,a)') &
      k,star,colname(k),colidx(k),tol(k),units(k)
  enddo

  if (any(colidx(1:npkcols) <= 0)) then
    write(io,*) '***Error: Some column indices were zero or out of range'
    call exit(1)
  endif

  cvars(1:2)   = (/'$obstype1','$obstype2'/)
  zvalues(1:2) = obstype(1:2,i)
  rc = ODB_select(h, 'dupl_obs', &
                  nrows, ncols, nra, poolno=poolno, &
                  setvars=cvars(1:2), values=zvalues(1:2))

  if (outmode >= 1) write(io,*)'dupl_obs: nrows, ncols, nra=',nrows, ncols, nra

  if (nrows > 0) then
    !-- Create three ghost columns:
    ! #1 = time diff to the analysis time
    ! #2 = longitude in radians (to handle +180/-180 wraparound)
    ! #3 = for duplicate obs: index to its MASTER obs
    ! #4 = modified statid (T/P only): non-numeric => 0; numeric == as is

    if (use_statid) then
       ncols_duplchk = ncols + 4
    else
       ncols_duplchk = ncols + 3
    endif
    allocate(d(nra,0:ncols_duplchk))

    rc = ODB_get(h, 'dupl_obs', d(:,0:ncols), nrows, poolno=poolno)

    do j=1,nrows
      target_date = d(j,colidx(jpcol_date))
      target_time = d(j,colidx(jpcol_time))
      d(j,ncols+1) = ODB_tdiff(target_date, target_time, andate, antime)
    enddo
    colidx(jpcol_time) = ncols+1  ! now with time diffs

    if (use_statid) then
      do j=1,nrows
         statid = transfer(d(j,colidx(jpcol_statid)), statid)
         subtype = d(j,colidx(jpcol_subtype)) 
         zlat = d(j,colidx(jpcol_lat))
         zlon = d(j,colidx(jpcol_lon))

         d(j,ncols+4) = 0

         if (outmode >= 1) then
            if (statid == '   99999') then
               PLAT = zlat
               PLON = zlon
               IF (PLAT < 0) THEN
                 new_statid(1:1) = 's' ! stands for sOUTHERN HEMISPHERE
               ELSE
                 new_statid(1:1) = 'n' ! stands for nORTHERN HEMISPHERE
               ENDIF
               PLAT = ABS(PLAT)
               IPLAT = 10 * PLAT
               WRITE(new_statid(2:4),'(I3.3)') IPLAT
               IF (PLON < 0) THEN
                 new_statid(8:8) = 'w' ! stands for wESTERN BLOCK
               ELSE
                 new_statid(8:8) = 'e' ! stands for eASTERN BLOCK
               ENDIF
               PLON = ABS(PLON)
               IF (PLON < 100) THEN
                 IPLON = 10 * PLON
               ELSE
                 IPLON = PLON
               ENDIF
               WRITE(new_statid(5:7),'(I3.3)') IPLON
               write(io,'(1x,a,i3,a,2f10.2,a)') &
                '***Warning: statid=99999; subtype=',subtype, &
                ' (lat,lon)=',zlat,zlon,' ==> new statid="'//new_statid//'"'
            endif
         endif

         if ( statid(1:3) == '   ' .AND. statid /= '   99999' .AND. &
             (statid(4:4) >= '0' .and. statid(4:4) <= '9') .AND. &
             (statid(5:5) >= '0' .and. statid(5:5) <= '9') .AND. &
             (statid(6:6) >= '0' .and. statid(6:6) <= '9') .AND. &
             (statid(7:7) >= '0' .and. statid(7:7) <= '9') .AND. &
             (statid(8:8) >= '0' .and. statid(8:8) <= '9') ) then
           if (use_wmo) then
              ident = d(j,colidx(jpcol_statid))
              ref_statid = '   '//statid(4:5)//'000'
              if (check_regions .AND. ( &
                  (synop_case      .AND. ((subtype ==  1) .OR. (subtype ==   3))) .OR. &
                  (temp_pilot_case .AND. ((subtype == 91) .OR. (subtype == 101))))) then
                read(statid(4:5),*) iblk
                in_region = .FALSE.
                if (iblk >= blkreg_lo .AND. iblk <= blkreg_hi) then
                  do ii=1,wmoreg_count(iblk)
                    ireg = wmoreg(iblk,ii)
                    if (inreg(ireg,zlat,zlon)) then
                       in_region = .TRUE.
                       exit
                    endif
                  enddo
                endif
                if (.not.in_region) then
                   source = transfer(d(j,1), source)
                   write(io,*)'Station ident "'//statid// &
                     '" from source="'//source//'" assigned to a wrong region; subtype=',subtype
                   write(io,'(a14,2f8.2,a)') '  (lat,lon)=',zlat,zlon,&
                     ' should be found from region(s) :'
                   if (iblk >= blkreg_lo .AND. iblk <= blkreg_hi .AND. wmoreg_count(iblk) > 0) then
                      do ii=1,wmoreg_count(iblk)
                         ireg = wmoreg(iblk,ii)
                         write(io,'(12x,a,i1,a,a,2(" : (",2f8.2,")"))') &
                           '  Region#',ireg,' ==> ',&
                           wmoreg_name(ireg), &
                           latreg1(ireg), lonreg1(ireg), latreg2(ireg), lonreg2(ireg)
                      enddo
                      write(io,'(30x,a)') '... but actually found from region(s) :'
                      do ii=1,numreg
                         ireg = ii
                         if (inreg(ireg,zlat,zlon)) then
                             write(io,'(12x,a,i1,a,a,2(" : (",2f8.2,")"))') &
                               '  Region#',ireg,' ==> ',&
                               wmoreg_name(ireg), &
                               latreg1(ireg), lonreg1(ireg), latreg2(ireg), lonreg2(ireg)
                         endif
                      enddo
                   else
                      write(io,*)" Block# ",iblk," region not declared at all ?!"
                   endif
                   write(io,*)'==> This observation will NOT be passed to the assimilation'
                   duplseqno = -1
                   d(j,colidx(jpcol_duplseqno)) = duplseqno
                   zlat = 100000d0
                   d(j,colidx(jpcol_lat)) = zlat
                endif ! if (.not.in_region) then ...
              endif ! if (check_regions ...
              d(j,ncols+4) = transfer(ref_statid, d(j,ncols+4))
           else
              d(j,ncols+4) = d(j,colidx(jpcol_statid))
           endif ! if (use_wmo) then ...
         endif ! if ( statid(1:3) == '   ' .AND. ...
      enddo
      colidx(jpcol_statid) = ncols+4 ! now with modified station id
    endif

    do j=1,nrows ! fiddle with longitudes near +/-180
      if (d(j,colidx(jpcol_lon)) >=  180d0 - tol(jpcol_lon) * 0.5d0) then
        d(j,ncols+2) = 180d0
      else if (d(j,colidx(jpcol_lon)) <= -180d0 + tol(jpcol_lon) * 0.5d0) then
        d(j,ncols+2) = -180d0
      else
        d(j,ncols+2) = d(j,colidx(jpcol_lon))
      endif
    enddo
    colidx(jpcol_lon) = ncols+2  ! now with fiddled longitudes

    d(1:nrows,ncols+3) = 0 ! initialize: index to its MASTER obs.

    allocate(dupl_with(nrows))

    ndupl = dbg_duplchk(d(:,1:), nrows, ncols_duplchk, ipkcols_end-ipkcols_start+1, &
                        colidx(ipkcols_start:ipkcols_end), &
                        tol(ipkcols_start:ipkcols_end), dupl_with)
    
    if (outmode >= 1) write(io,*)'ndupl=',ndupl

    if (ndupl > 0) then
      call codb_trace(-1, 1, 'keysort:dupl_with', i, 1)

      allocate(idx(nrows))
      call keysort(rc, dupl_with, nrows, index=idx, init=.TRUE.)

      call codb_trace(-1, 0, 'keysort:dupl_with', i, 1)

      if (outmode >= 1) &
        write(io,1100)'      ','Prec','Source','Statid', 'Cls', &
                      'Seq#', 'Date', 'Time', 'NLEV', ' BDY', 'BFR', &
                      'OBT', 'CDT', 'SUB','BFT', 'RDB', &
                      'Ver','CreaDate','Time','DuplSqn','Lat','Lon','Stalt'

      allocate(set(nrows))

      set(:)%special = .FALSE.
      set(:)%size = 0
      do k=1,nrows
        kk = idx(k)
        duplseqno = d(kk,colidx(jpcol_duplseqno))
        if (duplseqno >= 0 .and. dupl_with(kk) > 0) then
          master = dupl_with(kk)
          if (d(master,colidx(jpcol_duplseqno)) == -1 .and. set(master)%size == 0) then
             write(io,*)'***Warning: Already invalidated obs. became a MASTER ?!'
             statid = transfer(d(master,colidx(jpcol_statid)), statid)
             subtype = d(master, colidx(jpcol_subtype))
             write(io,*)'*** Statid="'//statid//'", subtype=',subtype
          endif
          set(master)%size = set(master)%size + 1
        endif
      enddo

      set(:)%next = 0
      do k=1,nrows
        kk = idx(k)
        duplseqno = d(kk,colidx(jpcol_duplseqno))
        if (duplseqno >= 0 .and. dupl_with(kk) > 0) then
          master = dupl_with(kk)
          if (set(master)%next == 0) then
            allocate(set(master)%items(0:set(master)%size,set_t_size))
            j = 0
            set(master)%items(j,1) = master
            source = transfer(d(master,1), source)
            call get_prec(source, prec)
            set(master)%items(j,2) = prec
            numlev = d(master,7)
            set(master)%items(j,3) = numlev
            nbodies = d(master,8)
            set(master)%items(j,4) = nbodies
            seqno = d(master,4)
            set(master)%items(j,5) = seqno
            version = d(master,15)
            set(master)%items(j,6) = version
            creadate = d(master,16)
            set(master)%items(j,7) = creadate
            creatime = d(master,17)
            set(master)%items(j,8) = creatime
            set(master)%items(j,9) = d(master,2) ! statid
            iobt = d(master,10)
            set(master)%items(j,10) = iobt
            set(master)%items(j,11) = d(master,1) ! source
          endif
          set(master)%next = set(master)%next + 1
          j = set(master)%next
          set(master)%items(j,1) = kk
          source = transfer(d(kk,1), source)
          call get_prec(source, prec)
          set(master)%items(j,2) = prec
          numlev = d(kk,7)
          set(master)%items(j,3) = numlev
          nbodies = d(kk,8)
          set(master)%items(j,4) = nbodies
          seqno = d(kk,4)
          set(master)%items(j,5) = seqno
          version = d(kk,15)
          set(master)%items(j,6) = version
          creadate = d(kk,16)
          set(master)%items(j,7) = creadate
          creatime = d(kk,17)
          set(master)%items(j,8) = creatime
          set(master)%items(j,9) = d(kk,2) ! statid
          iobt = d(kk,10)
          set(master)%items(j,10) = iobt
          set(master)%items(j,11) = d(kk,1) ! source
        endif
      enddo
      
      deallocate(idx)

      call codb_trace(-1, 1, 'process:keysort', i, 1)

      mkey(1) = -3  ! weight to (max) no. of distinct press levels
      mkey(2) = -4  ! ..then (max) no. of bodies
      mkey(3) = +2  ! precedence index (the lower the better)
      mkey(4) = -6  ! version number (the higher the better)
      mkey(5) = -7  ! creation date (the higher the better)
      mkey(6) = -8  ! creation time (the higher the better)
      mkey(7) =  9  ! statid string ; artificial
      mkey(8) = -5  ! seqno (the higher the better) ; artificial

      do master=1,nrows
        if (set(master)%size > 0) then
          call keysort(rc, set(master)%items(0:,:), 1+set(master)%size, &
                       multikey=mkey(1:8))
        endif
      enddo

      call codb_trace(-1, 0, 'process:keysort', i, 1)

      do master=1,nrows
        if (set(master)%size > 0) then
          kk = set(master)%items(0,1)
          ref_iobt     = d(kk,10)
          ref_numlev   = d(kk,7)
          ref_nbodies  = d(kk,8)
          ref_version  = d(kk,15)
          ref_creadate = d(kk,16)
          ref_creatime = d(kk,17)
          ref_source = transfer(d(kk,1), ref_source)
          ref_statid = transfer(d(kk,2), ref_statid)

          set(master)%temp_pilot = .FALSE.
          if (temp_pilot_case) then
            do j=1,set(master)%size
              kk = set(master)%items(j,1)
              iobt = d(kk,10)
              set(master)%temp_pilot = set(master)%temp_pilot &
                 .OR. (ref_iobt /= iobt)
            enddo ! do j=1,set(master)%size
            if (.not.set(master)%temp_pilot) then
              if (outmode >= 2) then
                write(io,'(1x,a,2(2x,a8),1x,"#",i4)') &
                  '***Warning: TEMP/PILOT-mode switched OFF for ', &
                  ref_statid, ref_source, set(master)%size
              endif
            endif
          endif

          set(master)%special = .not.set(master)%temp_pilot
          do j=1,set(master)%size
            kk = set(master)%items(j,1)
            numlev = d(kk,7)
            nbodies = d(kk,8)
            set(master)%special = set(master)%special &
               .AND. (ref_numlev  == numlev) &
               .AND. (ref_nbodies == nbodies)
          enddo ! do j=1,set(master)%size

          duplseqno = 0
          do j=0,set(master)%size
            kk = set(master)%items(j,1)
            if (j > 0 .and. .not.set(master)%temp_pilot) &
              duplseqno = set(master)%items(0,5)
            d(kk,18) = duplseqno
            d(kk,ncols+3) = master
          enddo ! do j=0,set(master)%size
        endif
      enddo

      allocate(lcolput(ncols))
      lcolput(1:ncols) = .FALSE.
      lcolput(18)      = .TRUE.
      rc = ODB_put(h, 'dupl_obs', d(:,0:ncols), nrows, poolno=poolno, &
                   colput=lcolput(1:ncols))

      update_d = .FALSE.
      kdupl = 0
      do master=1,nrows
        if (set(master)%size <= 0) cycle
        if (set(master)%size > 0) kdupl = kdupl + 1
        reprint = .FALSE.
12345   continue ! re-print
        if (set(master)%size > 0) then
          if (outmode >= 1 .or. set(master)%special .or. set(master)%temp_pilot) then
            write(io,*) kdupl,' : Duplicate cluster of ',1+set(master)%size
            do j=0,set(master)%size
              kk = set(master)%items(j,1)
              source = transfer(d(kk,1), source)
              statid = transfer(d(kk,2), statid)
              subclass = d(kk,3)
              seqno = d(kk,4)
              prec = set(master)%items(j,2)
              idate = d(kk,5)
              itime = d(kk,6)
              numlev = d(kk,7)
              nbodies = d(kk,8)
              nbufr = d(kk,9)
              iobt = d(kk,10)
              icdt = d(kk,11)
              subtype = d(kk,12)
              bufrtype = d(kk,13)
              rdbtype = d(kk,14)
              version = d(kk,15)
              creadate = d(kk,16)
              creatime = d(kk,17)
              duplseqno = d(kk,18)
              if (duplseqno == 0) then
                 cstr='MASTER'
              else
                 cstr = ' slave'
              endif
              zlat = d(kk,19)
              zlon = d(kk,20)
              stalt = d(kk,21)
              write(io,1000)cstr,prec,source,statid, subclass, &
                            seqno, idate, itime, numlev, nbodies, nbufr, &
                            iobt, icdt, subtype, bufrtype, rdbtype, &
                            version, creadate, creatime, duplseqno, &
                            zlat, zlon, stalt
 1000         format(1x,a,2x,i4,2x,a8,2x,a8,2x,i3,2x,i8,2x,i8.8,2x,i6.6,2x,3i4,&
                    " (",i3,4(",",i3),") ",&
                    i3,1x,i8.8,1x,i6.6,1x,i10," (",f8.3,",",f8.3,") ",f10.3)
 1100         format(1x,a,2x,a4,2x,a8,2x,a8,2x,a3,2x,a8,2x,a8  ,2x,a6  ,2x,3a4,&
                    " (",a3,4(",",a3),") ",&
                    a3,1x,a8,1x,a6,a10,"  ",a8  ," ",a8  ,"  ",a10)
            enddo ! do j=0,set(master)%size
          endif
        endif

        if (set(master)%temp_pilot .and. .not.reprint) then
           ! Perform the second sort for TEMP/PILOTs
           ! This is to count the sum of TEMP & PILOT data in separate msgs

           mkey(1) = 11         ! source
           mkey(2) =  7         ! creation date
           mkey(3) =  8         ! creation time
           mkey(4) = 10         ! actual obstype (TEMP or PILOT)

           allocate(index_tp(0:set(master)%size)) ! index sort <=> do not destroy the orig. order

           call keysort(rc, set(master)%items(0:,:), 1+set(master)%size, &
                        multikey=mkey(1:4), &
                        index=index_tp(0:),init=.TRUE.)

           allocate(jjsave(1+set(master)%size))

           do jj=0,set(master)%size
              j = index_tp(jj) - 1

              kk = set(master)%items(j,1)

              source = transfer(d(kk,1), source)
              creadate = d(kk,16)
              creatime = d(kk,17)
              iobt = d(kk,10)

!--              write(io,*) '<1>jj,j,kk,source,...=',jj,j,kk,'"'//source//'"',creadate,creatime,iobt

              if (jj==0) then
                 !-- Initialize --
                 ref_creadate = creadate
                 ref_creatime = creatime
                 ref_source = source
                 ref_iobt = iobt
                 numlev_count = 0
                 nbodies_count = 0
                 jjlen = 0
              endif

              change = .FALSE.
              if (ref_creadate /= creadate .or. &
                  ref_creatime /= creatime .or. &
                  ref_source /= source) then
                 ref_creadate = creadate
                 ref_creatime = creatime
                 ref_source = source
                 change = .TRUE.
!--                 write(io,*) '<1> change; jjlen, jjsave(1:jjlen)=',jjlen,jjsave(1:jjlen)
              endif

              numlev = d(kk,7)
              nbodies = d(kk,8)

              if (change) then
                 do k=1,jjlen
                    kk = jjsave(k)
                    set(master)%items(kk,3) = numlev_count
                    set(master)%items(kk,4) = nbodies_count
                 enddo
                 numlev_count = 0
                 nbodies_count = 0
                 jjlen = 0
              endif

              jjlen = jjlen + 1
              jjsave(jjlen) = j

              numlev_count = numlev_count + numlev
              nbodies_count = nbodies_count + nbodies
              
              if (jj == set(master)%size) then
                 do k=1,jjlen
                    kk = jjsave(k)
                    set(master)%items(kk,3) = numlev_count
                    set(master)%items(kk,4) = nbodies_count
                 enddo
              endif
           enddo

           deallocate(jjsave)

           !-- Perform the third sort for TEMP/PILOTs
           ! This is to get the final ordering about which obs. to retain

           mkey(1) = -3  ! weight to (max) no. of distinct press levels
           mkey(2) = -4  ! ..then (max) no. of bodies
           mkey(3) = +2  ! precedence index (the lower the better)
           mkey(4) = 11  ! source
           mkey(5) = -6  ! version number (the higher the better)
           mkey(6) = 10  ! actual obstype (TEMP or PILOT)
           mkey(7) = -5  ! seqno (the higher the better) ; artificial

           call keysort(rc, set(master)%items(0:,:), 1+set(master)%size, &
                        multikey=mkey(1:7), &
                        index=index_tp(0:),init=.TRUE.)

           !-- In this method there is only ONE winner i.e. source (or often a pair)
           !   that contains most of the TEMP plus PILOTs
           !   In the event of draw, the higher precedence wins; or if still equal,
           !   then the highest sequence number wins

           duplseqno = 0
           different = .FALSE.
           do jj=0,set(master)%size
              j = index_tp(jj) - 1

              kk = set(master)%items(j,1)

              creadate = d(kk,16)
              creatime = d(kk,17)
              numlev = d(kk,7)
              nbodies = d(kk,8)

              if (jj==0) then
                 !-- Initialize --
                 ref_creadate = creadate
                 ref_creatime = creatime
                 ref_numlev = numlev
                 ref_nbodies = nbodies
                 duplseqno = set(master)%items(j,5)
              endif

              if (ref_creadate /= creadate .or. &
                  ref_creatime /= creatime .or. &
                  ref_numlev /= ref_numlev .or. &
                  ref_nbodies /= ref_nbodies) then
                 different = .TRUE.
              endif

              if (different) then
                 d(kk,18) = duplseqno  ! slave
              else
                 d(kk,18) = 0          ! MASTER
              endif
              d(kk,ncols+3) = master
           enddo
           if (different) update_d = .TRUE.

           deallocate(index_tp)

           reprint = .TRUE.
           if (reprint) then
              if (outmode >= 1) write(io,*) '==> Re-print of headers (TEMP/PILOT):'
              goto 12345
           endif

        else if (set(master)%special .and. .not.reprint) then
           !-- An ordinary case w/o TEMP/PILOT complexity
           duplseqno = set(master)%items(0,5)
           cvars(1) = '$duplseqno'
           zvalues(1) = duplseqno
           rc = ODB_select(h, 'bdupl_obs', &
                nbrows, nbcols, nbra, poolno=poolno, &
                setvars=cvars(1:1), values=zvalues(1:1))

           nbodies = nbrows/(1 + set(master)%size)
           if (outmode >= 2) write(0,*)'bdupl_obs: nbrows, nbcols, nbra, nbodies=',&
                                                   nbrows, nbcols, nbra, nbodies

           if (nbrows > 0) then
             allocate(b(nbra,0:nbcols))
             rc = ODB_get(h, 'bdupl_obs', b, nbrows, poolno=poolno)

             tol_press(1:2) = (/200d0, 10d0/)

             allocate(ref_press(nbodies))
             allocate(ref_varno(nbodies))
             allocate(ref_ppcode(nbodies))
             allocate(ref_vertco(nbodies))

             do kk=1,nbodies
               press  = b(kk,5)
               varno  = b(kk,6)
               ppcode = b(kk,12)
               vertco = b(kk,13)
               ref_press(kk) = press
               ref_varno(kk) = varno
               ref_ppcode(kk) = ppcode
               ref_vertco(kk) = vertco
             enddo

             reactivate = .FALSE.
             warning = .FALSE.
             ref_seqno = 0
             ref_master = set(master)%items(0,1)
             do kk=nbodies+1,nbrows
                iobt = b(kk,9)
                varno = b(kk,6)
                if (iobt == 1 .AND. varno == 110) cycle ! Surface pressure skipped
                j = mod(kk-1,nbodies)+1
                duplseqno = b(kk,7)
                press = b(kk,5)
                ppcode = b(kk,12)
                vertco = b(kk,13)
                seqno = b(kk,2)
                if (duplseqno > 0) then
                  if (varno == ref_varno(j)) then
                    if (iobt == 1 .and. abs(ppcode) /= abs(MDI) .and. &
                             ppcode > ref_ppcode(j)) then
                      b(kk,7) = -duplseqno  ! re-activate this obs.
                      if (outmode >= 2) &
                        write(io,*)'***Warning: Ref. PPCODE is smaller ==> change MASTER'
                      ref_seqno = seqno
                      jj = kk/nbodies
                      jj = set(master)%items(jj,1)
                      ref_master = jj
                      reactivate = .TRUE.
                    else if (vertco /= ref_vertco(j)) then
                      write(io,*)'***Warning: Ref. vert. coord. differs'
                      warning = .TRUE.
                    else if (abs(press - ref_press(j)) > tol_press(vertco)) then
                      b(kk,7) = -duplseqno  ! re-activate this obs.
                      reactivate = .TRUE.
                    endif
                  else
                    write(io,*)'***Warning: Reference varno ',ref_varno(j),&
                               ' mismatch. Found ',varno
                    warning = .TRUE.
                  endif
                endif
             enddo
             if (warning) ref_seqno = 0

             if (outmode >= 2 .or. reactivate .or. warning) then
               write(io,*) '*** Detailed examination of duplicate cluster#',kdupl,&
                           ' at seqno ',duplseqno,', size=',1+set(master)%size
               write(io,2100) 'Source','Seq#','Lat','Lon',&
                              'Pressure','Var','DuplSqn','Obsvalue',&
                              'OBT','CDT','SUB','PPCODE','Vertco','Stalt',&
                              'Statid'
 2100          format(1x,a8,1x,a8,"  ",a8,",",a8,"  ",&
                      a9,1x,a3,1x,a7,1x,a15,&
                      3(1x,a3),2(1x,a6),1x,a10,1x,a8)
               do kk=1,nbrows
                  source = transfer(b(kk,1), source)
                  seqno   = b(kk,2)
                  zlat    = b(kk,3)
                  zlon    = b(kk,4)
                  press   = b(kk,5)
                  varno   = b(kk,6)
                  duplseqno = b(kk,7)
                  obsvalue = b(kk,8)
                  iobt = b(kk,9)
                  icdt = b(kk,10)
                  subtype = b(kk,11)
                  ppcode = b(kk,12)
                  vertco = b(kk,13)
                  stalt = b(kk,14)
                  statid = transfer(b(kk,15), statid)
                  aux1 = b(kk,16)
                  if (abs(aux1) == abs(MDI)) then
                    write(io,2000) source, seqno, zlat, zlon, &
                                   press, varno, duplseqno, obsvalue, &
                                   iobt, icdt, subtype, &
                                   ppcode, vertco, stalt, &
                                   statid
                  else
                    write(io,2000) source, seqno, zlat, zlon, &
                                   press, varno, duplseqno, obsvalue, &
                                   iobt, icdt, subtype, &
                                   ppcode, vertco, stalt, &
                                   statid, aux1
                  endif
 2000             format(1x,a8,1x,i8," (",f8.3,",",f8.3,") ",&
                         f9.2,1x,i3,1x,i7,1x,e15.7,&
                         3(1x,i3),2(1x,i6),1x,f10.3,1x,a8,1x,e15.7)
               enddo
             endif ! if (outmode >= 2 .or. reactivate .or. warning) then ...

             if (reactivate) then
               if (ref_seqno > 0) then
                  do kk=1,nbrows
                     duplseqno = b(kk,7)
                     j = kk/nbodies
                     jj = set(master)%items(j,1)
                     if (duplseqno == 0) then ! change from MASTER to slave
                        d(jj,18) = ref_seqno
                        d(jj,ncols+3) = ref_master
                     else if (duplseqno < 0) then ! reset back to MASTER
                        d(jj,18) = 0
                        d(jj,ncols+3) = 0
                     else if (duplseqno > 0) then ! still remains as a slave
                        d(jj,18) = ref_seqno
                        d(jj,ncols+3) = ref_master
                     endif
                  enddo
               else
                  do kk=nbodies+1,nbrows
                     duplseqno = b(kk,7)
                     if (duplseqno < 0) then ! i.e. has been re-activated
                        j = kk/nbodies
                        jj = set(master)%items(j,1)
                        d(jj,18) = 0
                        d(jj,ncols+3) = 0
                     endif
                  enddo
               endif
               if (outmode >= 2) write(io,*) '==> Re-activations done'
               reprint = .TRUE.
               update_d = .TRUE.
             else
               if (outmode >= 2) write(io,*) '==> Not any obs. re-activated'
             endif

             rc = ODB_cancel(h, 'bdupl_obs', poolno=poolno)
             deallocate(b)

             deallocate(ref_press)
             deallocate(ref_varno)
             deallocate(ref_ppcode)
             deallocate(ref_vertco)

             if (reprint) then
                if (outmode >= 1) write(io,*) '==> Re-print of headers:'
                goto 12345
             endif
           endif ! if (nbrows > 0) then ...
        endif ! else if (set(master)%special .and. .not.reprint) then ...
      enddo

      do master=1,nrows
        if (set(master)%size > 0) then
          deallocate(set(master)%items)
        endif
      enddo
      deallocate(set)
    
      if (update_d) then
         if (outmode >= 1) &
           write(io,*)'*** Updating "dupl_obs" 2nd time (after re-activation) ...'
         rc = ODB_put(h, 'dupl_obs', d(:,0:ncols), nrows, poolno=poolno, &
                      colput=lcolput(1:ncols))
      endif

      deallocate(lcolput)

      do kk=1,nrows
         subtype = d(kk,12)
         duplseqno = d(kk,18)
         if (duplseqno > 0 .and. &
             subtype >= 0 .and. subtype <= nsubtypes) then
            source = transfer(d(kk,1),source)
            isrc = source_index(source)
            duplis(subtype,isrc) = duplis(subtype,isrc) + 1
            jj = d(kk,ncols+3)
            if (jj > 0) then
               source = transfer(d(jj,1),source)
               isrcmaster = source_index(source)
               duplismap(subtype,isrc,isrcmaster) = &
               duplismap(subtype,isrc,isrcmaster) + 1
            endif
         endif
      enddo
    endif ! if (ndupl > 0) then ...

    deallocate(d, dupl_with)
  endif

  rc = ODB_cancel(h, 'dupl_obs', poolno=poolno)
enddo

CONTAINS

FUNCTION TOLSEARCH(&
    &tol, v, &
    &ksta, kend, idx)&
    &RESULT(loc)
implicit none

INTEGER_M, intent(in)  :: ksta, kend
REAL_B, intent(in) :: tol, v(:)
INTEGER_M, intent(in), OPTIONAL :: idx(:)
INTEGER_M :: n, k, low, high, loc
REAL_B refval, value, delta, ztol

n = size(v)
if (present(idx)) n = min(n,size(idx))

loc = ksta

if (n <= 0) return
if (ksta > kend) return
if (ksta < 1 .or. ksta > n) return
if (kend < 1 .or. kend > n) return
if (tol < 0) return

low  = ksta
high = kend
ztol = tol

if (present(idx)) then
  refval = v(idx(low))
  do k=low+1,high
    delta = abs(refval-v(idx(k)))
    if (delta > ztol) then
      loc = k-1
      return
    endif
  enddo
else
  refval = v(low)
  do k=low+1,high
    delta = abs(refval-v(k))
    if (delta > ztol) then
      loc = k-1
      return
    endif
  enddo
endif

loc = high

END FUNCTION TOLSEARCH

#define GEN_DUPL_NAME       'dbg_duplchk'

FUNCTION DBG_DUPLCHK(&
    &a, nrows, ncols, npkcols,&
    &colidx, tol, dupl_with, idx)&
    &RESULT(ndupl)
USE odbshared, only : db_trace
implicit none
INTEGER_M, intent(in)     :: nrows, ncols, npkcols
INTEGER_M, intent(out)    :: dupl_with(:)
REAL_B, intent(inout) :: a(:,:)  ! Not actually updated (indexed sort)
INTEGER_M,  intent(in)    :: colidx(npkcols)
REAL_B, intent(in)    :: tol(npkcols)
INTEGER_M,intent(in),optional :: idx(:)

INTEGER_M :: cnt(nrows), info(5 + npkcols), index(nrows)
INTEGER_M :: icnt, iloc, inc, maxsweep, n, nra
INTEGER_M :: ndupl, kpkcols, isweep, rc, nhigh
INTEGER_M :: i,j,k,ii,jj,kk,iend,iii
REAL_B, allocatable :: atemp(:,:)
INTEGER_M, allocatable :: mkeys(:)
REAL_B toler
logical zerotol

zerotol = ALL(tol(:)<=0)
!if (zerotol) then
!  ndupl = GEN_DUPL0(&
!         a, nrows, ncols, npkcols,&
!         colidx, dupl_with, idx=idx)
!  return
!endif

ndupl = 0
dupl_with(:) = 0

kpkcols = npkcols
do jj=1,npkcols
  j = colidx(jj)
  if (j < 1 .or. j > ncols) kpkcols = kpkcols - 1
enddo

n = min(size(a,dim=1),nrows)
n = min(n,size(dupl_with))
if (present(idx)) n = min(n,size(idx))

if (db_trace) then
  info(1) = n
  info(2) = nrows
  info(3) = ncols
  info(4) = npkcols
  info(5) = kpkcols
  info(5 + 1:5 + npkcols) = colidx(npkcols)
  CALL cODB_trace(-1, 1,&
       GEN_DUPL_NAME,&
       info, size(info))
endif

if (kpkcols == 0) goto 9999
if (n < nrows) goto 9999

allocate(mkeys(kpkcols))
kk = 0
do jj=1,npkcols
  j = colidx(jj)
  if (j < 1 .or. j > ncols) cycle
  kk = kk + 1
  mkeys(kk) = j
enddo

if (kk > 0) then
  if (present(idx)) then
    do j=1,n
      index(j) = idx(j)
    enddo
  else
    do j=1,n
      index(j) = j
    enddo
  endif
  CALL keysort(rc, a, nrows, &
       key=mkeys(1),&
!       multikey=mkeys(1:kk),&
       index=index, init=.FALSE.,&
       method=1)
endif

deallocate(mkeys)

if (kk == 0) goto 9999
maxsweep = kk

!write(0,*) trim(GEN_DUPL_NAME)//': maxsweep=',maxsweep

cnt(:) = 0
isweep = 1
do jj=1,npkcols
  j = colidx(jj)
  if (j < 1 .or. j > ncols) cycle
!!  write(0,*)'atemp: start of sweep ',isweep,'; jj,j=',jj,j

  CALL cODB_trace(-1, 2,&
       trim(GEN_DUPL_NAME)//': jj=', &
       jj, 1)

  toler = tol(jj)

!  write(0,*) trim(GEN_DUPL_NAME)//' : jj, j, tol(jj)=',jj, j, tol(jj)

  ii = 1
  do while ( ii < nrows )
    iloc = -1
    if (isweep > 1) then
      icnt = cnt(ii)
      nhigh = min(ii+icnt-1,nrows)
      if (nhigh - ii + 1 > 2) then
        if (.not.allocated(atemp)) then
          nra = nrows + mod(nrows+1,2)
          allocate(atemp(nra,2))
!!          write(0,*)'atemp: allocated; ',nrows,nra,2,shape(atemp)
        endif
!!        write(0,*)'atemp: ii,nhigh=',ii,nhigh
        do iii=ii,nhigh
          atemp(iii,1) = a(index(iii),j)
          atemp(iii,2) = index(iii)
        enddo
!!        write(0,*)'atemp:  iii,atemp(ii:nhigh,1:2) in>'
!!        do iii=ii,nhigh
!!           write(0,*) iii,atemp(iii,1:2),index(iii),a(index(iii),j)
!!        enddo
        CALL keysort(rc, atemp(ii:nhigh,1:2), nhigh - ii + 1, key=1, method=1)
        do iii=ii,nhigh
          index(iii) = atemp(iii,2)
        enddo
!!        write(0,*)'atemp:  iii,atemp(ii:nhigh,1:2) out<'
!!        do iii=ii,nhigh
!!           write(0,*) iii,atemp(iii,1:2),index(iii),a(index(iii),j)
!!        enddo
      endif
    else
      icnt = 0
      nhigh = nrows
    endif

    if (ii < nhigh) then
      iloc = TOLSEARCH(&
             toler, a(1:nrows,j),&
             ii, nhigh, index)
    else
      iloc = ii
    endif

    icnt = iloc - ii + 1

!!    write(0,*) 'atemp: ii,nhigh,iloc,icnt=',ii,nhigh,iloc,icnt

!    if (isweep > 1 .and. icnt > 0) &
!      write(0,'(6i8)') isweep,ii,nhigh,iloc,cnt(ii),icnt

    cnt(ii) = icnt

    if (icnt > 1) then
      inc = 0
      iend = min(ii+icnt-1,nrows)
      do kk=ii+1,iend
         cnt(kk) = cnt(kk-1) - 1
         inc = inc + 1
      enddo
    else
      inc = 1
    endif
    inc = max(inc,1)

    ii = ii + inc
  enddo

!  write(0,*)'After sweep#',isweep,' : column#',j,toler
!  do kk=1,nrows
!    if (cnt(kk) > 0) then
!      write(0,'(2i10,2x,g13.7,2x,i10)') &
!       &       kk, index(kk), a(index(kk),j), cnt(kk)
!      if (cnt(kk) == 1 .and. kk < nrows) then
!        write(0,'(2i10,2x,g13.7,2x,i10," ***")') &
!         &       kk+1, index(kk+1), a(index(kk+1),j), cnt(kk+1)
!      endif
!    endif
!  enddo

  isweep = isweep + 1
enddo

do ii=1,nrows
  i = index(ii)
  icnt = cnt(ii)
  if (dupl_with(i) == 0 .and. icnt > 1) then
    nhigh = min(ii+icnt-1,nrows)
    do kk=ii+1,nhigh
      k = index(kk)
      dupl_with(k) = i
    enddo
  endif
enddo

ndupl = count(dupl_with(:) > 0)

!      write(0,*) trim(GEN_DUPL_NAME)//': No. of duplicates found =',ndupl
!      write(0,'((4i10))') &
!     &     (kk, index(kk), cnt(kk), dupl_with(index(kk)), &
!     &     kk=1,min(nrows,50))


9999 continue
!write(0,*) trim(GEN_DUPL_NAME)//': No. of duplicates found =',ndupl

if (allocated(atemp)) then
  deallocate(atemp)
!!  write(0,*)'atemp: deallocated'
endif

if (db_trace) then
  info(1) = nrows
  info(2) = nrows - ndupl
  info(3) = ndupl
  CALL cODB_trace(-1, 0, &
       GEN_DUPL_NAME,&
       info, 3)
endif

END FUNCTION DBG_DUPLCHK

#undef GEN_DUPL_NAME

end subroutine duplobs

!--------------------------------------------------------------------------

subroutine get_prec(source, prec)
implicit none
character(len=*), intent(in) :: source
INTEGER_M, intent(out) :: prec
INTEGER_M, parameter :: big = 2147483647
#include "srcs.h"
INTEGER_M j
INTEGER_M, save :: sprec(0:nsrcs) = (/&
               3, &
               4,          6,          6 ,          6,          1, &
               1,         -1,         -1 ,          7,          8, &
               8,          8,          5 ,          5,          5, &
               5,        big,          9 ,         10,         11, &
              12,         12,         12 ,          2/)
prec = big
do j=0,nsrcs
  if (srcs(j) == source) then
    prec = sprec(j) 
    return
  endif
enddo
end subroutine get_prec

!--------------------------------------------------------------------------

function source_index(source) result(isrc)
implicit none
character(len=*), intent(in) :: source
#include "srcs.h"
INTEGER_M isrc, j
isrc = -1
do j=0,nsrcs
  if (srcs(j) == source) then
    isrc = j
    return
  endif
enddo
end function source_index

!--------------------------------------------------------------------------

subroutine parse_arg(io, param, j, numargs, errflg, rc)
implicit none
character(len=*), intent(inout) :: param
INTEGER_M, intent(inout) :: j, errflg
INTEGER_M, intent(in)    :: io, numargs
INTEGER_M, intent(out)   :: rc
rc = 0
if (len_trim(param) > 2) then
  param = param(3:)
else
  if (j < numargs) then
    j = j + 1
    call getarg(j, param)
  else
    write(io,*)'parse_arg: Unrecognized argument "'//trim(param)//'"'
    errflg = errflg + 1
    rc = errflg
  endif
endif
end subroutine parse_arg
