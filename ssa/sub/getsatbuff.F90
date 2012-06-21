subroutine getsatbuff

! Read SSMI gridded ice concentration data

#include "tsmbkind.h"

use parobs   ,only : jp_intlen
use yomiod   ,only : nout,nstderr
use yomssmi_ice  ,only : ssmiobs,jpsvars,jpmaxssmi,nssmiobs,&
 & jpslon,jpslat,jpsobs,jpsort
use yomsst   ,only : nssmidates,mssmidates,mssmisatid
USE ecsort   ,only : keysort
implicit none


INTEGER_M,parameter :: jpsup=9,jpsec0=3,jpsec1=52,jpsec2=64,jpsec3=4,&
 &jpsec4=2,jpbufl=8192
INTEGER_M,parameter :: jpelem=25
INTEGER_M,parameter :: jpvals1=20000

INTEGER_M ibuff(jpbufl),isup(jpsup),isec0(jpsec0),&
 &      isec1(jpsec1),isec2(jpsec2),isec3(jpsec3),isec4(jpsec4)
REAL_B zvalue(jpvals1),zvdata(jpelem,512)
equivalence (zvdata,zvalue)
character*64 clname(jpelem)
character*24 clunit(jpelem)
character*80 clval(jpvals1)
character*8 clecf,cldate

INTEGER_M inobs,in,jecf,idays,iunit,iret
INTEGER_M ibuff_len,ibufl,ik,ipar,jk
REAL_B zlon,zlat
INTEGER_M irc,iminloc(1),imaxloc(1),j,iday_list
REAL_B zrvind

!       Set up input params

zrvind = 1.7e38_JPRB
inobs = 0
in = 0
idays = nssmidates
write(nout,*)'getsatbuff : no of ssmi dates=',nssmidates
iday_list = 15
open(iday_list,file='day_list')
do jecf=1,idays
  read(iday_list,*) mssmidates(jecf)
  write(nout,*)'getsatbuff : date',jecf,' = ',mssmidates(jecf)
enddo
close(iday_list) 
call flush(nout)
allocate(ssmiobs(jpsvars,jpmaxssmi))
write(nstderr,*)'getsatbuff:shape(ssmiobs) ',shape(ssmiobs)
do jecf=1,idays
  write(cldate,'(i1)')jecf
  clecf = 'b'//cldate
  call pbopen (iunit,clecf ,'r',iret)
  if (iret /= 0) then
    write(nstderr,*)'getsatbuff:pbopen returns ',trim(clecf),' ',iret
    call endrun
  endif
  ibuff_len = size(ibuff)*jp_intlen
  do
    call pbbufr(iunit,ibuff,ibuff_len,ibufl,iret)
    if (iret == -1) exit  ! No more buffer messages
    if (iret /= 0) then
      write(nstderr,*)'getsatbuff:pbbufr returns ',trim(clecf),' ',iret
      call endrun
    endif
    ibufl = ibufl/jp_intlen+1
    zvalue(:) = zrvind
    call bufrex(ibufl,ibuff,isup,isec0,isec1,isec2,isec3,isec4,&
     &          jpelem,clname,clunit,jpvals1,zvalue,clval,iret)
    if (iret /= 0) then
      write(nstderr,*)'getsatbuff: error bufrex return code= ',iret
      call endrun
    endif

    ik = isup(6)
    ipar = 18 
    do jk=1,ik
      zlat = zvdata(9,jk)
      zlon = zvdata(10,jk)
      in = in+1
      if(zvdata(ipar,jk) < 101.0 .and. zvdata(ipar,jk) >= 0.0)then
        if(zlat > 30.0 .or. zlat < -40)then
          inobs = inobs+1
          if(inobs <= jpmaxssmi) then
            ssmiobs(jpslat,inobs) = zlat
            ssmiobs(jpslon,inobs) = zlon
            ssmiobs(jpsobs,inobs) = zvdata(ipar,jk)
            ssmiobs(jpsort,inobs) = 100000.0*zlat+zlon
          else
            write(nstderr,*)'getsatbuff: Too many ssmi observations'
            call endrun
          endif
        endif
      endif
    enddo
  enddo
  if(zvdata(1,1) == zrvind) then
    mssmisatid(jecf) = 222
  else
    mssmisatid(jecf) = zvdata(1,1)
  endif
enddo

nssmiobs = inobs
ssmiobs(:,inobs+1:jpmaxssmi) = huge(ssmiobs)
write(nout,*)'getsatbuff: no of "observations" found ',nssmiobs
call flush(nout)
call KEYSORT(irc, ssmiobs, nssmiobs, key=jpsort, transposed=.TRUE.)
write(nout,*)'getsatbuff: Finished sorting'

iminloc = minloc(ssmiobs(jpslat,1:inobs))
imaxloc = maxloc(ssmiobs(jpslat,1:inobs))
write(nout,*)'min and max latitude ',&
 iminloc(1),ssmiobs(jpslat,iminloc(1)),imaxloc(1),ssmiobs(jpslat,imaxloc(1))
iminloc = minloc(ssmiobs(jpslon,1:inobs))
imaxloc = maxloc(ssmiobs(jpslon,1:inobs))
write(nout,*)'min and max longitude ',&
 iminloc(1),ssmiobs(jpslon,iminloc(1)),imaxloc(1),ssmiobs(jpslon,imaxloc(1))

iminloc = minloc(ssmiobs(jpsobs,1:inobs))
imaxloc = maxloc(ssmiobs(jpsobs,1:inobs))
write(nout,*)'min and max value ',&
 iminloc(1),ssmiobs(jpsobs,iminloc(1)),imaxloc(1),ssmiobs(jpsobs,imaxloc(1))
call flush(nout)

return
END
