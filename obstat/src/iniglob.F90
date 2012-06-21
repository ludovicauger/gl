subroutine iniglob

  ! set program global runtime parameters (here, from the namelist)
  ! and define the obs data structure (used to interface data i/o codes
  ! with the statistics code)

use globvar
use obsdata
implicit none
integer k1,k2,k3,jj
real ztime,zzz
character*100 cbufrcfgFname   ! old name for ccodecfgFname


! namelist variables must be declared in module globvar
namelist/namobstat/ctitle, &
         cfbFname,cstatoutFname,cstatinFname,cgenecfgFname, &
         cbufrcfgFname,ccodecfgFname,cstat2Fname, &
         lrecycle,lupdstat,lprthard,lplot,lfixaxes,lmerge, &
         loldrms,loverlay,lstdev,lwhiskers,lasciidump,lbindump,lsavemem, &
         lplotisol,lplotempty,clayout,minpop,iverb,imaxread,cobsformat,&
         odbfiletype,humminlev,lodbstat,lwrbufrtypes

ztiny=sqrt(tiny(zzz))  ! globvar constant initialization (smallest real)
zhuge=sqrt(huge(zzz))  ! globvar constant initialization (big real)

    ! initialize timers

call system_clock(k1,k2,k3)
if (k3/=0) then
  ztime=float(k1)/float(k2)
else
  ztime=0.
endif
ztfirst=ztime
ztprev=ztime
timhard=0.
timsoft=0.
timread=0.
timdeco=0.

    ! read namelist variables

print*,'iniglob:Reading namelist file _namelist'

! set defaults
ctitle='untitled'
cfbFname='fbconv'
cstatoutFname='stat.out'
cstatinFname='stat.in'
cstat2Fname='none'
cgenecfgFname='general.cfg'
cbufrcfgFname='undef'
ccodecfgFname='bufrcodes.cfg'
lrecycle=.false.
lmerge=.false.
lupdstat=.true.
lprthard=.true.
lplot=.true.
lfixaxes=.false.
loldrms=.false.
loverlay=.false.
lstdev=.false.
lwhiskers=.true.
lasciidump=.false.
lbindump=.false.
lodbstat=.false.
lwrbufrtypes=.true.
lsavemem=.true.
lplotisol=.true.
lplotempty=.false.
humminlev=300.
clayout='A4'
minpop=3
iverb=1
imaxread=999999999
cobsformat='undefined'
odbfiletype='undefined'

iunit=67
iunitairs=68

! read namelist
open(iunit,file='_namelist')
read(iunit,nml=namobstat)
close(iunit)

if (cbufrcfgFname/='undef') &
      ccodecfgFname=cbufrcfgFname   !use old name for backwards compatibility

print*,'iniglob: Input namelist values :'
print*,'iniglob:ctitle=',trim(ctitle)
print*,'iniglob:cfbFname=',trim(cfbFname)
print*,'iniglob:cstatoutFname=',trim(cstatoutFname)
print*,'iniglob:cstatinFname =',trim(cstatinFname)
print*,'iniglob:cstat2Fname =',trim(cstat2Fname)
print*,'iniglob:cgenecfgFname=',trim(cgenecfgFname)
print*,'iniglob:cbufrcfgFname=',trim(cbufrcfgFname)
print*,'iniglob:ccodecfgFname=',trim(ccodecfgFname)
print*,'iniglob:lrecycle=',lrecycle
print*,'iniglob:lmerge=',lmerge
print*,'iniglob:lupdstat=',lupdstat
print*,'iniglob:lprthard=',lprthard
print*,'iniglob:lplot=',lplot
print*,'iniglob:lfixaxes=',lfixaxes
print*,'iniglob:loldrms=',loldrms
print*,'iniglob:loverlay=',loverlay
print*,'iniglob:lstdev=',lstdev
print*,'iniglob:lwhiskers=',lwhiskers
print*,'iniglob:lasciidump=',lasciidump
print*,'iniglob:lbindump=',lbindump
print*,'iniglob:lsavemem=',lsavemem
print*,'iniglob:lplotisol=',lplotisol
print*,'iniglob:lplotempty=',lplotempty
print*,'iniglob:humminlev=',humminlev
print*,'iniglob:lodbstat=',lodbstat
print*,'iniglob:lwrbufrtypes=',lwrbufrtypes
print*,'iniglob:clayout=',clayout
print*,'iniglob:minpop=',minpop
print*,'iniglob:iverb=',iverb
print*,'iniglob:imaxread=',imaxread
print*,'iniglob:cobsformat=',cobsformat
print*,'iniglob:odbfiletype=',odbfiletype
print*,' '

if (minpop<1) call abor1('iniglob: minpop must be at least 1')
if ((clayout/='A3').and.(clayout/='A4').and.(clayout/='EPS')) &
                  call abor1('iniglob: unrecognized layout option')
! Adjust 'undefined' value to encoding
select case (cobsformat)
  case('BUFR')
    nindef=2147483647
    rindef=1.7E38
  case('ODB')
    nindef=2147483647
    rindef=-real(nindef)
  case('CMA')
    nindef=2147483647
    rindef=-real(nindef)
  case default
    if(lupdstat) call abor1('obstat: unrecognized obs format')
end select

!! Setup obs pointers EXACTLY like in module obsdata with their comments !!

print*,'iniglob:Setting up pointers of obs feedback items'
irtyp =1 
cobit(1)='report type'
idtyp =2 
cobit(2)='datum parameter code'
irins =3 
cobit(3)='report instrument/sensor type'
irlat =4 
cobit(4)='report latitude'
irlon =5 
cobit(5)='report longitude'
idpre =6 
cobit(6)='datum vertical coordinate'
irtim =7 
cobit(7)='report time (hours)'
idval =8 
cobit(8)='datum observed value'
ifgdp =9 
cobit(9)='background departure o-b'
iandp =10
cobit(10)='analysis departure o-a'
iober =11
cobit(11)='observation standard error'
ifger =12
cobit(12)='background standard error'
il1dp =13
cobit(13)='lo-res departure update 1'
ih1dp =14
cobit(14)='hi-res departure update 1'
il2dp =15
cobit(15)='lo-res departure update 2'
ipbgr =16
cobit(16)='probability of gross error'
ipval =17
cobit(17)='range of possible values'
idsta =18
cobit(18)='datum status (bits 27-30)'
irsta =19
cobit(19)='report status (bits 27-30)'
irevt =20
cobit(20)='report/blk events (17+15bits)'
irspe =21
cobit(21)='report-type specific events'
idflg =22
cobit(22)='datum flags (4+4+4+4bits 16-31)'
idevt =23
cobit(23)='datum events (bits 4-30)'
idspe =24
cobit(24)='datum-type specific information'
ibcor =25
cobit(25)='bias correction of obs'
idate =26
cobit(26)='date yyyymmdd'
istid =27
cobit(27)='integer station ID'
! These are virtual items, computed only in updsoft
iubfg =28
cobit(28)='background dept (no bias cor.) o-b'
iwind =29
cobit(29)='wind speed'
inccv =30
cobit(30)='incremental convergence'
ibent =31
cobit(31)='Bennett''s diagnostic'
iafit =32
cobit(32)='normalised analysis fit'
ivir4 =33
cobit(33)='relative humidity'

! Preinitialize obsdata array dimensions to reasonable values.
nfbkdim=10000   ! for zfbk
print*,'iniglob:presetting fbk max data number per set=',nfbkdim
nfbmessdim=10000  ! for zfbmess
print*,'iniglob:presetting fbk max data number per message=',nfbmessdim
nrobsdim=1000000     ! for robsar
print*,'iniglob:presetting robsar buffer length=',nrobsdim

if (lasciidump) then
  print*,'iniglob:opening file dump.txt'
  open(iundumpa,file='dump.txt')
  write(iundumpa,'(''#GEO'')')
  write(iundumpa,'(''#DATA'')')
endif
if (lbindump) then
  print*,'iniglob:opening file dump.bin'
  open(iundumpb,file='dump.bin')
endif

if (iverb>0) then
  do jj=1,nbfbk
    print*,'iniglob:',jj,'  ',cobit(jj)
  enddo
endif
print*,' '

lendfile=.false.

write(6,*) 'iunitairs ' ,iunitairs

end
