subroutine iniglob

  ! set program global runtime parameters (here, from the namelist)
  ! and define the obs data structure (used to interface data i/o codes
  ! with the statistics code)

use globvar
use obsdata
use msgpass
implicit none
integer k1,k2,k3,jj,iloc
integer imodoro
integer irtyp_item, idtyp_item, irins_item, irlat_item, irlon_item
integer idpre_item, irtim_item, idval_item, ifgdp_item, iandp_item
integer iober_item, ifger_item, il1dp_item, ih1dp_item, il2dp_item
integer ipbgr_item, ipval_item, ibcor_item, idate_item, istid_item
integer ibcctrl_item, idsta_item, irsta_item, irevt_item, irspe_item
integer idflg_item, idevt_item, iubfg_item, iwind_item, inccv_item
integer ibent_item, iafit_item, ihbhr_item, isoe_item, ibfit_item
integer iarfit_item, ibrfit_item
real ztime,zzz
character(len=100) cbufrcfgFname   ! old name for ccodecfgFname
character(len=10) CL_myproc
character(len=80) CL_filename

! namelist variables must be declared in module globvar
namelist/namobstat/ctitle, &
         cfbFname,cstatoutFname,cstatinFname,cgenecfgFname, &
         cbufrcfgFname,ccodecfgFname,cstat2Fname, &
         lrecycle,lupdstat,lprthard,lplot,lfixaxes,lfixflex,lmerge,lgeowrite, &
         loldrms,loverlay,lstdev,lwhiskers,lasciidump,lbindump,lsavemem, &
         lplotisol,lplotempty,clayout,minpop,iverb,imaxread,idatecycle, &
	 cobsformat,odbfiletype,humminlev,lodbstat,lwrbufrtypes, &
	 odsnorth,odssouth,odseast,odswest,odsflagfilter,ctovsornot, &
         lplotbias, lplotairsbias, lodswrite, lscatterwrite,lhovwrite, &
         lwmobufr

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
ctovsornot='not_tovs'
lrecycle=.false.
lmerge=.false.
lgeowrite=.false.
if (nproc > 1) lmerge=.false.
lupdstat=.true.
lprthard=.true.
lplot=.true.
if (nproc > 1) lplot=.false.
lfixaxes=.false.
lfixflex=.true.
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
lplotbias=.true.
lplotairsbias=.false.
lodswrite=.true.
lscatterwrite=.true.
lhovwrite=.false.
lwmobufr=.true.
lplothistbias=.false.
humminlev=70.
clayout='A4'
minpop=5
iverb=1
imaxread=999999999
idatecycle=1900010100
cobsformat='undefined'
odbfiletype='undf'
odsnorth=-999.
odssouth=-999.
odseast=-999.
odswest=-999.
odsflagfilter=-999

iunit=67
iunitairs=68

! read namelist
open(iunit,file='_namelist')
read(iunit,nml=namobstat)
close(iunit)

if (cbufrcfgFname/='undef') &
      ccodecfgFname=cbufrcfgFname   !use old name for backwards compatibility

if (myproc==1) then
  print*,'iniglob: Input namelist values :'
  print*,'iniglob:ctitle=',trim(ctitle)
  print*,'iniglob:cfbFname=',trim(cfbFname)
  print*,'iniglob:cstatoutFname=',trim(cstatoutFname)
  print*,'iniglob:cstatinFname =',trim(cstatinFname)
  print*,'iniglob:cstat2Fname =',trim(cstat2Fname)
  print*,'iniglob:cgenecfgFname=',trim(cgenecfgFname)
  print*,'iniglob:cbufrcfgFname=',trim(cbufrcfgFname)
  print*,'iniglob:ccodecfgFname=',trim(ccodecfgFname)
  print*,'iniglob:ctovsornot=',trim(ctovsornot)
  print*,'iniglob:lrecycle=',lrecycle
  print*,'iniglob:lmerge=',lmerge
  print*,'iniglob:lgeowrite=',lgeowrite
  print*,'iniglob:lupdstat=',lupdstat
  print*,'iniglob:lprthard=',lprthard
  print*,'iniglob:lplot=',lplot
  print*,'iniglob:lfixaxes=',lfixaxes
  print*,'iniglob:lfixflex=',lfixflex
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
  print*,'iniglob:lplotbias=',lplotbias
  print*,'iniglob:lplotairsbias=',lplotairsbias
  print*,'iniglob:lodswrite=',lodswrite
  print*,'iniglob:lscatterwrite=',lscatterwrite
  print*,'iniglob:lwmobufr=',lwmobufr
  print*,'iniglob:lwrbufrtypes=',lwrbufrtypes
  print*,'iniglob:clayout=',clayout
  print*,'iniglob:minpop=',minpop
  print*,'iniglob:iverb=',iverb
  print*,'iniglob:imaxread=',imaxread
  print*,'iniglob:idatecycle=',idatecycle
  print*,'iniglob:cobsformat=',cobsformat
  print*,'iniglob:odbfiletype=',odbfiletype
  print*,'iniglob:odsnorth=',odsnorth
  print*,'iniglob:odssouth=',odssouth
  print*,'iniglob:odseast=',odseast
  print*,'iniglob:odswest=',odswest
  print*,'iniglob:odsflagfilter=',odsflagfilter
  print*,' '
endif

if (nproc > 1 .and. lplot) then
  if (myproc == 1) print*,'iniglob:Plot-option not supported in parallel mode => turned OFF'
  lplot=.false.
endif

if (nproc > 1 .and. lmerge) then
  if (myproc == 1) print*,'iniglob:Merge-option not supported in parallel mode => turned OFF'
  lmerge=.false.
endif

if (minpop<1) call abor1('iniglob: minpop must be at least 1')
if ((clayout/='A3').and.(clayout/='A4').and.(clayout/='EPS')) &
                  call abor1('iniglob: unrecognized layout option')
! Adjust 'undefined' value to encoding
select case (cobsformat)
  case('BUFR')
    nindef=2147483647   ! 2**31-1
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
!! It is expected that all real variables are first in the ODB request,
!! followed by all the integer requests. This allows obstat to be run 
!! at 32 bit real precision in order to save space.
!! The variables nbfbk_real, nbfbk_int and nvirtual that control
!! dimensioning of rfbk and mfbk in odbread are calcuted in this 
!! routine based on the assumption that this real, integer and 
!! virtual data split rule is conformed to.

! ifbkloc links the item number with the location in the rfbk and mfbk files

print*,'iniglob:Setting up pointers of obs feedback items'

! Over-dimension cobit and ifbkloc
if (allocated(cobit)) deallocate(cobit)
allocate (cobit(10000))
allocate (ifbkloc(10000))

cobit(:)='Undefined item'
ifbkloc(:)=nindef

iloc=0
! idtyp is varno@body      SQL location  1
idtyp_item =2
iloc=iloc+1
idtyp=iloc 
cobit(idtyp_item)='datum parameter code'
ifbkloc(idtyp_item)=iloc

! irlat is lat@hdr , converted to degrees      SQL location  2
irlat_item =4 
iloc=iloc+1
irlat=iloc
cobit(irlat_item)='report latitude'
ifbkloc(irlat_item)=iloc

! irlon is lon@hdr , converted to degrees      SQL location  3
irlon_item =5 
iloc=iloc+1
irlon=iloc
cobit(irlon_item)='report longitude'
ifbkloc(irlon_item)=iloc

! idpre is press@body, with some doctoring      SQL location  4
idpre_item =6 
iloc=iloc+1
idpre=iloc
cobit(idpre_item)='datum vertical coordinate'
ifbkloc(idpre_item)=iloc

! idval is obsvalue@body      SQL location  5
idval_item =8 
iloc=iloc+1
idval=iloc
cobit(idval_item)='datum observed value'
ifbkloc(idval_item)=iloc

! ifgdp is fg_depar@body      SQL location  6
ifgdp_item =9
iloc=iloc+1
ifgdp=iloc
cobit(ifgdp_item)='background departure o-b'
ifbkloc(ifgdp_item)=iloc

! iandp is an_depar@body      SQL location  7
iandp_item =10
iloc=iloc+1
iandp=iloc
cobit(iandp_item)='analysis departure o-a'
ifbkloc(iandp_item)=iloc

! iober is obs_error@errstat      SQL location  8
iober_item =11
iloc=iloc+1
iober =iloc
cobit(iober_item)='observation standard error'
ifbkloc(iober_item)=iloc

! ifger is fg_error@errstat      SQL location  9
ifger_item =12
iloc=iloc+1
ifger=iloc
cobit(ifger_item)='background standard error'
ifbkloc(ifger_item)=iloc

! il1dp is lores[1]@update      SQL location 10
il1dp_item =13
iloc=iloc+1
il1dp=iloc
cobit(il1dp_item)='lo-res departure update 1'
ifbkloc(il1dp_item)=iloc

! ih1dp is hires[1]@update      SQL location 11
ih1dp_item =14
iloc=iloc+1
ih1dp=iloc
cobit(ih1dp_item)='hi-res departure update 1'
ifbkloc(ih1dp_item)=iloc

! il2dp is lores[2]@update      SQL location 12
il2dp_item =15
iloc=iloc+1
il2dp=iloc
cobit(il2dp_item)='lo-res departure update 2'
ifbkloc(il2dp_item)=iloc

! ipbgr is fg_check_1@update      SQL location 13
ipbgr_item =16
iloc=iloc+1
ipbgr=iloc
cobit(ipbgr_item)='probability of gross error'
ifbkloc(ipbgr_item)=iloc

! ipval is fg_check_2@update      SQL location 14
ipval_item =17
iloc=iloc+1
ipval=iloc
cobit(ipval_item)='range of possible values'
ifbkloc(ipval_item)=iloc

! ibcor is biascorr@body      SQL location 15
ibcor_item =18
iloc=iloc+1
ibcor=iloc
cobit(ibcor_item)='bias correction of obs'
ifbkloc(ibcor_item)=iloc

! istid is statid@hdr (only usable if rfbk is 64-bit)      SQL location 16
istid_item =20
iloc=iloc+1
istid=iloc
cobit(istid_item)='integer station ID'
ifbkloc(istid_item)=iloc

! Variational bias correction of obs is biasctrl@body      SQL location 17
ibcctrl_item=21
iloc=iloc+1
ibcctrl=iloc
cobit(ibcctrl_item)='Variational bias correction of obs'
ifbkloc(ibcctrl_item)=iloc

if (ctovsornot(1:4)=='reo3' .or. ctovsornot(1:4)=='REO3') then
  ! Solar elevation is solar_elevation@hdr      SQL location 18
  ! Only retrieved for ozone data, otherwise missing data indicator
  isoe_item=34
  iloc=iloc+1
  isoe=iloc
  cobit(isoe_item)='Solar elevation'
  ifbkloc(isoe_item)=iloc
else
  isoe_item=nindef
  isoe=nindef
endif

nbfbk_real=iloc
print*,'iniglob:Calculated nbfbk_real=',nbfbk_real


! Integer part of ODB request follows here  ----------------------- 

! irtyp is the obstype extracted below from codetype@hdr    SQL location 19
irtyp_item =1 
iloc=iloc+1
irtyp=iloc 
cobit(irtyp_item)='report type'
ifbkloc(irtyp_item)=iloc

! irins is generated below using codetype@hdr and sensor@hdr    SQL location 20
irins_item =3 
iloc=iloc+1
irins=iloc
cobit(irins_item)='report instrument/sensor type'
ifbkloc(irins_item)=iloc

! irtim is time@hdr, converted    SQL location 21
irtim_item =7 
iloc=iloc+1
irtim=iloc
cobit(irtim_item)='report time (hours)'
ifbkloc(irtim_item)=iloc

! idate is date@hdr    SQL location 22
idate_item =19
iloc=iloc+1
idate=iloc
cobit(idate_item)='date yyyymmdd'
ifbkloc(idate_item)=iloc

! idsta is status@body , shifted    SQL location 23
idsta_item =22
iloc=iloc+1
idsta=iloc
cobit(idsta_item)='datum status (bits 27-30)'
ifbkloc(idsta_item)=iloc

! irsta is status@hdr  , shifted    SQL location 24
irsta_item =23
iloc=iloc+1
irsta=iloc
cobit(irsta_item)='report status (bits 27-30)'
ifbkloc(irsta_item)=iloc

! irevt is event1@hdr  , shifted    SQL location 25
irevt_item =24
iloc=iloc+1
irevt=iloc
cobit(irevt_item)='report/blk events (17+15bits)'
ifbkloc(irevt_item)=iloc

! irspe is rdbflag@hdr (probably inconsistent with BUFR processing)    SQL location 26
irspe_item =25
iloc=iloc+1
irspe=iloc
cobit(irspe_item)='report-type specific events'
ifbkloc(irspe_item)=iloc

! idflg is anflag@body     SQL location 27
idflg_item =26
iloc=iloc+1
idflg=iloc
cobit(idflg_item)='datum flags (4+4+4+4bits 16-31)'
ifbkloc(idflg_item)=iloc

! idevt is event1@body , shifted    SQL location 28
idevt_item =27
iloc=iloc+1
idevt=iloc
cobit(idevt_item)='datum events (bits 4-30)'
ifbkloc(idevt_item)=iloc

nbfbk_int=iloc-nbfbk_real 

print*,'iniglob:Calculated nbfbk_int=',nbfbk_int


! These are virtual items, computed only in updsoft. They are not
! read from ODB.

iubfg_item =28
iloc=iloc+1
iubfg=iloc
cobit(iubfg_item)='background dept (no bias cor.) o-b'
ifbkloc(iubfg_item)=iloc

iwind_item =29
iloc=iloc+1
iwind=iloc
cobit(iwind_item)='wind speed'
ifbkloc(iwind_item)=iloc

inccv_item =30
iloc=iloc+1
inccv=iloc
cobit(inccv_item)='incremental convergence'
ifbkloc(inccv_item)=iloc

ibent_item =31
iloc=iloc+1
ibent=iloc
cobit(ibent_item)='Bennett''s diagnostic'
ifbkloc(ibent_item)=iloc

iafit_item =32
iloc=iloc+1
iafit=iloc
cobit(iafit_item)='normalised analysis fit'
ifbkloc(iafit_item)=iloc

ihbhr_item =33
iloc=iloc+1
ihbhr=iloc
cobit(ihbhr_item)='sqrt(HBH+R)'
ifbkloc(ihbhr_item)=iloc

ibfit_item =35
iloc=iloc+1
ibfit=iloc
cobit(ibfit_item)='normalised background fit'
ifbkloc(ibfit_item)=iloc

iarfit_item =36
iloc=iloc+1
iarfit=iloc
cobit(iarfit_item)='relative analysis fit (%)'
ifbkloc(iarfit_item)=iloc

ibrfit_item =37
iloc=iloc+1
ibrfit=iloc
cobit(ibrfit_item)='relative background fit (%)'
ifbkloc(ibrfit_item)=iloc

nvirtual=iloc-nbfbk_real-nbfbk_int

print*,'iniglob:Calculated nvirtual=',nvirtual

! Preinitialize obsdata array dimensions to reasonable values.
nfbkdim=10000   ! for mfbk/rfbk
print*,'iniglob:presetting fbk max data number per set=',nfbkdim
nfbmessdim=10000  ! for mfbmess/rfbmess
print*,'iniglob:presetting fbk max data number per message=',nfbmessdim
nrobsdim=1000000     ! for robsar
print*,'iniglob:presetting robsar buffer length=',nrobsdim

!write(CL_myproc,*) myproc
CL_myproc=TRANSFER(myproc,CL_myproc)
CL_myproc = adjustl(trim(CL_myproc))

if (lasciidump) then
  CL_filename = 'dump.txt.'//trim(CL_myproc)
  print*,'iniglob:opening file '//trim(CL_filename)
  open(iundumpa,file=trim(CL_filename))
  write(iundumpa,'(''#GEO'')')
  write(iundumpa,'(''#DATA'')')
endif

if (lbindump) then
  CL_filename = 'dump.bin.'//trim(CL_myproc)
  print*,'iniglob:opening file '//trim(CL_filename)
  open(iundumpb,file=trim(CL_filename))
endif

if (iverb>0.and.myproc==1) then
  do jj=1,nbfbk_real+nbfbk_int
    print*,'iniglob:',jj,'  ',ifbkloc(jj), cobit(jj)
  enddo
endif
print*,' '

lendfile=.false.

print*,'iunitairs ' ,iunitairs

end
 
    
