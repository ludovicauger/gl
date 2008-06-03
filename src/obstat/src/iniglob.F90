subroutine iniglob

  ! set program global runtime parameters (here, from the namelist)
  ! and define the obs data structure (used to interface data i/o codes
  ! with the statistics code)

  ! Modifications (starting with cycle 33t0)
  ! 20080212 P. Poli        Add press_rl in the list of default items
  ! 20080215 P. Poli        Add support for IASI
  ! 20080416 P. Poli        Add support for RADAR WIND

use globvar
use obsdata
use msgpass
implicit none
integer k1,k2,k3,jj,iloc,isql
integer imodoro
integer irtyp_item, idtyp_item, irins_item, irlat_item, irlon_item
integer idpre_item, irtim_item, idval_item, ifgdp_item, iandp_item
integer iober_item, ifger_item, il1dp_item, ih1dp_item, il2dp_item
integer ipbgr_item, ipval_item, ibcor_item, idate_item, istid_item
integer ibcctrl_item, idprl_item, idsta_item, irsta_item, irevt_item, irspe_item
integer idflg_item, idevt_item, iubfg_item, iwind_item, inccv_item
integer ibent_item, iafit_item, ihbhr_item, isoe_item, ibfit_item
integer iarfit_item, ibrfit_item, ifov_item, ian_sens_item, ielev_item, iazim_item
integer isigoest_item, isigbest_item, isigaest_item
real ztime,zzz
character(len=100) cbufrcfgFname   ! old name for ccodecfgFname
character(len=10) CL_myproc
character(len=80) CL_filename

! namelist variables must be declared in module globvar
namelist/namobstat/ctitle, &
         cfbFname,cstatoutFname,cstatinFname,cgenecfgFname, &
         cbufrcfgFname,ccodecfgFname,cstat2Fname, &
         lrecycle,lupdstat,lprthard,lplot,lfixaxes,lfixflex,lmerge,lwritestat,lgeowrite, &
         loldrms,loverlay,lstdev,lwhiskers,lasciidump,lbindump,lsavemem, &
         lplotisol,lplotempty,clayout,minpop,iverb,imaxread,idatecycle, &
	 cobsformat,odbfiletype,humminlev,lodbstat,lwrbufrtypes, &
	 odsnorth,odssouth,odseast,odswest,odsflagfilter,ctovsornot, &
         lplotbias,lplotobs,lplotairsbias,lodswrite,lscatterwrite,lhovwrite, &
         lwmobufr,laddglobal,lplotglobal,lrunningmean,nstar,lplothistbias,lslimsql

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
lwritestat=.true.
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
lplotobs=.false.
lplotairsbias=.false.
lodswrite=.true.
lscatterwrite=.false.
lhovwrite=.false.
lwmobufr=.true.
laddglobal=.false.
lplotglobal=.false.
lplothistbias=.false.
lrunningmean=.false.
lslimsql=.false.
nstar=60
humminlev=70.
clayout='A4'
minpop=5
iverb=1
imaxread=999999999
idatecycle=1900010100
cobsformat='undefined'
odbfiletype='undef'
odsnorth=-999.
odssouth=-999.
odseast=-999.
odswest=-999.
odsflagfilter=-999

iunit=67
iunitairs=68
iunitiasi=70
igeoid=69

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
  print*,'iniglob:lwritestat=',lwritestat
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
  print*,'iniglob:lplotobs=',lplotobs
  print*,'iniglob:lplotairsbias=',lplotairsbias
  print*,'iniglob:lodswrite=',lodswrite
  print*,'iniglob:lscatterwrite=',lscatterwrite
  print*,'iniglob:lwmobufr=',lwmobufr
  print*,'iniglob:lrunningmean=',lrunningmean
  print*,'iniglob:lplothistbias=',lplothistbias
  if (lrunningmean) print*,'iniglob:nstar=',nstar
  print*,'iniglob:laddglobal=',laddglobal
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
endif

lera40= (trim(ctovsornot)=='era40' .or. trim(ctovsornot)=='ERA40') 
if (myproc ==1) then
  print*,'iniglob:lslimsql=',lslimsql
  print*,'iniglob:lera40=',lera40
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

! Over-dimension cobit, ifbkloc and isqlloc
if (allocated(cobit)) deallocate(cobit)
allocate (cobit(10000))
allocate (ifbkloc(10000))
allocate (isqlloc(10000))

cobit(:)='Undefined item'
ifbkloc(:)=nindef
isqlloc(:)=nindef

iloc=0
! idtyp is varno@body      SQL location  1
idtyp_item =2
iloc=iloc+1
idtyp=iloc 
cobit(idtyp_item)='datum parameter code'
ifbkloc(idtyp_item)=iloc
isqlloc(iloc)=idtyp_item

! irlat is lat@hdr , converted to degrees      SQL location  2
irlat_item =4 
iloc=iloc+1
irlat=iloc
cobit(irlat_item)='report latitude'
ifbkloc(irlat_item)=iloc
isqlloc(iloc)=irlat_item

! irlon is lon@hdr , converted to degrees      SQL location  3
irlon_item =5 
iloc=iloc+1
irlon=iloc
cobit(irlon_item)='report longitude'
ifbkloc(irlon_item)=iloc
isqlloc(iloc)=irlon_item

! idpre is press@body, with some doctoring      SQL location  4
idpre_item =6 
iloc=iloc+1
idpre=iloc
cobit(idpre_item)='datum vertical coordinate'
ifbkloc(idpre_item)=iloc
isqlloc(iloc)=idpre_item

! idval is obsvalue@body      SQL location  5
idval_item =8 
iloc=iloc+1
idval=iloc
cobit(idval_item)='datum observed value'
ifbkloc(idval_item)=iloc
isqlloc(iloc)=idval_item

! ifgdp is fg_depar@body      SQL location  6
ifgdp_item =9
iloc=iloc+1
ifgdp=iloc
cobit(ifgdp_item)='background departure o-b'
ifbkloc(ifgdp_item)=iloc
isqlloc(iloc)=ifgdp_item

! iandp is an_depar@body      SQL location  7
iandp_item =10
iloc=iloc+1
iandp=iloc
cobit(iandp_item)='analysis departure o-a'
ifbkloc(iandp_item)=iloc
isqlloc(iloc)=iandp_item

! iober is obs_error@errstat      SQL location  8
iober_item =11
iloc=iloc+1
iober =iloc
cobit(iober_item)='observation standard error'
ifbkloc(iober_item)=iloc
isqlloc(iloc)=iober_item

! ifger is fg_error@errstat      SQL location  9
ifger_item =12
iloc=iloc+1
ifger=iloc
cobit(ifger_item)='background standard error'
ifbkloc(ifger_item)=iloc
isqlloc(iloc)=ifger_item

! The update tables and fg_check words are not available 

if (.not.(lslimsql.or.lera40)) then

  ! il1dp is lores[1]@update      
  il1dp_item =13
  iloc=iloc+1
  il1dp=iloc
  cobit(il1dp_item)='lo-res departure update 1'
  ifbkloc(il1dp_item)=iloc
  isqlloc(iloc)=il1dp_item
  
  ! ih1dp is hires[1]@update      
  ih1dp_item =14
  iloc=iloc+1
  ih1dp=iloc
  cobit(ih1dp_item)='hi-res departure update 1'
  ifbkloc(ih1dp_item)=iloc
  isqlloc(iloc)=ih1dp_item
  
  ! il2dp is lores[2]@update      
  il2dp_item =15
  iloc=iloc+1
  il2dp=iloc
  cobit(il2dp_item)='lo-res departure update 2'
  ifbkloc(il2dp_item)=iloc
  isqlloc(iloc)=il2dp_item
  
  ! ipbgr is fg_check_1@update   
  ipbgr_item =16
  iloc=iloc+1
  ipbgr=iloc
  cobit(ipbgr_item)='probability of gross error'
  ifbkloc(ipbgr_item)=iloc
  isqlloc(iloc)=ipbgr_item
  
  ! ipval is fg_check_2@update  
  ipval_item =17
  iloc=iloc+1
  ipval=iloc
  cobit(ipval_item)='range of possible values'
  ifbkloc(ipval_item)=iloc
  isqlloc(iloc)=ipval_item

else
  il1dp_item = nindef
  il1dp = nindef
  ih1dp_item = nindef
  ih1dp = nindef
  il2dp_item = nindef
  il2dp = nindef
  ipbgr_item = nindef
  ipbgr = nindef
  ipval_item = nindef
  ipval = nindef
endif

! ibcor is biascorr@body    
ibcor_item =18
iloc=iloc+1
ibcor=iloc
cobit(ibcor_item)='bias correction of obs'
ifbkloc(ibcor_item)=iloc
isqlloc(iloc)=ibcor_item

! istid is statid@hdr (only usable if rfbk is 64-bit)  
istid_item =20
iloc=iloc+1
istid=iloc
cobit(istid_item)='integer station ID'
ifbkloc(istid_item)=iloc
isqlloc(iloc)=istid_item

if (.not.lera40) then
  ! Variational bias correction of obs is biasctrl@body     
  ibcctrl_item=21
  iloc=iloc+1
  ibcctrl=iloc
  cobit(ibcctrl_item)='Variational bias correction of obs'
  ifbkloc(ibcctrl_item)=iloc
  isqlloc(iloc)=ibcctrl_item
else
  ibcctrl_item = nindef
  ibcctrl = nindef
endif

if (ctovsornot(1:4)=='reo3' .or. ctovsornot(1:4)=='REO3') then
  ! Solar elevation is solar_elevation@hdr      SQL location 18 
  ! Only retrieved for ozone data, otherwise missing data indicator
  isoe_item=34
  iloc=iloc+1
  isoe=iloc
  cobit(isoe_item)='Solar elevation'
  ifbkloc(isoe_item)=iloc
  isqlloc(iloc)=isoe_item
else
  isoe_item=nindef
  isoe=nindef
endif

if (.not.lupdstat .or. ctovsornot(1:4)=='tovs' .or. ctovsornot(1:4)=='TOVS') then
  ! Field of view (fov)  fov@atovs      SQL location 18 
  ! Only retrieved for radiance data, otherwise missing data indicator
  ifov_item=38
  iloc=iloc+1
  ifov=iloc
  cobit(ifov_item)='Field of view'
  ifbkloc(ifov_item)=iloc
  isqlloc(iloc)=ifov_item
else
  ifov_item=nindef
  ifov=nindef
endif
! Analysis sensitivity to observations is an_sens_obs    SQL location 19
!!!!!!!!!! ian_sens_item=42
!!!!!!!!!! iloc=iloc+1
!!!!!!!!!! ian_sens=iloc
!!!!!!!!!! cobit(ian_sens_item)='anal sensitivity'
!!!!!!!!!! ifbkloc(ian_sens_item)=iloc
!!!!!!!!!! isqlloc(iloc)=ian_sens_item

! idprl is press_rl@body, with some doctoring      SQL location  4
idprl_item = 43
iloc=iloc+1
idprl=iloc
cobit(idprl_item)='datum 2nd vertical coordinate'
ifbkloc(idprl_item)=iloc
isqlloc(iloc)=idprl_item

if (ctovsornot(1:5)=='radwd' .or. ctovsornot(1:5)=='RADWD') then
  ! Radar elevation: only retrieved for radar data, otherwise missing data indicator
  ielev_item=44
  iloc=iloc+1
  ielev=iloc
  cobit(ielev_item)='radar elevation'
  ifbkloc(ielev_item)=iloc
  isqlloc(iloc)=ielev_item
else
  ielev_item=nindef
  ielev=nindef
endif

if (ctovsornot(1:5)=='radwd' .or. ctovsornot(1:5)=='RADWD') then
  ! Radar azimuth: only retrieved for radar data, otherwise missing data indicator
  iazim_item=45
  iloc=iloc+1
  iazim=iloc
  cobit(iazim_item)='radar azimuth'
  ifbkloc(iazim_item)=iloc
  isqlloc(iloc)=iazim_item
else
  iazim_item=nindef
  iazim=nindef
endif

nbfbk_real=iloc
print*,'iniglob:Calculated nbfbk_real=',nbfbk_real


! Integer part of ODB request follows here  ----------------------- 

! irtyp is the obstype extracted below from codetype@hdr    SQL location nbfbk_real+1
irtyp_item =1 
iloc=iloc+1
irtyp=iloc 
cobit(irtyp_item)='report type'
ifbkloc(irtyp_item)=iloc
isqlloc(iloc)=irtyp_item

! irins is generated below using codetype@hdr and sensor@hdr    SQL location nbfbk_real+2
irins_item =3 
iloc=iloc+1
irins=iloc
cobit(irins_item)='report instrument/sensor type'
ifbkloc(irins_item)=iloc
isqlloc(iloc)=irins_item

! irtim is time@hdr, converted    SQL location nbfbk_real+3
irtim_item =7 
iloc=iloc+1
irtim=iloc
cobit(irtim_item)='report time (hours)'
ifbkloc(irtim_item)=iloc
isqlloc(iloc)=irtim_item

! idate is date@hdr    SQL location nbfbk_real+4
idate_item =19
iloc=iloc+1
idate=iloc
cobit(idate_item)='date yyyymmdd'
ifbkloc(idate_item)=iloc
isqlloc(iloc)=idate_item

! idsta is status@body , shifted    SQL location nbfbk_real+5
idsta_item =22
iloc=iloc+1
idsta=iloc
cobit(idsta_item)='datum status (bits 27-30)'
ifbkloc(idsta_item)=iloc
isqlloc(iloc)=idsta_item

! irsta is status@hdr  , shifted    SQL location nbfbk_real+6
irsta_item =23
iloc=iloc+1
irsta=iloc
cobit(irsta_item)='report status (bits 27-30)'
ifbkloc(irsta_item)=iloc
isqlloc(iloc)=irsta_item

! irevt is event1@hdr  , shifted    SQL location nbfbk_real+7
irevt_item =24
iloc=iloc+1
irevt=iloc
cobit(irevt_item)='report/blk events (17+15bits)'
ifbkloc(irevt_item)=iloc
isqlloc(iloc)=irevt_item

! irspe is rdbflag@hdr (probably inconsistent with BUFR processing)    SQL location nbfbk_real+8
irspe_item =25
iloc=iloc+1
irspe=iloc
cobit(irspe_item)='report-type specific events'
ifbkloc(irspe_item)=iloc
isqlloc(iloc)=irspe_item

! idflg is anflag@body     SQL location nbfbk_real+9
idflg_item =26
iloc=iloc+1
idflg=iloc
cobit(idflg_item)='datum flags (4+4+4+4bits 16-31)'
ifbkloc(idflg_item)=iloc
isqlloc(iloc)=idflg_item

! idevt is event1@body , shifted    SQL location nbfbk_real+10
idevt_item =27
iloc=iloc+1
idevt=iloc
cobit(idevt_item)='datum events (bits 4-30)'
ifbkloc(idevt_item)=iloc
isqlloc(iloc)=idevt_item

nbfbk_int=iloc-nbfbk_real 

print*,'iniglob:Calculated nbfbk_int=',nbfbk_int


! These are virtual items, computed only in updsoft. They are not
! read from ODB. So no isqlloc() is available.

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

isigoest_item =38
iloc=iloc+1
isigoest=iloc
cobit(isigoest_item)='est obs std error'
ifbkloc(isigoest_item)=iloc

isigbest_item =39
iloc=iloc+1
isigbest=iloc
cobit(isigbest_item)='est bkg std error'
ifbkloc(isigbest_item)=iloc

isigaest_item =40
iloc=iloc+1
isigaest=iloc
cobit(isigaest_item)='est ana std error'
ifbkloc(isigaest_item)=iloc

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

if (iverb>=0.and.myproc==1 .and. .not.(lplot.or.lmerge)) then
  print*,'iniglob:      sql location    item      content '
  do jj=1,nbfbk_real+nbfbk_int
    isql=isqlloc(jj)
    print*,'iniglob:',jj,isql, '    ',trim(cobit(isql))
  enddo
endif
print*,' '

lendfile=.false.

print*,'iunitairs ' ,iunitairs
print*,'iunitiasi ' ,iunitiasi

end
 
    
