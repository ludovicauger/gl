subroutine iniglob

  ! set program global runtime parameters (here, from the namelist)
  ! and define the obs data structure (used to interface data i/o codes
  ! with the statistics code)
  ! Modifications:
  ! 10/2006: P. Poli	:added Desroziers estimated obs,bkg, and analysis errors
  ! 07/2008: M. Dahoui	:added  production of statistics grided GRIB fields


use globvar
use obsdata
use msgpass
implicit none
integer k1,k2,k3,jj,iloc,isql
integer imodoro
real ztime,zzz
character(len=100) cbufrcfgFname   ! old name for ccodecfgFname
character(len=10) CL_myproc
character(len=80) CL_filename

! namelist variables must be declared in module globvar
namelist/namobstat/ctitle,cexpver,cclass,cstream, &
         cfbFname,cuserFname,cstatoutFname,cstatinFname,cgenecfgFname,&
         cbufrcfgFname,ccodecfgFname,cstat2Fname,cuserFbInterface, &
         lrecycle,lupdstat,lprthard,lplot,lfixaxes,lfloatxaxis,lwarning, &
         lmerge,lfilter,lwritestat,lgeowrite,lfrequencyaxis, &
         loldrms,loverlay,lstdev,lwhiskers,lasciidump,lbindump,lsavemem, &
         lplotisol,lplotempty,clayout,minpop,iverb,imaxread,idatecycle, &
         cobsformat,odbfiletype,humminlev,lodbstat,lwrbufrtypes, &
         odsnorth,odssouth,odseast,odswest,odsflagfilter,ctovsornot, &
         lplotbias,lplotobs,lplotairsbias,lodswrite,lscatterwrite,lhovwrite, &
         lwmobufr,laddglobal,lplotglobal,lrunningmean,nstar,lplothistbias, &
         lslimsql,lplotiasibias,lplotcrisbias,loghistogram,ldatastream,lcoverage,lalldata,&
         lgeogrib_norm,lgrib_chan_split,lgenopt,lalarm,lupdsoft,&
         lscaling,lminute,lwrsoftdefk8,&
         gpsvertbin,hsris_plot,hsris_band_split,lnanqcheck,period_4d,&
         window_length_4d,window_offset_4d,lnetcdf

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

if (myproc==1) print*,'iniglob:Reading namelist file _namelist'

! set defaults
ctitle='untitled'
cfbFname='fbconv'
cuserFname='user_conv'
cstatoutFname='stat.out'
cstatinFname='stat.in'
cstat2Fname='none'
cgenecfgFname='general.cfg'
cbufrcfgFname='undef'
ccodecfgFname='bufrcodes.cfg'
cuserFbInterface='data_interface'
ctovsornot='not_tovs'
lrecycle=.false.
lmerge=.false.
lfilter=.false.
lwritestat=.true.
lgeowrite=.false.
if (nproc > 1) then
  lmerge=.false.
  lfilter=.false.
endif
lupdstat=.true.
lupdsoft=.true.
lscaling=.true.
lprthard=.true.
lplot=.true.
if (nproc > 1) lplot=.false.
lfixaxes=.false.
lfrequencyaxis=.false.
lfloatxaxis=.false.
lwarning=.true.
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
lplotiasibias=.false.
lplotcrisbias=.false.
loghistogram=.false.
ldatastream=.false.
ldatastream=.true.
lodswrite=.true.
lscatterwrite=.false.
lhovwrite=.false.
lwmobufr=.true.
laddglobal=.false.
lplotglobal=.false.
lplothistbias=.false.
lrunningmean=.false.
lcoverage=.false.
lgeogrib_norm=.true.
lgrib_chan_split=.false.
lslimsql=.false.
lalldata=.false.
lgenopt=.true.
lalarm=.false.
lminute=.false.
lwrsoftdefk8=.false.
lnetcdf=.false.
gpsvertbin=1000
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
hsris_plot=3
hsris_band_split=.true.
lnanqcheck=.false.

period_4d=12        
window_length_4d=12  
window_offset_4d=3 

iunit=67
iunitairs=68
igeoid=69
iunitiasi=70
iunitcris=72

! read namelist
open(iunit,file='_namelist')
read(iunit,nml=namobstat)
close(iunit)

if (lminute) then
 period_4d=period_4d*60                ! convert hours to minutes
 window_length_4d=window_length_4d*60  ! convert hours to minutes
 window_offset_4d=window_offset_4d*60  ! convert hours to minutes
endif

if (cbufrcfgFname/='undef') &
      ccodecfgFname=cbufrcfgFname   !use old name for backwards compatibility

if (myproc==1) then
  print*,'iniglob: Input namelist values :'
  print*,'    ctitle=',trim(ctitle)
  print*,'    cfbFname=',trim(cfbFname)
  print*,'    cuserFname=',trim(cuserFname)
  print*,'    cstatoutFname=',trim(cstatoutFname)
  print*,'    cstatinFname =',trim(cstatinFname)
  print*,'    cstat2Fname =',trim(cstat2Fname)
  print*,'    cgenecfgFname=',trim(cgenecfgFname)
  print*,'    cbufrcfgFname=',trim(cbufrcfgFname)
  print*,'    ccodecfgFname=',trim(ccodecfgFname)
  print*,'    cuserFbInterface=',trim(cuserFbInterface)
  print*,'    ctovsornot=',trim(ctovsornot)
  print*,'    lalldata=',lalldata
  print*,'    lgenopt=',lgenopt
  print*,'    lalarm=',lalarm
  print*,'    lrecycle=',lrecycle,'     lmerge=',lmerge,'     lwritestat=',lwritestat,'  lgeowrite=',lgeowrite
  print*,'    lupdstat=',lupdstat,'     lprthard=',lprthard,'   lplot=',lplot,'       lfixaxes=',lfixaxes
  print*,'    lfloatxaxis=',lfloatxaxis,'   lwarning=',lwarning,'   loldrms=',loldrms,'     loverlay=',loverlay
  print*,'    lstdev=',lstdev,'       lwhiskers=',lwhiskers,'  lasciidump=',lasciidump,'  lbindump=',lbindump
  print*,'    lsavemem=',lsavemem,'     lplotisol=',lplotisol,'  lplotempty=',lplotempty,'  lwrbufrtypes=',lwrbufrtypes
  print*,'    lodbstat=',lodbstat,'     lplotbias=',lplotbias,'  lplotobs=',lplotobs,'    lplotairsbias=',lplotairsbias
  print*,'    lplotiasibias=',lplotiasibias,'lodswrite=',lodswrite,'  lscatterwrite=',lscatterwrite,'lwmobufr=',lwmobufr
  print*,'    lrunningmean=',lrunningmean,' lplothistbias=',lplothistbias,' laddglobal=',laddglobal,' clayout=',clayout
  print*,'    loghistogram=',loghistogram,' ldatastream=',ldatastream, '  lfilter=',lfilter
  print*,'    minpop=',minpop,'    iverb=',iverb
  print*,'    imaxread=',imaxread,'    idatecycle=',idatecycle, 'hsris_plot=',hsris_plot
  print*,'    period_4d=',period_4d,'   window_length_4d=',window_length_4d,'   window_offset_4d=',window_offset_4d
  if (odsnorth>-998. .or. odssouth>-998.) &
    & print*,'    odsnorth=',odsnorth,'    odssouth=',odssouth
  if (odseast>-998. .or. odswest>-998. .or. odsflagfilter>-998.) &
    & print*,'    odseast=',odseast,'    odswest=',odswest,'    odsflagfilter=',odsflagfilter
  print*,'    humminlev=',humminlev
  if (lrunningmean) print*,'    nstar=',nstar
endif

lera40= (trim(ctovsornot)=='era40') 
if (myproc ==1) then
  print*,'    cobsformat=',cobsformat,'    odbfiletype=',odbfiletype
  print*,'    lslimsql=',lslimsql,'    lera40=',lera40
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

if (nproc > 1 .and. lfilter) then
  if (myproc == 1) print*,'iniglob:filter-option not supported in parallel mode => turned OFF'
  lfilter=.false.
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
  case('USER')
    nindef=2147483647
    rindef=-real(nindef)
  case default
    if(lupdstat) call abor1('obstat: unrecognized obs format')
end select

! All data option is currently not available for BUFR
if (cobsformat/='ODB') then
  lalldata=.false.
endif

call iniitemloc

! Preinitialize obsdata array dimensions to reasonable values.
nfbkdim=10000   ! for mfbk/rfbk
if (iverb>0) print*,'iniglob:presetting fbk max data number per set=',nfbkdim
nfbmessdim=10000  ! for mfbmess/rfbmess
if (iverb>0) print*,'iniglob:presetting fbk max data number per message=',nfbmessdim
nrobsdim=1000000     ! for robsar
if (iverb>0) print*,'iniglob:presetting robsar buffer length=',nrobsdim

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

if (iverb>=0 .and. .not.(lplot.or.lmerge.or.lfilter)) then
  if (myproc==1) print*,'iniglob:      sql location    item      content '
  do jj=1,nbfbk_real+nbfbk_int
    isql=isqlloc(jj)
    if (myproc==1) print*,'iniglob:',jj,isql, '    ',trim(cobit(isql))
  enddo
endif
if (myproc==1) print*,' '

lendfile=.false.

if (iverb>0) print*,'iunitairs ' ,iunitairs

end
 
    
