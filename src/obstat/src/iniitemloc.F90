subroutine iniitemloc

  ! set pointers that links the item location in the obstat code to the
  ! location in the odb sql and BUFR feedback


use globvar
use msgpass
use obsdata

implicit none
integer iloc

!! Setup obs pointers EXACTLY like in module obsdata with their comments !!
!! It is expected that all real variables are first in the ODB request,
!! followed by all the integer requests. This allows obstat to be run 
!! at 32 bit real precision in order to save space.
!! The variables nbfbk_real, nbfbk_int and nvirtual that control
!! dimensioning of rfbk and mfbk in odbread are calcuted in this 
!! routine based on the assumption that this real, integer and 
!! virtual data split rule is conformed to.

! ifbkloc links the item number with the location in the rfbk and mfbk files

if (iverb>0 .and. myproc==1) print*,'iniitemloc:Setting up pointers of obs feedback items'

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
cobit(iober_item)='obs std error'
ifbkloc(iober_item)=iloc
isqlloc(iloc)=iober_item

! ifger is fg_error@errstat      SQL location  9
ifger_item =12
iloc=iloc+1
ifger=iloc
cobit(ifger_item)='bkg std error'
ifbkloc(ifger_item)=iloc
isqlloc(iloc)=ifger_item

! The update tables and fg_check words are not available 

if (.not.(lslimsql.or.lera40)) then

  ! il1dp is final@update_1
  il1dp_item =13
  iloc=iloc+1
  il1dp=iloc
  cobit(il1dp_item)='lo-res ana departure update 1'
  ifbkloc(il1dp_item)=iloc
  isqlloc(iloc)=il1dp_item
  
  ! ih1dp is hires@update_2     
  ih1dp_item =14
  iloc=iloc+1
  ih1dp=iloc
  cobit(ih1dp_item)='hi-res bg departure update 2'
  ifbkloc(ih1dp_item)=iloc
  isqlloc(iloc)=ih1dp_item
  
  ! il2dp is final@update_2      
  il2dp_item =15
  iloc=iloc+1
  il2dp=iloc
  cobit(il2dp_item)='lo-res ana departure update 2'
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

if (trim(ctovsornot)=='reo3') then
  ! Solar elevation is solar_elevation@reo3
  ! Only retrieved for GEMS/ozone data, otherwise missing data indicator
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

if (.not.lupdstat .or. trim(ctovsornot)=='tovs' .or. trim(ctovsornot)=='tovs_skin') then
  ! Field of view (fov)  fov@atovs 
  ! Only retrieved for radiance data, otherwise missing data indicator
  ifov_item=38
  iloc=iloc+1
  ifov=iloc
  cobit(ifov_item)='Field of view'
  ifbkloc(ifov_item)=iloc
  isqlloc(iloc)=ifov_item

  ! Cloud cover  
  ! Only retrieved for radiance data, otherwise missing data indicator
  icldcover_item=42
  iloc=iloc+1
  icldcover=iloc
  cobit(icldcover_item)='Cloud cover'
  ifbkloc(icldcover_item)=iloc
  isqlloc(iloc)=icldcover_item
else
  ifov_item=nindef
  ifov=nindef
  icldcover_item=nindef
  icldcover=nindef
endif

if (.not.lupdstat .or. trim(ctovsornot)=='tovs_skin') then
  ! Skin temperatures retrieved from observations:  mf_stddev@body
  ! Only retrieved for certain radiance data , otherwise missing data indicator
  ioskint_item=49
  iloc=iloc+1
  ioskint=iloc
  cobit(ioskint_item)='Obs Skin Temp'
  ifbkloc(ioskint_item)=iloc
  isqlloc(iloc)=ioskint_item

  ! Model skin temperature: predictor_11@atovs_pred
  ! Only retrieved for certain radiance data, otherwise missing data indicator
  imskint_item=50
  iloc=iloc+1
  imskint=iloc
  cobit(imskint_item)='Model Skin Temp'
  ifbkloc(imskint_item)=iloc
  isqlloc(iloc)=imskint_item

!!  ! ATOVS land/sea mask: predictor_1@atovs_pred
!!  ! Only retrieved for certain radiance data, otherwise missing data indicator
!!  ilsmask_item=51
!!  iloc=iloc+1
!!  ilsmask=iloc
!!  cobit(ilsmask_item)='Cloud cover'
!!  ifbkloc(ilsmask_item)=iloc
!!  isqlloc(iloc)=ilsmask_item
else
  ioskint_item=nindef
  ioskint=nindef
  imskint_item=nindef
  imskint=nindef
!!  ilsmask_item=nindef
!!  ilsmask=nindef
endif



if (.not.lupdstat .or. trim(ctovsornot)=='satob') then
  ! Quality indicator 1 for SATOB
  ! Only retrieved for SATOB data, otherwise missing data indicator
  iqi1_item=46
  iloc=iloc+1
  iqi1=iloc
  cobit(iqi1_item)='SATOB QI1'
  ifbkloc(iqi1_item)=iloc
  isqlloc(iloc)=iqi1_item

  ! Quality indicator 3 for SATOB
  ! Only retrieved for SATOB data, otherwise missing data indicator
  iqi3_item=47
  iloc=iloc+1
  iqi3=iloc
  cobit(iqi3_item)='SATOB QI3'
  ifbkloc(iqi3_item)=iloc
  isqlloc(iloc)=iqi3_item
else
  iqi1_item=nindef
  iqi1=nindef
  iqi3_item=nindef
  iqi3=nindef
endif

if (.not.lupdstat .or. trim(ctovsornot)=='geos') then
  ! Percentage of clear pixels only available for GEOS
  ! So only retrieved for GEOS data, otherwise missing data indicator
  ipclear_item=48
  iloc=iloc+1
  ipclear=iloc
  cobit(ipclear_item)='% clear pixels'
  ifbkloc(ipclear_item)=iloc
  isqlloc(iloc)=ipclear_item

else
  ipclear_item=nindef
  ipclear=nindef
endif

if (.false.) then
  ! Analysis sensitivity to observations is an_sens_obs. Only available in CCMA
  iansens_item=51
  iloc=iloc+1
  iansens=iloc
  cobit(iansens_item)='an sensitivity'
  ifbkloc(iansens_item)=iloc
  isqlloc(iloc)=iansens_item
  
  
  ! Forecast sensitivity to observations is fc_sens_obs. Only available in CCMA
  ifcsens_item=52
  iloc=iloc+1
  ifcsens=iloc
  cobit(ifcsens_item)='fc sensitivity'
  ifbkloc(ifcsens_item)=iloc
  isqlloc(iloc)=ifcsens_item
endif

! idprl is press_rl@body, with some doctoring      SQL location  4
idprl_item = 83
iloc=iloc+1
idprl=iloc
cobit(idprl_item)='datum 2nd vertical coordinate'
ifbkloc(idprl_item)=iloc
isqlloc(iloc)=idprl_item

if (trim(ctovsornot)=='radwd') then
  ! Radar elevation: only retrieved for radar data, otherwise missing data indicator
  ielev_item=81
  iloc=iloc+1
  ielev=iloc
  cobit(ielev_item)='radar elevation'
  ifbkloc(ielev_item)=iloc
  isqlloc(iloc)=ielev_item
  ! Radar azimuth: only retrieved for radar data, otherwise missing data indicator
  iazim_item=82
  iloc=iloc+1
  iazim=iloc
  cobit(iazim_item)='radar azimuth'
  ifbkloc(iazim_item)=iloc
  isqlloc(iloc)=iazim_item
  elseif (trim(ctovsornot)=='radrefl') then
  ! Radar elevation: only retrieved for radar data, otherwise missing data indicator
  ielev_item=81
  iloc=iloc+1
  ielev=iloc
  cobit(ielev_item)='radar elevation'
  ifbkloc(ielev_item)=iloc
  isqlloc(iloc)=ielev_item
  ! Radar azimuth: only retrieved for radar data, otherwise missing data indicator
  iazim_item=82
  iloc=iloc+1
  iazim=iloc
  cobit(iazim_item)='radar azimuth'
  ifbkloc(iazim_item)=iloc
  isqlloc(iloc)=iazim_item
  elseif (trim(ctovsornot)=='radhure') then
  ! Radar elevation: only retrieved for radar data, otherwise missing data indicator
  ielev_item=81
  iloc=iloc+1
  ielev=iloc
  cobit(ielev_item)='radar elevation'
  ifbkloc(ielev_item)=iloc
  isqlloc(iloc)=ielev_item
  ! Radar azimuth: only retrieved for radar data, otherwise missing data indicator
  iazim_item=82
  iloc=iloc+1
  iazim=iloc
  cobit(iazim_item)='radar azimuth'
  ifbkloc(iazim_item)=iloc
  isqlloc(iloc)=iazim_item
else
  ielev_item=nindef
  ielev=nindef
  iazim_item=nindef
  iazim=nindef
endif

nbfbk_real=iloc


! Integer part of ODB request follows here  ----------------------- 

if (trim(ctovsornot)=='reo3') then
  ! Reo3 Quality flag is quality_retrieval@reo3  
  ! Only retrieved for GEMS/ozone data, otherwise missing data indicator
  ireo3qc_item=53
  iloc=iloc+1
  ireo3qc=iloc
  cobit(ireo3qc_item)='reo3 quality'
  ifbkloc(ireo3qc_item)=iloc
  isqlloc(iloc)=ireo3qc_item
else
  ireo3qc_item=nindef
  ireo3qc=nindef
endif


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

! idatastream possibly available for tovs and scatt data
if (.not.lupdstat .or. (ldatastream .and. (trim(ctovsornot)=='tovs'  & 
    .or. trim(ctovsornot)=='tovs_skin' &
    .or. trim(ctovsornot)=='scatt')))  then
  ! idatastream is datastream@sat 
  idatastream_item =54
  iloc=iloc+1
  idatastream=iloc
  cobit(idatastream_item)='datastream'
  ifbkloc(idatastream_item)=iloc
  isqlloc(iloc)=idatastream_item
else
  idatastream_item=nindef
  idatastream=nindef
endif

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
cobit(iarfit_item)='relative analysis fit'
ifbkloc(iarfit_item)=iloc

ibrfit_item =37
iloc=iloc+1
ibrfit=iloc
cobit(ibrfit_item)='relative background fit'
ifbkloc(ibrfit_item)=iloc

isigoest_item =39
iloc=iloc+1
isigoest=iloc
cobit(isigoest_item)='est obs std error'
ifbkloc(isigoest_item)=iloc

isigbest_item =40
iloc=iloc+1
isigbest=iloc
cobit(isigbest_item)='est bkg std error'
ifbkloc(isigbest_item)=iloc

isigaest_item =41
iloc=iloc+1
isigaest=iloc
cobit(isigaest_item)='est ana std error'
ifbkloc(isigaest_item)=iloc

irsigoest_item =43
iloc=iloc+1
irsigoest=iloc
cobit(irsigoest_item)='est rel obs std error'
ifbkloc(irsigoest_item)=iloc

irsigbest_item =44
iloc=iloc+1
irsigbest=iloc
cobit(irsigbest_item)='est rel bkg std error'
ifbkloc(irsigbest_item)=iloc

irsigaest_item =45
iloc=iloc+1
irsigaest=iloc
cobit(irsigaest_item)='est rel ana std error'
ifbkloc(irsigaest_item)=iloc

nvirtual=iloc-nbfbk_real-nbfbk_int

write(6,'(3(A,I3))') 'iniitemloc:Calculated nbfbk_real=',nbfbk_real, &
    & '   nbfbk_int= ',nbfbk_int,'   nvirtual=  ',nvirtual

end
