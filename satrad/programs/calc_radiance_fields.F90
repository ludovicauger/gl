Program calc_radiance_fields
! 
! Program to calculate radiances for a list of sensors
! from gridded model data provided in GRIB files.
! The program expects the following variables to be
! present in the GRIB file:
! Surface: land/sea mask, sea-ice cover, ln(p_surf), T_skin, 10m wind (u/v),
!          2m temperature, 2m dewpoint temperature
! Upper air: temperature, humidity, ozone
!
! The radiance calculation request is specified through the 
! namelist input file calc_radiance_fields.inp, through the 
! namelist "INPUT" (the file also needs to include an empty
! namelist NAMSATS), in blocks like:
! req(1)%satid = 209        ! BUFR satellite ID, here NOAA-18
! req(1)%sensor = 3         ! RTTOV sensor ID, here AMSU-A
! req(1)%channel = 5,6,7    ! Channel numbers (optional - if ommitted all 
!                           ! channels are calculated)
! req(1)%outchannel = 1,2,3 ! Channel numbers in output GRIB file (optional),
!                           ! If present, channel/outchannel need to be
!                           ! specified for all instruments
! The namelist should also include the input file cinput, the
! output file coutput and the type of output file coutput_mode ("GRIB" or
! "ASCII").
!
! Niels Bormann, July 2011
!------------------------------------------------------------------

Use grib_api

Use parkind1, Only : jpim, jprb
Use yomsats,  Only : chseries, chsensor
Use sats_mix, Only : lrttov_interpol
Use yomancs,  Only : rmdi
USE yomlun,   Only : nulnam
Use yomhook,  Only : lhook, dr_hook
Use rttov_const, Only: sensor_id_mw, sensor_id_po,&
 &                     surftype_land, surftype_sea, surftype_seaice
Use mod_cparam, Only: coef

Implicit none

! Some parameters

Integer(Kind=jpim), Parameter  :: lun = 15
Integer(Kind=jpim), Parameter  :: maxchans = 9000 ! Should come from somewhere else
Integer(Kind=jpim), Parameter  :: nrtlev = 44! Not used when 
                                             ! RTTOV-internal interpolation is used
Integer(Kind=jpim), Parameter  :: maxinst = 100 ! Maximum number of 
                                ! instruments this program can handle
Integer(Kind=jpim), Parameter  :: maxprof = 10  ! Number of profiles per
                                ! RTTOV call

Real(Kind=jprb), Parameter     :: emis_mw_land = 0.95_jprb
Real(Kind=jprb), Parameter     :: emis_mw_ice  = 0.90_jprb
Real(Kind=jprb), Parameter     :: emis_mw_sea  = 0.60_jprb
Real(Kind=jprb), Parameter     :: emis_ir_land = 0.98_jprb
Real(Kind=jprb), Parameter     :: emis_ir_ice  = 0.99_jprb
Real(Kind=jprb), Parameter     :: emis_ir_sea  = 0.99_jprb

Real(Kind=jprb), Parameter     :: minice = 0.5_jprb
Real(Kind=jprb), Parameter     :: minland = 0.5_jprb

Integer(Kind=jpim)  :: numberOfProfiles, outfile, idx, igrib
Integer(Kind=jpim)  :: lev
Integer(Kind=jpim)  :: igribout, igribsafe

Integer(Kind=jpim),Dimension(:,:),Allocatable :: valchans
Integer(Kind=jpim),Dimension(:),Allocatable :: lprofiles
Integer(Kind=jpim),Dimension(:),Allocatable :: channels
Integer(Kind=jpim),Dimension(:),Allocatable :: griblevel
Integer(Kind=jpim),Dimension(:),Allocatable :: modlevel
Integer(Kind=jpim),Dimension(:),Allocatable :: ierr
Integer(Kind=jpim)                          :: gribLevelSize
Integer(Kind=jpim)                          :: nmodlev ! Number of model levels
Integer(Kind=jpim)                          :: nb_pv
Integer(Kind=jpim)                          :: ninst ! Number of sensors used
Integer(Kind=jpim)                          :: iinst
Integer(Kind=jpim)                          :: npack, mlast
Integer(Kind=jpim)                          :: nlevels! Number of levels without top extension
Integer(Kind=jpim)                          :: nproc, myproc
Integer(Kind=jpim)                          :: nprof, iprof, igprof
Integer(Kind=jpim)                          :: nchannels
Integer(Kind=jpim)                          :: idone
Integer(Kind=jpim)                          :: ipack
Integer(Kind=jpim)                          :: idum
Integer(Kind=jpim)                          :: ichan
Integer(Kind=jpim)                          :: maxoutchan

! Model profile variables 
Real(Kind=jprb), Dimension(:,:), Allocatable:: ph,pf,t,q,o3
! Model surface etc variables
Real(Kind=jprb), Dimension(:), Allocatable:: lnsp,sp,lsm,skt,u10m,v10m
Real(Kind=jprb), Dimension(:), Allocatable:: t2m,d2m,ice
! Model grid locations
Real(Kind=jprb), Dimension(:), Allocatable:: lats, lons

Real(Kind=jprb), Dimension(:), Allocatable:: pv
Real(Kind=jprb), Dimension(:,:), Allocatable  :: tbout ! Brightness temperatures
                                                 ! for output
Real(Kind=jprb), Dimension(:,:), Allocatable  :: zpres ! Pressure levels (hPa) 
Real(Kind=jprb), Dimension(:,:,:), Allocatable:: zav ! Atmospheric profile variables
Real(Kind=jprb), Dimension(:), Allocatable:: tbtot ! Total brightness temp
Real(Kind=jprb), Dimension(:), Allocatable:: tbclr ! Clear brightness temp
Real(Kind=jprb), Dimension(:), Allocatable:: radtot ! Total radiance
Real(Kind=jprb), Dimension(:), Allocatable:: radclr ! Clear radiance
Real(Kind=jprb), Dimension(:), Allocatable:: radcld ! Radiance with simple cloud
Real(Kind=jprb), Dimension(:,:), Allocatable:: radcldlev ! Overcast radiance
                                                    ! from each level
Real(Kind=jprb), Dimension(:,:), Allocatable:: tau! Transmittance from each lev
Real(Kind=jprb), Dimension(:), Allocatable:: tausfc ! Total transmittance
Real(Kind=jprb), Dimension(:), Allocatable:: tbobs  ! Dummy
Real(Kind=jprb), Dimension(:,:), Allocatable:: varout ! Dummy
Real(Kind=jprb), Dimension(:), Allocatable:: emissivity
Real(Kind=jprb), Dimension(:), Allocatable:: freq

Real(Kind=jprb), Dimension(maxprof) :: zt2m
Real(Kind=jprb), Dimension(maxprof) :: zq2m
Real(Kind=jprb), Dimension(maxprof) :: zpsurf
Real(Kind=jprb), Dimension(maxprof) :: zu10m
Real(Kind=jprb), Dimension(maxprof) :: zv10m
Real(Kind=jprb), Dimension(maxprof) :: zskt
Real(Kind=jprb), Dimension(maxprof) :: zctp
Real(Kind=jprb), Dimension(maxprof) :: zcamt
Real(Kind=jprb), Dimension(maxprof) :: zlat, zlon, zorog
Real(Kind=jprb), Dimension(maxprof) :: zenith
Real(Kind=jprb), Dimension(maxprof) :: azimuth
Real(Kind=jprb), Dimension(maxprof) :: solar_zenith
Real(Kind=jprb), Dimension(maxprof) :: solar_azimuth
Integer(Kind=jpim), Dimension(maxprof) :: ksurf
Real(Kind=jprb), Dimension(nrtlev)  :: zlevs
 
Real(Kind=jprb)   :: zea, z2q 
Real(Kind=jprb)   :: vaprs, tt
Real(Kind=jprb)   :: emis_land
Real(Kind=jprb)   :: emis_ice 
Real(Kind=jprb)   :: emis_sea 

CHARACTER*127 COUTGPF
CHARACTER*2 COUT_TYPE

Logical         :: lretr_emis_tskin = .False.  ! Dummy
Logical         :: ltracer(4) = .False.
Logical         :: loutchan         ! Variable outchannel used in user request
Logical         :: lchan(maxchans)
Real(Kind=jprb) :: zhook_handle
Character(Len=256)  :: header
Character(Len=5)    :: cdum
Character(Len=256)  :: coutput_file

! Namelist variables
Type rad_request
  Integer(Kind=jpim)  :: satid      ! BUFR satellite ID
  Integer(Kind=jpim)  :: sensor     ! Sensor
  Integer(Kind=jpim)  :: platformid ! RTTOV platform ID
  Integer(Kind=jpim)  :: satno      ! RTTOV satellite number
  Integer(Kind=jpim)  :: rtidx      ! Index for RT coefs
  Real(Kind=jprb)     :: zenith     ! Zenith angle per sensor
  Integer(Kind=jpim)  :: ntotchan   ! Total number of channels per instrument
  Integer(Kind=jpim)  :: nchan      ! Number of channels per instrument to simulate
  Integer(Kind=jpim), Dimension(maxchans) :: channel ! Channels to simulate
  Integer(Kind=jpim), Dimension(maxchans) :: outchannel ! Number in output file
  Integer(Kind=jpim)  :: ntoplevs   
  Logical             :: lcloud
  Logical             :: laerosol
End Type rad_request
Type(rad_request), Dimension(maxinst) :: req
Character(Len=256)  :: cinput      ! Input file with model data
Character(Len=256)  :: coutput     ! Output file with brightness tmperatures
Character(Len=16)   :: coutput_mode! Type of output file
Integer(Kind=jpim)  :: ipert       ! Perturbation number (if /=0 overwrites 
                                   ! what is in file
Namelist /input/ cinput, coutput, coutput_mode, req, ipert

#include "getsatid.intfb.h"
#include "rttvi.h"
#include "rttov_ec.h"
#include "rttov_ec_alloc.h"

! --- FORMULA FUNCTION FOR VAPOR PRESSURE [hPa] AT GIVEN T [K]
vaprs(tt) = 6.1121 * EXP((17.502*tt-4780.8463)/(tt-32.19))

!===============================================================

IF (LHOOK) CALL DR_HOOK('CALC_RADIANCE_FIELDS',0,ZHOOK_HANDLE)

!----------------------------------------------------------------------
!                  1. Define radiance calculation request
!                 ---------------------------------------
!----------------------------------------------------------------------

req(:)%satid      = -9
req(:)%sensor     = -9
req(:)%platformid = -9
req(:)%satno      = -9
req(:)%rtidx      = -9
req(:)%zenith     = 0.0
req(:)%lcloud     = .False.
req(:)%laerosol   = .False.
ipert = 0
Do iinst = 1, maxinst
  req(iinst)%channel    = -9
  req(iinst)%outchannel = -9
End Do
coutput      = "radout.txt"
coutput_mode = "ASCII"

Open(Unit = nulnam, File = 'calc_radiance_fields.inp', Form = 'FORMATTED', &
     Status = 'OLD')
Read(nulnam,input)

! ninst is the highest index with a valid Satid request
! Also check whether any output channel is given
ninst = 0
loutchan = .False.
Do iinst = 1, maxinst
  If(req(iinst)%satid /= -9) ninst = iinst
  loutchan = loutchan .Or. Any(req(iinst)%outchannel /= -9)
End Do

Call getsatid(ninst,req(1:ninst)%satid, req(1:ninst)%platformid, &
              req(1:ninst)%satno)
Close(nulnam)

! If any output channel is given, check that the channel mapping is complete
If(loutchan) Then
  Do iinst = 1, ninst
    If(req(iinst)%satid == -9) Cycle
    If(.Not.Any(req(iinst)%channel /= -9))Then
      Print*, 'channel not specified for instrument', iinst
      Print*, 'but outchannel is specified for one.'
      Print*, 'Please check.'
      Stop
    End If
    Do ichan = 1, maxchans
      If(req(iinst)%channel(ichan) /= -9 .And.   &
       & req(iinst)%outchannel(ichan) <= 0)Then
        Print*, 'Incomplete channel mapping channel -> outchannel '
        Print*, 'for instrument',iinst
        Print*, 'Please check.'
        Stop
      End If
    End Do
  End Do
EndIf

Print*
Print*, 'Processing the following satellites/sensors:'
Print*, '--------------------------------------------'
Print*, 'ID         SAT   SENSOR SATID PLATFORMID SENSORID'
Do iinst = 1, ninst
  If(req(iinst)%platformid == -9) Cycle
  req(iinst)%rtidx = iinst
  Write(*, '(I3,x,A9,I2,x,A8,2x,I4,7x,I4,5x,I4)') iinst, &
   &      Trim(chseries(req(iinst)%platformid))//'-',req(iinst)%satno, &
   &      Trim(chsensor(req(iinst)%sensor)), req(iinst)%satid, &
   &      req(iinst)%platformid, req(iinst)%sensor
End Do  
Print*


!----------------------------------------------------------------------
!                  2. Read model data
!                 -------------------
!----------------------------------------------------------------------

Call grib_index_create(idx,cinput,'paramId,level')

! get the number of distinct values of level in the index
Call grib_index_get_size(idx,'level',gribLevelSize)
! allocate the array to contain the list of distinct levels
Allocate(griblevel(gribLevelSize))
! get the list of distinct levels from the index
Call grib_index_get(idx,'level',griblevel)
nmodlev = Count(griblevel /= 0)
Allocate(modlevel(nmodlev))
modlevel = Pack(griblevel, Mask=griblevel /= 0)
Deallocate(griblevel)

Write(*,'(a,i3)') 'Number of model levels=',nmodlev

!                2.1 Surface/2m/10m variables
!----------------------------------------------------------------------

! Logarithm of surface pressure - select lnsp=152
Print*, 'Reading lnsp=152'
Call grib_index_select(idx,'paramId',152)
Call grib_index_select(idx,'level',1)
Call grib_new_from_index(idx,igrib)
Call grib_get_size(igrib,'values',numberOfProfiles)
Allocate(lnsp(numberOfProfiles))
Allocate(lats(numberOfProfiles))
Allocate(lons(numberOfProfiles))
Call grib_get_data(igrib,lats,lons,lnsp)

Allocate(sp(numberOfProfiles))
sp(:)=exp(lnsp(:))

! Get parameters for vertical coordinate
Call grib_get_size(igrib,'pv',nb_pv)
Allocate(pv(nb_pv))
Call grib_get(igrib,'pv',pv)

! Work out upper level pressure
Allocate(Ph(numberOfProfiles,0:nmodlev))
Allocate(Pf(numberOfProfiles,1:nmodlev))
Do lev = 0,nmodlev
  ph(:,lev) = pv(lev+1  )+pv(nmodlev+1+lev )*sp(:)
End Do
pf(:,1:nmodlev) = 0.5*(ph(:,0:(nmodlev-1))+ph(:,1:nmodlev))

! Land-sea mask - select lsm=172
Print*, 'Reading lsm=172'
Call grib_index_select(idx,'paramId',172)
Call grib_index_select(idx,'level',0)
Call grib_new_from_index(idx,igrib)
Allocate(lsm(numberOfProfiles))
Call grib_get(igrib,'values',lsm)

! Ice cover - select ice=31
Print*, 'Reading ice=31'
Call grib_index_select(idx,'paramId',31)
Call grib_index_select(idx,'level',0)
Call grib_new_from_index(idx,igrib)
Allocate(ice(numberOfProfiles))
Call grib_get(igrib,'values',ice)
Where(ice > 1.0_JPRB .or. ice < 0.0_JPRB) ice = 0.0_JPRB

! Surface skin temperature - select skt=235
Print*, 'Reading skt=235'
Call grib_index_select(idx,'paramId',235)
Call grib_index_select(idx,'level',0)
Call grib_new_from_index(idx,igrib)
Allocate(skt(numberOfProfiles))
Call grib_get(igrib,'values',skt)
Call grib_clone(igrib,igribsafe)

! 10m wind, u-component - select u10m=165
Print*, 'Reading u10m=165'
Call grib_index_select(idx,'paramId',165)
Call grib_index_select(idx,'level',0)
Call grib_new_from_index(idx,igrib)
Allocate(u10m(numberOfProfiles))
Call grib_get(igrib,'values',u10m)

! 10m wind, v-component - select v10m=166
Print*, 'Reading v10m=166'
Call grib_index_select(idx,'paramId',166)
Call grib_index_select(idx,'level',0)
Call grib_new_from_index(idx,igrib)
Allocate(v10m(numberOfProfiles))
Call grib_get(igrib,'values',v10m)

! 2m temperature - select t2m=167
Print*, 'Reading t2m=167'
Call grib_index_select(idx,'paramId',167)
Call grib_index_select(idx,'level',0)
Call grib_new_from_index(idx,igrib)
Allocate(t2m(numberOfProfiles))
Call grib_get(igrib,'values',t2m)

! 2m dew-point temperature - select d2m=168
Print*, 'Reading d2m=168'
Call grib_index_select(idx,'paramId',168)
Call grib_index_select(idx,'level',0)
Call grib_new_from_index(idx,igrib)
Allocate(d2m(numberOfProfiles))
Call grib_get(igrib,'values',d2m)


!                2.2 Upper air variables
!----------------------------------------------------------------------

! Temperature - select t=130
Print*, 'Reading t=130'
Allocate(t(numberOfProfiles,nmodlev))
Call grib_index_select(idx,'paramId',130)
Do lev = 1,nmodlev ! loop on level
  Call grib_index_select(idx,'level',modlevel(lev))
  Call grib_new_from_index(idx,igrib)
  Call grib_get(igrib,'values',t(:,lev))
End do

! Humidity - select q=133
Print*, 'Reading q=133'
Allocate(q(numberOfProfiles,nmodlev))
Call grib_index_select(idx,'paramId',133)
Do lev = 1,nmodlev ! loop on level
! select level=level(lev)
  Call grib_index_select(idx,'level',modlevel(lev))
  Call grib_new_from_index(idx,igrib)
  Call grib_get(igrib,'values',q(:,lev))
End do

! Ozone - select o3=203
Print*, 'Reading o3=203'
Allocate(o3(numberOfProfiles,nmodlev))
Call grib_index_select(idx,'paramId',203)
Do lev = 1,nmodlev ! loop on level
! select level=level(lev)
  Call grib_index_select(idx,'level',modlevel(lev))
  Call grib_new_from_index(idx,igrib)
  Call grib_get(igrib,'values',o3(:,lev))
End do

Deallocate(modlevel)


!----------------------------------------------------------------------
!                  3. RTTOV initialisations
!                 -------------------------
!----------------------------------------------------------------------

Allocate(valchans(maxchans,ninst))
Allocate(ierr(ninst))
nproc = 1
myproc = 1
ierr = 0

req(1:ninst)%ntotchan = 0  ! Read coefs for all channels and return number 
                           ! of channels
Call rttvi(nproc,myproc,ierr,                                          &
 & ninst,lrttov_interpol,nrtlev,maxchans,                              &
 & req(1:ninst)%rtidx,                                                 &
 & req(1:ninst)%platformid,req(1:ninst)%satno,req(1:ninst)%sensor,     &
 & req(1:ninst)%ntotchan, valchans,                                    &
 & pf(1,1),req(1:ninst)%ntoplevs,                                      &
 & zlevs,req(1:ninst)%laerosol,req(1:ninst)%lcloud)

If(Any(ierr /= 0))Then
  Print*, 'RTTVI problem'
  Stop
EndIf

! Set which channels to calculate:
! valchans now contains all channel numbers. Copy to request structure
! if required.
Do iinst = 1, ninst
  If(req(iinst)%platformid == -9) Cycle
  lchan = req(iinst)%channel > 0 &
               .And. req(iinst)%channel <= req(iinst)%ntotchan
  idum = Count(lchan)
  If(idum > 0)Then
    req(iinst)%channel(1:idum) = Pack(req(iinst)%channel, Mask=lchan)
    req(iinst)%outchannel(1:idum) = Pack(req(iinst)%outchannel, Mask=lchan)
    req(iinst)%nchan = idum
  Else
    req(iinst)%nchan = req(iinst)%ntotchan
    req(iinst)%channel(1:req(iinst)%nchan) = valchans(1:req(iinst)%nchan,iinst)
    req(iinst)%outchannel(1:req(iinst)%nchan) = &
     &                                       valchans(1:req(iinst)%nchan,iinst)
  EndIf
End Do
Deallocate(valchans)
 
!----------------------------------------------------------------------
!                  4. Preparations for output
!                  --------------------------
!----------------------------------------------------------------------

If(coutput_mode == "GRIB")Then
  Call grib_open_file(igribout,coutput,'w')
  Call grib_set(igribsafe,'paramId',194)  ! Brightness temperature
  If (ipert > 0) then
    Call grib_set(igribsafe,'perturbationNumber',ipert)
  Endif
  Call grib_set(igribsafe,'localDefinitionNumber',14) ! Prompts channel number
                                                      ! etc
  Call grib_set(igribsafe,'scalingFactorForFrequencies',1.0e+08_JPRB) 

  If(loutchan)Then
    maxoutchan = 0
    Do iinst = 1, ninst
      If(Maxval(req(iinst)%outchannel(1:req(iinst)%nchan)) > maxoutchan) &
       & maxoutchan = Maxval(req(iinst)%outchannel(1:req(iinst)%nchan))
      
    End Do

    Allocate(freq(maxoutchan))
    freq = 0.0_JPRB
    Do iinst = 1, ninst
      Do ichan = 1, req(iinst)%nchan
        freq(req(iinst)%outchannel(ichan)) = &
         &   coef( req(iinst)%rtidx )%coef%fc_speedl * 1.0e-08_JPRB &
         & * coef( req(iinst)%rtidx )%coef%ff_cwn(req(iinst)%channel(ichan))
      End Do
    End Do
    Call grib_set(igribsafe,'numberOfFrequencies',maxoutchan)
    Call grib_set(igribsafe,'listOfScaledFrequencies',freq)
    Deallocate(freq)
  EndIf
EndIf

!----------------------------------------------------------------------
!                  5. RTTOV calculations
!                 ----------------------
!----------------------------------------------------------------------

!                5.1 Preparations
!----------------------------------------------------------------------

! Work out number of chunks of profiles to process
npack = numberOfProfiles/maxprof+1
mlast = Mod(numberOfProfiles,maxprof)
If(mlast == 0)Then
  npack = npack - 1
  mlast = maxprof
EndIf

nlevels = nmodlev+1
Allocate(zpres(nlevels,maxprof))
Allocate(zav(nlevels,4,maxprof))

! Loop through instruments requested
Do iinst = 1, ninst

  If(req(iinst)%platformid == -9) Cycle

  Print*, 'Processing ',&
   &     Trim(chseries(req(iinst)%platformid))//'-',req(iinst)%satno, ' ',&
   &     chsensor(req(iinst)%sensor)
  Print*, '  Channels        ',req(iinst)%channel(1:req(iinst)%nchan)
  If(loutchan)Then
    Print*, '  Output channels ',req(iinst)%outchannel(1:req(iinst)%nchan)
  EndIf

  If(      coef( req(iinst)%rtidx ) % coef % id_sensor == sensor_id_mw  &
    & .Or. coef( req(iinst)%rtidx ) % coef % id_sensor == sensor_id_po)Then
    emis_ice  = emis_mw_ice
    emis_land = emis_mw_land
    emis_sea  = emis_mw_sea
  Else
    emis_ice  = emis_ir_ice
    emis_land = emis_ir_land
    emis_sea  = emis_ir_sea
  EndIf
  
  Allocate(tbout(req(iinst)%nchan,numberOfProfiles))
  nchannels = req(iinst)%nchan*maxprof
  Allocate(tbobs(nchannels))

!                5.2 Setup channel and profile index arrays
!----------------------------------------------------------------------

  Allocate(channels(nchannels))
  Allocate(lprofiles(nchannels))
  Do iprof = 1, maxprof
    lprofiles((iprof-1)*req(iinst)%nchan+1:iprof*req(iinst)%nchan) = iprof
    channels ((iprof-1)*req(iinst)%nchan+1:iprof*req(iinst)%nchan) = &
      &  req(iinst)%channel(1:req(iinst)%nchan)
  End Do

!                5.3 Setup fixed angles etc.
!----------------------------------------------------------------------
  zenith = req(iinst)%zenith
  azimuth = rmdi
  solar_zenith = 0.0_JPRB     ! Ignore solar effects for now
  solar_azimuth = 0.0_JPRB    ! Ignore solar effects for now
  zctp = 500._JPRB
  zcamt = 0.0_JPRB      ! Deactivates simple cloud computations
  zorog = 0.0_JPRB      ! Only needed if refraction considered


!$OMP PARALLEL PRIVATE(ierr,tbtot,tbclr,radtot,radclr,radcld,tausfc, & 
!$OMP& radcldlev,tau,varout,emissivity,ipack,idone,nprof,iprof,igprof, &
!$OMP& zpres,zav,zt2m,zea,z2q,zq2m,zpsurf,zu10m,zv10m,zskt,zlat,zlon,ksurf)

  Call rttov_ec_alloc(ierr(iinst), req(iinst)%rtidx, req(iinst)%nchan*maxprof,&
 &    maxprof, nlevels+req(iinst)%ntoplevs, req(iinst)%lcloud, lrttov_interpol,&
 &    ltracer, 1_JPIM)

  Allocate(tbtot(nchannels))
  Allocate(tbclr(nchannels))
  Allocate(radtot(nchannels))
  Allocate(radclr(nchannels))
  Allocate(radcld(nchannels))
  Allocate(tausfc(nchannels))
  Allocate(radcldlev(nlevels, nchannels))
  Allocate(tau(nlevels, nchannels))
  Allocate(varout(4, nchannels))
  Allocate(emissivity(nchannels))

!$OMP DO
  Do ipack = 1, npack

!    If(mod(ipack,1000) == 0) Print*, ipack,npack

    idone = (ipack-1)*maxprof
 
!                5.4 Package profiles into suitable chunks
!----------------------------------------------------------------------
    If(ipack == npack)Then
      nprof = mlast
    Else
      nprof = maxprof
    EndIf

    Do iprof = 1, nprof
      igprof = iprof+idone      ! Profile index in grib data
      zpres(1:nmodlev,iprof) = pf(igprof, 1:nmodlev)/100.0_JPRB
      zpres(nlevels,iprof)   = sp(igprof)/100.0_JPRB

      zav(1:nmodlev,1,iprof) = t(igprof, 1:nmodlev)
      zav(nlevels,1,iprof)   = t(igprof,nmodlev)
      zav(1:nmodlev,2,iprof) = Max( q(igprof, 1:nmodlev), 1.e-10_JPRB)
      zav(nlevels,2,iprof)   = q(igprof,nmodlev)
      zav(1:nmodlev,3,iprof) = Max( o3(igprof, 1:nmodlev), 1.e-10_JPRB)
      zav(nlevels,3,iprof)   = o3(igprof,nmodlev)
      zav(1:nlevels,4,iprof) = 0.0_JPRB  ! No CLW 

      zt2m(iprof)   = t2m(igprof)
      zea      = vaprs(d2m(igprof))
      z2q      = .622_JPRB * zea / sp(igprof)      
      zq2m(iprof)   = Max( z2q, 1.e-10_JPRB )
      zpsurf(iprof) = sp(igprof)/100.0_JPRB   
      zu10m(iprof)  = u10m(igprof)
      zv10m(iprof)  = v10m(igprof)

      zskt(iprof) = skt(igprof)

      zlat(iprof)  = lats(igprof)
      zlon(iprof)  = lons(igprof)
    End Do

!                5.5 Set emissivities etc
!----------------------------------------------------------------------
    Do iprof = 1, nprof
      igprof = iprof+idone      ! Profile index in grib data
      If(ice(igprof) > minice)Then
        emissivity((iprof-1)*req(iinst)%nchan+1:iprof*req(iinst)%nchan) = &
          &   emis_sea + ice(igprof)*(emis_ice - emis_sea)
        ksurf(iprof) = surftype_seaice
      ElseIf(lsm(igprof) > minland)Then
        emissivity((iprof-1)*req(iinst)%nchan+1:iprof*req(iinst)%nchan) = &
          &   emis_sea + lsm(igprof)*(emis_land - emis_sea)
        ksurf(iprof) = surftype_land
      Else
        emissivity((iprof-1)*req(iinst)%nchan+1:iprof*req(iinst)%nchan) = &
          &   2.0   ! To trigger RTTOV internal calculations
        ksurf(iprof) = surftype_sea
      EndIf
    End Do

!                5.6 Call RTTOV
!----------------------------------------------------------------------
    Call rttov_ec(ierr(iinst), iinst, req(iinst)%nchan*nprof, nprof, nlevels,&
     &    req(iinst)%ntoplevs, channels, lprofiles,                 &
     &    zpres, zav, zt2m, zq2m, zpsurf, zu10m, zv10m,         &
     &    zctp, zcamt, zskt, ksurf, emissivity,                 &
     &    zenith, azimuth, solar_zenith, solar_azimuth,         &
     &    zlat, zlon, zorog,                                    &
     &    req(iinst)%lcloud, lrttov_interpol, ltracer,              &
     &    tbclr, radclr, tbtot, radtot, radcld, radcldlev,      &
     &    tau, tausfc, lretr_emis_tskin, tbobs, varout) 

    If(ierr(iinst) /= 0)Then
      tbout(:,idone+1:idone+nprof) = rmdi
    Else
      Do iprof = 1, nprof
        igprof = iprof+idone      ! Profile index in grib data
        tbout(:,igprof) = &
         &  tbtot((iprof-1)*req(iinst)%nchan+1:iprof*req(iinst)%nchan)
      End Do
    EndIf

  End Do
!$OMP END DO

!                5.7 Deallocate etc
!----------------------------------------------------------------------
  Deallocate(tbtot)
  Deallocate(tbclr)
  Deallocate(radtot)
  Deallocate(radclr)
  Deallocate(radcld)
  Deallocate(tausfc)
  Deallocate(radcldlev)
  Deallocate(tau)
  Deallocate(varout)
  Deallocate(emissivity)

  Call rttov_ec_alloc(ierr(iinst), req(iinst)%rtidx, req(iinst)%nchan*maxprof, &
 &    maxprof, nlevels+req(iinst)%ntoplevs, req(iinst)%lcloud, lrttov_interpol,&
 &    ltracer, 0_JPIM)

!$OMP END PARALLEL

!----------------------------------------------------------------------
!                  6. Output data
!                 ---------------
!----------------------------------------------------------------------

  Select Case(Trim(coutput_mode))

!                   6.1 Output in GRIB format
!----------------------------------------------------------------------
    Case ("GRIB")
      If(.Not. loutchan)Then
        Call grib_set(igribsafe,'numberOfFrequencies',&
         &     coef( req(iinst)%rtidx )%coef%fmv_chn )
        Allocate(freq(coef( req(iinst)%rtidx )%coef%fmv_chn))
        Do ichan = 1, coef( req(iinst)%rtidx )%coef%fmv_chn
          freq(ichan) = coef( req(iinst)%rtidx )%coef%fc_speedl &
            * 1.0e-08_JPRB * coef( req(iinst)%rtidx )%coef%ff_cwn(ichan)
        End Do
        Call grib_set(igribsafe,'listOfScaledFrequencies',freq)
        Deallocate(freq)
      EndIf
      Do ichan = 1, req(iinst)%nchan
        Call grib_set(igribsafe,'channelNumber',req(iinst)%outchannel(ichan))
        Call grib_set(igribsafe,'values',tbout(ichan,:))
        Call grib_write(igribsafe,igribout)
      End Do

!                   6.2 Output in ASCII format
!----------------------------------------------------------------------
    Case Default
      Write(cdum,'(I3)') iinst
      coutput_file = Trim(coutput)//'.'//Adjustl(cdum)
      Open(Unit = lun, File = coutput_file, Form = 'FORMATTED', &
       &     Status = 'UNKNOWN')
      header = 'lon lat '
      Do ichan = 1, req(iinst)%nchan
        Write(cdum, '(I5)') req(iinst)%channel(ichan)
        header = Trim(header)//' ch'//Adjustl(cdum)
      End Do
      Write(lun,*) Trim(header)
      Do iprof = 1, numberOfProfiles
        Write(lun,*) lons(iprof), lats(iprof), tbout(:,iprof)
      End Do
      Close(lun)
  End Select

  Deallocate(channels)
  Deallocate(lprofiles)
  Deallocate(tbobs)
  Deallocate(tbout)
End Do 

If(coutput_mode == "GRIB") Call grib_close_file(igribout)


!----------------------------------------------------------------------
!                  7. Tidy up
!                 -----------
!----------------------------------------------------------------------

Deallocate(lnsp,sp,skt,u10m,v10m,t2m,d2m,lats,lons,ice)
Deallocate(t,q,o3,pf,ph)

IF (LHOOK) CALL DR_HOOK('CALC_RADIANCE_FIELDS',1,ZHOOK_HANDLE)
 
End program calc_radiance_fields
