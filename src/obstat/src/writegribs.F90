#ifdef RS6K
@PROCESS NOCHECK
#endif
subroutine writegribs(idx)
!DEC$ OPTIMIZE:1
!    
!    DESCRIPTION
!    -----------
!    Produce grib files for high and low resolution gridded statistics
!    Grib files are generated per channel/level following a naming rule based
!    on EXPVER, STREAM, DATA TYPE, DATA PARAM, VERTICAL LEVEL TYPE, VERTICAL LEVEL, 
!    DATE and TIME
!
!    INTERFACE
!    ---------
!       call writegribs(idx)
!         where  idx  =  stat block index
!
!    EXTERNALS
!    ---------
!       GRIB_API
!
!    MODIFICATIONS
!    -------------
!
!     M. DAHOUI          ECMWF         2009/01         *Oroginal*         
!     14-Feb-2014 R. El khatib Reduce optimization level on Intel to speedup
!     compile time (otherwise it takes more than 7 minutes)
!

use globvar
use obsdata
use statsoft
use bufrcodes
use general
use grib_api
use msgpass

implicit none

integer, intent(in)  :: idx

integer              :: ii,ik,ij,if,it,is,nparams,nlevels,nbsurfs,nbflags,nsteps,ilat,ilon,jlat,jlon,il,ip
integer              :: id1, id2, id3, id4, id5, id6
integer              :: ichan, ichan2, iflag
integer              :: nbgrlat, nbgrlon, nbhrlat,nbhrlon,nbrdatapoints
integer              :: centre, dataDate, dataTime, level
integer              :: itime_dataDate(sta(idx)%nbr_tslot), itime_dataTime(sta(idx)%nbr_tslot)
integer              :: yy1, mm1, dd1, hh1, imin1, yy, mm, dd, hh, imin
integer              :: yy2(sta(idx)%nbr_tslot),mm2(sta(idx)%nbr_tslot),dd2(sta(idx)%nbr_tslot)
integer              :: hh2(sta(idx)%nbr_tslot),imin2(sta(idx)%nbr_tslot)
integer              :: outfile, ifile, iret
integer              :: igrib
integer(kind=8)      :: ifac
integer              :: err

integer              :: IGsensor, IGexper, IGsat, IGsens, Iscan, iphase
integer              :: ioccult(sta(idx)%nbins)
integer              :: iobscodetype
integer              :: istream
integer              :: Ireport
integer              :: ityp

integer              :: timeinc

real                 :: missingValue
real                 :: zfreq
integer              :: indicatorOfParameter

integer              :: IparamCateg, IparamNumb

integer              :: nbpl, nscans, isc

integer, dimension(:), allocatable :: Statparam

real,  allocatable :: Stat1D(:)
real,  allocatable :: press_top(:), press_bot(:)

real  :: zgglon, zgglat, miss

character(LEN=250)   :: geo_grib, hov_grib, solt_grib, fov_grib, loc_grib, optfile

character(LEN=250)   :: cdummy

character(LEN=15)    :: mode

character(LEN=3)     :: cpress
character(LEN=4)     :: clev

logical              :: lldata, lgrib_open
logical              :: lmoccult, lmsat, lmsens     ! test if multiple occultations, satellites and sensors
logical              :: llairs, lliasi, llcris

if (myproc > 1) return
if (insdef==0) return

ityp=sta(idx)%typ(1)

! Define Date and Time
dataDate=idatecycle/100
dataTime=mod(idatecycle,100)*100

if (lminute) then
 timeinc=0
else
 timeinc=1
endif


istream=255
if (sta(idx)%nbstreams .gt. 0 ) istream=sta(idx)%streams(1)

! Define report type
if (allocated(iireporttype) .and. ireporttype /= nindef ) then
  ireport=sta(idx)%reportype(1)/10000
else
  ireport=0
endif

ioccult=-1
lmoccult=.false.
if (ityp==250 ) then
  do ij=1, sta(idx)%nbins
    IGsat=sta(idx)%instrum(ij)
    IGsensor=sta(idx)%instrum(ij)
    call defsensor(idx,IGsat,IGsensor,sta(idx)%typ(1))
    ioccult(ij)=sta(idx)%instrum(ij)-(IGsat*10000+IGsensor*10)+1
    if (ij .gt. 1) then
      if (.not. lmoccult .and. ioccult(ij) /= ioccult(ij-1)) lmoccult=.true.
    endif
  enddo
  if (lmoccult) ioccult=3
endif

lmsat=.false.
lmsens=.false.
if (sta(idx)%iswild .and. sta(idx)%nbins .gt. 1) then
 do ij=1, sta(idx)%nbins
   IGsat=sta(idx)%instrum(ij)
   IGsensor=sta(idx)%instrum(ij)
   call defsensor(idx,IGsat,IGsensor,sta(idx)%typ(1))
   if (ij .gt. 1) then
     if (IGsat /= sta(idx)%satellite) lmsat=.true.
     if (IGsensor /= sta(idx)%sensor) lmsens=.true.
   endif
   sta(idx)%satellite=IGsat
   sta(idx)%sensor=IGsensor
 enddo
 if (lmsat) sta(idx)%satellite=999
 if (lmsens) sta(idx)%sensor=999
endif

IGsat=sta(idx)%satellite
IGsensor=sta(idx)%sensor
IGsens=IGsensor

llairs=(IGsensor==11)
lliasi=(IGsensor==16)
llcris=(IGsensor==27)

missingValue=-1*grib_missing

! define GRIB2 parameter category and number based on the data type
  mode=trim(sta(idx)%varnam(1))
select case (trim(sta(idx)%varnam(1)))
  case ('U','U10m')
      if (IGsensor /= 999) IGsens=IGsensor+2000  !Offset value added to AMVs and SCAT instruments ID 
      if ( sta(idx)%nbpar .eq.2 .and. trim(sta(idx)%varnam(2)) .eq. 'V' ) then
         IparamCateg=2
         IparamNumb=1
         mode="windspeed"
      elseif ( sta(idx)%nbpar .eq.2 .and. trim(sta(idx)%varnam(2)) .eq. 'V10m') then
         IparamCateg=2
         IparamNumb=1
         mode="10mwindspeed"
      else
         IparamCateg=2
         IparamNumb=2
         mode="uspeed"
      endif
  case ('V','V10m')
      if (IGsensor /= 999) IGsens=IGsensor+2000  !Offset value added to AMVs and SCAT instruments ID 
      IparamCateg=2
      IparamNumb=3
      mode="vspeed"
  case ('p')
      IparamCateg=3
      IparamNumb=0
      mode="pressure"
  case ('RH2m')
      IparamCateg=1
      IparamNumb=1
      mode="RH2m"
  case ('ff')
      IparamCateg=2
      IparamNumb=1
      mode="wind_speed"
  case ('Tb')
      IparamCateg=4
      IparamNumb=4
      mode="tb"
  case ('T')
      IparamCateg=0
      IparamNumb=0
      mode="temp"
  case ('O3')
      IparamCateg=14
      IparamNumb=0
      mode="o3"
  case ('CO')
      IparamCateg=20
      IparamNumb=1
      mode="co"
  case ('AOD')
      IparamCateg=13
      IparamNumb=195
      mode="Aerosol"
  case ('PWC')
      IparamCateg=1
      IparamNumb=49
      mode="pwc"
  case ('Alpha')
      IparamCateg=19
      IparamNumb=234
      if (ioccult(1) == 1) then
        mode="gpsroS"
      elseif (ioccult(1) == 2) then 
        mode="gpsroR"
      elseif (ioccult(1) == 3) then
        mode="gpsro"
      endif
  case ('T2m')
      IparamCateg=1
      IparamNumb=0
      mode="t2m"
  case ('GO3')
      IparamCateg=14
      IparamNumb=0
      mode="go3"
  case ('NO2')
      IparamCateg=20
      IparamNumb=132
      mode="no2"
  case ('CO2')
      IparamCateg=14
      IparamNumb=3
      mode="co2"
 case ('snow')
      if (any(sta(idx)%itm(1)==(/86,89/))) mode="nosnow"    
      if (any(sta(idx)%itm(1)==(/87,88/))) mode="snow"   
end select 

! Definitions related to parameters to be written in the GRIB file (statgribParams values are set in iniitemloc.F90)
! For data counts 199 is used for normalised (ready for use) statistics, 198 is used if statistics are not normalized 
! Non normalized stats should be normalized before use. After the normalisation process the number 197 is assigned to the 
! data counts
  nparams=sta(idx)%nbitm
  if (.not.allocated(Statparam)) allocate(Statparam(2*nparams+1))
  do ij=1, nparams
     Statparam(ij)=statgribParams(sta(idx)%itm(ij))
     Statparam(ij+nparams)=statgribParams(sta(idx)%itm(ij))+1
  enddo
  if (lgeogrib_norm) then
    Statparam(2*nparams+1)=199
  else
    Statparam(2*nparams+1)=198
  endif

if (istream /= 255) then
  WRITE(*,*)   "Producing gribs for instrument=", IGsat, IGsensor, istream
else
  WRITE(*,*)   "Producing gribs for instrument=", IGsat, IGsensor
endif

! This to make the difference between channels and pressure based levels (used for the gribs naming)
! Very useful for the gribs processing 
if (sta(idx)%llpress) then
   cpress="yes"
   clev="_PR_"
else
   cpress="no"
   clev="_CH_"
   if (associated(sta(idx)%pres_t)) then
      cpress="yes"
      clev="_PR_"
      allocate(press_top(sta(idx)%nbbin))
      allocate(press_bot(sta(idx)%nbbin))
      do ij=1,sta(idx)%nbbin
         if ( sta(idx)%pres_t(ij) /= rindef .and. sta(idx)%pres_b(ij) /= rindef ) then
           press_top(ij)=sta(idx)%pres_t(ij)
           press_bot(ij)=sta(idx)%pres_b(ij)
         endif
      enddo
   endif 
endif

! Production of generic option files to be used for the plotting
if (lgenopt) then
  call genopt(idx,IGsat,IGsensor,mode,cpress)
endif


!Statistics Normalisation
if (sta(idx)%nbbin==0)  then
    nlevels=inpress
else
    nlevels=sta(idx)%nbbin      
endif
nbflags=sta(idx)%nbflag
nsteps=sta(idx)%nbr_tslot
nbsurfs=sta(idx)%nbsurf

! Define the end time validity of stats
do it=1, nsteps
   itime_dataDate(it)=int(sta(idx)%times(it)/10000)
   itime_dataTime(it)=sta(idx)%times(it)-itime_dataDate(it)*10000

   ifac=100000000

   yy1=int(sta(idx)%times(it)/ifac)
   mm1=(sta(idx)%times(it)-yy1*ifac)/1000000
   dd1=(sta(idx)%times(it)-yy1*ifac-mm1*1000000)/10000
   hh1=(sta(idx)%times(it)-yy1*ifac-mm1*1000000-dd1*10000)/100
   imin1=sta(idx)%times(it)-yy1*ifac-mm1*1000000-dd1*10000-hh1*100
   if (lminute) then
     call minincr(yy1,mm1,dd1,hh1,imin1,sta(idx)%tslot,yy2(it),mm2(it),dd2(it),hh2(it),imin2(it),err)
   else
     call minincr(yy1,mm1,dd1,hh1,imin1,sta(idx)%tslot*60,yy2(it),mm2(it),dd2(it),hh2(it),imin2(it),err)
   endif
enddo

if (sta(idx)%highresgrib == 'y') then
  nscans=max(1,sta(idx)%nbbin2)
  iphase=0
  if (sta(idx)%fovgrib == 'y') nscans=1
  if (sta(idx)%orbitstat == 'y')  nscans=2
  if (sta(idx)%gridtyp=='REGULAR') then
    nbgrlat=int(180/sta(idx)%resol)
  else
    nbgrlat=int(sta(idx)%resol)+1
  endif
  if (lgeogrib_norm) then
    loopflags: do if=1, nbflags
     loopparams: do ij=1, nparams
      loopscans: do isc=1, nscans
       looplevels: do il=1, nlevels
        loopsteps1: do it=1, nsteps
         looplat:  do ilat=1, nbgrlat
          if (sta(idx)%gridtyp=='REGULAR') then
            nbgrlon=2*nbgrlat
          else
            nbgrlon=gaussgrid(idx)%nlatpts(ilat)
          endif
          looplon: do ilon=1, nbgrlon
            if (statgridG(idx)%StatG(it,il,isc,2*nparams+1+ij,if)%stat2D(ilat,ilon) /= 0 &
              .and. statgridG(idx)%StatG(it,il,isc,ij,if)%stat2D(ilat,ilon) /= grib_missing ) then
             statgridG(idx)%StatG(it,il,isc,ij,if)%stat2D(ilat,ilon)=&
                statgridG(idx)%StatG(it,il,isc,ij,if)%stat2D(ilat,ilon)/&
                statgridG(idx)%StatG(it,il,isc,2*nparams+1+ij,if)%stat2D(ilat,ilon)
             statgridG(idx)%StatG(it,il,isc,ij+nparams,if)%stat2D(ilat,ilon)=&
                statgridG(idx)%StatG(it,il,isc,ij+nparams,if)%stat2D(ilat,ilon)/&
             statgridG(idx)%StatG(it,il,isc,2*nparams+1+ij,if)%stat2D(ilat,ilon) &
                - statgridG(idx)%StatG(it,il,isc,ij,if)%stat2D(ilat,ilon)**2
             statgridG(idx)%StatG(it,il,isc,ij+nparams,if)%stat2D(ilat,ilon)=&
               SQRT(MAX(0.0,statgridG(idx)%StatG(it,il,isc,ij+nparams,if)%stat2D(ilat,ilon)))
           else
             statgridG(idx)%StatG(it,il,isc,ij,if)%stat2D(ilat,ilon)=missingValue
             statgridG(idx)%StatG(it,il,isc,ij+nparams,if)%stat2D(ilat,ilon)=missingValue
           endif
          enddo looplon
         enddo looplat
        enddo loopsteps1
       enddo looplevels
      enddo loopscans
     enddo loopparams
    enddo loopflags
  else
!   Statistics are not normalized. A special treatment is needed to deal with cases where
!   the count is not the same for all paramters (e.g. departures are not set for all obs)
!   The goal is to have statistics in line with the final data count
    do if=1, nbflags
     do ij=1, nparams
      do il=1, nlevels
       do isc=1, nscans
        do it=1, nsteps
         do ilat=1, nbgrlat
          if (sta(idx)%gridtyp=='REGULAR') then
            nbgrlon=2*nbgrlat
          else
            nbgrlon=gaussgrid(idx)%nlatpts(ilat)
          endif
          do ilon=1, nbgrlon
           if (statgridG(idx)%StatG(it,il,isc,ij,if)%stat2D(ilat,ilon) == grib_missing)       &
             statgridG(idx)%StatG(it,il,isc,ij,if)%stat2D(ilat,ilon)=missingValue 
           if (statgridG(idx)%StatG(it,il,isc,2*nparams+1+ij,if)%stat2D(ilat,ilon)/=0 .and. &
             statgridG(idx)%StatG(it,il,isc,2*nparams+1+ij,if)%stat2D(ilat,ilon)/=        &
             statgridG(idx)%StatG(it,il,isc,2*nparams+1,if)%stat2D(ilat,ilon)) then
             statgridG(idx)%StatG(it,il,isc,ij,if)%stat2D(ilat,ilon)=             &
                 statgridG(idx)%StatG(it,il,isc,ij,if)%stat2D(ilat,ilon)*         &
                 statgridG(idx)%StatG(it,il,isc,2*nparams+1,if)%stat2D(ilat,ilon)/&
                 statgridG(idx)%StatG(it,il,isc,2*nparams+1+ij,if)%stat2D(ilat,ilon)
             statgridG(idx)%StatG(it,il,isc,ij+nparams,if)%stat2D(ilat,ilon)=     &
                 statgridG(idx)%StatG(it,il,isc,ij+nparams,if)%stat2D(ilat,ilon)* &
                 statgridG(idx)%StatG(it,il,isc,2*nparams+1,if)%stat2D(ilat,ilon)/&
                 statgridG(idx)%StatG(it,il,isc,2*nparams+1+ij,if)%stat2D(ilat,ilon)
           endif
          enddo
         enddo
        enddo
       enddo
      enddo
     enddo
    enddo
  endif
endif

! Normalize Low resolution gridded statistics
if (sta(idx)%lowresgrib == 'y') then
  nbhrlon=int(360/sta(idx)%zhlon)
  nbhrlat=int(180/sta(idx)%zhlat)
  nscans=max(1,sta(idx)%nbbin2)
  iphase=0
  if (sta(idx)%fovgrib == 'y') nscans=1
  if (sta(idx)%orbitstat == 'y')  nscans=2

  looplonh: do ilon=1, nbhrlon
   looplath: do ilat=1, nbhrlat
    loopsurf: do is=1, nbsurfs
     loopflagsh: do if=1, nbflags
      loopparamsh: do ij=1, nparams
       loopscansh: do isc=1, nscans
        looplevelsh: do il=1, nlevels
         loopsteps2: do it=1, nsteps
           if (statgridH(idx)%StatH(it,il,isc,2*nparams+1+ij,if,is)%stat2D(ilat,ilon) /= 0. &
              .and. statgridH(idx)%StatH(it,il,isc,ij,if,is)%stat2D(ilat,ilon) /= grib_missing) then
             statgridH(idx)%StatH(it,il,isc,ij,if,is)%stat2D(ilat,ilon)=&
               statgridH(idx)%StatH(it,il,isc,ij,if,is)%stat2D(ilat,ilon)/&
               statgridH(idx)%StatH(it,il,isc,2*nparams+1+ij,if,is)%stat2D(ilat,ilon)
             statgridH(idx)%StatH(it,il,isc,ij+nparams,if,is)%stat2D(ilat,ilon)=&
               statgridH(idx)%StatH(it,il,isc,ij+nparams,if,is)%stat2D(ilat,ilon)/&
             statgridH(idx)%StatH(it,il,isc,2*nparams+1+ij,if,is)%stat2D(ilat,ilon)&
               - statgridH(idx)%StatH(it,il,isc,ij,if,is)%stat2D(ilat,ilon)**2
             statgridH(idx)%StatH(it,il,isc,ij+nparams,if,is)%stat2D(ilat,ilon)=&
               SQRT(MAX(0.0,statgridH(idx)%StatH(it,il,isc,ij+nparams,if,is)%stat2D(ilat,ilon)))
           else
             statgridH(idx)%StatH(it,il,isc,ij,if,is)%stat2D(ilat,ilon)=missingValue
               statgridH(idx)%StatH(it,il,isc,ij+nparams,if,is)%stat2D(ilat,ilon)=missingValue
           endif
         enddo loopsteps2
        enddo looplevelsh
       enddo loopscansh
      enddo loopparamsh
     enddo loopflagsh
    enddo loopsurf
   enddo looplath
  enddo looplonh
endif

! Normalise solar time stats
if (sta(idx)%solartimegrib == 'y') then
  nscans=max(1,sta(idx)%nbbin2)
  iphase=0
  if (sta(idx)%fovgrib == 'y') nscans=1
  if (sta(idx)%orbitstat == 'y')  nscans=2
  loopflagsol: do if=1, nbflags
   loopparamsol: do ij=1, nparams
    looplevelsol: do il=1, nlevels
     loopscanssol: do isc=1, nscans
      loopstepssol: do it=1, 24
       if (statgridSOL(idx)%StatH(it,il,isc,2*nparams+1+ij,if,1)%stat2D(1,1) /= 0. &
         .and. statgridSOL(idx)%StatH(it,il,isc,ij,if,1)%stat2D(1,1) /= grib_missing) then
        statgridSOL(idx)%StatH(it,il,isc,ij,if,1)%stat2D(1,1)=&
          statgridSOL(idx)%StatH(it,il,isc,ij,if,1)%stat2D(1,1)/&
          statgridSOL(idx)%StatH(it,il,isc,2*nparams+1+ij,if,1)%stat2D(1,1)
        statgridSOL(idx)%StatH(it,il,isc,ij+nparams,if,1)%stat2D(1,1)=&
          statgridSOL(idx)%StatH(it,il,isc,ij+nparams,if,1)%stat2D(1,1)/&
        statgridSOL(idx)%StatH(it,il,isc,2*nparams+1+ij,if,1)%stat2D(1,1)&
          - statgridSOL(idx)%StatH(it,il,isc,ij,if,1)%stat2D(1,1)**2
        statgridSOL(idx)%StatH(it,il,isc,ij+nparams,if,1)%stat2D(1,1)=&
          SQRT(MAX(0.0,statgridSOL(idx)%StatH(it,il,isc,ij+nparams,if,1)%stat2D(1,1)))
       else
        statgridSOL(idx)%StatH(it,il,isc,ij,if,1)%stat2D(1,1)=missingValue
        statgridSOL(idx)%StatH(it,il,isc,ij+nparams,if,1)%stat2D(1,1)=missingValue
       endif
      enddo loopstepssol
     enddo loopscanssol
    enddo looplevelsol
   enddo loopparamsol
  enddo loopflagsol
endif

! Scan dependent stats. The normalization of statistics is optional at this level (treatment similar
! to High res gridded stats)
if (sta(idx)%fovgrib == 'y') then
  nbhrlon=int(360/sta(idx)%zhlon)
  nbhrlat=int(180/sta(idx)%zhlat)
  nscans=max(1,sta(idx)%nbbin2)

  do it=1, sta(idx)%nbr_tslot
   do if=1, nbflags
    do ij=1, nparams
     do il=1, nlevels
      do isc=1, nscans
       where ( statgridFV(idx)%StatFV(it,il,ij,if,isc)%stat2D(:,:) == grib_missing ) 
         statgridFV(idx)%StatFV(it,il,ij,if,isc)%stat2D(:,:)=missingValue
       endwhere
       where (statgridFV(idx)%StatFV(it,il,2*nparams+1+ij,if,isc)%stat2D(:,:)/=0 .and. &
               & statgridFV(idx)%StatFV(it,il,2*nparams+1+ij,if,isc)%stat2D(:,:)/=&
               & statgridFV(idx)%StatFV(it,il,2*nparams+1,if,isc)%stat2D(:,:))
         statgridFV(idx)%StatFV(it,il,ij,if,isc)%stat2D(:,:)=&
            & statgridFV(idx)%StatFV(it,il,ij,if,isc)%stat2D(:,:)*&
            & statgridFV(idx)%StatFV(it,il,2*nparams+1,if,isc)%stat2D(:,:)&
            & /statgridFV(idx)%StatFV(it,il,2*nparams+1+ij,if,isc)%stat2D(:,:)
         statgridFV(idx)%StatFV(it,il,ij+nparams,if,isc)%stat2D(:,:)=&
            & statgridFV(idx)%StatFV(it,il,ij+nparams,if,isc)%stat2D(:,:)*&
            & statgridFV(idx)%StatFV(it,il,2*nparams+1,if,isc)%stat2D(:,:)&
            & /statgridFV(idx)%StatFV(it,il,2*nparams+1+ij,if,isc)%stat2D(:,:)
        endwhere
      enddo
     enddo
    enddo
   enddo
  enddo
!   Approximative treatment in case the total obs number differs between diagnostics (missing diagnostics)
!   To be added
endif

! Normalize Low resolution gridded statistics
if (sta(idx)%locgrib == 'y' .and. sta(idx)%lloc) then
  nbhrlon=int(360/sta(idx)%zloclon)
  nbhrlat=int(180/sta(idx)%zloclat)
  nscans=max(1,sta(idx)%nbbin2)
  iphase=0
  if (sta(idx)%fovgrib == 'y') nscans=1
  if (sta(idx)%orbitstat == 'y')  nscans=2

  looplonloc: do ilon=1, nbhrlon
   looplatloc: do ilat=1, nbhrlat
    loopsurloc: do is=1, nbsurfs
     loopflagsloc: do if=1, nbflags
      loopparamsloc: do ij=1, nparams
       loopscansloc: do isc=1, nscans
        looplevelsloc: do il=1, nlevels
         loopstepsloc2: do it=1, nsteps
           if (statgridLOC(idx)%StatH(it,il,isc,2*nparams+1+ij,if,is)%stat2D(ilat,ilon) /= 0. &
              .and. statgridLOC(idx)%StatH(it,il,isc,ij,if,is)%stat2D(ilat,ilon) /= grib_missing) then
             statgridLOC(idx)%StatH(it,il,isc,ij,if,is)%stat2D(ilat,ilon)=&
               statgridLOC(idx)%StatH(it,il,isc,ij,if,is)%stat2D(ilat,ilon)/&
               statgridLOC(idx)%StatH(it,il,isc,2*nparams+1+ij,if,is)%stat2D(ilat,ilon)
             statgridLOC(idx)%StatH(it,il,isc,ij+nparams,if,is)%stat2D(ilat,ilon)=&
               statgridLOC(idx)%StatH(it,il,isc,ij+nparams,if,is)%stat2D(ilat,ilon)/&
             statgridLOC(idx)%StatH(it,il,isc,2*nparams+1+ij,if,is)%stat2D(ilat,ilon)&
               - statgridLOC(idx)%StatH(it,il,isc,ij,if,is)%stat2D(ilat,ilon)**2
             statgridLOC(idx)%StatH(it,il,isc,ij+nparams,if,is)%stat2D(ilat,ilon)=&
               SQRT(MAX(0.0,statgridLOC(idx)%StatH(it,il,isc,ij+nparams,if,is)%stat2D(ilat,ilon)))
           else
             statgridLOC(idx)%StatH(it,il,isc,ij,if,is)%stat2D(ilat,ilon)=missingValue
               statgridLOC(idx)%StatH(it,il,isc,ij+nparams,if,is)%stat2D(ilat,ilon)=missingValue
           endif
         enddo loopstepsloc2
        enddo looplevelsloc
       enddo loopscansloc
      enddo loopparamsloc
     enddo loopflagsloc
    enddo loopsurloc
   enddo looplatloc
  enddo looplonloc
endif

! Production of gribs

if (sta(idx)%highresgrib == 'y') then

! Define GRIB file names (for each channel/level)
  if (.not.lgeogrib_norm .or. .not.lgrib_chan_split) then
   if (istream /= 255) then
     write(geo_grib,'(5(A,A1),I3.3,A1,I3.3,A1,I1.1,A1,I8.8,A1,I4.4)') 'GEOgrib','_',cexpver,'_',TRIM(cstream),'_',&
          trim(sta(idx)%typnam),'_',TRIM(mode),'_',IGsat,'_',IGsensor,'_',istream,'_',dataDate,'_',datatime
     write(26,'(5(A,A1),I3.3,A1,I3.3,A1,I1.1)') 'GEOgrib','_',cexpver,'_',TRIM(cstream),'_',trim(sta(idx)%typnam),'_',&
            trim(mode),'_',IGsat,'_',IGsensor,'_',istream
   else
     write(geo_grib,'(5(A,A1),I3.3,A1,I3.3,A1,I8.8,A1,I4.4)') 'GEOgrib','_',cexpver,'_',TRIM(cstream),'_',&
            trim(sta(idx)%typnam),'_',TRIM(mode),'_',IGsat,'_',IGsensor,'_',dataDate,'_',datatime
     write(26,'(5(A,A1),I3.3,A1,I3.3)') 'GEOgrib','_',cexpver,'_',TRIM(cstream),'_',trim(sta(idx)%typnam),'_',&
            trim(mode),'_',IGsat,'_',IGsensor
   endif
  endif

  nscans=max(1,sta(idx)%nbbin2)
  iphase=0
  if (sta(idx)%fovgrib == 'y') nscans=1
  if (sta(idx)%orbitstat == 'y')  nscans=2

! Creation of Grib file from a template
  call grib_open_file(ifile,"obstatgrib2",'r')
  call grib_new_from_file(ifile,igrib,iret)
  lgrib_open=.false.

! SECTION 0
  call grib_set(igrib,"editionNumber",2)
  call grib_set(igrib,"discipline",0)

! SECTION 1
  call grib_set(igrib,"significanceOfReferenceTime",1)
  call grib_set(igrib,"typeOfProcessedData", 0)

! SECTION 3
  call grib_set(igrib,"marsClass",1)
  call grib_set(igrib,"marsType",2)
  call grib_set(igrib,"marsStream",1025)
  call grib_set(igrib,"experimentVersionNumber",TRIM(cexpver))

  if (sta(idx)%gridtyp=='REGULAR') then
    nbgrlat=int(180/sta(idx)%resol)
    nbgrlon=2*nbgrlat
    nbrdatapoints=nbgrlat*nbgrlon
    zgglat=sta(idx)%resol
    zgglon=sta(idx)%resol

    call grib_set(igrib,'gridType','regular_ll');
    call grib_set(igrib,"numberOfPointsAlongAParallel",nbgrlon)
    call grib_set(igrib,"numberOfPointsAlongAMeridian",nbgrlat)
    call grib_set(igrib,"latitudeOfFirstGridPointInDegrees", 90-(zgglat/2))
    call grib_set(igrib,"longitudeOfFirstGridPointInDegrees", zgglon/2)
    call grib_set(igrib,"latitudeOfLastGridPointInDegrees", -90+(zgglat/2))
    call grib_set(igrib,"longitudeOfLastGridPointInDegrees", 360-(zgglon/2))
    call grib_set(igrib,"iDirectionIncrementInDegrees", zgglon)
    call grib_set(igrib,"jDirectionIncrementInDegrees", zgglat)
    call grib_set(igrib,"iScansNegatively", 0)
    call grib_set(igrib,"jScansPositively", 0)
    call grib_set(igrib,"jPointsAreConsecutive", 0)
    call grib_set(igrib,"alternativeRowScanning", 0)

  elseif (sta(idx)%gridtyp=='REGGAUSSIAN') then

    nbgrlat=int(sta(idx)%resol)+1
    nbrdatapoints=2*nbgrlat*nbgrlat
    zgglon=180./nbgrlat
    call grib_set(igrib,'gridType','regular_gg');
    call grib_set(igrib,"numberOfPointsAlongAParallel",2*nbgrlat)
    call grib_set(igrib,"numberOfPointsAlongAMeridian",nbgrlat)
    call grib_set(igrib,"latitudeOfFirstGridPointInDegrees", gaussgrid(idx)%zgauslat(1))
    call grib_set(igrib,"longitudeOfFirstGridPointInDegrees", 0.)
    call grib_set(igrib,"latitudeOfLastGridPointInDegrees", gaussgrid(idx)%zgauslat(nbgrlat))
    call grib_set(igrib,"longitudeOfLastGridPointInDegrees", 360-zgglon)
    call grib_set(igrib,"numberOfParallelsBetweenAPoleAndTheEquator",nbgrlat/2)
    call grib_set(igrib,"iDirectionIncrementInDegrees", zgglon)
    call grib_set(igrib,"iScansNegatively", 0)
    call grib_set(igrib,"jScansPositively", 0)
    call grib_set(igrib,"jPointsAreConsecutive", 0)
    call grib_set(igrib,"alternativeRowScanning", 0)

  elseif (sta(idx)%gridtyp=='REDGAUSSIAN') then

    nbrdatapoints=0
    nbgrlat=int(sta(idx)%resol)+1
    do ilat=1, nbgrlat
       nbrdatapoints=nbrdatapoints+gaussgrid(idx)%nlatpts(ilat)
    enddo
    zgglon=360./gaussgrid(idx)%nlatpts(nbgrlat/2)
    call grib_set(igrib,'gridType','reduced_gg');
    call grib_set(igrib,"numberOfPointsAlongAMeridian",nbgrlat)
    call grib_set(igrib,"latitudeOfFirstGridPointInDegrees", gaussgrid(idx)%zgauslat(1))
    call grib_set(igrib,"longitudeOfFirstGridPointInDegrees", zgglon/2)
    call grib_set(igrib,"latitudeOfLastGridPointInDegrees", gaussgrid(idx)%zgauslat(nbgrlat))
    call grib_set(igrib,"longitudeOfLastGridPointInDegrees", 360-(zgglon/2))
    call grib_set(igrib,"numberOfParallelsBetweenAPoleAndTheEquator",nbgrlat/2)
    call grib_set(igrib,"iScansNegatively", 0)
    call grib_set(igrib,"jScansPositively", 0)
    call grib_set(igrib,"jPointsAreConsecutive", 0)
    call grib_set(igrib,"alternativeRowScanning", 0)
    call grib_set(igrib,'pl', gaussgrid(idx)%nlatpts(1:nbgrlat))
  endif

  nbflags=sta(idx)%nbflag
  looplevelwg: do il=1, nlevels
     lldata=.false.
     do it=1,sta(idx)%nbr_tslot
      do isc=1, nscans
       do if=1, nbflags
        lldata=(lldata .or. (sum(statgridG(idx)%statG(it,il,isc,2*nparams+1,if)%stat2D(:,:))>0))
       enddo
      enddo
     enddo
     if (.not.lldata) cycle looplevelwg

     if (lliasi) then      !IASI
      if (sta(idx)%nbchannels .gt. 0 ) then
        ichan=sta(idx)%channels(il)
        zfreq=iasifreq(miasiindex(ichan))
        ichan2=ichan
      else
        ichan=miasichannel(il)
        zfreq=iasifreq(il)
        ichan2=ichan
      endif
     elseif (llairs) then      !AIRS
      if (sta(idx)%nbchannels .gt. 0 ) then
        ichan=sta(idx)%channels(il)
        zfreq=airsfreq(mairsindex(ichan))
      else
        ichan=mairschannel(il)
        zfreq=airsfreq(il)
      endif
      ichan2=ichan
     elseif (llcris) then      !CrIS
      if (sta(idx)%nbchannels .gt. 0 ) then
        ichan=sta(idx)%channels(il)
        zfreq=crisfreq(mcrisindex(ichan))
      else
        ichan=mcrischannel(il)
        zfreq=crisfreq(il)
      endif
      ichan2=ichan
     elseif (sta(idx)%llpress) then
      ichan=sta(idx)%pres_t(il)
      ichan2=sta(idx)%pres_b(il)
     elseif (trim(cpress) == 'yes') then
      if (.not.lldata .or. sta(idx)%pres_t(il) == rindef) cycle looplevelwg
      ichan=press_top(il)
      ichan2=press_bot(il)
     else
      if (sta(idx)%nbchannels .gt. 0 ) then
       ichan=sta(idx)%channels(il)
       zfreq=sta(idx)%channels(il)
      else
       ichan=il
       zfreq=il
      endif
      ichan2=ichan
     endif
     if (lgrib_chan_split .and. lgeogrib_norm) then
       if (istream /= 255) then
         write(geo_grib,'(5(A,A1),I3.3,A1,I3.3,A1,I1.1,A4,I6.6,A1,I6.6,A1,I8.8,A1,I4.4)') 'GEOgrib','_',cexpver,'_', &
          & TRIM(cstream),'_',&
          & trim(sta(idx)%typnam),'_',TRIM(mode),'_',IGsat,'_',IGsensor,'_',istream,trim(clev),&
          & ichan,'_',ichan2,'_',dataDate,'_',datatime
         write(26,'(5(A,A1),I3.3,A1,I3.3,A1,I1.1,A4,I6.6,A1,I6.6)') 'GEOgrib','_',cexpver,'_',TRIM(cstream),'_', &
          & trim(sta(idx)%typnam),'_',&
          & trim(mode),'_',IGsat,'_',IGsensor,'_',istream,trim(clev),ichan,'_',ichan2
       else
         write(geo_grib,'(5(A,A1),I3.3,A1,I3.3,A4,I6.6,A1,I6.6,A1,I8.8,A1,I4.4)') 'GEOgrib','_',cexpver,'_',TRIM(cstream),'_',&
           & trim(sta(idx)%typnam),'_',TRIM(mode),'_',IGsat,'_',IGsensor,trim(clev),ichan,'_',ichan2,'_',dataDate,'_',datatime
         write(26,'(5(A,A1),I3.3,A1,I3.3,A4,I6.6,A1,I6.6)') 'GEOgrib','_',cexpver,'_',TRIM(cstream),'_',trim(sta(idx)%typnam),'_',&
           & trim(mode),'_',IGsat,'_',IGsensor,trim(clev),ichan,'_',ichan2
       endif
       lgrib_open=.false.
     endif


     loopscansg: do isc=1, nscans
       iscan=isc*sta(idx)%sizebin2
       if (sta(idx)%fovgrib == 'y' .or. sta(idx)%orbitstat == 'y') iscan=0
       if (sta(idx)%orbitstat == 'y') iphase=isc
       if (ioccult(1) .ne. -1) iphase=ioccult(1)
       loopsteps3: do it=1, nsteps
         call grib_set(igrib,"dataDate", itime_dataDate(it))
         call grib_set(igrib,"dataTime", itime_dataTime(it))
         loopflagwg: do if=1, nbflags
           iflag=sta(idx)%flagsel(if)
           loopparamwg: do ij=1, 2*nparams+1

!        Check the presence of data for this data selection
             lldata=(sum(statgridG(idx)%statG(it,il,isc,2*nparams+1,if)%stat2D(:,:))>0)

             if (lldata) then

             if (.not. lgrib_open) then
                lgrib_open=.true.
                call grib_open_file(outfile , geo_grib,'w')
             endif

             call grib_get_size(igrib,'values',ii)  
!        SECTION 4
             call grib_set(igrib,"productDefinitionTemplateNumber", 8)
             call grib_set(igrib,"codeType", sta(idx)%typ(1))
             call grib_set(igrib,"varno", sta(idx)%par(1))
             call grib_set(igrib,"platform", IGsat)
             call grib_set(igrib,"instrument", IGsens)
             call grib_set(igrib,"dataStream", istream)
             call grib_set(igrib,"reportType", ireport)
             call grib_set(igrib,"mask", 4)
             call grib_set(igrib,"observationDiagnostic",Statparam(ij))
             call grib_set(igrib,"dataSelection",iflag)
             call grib_set(igrib,"scanPosition", iscan)
             call grib_set(igrib,"phase", iphase)
             if (trim(cpress) == 'yes') then
               call grib_set(igrib,"typeOfSecondFixedSurface",100)
               call grib_set(igrib,"scaleFactorOfSecondFixedSurface",0)
               call grib_set(igrib,"scaledValueOfSecondFixedSurface",ichan2)
               call grib_set(igrib,"typeOfFirstFixedSurface",100)
             elseif (ityp == 250) then
               call grib_set(igrib,"typeOfFirstFixedSurface",102)
             else
               call grib_set(igrib,"typeOfFirstFixedSurface",0)
               call grib_set(igrib,"scaleFactorOfFirstFixedSurface",0)
             endif
             call grib_set(igrib,"scaledValueOfFirstFixedSurface",ichan)
             call grib_set(igrib,'missingValue',missingValue)

!          Define statistics time interval
             call grib_set(igrib,'indicatorOfUnitOfTimeRange',timeinc)
             call grib_set(igrib,'lengthOfTimeRange',sta(idx)%tslot)
             call grib_set(igrib,'indicatorOfUnitForTimeIncrement',1)
             call grib_set(igrib,'timeIncrement',sta(idx)%tslot)
             call grib_set(igrib,'yearOfEndOfOverallTimeInterval',yy2(it))
             call grib_set(igrib,'monthOfEndOfOverallTimeInterval',mm2(it))
             call grib_set(igrib,'dayOfEndOfOverallTimeInterval',dd2(it))
             call grib_set(igrib,'hourOfEndOfOverallTimeInterval',hh2(it))
             call grib_set(igrib,'minuteOfEndOfOverallTimeInterval',imin2(it))
             call grib_set(igrib,'secondOfEndOfOverallTimeInterval',0)
           
!        SECTION 6
             call grib_set(igrib,"bitMapIndicator",0)

!        SECTION 7
             call grib_set(igrib,"bitsPerValue", 16)
             call grib_set(igrib,"decimalScaleFactor", 0)
             allocate(Stat1D(nbrdatapoints)) 
  
             ip=1
             do ilat=1, nbgrlat
              if (sta(idx)%gridtyp .ne. 'REGULAR') then
                nbgrlon=gaussgrid(idx)%nlatpts(ilat)
              endif
              do ilon=1, nbgrlon
                if (statgridG(idx)%StatG(it,il,isc,ij,if)%stat2D(ilat,ilon) == grib_missing) & 
                  statgridG(idx)%StatG(it,il,isc,ij,if)%stat2D(ilat,ilon)=missingValue
                  Stat1D(ip)=statgridG(idx)%StatG(it,il,isc,ij,if)%stat2D(ilat,ilon)
                  ip=ip+1
              enddo
             enddo
  
             call grib_set(igrib,'values',Stat1D)

             call grib_write(igrib,outfile)

             deallocate(Stat1D)
             endif

           enddo loopparamwg 
         enddo loopflagwg
      enddo loopsteps3
    enddo loopscansg
    if (lgrib_chan_split .and. lgeogrib_norm .and. lgrib_open) call grib_close_file(outfile)
  enddo looplevelwg

  if ((.not. lgeogrib_norm .or. .not.lgrib_chan_split) .and. lgrib_open) call grib_close_file(outfile)
  call grib_release(igrib)

endif

if (sta(idx)%lowresgrib == 'y') then

! Define GRIB file names (for each channel/level)
  if (.not.lgrib_chan_split) then
   if (istream /= 255) then
     write(hov_grib,'(5(A,A1),I3.3,A1,I3.3,A1,I1.1,A1,I8.8,A1,I4.4)') 'HOVgrib','_',cexpver,'_',TRIM(cstream),'_',&
          trim(sta(idx)%typnam),'_',TRIM(mode),'_',IGsat,'_',IGsensor,'_',istream,'_',dataDate,'_',datatime
     write(26,'(5(A,A1),I3.3,A1,I3.3,A1,I1.1)') 'HOVgrib','_',cexpver,'_',TRIM(cstream),'_',trim(sta(idx)%typnam),'_',&
            trim(mode),'_',IGsat,'_',IGsensor,'_',istream
   else
     write(hov_grib,'(5(A,A1),I3.3,A1,I3.3,A1,I8.8,A1,I4.4)') 'HOVgrib','_',cexpver,'_',TRIM(cstream),'_',&
            trim(sta(idx)%typnam),'_',TRIM(mode),'_',IGsat,'_',IGsensor,'_',dataDate,'_',datatime
     write(26,'(5(A,A1),I3.3,A1,I3.3)') 'HOVgrib','_',cexpver,'_',TRIM(cstream),'_',trim(sta(idx)%typnam),'_',&
            trim(mode),'_',IGsat,'_',IGsensor
   endif
  endif

  nscans=max(1,sta(idx)%nbbin2)
  iphase=0
  if (sta(idx)%fovgrib == 'y') nscans=1
  if (sta(idx)%orbitstat == 'y')  nscans=2

  nbhrlon=int(360/sta(idx)%zhlon)
  nbhrlat=int(180/sta(idx)%zhlat)

  Statparam(2*nparams+1)=199

! Creation of Grib file from a template
  call grib_open_file(ifile,"obstatgrib2",'r')
  call grib_new_from_file(ifile,igrib,iret)
  lgrib_open=.false.

! SECTION 0
  call grib_set(igrib,"editionNumber",2)
  call grib_set(igrib,"discipline",0)

! SECTION 1
  call grib_set(igrib,"significanceOfReferenceTime",1)
  call grib_set(igrib,"typeOfProcessedData", 6)

! SECTION 3
  call grib_set(igrib,"marsClass",1)
  call grib_set(igrib,"marsType",2)
  call grib_set(igrib,"marsStream",1025)
  call grib_set(igrib,"experimentVersionNumber",TRIM(cexpver))

  call grib_set(igrib,'gridType','regular_ll');
  call grib_set(igrib,"numberOfPointsAlongAParallel",nbhrlon)
  call grib_set(igrib,"numberOfPointsAlongAMeridian",nbhrlat)
  call grib_set(igrib,"latitudeOfFirstGridPointInDegrees", 90-(sta(idx)%zhlat/2))
  call grib_set(igrib,"longitudeOfFirstGridPointInDegrees", sta(idx)%zhlon/2)
  call grib_set(igrib,"latitudeOfLastGridPointInDegrees", -90+(sta(idx)%zhlat/2))
  call grib_set(igrib,"longitudeOfLastGridPointInDegrees", 360-(sta(idx)%zhlon/2))
  call grib_set(igrib,"iDirectionIncrementInDegrees", sta(idx)%zhlon)
  call grib_set(igrib,"jDirectionIncrementInDegrees", sta(idx)%zhlat)
  call grib_set(igrib,"iScansNegatively", 0)
  call grib_set(igrib,"jScansPositively", 0)
  call grib_set(igrib,"jPointsAreConsecutive", 0)
  call grib_set(igrib,"alternativeRowScanning", 0)

  nbrdatapoints=nbhrlon*nbhrlat

  nbflags=sta(idx)%nbflag
    looplevelwh: do il=1, nlevels
      lldata=.false.
      do it=1, sta(idx)%nbr_tslot
       do isc=1, nscans
        do is=1, nbsurfs
         do if=1, nbflags 
          lldata=(lldata .or. sum(statgridH(idx)%statH(it,il,isc,2*nparams+1,if,is)%stat2D(:,:))>0)
         enddo
        enddo
       enddo
      enddo
      if (.not.lldata) cycle looplevelwh

      if (lliasi) then
       if (sta(idx)%nbchannels .gt. 0 ) then
         ichan=sta(idx)%channels(il)
         zfreq=iasifreq(miasiindex(ichan))
       else
         ichan=miasichannel(il)
         zfreq=iasifreq(il)
       endif
       ichan2=ichan
      elseif (llairs) then
       if (sta(idx)%nbchannels .gt. 0 ) then
         ichan=sta(idx)%channels(il)
         zfreq=airsfreq(mairsindex(ichan))
       else
         ichan=mairschannel(il)
         zfreq=airsfreq(il)
       endif
       ichan2=ichan
      elseif (llcris) then
       if (sta(idx)%nbchannels .gt. 0 ) then
         ichan=sta(idx)%channels(il)
         zfreq=crisfreq(mcrisindex(ichan))
       else
         ichan=mcrischannel(il)
         zfreq=crisfreq(il)
       endif
       ichan2=ichan
      elseif (sta(idx)%llpress) then
       ichan=sta(idx)%pres_t(il)
       ichan2=sta(idx)%pres_b(il)
      elseif (trim(cpress) == 'yes') then
       if (.not.lldata .or. sta(idx)%pres_t(il) == rindef) cycle looplevelwh
       ichan=press_top(il)
       ichan2=press_bot(il)
      else
       if (sta(idx)%nbchannels .gt. 0 ) then
         ichan=sta(idx)%channels(il)
         zfreq=sta(idx)%channels(il)
       else
         ichan=il
         zfreq=il
       endif
       ichan2=ichan
      endif

! Define GRIB file names
      if (lgrib_chan_split) then
       if ( istream /= 255 ) then
        write(hov_grib,'(5(A,A1),I3.3,A1,I3.3,A1,I1.1,A4,I6.6,A1,I6.6,A1,I8.8,A1,I4.4)') 'HOVgrib','_',cexpver,'_',&
              trim(cstream),'_',trim(sta(idx)%typnam),'_',trim(mode),'_',IGsat,'_',IGsensor,'_',istream,trim(clev),&
              ichan,'_',ichan2,'_',dataDate,'_',datatime 
        write(26,'(5(A,A1),I3.3,A1,I3.3,A1,I1.1,A4,I6.6,A1,I6.6)') 'HOVgrib','_',cexpver,'_',trim(cstream),'_',&
              trim(sta(idx)%typnam),'_',trim(mode),'_',IGsat,'_',IGsensor,'_',istream,trim(clev),ichan,'_',ichan2
       else
        write(hov_grib,'(5(A,A1),I3.3,A1,I3.3,A4,I6.6,A1,I6.6,A1,I8.8,A1,I4.4)') 'HOVgrib','_',cexpver,'_',&
              trim(cstream),'_',trim(sta(idx)%typnam),'_',trim(mode),'_',IGsat,'_',IGsensor,trim(clev),ichan,'_',&
              ichan2,'_',dataDate,'_',datatime 
        write(26,'(5(A,A1),I3.3,A1,I3.3,A4,I6.6,A1,I6.6)') 'HOVgrib','_',cexpver,'_',trim(cstream),'_',&
              trim(sta(idx)%typnam),'_',trim(mode),'_',IGsat,'_',IGsensor,trim(clev),ichan,'_',ichan2
       endif
       lgrib_open=.false.
      endif

      loopscans4: do isc=1, nscans
        iscan=isc*sta(idx)%sizebin2
        if (sta(idx)%fovgrib == 'y' .or. sta(idx)%orbitstat == 'y') iscan=0
        if (sta(idx)%orbitstat == 'y') iphase=isc
        if (ioccult(1) .ne. -1) iphase=ioccult(1)
        loopsteps4: do it=1, nsteps
         call grib_set(igrib,"dataDate", itime_dataDate(it))
         call grib_set(igrib,"dataTime", itime_dataTime(it))
         loopsurfh: do is=1, nbsurfs
          loopflagwh: do if=1, nbflags
           iflag=sta(idx)%flagsel(if)
           loopparamwh: do ij=1, 2*nparams+1
  
!        Check the presence of data for this data selection
            lldata=(sum(statgridH(idx)%statH(it,il,isc,2*nparams+1,if,is)%stat2D(:,:))>0)

            if (lldata) then 

            if (.not. lgrib_open) then
              lgrib_open=.true.
              call grib_open_file(outfile , hov_grib,'w')
            endif

!        SECTION 4
            call grib_set(igrib,"productDefinitionTemplateNumber", 8)
            call grib_set(igrib,"codeType", sta(idx)%typ(1))
            call grib_set(igrib,"varno", sta(idx)%par(1))
            call grib_set(igrib,"platform", IGsat)
            call grib_set(igrib,"instrument", IGsens)
            call grib_set(igrib,"dataStream", istream)
            call grib_set(igrib,"reportType", ireport)
            call grib_set(igrib,"mask", sta(idx)%surfs(is))
            call grib_set(igrib,"observationDiagnostic",Statparam(ij))
            call grib_set(igrib,"dataSelection",iflag)
            call grib_set(igrib,"scanPosition", iscan)
            call grib_set(igrib,"phase", iphase)
            if ( trim(cpress) == 'yes' ) then
              call grib_set(igrib,"scaleFactorOfSecondFixedSurface",0)
              call grib_set(igrib,"scaledValueOfSecondFixedSurface",ichan2)
              call grib_set(igrib,"typeOfFirstFixedSurface",100)
            elseif (ityp == 250) then
              call grib_set(igrib,"typeOfFirstFixedSurface",102)
            else
              call grib_set(igrib,"typeOfFirstFixedSurface",0)
              call grib_set(igrib,"scaleFactorOfFirstFixedSurface",0)
            endif
            call grib_set(igrib,"scaledValueOfFirstFixedSurface",ichan)
  
            call grib_set(igrib,'missingValue',missingValue)
  
!          Define statistics time interval
            call grib_set(igrib,'indicatorOfUnitOfTimeRange',timeinc)
            call grib_set(igrib,'lengthOfTimeRange',sta(idx)%tslot)
            call grib_set(igrib,'indicatorOfUnitForTimeIncrement',1)
            call grib_set(igrib,'timeIncrement',sta(idx)%tslot)
            call grib_set(igrib,'yearOfEndOfOverallTimeInterval',yy2(it))
            call grib_set(igrib,'monthOfEndOfOverallTimeInterval',mm2(it))
            call grib_set(igrib,'dayOfEndOfOverallTimeInterval',dd2(it))
            call grib_set(igrib,'hourOfEndOfOverallTimeInterval',hh2(it))
            call grib_set(igrib,'minuteOfEndOfOverallTimeInterval',imin2(it))
            call grib_set(igrib,'secondOfEndOfOverallTimeInterval',0)

!        SECTION 6
            call grib_set(igrib,"bitMapIndicator",0)

!        SECTION 7
            call grib_set(igrib,"bitsPerValue", 16)
            call grib_set(igrib,"decimalScaleFactor", 0)


            allocate(Stat1D(nbrdatapoints)) 

            ip=1
            do ilat=1, nbhrlat
              do ilon=1, nbhrlon
                if (statgridH(idx)%StatH(it,il,isc,ij,if,is)%stat2D(ilat,ilon) == grib_missing) & 
                     statgridH(idx)%StatH(it,il,isc,ij,if,is)%stat2D(ilat,ilon)=missingValue
                  Stat1D(ip)=statgridH(idx)%StatH(it,il,isc,ij,if,is)%stat2D(ilat,ilon)
                  ip=ip+1
              enddo
            enddo
            call grib_set(igrib,'values',Stat1D)
            call grib_write(igrib,outfile)
  
            deallocate(Stat1D)

           endif
  
          enddo loopparamwh 
         enddo loopflagwh
        enddo loopsurfh
       enddo loopsteps4
      enddo loopscans4
      if (lgrib_chan_split .and. lgrib_open) call grib_close_file(outfile)
  enddo looplevelwh

  if (.not.lgrib_chan_split .and. lgrib_open) call grib_close_file(outfile)
  call grib_release(igrib)

endif

if (sta(idx)%solartimegrib == 'y') then

 if (.not.lgrib_chan_split) then
   if (istream /= 255) then
     write(solt_grib,'(5(A,A1),I3.3,A1,I3.3,A1,I1.1,A1,I8.8,A1,I4.4)') 'SOLTgrib','_',cexpver,'_',TRIM(cstream),'_',&
          trim(sta(idx)%typnam),'_',TRIM(mode),'_',IGsat,'_',IGsensor,'_',istream,'_',dataDate,'_',datatime
     write(26,'(5(A,A1),I3.3,A1,I3.3,A1,I1.1)') 'SOLTgrib','_',cexpver,'_',TRIM(cstream),'_',trim(sta(idx)%typnam),'_',&
            trim(mode),'_',IGsat,'_',IGsensor,'_',istream
   else
     write(solt_grib,'(5(A,A1),I3.3,A1,I3.3,A1,I8.8,A1,I4.4)') 'SOLTgrib','_',cexpver,'_',TRIM(cstream),'_',&
            trim(sta(idx)%typnam),'_',TRIM(mode),'_',IGsat,'_',IGsensor,'_',dataDate,'_',datatime
     write(26,'(5(A,A1),I3.3,A1,I3.3)') 'SOLTgrib','_',cexpver,'_',TRIM(cstream),'_',trim(sta(idx)%typnam),'_',&
            trim(mode),'_',IGsat,'_',IGsensor
   endif
 endif


  nscans=max(1,sta(idx)%nbbin2)
  iphase=0
  if (sta(idx)%fovgrib == 'y') nscans=1
  if (sta(idx)%orbitstat == 'y')  nscans=2

  Statparam(2*nparams+1)=199

! Creation of Grib file from a template
  call grib_open_file(ifile,"obstatgrib2",'r')
  call grib_new_from_file(ifile,igrib,iret)
  lgrib_open=.false.

! SECTION 0
  call grib_set(igrib,"editionNumber",2)
  call grib_set(igrib,"discipline",0)

! SECTION 1
  call grib_set(igrib,"significanceOfReferenceTime",1)
  call grib_set(igrib,"typeOfProcessedData", 6)

! SECTION 3
  call grib_set(igrib,"marsClass",1)
  call grib_set(igrib,"marsType",2)
  call grib_set(igrib,"marsStream",1025)
  call grib_set(igrib,"experimentVersionNumber",TRIM(cexpver))

  call grib_set(igrib,'gridType','regular_ll');
  call grib_set(igrib,"numberOfPointsAlongAParallel",1)
  call grib_set(igrib,"numberOfPointsAlongAMeridian",1)
  call grib_set(igrib,"latitudeOfFirstGridPointInDegrees", 0.)
  call grib_set(igrib,"longitudeOfFirstGridPointInDegrees", 180.)
  call grib_set(igrib,"latitudeOfLastGridPointInDegrees", 0.)
  call grib_set(igrib,"longitudeOfLastGridPointInDegrees", 180.)
  call grib_set(igrib,"iDirectionIncrementInDegrees", 360.)
  call grib_set(igrib,"jDirectionIncrementInDegrees", 180.)
  call grib_set(igrib,"iScansNegatively", 0)
  call grib_set(igrib,"jScansPositively", 0)
  call grib_set(igrib,"jPointsAreConsecutive", 0)
  call grib_set(igrib,"alternativeRowScanning", 0)

  nbrdatapoints=1

  nbflags=sta(idx)%nbflag
  looplevelsol2: do il=1, nlevels
  lldata=.false.
  do it=1, sta(idx)%nbr_tslot
   do isc=1, nscans
    do if=1, nbflags
      lldata=(lldata .or. sum(statgridSOL(idx)%statH(it,il,isc,2*nparams+1,if,1)%stat2D(:,:))>0)
    enddo
   enddo
  enddo
 if (.not.lldata) cycle looplevelsol2

  if (lliasi) then
    if (sta(idx)%nbchannels .gt. 0 ) then
     ichan=sta(idx)%channels(il)
     zfreq=iasifreq(miasiindex(ichan))
    else
     ichan=miasichannel(il)
     zfreq=iasifreq(il)
    endif
    ichan2=ichan
  elseif (llairs) then
    if (sta(idx)%nbchannels .gt. 0 ) then
      ichan=sta(idx)%channels(il)
      zfreq=airsfreq(mairsindex(ichan))
    else
      ichan=mairschannel(il)
      zfreq=airsfreq(il)
    endif
    ichan2=ichan
  elseif (llcris) then
    if (sta(idx)%nbchannels .gt. 0 ) then
      ichan=sta(idx)%channels(il)
      zfreq=crisfreq(mcrisindex(ichan))
    else
      ichan=mcrischannel(il)
      zfreq=crisfreq(il)
    endif
    ichan2=ichan
  elseif (sta(idx)%llpress) then
    ichan=sta(idx)%pres_t(il)
    ichan2=sta(idx)%pres_b(il)
  elseif (trim(cpress) == 'yes') then
    if (.not.lldata .or. sta(idx)%pres_t(il) == rindef) cycle looplevelsol2
     ichan=press_top(il)
     ichan2=press_bot(il)
    else
     if (sta(idx)%nbchannels .gt. 0 ) then
      ichan=sta(idx)%channels(il)
      zfreq=sta(idx)%channels(il)
     else
      ichan=il
      zfreq=il
     endif
      ichan2=ichan
  endif
! Define GRIB file names
  if (lgrib_chan_split) then
   if ( istream /= 255 ) then
    write(solt_grib,'(5(A,A1),I3.3,A1,I3.3,A1,I1.1,A4,I6.6,A1,I6.6,A1,I8.8,A1,I4.4)') 'SOLTgrib','_',cexpver,'_',&
      trim(cstream),'_',trim(sta(idx)%typnam),'_',trim(mode),'_',IGsat,'_',IGsensor,'_',istream,trim(clev),&
      ichan,'_',ichan2,'_',dataDate,'_',datatime 
    write(26,'(5(A,A1),I3.3,A1,I3.3,A1,I1.1,A4,I6.6,A1,I6.6)') 'SOLTgrib','_',cexpver,'_',trim(cstream),'_',&
      trim(sta(idx)%typnam),'_',trim(mode),'_',IGsat,'_',IGsensor,'_',istream,trim(clev),ichan,'_',ichan2
   else
    write(solt_grib,'(5(A,A1),I3.3,A1,I3.3,A4,I6.6,A1,I6.6,A1,I8.8,A1,I4.4)') 'SOLTgrib','_',cexpver,'_',&
      trim(cstream),'_',trim(sta(idx)%typnam),'_',trim(mode),'_',IGsat,'_',IGsensor,trim(clev),ichan,'_',&
    ichan2,'_',dataDate,'_',datatime 
    write(26,'(5(A,A1),I3.3,A1,I3.3,A4,I6.6,A1,I6.6)') 'SOLTgrib','_',cexpver,'_',trim(cstream),'_',&
      trim(sta(idx)%typnam),'_',trim(mode),'_',IGsat,'_',IGsensor,trim(clev),ichan,'_',ichan2
   endif
   lgrib_open=.false.
  endif

  loopscans5: do isc=1, nscans
   iscan=isc*sta(idx)%sizebin2
   if (sta(idx)%fovgrib == 'y' .or. sta(idx)%orbitstat == 'y') iscan=0
   if (sta(idx)%orbitstat == 'y') iphase=isc
   if (ioccult(1) .ne. -1) iphase=ioccult(1)
   loopsteps5: do it=1, 24
     call grib_set(igrib,"dataDate", dataDate)
     call grib_set(igrib,"dataTime", (it-1)*100)
     yy1=int(idatecycle/1000000)
     mm1=(idatecycle-yy1*1000000)/10000
     dd1=(idatecycle-yy1*1000000-mm1*10000)/100
     hh1=it-1
     call hourincr(yy1,mm1,dd1,hh1,1,yy,mm,dd,hh,err)
     loopflagsol2: do if=1, nbflags
      iflag=sta(idx)%flagsel(if)
      loopparamsol2: do ij=1, 2*nparams+1

!        Check the presence of data for this data selection
       lldata=(sum(statgridSOL(idx)%statH(it,il,isc,2*nparams+1,if,1)%stat2D(:,:))>0)

       if (lldata) then
        if (.not. lgrib_open) then
          lgrib_open=.true.
          call grib_open_file(outfile , solt_grib,'w')
         endif
!        SECTION 4
       call grib_set(igrib,"productDefinitionTemplateNumber", 8)
       call grib_set(igrib,"codeType", sta(idx)%typ(1))
       call grib_set(igrib,"varno", sta(idx)%par(1))
       call grib_set(igrib,"platform", IGsat)
       call grib_set(igrib,"instrument", IGsens)
       call grib_set(igrib,"dataStream", istream)
       call grib_set(igrib,"reportType", ireport)
       call grib_set(igrib,"mask",4)
       call grib_set(igrib,"observationDiagnostic",Statparam(ij))
       call grib_set(igrib,"dataSelection",iflag)
       call grib_set(igrib,"scanPosition", iscan)
       call grib_set(igrib,"phase", iphase)
       if ( trim(cpress) == 'yes' ) then
         call grib_set(igrib,"scaleFactorOfSecondFixedSurface",0)
         call grib_set(igrib,"scaledValueOfSecondFixedSurface",ichan2)
         call grib_set(igrib,"typeOfFirstFixedSurface",100)
       elseif (ityp == 250) then
         call grib_set(igrib,"typeOfFirstFixedSurface",102)
       else
         call grib_set(igrib,"typeOfFirstFixedSurface",0)
         call grib_set(igrib,"scaleFactorOfFirstFixedSurface",0)
       endif
       call grib_set(igrib,"scaledValueOfFirstFixedSurface",ichan)

       call grib_set(igrib,'missingValue',missingValue)

!          Define statistics time interval
       call grib_set(igrib,'indicatorOfUnitOfTimeRange',timeinc)
       call grib_set(igrib,'lengthOfTimeRange',1)
       call grib_set(igrib,'indicatorOfUnitForTimeIncrement',1)
       call grib_set(igrib,'timeIncrement',1)
       call grib_set(igrib,'yearOfEndOfOverallTimeInterval',yy)
       call grib_set(igrib,'monthOfEndOfOverallTimeInterval',mm)
       call grib_set(igrib,'dayOfEndOfOverallTimeInterval',dd)
       call grib_set(igrib,'hourOfEndOfOverallTimeInterval',hh)
       call grib_set(igrib,'minuteOfEndOfOverallTimeInterval',0)
       call grib_set(igrib,'secondOfEndOfOverallTimeInterval',0)

!        SECTION 6
       call grib_set(igrib,"bitMapIndicator",0)

!        SECTION 7
       call grib_set(igrib,"bitsPerValue", 16)
       call grib_set(igrib,"decimalScaleFactor", 0)


       allocate(Stat1D(nbrdatapoints)) 

       ip=1
       if (statgridSOL(idx)%StatH(it,il,isc,ij,if,1)%stat2D(1,1) == grib_missing) & 
             statgridSOL(idx)%StatH(it,il,isc,ij,if,1)%stat2D(1,1)=missingValue
         Stat1D(1)=statgridSOL(idx)%StatH(it,il,isc,ij,if,1)%stat2D(1,1)

       call grib_set(igrib,'values',Stat1D)

       call grib_write(igrib,outfile)

       deallocate(Stat1D)
       endif

      enddo loopparamsol2 
     enddo loopflagsol2
    enddo loopsteps5
   enddo loopscans5
  if (lgrib_chan_split .and. lgrib_open) call grib_close_file(outfile)
  enddo looplevelsol2

  if (.not.lgrib_chan_split .and. lgrib_open) call grib_close_file(outfile)
  call grib_release(igrib)

endif

if (sta(idx)%fovgrib == 'y') then

! Define GRIB file names
  if ( istream /= 255 ) then
   write(fov_grib,'(5(A,A1),I3.3,A1,I3.3,A1,I1.1,A1,I8.8,A1,I4.4)') 'FOVgrib','_',cexpver,'_',&
     trim(cstream),'_',trim(sta(idx)%typnam),'_',trim(mode),'_',IGsat,'_',IGsensor,'_',&
       istream,'_',dataDate,'_',datatime 
   write(26,'(5(A,A1),I3.3,A1,I3.3,A1,I1.1)') 'FOVgrib','_',cexpver,'_',trim(cstream),'_',&
            trim(sta(idx)%typnam),'_',trim(mode),'_',IGsat,'_',IGsensor,'_',istream
  else
   write(fov_grib,'(5(A,A1),I3.3,A1,I3.3,A1,I8.8,A1,I4.4)') 'FOVgrib','_',cexpver,'_',&
           trim(cstream),'_',trim(sta(idx)%typnam),'_',trim(mode),'_',IGsat,'_',IGsensor,'_',dataDate,'_',datatime 
   write(26,'(5(A,A1),I3.3,A1,I3.3)') 'FOVgrib','_',cexpver,'_',trim(cstream),'_',&
            trim(sta(idx)%typnam),'_',trim(mode),'_',IGsat,'_',IGsensor
  endif

  nscans=max(1,sta(idx)%nbbin2)

  Statparam(2*nparams+1)=198

  lgrib_open=.false.

! Creation of Grib file from a template
  call grib_open_file(ifile,"obstatgrib2",'r')
  call grib_new_from_file(ifile,igrib,iret)

! SECTION 0
  call grib_set(igrib,"editionNumber",2)
  call grib_set(igrib,"discipline",0)

! SECTION 1
  call grib_set(igrib,"significanceOfReferenceTime",1)
  call grib_set(igrib,"typeOfProcessedData", 6)

! SECTION 3
  call grib_set(igrib,"marsClass",1)
  call grib_set(igrib,"marsType",2)
  call grib_set(igrib,"marsStream",1025)
  call grib_set(igrib,"experimentVersionNumber",TRIM(cexpver))

  call grib_set(igrib,'gridType','regular_ll');
  call grib_set(igrib,"numberOfPointsAlongAParallel",nbhrlon)
  call grib_set(igrib,"numberOfPointsAlongAMeridian",nbhrlat)
  call grib_set(igrib,"latitudeOfFirstGridPointInDegrees", 90-(sta(idx)%zhlat/2))
  call grib_set(igrib,"longitudeOfFirstGridPointInDegrees", sta(idx)%zhlon/2)
  call grib_set(igrib,"latitudeOfLastGridPointInDegrees", -90+(sta(idx)%zhlat/2))
  call grib_set(igrib,"longitudeOfLastGridPointInDegrees", 360-(sta(idx)%zhlon/2))
  call grib_set(igrib,"iDirectionIncrementInDegrees", sta(idx)%zhlon)
  call grib_set(igrib,"jDirectionIncrementInDegrees", sta(idx)%zhlat)
  call grib_set(igrib,"iScansNegatively", 0)
  call grib_set(igrib,"jScansPositively", 0)
  call grib_set(igrib,"jPointsAreConsecutive", 0)
  call grib_set(igrib,"alternativeRowScanning", 0)

  nbrdatapoints=nbhrlon*nbhrlat

  nbflags=sta(idx)%nbflag
  looplevelwfv: do il=1, nlevels
   lldata=.false.
   do it=1, sta(idx)%nbr_tslot
    do if=1, nbflags
     do isc=1, nscans
      lldata=(lldata .or. sum(statgridFV(idx)%statFV(it,il,2*nparams+1,if,isc)%stat2D(:,:))>0)
     enddo
    enddo
   enddo
   if (.not.lldata) cycle looplevelwfv

   if (lliasi) then
     if (sta(idx)%nbchannels .gt. 0 ) then
      ichan=sta(idx)%channels(il)
      zfreq=iasifreq(miasiindex(ichan))
     else
      ichan=miasichannel(il)
      zfreq=iasifreq(il)
     endif
     ichan2=ichan
   elseif (llairs) then
     if (sta(idx)%nbchannels .gt. 0 ) then
       ichan=sta(idx)%channels(il)
       zfreq=airsfreq(mairsindex(ichan))
     else
       ichan=mairschannel(il)
       zfreq=airsfreq(il)
     endif
       ichan2=ichan
   elseif (llcris) then
     if (sta(idx)%nbchannels .gt. 0 ) then
       ichan=sta(idx)%channels(il)
       zfreq=crisfreq(mcrisindex(ichan))
     else
       ichan=mcrischannel(il)
       zfreq=crisfreq(il)
     endif
       ichan2=ichan
   elseif (sta(idx)%llpress) then
     ichan=sta(idx)%pres_t(il)
     ichan2=sta(idx)%pres_b(il)
   elseif (trim(cpress) == 'yes') then
     if (.not.lldata .or. sta(idx)%pres_t(il) == rindef) cycle looplevelwfv
       ichan=press_top(il)
       ichan2=press_bot(il)
     else
     if (sta(idx)%nbchannels .gt. 0 ) then
       ichan=sta(idx)%channels(il)
       zfreq=sta(idx)%channels(il)
     else
       ichan=il
       zfreq=il
     endif
     ichan2=ichan
   endif

   loopsteps6: do it=1, nsteps
     call grib_set(igrib,"dataDate", itime_dataDate(it))
     call grib_set(igrib,"dataTime", itime_dataTime(it))
     loopsurffv: do is=1, nscans
      Iscan=is*sta(idx)%sizebin2
      loopflagwfv: do if=1, nbflags
       iflag=sta(idx)%flagsel(if)
        loopparamwfv: do ij=1, 2*nparams+1

!        Check the presence of data for this data selection
         lldata=(sum(statgridFV(idx)%statFV(it,il,2*nparams+1,if,is)%stat2D(:,:))>0)

         if (lldata) then

          if (.not.lgrib_open) then
            lgrib_open=.true.
            call grib_open_file(outfile, fov_grib,'w')
          endif

!        SECTION 4
         call grib_set(igrib,"productDefinitionTemplateNumber", 8)
         call grib_set(igrib,"codeType", sta(idx)%typ(1))
         call grib_set(igrib,"varno", sta(idx)%par(1))
         call grib_set(igrib,"platform", IGsat)
         call grib_set(igrib,"instrument", IGsens)
         call grib_set(igrib,"dataStream", istream)
         call grib_set(igrib,"reportType", ireport)
         call grib_set(igrib,"mask", 4)
         call grib_set(igrib,"observationDiagnostic",Statparam(ij))
         call grib_set(igrib,"dataSelection",iflag)
         call grib_set(igrib,"scanPosition", Iscan)
         if ( trim(cpress) == 'yes' ) then
           call grib_set(igrib,"typeOfSecondFixedSurface",100)
           call grib_set(igrib,"scaleFactorOfSecondFixedSurface",0)
           call grib_set(igrib,"scaledValueOfSecondFixedSurface",ichan2)
           call grib_set(igrib,"typeOfFirstFixedSurface",100)
         elseif (ityp == 250) then
           call grib_set(igrib,"typeOfFirstFixedSurface",102)
         else
           call grib_set(igrib,"scaleFactorOfFirstFixedSurface",0)
           call grib_set(igrib,"typeOfFirstFixedSurface",0)
         endif
         call grib_set(igrib,"scaledValueOfFirstFixedSurface",ichan)

         call grib_set(igrib,'missingValue',missingValue)

!          Define statistics time interval
         call grib_set(igrib,'indicatorOfUnitOfTimeRange',timeinc)
         call grib_set(igrib,'lengthOfTimeRange',sta(idx)%tslot)
         call grib_set(igrib,'indicatorOfUnitForTimeIncrement',1)
         call grib_set(igrib,'timeIncrement',sta(idx)%tslot)
         call grib_set(igrib,'yearOfEndOfOverallTimeInterval',yy2(it))
         call grib_set(igrib,'monthOfEndOfOverallTimeInterval',mm2(it))
         call grib_set(igrib,'dayOfEndOfOverallTimeInterval',dd2(it))
         call grib_set(igrib,'hourOfEndOfOverallTimeInterval',hh2(it))
         call grib_set(igrib,'minuteOfEndOfOverallTimeInterval',imin2(it))
         call grib_set(igrib,'secondOfEndOfOverallTimeInterval',0)

!        SECTION 6
         call grib_set(igrib,"bitMapIndicator",0)

!        SECTION 7
         call grib_set(igrib,"bitsPerValue", 16)
         call grib_set(igrib,"decimalScaleFactor", 0)


         allocate(Stat1D(nbrdatapoints)) 

         ip=1
         do ilat=1, nbhrlat
          do ilon=1, nbhrlon
           if (statgridFV(idx)%StatFV(it,il,ij,if,is)%stat2D(ilat,ilon) == grib_missing) & 
             statgridFV(idx)%StatFV(it,il,ij,if,is)%stat2D(ilat,ilon)=missingValue
             Stat1D(ip)=statgridFV(idx)%StatFV(it,il,ij,if,is)%stat2D(ilat,ilon)
             ip=ip+1
          enddo
         enddo

         call grib_set(igrib,'values',Stat1D)

         call grib_write(igrib,outfile)

         deallocate(Stat1D)
        endif

      enddo loopparamwfv 
     enddo loopflagwfv
    enddo loopsurffv
   enddo loopsteps6
  enddo looplevelwfv

  if (lgrib_open) call grib_close_file(outfile)

  call grib_release(igrib)

endif

if (sta(idx)%locgrib == 'y' .and. sta(idx)%lloc) then

! Define GRIB file names (for each channel/level)
 if (.not.lgrib_chan_split) then
   if (istream /= 255) then
     write(loc_grib,'(5(A,A1),I3.3,A1,I3.3,A1,I1.1,A1,I8.8,A1,I4.4)') 'LOCgrib','_',cexpver,'_',TRIM(cstream),'_',&
          trim(sta(idx)%typnam),'_',TRIM(mode),'_',IGsat,'_',IGsensor,'_',istream,'_',dataDate,'_',datatime
     write(26,'(5(A,A1),I3.3,A1,I3.3,A1,I1.1)') 'LOCgrib','_',cexpver,'_',TRIM(cstream),'_',trim(sta(idx)%typnam),'_',&
            trim(mode),'_',IGsat,'_',IGsensor,'_',istream
   else
     write(loc_grib,'(5(A,A1),I3.3,A1,I3.3,A1,I8.8,A1,I4.4)') 'LOCgrib','_',cexpver,'_',TRIM(cstream),'_',&
            trim(sta(idx)%typnam),'_',TRIM(mode),'_',IGsat,'_',IGsensor,'_',dataDate,'_',datatime
     write(26,'(5(A,A1),I3.3,A1,I3.3)') 'LOCgrib','_',cexpver,'_',TRIM(cstream),'_',trim(sta(idx)%typnam),'_',&
            trim(mode),'_',IGsat,'_',IGsensor
   endif
 endif


  nscans=max(1,sta(idx)%nbbin2)
  iphase=0
  if (sta(idx)%fovgrib == 'y') nscans=1
  if (sta(idx)%orbitstat == 'y')  nscans=2

  nbhrlon=int(360/sta(idx)%zloclon)
  nbhrlat=int(180/sta(idx)%zloclat)

  Statparam(2*nparams+1)=199

! Creation of Grib file from a template
  call grib_open_file(ifile,"obstatgrib2",'r')
  call grib_new_from_file(ifile,igrib,iret)
  lgrib_open=.false.

! SECTION 0
  call grib_set(igrib,"editionNumber",2)
  call grib_set(igrib,"discipline",0)

! SECTION 1
  call grib_set(igrib,"significanceOfReferenceTime",1)
  call grib_set(igrib,"typeOfProcessedData", 6)

! SECTION 3
  call grib_set(igrib,"marsClass",1)
  call grib_set(igrib,"marsType",2)
  call grib_set(igrib,"marsStream",1025)
  call grib_set(igrib,"experimentVersionNumber",TRIM(cexpver))

  call grib_set(igrib,'gridType','regular_ll');
  call grib_set(igrib,"numberOfPointsAlongAParallel",nbhrlon)
  call grib_set(igrib,"numberOfPointsAlongAMeridian",nbhrlat)
  call grib_set(igrib,"latitudeOfFirstGridPointInDegrees", 90-(sta(idx)%zloclat/2))
  call grib_set(igrib,"longitudeOfFirstGridPointInDegrees", sta(idx)%zloclon/2)
  call grib_set(igrib,"latitudeOfLastGridPointInDegrees", -90+(sta(idx)%zloclat/2))
  call grib_set(igrib,"longitudeOfLastGridPointInDegrees", 360-(sta(idx)%zloclon/2))
  call grib_set(igrib,"iDirectionIncrementInDegrees", sta(idx)%zloclon)
  call grib_set(igrib,"jDirectionIncrementInDegrees", sta(idx)%zloclat)
  call grib_set(igrib,"iScansNegatively", 0)
  call grib_set(igrib,"jScansPositively", 0)
  call grib_set(igrib,"jPointsAreConsecutive", 0)
  call grib_set(igrib,"alternativeRowScanning", 0)

  nbrdatapoints=nbhrlon*nbhrlat

  nbflags=sta(idx)%nbflag
    looplevelwloc: do il=1, nlevels
      lldata=.false.
      do it=1, sta(idx)%nbr_tslot
       do isc=1, nscans
        do is=1, nbsurfs
         do if=1, nbflags 
          lldata=(lldata .or. sum(statgridLOC(idx)%statH(it,il,isc,2*nparams+1,if,is)%stat2D(:,:))>0)
         enddo
        enddo
       enddo
      enddo
      if (.not.lldata) cycle looplevelwloc

      if (lliasi) then
       if (sta(idx)%nbchannels .gt. 0 ) then
         ichan=sta(idx)%channels(il)
         zfreq=iasifreq(miasiindex(ichan))
       else
         ichan=miasichannel(il)
         zfreq=iasifreq(il)
       endif
       ichan2=ichan
      elseif (llairs) then
       if (sta(idx)%nbchannels .gt. 0 ) then
         ichan=sta(idx)%channels(il)
         zfreq=airsfreq(mairsindex(ichan))
       else
         ichan=mairschannel(il)
         zfreq=airsfreq(il)
       endif
       ichan2=ichan
      elseif (llcris) then
       if (sta(idx)%nbchannels .gt. 0 ) then
         ichan=sta(idx)%channels(il)
         zfreq=crisfreq(mcrisindex(ichan))
       else
         ichan=mcrischannel(il)
         zfreq=crisfreq(il)
       endif
       ichan2=ichan
      elseif (sta(idx)%llpress) then
       ichan=sta(idx)%pres_t(il)
       ichan2=sta(idx)%pres_b(il)
      elseif (trim(cpress) == 'yes') then
       if (.not.lldata .or. sta(idx)%pres_t(il) == rindef) cycle looplevelwloc
       ichan=press_top(il)
       ichan2=press_bot(il)
      else
       if (sta(idx)%nbchannels .gt. 0 ) then
         ichan=sta(idx)%channels(il)
         zfreq=sta(idx)%channels(il)
       else
         ichan=il
         zfreq=il
       endif
       ichan2=ichan
      endif

! Define GRIB file names
      if (lgrib_chan_split) then
       if ( istream /= 255 ) then
        write(loc_grib,'(5(A,A1),I3.3,A1,I3.3,A1,I1.1,A4,I6.6,A1,I6.6,A1,I8.8,A1,I4.4)') 'LOCgrib','_',cexpver,'_',&
              trim(cstream),'_',trim(sta(idx)%typnam),'_',trim(mode),'_',IGsat,'_',IGsensor,'_',istream,trim(clev),&
              ichan,'_',ichan2,'_',dataDate,'_',datatime 
        write(26,'(5(A,A1),I3.3,A1,I3.3,A1,I1.1,A4,I6.6,A1,I6.6)') 'LOCgrib','_',cexpver,'_',trim(cstream),'_',&
              trim(sta(idx)%typnam),'_',trim(mode),'_',IGsat,'_',IGsensor,'_',istream,trim(clev),ichan,'_',ichan2
       else
        write(loc_grib,'(5(A,A1),I3.3,A1,I3.3,A4,I6.6,A1,I6.6,A1,I8.8,A1,I4.4)') 'LOCgrib','_',cexpver,'_',&
              trim(cstream),'_',trim(sta(idx)%typnam),'_',trim(mode),'_',IGsat,'_',IGsensor,trim(clev),ichan,'_',&
              ichan2,'_',dataDate,'_',datatime 
        write(26,'(5(A,A1),I3.3,A1,I3.3,A4,I6.6,A1,I6.6)') 'LOCgrib','_',cexpver,'_',trim(cstream),'_',&
              trim(sta(idx)%typnam),'_',trim(mode),'_',IGsat,'_',IGsensor,trim(clev),ichan,'_',ichan2
       endif
       lgrib_open=.false.
      endif

      loopscansloc4: do isc=1, nscans
        iscan=isc*sta(idx)%sizebin2
        if (sta(idx)%fovgrib == 'y' .or. sta(idx)%orbitstat == 'y') iscan=0
        if (sta(idx)%orbitstat == 'y') iphase=isc
        if (ioccult(1) .ne. -1) iphase=ioccult(1)
        loopstepsloc4: do it=1, nsteps
         call grib_set(igrib,"dataDate", itime_dataDate(it))
         call grib_set(igrib,"dataTime", itime_dataTime(it))
         loopsurfloc: do is=1, nbsurfs
          loopflagwloc: do if=1, nbflags
           iflag=sta(idx)%flagsel(if)
           loopparamwloc: do ij=1, 2*nparams+1
  
!        Check the presence of data for this data selection
            lldata=(sum(statgridLOC(idx)%statH(it,il,isc,2*nparams+1,if,is)%stat2D(:,:))>0)
            
            if (lldata) then
             if (.not.lgrib_open) then
               lgrib_open=.true.
               call grib_open_file(outfile, loc_grib,'w')
             endif

!        SECTION 4
            call grib_set(igrib,"productDefinitionTemplateNumber", 8)
            call grib_set(igrib,"codeType", sta(idx)%typ(1))
            call grib_set(igrib,"varno", sta(idx)%par(1))
            call grib_set(igrib,"platform", IGsat)
            call grib_set(igrib,"instrument", IGsens)
            call grib_set(igrib,"dataStream", istream)
            call grib_set(igrib,"reportType", ireport)
            call grib_set(igrib,"mask", sta(idx)%surfs(is))
            call grib_set(igrib,"observationDiagnostic",Statparam(ij))
            call grib_set(igrib,"dataSelection",iflag)
            call grib_set(igrib,"scanPosition", iscan)
            call grib_set(igrib,"phase", iphase)
            if ( trim(cpress) == 'yes' ) then
              call grib_set(igrib,"scaleFactorOfSecondFixedSurface",0)
              call grib_set(igrib,"scaledValueOfSecondFixedSurface",ichan2)
              call grib_set(igrib,"typeOfFirstFixedSurface",100)
              call grib_set(igrib,"scaleFactorOfFirstFixedSurface",0)
            elseif (ityp == 250) then
              call grib_set(igrib,"typeOfFirstFixedSurface",102)
            else
              call grib_set(igrib,"typeOfFirstFixedSurface",0)
              call grib_set(igrib,"scaleFactorOfFirstFixedSurface",0)
            endif
            call grib_set(igrib,"scaledValueOfFirstFixedSurface",ichan)
  
            call grib_set(igrib,'missingValue',missingValue)
  
!          Define statistics time interval
            call grib_set(igrib,'indicatorOfUnitOfTimeRange',timeinc)
            call grib_set(igrib,'lengthOfTimeRange',sta(idx)%tslot)
            call grib_set(igrib,'indicatorOfUnitForTimeIncrement',1)
            call grib_set(igrib,'timeIncrement',sta(idx)%tslot)
            call grib_set(igrib,'yearOfEndOfOverallTimeInterval',yy2(it))
            call grib_set(igrib,'monthOfEndOfOverallTimeInterval',mm2(it))
            call grib_set(igrib,'dayOfEndOfOverallTimeInterval',dd2(it))
            call grib_set(igrib,'hourOfEndOfOverallTimeInterval',hh2(it))
            call grib_set(igrib,'minuteOfEndOfOverallTimeInterval',imin2(it))
            call grib_set(igrib,'secondOfEndOfOverallTimeInterval',0)

!        SECTION 6
            call grib_set(igrib,"bitMapIndicator",0)

!        SECTION 7
            call grib_set(igrib,"bitsPerValue", 16)
            call grib_set(igrib,"decimalScaleFactor", 0)


            allocate(Stat1D(nbrdatapoints)) 

            ip=1
            do ilat=1, nbhrlat
               do ilon=1, nbhrlon
                  if (statgridLOC(idx)%StatH(it,il,isc,ij,if,is)%stat2D(ilat,ilon) == grib_missing) & 
                       statgridLOC(idx)%StatH(it,il,isc,ij,if,is)%stat2D(ilat,ilon)=missingValue
                  Stat1D(ip)=statgridLOC(idx)%StatH(it,il,isc,ij,if,is)%stat2D(ilat,ilon)
                  ip=ip+1
               enddo
            enddo

            call grib_set(igrib,'values',Stat1D)
  
            call grib_write(igrib,outfile)
  
            deallocate(Stat1D)
            endif
  
          enddo loopparamwloc 
         enddo loopflagwloc
        enddo loopsurfloc
       enddo loopstepsloc4
      enddo loopscansloc4
      if (lgrib_chan_split .and. lgrib_open) call grib_close_file(outfile)
  enddo looplevelwloc

  if (.not.lgrib_chan_split .and. lgrib_open) call grib_close_file(outfile)
  call grib_release(igrib)

endif

end
