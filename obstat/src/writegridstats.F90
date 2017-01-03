#ifdef RS6K
@PROCESS NOCHECK
#endif
subroutine writegridstats(idx)
!DEC$ OPTIMIZE:1
!    
!    DESCRIPTION
!    -----------
!    Produce gridded files for high and low resolution gridded statistics
!    Grib files are generated per channel/level following a naming rule based
!    on EXPVER, STREAM, DATA TYPE, DATA PARAM, VERTICAL LEVEL TYPE, VERTICAL LEVEL, 
!    DATE and TIME
!
!    INTERFACE
!    ---------
!       call writegridstats(idx)
!         where  idx  =  stat block index
!
!    EXTERNALS
!    ---------
!       GRIB_API
!
!    MODIFICATIONS
!    -------------
!
!     M. DAHOUI          ECMWF         2015/09         *Oroginal*         
!     New routine replacing writegribs.F90: allows the generation of gridded statistics in grib and netcdf formats        
!
!

use globvar
use obsdata
use statsoft
use bufrcodes
use general
use msgpass
use grib_api
use obstat_def


implicit none

INCLUDE 'netcdf.inc'


integer, intent(in)  :: idx

integer              :: ii,ik,ij,if,it,is,nparams,nlevels,nbsurfs,nbflags,nsteps,ilat,ilon,jlat,jlon,il,ip
integer              :: id1, id2, id3, id4, id5, id6
integer              :: ichan, ichan2, iflag
integer              :: nbgrlat, nbgrlon, nbhrlat,nbhrlon,nbrdatapoints
integer              :: centre, level
integer              :: outfile, ifile, iret
integer              :: igrib
integer              :: err

integer              :: IGsensor, IGexper, IGsat, IGsens, Iscan, iphase
integer              :: ioccult(sta(idx)%nbins)
integer              :: iobscodetype
integer              :: istream
integer              :: Ireport
integer              :: ityp

integer              :: timeinc

real                 :: zfreq
integer              :: indicatorOfParameter

integer              :: IparamCateg, IparamNumb

integer              :: nbpl, nscans, isc, nphases

integer, dimension(:), allocatable :: Statparam


real  :: zgglon, zgglat, miss
real  :: missingValue

real, allocatable :: press_top(:), press_bot(:)

character(LEN=250)   :: geo_grib, hov_grib, solt_grib, fov_grib, loc_grib, optfile

character(LEN=250)   :: cdummy

character(LEN=20)    :: mode

character(LEN=3)     :: cpress

character(LEN=4)    :: clev

logical              :: lldata, lgrib_open
logical              :: lmoccult, lmsat, lmsens     ! test if multiple occultations, satellites and sensors
logical              :: llairs, lliasi, llcris

INTEGER, allocatable :: count(:), start(:), countData(:), startData(:)





if (myproc > 1) return
if (insdef==0) return

ityp=sta(idx)%typ(1)



if (lnetcdf) then
  missingValue=9999.
else
  missingValue=-1*grib_missing
endif

lldata=.false.


istream=255
if (sta(idx)%nbstreams .gt. 0 ) istream=sta(idx)%streams(1)

! Define report type
if (allocated(iireporttype) .and. ireporttype /= nindef ) then
  ireport=sta(idx)%reportype(1)/10000
  if (ireport .gt. 65535) ireport=0
else
  ireport=0
endif

ioccult=-1
lmoccult=.false.
if (ityp==250 ) then
  do ij=1, sta(idx)%nbins
    IGsat=sta(idx)%satellite
    IGsensor=sta(idx)%sensor
    if (sta(idx)%instrum(ij) /= 999) then
      ioccult(ij)=sta(idx)%instrum(ij)-int(sta(idx)%instrum(ij)/10)*10
      if (ij .gt. 1) then
        if (.not. lmoccult .and. ioccult(ij) /= ioccult(ij-1)) lmoccult=.true.
      elseif (ioccult(ij) .gt. 1) then
        lmoccult=.true. 
      endif
    else
      lmoccult=.true.
    endif
  enddo
  if (lmoccult) ioccult=3
endif

lmsat=.false.
lmsens=.false.
if (sta(idx)%iswild .and. sta(idx)%nbins .gt. 1) then
 IGsat=sta(idx)%satellite
 IGsensor=sta(idx)%sensor
endif

IGsat=sta(idx)%satellite
IGsensor=sta(idx)%sensor
IGsens=IGsensor

llairs=(IGsensor==11)
lliasi=(IGsensor==16)
llcris=(IGsensor==27)


! define GRIB2 parameter category and number based on the data type
  mode=trim(sta(idx)%varnam(1))
select case (trim(sta(idx)%varnam(1)))
  case ('U','U10m')
      if (IGsensor /= 999) IGsens=IGsensor+2000  !Offset value added to AMVs and SCAT instruments ID 
      if ( sta(idx)%nbpar .eq.2 .and. trim(sta(idx)%varnam(2)) .eq. 'V' ) then
         mode="windspeed"
      elseif ( sta(idx)%nbpar .eq.2 .and. trim(sta(idx)%varnam(2)) .eq. 'U' ) then
         mode="winddir"
      elseif ( sta(idx)%nbpar .eq.2 .and. trim(sta(idx)%varnam(2)) .eq. 'V10m') then
         mode="10mwindspeed"
      elseif ( sta(idx)%nbpar .eq.2 .and. trim(sta(idx)%varnam(2)) .eq. 'U10m' ) then
         mode="10mwinddir"
      elseif ( trim(sta(idx)%varnam(1)) .eq. 'U10m' ) then
         mode="10mucomp"
      else
         mode="ucomp"
      endif
  case ('V','V10m')
      if (IGsensor /= 999) IGsens=IGsensor+2000  !Offset value added to AMVs and SCAT instruments ID 
      if ( sta(idx)%nbpar .eq.2 .and. trim(sta(idx)%varnam(2)) .eq. 'U' ) then
        mode="vectordiff"
      elseif ( sta(idx)%nbpar .eq.2 .and. trim(sta(idx)%varnam(2)) .eq. 'U10m' ) then
        mode="10mvectordiff"
      elseif ( trim(sta(idx)%varnam(1)) .eq. 'V10m' ) then
        mode="10mvcomp"
      else
        mode="vcomp"
      endif
  case ('p')
      mode="pressure"
  case ('RH2m')
      mode="RH2m"
  case ('ff')
      mode="wind-speed"
  case ('Tb')
      mode="tb"
  case ('T')
      if ( sta(idx)%nbpar .eq.2 .and. (trim(sta(idx)%varnam(2)) .eq. 'q' .or. trim(sta(idx)%varnam(2)) .eq. 'Q') ) then
        mode="RH"
      else
        mode="temp"
      endif
  case ('O3')
      mode="o3"
  case ('CO')
      mode="co"
  case ('AOD')
      mode="Aerosol"
  case ('PWC')
      mode="pwc"
  case ('Alpha')
      if (ioccult(1) == 0) then
        mode="gpsroS"
      elseif (ioccult(1) == 1) then 
        mode="gpsroR"
      elseif (ioccult(1) == 3) then
        mode="gpsro"
      endif
  case ('T2m')
      mode="t2m"
  case ('GO3')
      mode="go3"
  case ('NO2')
      mode="no2"
  case ('CO2')
      mode="co2"
  case ('snow')
      if (any(sta(idx)%itm(1)==(/86,89/))) mode="snowno"    
      if (any(sta(idx)%itm(1)==(/87,88/))) mode="snowobs"
end select 

! Definitions related to parameters to be written in the GRIB file (statgribParams values are set in obstat_def.F90)
! For data counts 199 is used for normalised (ready for use) statistics, 198 is used if statistics are not normalized 
! Non normalized stats should be normalized before use. After the normalisation process the number 197 is assigned to the 
! data counts
  nparams=sta(idx)%nbitm
  if (allocated(Statparam)) deallocate(Statparam)
  if (allocated(param_name)) deallocate(param_name)
  if (allocated(param_title)) deallocate(param_title)
  allocate(Statparam(2*nparams+1))
  allocate(param_name(2*nparams))
  allocate(param_title(2*nparams))
  do ij=1, nparams
     call params_def(sta(idx)%itm(ij),Statparam(ij),param_name(ij),param_title(ij))
     Statparam(ij+nparams)=Statparam(ij)+1
     param_name(ij+nparams)=trim(param_name(ij))//"_stdv"
     param_title(ij+nparams)="standard deviation of "//trim(param_title(ij))
  enddo
  if (lgeogrib_norm) then
    Statparam(2*nparams+1)=199
  else
    Statparam(2*nparams+1)=198
  endif

if (istream /= 255) then
  if (lnetcdf) then
    WRITE(*,*)   "Producing netcdf file for instrument=", IGsat, IGsensor, istream
  else
    WRITE(*,*)   "Producing grib file for instrument=", IGsat, IGsensor, istream
  endif
else
  if (lnetcdf) then
    WRITE(*,*)   "Producing netcdf file for instrument=", IGsat, IGsensor
  else
    WRITE(*,*)   "Producing grib file for instrument=", IGsat, IGsensor
  endif
endif
if (iverb>1) then
  write(6,*) "                for param(s)= ",sta(idx)%varnam(1:sta(idx)%nbpar)  
  do ij=1, sta(idx)%nbitm
    write(6,*) "              for item= ",sta(idx)%itm(ij),'netcdf number=',Statparam(ij),'  ', &
       trim(cobit(sta(idx)%itm(ij)))
  enddo
  write(6,*) "                for flag(s)= ",sta(idx)%flagsel(1:sta(idx)%nbflag)
endif



! Production of generic option files to be used for the plotting
if (lgenopt) then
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
       if ( abs(sta(idx)%pres_t(ij)) /= abs(rindef) .and. abs(sta(idx)%pres_b(ij)) /= abs(rindef) ) then
         press_top(ij)=sta(idx)%pres_t(ij)
         press_bot(ij)=sta(idx)%pres_b(ij)
       endif
    enddo
   endif
  endif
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
             lldata=.true.    !Some data exist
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
           lldata=.true.    !Some data exist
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
             lldata=.true.    !Some data exist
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
         lldata=.true.    !Some data exist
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
       if (.not.lldata) lldata=(sum(statgridFV(idx)%StatFV(it,il,2*nparams+1+ij,if,isc)%stat2D(:,:))>0)
       where (statgridFV(idx)%StatFV(it,il,2*nparams+1+ij,if,isc)%stat2D(:,:)/=0 .and. &
         statgridFV(idx)%StatFV(it,il,2*nparams+1+ij,if,isc)%stat2D(:,:)/=&
            statgridFV(idx)%StatFV(it,il,2*nparams+1,if,isc)%stat2D(:,:))
         statgridFV(idx)%StatFV(it,il,ij,if,isc)%stat2D(:,:)=&
            statgridFV(idx)%StatFV(it,il,ij,if,isc)%stat2D(:,:)*&
            statgridFV(idx)%StatFV(it,il,2*nparams+1,if,isc)%stat2D(:,:)&
            /statgridFV(idx)%StatFV(it,il,2*nparams+1+ij,if,isc)%stat2D(:,:)
         statgridFV(idx)%StatFV(it,il,ij+nparams,if,isc)%stat2D(:,:)=&
            statgridFV(idx)%StatFV(it,il,ij+nparams,if,isc)%stat2D(:,:)*&
            statgridFV(idx)%StatFV(it,il,2*nparams+1,if,isc)%stat2D(:,:)&
            /statgridFV(idx)%StatFV(it,il,2*nparams+1+ij,if,isc)%stat2D(:,:)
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
             lldata=.true.    !Some data exist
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

! production of gridded statistics

if (sta(idx)%highresgrib == 'y' .and. lldata) then
  if (lnetcdf) then
    call create_obstat_netcdf(idx,"GEO",mode,nlevels,IGsat,IGsensor,istream,ioccult,&
      &nbgrlat,nbgrlon,nbrdatapoints)
  else
    call create_obstat_grib(idx,"GEO",mode,nlevels,nparams,IGsat,IGsensor,istream,ioccult,ireport,&
      &nbgrlat,nbgrlon,nbrdatapoints,Statparam)
  endif

endif

if (sta(idx)%lowresgrib == 'y' .and. lldata) then
  if (lnetcdf) then
    call create_obstat_netcdf(idx,"HOV",mode,nlevels,IGsat,IGsensor,istream,ioccult,&
    &nbgrlat,nbgrlon,nbrdatapoints)
  else
    call create_obstat_grib(idx,"HOV",mode,nlevels,nparams,IGsat,IGsensor,istream,ioccult,ireport,&
    &nbgrlat,nbgrlon,nbrdatapoints,Statparam)
  endif

endif

if (sta(idx)%solartimegrib == 'y' .and. lldata) then
 
  if (lnetcdf) then
    call create_obstat_netcdf(idx,"SOL",mode,nlevels,IGsat,IGsensor,istream,ioccult,&
    &nbgrlat,nbgrlon,nbrdatapoints)
  else
    call create_obstat_grib(idx,"SOL",mode,nlevels,nparams,IGsat,IGsensor,istream,ioccult,ireport,&
    &nbgrlat,nbgrlon,nbrdatapoints,Statparam)
  endif

endif

if (sta(idx)%fovgrib == 'y' .and. lldata) then


  if (lnetcdf) then
    call create_obstat_netcdf(idx,"FOV",mode,nlevels,IGsat,IGsensor,istream,ioccult,&
      &nbgrlat,nbgrlon,nbrdatapoints)
  else
    call create_obstat_grib(idx,"FOV",mode,nlevels,nparams,IGsat,IGsensor,istream,ioccult,ireport,&
      &nbgrlat,nbgrlon,nbrdatapoints,Statparam)
  endif

endif

if (sta(idx)%locgrib == 'y' .and. sta(idx)%lloc .and. lldata) then

  if (lnetcdf) then
    call create_obstat_netcdf(idx,"LOC",mode,nlevels,IGsat,IGsensor,istream,ioccult,&
    &nbgrlat,nbgrlon,nbrdatapoints)
  else
    call create_obstat_grib(idx,"LOC",mode,nlevels,nparams,IGsat,IGsensor,istream,ioccult,ireport,&
    &nbgrlat,nbgrlon,nbrdatapoints,Statparam)
  endif

endif

end subroutine 

subroutine create_obstat_netcdf(idx,filetype, mode, nlevels,IGsat,IGsensor,istream,ioccult,&
    nbgrlat, nbgrlon, nbrdatapoints)

  use obstat_def
  use obsdata
  use statsoft
  use globvar
  use mod_check_err , only : check_err

  implicit none

  INCLUDE 'netcdf.inc'

  character(len=20), intent(in) :: mode
  character(len=3), intent(in) :: filetype
  integer :: ncid
  integer, intent(in) :: idx, nlevels, IGsat,IGsensor,istream
  integer, intent(inout) :: nbgrlat, nbgrlon, nbrdatapoints

  integer :: nbflags, nscans, nphases, nbsurfs
  integer :: ioccult(sta(idx)%nbins)
  integer :: nparams

  integer(kind=8), allocatable :: itime_dataDate(:), itime_dataTime(:), yyyymmddhh1(:),yyyymmddhh2(:)
  integer(kind=8)  :: ifac, itime
  integer :: imin1, yy, mm, dd, hh, imin
  integer :: yy1, mm1, dd1, hh1, yy2,mm2,dd2,hh2,imin2
  integer :: dataDate, dataTime
  integer :: nsteps

  integer :: ichan, ichan2
  integer :: iret, ilat, ilon, ij, it, iflag
  integer :: isurf, ilev, isc, iphase, iscan, ip, if
  integer :: istep

  integer  :: start(2), count(2)
  integer, allocatable :: startData(:), CountData(:)

  real :: zfreq
  real :: zgglat, zgglon
  real :: missingValue

  real, allocatable :: lats(:), lons(:), lons_gauss(:,:)
  real, allocatable :: Stat3D(:,:,:), zval(:)
  real, allocatable :: press_top(:), press_bot(:)

  character(len=60)   :: cname
  character(len=3)    :: cpress
  character(len=40)   :: csatellite, csensor
  character(len=80)   :: cflags, csurfaces
  character(len=20)   :: csurface
  character(len=40)   :: cflag
  character(LEN=4)    :: clev
  character(len=250)  :: filename

  !NetCDF definitions
 INTEGER :: &
    ndims       ,&! # of dimensions
    nvars       ,&! # of variables
    natts       ,&! # of attributes
    recdim      ,&! record dimension
    varid       ,&! variable handle
    varid_t=-1     ,&! variable handle
    varid_top=-1   ,&! variable handle
    varid_bot=-1   ,&! variable handle
    varid_lev=-1   ,&! variable handle
    varid_flag=-1  ,&!
    varid_lat=-1  ,&!
    varid_lon=-1  ,&!
    varid_pos=-1  ,&!
    varid_surface=-1  ,&!
    varid_phase=-1  ,&!
    varid_scan=-1  ,&! variable ids
    varid_date=-1  ,&! variable handle
    varid_enddate=-1  ,&! variable handle
    varid_hours=-1  ,&! variable handle
    varid_count=-1

  integer :: nvdims_field

  integer  ::  dimid_lat, dimid_lon, dimid_lev, dimid_flag, dimid_surf, dimid_phase,&
             dimid_scan, dimid_time, dimid_pos

  INTEGER, allocatable :: varid_field(:)
  INTEGER :: vdims_field(7)

  logical lliasi, llcris, llairs

  llairs=(IGsensor==11)
  lliasi=(IGsensor==16)
  llcris=(IGsensor==27)


  missingValue=9999.

! Define Date and Time
  dataDate=idatecycle/100
  dataTime=mod(idatecycle,100)*100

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
       if ( abs(sta(idx)%pres_t(ij)) /= abs(rindef) .and. abs(sta(idx)%pres_b(ij)) /= abs(rindef) ) then
         press_top(ij)=sta(idx)%pres_t(ij)
         press_bot(ij)=sta(idx)%pres_b(ij)
       endif
      enddo
   endif 
  endif

! define dimensions
  nparams=sta(idx)%nbitm
  nbflags=sta(idx)%nbflag
  nscans=max(1,sta(idx)%nbbin2)
  if (adjustr(filetype)=="SOL") then
    nsteps=24
    istep=1
  else
    nsteps=sta(idx)%nbr_tslot
    istep=sta(idx)%tslot
  endif
  if (sta(idx)%fovgrib=='y' .and. filetype/="FOV") nscans=1
  if (sta(idx)%orbitstat == 'y') nscans=2
  nphases=1
  if (sta(idx)%orbitstat == 'y') nphases=2
  if (filetype == "HOV") then
    nbsurfs=sta(idx)%nbsurf
    csurfaces=""
    do isurf=1, nbsurfs
      call surfs_def(sta(idx)%surfs(isurf),csurface)
      csurfaces=trim(csurfaces)//trim(csurface)//":"
    enddo
  else
    nbsurfs=1
    csurfaces="All surfaces"
  endif

  cflags=""
  do iflag=1, nbflags
    cflag=""
    call flags_def(sta(idx)%flagsel(iflag),cflag)
    cflags=trim(cflags)//trim(cflag)//":"
  enddo



! Define the end time validity of stats
  allocate(itime_dataDate(nsteps))
  allocate(itime_dataTime(nsteps))
  allocate(yyyymmddhh2(nsteps))
  allocate(yyyymmddhh1(nsteps))
  do it=1, nsteps
   if (filetype=="SOL") then
     if (it==1) then
       yy1=int(idatecycle/1000000)
       mm1=(idatecycle-yy1*1000000)/10000
       dd1=(idatecycle-yy1*1000000-mm1*10000)/100
       hh1=0
       itime=int(yy1*1000000+mm1*10000+dd1*100+hh1)
     else
       itime=yyyymmddhh2(it-1)
     endif
   else
     itime=sta(idx)%times(it)/100
   endif

   itime_dataDate(it)=int(itime/100)
   itime_dataTime(it)=itime-itime_dataDate(it)*100

   ifac=1000000

   yy1=int(itime/ifac)
   mm1=(itime-yy1*ifac)/10000
   dd1=(itime-yy1*ifac-mm1*10000)/100
   hh1=(itime-yy1*ifac-mm1*10000-dd1*100)
   imin1=itime-yy1*ifac-mm1*10000-dd1*100-hh1
   if (lminute) then
     call minincr(yy1,mm1,dd1,hh1,imin1,istep,yy2,mm2,dd2,hh2,imin2,iret)
   else
     call minincr(yy1,mm1,dd1,hh1,imin1,istep*60,yy2,mm2,dd2,hh2,imin2,iret)
   endif
   yyyymmddhh2(it)=(yy2*1000000+mm2*10000+dd2*100+hh2)
   yyyymmddhh1(it)=itime
  enddo

  
! define the grid
  if (filetype=="SOL") then
    nbrdatapoints=1
    nbgrlon=1
    nbgrlat=1
    zgglat=180
    zgglon=360

    allocate (lats(nbgrlat))
    allocate (lons(nbgrlon))
    lats(1)=0.
    lons(1)=0.
  elseif (filetype=="LOC") then
    nbgrlon=int(360/sta(idx)%zloclon)
    nbgrlat=int(180/sta(idx)%zloclat)
    nbrdatapoints=nbgrlat*nbgrlon
    zgglat=sta(idx)%zloclat
    zgglon=sta(idx)%zloclon

    allocate (lats(nbgrlat))
    allocate (lons(nbgrlon))
    lats(1)=90-(sta(idx)%zloclat/2)
    do ilat=2, nbgrlat
      lats(ilat)=lats(ilat-1)-sta(idx)%zloclat
    enddo
    lons(1)=sta(idx)%zloclon/2
    do ilon=2, nbgrlon
      lons(ilon)=lons(ilon-1)+sta(idx)%zloclon
    enddo
  elseif (filetype=="GEO") then
    if (sta(idx)%gridtyp=='REGULAR') then
      nbgrlon=int(360/sta(idx)%resol)
      nbgrlat=int(180/sta(idx)%resol)
      zgglat=sta(idx)%resol
      zgglon=sta(idx)%resol
      nbrdatapoints=nbgrlat*nbgrlon
      allocate (lats(nbgrlat))
      allocate (lons(nbgrlon))
      lats(1)=90-(zgglat/2)
      do ilat=2, nbgrlat
        lats(ilat)=lats(ilat-1)-zgglat
      enddo
      lons(1)=zgglon/2
      do ilon=2, nbgrlon
        lons(ilon)=lons(ilon-1)+zgglon
      enddo
    elseif (sta(idx)%gridtyp=='REGGAUSSIAN') then
      nbgrlat=int(sta(idx)%resol)+1
      nbgrlon=2*nbgrlat
      nbrdatapoints=nbgrlon*nbgrlat
      zgglat=180./nbgrlat
      zgglon=zgglat
      allocate (lats(nbgrlat))
      allocate (lons(nbgrlon))
   
      lats(:)=gaussgrid(idx)%zgauslat(:)
      lons(1)=zgglon/2
      do ilon=2, nbgrlon
        lons(ilon)=lons(ilon-1)+zgglon
      enddo
    elseif (sta(idx)%gridtyp=='REDGAUSSIAN') then
      nbrdatapoints=0
      nbgrlat=(int(sta(idx)%resol)+1)
      nbgrlon=nbgrlat*2
      do ilat=1, nbgrlat
         nbrdatapoints=nbrdatapoints+gaussgrid(idx)%nlatpts(ilat)
      enddo

      allocate (lats(nbgrlat))
      allocate (lons_gauss(nbgrlat,nbgrlon))
      lats(:)=gaussgrid(idx)%zgauslat(:)
      do ilat=1, nbgrlat
       zgglon=360./gaussgrid(idx)%nlatpts(ilat)
       lons_gauss(ilat,1)=zgglon/2.
       do ilon=2, gaussgrid(idx)%nlatpts(ilat)
         lons_gauss(ilat,ilon)=lons_gauss(ilat,ilon-1)+zgglon
       enddo
      enddo
    endif
  else
    nbgrlon=int(360/sta(idx)%zhlon)
    nbgrlat=int(180/sta(idx)%zhlat)
    nbrdatapoints=nbgrlon*nbgrlat
    zgglat=sta(idx)%zhlat
    zgglon=sta(idx)%zhlon

    allocate (lats(nbgrlat))
    allocate (lons(nbgrlon))
    lats(1)=90-(zgglat/2)
    do ilat=2, nbgrlat
      lats(ilat)=lats(ilat-1)-zgglat
    enddo
    lons(1)=zgglon/2
    do ilon=2, nbgrlon
      lons(ilon)=lons(ilon-1)+zgglon
    enddo
  endif


  allocate(varid_field(2*nparams))

! Define the netcdf file names 
  if (filetype=="SOL") then
    cname=filetype//"Tnc"
  else
    cname=filetype//"nc"
  endif
  if (istream /= 255) then
    write(filename,'(5(A,A1),I3.3,A1,I3.3,A1,I1.1,A1,I8.8,A1,I4.4)') trim(cname),'_',cexpver,'_',TRIM(cstream),'_',&
         trim(sta(idx)%typnam),'_',TRIM(mode),'_',IGsat,'_',IGsensor,'_',istream,'_',dataDate,'_',datatime
    write(26,'(5(A,A1),I3.3,A1,I3.3,A1,I1.1)') trim(cname),'_',cexpver,'_',TRIM(cstream),'_',trim(sta(idx)%typnam),'_',&
           trim(mode),'_',IGsat,'_',IGsensor,'_',istream
  else
    write(filename,'(5(A,A1),I3.3,A1,I3.3,A1,I8.8,A1,I4.4)') trim(cname),'_',cexpver,'_',TRIM(cstream),'_',&
           trim(sta(idx)%typnam),'_',TRIM(mode),'_',IGsat,'_',IGsensor,'_',dataDate,'_',datatime

    write(26,'(5(A,A1),I3.3,A1,I3.3)') trim(cname),'_',cexpver,'_',TRIM(cstream),'_',trim(sta(idx)%typnam),'_',&
           trim(mode),'_',IGsat,'_',IGsensor
   endif

  !open the netcdf file
  iret = nf_create(TRIM(filename), NF_CLOBBER, ncid)
  call check_err(iret)


  !Define dimensions
  iret = nf_def_dim(ncid, 'lat', nbgrlat, dimid_lat)
  call check_err(iret)
  iret = nf_def_dim(ncid, 'lon', nbgrlon, dimid_lon)
  call check_err(iret)
  iret = nf_def_dim(ncid, 'pos',nbgrlon*nbgrlat,dimid_pos)
  call check_err(iret)
  iret = nf_def_dim(ncid, 'flag',nbflags,dimid_flag)
  call check_err(iret)
  iret = nf_def_dim(ncid, 'surface', nbsurfs, dimid_surf)
  call check_err(iret)
  iret = nf_def_dim(ncid, 'phase', nphases, dimid_phase)
  call check_err(iret)
  iret = nf_def_dim(ncid, 'level', nlevels, dimid_lev)
  call check_err(iret)
  iret = nf_def_dim(ncid, 'scan', nscans, dimid_scan)
  call check_err(iret)
  iret = nf_def_dim(ncid, 'time', 0, dimid_time)
  call check_err(iret)


  !define variables
  !Vertical coordinate
  nvdims_field=1
  vdims_field(1)=dimid_lev
  if (trim(cpress) == 'yes') then
    iret = nf_def_var(ncid, 'layer_top', NF_INT, nvdims_field, vdims_field, varid_top)
    call check_err(iret)
    cname="Layer top"
    iret = nf_put_att_text(ncid, varid_top, 'long_name', LEN_TRIM(cname),cname)

    iret = nf_def_var(ncid, 'layer_bot', NF_INT, nvdims_field, vdims_field, varid_bot)
    call check_err(iret)
    cname="Layer bot"
    iret = nf_put_att_text(ncid, varid_bot, 'long_name', LEN_TRIM(cname),cname)
  else
    iret = nf_def_var(ncid, 'level', NF_INT, nvdims_field, vdims_field, varid_lev)
    call check_err(iret)
    cname="Levels"
    iret = nf_put_att_text(ncid, varid_lev, 'long_name', LEN_TRIM(cname),cname)
  endif

  !Lat
  nvdims_field=1
  vdims_field(1)=dimid_lat
  iret = nf_def_var(ncid, 'lat', NF_REAL, nvdims_field, vdims_field, varid_lat)
  call check_err(iret)
  cname="latitude"
  iret = nf_put_att_text(ncid, varid_lat, 'long_name', LEN_TRIM(cname),cname)

  !Lon
  if (sta(idx)%gridtyp=='REDGAUSSIAN' .and. filetype=="GEO") then
    nvdims_field=2
    vdims_field(1)=dimid_lat
    vdims_field(2)=dimid_lon
  else
    nvdims_field=1
    vdims_field(1)=dimid_lon
  endif
  iret = nf_def_var(ncid, 'lon', NF_REAL, nvdims_field, vdims_field, varid_lon)
  call check_err(iret)
  cname="Longitude"
  iret = nf_put_att_text(ncid, varid_lon, 'long_name', LEN_TRIM(cname),cname)

  !land sea mask
  nvdims_field=1
  vdims_field(1)=dimid_surf
  iret = nf_def_var(ncid, 'surface', NF_INT, nvdims_field, vdims_field, varid_surface)
  call check_err(iret)
  cname="Land Sea Mask"
  iret = nf_put_att_text(ncid, varid_surface, 'long_name', LEN_TRIM(cname),cname)

  !flags
  nvdims_field=1
  vdims_field(1)=dimid_flag
  iret = nf_def_var(ncid, 'flag', NF_INT, nvdims_field, vdims_field, varid_flag)
  call check_err(iret)
  cname="Flags"
  iret = nf_put_att_text(ncid, varid_flag, 'long_name', LEN_TRIM(cname),cname)

  !phases
  nvdims_field=1
  vdims_field(1)=dimid_phase
  iret = nf_def_var(ncid, 'phase', NF_INT, nvdims_field, vdims_field, varid_phase)
  call check_err(iret)
  cname="phases"
  iret = nf_put_att_text(ncid, varid_phase, 'long_name', LEN_TRIM(cname),cname)

  !scan positions
  nvdims_field=1
  vdims_field(1)=dimid_scan
  iret = nf_def_var(ncid, 'scan', NF_REAL, nvdims_field, vdims_field, varid_scan)
  call check_err(iret)
  cname="scan position"
  iret = nf_put_att_text(ncid, varid_scan, 'long_name', LEN_TRIM(cname),cname)

  !date
  nvdims_field=1
  vdims_field(1)=dimid_time
  iret = nf_def_var(ncid, 'date', NF_INT, nvdims_field, vdims_field, varid_date)
  call check_err(iret)
  cname="Start time slot"
  iret = nf_put_att_text(ncid, varid_date, 'long_name', LEN_TRIM(cname),cname)

  !enddate
  nvdims_field=1
  vdims_field(1)=dimid_time
  iret = nf_def_var(ncid, 'enddate', NF_INT, nvdims_field, vdims_field, varid_enddate)
  call check_err(iret)
  cname="End time slot"
  iret = nf_put_att_text(ncid, varid_enddate, 'long_name', LEN_TRIM(cname),cname)

  !hours
  nvdims_field=1
  vdims_field(1)=dimid_time
  iret = nf_def_var(ncid, 'hours', NF_INT, nvdims_field, vdims_field, varid_hours)
  call check_err(iret)
  cname="Time slots"
  iret = nf_put_att_text(ncid, varid_hours, 'long_name', LEN_TRIM(cname),cname)

  !Data counts
  nvdims_field=7
  vdims_field(1)=dimid_lev
  vdims_field(2)=dimid_scan
  vdims_field(3)=dimid_phase
  vdims_field(4)=dimid_surf
  vdims_field(5)=dimid_flag
  vdims_field(6)=dimid_pos
  vdims_field(7)=dimid_time
  iret = nf_def_var(ncid, 'count', NF_DOUBLE, nvdims_field, vdims_field, varid_count)
  call check_err(iret)
  cname="Data counts"
  iret = nf_put_att_text(ncid, varid_count, 'standard_name', LEN_TRIM(cname),cname)
  iret = nf_put_att_real(ncid, varid_count, '_FillValue', NF_DOUBLE, 1, 9999.)
  iret = nf_put_att_real(ncid, varid_count, 'missing_value', NF_DOUBLE, 1, 9999.)


  !Now define the observation quantities
  do ij=1, nparams
    !mean values
    iret = nf_def_var(ncid, param_name(ij), NF_DOUBLE, nvdims_field, vdims_field, varid_field(ij))
    call check_err(iret)
    cname=trim(param_title(ij))
    iret = nf_put_att_text(ncid, varid_field(ij), 'standard_name', LEN_TRIM(cname),cname)
    iret = nf_put_att_real(ncid, varid_field(ij), 'missing_value', NF_DOUBLE, 1, 9999.)
    iret = nf_put_att_real(ncid, varid_field(ij), '_FillValue', NF_DOUBLE, 1, 9999.)

    !stdv values
    iret = nf_def_var(ncid, param_name(ij+nparams), NF_DOUBLE, nvdims_field, vdims_field, varid_field(nparams+ij))
    call check_err(iret)
    cname=param_title(ij+nparams)
    iret = nf_put_att_text(ncid, varid_field(nparams+ij), 'long_name', LEN_TRIM(cname),cname)
    iret = nf_put_att_real(ncid, varid_field(nparams+ij), 'missing_value', NF_DOUBLE, 1, 9999.)
    iret = nf_put_att_real(ncid, varid_field(nparams+ij), '_FillValue', NF_DOUBLE, 1, 9999.)
  enddo

  !Write Metadata
  call def_sensors(mode,IGsat,IGsensor,csatellite,csensor)
  iret = nf_put_att_text(ncid, NF_GLOBAL, 'expver', LEN_TRIM(cexpver), TRIM(cexpver))
  iret = nf_put_att_int(ncid, NF_GLOBAL, 'platform', NF_INT,1,IGsat)
  iret = nf_put_att_text(ncid, NF_GLOBAL, 'cplatform',LEN_TRIM(csatellite),TRIM(csatellite))
  iret = nf_put_att_int(ncid, NF_GLOBAL, 'instrument', NF_INT,1,IGsensor)
  iret = nf_put_att_text(ncid, NF_GLOBAL, 'cinstrument',LEN_TRIM(csensor),TRIM(csensor))
  if (filetype == "SOL") then
    iret = nf_put_att_int(ncid, NF_GLOBAL, 'step', NF_INT,1,1)
  else
    iret = nf_put_att_int(ncid, NF_GLOBAL, 'step', NF_INT,1,sta(idx)%tslot)
  endif
  iret = nf_put_att_int(ncid, NF_GLOBAL, 'varno', NF_INT,1,sta(idx)%par(1))
  iret = nf_put_att_int(ncid, NF_GLOBAL, 'reporttype', NF_INT,1,sta(idx)%reportype(1)/10000)
  iret = nf_put_att_int(ncid, NF_GLOBAL, 'codetype', NF_INT,1,sta(idx)%typ(1))
  iret = nf_put_att_int(ncid, NF_GLOBAL, 'datastream', NF_INT,1,istream)
  if (istream==1 .and. index(mode,'speed').ge.1) then
    iret = nf_put_att_text(ncid, NF_GLOBAL, 'cdatastream', 2,"DB")
  elseif (istream==1) then
    iret = nf_put_att_text(ncid, NF_GLOBAL, 'cdatastream', 4,"EARS")
  elseif (istream==2) then
    iret = nf_put_att_text(ncid, NF_GLOBAL, 'cdatastream', 4,"RARS")
  else
    iret = nf_put_att_text(ncid, NF_GLOBAL, 'cdatastream', 6,"GLOBAL")
  endif
  if (trim(cpress) == 'yes') then
  iret = nf_put_att_text(ncid, NF_GLOBAL, 'lpress', 4,"True")
  else
  iret = nf_put_att_text(ncid, NF_GLOBAL, 'lpress', 5,"False")
  endif
  if (filetype == "FOV" .or. (.not.lgeogrib_norm .and. filetype == "GEO")) then
    iret = nf_put_att_text(ncid, NF_GLOBAL, 'normalised', 5,"False")
    iret = nf_put_att_text(ncid, NF_GLOBAL, 'timeaveraged', 4,"True")
  else
    iret = nf_put_att_text(ncid, NF_GLOBAL, 'normalised', 4,"True")
    iret = nf_put_att_text(ncid, NF_GLOBAL, 'timeaveraged', 5,"False")
  endif
  if (sta(idx)%gridtyp=='REGULAR' .or. filetype/="GEO") then
    iret = nf_put_att_text(ncid, NF_GLOBAL, 'grid', 7,"REGULAR")
  elseif (sta(idx)%gridtyp=='REGGAUSSIAN') then
    iret = nf_put_att_text(ncid, NF_GLOBAL, 'grid', 11,"REGGAUSSIAN")
  elseif (sta(idx)%gridtyp=='REDGAUSSIAN') then
    iret = nf_put_att_text(ncid, NF_GLOBAL, 'grid', 11,"REDGAUSSIAN")
  endif
  iret = nf_put_att_text(ncid, NF_GLOBAL, 'cflags', 80,cflags)
  iret = nf_put_att_text(ncid, NF_GLOBAL, 'csurfaces', 80,csurfaces)
  iret = nf_put_att_int(ncid, NF_GLOBAL, 'last_time', NF_INT,1,yyyymmddhh2(nsteps))

  iret = nf_enddef(ncid)
  call check_err(iret)

  !write lats
  start(1)=1
  count(1)=nbgrlat
  iret=nf_put_vara_real(ncid,varid_lat,start,count,lats)
  call check_err(iret)

  !write lons
  if (sta(idx)%gridtyp=='REDGAUSSIAN' .and. filetype=="GEO") then
   do ilat=1, nbgrlat
    start(1)=1
    start(2)=1
    count(1)=1
    count(2)=gaussgrid(idx)%nlatpts(ilat)
    iret=nf_put_vara_real(ncid,varid_lon,start,count,lons_gauss(ilat,:))
    call check_err(iret)
   enddo
  else
   start(1)=1
   count(1)=nbgrlon
   iret=nf_put_vara_real(ncid,varid_lon,start,count,lons)
   call check_err(iret)
  endif

  if (allocated(lats)) deallocate(lats)
  if (allocated(lons)) deallocate(lons)
  if (allocated(lons_gauss)) deallocate (lons_gauss)

  allocate(startData(7))
  allocate(countData(7))

  loopsteps: do it=1, nsteps
   !write dates
   start(1)=it
   count(1)=1
   iret=nf_put_vara_int(ncid,varid_date,start,count,yyyymmddhh1(it))
   call check_err(iret)
   iret=nf_put_vara_int(ncid,varid_enddate,start,count,yyyymmddhh2(it))
   call check_err(iret)
   iret=nf_put_vara_int(ncid,varid_hours,start,count,itime_dataTime(it))
   call check_err(iret)
   loopscans: do isc=1, nscans
     iphase=0
     if (filetype=="FOV" .or. (sta(idx)%orbitstat=='n' .and. ioccult(1)==-1) .or. ioccult(1)==3) then
      start(1)=1
      startData(3)=1
     elseif (ioccult(1) .ne. -1) then
      iphase=ioccult(1)
      start(1)=1
      startData(3)=1
     else
      iphase=isc
      start(1)=isc
      startData(3)=isc
     endif
     iret=nf_put_vara_int(ncid,varid_phase,start,count,iphase)
     call check_err(iret)

     if ((sta(idx)%fovgrib=='y' .and. filetype/="FOV") .or. sta(idx)%orbitstat == 'y') then
      start(1)=1
      startData(2)=1
      iscan=0
     else
      start(1)=isc
      startData(2)=isc
      iscan=isc*sta(idx)%sizebin2
     endif
     iret=nf_put_vara_int(ncid,varid_scan,start,count,iscan)
     call check_err(iret)

     loopsurfs: do isurf=1, nbsurfs
       start(1)=isurf
       if (filetype=="HOV") then
         iret=nf_put_vara_int(ncid,varid_surface,start,count,sta(idx)%surfs(isurf))
       else
         iret=nf_put_vara_int(ncid,varid_surface,start,count,4)
       endif

       loopparams: do ij=1, 2*nparams+1
        allocate(Stat3D(nlevels,nbflags,nbrdatapoints))

        loopflags: do iflag=1, nbflags
         start(1)=iflag
         iret=nf_put_vara_int(ncid,varid_flag,start,count,sta(idx)%flagsel(iflag))
         call check_err(iret)

          looplevel: do ilev=1, nlevels
           if (lliasi) then      !IASI
            if (sta(idx)%nbchannels .gt. 0 ) then
              ichan=sta(idx)%channels(ilev)
              zfreq=iasifreq(miasiindex(ichan))
              ichan2=ichan
            else
              ichan=miasichannel(ilev)
              zfreq=iasifreq(ilev)
              ichan2=ichan
            endif
           elseif (llairs) then      !AIRS
            if (sta(idx)%nbchannels .gt. 0 ) then
              ichan=sta(idx)%channels(ilev)
              zfreq=airsfreq(mairsindex(ichan))
            else
              ichan=mairschannel(ilev)
              zfreq=airsfreq(ilev)
            endif
            ichan2=ichan
           elseif (llcris) then      !CrIS
            if (sta(idx)%nbchannels .gt. 0 ) then
              ichan=sta(idx)%channels(ilev)
              zfreq=crisfreq(mcrisindex(ichan))
            else
              ichan=mcrischannel(ilev)
              zfreq=crisfreq(ilev)
            endif
            ichan2=ichan
           elseif (sta(idx)%llpress) then
            ichan=sta(idx)%pres_t(ilev)
            ichan2=sta(idx)%pres_b(ilev)
           elseif (trim(cpress) == 'yes') then
            if (abs(sta(idx)%pres_t(ilev)) == abs(rindef)) cycle looplevel
            ichan=press_top(ilev)
            ichan2=press_bot(ilev)
           else
            if (sta(idx)%nbchannels .gt. 0 ) then
             ichan=sta(idx)%channels(ilev)
             zfreq=sta(idx)%channels(ilev)
            else
             ichan=ilev
             zfreq=ilev
            endif
            ichan2=ichan
           endif
 
           start(1)=ilev
           count(1)=1
           if (trim(cpress) == 'yes') then
             iret=nf_put_vara_int(ncid,varid_top,start,count,ichan)
             call check_err(iret)
             iret=nf_put_vara_int(ncid,varid_bot,start,count,ichan2)
             call check_err(iret)
           else
             iret=nf_put_vara_int(ncid,varid_lev,start,count,ichan)
             call check_err(iret)
           endif
 
           ip=1
           do ilat=1, nbgrlat
             if (sta(idx)%gridtyp .ne. 'REGULAR' .and. filetype == "GEO") then
               nbgrlon=gaussgrid(idx)%nlatpts(ilat)
             endif
             allocate(zval(nbgrlon))
             if (filetype=="GEO") then
              zval(:)=statgridG(idx)%StatG(it,ilev,isc,ij,iflag)%stat2D(ilat,:)
             elseif (filetype=="HOV") then
              zval(:)=statgridH(idx)%StatH(it,ilev,isc,ij,iflag,isurf)%stat2D(ilat,:)
             elseif (filetype=="FOV") then
              zval(:)=statgridFV(idx)%StatFV(it,ilev,ij,iflag,isc)%stat2D(ilat,:)
             elseif (filetype=="SOL") then
              zval(:)=statgridSOL(idx)%StatH(it,ilev,isc,ij,iflag,isurf)%stat2D(ilat,:)
             elseif (filetype=="LOC") then
              zval(:)=statgridLOC(idx)%StatH(it,ilev,isc,ij,iflag,isurf)%stat2D(ilat,:)
             endif
              
             do ilon=1, nbgrlon
              if (zval(ilon) == grib_missing) &
               zval(ilon)=missingValue
               Stat3D(ilev,iflag,ip)=zval(ilon)
               ip=ip+1
             enddo
             deallocate (zval)
            enddo

          enddo looplevel
         enddo loopflags
         startData(1)=1
         startData(4)=isurf
         startData(5)=1
         startData(6)=1
         startData(7)=it
         CountData(1)=nlevels
         CountData(2)=1
         CountData(3)=1
         CountData(4)=1
         CountData(5)=nbflags
         CountData(6)=nbrdatapoints
         CountData(7)=1

         if (ij==2*nparams+1) then
           iret=nf_put_vara_real(ncid,varid_count,startData,countData,Stat3D)
           call check_err(iret)
         else
           iret=nf_put_vara_real(ncid,varid_field(ij),startData,countData,Stat3D)
           call check_err(iret)
         endif
        deallocate(Stat3D)
       enddo loopparams
     enddo loopsurfs
   enddo loopscans
  enddo loopsteps

  iret = nf_close(ncid)
  deallocate (startData,CountData)
  deallocate(itime_dataDate,itime_dataTime,yyyymmddhh2,yyyymmddhh1)

end

subroutine create_obstat_grib(idx,filetype, mode,nlevels,nparams,IGsat,IGsensor,istream,ioccult,ireport,&
    nbgrlat, nbgrlon, nbrdatapoints,statparam)

  use obstat_def
  use obsdata
  use statsoft
  use globvar
  use grib_api

  implicit none

  character(len=20), intent(in) :: mode
  character(len=3), intent(in)  :: filetype
  integer, intent(in)           :: idx, nlevels, IGsat,IGsensor,istream
  integer, intent(in)           :: statparam(2*nparams+1)
  integer, intent(in)           :: nparams, ireport
  integer, intent(inout)        :: nbgrlat, nbgrlon, nbrdatapoints


  integer :: nbflags, nscans, nphases, nbsurfs
  integer :: ioccult(sta(idx)%nbins)
  integer :: imin1, yy, mm, dd, hh, imin
  integer :: yy1, mm1, dd1, hh1
  integer :: dataDate, dataTime
  integer :: nsteps
  integer :: ncid

  integer :: ichan, ichan2
  integer :: iret, ilat, ilon, ij, it, iflag
  integer :: isurf, ilev, isc, iphase, iscan
  integer :: ii, ip, if
  integer :: istep, timeinc
  integer :: outfile,igrib, ifile

  integer, allocatable         :: startData(:), CountData(:)
  integer(kind=8), allocatable :: itime_dataDate(:), itime_dataTime(:), yyyymmddhh1(:),yyyymmddhh2(:)
  integer, allocatable         :: yy2(:),mm2(:),dd2(:),hh2(:),imin2(:)
  integer(kind=8)              :: ifac, itime

  real :: zfreq
  real :: zgglat, zgglon
  real :: missingValue

  real, allocatable :: lats(:), lons(:), lons_gauss(:,:)
  real, allocatable :: Stat1D(:), zval(:)
  real, allocatable :: press_top(:), press_bot(:)

  character(len=60) :: cname
  character(len=3)  :: cpress
  character(len=40) :: csatellite, csensor
  character(len=80) :: cflags, csurfaces
  character(len=20) :: csurface
  character(len=40) :: cflag
  character(LEN=4)  :: clev
  character(len=250):: filename
  logical           :: lgrib_open


  logical lliasi, llcris, llairs, lldata

  llairs=(IGsensor==11)
  lliasi=(IGsensor==16)
  llcris=(IGsensor==27)

  missingValue=-1*grib_missing

! Define Date and Time
  dataDate=idatecycle/100
  dataTime=mod(idatecycle,100)*100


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
       if ( abs(sta(idx)%pres_t(ij)) /= abs(rindef) .and. abs(sta(idx)%pres_b(ij)) /= abs(rindef) ) then
         press_top(ij)=sta(idx)%pres_t(ij)
         press_bot(ij)=sta(idx)%pres_b(ij)
       endif
      enddo
   endif 
  endif

! define dimensions
  nbflags=sta(idx)%nbflag
  nscans=max(1,sta(idx)%nbbin2)
  if (adjustr(filetype)=="SOL") then
    nsteps=24
    istep=1
  else
    nsteps=sta(idx)%nbr_tslot
    istep=sta(idx)%tslot
  endif
  if (sta(idx)%fovgrib=='y' .and. filetype/="FOV") nscans=1
  if (sta(idx)%orbitstat == 'y') nscans=2
  nphases=1
  if (sta(idx)%orbitstat == 'y') nphases=2
  if (ioccult(1) .ne. -1 .and. ioccult(1) .ne. 3) nphases=2
  if (filetype == "HOV") then
    nbsurfs=sta(idx)%nbsurf
    csurfaces=""
    do isurf=1, nbsurfs
      call surfs_def(sta(idx)%surfs(isurf),csurface)
      csurfaces=trim(csurfaces)//trim(csurface)//":"
    enddo
  else
    nbsurfs=1
    csurfaces="All surfaces"
  endif

  cflags=""
  do iflag=1, nbflags
    cflag=""
    call flags_def(sta(idx)%flagsel(iflag),cflag)
    cflags=trim(cflags)//trim(cflag)//":"
  enddo



! Define the beginning and end time validity of statistics
  allocate(itime_dataDate(nsteps))
  allocate(itime_dataTime(nsteps))
  allocate(yyyymmddhh2(nsteps))
  allocate(yyyymmddhh1(nsteps))
  allocate(yy2(nsteps))
  allocate(mm2(nsteps))
  allocate(dd2(nsteps))
  allocate(hh2(nsteps))
  allocate(imin2(nsteps))
  do it=1, nsteps
   if (filetype=="SOL") then
     if (it==1) then
       yy1=int(idatecycle/1000000)
       mm1=(idatecycle-yy1*1000000)/10000
       dd1=(idatecycle-yy1*1000000-mm1*10000)/100
       hh1=0
       itime=int(yy1*1000000+mm1*10000+dd1*100+hh1)
     else
       itime=yyyymmddhh2(it-1)
     endif
   else
     itime=sta(idx)%times(it)/100
   endif

   itime_dataDate(it)=int(itime/100)
   itime_dataTime(it)=itime-itime_dataDate(it)*100

   ifac=1000000

   yy1=int(itime/ifac)
   mm1=(itime-yy1*ifac)/10000
   dd1=(itime-yy1*ifac-mm1*10000)/100
   hh1=(itime-yy1*ifac-mm1*10000-dd1*100)
   imin1=itime-yy1*ifac-mm1*10000-dd1*100-hh1
   if (lminute) then
     call minincr(yy1,mm1,dd1,hh1,imin1,istep,yy2(it),mm2(it),dd2(it),hh2(it),imin2(it),iret)
   else
     call minincr(yy1,mm1,dd1,hh1,imin1,istep*60,yy2(it),mm2(it),dd2(it),hh2(it),imin2(it),iret)
   endif
   yyyymmddhh2(it)=(yy2(it)*1000000+mm2(it)*10000+dd2(it)*100+hh2(it))
   yyyymmddhh1(it)=itime
  enddo 

  if (lminute) then
   timeinc=0
  else
   timeinc=1
  endif
  
! define the grid
  if (filetype=="SOL") then
    nbrdatapoints=1
    nbgrlon=1
    nbgrlat=1
    zgglat=180
    zgglon=360

    allocate (lats(nbgrlat))
    allocate (lons(nbgrlon))
    lats(1)=0.
    lons(1)=0.
  elseif (filetype=="LOC") then
    nbgrlon=int(360/sta(idx)%zloclon)
    nbgrlat=int(180/sta(idx)%zloclat)
    nbrdatapoints=nbgrlat*nbgrlon
    zgglat=sta(idx)%zloclat
    zgglon=sta(idx)%zloclon

    allocate (lats(nbgrlat))
    allocate (lons(nbgrlon))
    lats(1)=90-(sta(idx)%zloclat/2)
    do ilat=2, nbgrlat
      lats(ilat)=lats(ilat-1)-sta(idx)%zloclat
    enddo
    lons(1)=sta(idx)%zloclon/2
    do ilon=2, nbgrlon
      lons(ilon)=lons(ilon-1)+sta(idx)%zloclon
    enddo
  elseif (filetype=="GEO") then
    if (sta(idx)%gridtyp=='REGULAR') then
      nbgrlon=int(360/sta(idx)%resol)
      nbgrlat=int(180/sta(idx)%resol)
      zgglat=sta(idx)%resol
      zgglon=sta(idx)%resol
      nbrdatapoints=nbgrlat*nbgrlon
      allocate (lats(nbgrlat))
      allocate (lons(nbgrlon))
      lats(1)=90-(zgglat/2)
      do ilat=2, nbgrlat
        lats(ilat)=lats(ilat-1)-zgglat
      enddo
      lons(1)=zgglon/2
      do ilon=2, nbgrlon
        lons(ilon)=lons(ilon-1)+zgglon
      enddo
    elseif (sta(idx)%gridtyp=='REGGAUSSIAN') then
      nbgrlat=int(sta(idx)%resol)+1
      nbgrlon=2*nbgrlat
      nbrdatapoints=nbgrlon*nbgrlat
      zgglat=180./nbgrlat
      zgglon=zgglat
      allocate (lats(nbgrlat))
      allocate (lons(nbgrlon))
   
      lats(:)=gaussgrid(idx)%zgauslat(:)
      lons(1)=zgglon/2
      do ilon=2, nbgrlon
        lons(ilon)=lons(ilon-1)+zgglon
      enddo
    elseif (sta(idx)%gridtyp=='REDGAUSSIAN') then
      nbrdatapoints=0
      nbgrlat=(int(sta(idx)%resol)+1)
      nbgrlon=nbgrlat*2
      do ilat=1, nbgrlat
         nbrdatapoints=nbrdatapoints+gaussgrid(idx)%nlatpts(ilat)
      enddo

      allocate (lats(nbgrlat))
      allocate (lons_gauss(nbgrlat,nbgrlon))
      lats(:)=gaussgrid(idx)%zgauslat(:)
      do ilat=1, nbgrlat
       zgglon=360./gaussgrid(idx)%nlatpts(ilat)
       lons_gauss(ilat,1)=zgglon/2.
       do ilon=2, gaussgrid(idx)%nlatpts(ilat)
         lons_gauss(ilat,ilon)=lons_gauss(ilat,ilon-1)+zgglon
       enddo
      enddo
    endif
  else
    nbgrlon=int(360/sta(idx)%zhlon)
    nbgrlat=int(180/sta(idx)%zhlat)
    nbrdatapoints=nbgrlon*nbgrlat
    zgglat=sta(idx)%zhlat
    zgglon=sta(idx)%zhlon

    allocate (lats(nbgrlat))
    allocate (lons(nbgrlon))
    lats(1)=90-(zgglat/2)
    do ilat=2, nbgrlat
      lats(ilat)=lats(ilat-1)-zgglat
    enddo
    lons(1)=zgglon/2
    do ilon=2, nbgrlon
      lons(ilon)=lons(ilon-1)+zgglon
    enddo
  endif

! Define the file names 
  if (filetype=="SOL") then
    cname=filetype//"Tgrib"
  else
    cname=filetype//"grib"
  endif
  if (.not.lgrib_chan_split .or. (.not.lgeogrib_norm .and. filetype=="GEO") .or. filetype=="FOV") then
    if (istream /= 255) then
     write(filename,'(5(A,A1),I3.3,A1,I3.3,A1,I1.1,A1,I8.8,A1,I4.4)') trim(cname),'_',cexpver,'_',TRIM(cstream),'_',&
         trim(sta(idx)%typnam),'_',TRIM(mode),'_',IGsat,'_',IGsensor,'_',istream,'_',dataDate,'_',datatime
     write(26,'(5(A,A1),I3.3,A1,I3.3,A1,I1.1)') trim(cname),'_',cexpver,'_',TRIM(cstream),'_',trim(sta(idx)%typnam),'_',&
           trim(mode),'_',IGsat,'_',IGsensor,'_',istream
    else
     write(filename,'(5(A,A1),I3.3,A1,I3.3,A1,I8.8,A1,I4.4)') trim(cname),'_',cexpver,'_',TRIM(cstream),'_',&
           trim(sta(idx)%typnam),'_',TRIM(mode),'_',IGsat,'_',IGsensor,'_',dataDate,'_',datatime

     write(26,'(5(A,A1),I3.3,A1,I3.3)') trim(cname),'_',cexpver,'_',TRIM(cstream),'_',trim(sta(idx)%typnam),'_',&
           trim(mode),'_',IGsat,'_',IGsensor
    endif
   endif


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

  if (sta(idx)%gridtyp=='REGULAR') then                   !Regular grids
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
  elseif (sta(idx)%gridtyp=='REGGAUSSIAN' .and. filetype == "GEO") then      !Regular gaussian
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
  elseif (sta(idx)%gridtyp=='REDGAUSSIAN' .and. filetype == "GEO") then    !Reduced gaussian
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
    call grib_set(igrib,"alternativeRowScanning", 0)
    call grib_set(igrib,'pl', gaussgrid(idx)%nlatpts(1:nbgrlat))
  endif

! Loop and write statistics
  looplevel: do ilev=1, nlevels                !Loop over levels
   if (lliasi) then      !IASI
      if (sta(idx)%nbchannels .gt. 0 ) then
        ichan=sta(idx)%channels(ilev)
        zfreq=iasifreq(miasiindex(ichan))
        ichan2=ichan
      else
        ichan=miasichannel(ilev)
        zfreq=iasifreq(ilev)
        ichan2=ichan
      endif
     elseif (llairs) then      !AIRS
      if (sta(idx)%nbchannels .gt. 0 ) then
        ichan=sta(idx)%channels(ilev)
        zfreq=airsfreq(mairsindex(ichan))
      else
        ichan=mairschannel(ilev)
        zfreq=airsfreq(ilev)
      endif
      ichan2=ichan
     elseif (llcris) then      !CrIS
      if (sta(idx)%nbchannels .gt. 0 ) then
        ichan=sta(idx)%channels(ilev)
        zfreq=crisfreq(mcrisindex(ichan))
      else
        ichan=mcrischannel(ilev)
        zfreq=crisfreq(ilev)
      endif
      ichan2=ichan
     elseif (sta(idx)%llpress) then
      ichan=sta(idx)%pres_t(ilev)
      ichan2=sta(idx)%pres_b(ilev)
     elseif (trim(cpress) == 'yes') then
      if (abs(sta(idx)%pres_t(ilev)) == abs(rindef)) cycle looplevel
      ichan=press_top(ilev)
      ichan2=press_bot(ilev)
     else
      if (sta(idx)%nbchannels .gt. 0 ) then
       ichan=sta(idx)%channels(ilev)
       zfreq=sta(idx)%channels(ilev)
      else
       ichan=ilev
       zfreq=ilev
      endif
      ichan2=ichan
   endif


     ! In some configurations, individual files are generated for each analysis cycle or channels/levels
   if (filetype/="FOV" .and. lgrib_chan_split .and. (filetype/="GEO" .or. (lgeogrib_norm .and. filetype=="GEO"))) then
     if (istream /= 255) then
       write(filename,'(5(A,A1),I3.3,A1,I3.3,A1,I1.1,A4,I6.6,A1,I6.6,A1,I8.8,A1,I4.4)') &
        trim(cname),'_',cexpver,'_',TRIM(cstream),'_',&
        trim(sta(idx)%typnam),'_',TRIM(mode),'_',IGsat,'_',IGsensor,'_',istream,trim(clev),&
        ichan,'_',ichan2,'_',dataDate,'_',datatime
       write(26,'(5(A,A1),I3.3,A1,I3.3,A1,I1.1,A4,I6.6,A1,I6.6)') &
        trim(cname),'_',cexpver,'_',TRIM(cstream),'_',trim(sta(idx)%typnam),'_',&
          trim(mode),'_',IGsat,'_',IGsensor,'_',istream,trim(clev),ichan,'_',ichan2
     else
       write(filename,'(5(A,A1),I3.3,A1,I3.3,A4,I6.6,A1,I6.6,A1,I8.8,A1,I4.4)') &
        trim(cname),'_',cexpver,'_',TRIM(cstream),'_',&
          trim(sta(idx)%typnam),'_',TRIM(mode),'_',IGsat,'_',IGsensor,trim(clev),ichan,&
         '_',ichan2,'_',dataDate,'_',datatime
       write(26,'(5(A,A1),I3.3,A1,I3.3,A4,I6.6,A1,I6.6)') &
        trim(cname),'_',cexpver,'_',TRIM(cstream),'_',trim(sta(idx)%typnam),'_',&
          trim(mode),'_',IGsat,'_',IGsensor,trim(clev),ichan,'_',ichan2
     endif
     lgrib_open=.false.
   endif

   loopscans: do isc=1, nscans           !Loop over fields of view or phases
     if (filetype=="FOV" .or. (sta(idx)%orbitstat=='n' .and. ioccult(1)==-1) .or. ioccult(1)==3) then
       iphase=0
     elseif (ioccult(1) .ne. -1) then
       iphase=ioccult(1)
     else
       iphase=isc
     endif
     if ((sta(idx)%fovgrib=='y' .and. filetype/="FOV") .or. sta(idx)%orbitstat == 'y') then
       iscan=0
     else
       iscan=isc*sta(idx)%sizebin2
     endif
     loopsteps: do it=1, nsteps        !Loop over time steps
      call grib_set(igrib,"dataDate", itime_dataDate(it))
      call grib_set(igrib,"dataTime", itime_dataTime(it)*100)
      loopsurfs: do isurf=1, nbsurfs
       loopflags: do iflag=1, nbflags
         loopparams: do ij=1, 2*nparams+1
            if (filetype=="GEO") then           !Check first if there are data
             lldata=(sum(statgridG(idx)%StatG(it,ilev,isc,2*nparams+1,iflag)%stat2D(:,:))>0)
            elseif (filetype=="HOV") then
             lldata=(sum(statgridH(idx)%StatH(it,ilev,isc,2*nparams+1,iflag,isurf)%stat2D(:,:))>0)
            elseif (filetype=="FOV") then
             lldata=(sum(statgridFV(idx)%StatFV(it,ilev,2*nparams+1,iflag,isc)%stat2D(:,:))>0)
            elseif (filetype=="SOL") then
             lldata=(sum(statgridSOL(idx)%StatH(it,ilev,isc,2*nparams+1,iflag,isurf)%stat2D(:,:))>0)
            elseif (filetype=="LOC") then
             lldata=(sum(statgridLOC(idx)%StatH(it,ilev,isc,2*nparams+1,iflag,1)%stat2D(:,:))>0)
            endif
            if (lldata) then
              if (.not. lgrib_open) then
                lgrib_open=.true.
                call grib_open_file(outfile , filename,'w')
              endif
              call grib_get_size(igrib,'values',ii)

!        SECTION 4
              call grib_set(igrib,"productDefinitionTemplateNumber", 8)
              call grib_set(igrib,"codeType", sta(idx)%typ(1))
              call grib_set(igrib,"varno", sta(idx)%par(1))
              call grib_set(igrib,"platform", IGsat)
              call grib_set(igrib,"instrument", IGsensor)
              call grib_set(igrib,"dataStream", istream)
              call grib_set(igrib,"reportType", ireport)
              if (filetype=="GEO" .or. filetype=="FOV") then
               call grib_set(igrib,"mask", 4)
              else
               call grib_set(igrib,"mask", sta(idx)%surfs(isurf))
              endif
              if (ij==2*nparams+1 .and. filetype/="GEO" .and. filetype/="FOV") then
                call grib_set(igrib,"observationDiagnostic",199)
              elseif (ij==2*nparams+1 .and. filetype=="FOV") then
                call grib_set(igrib,"observationDiagnostic",198)
              else
                call grib_set(igrib,"observationDiagnostic",Statparam(ij))
              endif
              call grib_set(igrib,"dataSelection",sta(idx)%flagsel(iflag))
              call grib_set(igrib,"scanPosition", iscan)
              call grib_set(igrib,"phase", iphase)
              if (trim(cpress) == 'yes') then
               call grib_set(igrib,"typeOfSecondFixedSurface",100)
               call grib_set(igrib,"scaleFactorOfSecondFixedSurface",0)
               call grib_set(igrib,"scaledValueOfSecondFixedSurface",ichan2)
               call grib_set(igrib,"typeOfFirstFixedSurface",100)
              elseif (sta(idx)%typ(1) == 250) then
               call grib_set(igrib,"typeOfFirstFixedSurface",102)
              else
               call grib_set(igrib,"typeOfFirstFixedSurface",0)
               call grib_set(igrib,"scaleFactorOfFirstFixedSurface",0)
              endif
              call grib_set(igrib,"scaledValueOfFirstFixedSurface",ichan)
              call grib_set(igrib,'missingValue',missingValue)

!          Define statistics time interval
              call grib_set(igrib,'indicatorOfUnitOfTimeRange',timeinc)
              call grib_set(igrib,'indicatorOfUnitForTimeIncrement',1)
              if (filetype == "SOL") then
               call grib_set(igrib,'lengthOfTimeRange',1)
               call grib_set(igrib,'timeIncrement',1)
              else
               call grib_set(igrib,'lengthOfTimeRange',sta(idx)%tslot)
               call grib_set(igrib,'timeIncrement',sta(idx)%tslot)
              endif
              call grib_set(igrib,'yearOfEndOfOverallTimeInterval',yy2(it))
              call grib_set(igrib,'monthOfEndOfOverallTimeInterval',mm2(it))
              call grib_set(igrib,'dayOfEndOfOverallTimeInterval',dd2(it))
              call grib_set(igrib,'hourOfEndOfOverallTimeInterval',hh2(it))
              call grib_set(igrib,'minuteOfEndOfOverallTimeInterval',imin2(it))
              call grib_set(igrib,'secondOfEndOfOverallTimeInterval',0)
!        SECTION 6
              call grib_set(igrib,"bitMapIndicator",0)

!        SECTION 7
              call grib_set(igrib,"bitsPerValue", 32)
              call grib_set(igrib,"decimalScaleFactor", 0)
              allocate(Stat1D(nbrdatapoints))

              ip=1
              do ilat=1, nbgrlat
               if (sta(idx)%gridtyp .ne. 'REGULAR' .and.  filetype == "GEO") then
                 nbgrlon=gaussgrid(idx)%nlatpts(ilat)
               endif
               allocate(zval(nbgrlon))
               if (filetype=="GEO") then
                zval(:)=statgridG(idx)%StatG(it,ilev,isc,ij,iflag)%stat2D(ilat,:)
               elseif (filetype=="HOV") then
                zval(:)=statgridH(idx)%StatH(it,ilev,isc,ij,iflag,isurf)%stat2D(ilat,:)
               elseif (filetype=="FOV") then
                zval(:)=statgridFV(idx)%StatFV(it,ilev,ij,iflag,isc)%stat2D(ilat,:)
               elseif (filetype=="SOL") then
                zval(:)=statgridSOL(idx)%StatH(it,ilev,isc,ij,iflag,1)%stat2D(ilat,:)
               elseif (filetype=="LOC") then
                zval(:)=statgridLOC(idx)%StatH(it,ilev,isc,ij,iflag,isurf)%stat2D(ilat,:)
               endif

               do ilon=1, nbgrlon
                if (zval(ilon) == grib_missing) &
                zval(ilon)=missingValue
                Stat1D(ip)=zval(ilon)
                ip=ip+1
               enddo
               deallocate (zval)
           enddo

           call grib_set(igrib,'values',Stat1D)

           call grib_write(igrib,outfile)

           deallocate(Stat1D)
          endif

         enddo loopparams
       enddo loopflags
      enddo loopsurfs
    enddo loopsteps
   enddo loopscans
   if (lgrib_chan_split .and. lgeogrib_norm .and. lgrib_open) call grib_close_file(outfile)
  enddo looplevel

  if ((.not. lgeogrib_norm .or. .not.lgrib_chan_split) .and. lgrib_open) call grib_close_file(outfile)
  call grib_release(igrib)

  deallocate(itime_dataDate,itime_dataTime,yyyymmddhh2,yyyymmddhh1)
  deallocate(yy2,mm2,hh2,imin2)

end
