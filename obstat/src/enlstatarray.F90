#ifdef RS6K
@PROCESS NOCHECK
#endif
subroutine enlstatarray(idx,ibin,nlevs,nparams,nbgrlat,nbgrlon,nbhrlat,nbhrlon,nblocrlat,nblocrlon)
!  Description
!------------------------------------------------------------------------------------------
!    Enlarge gridded stat arrays in case a level/channel is > specified level number
!    To avoid calling this routine, the exact number of levels should be provided in 
!    the stat.ref (nbbin)
!------------------------------------------------------------------------------------------
!  INTERFACE
!  --------
!  CALL enlstatarray(idx,ibin,nlevs,nparams,nbgrlat,nbgrlon,nbhrlat,nbhrlon)
!      where idx   =  stat block index
!            ibin  =  vertical level
!            nlevs =  number of vertical levels
!            nparams = number of diagnostics
!            nbgrlat = number of flags
!            nbgrlon = number of longitudes for high res gridded stats
!            nbgrlat = number of latitudes for high res gridded stats
!            nbhrlat = number of latitudes for low res gridded stats
!            nbhrlon = number of longitudes for low res gridded stats
!            nblocrlat = number of latitudes for targeted sites gridded stats
!            nblocrlon = number of longitudes for targeted sites gridded stats
!
!       enlstatarray is called from obstat/updsoft.F90
!
!
!  METHOD
!  ------
!    The content of working arrays is saved in temporary arrays. They are then deallocated
!    and allocated according to the new vertical dimension. Statistics are transferred from
!    the temporary arrays to the working arrays 
!
!  EXTERNALS
!  ---------
!
!     None
!
!  MODIFICATIONS
!  -------------
!
!    M. DAHOUI              ECMWF            20090601         *Original*
!    D. PUECH               Meteo-France     20111101         correct specification of nscans 
!-----------------------------------------------------------------------------
!

use globvar
use obsdata
use statsoft
use bufrcodes
use general

implicit none

integer, intent(in) :: idx,ibin,nparams,nbgrlat,nbgrlon,nbhrlat,nbhrlon,nblocrlat,nblocrlon

integer :: ii, jj, ix, iy, ia, nlevs_p, nlevs, nsurf, nscans
integer :: id1, id2, id3, id4, id5, id6

real, allocatable    :: bin_x(:,:,:), bin_y(:,:,:)

type(strucstatgrid), dimension(:,:,:,:,:,:), pointer :: statH_T,statHS_T, statloc_T
type(strucstatgrid), dimension(:,:,:,:,:), pointer :: StatG_T
type(strucstatgrid), dimension(:,:,:,:,:), pointer :: StatFV_T


logical, allocatable :: selchans (:), lscat(:,:)

nlevs=sta(idx)%nbbin
nsurf=sta(idx)%nbsurf
nscans=max(1,sta(idx)%nbbin2)
if (sta(idx)%fovgrib == 'y' ) nscans=1
if (sta(idx)%orbitstat == 'y') nscans=2

if (sta(idx)%scatwrite == 'y') then
  allocate(lscat(nlevs,sta(idx)%nbscateritems))
  allocate(bin_x(nlevs,3,sta(idx)%nbscateritems))
  allocate(bin_y(nlevs,3,sta(idx)%nbscateritems))

  lscat(:,:)=sta(idx)%lscatitem(:,:)
  bin_x(:,:,:)=sta(idx)%scat_bin_x(:,:,:)
  bin_y(:,:,:)=sta(idx)%scat_bin_y(:,:,:)

  deallocate(sta(idx)%lscatitem)
  deallocate(sta(idx)%scat_bin_x)
  deallocate(sta(idx)%scat_bin_y)
endif

if (sta(idx)%nbchannels .gt. 0) then
  allocate(selchans(nlevs))
  selchans(1:nlevs)=sta(idx)%channel(1:nlevs)
  deallocate(sta(idx)%channel)
endif

! Save the content of high res gridded stats
if (sta(idx)%highresgrib == 'y') then
 allocate(statG_T(sta(idx)%nbr_tslot,nlevs,nscans,3*nparams+1,sta(idx)%nbflag))
 do id5=1, sta(idx)%nbflag
  do id4=1, 3*nparams+1
   do id3=1, nscans
    do id2=1, nlevs
     do id1=1, sta(idx)%nbr_tslot
      allocate(StatG_T(id1,id2,id3,id4,id5)%stat2D(nbgrlat,nbgrlon))
      StatG_T(id1,id2,id3,id4,id5)%stat2D(:,:)=statgridG(idx)%StatG(id1,id2,id3,id4,id5)%stat2D(:,:)
      deallocate(statgridG(idx)%StatG(id1,id2,id3,id4,id5)%stat2D)
     enddo
    enddo
   enddo
  enddo
 enddo
 deallocate(statgridG(idx)%StatG)
endif

! Save the content of low res gridded stats
if (sta(idx)%lowresgrib == 'y') then
 allocate(StatH_T(sta(idx)%nbr_tslot,nlevs,nscans,3*nparams+1,sta(idx)%nbflag,nsurf))
 do id6=1, nsurf
  do id5=1, sta(idx)%nbflag
   do id4=1, 3*nparams+ 1
    do id3=1, nscans
     do id2=1, nlevs
      do id1=1, sta(idx)%nbr_tslot
       allocate(StatH_T(id1,id2,id3,id4,id5,id6)%stat2D(nbhrlat,nbhrlon))
       StatH_T(id1,id2,id3,id4,id5,id6)%stat2D(:,:)=statgridH(idx)%StatH(id1,id2,id3,id4,id5,id6)%stat2D(:,:)
       deallocate(statgridH(idx)%StatH(id1,id2,id3,id4,id5,id6)%stat2D)
      enddo
     enddo
    enddo
   enddo
  enddo
 enddo
 deallocate(statgridH(idx)%StatH)
endif


! Save the content of solar time stats
if (sta(idx)%solartimegrib == 'y') then
 allocate(StatHS_T(24,nlevs,nscans,3*nparams+1,sta(idx)%nbflag,1))
 do id5=1, sta(idx)%nbflag
  do id4=1, 3*nparams+1
   do id3=1, nscans
    do id2=1, nlevs
     do id1=1, 24
      allocate(StatHS_T(id1,id2,id3,id4,id5,1)%stat2D(1,1))
      StatHS_T(id1,id2,id3,id4,id5,1)%stat2D(1,1)=statgridSOL(idx)%StatH(id1,id2,id3,id4,id5,1)%stat2D(1,1)
      deallocate(statgridSOL(idx)%StatH(id1,id2,id3,id4,id5,1)%stat2D)
     enddo
    enddo
   enddo
  enddo
 enddo
 deallocate(statgridSOL(idx)%StatH)
endif

! Save the content of scan dependent stats
if (sta(idx)%fovgrib == 'y') then
 allocate(StatFV_T(sta(idx)%nbr_tslot,nlevs,3*nparams+1,sta(idx)%nbflag,sta(idx)%nbbin2))
 do id5=1, sta(idx)%nbbin2
  do id4=1, sta(idx)%nbflag
   do id3=1, 3*nparams+1
    do id2=1, nlevs
     do id1=1, sta(idx)%nbr_tslot
      allocate(StatFV_T(id1,id2,id3,id4,id5)%stat2D(nbhrlat,nbhrlon))
      StatFV_T(id1,id2,id3,id4,id5)%stat2D(:,:)=statgridFV(idx)%StatFV(id1,id2,id3,id4,id5)%stat2D(:,:)
      deallocate(statgridFV(idx)%StatFV(id1,id2,id3,id4,id5)%stat2D)
     enddo
    enddo
   enddo
  enddo
 enddo
 deallocate(statgridFV(idx)%StatFV)
endif

! Save the content of targeted sites gridded stats
if (sta(idx)%locgrib == 'y') then
 allocate(Statloc_T(sta(idx)%nbr_tslot,nlevs,nscans,3*nparams+1,sta(idx)%nbflag,nsurf))
 do id6=1, nsurf
  do id5=1, sta(idx)%nbflag
   do id4=1, 3*nparams+ 1
    do id3=1, nscans
     do id2=1, nlevs
      do id1=1, sta(idx)%nbr_tslot
       allocate(Statloc_T(id1,id2,id3,id4,id5,id6)%stat2D(nblocrlat,nblocrlon))
       Statloc_T(id1,id2,id3,id4,id5,id6)%stat2D(:,:)=statgridLOC(idx)%StatH(id1,id2,id3,id4,id5,id6)%stat2D(:,:)
       deallocate(statgridLOC(idx)%StatH(id1,id2,id3,id4,id5,id6)%stat2D)
      enddo
     enddo
    enddo
   enddo
  enddo
 enddo
 deallocate(statgridH(idx)%StatH)
endif

! Save the content of scat stats
if ( sta(idx)%scatwrite == 'y') then
 nullify(statscat_T%ScatG)
 allocate(statscat_T%ScatG(sta(idx)%nbscatareas,sta(idx)%nbbin,sta(idx)%nbscateritems))
 do ia=1, sta(idx)%nbscatareas
  do ii=1, sta(idx)%nbbin
   do jj=1, sta(idx)%nbscateritems
    allocate(statscat_T%ScatG(ia,ii,jj)%scat4D(sta(idx)%nbflag,&
    statscat(idx)%ScatG(ia,ii,jj)%nxscat,statscat(idx)%ScatG(ia,ii,jj)%nyscat))
    allocate(statscat_T%ScatG(ia,ii,jj)%zmaxx(sta(idx)%nbflag))
    allocate(statscat_T%ScatG(ia,ii,jj)%zmaxy(sta(idx)%nbflag))
    allocate(statscat_T%ScatG(ia,ii,jj)%zminx(sta(idx)%nbflag))
    allocate(statscat_T%ScatG(ia,ii,jj)%zminy(sta(idx)%nbflag))
    allocate(statscat_T%ScatG(ia,ii,jj)%zsumx(sta(idx)%nbflag))
    allocate(statscat_T%ScatG(ia,ii,jj)%zsumy(sta(idx)%nbflag))
    allocate(statscat_T%ScatG(ia,ii,jj)%zsumxx(sta(idx)%nbflag))
    allocate(statscat_T%ScatG(ia,ii,jj)%zsumyy(sta(idx)%nbflag))
    allocate(statscat_T%ScatG(ia,ii,jj)%zsumxy(sta(idx)%nbflag))
    allocate(statscat_T%ScatG(ia,ii,jj)%zsumxy2(sta(idx)%nbflag))
    allocate(statscat_T%ScatG(ia,ii,jj)%zbinx(0:statscat(idx)%ScatG(ia,ii,jj)%nxscat))
    allocate(statscat_T%ScatG(ia,ii,jj)%zbiny(0:statscat(idx)%ScatG(ia,ii,jj)%nyscat))

    statscat_T%ScatG(ia,ii,jj)%zmaxx(:)=statscat(idx)%ScatG(ia,ii,jj)%zmaxx(:)
    statscat_T%ScatG(ia,ii,jj)%zmaxy(:)=statscat(idx)%ScatG(ia,ii,jj)%zmaxy(:)
    statscat_T%ScatG(ia,ii,jj)%zminx(:)=statscat(idx)%ScatG(ia,ii,jj)%zminx(:)
    statscat_T%ScatG(ia,ii,jj)%zminy(:)=statscat(idx)%ScatG(ia,ii,jj)%zminy(:)
    statscat_T%ScatG(ia,ii,jj)%zsumx(:)=statscat(idx)%ScatG(ia,ii,jj)%zsumx(:)
    statscat_T%ScatG(ia,ii,jj)%zsumy(:)=statscat(idx)%ScatG(ia,ii,jj)%zsumy(:)
    statscat_T%ScatG(ia,ii,jj)%zsumxx(:)=statscat(idx)%ScatG(ia,ii,jj)%zsumxx(:)
    statscat_T%ScatG(ia,ii,jj)%zsumyy(:)=statscat(idx)%ScatG(ia,ii,jj)%zsumyy(:)
    statscat_T%ScatG(ia,ii,jj)%zsumxy(:)=statscat(idx)%ScatG(ia,ii,jj)%zsumxy(:)
    statscat_T%ScatG(ia,ii,jj)%zsumxy2(:)=statscat(idx)%ScatG(ia,ii,jj)%zsumxy2(:)
    statscat_T%ScatG(ia,ii,jj)%nxscat=statscat(idx)%ScatG(ia,ii,jj)%nxscat
    statscat_T%ScatG(ia,ii,jj)%nyscat=statscat(idx)%ScatG(ia,ii,jj)%nyscat
    statscat_T%ScatG(ia,ii,jj)%zbinx(:)=statscat(idx)%ScatG(ia,ii,jj)%zbinx(:)
    statscat_T%ScatG(ia,ii,jj)%zbiny(:)=statscat(idx)%ScatG(ia,ii,jj)%zbiny(:)
    statscat_T%ScatG(ia,ii,jj)%zincx=statscat(idx)%ScatG(ia,ii,jj)%zincx
    statscat_T%ScatG(ia,ii,jj)%zincy=statscat(idx)%ScatG(ia,ii,jj)%zincy
    statscat_T%ScatG(ia,ii,jj)%scat4D(:,:,:)=statscat(idx)%ScatG(ia,ii,jj)%scat4D(:,:,:)
   enddo
  enddo
 enddo
 deallocate(statscat(idx)%ScatG)
endif

! Redefine the new vertical dimension
nlevs_p=nlevs
sta(idx)%nbbin=ibin
nlevs=ibin

if ( sta(idx)%nbchannels .gt. 0 ) then
 allocate(sta(idx)%channel(nlevs))
 sta(idx)%channel(1:nlevs_p)=selchans(1:nlevs_p)
 sta(idx)%channel(nlevs_p+1:nlevs)=.true.
 deallocate(selchans)
endif
if (sta(idx)%scatwrite == 'y' ) then
 allocate(sta(idx)%lscatitem(nlevs,sta(idx)%nbscateritems))
 allocate(sta(idx)%scat_bin_x(nlevs,3,sta(idx)%nbscateritems))
 allocate(sta(idx)%scat_bin_y(nlevs,3,sta(idx)%nbscateritems))
 sta(idx)%lscatitem(1:nlevs_p,:)=lscat(1:nlevs_p,:)
 sta(idx)%lscatitem(nlevs_p+1,:)=.true.
 sta(idx)%scat_bin_x(1:nlevs_p,:,:)=bin_x(1:nlevs_p,:,:)
 sta(idx)%scat_bin_y(1:nlevs_p,:,:)=bin_y(1:nlevs_p,:,:)
 do jj=nlevs_p+1, nlevs
   sta(idx)%scat_bin_x(jj,:,:)=bin_x(nlevs_p,:,:)
   sta(idx)%scat_bin_y(jj,:,:)=bin_y(nlevs_p,:,:)
 enddo
 deallocate(lscat)
endif

! Allocate and fill the working arrays
if (sta(idx)%highresgrib == 'y') then
 allocate(statgridG(idx)%StatG(sta(idx)%nbr_tslot,nlevs,nscans,3*nparams+1,sta(idx)%nbflag))
 do id5=1, sta(idx)%nbflag
  do id4=1, 3*nparams+1
   do id3=1, nscans
    do id2=1, nlevs
     do id1=1, sta(idx)%nbr_tslot
      allocate(statgridG(idx)%StatG(id1,id2,id3,id4,id5)%stat2D(nbgrlat,nbgrlon))
      statgridG(idx)%StatG(id1,id2,id3,id4,id5)%stat2D(:,:)=grib_missing
      if (id4 .ge. 2*nparams+1) statgridG(idx)%StatG(id1,id2,id3,id4,id5)%stat2D(:,:)=0.
      if (id2 .le. nlevs_p) then
        statgridG(idx)%StatG(id1,id2,id3,id4,id5)%stat2D(:,:)=StatG_T(id1,id2,id3,id4,id5)%stat2D(:,:)
        deallocate(StatG_T(id1,id2,id3,id4,id5)%stat2D)
      endif
     enddo
    enddo
   enddo
  enddo
 enddo
 deallocate(StatG_T)
endif

if (sta(idx)%lowresgrib == 'y') then
 allocate(statgridH(idx)%StatH(sta(idx)%nbr_tslot,nlevs,nscans,3*nparams+1,sta(idx)%nbflag,nsurf))
 do id6=1, nsurf
  do id5=1, sta(idx)%nbflag
   do id4=1, 3*nparams+1
    do id3=1, nscans
     do id2=1, nlevs
      do id1=1, sta(idx)%nbr_tslot
       allocate(statgridH(idx)%StatH(id1,id2,id3,id4,id5,id6)%stat2D(nbhrlat,nbhrlon))
       statgridH(idx)%StatH(id1,id2,id3,id4,id5,id6)%stat2D(:,:)=grib_missing
       if (id4 .ge. 2*nparams+1) statgridH(idx)%StatH(id1,id2,id3,id4,id5,id6)%stat2D(:,:)=0.
       if ( id2 .le. nlevs_p) then
        statgridH(idx)%StatH(id1,id2,id3,id4,id5,id6)%stat2D(:,:)=StatH_T(id1,id2,id3,id4,id5,id6)%stat2D(:,:)
        deallocate(StatH_T(id1,id2,id3,id4,id5,id6)%stat2D)
       endif
      enddo
     enddo
    enddo
   enddo
  enddo
 enddo
 deallocate(StatH_T)
endif

if (sta(idx)%solartimegrib == 'y') then
 allocate(statgridSOL(idx)%StatH(24,nlevs,nscans,3*nparams+1,sta(idx)%nbflag,1))
 do id5=1, sta(idx)%nbflag
  do id4=1, 3*nparams+1
   do id3=1, nscans
    do id2=1, nlevs
     do id1=1, 24
      allocate(statgridSOL(idx)%StatH(id1,id2,id3,id4,id5,1)%stat2D(1,1))
      statgridSOL(idx)%StatH(id1,id2,id3,id4,id5,1)%stat2D(1,1)=grib_missing
      if (id4 .ge. 2*nparams+1) statgridSOL(idx)%StatH(id1,id2,id3,id4,id5,1)%stat2D(1,1)=0
      if (id2 .le. nlevs_p) then
        statgridSOL(idx)%StatH(id1,id2,id3,id4,id5,1)%stat2D(1,1)=StatHS_T(id1,id2,id3,id4,id5,1)%stat2D(1,1)
        deallocate(StatHS_T(id1,id2,id3,id4,id5,1)%stat2D)
      endif
     enddo
    enddo
   enddo
  enddo
 enddo
 deallocate(StatHS_T)
endif

if (sta(idx)%fovgrib == 'y') then
 allocate(statgridFV(idx)%StatFV(sta(idx)%nbr_tslot,nlevs,3*nparams+1,sta(idx)%nbflag,sta(idx)%nbbin2))
 do id5=1, sta(idx)%nbbin2
  do id4=1, sta(idx)%nbflag
   do id3=1, 3*nparams+1
    do id2=1, nlevs
     do id1=1, sta(idx)%nbr_tslot
      allocate(statgridFV(idx)%StatFV(id1,id2,id3,id4,id5)%stat2D(nbhrlat,nbhrlon))
      statgridFV(idx)%StatFV(id1,id2,id3,id4,id5)%stat2D(:,:)=grib_missing
      if (id3 .ge. 2*nparams+1) statgridFV(idx)%StatFV(id1,id2,id3,id4,id5)%stat2D(:,:)=0
      if (id2 .le. nlevs_p) then
       statgridFV(idx)%StatFV(id1,id2,id3,id4,id5)%stat2D(:,:)=StatFV_T(id1,id2,id3,id4,id5)%stat2D(:,:)
       deallocate(StatFV_T(id1,id2,id3,id4,id5)%stat2D)
      endif
     enddo
    enddo
   enddo
  enddo
 enddo
 deallocate(StatFV_T)
endif

if (sta(idx)%locgrib == 'y') then
 allocate(statgridLOC(idx)%StatH(sta(idx)%nbr_tslot,nlevs,nscans,3*nparams+1,sta(idx)%nbflag,nsurf))
 do id6=1, nsurf
  do id5=1, sta(idx)%nbflag
   do id4=1, 3*nparams+1
    do id3=1, nscans
     do id2=1, nlevs
      do id1=1, sta(idx)%nbr_tslot
       allocate(statgridLOC(idx)%StatH(id1,id2,id3,id4,id5,id6)%stat2D(nblocrlat,nblocrlon))
       statgridLOC(idx)%StatH(id1,id2,id3,id4,id5,id6)%stat2D(:,:)=grib_missing
       if (id4 .ge. 2*nparams+1) statgridLOC(idx)%StatH(id1,id2,id3,id4,id5,id6)%stat2D(:,:)=0.
       if ( id2 .le. nlevs_p) then
        statgridLOC(idx)%StatH(id1,id2,id3,id4,id5,id6)%stat2D(:,:)=Statloc_T(id1,id2,id3,id4,id5,id6)%stat2D(:,:)
        deallocate(Statloc_T(id1,id2,id3,id4,id5,id6)%stat2D)
       endif
      enddo
     enddo
    enddo
   enddo
  enddo
 enddo
 deallocate(Statloc_T)
endif

if ( sta(idx)%scatwrite == 'y') then
 allocate(statscat(idx)%ScatG(sta(idx)%nbscatareas,sta(idx)%nbbin,sta(idx)%nbscateritems))

 do ia=1, sta(idx)%nbscatareas
  do jj=1, sta(idx)%nbscateritems
   do ii=1, nlevs_p
    allocate(statscat(idx)%ScatG(ia,ii,jj)%scat4D(sta(idx)%nbflag,&
     statscat_T%ScatG(ia,ii,jj)%nxscat,statscat_T%ScatG(ia,ii,jj)%nyscat))
    allocate(statscat(idx)%ScatG(ia,ii,jj)%zbinx(0:statscat_T%ScatG(ia,ii,jj)%nxscat))
    allocate(statscat(idx)%ScatG(ia,ii,jj)%zbiny(0:statscat_T%ScatG(ia,ii,jj)%nyscat))
    allocate(statscat(idx)%ScatG(ia,ii,jj)%zmaxx(sta(idx)%nbflag))
    allocate(statscat(idx)%ScatG(ia,ii,jj)%zmaxy(sta(idx)%nbflag))
    allocate(statscat(idx)%ScatG(ia,ii,jj)%zminx(sta(idx)%nbflag))
    allocate(statscat(idx)%ScatG(ia,ii,jj)%zminy(sta(idx)%nbflag))
    allocate(statscat(idx)%ScatG(ia,ii,jj)%zsumx(sta(idx)%nbflag))
    allocate(statscat(idx)%ScatG(ia,ii,jj)%zsumy(sta(idx)%nbflag))
    allocate(statscat(idx)%ScatG(ia,ii,jj)%zsumxx(sta(idx)%nbflag))
    allocate(statscat(idx)%ScatG(ia,ii,jj)%zsumyy(sta(idx)%nbflag))
    allocate(statscat(idx)%ScatG(ia,ii,jj)%zsumxy(sta(idx)%nbflag))
    allocate(statscat(idx)%ScatG(ia,ii,jj)%zsumxy2(sta(idx)%nbflag))

    statscat(idx)%ScatG(ia,ii,jj)%scat4D(:,:,:)=statscat_T%ScatG(ia,ii,jj)%scat4D(:,:,:)
    statscat(idx)%ScatG(ia,ii,jj)%zbinx(:)=statscat_T%ScatG(ia,ii,jj)%zbinx(:)
    statscat(idx)%ScatG(ia,ii,jj)%zbiny(:)=statscat_T%ScatG(ia,ii,jj)%zbiny(:)
    statscat(idx)%ScatG(ia,ii,jj)%zmaxx(:)=statscat_T%ScatG(ia,ii,jj)%zmaxx(:)
    statscat(idx)%ScatG(ia,ii,jj)%zmaxy(:)=statscat_T%ScatG(ia,ii,jj)%zmaxy(:)
    statscat(idx)%ScatG(ia,ii,jj)%zminx(:)=statscat_T%ScatG(ia,ii,jj)%zminx(:)
    statscat(idx)%ScatG(ia,ii,jj)%zminy(:)=statscat_T%ScatG(ia,ii,jj)%zminy(:)
    statscat(idx)%ScatG(ia,ii,jj)%zsumx(:)=statscat_T%ScatG(ia,ii,jj)%zsumx(:)
    statscat(idx)%ScatG(ia,ii,jj)%zsumy(:)=statscat_T%ScatG(ia,ii,jj)%zsumy(:)
    statscat(idx)%ScatG(ia,ii,jj)%zsumxx(:)=statscat_T%ScatG(ia,ii,jj)%zsumxx(:)
    statscat(idx)%ScatG(ia,ii,jj)%zsumyy(:)=statscat_T%ScatG(ia,ii,jj)%zsumyy(:)
    statscat(idx)%ScatG(ia,ii,jj)%zsumxy(:)=statscat_T%ScatG(ia,ii,jj)%zsumxy(:)
    statscat(idx)%ScatG(ia,ii,jj)%zsumxy2(:)=statscat_T%ScatG(ia,ii,jj)%zsumxy2(:)
    statscat(idx)%ScatG(ia,ii,jj)%nxscat=statscat_T%ScatG(ia,ii,jj)%nxscat
    statscat(idx)%ScatG(ia,ii,jj)%nyscat=statscat_T%ScatG(ia,ii,jj)%nyscat
    statscat(idx)%ScatG(ia,ii,jj)%zincx=statscat_T%ScatG(ia,ii,jj)%zincx
    statscat(idx)%ScatG(ia,ii,jj)%zincy=statscat_T%ScatG(ia,ii,jj)%zincy
   enddo
!  For the new levels/channels we use the same level/channel definition as the previous level/channel
   do ii=nlevs_p+1, nlevs
    allocate(statscat(idx)%ScatG(ia,ii,jj)%scat4D(sta(idx)%nbflag,&
     statscat_T%ScatG(ia,nlevs_p,jj)%nxscat,statscat_T%ScatG(ia,nlevs_p,jj)%nyscat))
    allocate(statscat(idx)%ScatG(ia,ii,jj)%zbinx(0:statscat_T%ScatG(ia,nlevs_p,jj)%nxscat))
    allocate(statscat(idx)%ScatG(ia,ii,jj)%zbiny(0:statscat_T%ScatG(ia,nlevs_p,jj)%nyscat))
    allocate(statscat(idx)%ScatG(ia,ii,jj)%zmaxx(sta(idx)%nbflag))
    allocate(statscat(idx)%ScatG(ia,ii,jj)%zmaxy(sta(idx)%nbflag))
    allocate(statscat(idx)%ScatG(ia,ii,jj)%zminx(sta(idx)%nbflag))
    allocate(statscat(idx)%ScatG(ia,ii,jj)%zminy(sta(idx)%nbflag))
    allocate(statscat(idx)%ScatG(ia,ii,jj)%zsumx(sta(idx)%nbflag))
    allocate(statscat(idx)%ScatG(ia,ii,jj)%zsumy(sta(idx)%nbflag))
    allocate(statscat(idx)%ScatG(ia,ii,jj)%zsumxx(sta(idx)%nbflag))
    allocate(statscat(idx)%ScatG(ia,ii,jj)%zsumyy(sta(idx)%nbflag))
    allocate(statscat(idx)%ScatG(ia,ii,jj)%zsumxy(sta(idx)%nbflag))
    allocate(statscat(idx)%ScatG(ia,ii,jj)%zsumxy2(sta(idx)%nbflag))

    statscat(idx)%ScatG(ia,ii,jj)%nxscat=statscat(idx)%ScatG(ia,nlevs_p,jj)%nxscat
    statscat(idx)%ScatG(ia,ii,jj)%nyscat=statscat(idx)%ScatG(ia,nlevs_p,jj)%nyscat
    statscat(idx)%ScatG(ia,ii,jj)%zincx=statscat(idx)%ScatG(ia,nlevs_p,jj)%zincx
    statscat(idx)%ScatG(ia,ii,jj)%zincy=statscat(idx)%ScatG(ia,nlevs_p,jj)%zincy
    statscat(idx)%ScatG(ia,ii,jj)%zbinx(:)=statscat(idx)%ScatG(ia,nlevs_p,jj)%zbinx(:)
    statscat(idx)%ScatG(ia,ii,jj)%zbiny(:)=statscat(idx)%ScatG(ia,nlevs_p,jj)%zbiny(:)

    statscat(idx)%ScatG(ia,ii,jj)%zmaxx(:)=rindef
    statscat(idx)%ScatG(ia,ii,jj)%zmaxy(:)=rindef
    statscat(idx)%ScatG(ia,ii,jj)%zminx(:)=-1*rindef
    statscat(idx)%ScatG(ia,ii,jj)%zminy(:)=-1*rindef
    statscat(idx)%ScatG(ia,ii,jj)%zsumx(:)=0.
    statscat(idx)%ScatG(ia,ii,jj)%zsumy(:)=0.
    statscat(idx)%ScatG(ia,ii,jj)%zsumxx(:)=0.
    statscat(idx)%ScatG(ia,ii,jj)%zsumyy(:)=0.
    statscat(idx)%ScatG(ia,ii,jj)%zsumxy(:)=0.
    statscat(idx)%ScatG(ia,ii,jj)%zsumxy2(:)=0
    statscat(idx)%ScatG(ia,ii,jj)%scat4D(:,:,:)=0.
   enddo
  enddo
 enddo
 deallocate(statscat_T%ScatG)
endif
end subroutine
