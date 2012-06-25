subroutine writealarm(idx)

!    DESCRIPTION
!    -----------
!    Produce statistics in ascii files to be used as input
!    of the alarm system
!
!    INTERFACE
!    ---------
!       call writealarm(idx)
!         where  idx  =  stat block index
!
!    EXTERNALS
!    ---------
!
!    MODIFICATIONS
!    -------------
!
!     M. DAHOUI          ECMWF         2010/07         *Original*

use globvar
use statsoft
use general
use obsdata
use bufrcodes
use msgpass

implicit none

integer, intent(in)   :: idx
integer               :: dataDate, dataTime
integer               :: nbparams, nbflags, nbhrlon, nbhrlat 
integer               :: nscans, nlevels, nsteps
integer               :: idim1, idim2, idim3, idim4, idim5, idim6
integer               :: ilat, ilon, is, ik
integer               :: ichan, ichan2
integer               :: istream
real, allocatable     :: zstat(:,:,:)
real, allocatable     :: press_top(:), press_bot(:)

character(LEN=80)     :: file_alarm

character(LEN=15)     :: mode

character(LEN=3)      :: cpress

character(LEN=50)     :: cform    

logical, allocatable  :: mask_undef(:,:)

   if (myproc > 1) return
   if (insdef==0) return

!  Get dimensions
   nbhrlon=int(360/sta(idx)%zhlon)
   nbhrlat=int(180/sta(idx)%zhlat) 
   nbparams=sta(idx)%nbitm
   nbflags=sta(idx)%nbflag
   nsteps=sta(idx)%nbr_tslot
   nscans=max(1,sta(idx)%nbbin2)
   if (sta(idx)%fovgrib == 'y') nscans=1
   if (sta(idx)%orbitstat == 'y')  nscans=2
   if (sta(idx)%nbbin==0)  then
     nlevels=inpress
   else
     nlevels=sta(idx)%nbbin
   endif
   is=sta(idx)%surf_idx_all
   if ( is == -1 ) then
     PRINT *, 'writealarm: Statistics were not requested over all surface types!'
     PRINT *, 'writealarm: No statistics will be generated for the alarm system'
     return
   endif

! This to make the difference between channels and pressure based levels (used for the gribs naming)
! Very useful for the gribs processing
   if (sta(idx)%llpress) then
     cpress="yes"
   else
     cpress="no"
     if (associated(sta(idx)%pres_t)) then
       cpress="yes"
       allocate(press_top(sta(idx)%nbbin))
       allocate(press_bot(sta(idx)%nbbin))
       do idim1=1,sta(idx)%nbbin
         if ( sta(idx)%pres_t(idim1) /= rindef .and. sta(idx)%pres_b(idim1) /= rindef ) then
           press_top(idim1)=sta(idx)%pres_t(idim1)
           press_bot(idim1)=sta(idx)%pres_b(idim1)
         else
           press_top(idim1)=-1
           press_bot(idim1)=-1
         endif
       enddo
     endif
   endif

   allocate(zstat(nlevels,nbflags,2*nbparams+1))
   allocate(mask_undef(nbhrlat,nbhrlon))

   dataDate=idatecycle/100
   dataTime=mod(idatecycle,100)*100

   istream=255
   if (sta(idx)%nbstreams .gt. 0 ) istream=sta(idx)%streams(1)

   mode=trim(sta(idx)%varnam(1))
   select case (trim(sta(idx)%varnam(1)))
   case ('U','U10m')
    if ( sta(idx)%nbpar .eq.2 .and. trim(sta(idx)%varnam(2)) .eq. 'V' ) then
       mode="windspeed"
    elseif ( sta(idx)%nbpar .eq.2 .and. trim(sta(idx)%varnam(2)) .eq. 'V10m') then
       mode="10mwindspeed"
    else
       mode="uspeed"
    endif
   case ('V','V10m')
    mode="vspeed"
   case ('p')
    mode="pressure"
   case ('RH2m')
    mode="RH2m"
   case ('ff')
    mode="wind_speed"
   case ('Tb')
    mode="tb"
   case ('T')
    mode="temp"
   case ('O3')
    mode="o3"
   case ('CO')
    mode="co"
   case ('AOD')
    mode="Aerosol"
   case ('PWC')
    mode="pwc"
   case ('Alpha')
    mode="gpsro"
   case ('T2m')
    mode="t2m"
   case ('GO3')
    mode="go3"
   case ('NO2')
    mode="no2"
   case ('CO2')
    mode="co2"
   end select

!  Sum stats
   zstat=0.
   do idim1=1, nlevels
    do idim2=1, nbflags
     do idim3=1, 2*nbparams+1
      mask_undef=.true.
      do idim4=1, nscans
       do idim5=1, nsteps
         where (statgridH(idx)%statH(idim5,idim1,idim4,idim3,idim2,is)%stat2D(:,:)==badvalue)&
           mask_undef=.false.
         zstat(idim1,idim2,idim3)=zstat(idim1,idim2,idim3)+&
          & sum(statgridH(idx)%statH(idim5,idim1,idim4,idim3,idim2,is)%stat2D(:,:),MASK=mask_undef)
       enddo
      enddo
     enddo
    enddo
   enddo 

!  Normalise stats
   do idim1=1, nlevels
    do idim2=1, nbflags
     do idim3=1, nbparams
      if (zstat(idim1,idim2,2*nbparams+1) /= 0.) then 
        zstat(idim1,idim2,idim3)=zstat(idim1,idim2,idim3)/zstat(idim1,idim2,2*nbparams+1)
        zstat(idim1,idim2,idim3+nbparams)=zstat(idim1,idim2,idim3+nbparams)/zstat(idim1,idim2,2*nbparams+1)&
          - zstat(idim1,idim2,idim3)**2
        zstat(idim1,idim2,idim3+nbparams)=sqrt(max(0.0,zstat(idim1,idim2,idim3+nbparams)))
      endif
     enddo
    enddo
   enddo 



!  Define filename and stats format
   if (istream /= 255) then
     write(file_alarm,'(5(A,A1),I3.3,A1,I3.3,A1,I1.1,A1,I8.8,A1,I4.4)') 'STAT','_',trim(cexpver),'_',trim(cstream),'_'&
          &,trim(sta(idx)%typnam),'_',trim(mode),'_',sta(idx)%satellite,'_',sta(idx)%sensor,'_',istream,'_',dataDate,'_',datatime 
     write(28,'(5(A,A1),I3.3,A1,I3.3,A1,I1.1)') 'STAT','_',trim(cexpver),'_',trim(cstream),'_'&
          &,trim(sta(idx)%typnam),'_',trim(mode),'_',sta(idx)%satellite,'_',sta(idx)%sensor,'_',istream
   else
     write(file_alarm,'(5(A,A1),I3.3,A1,I3.3,A1,I8.8,A1,I4.4)') 'STAT','_',trim(cexpver),'_',trim(cstream),'_'&
          &,trim(sta(idx)%typnam),'_',trim(mode),'_',sta(idx)%satellite,'_',sta(idx)%sensor,'_',dataDate,'_',datatime 
     write(28,'(5(A,A1),I3.3,A1,I3.3)') 'STAT','_',trim(cexpver),'_',trim(cstream),'_'&
          &,trim(sta(idx)%typnam),'_',trim(mode),'_',sta(idx)%satellite,'_',sta(idx)%sensor
   endif


   open(iualarm,file=file_alarm,ACCESS='SEQUENTIAL',FORM='FORMATTED')

   write(cform,'(a6,i2,a18,a1)') '(A,1X,',nbparams,'(I2,A10,I2,A,1X),A',')'
   write(iualarm,fmt=cform) '# sat ins code chan chan2  flag ', &
        (sta(idx)%itm(ik),' stdv(',sta(idx)%itm(ik),' )', ik=1, nbparams),'count'

   write(cform,'(a35,i2,a10,a1)') '(I8.8,I4.4,1X,3(I3,1X),2(I6,1X),I2,',2*nbparams+1,'(F10.3,1X)',')'
   do idim1=1, nlevels
    if (sta(idx)%sensor == 16) then      !IASI
     if (sta(idx)%nbchannels .gt. 0 ) then
      ichan=sta(idx)%channels(idim1)
      ichan2=ichan
     else
      ichan=miasichannel(idim1)
      ichan2=ichan
     endif
    elseif ( sta(idx)%sensor == 11 ) then      !AIRS
     if (sta(idx)%nbchannels .gt. 0 ) then
      ichan=sta(idx)%channels(idim1)
     else
      ichan=mairschannel(idim1)
     endif
     ichan2=ichan
    elseif (sta(idx)%llpress) then
     ichan=sta(idx)%pres_t(idim1)
     ichan2=sta(idx)%pres_b(idim1)
    elseif (trim(cpress) == 'yes') then
     ichan=press_top(idim1)
     ichan2=press_bot(idim1)
    else
     if (sta(idx)%nbchannels .gt. 0 ) then
      ichan=sta(idx)%channels(idim1)
     else
      ichan=idim1
     endif
     ichan2=ichan
    endif
    do idim2=1, nbflags
      write(iualarm,fmt=cform) dataDate, dataTime, &
        sta(idx)%satellite,sta(idx)%sensor,sta(idx)%typ(1),ichan,ichan2,sta(idx)%flagsel(idim2), &
          (zstat(idim1,idim2,ik),zstat(idim1,idim2,ik+nbparams), ik=1, nbparams), &
          zstat(idim1,idim2,2*nbparams+1)
    enddo
   enddo

   close(iualarm)

   deallocate(zstat)
   deallocate(mask_undef)
end
