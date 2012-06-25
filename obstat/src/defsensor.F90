subroutine defsensor(idx,IGsat,IGsensor,iobscodetype)
!
!    DESCRIPTION
!    -----------
!    derive satid and sensorid  from stat.ref statments
!    Should follow the rules defined in odbread.F90
!
!    INTERFACE
!    ---------
!       call defsensor(idx,IGsat,IGsensor,iobscodetype)
!          where   idx      =  stat block index
!                  IGsat    =  sat id
!                  IGsensor =  sensor id
!                  iobscodetype = obs code type
!
!    MODIFICATION
!    ------------
!  
!    M. DAHOUI         ECMWF         200906         *Original*

use statsoft

implicit none

integer, intent(inout)  :: IGsat, IGsensor

integer, intent(in)     :: iobscodetype, idx


if (iobscodetype==212) then  ! for TOVS/RTOVS
   IGsat=int(IGsat/100)
elseif (iobscodetype==210) then   ! TOVS1C: sat ID, cloudiness (0=unknown 1=clear 2=part 3=cloudy)
                                  !                and sensor (0=hirs 1=msu 2=ssu 3=amsu-a)
    if ( (CEILING(IGsat/100.) .eq. 3) .or. (CEILING(IGsat/100.) .eq. 2) .or. (CEILING(IGsat/10.) .eq. 6) ) then
      IGsat=IGsat
    else
      if ( (IGsat-100000) > 0 ) then
        IGsat=IGsat-100000
        IGsensor=IGsat
        IGsat=int(IGsat/100)
        IGsensor=IGsensor-(IGsat*100)
        sta(idx)%nbstreams=0
!        if (.not.associated(sta(idx)%streams)) allocate (sta(idx)%streams(1))
!        sta(idx)%streams(1)=1
      else
        IGsat=int(IGsat/100)
        IGsensor=IGsensor-(IGsat*100)
      endif 
   endif
elseif (iobscodetype==215) then   ! All sky radiances 
                                  !                and sensor (0=hirs 1=msu 2=ssu 3=amsu-a)
    if ( (CEILING(IGsat/1000.) .eq. 3) .or. (CEILING(IGsat/1000.) .eq. 2) .or. (CEILING(IGsat/100.) .eq. 6) ) then
      IGsat=IGsat
    else
      IGsat=int(IGsat/1000)
      IGsensor=IGsensor-(IGsat*1000)
   endif
elseif ( any(iobscodetype==(/122,139,300,301,200,302/)) ) then
   IGsat=IGsat
elseif (iobscodetype==88 .or. iobscodetype==89 .or. iobscodetype==90) then
   if ( int(IGsat/10000) .gt. 1 ) then
      IGsat=int(IGsat/1000)
      IGsensor=IGsensor-(IGsat*1000)
   else
      IGsat=int(IGsat/10)
      IGsensor=IGsensor-(IGsat*10)
   endif
elseif (iobscodetype==206) then   ! Ozone
   IGsat=int(IGsat/1000000)
   IGsensor=IGsensor-(IGsat*1000000)
   IGsensor=int(IGsensor/1000)
elseif (iobscodetype==187) then
   IGsat=99
   IGsensor=IGsensor-99*1000
elseif (iobscodetype==250) then
   IGsat=int(IGsat/10000)
   IGsensor=IGsensor-(IGsat*10000)
   IGsensor=int(IGsensor/10)
elseif (iobscodetype==400) then
   IGsat=int(IGsat/1000)
   IGsensor=IGsensor-(IGsat*1000)
elseif (iobscodetype==214) then
   IGsat=int(IGsat/1000)
   IGsensor=IGsensor-(IGsat*1000)
elseif (IGsat == 999 .or. IGsat == 99999 ) then
   IGsat=99
   IGsensor=99
else
   IGsat=99
endif

end
