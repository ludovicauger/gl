subroutine writescat(idx)
!
!    DESCRIPTION
!    -----------
!
!    Produce scatter statistics 
!
!    INTERFACE
!    ---------
!      call writescat(idx)
!        where idx   =  stat block index
!
!    EXTERNALS
!    ---------
!      None
!
!    MODIFICATIONS
!    -------------
!
!    M. DAHOUI          ECMWF       2009/09       *Original*

use globvar
use obsdata
use statsoft
use bufrcodes
use general
use msgpass

implicit none

integer, intent(in)  :: idx

integer              :: il,ij,jj,ik,ia,if,nparams,nlevels,nbflags,ix,iy,nbsc
integer              :: centre, dataDate, dataTime, level
integer              :: err

integer              :: IGsensor, IGexper, IGsat
integer              :: iobscodetype
integer              :: istream

integer              :: nvscat

integer, allocatable :: scatx(:), scaty(:)
real, allocatable    :: press_top(:), press_bot(:)

character(LEN=80)    :: file_asc_scat

character(LEN=160)   :: title
character(LEN=80)    :: cstr

character(LEN=15)    :: mode
character(LEN=20)    :: cform

character(LEN=3)     :: cpress

logical              :: lldata

if (myproc > 1) return
if (insdef==0) return

! Define Date and Time
dataDate=idatecycle/100
dataTime=mod(idatecycle,100)*100


! Retrieve, for satellite data, the SATID and SENSOR ID  
iobscodetype=sta(idx)%typ(1)
IGsensor=sta(idx)%instrum(1)
IGsat=sta(idx)%instrum(1)

istream=255
if (sta(idx)%nbstreams .gt. 0 ) istream=sta(idx)%streams(1)

IGsat=sta(idx)%satellite
IGsensor=sta(idx)%sensor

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
  case ('ff')
      mode="wind_speed"
  case ('RH2m')
      mode="RH2m"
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


cstr='??? '
do jj=1, size(iinstcode)
  if (iinstcode(jj)==sta(idx)%instrum(1)) cstr=cinstname(jj)
enddo
title=trim(mode)//' from '//trim(cstr)

if (sta(idx)%llpress) then
   cpress="yes"
else
   ik=1
   cpress="no"
   if (associated(sta(idx)%pres_t)) then
     cpress="yes"
     allocate(press_top(sta(idx)%nbbin))
     allocate(press_bot(sta(idx)%nbbin))
     do ij=1,sta(idx)%nbbin
       press_top(ij)=sta(idx)%pres_t(ij)
       press_bot(ij)=sta(idx)%pres_b(ij)
     enddo
   endif
endif

if ( any(sta(idx)%lscatitem) ) then

  if ( IGsensor == 999 ) then
    write(file_asc_scat,'(5(A,A1),I8.8,A1,I4.4)') 'scat','_',&
        cexpver,'_',trim(cstream),'_',trim(sta(idx)%typnam),'_',TRIM(mode),'_',&
        dataDate,'_',datatime
    write(27,'(5(A,A1))') 'scat','_',cexpver,'_',trim(cstream),'_',trim(sta(idx)%typnam),&
        '_',trim(mode)
  else
    if (istream /= 255) then
      write(file_asc_scat,'(5(A,A1),I3.3,A1,I3.3,A1,I1.1,A1,I8.8,A1,I4.4)') 'scat','_',&
        cexpver,'_',trim(cstream),'_',trim(sta(idx)%typnam),'_',TRIM(mode),'_',IGsat,'_',IGsensor,'_',&
        istream,'_',dataDate,'_',datatime
      write(27,'(5(A,A1),I3.3,A1,I3.3,A1,I1.1)') 'scat','_',cexpver,'_',trim(cstream),'_',trim(sta(idx)%typnam),&
        '_',trim(mode),'_',IGsat,'_',IGsensor,'_',istream
    else
      write(file_asc_scat,'(5(A,A1),I3.3,A1,I3.3,A1,I8.8,A1,I4.4)') 'scat','_',&
        cexpver,'_',trim(cstream),'_',trim(sta(idx)%typnam),'_',TRIM(mode),'_',IGsat,'_',IGsensor,&
        '_',dataDate,'_',datatime
      write(27,'(5(A,A1),I3.3,A1,I3.3)') 'scat','_',cexpver,'_',trim(cstream),'_',trim(sta(idx)%typnam),&
        '_',trim(mode),'_',IGsat,'_',IGsensor
    endif
  endif

  open(iuscat,file=file_asc_scat,ACCESS='SEQUENTIAL',FORM='FORMATTED')

  allocate(scatx(sta(idx)%nbscateritems))
  allocate(scaty(sta(idx)%nbscateritems))
  nbsc=0
  do jj=1, sta(idx)%nbscateritems
   if (any(sta(idx)%lscatitem(:,jj))) then
     nbsc=nbsc+1
     scatx(nbsc)=sta(idx)%scatitemx(jj)
     scaty(nbsc)=sta(idx)%scatitemy(jj)
   endif
  enddo

  write(iuscat,'(a15)')  '#obstat scatter'
  write(iuscat,'(a7,1x,2(i8.8,1x,i4.4,1x),i3.3,1x,i3.3,1x,i3.3,1x,i3.3,1x,i3.3,1x,I1)')  &
    "HEADER=",dataDate,dataTime,dataDate,dataTime,IGsat,IGsensor,nbsc,&
    sta(idx)%nbbin, sta(idx)%nbflag,sta(idx)%nbscatareas
  write(iuscat,'(a,2x,a)') "title=",trim(title)
  write(iuscat,'(a,1x,a)') "press=",cpress
  if ( trim(cpress) == 'yes') then
    if (sta(idx)%llpress) then
       write(iuscat,'(''pres_t= '', 25(F7.0,1X))') sta(idx)%pres_t(:)
       write(iuscat,'(''pres_b= '', 25(F7.0,1X))') sta(idx)%pres_b(:)
    else
       write(iuscat,'(''pres_t= '', 25(F7.0,1X))') press_top(:)
       write(iuscat,'(''pres_t= '', 25(F7.0,1X))') press_bot(:)
    endif
  endif
  write(iuscat,*) scatx(1:nbsc)
  write(iuscat,*) scaty(1:nbsc) 
  write(iuscat,*) sta(idx)%flagsel(:)
  write(iuscat,*) sta(idx)%scatareas(:)

  do ia=1, nbsc
    write(iuscat,*) cobit(scatx(ia))
    write(iuscat,*) cobit(scaty(ia))
  enddo
  deallocate(scatx,scaty)

endif

do ia=1, sta(idx)%nbscatareas
do il=1, sta(idx)%nbbin
 do iy=1, sta(idx)%nbscateritems
  if (sta(idx)%lscatitem(il,iy)) then
   do if=1, sta(idx)%nbflag
     write(iuscat,'(a,1x,5(i3.3,1x),4(f8.2,1x),2(i3.3,1x))') "BEGIN SCATITEM ", ia, il, sta(idx)%flagsel(if), &
       sta(idx)%scatitemx(iy),sta(idx)%scatitemy(iy),statscat(idx)%ScatG(ia,il,iy)%zbinx(0),&
          statscat(idx)%ScatG(ia,il,iy)%zbiny(0),&
          statscat(idx)%ScatG(ia,il,iy)%zincx,statscat(idx)%ScatG(ia,il,iy)%zincy,&
          statscat(idx)%ScatG(ia,il,iy)%nxscat,statscat(idx)%ScatG(ia,il,iy)%nyscat

     if (statscat(idx)%ScatG(ia,il,iy)%zmaxx(if) == rindef) statscat(idx)%ScatG(ia,il,iy)%zmaxx(if)=0.
     if (statscat(idx)%ScatG(ia,il,iy)%zminx(if) == -1*rindef) statscat(idx)%ScatG(ia,il,iy)%zminx(if)=0.
     if (statscat(idx)%ScatG(ia,il,iy)%zmaxy(if) == rindef) statscat(idx)%ScatG(ia,il,iy)%zmaxy(if)=0.
     if (statscat(idx)%ScatG(ia,il,iy)%zminy(if) == -1*rindef) statscat(idx)%ScatG(ia,il,iy)%zminy(if)=0.
     if (statscat(idx)%ScatG(ia,il,iy)%zsumx(if) == rindef) statscat(idx)%ScatG(ia,il,iy)%zsumx(if)=0.
     if (statscat(idx)%ScatG(ia,il,iy)%zsumy(if) == rindef) statscat(idx)%ScatG(ia,il,iy)%zsumy(if)=0.
     if (statscat(idx)%ScatG(ia,il,iy)%zsumxx(if) == rindef) statscat(idx)%ScatG(ia,il,iy)%zsumxx(if)=0. 
     if (statscat(idx)%ScatG(ia,il,iy)%zsumyy(if) == rindef) statscat(idx)%ScatG(ia,il,iy)%zsumyy(if)=0.
     if (statscat(idx)%ScatG(ia,il,iy)%zsumxy2(if) == rindef) statscat(idx)%ScatG(ia,il,iy)%zsumxy2(if)=0.

     write(iuscat,'(a,11(E15.8,1x))') "GLOBAL STATS ", statscat(idx)%ScatG(ia,il,iy)%zmaxx(if),&
       statscat(idx)%ScatG(ia,il,iy)%zminx(if),statscat(idx)%ScatG(ia,il,iy)%zmaxy(if),&
       statscat(idx)%ScatG(ia,il,iy)%zminy(if),statscat(idx)%ScatG(ia,il,iy)%zsumx(if),&
       statscat(idx)%ScatG(ia,il,iy)%zsumy(if),statscat(idx)%ScatG(ia,il,iy)%zsumxx(if),&
       statscat(idx)%ScatG(ia,il,iy)%zsumyy(if),statscat(idx)%ScatG(ia,il,iy)%zsumxy(if),&
       statscat(idx)%ScatG(ia,il,iy)%zsumxy2(if),real(sum(statscat(idx)%ScatG(ia,il,iy)%scat4D(if,:,:)))
     do ix=1, statscat(idx)%ScatG(ia,il,iy)%nxscat
        nvscat=int(maxval(statscat(idx)%ScatG(ia,il,iy)%scat4D(if,ix,:)))
        if (nvscat .gt. 0) then
          nvscat=INT(LOG10(real(nvscat)))+1
        else
          nvscat=1
        endif
       write(cform,'(a1,i2,a2,i1,a4,a1)') '(',statscat(idx)%ScatG(ia,il,iy)%nyscat,'(I',nvscat,',1x)',')'
       write(iuscat,fmt=cform)  statscat(idx)%ScatG(ia,il,iy)%scat4D(if,ix,:)
     enddo
     write(iuscat,'(a)') "END SCATITEM "
   enddo
  endif
 enddo
enddo
enddo

if (allocated(press_top)) deallocate(press_top)
if (allocated(press_bot)) deallocate(press_bot)


close(iuscat)

end
