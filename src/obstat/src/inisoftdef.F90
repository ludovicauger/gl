subroutine inisoftdef(idx)

! Parse the STATDEF block of a soft stat spec
! in an already opened file.

! Implicit arguments : contents of module statsoft
!                        are filled and the statdef arrays are allocated.
! Modifications History
! 201101  D. Puech  initialisation of bufrtyp and bufrpar in all configurations
!                   Add some security initialisations

use globvar
use general
use obsdata
use statsoft
use bufrcodes

implicit none

integer, intent(in) :: idx         ! index of stat structure item to load
character (len=40)  :: ckey        ! string holding input keyword
character (len=40)  :: cgrid       ! string holding grid def
character (len=60)  :: carea       ! string holding area def
character (len=280) :: cline       ! string holding area def
character (len=3)   :: cwild       ! string holding input keyword
logical lfound                     ! true if areaname found in table
logical llbufr                     ! true if data is in BUFR format
logical llprest
logical llpresb
logical llairs
logical lltypes                    ! will be set to true if code types are provided in the stat block
integer jj,ii,jk,inb,jl1,jl2,iodbpartype,iins,ilayer_t, ilayer_b
integer iauxcodetype(100),iauxodbcodetype(100)
integer iauxnbtyp,iodbnbtyp,idimmin,idimmax
integer iyear,imon,iday,ihour,imin,inyear,inmon,inday,inhour,inmin,iminincr,istep,iret,itwindow
integer, allocatable :: ichannel(:)
integer, allocatable :: idummy(:)
integer, allocatable :: items_in(:)   ! list of specified items
integer, allocatable :: items_ok(:)   ! list of accepted items

real zzz

! Load the statdef data into structure 'sta' at position idx.
! The format must be compatible with the wrsoftdef routine.
! It is list-directed input, so the keyword (followed by '=')
! is followed by the value(s), separated by space,comma or slash.

lltypes=.false.

read(iunit,err=992,end=992,fmt=*) ckey, sta(idx)%comment

if (iverb>3) print*,'inisoftdef: processing spec: comment'
if (ckey/='comment=') call abor1('inisoft:bad comment spec')

if (iverb>3) print*,'inisoftdef: processing spec: statkind'

read(iunit,err=992,end=992,fmt=*) ckey, sta(idx)%kind

if (ckey/='statkind=') call abor1('inisoft:bad statkind spec')

if ((sta(idx)%kind<1).or.(sta(idx)%kind>8)) then
     print*,'inisoftdef: read statkind=',sta(idx)%kind
     print*,'inisoftdef: it should be between 1 and 8 (1=rmsplot,2=histogram)'
     call abor1('Error inisoftdef: unrecognized stat kind')
endif

if (sta(idx)%kind==7) then  ! only dummy initializations needed for pagebreak.
  sta(idx)%comment=' '
  sta(idx)%north=rindef
  sta(idx)%south=rindef
  sta(idx)%east=rindef
  sta(idx)%west=rindef
  sta(idx)%vmin=rindef
  sta(idx)%vmax=rindef
  sta(idx)%coorditem=nindef
  sta(idx)%coorditem2=nindef
  sta(idx)%ispeed=.false.
  sta(idx)%idirec=.false.
  sta(idx)%isvect=.false.
  sta(idx)%iswild=.false.
  sta(idx)%irhum=.false.
  sta(idx)%sizebin=rindef
  sta(idx)%refval=rindef
  sta(idx)%nbbin=1
  sta(idx)%sizebin2=rindef
  sta(idx)%refval2=rindef
  sta(idx)%nbbin2=0
  sta(idx)%lowerrange=rindef
  sta(idx)%upperrange=rindef
  sta(idx)%nbtyp=1
  sta(idx)%nbpar=1
  sta(idx)%nbitm=1
  sta(idx)%nbflag=1
  sta(idx)%nbins=1
  allocate( sta(idx)%typ(1) )
  sta(idx)%typ(1)=nindef
  allocate( sta(idx)%par(1) )
  sta(idx)%par(1)=nindef
  allocate( sta(idx)%instrum(1) )
  sta(idx)%instrum(1)=nindef
  allocate( sta(idx)%reportype(1) )
  sta(idx)%reportype(1)=nindef
  allocate( sta(idx)%itm(1) )
  sta(idx)%itm(1)=nindef
  allocate( sta(idx)%flagsel(1) )
  sta(idx)%flagsel(1)=nindef
  return
endif

if (lalarm .and. sta(idx)%kind==8) then
  sta(idx)%alarm='y'
else
  sta(idx)%alarm='n'
endif
if (sta(idx)%kind==8) then 
  sta(idx)%highresgrib='y'
  sta(idx)%lowresgrib='y'
  sta(idx)%solartimegrib='n'
  sta(idx)%fovgrib='n'
  sta(idx)%orbitstat='n'
  sta(idx)%locgrib='n'

  do jj=1, 6
    read(iunit,err=992,end=992,fmt='(a80)') cline
    if (cline(1:9)=='hresgrib=' .or. cline(1:12)=='highresgrib=') then
      if(iverb>3) print*,'inisoftdef: processing spec: high res grib' 
      read(cline,err=992,end=992,fmt=*) ckey,sta(idx)%highresgrib
      if (sta(idx)%highresgrib=='yes') sta(idx)%highresgrib='y'
      if (sta(idx)%highresgrib=='no') sta(idx)%highresgrib='n'
    else
      backspace(iunit)
    endif

    read(iunit,err=992,end=992,fmt='(a80)') cline
    if (cline(1:9)=='lresgrib=' .or. cline(1:12)=='lowresgrib=') then
      if(iverb>3) print*,'inisoftdef: processing spec: low res grib' 
      read(cline,err=992,end=992,fmt=*) ckey,sta(idx)%lowresgrib
      if (sta(idx)%lowresgrib=='yes') sta(idx)%lowresgrib='y'
      if (sta(idx)%lowresgrib=='no') sta(idx)%lowresgrib='n'
    else
      backspace(iunit)
    endif

    read(iunit,err=992,end=992,fmt='(a80)') cline
    if (cline(1:8)=='fovgrib=') then
      if(iverb>3) print*,'inisoftdef: processing spec: Field of View grib' 
      read(cline,err=992,end=992,fmt=*) ckey,sta(idx)%fovgrib
      if (sta(idx)%fovgrib=='yes') sta(idx)%fovgrib='y'
      if (sta(idx)%fovgrib=='no') sta(idx)%fovgrib='n'
    else
      backspace(iunit)
    endif

    read(iunit,err=992,end=992,fmt='(a80)') cline
    if (cline(1:14)=='solartimegrib=') then
      if(iverb>3) print*,'inisoftdef: processing spec: Solar time grib' 
      read(cline,err=992,end=992,fmt=*) ckey,sta(idx)%solartimegrib
      if (sta(idx)%solartimegrib=='yes') sta(idx)%solartimegrib='y'
      if (sta(idx)%solartimegrib=='no') sta(idx)%solartimegrib='n'
    else
      backspace(iunit)
    endif

    read(iunit,err=992,end=992,fmt='(a80)') cline
    if (cline(1:10)=='orbitstat=') then
      if(iverb>3) print*,'inisoftdef: processing spec: orbital statistics' 
      read(cline,err=992,end=992,fmt=*) ckey,sta(idx)%orbitstat
      if (sta(idx)%orbitstat=='yes') sta(idx)%orbitstat='y'
      if (sta(idx)%orbitstat=='no') sta(idx)%orbitstat='n'
    else
      backspace(iunit)
    endif

    read(iunit,err=992,end=992,fmt='(a80)') cline
    if (cline(1:6)=='alarm=') then
      if(iverb>3) print*,'inisoftdef: processing spec: alarm input switch' 
      read(cline,err=992,end=992,fmt=*) ckey,sta(idx)%alarm
      if (sta(idx)%alarm=='yes') sta(idx)%alarm='y'
      if (sta(idx)%alarm=='no') sta(idx)%alarm='n'
    else
      backspace(iunit)
    endif

    read(iunit,err=992,end=992,fmt='(a80)') cline
    if (cline(1:8)=='locgrib=') then
      if(iverb>3) print*,'inisoftdef: processing spec: loc sites input switch' 
      read(cline,err=992,end=992,fmt=*) ckey,sta(idx)%locgrib
      if (sta(idx)%locgrib=='yes') sta(idx)%locgrib='y'
      if (sta(idx)%locgrib=='no') sta(idx)%locgrib='n'
    else
      backspace(iunit)
    endif
  enddo

  if (sta(idx)%orbitstat=='y' .and. sta(idx)%fovgrib=='y') then
     print*, 'orbitstat is on, the production of scan dependend gridded gribs deactivated'
     sta(idx)%fovgrib='n'
  endif

! For the alarm system, low resolution gridded statistics are used to derive max and min of selected diagnostics
 if (sta(idx)%alarm == 'y') sta(idx)%lowresgrib='y'
endif

if (iverb>3) print*,'inisoftdef: processing spec: areaNSEW'
read(iunit,err=992,end=992,fmt='(a80)') cline
read(cline,err=992,end=992,fmt=*) ckey
if (ckey/='areaNSEW=') call abor1('inisoft:bad areaNSEW spec')
call countlist(cline,inb)
inb=inb-1
sta(idx)%vmin=-abs(rindef)  ! default layer bounds
sta(idx)%vmax=+abs(rindef)
if (inb<4) then   ! area specified by string
  if (inb==1) then    ! no layer
    read(cline,err=992,end=992,fmt=*) ckey,carea
  else                ! area string and layer
    read(cline,err=992,end=992,fmt=*) ckey,carea,sta(idx)%vmin,sta(idx)%vmax
  endif
  ! for statkind=8, area is always equal to GLOBE
  if (sta(idx)%kind==8) carea='GLOBE'
  ! Try to match area name with areaname table
  call matcharea(carea,sta(idx)%north,sta(idx)%south, &
                     sta(idx)%east,sta(idx)%west,lfound)
  if (.not.lfound) call abor1('inisoftdef: unknown area name')
  sta(idx)%areatag=carea
  if ((trim(carea)=='InRSmask' .or. trim(carea)=='OutRSmask') .and. .not.lrsmaskfile)  & 
  call abor1('inisoftdef: areas InRSmask/OutRSmask require radiosonde_mask file')
  if (trim(carea)=='InRSmask') then
    sta(idx)%areanumber=1
  elseif (trim(carea)=='OutRSmask') then
    sta(idx)%areanumber=2
  else
    sta(idx)%areanumber=0
  endif
else  ! area specified by numerical N/S/E/W after the key
  sta(idx)%areatag='??? '
  if (inb==4) then   ! no layer
    read(cline,err=993,end=993,fmt=*) ckey, &
      sta(idx)%north,sta(idx)%south,sta(idx)%east,sta(idx)%west
   elseif (inb==6) then    ! NSEW and layer
    read(cline,err=993,end=993,fmt=*) ckey, &
      sta(idx)%north,sta(idx)%south,sta(idx)%east,sta(idx)%west, &
      sta(idx)%vmin,sta(idx)%vmax
   else
     call abor1('Error inisoftdef: extra items on area spec line')
   endif
endif

if (sta(idx)%kind == 8) then

 sta(idx)%gridtyp='REGULAR'
 sta(idx)%resol=1.
 sta(idx)%zhlat=2.5
 sta(idx)%zhlon=120.

 read(iunit,err=992,end=992,fmt='(a80)') cline
 do while (cline(1:1)=='#') 
   read(iunit,err=992,end=992,fmt=*) cline
 enddo
 if (cline(1:5)=='grid=') then  

   if(iverb>3) print*,'inisoftdef: processing spec: grid types' 
   call countlist(cline,inb)
   if ( inb == 3 ) then 
     read(cline,err=992,end=992,fmt=*) ckey,cgrid,zzz
   elseif ( inb == 4 ) then
     print*,'inisoftdef: low resolution grid not completely defined. Default values will be used' 
     read(cline,err=992,end=992,fmt=*) ckey,cgrid,zzz
   elseif ( inb == 5 ) then
     read(cline,err=992,end=992,fmt=*) ckey,cgrid,zzz,sta(idx)%zhlon,sta(idx)%zhlat
   endif

   if (trim(cgrid) /= 'REGULAR' .and. trim(cgrid) /= 'REGGAUSSIAN'  &
            .and. trim(cgrid) /= 'REDGAUSSIAN') then
      call abor1('inisoft:bad grid type spec')
   endif

   if (trim(cgrid) == 'REGULAR' .and. (zzz < 0.1 .or. zzz > 60.)) then
      call abor1('inisoft:bad regular grid resolution spec')
   endif

   if (trim(cgrid) == 'REGGAUSSIAN' .or. trim(cgrid) == 'REDGAUSSIAN') then
      select case (int(zzz))
      case(31,47,63,95,127,159,215,255,319,399,511,639,799)
           if(iverb>3) print*,'inisoftdef: choosed grid resolution is T',int(zzz) 
      case default
         call abor1('inisoft:bad gaussian grid resolution spec')
      end select
   endif

   sta(idx)%gridtyp=TRIM(cgrid)
   sta(idx)%resol=zzz
 else 
   backspace(iunit)
 endif

 if ( sta(idx)%locgrib=='y' ) then
   sta(idx)%nbrlocareas=0
   read(iunit,err=992,end=992,fmt='(a180)') cline
   read(cline,err=992,end=992,fmt=*) ckey
   if (ckey=='locareas=') then
     call countlist(cline,inb)
     sta(idx)%nbrlocareas=inb-1
     allocate(sta(idx)%locareas(sta(idx)%nbrlocareas))   ! list of areas
     allocate(sta(idx)%locareasnorth(sta(idx)%nbrlocareas))   ! list of areas
     allocate(sta(idx)%locareassouth(sta(idx)%nbrlocareas))   ! list of areas
     allocate(sta(idx)%locareaseast(sta(idx)%nbrlocareas))   ! list of areas
     allocate(sta(idx)%locareaswest(sta(idx)%nbrlocareas))   ! list of areas
     read(cline,err=992,end=992,fmt=*) ckey, &
     (sta(idx)%locareas(jk),jk=1,sta(idx)%nbrlocareas)
     do jk=1, sta(idx)%nbrlocareas
        call matcharea(sta(idx)%locareas(jk),sta(idx)%locareasnorth(jk),sta(idx)%locareassouth(jk), &
                    sta(idx)%locareaseast(jk),sta(idx)%locareaswest(jk),lfound)
        if ( sta(idx)%locareaseast(jk) .ge. 180. .and. sta(idx)%locareaswest(jk) .ge. -180 ) then
          sta(idx)%locareaswest(jk)=0.
          sta(idx)%locareaseast(jk)=360.
        else
          if ( sta(idx)%locareaseast(jk) .lt. 0.) sta(idx)%locareaseast(jk)=sta(idx)%locareaseast(jk)+360.
          if ( sta(idx)%locareaseast(jk) .ge. 360.) sta(idx)%locareaseast(jk)=0.
          if ( sta(idx)%locareaswest(jk) .lt. 0.) sta(idx)%locareaswest(jk)=sta(idx)%locareaswest(jk)+360.
          if ( sta(idx)%locareaswest(jk) .ge. 360.) sta(idx)%locareaswest(jk)=0.
        endif
        if (.not.lfound) call abor1('inisoftdef: unknown loc area name')
     enddo

     sta(idx)%zloclat=2.
     sta(idx)%zloclon=2.
   else
     print*,'inisoftdef: locgrib=y. locareas should be defined'
     call abor1('Error inisoftdef: locareas not provided')
   endif
 endif
else
 read(iunit,err=992,end=992,fmt='(a180)') cline
 read(cline,err=992,end=992,fmt=*) ckey
 if (ckey/='locareas=') backspace(iunit)
endif

read(iunit,err=992,end=992,fmt=*) ckey
do while (ckey(1:1)=='#')
  read(iunit,err=992,end=992,fmt=*) ckey
enddo
backspace(iunit)
if (ckey=='surfaces=') then
   if (iverb>3) print*,'inisoftdef: processing spec: surfaces'
   read(iunit,err=992,end=992,fmt='(a80)') cline
   call countlist(cline,inb)
   sta(idx)%nbsurf=inb-1
   if ( sta(idx)%nbsurf .gt. maxsurf ) then
     call abor1('Error inisoftdef: Number of surface types greater than maxsurf')
   endif
   if ( sta(idx)%nbsurf<1) &
     call abor1('Error inisoftdef: impossible number of surfaces')
   allocate( sta(idx)%surfs(sta(idx)%nbsurf) )
   sta(idx)%surfs(:)=4   ! If only a subset specified, default reset to 4 (all surface types)
   read(cline,err=992,end=992,fmt=*) ckey,(sta(idx)%surfs(jk),jk=1,sta(idx)%nbsurf)
   sta(idx)%surf_idx_all=-1
   do jk=1,sta(idx)%nbsurf
     if ( sta(idx)%surfs(jk)<1 .or. sta(idx)%surfs(jk)>4 ) &
       call abor1('Error inisoftdef: impossible value for surface type')
     if ( sta(idx)%surfs(jk) == 4 ) sta(idx)%surf_idx_all=jk
   enddo
else
   sta(idx)%nbsurf=1  ! secure default
   allocate( sta(idx)%surfs(sta(idx)%nbsurf) )
   sta(idx)%surfs(1)=4  ! The default is all surface types
   sta(idx)%surf_idx_all=1
endif


! Time slots definition
itwindow=window_length_4d

read(iunit,err=992,end=992,fmt='(a30)') cline
do while (cline(1:1)=='#') 
  read(iunit,err=992,end=992,fmt=*) cline
enddo
if (cline(1:6)=='tslot=') then  

  if(iverb>3) print*,'inisoftdef: processing spec: time slot' 
  read(cline,err=992,end=992,fmt=*) ckey,zzz
 
  if (zzz .gt. itwindow) call abor1('inisoft:bad time slot (higher than DCDA assimilation window!!!)')
  if (mod(itwindow,int(zzz)) .ne. 0) call abor1('inisoft:bad time slot (mod(itwindow,tslot) != 0')
  sta(idx)%tslot=int(zzz) 
  sta(idx)%nbr_tslot=itwindow/int(zzz)
else
  sta(idx)%tslot=period_4d
  sta(idx)%nbr_tslot=int(itwindow/period_4d)
  backspace(iunit)
endif



! allocate and define time steps for gridded statistics
allocate(sta(idx)%times(sta(idx)%nbr_tslot))
iyear =idatecycle/1000000
imon  =mod(idatecycle/10000,100)
iday  =mod(idatecycle/100,100)
ihour =mod(idatecycle,100)
imin  =0
do istep=1, sta(idx)%nbr_tslot
  if (lminute) then
    iminincr=-1*(window_offset_4d)+(istep-1)*sta(idx)%tslot
  else
    iminincr=-1*(window_offset_4d*60)+(istep-1)*sta(idx)%tslot*60
  endif
  call minincr(iyear,imon,iday,ihour,imin,iminincr,&
       inyear,inmon,inday,inhour,inmin,iret)
  if(iret /= 0) then
    write(6,*) iyear,imon,iday,ihour,iminincr,&
     &inyear,inmon,inday,inhour,iret
    call abor1('error in hourincr')
  endif
  sta(idx)%times(istep)=inyear*1000000+inmon*10000+inday*100+inhour
  sta(idx)%times(istep)=sta(idx)%times(istep)*100+inmin
enddo


! timeslots to process (default is 999)
read(iunit,err=992,end=992,fmt='(a30)') cline
do while (cline(1:1)=='#') 
  read(iunit,err=992,end=992,fmt=*) cline
enddo
if (cline(1:9)=='timeslot=') then  

  if(iverb>3) print*,'inisoftdef: processing spec: timeslot to process' 
  read(cline,err=992,end=992,fmt=*) ckey,zzz
  sta(idx)%timeslot=int(zzz) 
else
  backspace(iunit)
  sta(idx)%timeslot=999 
endif


if (iverb>3) print*,'inisoftdef: processing spec: types'
read(iunit,err=992,end=992,fmt='(a80)') cline

! The nbtypparitm spec is obsolete, but we still accept (and ignore) it.

if (cline(1:12)=='nbtypparitm=') then   ! ignore and proceed
  read(iunit,err=992,end=992,fmt='(a80)') cline
endif

! Process code types. If the code types are not provided here, the 
! program will not abort till confirmation that the reportypes are 
! not specified
llbufr=(cobsformat=='BUFR')

read(cline,err=992,end=992,fmt=*) ckey
if (ckey == 'types=') then
 call countlist(cline,inb)
 iauxnbtyp=inb-1
 if ( (iauxnbtyp<1).or.(iauxnbtyp>100) ) &
  call abor1('Error inisoftdef: impossible nb types')
 iauxcodetype(:)=-999
 read(cline,err=992,end=992,fmt=*) ckey, &
  (iauxcodetype(jk),jk=1,iauxnbtyp)

 if (size(isubtypcode,dim=2).ge.2) then
  idimmin=minval(isubtypcode(:,2))
  idimmax=maxval(isubtypcode(:,2))
  if (allocated(iodb2bufrtyp)) deallocate(iodb2bufrtyp)
  allocate (iodb2bufrtyp(idimmin:idimmax))
  iodb2bufrtyp(:)=-999
  do jl2=1,size(isubtypcode,dim=1)
    iodb2bufrtyp(isubtypcode(jl2,2))=isubtypcode(jl2,1) 
  enddo
 endif

 if (.not.llbufr .and. .not.lodbstat .and. .not.lplot) then ! bufr -> odb
  if (iverb>3) print*,'inisoftdef: types redefined from bufr to odb'

! Not trivial because there may be more than one ODB code type for one BUFR code type
! If lwrbufrtypes=.t. the BUFR subtypes are required for the write out of txt-files and
!  the ODB subtypes are required for the cracking of ODB input data files

   iauxodbcodetype(:)=-999
   sta(idx)%nbbufrtyp=iauxnbtyp
   allocate( sta(idx)%bufrtyp(sta(idx)%nbbufrtyp) )   ! BUFR style list of types
   sta(idx)%bufrtyp(1:sta(idx)%nbbufrtyp)=iauxcodetype(1:sta(idx)%nbbufrtyp)
   iodbnbtyp=0
   do jl1=1,sta(idx)%nbbufrtyp
     do jl2=1,size(isubtypcode,dim=1)
       if (sta(idx)%bufrtyp(jl1) .eq. isubtypcode(jl2,1)) then
         iodbnbtyp=iodbnbtyp+1
         iauxodbcodetype(iodbnbtyp)=isubtypcode(jl2,2)
         sta(idx)%typnam=csubtyptyp(jl2)
       endif
     enddo
   enddo


   sta(idx)%nbtyp=iodbnbtyp
   allocate( sta(idx)%typ(sta(idx)%nbtyp) )   ! list of types ODB style
   sta(idx)%typ(1:sta(idx)%nbtyp)=iauxodbcodetype(1:sta(idx)%nbtyp)
   if (sta(idx)%bufrtyp(1)==999) then
     sta(idx)%typ(1)=999   ! take into account all code types
     sta(idx)%typnam='all'
   endif
 else
   if (iverb>3) print*,'inisoftdef: use types defined '
   sta(idx)%nbtyp=iauxnbtyp
   allocate( sta(idx)%typ(sta(idx)%nbtyp) )   ! list of types BUFR style
   sta(idx)%typ(1:sta(idx)%nbtyp)=iauxcodetype(1:sta(idx)%nbtyp)
   sta(idx)%nbbufrtyp=iauxnbtyp
   allocate( sta(idx)%bufrtyp(sta(idx)%nbtyp) )   ! BUFR style list of types
   if (.not.lodbstat) then ! format BUFR
     sta(idx)%bufrtyp(1:sta(idx)%nbbufrtyp)=iauxcodetype(1:sta(idx)%nbtyp)
   else ! format ODB
     sta(idx)%bufrtyp=-999
     do jl1=1,sta(idx)%nbtyp
       do jl2=1,size(isubtypcode,dim=1)
         if (sta(idx)%typ(jl1) .eq. isubtypcode(jl2,2)) then
           sta(idx)%bufrtyp(jl1)=isubtypcode(jl2,1)
         endif
       enddo
     enddo
   endif
 endif
 lltypes=.true.
else
 ! The program will abort later if reportypes are not defined
 ! If reportypes are used, the types are then extracted
 ! from the definition list in bufrodbcodes.cfg
 lltypes=.false.
 backspace(iunit)
endif

if (iverb>3) print*,'inisoftdef: processing spec: params'
read(iunit,err=992,end=992,fmt='(a80)') cline
read(cline,err=992,end=992,fmt=*) ckey
if (ckey/='params=') call abor1('inisoft:bad params spec')
call countlist(cline,inb)
sta(idx)%nbpar=inb-1
if ( (sta(idx)%nbpar<1).or.(sta(idx)%nbpar>100) ) &
  call abor1('Error inisoftdef: impossible nb params')
allocate( sta(idx)%par(sta(idx)%nbpar) )   ! list of parameters
read(cline,err=992,end=992,fmt=*) ckey, &
  (sta(idx)%par(jk),jk=1,sta(idx)%nbpar)

if (.not.llbufr .and. .not.lodbstat .and. .not.lplot) then ! brfr -> odb
  if (iverb>3) print*,'inisoftdef: params redefined from bufr to odb'
  allocate( sta(idx)%bufrpar(sta(idx)%nbpar) )   ! BUFR style list of parameters
  sta(idx)%bufrpar(1:sta(idx)%nbpar)=sta(idx)%par(1:sta(idx)%nbpar)
  do jl1=1,sta(idx)%nbpar
    iodbpartype=-99
    do jl2=1,size(iparcode,dim=1)
      if (sta(idx)%par(jl1) .eq. iparcode(jl2,1)) then
        iodbpartype=iparcode(jl2,2)
        sta(idx)%varnam(jl1)=cpartag(jl2)
        exit
      endif
    enddo
    ! Dirty solution: In BUFR scatterometer winds have the usual U and V
    !  identifiers 11192 and 11193, but in ODB scatterometer winds have
    !  their own codetypes 124 and 125 (and not the usual 41 and 42).
    !  This is handled by the code here.
    if (lltypes) then
      if (any(sta(idx)%typ(1)==(/122,139,300,301,302/))) then
        if(sta(idx)%par(jl1)==11192) iodbpartype=125 ! zonal ambiguous wind (m/s)
        if(sta(idx)%par(jl1)==11193) iodbpartype=124 ! meridional ambiguous wind (m/s)
      endif

    ! SATEM require special attention
    ! SATEM geopotential height is varno=57 in ODB, not 1
      if (iodbpartype==1 .and. sta(idx)%typ(1)==86) iodbpartype=57
      if (iodbpartype==1 .and. sta(idx)%typ(1)==86) print*, 'iodbpartype=57'
    endif

    sta(idx)%par(jl1)=iodbpartype
  enddo
else
  if (iverb>3) print*,'inisoftdef: use params defined '
  allocate( sta(idx)%bufrpar(sta(idx)%nbpar) )   ! BUFR style list of types
  if (.not.lodbstat) then ! format BUFR
    sta(idx)%bufrpar(1:sta(idx)%nbpar)=sta(idx)%par(1:sta(idx)%nbpar)
  else ! format ODB
    sta(idx)%bufrpar=-999
    do jl1=1,sta(idx)%nbpar
      do jl2=1,size(iparcode,dim=1)
        if (sta(idx)%par(jl1) .eq. iparcode(jl2,2)) then
          sta(idx)%bufrpar(jl1)=iparcode(jl2,1)
        endif
      enddo
    enddo
  endif
endif

if (iverb>3) print*,'inisoftdef: processing spec: items'
read(iunit,err=992,end=992,fmt='(a80)') cline
read(cline,err=992,end=992,fmt=*) ckey
if (ckey/='items=') call abor1('inisoft:bad items spec')
call countlist(cline,inb)

allocate(items_in(inb-1))          ! list of specified items
allocate(items_ok(inb-1))          ! list of specified items

read(cline,err=992,end=992,fmt=*) ckey, &
  (items_in(jk),jk=1,inb-1)

!Remove non-defined items (not for gridded statistics)
sta(idx)%nbitm=1
do jk=1, inb-1
  if (ifbkloc(items_in(jk)) /= nindef) then
    items_ok(sta(idx)%nbitm)=items_in(jk)
    sta(idx)%nbitm=sta(idx)%nbitm+1
  endif
enddo
sta(idx)%nbitm=sta(idx)%nbitm-1
!in case all items are not valid keep the first one to avoid failure
if (sta(idx)%nbitm==0) then
 sta(idx)%nbitm=1
 items_ok(sta(idx)%nbitm)=items_in(1)
endif


allocate(sta(idx)%itm(sta(idx)%nbitm))     ! list of accepted items
sta(idx)%itm(1:sta(idx)%nbitm)=items_ok(1:sta(idx)%nbitm)
deallocate(items_in,items_ok)

if ( (sta(idx)%nbitm<1).or.(sta(idx)%nbitm>100) ) &
  call abor1('Error inisoftdef: impossible nb items')
allocate(sta(idx)%itm2loc(sta(idx)%nbitm))
sta(idx)%itm2loc(:)=nindef
if (lupdstat) then
  do jk=1,sta(idx)%nbitm
    if ( sta(idx)%itm(jk) < 1 ) then
      WRITE(*,*) jk, sta(idx)%itm(jk), ifbkloc(sta(idx)%itm(jk))
      print*,'inisoftdef: read itemlist=',(sta(idx)%itm(jj),jj=1,sta(idx)%nbitm)
      print*,'inisoftdef: item indices is not recognised '
      call abor1('Error inisoftdef: impossible item list')
    endif
  enddo
endif

if (iverb>3) print*,'inisoftdef: processing spec: instrument/reportype'
! The user has the choice to use the obstat instrument codes or reportypes
! Only one option is accepted
read(iunit,err=992,end=992,fmt='(a128)') cline
read(cline,err=992,end=992,fmt=*) ckey
if (ckey/='instrument=' .and. ckey/='reportype=') call abor1('inisoft:bad instrument/reportype spec')
call countlist(cline,inb)
sta(idx)%nbins=inb-1
if ( (sta(idx)%nbins<1).or.(sta(idx)%nbins>100) ) &
  call abor1('Error inisoftdef: impossible number of instruments/reportypes')
allocate( sta(idx)%instrum(sta(idx)%nbins) )   ! allocate list of instruments
allocate( sta(idx)%reportype(sta(idx)%nbins) ) ! allocate list of report types
sta(idx)%reportype(:)=-1                       ! by default, the stat block reportype is not defined
sta(idx)%instrum(:)=-1                         ! at this stage, the stat block instrument is not defined
if (ckey == 'instrument=') then
  read(cline,err=992,end=992,fmt=*) ckey, &
    (sta(idx)%instrum(jk),jk=1,sta(idx)%nbins)
  if(sta(idx)%instrum(1)==888 .and. sta(idx)%kind==8) then
    call abor1('Error inisoftdef: instrument number 888 is not allowed with gridded statistics production mode')
  endif
  !In case the ODB doesn't contain the satellite or sensor ID, the reportype is used to map 
  !obstat instruments with ODB observations
  !the resportype is build from the list defined in bufrodbcodes.cfg
  !for AMVs, GPSRO and ozone, a composite reportype is built by adding info about computation method, 
  !occultation orientation and ozone product type
  if (.not.lmerge .and. .not.lplot) then
   sta(idx)%satellite=999
   sta(idx)%sensor=999
   if (allocated(iireporttype) .and. ireporttype /= nindef) then
    do jj=1, sta(idx)%nbins
     if (sta(idx)%instrum(jj) /= 999) then
       sta(idx)%satellite=sta(idx)%instrum(jj)
       sta(idx)%sensor=sta(idx)%instrum(jj)
       call defsensor(idx,sta(idx)%satellite,sta(idx)%sensor,sta(idx)%typ(1))
       if ((sta(idx)%typ(1)==88 .or. sta(idx)%typ(1)==89 .or. sta(idx)%typ(1)==90) .and. sta(idx)%sensor/=999) then
         iins=sta(idx)%sensor
       elseif ( sta(idx)%typ(1)== 250 ) then
         iins=sta(idx)%instrum(jj)-(sta(idx)%satellite*10000+sta(idx)%sensor*10) 
       elseif ( sta(idx)%typ(1)== 206 ) then
         iins=sta(idx)%instrum(jj)-(sta(idx)%satellite*1000000+sta(idx)%sensor*1000)
       else
         iins=0
       endif
       ii=0
       loopreport1:do jk=1, size(iireporttype)
        lfound=.false.
        if ( any(sta(idx)%typ(1)==(/88,89,90/)) .and. &
         reporttype_codetype(jk) == 90 .and.              & ! For AMVs, the sensor is based on the computation
         reporttype_satid(jk) == sta(idx)%satellite ) then  ! method rather than the satellite instrument ID
          lfound=.true.
        elseif (sta(idx)%satellite==sta(idx)%sensor .and. (sta(idx)%typ(1)==210 .or. sta(idx)%typ(1)==215)) then
          if (reporttype_satid(jk) == sta(idx)%satellite .and. reporttype_sensor(jk)==sta(idx)%sensor) &
           lfound=.true.
        elseif (  sta(idx)%typ(1) == reporttype_codetype(jk) .and. reporttype_satid(jk) == sta(idx)%satellite .and. &
           (reporttype_sensor(jk)==sta(idx)%sensor .or. reporttype_satid(jk) == sta(idx)%sensor)) then
          lfound=.true.
        endif
        if (any(int(sta(idx)%reportype/10000)==iireporttype(jk)) .and. sta(idx)%reportype(jj)/=-1) lfound=.false.
        if (lfound) then
         ii=ii+1
         ! in case more reportypes are maching the instrument composite number
         ! It's highly recommended to use the reportype number instead of the instrument composite number
         if (ii .gt. 1) then   
           allocate(idummy(sta(idx)%nbins))
           idummy=sta(idx)%reportype
           deallocate(sta(idx)%reportype)
           sta(idx)%nbins=sta(idx)%nbins+1
           allocate(sta(idx)%reportype(sta(idx)%nbins))
           sta(idx)%reportype(1:sta(idx)%nbins-1)=idummy
           deallocate(idummy)

           !Enlarge sta(idx)%instrum as well to ensure consistency during the obs processing
           allocate(idummy(sta(idx)%nbins-1))
           idummy=sta(idx)%instrum
           deallocate(sta(idx)%instrum)
           allocate(sta(idx)%instrum(sta(idx)%nbins))
           sta(idx)%instrum(1:sta(idx)%nbins-1)=idummy
           deallocate(idummy)
           sta(idx)%instrum(sta(idx)%nbins)=sta(idx)%instrum(jj)
           sta(idx)%reportype(sta(idx)%nbins)=iireporttype(jk)*10000+iins
         else
           sta(idx)%reportype(jj)=iireporttype(jk)*10000+iins
         endif
        endif
        sta(idx)%obsgrp=reporttype_group(jk)
       enddo loopreport1
       ! for AMVs, GPSRO and ozone, build a composite reportype by adding info about computation method, 
       ! occultation orientation and ozone product type
       ! for other data types, we multiply the report type by 10000
     else
        sta(idx)%reportype(jj)=999    ! All present report types (associated with the specified code types)
     endif
    enddo
   endif
  endif
   if(sta(idx)%instrum(1)==888) sta(idx)%iswild=.true.
  ! check if code types have been provided. Abort otherwise 
  if (.not.lltypes) call abor1('inisoft:no types spec')
else  ! Reportypes are provided instead of instruments
  if ( ireporttype == nindef ) then
    print *, 'The report type is not accepted in the stat.ref !'
    print *, 'Reason : reportype info not available in the SQL request'
    call abor1('Error inisoftdef: reportype not accepted')
  endif
  read(cline,err=992,end=992,fmt=*) ckey, &
    (sta(idx)%reportype(jk),jk=1,sta(idx)%nbins)
  if (.not.allocated(iireporttype)) call abor1('Error inisoftdef: reportype definition list &
    & not present in bufrodbcodes.cfg')
  if (.not.lltypes) then                   !code types were not defined. define them here
   sta(idx)%nbtyp=sta(idx)%nbins           !These codes are needed for some decisions making during
   sta(idx)%nbbufrtyp=sta(idx)%nbins       !The processing of data. They are also optionnaly needed
   allocate( sta(idx)%typ(sta(idx)%nbtyp) )!to write out the stat.ref    
   allocate( sta(idx)%bufrtyp(sta(idx)%nbbufrtyp))
  endif
  do jj=1, sta(idx)%nbins
   loopreport2:do jk=1, size(iireporttype)
    iins=int(sta(idx)%reportype(jj)/10000)
    if (iins == iireporttype(jk) ) then
      sta(idx)%satellite=reporttype_satid(jk)
      sta(idx)%sensor=reporttype_sensor(jk)
      sta(idx)%obsgrp=reporttype_group(jk)
      if (.not.lltypes) then
        sta(idx)%typ(jj)=reporttype_codetype(jk)
        sta(idx)%typnam=reporttype_codename(jk)
        sta(idx)%bufrtyp(jj)=reporttype_bufrtyp(jk)
      endif
      exit loopreport2
    endif
   enddo loopreport2
  enddo
  if (.not.lltypes .and. .not.llbufr .and. .not.lodbstat .and. .not.lplot) then ! brfr -> odb
    do jl1=1,sta(idx)%nbpar
     ! Dirty solution: In BUFR scatterometer winds have the usual U and V
     !  identifiers 11192 and 11193, but in ODB scatterometer winds have
     !  their own codetypes 124 and 125 (and not the usual 41 and 42).
     !  This is handled by the code here.
     if (any(sta(idx)%typ(1)==(/122,139,300,301,302/))) then
      if(sta(idx)%par(jl1)==11192) iodbpartype=125 ! zonal ambiguous wind (m/s)
      if(sta(idx)%par(jl1)==11193) iodbpartype=124 ! meridional ambiguous wind (m/s)
     endif
     ! SATEM require special attention
     ! SATEM geopotential height is varno=57 in ODB, not 1
     if (sta(idx)%par(jl1)==1 .and. sta(idx)%typ(1)==86) iodbpartype=57

     sta(idx)%par(jl1)=iodbpartype
    enddo
  endif
endif
! Check that the instrument and reportype keywords are not present together in the stat block
read(iunit,err=992,end=992,fmt='(a128)') cline
read(cline,err=992,end=992,fmt=*) ckey
backspace(iunit)
if (ckey=='instrument=' .or. ckey=='reportype=') call abor1('inisoft:instrument and reportype should not be used both')

llairs=(sta(idx)%instrum(1) == 78411 .or. sta(idx)%reportype(1) == 120010000 ) 

! instrument grouping
sta(idx)%iswild=.false.
read(iunit,err=992,end=992,fmt=*) ckey
backspace(iunit)
if (ckey=='wildcard=') then
  read(iunit,err=992,end=992,fmt='(a80)') cline
  read(cline,err=992,end=992,fmt=*) ckey,cwild
  if (trim(cwild) =='yes' .or. trim(cwild) =='y') then
     sta(idx)%iswild=.true.
  elseif (trim(cwild) =='no' .or. trim(cwild) =='n') then
     sta(idx)%iswild=.false.
  else
     call abor1('Error inisoftdef: wrong value of wildcard')
  endif
endif

if (iverb>3) print*,'inisoftdef: processing optional spec: datastream'
sta(idx)%nbstreams=0
read(iunit,err=992,end=992,fmt=*) ckey
backspace(iunit)
if (ckey=='datastream=') then
  read(iunit,err=992,end=992,fmt='(a128)') cline
  read(cline,err=992,end=992,fmt=*) ckey
  call countlist(cline,inb)
  sta(idx)%nbstreams=inb-1
  if ( (sta(idx)%nbstreams<1).or.(sta(idx)%nbstreams>100) ) &
    call abor1('Error inisoftdef: impossible number of streams')
  allocate( sta(idx)%streams(sta(idx)%nbstreams) )   ! list of streams
  read(cline,err=992,end=992,fmt=*) ckey, &
    (sta(idx)%streams(jk),jk=1,sta(idx)%nbstreams)
endif

if (sta(idx)%satellite == 999 .and. sta(idx)%kind == 8 .and. sta(idx)%instrum(1) /= -1 ) then
! satellite and sensor were not defined. Define them here
! These numbers are used for gridded statistics files naming
  sta(idx)%satellite=sta(idx)%instrum(1) 
  sta(idx)%sensor=sta(idx)%instrum(1) 
  call defsensor(idx,sta(idx)%satellite,sta(idx)%sensor,sta(idx)%typ(1))
endif
if (sta(idx)%instrum(1) /= 999 .and. sta(idx)%kind == 8) then
  if (sta(idx)%iswild .and. sta(idx)%nbins .gt. 1) sta(idx)%satellite=999
endif


if (iverb>3) print*,'inisoftdef: processing spec: flagfilter'
read(iunit,err=992,end=992,fmt='(a120)') cline
read(cline,err=992,end=992,fmt=*) ckey
if (ckey/='flagfilter=') call abor1('inisoft:bad flagfilter spec')
call countlist(cline,inb)
sta(idx)%nbflag=inb-1
if ( (sta(idx)%nbflag<1).or.(sta(idx)%nbflag>15) ) &
  call abor1('Error inisoftdef: impossible nb flags')
if ((sta(idx)%nbflag<1) .and. (sta(idx)%kind.ne.8)) &
  write(*,*) "Only the first flag will be taken into account"
allocate( sta(idx)%flagsel(sta(idx)%nbflag) )   ! list of items
read(cline,err=992,end=992,fmt=*) ckey, &
  (sta(idx)%flagsel(jk),jk=1,sta(idx)%nbflag)
! For the alarm system, Active flag is mandatory (Active data are checked)
if (sta(idx)%alarm == 'y' .and. .not.any(sta(idx)%flagsel==1)) then
  allocate(idummy(sta(idx)%nbflag))
  idummy=sta(idx)%flagsel
  deallocate(sta(idx)%flagsel)
  sta(idx)%nbflag=sta(idx)%nbflag+1
  allocate( sta(idx)%flagsel(sta(idx)%nbflag))
  sta(idx)%flagsel(1:sta(idx)%nbflag-1)=idummy(1:sta(idx)%nbflag-1)
  sta(idx)%flagsel(sta(idx)%nbflag)=1 
  deallocate(idummy)
endif


! Optional part 

! Quality indicator limits for SATOB QI1 and QI3 (values in range 0-100%)

! Defaults cover the whole 0-100% range
sta(idx)%qi1limits(1)=0.    
sta(idx)%qi1limits(2)=100.
read(iunit,err=992,end=992,fmt=*) ckey
backspace(iunit)
if (ckey=='qi1limits=') then
  read(iunit,err=992,end=992,fmt=*) ckey, (sta(idx)%qi1limits(jk),jk=1,2)
  if (lupdstat) then
    do jk=1,2
      if ( sta(idx)%qi1limits(jk) < 0. .or. sta(idx)%qi1limits(jk) > 100. ) then
        print*,'inisoftdef: qi1limits outside 0-100% range',sta(idx)%qi1limits(1:2)
        call abor1('Error inisoftdef: qi1limits outside 0-100 range item list')
      endif
    enddo
  endif
endif
sta(idx)%qi3limits(1)=0.    
sta(idx)%qi3limits(2)=100.
read(iunit,err=992,end=992,fmt=*) ckey
backspace(iunit)
if (ckey=='qi3limits=') then
  read(iunit,err=992,end=992,fmt=*) ckey, (sta(idx)%qi3limits(jk),jk=1,2)
  if (lupdstat) then
    do jk=1,2
      if ( sta(idx)%qi3limits(jk) < 0. .or. sta(idx)%qi3limits(jk) > 100. ) then
        print*,'inisoftdef: qi3limits outside 0-100% range',sta(idx)%qi3limits(1:2)
        call abor1('Error inisoftdef: qi3limits outside 0-100 range item list')
      endif
    enddo
  endif
endif


! Percentage of clear pixels for GEOS radiances (values in range 0-100%)

! Defaults cover the whole 0-100% range
sta(idx)%pclear(1)=0.    
sta(idx)%pclear(2)=100.
read(iunit,err=992,end=992,fmt=*) ckey
backspace(iunit)
if (ckey=='pclear=') then
  read(iunit,err=992,end=992,fmt=*) ckey, (sta(idx)%pclear(jk),jk=1,2)
  if (lupdstat) then
    do jk=1,2
      if ( sta(idx)%pclear(jk) < 0. .or. sta(idx)%pclear(jk) > 100. ) then
        print*,'inisoftdef: pclear outside 0-100% range',sta(idx)%pclear(1:2)
        call abor1('Error inisoftdef: pclear outside 0-100 range item list')
      endif
    enddo
  endif
endif


! Additional kind-specific information

  ! the bin size is optional, except for histogs (2,5,6) which require it.
  ! The bin size is REQUIRED for histogram, time profile and autocovariance.
  ! if specified and meaningful, it must be non=zero.

sta(idx)%sizebin=0.  ! secure default
read(iunit,err=992,end=992,fmt=*) ckey
backspace(iunit)
if (ckey=='sizebin=') then
  if (iverb>3) print*,'inisoftdef: processing spec: sizebin'
  read(iunit,err=992,end=992,fmt=*) ckey,sta(idx)%sizebin
  if (ckey/='sizebin=') call abor1('inisoft:bad sizebin spec')
  if ((sta(idx)%kind==1).or.(sta(idx)%kind==2).or.(sta(idx)%kind==5).or. &
     (sta(idx)%kind==6)) then
    if ((sta(idx)%sizebin<ztiny).or.(sta(idx)%sizebin>1.e9)) then
      print*,'inisoftdef: read histogram sizebin=',sta(idx)%sizebin
      call abor1('Error inisoftdef: sizebin does not look reasonable')
    endif
  endif 
endif
if (((sta(idx)%kind==2).or.(sta(idx)%kind==5).or.(sta(idx)%kind==6)).and. &
 (sta(idx)%sizebin==0.)) call abor1('Error inisoftdef: sizebin>0 is required.')

   ! The reference value is always optional.

sta(idx)%refval=0.      ! secure default
read(iunit,err=992,end=992,fmt=*) ckey
backspace(iunit)
if (ckey=='refval=') then
  if (iverb>3) print*,'inisoftdef: processing spec: refval'
  read(iunit,err=992,end=992,fmt=*) ckey,sta(idx)%refval
  if ((sta(idx)%refval<-1.e15).or.(sta(idx)%sizebin>1.e15)) then
    print*,'inisoftdef: read refval=',sta(idx)%refval
    call abor1('Error inisoftdef: histog refval does not look reasonable')
  endif
endif

  ! the bin number is optional. If specified it must be >0.

select case(sta(idx)%kind)  ! default binning for each stats:
  case(1)
    sta(idx)%nbbin=0        ! rmsplot:use standard pressure binning
  case(2)
    sta(idx)%nbbin=40       ! histogram:40 bins
  case(5)
    sta(idx)%nbbin=6        ! timeprofile:6 1-hour bins
  case(6)
    sta(idx)%nbbin=10       ! autocovariance:10 distance bins
  case default
    sta(idx)%nbbin=0        ! secure default
end select


read(iunit,err=992,end=992,fmt=*) ckey
do while (ckey(1:1)=='#') 
   read(iunit,err=992,end=992,fmt=*) ckey
enddo
backspace(iunit)
if (ckey=='nbbin=') then
  if (iverb>3) print*,'inisoftdef: processing spec: nbbin'
  read(iunit,err=992,end=992,fmt=*) ckey,sta(idx)%nbbin
  if ((sta(idx)%kind==1).or.(sta(idx)%kind==2).or.(sta(idx)%kind==5).or. &
     (sta(idx)%kind==6)) then
    if ((sta(idx)%nbbin<1).or.(sta(idx)%nbbin>10000)) then
      print*,'inisoftdef: read number of bins=',sta(idx)%nbbin
      call abor1('Error inisoftdef: number of bins does not look reasonable')
    endif
  endif
endif

if ( sta(idx)%nbbin .ge. 1 .and. sta(idx)%sizebin .eq. 0 ) then
 sta(idx)%llpress=.false.
!      read layers top pressure
 llprest=.false.
 llpresb=.false.
 read(iunit,err=992,end=992,fmt=*) ckey
 do while (ckey(1:1)=='#') 
    read(iunit,err=992,end=992,fmt=*) ckey
 enddo
 backspace(iunit)
 if (ckey=='pres_t=') then
   if (iverb>3) print*,'inisoftdef: processing spec: pres_t'
   read(iunit,err=992,end=992,fmt='(a240)') cline
   call countlist(cline,inb)
   inb=inb-1
   if ( sta(idx)%nbbin /=  inb ) then
     call abor1('Error inisoftdef: number of layers does not look consistent') 
   endif
   allocate(sta(idx)%pres_t(inb))    
   read(cline,err=992,end=992,fmt=*) ckey,(sta(idx)%pres_t(jk),jk=1,inb)
   llprest=.true.
 endif

!      read layers bottom pressure
 read(iunit,err=992,end=992,fmt=*) ckey
 do while (ckey(1:1)=='#') 
    read(iunit,err=992,end=992,fmt=*) ckey
 enddo
 backspace(iunit)
 if (ckey=='pres_b=') then
   if (iverb>3) print*,'inisoftdef: processing spec: pres_b'
   read(iunit,err=992,end=992,fmt='(a240)') cline
   call countlist(cline,inb)
   inb=inb-1
   if ( sta(idx)%nbbin /=  inb ) then
     call abor1('Error inisoftdef: number of layers does not look consistent') 
   endif
   allocate(sta(idx)%pres_b(inb) )    
   read(cline,err=992,end=992,fmt=*) ckey,(sta(idx)%pres_b(jk),jk=1,inb)
   llpresb=.true.
 endif
 if (llprest) then
    if (.not.llpresb ) call abor1('Error inisoftdef: bottom pressures have to be defined')
 endif
 if (llpresb) then
    if (.not.llprest ) call abor1('Error inisoftdef: top pressures have to be defined')
 endif
 if (llpresb .and. llprest) sta(idx)%llpress=.true.
else
 sta(idx)%llpress=.false.
endif

sta(idx)%nbchannels=0  ! secure default
allocate(sta(idx)%channel(sta(idx)%nbbin) )   ! Default to use all channels
sta(idx)%channel(:)=.true.

read(iunit,err=992,end=992,fmt=*) ckey
backspace(iunit)
if (ckey=='channels=') then
  if (iverb>3) print*,'inisoftdef: processing spec: channels'
  read(iunit,err=992,end=992,fmt='(a280)') cline
  call countlist(cline,inb)
  sta(idx)%nbchannels=inb-1
  if ( sta(idx)%nbchannels<1 .or. sta(idx)%nbchannels>sta(idx)%nbbin ) &
    call abor1('Error inisoftdef: impossible number of channels')
  allocate(sta(idx)%channels(sta(idx)%nbchannels) )   ! list of channels
  if (sta(idx)%kind==8) sta(idx)%nbbin=sta(idx)%nbchannels
  allocate(ichannel(sta(idx)%nbchannels))      ! local compact list of channels
  sta(idx)%channel(:)=.false.
  read(cline,err=992,end=992,fmt=*) ckey,(ichannel(jk),jk=1,sta(idx)%nbchannels)
  do jk=1,sta(idx)%nbchannels
    if ( ichannel(jk)<1) &
      call abor1('Error inisoftdef: impossible value for channel')
    sta(idx)%channels(jk)=ichannel(jk)
    sta(idx)%channel(jk)=.true.
  enddo
  deallocate( ichannel )
else
  allocate(sta(idx)%channels(sta(idx)%nbchannels) )   ! secure (0)  cf inisoftinstr.F90  list of channels
endif

! In ODB Satem are assigned a pressure, in BUFR just a channel
! This affects the vertical binning
if (.not.llbufr.and.sta(idx)%typ(1)==65) sta(idx)%nbbin=0

  ! coorditem is optional. If specified, nbbin/=0 and sizebin>0 are required.
  
sta(idx)%coorditem=0
read(iunit,err=992,end=992,fmt=*) ckey
backspace(iunit)
if (ckey=='coorditem=') then
  if (iverb>3) print*,'inisoftdef: processing spec: coorditem'
  read(iunit,err=992,end=992,fmt=*) ckey,sta(idx)%coorditem
  if (lupdstat.and.((sta(idx)%coorditem<1).or.(ifbkloc(sta(idx)%coorditem) == nindef))) then
    print*,'inisoftdef: read coordinate item=',sta(idx)%coorditem
    print*,'inisoftdef: item indices is not recognised '
    call abor1('Error inisoftdef: impossible choice of coordinate item')
  endif
  if ((sta(idx)%coorditem>0).and.(sta(idx)%nbbin==0)) &
    call abor1('Error inisoftdef: you need a nonzero nbbin to use coorditem.')
  if ((sta(idx)%coorditem>0).and.(sta(idx)%sizebin==0.)) &
    call abor1('Error inisoftdef: you need a nonzero sizebin to use coorditem.')
endif


loffset(idx)=0.  ! secure default
if (sta(idx)%vmin>sta(idx)%vmax) call abor1('Error inisoftdef:impossible layer')
if (sta(idx)%vmin /= -abs(rindef)) then
  if (llairs) then
    loffset(idx)=maxval(mairsindex(:nint(sta(idx)%vmin)))-1   ! offset wrt 1st channel
  elseif (sta(idx)%typ(1)==206) then 
    ! For ozone we write layer number, not pressure value
    ilayer_t=0   ! default
    satpidloop_t: do jj=1,isatpnbids
      if (iins==isatpinstrid(jj) .and. &
         nint(sta(idx)%vmin) >= satplower(jj) .and. nint(sta(idx)%vmin) < satpupper(jj) .and. &
         (isatpparam(jj)==sta(idx)%nbpar .or. isatpparam(jj)==99999)) then
        ilayer_t=isatpbin(jj)
        exit satpidloop_t
      endif
    enddo satpidloop_t
    loffset(idx)=ilayer_t-1
  else
    loffset(idx)=nint(sta(idx)%vmin)-1  ! offset wrt 1st channel
  endif
endif


sta(idx)%sizebin2=0.  ! secure default
read(iunit,err=992,end=992,fmt=*) ckey
backspace(iunit)
if (ckey=='sizebin2=') then
  if (iverb>3) print*,'inisoftdef: processing spec: sizebin2'
  read(iunit,err=992,end=992,fmt=*) ckey,sta(idx)%sizebin2
  if (ckey/='sizebin2=') call abor1('inisoft:bad sizebin2 spec')
  if (sta(idx)%kind==1) then
    if ((sta(idx)%sizebin2<ztiny).or.(sta(idx)%sizebin2>1.e9)) then
      print*,'inisoftdef: read sizebin2=',sta(idx)%sizebin2
      call abor1('Error inisoftdef: sizebin2 does not look reasonable')
    endif
  endif 
endif


sta(idx)%refval2=0.      ! secure default
read(iunit,err=992,end=992,fmt=*) ckey
backspace(iunit)
if (ckey=='refval2=') then
  if (iverb>3) print*,'inisoftdef: processing spec: refval2'
  read(iunit,err=992,end=992,fmt=*) ckey,sta(idx)%refval2
  if ((sta(idx)%refval2<-1.e15).or.(sta(idx)%sizebin2>1.e15)) then
    print*,'inisoftdef: read refval2=',sta(idx)%refval2
    call abor1('Error inisoftdef: refval2 does not look reasonable')
  endif
endif

sta(idx)%nbbin2=0      ! secure default
read(iunit,err=992,end=992,fmt=*) ckey
backspace(iunit)
if (ckey=='nbbin2=') then
  if (iverb>3) print*,'inisoftdef: processing spec: nbbin2'
  read(iunit,err=992,end=992,fmt=*) ckey,sta(idx)%nbbin2
  if (sta(idx)%kind==1) then
    if ((sta(idx)%nbbin2<1).or.(sta(idx)%nbbin2>10000)) then
      print*,'inisoftdef: read number of bins2=',sta(idx)%nbbin2
      call abor1('Error inisoftdef: number of bins2 does not look reasonable')
    endif
  endif
endif

  ! coorditem2 is optional. If specified, nbbin2/=0 and sizebin2>0 are required.
  
sta(idx)%coorditem2=0
read(iunit,err=992,end=992,fmt=*) ckey
backspace(iunit)
if (ckey=='coorditem2=') then
  if (iverb>3) print*,'inisoftdef: processing spec: coorditem2'
  read(iunit,err=992,end=992,fmt=*) ckey,sta(idx)%coorditem2
  if (sta(idx)%coorditem2<1) then
    print*,'inisoftdef: read coordinate item 2=',sta(idx)%coorditem2
    print*,'inisoftdef: item indices is not recognised '
    call abor1('Error inisoftdef: impossible choice of coordinate item 2')
  endif
  if ((sta(idx)%coorditem2>0).and.(sta(idx)%nbbin2==0)) &
    call abor1('Error inisoftdef: you need a nonzero nbbin2 to use coorditem2.')
  if ((sta(idx)%coorditem2>0).and.(sta(idx)%sizebin2==0.)) &
    call abor1('Error inisoftdef: you need a nonzero sizebin2 to use coorditem2.')
endif

sta(idx)%sizebin3=0.  ! secure default
read(iunit,err=992,end=992,fmt=*) ckey
backspace(iunit)
if (ckey=='sizebin3=') then
  if (iverb>3) print*,'inisoftdef: processing spec: sizebin3'
  read(iunit,err=992,end=992,fmt=*) ckey,sta(idx)%sizebin3
  if (ckey/='sizebin3=') call abor1('inisoft:bad sizebin3 spec')
  if (sta(idx)%kind==1) then
    if ((sta(idx)%sizebin3<ztiny).or.(sta(idx)%sizebin3>1.e9)) then
      print*,'inisoftdef: read sizebin3=',sta(idx)%sizebin3
      call abor1('Error inisoftdef: sizebin3 does not look reasonable')
    endif
  endif 
endif


sta(idx)%refval3=0.      ! secure default
read(iunit,err=992,end=992,fmt=*) ckey
backspace(iunit)
if (ckey=='refval3=') then
  if (iverb>3) print*,'inisoftdef: processing spec: refval3'
  read(iunit,err=992,end=992,fmt=*) ckey,sta(idx)%refval3
  if ((sta(idx)%refval3<-1.e15).or.(sta(idx)%sizebin3>1.e15)) then
    print*,'inisoftdef: read refval3=',sta(idx)%refval3
    call abor1('Error inisoftdef: refval3 does not look reasonable')
  endif
endif

sta(idx)%nbbin3=0      ! secure default
read(iunit,err=992,end=992,fmt=*) ckey
backspace(iunit)
if (ckey=='nbbin3=') then
  if (iverb>3) print*,'inisoftdef: processing spec: nbbin3'
  read(iunit,err=992,end=992,fmt=*) ckey,sta(idx)%nbbin3
  if (sta(idx)%kind==1) then
    if ((sta(idx)%nbbin3<1).or.(sta(idx)%nbbin3>10000)) then
      print*,'inisoftdef: read number of bins3=',sta(idx)%nbbin3
      call abor1('Error inisoftdef: number of bins3 does not look reasonable')
    endif
    if (sta(idx)%vmin /= -abs(rindef)) then
      if (llairs) then
        sta(idx)%nbbin3=minval(mairsindex(nint(sta(idx)%vmax):),mairsindex(nint(sta(idx)%vmax):)>0) - &
             loffset(idx)
      elseif (sta(idx)%typ(1)==206) then 
        ilayer_b=0   ! default
        satpidloop_b: do jj=1,isatpnbids
          if (iins==isatpinstrid(jj) .and. &
             nint(sta(idx)%vmax) >= satplower(jj) .and. nint(sta(idx)%vmax) < satpupper(jj) .and. &
             (isatpparam(jj)==sta(idx)%nbpar .or. isatpparam(jj)==99999)) then
            ilayer_b=isatpbin(jj)
            exit satpidloop_b
          endif
        enddo satpidloop_b
        sta(idx)%nbbin3=ilayer_b-ilayer_t+1
      else
        sta(idx)%nbbin3=nint(sta(idx)%vmax)-nint(sta(idx)%vmin)+1
      endif
    endif 
  endif
endif

  ! coorditem3 is optional. If specified, nbbin3/=0 and sizebin3>0 are required.
  
sta(idx)%coorditem3=0
read(iunit,err=992,end=992,fmt=*) ckey
backspace(iunit)
if (ckey=='coorditem3=') then
  if (iverb>3) print*,'inisoftdef: processing spec: coorditem3'
  read(iunit,err=992,end=992,fmt=*) ckey,sta(idx)%coorditem3
  if ((sta(idx)%coorditem3<0).or.(ifbkloc(sta(idx)%coorditem3) == nindef)) then
    print*,'inisoftdef: read coordinate item 3=',sta(idx)%coorditem3
    print*,'inisoftdef: item indices is not recognised '
    call abor1('Error inisoftdef: impossible choice of coordinate item 3')
  endif
  if ((sta(idx)%coorditem3>0).and.(sta(idx)%nbbin3==0)) &
    call abor1('Error inisoftdef: you need a nonzero nbbin3 to use coorditem3.')
  if ((sta(idx)%coorditem3>0).and.(sta(idx)%sizebin3==0.)) &
    call abor1('Error inisoftdef: you need a nonzero sizebin2 to use coorditem3.')
endif

sta(idx)%lowerrange=rindef
sta(idx)%upperrange=rindef
sta(idx)%obsrange=.false.
read(iunit,err=992,end=992,fmt=*) ckey
backspace(iunit)
if (ckey=='obsrange=') then
  if (iverb>3) print*,'inisoftdef: processing spec: obsrange'
  read(iunit,err=992,end=992,fmt=*) ckey,sta(idx)%lowerrange,sta(idx)%upperrange
  sta(idx)%obsrange=.true.
endif

sta(idx)%odswrite='n'  ! secure default
read(iunit,err=992,end=992,fmt=*) ckey
backspace(iunit)
if (ckey=='odswrite=') then
  if (iverb>3) print*,'inisoftdef: processing spec: odswrite'
  read(iunit,err=992,end=992,fmt=*) ckey,sta(idx)%odswrite
  if ( .not.(sta(idx)%odswrite=='y'.or.sta(idx)%odswrite=='n'.or. &
             sta(idx)%odswrite=='o') ) then
    print*,'inisoftdef: read odswrite=',sta(idx)%odswrite
    print*,'inisoftdef: it should be either y or n.'
    call abor1('Error inisoftdef: unrecognized odswrite')
  endif
endif

if (sta(idx)%kind == 8) then


  sta(idx)%scatwrite='n'  ! secure default
  read(iunit,err=992,end=992,fmt=*) ckey
  backspace(iunit)
  if (ckey=='scatwrite=') then
    if (iverb>3) print*,'inisoftdef: processing spec: scatwrite'
    read(iunit,err=992,end=992,fmt=*) ckey,sta(idx)%scatwrite
    if ( .not.(sta(idx)%scatwrite=='y'.or.sta(idx)%scatwrite=='n'.or. &
             sta(idx)%scatwrite=='o') ) then
      print*,'inisoftdef: read scatwrite=',sta(idx)%scatwrite
      print*,'inisoftdef: it should be either y or n.'
      call abor1('Error inisoftdef: unrecognized scatwrite')
    endif

    if ( sta(idx)%scatwrite=='y' ) then
      sta(idx)%nbscateritems=0
      if (iverb>3) print*,'inisoftdef: processing spec: scatitems'
      read(iunit,err=992,end=992,fmt='(a180)') cline
      read(cline,err=992,end=992,fmt=*) ckey
      if (trim(ckey)/='scatitems=') call abor1('inisoft:bad scatitems spec')
      call countlist(cline,inb)
      sta(idx)%nbscateritems=(inb-1)/2
      if ( (sta(idx)%nbscateritems<1 .or. modulo(inb-1,2) .ne. 0 )) &
      call abor1('Error inisoftdef: impossible nb of scatter items')
      allocate(sta(idx)%scatitemx(sta(idx)%nbscateritems))   ! list of items
      allocate(sta(idx)%scatitemy(sta(idx)%nbscateritems))   ! list of items
      nullify(sta(idx)%scat_bin_x)
      nullify(sta(idx)%scat_bin_y)
      read(cline,err=992,end=992,fmt=*) ckey, &
      (sta(idx)%scatitemy(jk),sta(idx)%scatitemx(jk),jk=1,sta(idx)%nbscateritems)
      if ( sta(idx)%typ(1) /= 206 ) then
       do jk=1, sta(idx)%nbscateritems
         if (sta(idx)%scatitemy(jk) == 34 .or. sta(idx)%scatitemx(jk) == 34) then
           call abor1('Error inisoftdef:scatter item solar elevation is not compatible with this data type')
         endif
       enddo
      endif 
      if (sta(idx)%typ(1) /= 88 .and. sta(idx)%typ(1) /= 89 .and. sta(idx)%typ(1) /= 90) then
         do jk=1, sta(idx)%nbscateritems
           if (sta(idx)%scatitemy(jk) == 46 .or. sta(idx)%scatitemx(jk) == 46) then
             call abor1('Error inisoftdef:Scatter item QI1 is not compatible with this data type')
           endif
         enddo
      endif 
      sta(idx)%nbscatareas=0
      read(iunit,err=992,end=992,fmt='(a120)') cline
      read(cline,err=992,end=992,fmt=*) ckey
      if (ckey=='scatareas=') then
        call countlist(cline,inb)
        sta(idx)%nbscatareas=inb-1
        allocate(sta(idx)%scatareas(sta(idx)%nbscatareas))   ! list of areas
        allocate(sta(idx)%scatnorth(sta(idx)%nbscatareas))   ! list of areas
        allocate(sta(idx)%scatsouth(sta(idx)%nbscatareas))   ! list of areas
        allocate(sta(idx)%scateast(sta(idx)%nbscatareas))   ! list of areas
        allocate(sta(idx)%scatwest(sta(idx)%nbscatareas))   ! list of areas
        read(cline,err=992,end=992,fmt=*) ckey, &
        (sta(idx)%scatareas(jk),jk=1,sta(idx)%nbscatareas)
        do jk=1, sta(idx)%nbscatareas
           call matcharea(sta(idx)%scatareas(jk),sta(idx)%scatnorth(jk),sta(idx)%scatsouth(jk), &
                       sta(idx)%scateast(jk),sta(idx)%scatwest(jk),lfound)
           if ( sta(idx)%scateast(jk) .ge. 180. .and. sta(idx)%scatwest(jk) .ge. -180 ) then
             sta(idx)%scatwest(jk)=0.
             sta(idx)%scateast(jk)=360.
           else
             if ( sta(idx)%scateast(jk) .lt. 0.) sta(idx)%scateast(jk)=sta(idx)%scateast(jk)+360.
             if ( sta(idx)%scateast(jk) .ge. 360.) sta(idx)%scateast(jk)=0.
             if ( sta(idx)%scatwest(jk) .lt. 0.) sta(idx)%scatwest(jk)=sta(idx)%scatwest(jk)+360.
             if ( sta(idx)%scatwest(jk) .ge. 360.) sta(idx)%scatwest(jk)=0.
           endif
           if (.not.lfound) call abor1('inisoftdef: unknown scat area name')
        enddo
      else
        sta(idx)%nbscatareas=1
        allocate(sta(idx)%scatareas(sta(idx)%nbscatareas)) 
        sta(idx)%scatareas(1)='GLOBE'
        backspace(iunit)
      endif
    endif
  endif

endif

sta(idx)%verifyrs='n'  ! secure default
read(iunit,err=992,end=992,fmt=*) ckey
backspace(iunit)
if (ckey=='verifyRS=') then
  if (iverb>3) print*,'inisoftdef: processing spec: verifyRS'
  read(iunit,err=992,end=992,fmt=*) ckey,sta(idx)%verifyrs
  if ( .not.(sta(idx)%verifyrs=='y'.or.sta(idx)%verifyrs=='n') ) then
    print*,'inisoftdef: read verifyRS=',sta(idx)%verifyrs
    print*,'inisoftdef: it should be either y or n.'
    call abor1('Error inisoftdef: unrecognized verifyRS')
  endif
endif

if (sta(idx)%odswrite=='y'.or.sta(idx)%odswrite=='o') then
  !
  ! Statref area and flagfilter replaced by ODS namelist variables.
  ! Areatag is set to unknown.
  !
  if (odsnorth > -999. ) then 
    sta(idx)%north=odsnorth
    sta(idx)%south=odssouth
    sta(idx)%east=odseast
    sta(idx)%west=odswest
    sta(idx)%areatag='??? '
  endif
  if (odsflagfilter > 0)  sta(idx)%flagsel=odsflagfilter
endif

if ( (sta(idx)%north<-90.).or.(sta(idx)%north>90.).or. &
     (sta(idx)%south<-90.).or.(sta(idx)%south>90.).or. &
     (sta(idx)%east<-180.).or.(sta(idx)%east>180.).or. &
     (sta(idx)%west<-180.).or.(sta(idx)%west>180.).or. &
     (sta(idx)%north<=sta(idx)%south) ) then
       print*,'inisoftdef: read NSEW area=', &
         sta(idx)%north,sta(idx)%south,sta(idx)%east,sta(idx)%west
       print*,'inisoftdef: NSEW should be -90<=S<N<=90, -180<=W<E<=180'
       call abor1('Error inisoftdef: impossible domain definition')
endif

if (sta(idx)%kind /= 8) then 
  if ( ANY(sta(idx)%flagsel(:) < 1) ) then
    print*,'inisoftdef: read flagfilter=',sta(idx)%flagsel(:)
    print*,'inisoftdef: it should be higher than 1 (1=active,2=all,..).'
    call abor1('Error inisoftdef: unrecognized flagfilter')
  endif
endif


! Wind vectors are processed :
!   as speeds if param=(U,V) or (U10m,V10m)
!   as direction if param=(U,U) or (U10m,U10m)
!   as vectors if param=(V,U) or (V10m,U10m)

sta(idx)%ispeed=.false.
sta(idx)%idirec=.false.
sta(idx)%isvect=.false.
sta(idx)%irhum=.false.
if ((sta(idx)%nbpar==2)) then
  if (llbufr) then
    if     ( ((sta(idx)%par(1)==11003).and.(sta(idx)%par(2)==11004)).or. &
             ((sta(idx)%par(1)==11192).and.(sta(idx)%par(2)==11193)) ) then
      sta(idx)%ispeed=.true.
    elseif ( ((sta(idx)%par(1)==11003).and.(sta(idx)%par(2)==11003)).or. &
             ((sta(idx)%par(1)==11192).and.(sta(idx)%par(2)==11192)) ) then
      sta(idx)%idirec=.true.
    elseif ( ((sta(idx)%par(1)==11004).and.(sta(idx)%par(2)==11003)).or. &
             ((sta(idx)%par(1)==11193).and.(sta(idx)%par(2)==11192)) ) then
      sta(idx)%isvect=.true.
    elseif ( ((sta(idx)%par(1)==12001).and.(sta(idx)%par(2)==13001)).or. &
             ((sta(idx)%par(1)==13001).and.(sta(idx)%par(2)==12001)) ) then
      sta(idx)%irhum=.true.
    endif
  else
    if     ( ((sta(idx)%par(1)==    3).and.(sta(idx)%par(2)==    4)).or. &
             ((sta(idx)%par(1)==   41).and.(sta(idx)%par(2)==   42)).or. &
             ((sta(idx)%par(1)==  125).and.(sta(idx)%par(2)==  124)) ) then
      sta(idx)%ispeed=.true.
    elseif ( ((sta(idx)%par(1)==    3).and.(sta(idx)%par(2)==    3)).or. &
             ((sta(idx)%par(1)==   41).and.(sta(idx)%par(2)==   41)).or. &
             ((sta(idx)%par(1)==  125).and.(sta(idx)%par(2)==  125)) ) then
      sta(idx)%idirec=.true.
    elseif ( ((sta(idx)%par(1)==    4).and.(sta(idx)%par(2)==    3)).or. &
             ((sta(idx)%par(1)==   42).and.(sta(idx)%par(2)==   41)).or. &
             ((sta(idx)%par(1)==  124).and.(sta(idx)%par(2)==  125)) ) then
      sta(idx)%isvect=.true.
    elseif ( ((sta(idx)%par(1)==2).and.(sta(idx)%par(2)==7)).or. &
             ((sta(idx)%par(1)==7).and.(sta(idx)%par(2)==2)) ) then
      sta(idx)%irhum=.true.
    endif
  endif
endif

! For the alarm system, certain diagnostics are mandatory (they are added here in case they were not requested)
if (sta(idx)%alarm == 'y') then
 if (sta(idx)%typ(1)==250) then
   if (.not.any(sta(idx)%itm==35)) then
     allocate(idummy(sta(idx)%nbitm))
     idummy=sta(idx)%itm
     deallocate(sta(idx)%itm)
     sta(idx)%nbitm=sta(idx)%nbitm+1
     allocate(sta(idx)%itm(sta(idx)%nbitm))
     sta(idx)%itm(1:sta(idx)%nbitm-1)=idummy(1:sta(idx)%nbitm-1)
     sta(idx)%itm(sta(idx)%nbitm)=35 
     deallocate(idummy)
   endif
 elseif (any(sta(idx)%typ(1)==(/88,89,88,90/))) then
   if (.not.any(sta(idx)%itm==6)) then
     allocate(idummy(sta(idx)%nbitm))
     idummy=sta(idx)%itm
     deallocate(sta(idx)%itm)
     sta(idx)%nbitm=sta(idx)%nbitm+1
     allocate(sta(idx)%itm(sta(idx)%nbitm))
     sta(idx)%itm(1:sta(idx)%nbitm-1)=idummy(1:sta(idx)%nbitm-1)
     sta(idx)%itm(sta(idx)%nbitm)=6 
     deallocate(idummy)
   endif
   if (.not.any(sta(idx)%itm==9)) then
     allocate(idummy(sta(idx)%nbitm))
     idummy=sta(idx)%itm
     deallocate(sta(idx)%itm)
     sta(idx)%nbitm=sta(idx)%nbitm+1
     allocate(sta(idx)%itm(sta(idx)%nbitm))
     sta(idx)%itm(1:sta(idx)%nbitm-1)=idummy(1:sta(idx)%nbitm-1)
     sta(idx)%itm(sta(idx)%nbitm)=9 
     deallocate(idummy)
   endif
 else
   if (.not.any(sta(idx)%itm==9)) then
     allocate(idummy(sta(idx)%nbitm))
     idummy=sta(idx)%itm
     deallocate(sta(idx)%itm)
     sta(idx)%nbitm=sta(idx)%nbitm+1
     allocate(sta(idx)%itm(sta(idx)%nbitm))
     sta(idx)%itm(1:sta(idx)%nbitm-1)=idummy(1:sta(idx)%nbitm-1)
     sta(idx)%itm(sta(idx)%nbitm)=9 
     deallocate(idummy)
   endif
 endif
endif

return

992 call abor1('inisoftdef:problem when parsing the statdef specifications.')
993 call abor1('inisoftdef:problem when parsing area limit numbers N/S/E/W')
end
 
