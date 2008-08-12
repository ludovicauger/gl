subroutine inisoftdef(idx)

! Parse the STATDEF block of a soft stat spec
! in an already opened file.

! Implicit arguments : contents of module statsoft
!                        are filled and the statdef arrays are allocated.

use globvar
use general
use obsdata
use statsoft
use bufrcodes

implicit none

integer, intent(in) :: idx         ! index of stat structure item to load
character (len=40)  :: ckey        ! string holding input keyword
character (len=60)  :: carea       ! string holding area def
character (len=128) :: cline       ! string holding area def
logical lfound                     ! true if areaname found in table
logical llbufr                     ! true if data is in BUFR format
logical llairs                     ! true if data is NASA-1 (AIRS)
integer jj,jk,inb,jl1,jl2,iodbpartype,iins,ilayer_t, ilayer_b
integer iauxcodetype(100),iauxodbcodetype(100)
integer iauxnbtyp,iodbnbtyp,idimmin,idimmax
integer, allocatable :: ichannel(:)

real zzz

! Load the statdef data into structure 'sta' at position idx.
! The format must be compatible with the wrsoftdef routine.
! It is list-directed input, so the keyword (followed by '=')
! is followed by the value(s), separated by space,comma or slash.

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
  sta(idx)%flagsel=nindef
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
  sta(idx)%nbins=1
  allocate( sta(idx)%typ(1) )
  sta(idx)%typ(1)=nindef
  allocate( sta(idx)%par(1) )
  sta(idx)%par(1)=nindef
  allocate( sta(idx)%instrum(1) )
  sta(idx)%instrum(1)=nindef
  allocate( sta(idx)%itm(1) )
  sta(idx)%itm(1)=nindef
  return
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


if (iverb>3) print*,'inisoftdef: processing spec: types'
read(iunit,err=992,end=992,fmt='(a80)') cline

! The nbtypparitm spec is obsolete, but we still accept (and ignore) it.

if (cline(1:12)=='nbtypparitm=') then   ! ignore and proceed
  read(iunit,err=992,end=992,fmt='(a80)') cline
endif
read(cline,err=992,end=992,fmt=*) ckey
if (ckey/='types=') call abor1('inisoft:bad types spec')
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


llbufr=(cobsformat=='BUFR')
if (.not.llbufr .and. .not.lodbstat) then

! Not trivial because there may be more than one ODB code type for one BUFR code type
! If lwrbufrtypes=.t. the BUFR subtypes are required for the write out of txt-files and
!  the ODB subtypes are required for the cracking of ODB input data files 

  iauxodbcodetype(:)=-999
  if (lwrbufrtypes) then
   sta(idx)%nbbufrtyp=iauxnbtyp
   allocate( sta(idx)%bufrtyp(sta(idx)%nbbufrtyp) )   ! BUFR style list of types
   sta(idx)%bufrtyp(1:sta(idx)%nbbufrtyp)=iauxcodetype(1:sta(idx)%nbbufrtyp)
  endif
  if (iverb>3) print*,'inisoftdef: types redefined from bufr to odb'
  iodbnbtyp=0
  do jl1=1,sta(idx)%nbbufrtyp
    do jl2=1,size(isubtypcode,dim=1)
      if (sta(idx)%bufrtyp(jl1) .eq. isubtypcode(jl2,1)) then
        iodbnbtyp=iodbnbtyp+1
        iauxodbcodetype(iodbnbtyp)=isubtypcode(jl2,2) 
      endif
    enddo
  enddo

  sta(idx)%nbtyp=iodbnbtyp
  allocate( sta(idx)%typ(sta(idx)%nbtyp) )   ! list of types ODB style
  sta(idx)%typ(1:sta(idx)%nbtyp)=iauxodbcodetype(1:sta(idx)%nbtyp)
else
  sta(idx)%nbtyp=iauxnbtyp
  allocate( sta(idx)%typ(sta(idx)%nbtyp) )   ! list of types BUFR style
  sta(idx)%typ(1:sta(idx)%nbtyp)=iauxcodetype(1:sta(idx)%nbtyp)
  if (lwrbufrtypes) then
   sta(idx)%nbbufrtyp=iauxnbtyp
   allocate( sta(idx)%bufrtyp(sta(idx)%nbtyp) )   ! BUFR style list of types
   sta(idx)%bufrtyp(1:sta(idx)%nbbufrtyp)=iauxcodetype(1:sta(idx)%nbtyp)
  endif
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

if (.not.llbufr .and. .not.lodbstat) then
  if (lwrbufrtypes) then
    allocate( sta(idx)%bufrpar(sta(idx)%nbpar) )   ! BUFR style list of parameters
    sta(idx)%bufrpar(1:sta(idx)%nbpar)=sta(idx)%par(1:sta(idx)%nbpar)
  endif
  if (iverb>3) print*,'inisoftdef: params redefined from bufr to odb'
  do jl1=1,sta(idx)%nbpar
    iodbpartype=-99
    do jl2=1,size(iparcode,dim=1)
      if (sta(idx)%par(jl1) .eq. iparcode(jl2,1)) then
        iodbpartype=iparcode(jl2,2)
        exit
      endif
    enddo
    ! Dirty solution: In BUFR scatterometer winds have the usual U and V
    !  identifiers 11192 and 11193, but in ODB scatterometer winds have
    !  their own codetypes 124 and 125 (and not the usual 41 and 42).
    !  This is handled by the code here.
    if (any(sta(idx)%typ(1)==(/122,139,300,301/))) then
      if(sta(idx)%par(jl1)==11192) iodbpartype=125 ! zonal ambiguous wind (m/s)
      if(sta(idx)%par(jl1)==11193) iodbpartype=124 ! meridional ambiguous wind (m/s)
    endif

    ! SATEM require special attention
    ! SATEM geopotential height is varno=57 in ODB, not 1
    if (iodbpartype==1 .and. sta(idx)%typ(1)==86) iodbpartype=57
    if (iodbpartype==1 .and. sta(idx)%typ(1)==86) print*, 'iodbpartype=57'

    sta(idx)%par(jl1)=iodbpartype
  enddo
endif

if (iverb>3) print*,'inisoftdef: processing spec: items'
read(iunit,err=992,end=992,fmt='(a80)') cline
read(cline,err=992,end=992,fmt=*) ckey
if (ckey/='items=') call abor1('inisoft:bad items spec')
call countlist(cline,inb)
sta(idx)%nbitm=inb-1
if ( (sta(idx)%nbitm<1).or.(sta(idx)%nbitm>100) ) &
  call abor1('Error inisoftdef: impossible nb items')
allocate( sta(idx)%itm(sta(idx)%nbitm) )   ! list of items
allocate( sta(idx)%itm2loc(sta(idx)%nbitm))
sta(idx)%itm2loc(:)=nindef
read(cline,err=992,end=992,fmt=*) ckey, &
  (sta(idx)%itm(jk),jk=1,sta(idx)%nbitm)
if (lupdstat) then
  do jk=1,sta(idx)%nbitm
    if ( (sta(idx)%itm(jk) < 1) .or. (ifbkloc(sta(idx)%itm(jk)) == nindef) ) then
      print*,'inisoftdef: read itemlist=',(sta(idx)%itm(jj),jj=1,sta(idx)%nbitm)
      print*,'inisoftdef: item indices is not recognised '
      call abor1('Error inisoftdef: impossible item list')
    endif
  enddo
endif

if (iverb>3) print*,'inisoftdef: processing spec: instrument'
read(iunit,err=992,end=992,fmt='(a128)') cline
read(cline,err=992,end=992,fmt=*) ckey
if (ckey/='instrument=') call abor1('inisoft:bad instrument spec')
call countlist(cline,inb)
sta(idx)%nbins=inb-1
if ( (sta(idx)%nbins<1).or.(sta(idx)%nbins>100) ) &
  call abor1('Error inisoftdef: impossible number of instruments')
allocate( sta(idx)%instrum(sta(idx)%nbins) )   ! list of instruments
read(cline,err=992,end=992,fmt=*) ckey, &
  (sta(idx)%instrum(jk),jk=1,sta(idx)%nbins)
sta(idx)%iswild=.false.
if(sta(idx)%instrum(1)==888.) sta(idx)%iswild=.true.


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


if (iverb>3) print*,'inisoftdef: processing spec: flagfilter'
read(iunit,err=992,end=992,fmt=*) ckey, &
  sta(idx)%flagsel
if (ckey/='flagfilter=') call abor1('inisoft:bad flagfilter spec')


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

sta(idx)%nbchannels=0  ! secure default
allocate( sta(idx)%channel(sta(idx)%nbbin) )   ! Default to use all channels
sta(idx)%channel(:)=.true.

read(iunit,err=992,end=992,fmt=*) ckey
backspace(iunit)
if (ckey=='channels=') then
  if (iverb>3) print*,'inisoftdef: processing spec: channels'
  read(iunit,err=992,end=992,fmt='(a80)') cline
  call countlist(cline,inb)
  sta(idx)%nbchannels=inb-1
  write(6,*) ' idx, sta(idx)%nbchannels ',idx,sta(idx)%nbchannels
  if ( sta(idx)%nbchannels<1 .or. sta(idx)%nbchannels>sta(idx)%nbbin ) &
    call abor1('Error inisoftdef: impossible number of channels')
  allocate( sta(idx)%channel(sta(idx)%nbbin) )   ! list of channels
  sta(idx)%channel(:)=.false.   ! If only a subset specified, default reset to .f.
  allocate( ichannel(sta(idx)%nbchannels) )      ! local compact list of channels
  read(cline,err=992,end=992,fmt=*) ckey,(ichannel(jk),jk=1,sta(idx)%nbchannels)
  do jk=1,sta(idx)%nbchannels
    if ( ichannel(jk)<1 .or. ichannel(jk)>sta(idx)%nbbin ) &
      call abor1('Error inisoftdef: impossible value for channel')
    sta(idx)%channel(ichannel(jk))=.true.
  enddo
  deallocate( ichannel )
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


iins=sta(idx)%instrum(1) ! instrument type
if  (iins==78411) then
  llairs=.true.
else
  llairs=.false.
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
  if ((sta(idx)%coorditem2<1).or.(ifbkloc(sta(idx)%coorditem2) == nindef)) then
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

if ( (sta(idx)%flagsel<1).or.(sta(idx)%flagsel>33) ) then
  print*,'inisoftdef: read flagfilter=',sta(idx)%flagsel
  print*,'inisoftdef: it should be between 1 and 33 (1=active,2=all,..).'
  call abor1('Error inisoftdef: unrecognized flagfilter')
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

return

992 call abor1('inisoftdef:problem when parsing the statdef specifications.')
993 call abor1('inisoftdef:problem when parsing area limit numbers N/S/E/W')
end
 
