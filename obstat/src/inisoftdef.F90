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
character (len=80)  :: cline       ! string holding area def
logical lfound                     ! true if areaname found in table
logical llbufr                     ! true if data is in BUFR format
integer jj,jk,inb,jl1,jl2,iodbpartype,iodbcodetype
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

if ((sta(idx)%kind<1).or.(sta(idx)%kind>7)) then
     print*,'inisoftdef: read statkind=',sta(idx)%kind
     print*,'inisoftdef: it should be between 1 and 7 (1=rmsplot,2=histogram)'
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
  sta(idx)%ispeed=.false.
  sta(idx)%isvect=.false.
  sta(idx)%iswild=.false.
  sta(idx)%irhum=.false.
  sta(idx)%sizebin=rindef
  sta(idx)%refval=rindef
  sta(idx)%nbbin=1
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
if (sta(idx)%vmin>sta(idx)%vmax) call abor1('Error inisoftdef:impossible layer')

if (iverb>3) print*,'inisoftdef: processing spec: types'
read(iunit,err=992,end=992,fmt='(a80)') cline

! The nbtypparitm spec is obsolete, but we still accept (and ignore) it.

if (cline(1:12)=='nbtypparitm=') then   ! ignore and proceed
  read(iunit,err=992,end=992,fmt='(a80)') cline
endif
read(cline,err=992,end=992,fmt=*) ckey
if (ckey/='types=') call abor1('inisoft:bad types spec')
call countlist(cline,inb)
sta(idx)%nbtyp=inb-1
if ( (sta(idx)%nbtyp<1).or.(sta(idx)%nbtyp>100) ) &
  call abor1('Error inisoftdef: impossible nb types')
allocate( sta(idx)%typ(sta(idx)%nbtyp) )   ! list of types
read(cline,err=992,end=992,fmt=*) ckey, &
  (sta(idx)%typ(jk),jk=1,sta(idx)%nbtyp)

llbufr=(cobsformat=='BUFR')
if (.not.llbufr .and. .not.lodbstat) then
  if (lwrbufrtypes) then
   allocate( sta(idx)%bufrtyp(sta(idx)%nbtyp) )   ! BUFR style list of types
   sta(idx)%bufrtyp(1:sta(idx)%nbtyp)=sta(idx)%typ(1:sta(idx)%nbtyp)
  endif
  if (iverb>3) print*,'inisoftdef: types redefined from bufr to odb'
  do jl1=1,sta(idx)%nbtyp
    iodbcodetype=-999
    do jl2=1,size(isubtypcode,dim=1)
      if (sta(idx)%typ(jl1) .eq. isubtypcode(jl2,1)) then
        iodbcodetype=isubtypcode(jl2,2)
        exit
      endif
    enddo
    sta(idx)%typ(jl1)=iodbcodetype
  enddo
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
    if (any(sta(idx)%typ(1)==(/122,300,301/))) then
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
read(cline,err=992,end=992,fmt=*) ckey, &
  (sta(idx)%itm(jk),jk=1,sta(idx)%nbitm)
if ( (maxval(sta(idx)%itm(:))>nbfbk_real+nbfbk_int+nvirtual).or. &
     (minval(sta(idx)%itm(:))<1) ) then
  print*,'inisoftdef: read itemlist=',(sta(idx)%itm(jj),jj=1,sta(idx)%nbitm)
  print*,'inisoftdef: item indices should be between 1 and ',nbfbk_real+nbfbk_int+nvirtual
  call abor1('Error inisoftdef: impossible item list')
endif

if (iverb>3) print*,'inisoftdef: processing spec: instrument'
read(iunit,err=992,end=992,fmt='(a80)') cline
read(cline,err=992,end=992,fmt=*) ckey
if (ckey/='instrument=') call abor1('inisoft:bad instrument spec')
call countlist(cline,inb)
sta(idx)%nbins=inb-1
if ( (sta(idx)%nbins<1).or.(sta(idx)%nbins>100) ) &
  call abor1('Error inisoftdef: impossible nb instruments')
allocate( sta(idx)%instrum(sta(idx)%nbins) )   ! list of instruments
read(cline,err=992,end=992,fmt=*) ckey, &
  (sta(idx)%instrum(jk),jk=1,sta(idx)%nbins)
sta(idx)%iswild=.false.
if(sta(idx)%instrum(1)==888.) sta(idx)%iswild=.true.


if (iverb>3) print*,'inisoftdef: processing spec: flagfilter'
read(iunit,err=992,end=992,fmt=*) ckey, &
  sta(idx)%flagsel
if (ckey/='flagfilter=') call abor1('inisoft:bad flagfilter spec')
if ( (sta(idx)%flagsel<1).or.(sta(idx)%flagsel>10) ) then
  print*,'inisoftdef: read flagfilter=',sta(idx)%flagsel
  print*,'inisoftdef: it should be between 1 and 10 (1=active,2=all).'
  call abor1('Error inisoftdef: unrecognized flagfilter')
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
  if ((sta(idx)%coorditem<1).or.(sta(idx)%coorditem>nbfbk_real+nbfbk_int+nvirtual)) then
    print*,'inisoftdef: read coordinate item=',sta(idx)%coorditem
    print*,'inisoftdef: item indices should be between 1 and ',nbfbk_real+nbfbk_int+nvirtual
    call abor1('Error inisoftdef: impossible choice of coordinate item')
  endif
  if ((sta(idx)%coorditem>0).and.(sta(idx)%nbbin==0)) &
    call abor1('Error inisoftdef: you need a nonzero nbbin to use coorditem.')
  if ((sta(idx)%coorditem>0).and.(sta(idx)%sizebin==0.)) &
    call abor1('Error inisoftdef: you need a nonzero sizebin to use coorditem.')
endif

! Wind vectors are processed :
!   as speeds if param=(U,V) or (U10m,V10m)
!   as vectors if param=(V,U) or (V10m,U10m)

sta(idx)%ispeed=.false.
sta(idx)%isvect=.false.
sta(idx)%irhum=.false.
if ((sta(idx)%nbpar==2)) then
  if (llbufr) then
    if     ( ((sta(idx)%par(1)==11003).and.(sta(idx)%par(2)==11004)).or. &
             ((sta(idx)%par(1)==11192).and.(sta(idx)%par(2)==11193)) ) then
      sta(idx)%ispeed=.true.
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
 
