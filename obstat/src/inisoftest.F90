subroutine inisoftest

    ! initialize soft stat def in an hard-coded way, for testing purposes.

use globvar
use obsdata
use statsoft
implicit none
integer idx
logical llbufr

print*,'inisoftst: initializing hard-coded softstat'

llbufr= (cobsformat=='BUFR')

insdef=1
allocate(sta(insdef))
! def soft stat : rms airep-T omb/oma, N of 20N
idx=1
sta(idx)%kind=1            ! rms plot
sta(idx)%north=90.
sta(idx)%south=20.   ! domain
sta(idx)%east=180.
sta(idx)%west=-180.   ! domain
sta(idx)%vmin=-99999999.
sta(idx)%vmax=+99999999.  ! layer
sta(idx)%nbins=1                            ! number of instruments
  allocate( sta(idx)%instrum(sta(idx)%nbins) )   ! list of instruments
  sta(idx)%par(:)=(/999/)  ! any instrument
sta(idx)%flagsel(1)=1         ! active
sta(idx)%nbtyp=3                            ! number of types
  allocate( sta(idx)%typ(sta(idx)%nbtyp) )   ! list of types
  sta(idx)%typ(:)=(/142,144,145/)
sta(idx)%nbpar=1                            ! number of parameters
  allocate( sta(idx)%par(sta(idx)%nbpar) )   ! list of parameters
  if (llbufr) then
    sta(idx)%par(:)=(/12001/)
  else
    sta(idx)%par(:)=(/2/)
  endif
sta(idx)%nbitm=2                            ! number of items
  allocate( sta(idx)%itm(sta(idx)%nbitm) )   ! list of items
  sta(idx)%itm(:)=(/ifgdp,iandp/)           ! (see module obsdata)
! alloc arrays for soft stat
if (sta(idx)%kind==1) then
  allocate(sta(idx)%stat(inpress,1,1,sta(idx)%nbitm,4)) !stats for each p & item
  allocate(sta(idx)%pop(inpress,1,1,sta(idx)%nbitm))    !pop for each p & item
endif

sta(idx)%stat(:,:,:,:,:)=0.
sta(idx)%pop(:,:,:,:)=0.
sta(idx)%ispeed=.false.
sta(idx)%isvect=.false.

end

