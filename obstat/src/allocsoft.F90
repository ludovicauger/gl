subroutine allocsoft(idx,cselect)

!     Allocate soft statistics arrays

!     I have not managed to avoid code duplication: ideally the
!     allocated structure should be a dummy argument. But f90
!     will not accept an allocatable argument. I have tried pointers
!     but the allocation/deallocation does not seem to work. Suggestions
!     are welcome...

use globvar, only : iverb
use statsoft
use bufrcodes
implicit none
character (len=*), intent(in) :: cselect    ! name of variable to allocate
integer, intent(in) :: idx             ! index in structure sta (see statsoft)

integer iseconddim, ithirddim

if (trim(cselect)=='sta') then

  iseconddim=max(1,sta(idx)%nbbin2)
  ithirddim=max(1,sta(idx)%nbbin3)

  ! 1=classic rmsstat: stats and pop for each pressure & item.
  !                  unless nbbin is specified as non-zero.
  if (sta(idx)%kind==1 .or. sta(idx)%kind==8) then
    if (sta(idx)%nbbin==0) then
      allocate(sta(idx)%stat(inpress,iseconddim,ithirddim,sta(idx)%nbitm,nbstat))
      allocate(sta(idx)%pop(inpress,iseconddim,ithirddim,sta(idx)%nbitm))
    else
      allocate(sta(idx)%stat(sta(idx)%nbbin,iseconddim,ithirddim,sta(idx)%nbitm,nbstat))
      allocate(sta(idx)%pop(sta(idx)%nbbin,iseconddim,ithirddim,sta(idx)%nbitm))
    endif
  
  ! 2=classic histogram: stats for each item, pop for each bin & item.
  elseif ((sta(idx)%kind==2)) then
    allocate(sta(idx)%stat(1,1,1,sta(idx)%nbitm,nbstat))
    allocate(sta(idx)%pop(sta(idx)%nbbin,1,1,sta(idx)%nbitm))

  ! 3=usage chart: stats for each item, pop for each counter & item
  elseif (sta(idx)%kind==3) then
    allocate(sta(idx)%stat(2,1,1,sta(idx)%nbitm,nbstat))
    allocate(sta(idx)%pop(nbcntr,1,1,sta(idx)%nbitm))
  
  ! 4/7: no stats, dummy allocation
  elseif ((sta(idx)%kind==4).or.(sta(idx)%kind==7)) then
    allocate(sta(idx)%stat(1,1,1,1,1))
    allocate(sta(idx)%pop(1,1,1,1))

  ! 5/6=timeprofile or autocovariance:
  !     stats and pop for each bin & item.
  elseif ((sta(idx)%kind==5).or.(sta(idx)%kind==6)) then
    allocate(sta(idx)%stat(sta(idx)%nbbin,1,1,sta(idx)%nbitm,nbstat))
    allocate(sta(idx)%pop(sta(idx)%nbbin,1,1,sta(idx)%nbitm))
  
  endif

  if (iverb>2) then
    print*,'inisoft: shape(sta%stat =)',shape(sta(idx)%stat)
    print*,'inisoft: shape(sta%pop  =)',shape(sta(idx)%pop)
  endif

  ! in case of reportype, allocate the reportype
  if (allocated(iireporttype) .and. .not.associated(sta(idx)%reportype)) &
       allocate(sta(idx)%reportype(sta(idx)%nbins))

elseif (cselect=='sta2') then

  iseconddim=max(1,sta2(idx)%nbbin2)
  ithirddim=max(1,sta2(idx)%nbbin3)

  ! 1=classic rmsstat: stats and pop for each pressure & item.
  !                  unless nbbin is specified as non-zero.
  if (sta2(idx)%kind==1 .or. sta2(idx)%kind==8) then
    if (sta2(idx)%nbbin==0) then
      allocate(sta2(idx)%stat(inpress,iseconddim,ithirddim,sta2(idx)%nbitm,nbstat))
      allocate(sta2(idx)%pop(inpress,iseconddim,ithirddim,sta2(idx)%nbitm))
    else
      allocate(sta2(idx)%stat(sta2(idx)%nbbin,iseconddim,ithirddim,sta2(idx)%nbitm,nbstat))
      allocate(sta2(idx)%pop(sta2(idx)%nbbin,iseconddim,ithirddim,sta2(idx)%nbitm))
    endif

  ! 2=classic histogram: stats for each item, pop for each bin & item.
  elseif ((sta2(idx)%kind==2)) then
    allocate(sta2(idx)%stat(1,1,1,sta2(idx)%nbitm,nbstat))
    allocate(sta2(idx)%pop(sta2(idx)%nbbin,1,1,sta2(idx)%nbitm))

  ! 3=usage chart: stats for each item, pop for each counter & item
  elseif (sta2(idx)%kind==3) then
    allocate(sta2(idx)%stat(2,1,1,sta2(idx)%nbitm,nbstat))
    allocate(sta2(idx)%pop(nbcntr,1,1,sta2(idx)%nbitm))

  ! 4/7: no stats, dummy allocation
  elseif ((sta2(idx)%kind==4).or.(sta2(idx)%kind==7)) then
    allocate(sta2(idx)%stat(1,1,1,1,1))
    allocate(sta2(idx)%pop(1,1,1,1))

  ! 5/6=timeprofile or autocovariance:
  !     stats and pop for each bin & item.
  elseif ((sta2(idx)%kind==5).or.(sta2(idx)%kind==6)) then
    allocate(sta2(idx)%stat(sta2(idx)%nbbin,1,1,sta2(idx)%nbitm,nbstat))
    allocate(sta2(idx)%pop(sta2(idx)%nbbin,1,1,sta2(idx)%nbitm))

  endif
  if (iverb>2) then
    print*,'inisoft: shape(sta2%stat =)',shape(sta2(idx)%stat)
    print*,'inisoft: shape(sta2%pop  =)',shape(sta2(idx)%pop)
  endif

  ! in case of reportype, allocate the reportype
  if (allocated(iireporttype) .and. .not.associated(sta2(idx)%reportype)) &
        allocate(sta2(idx)%reportype(sta2(idx)%nbins))

elseif (cselect=='stax') then

  iseconddim=max(1,stax(idx)%nbbin2)
  ithirddim=max(1,stax(idx)%nbbin3)

  ! 1=classic rmsstat: stats and pop for each pressure & item.
  !                  unless nbbin is specified as non-zero.
  if (stax(idx)%kind==1 .or. stax(idx)%kind==8) then
    if (stax(idx)%nbbin==0) then
      allocate(stax(idx)%stat(inpress,iseconddim,ithirddim,stax(idx)%nbitm,nbstat))
      allocate(stax(idx)%pop(inpress,iseconddim,ithirddim,stax(idx)%nbitm))
    else
      allocate(stax(idx)%stat(stax(idx)%nbbin,iseconddim,ithirddim,stax(idx)%nbitm,nbstat))
      allocate(stax(idx)%pop(stax(idx)%nbbin,iseconddim,ithirddim,stax(idx)%nbitm))
    endif

  ! 2=classic histogram: stats for each item, pop for each bin & item.
  elseif ((stax(idx)%kind==2)) then
    allocate(stax(idx)%stat(1,1,1,stax(idx)%nbitm,nbstat))
    allocate(stax(idx)%pop(stax(idx)%nbbin,1,1,stax(idx)%nbitm))

  ! 3=usage chart: stats for each item, pop for each counter & item
  elseif (stax(idx)%kind==3) then
    allocate(stax(idx)%stat(2,1,1,stax(idx)%nbitm,nbstat))
    allocate(stax(idx)%pop(nbcntr,1,1,stax(idx)%nbitm))

  ! 4/7: no stats, dummy allocation
  elseif ((stax(idx)%kind==4).or.(stax(idx)%kind==7)) then
    allocate(stax(idx)%stat(1,1,1,1,1))
    allocate(stax(idx)%pop(1,1,1,1))

  ! 5/6=timeprofile or autocovariance:
  !     stats and pop for each bin & item.
  elseif ((stax(idx)%kind==5).or.(stax(idx)%kind==6)) then
    allocate(stax(idx)%stat(stax(idx)%nbbin,1,1,stax(idx)%nbitm,nbstat))
    allocate(stax(idx)%pop(stax(idx)%nbbin,1,1,stax(idx)%nbitm))

  endif
  if (iverb>2) then
    print*,'allocsoft: shape(stax%stat =)',shape(stax(idx)%stat)
    print*,'allocsoft: shape(stax%pop  =)',shape(stax(idx)%pop)
  endif

  ! in case of reportype, allocate the reportype
  if (allocated(iireporttype) .and. .not.associated(stax(idx)%reportype)) &
     allocate(stax(idx)%reportype(stax(idx)%nbins))

else
  print*,'allocsoft: ERROR, cselect=',cselect
  call abor1('Error in call to allocsoft.')
endif
  
return
end
 
