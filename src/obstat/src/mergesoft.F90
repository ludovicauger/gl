subroutine mergesoft(ldmerge)

   ! Try to match soft stats with those in the auxiliary arrays
   ! and merge the statistics. Reset the auxiliary stats to zero.
   ! This is useful to compute stats over long periods.

   ! Modifications
   !   21-Feb-2008   P. Poli   Fix bug: statdefs should be different if they
   !                           contain different items

use globvar
use general
use obsdata
use statsoft
use msgpass
implicit none
logical, intent(in) :: ldmerge    ! .f. does only consistency check & return
integer js,jj,js2,is2,inumextra,jj2
integer, allocatable :: ipointer_extra2(:)
real zzz, zscale
real zmeanscaling
logical, allocatable :: linboth(:)

if (myproc > 1) return
if (insdef==0) return     ! nothing to do if no soft stats
if (insdef2==0) return     ! nothing to do if no auxiliary stats

if (allocated(ipointer_set2)) deallocate (ipointer_set2)
allocate (ipointer_set2(insdef))
if (allocated(linboth)) deallocate (linboth)
allocate (linboth(insdef2))
if (allocated(ipointer_extra2)) deallocate (ipointer_extra2)
allocate (ipointer_extra2(insdef2))

ipointer_set2(:)=-999
linboth(:)=.false.

if (insdef/=insdef2) print*,'mergesoft warning: stat number diff'

! Non-sorting version: scan all soft stats and merge.
!                      search for matching block, skip if not found.
!print*,'mergesoft: insdef,insdef2 ',insdef,insdef2
insdefsuper=insdef+insdef2
sta1_loop: do js=1,insdef

         ! 1. Check consistency of soft stats definitions

  if ((sta(js)%kind==4).or.(sta(js)%kind==7)) cycle sta1_loop

  sta2_loop: do js2=1,insdef2
    if (linboth(js2)) cycle
    if ((sta2(js2)%kind==4).or.(sta2(js2)%kind==7)) cycle sta2_loop

     !!if (ipointer_set2(js)/=-999) cycle sta2_loop
    if (sta(js)%kind/=sta2(js2)%kind) cycle sta2_loop   ! stat kind diff
    if (sta(js)%north/=sta2(js2)%north) cycle sta2_loop ! north lim diff
    if (sta(js)%south/=sta2(js2)%south) cycle sta2_loop ! south lim diff
    if (sta(js)%east/=sta2(js2)%east) cycle sta2_loop   ! mergesoft: east lim diff
    if (sta(js)%west/=sta2(js2)%west) cycle sta2_loop  ! mergesoft: west lim diff
    if (sta(js)%vmin/=sta2(js2)%vmin) cycle sta2_loop  ! mergesoft: vmin lim diff
    if (sta(js)%vmax/=sta2(js2)%vmax) cycle sta2_loop  ! mergesoft: vmax lim diff
    if (sta(js)%flagsel(1)/=sta2(js2)%flagsel(1)) cycle sta2_loop  ! mergesoft: flagsel diff
    if (sta(js)%nbpar/=sta2(js2)%nbpar) cycle sta2_loop  ! mergesoft: nbpar diff
    if (sta(js)%nbins/=sta2(js2)%nbins) cycle sta2_loop  ! mergesoft: nbinstrum diff
    if (sta(js)%nbitm/=sta2(js2)%nbitm) cycle sta2_loop  ! mergesoft: nbitm diff
    if (sta(js)%coorditem/=sta2(js2)%coorditem) &
                                       cycle sta2_loop  ! mergesoft: coorditem diff
    if (sta(js)%ispeed.neqv.sta2(js2)%ispeed) cycle sta2_loop  ! mergesoft: ispeed diff
    if (sta(js)%idirec.neqv.sta2(js2)%idirec) cycle sta2_loop  ! mergesoft: idirec diff
    if (sta(js)%isvect.neqv.sta2(js2)%isvect) cycle sta2_loop  ! mergesoft: isvect diff
    if (sta(js)%irhum.neqv.sta2(js2)%irhum) cycle sta2_loop  ! mergesoft: irhum diff
    ! check types only if the stat block reportype is not defined
    if (sta(js)%instrum(1) /= -1 .and. sta2(js2)%instrum(1) /= -1) then
     if (sta(js)%nbtyp/=sta2(js2)%nbtyp) cycle sta2_loop  ! mergesoft: nbtyp diff
     do jj=1,sta(js)%nbtyp
       if (sta(js)%typ(jj)/=sta2(js2)%typ(jj)) cycle sta2_loop  ! mergesoft: type diff
     enddo
    endif
    do jj=1,sta(js)%nbpar
      if (sta(js)%par(jj)/=sta2(js2)%par(jj)) cycle sta2_loop  ! mergesoft: param diff
    enddo
    do jj=1,sta(js)%nbsurf
      if (sta(js)%surfs(jj)/=sta2(js2)%surfs(jj)) cycle sta2_loop  ! mergesoft: param diff
    enddo
    do jj=1,sta(js)%nbins
      if (sta(js)%reportype(jj) == -1 .and. sta2(js2)%reportype(jj) /= -1) then
        if (sta(js)%instrum(jj)/=sta2(js2)%instrum(jj)) &
                                           cycle sta2_loop  ! mergesoft: instrum diff
      elseif (sta(js)%reportype(jj) /= -1 .and. sta2(js2)%reportype(jj) == -1) then
        if (sta(js)%instrum(jj)/=sta2(js2)%instrum(jj)) &
                                           cycle sta2_loop  ! mergesoft: instrum diff
      elseif (sta(js)%reportype(jj) /= -1 .and. sta2(js2)%reportype(jj) /= -1) then
        if (sta(js)%reportype(jj)/=sta2(js2)%reportype(jj)) &
                                           cycle sta2_loop  ! mergesoft: instrum diff
      else
        if (sta(js)%instrum(jj)/=sta2(js2)%instrum(jj)) &
                                           cycle sta2_loop  ! mergesoft: instrum diff
      endif
    enddo

    do jj2=1,sta2(js2)%nbitm
      do jj=1,sta(js)%nbitm
        if (sta(js)%itm(jj) == sta2(js2)%itm(jj2)) sta(js)%itm2loc(jj)=jj2
      enddo
    enddo
    ! sizebin must be the same for histogram,timeprofile,autocovariances
    if ((sta(js)%kind==2).or.(sta(js)%kind==5).or.(sta(js)%kind==6)) then
      if (sta(js)%sizebin/=sta2(js2)%sizebin) cycle sta2_loop  ! mergesoft:sizebin diff
    endif
    ! refval must be the same for histogram and timeprofile
    if ((sta(js)%kind==2).or.(sta(js)%kind==5)) then
      if (sta(js)%refval/=sta2(js2)%refval) &
                                  cycle sta2_loop  ! mergesoft:refval diff
    endif
    ! nbbin must be the same for histogram, rmsplot (rmsplot default=0)
    !                            timeprofile,autocovariances
    !if ((sta(js)%kind==1).or.(sta(js)%kind==2).or. &
    if ((sta(js)%kind==2).or. &
        (sta(js)%kind==5).or.(sta(js)%kind==6)) then
      if (sta(js)%nbbin/=sta2(js2)%nbbin) cycle sta2_loop  ! mergesoft: nbbin diff
    endif

  ! If this point is reached the soft stats definitions are consistent 
   ipointer_set2(js)=js2
   linboth(js2)=.true.
   insdefsuper=insdefsuper-1
   exit

  enddo sta2_loop
enddo sta1_loop
do js=1,insdef
  is2=ipointer_set2(js)
  if (is2 == -999) then
    print*,'mergesoft: no match found for statdef1 no.',js
  endif
enddo

if (loverlay) then
  ipointer_extra2(:)=-999
  inumextra=0
  do js2=1,insdef2
    if (.not.linboth(js2)) then
      inumextra=inumextra+1
      ipointer_extra2(inumextra)=insdef+inumextra  
    endif
  enddo
endif

if (.not.ldmerge .and. .not.lfilter) return   ! do not actually merge if only checking is needed
                           ! (useful before attempting plot superimposition)

       ! 2. Merge soft stats

do js=1,insdef
  is2=ipointer_set2(js)
  if ( index(sta(js)%comment,'NEWSTATB') .ge. 1 ) then
      ! Reset auxiliary soft stats (for security)
      sta(js)%pop(:,:,:,:)=0
      sta(js)%stat(:,:,:,:,idxmin)=zhuge
      sta(js)%stat(:,:,:,:,idxmax)=-zhuge
      sta(js)%stat(:,:,:,:,idxavg)=0.
      sta(js)%stat(:,:,:,:,idxrms)=0.
  elseif (is2 /= -999) then
    if ((sta(js)%kind==1).or.(sta(js)%kind==2).or.(sta(js)%kind==3).or. &
        (sta(js)%kind==5).or.(sta(js)%kind==6)) then
      sta(js)%stat(:,:,:,:,idxmin)=min(sta(js)%stat(:,:,:,:,idxmin), &
                                   sta2(is2)%stat(:,:,:,:,idxmin))
      sta(js)%stat(:,:,:,:,idxmax)=max(sta(js)%stat(:,:,:,:,idxmax), &
                                   sta2(is2)%stat(:,:,:,:,idxmax))
      if (lrunningmean) then
        zscale=float(nstar)/float(nstar+1)
        ! Multiply by scaling factor, but remember to correct for rounding errors
        ! introduced by integer representation of pop
        where (sta(js)%pop(:,:,:,:)+sta2(is2)%pop(:,:,:,:) /= 0 )
        sta(js)%stat(:,:,:,:,idxavg)= &
            (sta(js)%stat(:,:,:,:,idxavg)+sta2(is2)%stat(:,:,:,:,idxavg))* &
            nint((sta(js)%pop(:,:,:,:)+sta2(is2)%pop(:,:,:,:))*zscale)/ &
            (sta(js)%pop(:,:,:,:)+sta2(is2)%pop(:,:,:,:))
        sta(js)%stat(:,:,:,:,idxrms)= &
            (sta(js)%stat(:,:,:,:,idxrms)+sta2(is2)%stat(:,:,:,:,idxrms))* &
            nint((sta(js)%pop(:,:,:,:)+sta2(is2)%pop(:,:,:,:))*zscale)/ &
            (sta(js)%pop(:,:,:,:)+sta2(is2)%pop(:,:,:,:))
        sta(js)%pop(:,:,:,:)= nint((sta(js)%pop(:,:,:,:)+sta2(is2)%pop(:,:,:,:))*zscale)
        end where
      else
        sta(js)%pop(:,:,:,:)=sta(js)%pop(:,:,:,:)+sta2(is2)%pop(:,:,:,:)
        sta(js)%stat(:,:,:,:,idxavg)=sta(js)%stat(:,:,:,:,idxavg) &
                                  +sta2(is2)%stat(:,:,:,:,idxavg)
        sta(js)%stat(:,:,:,:,idxrms)=sta(js)%stat(:,:,:,:,idxrms) &
                                  +sta2(is2)%stat(:,:,:,:,idxrms)
      endif

      ! Reset auxiliary soft stats (for security)
      sta2(is2)%pop(:,:,:,:)=0
      sta2(is2)%stat(:,:,:,:,idxmin)=zhuge
      sta2(is2)%stat(:,:,:,:,idxmax)=-zhuge
      sta2(is2)%stat(:,:,:,:,idxavg)=0.
      sta2(is2)%stat(:,:,:,:,idxrms)=0.
    else
       print*,'mergesoft: Warning! No match found for statdef no.',js
    endif
  elseif (lfilter) then
      ! Reset auxiliary soft stats (for security)
      sta(js)%pop(:,:,:,:)=0
      sta(js)%stat(:,:,:,:,idxmin)=zhuge
      sta(js)%stat(:,:,:,:,idxmax)=-zhuge
      sta(js)%stat(:,:,:,:,idxavg)=0.
      sta(js)%stat(:,:,:,:,idxrms)=0.
  else
    print*,'mergesoft: Warning! No match found for statdef no.',js
  endif
enddo

return
end
