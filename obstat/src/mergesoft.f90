subroutine mergesoft(ldmerge)

   ! Try to match soft stats with those in the auxiliary arrays
   ! and merge the statistics. Reset the auxiliary stats to zero.
   ! This is useful to compute stats over long periods.

use globvar
use general
use obsdata
use statsoft
implicit none
logical, intent(in) :: ldmerge    ! .f. does only consistency check & return
integer js,jj
real zzz

if (insdef==0) return     ! nothing to do if no soft stats
if (insdef2==0) return     ! nothing to do if no auxiliary stats
if (insdef/=insdef2) call abor1('mergesoft: stat number diff')

! Non-sorting version: scan all soft stats and merge.
!                      abort if any mismatch.

do js=1,insdef

         ! 1. Check consistency of soft stats definitions

  print*,'mergesoft: matching statdef no.',js
  if (sta(js)%kind/=sta2(js)%kind) call abor1('mergesoft: stat kind diff')
  if ((sta(js)%kind==4).or.(sta(js)%kind==7)) cycle
  if (sta(js)%north/=sta2(js)%north) call abor1('mergesoft:north lim diff')
  if (sta(js)%south/=sta2(js)%south) call abor1('mergesoft:south lim diff')
  if (sta(js)%east/=sta2(js)%east) call abor1('mergesoft: east lim diff')
  if (sta(js)%west/=sta2(js)%west) call abor1('mergesoft: west lim diff')
  if (sta(js)%vmin/=sta2(js)%vmin) call abor1('mergesoft: vmin lim diff')
  if (sta(js)%vmax/=sta2(js)%vmax) call abor1('mergesoft: vmax lim diff')
  if (sta(js)%flagsel/=sta2(js)%flagsel) call abor1('mergesoft: flagsel diff')
  if (sta(js)%nbtyp/=sta2(js)%nbtyp) call abor1('mergesoft: nbtyp diff')
  if (sta(js)%nbpar/=sta2(js)%nbpar) call abor1('mergesoft: nbpar diff')
  if (sta(js)%nbins/=sta2(js)%nbins) call abor1('mergesoft: nbinstrum diff')
  if (sta(js)%nbitm/=sta2(js)%nbitm) call abor1('mergesoft: nbitm diff')
  if (sta(js)%coorditem/=sta2(js)%coorditem) &
                                     call abor1('mergesoft: coorditem diff')
  if (sta(js)%ispeed.neqv.sta2(js)%ispeed) call abor1('mergesoft: ispeed diff')
  if (sta(js)%isvect.neqv.sta2(js)%isvect) call abor1('mergesoft: isvect diff')
  do jj=1,sta(js)%nbtyp
    if (sta(js)%typ(jj)/=sta2(js)%typ(jj)) call abor1('mergesoft: type diff')
  enddo
  do jj=1,sta(js)%nbpar
    if (sta(js)%par(jj)/=sta2(js)%par(jj)) call abor1('mergesoft: param diff')
  enddo
  do jj=1,sta(js)%nbins
    if (sta(js)%instrum(jj)/=sta2(js)%instrum(jj)) &
                                         call abor1('mergesoft: instrum diff')
  enddo
  do jj=1,sta(js)%nbitm
    if (sta(js)%itm(jj)/=sta2(js)%itm(jj)) call abor1('mergesoft: item diff')
  enddo
  ! sizebin must be the same for histogram,timeprofile,autocovariances
  if ((sta(js)%kind==2).or.(sta(js)%kind==5).or.(sta(js)%kind==6)) then
    if (sta(js)%sizebin/=sta2(js)%sizebin) call abor1('mergesoft:sizebin diff')
  endif
  ! refval must be the same for histogram and timeprofile
  if ((sta(js)%kind==2).or.(sta(js)%kind==5)) then
    if (sta(js)%refval/=sta2(js)%refval) &
                                call abor1('mergesoft:refval diff')
  endif
  ! nbbin must be the same for histogram, rmsplot (rmsplot default=0)
  !                            timeprofile,autocovariances
  if ((sta(js)%kind==1).or.(sta(js)%kind==2).or. &
      (sta(js)%kind==5).or.(sta(js)%kind==6)) then
    if (sta(js)%nbbin/=sta2(js)%nbbin) call abor1('mergesoft: nbbin diff')
  endif

enddo
if (.not.ldmerge) return   ! do not actually merge if only checking is needed
                           ! (useful before attempting plot superimposition)

       ! 2. Merge soft stats

do js=1,insdef
  if ((sta(js)%kind==1).or.(sta(js)%kind==2).or.(sta(js)%kind==3).or. &
      (sta(js)%kind==5).or.(sta(js)%kind==6)) then
    print*,'mergesoft: merging statdef no.',js
    sta(js)%pop(:,:)=sta(js)%pop(:,:)+sta2(js)%pop(:,:)
    sta(js)%stat(:,:,idxmin)=min(sta(js)%stat(:,:,idxmin), &
                                 sta2(js)%stat(:,:,idxmin))
    sta(js)%stat(:,:,idxmax)=max(sta(js)%stat(:,:,idxmax), &
                                 sta2(js)%stat(:,:,idxmax))
    sta(js)%stat(:,:,idxavg)=sta(js)%stat(:,:,idxavg) &
                             +sta2(js)%stat(:,:,idxavg)
    sta(js)%stat(:,:,idxrms)=sta(js)%stat(:,:,idxrms) &
                             +sta2(js)%stat(:,:,idxrms)

    ! Reset auxiliary soft stats (for security)
    sta2(js)%pop(:,:)=0.
    sta2(js)%stat(:,:,idxmin)=zhuge
    sta2(js)%stat(:,:,idxmax)=-zhuge
    sta2(js)%stat(:,:,idxavg)=0.
    sta2(js)%stat(:,:,idxrms)=0.
  else
    print*,'mergesoft: merge not applicable to statdef no.',js
  endif
enddo

return
end
