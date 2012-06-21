subroutine calcairspop(js,js2,itmpop,zbot,ztop,zbinsize,loverlay,inbin, &
                       inbinairspop,cpop,cpop2)

! Accumulate airs populaion statistics according to wavenumber bands

use statsoft

implicit none

integer, intent(in) :: js,js2,itmpop
real, intent(in) :: zbot,ztop,zbinsize
logical, intent(in) :: loverlay
integer, intent(in) :: inbin,inbinairspop  
character (len=9), intent(out) :: cpop(inbinairspop),cpop2(inbinairspop)

! Local variables

integer ipopbinairs(inbinairspop),ipopbinairs2(inbinairspop)
integer jp,jbin,ibin

ipopbinairs(:)=0
ipopbinairs2(:)=0

do jp=1,inbin
  ibin=nint((airsfreq(jp)-zbot)/zbinsize+1.000001)
  if (ibin.le.0 .or. ibin.gt.inbinairspop) then
    print*,'calcairspop: ipopbinairs outside dimensioning',ibin,airsfreq(jp)
    call abor1('calcairspop: ipopbinairs outside dimensioning')
  endif
  ipopbinairs(ibin)=ipopbinairs(ibin)+sta(js)%pop(jp,itmpop)
  if (loverlay) ipopbinairs2(ibin)=ipopbinairs2(ibin)+sta2(js2)%pop(jp,itmpop)
enddo

do jbin=1,inbinairspop
  write(cpop(jbin),'(i9)') ipopbinairs(jbin)
  ! for overlay, red pop is the signed difference w.r.t to the ref dataset.
  if(loverlay) write(cpop2(jbin),'(sp,i9)') ipopbinairs(jbin)-ipopbinairs2(jbin)
enddo

end
