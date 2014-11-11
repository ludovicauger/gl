subroutine calcairspop(js,js2,itmpop,zbot,ztop,zbinsize,loverlay,inbin, &
                       inbinpop,cpop,cpop2,ldairs,ldiasi,ldcris)

! Accumulate airs or GPS populaion statistics according to wavenumber bands or channel number band
! Modifications history
! 201101  M. DAHOUI     Upgrade to Magics++
! 201111  M. DAHOUI     Add support to CrIS

use statsoft

implicit none

integer, intent(in) :: js,js2,itmpop
real, intent(in) :: zbot,ztop,zbinsize
logical, intent(in) :: loverlay
integer, intent(in) :: inbin,inbinpop  
character (len=40), intent(out) :: cpop(inbinpop),cpop2(inbinpop)
logical, intent(in) :: ldairs,ldiasi,ldcris

! Local variables

integer ipopbin(inbinpop),ipopbin2(inbinpop)
integer jp,jbin,ibin,inumbdiff
real zval

ipopbin(:)=0
ipopbin2(:)=0


CALL PSETC  ('TEXT_HTML',  'on')

do jp=1,inbin
  if (ldairs) then
    zval=airsfreq(jp)
    ibin=nint((zval-zbot)/zbinsize+1.000001)
  elseif (ldiasi) then
    zval=iasifreq(jp)
    ibin=nint((zval-zbot)/zbinsize+1.000001)
  elseif (ldcris) then
    zval=crisfreq(jp)
    ibin=nint((zval-zbot)/zbinsize+1.000001)
  else
    zval=jp
    ibin=max(1,nint((zval-zbot+0.5)/zbinsize))
  endif
  if (ibin.le.0 .or. ibin.gt.inbinpop) then
    print*,'calcairspop: ipopbin outside dimensioning',ibin,zval
    call abor1('calcairspop: ipopbin outside dimensioning')
  endif
  ipopbin(ibin)=ipopbin(ibin)+sta(js)%pop(jp,1,1,itmpop)
  if (loverlay) ipopbin2(ibin)=ipopbin2(ibin)+sta2(js2)%pop(jp,1,1,itmpop)
enddo

cpop2(:)=' '
do jbin=1,inbinpop
  write(cpop(jbin),'(i10)') ipopbin(jbin)
  ! for overlay, red pop is the signed difference w.r.t to the ref dataset.
  if(loverlay) then
    inumbdiff=ipopbin(jbin)-ipopbin2(jbin)
    if (inumbdiff > 0) then
      write(cpop2(jbin),'(A,1x,i10,1x,A)') "<font colour='black'>",inumbdiff,"</font>"
    elseif (inumbdiff < 0) then
      write(cpop2(jbin),'(A,1x,i10,1x,A)') "<font colour='red'>",inumbdiff,"</font>"
    else
      cpop2(jbin)='  '
    endif
  endif
enddo

end
