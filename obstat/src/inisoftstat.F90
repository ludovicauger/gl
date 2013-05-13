subroutine inisoftstat(idx,idxitm,lblkitm,cscitm)

    ! Parse the STATITEM block in an already opened soft stat def file,
    ! in order to preinitialize the stats arrays using previously 
    ! accumulated statistics.

    ! this subroutine is called by inisoft, normally after the corresponding
    ! STATDEF block has been parsed.

use globvar
use obsdata
use statsoft
implicit none
integer iexpect1,iexpect12,iexpect123,ipop,idxbin,ibin,ibin2,ibin3,jj,iins,iairschan,iairsarraysize
real zmin,zmax,zavg,zrms,zlo,zhi,zbin,zbin2,zbin3,zbinairs,ilayer
integer ipas,iblk,ifail,iused,ivarqc,itim,idist
logical llairs

    ! implicit args : contents of module statsoft 
    !                 iunit = logical unit of file being read (module globvar)

integer, intent(in) :: idx        ! current index of statdef being defined.
integer, intent(in) :: idxitm     ! index of statitem block found in stat-file.
character (len=30), intent(in)  :: cscitm ! index of scat item binning (for scaterwite)
logical, intent(out) :: lblkitm   ! logical to tell if we are inside/outside item box
character (len=160) :: cline      ! buffer string for reading file

integer :: ik, inb
integer, allocatable :: cbins(:)
real, allocatable :: scat_bin_local(:,:)

iins=sta(idx)%instrum(1) ! instrument type
if  (iins==78411 .or. iins==120010000) then
  llairs=.true.
  iairsarraysize=size(mairsindex)
else
  llairs=.false.
endif 

    ! Stat initialization in case of classic rmsstat.

if (sta(idx)%kind==1) then
  ibin=0
  if (sta(idx)%nbbin/=0) then
    iexpect1=sta(idx)%nbbin
  else
    iexpect1=inpress
  endif
  if (sta(idx)%nbbin2/=0) then
    iexpect12=iexpect1*sta(idx)%nbbin2
  else
    iexpect12=iexpect1
  endif

  if (sta(idx)%nbbin3/=0) then
    iexpect123=iexpect12*sta(idx)%nbbin3
  else
    iexpect123=iexpect12
  endif

  rmsstat: do
    do
      read(iunit,fmt='(a160)',end=902,err=991) cline
      if (cline(1:1)/='#') exit
    enddo
    if (ibin>iexpect123) exit rmsstat
    ibin=ibin+1
    if (iverb>2) print*,'inisoftstat: looprms, ibin=',ibin
    if (iverb>2) print*,'inisoftstat:   cline=',trim(cline)
    if (cline(1:12)=='END STATITEM') then
      lblkitm=.false.
      exit rmsstat
    endif
    if(sta(idx)%nbbin2==0) then
       ! observed values are printed with higher accuracy
       if (trim(cobit(sta(idx)%itm(idxitm)))=='datum observed value') then
         read(cline,err=994,fmt='(f7.1,i9,4(1x,g14.6))') zbin,ipop, &
              zmin,zmax,zavg,zrms
       else
         read(cline,err=994,fmt='(f7.1,i9,4(1x,g14.4))') zbin,ipop, &
              zmin,zmax,zavg,zrms
       endif
    elseif(sta(idx)%nbbin2/=0 .and. sta(idx)%nbbin3==0) then
       ibin=0
       if (trim(cobit(sta(idx)%itm(idxitm)))=='datum observed value') then
         read(cline,err=994,fmt='(2(1x,f5.0),1x,i9,4(1x,g14.6))') zbin,zbin2,ipop, &
            zmin,zmax,zavg,zrms
       else
         read(cline,err=994,fmt='(2(1x,f5.0),1x,i9,4(1x,g14.4))') zbin,zbin2,ipop, &
            zmin,zmax,zavg,zrms
       endif
    else
       ibin=0
       read(cline,err=994,fmt='(2(1x,f5.0),1x,f7.0,1x,i9,4(1x,g14.6))') zbin,zbin2,zbin3,ipop, &
          zmin,zmax,zavg,zrms
    endif
    ! Check coordinate consistency in case of standard pressure only
    if (sta(idx)%nbbin==0) then
      do
        if (abs(zbin-zrmspress(ibin))>0.1) then
          ibin=ibin+1
          !! call abor1('inisoftstat error: bad pressure')
        else
          exit
        endif
      enddo
    else
      if (llairs .and. sta(idx)%nbbin2==0 .and. sta(idx)%coorditem== 0) then
        do
          zbinairs=airsfreq(ibin)
          if (abs(zbin-zbinairs)>0.0005) then
            ibin=ibin+1
            !! call abor1('inisoftstat error: bad pressure')
          else
            exit
          endif
        enddo
      else
        ibin=nint(zbin)
      endif
    endif
    if (sta(idx)%nbbin2/=0) then
      ibin2=nint(zbin2)
    else
      ibin2=1
    endif
    if (sta(idx)%nbbin3/=0) then
      if (llairs) then
        iairschan=int(zbin3)
        if (iairschan.lt.1 .or. iairschan.gt.iairsarraysize) then
          print*,'inisofstat: iairschan: ',iairschan
          call abor1('inisofstat: unacceptable AIRS channel number')
        else
          ibin3=mairsindex(iairschan)-loffset(idx) 
        endif
      else
        ibin3=nint(zbin3)-loffset(idx)
      endif
    else
      ibin3=1
    endif

    ! store the stats data. The average and rms are stored internally
    ! as sums, so we invert the operations done in writesoft. This is
    ! approximate because numbers were truncated by the formatted writing.
    if (ibin<=0 .or. ibin2<=0 .or. ibin3<=0 .or. ibin>iexpect1 .or. &
     & ibin2>max(1,sta(idx)%nbbin2) .or. ibin3>max(1,sta(idx)%nbbin3) ) then
      print*,'inisoftstat: ibin, iexpect1, ibin2, sta(idx)%nbbin2, ibin3, sta(idx)%nbbin3 ', &
       & ibin, iexpect1, ibin2, max(1,sta(idx)%nbbin2), ibin3, max(1,sta(idx)%nbbin3)
      call abor1('inisoftstat error: Invalid bin found')
    endif
    sta(idx)%pop(ibin,ibin2,ibin3,idxitm)=ipop
    sta(idx)%stat(ibin,ibin2,ibin3,idxitm,idxmin)=zmin
    sta(idx)%stat(ibin,ibin2,ibin3,idxitm,idxmax)=zmax
    sta(idx)%stat(ibin,ibin2,ibin3,idxitm,idxavg)=zavg*(float(ipop)+ztiny)
    sta(idx)%stat(ibin,ibin2,ibin3,idxitm,idxrms)=(zrms**2)*(float(ipop)+ztiny)
  enddo rmsstat

    ! Stat initialization in case of classic histogram

elseif (sta(idx)%kind==2) then
  do
    read(iunit,fmt='(a160)',end=902,err=991) cline
    if (cline(1:1)/='#') exit
  enddo
  if (iverb>2) print*,'inisoftstat:his1 cline=',trim(cline)
  if (cline(1:12)=='END STATITEM') then
    lblkitm=.false.
    return
  endif
  read(cline,err=994,fmt='(i12,4(1x,g14.3))') ipop,zmin,zmax,zavg,zrms
  ! same remarks as above
  sta(idx)%stat(1,1,1,idxitm,idxmin)=zmin
  sta(idx)%stat(1,1,1,idxitm,idxmax)=zmax
  sta(idx)%stat(1,1,1,idxitm,idxavg)=zavg*(float(ipop)+ztiny)
  sta(idx)%stat(1,1,1,idxitm,idxrms)=(zrms**2)*(float(ipop)+ztiny)
  !
  idxbin=0
  histostat: do
    do
      read(iunit,fmt='(a160)',end=902,err=991) cline
      if (cline(1:1)/='#') exit
    enddo
    if (iverb>2) print*,'inisoftstat:his2 cline=',trim(cline)
    if (cline(1:12)=='END STATITEM') then
      lblkitm=.false.
      exit histostat
    endif
    read(cline,err=994,fmt='(i3,1x,i12,2(1x,g14.4))') ibin,ipop,zlo,zhi
    sta(idx)%pop(ibin,1,1,idxitm)=ipop
    idxbin=idxbin+1
    if (ibin>sta(idx)%nbbin) call abor1('Error inisoftstat: bin index out of range')
    if ( (abs(zhi-zlo-sta(idx)%sizebin)>1.e-3).and. &
         (ibin>1).and.(ibin<sta(idx)%nbbin) )       &
      call abor1('Error inisoftstat: inconsistent histogram binsize')
    ! I am too lazy to check zlo,zhi themselves, but it should be done...
    if (ibin==sta(idx)%nbbin) exit
  enddo histostat

   ! Stat initialization in case of usage chart

elseif (sta(idx)%kind==3) then
  do
    read(iunit,fmt='(a160)',end=902,err=991) cline
    if (cline(1:1)/='#') exit
  enddo
  if (iverb>2) print*,'inisoftstat:use1 cline=',trim(cline)
  read(cline,err=994,fmt='(6(1x,i12))') ipop,ipas,iblk,ifail,iused,ivarqc
  sta(idx)%pop(idxtot,1,1,idxitm)=ipop
  sta(idx)%pop(idxpas,1,1,idxitm)=ipas
  sta(idx)%pop(idxblk,1,1,idxitm)=iblk
  sta(idx)%pop(idxfai,1,1,idxitm)=ifail
  sta(idx)%pop(idxuse,1,1,idxitm)=iused
  sta(idx)%pop(idxvqc,1,1,idxitm)=ivarqc
  do jj=1,2
    if (jj==2) ipop=iused
    do
      read(iunit,fmt='(a160)',end=902,err=991) cline
      if (cline(1:1)/='#') exit
    enddo
    read(cline,err=994,fmt='(4(1x,g14.3))') zmin,zmax,zavg,zrms
    sta(idx)%stat(jj,1,1,idxitm,idxmin)=zmin
    sta(idx)%stat(jj,1,1,idxitm,idxmax)=zmax
    sta(idx)%stat(jj,1,1,idxitm,idxavg)=zavg*(float(ipop)+ztiny)
    sta(idx)%stat(jj,1,1,idxitm,idxrms)=(zrms**2)*(float(ipop)+ztiny)
  enddo
  
elseif (sta(idx)%kind==4 ) then
  ! nothing to initialize or recycle for obs listing

  ! Stat initialization in case of time profile

elseif (sta(idx)%kind==5) then
  ibin=0
  do
    do
      read(iunit,fmt='(a160)',end=902,err=991) cline
      if (cline(1:1)/='#') exit
    enddo
    ibin=ibin+1
    if (iverb>2) print*,'inisoftstat: looptim, ibin=',ibin
    if (iverb>2) print*,'inisoftstat:   cline=',trim(cline)
    read(cline,err=994,fmt='(2i9,4(1x,g14.4))') itim,ipop, &
       zmin,zmax,zavg,zrms
    ! Check time index consistency
    if (itim/=ibin) call abor1('inisoftstat error: bad time index')
    sta(idx)%pop(ibin,1,1,idxitm)=ipop
    sta(idx)%stat(ibin,1,1,idxitm,idxmin)=zmin
    sta(idx)%stat(ibin,1,1,idxitm,idxmax)=zmax
    sta(idx)%stat(ibin,1,1,idxitm,idxavg)=zavg*(float(ipop)+ztiny)
    sta(idx)%stat(ibin,1,1,idxitm,idxrms)=(zrms**2)*(float(ipop)+ztiny)
    if (ibin==sta(idx)%nbbin) exit
  enddo

  ! Stat initialization in case of autocovariances

elseif (sta(idx)%kind==6) then
  ibin=0
  do
    do
      read(iunit,fmt='(a160)',end=902,err=991) cline
      if (cline(1:1)/='#') exit
    enddo
    ibin=ibin+1
    if (iverb>2) print*,'inisoftstat: loopcov, ibin=',ibin
    if (iverb>2) print*,'inisoftstat:   cline=',trim(cline)
    read(cline,err=994,fmt='(2i9,4(1x,g14.4))') idist,ipop, &
       zmin,zmax,zavg,zrms
    ! Check distance index consistency
    if (idist/=ibin) call abor1('inisoftstat error: bad distance index')
    sta(idx)%pop(ibin,1,1,idxitm)=ipop
    sta(idx)%stat(ibin,1,1,idxitm,idxmin)=zmin
    sta(idx)%stat(ibin,1,1,idxitm,idxmax)=zmax
    sta(idx)%stat(ibin,1,1,idxitm,idxavg)=zavg*(float(ipop)+ztiny)
    sta(idx)%stat(ibin,1,1,idxitm,idxrms)=(zrms**2)*(float(ipop)+ztiny)
    if (ibin==sta(idx)%nbbin) exit
  enddo
elseif (sta(idx)%kind==8) then
  if (sta(idx)%nbbin/=0) then
    iexpect1=sta(idx)%nbbin
  else
    iexpect1=inpress
    sta(idx)%nbbin=inpress
    if (.not.associated(sta(idx)%pres_t)) then
     allocate(sta(idx)%pres_t(inpress))
     allocate(sta(idx)%pres_b(inpress))
     sta(idx)%pres_t(:)=zrmstop(:)*100.
     sta(idx)%pres_b(:)=zrmsbot(:)*100.
     sta(idx)%llpress=.true.
    endif
  endif

  call countlist(cscitm,inb)
  allocate (cbins(inb))
  read(cscitm,err=992,end=992,fmt=*) (cbins(ik),ik=1,inb)

  allocate (scat_bin_local(iexpect1,3))

  if (.not.associated(sta(idx)%scat_bin_x)) then
     allocate(sta(idx)%scat_bin_x(iexpect1,3,sta(idx)%nbscateritems))
     sta(idx)%scat_bin_x(:,:,:)=-99.
  endif
  if (.not.associated(sta(idx)%scat_bin_y)) then
     allocate(sta(idx)%scat_bin_y(iexpect1,3,sta(idx)%nbscateritems))
     sta(idx)%scat_bin_y(:,:,:)=-99.
  endif

  ibin=0
  scatiteml: do
    ibin=ibin+1
    do
       read(iunit,fmt='(a160)',end=902,err=991) cline
       if (cline(1:1)/='#') exit
    enddo
    if (iverb>2) print*,'inisoftstat: scatitem  cline=',trim(cline)
    if (cline(1:12)=='END SCATITEM') then
       lblkitm=.false.
       do ik=1, sta(idx)%nbscateritems
          if (ANY(cbins(:) == sta(idx)%scatitemx(ik))) then
             sta(idx)%scat_bin_x(:,:,ik)=scat_bin_local(:,:) 
          endif 
          if (ANY(cbins(:) == sta(idx)%scatitemy(ik))) then
             sta(idx)%scat_bin_y(:,:,ik)=scat_bin_local(:,:) 
          endif 
       enddo
       deallocate (cbins)
       deallocate (scat_bin_local)
       return
    endif
    read(cline,err=994,fmt=*) ipop, zmin,zmax,zbin
    if ( ipop == 9999 ) then
      do ipop=1, iexpect1
        scat_bin_local(ipop,1)=zmin
        scat_bin_local(ipop,2)=zmax
        scat_bin_local(ipop,3)=zbin
      enddo
    else
        if (ibin>iexpect1)  cycle scatiteml
        scat_bin_local(ibin,1)=zmin
        scat_bin_local(ibin,2)=zmax
        scat_bin_local(ibin,3)=zbin
    endif
  enddo scatiteml

endif

902 continue
return
991 call abor1('inisoftstat:abnormal i/o event when reading statdef file')
992 call abor1('inisoftstat:problem when parsing the scatitem')
994 call abor1('inisoftstat:problem when parsing the statitem block.')
end
