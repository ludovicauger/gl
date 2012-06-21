subroutine inisoftstat(idx,idxitm)

    ! Parse the STATITEM block in an already opened soft stat def file,
    ! in order to preinitialize the stats arrays using previously 
    ! accumulated statistics.

    ! this subroutine is called by inisoft, normally after the corresponding
    ! STATDEF block has been parsed.

use globvar
use obsdata
use statsoft
implicit none
integer iexpect,ipop,idxbin,ibin,jj
real zpress,zmin,zmax,zavg,zrms,zlo,zhi
integer ipas,iblk,ifail,iused,ivarqc,itim,idist

    ! implicit args : contents of module statsoft 
    !                 iunit = logical unit of file being read (module globvar)

integer, intent(in) :: idx        ! current index of statdef being defined.
integer, intent(in) :: idxitm     ! index of statitem block found in stat-file.
character (len=160) :: cline      ! buffer string for reading file


    ! Stat initialization in case of classic rmsstat.

if (sta(idx)%kind==1) then
  ibin=0
  iexpect=inpress
  if (sta(idx)%nbbin/=0) iexpect=sta(idx)%nbbin
  do
    do
      read(iunit,fmt='(a160)',end=902,err=991) cline
      if (cline(1:1)/='#') exit
    enddo
    ibin=ibin+1
    if (iverb>2) print*,'inisoftstat: looprms, ibin=',ibin
    if (iverb>2) print*,'inisoftstat:   cline=',trim(cline)
    read(cline,err=994,fmt='(f7.1,i9,4(1x,g14.4))') zpress,ipop, &
       zmin,zmax,zavg,zrms
    ! Check coordinate consistency in case of standard pressure only
    if (sta(idx)%nbbin==0) then
      if (abs(zpress-zrmspress(ibin))>0.1) &
                        call abor1('inisoftstat error: bad pressure')
    endif
    ! store the stats data. The average and rms are stored internally
    ! as sums, so we invert the operations done in writesoft. This is
    ! approximate because numbers were truncated by the formatted writing.
    sta(idx)%pop(ibin,idxitm)=ipop
    sta(idx)%stat(ibin,idxitm,idxmin)=zmin
    sta(idx)%stat(ibin,idxitm,idxmax)=zmax
    sta(idx)%stat(ibin,idxitm,idxavg)=zavg*(float(ipop)+ztiny)
    sta(idx)%stat(ibin,idxitm,idxrms)=(zrms**2)*(float(ipop)+ztiny)
    if (ibin==iexpect) exit
  enddo

    ! Stat initialization in case of classic histogram

elseif (sta(idx)%kind==2) then
  do
    read(iunit,fmt='(a160)',end=902,err=991) cline
    if (cline(1:1)/='#') exit
  enddo
  if (iverb>2) print*,'inisoftstat:his1 cline=',trim(cline)
  read(cline,err=994,fmt='(i12,4(1x,g14.3))') ipop,zmin,zmax,zavg,zrms
  ! same remarks as above
  sta(idx)%stat(1,idxitm,idxmin)=zmin
  sta(idx)%stat(1,idxitm,idxmax)=zmax
  sta(idx)%stat(1,idxitm,idxavg)=zavg*(float(ipop)+ztiny)
  sta(idx)%stat(1,idxitm,idxrms)=(zrms**2)*(float(ipop)+ztiny)
  !
  idxbin=0
  do
    do
      read(iunit,fmt='(a160)',end=902,err=991) cline
      if (cline(1:1)/='#') exit
    enddo
    if (iverb>2) print*,'inisoftstat:his2 cline=',trim(cline)
    read(cline,err=994,fmt='(i2,1x,i12,2(1x,g14.4))') ibin,ipop,zlo,zhi
    sta(idx)%pop(ibin,idxitm)=ipop
    idxbin=idxbin+1
    if (ibin/=idxbin) call abor1('Error inisoftstat: bin index mismatch')
    if ( (abs(zhi-zlo-sta(idx)%sizebin)>1.e-6).and. &
         (ibin>1).and.(ibin<sta(idx)%nbbin) )       &
      call abor1('Error inisoftstat: inconsistent histogram binsize')
    ! I am too lazy to check zlo,zhi themselves, but it should be done...
    if (ibin==sta(idx)%nbbin) exit
  enddo

   ! Stat initialization in case of usage chart

elseif (sta(idx)%kind==3) then
  do
    read(iunit,fmt='(a160)',end=902,err=991) cline
    if (cline(1:1)/='#') exit
  enddo
  if (iverb>2) print*,'inisoftstat:use1 cline=',trim(cline)
  read(cline,err=994,fmt='(6(1x,i12))') ipop,ipas,iblk,ifail,iused,ivarqc
  sta(idx)%pop(idxtot,idxitm)=ipop
  sta(idx)%pop(idxpas,idxitm)=ipas
  sta(idx)%pop(idxblk,idxitm)=iblk
  sta(idx)%pop(idxfai,idxitm)=ifail
  sta(idx)%pop(idxuse,idxitm)=iused
  sta(idx)%pop(idxvqc,idxitm)=ivarqc
  do jj=1,2
    if (jj==2) ipop=iused
    do
      read(iunit,fmt='(a160)',end=902,err=991) cline
      if (cline(1:1)/='#') exit
    enddo
    read(cline,err=994,fmt='(4(1x,g14.3))') zmin,zmax,zavg,zrms
    sta(idx)%stat(jj,idxitm,idxmin)=zmin
    sta(idx)%stat(jj,idxitm,idxmax)=zmax
    sta(idx)%stat(jj,idxitm,idxavg)=zavg*(float(ipop)+ztiny)
    sta(idx)%stat(jj,idxitm,idxrms)=(zrms**2)*(float(ipop)+ztiny)
  enddo
  
elseif (sta(idx)%kind==4) then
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
    sta(idx)%pop(ibin,idxitm)=ipop
    sta(idx)%stat(ibin,idxitm,idxmin)=zmin
    sta(idx)%stat(ibin,idxitm,idxmax)=zmax
    sta(idx)%stat(ibin,idxitm,idxavg)=zavg*(float(ipop)+ztiny)
    sta(idx)%stat(ibin,idxitm,idxrms)=(zrms**2)*(float(ipop)+ztiny)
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
    sta(idx)%pop(ibin,idxitm)=ipop
    sta(idx)%stat(ibin,idxitm,idxmin)=zmin
    sta(idx)%stat(ibin,idxitm,idxmax)=zmax
    sta(idx)%stat(ibin,idxitm,idxavg)=zavg*(float(ipop)+ztiny)
    sta(idx)%stat(ibin,idxitm,idxrms)=(zrms**2)*(float(ipop)+ztiny)
    if (ibin==sta(idx)%nbbin) exit
  enddo
endif


902 continue
return
991 call abor1('inisoftstat:abnormal i/o event when reading statdef file')
994 call abor1('inisoftstat:problem when parsing the statitem block.')
end





