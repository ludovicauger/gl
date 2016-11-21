subroutine inisoft(cFname)

!     Define soft statistics filters and preset arrays

use globvar
use general
use obsdata
use statsoft
use msgpass

implicit none

integer jj,js,idx,idxitm
integer ichan,inum,imaxchan
real zzz,zfrequency,zwavenum, zpress


character (len=*), intent(in) :: cFname  ! input file that contains soft stats
character (len=15) :: crsmaskfile        ! Radiosonde mask file name
character (len=20) :: cverifysondefile   ! Radiosondes used by verify file name
character (len=30)  :: cscitm
logical lexist  ! check if soft file def exists
logical ldummy  ! activates a dummy internal soft stat def (used for testing)
logical lblkdef,lblkitm,lblkscitm  ! signals if we are inside a statdef/itemstats block
character (len=160) :: cline      ! buffer string for reading file
character (len=40) :: ckey        ! string holding input keyword
integer icount, jcount, itempid

!       Global soft stats properties

! classic rms plot pressures in hPa

cscitm=''

print*,' '
inpress=size(rmsp)
if (.not.allocated(zrmspress)) allocate(zrmspress(inpress))
zrmspress=rmsp(1:inpress)
if (.not.allocated(zrmstop)) allocate(zrmstop(inpress))
if (.not.allocated(zrmsbot)) allocate(zrmsbot(inpress))
zrmstop(1)=0.                 ! top pressure
zrmsbot(inpress)=1100.        ! bottom pressure
do jj=1,inpress-1
  if (zrmspress(jj)>=zrmspress(jj+1)) &
       call abor1('inisoft:input pressures not in ascending order')
  zrmsbot(jj)  =(zrmspress(jj)+zrmspress(jj+1))/2.
  zrmstop(jj+1)=zrmsbot(jj)
enddo

! fudge to reproduce old ops rmsstat binning

if ((inpress==15).and.(loldrms)) then
  print*,'iniglob: fudging 700/850 limit to 800 to mimic old rmsstat'
  print*,'iniglob: natural rmstop(14),zrmsbot(13)=',zrmstop(14),zrmsbot(13)
  zrmstop(14)=800.
  zrmsbot(13)=800.
  print*,'iniglob: reset to rmstop(14),zrmsbot(13)=',zrmstop(14),zrmsbot(13)
endif

if (iverb>0) then
  print*,' pressure bounds of vertical RMS plots:'
  print*,'           top           nominal          bottom'
  do jj=1,inpress
    print '(3(4x,f12.1))',zrmstop(jj),zrmspress(jj),zrmsbot(jj)
  enddo
endif

if (iverb>0) print*,' Read AIRS channel selection file.'

open(iunitairs,file='airs_channels',form='formatted',err=992)

rewind(iunitairs)
imaxchan=0
inum=0
do
  read(iunitairs,*,end=998,err=994) ichan,ichan,zwavenum,zfrequency,zpress
  inum=inum+1
  imaxchan=max(imaxchan,ichan)
enddo
998 continue

if (inum.gt.0 .and. iverb>0) print*,' Airs arrays allocated. mairsindex(',imaxchan,')', &
       ' airsfreq(',inum,')' 
if (.not.allocated(mairsindex)) allocate(mairsindex(imaxchan))
if (.not.allocated(mairschannel)) allocate(mairschannel(inum))
if (.not.allocated(airsfreq)) allocate(airsfreq(inum))
if (.not.allocated(airswavenum)) allocate(airswavenum(inum))
if (.not.allocated(airspress)) allocate(airspress(inum))

mairsindex(:)=-99
airsfreq(:)=-999.

rewind(iunitairs)

inum=0
do
  read(iunitairs,*,end=999,err=994) ichan,ichan,zwavenum,zfrequency,zpress
  inum=inum+1
  mairsindex(ichan)=inum
  mairschannel(inum)=ichan
  airsfreq(inum)=zfrequency
  airswavenum(inum)=zwavenum
  airspress(inum)=zpress
enddo
999 continue

if (iverb>0) print*,' Read IASI channel selection file.'

open(iunitiasi,file='iasi_channels',form='formatted',err=909)

rewind(iunitiasi)
imaxchan=0
inum=0
do
  read(iunitiasi,*,end=910,err=911) ichan,ichan,zwavenum,zfrequency,zpress
  inum=inum+1
  imaxchan=max(imaxchan,ichan)
enddo
910 continue

if (inum.gt.0 .and. iverb>0) print*,' IASI arrays allocated. miasiindex(',imaxchan,')', &
       ' iasifreq(',inum,')' 
if (.not.allocated(miasiindex)) allocate(miasiindex(imaxchan))
if (.not.allocated(miasichannel)) allocate(miasichannel(inum))
if (.not.allocated(iasifreq)) allocate(iasifreq(inum))
if (.not.allocated(iasiwavenum)) allocate(iasiwavenum(inum))
if (.not.allocated(iasipress)) allocate(iasipress(inum))


miasiindex(:)=-99
iasifreq(:)=-999.

rewind(iunitiasi)

inum=0
do
  read(iunitiasi,*,end=913,err=911) ichan,ichan,zwavenum,zfrequency,zpress
  inum=inum+1
  miasiindex(ichan)=inum
  miasichannel(inum)=ichan
  iasifreq(inum)=zfrequency
  iasiwavenum(inum)=zwavenum
  iasipress(inum)=zpress
enddo
913 continue

lexist=.false.
inquire(file="cris_channels",exist=lexist)
if (lexist) then

  if (iverb>0) print*,' Read CrIS channel selection file.'

  open(iunitcris,file='cris_channels',form='formatted',err=914)

  rewind(iunitcris)
  imaxchan=0
  inum=0
  do
    read(iunitcris,*,end=915,err=916) ichan,ichan,zwavenum,zfrequency,zpress
    inum=inum+1
    imaxchan=max(imaxchan,ichan)
  enddo
  915 continue

  if (inum.gt.0 .and. iverb>0) print*,' CrIS arrays allocated. mcrisindex(',imaxchan,')', &
       ' crisfreq(',inum,')'
  if (.not.allocated(mcrisindex)) allocate(mcrisindex(imaxchan))
  if (.not.allocated(mcrischannel)) allocate(mcrischannel(inum))
  if (.not.allocated(crisfreq)) allocate(crisfreq(inum))
  if (.not.allocated(criswavenum)) allocate(criswavenum(inum))
  if (.not.allocated(crispress)) allocate(crispress(inum))


  mcrisindex(:)=-99
  crisfreq(:)=-999.
  mcrischannel(:)=-99
  criswavenum(:)=-999
  crispress(:)=-999.

  rewind(iunitcris)

  inum=0
  do
    read(iunitcris,*,end=917,err=916) ichan,ichan,zwavenum,zfrequency,zpress
    inum=inum+1
    mcrisindex(ichan)=inum
    mcrischannel(inum)=ichan
    crisfreq(inum)=zfrequency
    criswavenum(inum)=zwavenum
    crispress(inum)=zpress
  enddo
  917 continue
endif

! Load Radio-sonde mask - if available
! ---------------------
crsmaskfile='radiosonde_mask'
inquire(file=crsmaskfile,exist=lrsmaskfile)
if (.not.lrsmaskfile) then
  if (myproc==1) print*,'inisoft: Radiosonde mask file called ',crsmaskfile,' is not available' &
    & ,' but job will continue anyway'
  irsmask(:,:) = huge(irsmask)
else
  if (iverb>0) print*,'inisoft: Reading radiosonde mask from file: ', crsmaskfile
  irsmask(:,:) = 0
  open(169,file=crsmaskfile,err=995)
  read(169,'(1X,90I1)',err=996) irsmask
  close(169)
endif
  if (iverb>0) print*,' '

! Load verify radiosonde list -if available
! ---------------------
cverifysondefile='verify_radiosondes'
inquire(file=cverifysondefile,exist=lverifysondefile)
if (.not.lverifysondefile) then
  if (myproc==1) print*,'inisoft: File with verify radiosondes called ',cverifysondefile,' is not available' &
    & ,' but job will continue anyway'
else
  cverifysondefile='verify_radiosondes'
  if (iverb>0) print*,'inisoft: Reading verify radiosondes from file: ', cverifysondefile
  open(169,file=cverifysondefile,err=995)
  
  icount=0
  do  
    read(169,'(I5)',err=996,end=123) itempid
    icount=icount+1
  enddo
  123 continue
  rewind(169)
  if (.not.allocated(nverifysonde)) allocate(nverifysonde(icount))
  do jcount=1,icount  
    read(169,'(I5)',err=996) itempid
    nverifysonde(jcount)=itempid
    if (iverb>2) write(6,*) ' nverifysonde: ',jcount,nverifysonde(jcount)
  enddo
  close(169)
endif
if (iverb>0) print*,' '


!      Soft stats definition : parse specification file if available.

inquire(file=cFname,exist=lexist)
if (.not.lexist) then
  print*,'inisoft: NO SOFT STATISTICS were required.'
  insdef=0
else
  print*,'inisoft: opening for reading soft statspec file=',trim(cFname)
  open(iunit,file=cFname,form='formatted',err=991)

   ! The first line of the file must indicate the correct softstat version
   ! number, as hard-coded here below.

  read(iunit,fmt='(a160)',end=901,err=991) cline
  if (cline(1:17)/='#obstat version 0'.and. & 
   &  cline(1:17)/='#obstat version 1'.and. &
   &  cline(1:17)/='#obstat version 2'.and. &
   &  cline(1:17)/='#obstat version 3') &
    call abor1('inisoft error: bad version number in soft stat file.')

   ! First, scan file to determine the number of stat defs
   ! i.e. the number of opened and closed STATDEF blocks.
   ! this is needed to allocate the sta array.

  insdef=0
  lblkdef=.false.
  do
    read(iunit,fmt='(a160)',end=901,err=991) cline
    if (iverb>2) print*,'inisoft: (first scan) read line=',cline(1:30)
    if (cline(1:13)=='BEGIN STATDEF') then          ! opening of a block
      if (lblkdef) call abor1('inisoft error: statdef block not closed')
      lblkdef=.true.
    elseif (cline(1:11)=='END STATDEF') then        ! closing of a block
      if (.not.lblkdef) call abor1('inisoft error: statdef block not opened')
      lblkdef=.false.
      insdef=insdef+1
    endif
  enddo
  901 continue   ! exit loop on EOF
  if (lblkdef) call abor1('inisoft error: statdef block still open at EOF.')
  print*,'inisoft: found ',insdef,' STATDEF blocks in input file.'
  if (lalldata) then
    allocate(sta(1000))
  else
    allocate(sta(insdef))
  endif
  if (allocated(loffset)) deallocate(loffset)
  allocate(loffset(insdef))


  ! Then, parse the file for softstat defs and previous stats.
  ! (note that we do not care about the ordering of the blocks)

  rewind(iunit)
  idx=0
  lblkdef=.false.
  lblkitm=.false.
  lblkscitm=.false.

  loopdefs : do
    read(iunit,fmt='(a160)',end=902,err=991) cline

    if (iverb>2) print*,'inisoft: (second scan) read line=',cline(1:30)

    ! Load the statdef data into structure 'sta' at position idx.

    if (cline(1:13)=='BEGIN STATDEF') then          ! opening of a block

      if (lblkdef) call abor1('inisoft error: statdef block not closed')
      lblkdef=.true.
      idx=idx+1
      if (iverb>2) print*,'inisoft: loading statdef no.',idx
      call inisoftdef(idx)
      if (iverb>2) call wrsoftdef(6,.true.,idx)

         ! Allocate soft stats arrays

      if (iverb>0) print*,'inisoft: allocating softstat storage sta'
      call allocsoft(idx,'sta')

      if ((sta(idx)%kind==1).or.(sta(idx)%kind==2).or. &
          (sta(idx)%kind==3).or.(sta(idx)%kind==5).or. &
          (sta(idx)%kind==6)) then
        ! Default stat preinitialization
        sta(idx)%stat(:,:,:,:,idxmin)=zhuge
        sta(idx)%stat(:,:,:,:,idxmax)=-zhuge
        sta(idx)%stat(:,:,:,:,idxavg)=0.
        sta(idx)%stat(:,:,:,:,idxrms)=0.
      else   ! Security
        sta(idx)%stat(:,:,:,:,:)=0.
      endif
      sta(idx)%pop(:,:,:,:)=0

      ! Open obs listing file, if not already done.

      if (sta(idx)%kind==4) open(igeop,file='stat.list')
      if (sta(idx)%odswrite=='y') then
        if (lodswrite) then 
          if (lscatterwrite) then
            open(iscatterid,status='unknown',form='formatted',file='scatter.list')
          else
            open(iodsstyle,status='unknown',form='formatted',file='ods.list')
          endif
        endif
      endif
      
      ! Correct stats preinitialization for the items specified in
      ! the file, if applicable. The preinitialization information must
      ! come right after the corresponding statdef block, 
      ! one block per item, in the statdef ordering (array sta(idx)%itm).

    elseif (lrecycle.and.(cline(1:14)=='BEGIN STATITEM')) then

      if (lblkitm) call abor1('inisoft error: statitem block not closed')
      lblkitm=.true.
      if ((idx<1).or.(idx>insdef)) &
        call abor1('error inisoft:statdef index for statitem out of range')
      read(cline(15:),err=993,fmt=*) idxitm
      if (iverb>0) print*,'inisoft: loading statitem no.',idxitm
      if (idxitm>sta(idx)%nbitm) call abor1('inisoft error:item out of range')
      call inisoftstat(idx,idxitm,lblkitm,cscitm)  ! parse & load the statitem block

         ! ensure statdef and item blocks are properly closed.

    elseif (cline(1:14)=='BEGIN SCATITEM') then

      if ( sta(idx)%kind .ne. 8 ) then
        call abor1('inisoft error:scatitem block is icompatible with the current statkind')
      else
        if (lblkscitm) call abor1('inisoft error: scatitem block not closed')
        lblkscitm=.true.
        if ((idx<1).or.(idx>insdef)) &
          call abor1('error inisoft:statdef index for scatitem out of range')
        read(cline(16:),err=993,fmt='(a30)') cscitm

        if (iverb>0) print*,'inisoft: loading scatitem no.',cscitm
        if (cscitm=='') then
          call abor1('error inisoft: the scatitem axis name have to be defined')
        endif
        call inisoftstat(idx,idxitm,lblkscitm,cscitm)  ! parse & load the statitem block

         ! ensure statdef and item blocks are properly closed.
      endif

    elseif (cline(1:11)=='END STATDEF') then

      if (.not.lblkdef) call abor1('inisoft error: statdef block not opened')
      lblkdef=.false.
    elseif (lrecycle.and.(cline(1:12)=='END STATITEM')) then

      if (.not.lblkitm) call abor1('inisoft error: statitem block not opened')
      lblkitm=.false.
    elseif (cline(1:12)=='END SCATITEM') then

      if (.not.lblkscitm) call abor1('inisoft error: scatitem block not opened')
      lblkscitm=.false.
    endif
  enddo loopdefs
  902 continue

  if (lblkdef) call abor1('inisoft error: statdef block still open at EOF.')
  if (lblkitm) call abor1('inisoft error: statitem block still open at EOF.')
  if (lblkscitm) call abor1('inisoft error: scatitem block still open at EOF.')
  close(iunit)
endif


!         Expand meta-area specifications if any
if (.not.lplot .and. .not.lmerge) call inisoftarea

!         Expand statdef with several instruments (for statkind = 8) 
if (.not.lplot .and. .not.lmerge) call inisoftinstr

!         Expand statdef with several datastreams (for statkind = 8) 
if (.not.lplot .and. .not.lmerge) call inisoftstream

!         Expand statdef with several flags (for statkind != 8) 
if (.not.lplot .and. .not.lmerge) call inisoftflag

!         Print soft stat defs


if (iverb>0) print*,' '
if (iverb>0) then
  print*,'inisoft:summary of requested statistics definitions:'
  do js=1,insdef
    print '(''-------------- custom stat def nb'',i3,'' --------------'')',js
    call wrsoftdef(6,.true.,js)      ! print the stat def for human eyes
    print*,' data array shape: ',shape(sta(js)%stat)
    print*,'  pop array shape: ',shape(sta(js)%pop)
  enddo
  print*,' '
  print*,'----------------------------------------------------------'
endif
  
return

991 call abor1('inisoft:abnormal i/o event when reading statdef file')
993 call abor1('inisoft:problem when parsing the statitem header.')
992 call abor1('inisoft:abnormal i/o event when opening airs_channels file')
994 call abor1('inisoft:abnormal i/o event when reading airs_channels file')
909 call abor1('inisoft:abnormal i/o event when opening iasi_channels file')
911 call abor1('inisoft:abnormal i/o event when reading iasi_channels file')
914 call abor1('inisoft:abnormal i/o event when opening cris_channels file')
916 call abor1('inisoft:abnormal i/o event when reading cris_channels file')
995 call abor1('inisoft:abnormal i/o event when opening radiosonde mask file')
996 call abor1('inisoft:abnormal i/o event when reading radiosonde mask file')

end
