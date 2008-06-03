subroutine plotsoft

   ! Plot the soft stats using Magics to a Postscript file

   ! Modifications
   !  20080215 P. Poli         Add support for IASI
   !  20080425 P. Poli         Add support for RADAR

use globvar
use obsdata
use statsoft
use bufrcodes
use msgpass

implicit none

real xpage,ypage             ! superpage size
real xgap,ygap               ! margin around superpage
real xpos,ypos               ! current plot position
real xpan,ypan               ! standard panel size
real xsize,ysize             ! actual size of each plot
real xnext,ynext             ! actual size of next plot
character ctypar*100         ! plot comment string with type and area name
character cpif*100           ! plot comment string with param,instrum & flagsel name
character ctyp*50,carea*50,cpar*50,cins*50,cinsx*50,cflagsel*50,clayer*30
                           ! work strings:type,area,param,inst,flagsel names
logical lpublish             ! to activate EPS publishing options
                             ! i.e. no frames, no title, one plot per A4 page
integer js,jk,ityp,ipar,iins,ipoptot,is2,ji,iprinst
logical lloverlay_save, llfirstplot
logical llairs,lliasi, llplotbias

if (myproc > 1) return
if (insdef==0) return
print*, '-----------------------------------------------------------------'
print*, '--------- PLOT OF SOFT STATS ------------------------------------'

      ! Select type of layout
      ! & Preset plot size for each plot type.

call popen

!!meteofr!! call pseti('USER_PAGE_CONTROL',mysegnr)

call psetc('LAYOUT','POSITIONAL')
! Map clayout to ps_device
select case(clayout)
  case('A3')

    call psetc('WORKSTATION_1','PS_COL_A3') ! MF a3 driver
    lpublish=.false.
    xpage=41.
    ypage=28.
    xgap=0.4
    ygap=0.4        !superpage size & margins
    xpan=(xpage-2.*xgap)/3.
    ypan=(ypage-2.*ygap)/4.  !4 lines, 3 columns
    call psetc('SUPER_PAGE_FRAME','ON')
  case('A4')

    call psetc('WORKSTATION_1','PS_COL')    ! MF a4 driver
    lpublish=.false.
    xpage=19.4
    ypage=28.
    xgap=0.6
    ygap=0.4      !superpage size & margins
    xpan=xpage-2.*xgap
    ypan=(ypage-2.*ygap)/3.      !1 column, 3 lines
    call psetc('SUPER_PAGE_FRAME','ON')
    call psetc('WORKSTATION_1','PS_COL')
  case('EPS')

    call psetc('WORKSTATION_1','PS_COL')   ! MF a4 driver
    lpublish=.true.
    xpage=21.
    ypage=29.
    xgap=0.6
    ygap=ypage/3. !superpage size & margins
    xpan=xpage-2.*xgap
    ypan=ypage-2.*ygap          !1 panel per page
    call psetc('SUPER_PAGE_FRAME','OFF')
    call psetc('WORKSTATION_1','PS_COL')
  case default

    call abor1('plotsoft: unknown plot layout')

    ! add your own layout here and reset clayout to A4, A3 or EPS.
end select

call psetc('PS_FILE_NAME','PS')
call psetr('SUPER_PAGE_X_LENGTH',xpage)
call psetr('SUPER_PAGE_Y_LENGTH',ypage)

! Loop on soft stats. Each stat is in a new page, with its own
! legend and title. The layout depends on the stat kind.

if (lpublish) then
  call psetc('PAGE_FRAME','OFF')
else
  call psetc('PAGE_FRAME','ON')
endif

call psetc('PAGE_FRAME_COLOUR','RED')
call psetc('PAGE_ID_LINE','OFF')


llfirstplot=.true.

loopstat : do js=1,insdef

  ipoptot=sum(sta(js)%pop(:,:,:,:))
  if(loverlay) then
    is2=ipointer_set2(js)
    if (is2.gt.0) ipoptot=max(ipoptot,sum(sta2(is2)%pop(:,:,:,:)))
  else
    is2=js
  endif
  if ( .not.lplotglobal .and. sta(js)%areatag == 'GLOBE' ) then
    print*, 'plotsoft: Not Plotting GLOBE stats no.',js
    cycle
  endif
  if ( (ipoptot==0).and. .not.(lplotempty) ) then
    !!print*, 'plotsoft: No data. SKIPPING plot for soft stat no.',js
    cycle
  endif

  ! First, make cplot comment strings :
  !locate names of type (1st), param (1st), instrum (1st), area, flagsel name
  !then convert into (type,area comment) unless comment is user-provided
  !and param, intrum, flagsel string

  ityp=sta(js)%typ(1)
  ctyp='??type?? '
  do jk=1,size(isubtypcode,dim=1)
    if (isubtypcode(jk,ndatabase)==ityp) ctyp=csubtypname(jk)
  enddo
  if (sta(js)%nbtyp>1) ctyp=trim(ctyp)//'...'
  ipar=sta(js)%par(1)
  cpar='??param??? ' 
  if (sta(js)%irhum) then
    cpar='rh (based on T and q measurements)'
  else
    do jk=1,size(iparcode,dim=1)
      if (iparcode(jk,ndatabase)==ipar) cpar=cpartag(jk)
    enddo
  endif
  cins=''
  cinsx=''
  ! Allow printing text for up to iprinst instruments
  iprinst=2
  do ji=1,min(iprinst,sta(js)%nbins)
    iins=sta(js)%instrum(ji)
    do jk=1,size(iinstcode)
      if (iinstcode(jk)==iins) cinsx=cinstname(jk)
    enddo
    if (ji==1) then
      cins=trim(cinsx)
    elseif (ji==2 .and. sta(js)%nbins==2) then
      cins=trim(cins)//' and '//trim(cinsx)
    else
      cins=trim(cins)//', '//trim(cinsx)
    endif
  enddo
  if (sta(js)%nbins>iprinst) cins=trim(cins)//'...'
  if (sta(js)%areatag=='??? ') then
    write(carea,'(''  areaNSEW='',i4,''/'',i4,''/'',i4,''/'',i4)' ) &
   nint(sta(js)%north),nint(sta(js)%south),nint(sta(js)%east),nint(sta(js)%west)
  else
    carea=sta(js)%areatag
  endif
  if ((sta(js)%vmin/=-abs(rindef)).or.(sta(js)%vmax/=abs(rindef))) then
    if (ipar==12062 .or. ipar==12063 .or. ityp==250) then
      write(clayer,'('' channel range='',i6,''/'',i6)' ) &
       nint(sta(js)%vmin),nint(sta(js)%vmax)
    else
      write(clayer,'('' layer='',i6,''/'',i6)' ) &
       nint(sta(js)%vmin),nint(sta(js)%vmax)
    endif
    carea=trim(carea)//clayer
  endif
     
  ! WARNING : these tests must be kept consistent with updsoft
  select case(sta(js)%flagsel)
    case(1,21)
      cflagsel='active'
    case(2,22)
      cflagsel='all'
    case(3,23)
      cflagsel='not active'
    case(4,24)
      cflagsel='best active'
    case(5,25)
      cflagsel='used'
    case(6,26)
      cflagsel='varqc-rejected'
    case(7,27)
      cflagsel='blacklisted'
    case(8,28)
      cflagsel='failed'
    case(9,29)
      cflagsel='passed fg check'
    case(10,30)
      cflagsel='not rejected'
    case(11,31)
      cflagsel='active and passive'
    case default
      cflagsel='(unknown flag filter)'
  end select
  if (sta(js)%flagsel >= 21 .and. sta(js)%flagsel <= 31) then
    cflagsel=trim(cflagsel)//' +/-1h30'
  endif

  if (sta(js)%comment=='') then
    ctypar=ctyp
  else
    ctypar=sta(js)%comment
  endif

  if (sta(js)%ispeed) then
    ctypar=trim(ctypar)//'speed  '//trim(carea)
  elseif (sta(js)%isvect) then
    ctypar=trim(ctypar)//'vector  '//trim(carea)
  else
    ctypar=trim(ctypar)//'  '//trim(carea)
  endif
  cpif=trim(cflagsel)//' '//trim(cpar)//' '//trim(cins)

  ! Then, branch to the appropriate specific plot routine.
  ! The layout is done manually because MAGICS just doesn't cut it.

  ! determine size of this plot, next plot  and initial position
  xsize=xpan
  ysize=ypan
  if (sta(js)%kind==3) xsize=xpan/2.
  if (sta(js)%kind==4) then
    xsize=0.
    ysize=0.
  endif

  if (js<insdef) then
    xnext=xpan
    ynext=ypan
    if (sta(js+1)%kind==3) xnext=xpan/2.
    if (sta(js+1)%kind==4) then
      xnext=0. 
      ynext=0.
    endif
  else
    xnext=0.
    ynext=0.
  endif

  if (llfirstplot) then
    xpos=xgap
    ypos=ypage-ygap-ysize   ! start of plot
    if (clayout=='A3') ypos=ypage-ygap-ypan  ! always allow max panel height
    llfirstplot=.false.
  endif
  call psetr('PAGE_X_LENGTH',xsize)
  call psetr('PAGE_Y_LENGTH',ysize)
  call psetr('PAGE_X_POSITION',xpos)
  call psetr('PAGE_Y_POSITION',ypos)

  lloverlay_save=loverlay
  loverlay=loverlay .and. is2 > 0

  llairs=.false.
  lliasi=.false.
  if  (iins==78411) then
    llairs=.true.
  elseif  (iins==416) then
    lliasi=.true.
  endif 
  llplotbias= (lplotbias .and. .not.(llairs.or.lliasi)) .or. (lplotairsbias .and. (llairs.or.lliasi))
  select case (sta(js)%kind)
    case(1)
      !!print*, 'plotsoft: generate rms plot for soft stat no.',js
      call plotrms(js,is2,xsize,ysize,ctypar,cpif,lpublish,llairs,lliasi,llplotbias)
      call pnew('PAGE')
    case(2)
      !!print*, 'plotsoft: generate histogram plot for soft stat no.',js
      call plothis(js,is2,xsize,ysize,ctypar,cpif,lpublish,llairs,lliasi,lplothistbias)
      call pnew('PAGE')
    case(3)
      !!print*, 'plotsoft: generate usage chart plot for soft stat no.',js
      call plotusage(js,is2,xsize,ysize,ctypar,cpif,lpublish,llairs,lliasi,llplotbias)
      call pnew('PAGE')
    case(4)
      ! Nothing to plot for obs listing
    case(5)
      !!print*, 'plotsoft: generate timeprofile plot for soft stat no.',js
      call plotime(js,is2,xsize,ysize,ctypar,cpif,lpublish,llairs,lliasi,llplotbias)
      call pnew('PAGE')
    case(6)
      !!print*, 'plotsoft: generate autocov plot for soft stat no.',js
      call plotcov(js,xsize,ysize,ctypar,cpif,lpublish,llairs,lliasi,llplotbias)
      call pnew('PAGE')
    case(7)
      !!print*, 'plotsoft: pagebreak'
      xsize=0.
      ysize=0.
      if (clayout=='A3') then
        xpos=xgap
        ypos=ypage-ygap-ypan
      elseif (clayout=='A4') then
        ypos=ypage-ygap-ypan
      endif
      call pnew('SUPER_PAGE')
    case default
      call abor1('Error plotsoft: stat kind not implemented.')
  end select
  loverlay=lloverlay_save

  ! flush page and move to next position
  if (clayout=='A3') then         ! move row by row
    xpos=xpos+xsize 
    if (xpos+xnext>xpage) then   ! time to change row
      xpos=xgap
      ypos=ypos-ypan ! assume fixed row height
      if (ypos<0.) then ! time to change page
        ypos=ypage-ygap-ypan
        call pnew('SUPER_PAGE')
      endif
    endif
  elseif (clayout=='A4') then     ! move column by column
    ypos=ypos-ysize
    if (ypos<0.) then ! time to change page
      ypos=ypage-ygap-ypan
      call pnew('SUPER_PAGE')
    endif
  elseif (clayout=='EPS') then    ! no move, change page
    call pnew('SUPER_PAGE')
  endif

enddo loopstat

!meteofr! call penqi('USER_PAGE_CONTROL',lastsegment)
call pclose

end

 
