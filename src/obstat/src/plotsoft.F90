subroutine plotsoft

   ! Plot the soft stats using Magics to a Postscript file

   ! Modifications
   !  20080215 P. Poli         Add support for IASI
   !  20080425 P. Poli         Add support for RADAR
   !  201101   M. DAHOUI       Upgrade to Magics++
   !  201101   D. Puech        Add some security initialisations and checks
   !  201111   M. DAHOUI       Add support to CrIS

use globvar
use obsdata
use statsoft
use bufrcodes
use general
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
character clqi*100           ! plot comment string with quality indicators for SATOB
character clrange*100        ! plot comment string with obs range limiters
character ctyp*50,carea*80,cpar*50,cins*128,cinsx*50,cflagsel*50,clayer*30
character clstream*50
character (len=9), allocatable :: cbinlower(:) ! pressure or bin name string
character (len=9), allocatable :: cbinupper(:) ! pressure or bin name string
                           ! work strings:type,area,param,inst,flagsel names
logical lpublish             ! to activate EPS publishing options
                             ! i.e. no frames, no title, one plot per A4 page
logical lreportype           ! .true. if the reportype is used to indicate the instrument code
integer js,jk,ityp,ipar,iins,ipoptot,is2,ji,iprinst,ii,jhsris,ihsris,nhsrispanels,jhsris_step
integer ibufrtyp,ibufrpar,jj,isb,istream,nbtot
logical lloverlay_save, llfirstplot
logical llairs, lliasi, llcris, llplotbias, llqi1found, llpreslayer, llbufr
real zbin


if (myproc > 1) return
if (insdef==0) return
print*, '-----------------------------------------------------------------'
print*, '--------- Produce plot of soft stats ----------------------------'

llbufr=(cobsformat=='BUFR')

      ! Select type of layout
      ! & Preset plot size for each plot type.

call popen

!!meteofr!! call pseti('USER_PAGE_CONTROL',mysegnr)

call psetc('LAYOUT','POSITIONAL')
! Map clayout to ps_device
select case(clayout)
  case('A3')

    call psetc('ps_device','ps_a3') ! MF a3 driver
    lpublish=.false.
    xpage=41.9
    ypage=29.6
    xgap=0.4
    ygap=0.4        !superpage size & margins
    xpan=(xpage-2.*xgap)/3.
    ypan=(ypage-2.*ygap)/4.  !4 lines, 3 columns
    call psetc('SUPER_PAGE_FRAME','ON')
  case('A4')

    call psetc('ps_device','ps_a4')    ! MF a4 driver
    lpublish=.false.
    xpage=20.9 
    ypage=29.6
    xgap=0.6
    ygap=0.6      !superpage size & margins
    xpan=xpage-2.*xgap
    ypan=(ypage-2.*ygap)/3.      !1 column, 3 lines
    call psetc('SUPER_PAGE_FRAME','ON')
    call psetc('ps_device','ps_a4')
  case('EPS')

    call psetc('ps_device','ps_a4')   ! MF a4 driver
    lpublish=.true.
    xpage=21.
    ypage=29.
    xgap=0.6
    ygap=ypage/3. !superpage size & margins
    xpan=xpage-2.*xgap
    ypan=ypage-2.*ygap          !1 panel per page
    call psetc('SUPER_PAGE_FRAME','OFF')
    call psetc('ps_device','ps_a4')
  case default

    call abor1('plotsoft: unknown plot layout')

    ! add your own layout here and reset clayout to A4, A3 or EPS.
end select

call psetc('PS_FILE_NAME','ps')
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
nbtot=0

loopstat : do js=1,insdef
  if (index(sta(js)%comment,'NEWSTATB') .ge. 1) cycle loopstat
  iins=max(sta(js)%instrum(1),sta(js)%reportype(1))
  llairs=(iins==78411 .or. iins==120010000)
  lliasi=(iins==416 .or. iins==110010000 .or. iins==316 .or. iins==110020000)
  llcris=(iins==22427 .or. iins==360010000)
  jhsris_step=1
  if (hsris_band_split .and. (llairs .or. lliasi .or. llcris)) then
    nhsrispanels=4
    if (llairs .and. lplotairsbias) jhsris_step=4
    if (lliasi .and. lplotiasibias) jhsris_step=4
    if (llcris .and. lplotcrisbias) jhsris_step=4
  else
    nhsrispanels=1
  endif

loophsris1 : do ihsris=1,nhsrispanels    ! 4 bands
loophsris2 : do ii=1,2                   ! separate bias correction for AIRS/IASI

  jhsris=ihsris+(ii-1)*jhsris_step


  ipoptot=sum(sta(js)%pop(:,:,:,:))
  if (nbtot .lt. 0) nbtot=1
  nbtot=nbtot+ipoptot
  if(loverlay) then
    is2=ipointer_set2(js)
    if (is2.gt.0) ipoptot=max(ipoptot,sum(sta2(is2)%pop(:,:,:,:)))
  else
    is2=js
  endif
  if ( .not.lplotglobal .and. sta(js)%areatag == 'GLOBE' ) then
    !!print*, 'plotsoft: Not Plotting GLOBE stats no.',js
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

  if (.not.lodbstat) then
    ndatabase=1 ! format def bufr cstatinFname
  else
    ndatabase=2 ! format def odb
  endif
  ityp=sta(js)%typ(1)
  ibufrtyp=sta(js)%bufrtyp(1)
  ctyp='??type?? '
  do jk=1,size(isubtypcode,dim=1)
    if (isubtypcode(jk,ndatabase)==ityp) ctyp=csubtypname(jk)
  enddo
  if (sta(js)%nbtyp>1) ctyp=trim(ctyp)//'...'
  ipar=sta(js)%par(1)
  ibufrpar=sta(js)%bufrpar(1)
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
  iprinst=99
  if (sta(js)%iswild) iprinst=1
  do ji=1,min(iprinst,sta(js)%nbins)
    lreportype=(sta(js)%instrum(ji)==-1)
    if (lreportype) then
      iins=sta(js)%reportype(ji)
    else
      iins=sta(js)%instrum(ji)
    endif
    if ( any(ityp==(/35,36,37/)) ) then
      if (iins==999) then
        cinsx=''
      else
        if (iins<1000) then
          write(cinsx,'(i3)') iins
        else
          write(cinsx,'(i8)') iins
        endif
      endif
    else
      if (lreportype) then
        do jk=1,size(iireporttype)
         if (iireporttype(jk)==int(iins/10000)) cinsx=reporttype_desc(jk)
        enddo
      else
        do jk=1,size(iinstcode)
         if (iinstcode(jk)==iins) cinsx=cinstname(jk)
        enddo
      endif
    endif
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
    llpreslayer=.false.
    if (.not.llbufr.and.sta(js)%par(1)==119 .or. &
         llbufr.and.(sta(js)%par(1)==12062.or.sta(js)%par(1)==12063) &
         .or. ityp==250) then    ! Tb rms
      if (nint(sta(js)%vmin)==nint(sta(js)%vmax)) then
        if (nint(sta(js)%vmax)<100) then
          write(clayer,'(''   Channel='',i2)' ) nint(sta(js)%vmin)
        else
          write(clayer,'(''   Channel='',i6)' ) nint(sta(js)%vmin)
        endif
      else
        if (nint(sta(js)%vmax)<100) then
          write(clayer,'(''   Channel range='',i2,''/'',i2)' ) &
           nint(sta(js)%vmin),nint(sta(js)%vmax)
        else
          write(clayer,'(''   Channel range='',i6,''/'',i6)' ) &
           nint(sta(js)%vmin),nint(sta(js)%vmax)
        endif
      endif
    else

      if (ibufrtyp==206) then
        ! If required for ozone we write layer number, not pressure value
        if (allocated(cbinlower)) deallocate(cbinlower)
        allocate(cbinlower(isatpnbids))
        cbinlower(:)=' '
        if (allocated(cbinupper)) deallocate(cbinupper)
        allocate(cbinupper(isatpnbids))
        cbinupper(:)=' '
        do jj=1,isatpnbids
          if (isatpinstrid(jj)==iins) then
            if (isatpparam(jj)==ibufrpar .or. isatpparam(jj)==99999) then
              llpreslayer=.true.
              isb=isatpbin(jj)
              if (isb < 1 .or. isb > isatpnbids) call abor1('plotsoft: Illegal preslayer bin')
              zbin=satplower(jj)
              if (abs(zbin-nint(zbin))<0.01) then
                write(cbinlower(isb),'(I6)') nint(zbin)
              else
                write(cbinlower(isb),'(F8.1)') zbin
              endif
              zbin=satpupper(jj)
              if (abs(zbin-nint(zbin))<0.01) then
                write(cbinupper(isb),'(I6)') nint(zbin)
              else
                write(cbinupper(isb),'(F8.1)') zbin
              endif
            endif
          endif
        enddo
      endif
  
      if (nint(sta(js)%vmin)==nint(sta(js)%vmax)) then
        if (nint(sta(js)%vmin)<100) then
          write(clayer,'(''   Layer='',i2)' ) nint(sta(js)%vmin)
        else
          write(clayer,'(''   Layer='',i6)' ) nint(sta(js)%vmin)
        endif
      else
        if (nint(sta(js)%vmax)<100) then
          write(clayer,'(''   Layers='',i2,''-'',i2)' ) &
           nint(sta(js)%vmin),nint(sta(js)%vmax)
        else
          write(clayer,'(''   Layers='',i6,''-'',i6)' ) &
           nint(sta(js)%vmin),nint(sta(js)%vmax)
        endif
      endif
    endif
    carea=trim(carea)//clayer

    if (llpreslayer) then
      carea=trim(carea)//'  (' // trim(cbinlower(nint(sta(js)%vmin))) &
        & //' - ' // trim(cbinupper(nint(sta(js)%vmax))) // ' Pa )' 
    endif
    if (allocated(cbinlower)) deallocate(cbinlower)
    if (allocated(cbinupper)) deallocate(cbinupper)

  endif
     
  ! WARNING : these tests must be kept consistent with updsoft
  select case(sta(js)%flagsel(1))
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
    case(12,32)
      cflagsel='good data'
    case(13,33)
      cflagsel='fg rejected but not bl'
    case(14)
      cflagsel='not blacklisted'
    case default
      write(cflagsel,'(a,i3,a)') '(flag filter:',sta(js)%flagsel(1),')'
  end select
  if (sta(js)%flagsel(1) >= 21 .and. sta(js)%flagsel(1) <= 33) then
    cflagsel=trim(cflagsel)//' +/-1h30'
  endif

  if (sta(js)%comment=='') then
    ctypar=ctyp
  else
    ctypar=sta(js)%comment
  endif

  if (sta(js)%nbstreams>0) then
    do jj=1,sta(js)%nbstreams
      istream=sta(js)%streams(jj)
      if (allocated(idatastreamcode)) then
        do jk=1,size(idatastreamcode)
          if (idatastreamcode(jk)==istream) &
           & ctypar=trim(cdatastreamname(jk))// ' ' // trim(ctypar)
        enddo
      else
        write(clstream,'(A,I1)') 'Stream',istream
        ctypar=trim(clstream)//' ' //ctypar
      endif
    enddo
  endif
  if (sta(js)%ispeed) then
    ctypar=trim(ctypar)//'speed  '//trim(carea)
    cpif=trim(cflagsel)//' wind data '//trim(cins)
  elseif (sta(js)%idirec) then
    ctypar=trim(ctypar)//'direction  '//trim(carea)
    cpif=trim(cflagsel)//' wind data '//trim(cins)
  elseif (sta(js)%isvect) then
    ctypar=trim(ctypar)//'vector  '//trim(carea)
    cpif=trim(cflagsel)//' wind data '//trim(cins)
  else
    ctypar=trim(ctypar)//'  '//trim(carea)
    cpif=trim(cflagsel)//' '//trim(cpar)//' '//trim(cins)
  endif

  if (sta(js)%obsrange) then
    if (abs(sta(js)%lowerrange*10.-nint(sta(js)%lowerrange*10.))<0.001) then
      write(clrange,'( ''    Stats for obs values in range: ['',g8.1,'' ;'',g8.1,''['' )' ) &
       sta(js)%lowerrange,  sta(js)%upperrange
    else
      write(clrange,'( ''    Stats for obs values in range: ['',g12.5,'' ;'',g12.5,''['' )' ) &
       sta(js)%lowerrange,  sta(js)%upperrange
    endif
    cpif=trim(cpif)//trim(clrange)
  endif

  if (sta(js)%qi1limits(1)/=0. .or. sta(js)%qi1limits(2)/=100.) then
    write(clqi,'( ''  QI with fg: ['',f5.1,'' ;'',f5.1,'']'' )' ) &
       sta(js)%qi1limits(1),  sta(js)%qi1limits(2) 
    cpif=trim(cpif)//trim(clqi)
    llqi1found=.true.
  else
    llqi1found=.false.
  endif

  if (sta(js)%qi3limits(1)/=0. .or. sta(js)%qi3limits(2)/=100.) then
    write(clqi,'( ''  QI without fg: ['',f5.1,'' ;'',f5.1,'']'' )' ) &
       sta(js)%qi3limits(1),  sta(js)%qi3limits(2) 
    if (llqi1found) cpif=trim(cpif)//'   and '
    cpif=trim(cpif)//trim(clqi)
  endif

  if (sta(js)%pclear(1)/=0. .or. sta(js)%pclear(2)/=100.) then
    write(clqi,'( ''   Percentage of clear pixels: ['',f5.1,'' ;'',f5.1,'']'' )' ) &
       sta(js)%pclear(1),  sta(js)%pclear(2) 
    cpif=trim(cpif)//trim(clqi)
  endif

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

  if ((lliasi .or. llcris .or. llairs) .and. (.not.any(sta(js)%itm==18) .and. .not.any(sta(js)%itm==28)) .and. ii >1) then
    loverlay=lloverlay_save
    cycle
  elseif (.not. lliasi .and. .not.llairs .and. .not.llcris .and. ii >1) then
    loverlay=lloverlay_save
    cycle
  elseif (llairs .and. .not.lplotairsbias .and. ii>1) then
    loverlay=lloverlay_save
    cycle
  elseif (lliasi .and. .not.lplotiasibias .and. ii>1) then
    loverlay=lloverlay_save
    cycle
  elseif (llcris .and. .not.lplotcrisbias .and. ii>1) then
    loverlay=lloverlay_save
    cycle
  endif
  llplotbias=((lplotbias .and. .not.(llairs.or.lliasi.or.llcris)) .or. &
             (lplotairsbias .and. llairs) .or. (lplotiasibias .and. lliasi) .or. &
             (lplotcrisbias .and. llcris))
  select case (sta(js)%kind)
    case(1)
      if (iverb>2) print*, 'plotsoft: generate rms plot for soft stat no.',js
      call plotrms(js,is2,xsize,ysize,ctypar,cpif,lpublish,llairs,lliasi,llcris,llplotbias,jhsris)
      call pnew('PAGE')
    case(2)
      if (iverb>2) print*, 'plotsoft: generate histogram plot for soft stat no.',js
      call plothis(js,is2,xsize,ysize,ctypar,cpif,lpublish,llairs,lliasi,llcris,lplothistbias,loghistogram)
      call pnew('PAGE')
    case(3)
      if (iverb>2) print*, 'plotsoft: generate usage chart plot for soft stat no.',js
      call plotusage(js,is2,xsize,ysize,ctypar,cpif,lpublish,llairs,lliasi,llcris,llplotbias)
      call pnew('PAGE')
    case(4)
      ! Nothing to plot for obs listing
    case(5)
      if (iverb>2) print*, 'plotsoft: generate timeprofile plot for soft stat no.',js
      call plotime(js,is2,xsize,ysize,ctypar,cpif,lpublish,llairs,lliasi,llcris,llplotbias)
      call pnew('PAGE')
    case(6)
      if (iverb>2) print*, 'plotsoft: generate autocov plot for soft stat no.',js
      call plotcov(js,xsize,ysize,ctypar,cpif,lpublish,llairs,lliasi,llcris,llplotbias)
      call pnew('PAGE')
    case(7)
      if (iverb>2) print*, 'plotsoft: pagebreak'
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


enddo loophsris2
enddo loophsris1
enddo loopstat

!meteofr! call penqi('USER_PAGE_CONTROL',lastsegment)
if( nbtot.gt.0) call pclose

end

 
