subroutine plotrmsbias(js,js2,inbin,cbin,zvaly,ztop,zbot,ztick,xdim,ydim, &
                       yamtitle,xampop,zgap,ldairs,ldiasi,lgps,lradarwindelvaz, &
                       ldplotbias,ldplotchannel,ldplotchannel2)

   ! Generate the 'bias' part of a classic rms plot for stat no.js

  ! Modifications (starting with cycle 33t0)
  ! 20080212 P. Poli         Add support for plotting sqrt of diagnostics
  ! 20080214 P. Poli         Fix bug when plotting overlay symbols
  ! 20080215 P. Poli         Add support for IASI
  ! 20080416 P. Poli         Add support for RADAR WIND

use globvar
use general
use obsdata
use statsoft
use bufrcodes

implicit none

integer, intent(in) :: js,js2   ! index of soft stat to plot
integer, intent(in) :: inbin    ! number of vertical bins
character (len=7), intent(in) :: cbin(inbin) ! pressure or bin name string
real, intent(in) :: ztop,zbot   ! top and bottom vertical limits
real, intent(in) :: ztick       ! tick interval for vertical 
real, intent(in) :: zvaly(inbin)    ! y-axis values (computed by plotrms)
real zvalx(inbin)               ! x-axis values (computed here)
real, intent(in) :: xdim,ydim  ! dimension of allocated plot page
real, intent(in) :: yamtitle   ! amount of Y space dedicated to title
real, intent(in) :: xampop     ! amount of X space dedicated to population
real, intent(in) :: zgap       ! amount of x & y space used as margin
logical, intent(in) :: ldairs  ! True if AIRS data is plotted
logical, intent(in) :: ldiasi  ! True if IASI data is plotted
logical, intent(in) :: lgps    ! True if GPS data is plotted
logical, intent(in) :: lradarwindelvaz ! True if radar wind by azimuth and elevation is plotted
logical, intent(in) :: ldplotbias    ! True if bias curves are plotted
logical, intent(in) :: ldplotchannel(inbin)  ! True if channels are included in plot
logical, intent(in) :: ldplotchannel2(inbin) ! True if channels are included in plot(overlay)

real zval,xmin,xmax,xint,xunit    ! min,max,interval,unit for x-axes
integer, parameter :: itmpop=1    ! item from which the population is printed
logical lisol                     ! true if any data is isolated
logical lscale                    ! plot scaled x-units
character (len=8) :: cscale       ! Text unit for x-axis
logical llbufr,llsquareroot,llsquarerootfound
integer jp,jp2,jitm,ipop,ipb,ipa,ipopb,ipopa,ival
integer ithick1, ithick2 ! Thickness of lines: general and AIRS
character (len=10) clplstyle1,clplstyle2 ! Style of lines: general and AIRS
character (len=15) clplcolour1,clplcolour2 ! Style of lines: general and AIRS
character (len=8) chaxiscolour
real xminactual,xmaxactual
real zvalxzero(2),zvalyzero(2)     ! zero line 

!if (size(zvaly)/=inbin) call abor1('ERROR plotrmsbias: bad arg dim of zvaly')

             ! Find absolute min and max values for x-axis definition

xmin=0.
xmax=0.
llsquarerootfound=.false.
do jitm=1,sta(js)%nbitm
  llsquareroot=.false.
  if ((sta(js)%itm(jitm)==18 .or. (sta(js)%itm(jitm)==21)).and..not.ldplotbias) cycle
  if (sta(js)%itm(jitm)==8 .and..not.lplotobs) cycle
  if (ifbkloc(sta(js)%itm(jitm))==isigoest.or. &
   &  ifbkloc(sta(js)%itm(jitm))==isigbest.or. &
   &  ifbkloc(sta(js)%itm(jitm))==isigaest) llsquareroot=.true.
  do jp=1,inbin
    ipop=sta(js)%pop(jp,1,1,jitm)
    if (lradarwindelvaz) then
      ipop=0
      DO jp2=1,sta(js)%nbbin2
        IF (sta(js)%pop(jp,jp2,1,jitm) >= 1) &
          ipop=ipop+sta(js)%pop(jp,jp2,1,jitm)
      ENDDO
    ENDIF
    if (ipop>=minpop .and. ipop>0 .and. ldplotchannel(jp)) then
      zval=sta(js)%stat(jp,1,1,jitm,idxavg)/float(ipop)
      if (llsquareroot) zval=sqrt(max(zval,0.))
      if (lradarwindelvaz) then
        zval=0.
        ival=0
        DO jp2=1,sta(js)%nbbin2
          IF (sta(js)%pop(jp,jp2,1,jitm) >= 1) THEN
            zval=zval+sta(js)%stat(jp,jp2,1,jitm,idxavg)/float(sta(js)%pop(jp,jp2,1,jitm))
            ival=ival+1
          ENDIF
        ENDDO
        if (ival>=1) zval=zval/float(ival)
      endif
      xmin=min(xmin,zval)
      xmax=max(xmax,zval)
    endif
  enddo
  llsquarerootfound=llsquarerootfound.or.llsquareroot
enddo
             ! Take overlay field values into account
if (loverlay) then
  do jitm=1,sta2(js2)%nbitm
    llsquareroot=.false.
    if ((sta(js)%itm(jitm)==18 .or. (sta(js)%itm(jitm)==21)).and..not.ldplotbias) cycle
    if (sta(js)%itm(jitm)==8 .and..not.lplotobs) cycle
    if (ifbkloc(sta(js)%itm(jitm))==isigoest.or. &
     &  ifbkloc(sta(js)%itm(jitm))==isigbest.or. &
     &  ifbkloc(sta(js)%itm(jitm))==isigaest) llsquareroot=.true.
    do jp=1,inbin
      ipop=sta2(js2)%pop(jp,1,1,jitm)
      if (lradarwindelvaz) then
        ipop=0
        DO jp2=1,sta2(js2)%nbbin2
          IF (sta2(js2)%pop(jp,jp2,1,jitm) >= 1) &
            ipop=ipop+sta2(js2)%pop(jp,jp2,1,jitm)
        ENDDO
      ENDIF
      if (ipop>=minpop .and. ipop>0 .and. ldplotchannel2(jp)) then
        zval=sta2(js2)%stat(jp,1,1,jitm,idxavg)/float(ipop)
        if (llsquareroot) zval=sqrt(max(zval,0.))
        if (lradarwindelvaz) then
          zval=0.
          ival=0
          DO jp2=1,sta2(js2)%nbbin2
            IF (sta2(js2)%pop(jp,jp2,1,jitm) >= 1) THEN
              zval=zval+sta2(js2)%stat(jp,jp2,1,jitm,idxavg)/float(sta2(js2)%pop(jp,jp2,1,jitm))
              ival=ival+1
            ENDIF
          ENDDO
          if (ival>=1) zval=zval/float(ival)
        endif
        xmin=min(xmin,zval)
        xmax=max(xmax,zval)
      endif
    enddo
  enddo
endif
if (xmin==xmax) xmax=xmin+0.9 ! security
xmax=max(abs(xmin),abs(xmax))
xmin=-xmax             ! make sure the bias interval is symmetric around zero

xminactual=xmin
xmaxactual=xmax

call defaxis(xmin,xmax,xint,xunit)

   ! option to override axes with hard-coded values that depend on obs encoding
llbufr=(cobsformat=='BUFR')

if (lfixaxes) then            ! option to override axes with hard-coded values.
  if (.not.llbufr.and.((sta(js)%par(1)==3).or.(sta(js)%par(1)==4).or. &
     (sta(js)%par(1)==112) ) .or. &
      llbufr.and.((sta(js)%par(1)==11003).or.(sta(js)%par(1)==11004).or.&
        (sta(js)%par(1)==11012)) ) then   ! wind bias
    xmin=-4.
    xmax=4.
    xint=1.
  elseif (sta(js)%typ(1)==187) then  ! DWL LOS wind speed
    xmin=-4.                                     
    xmax=4.
    xint=1.
  elseif (.not.llbufr.and.sta(js)%par(1)==1 .or. &
          llbufr.and.sta(js)%par(1)==10195) then  ! geop bias
    xmin=-50.                                     
    xmax=50.
    xint=10.
  elseif (sta(js)%irhum) then            ! Relative humidity bias[%]
    xmin=-15.
    xmax=15.
    xint=5.
  elseif (.not.llbufr.and.sta(js)%par(1)==2 .or. &
          llbufr.and.sta(js)%par(1)==12001) then    ! T bias
    xmin=-2.
    xmax=2.
    xint=0.5
  elseif (lgps) then
    xmin=-3.
    xmax=3.
    xint=1.
  elseif (sta(js)%par(1)==195) then     ! radar wind
    xmin=-4.
    xmax=4.
    xint=1.
  elseif (ldairs.or.ldiasi) then  ! AIRS or IASI Tb bias
    if (MOD(sta(js)%flagsel,20)==5.or.MOD(sta(js)%flagsel,20)==10.or.MOD(sta(js)%flagsel,20)==11) then 
      xmin=-1.                            ! AIRS or IASI used or cloud cleared
      xmax=1.
      xint=0.2
    elseif (MOD(sta(js)%flagsel,20)==9) then
      xmin=-4.                           ! limits for data passing fg check
      xmax=4.
      xint=1.0
    else           
      xmin=-25.                           ! AIRS or IASI cloudy data limits
      xmax=5.
      xint=5.0
    endif
  elseif (.not.llbufr.and.sta(js)%par(1)==119 .or. &
          llbufr.and.sta(js)%par(1)==12062) then    ! Tb bias
    if (sta(js)%instrum(1)/1000 == 24) then
      xmin=-2.                ! SSM/I's are in the 24x range
      xmax=2.
      xint=0.5
    else
      xmin=-1.                             ! NOAA, METEOSAT
      xmax=1.
      xint=0.2
    endif
  elseif (.not.llbufr.and.sta(js)%par(1)==7 .or. &
          llbufr.and.sta(js)%par(1)==13001) then    ! q bias
    xmin=-0.0006
    xmax=0.0006
    xint=0.0003
  elseif (.not.llbufr.and.(sta(js)%par(1)==29.or.sta(js)%par(1)==58)) then ! RH bias
    xmin=-0.5
    xmax=0.5
    xint=0.1
  elseif (llbufr.and.(sta(js)%par(1)==13193.or.sta(js)%par(1)==13192)) then    ! RH bias
    xmin=-50
    xmax=50.
    xint=10.
  endif
endif

chaxiscolour='BLACK'
if (lfixflex) then

  ! If some values fall outside the fixed plotting ranges change the
  ! scale and plot them red to make people aware of this

  if (xminactual.lt.xmin .or. xmaxactual.gt.xmax) then
    xmin=xminactual
    xmax=xmaxactual
    call defaxis(xmin,xmax,xint,xunit)
    chaxiscolour='RED'
  endif
endif

!Plot scaled x-variable as default. Ignore if scaling is 1.
if (xunit==1.) then
  lscale=.false.
else
  lscale=.true.
  xmin=xmin/xunit
  xmax=xmax/xunit
  xint=xint/xunit
endif

if (llsquarerootfound) xmin=0.

!  Shrink X space by a bit more than xdim*zgap, Y space by 2*ydim*zgap .

call pnew('SUBPAGE')
call psetc('SUBPAGE_FRAME','OFF')
call psetc('SUBPAGE_FRAME_COLOUR','BLACK')
call psetr('SUBPAGE_X_LENGTH',xdim*(1.-xampop)/2.-1.1*xdim*zgap )
call psetr('SUBPAGE_X_POSITION',xdim-xdim*(1.-xampop)/2.+0.1*xdim*zgap )
call psetr('SUBPAGE_Y_LENGTH',ydim*(1.-yamtitle)-2.*ydim*zgap )
call psetr('SUBPAGE_Y_POSITION',ydim*zgap )
call psetc('SUBPAGE_MAP_PROJECTION','NONE')
! horizontal axis = from zero to param value
call psetc('AXIS_ORIENTATION','HORIZONTAL')
call psetc('AXIS_POSITION','BOTTOM')
call psetc('AXIS_TITLE','OFF')
call psetc('AXIS_LINE', 'ON')
call psetc('AXIS_TICK', 'ON')
call psetc('AXIS_TICK_LABEL','ON')
call psetr('AXIS_MIN_VALUE',xmin)
call psetr('AXIS_MAX_VALUE',xmax)
if (xmin<-999.9 .or. xmax > 9999.9 ) then
  call psetc('AXIS_TICK_LABEL_FORMAT','(F6.0)')
else
  call psetc('AXIS_TICK_LABEL_FORMAT','(AUTOMATIC)')
endif
call psetc('AXIS_TICK_LABEL_TYPE','NUMBER')
call psetr('AXIS_TICK_INTERVAL',xint)
call psetr('AXIS_TICK_LABEL_HEIGHT',ydim*zgap/5. )
call psetc('AXIS_LINE_COLOUR',chaxiscolour)
call psetc('AXIS_GRID_COLOUR',chaxiscolour)
call psetc('AXIS_TITLE_COLOUR',chaxiscolour)
call psetc('AXIS_MINOR_TICK_COLOUR',chaxiscolour)
call psetc('AXIS_TICK_LABEL_COLOUR',chaxiscolour)
call paxis
! the graph title is made with an invisible axis at the top
call psetc('AXIS_ORIENTATION','HORIZONTAL')
call psetc('AXIS_POSITION','TOP')
call psetc('AXIS_TITLE','ON')
call psetc('AXIS_LINE', 'OFF')
call psetc('AXIS_TICK', 'OFF')
call psetc('AXIS_TICK_LABEL','OFF')
call psetr('AXIS_TITLE_HEIGHT',ydim*zgap/3.)
if (sta(js)%ispeed) then
  call psetc('AXIS_TITLE_TEXT','BIAS OF SPEED')
elseif (sta(js)%isvect) then
  call psetc('AXIS_TITLE_TEXT','AVERAGE SPEED')
elseif (llsquarerootfound) then
  call psetc('AXIS_TITLE_TEXT','MEAN')
elseif (lradarwindelvaz) then
  call psetc('AXIS_TITLE_TEXT','Mean BIAS')
else
  call psetc('AXIS_TITLE_TEXT','BIAS')
endif
call paxis
if (lscale) then
  if (xunit > 1.  .and. xunit <= 10000. ) then
    write(cscale,'(I5)') nint(xunit)
  elseif (xunit >= 0.01  .and. xunit < 1. ) then
    write(cscale,'(F4.2)') xunit
  elseif (xunit >= 0.001  .and. xunit < 0.01) then
    write(cscale,'(F5.3)') xunit
  else
    write(cscale,'(e7.1)') xunit
  endif
  call psetr('TEXT_BOX_X_POSITION',0.85*xdim)
  call psetr('TEXT_BOX_X_LENGTH',xdim*0.12)
  call psetr('TEXT_BOX_Y_POSITION',0.08 )
  call psetr('TEXT_BOX_Y_LENGTH',ydim*0.05 )
  call pseti('TEXT_LINE_COUNT',1)
  call psetc('TEXT_LINE_1','x '//cscale)
  call ptext
endif

! vertical axis = pressure classes, on the right
call psetc('AXIS_ORIENTATION','VERTICAL')
call psetc('AXIS_POSITION','RIGHT')
call psetc('AXIS_TITLE','OFF')
call psetc('AXIS_LINE', 'ON')
call psetc('AXIS_TICK', 'ON')
call psetc('AXIS_TICK_LABEL','ON')
call psetr('AXIS_TICK_INTERVAL',ztick)
call psetr('AXIS_TICK_LABEL_HEIGHT',ydim*zgap/5. )
if (ldairs.or.ldiasi.or.lgps) then
  call psetc('AXIS_TICK_LABEL_TYPE','NUMBER')
else
  call psetc('AXIS_TICK_LABEL_TYPE','LABEL_LIST')
  call pset1c('AXIS_TICK_LABEL_LIST',cbin,inbin)
endif
! vertical axis = pressure classes or obs index (with different ordering)
call psetr('AXIS_MAX_VALUE',ztop)
call psetr('AXIS_MIN_VALUE',zbot)

call paxis

! curve = one per item
do jitm=1,sta(js)%nbitm
  if ((sta(js)%itm(jitm)==18 .or. (sta(js)%itm(jitm)==21)).and..not.ldplotbias) cycle
  llsquareroot=.false.
  if (sta(js)%itm(jitm)==8 .and..not.lplotobs) cycle
  if (ifbkloc(sta(js)%itm(jitm))==isigoest.or. &
   &  ifbkloc(sta(js)%itm(jitm))==isigbest.or. &
   &  ifbkloc(sta(js)%itm(jitm))==isigaest) llsquareroot=.true.
  call psetr('GRAPH_X_SUPPRESS_ABOVE',zhuge/2.)
  call psetc('GRAPH_MISSING_DATA_MODE','IGNORE')
  call psetc('GRAPH_TYPE','CURVE')
  call pset1r('GRAPH_CURVE_Y_VALUES',zvaly,inbin)
  !                        overlayed curves if applicable
  if (loverlay .and. jitm <= sta2(js2)%nbitm) then
    do jp=1,inbin
      ipop=sta2(js2)%pop(jp,1,1,jitm)
      if (lradarwindelvaz) then
        ipop=0
        DO jp2=1,sta2(js2)%nbbin2
          IF (sta2(js2)%pop(jp,jp2,1,jitm) >= 1) &
            ipop=ipop+sta2(js2)%pop(jp,jp2,1,jitm)
        ENDDO
      ENDIF
      zvalx(jp)=zhuge
      if(ipop>=minpop .and. ldplotchannel2(jp)) then
        zvalx(jp)= sta2(js2)%stat(jp,1,1,jitm,idxavg)/(float(ipop)*xunit)
        if (llsquareroot) zvalx(jp)=sqrt(max(zvalx(jp)*xunit,0.))/xunit
        if (lradarwindelvaz) then
          zvalx(jp)=0.
          ival=0
          DO jp2=1,sta2(js2)%nbbin2
            IF (sta2(js2)%pop(jp,jp2,1,jitm) >= 1) THEN
              zvalx(jp)=zvalx(jp)+sta2(js2)%stat(jp,jp2,1,jitm,idxavg)/float(sta2(js2)%pop(jp,jp2,1,jitm))
              ival=ival+1
            ENDIF
          ENDDO
          if (ival>=1) zvalx(jp)=zvalx(jp)/float(ival)/xunit
        endif
      endif
    enddo
    if (ldairs.or.ldiasi) then
      ithick2    = iplthick_airs(max(1,size(iplthick_airs)-jitm+1))
      clplstyle2 = cplstyle_airs(max(1,size(cplstyle_airs)-jitm+1))
      clplcolour2=cplcolour_airs(max(1,size(cplcolour_airs)-jitm+1 ))
    elseif (lgps) then
      ithick2    = iplthick_gps(max(1,size(iplthick_gps)-jitm+1))
      clplstyle2 = cplstyle_gps(max(1,size(cplstyle_gps)-jitm+1))
      clplcolour2=cplcolour_gps(max(1,size(cplcolour_gps)-jitm+1 ))
    else
      ithick2    = iplthick(max(1,size(iplthick)-jitm+1))
      clplstyle2 = cplstyle(max(1,size(cplstyle)-jitm+1))
      clplcolour2=cplcolour(max(1,size(cplcolour)-jitm+1))
    endif
    call psetc('GRAPH_SYMBOL','OFF')
    call psetc('LEGEND','OFF')
    call psetc('GRAPH_LINE_STYLE',clplstyle2)
    call pseti('GRAPH_LINE_THICKNESS',ithick2)
    call psetc('GRAPH_LINE_COLOUR',clplcolour2)
    call pset1r('GRAPH_CURVE_X_VALUES',zvalx,inbin)
    call pgraph

    ! Plot symbols at isolated levels if any
    !              overlayed symbols if applicable
    lisol=.false.
    do jp=1,inbin
      if (ldplotchannel2(jp)) then
        ipb=jp-1
        if (ipb<1) ipb=2           ! pressure below (except bottom)
        ipa=jp+1
        if (ipa>inbin) ipa=inbin-1 ! pressure above (except top)
        ipop=sta2(js2)%pop(jp,1,1,jitm)
        ipopb=sta2(js2)%pop(ipb,1,1,jitm)
        ipopa=sta2(js2)%pop(ipa,1,1,jitm)
        if (lradarwindelvaz) then
          ipop=0
          ipopb=0
          ipopa=0
          DO jp2=1,sta2(js2)%nbbin2
            IF (sta2(js2)%pop(jp,jp2,1,jitm) >= 1) &
              ipop =ipop +sta2(js2)%pop(jp,jp2,1,jitm)
            IF (sta2(js2)%pop(ipb,jp2,1,jitm) >= 1) &
              ipopb=ipopb+sta2(js2)%pop(ipb,jp2,1,jitm)
            IF (sta2(js2)%pop(ipa,jp2,1,jitm) >= 1) &
              ipopa=ipopa+sta2(js2)%pop(ipa,jp2,1,jitm)
          ENDDO
        ENDIF
        if ( (ipop>=minpop).and.(ipopb<minpop).and.(ipopa<minpop) ) then
          lisol=.true.
        else
          zvalx(jp)=zhuge
        endif
      else
        zvalx(jp)=zhuge
      endif
    enddo
    if (lisol.and.lplotisol) then
      call psetc('GRAPH_SYMBOL','ON')
      call psetc('LEGEND','OFF')
      call psetc('GRAPH_SYMBOL_COLOUR',cplcolour(max(1,size(cplcolour)-jitm+1)))
      call pseti('GRAPH_SYMBOL_MARKER_INDEX',jitm+2)
      call pset1r('GRAPH_CURVE_X_VALUES',zvalx,inbin)
      call psetr('GRAPH_X_SUPPRESS_ABOVE',999.)
      call psetc('GRAPH_MISSING_DATA_MODE','IGNORE')
      call pgraph
    endif
  endif

  ! Main curves
  do jp=1,inbin
    ipop=sta(js)%pop(jp,1,1,jitm)
    if (lradarwindelvaz) then
      ipop=0
      DO jp2=1,sta(js)%nbbin2
        IF (sta(js)%pop(jp,jp2,1,jitm) >= 1) &
          ipop=ipop+sta(js)%pop(jp,jp2,1,jitm)
      ENDDO
    ENDIF
    zvalx(jp)=zhuge
    if (ipop>=minpop .and. ldplotchannel(jp)) then
      zvalx(jp)= sta(js)%stat(jp,1,1,jitm,idxavg)/(float(ipop)*xunit)
      if (llsquareroot) zvalx(jp)=sqrt(max(zvalx(jp)*xunit,0.))/xunit
      if (lradarwindelvaz) then
        zvalx(jp)=0.
        ival=0
        DO jp2=1,sta(js)%nbbin2
          IF (sta(js)%pop(jp,jp2,1,jitm) >= 1) THEN
            zvalx(jp)=zvalx(jp)+sta(js)%stat(jp,jp2,1,jitm,idxavg)/float(sta(js)%pop(jp,jp2,1,jitm))
            ival=ival+1
          ENDIF
        ENDDO
        if (ival>=1) zvalx(jp)=zvalx(jp)/float(ival)/xunit
      endif
    endif
  enddo
  if (ldairs.or.ldiasi) then
    ithick1    = iplthick_airs(min(jitm,size(iplthick_airs)))
    clplstyle1 = cplstyle_airs(min(jitm,size(iplthick_airs)))
    clplcolour1=cplcolour_airs(min(jitm,size(iplthick_airs)))
  elseif (lgps) then
    ithick1    = iplthick_gps(min(jitm,size(iplthick_gps)))
    clplstyle1 = cplstyle_gps(min(jitm,size(iplthick_gps)))
    clplcolour1=cplcolour_gps(min(jitm,size(iplthick_gps)))
  else
    ithick1    = iplthick(min(jitm,size(iplthick)))
    clplstyle1 = cplstyle(min(jitm,size(iplthick)))
    clplcolour1=cplcolour(min(jitm,size(iplthick)))
  endif
  call psetc('GRAPH_SYMBOL','OFF')
  call psetc('LEGEND','OFF')
  call psetc('GRAPH_LINE_STYLE',clplstyle1)
  call pseti('GRAPH_LINE_THICKNESS',ithick1)
  call psetc('GRAPH_LINE_COLOUR',clplcolour1)
  call pset1r('GRAPH_CURVE_X_VALUES',zvalx,inbin)
  call pgraph

  ! main symbols
  lisol=.false.
  do jp=1,inbin
    if (ldplotchannel(jp)) then
      ipb=jp-1
      if (ipb<1) ipb=2               ! pressure below (except bottom)
      ipa=jp+1
      if (ipa>inbin) ipa=inbin-1 ! pressure above (except top)
      ipop=sta(js)%pop(jp,1,1,jitm)
      ipopb=sta(js)%pop(ipb,1,1,jitm)
      ipopa=sta(js)%pop(ipa,1,1,jitm)
      if (lradarwindelvaz) then
        ipop=0
        ipopb=0
        ipopa=0
        DO jp2=1,sta(js)%nbbin2
          IF (sta(js)%pop(jp,jp2,1,jitm) >= 1) &
            ipop =ipop +sta(js)%pop(jp,jp2,1,jitm)
          IF (sta(js)%pop(ipb,jp2,1,jitm) >= 1) &
            ipopb=ipopb+sta(js)%pop(ipb,jp2,1,jitm)
          IF (sta(js)%pop(ipa,jp2,1,jitm) >= 1) &
            ipopa=ipopa+sta(js)%pop(ipa,jp2,1,jitm)
        ENDDO
      ENDIF
      if ( (ipop>=minpop).and.(ipopb<minpop).and.(ipopa<minpop) ) then
        lisol=.true.
      else
        zvalx(jp)=zhuge
      endif
    else
      zvalx(jp)=zhuge
    endif
  enddo
  if (lisol.and.lplotisol) then
    call psetc('GRAPH_SYMBOL','ON')
    call psetc('LEGEND','OFF')
    call penqc('GRAPH_LINE_COLOUR',clplcolour1)
    call psetc('GRAPH_SYMBOL_COLOUR',clplcolour1)
    call pseti('GRAPH_SYMBOL_MARKER_INDEX',jitm+2)
    call psetr('GRAPH_X_SUPPRESS_ABOVE',999.)
    call psetc('GRAPH_MISSING_DATA_MODE','IGNORE')
    call pset1r('GRAPH_CURVE_X_VALUES',zvalx,inbin)
    call pgraph
  endif

enddo
! dummy axis for zero y-axis
zvalxzero(1:2)=0.
zvalyzero(1)=ztop
zvalyzero(2)=zbot
call psetc('LEGEND','OFF')
call psetc('GRAPH_SYMBOL','OFF')
call psetc('GRAPH_TYPE','CURVE')
call psetc('GRAPH_LINE_STYLE','SOLID')
call psetc('GRAPH_LINE_COLOUR',chaxiscolour)
call pseti('GRAPH_LINE_THICKNESS',1)
call pset1r('GRAPH_CURVE_X_VALUES',zvalxzero,2)
call pset1r('GRAPH_CURVE_Y_VALUES',zvalyzero,2)
call pgraph
call psetc('LEGEND','OFF')
call psetc('GRAPH_SYMBOL','OFF')

end
 
