subroutine plotrmsbias(js,js2,inbin,cbin,zvaly,ztop,zbot,ztick,xdim,ydim, &
                       yamtitle,xampop,zgap,ldairs,lgps,ldiasi,ldcris,lradarwindelvaz, &
                       ldplotbias,ldplotchannel,ldplotchannel2,itrim,itrimloc,itrim2,itrimloc2,&
                       ztrimvaly,ztrimvaly2,jhsris,lavk)

   ! Generate the 'bias' part of a classic rms plot for stat no.js

  ! Modifications (starting with cycle 33t0)
  ! 20080212 P. Poli         Add support for plotting sqrt of diagnostics
  ! 20080214 P. Poli         Fix bug when plotting overlay symbols
  ! 20080215 P. Poli         Add support for IASI
  ! 20080416 P. Poli         Add support for RADAR WIND
  ! 201101   M. DAHOUI       Upgrade to Magics++
  ! 201111   M. DAHOUI       Add support to CrIS

use globvar
use general
use obsdata
use statsoft
use bufrcodes

implicit none

integer, intent(in) :: js,js2,jhsris   ! index of soft stat to plot
integer, intent(in) :: inbin    ! number of vertical bins
character (len=9), intent(in) :: cbin(inbin) ! pressure or bin name string
real, intent(in) :: ztop,zbot   ! top and bottom vertical limits
real, intent(in) :: ztick       ! tick interval for vertical 
real, intent(in) :: zvaly(inbin)    ! y-axis values (computed by plotrms)
real zvalx(inbin)               ! x-axis values (computed here)
real, intent(in) :: xdim,ydim  ! dimension of allocated plot page
real, intent(in) :: yamtitle   ! amount of Y space dedicated to title
real, intent(in) :: xampop     ! amount of X space dedicated to population
real, intent(in) :: zgap       ! amount of x & y space used as margin
logical, intent(in) :: ldairs  ! True if AIRS data is plotted
logical, intent(in) :: lgps    ! True if GPS data is plotted
logical, intent(in) :: ldiasi   ! True if IASI data is plotted
logical, intent(in) :: ldcris   ! True if CrIS data is plotted
logical, intent(in) :: lradarwindelvaz ! True if radar wind by azimuth and elevation is plotted
logical, intent(in) :: ldplotbias    ! True if bias curves are plotted
logical, intent(in) :: ldplotchannel(inbin)  ! True if channels are included in plot
logical, intent(in) :: ldplotchannel2(inbin) ! True if channels are included in plot(overlay)
logical, intent(in) :: lavk                  ! true for average kernels plotting
integer, intent(in) :: itrim    ! number of vertical bins for IASI
integer, intent(in) :: itrimloc(inbin)  ! pointer to the IASI channels to be plotted on the curves (computed by plotrms)
integer, intent(in) :: itrim2   ! number of vertical bins for IASI (overlay)
integer, intent(in) :: itrimloc2(inbin)  ! pointer to the IASI channels to be plotted on the curves (computed by plotrms) (overlay)
integer             :: ibufrtyp
real, intent(in) :: ztrimvaly(itrim)    ! y-axis values for IASI (computed by plotrms)
real, intent(in) :: ztrimvaly2(itrim2)    ! y-axis values for IASI (computed by plotrms) (overlay)
real ztrimvalx(itrim)    ! x-axis values for IASI (computed here)
real ztrimvalx2(itrim2)  ! x-axis values for IASI (computed here) (overlay)

real zval,xmin,xmax,xint,xunit    ! min,max,interval,unit for x-axes
integer, parameter :: itmpop=1    ! item from which the population is printed
logical lisol                     ! true if any data is isolated
logical lscale                    ! plot scaled x-units
character (len=8) :: cscale       ! Text unit for x-axis
logical llbufr,llsquareroot,llsquarerootfound,llobsvalue,llobsvaluefound
logical llmean,llmeanfound
integer jp,jp2,jitm,ipop,ipb,ipa,ipopb,ipopa,itm2loc,itmval,istyle,i2style,ival
integer ithick1, ithick2 ! Thickness of lines: general and AIRS
integer iprev, jj, itrimbias ! Used for IASI plots
character (len=10) clplstyle1,clplstyle2 ! Style of lines: general and AIRS
character (len=15) clplcolour1,clplcolour2 ! Style of lines: general and AIRS
character (len=8) chaxiscolour
real xminactual,xmaxactual
real zvalxzero(2),zvalyzero(2)     ! zero line 
integer :: itop

!if (size(zvaly)/=inbin) call abor1('ERROR plotrmsbias: bad arg dim of zvaly')

             ! Find absolute min and max values for x-axis definition

ibufrtyp=sta(js)%bufrtyp(1)

itop=int(ztop)

if (lfloatxaxis) then
  xmin=huge(xmin)
else
  xmin=0.
endif
xmax=0.
llsquarerootfound=.false.
llobsvaluefound=.false.
llmeanfound=.false.
do jitm=1,sta(js)%nbitm
  if ((sta(js)%itm(jitm)==ibcor_item .or. (sta(js)%itm(jitm)==ibcctrl_item)).and..not.ldplotbias) cycle
  if (sta(js)%itm(jitm)==idval_item .and..not.lplotobs) cycle
  if ((ldairs.or.ldiasi.or.ldcris) .and. jhsris.gt.4 .and. &
      (sta(js)%itm(jitm)/=ibcor_item .and. sta(js)%itm(jitm)/=iubfg_item)) cycle
  if ((ldairs.or.ldiasi.or.ldcris) .and. jhsris.le.4  .and. &
      (sta(js)%itm(jitm)==ibcor_item .or. sta(js)%itm(jitm)==iubfg_item)) cycle
  llsquareroot=(sta(js)%itm(jitm)==isigoest_item  .or. &
             &  sta(js)%itm(jitm)==isigbest_item  .or. &
             &  sta(js)%itm(jitm)==isigaest_item  .or. &
             &  sta(js)%itm(jitm)==irsigoest_item .or. &
             &  sta(js)%itm(jitm)==irsigbest_item .or. &
             &  sta(js)%itm(jitm)==irsigaest_item)
  llobsvalue=(sta(js)%itm(jitm)==idval_item)
  llmean=any(sta(js)%itm(jitm)==(/iqi1_item,iqi3_item/))
  do jp=1,inbin
    ipop=sta(js)%pop(jp,1,1,jitm)
    if (lradarwindelvaz) then
      ipop=0
      DO jp2=1,sta(js)%nbbin2
        IF (sta(js)%pop(jp,jp2,1,jitm) >= 1) &
          ipop=ipop+sta(js)%pop(jp,jp2,1,jitm)
      ENDDO
    endif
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
  llobsvaluefound=llobsvaluefound.or.llobsvalue
  llmeanfound=llmeanfound.or.llmean
enddo
             ! Take overlay field values into account
if (loverlay) then
  do jitm=1,sta(js)%nbitm
    itmval=sta(js)%itm(jitm)
    itm2loc=sta(js)%itm2loc(jitm)
    if (itm2loc==nindef) cycle
    if ((itmval==ibcor_item .or. itmval==ibcctrl_item).and..not.ldplotbias) cycle
    if (itmval==idval_item .and..not.lplotobs) cycle
    llsquareroot=(itmval==isigoest_item  .or. itmval==isigbest_item  .or. &
               &  itmval==isigaest_item  .or. itmval==irsigoest_item .or. &
               &  itmval==irsigbest_item .or. itmval==irsigaest_item)
    if ((ldairs.or.ldiasi.or.ldcris) .and. jhsris.gt.4 .and. &
      (sta(js)%itm(jitm)/=ibcor_item .and. sta(js)%itm(jitm)/=iubfg_item)) cycle
    if ((ldairs.or.ldiasi.or.ldcris) .and. jhsris.le.4 .and. &
      (sta(js)%itm(jitm)==ibcor_item .or. sta(js)%itm(jitm)==iubfg_item)) cycle
    do jp=1,inbin
      ipop=sta2(js2)%pop(jp,1,1,itm2loc)
      if (lradarwindelvaz) then
        ipop=0
        DO jp2=1,sta2(js2)%nbbin2
          IF (sta2(js2)%pop(jp,jp2,1,itm2loc) >= 1) &
            ipop=ipop+sta2(js2)%pop(jp,jp2,1,itm2loc)
        ENDDO
      endif
      if (ipop>=minpop .and. ipop>0 .and. ldplotchannel2(jp)) then
        zval=sta2(js2)%stat(jp,1,1,itm2loc,idxavg)/float(ipop)
        if (llsquareroot) zval=sqrt(max(zval,0.))
        if (lradarwindelvaz) then
          zval=0.
          ival=0
          DO jp2=1,sta2(js2)%nbbin2
            IF (sta2(js2)%pop(jp,jp2,1,itm2loc) >= 1) THEN
              zval=zval+sta2(js2)%stat(jp,jp2,1,itm2loc,idxavg)/float(sta2(js2)%pop(jp,jp2,1,itm2loc))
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
if (xmin==huge(xmin)) xmin=xmax-0.9 ! security
if (.not.lfloatxaxis) then
  xmax=max(abs(xmin),abs(xmax))
  xmin=-xmax             ! make sure the bias interval is symmetric around zero
endif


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
    xmin=-0.02
    xmax=0.02
    xint=0.01
  elseif (sta(js)%par(1)==195) then     ! radar wind
    xmin=-4.
    xmax=4.
    xint=1.
  elseif (ldairs) then  ! AIRS Tb bias
    if (MOD(sta(js)%flagsel(1),20)==5.or.MOD(sta(js)%flagsel(1),20)==10.or.MOD(sta(js)%flagsel(1),20)==11) then 
      xmin=-1.                            ! AIRS used or cloud cleared
      xmax=1.
      xint=0.2
    elseif (MOD(sta(js)%flagsel(1),20)==9) then
      xmin=-4.                           ! limits for data passing fg check
      xmax=4.
      xint=1.0
    else           
      xmin=-25.                           ! AIRS cloudy data limits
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

! If some values fall outside the fixed plotting ranges change the
! scale and plot them red to make people aware of this

if (xminactual.lt.xmin .or. xmaxactual.gt.xmax .or. lfloatxaxis) then
  xmin=xminactual
  xmax=xmaxactual
  call defaxis(xmin,xmax,xint,xunit)
  if (lwarning) chaxiscolour='RED'
endif

!Plot scaled x-variable as default. Ignore if scaling is 1.
!!if (xunit>=1. .and. xunit<=100.) then
if (xunit>=0.1 .and. xunit<=100.) then
  xunit=1.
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
CALL PSETR('AXIS_TITLE_HEIGHT',0.5)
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
elseif (sta(js)%idirec) then
  call psetc('AXIS_TITLE_TEXT','BIAS OF DIRECTION')
elseif (sta(js)%isvect) then
  call psetc('AXIS_TITLE_TEXT','AVERAGE SPEED')
elseif (llobsvalue) then
  call psetc('AXIS_TITLE_TEXT','OBS.VALUE')
elseif (llsquarerootfound .or. llmean .or. lavk) then
  call psetc('AXIS_TITLE_TEXT','MEAN')
elseif (lradarwindelvaz) then
  call psetc('AXIS_TITLE_TEXT','Mean BIAS')
else
  call psetc('AXIS_TITLE_TEXT','BIAS')
endif
CALL PSETR('AXIS_TITLE_HEIGHT',0.5)
call paxis
if (lscale) then
  if (xunit > 1.  .and. xunit <= 10000. ) then
    write(cscale,'(I5)') nint(xunit)
  elseif (xunit >= 0.01  .and. xunit < 1. ) then
    write(cscale,'(F4.2)') xunit
  elseif (xunit >= 0.001  .and. xunit < 0.01) then
    write(cscale,'(F5.3)') xunit
  elseif (xunit >= 0.0001  .and. xunit < 0.001) then
    write(cscale,'(F6.4)') xunit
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
CALL PRESET('AXIS_LINE')
call psetc('PAGE_FRAME','ON')
call psetc('AXIS_ORIENTATION','VERTICAL')
call psetc('AXIS_POSITION','RIGHT')
call psetc('AXIS_TITLE','OFF')
call psetc('AXIS_LINE', 'ON')
call psetc('AXIS_TICK', 'ON')
call psetc('AXIS_TICK_LABEL','ON')
call psetr('AXIS_TICK_INTERVAL',ztick)
call psetr('AXIS_TICK_LABEL_HEIGHT',ydim*zgap/5. )
if (ldairs.or.ldiasi.or.ldcris) then
  call psetc('AXIS_TICK_LABEL_TYPE','NUMBER')
  if (hsris_plot == 1 .or. hsris_plot == 2 .or. hsris_plot == 3) then
    call psetc('AXIS_TICK_LABEL_FORMAT','(I4)')
  elseif (hsris_plot == 4) then
    call psetc('AXIS_TICK_LABEL_FORMAT','(F4.0)')
  elseif (hsris_plot == 5) then
    call psetc('AXIS_TICK_LABEL_FORMAT','(F5.1)')
  endif
elseif (lgps) then
  call psetc('AXIS_TICK_LABEL_TYPE','NUMBER')
!elseif (ibufrtyp == 206 .and. .not.lavk) then
!  call psetc('AXIS_TICK_LABEL_TYPE','LABEL_LIST')
!  call pset1c('AXIS_TICK_LABEL_LIST',cbin(inbin:itop:-1),inbin-itop+1)
else
  call psetc('AXIS_TICK_LABEL_TYPE','LABEL_LIST')
  call pset1c('AXIS_TICK_LABEL_LIST',cbin(itop:inbin),inbin-itop+1)
endif
! vertical axis = pressure classes or obs index (with different ordering)
if (hsris_plot == 1) then
  call psetr('AXIS_MAX_VALUE',zbot)
  call psetr('AXIS_MIN_VALUE',ztop)
else
  call psetr('AXIS_MAX_VALUE',ztop)
  call psetr('AXIS_MIN_VALUE',zbot)
endif
if (lgps) then
  call psetr('AXIS_MAX_VALUE',ztop)
  call psetr('AXIS_MIN_VALUE',zbot+int(zbot/ztick))
elseif ((ldiasi .or. ldairs.or.ldcris) .and. hsris_plot == 1) then
  call psetr('AXIS_MAX_VALUE',zbot)
  call psetr('AXIS_MIN_VALUE',ztop)
else
  call psetr('AXIS_MAX_VALUE',ztop)
  call psetr('AXIS_MIN_VALUE',zbot)
endif

call paxis

! curve = one per item
istyle=0
i2style=0
do jitm=1,sta(js)%nbitm
  itmval=sta(js)%itm(jitm)
  if ((itmval==ibcor_item .or. itmval==ibcctrl_item).and..not.ldplotbias) cycle
  if (itmval==idval_item .and..not.lplotobs) cycle
  if ((ldairs.or.ldiasi.or.ldcris) .and. jhsris.gt.4 .and. &
      (sta(js)%itm(jitm)/=ibcor_item .and. sta(js)%itm(jitm)/=iubfg_item)) cycle
  if ((ldairs.or.ldiasi.or.ldcris) .and. jhsris.le.4 .and. &
      (sta(js)%itm(jitm)==ibcor_item .or. sta(js)%itm(jitm)==iubfg_item)) cycle
  llsquareroot=(itmval==isigoest_item  .or. itmval==isigbest_item  .or. &
             &  itmval==isigaest_item  .or. itmval==irsigoest_item .or. &
             &  itmval==irsigbest_item .or. itmval==irsigaest_item)
  call psetr('GRAPH_X_SUPPRESS_ABOVE',zhuge/2.)
  call psetc('GRAPH_MISSING_DATA_MODE','IGNORE')
  call psetc('GRAPH_TYPE','CURVE')
  call pset1r('GRAPH_CURVE_Y_VALUES',zvaly,inbin)
  !                        overlayed curves if applicable
  itm2loc=sta(js)%itm2loc(jitm)
  if (loverlay .and. itm2loc <= sta2(js2)%nbitm) then
    if (itm2loc==nindef) cycle
    do jp=1,inbin
      ipop=sta2(js2)%pop(jp,1,1,itm2loc)
      if (lradarwindelvaz) then
        ipop=0
        DO jp2=1,sta2(js2)%nbbin2
          IF (sta2(js2)%pop(jp,jp2,1,itm2loc) >= 1) &
            ipop=ipop+sta2(js2)%pop(jp,jp2,1,itm2loc)
        ENDDO
      endif
      zvalx(jp)=zhuge
      if(ipop>=minpop .and. ldplotchannel2(jp)) then
        zvalx(jp)=sta2(js2)%stat(jp,1,1,itm2loc,idxavg)/(float(ipop)*xunit)
        if (llsquareroot) zvalx(jp)=sqrt(max(zvalx(jp)*xunit,0.))/xunit
        if (lradarwindelvaz) then
          zvalx(jp)=0.
          ival=0
          DO jp2=1,sta2(js2)%nbbin2
            IF (sta2(js2)%pop(jp,jp2,1,itm2loc) >= 1) THEN
              zvalx(jp)=zvalx(jp)+sta2(js2)%stat(jp,jp2,1,itm2loc,idxavg)/float(sta2(js2)%pop(jp,jp2,1,itm2loc))
              ival=ival+1
            ENDIF
          ENDDO
          if (ival>=1) zvalx(jp)=zvalx(jp)/float(ival)/xunit
        endif
      endif
    enddo
    i2style=i2style+1
    if (ldairs .or. ldiasi .or. ldcris) then
      ithick2    = iplthick_airs(max(1,size(iplthick_airs)-i2style+1))
      clplstyle2 = cplstyle_airs(max(1,size(cplstyle_airs)-i2style+1))
      clplcolour2=cplcolour_airs(max(1,size(cplcolour_airs)-i2style+1 ))
    elseif (lgps) then
      ithick2    = iplthick_gps(max(1,size(iplthick_gps)-i2style+1))
      clplstyle2 = cplstyle_gps(max(1,size(cplstyle_gps)-i2style+1))
      clplcolour2=cplcolour_gps(max(1,size(cplcolour_gps)-i2style+1 ))
    else
      ithick2    = iplthick(max(1,size(iplthick)-i2style+1))
      clplstyle2 = cplstyle(max(1,size(cplstyle)-i2style+1))
      clplcolour2=cplcolour(max(1,size(cplcolour)-i2style+1))
    endif
    call psetc('GRAPH_SYMBOL','OFF')
    call psetc('LEGEND','OFF')
    call psetc('GRAPH_LINE_STYLE',clplstyle2)
    call pseti('GRAPH_LINE_THICKNESS',ithick2)
    call psetc('GRAPH_LINE_COLOUR',clplcolour2)

    if (ldiasi .or.ldairs .or. ldcris) then 
      itrimbias=0
      do jj=1,inbin
        if ( itrimloc2(jj) > 0 ) then
          itrimbias=itrimbias+1
          ztrimvalx2(itrimbias)=zvalx(itrimloc2(jj))
        endif
      enddo
      if (itrimbias .ne. itrim2) &
        call abor1('plotrmsbias: inconsistent number of channel plotted in plotrms and plotrmsbias')
      call pset1r('GRAPH_CURVE_X_VALUES',ztrimvalx2,itrim2)
      call pset1r('GRAPH_CURVE_Y_VALUES',ztrimvaly2,itrim2)
    else
      call pset1r('GRAPH_CURVE_X_VALUES',zvalx,inbin)
      call pset1r('GRAPH_CURVE_Y_VALUES',zvaly,inbin)
    endif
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
    endif
    zvalx(jp)=zhuge
    if (ipop>=minpop .and. ldplotchannel(jp)) then
      zvalx(jp)=sta(js)%stat(jp,1,1,jitm,idxavg)/(float(ipop)*xunit)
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
  istyle=istyle+1
  if (ldairs .or. ldiasi .or. ldcris) then
    ithick1    = iplthick_airs(min(istyle,size(iplthick_airs)))
    clplstyle1 = cplstyle_airs(min(istyle,size(iplthick_airs)))
    clplcolour1=cplcolour_airs(min(istyle,size(iplthick_airs)))
  elseif (lgps) then
    ithick1    = iplthick_gps(min(istyle,size(iplthick_gps)))
    clplstyle1 = cplstyle_gps(min(istyle,size(iplthick_gps)))
    clplcolour1=cplcolour_gps(min(istyle,size(iplthick_gps)))
  else
    ithick1    = iplthick(min(istyle,size(iplthick)))
    clplstyle1 = cplstyle(min(istyle,size(iplthick)))
    clplcolour1=cplcolour(min(istyle,size(iplthick)))
  endif
  call psetc('GRAPH_SYMBOL','OFF')
  call psetc('LEGEND','OFF')
  call psetc('GRAPH_LINE_STYLE',clplstyle1)
  call pseti('GRAPH_LINE_THICKNESS',ithick1)
  call psetc('GRAPH_LINE_COLOUR',clplcolour1)
  if (ldiasi .or.ldairs .or. ldcris) then 
    itrimbias=0
    do jj=1,inbin
      if ( itrimloc(jj) > 0 ) then
        itrimbias=itrimbias+1
        ztrimvalx(itrimbias)=zvalx(itrimloc(jj))
      endif
    enddo
    if (itrimbias .ne. itrim) &
      call abor1('plotrmsbias: inconsistent number of channel plotted in plotrms and plotrmsbias')
    call pset1r('GRAPH_CURVE_X_VALUES',ztrimvalx,itrim)
    call pset1r('GRAPH_CURVE_Y_VALUES',ztrimvaly,itrim)
  else
    call pset1r('GRAPH_CURVE_X_VALUES',zvalx,inbin)
    call pset1r('GRAPH_CURVE_Y_VALUES',zvaly,inbin)
  endif
  call pgraph

  ! Main curve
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
      endif
      if ( ipop>=minpop .and. ipopb<minpop .and. ipopa<minpop ) then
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
    call psetc('GRAPH_LINE_COLOUR',clplcolour1)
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
 
