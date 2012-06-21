subroutine plotrmsbias(js,js2,inbin,cbin,zvaly,ztop,zbot,xdim,ydim, &
                       yamtitle,xampop,zgap,lairs)

   ! Generate the 'bias' part of a classic rms plot for stat no.js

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
real, intent(in) :: zvaly(inbin)    ! y-axis values (computed by plotrms)
real zvalx(inbin)               ! x-axis values (computed here)
real, intent(in) :: xdim,ydim  ! dimension of allocated plot page
real, intent(in) :: yamtitle   ! amount of Y space dedicated to title
real, intent(in) :: xampop     ! amount of X space dedicated to population
real, intent(in) :: zgap       ! amount of x & y space used as margin
logical, intent(in) :: lairs   ! True if AIRS data is plotted

real zval,xmin,xmax,xint             ! min,max,interval for x-axes
integer, parameter :: itmpop=1     ! item from which the population is printed
logical lisol                     ! true if any data is isolated
logical llbufr
integer jp,jitm,ipop,ipb,ipa,ipopb,ipopa
integer ithick1, ithick2 ! Thickness of lines: general and AIRS
character (len=10) clplstyle1,clplstyle2 ! Style of lines: general and AIRS
character (len=15) clplcolour1,clplcolour2 ! Style of lines: general and AIRS

!if (size(zvaly)/=inbin) call abor1('ERROR plotrmsbias: bad arg dim of zvaly')

             ! Find absolute min and max values for x-axis definition

xmin=0.
xmax=0.
do jitm=1,sta(js)%nbitm
  do jp=1,inbin
    ipop=sta(js)%pop(jp,jitm)
    if (ipop>0) then
      zval=sta(js)%stat(jp,jitm,idxavg)/float(ipop)
      xmin=min(xmin,zval)
      xmax=max(xmax,zval)
    endif
  enddo
enddo
             ! Take overlay field values into account
if (loverlay) then
  do jitm=1,sta2(js2)%nbitm
    do jp=1,inbin
      ipop=sta2(js2)%pop(jp,jitm)
      if (ipop>0) then
        zval=sta2(js2)%stat(jp,jitm,idxavg)/float(ipop)
        xmin=min(xmin,zval)
        xmax=max(xmax,zval)
      endif
    enddo
  enddo
endif
if (xmin==xmax) xmax=xmin+0.9 ! security
xmax=max(abs(xmin),abs(xmax))
xmin=-xmax             ! make sure the bias interval is symmetric around zero
call defaxis(xmin,xmax,xint)

   ! option to override axes with hard-coded values that depend on obs encoding
llbufr=(cobsformat=='BUFR')

if (lfixaxes) then            ! option to override axes with hard-coded values.
  if (.not.llbufr.and.((sta(js)%par(1)==3).or.(sta(js)%par(1)==4).or. &
     (sta(js)%par(1)==112) ) .or. &
      llbufr.and.((sta(js)%par(1)==11003).or.(sta(js)%par(1)==11004).or.&
        (sta(js)%par(1)==11012)) ) then   ! wind bias
    xmin=-6.
    xmax=6.
    xint=2.
  elseif (sta(js)%typ(1)==187) then  ! DWL LOS wind speed
    xmin=-6.                                     
    xmax=6.
    xint=2.
  elseif (.not.llbufr.and.sta(js)%par(1)==1 .or. &
          llbufr.and.sta(js)%par(1)==10195) then  ! geop bias
    xmin=-50.                                     
    xmax=50.
    xint=10.
  elseif (sta(js)%irhum) then            ! Relative humidity bias[%]
    xmin=-20.
    xmax=20.
    xint=5.
  elseif (.not.llbufr.and.sta(js)%par(1)==2 .or. &
          llbufr.and.sta(js)%par(1)==12001) then    ! T bias
    xmin=-3.
    xmax=3.
    xint=1.
  elseif (lairs) then  ! AIRS Tb bias
    if (sta(js)%flagsel==5.or.sta(js)%flagsel==10) then 
      xmin=-1.                            ! AIRS used or cloud cleared
      xmax=1.
      xint=0.2
    elseif (sta(js)%flagsel==9) then
      xmin=-4.                           ! not fg rejected data limits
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
      xmin=-6.                ! SSM/I's are in the 24x range
      xmax=6.
      xint=1.5
    else
      xmin=-1.                             ! NOAA, METEOSAT
      xmax=1.
      xint=0.2
    endif
  elseif (.not.llbufr.and.sta(js)%par(1)==7 .or. &
          llbufr.and.sta(js)%par(1)==13001) then    ! q bias
    xmin=-0.0009
    xmax=0.0009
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
call psetc('AXIS_TICK_LABEL_TYPE','NUMBER')
call psetr('AXIS_TICK_INTERVAL',xint)
call psetr('AXIS_TICK_LABEL_HEIGHT',ydim*zgap/5. )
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
else
  call psetc('AXIS_TITLE_TEXT','BIAS')
endif
call paxis

! vertical axis = pressure classes, on the right
call psetc('AXIS_ORIENTATION','VERTICAL')
call psetc('AXIS_POSITION','RIGHT')
call psetc('AXIS_TITLE','OFF')
call psetc('AXIS_LINE', 'ON')
call psetc('AXIS_TICK', 'ON')
call psetc('AXIS_TICK_LABEL','ON')
call psetr('AXIS_TICK_INTERVAL',1.)
call psetr('AXIS_TICK_LABEL_HEIGHT',ydim*zgap/5. )
if (lairs) then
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
  call psetr('GRAPH_X_SUPPRESS_ABOVE',zhuge/2.)
  call psetc('GRAPH_MISSING_DATA_MODE','IGNORE')
  call psetc('GRAPH_TYPE','CURVE')
  call pset1r('GRAPH_CURVE_Y_VALUES',zvaly,inbin)
  !                        overlayed curves if applicable
  if (loverlay) then
    do jp=1,inbin
      ipop=sta2(js2)%pop(jp,jitm)
      zvalx(jp)=zhuge
      if(ipop>=minpop)zvalx(jp)=sta2(js2)%stat(jp,jitm,idxavg)/float(ipop)
    enddo
    if (lairs) then
      ithick2    = iplthick_airs(max(1,size(iplthick_airs)-jitm+1))
      clplstyle2 = cplstyle_airs(max(1,size(cplstyle_airs)-jitm+1))
      clplcolour2=cplcolour_airs(max(1,size(cplcolour_airs)-jitm+1 ))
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
  endif
  ! Main curves
  do jp=1,inbin
    ipop=sta(js)%pop(jp,jitm)
    zvalx(jp)=zhuge
    if (ipop>=minpop) zvalx(jp)=sta(js)%stat(jp,jitm,idxavg)/float(ipop)
  enddo
  if (lairs) then
    ithick1    = iplthick_airs(min(jitm,size(iplthick_airs)))
    clplstyle1 = cplstyle_airs(min(jitm,size(iplthick_airs)))
    clplcolour1=cplcolour_airs(min(jitm,size(iplthick_airs)))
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

  ! Plot symbols at isolated levels if any
  !              overlayed symbols if applicable
  if (loverlay) then
    lisol=.false.
    do jp=1,inbin
      ipb=jp-1
      if (ipb<1) ipb=2           ! pressure below (except bottom)
      ipa=jp+1
      if (ipa>inbin) ipa=inbin-1 ! pressure above (except top)
      ipop=sta2(js2)%pop(jp,jitm)
      ipopb=sta2(js2)%pop(ipb,jitm)
      ipopa=sta2(js2)%pop(ipa,jitm)
      if ( (ipop>=minpop).and.(ipopb<minpop).and.(ipopa<minpop) ) then
        lisol=.true.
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
  ! Main curve
  lisol=.false.
  do jp=1,inbin
    ipb=jp-1
    if (ipb<1) ipb=2               ! pressure below (except bottom)
    ipa=jp+1
    if (ipa>inbin) ipa=inbin-1 ! pressure above (except top)
    ipop=sta(js)%pop(jp,jitm)
    ipopb=sta(js)%pop(ipb,jitm)
    ipopa=sta(js)%pop(ipa,jitm)
    if ( (ipop>=minpop).and.(ipopb<minpop).and.(ipopa<minpop) ) then
      lisol=.true.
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
zvalx(:)=0.
call psetc('LEGEND','OFF')
call psetc('GRAPH_SYMBOL','OFF')
call psetc('GRAPH_TYPE','CURVE')
call psetc('GRAPH_LINE_STYLE','SOLID')
call psetc('GRAPH_LINE_COLOUR','BLACK')
call pseti('GRAPH_LINE_THICKNESS',1)
call pset1r('GRAPH_CURVE_X_VALUES',zvalx,inbin)
call pset1r('GRAPH_CURVE_Y_VALUES',zvaly,inbin)
call pgraph
call psetc('LEGEND','OFF')
call psetc('GRAPH_SYMBOL','OFF')

end
 
