subroutine plotrms(js,xdim,ydim,ctypar,cpif,lpublish)

   ! Generate a classic rms plot for stat no.js
   ! In a Magics page of size (xdim,ydim)

use globvar
use general
use obsdata
use statsoft
use bufrcodes
implicit none

integer, intent(in) :: js       ! index of soft stat to plot
character (len=*), intent(in) :: ctypar,cpif  !plot title strings summarizing 
                                ! (type,area) and (param,instr,flagselector)
real, intent(in) :: xdim,ydim   ! dimension of allocated plot page
logical, intent(in) :: lpublish ! alters plot for publishing

integer inbin,ityp                        ! actual number of bins, obs type
integer ileg,itop                         ! legend line counter, top press idx
character (len=7), allocatable :: cbin(:) ! pressure or bin name string
character (len=7), allocatable :: cpop(:),cpop2(:)
real, allocatable :: zvalx(:),zvaly(:)

real, parameter :: xamtitle=0.65   ! amount of X space dedicated to title
real, parameter :: yamtitle=0.2     ! amount of Y space dedicated to title
real, parameter :: xampop=0.1     ! amount of X space dedicated to population
real, parameter :: zgap=0.1       ! amount of x & y space used as margin
                                  ! for axes
                                  ! around 2nd row because of axis overflow
real zval,xmin,xmax,xint             ! min,max,interval for x-axes
integer, parameter :: itmpop=1     ! item from which the population is printed
character (len=30) :: cleg        ! Magics param name for legend text
integer idxitm                    ! item index in cobit
logical lisol                     ! true if any data is isolated
integer jp,jitm,ipop,ipb,ipa,ipopb,ipopa
real zzz

! Hard-coded, observation-specific labels in case of non-pressure binning.
character (len=3) :: ctovs(27)= &                     ! TOVS/RTOVS channels
      (/'H 1','H 2','H 3','H 4','H 5','H 6','H 7', &
        'H 8','H 9','H10','H11','H12','H13','H14', &
        'H15','H16','H17','H18','H19','H20',' M1', &
        ' M2',' M3',' M4',' S1',' S2',' S3'/)
! for retrievals, label with pressure in the middle of the layer.
character (len=4) :: csatem15(15)= &
      (/'925','775','600','450','350','250','150',' 85',' 60',' 40', &
        ' 20','7.5','3.5','1.5','0.7'/)
character (len=4) :: csatem7(7)= &
      (/'850','600','400','200',' 75',' 40',' 20'/)
character (len=4) :: csatem3(3)= (/'850','600','400'/)

   ! A classic rms plot contains 5 subpages (or text boxes) :
   !          ------------------------------------------
   !          !     Title                  !  Legend   !
   !          ------------------------------------------
   !          !   rmsprofile  ! Poplist ! biasprofile  !
   !          ------------------------------------------

!       1. Title

call psetc('SUBPAGE_FRAME','OFF')
call psetc('TEXT_BORDER','OFF')
call psetc('TEXT_BORDER_COLOUR','GREEN')
call psetc('TEXT_MODE','POSITIONAL')
call psetr('TEXT_BOX_X_POSITION',0.1)
call psetr('TEXT_BOX_X_LENGTH',xdim*xamtitle-0.02)
call psetr('TEXT_BOX_Y_POSITION',ydim*(1.-yamtitle)-0.1 )
call psetr('TEXT_BOX_Y_LENGTH',ydim*yamtitle-0.02 )
call psetc('TEXT_QUALITY','MEDIUM')
call psetc('TEXT_COLOUR','BLACK')
call psetc('TEXT_JUSTIFICATION','LEFT')
call pseti('TEXT_LINE_COUNT',3)
call psetc('TEXT_LINE_1',trim(ctitle) )
call psetc('TEXT_LINE_2',ctypar)
call psetc('TEXT_LINE_3',cpif)
call ptext


      ! 2. Allocate value arrays and prepare vertical axes labels :
      !               population and pressure or bin tags.

! The number of items on y-axis is either inpress, or the number of bins.
inbin=sta(js)%nbbin
if (sta(js)%nbbin==0) inbin=inpress
if (allocated(cbin)) deallocate(cbin) ; allocate(cbin(inbin))
if (allocated(cpop)) deallocate(cpop) ; allocate(cpop(inbin))
if (allocated(cpop2)) deallocate(cpop2) ; allocate(cpop2(inbin))
if (allocated(zvaly)) deallocate(zvaly) ; allocate(zvaly(inbin))
if (allocated(zvalx)) deallocate(zvalx) ; allocate(zvalx(inbin))

! the bin tags are either the pressures, or the bin index, unless
! there are hard-coded names.
ityp=sta(js)%typ(1)  ! obs type (well, the first in the list, really)
itop=1
if (sta(js)%nbbin==0) then   ! pressure binning (upside down)
  do jp=1,inbin
    write(cbin(jp),'(i4)') int(rmsp(inbin-jp+1)+0.5)
    write(cpop(jp),'(i7)') sta(js)%pop(inbin-jp+1,itmpop)
    ! for overlay, red pop is the signed difference w.r.t to the ref dataset.
    if(loverlay) write(cpop2(jp),'(sp,i7)') &
          sta(js)%pop(inbin-jp+1,itmpop)-sta2(js)%pop(inbin-jp+1,itmpop)
    zvaly(jp)=float(jp)
  enddo
  ! set plot top to 100hPa if type is SATOB or AIREP or param is q or RH
  if ((ityp==142).or.(ityp==143).or.(ityp==144).or.(ityp==145).or. &
      (ityp==82).or.(ityp==83).or.(ityp==85).or.(ityp==86).or.(ityp==87).or. &
      (ityp==1).or.(ityp==3).or.(ityp==9).or.(ityp==11).or.(ityp==13).or. &
      (ityp==19)) then
     do jp=1,inbin
       if (rmsp(jp)>=100.) then ; itop=jp ; exit ; endif
     enddo
  endif
else                         ! for arbitrary binning
  do jp=1,inbin
    if (sta(js)%coorditem==0) then     ! default tag is bin index
      write(cbin(jp),'(3x,i4)') jp  
    else                                ! real values on y-axis
      write(cbin(jp),'(f7.1)') &
        sta(js)%refval+(float(jp)-0.5)*sta(js)%sizebin
    endif  
    write(cpop(jp),'(i7)') sta(js)%pop(jp,itmpop)
    ! for overlay, red pop is the signed difference w.r.t to the ref dataset.
    if(loverlay) write(cpop2(jp),'(sp,i7)') &
          sta(js)%pop(jp,itmpop)-sta2(js)%pop(jp,itmpop)
    zvaly(jp)=float(jp)
  enddo

  ! obstype-specific labelling of the y-axis
  if (((ityp==53).or.(ityp==51)).and.(inbin==27)) then ! 27-channel (R)TOVS tags
    cbin(:)=ctovs(1:27)
  elseif ((ityp==53).and.(inbin==15)) then  ! 15-layer RTOVS retrieval tags
    cbin(:)=csatem15(1:15)
  elseif ((ityp==53).and.(inbin==3)) then   ! 3-layer RTOVS retrieval tags
    cbin(:)=csatem3(1:3)
  elseif ((ityp==65).and.(inbin==7)) then   ! 7-layer SATEM tags
    cbin(:)=csatem7(1:7)
  endif

endif

     ! 3. Population List

     !    This is actually the left axis of an empty subpage with a tiny width.
     !    A centered X space of xdim*xampop is allocated to the axis labels,
     !    The Y space is shrinked by 2.*ydim*zgap to allow for axis labels.

call pnew('SUBPAGE')
call psetc('SUBPAGE_FRAME','OFF')
call psetc('SUBPAGE_FRAME_COLOUR','GREEN')
call psetr('SUBPAGE_X_LENGTH',0.01 )        ! tiny space on right of axis
call psetr('SUBPAGE_X_POSITION',xdim*(1.-xampop)/2.+xdim*xampop )
call psetr('SUBPAGE_Y_LENGTH',ydim*(1.-yamtitle)-2.*ydim*zgap )
call psetr('SUBPAGE_Y_POSITION',ydim*zgap )
call psetc('SUBPAGE_MAP_PROJECTION','NONE')
call psetc('AXIS_ORIENTATION','VERTICAL')
call psetc('AXIS_POSITION','LEFT')
call psetc('AXIS_LINE','OFF')
call psetc('AXIS_TITLE','OFF')
call psetc('AXIS_TICK','OFF')
call psetr('AXIS_MAX_VALUE',float(itop))
call psetr('AXIS_MIN_VALUE',float(inbin))
call psetr('AXIS_TICK_INTERVAL',1.)
call psetr('AXIS_TICK_LABEL_HEIGHT',ydim*zgap/4. )
call psetc('AXIS_TICK_LABEL_COLOUR','BLACK')
call psetc('AXIS_TICK_LABEL_TYPE','LABEL_LIST')
call pset1c('AXIS_TICK_LABEL_LIST',cpop,inbin)
call paxis
!                      overlayed pop list if applicable
if (loverlay) then
  call pnew('SUBPAGE')
  call psetr('SUBPAGE_X_POSITION',xdim*(1.-xampop)/2.+xdim*xampop*.5 )
  call psetc('AXIS_TICK_LABEL_COLOUR',cplcolour( size(cplcolour) ))
  call psetc('AXIS_TICK_LABEL_TYPE','LABEL_LIST')
  call pset1c('AXIS_TICK_LABEL_LIST',cpop2,inbin)
  call paxis
  call psetc('AXIS_TICK_LABEL_COLOUR','BLACK')
endif

     ! 4. Prepare graph Legend (will be generated by pgraph's in the next plot)

call psetc('LEGEND','ON')
if (lpublish) call psetc('LEGEND','OFF')
call psetc('LEGEND_BORDER','OFF')
call psetc('LEGEND_BORDER_COLOUR','OCHRE')
call psetc('LEGEND_BOX_MODE','POSITIONAL' )
call psetr('LEGEND_BOX_X_POSITION',xdim*xamtitle )
call psetr('LEGEND_BOX_X_LENGTH',xdim*(1.-xamtitle) )
call psetr('LEGEND_BOX_Y_POSITION',ydim*(1.-yamtitle) )
call psetr('LEGEND_BOX_Y_LENGTH',ydim*yamtitle*0.99 )
call psetc('LEGEND_ENTRY_PLOT_DIRECTION','COLUMN')
call pseti('LEGEND_COLUMN_COUNT',1)
call psetr('LEGEND_ENTRY_MAXIMUM_WIDTH',xdim*(1.-xamtitle)*0.95 )
call psetr('LEGEND_ENTRY_Y_GAP',0.1 )
call psetc('LEGEND_TEXT_COLOUR','BLACK')
call psetc('LEGEND_TEXT_COMPOSITION','USER_TEXT_ONLY')

      ! 4. Profile of rms & legend

! Find absolute min and max values for x-axis definition
! For rms the min is always zero.
xmin=0.
xmax=0.
do jitm=1,sta(js)%nbitm
  do jp=1,inbin
    ipop=sta(js)%pop(jp,jitm)
    if (ipop>0) then
      if (lstdev) then
        zval=sqrt(  sta(js)%stat(jp,jitm,idxrms)/float(ipop) &
                  -(sta(js)%stat(jp,jitm,idxavg)/float(ipop))**2 )
      else ; zval=sqrt(sta(js)%stat(jp,jitm,idxrms)/float(ipop) ) ; endif
      xmax=max(xmax,zval)
    endif
  enddo
enddo
if (abs(xmin-xmax)<1.e-6) xmax=xmin+0.9  ! security
call defaxis(xmin,xmax,xint)
if (lfixaxes) then            ! option to override axes with hard-coded values.
  if ((sta(js)%par(1)==11003).or.(sta(js)%par(1)==11004).or. &
      (sta(js)%par(1)==11012) ) then   ! wind rms
    xmin=0. ; xmax=10. ; xint=2.
  elseif (sta(js)%par(1)==10195) then    ! geop rms
    xmin=0. ; xmax=100. ; xint=10.
  elseif (sta(js)%par(1)==12001) then    ! T rms
    xmin=0. ; xmax=5. ; xint=1.
  elseif (sta(js)%par(1)==12062) then    ! Tb rms
    xmin=0. ; xmax=1. ; xint=0.2
  elseif (sta(js)%par(1)==13001) then    ! q rms
    xmin=0. ; xmax=0.005 ; xint=0.001
  elseif ((sta(js)%par(1)==13193).or.(sta(js)%par(1)==13192)) then    ! RH rms
    xmin=0. ; xmax=50. ; xint=10.
  endif
endif

      !  Shrink X space by a bit more than xdim*zgap, Y space by 2*ydim*zgap .

call pnew('SUBPAGE')
call psetc('SUBPAGE_FRAME','OFF')
call psetc('SUBPAGE_FRAME_COLOUR','BLACK')
call psetr('SUBPAGE_X_LENGTH',xdim*(1.-xampop)/2.-1.1*xdim*zgap )
call psetr('SUBPAGE_X_POSITION',xdim*zgap )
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
call psetr('AXIS_TICK_LABEL_HEIGHT',ydim*zgap/4. )
call paxis
! the graph title is made with an invisible axis at the top
call psetc('AXIS_ORIENTATION','HORIZONTAL')
call psetc('AXIS_POSITION','TOP')
call psetc('AXIS_TITLE','ON')
call psetc('AXIS_LINE', 'OFF')
call psetc('AXIS_TICK', 'OFF')
call psetc('AXIS_TICK_LABEL','OFF')
call psetr('AXIS_TITLE_HEIGHT',ydim*zgap/2.)
if (lstdev) then ; call psetc('AXIS_TITLE_TEXT','STD.DEV')
  else ;           call psetc('AXIS_TITLE_TEXT','RMS') ; endif
call paxis

call psetc('AXIS_ORIENTATION','VERTICAL')
call psetc('AXIS_POSITION','LEFT')
call psetc('AXIS_TITLE','OFF')
call psetc('AXIS_LINE', 'ON')
call psetc('AXIS_TICK', 'ON')
call psetc('AXIS_TICK_LABEL','ON')
call psetr('AXIS_TICK_INTERVAL',1.)
call psetr('AXIS_TICK_LABEL_HEIGHT',ydim*zgap/4. )
call psetc('AXIS_TICK_LABEL_TYPE','LABEL_LIST')
call pset1c('AXIS_TICK_LABEL_LIST',cbin,inbin)
! vertical axis = pressure classes or obs index (with different ordering)
if (sta(js)%nbbin==0) then
  call psetr('AXIS_MAX_VALUE',float(itop))
  call psetr('AXIS_MIN_VALUE',float(inbin))
else
  call psetr('AXIS_MAX_VALUE',float(sta(js)%nbbin))
  call psetr('AXIS_MIN_VALUE',1.)
endif
call paxis
! curve = one per item
ileg=0
do jitm=1,sta(js)%nbitm
  !                    overlayed curves if applicable
  idxitm=sta(js)%itm(jitm)
  call psetc('GRAPH_SYMBOL','OFF')
  if (loverlay) then
    do jp=1,inbin
      ipop=sta2(js)%pop(jp,jitm)
      zvalx(jp)=zhuge
      if (ipop>=minpop) then
        if (lstdev) then
          zvalx(jp)=sqrt(  sta2(js)%stat(jp,jitm,idxrms)/float(ipop) &
                         -(sta2(js)%stat(jp,jitm,idxavg)/float(ipop))**2 )
        else ; zvalx(jp)=sqrt(sta2(js)%stat(jp,jitm,idxrms)/float(ipop) ) ;endif
      endif
    enddo
    call psetc('GRAPH_TYPE','CURVE')
    call psetc('GRAPH_SYMBOL','OFF')
    call psetc('LEGEND','ON')
    call psetc('GRAPH_LINE_STYLE',cplstyle(    max(1,size(cplstyle)-jitm+1  )))
    call pseti('GRAPH_LINE_THICKNESS',iplthick(max(1,size(iplthick)-jitm+1  )))
    call psetc('GRAPH_LINE_COLOUR',cplcolour(  max(1,size(cplcolour)-jitm+1 )))
    ileg=ileg+1
    if (ileg<10)  write(cleg,'(i1)') ileg
    if (ileg>=10) write(cleg,'(i2)') ileg
    call psetc('LEGEND_USER_TEXT_'//cleg,trim(cobit(idxitm))//'(ref)')
    call pset1r('GRAPH_CURVE_X_VALUES',zvalx,inbin)
    call pset1r('GRAPH_CURVE_Y_VALUES',zvaly,inbin)
    call pgraph
  endif
  !      main curves
  do jp=1,inbin
    ipop=sta(js)%pop(jp,jitm)
    zvalx(jp)=zhuge
    if (ipop>=minpop) then
      if (lstdev) then
        zvalx(jp)=sqrt(  sta(js)%stat(jp,jitm,idxrms)/float(ipop) &
                       -(sta(js)%stat(jp,jitm,idxavg)/float(ipop))**2 )
      else ; zvalx(jp)=sqrt(sta(js)%stat(jp,jitm,idxrms)/float(ipop) ) ; endif
    endif
  enddo
  call psetc('GRAPH_TYPE','CURVE')
  call psetc('GRAPH_SYMBOL','OFF')
  call psetc('LEGEND','ON')
  call psetc('GRAPH_LINE_STYLE',cplstyle(min(jitm,size(cplstyle))) )
  call pseti('GRAPH_LINE_THICKNESS',iplthick(min(jitm,size(iplthick))) )
  call psetc('GRAPH_LINE_COLOUR',cplcolour(min(jitm,size(cplcolour))) )
  ileg=ileg+1
  if (ileg<10)  write(cleg,'(i1)') ileg
  if (ileg>=10) write(cleg,'(i2)') ileg
  call psetc('LEGEND_USER_TEXT_'//cleg,trim(cobit(idxitm)))
  call pset1r('GRAPH_CURVE_X_VALUES',zvalx,inbin)
  call pset1r('GRAPH_CURVE_Y_VALUES',zvaly,inbin)
  call pgraph

  ! Plot symbols at isolated levels if any
  !              overlayed symbols if applicable
  if (loverlay) then
    lisol=.false.
    do jp=1,inbin
      ipb=jp-1 ; if (ipb<1) ipb=2           ! pressure below (except bottom)
      ipa=jp+1 ; if (ipa>inbin) ipa=inbin-1 ! pressure above (except top)
      ipop=sta2(js)%pop(jp,jitm)
      ipopb=sta2(js)%pop(ipb,jitm)
      ipopa=sta2(js)%pop(ipa,jitm)
      if ( (ipop>=minpop).and.(ipopb<minpop).and.(ipopa<minpop) ) then
        lisol=.true.
      else
        zvalx(jp)=zhuge
      endif
    enddo
    if (lisol) then
      call psetc('LEGEND','OFF')
      call psetc('GRAPH_SYMBOL','ON')
      call psetc('GRAPH_SYMBOL_COLOUR', &
                            cplcolour(  max(1,size(cplcolour)-jitm+1 )))
      call pseti('GRAPH_SYMBOL_MARKER_INDEX',jitm+2)
      call psetr('GRAPH_X_SUPPRESS_ABOVE',zhuge/2.)
      call psetc('GRAPH_MISSING_DATA_MODE','IGNORE')
      call pset1r('GRAPH_CURVE_X_VALUES',zvalx,inbin)
! deactivated on 2000-04-19 because of MAGICS bug
!      print*,'#DBUG# call pgraph'
!      call pgraph
!      print*,'#DBUG# return from pgraph'
    endif
  endif
  !           main symbols
  lisol=.false.
  do jp=1,inbin
    ipb=jp-1 ; if (ipb<1) ipb=2           ! pressure below (except bottom)
    ipa=jp+1 ; if (ipa>inbin) ipa=inbin-1 ! pressure above (except top)
    ipop=sta(js)%pop(jp,jitm)
    ipopb=sta(js)%pop(ipb,jitm)
    ipopa=sta(js)%pop(ipa,jitm)
    if ( (ipop>=minpop).and.(ipopb<minpop).and.(ipopa<minpop) ) then
      lisol=.true.
    else
      zvalx(jp)=1000. !zhuge
    endif
  enddo
  if (lisol) then
    call psetc('LEGEND','OFF')
    call psetc('GRAPH_SYMBOL','ON')
    call psetc('GRAPH_SYMBOL_COLOUR',cplcolour(min(jitm,size(cplcolour))) )
    call pseti('GRAPH_SYMBOL_MARKER_INDEX',jitm+2)
    call psetr('GRAPH_X_SUPPRESS_ABOVE',999.)
    call psetc('GRAPH_MISSING_DATA_MODE','IGNORE')
do jp=1,inbin
       print*,'#DBUG# jp,zvalx zvaly =',jp,zvalx(jp),zvaly(jp)
enddo
    call pset1r('GRAPH_CURVE_X_VALUES',zvalx,inbin)
! deactivated on 2000-04-19 because of MAGICS bug
!      print*,'#DBUG# call pgraph'
!    call pgraph
!      print*,'#DBUG# return from pgraph'
  endif

enddo
call psetc('LEGEND','OFF')
call psetc('GRAPH_SYMBOL','OFF')

      ! 6. Profile of bias (done in a subroutine to reduce the size of this one)

call plotrmsbias(js,inbin,cbin,zvaly,itop,xdim,ydim,yamtitle,xampop,zgap)

return
end

