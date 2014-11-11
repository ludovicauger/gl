subroutine plotime(js,js2,xdim,ydim,ctypar,cpif,lpublish,ldairs,ldiasi,ldcris,ldplotbias)

   ! Generate a time profile plot for stat no.js
   ! In a Magics page of size (xdim,ydim)

use globvar
use general
use obsdata
use statsoft
use bufrcodes
implicit none

integer, intent(in) :: js,js2   ! index of soft stat to plot
character (len=*), intent(in) :: ctypar,cpif  !plot title strings summarizing 
                                ! (type,area) and (param,instr,flagselector)
real, intent(in) :: xdim,ydim   ! dimension of allocated plot page
logical, intent(in) :: lpublish ! alters plot for publishing
logical, intent(in) :: ldairs   ! airs data
logical, intent(in) :: ldiasi   ! iasi data
logical, intent(in) :: ldcris   ! CrIS data
logical, intent(in) :: ldplotbias ! plot bias curves

real, allocatable :: zvalx(:),zvaly(:)
character (len=8), allocatable :: cpop(:),ctim(:)
character (len=20), allocatable :: cpop2(:)

real, parameter :: yamtit=0.2       ! amount of y space used for title
real, parameter :: yamsub=0.2       ! amount of y space used for subtitles
real, parameter :: zgap=0.08      ! amount of x & y space used as margin
                                  ! for axes
real ymin,ymax,yint,yunit   ! min,max,interval,unit for axes
integer idxitm,inbin              ! item index in cobit, nbbin
logical loddbin   ! true if number of bins is odd
character (len=80) :: cbuf       ! buffer string for subtitles
character (len=10) :: clrefval

integer jitm,jbin,ibin,ipop,itm2loc,inumbdiff
real zpop,zpop2,zlo,xsubdim,zzz,zval

   ! A time profile plot contains 5 subpages/text boxes :
   !          ------------------------------------------
   !          !     Title                              !
   !          ------------------------------------------
   !          !   subtitle & stats ! subtitle & stats  !
   !          ------------------------------------------
   !          !   profile item1    !  profile item2    !
   !          ------------------------------------------

!       1. Title

call psetc('SUBPAGE_FRAME','OFF')
call psetc('TEXT_BORDER','ON')
call psetc('TEXT_BORDER_COLOUR','WHITE')
call psetc('TEXT_MODE','POSITIONAL')
call psetr('TEXT_BOX_X_POSITION',0.01)
call psetr('TEXT_BOX_X_LENGTH',xdim-0.02)
call psetr('TEXT_BOX_Y_POSITION',ydim-ydim*yamtit )
call psetr('TEXT_BOX_Y_LENGTH',ydim*yamtit-0.02 )
call psetc('TEXT_QUALITY','MEDIUM')
call psetc('TEXT_COLOUR','BLACK')
call psetc('TEXT_JUSTIFICATION','LEFT')
call pseti('TEXT_LINE_COUNT',3)
call psetc('TEXT_LINE_1',trim(ctitle) )
call psetc('TEXT_LINE_2',ctypar)
call psetc('TEXT_LINE_3',cpif)
call ptext

      ! 2. Subtitles

call psetc('TEXT_BORDER','ON')
call psetc('TEXT_BORDER_COLOUR','GREEN')
call psetc('TEXT_MODE','POSITIONAL')
call psetc('TEXT_JUSTIFICATION','CENTRE')
do jitm=1,min(2,sta(js)%nbitm)
  if ((sta(js)%itm(jitm)==18 .or. (sta(js)%itm(jitm)==21)).and..not.ldplotbias) cycle
  if (sta(js)%itm(jitm)==8 .and..not.lplotobs) cycle
  call psetr('TEXT_BOX_X_LENGTH',xdim/2.-xdim*zgap/4.-0.1 )
  if (jitm==1) call psetr('TEXT_BOX_X_POSITION',xdim*zgap/4. )
  if (jitm==2) call psetr('TEXT_BOX_X_POSITION',xdim/2.+xdim*zgap/4. )
  call psetr('TEXT_BOX_Y_LENGTH',ydim*yamsub-0.12 )
  call psetr('TEXT_BOX_Y_POSITION',ydim-ydim*(yamtit+yamsub)+0.1 )
  call pseti('TEXT_LINE_COUNT',2)
  idxitm=sta(js)%itm(jitm)
  call psetc('TEXT_LINE_1',trim(cobit(idxitm)))
  if (abs(sta(js)%refval-nint(sta(js)%refval))>0.05) then
    write(clrefval,'(F4.1,A1)') sta(js)%refval,'h'
  else
    write(clrefval,'(I3,A1)') nint(sta(js)%refval),'h'
  endif
  if (lstdev) then
    call psetc('TEXT_LINE_2','std dev  time slots  (refval:' // trim(clrefval) // ')' )
  else
    call psetc('TEXT_LINE_2','rms  time slots  (ref' // trim(clrefval) // ')' )
  endif
  call ptext
enddo

      ! 3. Allocate value arrays

inbin=sta(js)%nbbin
if (allocated(zvalx)) deallocate(zvalx)
allocate(zvalx(inbin))
if (allocated(zvaly)) deallocate(zvaly)
allocate(zvaly(inbin))
if (allocated(cpop)) deallocate(cpop)
allocate(cpop(inbin))
if (allocated(cpop2)) deallocate(cpop2)
allocate(cpop2(inbin))
if (allocated(ctim)) deallocate(ctim)
allocate(ctim(inbin))
! Reduce the number of time ticks to max 24.
do jbin=1,sta(js)%nbbin
  ! Invert time profile binning formula used in updsoft to get central hour
  !!!zvalx(jbin)=sta(js)%refval+sta(js)%sizebin*(float(jbin-1))
  zvalx(jbin)=sta(js)%sizebin*(float(jbin-1))
  ! Time of the day for labels
  if (abs(zvalx(jbin)-float(int(zvalx(jbin))))<0.1) then
    !!write(ctim(jbin),'(i2)') modulo(int(zvalx(jbin)),24)
    write(ctim(jbin),'(i2)') int(zvalx(jbin))
  else
    !!write(ctim(jbin),'(F4.1)') modulo(zvalx(jbin),24.)
    write(ctim(jbin),'(F4.1)') zvalx(jbin)
  endif
enddo

      ! 4. Graphs of two items rms's

! Find absolute max rms value for common y-axis definition
ymin=0.
ymax=0.
do jitm=1,min(2,sta(js)%nbitm)
  if ((sta(js)%itm(jitm)==18 .or. (sta(js)%itm(jitm)==21)).and..not.ldplotbias) cycle
  if (sta(js)%itm(jitm)==8 .and..not.lplotobs) cycle
  do jbin=1,sta(js)%nbbin
    ipop=sta(js)%pop(jbin,1,1,jitm)
    write(cpop(jbin),'(i8)') ipop
    if (ipop>0) then
!!!      zval=sta(js)%stat(jbin,1,1,jitm,idxavg)/float(ipop) !for average
        if (lstdev) then
          zval=sqrt(  sta(js)%stat(jbin,1,1,jitm,idxrms)/float(ipop) &
                      -(sta(js)%stat(jbin,1,1,jitm,idxavg)/float(ipop))**2 )
        else
          zval=sqrt(sta(js)%stat(jbin,1,1,jitm,idxrms)/float(ipop) )
        endif
      ymin=min(ymin,zval)
      ymax=max(ymax,zval)
    endif
    if (loverlay) then
      itm2loc=sta(js)%itm2loc(jitm)
      if (itm2loc==nindef) cycle
      ipop=sta2(js2)%pop(jbin,1,1,itm2loc)
      write(6,*) sta(js)%pop(jbin,1,1,jitm),ipop,js2,jbin,itm2loc
      ! for overlay, red pop is the signed diff w.r.t. the ref dataset.
      inumbdiff=sta(js)%pop(jbin,1,1,jitm)-ipop
      if (inumbdiff > 0) then
        write(cpop2(jbin),'(A,1x,i10,1x,A)') "<font colour='black'>",inumbdiff,"</font>"
      elseif (inumbdiff < 0) then
        write(cpop2(jbin),'(A,1x,i10,1x,A)') "<font colour='red'>",inumbdiff,"</font>"
      else
        cpop2(jbin)='  '
      endif

      if (ipop>0) then
!!!        zval=sta2(js2)%stat(jbin,1,1,itm2loc,idxavg)/float(ipop) !for average
        if (lstdev) then
          zval=sqrt(  sta2(js2)%stat(jbin,1,1,itm2loc,idxrms)/float(ipop) &
                    -(sta2(js2)%stat(jbin,1,1,itm2loc,idxavg)/float(ipop))**2 )
        else
          zval=sqrt(sta2(js2)%stat(jbin,1,1,itm2loc,idxrms)/float(ipop) )
        endif
        ymin=min(ymin,zval)
        ymax=max(ymax,zval)
      endif
    endif
  enddo
enddo
ymin=0.   ! for rms
if (abs(ymin-ymax)<1.e-6) ymax=ymin+0.9  ! security
call defaxis(ymin,ymax,yint,yunit)

loopitems : do jitm=1,min(2,sta(js)%nbitm)
  if ((sta(js)%itm(jitm)==18 .or. (sta(js)%itm(jitm)==21)).and..not.ldplotbias) cycle
  if (sta(js)%itm(jitm)==8 .and..not.lplotobs) cycle

      !  Shrink X space by a bit more than xdim*zgap, Y space by 2*ydim*zgap .

call pnew('SUBPAGE')
call psetc('SUBPAGE_FRAME','OFF')
call psetc('SUBPAGE_FRAME_COLOUR','BLACK')
xsubdim=xdim/2.-1.3*xdim*zgap
call psetr('SUBPAGE_X_LENGTH',xsubdim )
if (jitm==1) call psetr('SUBPAGE_X_POSITION',xdim*zgap )
if (jitm==2) call psetr('SUBPAGE_X_POSITION',xdim/2.+xdim*zgap )
call psetr('SUBPAGE_Y_LENGTH',ydim*(1.-yamtit-yamsub)-2.*ydim*zgap )
call psetr('SUBPAGE_Y_POSITION',ydim*zgap )
call psetc('SUBPAGE_MAP_PROJECTION','NONE')
! bottom horizontal axis = to span all bin values
call psetc('AXIS_ORIENTATION','HORIZONTAL')
call psetc('AXIS_POSITION','BOTTOM')
call psetc('AXIS_TITLE','OFF')
call psetc('AXIS_LINE', 'ON')
call psetc('AXIS_TICK', 'ON')
call psetc('AXIS_TICK_LABEL','ON')
call psetr('AXIS_MIN_VALUE',zvalx(1)-.5)
call psetr('AXIS_MAX_VALUE',zvalx(sta(js)%nbbin) )
! Reduce the number of time ticks to max 24.
call psetr('AXIS_TICK_INTERVAL',sta(js)%sizebin)
!call psetc('AXIS_TICK_LABEL_TYPE','NUMBER')
if (sta(js)%nbbin > 48) then
  call psetr('AXIS_TICK_LABEL_HEIGHT',ydim*zgap/8.)
elseif (sta(js)%nbbin > 36) then
  call psetr('AXIS_TICK_LABEL_HEIGHT',ydim*zgap/6.)
else
  call psetr('AXIS_TICK_LABEL_HEIGHT',ydim*zgap/4.)
endif
call psetc('AXIS_TICK_LABEL_TYPE','LABEL_LIST')
call pset1c('AXIS_TICK_LABEL_LIST',ctim,sta(js)%nbbin)
call paxis
! top axis = list of populations
call psetc('AXIS_POSITION','TOP')
call psetc('AXIS_LINE', 'OFF')
call psetc('AXIS_TICK', 'OFF')
call psetc('AXIS_TICK_LABEL_TYPE','LABEL_LIST')
if (sta(js)%nbbin>7) call psetc('AXIS_TICK_LABEL_ORIENTATION','VERTICAL')
call pset1c('AXIS_TICK_LABEL_LIST',cpop,sta(js)%nbbin)
call paxis
if (loverlay) then
  call psetc  ('TEXT_HTML',  'on')
  call psetc('AXIS_TICK_LABEL_COLOUR',cplcolour(max(1,size(cplcolour))))
  call psetc('AXIS_TICK_LABEL_TYPE','LABEL_LIST')
  call pset1c('AXIS_TICK_LABEL_LIST',cpop2,sta(js)%nbbin)
  call paxis
  call psetc('AXIS_TICK_LABEL_COLOUR','BLACK')
endif
call psetc('AXIS_TICK_LABEL_ORIENTATION','HORIZONTAL')
! vertical axis
call psetc('AXIS_ORIENTATION','VERTICAL')
call psetc('AXIS_POSITION','LEFT')
call psetc('AXIS_TITLE','OFF')
call psetc('AXIS_LINE', 'ON')
call psetc('AXIS_TICK', 'ON')
call psetc('AXIS_TICK_LABEL','ON')
call psetr('AXIS_MIN_VALUE',ymin)
call psetr('AXIS_MAX_VALUE',ymax)
call psetc('AXIS_TICK_LABEL_TYPE','NUMBER')
call psetr('AXIS_TICK_INTERVAL',yint)
call psetr('AXIS_TICK_LABEL_HEIGHT',ydim*zgap/4. )
call paxis
call psetc('GRAPH_TYPE','BAR')
call psetc('GRAPH_SHADE','OFF')
! width is nbbin-1 because the edge bars have half-width only
!call psetr('GRAPH_BAR_WIDTH',xsubdim/abs(sta(js)%nbbin-1+ztiny) )
call pset1r('GRAPH_BAR_X_VALUES',zvalx,sta(js)%nbbin)
!                 overlayed bar-graph if applicable
if (loverlay) then
  do jbin=1,sta(js)%nbbin
    itm2loc=sta(js)%itm2loc(jitm)
    if (itm2loc==nindef) cycle
    ipop=sta2(js2)%pop(jbin,1,1,itm2loc)
    if (ipop>0) then
!!!      zvaly(jbin)=sta2(js2)%stat(jbin,1,1,itm2loc,idxavg)/float(ipop)  ! for average
      if (lstdev) then
        zvaly(jbin)=sqrt(  sta2(js2)%stat(jbin,1,1,itm2loc,idxrms)/float(ipop) &
                  -(sta2(js2)%stat(jbin,1,1,itm2loc,idxavg)/float(ipop))**2 )
      else
        zvaly(jbin)=sqrt(sta2(js2)%stat(jbin,1,1,itm2loc,idxrms)/float(ipop) )
      endif
    else
      zvaly(jbin)=0.
    endif
  enddo
  call psetc('GRAPH_BAR_COLOUR',cplcolour(  max(1,size(cplcolour) )))
  call pset1r('GRAPH_BAR_Y_UPPER_VALUES',zvaly,sta2(js2)%nbbin)
  call pgraph
endif
! this works, but it is not pretty.
!call psetc('GRAPH_BAR_LINE_STYLE',cplstyle(min(jitm,size(cplstyle))) )
do jbin=1,sta(js)%nbbin
  ipop=sta(js)%pop(jbin,1,1,jitm)
  if (ipop>0) then
!!!    zvaly(jbin)=sta(js)%stat(jbin,1,1,jitm,idxavg)/float(ipop) ! foraverage
    if (lstdev) then
      zvaly(jbin)=sqrt(  sta(js)%stat(jbin,1,1,jitm,idxrms)/float(ipop) &
                -(sta(js)%stat(jbin,1,1,jitm,idxavg)/float(ipop))**2 )
    else
      zvaly(jbin)=sqrt(sta(js)%stat(jbin,1,1,jitm,idxrms)/float(ipop) )
    endif
  else
    zvaly(jbin)=0.
  endif
enddo
call psetc('GRAPH_BAR_COLOUR',cplcolour(min(jitm,size(cplcolour))) )
call pset1r('GRAPH_BAR_Y_UPPER_VALUES',zvaly,sta(js)%nbbin)
call pgraph

enddo loopitems

return
end

