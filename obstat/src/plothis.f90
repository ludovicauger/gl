subroutine plothis(js,xdim,ydim,ctypar,cpif,lpublish)

   ! Generate a classic histogram plot for stat no.js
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

real, allocatable :: zvalx(:),zvaly(:)

real, parameter :: yamtit=0.2       ! amount of y space used for title
real, parameter :: yamsub=0.2       ! amount of y space used for subtitles
real, parameter :: zgap=0.08      ! amount of x & y space used as margin
                                  ! for axes
real xmin,xmax,xint,ymin,ymax,ymax2,yint             ! min,max,interval for axes
integer idxitm                    ! item index in cobit
logical loddbin   ! true if number of bins is odd
character (len=80) :: cbuf       ! buffer string for subtitles

integer jitm,jbin,ibin
real zpop,zpop2,zlo,xsubdim,zzz

   ! A classic histogram plot contains 5 subpages/text boxes :
   !          ------------------------------------------
   !          !     Title                              !
   !          ------------------------------------------
   !          !   subtitle & stats ! subtitle & stats  !
   !          ------------------------------------------
   !          !   histog omb       !  histog oma       !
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
  call psetr('TEXT_BOX_X_LENGTH',xdim/2.-xdim*zgap/4.-0.1 )
  if (jitm==1) call psetr('TEXT_BOX_X_POSITION',xdim*zgap/4. )
  if (jitm==2) call psetr('TEXT_BOX_X_POSITION',xdim/2.+xdim*zgap/4. )
  call psetr('TEXT_BOX_Y_LENGTH',ydim*yamsub-0.02 )
  call psetr('TEXT_BOX_Y_POSITION',ydim-ydim*(yamtit+yamsub) )
  call pseti('TEXT_LINE_COUNT',4)
  idxitm=sta(js)%itm(jitm)
  call psetc('TEXT_LINE_1',trim(cobit(idxitm)))

  ! Text contents are quite different with and without overlay.
  if (.not.loverlay) then
    zpop=float(sum(sta(js)%pop(:,jitm)))
    if (zpop==0.) zpop=ztiny      ! security
    write(cbuf,'(''nb='',i12,''      rms='',g14.3)') &
        sum(sta(js)%pop(:,jitm)),sqrt(sta(js)%stat(1,jitm,idxrms)/zpop)
    call psetc('TEXT_LINE_2',cbuf)
    write(cbuf,'(''mean='',g14.3,''    std='',g14.3)')  &
         sta(js)%stat(1,jitm,idxavg)/zpop, &
         sqrt( sta(js)%stat(1,jitm,idxrms)/zpop -      &
              (sta(js)%stat(1,jitm,idxavg)/zpop)**2  )
    call psetc('TEXT_LINE_3',cbuf)
    write(cbuf,'('' min='',g14.3,''    max='',g14.3)')  &
            sta(js)%stat(1,jitm,idxmin),sta(js)%stat(1,jitm,idxmax)
    call psetc('TEXT_LINE_4',cbuf)

  else                            ! More complex & compact text if overlay.
    zpop=float(sum(sta(js)%pop(:,jitm)))
    zpop2=float(sum(sta2(js)%pop(:,jitm)))
    if (zpop==0.)  zpop=ztiny       ! security
    if (zpop2==0.) zpop2=ztiny      ! security
    write(cbuf,'('' nb='',i9,'' (ref='',i9,'')  rms='',g12.3, &
                                              & ''('',g12.3,'')'')') &
             sum(sta(js)%pop(:,jitm)),sum(sta2(js)%pop(:,jitm)), &
             sqrt( sta(js)%stat(1,jitm,idxrms)/zpop), &
             sqrt(sta2(js)%stat(1,jitm,idxrms)/zpop2)
    call psetc('TEXT_LINE_2',cbuf)
    write(cbuf,'(''mean='',g12.3,''('',g12.3,'')  std='',g12.3, &
                               & ''('',g12.3,'')'')')  &
         sta(js)%stat(1,jitm,idxavg)/zpop, &
         sta2(js)%stat(1,jitm,idxavg)/zpop, &
         sqrt( sta(js)%stat(1,jitm,idxrms)/zpop -      &
              (sta(js)%stat(1,jitm,idxavg)/zpop)**2  ), &
         sqrt( sta2(js)%stat(1,jitm,idxrms)/zpop2 -      &
              (sta2(js)%stat(1,jitm,idxavg)/zpop2)**2  )
    call psetc('TEXT_LINE_3',cbuf)
    write(cbuf,'('' min='',g12.3,''('',g12.3,'')  max='',g12.3, &
                               & ''('',g12.3,'')'')')  &
            sta(js)%stat(1,jitm,idxmin),sta2(js)%stat(1,jitm,idxmin), &
            sta(js)%stat(1,jitm,idxmax),sta2(js)%stat(1,jitm,idxmax)
    write(cbuf,'('' min='',g12.3,''('',g12.3,'')  max='',g12.3, &
                               & ''('',g12.3,'')'')')  &
            sta(js)%stat(1,jitm,idxmin),sta2(js)%stat(1,jitm,idxmin), &
            sta(js)%stat(1,jitm,idxmax),sta2(js)%stat(1,jitm,idxmax)
    call psetc('TEXT_LINE_4',cbuf)
  endif
  call ptext
enddo

      ! 3. Allocate value arrays

if (allocated(zvalx)) deallocate(zvalx) ; allocate(zvalx(sta(js)%nbbin))
if (allocated(zvaly)) deallocate(zvaly) ; allocate(zvaly(sta(js)%nbbin))
loddbin=.false.
if (mod(sta(js)%nbbin,2)==1) loddbin=.true.
do jbin=1,sta(js)%nbbin
  ! Invert magic formulae to find the bin boundaries
  ibin=jbin
  if (loddbin) then
    zlo=sta(js)%sizebin*( float(ibin-(sta(js)%nbbin+1)/2) - 0.5 ) &
        + sta(js)%refval
  else
    zlo=sta(js)%sizebin*  float(ibin-sta(js)%nbbin/2-1) &
        + sta(js)%refval
  endif
  zvalx(jbin)=zlo+sta(js)%sizebin/2.     ! middle of class
enddo

      ! 4. Graphs of two items.

! Find absolute max value for common y-axis definition
ymin=0.
ymax=maxval(sta(js)%pop(:,1:min(2,sta(js)%nbitm)))
if (loverlay) ymax2=maxval(sta2(js)%pop(:,1:min(2,sta2(js)%nbitm)))
if (loverlay) ymax=max(ymax,ymax2)
if (abs(ymin-ymax)<1.e-6) ymax=ymin+0.9  ! security
call defaxis(ymin,ymax,yint)

loopitems : do jitm=1,min(2,sta(js)%nbitm)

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
! horizontal axis = to span all bin values
call psetc('AXIS_ORIENTATION','HORIZONTAL')
call psetc('AXIS_POSITION','BOTTOM')
call psetc('AXIS_TITLE','OFF')
call psetc('AXIS_LINE', 'ON')
call psetc('AXIS_TICK', 'ON')
call psetc('AXIS_TICK_LABEL','ON')
call psetr('AXIS_MIN_VALUE',zvalx(1) )
call psetr('AXIS_MAX_VALUE',zvalx(sta(js)%nbbin) )
call psetr('AXIS_TICK_INTERVAL',sta(js)%sizebin*5 )
call psetc('AXIS_TICK_LABEL_TYPE','NUMBER')
call psetr('AXIS_TICK_LABEL_HEIGHT',ydim*zgap/4. )
call paxis
! vertical axis = population
call psetc('AXIS_ORIENTATION','VERTICAL')
call psetc('AXIS_POSITION','LEFT')
call psetc('AXIS_TITLE','OFF')
call psetc('AXIS_LINE', 'ON')
call psetc('AXIS_TICK', 'ON')
call psetc('AXIS_TICK_LABEL','ON')
call psetr('AXIS_MIN_VALUE',0.)
call psetr('AXIS_MAX_VALUE',ymax)
call psetc('AXIS_TICK_LABEL_TYPE','NUMBER')
call psetr('AXIS_TICK_INTERVAL',yint)
call psetr('AXIS_TICK_LABEL_HEIGHT',ydim*zgap/4. )
call paxis
call psetc('GRAPH_TYPE','BAR')
call psetc('GRAPH_SHADE','OFF')
! width is nbbin-1 because the edge bars have half-width only
call psetr('GRAPH_BAR_WIDTH',xsubdim/abs(sta(js)%nbbin-1+ztiny) )
call pset1r('GRAPH_BAR_X_VALUES',zvalx,sta(js)%nbbin)
!                 overlayed bar-graph if applicable
if (loverlay) then
  do jbin=1,sta(js)%nbbin
    zvaly(jbin)=sta2(js)%pop(jbin,jitm)
  enddo
  call psetc('GRAPH_BAR_COLOUR',cplcolour(  max(1,size(cplcolour)-jitm+1 )))
  call pset1r('GRAPH_BAR_Y_UPPER_VALUES',zvaly,sta2(js)%nbbin)
  call pgraph
endif
! this works, but it is not pretty.
!call psetc('GRAPH_BAR_LINE_STYLE',cplstyle(min(jitm,size(cplstyle))) )
! curve = the population
do jbin=1,sta(js)%nbbin
  zvaly(jbin)=sta(js)%pop(jbin,jitm)
enddo
call psetc('GRAPH_BAR_COLOUR',cplcolour(min(jitm,size(cplcolour))) )
call pset1r('GRAPH_BAR_Y_UPPER_VALUES',zvaly,sta(js)%nbbin)
call pgraph

enddo loopitems

return
end

