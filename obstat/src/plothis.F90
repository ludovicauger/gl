subroutine plothis(js,js2,xdim,ydim,ctypar,cpif,lpublish,ldairs,ldiasi,ldplothistbias)

   ! Generate a classic histogram plot for stat no.js
   ! In a Magics page of size (xdim,ydim)

   ! Modifications
   !  20080215 P. Poli       Add support for IASI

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
logical, intent(in) :: ldplothistbias   ! plot bias histogram

real, allocatable :: zvalx(:),zvaly(:),zvalxx(:)

real, parameter :: yamtit=0.2       ! amount of y space used for title
real, parameter :: yamsub=0.2       ! amount of y space used for subtitles
real, parameter :: zgap=0.08      ! amount of x & y space used as margin
                                  ! for axes
real xmin,xmax,xint,ymin,ymax,yint,yunit  ! min,max,interval, unit for axes
integer idxitm                    ! item index in cobit
logical loddbin   ! true if number of bins is odd
logical llgps
character (len=80) :: cbuf       ! buffer string for subtitles

integer jitm,jbin,ibin,ityp
real zpop,zpop2,zlo,xsubdim,zzz,zylen
real zavg,zstd,zavg2,zstd2
real zx(14),zy(14),zx2(14),zy2(14),zxz(2),zyz(2)
real zmult

   ! A classic histogram plot contains 5 subpages/text boxes :
   !          ------------------------------------------
   !          !     Title                              !
   !          ------------------------------------------
   !          !   subtitle & stats ! subtitle & stats  !
   !          ------------------------------------------
   !          !   histog omb       !  histog oma       !
   !          ------------------------------------------

ityp=sta(js)%par(1)  ! report type (well, the first in the list, really)
if  (ityp==250) then
  llgps=.true.
else
  llgps=.false.
endif 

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
  if ((sta(js)%itm(jitm)==18 .or. (sta(js)%itm(jitm)==21)).and..not.ldplothistbias) cycle
  if (sta(js)%itm(jitm)==8 .and..not.lplotobs) cycle
  call psetr('TEXT_BOX_X_LENGTH',xdim/2.-xdim*zgap/4.-0.1 )
  if (jitm==1) call psetr('TEXT_BOX_X_POSITION',xdim*zgap/4. )
  if (jitm==2) call psetr('TEXT_BOX_X_POSITION',xdim/2.+xdim*zgap/4. )
  call psetr('TEXT_BOX_Y_LENGTH',ydim*yamsub-0.02 )
  call psetr('TEXT_BOX_Y_POSITION',ydim-ydim*(yamtit+yamsub) )
  call pseti('TEXT_LINE_COUNT',4)
  idxitm=sta(js)%itm(jitm)
  call psetc('TEXT_LINE_1',trim(cobit(idxitm)))

  ! Text contents are quite different with and without overlay.
  zpop=float(sum(sta(js)%pop(:,:,:,jitm)))
  if (zpop==0.) zpop=ztiny      ! security
  zavg=sta(js)%stat(1,1,1,jitm,idxavg)/zpop
  zstd=sqrt( max(0.,sta(js)%stat(1,1,1,jitm,idxrms)/zpop - zavg**2  )) 
  if (.not.loverlay) then
   
    !observed values are printed with higher precision
    if (trim(cobit(sta(js)%itm(jitm)))=='datum observed value') then
      write(cbuf,'(''nb='',i12,''      rms='',g14.6)') &
        sum(sta(js)%pop(:,:,:,jitm)),sqrt(sta(js)%stat(1,1,1,jitm,idxrms)/zpop)
      call psetc('TEXT_LINE_2',cbuf)
      write(cbuf,'(''mean='',g14.6,''    std='',g14.6)') zavg,zstd
      call psetc('TEXT_LINE_3',cbuf)
      write(cbuf,'('' min='',g14.6,''    max='',g14.6)')  &
            sta(js)%stat(1,1,1,jitm,idxmin),sta(js)%stat(1,1,1,jitm,idxmax)
      call psetc('TEXT_LINE_4',cbuf)
    else
      write(cbuf,'(''nb='',i12,''      rms='',g14.3)') &
        sum(sta(js)%pop(:,:,:,jitm)),sqrt(sta(js)%stat(1,1,1,jitm,idxrms)/zpop)
      call psetc('TEXT_LINE_2',cbuf)
      write(cbuf,'(''mean='',g14.3,''    std='',g14.3)') zavg,zstd
      call psetc('TEXT_LINE_3',cbuf)
      write(cbuf,'('' min='',g14.3,''    max='',g14.3)')  &
            sta(js)%stat(1,1,1,jitm,idxmin),sta(js)%stat(1,1,1,jitm,idxmax)
      call psetc('TEXT_LINE_4',cbuf)
    endif

  elseif (jitm<=sta2(js2)%nbitm) then ! More complex & compact text if overlay.
    zpop2=float(sum(sta2(js2)%pop(:,:,:,jitm)))
    if (zpop2==0.) zpop2=ztiny      ! security
    zavg2=sta2(js2)%stat(1,1,1,jitm,idxavg)/zpop2
    zstd2=sqrt( max(0.,sta2(js2)%stat(1,1,1,jitm,idxrms)/zpop2 - zavg2**2  ))
    write(cbuf,'('' nb='',i9,'' (ref='',i9,'')  rms='',g12.3, &
                                              & ''('',g12.3,'')'')') &
             sum(sta(js)%pop(:,:,:,jitm)),sum(sta2(js2)%pop(:,:,:,jitm)), &
             sqrt( sta(js)%stat(1,1,1,jitm,idxrms)/zpop), &
             sqrt(sta2(js2)%stat(1,1,1,jitm,idxrms)/zpop2)
    call psetc('TEXT_LINE_2',cbuf)
    write(cbuf,'(''mean='',g12.3,''('',g12.3,'')  std='',g12.3, &
                               & ''('',g12.3,'')'')')  &
         zavg,zavg2,zstd,zstd2
    call psetc('TEXT_LINE_3',cbuf)
    write(cbuf,'('' min='',g12.3,''('',g12.3,'')  max='',g12.3, &
                               & ''('',g12.3,'')'')')  &
            sta(js)%stat(1,1,1,jitm,idxmin),sta2(js2)%stat(1,1,1,jitm,idxmin), &
            sta(js)%stat(1,1,1,jitm,idxmax),sta2(js2)%stat(1,1,1,jitm,idxmax)
    write(cbuf,'('' min='',g12.3,''('',g12.3,'')  max='',g12.3, &
                               & ''('',g12.3,'')'')')  &
            sta(js)%stat(1,1,1,jitm,idxmin),sta2(js2)%stat(1,1,1,jitm,idxmin), &
            sta(js)%stat(1,1,1,jitm,idxmax),sta2(js2)%stat(1,1,1,jitm,idxmax)
    call psetc('TEXT_LINE_4',cbuf)
  endif
  call ptext
enddo

      ! 3. Allocate value arrays

if (allocated(zvalx)) deallocate(zvalx)
allocate(zvalx(sta(js)%nbbin))
if (allocated(zvaly)) deallocate(zvaly)
allocate(zvaly(sta(js)%nbbin))
if (allocated(zvalxx)) deallocate(zvalxx)
allocate(zvalxx(sta(js)%nbbin))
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

zmult=1.
zvalxx(:)=zvalx(:)*zmult

      ! 4. Graphs of two items.

! Find absolute max value for common y-axis definition
ymin=0.
ymax=-99999999.
do jitm=1,min(2,sta(js)%nbitm)
  if ((sta(js)%itm(jitm)==18 .or. (sta(js)%itm(jitm)==21)).and..not.ldplothistbias) cycle
  if (sta(js)%itm(jitm)==8 .and..not.lplotobs) cycle
  if (ymax<maxval(sta(js)%pop(:,:,:,jitm))) ymax=maxval(sta(js)%pop(:,:,:,jitm))
  if (loverlay .and. jitm<=sta2(js2)%nbitm) then
    if (ymax<maxval(sta2(js2)%pop(:,:,:,jitm))) ymax=maxval(sta2(js2)%pop(:,:,:,jitm))
  endif
enddo
if (abs(ymin-ymax)<1.e-6) ymax=ymin+0.9  ! security
if (lwhiskers) ymax=ymax*1.08
call defaxis(ymin,ymax,yint,yunit)

loopitems : do jitm=1,min(2,sta(js)%nbitm)
  if ((sta(js)%itm(jitm)==18 .or. (sta(js)%itm(jitm)==21)).and..not.ldplothistbias) cycle
  if (sta(js)%itm(jitm)==8 .and..not.lplotobs) cycle

          ! Histogram layout and axes

!  Shrink X space by a bit more than xdim*zgap, Y space by 2*ydim*zgap .
call pnew('SUBPAGE')
call psetc('SUBPAGE_FRAME','OFF')
call psetc('SUBPAGE_FRAME_COLOUR','BLACK')
xsubdim=xdim/2.-1.3*xdim*zgap
call psetr('SUBPAGE_X_LENGTH',xsubdim )
if (jitm==1) call psetr('SUBPAGE_X_POSITION',xdim*zgap )
if (jitm==2) call psetr('SUBPAGE_X_POSITION',xdim/2.+xdim*zgap )
zylen=ydim*(1.-yamtit-yamsub)-2.*ydim*zgap
call psetr('SUBPAGE_Y_LENGTH',zylen )
call psetr('SUBPAGE_Y_POSITION',ydim*zgap )
call psetc('SUBPAGE_MAP_PROJECTION','NONE')
! horizontal axis = to span all bin values
call psetc('AXIS_ORIENTATION','HORIZONTAL')
call psetc('AXIS_POSITION','BOTTOM')
call psetc('AXIS_TITLE','OFF')
call psetc('AXIS_LINE', 'ON')
call psetc('AXIS_TICK', 'ON')
call psetc('AXIS_TICK_LABEL','ON')
call psetr('AXIS_MIN_VALUE',zvalxx(1) )
call psetr('AXIS_MAX_VALUE',zvalxx(sta(js)%nbbin) )
call psetc('AXIS_TICK_LABEL_TYPE','NUMBER')
call psetc('AXIS_TICK_LABEL_FORMAT','(AUTOMATIC)')
call psetr('AXIS_TICK_INTERVAL',sta(js)%sizebin*5 )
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

           ! Plot histogram(s)

call psetc('GRAPH_TYPE','BAR')
call psetc('GRAPH_SHADE','OFF')
! width is nbbin-1 because the edge bars have half-width only
call psetr('GRAPH_BAR_WIDTH',xsubdim/abs(sta(js)%nbbin-1+ztiny) )
call pset1r('GRAPH_BAR_X_VALUES',zvalxx,sta(js)%nbbin)
if (loverlay .and. jitm<=sta2(js2)%nbitm) then
  do jbin=1,sta2(js2)%nbbin
    zvaly(jbin)=sta2(js2)%pop(jbin,1,1,jitm)
  enddo
  call psetc('GRAPH_BAR_COLOUR',cplcolour( max(1,size(cplcolour)-jitm+1 )))
  call pset1r('GRAPH_BAR_Y_UPPER_VALUES',zvaly,sta2(js2)%nbbin)
  call pgraph
endif
! this works, but it is not pretty.
!call psetc('GRAPH_BAR_LINE_STYLE',cplstyle(min(jitm,size(cplstyle))) )
! curve = the population
do jbin=1,sta(js)%nbbin
  zvaly(jbin)=sta(js)%pop(jbin,1,1,jitm)
enddo
call psetc('GRAPH_BAR_COLOUR',cplcolour(min(jitm,size(cplcolour))) )
call pset1r('GRAPH_BAR_Y_UPPER_VALUES',zvaly,sta(js)%nbbin)
call pgraph

            ! Plot box-and-whiskers

if(lwhiskers)then
  call psetc('GRAPH_TYPE','CURVE')
  call psetc('GRAPH_SYMBOL','OFF')
  zpop=float(sum(sta(js)%pop(:,:,:,jitm)))
  if (zpop==0.) zpop=ztiny      ! security
  zavg=sta(js)%stat(1,1,1,jitm,idxavg)/zpop
  zstd=sqrt( max(0., sta(js)%stat(1,1,1,jitm,idxrms)/zpop - zavg**2  ))

  zx(:)=(/max(sta(js)%stat(1,1,1,jitm,idxmin),zvalx(1)), &
        zavg-zstd,zavg-zstd,zavg-zstd, &
        zavg,zavg,zavg-zstd,zavg+zstd,zavg,zavg, &
        zavg+zstd,zavg+zstd,zavg+zstd, &
        min(sta(js)%stat(1,1,1,jitm,idxmax),zvalx(sta(js)%nbbin)) /)
  zx(:)=zx(:)*zmult
  zy(:)=(/.97, &
        .97,.94,1., &
        1.,.94,.94,.94,.94,1., &
        1.,.94,.97, &
        .97/)*ymax
  if (loverlay .and. jitm<=sta2(js2)%nbitm) then
    zpop2=float(sum(sta2(js2)%pop(:,:,:,jitm)))
    if (zpop2==0.) zpop2=ztiny      ! security
    zavg2=sta2(js2)%stat(1,1,1,jitm,idxavg)/zpop2
    zstd2=sqrt( max(0., sta2(js2)%stat(1,1,1,jitm,idxrms)/zpop2 - zavg2**2  ))
    zx2(:)=(/max(sta2(js2)%stat(1,1,1,jitm,idxmin),zvalx(1)), &
        zavg2-zstd2,zavg2-zstd2,zavg2-zstd2, &
        zavg2,zavg2,zavg2-zstd2,zavg2+zstd2,zavg2,zavg2, &
        zavg2+zstd2,zavg2+zstd2,zavg2+zstd2, &
        min(sta2(js2)%stat(1,1,1,jitm,idxmax),zvalx(sta2(js2)%nbbin)) /)
    call psetc('GRAPH_LINE_STYLE',cplstyle(    max(1,size(cplstyle)  )))
    call pseti('GRAPH_LINE_THICKNESS',iplthick(max(1,size(iplthick)  )))
    call psetc('GRAPH_LINE_COLOUR',cplcolour(  max(1,size(cplcolour) )))
    call pset1r('GRAPH_CURVE_X_VALUES',zx2,14)
    zx2(:)=zx2(:)*zmult
    zy2(:)=zy(:)*.98
    call pset1r('GRAPH_CURVE_Y_VALUES',zy2,14)
    call pgraph
  endif
  call psetc('GRAPH_LINE_STYLE',cplstyle(min(1,size(cplstyle))) )
  call pseti('GRAPH_LINE_THICKNESS',iplthick(min(1,size(iplthick))) )
  call psetc('GRAPH_LINE_COLOUR',cplcolour(min(1,size(cplcolour))) )
  call pset1r('GRAPH_CURVE_X_VALUES',zx,14)
  call pset1r('GRAPH_CURVE_Y_VALUES',zy,14)
  call pgraph

  if (llgps) then
    call psetc('TEXT_BORDER','OFF')
    call psetr('TEXT_BOX_X_POSITION',0.12*xdim)
    call psetr('TEXT_BOX_X_LENGTH',xdim*0.10)
    call psetr('TEXT_BOX_Y_POSITION',0.08 )
    call psetr('TEXT_BOX_Y_LENGTH',ydim*0.04 )
    call pseti('TEXT_LINE_COUNT',1)
    call psetc('TEXT_LINE_1','x 1.E6')
    call ptext

    call psetr('TEXT_BOX_X_POSITION',0.62*xdim)
    call psetr('TEXT_BOX_X_LENGTH',xdim*0.10)
    call psetr('TEXT_BOX_Y_POSITION',0.08 )
    call psetr('TEXT_BOX_Y_LENGTH',ydim*0.04 )
    call pseti('TEXT_LINE_COUNT',1)
    call psetc('TEXT_LINE_1','x 1.E6')
    call ptext
    call psetc('TEXT_BORDER','ON')
  endif

             ! Plot zero line

  if (zvalx(1)*zvalx(sta(js)%nbbin)<0.) then
    zxz(:)=(/0.,0./)
    zyz(:)=(/0.,ymax/)
    call pset1r('GRAPH_CURVE_X_VALUES',zxz,2)
    call pset1r('GRAPH_CURVE_Y_VALUES',zyz,2)
    call psetc('GRAPH_LINE_STYLE','DOT')
    call pgraph
    call psetc('GRAPH_LINE_STYLE','SOLID')
  endif
endif

enddo loopitems

return
end

