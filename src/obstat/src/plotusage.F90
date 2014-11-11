subroutine plotusage(js,js2,xdim,ydim,ctypar,cpif,lpublish,ldairs,ldiasi,ldcris,ldplotbias)

   ! Generate a usage chart plot for stat no.js
   ! In a Magics page of size (xdim,ydim)

   ! Modifications history
   ! 201101   M. DAHOUI        Upgrade to Magics++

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

real, parameter :: yamtit=0.13      ! amount of y space used for title
real, parameter :: yamsub=0.08      ! amount of y space used for subtitles
real, parameter :: yamhis=0.3       ! amount of y space used for histograms
real, parameter :: xgap=0.12     ! amount of x space used as margin for axes
real, parameter :: ygap=0.2      ! amount of y space used as margin for axes
real zmin,zmax,zint,zunit        ! min,max,interval,unit for axes
integer jitm,idxitm                    ! item index, number
character (len=45) :: clab(6)    ! strings for axis labels
character (len=45) :: clab1(6)   ! first part of strings for axis labels
real zwid                    ! histogram width
real ysize,ymin,ymax,yint
real zpop  ,zbia  ,zrms  ,zstd
real zpopu ,zbiau ,zrmsu ,zstdu
real zpop2 ,zbia2 ,zrms2 ,zstd2
real zpopu2,zbiau2,zrmsu2,zstdu2
real ztmp(6)

   ! An observation usage chart contains 4 subpages/boxes:
   !          ------------------------------------------
   !          !     Title                              !
   !          ------------------------------------------
   !          !  bargraph  ! bargraph    !  bargraph   !
   !          !   numbers  ! stats item1 ! stats item2 !
   !          ------------------------------------------

call psetc('SUBPAGE_FRAME','ON')
call psetr('SUBPAGE_X_LENGTH',xdim )
call psetr('SUBPAGE_X_POSITION',0. )
call psetr('SUBPAGE_Y_LENGTH',ydim)
call psetr('SUBPAGE_Y_POSITION',0.)

!      1. Main title

call psetc('TEXT_BORDER','ON')
call psetc('TEXT_BORDER_COLOUR','GREEN')
call psetc('TEXT_MODE','POSITIONAL')
call psetr('TEXT_BOX_X_POSITION',0.01)
call psetr('TEXT_BOX_X_LENGTH',xdim-0.02)
call psetc('TEXT_COLOUR','BLACK')
call psetc('TEXT_JUSTIFICATION','LEFT')
call psetr('TEXT_BOX_Y_POSITION',ydim-ydim*yamtit )
call psetr('TEXT_BOX_Y_LENGTH',(ydim*yamtit)-0.01 )
call pseti('TEXT_LINE_COUNT',2)
call psetc('TEXT_LINE_1',trim(ctitle) )
call psetc('TEXT_LINE_2',ctypar(1:min(30,len_trim(ctypar)))//' '//cpif)
if (loverlay) then
  call psetr('Text_font_size',xdim*xgap/3.5)
else
  call psetr('Text_font_size',xdim*xgap/2.5)
endif
call ptext
call psetc('GRAPH_SHADE','ON')
call psetc('GRAPH_SHADE_COLOUR','white')

!       2. Subtitles : one for pop of item1 (only), one for each item.

jitm=1
CALL PSETR('text_font_size',0.3)
call psetc('TEXT_BORDER','ON')
call psetc('TEXT_BORDER_COLOUR','GREEN')
call psetc('TEXT_MODE','POSITIONAL')
call psetc('TEXT_JUSTIFICATION','CENTRE')
call psetr('TEXT_BOX_X_LENGTH',xdim/3.-0.05 )
call psetr('TEXT_BOX_X_POSITION',0.01 )
call psetr('TEXT_BOX_Y_LENGTH',ydim*yamsub*0.8)
call psetr('TEXT_BOX_Y_POSITION',ydim*(1.-yamtit-yamsub*0.8))
call pseti('TEXT_LINE_COUNT',1)
call psetc('TEXT_LINE_1','DATA USAGE')                     ! subtitle 1
call ptext
idxitm=sta(js)%itm(1)
CALL PSETR('text_font_size',xdim*xgap/4.4)
call psetr('TEXT_BOX_X_POSITION',xdim/3.+0.01 )
call psetc('TEXT_LINE_1',trim(cobit(idxitm)))  !subtitle 2
call ptext
if (sta(js)%nbitm>1) then
  idxitm=sta(js)%itm(2)
  call psetr('TEXT_BOX_X_POSITION',xdim*2./3.+0.01 )
  call psetc('TEXT_LINE_1',trim(cobit(idxitm))) !subtitle3
  call ptext
endif

        ! 3. plot bar-chart of data usage numbers for 1st item only


!call pnew('SUBPAGE')
call psetc('SUBPAGE_FRAME','OFF')
call psetc('SUBPAGE_FRAME_COLOUR','BLACK')
zwid=xdim/3.-xgap*xdim-0.01
call psetr('SUBPAGE_X_LENGTH',zwid )
call psetr('SUBPAGE_X_POSITION',xgap*xdim+0.25 )
call psetr('SUBPAGE_Y_LENGTH',ydim*yamhis)
call psetr('SUBPAGE_Y_POSITION',ydim*(1.-yamtit-yamsub-yamhis))
call psetc('SUBPAGE_MAP_PROJECTION','NONE')
!
! horizontal axis
if (loverlay) then
  write(clab1(1),'(i8,''  TOTAL------'')') sta(js)%pop(idxtot,1,1,jitm)
  write(clab1(2),'(i8,''  USED-------'')') sta(js)%pop(idxuse,1,1,jitm)
  write(clab1(3),'(i8,''  VARQC------'')') sta(js)%pop(idxvqc,1,1,jitm)
  write(clab1(4),'(i8,''  REJ--------'')') sta(js)%pop(idxfai,1,1,jitm)
  write(clab1(5),'(i8,''  BLK--------'')') sta(js)%pop(idxblk,1,1,jitm)
  write(clab1(6),'(i8,''  PASS-------'')') sta(js)%pop(idxpas,1,1,jitm)

  write(clab(1),'(''(ref='',i8,'') '',a)') &
   sta2(js2)%pop(idxtot,1,1,jitm),trim(clab1(1))
  write(clab(2),'(''(ref='',i8,'') '',a)') &
   sta2(js2)%pop(idxuse,1,1,jitm),trim(clab1(2)) 
  write(clab(3),'(''(ref='',i8,'') '',a)') &
   sta2(js2)%pop(idxvqc,1,1,jitm),trim(clab1(3))
  write(clab(4),'(''(ref='',i8,'') '',a)') &
   sta2(js2)%pop(idxfai,1,1,jitm),trim(clab1(4))
  write(clab(5),'(''(ref='',i8,'') '',a)') &
   sta2(js2)%pop(idxblk,1,1,jitm),trim(clab1(5))
  write(clab(6),'(''(ref='',i8,'') '',a)') &
   sta2(js2)%pop(idxpas,1,1,jitm),trim(clab1(6))
else
  write(clab(1),'(i8,''  TOTAL------'')') sta(js)%pop(idxtot,1,1,jitm)
  write(clab(2),'(i8,''  USED-------'')') sta(js)%pop(idxuse,1,1,jitm)
  write(clab(3),'(i8,''  VARQC------'')') sta(js)%pop(idxvqc,1,1,jitm)
  write(clab(4),'(i8,''  REJ--------'')') sta(js)%pop(idxfai,1,1,jitm)
  write(clab(5),'(i8,''  BLK--------'')') sta(js)%pop(idxblk,1,1,jitm)
  write(clab(6),'(i8,''  PASS-------'')') sta(js)%pop(idxpas,1,1,jitm)
endif
call psetc('AXIS_ORIENTATION','HORIZONTAL')
call psetc('AXIS_POSITION','BOTTOM')
call psetc('AXIS_TITLE','OFF')
call psetc('AXIS_LINE', 'ON')
call psetc('AXIS_TICK', 'ON')
call psetc('AXIS_TICK_LABEL','ON')
call psetr('AXIS_TICK_INTERVAL',1.)
call psetr('AXIS_TICK_SIZE',0.05 )
call psetr('AXIS_MIN_VALUE',0.5)
call psetr('AXIS_MAX_VALUE',6.5)
call psetr('AXIS_TICK_LABEL_HEIGHT',0.2)
call psetc('AXIS_TICK_LABEL_COLOUR','BLACK')
call psetc('AXIS_TICK_LABEL_ORIENTATION','VERTICAL')
call psetc('AXIS_TICK_LABEL_TYPE','LABEL_LIST')
call pset1c('AXIS_TICK_LABEL_LIST',clab,6)
call paxis
!
! vertical axis
call psetc('AXIS_ORIENTATION','VERTICAL')
call psetc('AXIS_POSITION','LEFT')
! Find absolute max value
zmin=0.
zmax=sta(js)%pop(idxtot,1,1,jitm)
if (loverlay) zmax=max(float(sta2(js2)%pop(idxtot,1,1,jitm)),zmax)
if (abs(zmin-zmax)<1.e-6) zmax=zmin+1.  ! security
call defaxis(zmin,zmax,zint,zunit)
call psetr('AXIS_MIN_VALUE',0. )
call psetr('AXIS_MAX_VALUE',zmax )
call psetr('AXIS_TICK_INTERVAL',zint )
call psetr('AXIS_TICK_SIZE',0.05 )
call psetc('AXIS_TICK_LABEL_ORIENTATION','HORIZONTAL')
call psetc('AXIS_TICK_LABEL_TYPE','NUMBER')
call psetr('AXIS_TICK_LABEL_HEIGHT',0.15 )
call paxis
!
! plot overlayed Bar-graph
if (loverlay) then
  call psetc('GRAPH_TYPE','BAR')
  call psetc('GRAPH_SHADE','ON')
  call psetr('GRAPH_BAR_WIDTH',1.)
  call psetc('GRAPH_BAR_COLOUR',cplcolour(size(cplcolour)) )
  call psetc('GRAPH_SHADE_COLOUR',cplcolour(size(cplcolour)) )
  call psetc('GRAPH_BAR_LINE_STYLE','SOLID')
  call pset1r('GRAPH_BAR_X_VALUES',(/1.,2.,3.,4.,5.,6./)           ,6)
  call pset1r('GRAPH_BAR_Y_LOWER_VALUES',(/0.,0.,0.,0.,0.,0./)     ,6)
         ztmp = &
         (/float(sta2(js2)%pop(idxtot,1,1,jitm)), &
           float(sta2(js2)%pop(idxuse,1,1,jitm)), &
           float(sta2(js2)%pop(idxvqc,1,1,jitm)), &
           float(sta2(js2)%pop(idxfai,1,1,jitm)), &
           float(sta2(js2)%pop(idxblk,1,1,jitm)), &
           float(sta2(js2)%pop(idxpas,1,1,jitm))/) 
  call pset1r('GRAPH_BAR_Y_UPPER_VALUES', ztmp, 6)
  call pgraph
endif
!
! plot Bar-graph
call psetc('GRAPH_TYPE','BAR')
call psetr('GRAPH_BAR_WIDTH',1.)
call psetc('GRAPH_BAR_COLOUR',cplcolour(1))
call psetc('GRAPH_BAR_LINE_STYLE','SOLID')
call pset1r('GRAPH_BAR_X_VALUES',(/1.,2.,3.,4.,5.,6./)           ,6)
call pset1r('GRAPH_BAR_Y_LOWER_VALUES',(/0.,0.,0.,0.,0.,0./)     ,6)
       ztmp = &
       (/float(sta(js)%pop(idxtot,1,1,jitm)), &
         float(sta(js)%pop(idxuse,1,1,jitm)), &
         float(sta(js)%pop(idxvqc,1,1,jitm)), &
         float(sta(js)%pop(idxfai,1,1,jitm)), &
         float(sta(js)%pop(idxblk,1,1,jitm)), &
         float(sta(js)%pop(idxpas,1,1,jitm))/)
call pset1r('GRAPH_BAR_Y_UPPER_VALUES', ztmp, 6) 
call pgraph

        ! 4. plot bar-chart of obs fits for each item (max 2)

loopitems : do jitm=1,min(2,sta(js)%nbitm)
  if ((sta(js)%itm(jitm)==18 .or. (sta(js)%itm(jitm)==21)).and..not.ldplotbias) cycle
  if (sta(js)%itm(jitm)==8 .and..not.lplotobs) cycle
  call pnew('SUBPAGE')
  call psetc('SUBPAGE_FRAME','OFF')
  call psetc('SUBPAGE_FRAME_COLOUR','BLACK')
  zwid=xdim/3.-xgap*xdim*1.5-0.01
  call psetr('SUBPAGE_X_LENGTH',zwid )
  call psetr('SUBPAGE_X_POSITION',float(jitm)*xdim/3.+xgap*xdim+0.01 )
  call psetr('SUBPAGE_Y_LENGTH',ydim*yamhis)
  call psetr('SUBPAGE_Y_POSITION',ydim*(1.-yamtit-yamsub-yamhis))
  call psetc('SUBPAGE_MAP_PROJECTION','NONE')
  !
  ! prepare values to plot
  zpop=max(float(sta(js)%pop(idxtot,1,1,jitm)),ztiny)
  zbia=sta(js)%stat(1,1,1,jitm,idxavg)/zpop
  zrms=sqrt(sta(js)%stat(1,1,1,jitm,idxrms)/zpop)
  zstd=sqrt(max(0.,zrms**2 - zbia**2))
  zpopu=max(float(sta(js)%pop(idxuse,1,1,jitm)),ztiny)
  zbiau=sta(js)%stat(2,1,1,jitm,idxavg)/zpopu
  zrmsu=sqrt(sta(js)%stat(2,1,1,jitm,idxrms)/zpopu)
  zstdu=sqrt(max(0.,zrmsu**2 - zbiau**2))
  if (loverlay) then
    zpop2=max(float(sta2(js2)%pop(idxtot,1,1,jitm)),ztiny)
    zbia2=sta2(js2)%stat(1,1,1,jitm,idxavg)/zpop2
    zrms2=sqrt(sta2(js2)%stat(1,1,1,jitm,idxrms)/zpop2)
    zstd2=sqrt(max(0.,zrms2**2 - zbia2**2))
    zpopu2=max(float(sta2(js2)%pop(idxuse,1,1,jitm)),ztiny)
    zbiau2=sta2(js2)%stat(2,1,1,jitm,idxavg)/zpopu2
    zrmsu2=sqrt(sta2(js2)%stat(2,1,1,jitm,idxrms)/zpopu2)
    zstdu2=sqrt(max(0.,zrmsu2**2 - zbiau2**2))
  endif
 
  ! horizontal axis
  
  if (loverlay) then
    ! need different formatting for overlay, cos MAGICS strlen is very limited.
    write(clab1(1),'(g9.2,''RMS------------'')') zrms
    write(clab1(2),'(g9.2,''STD------------'')') zstd
    write(clab1(3),'(g9.2,''BIAS-----------'')') zbia
    write(clab1(4),'(g9.2,''USEDRMS--------'')') zrmsu
    write(clab1(5),'(g9.2,''USEDSTD--------'')') zstdu
    write(clab1(6),'(g9.2,''USEDBIAS--------'')') zbiau
    write(clab(1),'(''(ref='',g9.2,'')'',a)') zrms2,trim(clab1(1))
    write(clab(2),'(''(ref='',g9.2,'')'',a)') zstd2,trim(clab1(2))
    write(clab(3),'(''(ref='',g9.2,'')'',a)') zbia2,trim(clab1(3))
    write(clab(4),'(''(ref='',g9.2,'')'',a)') zrmsu2,trim(clab1(4))
    write(clab(5),'(''(ref='',g9.2,'')'',a)') zstdu2,trim(clab1(5))
    write(clab(6),'(''(ref='',g9.2,'')'',a)') zbiau2,trim(clab1(6))
  else
    write(clab(1),'(g10.2,''RMS------------'')') zrms
    write(clab(2),'(g10.2,''STD------------'')') zstd
    write(clab(3),'(g10.2,''BIAS-----------'')') zbia
    write(clab(4),'(g10.2,''USEDRMS--------'')') zrmsu
    write(clab(5),'(g10.2,''USEDSTD--------'')') zstdu
    write(clab(6),'(g10.2,''USEDBIAS--------'')') zbiau
  endif
  !
  ! vertical axis
  zmin=min(min(0.,zbia),zbiau)
  zmax=max(max(0.,zrms),zrmsu)
  if (loverlay) zmin=min(min(zmin,zbia2),zbiau2)
  if (loverlay) zmax=max(max(zmax,zrms2),zrmsu2)
  if (abs(zmin-zmax)<1.e-6) zmax=zmin+1.  ! security
  call defaxis(zmin,zmax,zint,zunit)
  call psetr('AXIS_MIN_VALUE',zmin)
  call psetr('AXIS_MAX_VALUE',zmax)
  call psetr('AXIS_TICK_INTERVAL',zint)
  call psetr('AXIS_TICK_SIZE',0.05)
  call psetc('AXIS_ORIENTATION','VERTICAL')
  call psetc('AXIS_POSITION','LEFT')
  call psetc('AXIS_TICK_LABEL_ORIENTATION','HORIZONTAL')
  call psetc('AXIS_TICK_LABEL_TYPE','NUMBER')
  call psetr('AXIS_TICK_LABEL_HEIGHT',0.15 )
  call paxis

  call psetc('AXIS_TYPE','REGULAR')
  call psetc('AXIS_ORIENTATION','HORIZONTAL')
  call psetc('AXIS_POSITION','BOTTOM')
  call psetc('AXIS_TITLE','OFF')
  call psetc('AXIS_LINE', 'ON')
  call psetc('AXIS_TICK', 'ON')
  call psetc('AXIS_TICK_LABEL','ON')
  call psetr('AXIS_TICK_INTERVAL',1. )
  call psetr('AXIS_TICK_SIZE',0.05 )
  call psetr('AXIS_MIN_VALUE',0.5)
  call psetr('AXIS_MAX_VALUE',6.5)
  call psetr('AXIS_TICK_LABEL_HEIGHT',0.2)
  call psetc('AXIS_TICK_LABEL_COLOUR','BLACK')
  call psetc('AXIS_TICK_LABEL_ORIENTATION','VERTICAL')
  call psetc('AXIS_TICK_LABEL_TYPE','LABEL_LIST')
  call pset1c('AXIS_TICK_LABEL_LIST',clab,6)
  call paxis
  !
  ! plot overlayed Bar-graph
  if (loverlay) then
    call psetc('GRAPH_TYPE','BAR')
    call psetc('GRAPH_SHADE','ON')
    call psetr('GRAPH_BAR_WIDTH',1.)
    call psetc('GRAPH_BAR_COLOUR',cplcolour(max(1,size(cplcolour)-jitm+1 )))
    call psetc('GRAPH_SHADE_COLOUR',cplcolour(max(1,size(cplcolour)-jitm+1 )))
    call pseti('GRAPH_LINE_THICKNESS',2)
    call psetc('GRAPH_BAR_LINE_STYLE','SOLID')
    
    call pset1r('GRAPH_BAR_X_VALUES',(/1.,2.,3.,4.,5.,6./) ,6)
    call pset1r('GRAPH_BAR_Y_LOWER_VALUES',(/0.,0.,0.,0.,0.,0./)     ,6)
    call pset1r('GRAPH_BAR_Y_UPPER_VALUES', &
           (/ zrms2,zstd2,zbia2,zrmsu2,zstdu2,zbiau2 /)  ,6)
    call pgraph
  endif
  !
  ! plot Bar-graph
  call psetc('GRAPH_TYPE','BAR')
  call psetc('GRAPH_SHADE','OFF')
  call psetr('GRAPH_BAR_WIDTH',1.)
  call psetc('GRAPH_BAR_COLOUR',cplcolour(min(jitm,size(cplcolour))) )
  call pseti('GRAPH_LINE_THICKNESS',2)
  call psetc('GRAPH_BAR_LINE_STYLE','SOLID')
  call pset1r('GRAPH_BAR_X_VALUES',(/1.,2.,3.,4.,5.,6./)           ,6)
  call pset1r('GRAPH_BAR_Y_LOWER_VALUES',(/0.,0.,0.,0.,0.,0./)     ,6)
  call pset1r('GRAPH_BAR_Y_UPPER_VALUES', &
         (/ zrms,zstd,zbia,zrmsu,zstdu,zbiau /)  ,6)
  call pgraph
enddo loopitems
  
return
end

