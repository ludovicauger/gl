PROGRAM obstat_warn_plot
!
! DESCRIPTION
! -----------
!  Produce warning plots
!
! INTERFACE
! ---------
!  Satndalone program using namelist
!
! EXTERNALS
! ---------
!  none
!
! MODIFICATION
! ------------
!
! M. DAHOUI        ECMWF         201105       *Original*


  use String_Utility

  implicit none

  integer, PARAMETER  :: maxpanel=5       ,&   ! max number of panels
                         maxlines=5          ! max curves per panel

  integer             :: yy1,mm1,dd1,hh1   ,&! start date
                         yy2,mm2,dd2,hh2     ! end date

  integer             :: date_start     ,&   ! first date to plot
                         date_end            ! last date to plot 
  integer             :: ndates              ! number of dates
  integer             :: flag                ! input flag

  integer, allocatable:: times(:)            ! list of dates

  integer             :: ncurves             ! number of curves per panel
  integer             :: npanels             ! number of panels

  integer             :: delt                ! time step

  integer             :: ishift

  integer             :: dtime

  integer             :: inb
  
  integer             :: ierr, i, j, k               

  integer             :: itime, imetadata(4)

  real, allocatable   :: plotarray(:,:,:)         ! holding statistics to plot
  real, allocatable   :: plotarray_temp(:,:,:)    ! holding statistics to plot
  real, allocatable   :: array(:)

  real                :: missing_value=-2147483647.

  character (len=100) :: ctitle=" ", ctitle1=" ", ctitle2=" "
  character (len=100) :: ctitle3=" ", ctitle4="",  ctext=" "

  character (len=10)  :: y_tit(maxpanel)=""
  
  character (len=30)  :: clegend(maxpanel,maxlines)        ,&
                         clegend_temp(maxpanel,maxlines)   ,&
                         ccolor(maxpanel,maxlines)='BLUE'  ,&
                         cstyle(maxpanel,maxlines)='solid'

  character (len=19)  :: cstart, cend

  character (len=10)  :: mode      

  character (len=10)  :: ctem

  character (len=4)   :: cexpver

  character (len=40)  :: cheader

  character (len=19)  :: ctimes

  character (len=30)  :: file_fix_group="fix_group.txt"     ,& ! file name containing Hard limits 
                         file_est_min="estmins_group.txt"   ,& ! file name containing Estimated minimums 
                         file_est_max="estmaxs_group.txt"   ,& ! file name containing Estimated maximums
                         file_stats="stats_group.txt"          ! file name containing statistics

  character (len=30)  :: cattrib(15)=""                        ! column attributes
  character (len=20)  :: cflag=""
  character (len=160) :: cline=""


  logical :: lsymb                           ! plot symbols 


  NAMELIST /input/mode,ctext,cexpver,cheader,date_start,date_end,delt,flag

  read(*,input,end=10)
10 continue

  ! define cflag
  if ( flag == 1 ) then
    cflag="Active data"
  elseif (flag == 2 ) then
    cflag="All data"
  elseif (flag == 5 ) then
    cflag="Used data"
  endif

! Pannels settings
  ncurves=5
  ! hard limit (max)
  clegend(:,2)="hard limits"
  ccolor(:,2)="red"
  cstyle(:,2)="solid"
  ! hard limit (min)
  clegend(:,3)="hard limits"
  ccolor(:,3)="red"
  cstyle(:,3)="solid"
  ! Soft limit (max)
  clegend(:,4)="soft limits"
  ccolor(:,4)="kelly_green"
  cstyle(:,4)="dash"
  ! Soft limit (min)
  clegend(:,5)="soft limits"
  ccolor(:,5)="kelly_green"
  cstyle(:,5)="dash"
  ! Statistics
  ccolor(:,1)="blue"
  cstyle(:,1)="solid"

!-------------------------------------------------------------------------------
! Time range
!-------------------------------------------------------------------------------
  yy1=date_start/1000000
  mm1=(date_start - yy1*1000000)/10000
  dd1=(date_start - yy1*1000000 - mm1*10000)/100
  hh1=date_start - yy1*1000000 - mm1*10000 - dd1*100
  yy2=date_end/1000000
  mm2=(date_end - yy2*1000000)/10000
  dd2=(date_end - yy2*1000000 - mm2*10000)/100
  hh2=date_end - yy2*1000000 - mm2*10000 - dd2*100
  call hourdiff(yy2,mm2,dd2,hh2,yy1,mm1,dd1,hh1,dtime,ierr)
  if (ierr /= 0) then
     print *,'ERROR in HOURDIFF, date1/2 :',yy1,mm1,dd1,hh1,yy2,mm2,dd2,hh2
     call exit(1)
  endif
  ndates=dtime/delt + 1
  allocate(times(ndates))
  do i=1, ndates
      call HOURINCR(yy1, mm1, dd1, hh1, (i-1)*delt,&
      yy2, mm2, dd2, hh2, ierr)
      times(i)=yy2*1000000+mm2*10000+dd2*100+hh2
  enddo

  ishift=24/delt


  write (ctem,'(i10)') date_start
  cstart=ctem(1:4)//'-'//ctem(5:6)//'-'//ctem(7:8)//' '//ctem(9:10)//':00:00'
  write (ctem,'(i10)') date_end
  cend  =ctem(1:4)//'-'//ctem(5:6)//'-'//ctem(7:8)//' '//ctem(9:10)//':00:00'

  allocate(plotarray(ndates,maxlines,maxpanel)) ; plotarray=missing_value
  allocate(plotarray_temp(ndates,maxlines,maxpanel)) ; plotarray_temp=missing_value
  allocate(array(maxpanel))


! Read hard limits
  open(unit=30,FILE=file_fix_group,form='formatted')
  read(30,fmt='(a160)',end=930) cline 
  call countlist(trim(cline),inb)
  npanels=inb-5          ! number of columns minus the number of metadata
  read(cline,err=930,end=930,fmt=*) (cattrib(k),k=1,inb)

  clegend(npanels:1:-1,1)=cattrib(6:inb)

  read(30,fmt=*,end=930) itime, imetadata(1:4), array(npanels:1:-1)
  do i=1, ndates-ishift
    plotarray(i,2,npanels:1:-1)=array(npanels:1:-1)
  enddo
  read(30,fmt=*,end=930) itime, imetadata(1:4), array(npanels:1:-1)
  do i=1, ndates-ishift
    plotarray(i,3,npanels:1:-1)=array(npanels:1:-1)
  enddo

  close(30)

  930 continue


! Read Soft limits (max and min)
  open(unit=31,FILE=file_est_max,form='formatted')
  read(31,fmt='(a160)',end=931) cline 
  open(unit=32,FILE=file_est_min,form='formatted')
  read(32,fmt='(a160)',end=931) cline 
  do
    read(31,fmt=*,end=931) itime, imetadata(1:4), array(npanels:1:-1)
    yy2=itime/1000000
    mm2=(itime - yy2*1000000)/10000
    dd2=(itime - yy2*1000000 - mm2*10000)/100
    hh2=itime - yy2*1000000 - mm2*10000 - dd2*100
    call hourdiff(yy2,mm2,dd2,hh2,yy1,mm1,dd1,hh1,dtime,ierr)
    if (ierr /= 0) then
       print *,'ERROR in HOURDIFF, date1/2 :',yy1,mm1,dd1,hh1,yy2,mm2,dd2,hh2
       call exit(1)
    endif
    k=dtime/delt+1
    plotarray(k,4,npanels:1:-1)=array(npanels:1:-1) 
    read(32,fmt=*,end=931) itime, imetadata(1:4), plotarray(k,5,npanels:1:-1)
  enddo
  931 continue

  close(31)
  close(32)

! Read statistics 
  open(unit=33,FILE=file_stats,form='formatted')
  read(33,fmt='(a160)',end=933) cline 
  do
    read(33,fmt=*,end=933) itime, imetadata(1:4), array(npanels:1:-1)
    yy2=itime/1000000
    mm2=(itime - yy2*1000000)/10000
    dd2=(itime - yy2*1000000 - mm2*10000)/100
    hh2=itime - yy2*1000000 - mm2*10000 - dd2*100
    call hourdiff(yy2,mm2,dd2,hh2,yy1,mm1,dd1,hh1,dtime,ierr)
    if (ierr /= 0) then
       print *,'ERROR in HOURDIFF, date1/2 :',yy1,mm1,dd1,hh1,yy2,mm2,dd2,hh2
       call exit(1)
    endif
    k=dtime/delt+1
    if (k .gt. 0 .and. k .lt. ndates) then
      plotarray(k,1,npanels:1:-1)=array(npanels:1:-1) 
    endif
  enddo
  933 continue

  close(33)

! Remove empty panels
  k=1
  do i=1, npanels
   if (.not.(all(plotarray(:,1,i)==0. .or. plotarray(:,1,i)==missing_value))) then
     plotarray_temp(:,:,k)=plotarray(:,:,i)
     clegend_temp(k,1)=clegend(i,1)
     k=k+1
   endif
  enddo
  k=k-1
  npanels=k
  deallocate(plotarray)
  allocate(plotarray(ndates,maxlines,k))
  plotarray(:,:,1:k)=plotarray_temp(:,:,1:k)
  clegend(1:k,1)=clegend_temp(1:k,1)
  deallocate(plotarray_temp)


  call popen


  ctitle1=trim(ctext)
  ctitle2=trim(cflag)//", EXP ="//trim(cexpver)
  ctitle3=trim(cheader)

  call mag_hist_plot(mode,ndates,ncurves,npanels,plotarray,&
                       clegend(1:npanels,1:ncurves)       ,&
                       ccolor(1:npanels,1:ncurves)        ,&
                       cstyle(1:npanels,1:ncurves),cstart ,&
                       cend,times, ctitle1,ctitle2,ctitle3,y_tit)

  call pclose

  deallocate(plotarray,array,times)

 contains

 subroutine mag_hist_plot(mode,ndates,nlines,npanels,array,clegend  ,&
                       ccolor,cstyle                        ,&
                       cstart,cend,times                            ,&
                       ctitle1,ctitle2,ctitle3,y_tit)

!-------------------------------------------------------------------------------
!
! Description:
!   Plots four panels of timeseries with the given arrays, legends, y-text
!   (Based on old plotroutines, more generalized here)
!
! Author : Christina K"opken
!
! History:
! Version    cdate       Name
! ---------- ---------- ----
! Initial    20010813   Christina K"opken
!            20030313   mod   Removing drop out of missing data from geos
!===============================================================================
!
! Declarations:
!===============================================================================

!IMPLICIT NonE

  real, intent(inout) ::             &
    array(ndates,nlines,npanels)    


  integer, intent(in) :: &
    npanels             ,&!
    nlines              ,&!
    ndates              ,&!
    times(ndates)

  character(len=*),intent(in)  :: mode,ctitle1,ctitle2,ctitle3
  character(len=*),intent(in)  :: y_tit(npanels)
  character(len=30),intent(in) :: clegend(npanels,nlines), &
                                  ccolor(npanels,nlines),cstyle(npanels,nlines)

! Local variables
!----------------------
  character(len=19) :: &
    cdate(ndates)  ,&
    axis_date_position(ndates),&
    cstart        ,&
    cend          

  character(len=11)  :: lpap
  integer, PARAMETER :: nplotx = 1        ! number of plots in the x direction
  integer            :: nploty            ! number of plots in the y direction
  real, PARAMETER    :: xoffy = 2.8       ! offset of each plot
  real, PARAMETER    :: yoffx = 1.3
  real               :: px, py, yleg, psubx, psuby, tick
  real               :: xpos(100), ypos(100)
  character(len=10)  :: ctem,grid_date

  integer ::  & 
    nplot    ,&!
    i,j,jj,np,&
    ngrid, npa

!-------------------------------------------------------------------------------
! Begin Subroutine mag_hist_plot
!-------------------------------------------------------------------------------

   np=npanels

!------------------------------------------------------------------------------
! Section 3: INITIALIZE PLOTTING
!------------------------------------------------------------------------------
 lpap='A4'
  if ((lpap(1:1) == 't') .or. (lpap(1:1) == 'T')) then
    px = 29.7
    py = 21.0
    call psetc ('ps_device',    'ps_a4')
  elseif ((lpap(1:2) == 'A4') .or. (lpap(1:2) == 'a4')) then
    py = 29.7
    px = 21.0
    if (np==1) then
      py = 14.7
      px = 21.0
    elseif (np==2) then
      py = 20.7
      px = 21.0
    elseif (np==3) then
      py = 26.7
      px = 21.0
    endif
    call psetc ('ps_device',    'ps_a4')
  elseif ((lpap(1:2) == 'A3') .or. (lpap(1:2) == 'a3')) then
    lpap = 'PS_COL_A3'
    px = 29.7
    py = 42.0
    call psetc ('ps_device',    'ps_a3')
  else
    write(6,*) 'Illegal plot option...abort'
    stop
  endif
  CALL psetc ('output_format','ps')
  call psetc ('ps_file_name', 'ps')
  call psetc('layout','positional')
  call psetc('plot_start','top')
  call psetr('super_page_y_length',py)
  call psetr('super_page_x_length',px)
  call psetc('page_frame_colour','black')
  call psetc('page_id_line','off')
  call psetc('page_id_line_system_plot','off')
  call psetc('page_id_line_date_plot','off')
  call psetc('page_id_line_errors_plot','off')
  call psetc('page_id_line_logo_plot','off')
  call psetr('page_id_line_height',0.25)
  call psetc('subpage_map_projection','none')

 
  yleg = 2.5                              ! y - length of legend at top of page

! Now set the subpage size
!-----------------------------
  nploty=np
  psubx = (px/real(nplotx))
  psuby = ((py-yleg)/real(nploty))-0.2
  
 
!! Now calculate the page positions for each plot in arrays xpos,ypos
!! Top -> bottom, Top -> bottom etc
!-----------------------------
  nplot = 0
  do i=1, nplotx
    do j=1, nploty
      nplot = nplot + 1
      xpos(nplot) =  0.
      ypos(nplot) = (py-yleg) - real(j)*psuby
    enddo
  enddo
  call psetr('subpage_x_length',psubx-2.*xoffy)
  call psetr('subpage_y_length',psuby-2.*yoffx)
  call psetr('subpage_x_position',xoffy)
  call psetr('subpage_y_position',yoffx)
  call psetr('subpage_x_position',xoffy)
  call psetr('subpage_y_position',yoffx)

!--------------------------------------------------------------------
! Set titles : Plot 2xmax_chan radiance curves for each satid.
!              legend for whole page.
!------------------------------------------------------------------------------

  call psetc('subpage_frame','on')
  call psetc('page_frame','off')
  call psetc('legend','on')   !magics++ 2.12
  call psetc('LEGEND_BOX_MODE','POSITIONAL')
  call psetr('LEGEND_BOX_X_POSITION',xoffy-1.)
  call psetr('LEGEND_BOX_Y_POSITION',psuby-yoffx+0.2)
  call psetr('LEGEND_BOX_X_LENGTH',psubx+1.5*xoffy)
  call psetr('LEGEND_BOX_Y_LENGTH',1.1)
  call psetc('text_Border','on')
  call pseti('text_line_count',2)
  call psetr('legend_text_height',0.4)
  call pseti('legend_column_count',4)
  call psetc('text_quality','high')

!------------------------------------------------------------------------------
! Section 4: do the plotting
!------------------------------------------------------------------------------

! Plot fields    
!------------------------------------------------------------------------------

! Set time axis
  ngrid=0
  grid_date='00'
  do jj=1, ndates
     write (ctem,'(i10)') times(jj)
     if (ctem(7:8) /= grid_date) then
       ngrid=ngrid+1
       axis_date_position(ngrid)=ctem(1:4)//'-'//ctem(5:6)//'-'//ctem(7:8)//' '//ctem(9:10)//':00:00'
       grid_date=ctem(7:8)
     endif
     cdate(jj)=ctem(1:4)//'-'//ctem(5:6)//'-'//ctem(7:8)//' '//ctem(9:10)//':00:00'
  enddo

  do nplot = 1,np
! 1st panel

    if (nplot == 1) then
       call psetr('page_x_length',psubx)
       call psetr('page_y_length',psuby+yleg)
       call psetr('page_x_position',xpos(nplot))
       call psetr('page_y_position',ypos(nplot))
       call psetc('text_BorDER','off')
     
       call psetc('text_colour','BLACK')
       call psetr('text_font_size',0.45)
       call pseti('text_line_count',5)
       CALL PSETR('text_font_size',0.5)
       call psetc('text_mode','POSITIONAL')
       CALL PSETR ('TEXT_BOX_X_POSITION',4.0)  
       CALL PSETR ('TEXT_BOX_Y_POSITION',7.+4.-nploty)  
       CALL PSETR ('TEXT_BOX_X_LENGTH',13.0)    
       CALL PSETR ('TEXT_BOX_Y_LENGTH',4.5)    

       call psetr('text_line_height_ratio_1',0.8)
       call psetc('text_line_1',trim(ctitle1))
       call psetr('text_line_height_ratio_2',0.6)
       call psetc('text_line_2',trim(ctitle2))
       call psetr('text_line_height_ratio_2',0.6)
       call psetc('text_line_3',trim(ctitle3))
       call ptext
    else
       call psetr('page_x_position',xpos(nplot))
       call psetr('page_y_position',ypos(nplot))
    endif
    call psetc('subpage_frame','on')
    call psetc('page_frame','off')

    if (npanels > 0)  then
        npa=nplot
        call panel_plot(mode,npa,xpos(npa),ypos(npa),ndates,cstart,cend,axis_date_position(1:ngrid),ngrid ,&
                  nlines, array(1:ndates,1:nlines,npa), &
                  cdate,ccolor(npa,1:nlines)   ,&
                        cstyle(npa,1:nlines)   ,&
                  y_tit(npa)," ",clegend(npa,1:nlines))
      endif

    if (nplot == 1) call psetr('page_y_length',psuby)

  enddo

! set new page
  call pnew('super_page')

RETURN
!-------------------------------------------------------------------------------
end SUBROUTINE mag_hist_plot

!-------------------------------------------------------------------------------
SUBROUTINE panel_plot(mode,noplot,xpos,ypos,ndates,cstart,cend   ,&
                      axis_date_position,ngrid                   ,&
                      ncurves,z,cdate,ccolor,cstyle              ,&
                      cylab,cy2lab,clegend)
!------------------------------------------------------------------------------
! This subroutine plots one panel on a subpage using magics suibroutine
!-------------------------------------------------------------------------------

  IMPLICIT NonE

  integer, intent(in)    :: ndates,ncurves,ngrid,noplot
  real,    intent(inout) :: z(ndates,ncurves)
  real,    intent(in)    :: xpos,ypos
  real                   :: ymin,ymax,tick

  integer                :: i,j,k,ij,ik
  integer                :: icurv
  integer                :: num_valid
  real                   :: scf, zrmean, zrsdev
  real                   :: zmin, zmax
  real                   :: ymin_t, ymax_t, tick_t

  real                   :: zz1(2)




  character(len=30),intent(in):: clegend(ncurves)
  character(len=30),intent(in):: ccolor(ncurves),cstyle(ncurves)
  character(len=*), intent(in):: mode, cy2lab
  character(len=*)            :: cylab
  character(len=19),intent(in):: cstart,cend,cdate(ndates),axis_date_position(ndates)

  character(len=19)    :: axis_date_position_list(ngrid)
  character(len=19)    :: czz2(2)

  logical              :: mask(ndates,ncurves)
  logical              :: Lautoscale,lcalc_new_limits
  logical              :: l_count=.false.

!---------------------------
! Beginning of Routine
!---------------------------

   missing_value=-2147483647.
   mask=.true.
   Lautoscale=.true.
   lcalc_new_limits=.true. ! Key to calculate new upper and lower limits
   icurv=ncurves
   ymin=-99
   tick=-99

   if (index(clegend(1),'count') .ge. 1) l_count=.true.

   WHERE (z == missing_value) mask=.false.

   num_valid=SUM(z,MASK=mask)
   if (num_valid /= 0) then
     zmin=minVAL(z,MASK=mask)
     zmax=maxVAL(z,MASK=mask)
   else
     zmin=0
     zmax=1
   endif

   ymin_t=ymin
   ymax_t=ymax
   tick_t=tick


   if ( ymin_t == -99 .and. tick_t == -99) Lautoscale=.true.

   if (ymin_t == -99) ymin_t=zmin
   ymax_t=ymin_t+ymax_t*tick_t

   cylab=''

!-----------------------------------------------
!  Autoscaling (controlled by LAutoScale switch)
!-----------------------------------------------

   if ( LAutoScale ) then

!     Procedure to filter unusual values (determination of Mean and Std and establishment of
!     new max and min values
!     -------------------------------------------------------------------------------------
      if ( ymin_t == -99 .or. tick_t == -99) lcalc_new_limits=.true.

!     Procedure to filter unusual values (determination of Mean and Std and establishment of
!     new max and min values
!     -------------------------------------------------------------------------------------

      ZRMEAN=0.
      K=0
      DO J=1, ncurves
        DO I=1, ndates
           IF ( Z(I,J) .NE. ZMAX .AND. Z(I,J) .NE. ZMIN .and. Z(I,J)  .NE. missing_value ) THEN
              ZRMEAN=ZRMEAN+Z(I,J)
           ELSE
              K=K+1
           ENDIF
        ENDDO
      ENDDO
      ZRMEAN=ZRMEAN/((ndates*ncurves)-K)

      ZRSDEV=0.
      DO J=1, ncurves
        DO I=1, ndates
           IF ( Z(I,J) .NE. ZMAX .AND. Z(I,J) .NE. ZMIN .and. Z(I,J)  .NE. missing_value ) THEN
              ZRSDEV=ZRSDEV+(Z(I,J)-ZRMEAN)**2
           ENDIF
        ENDDO
      ENDDO
      ZRSDEV=ZRSDEV/((ndates*ncurves)-K)
      ZRSDEV=SQRT(ZRSDEV)

      IJ=INT(ABS(ZMAX/(ZRMEAN+ZRSDEV)))
      IK=INT(ABS(ZMIN/(ZRMEAN+ZRSDEV)))

      IF ( IJ .GE. 10 ) THEN
          ZMAX=ZRMEAN+ZRSDEV*2   ! the factor 2 can be adjusted
      ENDIF
      IF ( IK .GE. 10 ) THEN
          ZMIN=ZRMEAN-ZRSDEV*2   ! the factor 2 can be adjusted
      ENDIF

!     When statistics are Missed : keep the missing_value values
!     ----------------------------------------------------
      if ( lcalc_new_limits ) then
        if ( abs(zmax) == missing_value .or. abs(zmin) == missing_value ) then
            print *, "No statistics found"
        elseif (.not.l_count) then

!         Factor for the definition of upper and lower limits
!         ---------------------------------------------------

            scf=1

            ymax_t=scf*zmax

            ymin_t=scf*zmin

!         Definition of y-axis resolution
!         -------------------------------
            tick_t=(ymax_t-ymin_t)/10.
            if (tick_t == 0.) then
                tick_t=0.01
            endif

            ymax_t=ymax_t+0.5*tick_t
            ymin_t=ymin_t-0.5*tick_t

!     Appropriate scaling for observations counts (generally high values)
!     -------------------------------------------------------------------
        else
            scf=1.05
            ymax_t=10**(int(LOG10(scf*zmax)))
            ymax_t=(1+int(abs(zmax)/ymax_t))*ymax_t

            if ( ymax_t/zmax .GT. 4. ) then
                  ymax_t=ymax_t/4
            elseif ( ymax_t/zmax .GT. 2. ) then
                  ymax_t=ymax_t/2
            endif

            tick_t=ymax_t/6
            ymax_t=ymax_t+0.5*tick_t
            ymin_t=max(0.,ymin_t-0.5*tick_t)
        endif
     endif



!     Assign unusual values to upper/lower limits (with Magic++, this procedure is not needed)
!     ---------------------------------------------------------------------

      do J=1, ncurves
        do I=1, ndates
           if ( Z(I,J) .GT. ymax_t .AND. Z(I,J) .NE. missing_value ) then
              Z(I,J) = ymax_t
           endif
           if ( Z(I,J) .LT. ymin_t .AND. Z(I,J) .NE. missing_value ) then
              Z(I,J) = ymin_t
           endif
        enddo
     enddo

   endif

!  end Autoscaling
!-------------------------------

! setting and plotting of x axis
!-------------------------------
  call preset('axis_tick_interval')
  call psetc('axis_type','date')
  call psetc('axis_orientation','horizontal')
  call psetc('axis_position','bottom')
  call psetc('axis_date_min_value',cstart)
  call psetc('axis_date_max_value',cend)
  call psetc('axis_date_type','days')
  call psetc('axis_title','on')
  call psetc('axis_hours_label','off')
  call psetc('axis_years_label','on')
  call psetc('axis_days_label','number')
  call psetc('axis_months_label','on')
  call psetr('axis_months_label_height',0.4)

  call psetc('axis_tick','on')
  call psetc('axis_tick_label','on')
  call psetc('axis_minor_tick','off')      
  call psetc('axis_grid','off')            
  call psetc('axis_grid_colour','grey')
  call pseti('axis_grid_thickness',1)
  call psetc('axis_grid_line_style','solid')

  call psetc('axis_line','on')
  call pseti('axis_line_thickness',4)
  call pseti('axis_tick_thickness',4)
  call psetc('axis_title','off')
  call psetr('axis_days_label_height',0.3)
  call psetr('axis_months_label_height',0.35)
  call psetr('axis_years_label_height',0.35)

  if (ndates/(24/delt) .gt. 5000 ) then
    call psetc('axis_date_type','years')
    call psetc('axis_hours_label','off')
    call psetc('axis_days_label','off')
    call psetc('axis_months_label','off')
    call psetc('axis_years_label','on')
    call psetr('axis_tick_interval',1.)
    call pseti('axis_tick_label_frequency',3)
  elseif (ndates/(24/delt) .gt. 1000 ) then
    call psetc('axis_date_type','months')
    call psetc('axis_hours_label','off')
    call psetc('axis_days_label','off')
    call psetc('axis_months_label','on')
    call psetc('axis_years_label','on')
    call psetr('axis_tick_interval',1.)
    call pseti('axis_tick_label_frequency',2)
  elseif (ndates/(24/delt) .gt. 720 ) then
    call psetc('axis_date_type','months')
    call psetc('axis_hours_label','off')
    call psetc('axis_days_label','off')
    call psetc('axis_months_label','on')
    call psetc('axis_years_label','on')
    call psetr('axis_tick_interval',2.)
    call pseti('axis_tick_label_frequency',4)
  elseif (ndates/(24/delt) .gt. 45) then
    call psetc('axis_date_type','days')
    call psetc('axis_hours_label','off')
    call psetc('axis_days_label','number')
    call psetc('axis_months_label','on')
    call psetc('axis_years_label','off')
    call psetr('axis_tick_interval',3.)
    call pseti('axis_tick_label_frequency',1)
  else
    call psetc('axis_date_type','days')
    call psetc('axis_hours_label','off')
    call psetc('axis_days_label','number')
    call psetc('axis_months_label','on')
    call psetc('axis_years_label','on')
    call psetr('axis_tick_interval',1.)
    call pseti('axis_tick_label_frequency',2)
  endif

  call paxis

  call psetr('axis_tick_label_height',0.35)
  call psetc('axis_orientation','vertical')
  call psetc('axis_type','regular')
  call psetc('axis_position','left')

  call psetc('axis_tick_label_type','number')
  if (trim(cylab) == 'Number') then
    call psetc('axis_tick_label_format','(I6)')
  else
    call psetc('axis_tick_label_format','(F6.2)')
  endif

  call psetc('axis_tick_label_position','on_tick')
  call pseti('axis_tick_label_frequency',1)
  call psetc('axis_minor_tick','off')

  call psetc('axis_grid','on')          
  call psetc('axis_grid_colour','grey')
  call pseti('axis_grid_thickness',1)
  call psetc('axis_grid_line_style','solid')


  call psetc('axis_line','on')
  call pseti('axis_line_thickness',4)
  call pseti('axis_tick_thickness',4)
  call psetc('axis_tick','on')
  call psetc('axis_tick_label','on')
  call psetc('axis_title','on')
  call psetc('axis_title_orientation','vertical')
  call psetr('axis_title_height',0.35)
  if (trim(mode) == 'limb' .and. trim(cylab) /= 'number') then
    call psetc('axis_title_text','normalised')
  else
    call psetc('axis_title_text',cylab)
  end if
  call psetr('axis_min_value',ymin_t)
  call psetr('axis_max_value',ymax_t)
  call psetc('axis_tick','on')
  call psetr('axis_tick_interval',tick_t)
  call pseti('axis_tick_label_frequency',2)
  call paxis

! graph
!--------
  call psetc('graph_line','on')
  call psetc('graph_type','curve')
  call psetc('graph_curve_method','straight')
  call psetr('graph_y_suppress_below',ymin_t)
  call psetr('graph_y_suppress_above',ymax_t)
  call psetc('graph_missing_data_mode','ignore')

! Zero line
!-----------
  zz1(1) = 0.0
  zz1(2) = 0.0
  czz2(1) = cstart
  czz2(2) = cend
  CALL psetc('legend','off')            ! magics++ 2.12
  CALL pset1c('graph_curve_date_x_values',czz2,2)
  CALL pset1r('graph_curve_y_values',zz1,2)
  CALL pseti('graph_line_thickness',6)
  CALL psetc('graph_line_colour','black')
  call psetc('graph_line_style','solid')
  CALL pgraph


! curves
!-------
  CALL psetc('legend','off')            ! magics++ 2.12
  do i=1,ncurves
     if (noplot==1 .and. (i==1 .or. i==3 .or. i==5)) then
       CALL psetc('legend','on')
     elseif (i==1) then
       CALL psetc('legend','on')
     else
       CALL psetc('legend','off')
     endif 
     call pset1c('graph_curve_date_x_values',cdate,ndates)

     call psetc('graph_missing_data_mode','ignore')
     call pseti('graph_missing_data_thickness',1)
     call psetc('graph_missing_data_style',cstyle(i))
     call psetc('graph_missing_data_colour',ccolor(i))
     lsymb=.false.
     if (i==1) lsymb=.true.
     if ( i .gt. icurv .or. lsymb ) then
       call psetc('graph_symbol','on')
       call pseti ('graph_symbol_marker_index',18)
       call psetr ('graph_symbol_height',0.1)
       call psetc ('graph_symbol_colour',ccolor(i))
     else
       call psetc('graph_symbol','off')
     endif

     call pseti('graph_line_thickness',6)
     call psetr('legend_text_height',0.4)
     call psetc('graph_line_style',cstyle(i))
     call psetc('graph_line_colour',ccolor(i))
     call psetc('legend_user_text',clegend(i))
     call psetc('legend_title','off')

     call pset1r('graph_curve_y_values',z(1,i),ndates)
     call psetr('graph_y_suppress_below',ymin_t)
     call psetr('graph_y_suppress_above',ymax_t)
     call pgraph
  enddo

  call psetc('subpage_frame','on')
  call pnew('page')

  RETURN
  end SUBROUTINE panel_plot

  subroutine countlist(cline,inb)
 ! precount the number of items to expect in a list-directed input
 ! from a string (ref=Fortran 90 ANSI specs, parag. 10.10)
 !  * separators= commas or space or slashes
 !  * quotes or double quotes must delimit strings with spaces in them
 !  * empty values or repeats (*) are not recognized
 !---------------------------------------------------------
 implicit none
 character(len=*), intent(in) :: cline   ! input string to parse
 integer, intent(out) :: inb   ! output number of fields to expect
 logical instring,indelim      ! true if we are inside a string, in a delimiter
 character(len=1) :: cbuf     ! character
 integer idx

!      print*,'#DBUG# input string=',cline,'####'
 inb=0
 instring=.false.
 indelim=.true.
 idx=0
 scanloop : do
  idx=idx+1
  if (idx>len_trim(cline)) exit scanloop
  cbuf=cline(idx:idx)
!      print*,'#DBUG# cbuf=',cbuf,'##'
  if ((cbuf=='''').or.(cbuf=='"')) instring=.not.instring
  if (((cbuf==' ').or.(cbuf==',')).and..not.(instring)) then
    ! this is a delimiter char. Is it a new delimiter group ? If not, advance:
    if (indelim) cycle scanloop
    ! otherwise, start a new delimiter group
!      print*,'#DBUG# start delim group'
    indelim=.true.
  else
    ! this is not a delimiter. Is it a new non-delim group ?  If not, advance:
    if (.not.indelim) cycle scanloop
    ! otherwise, acknowledge new list item.
    indelim=.false.
    inb=inb+1
!      print*,'#DBUG# start new list item, inb=',inb
  endif
 enddo scanloop
 return
 end subroutine countlist

end PROGRAM obstat_warn_plot
