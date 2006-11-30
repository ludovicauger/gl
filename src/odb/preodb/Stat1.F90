PROGRAM Stat1
implicit none
!
! This program creates time series statistics over
! no. of obs. data over a given year
!
! Usage: preodb_stat1.x year
!

real(8), allocatable :: d(:,:)
integer, allocatable :: ptrsrc(:)
integer nrows, ncols, nra, nsrc
integer, external :: iargc
integer numargs, j
character(len=255) a_out
character(len=4)  cyear
character(len=8)  cperiod(2)
character(len=8)  cyyyymmdd(2)
character(len=6)  chhmmss(2)
integer myproc, iret
integer, external :: mpe_myrank

call getarg(0,a_out)
numargs = iargc()
if (numargs /= 1) then
  write(0,*)'Usage: '//trim(a_out)//' year'
  call exit(1)
endif

CALL getarg(1,cyear)
cperiod(1) = cyear//'0101'
cperiod(2) = cyear//'1231'

do j=1,2
  cyyyymmdd(j) = cperiod(j)
enddo
chhmmss(1) = '000000'
chhmmss(2) = '180000'

CALL gather_data1()

myproc = mpe_myrank()
if (myproc == 1) then
  CALL different_sources()
  CALL plot_data1(d, ptrsrc, nrows, ncols, nra, nsrc, cperiod)
else
  deallocate(d)
endif

call mpe_end(iret)

CONTAINS

SUBROUTINE different_sources()
implicit none
real(8) zref
zref = 0
nsrc = 0
do j=1,nrows
  if (d(j,1) /= zref) then
    nsrc = nsrc + 1
    zref = d(j,1)
    write(0,'(a,i2,a,a8,a)') 'Reference source#',nsrc,': "',zref,'"'
  endif
enddo
allocate(ptrsrc(nsrc+1))
zref = 0
nsrc = 0
ptrsrc(1) = 1
do j=1,nrows
  if (d(j,1) /= zref) then
    nsrc = nsrc + 1
    zref = d(j,1)
    ptrsrc(nsrc) = j
  endif
enddo
ptrsrc(nsrc+1)=nrows+1
END SUBROUTINE different_sources


SUBROUTINE gather_data1()
USE odb
implicit none
character(len=*), parameter :: view = 'stat1'
character(len=6) :: dbname = 'PREODB'
character(len=1), parameter :: nl = char(10)
integer handle, rc, npools
npools = 0
handle = ODB_open(dbname, 'READONLY', npools)
write(0,*)'ODB_open done.'
rc = ODB_addview(handle, view,&
     select='source, andate, antime, hdr.len', &
     from='desc', &
!     where='source /= " " AND '//nl// &
!           cyyyymmdd(1)//' <= andate <= '//cyyyymmdd(2)//' AND '//nl// &
!             chhmmss(1)//' <= antime <= '//chhmmss(2), &
      where='int(andate/10000) = '//cyear//' AND source != " "',&
     orderby='source, andate, antime')
!!rc = ODB_addview(handle, view)
write(0,*)'ODB_addview done.'
rc = ODB_select(handle, view, nrows, ncols, nra=nra,replicate_PE=1)
write(0,*)'ODB_select: nrows, ncols, nra=',nrows, ncols, nra
allocate(d(nra, 0:ncols))
rc = ODB_get(handle, view, d, nrows)
write(0,*)'ODB_get done.'
rc = ODB_close(handle)
write(0,*)'ODB_close done.'
END SUBROUTINE gather_data1

END PROGRAM Stat1


SUBROUTINE plot_data1(d, ptrsrc, nrows, ncols, nra, nsrc, cperiod)
implicit none
integer, intent(in) :: nrows, ncols, nra, nsrc
real(8), intent(in) :: d(nra, 0:ncols)
integer, intent(in) :: ptrsrc(nsrc+1)
character(len=*), intent(in) :: cperiod(2)
!================================================================================
! Plot the selected time series, according to user's choices.
!
!================================================================================

   character(len=*), parameter :: paper_size = 'A4'       
   REAL, PARAMETER       :: alfa = 1/1.4142136         ! 1/SQRT(2)
   REAL, PARAMETER       :: intertick_BT=2., half_width_BT=6., step_BT=1.
   INTEGER, PARAMETER    :: text_max_len = 80
   INTEGER, PARAMETER    :: date_label_len = 6
   INTEGER, PARAMETER    :: axis_label_len = 8
   INTEGER, PARAMETER    :: no_max_ticks = 400        ! for instance
   INTEGER, PARAMETER    :: no_max_plots_in_page = 4

   REAL                  :: spxl, spyl, sbxl, sbyl
   REAL                  :: xtext, ytext, text_xpos, text_ypos
   REAL                  :: leg_xpos, leg_ypos, leg_xlen, leg_ylen
   REAL                  :: sbxlen, sbylen 
   INTEGER               :: no_ticks, no_vals
   REAL                  :: label_size, title_size, text_ref_height
   REAL                  :: leg_max_height, leg_min_height
   INTEGER               :: i, k, j, noaa, npow, iret
   LOGICAL               :: skip
   REAL                  :: x_minval       , x_maxval
   REAL                  :: x_minval_global, x_maxval_global
   REAL                  :: y1_mean, y1_central, y1_minval, y1_maxval
   REAL                  :: nobs_minval, nobs_maxval, intertick_nobs

   REAL, DIMENSION (nsrc)      :: sbxpos, sbypos      
   REAL, DIMENSION (no_max_ticks) :: tick_pos 
   CHARACTER(LEN=date_label_len)  :: tick_label (no_max_ticks)
   REAL, DIMENSION (nrows)        :: y, new_x
   INTEGER, DIMENSION (nrows)     :: x
   INTEGER, DIMENSION (nrows)     :: no_obs 

   CHARACTER(LEN=axis_label_len)  :: axis_label
   CHARACTER(LEN=text_max_len)    :: line1, line2, line3, &
                                     leg_line1, leg_line2, leg_line3
          
   !=============================================================================
   ! 1. Open magics, and initialize variables needed to define layout, size of  
   !    labels, height of letters in the text, etc.
   !=============================================================================
      
   CALL POPEN
   CALL PSETC ('workstation_1','PS_COL')
         
   spxl = 41.0             ! cm
   spyl = 28.7             ! cm
   ytext = 4.0             ! cm
   label_size = 0.3        ! cm
   title_size = 0.4        ! cm
   text_ref_height = 0.8   ! cm
   leg_min_height = 0.4    ! cm
   leg_max_height = 0.4    ! cm
      
   IF (paper_size == 'A4') THEN
      spxl = spxl * alfa
      spyl = spyl * alfa
      ytext = ytext * alfa
      label_size = label_size * alfa
      title_size = title_size * alfa
      text_ref_height = text_ref_height * alfa
      leg_min_height = leg_min_height * alfa
      leg_max_height = leg_max_height * alfa
   END IF  

   sbxl = spxl
   sbyl = (spyl - ytext) / no_max_plots_in_page
   sbxlen = sbxl * 0.8 
   sbylen = sbyl * 0.6

   DO i = 1, nsrc
      sbxpos (i) = sbxl * 0.1
      k = MOD (i-1, no_max_plots_in_page) + 1
      sbypos (i) = spyl - ytext - k*sbyl + sbyl*0.2
   END DO
   
   text_xpos = spxl * 0.1
   text_ypos = spyl - ytext 
   xtext = spxl * 0.5
   
   leg_xpos = spxl * 0.6
   leg_ypos = spyl - ytext
   leg_xlen = spxl * 0.3
   leg_ylen = ytext   
    
   !=============================================================================
   ! 2. Prepare the series of dates for plotting
   !=============================================================================

    !=============================================================================
   ! 2. Prepare the series of dates for plotting, and get the positions and 
   !    labels of the ticks. 
   !=============================================================================
           
   CALL getxy(d, nrows, ncols, nra, x, y)
   CALL Convert_dates (nrows, x, new_x, date_label_len, no_max_ticks, sbxlen, &
                       no_ticks, tick_pos, tick_label)

#ifdef DEBUG
   open(1,file='debug',status='unknown')
   do j=1,nrows
     write(1,10000) j,d(j,1),x(j),y(j),d(j,2),d(j,3),new_x(j)
10000 format(i6,1x,a8,1x,i10,4g20.12)
   enddo
   close(1)
#endif
                         
   !=============================================================================
   ! 3. Superpage and page layout
   !=============================================================================

   CALL PSETR ('super_page_x_length', spxl)
   CALL PSETR ('super_page_y_length', spyl)
   CALL PSETR ('page_x_length', spxl)
   CALL PSETR ('page_y_length', spyl)
   CALL PSETC ('page_frame','ON')
   CALL PSETC ('page_frame_colour', 'BLACK')
   CALL PSETC ('page_id_line', 'OFF')
   
   !=============================================================================
   ! 4. Prepare text box
   !=============================================================================

   line1 = 'ERA-40/PREODB: CONVENTIONAL DATA'    
   WRITE (line2, '(a,2x,a8,a,a8)') 'Period: ', cperiod(1), ' - ', cperiod(2)

!   line3 =  Lat_description (lat_band) // '   ' // &
!            Scan_description (scan_band)

   CALL PSETC ('text_mode','POSITIONAL')
   CALL PSETR ('text_box_x_position', text_xpos)
   CALL PSETR ('text_box_y_position', text_ypos)
   CALL PSETR ('text_box_x_length', xtext)
   CALL PSETR ('text_box_y_length', ytext)
   CALL PSETC ('text_colour','BLACK')
   CALL PSETR ('text_reference_character_height', text_ref_height)
   CALL PSETC ('text_quality', 'MEDIUM')
   CALL PSETR ('text_line_space_ratio', 1.5)
   CALL PSETI ('text_line_count', 3)
   CALL PSETC ('text_line_1', TRIM(line1) )
   CALL PSETC ('text_line_2', TRIM(line2) )
!   CALL PSETC ('text_line_3', TRIM(line3) )
   CALL PSETC ('text_justification','LEFT')
   
   !=============================================================================
   ! 5. Prepare legend box
   !=============================================================================
   
   leg_line1 = 'NUMBER OF OBS'
      
   CALL PSETC ('legend', 'ON')   
   CALL PSETI ('legend_column_count', 1)
   CALL PSETR ('legend_entry_maximum_height', leg_max_height)
   CALL PSETR ('legend_entry_minimum_height', leg_min_height)
   CALL PSETR ('legend_entry_maximum_width', leg_xlen)
   CALL PSETC ('legend_text_composition', 'USER_TEXT_ONLY')
   CALL PSETC ('legend_text_quality', 'MEDIUM')
   CALL PSETC ('legend_text_colour', 'BLACK')
   CALL PSETC ('legend_user_text_1', TRIM(leg_line1) )
!   CALL PSETC ('legend_user_text_2', TRIM(leg_line2) )
!   CALL PSETC ('legend_user_text_3', TRIM(leg_line3) )
   CALL PSETC ('legend_box_mode', 'POSITIONAL')
   CALL PSETR ('legend_box_x_position', leg_xpos)   
   CALL PSETR ('legend_box_y_position', leg_ypos)
   CALL PSETR ('legend_box_x_length', leg_xlen)   
   CALL PSETR ('legend_box_y_length', leg_ylen)
      
   !=============================================================================
   ! Loop on number of channels to plot
   !=============================================================================
   
   x_minval_global = minval(new_x(:))
   x_maxval_global = maxval(new_x(:))

   DO i = 1, nsrc
   
      no_vals =  ptrsrc(i+1) - ptrsrc(i) 
      axis_label = TRANSFER(d(ptrsrc(i),1),axis_label)
      nobs_minval = minval(y(ptrsrc(i):ptrsrc(i+1)-1))
      nobs_maxval = maxval(y(ptrsrc(i):ptrsrc(i+1)-1))
      write(0,*)'Processing source="'//axis_label//'" : ',&
                no_vals,nobs_minval,nobs_maxval
      nobs_minval = 0
      if (nobs_maxval > 100) then
        nobs_maxval = int(1.1 * nobs_maxval)
        nobs_maxval = int(nobs_maxval/100) * 100
      endif
!      npow = int(log10(real(nobs_maxval)))
!      nobs_maxval = nint(real(nobs_maxval)/10**npow + 0.5) * (10**npow)
      write(0,*)'Processing source="'//axis_label//'" : ',&
                no_vals,nobs_minval,nobs_maxval
      intertick_nobs = (nobs_maxval - nobs_minval)/4
      x_minval = new_x(ptrsrc(i))
      x_maxval = new_x(ptrsrc(i+1)-1)
      write(0,*)'x_minval, x_maxval=',x_minval, x_maxval
      write(0,*)'Range ptrsrc(i) to ptrsrc(i+1)-1 : ',ptrsrc(i),ptrsrc(i+1)-1

      !==========================================================================
      ! 6. Layout of subpages
      !==========================================================================

      CALL PSETR ('subpage_x_position', sbxpos(i))
      CALL PSETR ('subpage_y_position', sbypos(i))
      CALL PSETR ('subpage_x_length', sbxlen)
      CALL PSETR ('subpage_y_length', sbylen)
      CALL PSETC ('subpage_frame_colour', 'BLACK')
      CALL PSETC ('subpage_map_projection', 'NONE')
              
      !==========================================================================
      ! 7. Set horizontal axis for date ticks
      !==========================================================================

      CALL PSETC ('axis_orientation', 'HORIZONTAL')
      CALL PSETC ('axis_position', 'BOTTOM')
      CALL PSETC ('axis_line', 'ON')
      CALL PSETC ('axis_line_colour', 'BLACK')
      CALL PSETC ('axis_title', 'OFF')
      CALL PSETC ('axis_grid', 'OFF')
      CALL PSETC ('axis_tick', 'ON')
      CALL PSETC ('axis_type', 'POSITION_LIST')
      CALL PSET1R ('axis_tick_position_list', tick_pos, no_ticks)
      CALL PSET1C ('axis_tick_label_list', tick_label, no_ticks) 
      CALL PSETR ('axis_tick_label_height', label_size)                                  
                      
      CALL PSETC ('axis_minor_tick', 'OFF')
      CALL PAXIS

      !==========================================================================
      ! 8. Set horizontal axis for curves
      !==========================================================================

      ! Next two lines are important, even if it doesn't look like it
      ! Their purpose is to overwrite values set before. 
      CALL PSETR ('axis_tick_interval', x_maxval - x_minval)      
      CALL PSETC ('axis_type', 'REGULAR')    
       
      CALL PSETC ('axis_line_colour', 'BLACK')
      CALL PSETC ('axis_tick', 'OFF')     
      CALL PSETC ('axis_line', 'OFF')
      CALL PSETC ('axis_tick_label', 'OFF')
      CALL PSETR ('axis_min_value', x_minval_global)
      CALL PSETR ('axis_max_value', x_maxval_global)
      CALL PAXIS
                  
      !==========================================================================
      ! 9. Check first if there are observations at all
      !==========================================================================

      CALL PSETC ('axis_orientation', 'VERTICAL')
      CALL PSETC ('axis_position', 'LEFT')
      CALL PSETC ('axis_title', 'ON')
      CALL PSETC ('axis_title_quality', 'MEDIUM')
      CALL PSETC ('axis_title_text', axis_label)
      CALL PSETR ('axis_title_height', title_size)      
      CALL PAXIS

      !=======================================================================
      ! 11. Vertical right axis and number of observations
      !=======================================================================
      
      CALL PSETC ('axis_position', 'RIGHT')
      CALL PSETR ('axis_min_value', nobs_minval)
      CALL PSETR ('axis_max_value', nobs_maxval)
      CALL PSETC ('axis_title', 'OFF')
      CALL PSETC ('axis_tick', 'ON')
      CALL PSETC ('axis_tick_label', 'ON')
      CALL PSETR ('axis_tick_interval', intertick_nobs)
      CALL PSETR ('axis_tick_label_height', label_size)
      CALL PSETC ('axis_tick_label_format', '(I6)')
      CALL PSETC ('axis_minor_tick', 'OFF')
      CALL PSETC ('axis_grid', 'ON')
         CALL PSETC ('axis_grid_line_style', 'DOT')
         CALL PSETC ('axis_grid_colour', 'BLACK')     
!      CALL PSETC ('axis_line_colour', 'RED')  
      CALL PAXIS

      CALL PSETC ('graph_line_colour', 'RED')  
      CALL PSETC ('graph_line_style', 'SOLID')
      CALL PSETI ('graph_line_thickness', 2)
      CALL PSETC ('graph_line_colour', 'RED')  
      CALL PSETR ('graph_y_suppress_below', -1.)
      CALL PSETR ('graph_y_suppress_above', nobs_maxval)
      CALL PSETC ('graph_type', 'CURVE')
!      call compress(new_x(ptrsrc(i)), y(ptrsrc(i)), no_vals, iret)
!      no_vals = iret
      CALL PSET1R ('graph_curve_x_values', new_x(ptrsrc(i)), no_vals)
      CALL PSET1R ('graph_curve_y_values', y(ptrsrc(i)), no_vals)
      CALL PGRAPH
      
      CALL PSETC ('legend', 'OFF')           ! only once in each page 

      !==========================================================================
      ! 12. Text and legend
      !==========================================================================

      IF ( MOD (i, no_max_plots_in_page) == 1 ) CALL PTEXT
      CALL PNEW ('SUBPAGE')
      IF ( MOD(i, no_max_plots_in_page) == 0 ) THEN
         CALL PNEW ('PAGE')
         CALL PSETC ('legend', 'ON')
      END IF
         
   END DO
   
   CALL PCLOSE

CONTAINS

SUBROUTINE compress(xx,yy,nval,rc)
implicit none
integer, intent(in)    :: nval
real(4), intent(inout) :: xx(nval), yy(nval)
integer, intent(out)   :: rc
real(4) xxnew(nval), yynew(nval)
integer j
rc = 1
xxnew(rc) = xx(1)
yynew(rc) = yy(1)
do j=2,nval
  if (xx(j) /= xx(j-1)) then
    rc = rc + 1
    xxnew(rc) = xx(j)
    yynew(rc) = yy(j)
  endif
enddo
xx(1:rc) = xxnew(1:rc)
yy(1:rc) = yynew(1:rc)
END SUBROUTINE compress
   
END SUBROUTINE plot_data1

SUBROUTINE getxy(d, nrows, ncols, nra, x, y)
implicit none
integer, intent(in)  :: nrows, ncols, nra
real(8), intent(in)  :: d(nra, 0:ncols)
integer, intent(out) :: x(nrows)
real(4), intent(out) :: y(nrows)
real(8) zref
integer j, n
do j=1,nrows
  x(j) = d(j,2) * 100 + int(d(j,3))/10000 ! YYYYMMDD merged with HH
  y(j) = d(j,4)                           ! hdr.len@desc
enddo
zref = d(j,1)
n = 1
do j=2,nrows
  if (d(j,1) /= zref) then
    zref = d(j,1)
    CALL spread_y(j)
    cycle
  endif
  if (x(j) == x(j-n)) then
!    write(0,'(a,1x,a8,1x,i12)')'the same : ',zref,x(j)
    y(j-n) = y(j-n) + y(j)
    n = n + 1
  else
    CALL spread_y(j)
  endif
enddo
CALL spread_y(nrows)
CONTAINS
SUBROUTINE spread_y(k)
implicit none
integer, intent(in) :: k
if (n > 1) then
  y(k-n+1:k-1) = y(k-n)
endif
n = 1
END SUBROUTINE spread_y

END SUBROUTINE getxy

SUBROUTINE Convert_dates (no_dates, date, new_date, date_label_len, &
                   no_max_ticks, sbxlen, no_ticks, tick_pos, tick_label)
!================================================================================
! This subroutine produces, from a sequence of dates in yyyymmdd format, a
! sequence consisting of the number of days from the first date of the original
! sequence. It also produces a list of positions and labels for the major ticks
! of the plot.
! 
! This routine expects:
!    - the array of dates is ordered 
!    - there are no gaps in the sequence of dates
!    - the first date is the day 1st of the first year/month
!    - the last day is the number of days of the last year/month
!===============================================================================

   ! Global variables: none

   INTEGER, INTENT(IN)    :: no_dates
   INTEGER, INTENT(IN)    :: date_label_len, no_max_ticks    
   REAL, INTENT(IN)       :: sbxlen
   INTEGER, INTENT(OUT)   :: no_ticks
   REAL, INTENT(OUT)      :: tick_pos (no_max_ticks)

   INTEGER, INTENT(INOUT), DIMENSION(no_dates):: date  
   REAL, INTENT(OUT), DIMENSION(no_dates)     :: new_date
   CHARACTER(LEN=date_label_len), INTENT(OUT) :: tick_label(no_max_ticks)

   ! Local variables:

   CHARACTER(LEN=date_label_len) :: label   
   INTEGER                       :: i_tick, i, first_date, mod_date, prev_date
   REAL finc

   tick_pos = 0.
   tick_label = ''         
   i_tick = 0
   first_date = date (1)/100
   prev_date = 0
   
   DO i=1,no_dates
      new_date(i) = Days_interval (first_date, date(i)/100)
      mod_date = mod(date (i), 100)
      finc = 0
      if (mod_date == 0) then
         finc = 0
      else if (mod_date == 6) then
         finc = 0.25
      else if (mod_date == 12) then
         finc = 0.5
      else if (mod_date == 18) then
         finc = 0.75
      endif
      new_date(i) = new_date(i) + finc
      date(i) = date(i)/100
      if (prev_date /= date(i)) then
        IF ( Is_tick (no_dates, date(i), label, date_label_len) ) THEN
         i_tick = i_tick + 1
         IF (i_tick > no_max_ticks) THEN
            WRITE (*, '(2a)') 'Dimension of arrays holding positions and ', &
                              'labels of the ticks is too small.'
            CALL ABORT
         END IF
         tick_pos ( i_tick ) = new_date (i)
         tick_label ( i_tick ) = label 
        END IF  
      endif
      prev_date = date(i)
   END DO
   no_ticks = i_tick
   
   ! Convert position of ticks to centimetres 
   
   DO i=1,no_ticks
      tick_pos (i) = tick_pos(i) /( new_date(no_dates) - new_date(1) )* sbxlen
   END DO

CONTAINS

FUNCTION Days_interval(YYYYMMDDHH_1, YYYYMMDDHH_2) RESULT(rc)
implicit none
integer, intent(in)  :: YYYYMMDDHH_1, YYYYMMDDHH_2
integer, external :: IYMD2CD ! From ECLIB
REAL rc
INTEGER iret
!-- time difference in minutes
rc = IYMD2CD(YYYYMMDDHH_2, iret) - IYMD2CD(YYYYMMDDHH_1, iret)
!-- .. converted to datediff
!rc = rc / (60 * 24)
END FUNCTION Days_interval
   
LOGICAL FUNCTION Is_tick (no_dates, date, label, date_label_len)

   INTRINSIC MOD

   INTEGER, INTENT(IN)                        :: no_dates, date_label_len
   INTEGER, INTENT(IN)                        :: date
   CHARACTER(LEN=date_label_len), INTENT(OUT) :: label

   ! Local variables:

   INTEGER  :: year, month, day
     
   year = date / 10000
   month = ( MOD (date, 10000) ) / 100
   day = MOD (date, 100)
   Is_tick = .FALSE.
   IF ( no_dates >= 365 ) THEN   
      IF ( day == 1 ) THEN
         Is_tick = .TRUE.
         IF ( month == 1 ) THEN
            WRITE (label, '(a, 1x, i2.2)' ) Cmon3(month), MOD(year,100)
         ELSE IF (month == 7) THEN
            label = Cmon3 (month)
         ELSE 
            label = ''
         END IF
      END IF
   END IF

END FUNCTION Is_tick 

FUNCTION Cmon3 ( mm )

   CHARACTER(LEN=3)    :: Cmon3
   INTEGER, INTENT(IN) :: mm
   CHARACTER(LEN=3)    :: st(12) = (/'JAN', 'FEB', 'MAR', 'APR', &
                                     'MAY', 'JUN', 'JUL', 'AUG', &
                                     'SEP', 'OCT', 'NOV', 'DEC'/)
   Cmon3 = st (mm)

END FUNCTION Cmon3

END SUBROUTINE Convert_dates



