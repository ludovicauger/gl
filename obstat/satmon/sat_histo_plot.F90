PROGRAM sat_histo_plot
!-------------------------------------------------------------------------------
!
! Description:
!   Produce a histogram plot from ASCII scatterplot files (e.g. from sat_monitor with L_ASC)
!     Data in file have to be arranged in columns separated by blancs or commas.
!     First column MUST contain date as yyyymmddhh
!                       (or as yyyymmdd and then the second column hour as hh)
!
!   Selection of any column (or two columns if differences between values
!     of two columns are wanted) for x-axis. Values are binned, normalized with the
!     maximum number per bin, and the normalized number of data in each (binx) is plotted.
!   The data usage columns may be chosen as selection criteria for the data
!
!
! Author : Antje Dethof, std 
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial    20011126   Antje Dethof     
!            20040722	Gerald van der Grijn: file_in LEN=80 --> LEN=120
!===============================================================================
! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------

IMPLICIT NONE

! 1. Parameters for maximal dimensions
!--------------------------------------
  INTEGER, PARAMETER ::  &
    maxcolinp=25,& ! number of columns (read from) in input ascii file 
    maxcoldat=4 ,& ! number of data columns to plot (max 2*2)
    maxcolsel=3 ,& ! maximum number of columns for selection criteria
    maxcolflag=5   ! maximum number of columns with data usage info   
                   ! Columns containing data usage flags which can be plotted
                   ! At them moment these are:
                   ! 1=active,2=fgrej,3=varqc flag,4=varqc num,5=black
 
! 2. File input
!--------------
  INTEGER            :: &
    unit_in=10    ! input unit number
  CHARACTER(LEN=120)  ::  &
    file_in       ! input file

! 3. Arrays for column selection and data
!----------------------------------------
  LOGICAL :: l_hour
  INTEGER ::  &
    date                   ,& ! date of each data recoed (yyyymmddhh) 
    date_start,date_end    ,& ! date of each data recoed (yyyymmddhh) 
    hour,hh                ,& ! hour to select (if l_hour)
    nobs=0                 ,& ! total number of selected data
    ntot=0                 ,& ! total number of read data
    zmax=0                 ,& ! maximum number per bin
    ncolinp,n1,n2,n3,n4    ,& ! number of data columns to read
    colp_dat_x=-1          ,& ! column number for data to plot
    colm_dat_x=-1          ,& ! column number for data to subtract of colp_dat_x
    n_col_sel              ,& ! number of columns for selection criteria
    col_sel(maxcolsel)=-1  ,& ! column numbers for selection criteria 
    n_col_flag=maxcolflag  ,& ! number of columns for data usage criteria
    n_col_flag_out=maxcolflag+1,& ! number of output data usage options:    
                              ! 1=all,2=active,3=fg-rej,4=varqc,5=varqc num, 6=black
    col_flag(maxcolflag)=-1,& ! column numbers for data usage flags   
                              ! This is hard coded!! Program expects columns:
                              ! 1=active,2=fg-rej,3=varqc,4=varqc num, 5=black
    flag(maxcolflag)=-1       ! contains flags from column containing usage flags   

  REAL                :: &
    data_in(maxcolinp)     ,& ! array for columns of data input
    fac                    ,& ! scaling factor for x-axis data
    miss_nc=1.e20          ,& ! missing value indicator
    col_sel_min(maxcolsel) ,& ! min for selection criteria
    col_sel_max(maxcolsel) ,& ! max for selection criteria
    zx, zy, zxm, zym, zxp, zyp   ! one data entry for x-axis, y-axis
  
! 4. Arrays for plot specification
!---------------------------------
  CHARACTER(LEN=90)      :: &
    ctitle1="Histogram"    ,& ! plot title
    ctitle2=" "            ,& ! plot title
    ctitle3=" "            ,& ! plot title
    ctitle4=" "               ! plot title
  CHARACTER(LEN=40)      :: &
    ctext(maxcolsel)=" "   ,& ! plot title
    unit_x=" "   ,& ! unit for both axes
    title_x=" "  ,& ! title for x-axis
    title_y=" "  ,& ! title for y-axis
    titlep_x=" " ,& ! title for data on both axes
    titlem_x=" "    ! title for subtracted data on both axes
  REAL                   :: &
    bin_min_x=0.     ,& ! min for x axis
    bin_max_x=700.   ,& ! max for x axis
    bin_inc_x=50     ,& ! inc for x axis
    bin_tic_x=100.   ,& ! tick frequency for x axis
    number_min=0.    ,& ! min for y axis (normalized numbers)
    number_max=1.    ,& ! max for y axis (normalized numbers)
    number_tic=.1       ! tick frequency for y axis (normalized numbers)

! 5. variables for statistics (part of Jean Bidlots original program)
!    and plotting subroutine
!---------------------------------------------------------------------
  REAL ::  &
    XMEAN, YMEAN, STDEVX, STDEVY, BIAS, RMSE, STDEVD, CORR ,&
    sumx,sumy,sumxx,sumyy,sumxy,sumxy2 ,&
    col_dat_x_min,col_dat_x_max   ,& ! min, max of axis values (of of difference values)
    colp_dat_x_min,colp_dat_x_max   ,& ! min, max of axis values
    colm_dat_x_min,colm_dat_x_max    ! min, max of subtracted data values
 
  CHARACTER (LEN=80):: &
    txt1=" "        ! help string

  LOGICAL :: &
    l_plot_all=.true. ,&! = true:  plot all data
                        ! = false: distinguish between: 
                        !   active,fg,varqc_rej,varqc_flagged,black 
    l_plot_sqrt=.false. ! = false: plot normal histogram 
                        ! = true: plot transformed histogram: SQRT(2*(ln(number/number_max)))

  INTEGER          :: &
    nbinx,nbiny     ,& ! numberof bins on y,x axis
    num_text        ,& ! numberof selection text entries in ctext
    ibin_x,ibin_y   ,& ! index bins on y,x axis
    iflag           ,& ! index for data usage flag
    i                  ! loop

  REAL, ALLOCATABLE:: &
    biny(:)         ,&
    binx(:)         ,&
    array(:,:) 

  CHARACTER (LEN=10):: &
    cmin,cmax   

! 6. Namelist input
!--------------------
  NAMELIST /data/file_in,colp_dat_x,fac,titlep_x,colm_dat_x,titlem_x,unit_x
  NAMELIST /select/date_start,date_end,l_hour,hour,col_flag,col_sel,col_sel_min,col_sel_max
  NAMELIST /bins/bin_min_x,bin_max_x,bin_inc_x,bin_tic_x
  NAMELIST /plot/ l_plot_all,l_plot_sqrt,ctitle1,ctitle2,ctitle3,ctext

!-------------------------------------------------------------------------------
! Begin program sat_scat_plot
!-------------------------------------------------------------------------------
 PRINT*,'BEGIN of sat_scat_plot'
 
!-------------------------------------------------------------------------------
! Section 0: set up defaults
!-------------------------------------------------------------------------------
  file_in='dummy'
  
!-------------------------------------------------------------------------------
! Section 1: Read namelists and evaluate
!-------------------------------------------------------------------------------
  READ(*,data,END=11)
11 CONTINUE
  WRITE(*,data)

  READ(*,select,END=12)
12 CONTINUE
  WRITE(*,select)

  READ(*,bins,END=13)
13 CONTINUE
  WRITE(*,bins)

  READ(*,plot,END=14)
14 CONTINUE
  WRITE(*,plot)

! In case of transformed historgram, only l_plot_all=.true. is possible
!-----------------------------------------------------------------------
  IF (l_plot_sqrt .and. .not.l_plot_all) THEN
    l_plot_all=.true.
    PRINT*,'In case of transformed historgram, only l_plot_all=.true. is possible'
    PRINT*,'Changing l_plot_all to true.'
  ENDIF

! number of selection criteria
!-----------------------------
  n_col_sel=COUNT( col_sel(:) > 0 )
  PRINT *,'Number of selection criteria and columns :',n_col_sel,':', &
                                                       col_sel(1:n_col_sel)
  IF ( ANY(col_sel(:) == 1) ) THEN
     PRINT *,'No selection on date (column 1) allowed with col_sel !'
     PRINT *,'This is done through date_start and date_end !'
     STOP
  ENDIF

  IF(n_col_flag /= COUNT( col_flag(:) > 0 )) THEN
     PRINT *,'You have to specify 5 data usage columns for :'
     PRINT *,'active, fg-rej, varqc_flag, varqc_num, blacklisted'
     STOP
  ENDIF
  PRINT *,'Number of data usage criteria and columns :',n_col_flag,':', &
                                                       col_flag(1:n_col_flag)
! number of columns to read
!----------------------------
  n1=MAXVAL(col_sel(:))
  n2=colp_dat_x
  n3=colm_dat_x
  n4=MAXVAL(col_flag(:))
  ncolinp=MAX(n1,n2,n3,n4)

  print*,'Number of columns to read', ncolinp

! Plot titles and y and x titles
!-------------------------------
  IF (n_col_sel == 0 ) THEN
     ctitle4='All Data'
  ELSE
     num_text=0
     do i=1,n_col_sel
        IF (ctext(i) /= " ") num_text=num_text+1
        WRITE(cmin,'(f7.2)') col_sel_min(i)
        WRITE(cmax,'(f7.2)') col_sel_max(i)
        ctitle4=TRIM(ctitle4)//'  '//TRIM(ctext(i))//'='//cmin//' to '//cmax//';'
     enddo
     IF (num_text /= n_col_sel) THEN
        PRINT *,'Please specify one text entry per selection criterium !'
        STOP
     ENDIF
  ENDIF

  title_x=TRIM(titlep_x)
  title_x=TRIM(titlep_x)
  IF ( LEN_TRIM(titlem_x) > 0) &
       title_x=TRIM(titlep_x)//'-'//TRIM(titlem_x)

!-------------------------------------------------------------------------------
! Section 2: Open input file
!            Set up bins and titles
!-------------------------------------------------------------------------------

  OPEN(unit_in,file=file_in,FORM='formatted',STATUS='OLD',ERR=200)
  PRINT*,'Opened file_in ',TRIM(file_in)

! x bins
!--------------
  nbinx=INT( (bin_max_x-bin_min_x)/REAL(bin_inc_x) )
  ALLOCATE(binx(0:nbinx))
  ALLOCATE(array(nbinx,n_col_flag_out))   ; array = 0.

  binx(0) = bin_min_x
  DO i=1,nbinx
    binx(i) = binx(i - 1) + bin_inc_x
  enddo

  print*,'x-ax ',nbinx, binx, bin_inc_x
  print*

!-------------------------------------------------------------------------------
! Section 3: Initialize stats variables
!-------------------------------------------------------------------------------
  sumx = 0.
  sumy = 0.
  sumxx = 0.
  sumyy = 0.
  sumxy = 0.
  sumxy2 = 0.

  colp_dat_x_max=-1.e20
  colp_dat_x_min=1.e20
  colm_dat_x_max=-1.e20
  colm_dat_x_min=1.e20
  col_dat_x_max=-1.e20
  col_dat_x_min=1.e20

!-------------------------------------------------------------------------------
! Section 4: Read input file, bin data, update min/max of data
!-------------------------------------------------------------------------------
  PRINT *,'Reading file. Be patient :-)) ....'

  data_in=0

  read_loop: DO

    READ(unit_in,*,END=100) date,data_in(2:ncolinp)
!   PRINT *, date,data_in(2:ncolinp)

    ntot=ntot+1
  
    IF(date >= 1000000000) THEN       ! date as yyyymmddhh
       hh=INT(date-INT(date/100)*100)
    ELSE                              ! date as yyyymmdd
       hh=INT(data_in(2))
       date=date*100+hh
    ENDIF

!-------------------------------------------------------------------------------
! Section 4.1: Apply selection criteria           
!-------------------------------------------------------------------------------
    IF (date < date_start .or. date > date_end ) CYCLE read_loop
    IF (l_hour .and. hh /= hour) CYCLE read_loop

    DO i=1,n_col_sel
       IF(data_in(col_sel(i)) < col_sel_min(i) .or.&
          data_in(col_sel(i)) > col_sel_max(i) )  CYCLE read_loop
    ENDDO

!-------------------------------------------------------------------------------
! Section 4.2: Fill in fields/columns to be plotted
!              Rows where any of the data are invalid are skipped
!-------------------------------------------------------------------------------
    zx=data_in(colp_dat_x)

    IF ( zx >= miss_nc ) CYCLE read_loop

! check for data usage flag and bin in the appropriate bin
!---------------------------------------------------------------------
    IF(l_plot_all) THEN
      iflag = 1
    ELSE
      flag(:) = data_in(col_flag(:))
      IF(flag(2) == 1) THEN 
         iflag=3   ! fg-rej. data    
      ELSEIF(flag(3) == 1 .and. flag(4) == 3) THEN 
         iflag=4   !  var-qc rej. data    
      ELSEIF(flag(3) == 1 .and. flag(4) < 3) THEN 
         iflag=5   !  var-qc flagged data    
      ELSEIF(flag(5) == 1) THEN 
         iflag=6   ! blacklisted data
      ELSEIF(flag(1) == 1) THEN 
         iflag=2   ! active data
      ENDIF
    ENDIF
     
! Get 2nd column for differences
!---------------------------------------------------------------------
    zxp = zx
    zxm = 0.
    IF (colm_dat_x > 0 ) THEN
       zxm=data_in(colm_dat_x)
       IF ( zxm >= miss_nc ) CYCLE read_loop
       zx = zx - zxm
    ENDIF
    zx = zx*fac    ;  zxp = zxp*fac    ;  zxm = zxm*fac

! Check if data within binning limits
!---------------------------------------------------------------------
    IF(zx < bin_min_x .or. zx > bin_max_x) CYCLE read_loop

!-------------------------------------------------------------------------------
! Section 4.3: Bin the data
!-------------------------------------------------------------------------------
    ibin_x = int((zx - binx(0))/bin_inc_x) + 1
    ibin_x = MAX(1,min(nbinx,ibin_x))

    array(ibin_x,iflag) = array(ibin_x,iflag) + 1.

!-------------------------------------------------------------------------------
! Section 4.4: Calculate max and min and sums for statistics
!-------------------------------------------------------------------------------
    colp_dat_x_max = MAX(colp_dat_x_max,zxp)
    colp_dat_x_min = MIN(colp_dat_x_min,zxp)
    colm_dat_x_max = MAX(colm_dat_x_max,zxm)
    colm_dat_x_min = MIN(colm_dat_x_min,zxm)
    col_dat_x_max = MAX(col_dat_x_max,zx)
    col_dat_x_min = MIN(col_dat_x_min,zx)

    sumx = sumx + zx
    sumy = sumy + zy
    sumxx = sumxx + zx*zx
    sumyy = sumyy + zy*zy
    sumxy = sumxy + zx*zy
    sumxy2 = sumxy2 + (zy - zx)*(zy - zx)

    nobs=nobs+1
  ENDDO read_loop

100 CONTINUE
  PRINT*,'End of ascii file'
  CLOSE(unit_in)
!-------------------------------------------------------------------------------
! Section 4.5: Normalize numbers to have y-axis betwwen 0 and 1       
!-------------------------------------------------------------------------------

  IF (l_plot_all) THEN
     zmax = INT(maxval(array(:,1)))
  ELSE
     zmax = INT(maxval(array(:,2)+array(:,3)+array(:,4)+array(:,5)+array(:,6)))
  ENDIF

  PRINT*,'Total number of data : ',ntot
  PRINT*,'Number of valid data : ',nobs
  PRINT*
  PRINT*,'Maximum number per bin: ',zmax
  PRINT*,'Maximum number of active data per bin: ',MAXVAL(array(:,2))
  PRINT*,'Maximum number of fg-rejected data per bin: ',MAXVAL(array(:,3))
  PRINT*,'Maximum number of var-qc rejected data per bin: ',MAXVAL(array(:,4))
  PRINT*,'Maximum number of var-qc flagged per bin: ',MAXVAL(array(:,5))
  PRINT*,'Maximum number of blacklisted data per bin: ',MAXVAL(array(:,6))
  PRINT*,'Total number of active data : ',SUM(array(:,2))
  PRINT*,'Total number of fg-rejected data : ',SUM(array(:,3))
  PRINT*,'Total number of var-qc rejected data : ',SUM(array(:,4))
  PRINT*,'Total number of var-qc flagged : ',SUM(array(:,5))
  PRINT*,'Total number of blacklisted data : ',SUM(array(:,6))
  PRINT*
  PRINT*,'Minimum x-fields: ',TRIM(titlep_x),colp_dat_x_min
  PRINT*,'Maximum x-fields: ',TRIM(titlep_x),colp_dat_x_max
  PRINT*,'Minimum m-fields: ',TRIM(titlem_x),colm_dat_x_min
  PRINT*,'Maximum m-fields: ',TRIM(titlem_x),colm_dat_x_max
  PRINT*,'Minimum subtracted fields: ',col_dat_x_min
  PRINT*,'Maximum subtracted fields: ',col_dat_x_max

  array(:,:)= array(:,:) / zmax

!-------------------------------------------------------------------------------
! Section 3: Magics plot              
!-------------------------------------------------------------------------------
  PRINT*,'Now produce histogram plot'

! title for y-axis
!-----------------
  title_y='Number/Number_max'

!-------------------------------------------------------------------------------
! Section 3.1: Changes for transformed histogram plot
!-------------------------------------------------------------------------------
  IF (l_plot_sqrt) THEN
  
     IF (zmax /= 0.) THEN
        array(:,:) = -2.*ALOG(array(:,:))
        array(:,:) = SQRT(MAX(array(:,:),0.))
     ELSE
        PRINT*, 'Maximum value per bin = 0.'
        PRINT*, 'TRansformed histogram not possible.'
        STOP
     ENDIF

     number_min=0.      
     number_max=5.     
     number_tic=.5    
     title_y='SQRT(-2*LN(Number/Number_max)) '

  ENDIF
  
  CALL POPEN

  CALL mag_histo(array,nbinx,n_col_flag_out,l_plot_all        ,&
                 binx,bin_inc_x,bin_tic_x,bin_min_x,bin_max_x ,&
                 number_min,number_max,number_tic             ,&
                 XMEAN, YMEAN, STDEVX, STDEVY, BIAS, RMSE, STDEVD, CORR)

  CALL PCLOSE

STOP 'Finished sat_histo_plot'

200 CONTINUE
STOP 'INPUT FILE NOT FOUND '

CONTAINS

SUBROUTINE mag_histo(array_plot,nbinx,n_col_flag_out,l_plot_all   ,&
                     binx,bin_inc_x,bin_tic_x,bin_min_x,bin_max_x ,&
                     number_min,number_max,number_tic             ,&
                     XMEAN, YMEAN, STDEVX, STDEVY, BIAS, RMSE, STDEVD, CORR)

!-------------------------------------------------------------------------------
!
! Description:
! plots a histogram plot
!
!   Namelist parameters used:
!
! Method:
!
! Author : Antje Dethof
!
! History:
! Version    cdate       Name
! ---------- ---------- ----
! Initial    20010420   Antje Dethof
! Updated    20011128   Antje Dethof
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:
!-------------------------------------------------------------------------------
!===============================================================================

IMPLICIT NONE

  INTEGER, INTENT(IN) :: &
    nbinx,n_col_flag_out 

  REAL, INTENT(IN) :: &
    binx(0:nbinx),bin_inc_x,bin_tic_x,bin_min_x,bin_max_x,&
    number_min,number_max,number_tic

  REAL, INTENT(INOUT) :: &
    array_plot(nbinx,n_col_flag_out)
 LOGICAL, INTENT(IN) :: &
    l_plot_all
  
  INTEGER ::  icontlev,jx,jy,isymbol

  REAL ::&
    array_null(nbinx),array_top(nbinx)

  REAL :: zxx(nbinx),zyy(nbinx),zmx
  REAL :: zbnx,zbn,zmn,zbny,zymxmn,zymxsd,zxmn,zymn,zxsd,zysd,zxypc
  REAL :: znum,zlvl1
  REAL :: XHELP,XPT,XPTD, YHELP, STDEVX, STDEVY, STDEVD,&
    XMEAN, YMEAN, BIAS, RMSE, CORR, rv, sid,max_array

  CHARACTER (LEN=80) :: cline=" "
  CHARACTER (LEN=2) :: chelp1=" ",chelp2=" "
  CHARACTER (LEN=3) :: chelp3=" ",chelp4=" "


!-------------------------------------------------------------------------------
! Begin Subroutine mag_histo  
!-------------------------------------------------------------------------------
  PRINT*,'Begin mag_histo.f90'

!-------------------------------------------------------------------------------
! Section 0: Set up super_page layout
!-------------------------------------------------------------------------------
  CALL defsp(4,'H',1,1)

!-------------------------------------------------------------------------------
! Section 1: First page = scatter diagram on left
!-------------------------------------------------------------------------------
  call psetr('PAGE_X_LENGTH',20.0)
  call psetr('PAGE_Y_LENGTH',21.0)
  call psetr('PAGE_X_POSITION',0.0)
  call psetr('PAGE_Y_POSITION',0.0)
  CALL PSETC ('PAGE_FRAME' ,'OFF')
  CALL PSETC ('PAGE_FRAME_COLOUR' ,'BLACK')
  CALL psetc('PAGE_ID_LINE','OFF')
  CALL PSETC('PAGE_ID_LINE_SYSTEM_PLOT','OFF')
  CALL PSETC('PAGE_ID_LINE_DATE_PLOT','OFF')
  CALL PSETC('PAGE_ID_LINE_ERRORS_PLOT','OFF')
  CALL PSETC('PAGE_ID_LINE_LOGO_PLOT','OFF')

  call psetr('SUBPAGE_X_LENGTH',15.0)
  call psetr('SUBPAGE_Y_LENGTH',14.0)
  call psetr('SUBPAGE_X_POSITION',3.0)
  call psetr('SUBPAGE_Y_POSITION',3.0)
  CALL PSETC ('SUBPAGE_FRAME' ,'OFF')
  CALL PSETC ('SUBPAGE_FRAME_COLOUR' ,'BLACK')

  call psetc('SUBPAGE_MAP_PROJECTION','NONE')

!-------------------------------------------------------------------------------
! Section 1.1: Plot axis
!-------------------------------------------------------------------------------
  max_array=MAXVAL(array_plot(:,1)+array_plot(:,2)+array_plot(:,3)+array_plot(:,4))

  CALL susqpl( bin_min_x,bin_max_x, bin_tic_x, TRIM(title_x), &
               number_min,number_max,number_tic,TRIM(title_y) )

!-------------------------------------------------------------------------------
! Section 1.2: Plot histogram       
!-------------------------------------------------------------------------------
! Section 1.2.1: all data       
!-------------------------------------------------------------------------------
  IF(l_plot_all) THEN
     array_null=0.
     array_top=array_null+array_plot(:,1)
     CALL PSETC('GRAPH_TYPE','BAR')
     CALL PSETC('GRAPH_SHADE','ON')
     CALL PSETC('GRAPH_SHADE_STYLE','AREA_FILL')
     CALL PSETC('GRAPH_SHADE_COLOUR','BLUE')
     CALL PSET1R('GRAPH_BAR_X_VALUES',binx,nbinx)
     CALL PSET1R('GRAPH_BAR_Y_LOWER_VALUES',array_null,nbinx)
     CALL PSET1R('GRAPH_BAR_Y_UPPER_VALUES',array_top,nbinx)
!     CALL PSETR('GRAPH_BAR_WIDTH',bin_inc_x/bin_tic_x)
      CALL PSETR('GRAPH_BAR_WIDTH',0.5)
     CALL PSETC('LEGEND','ON')
     CALL PSETC('LEGEND_USER_TEXT','all')
     CALL PSETC('LEGEND_TEXT_COLOUR','black')
     CALL PGRAPH
!-------------------------------------------------------------------------------
! Section 1.2.2: Depending on data usage
!-------------------------------------------------------------------------------
  ELSE
! active data
!------------
     array_null=0.
     array_top=array_null+array_plot(:,2)
     CALL PSETC('GRAPH_TYPE','BAR')
     CALL PSETC('GRAPH_SHADE','ON')
     CALL PSETC('GRAPH_SHADE_STYLE','AREA_FILL')
     CALL PSETC('GRAPH_SHADE_COLOUR','BLUE')
     CALL PSET1R('GRAPH_BAR_X_VALUES',binx,nbinx)
     CALL PSET1R('GRAPH_BAR_Y_LOWER_VALUES',array_null,nbinx)
     CALL PSET1R('GRAPH_BAR_Y_UPPER_VALUES',array_top,nbinx)
!    CALL PSETR('GRAPH_BAR_WIDTH',bin_inc_x/bin_tic_x)
     CALL PSETR('GRAPH_BAR_WIDTH',0.5)
     CALL PSETC('LEGEND','ON')
     CALL PSETC('LEGEND_USER_TEXT','active')
     CALL PSETC('LEGEND_TEXT_COLOUR','black')
     CALL PGRAPH

! fg-rejected flaged data
!------------------
     array_null=array_plot(:,2)
     array_top=array_null+array_plot(:,3)
!ck  WHERE(array_top == array_null) 
!ck    array_top=0.
!ck    array_null=0.
!ck  ENDWHERE
     CALL PSETC('GRAPH_TYPE','BAR')
     CALL PSETC('GRAPH_SHADE','ON')
     CALL PSETC('GRAPH_SHADE_STYLE','AREA_FILL')
     CALL PSETC('GRAPH_SHADE_COLOUR','YELLOW')
     CALL PSET1R('GRAPH_BAR_X_VALUES',binx,nbinx)
     CALL PSET1R('GRAPH_BAR_Y_LOWER_VALUES',array_null,nbinx)
     CALL PSET1R('GRAPH_BAR_Y_UPPER_VALUES',array_top,nbinx)
!    CALL PSETR('GRAPH_BAR_WIDTH',bin_inc_x/bin_tic_x)
     CALL PSETC('LEGEND','ON')
     CALL PSETC('LEGEND_USER_TEXT','fg-rej')
     CALL PSETC('LEGEND_TEXT_COLOUR','black')
     CALL PGRAPH

! varqc rejected data
!---------------------
     array_null=array_plot(:,2)+array_plot(:,3)
     array_top=array_null+array_plot(:,4)
!ck  WHERE(array_top == array_null) 
!ck    array_top=0.
!ck    array_null=0.
!ck  ENDWHERE
     CALL PSETC('GRAPH_TYPE','BAR')
     CALL PSETC('GRAPH_SHADE','ON')
     CALL PSETC('GRAPH_SHADE_STYLE','AREA_FILL')
     CALL PSETC('GRAPH_SHADE_COLOUR','RED')
     CALL PSET1R('GRAPH_BAR_X_VALUES',binx,nbinx)
     CALL PSET1R('GRAPH_BAR_Y_LOWER_VALUES',array_null,nbinx)
     CALL PSET1R('GRAPH_BAR_Y_UPPER_VALUES',array_top,nbinx)
!    CALL PSETR('GRAPH_BAR_WIDTH',bin_inc_x/bin_tic_x)
     CALL PSETC('LEGEND','ON')
     CALL PSETC('LEGEND_USER_TEXT','varqc-rej')
     CALL PSETC('LEGEND_TEXT_COLOUR','black')
     CALL PGRAPH

! var qc flagged data
!---------------------
     array_null=array_plot(:,2)+array_plot(:,3)+array_plot(:,4)
     array_top=array_null+array_plot(:,5)
!ck  WHERE(array_top == array_null) 
!ck    array_top=0.
!ck    array_null=0.
!ck  ENDWHERE
     CALL PSETC('GRAPH_TYPE','BAR')
     CALL PSETC('GRAPH_SHADE','ON')
     CALL PSETC('GRAPH_SHADE_STYLE','AREA_FILL')
     CALL PSETC('GRAPH_SHADE_COLOUR','MAGENTA')
     CALL PSET1R('GRAPH_BAR_X_VALUES',binx,nbinx)
     CALL PSET1R('GRAPH_BAR_Y_LOWER_VALUES',array_null,nbinx)
     CALL PSET1R('GRAPH_BAR_Y_UPPER_VALUES',array_top,nbinx)
!    CALL PSETR('GRAPH_BAR_WIDTH',bin_inc_x/bin_tic_x)
     CALL PSETC('LEGEND','ON')
     CALL PSETC('LEGEND_USER_TEXT','varqc-flag')
     CALL PSETC('LEGEND_TEXT_COLOUR','black')
     CALL PGRAPH

! blacklisted data
!---------------------
     array_null=array_plot(:,2)+array_plot(:,3)+array_plot(:,4)+array_plot(:,5)
     array_top=array_null+array_plot(:,6)
!ck  WHERE(array_top == array_null) 
!ck    array_top=0.
!ck    array_null=0.
!ck  ENDWHERE
     CALL PSETC('GRAPH_TYPE','BAR')
     CALL PSETC('GRAPH_SHADE','ON')
     CALL PSETC('GRAPH_SHADE_STYLE','AREA_FILL')
     CALL PSETC('GRAPH_SHADE_COLOUR','GREEN')
     CALL PSET1R('GRAPH_BAR_X_VALUES',binx,nbinx)
     CALL PSET1R('GRAPH_BAR_Y_LOWER_VALUES',array_null,nbinx)
     CALL PSET1R('GRAPH_BAR_Y_UPPER_VALUES',array_top,nbinx)
!    CALL PSETR('GRAPH_BAR_WIDTH',bin_inc_x/bin_tic_x)
     CALL PSETC('LEGEND','ON')
     CALL PSETC('LEGEND_USER_TEXT','black')
     CALL PSETC('LEGEND_TEXT_COLOUR','black')
     CALL PGRAPH
  ENDIF
!-------------------------------------------------------------------------------
! Section 1.3: Plot title 
!-------------------------------------------------------------------------------
  call psetc('text_colour','black')
  CALL pseti('text_line_count',4)
  call psetc('text_line_1',TRIM(ctitle1))
  call psetc('TEXT_LINE_2',TRIM(ctitle2))
  call psetc('TEXT_LINE_3',TRIM(ctitle3))
  call psetc('TEXT_LINE_4',TRIM(ctitle4))
  call ptext

!-------------------------------------------------------------------------------
! Section 1.4: Plot x=0  line (depending on x-scale min/max values)
!-------------------------------------------------------------------------------
  IF (bin_min_x < 0 ) THEN
     zxx(1) = 0.         
     zyy(1) = 0.
     zxx(2) = 0.
     zyy(2) = number_max
  ENDIF
  CALL PSETC('LEGEND','OFF')
  CALL curvef( zxx, zyy, 2, 2, 1 )

!-------------------------------------------------------------------------------
! Section 2: Plot statistics on a new page left to the scatter plot
!-------------------------------------------------------------------------------
! Section 2.1: Calculate statistics (based on Jean Bidlot's program)     
!-------------------------------------------------------------------------------

  XMEAN  = 0.
  YMEAN  = 0.
  STDEVX = 0.
  STDEVY = 0.
  BIAS   = 0.
  RMSE   = 0.
  STDEVD = 0.
  CORR   = 0.

  IF (nobs.LT.1) RETURN
  XPT  = REAL(nobs)
  XPTD = 1./XPT

  xMEAN = SUMx*XPTD

  IF (nobs.GT.1) THEN

    xHELP = XPT*SUMxx-SUMx*SUMx
    STDEVx = ABS(xHELP/(XPT*(XPT-1.)))
    STDEVx = SQRT(STDEVx)

  ENDIF      

!-------------------------------------------------------------------------------
! Section 2.2: Plot statistics
!-------------------------------------------------------------------------------
! Section 2.2a: Set up new page
!-------------------------------------------------------------------------------
  PRINT*,'plotting stats'
  CALL PNEW('PAGE')
  CALL PSETR ('PAGE_X_GAP' ,0.)
  CALL PSETR ('PAGE_Y_GAP' ,0.)

  CALL PSETR ('PAGE_X_POSITION' ,19.)
  CALL PSETR ('PAGE_Y_POSITION' ,3.)
  CALL PSETR ('PAGE_X_LENGTH' ,9.)
  CALL PSETR ('PAGE_Y_LENGTH' ,17.)

  CALL PSETC ('PAGE_FRAME' ,'OFF')
  CALL PSETC ('PAGE_FRAME_COLOUR' ,'BLACK')
  CALL PSETC ('PAGE_ID_LINE', 'OFF')
  CALL PSETR ('PAGE_ID_LINE_HEIGHT' ,.2)

  CALL PSETR ('SUBPAGE_X_POSITION' ,0.)
  CALL PSETR ('SUBPAGE_Y_POSITION' ,0.)
  CALL PSETR ('SUBPAGE_X_LENGTH' ,9.)
  CALL PSETR ('SUBPAGE_Y_LENGTH' ,17.)
  CALL PSETC ('SUBPAGE_FRAME' ,'OFF')
  CALL PSETC ('SUBPAGE_FRAME_COLOUR' ,'BLACK')

  CALL PSETC ('TEXT_COLOUR', 'BLACK')
  CALL PSETC ('TEXT_MODE', 'POSITIONAL')
  CALL PSETC ('TEXT_JUSTIFICATION', 'LEFT')

  CALL PSETC('TEXT_BORDER', 'OFF')
 
!-------------------------------------------------------------------------------
! Section 2.2b: Write text     
!-------------------------------------------------------------------------------
  CALL PSETR ('TEXT_BOX_Y_POSITION', 3.5)
  CALL PSETR ('TEXT_BOX_X_POSITION', 1.0)
  CALL PSETR ('TEXT_BOX_X_LENGTH', 8.)
  CALL PSETR ('TEXT_BOX_Y_LENGTH', 12.0)
  CALL PSETI ('TEXT_LINE_COUNT', 7)

  WRITE(TXT1,'(''Total number = '',I7)') nobs
  CALL PSETC ('TEXT_LINE_1', TRIM(TXT1))
  print*,'zmax',zmax
  WRITE(TXT1,'(''Maximum number per bin = '',I7)') zmax
  CALL PSETC ('TEXT_LINE_2', TRIM(TXT1))
  TXT1=' '
  CALL PSETC ('TEXT_LINE_3', TRIM(TXT1))
  WRITE(TXT1,'(a,''  min ='',F6.1,'' max = '',F6.1)') &
        TRIM(titlep_x),colp_dat_x_min,colp_dat_x_max
  CALL PSETC ('TEXT_LINE_4', TRIM(TXT1))
  IF ( LEN_TRIM(titlem_x) > 0 ) THEN
     WRITE(TXT1,'(a,''  min ='',F6.1,'' max = '',F6.1)') TRIM(titlem_x),colm_dat_x_min,colm_dat_x_max
     CALL PSETC ('TEXT_LINE_5', TRIM(TXT1))
     WRITE(TXT1,'(a,'' min ='',F6.1,'' max = '',F6.1)') TRIM(title_x),col_dat_x_min,col_dat_x_max
     CALL PSETC ('TEXT_LINE_6', TRIM(TXT1))
     WRITE(TXT1,'(a,'' mean ='',F6.1,'' stdev = '',F6.1)') TRIM(title_x),xmean,stdevx
     CALL PSETC ('TEXT_LINE_7', TRIM(TXT1))
  ELSE
     WRITE(TXT1,'(a,'' mean ='',F6.1,'' stdev = '',F6.1)') TRIM(title_x),xmean,stdevx
     CALL PSETC ('TEXT_LINE_5', TRIM(TXT1))
  ENDIF

  CALL PSETR ('TEXT_REFERENCE_CHARACTER_HEIGHT', 5.0)
  CALL PSETC ('TEXT_QUALITY', 'MEDIUM')
  CALL PSETR ('TEXT_LINE_HEIGHT_RATIO_1', 1.5)
  CALL PSETR ('TEXT_LINE_HEIGHT_RATIO_2', 1.5)
  CALL PSETR ('TEXT_LINE_HEIGHT_RATIO_3', 1.5)
  CALL PSETR ('TEXT_LINE_HEIGHT_RATIO_4', 1.5)
  CALL PSETR ('TEXT_LINE_HEIGHT_RATIO_5', 1.5)
  CALL PSETR ('TEXT_LINE_HEIGHT_RATIO_6', 1.5)
  CALL PSETR ('TEXT_LINE_HEIGHT_RATIO_7', 1.5)

  CALL PTEXT
 
RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE mag_histo  

SUBROUTINE defsp(kfmt,cdori,knxp,knyp)
!-------------------------------------------------------------------------------

!     This subroutine sets magics parameters in order to define
!     a super page according to the selected arguments

!     arguments
!     ---------
!     kfmt: format  3 for a3, 4 for a4
!     cdori: orientation 'v' for vertical h' 'for horizontal
!     knxp: nuber of required subpages in x direction
!     knyp: nuber of required subpages in y direction

!     Author: Alex Rubli (ECMWF)
!     Recoded by Lars Isaksen (ECMWF)
!----------------------------------------------------------------------

      implicit none

      integer kfmt,knxp,knyp
      character cdori*1

      real :: zsppl(3:4) = (/42.0,29.7/)
      real :: zspps(3:4) = (/29.7,21.0/)
      real zspxl,zspyl,zsxl,zsyl,zpxl,zpyl

!     Reset page parameters

!      CALL PSETC('ps_device','ps_oa_c') 
!      call psetc('WORKSTATION_1','PS_A4_VERTICAL')   !! for black and white
      call psetc('WORKSTATION_1','PS_COL')   !! for colour
      call preset('SUPER_PAGE_X_LENGTH')
      call preset('SUPER_PAGE_Y_LENGTH')
      call preset('PAGE_X_LENGTH')
      call preset('PAGE_Y_LENGTH')
      call preset('SUBPAGE_X_LENGTH')
      call preset('SUBPAGE_Y_LENGTH')
      call preset('PAGE_X_POSITION')
      call preset('PAGE_Y_POSITION')
      call preset('SUBPAGE_X_POSITION')
      call preset('SUBPAGE_Y_POSITION')

      CALL PSETC('PAGE_ID_LINE','OFF')
      CALL PSETC('PAGE_FRAME','OFF')
      CALL PSETC('PAGE_FRAME_COLOUR','BLACK')


!     Set parameters for vertical or horizontal page format

      if(cdori.eq.'V')then
        call psetr('SUPER_PAGE_Y_LENGTH',zsppl(kfmt))
        call psetr('SUPER_PAGE_X_LENGTH',zspps(kfmt))
      else
        call psetr('SUPER_PAGE_X_LENGTH',zsppl(kfmt))
        call psetr('SUPER_PAGE_Y_LENGTH',zspps(kfmt))
      endif
      call penqr('SUPER_PAGE_X_LENGTH',zspxl)
      call penqr('SUPER_PAGE_Y_LENGTH',zspyl)

!ADE     call psetr('PAGE_X_LENGTH',real(zspxl/knxp))
!ADE     call psetr('PAGE_Y_LENGTH',real(zspyl/knyp))

!     Print page parameters

!      call penqr('SUPER_PAGE_X_LENGTH',zsxl)
!      call penqr('SUPER_PAGE_Y_LENGTH',zsyl)
!      call penqr('PAGE_X_LENGTH',zpxl)
!      call penqr('PAGE_Y_LENGTH',zpyl)

RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE defsp


SUBROUTINE susqpl(pxn,pxx,pxt,cdhtitlx,pyn,pyx,pyt,cdhtitly)
!-------------------------------------------------------------------------------

      implicit none

      real pxn,pxx,pxt,pyn,pyx,pyt
      character (LEN=*),INTENT(IN):: cdhtitlx,cdhtitly

!     Define super page and page layout

!     Horizontal axis

      call psetc ('AXIS_ORIENTATION','HORIZONTAL')
      call psetc ('AXIS_POSITION','BOTTOM')
      call psetc ('AXIS_TITLE_QUALITY','MEDIUM')
      call psetc ('AXIS_TICK_LABEL','ON')
      call psetc ('AXIS_TICK','ON')
      call psetr ('AXIS_MIN_VALUE',pxn)
      call psetr ('AXIS_MAX_VALUE',pxx)
      call psetr ('AXIS_TICK_INTERVAL', pxt)
      CALL PSETI('AXIS_TICK_LABEL_FREQUENCY',1)
      call psetc ('AXIS_TITLE','ON')
      call psetc ('AXIS_TITLE_TEXT',cdhtitlx)
      call psetc ('AXIS_GRID','OFF')
      call pseti ('AXIS_GRID_THICKNESS',1)
      call psetc ('AXIS_GRID_LINE_STYLE','DASH')
      call paxis

!     Vertical axis

      call psetc ('AXIS_ORIENTATION','VERTICAL')
      call psetr ('AXIS_MIN_VALUE',pyn)
      call psetr ('AXIS_MAX_VALUE',pyx)
      call psetr ('AXIS_TICK_INTERVAL',pyt)
      CALL PSETI('AXIS_TICK_LABEL_FREQUENCY',1)
      CALL PSETC('AXIS_TICK_LABEL_FORMAT','(F7.1)')
      call psetc ('AXIS_TITLE_TEXT',cdhtitly)
      call psetc ('AXIS_POSITION','LEFT')
      call psetc ('AXIS_GRID','OFF')
      call pseti ('AXIS_GRID_THICKNESS',1)
      call psetc ('AXIS_GRID_LINE_STYLE','DASH')
      call paxis

!     Right side of box

      call psetc ('AXIS_POSITION','RIGHT')
      call psetc ('AXIS_TITLE','OFF')
      call psetc ('AXIS_TICK_LABEL','OFF')
      call paxis

!     Top of box

      call psetc ('AXIS_ORIENTATION','HORIZONTAL')
      call psetc ('AXIS_POSITION','TOP')
      call psetr ('AXIS_MIN_VALUE',pxn)
      call psetr ('AXIS_MAX_VALUE',pxx)
      call psetr ('AXIS_TICK_INTERVAL', pxt)
      call paxis

RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE susqpl


SUBROUTINE curvef(px,py,kpt,kthick,kline)
!-------------------------------------------------------------------------------

!*    Drawing a curve using magics calls


!     Coded by L. ISAKSEN  ECMWF  04.04.99

!     ARGUMENTS:
!     -----------
!                 PX     : ARRAY FOR X COORDINATES
!                 PY     : ARRAY FOR Y COORDINATES
!                 KPT    : NUMBER OF POINTS ON X AND Y ARRAYS
!                 KTHICK : THICKNESS OF CURVE
!                 KLINE  : LINE STYLE
!                              0 : NO LINE IS DRAWN
!                              1 : SOLID
!                              2 : DASH
!                              3 : DOT

!     ***************  NOTE  ****************************

!        THE CALL TO THIS SUBROUTINE HAS TO BE PRECEEDED BY A CALL
!        TO ANY ACTION ROUTINE IN THE SAME SUBPAGE

      implicit none

      integer kpt,kthick,kline
      real px(kpt),py(kpt)

      character (len=5), dimension(3) :: cstyle = (/ 'SOLID','DASH ', 'DOT  ' /)
      
      if (kline.ge.1.and.kline.le.3) then
        call psetc('GRAPH_TYPE','CURVE')
        call pset1r('GRAPH_CURVE_X_VALUES',px,kpt)
        call pset1r('GRAPH_CURVE_Y_VALUES',py,kpt)
        call pseti('GRAPH_LINE_THICKNESS',kthick)
        call psetc('GRAPH_LINE_STYLE',cstyle(kline))
        call psetc('GRAPH_LINE_COLOUR','BLACK')
        call pgraph
      else
        write(6,*) 'curvef: kline out of range ',kline
      endif
RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE curvef


SUBROUTINE pltsym(px,py,kdim,ksymb,cdhcol)
!-------------------------------------------------------------------------------

!     Makesa scatter plot at positions px(i),py(i) with symbol ksymb
!     values px(i) and py(i) scale between pxn,pxx, resp. pyn,pyx
!     (n: minimum and x: maximum)
!     use susqpl (set up square plot) to draw the axis

!     Ad Stoffelen 9/11/'91
!     Ad Stoffelen 9/03/'92 Colour
!     Lars Isaksen 4/04/'99 Recoded

      implicit none

      integer kdim,ksymb
      real px(kdim),py(kdim)
      character cdhcol*32

      integer imar(kdim),ji

      do ji=1,kdim
        imar(ji)=ksymb
      enddo

      call psetc ('SYMBOL_POSITION_MODE','GRAPH')
      call pset1r('SYMBOL_INPUT_X_POSITION',px,kdim)
      call pset1r('SYMBOL_INPUT_Y_POSITION',py,kdim)
      call psetc ('SYMBOL_TABLE_MODE','OFF')

      call psetc ('SYMBOL_TYPE','MARKER')
      call psetc ('SYMBOL_COLOUR',cdhcol)
      call pset1i('SYMBOL_INPUT_MARKER_LIST',imar,kdim)
      call psetr ('SYMBOL_HEIGHT',0.1)

      call psymb

RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE pltsym

!-------------------------------------------------------------------------------
END PROGRAM sat_histo_plot
