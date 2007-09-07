PROGRAM sat_scat_plot
!-------------------------------------------------------------------------------
!
! -> remark : check if magics lirary for double recision exists, then read
!    all data (also date) in into date_in and omit the separete selection
!    check on the date
!
! Description:
!   Produce a scatterplot from ASCII files (e.g. from sat_monitor with L_ASC)
!     Data in file have to be arranged in columns separated by blancs or commas.
!     First column MUST contain date as yyyymmddhh
!                       (or as yyyymmdd and then the second column hour as hh)
!
!   Selection of any two columns (or four columns if differences between values
!     of two columns are wanted) for x- and y-axis. Values are binned and the
!     number of data in each (binx,biny) is plotted.
!   Up to three columns may be chosen as selection criteria for the data used
!     in the scatterplot, selection of data within intervals given by min and max.
!
!   A zero or diagonal line is plotted, a diagonal if l_corr=.true.
!
! Author :  Christina K"opken, stc
!           (Use of subroutine mag_scatter from Antje and originally wave group)
!
! History:
! Version    Date       Name
! ---------- ---------- ----
! Initial    20010806   Christina Ko"pken
!            20040729   Antje Dethof: Added option l_rel
!
!===============================================================================
! Local parameters, scalars, arrays:
!-------------------------------------------------------------------------------

IMPLICIT NONE

! 1. Parameters for maximal dimensions
!--------------------------------------
  INTEGER, PARAMETER ::  &
    maxcolinp=25,& ! number of columns (read from) in input ascii file 
    maxcoldat=4 ,& ! number of data columns to plot (max 2*2)
    maxcolsel=3 ,& ! maximal number of columns for selection criteria
    maxlev=40      ! maximal number of levels to colour number of data per bin
 
! 2. File input
!--------------
  INTEGER            :: &
    unit_in=10    ! input unit number
  CHARACTER(LEN=240)  ::  &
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
    ncolinp,n1,n2,n3,n4    ,& ! number of data columns to read
    colp_dat_yx(2)=-1      ,& ! column numbers for data to plot
    colm_dat_yx(2)=-1      ,& ! column numbers for data to subtract of colp_dat_yx
    n_col_sel              ,& ! number of columns for selection criteria
    col_sel(maxcolsel)=-1  ,& ! column numbers for selection criteria
    col_zz(2)=-1              ! column number for field to be plotted,
							  ! (1) == -1 number per bin will be plotted
							  ! (1) == -9 percent per bin will be plotted (pdf)
							  ! (1) != -1 col_zz(1)           will be plotted
							  ! (2) != -1 col_zz(1)-col_zz(2) will be plotted

  REAL                :: &
    data_in(maxcolinp)     ,& ! array for columns of data input
    fac(2)                 ,& ! scaling factor for x-axis data
    fac_zz=1.              ,& ! scaling factor for x-axis data
    miss_nc=1.e20          ,& ! missing value indicator
    col_sel_min(maxcolsel) ,& ! min for selection criteria
    col_sel_max(maxcolsel) ,& ! max for selection criteria
    zx, zy, zxm, zym, zxp, zyp ,&! one data entry for x-axis, y-axis
    zz, zzm                   ! one data entry for field to be plotted if col_zz /=-1
  
! 4. Arrays for plot specification
!---------------------------------
  CHARACTER(LEN=90)      :: &
    ctitle1="Scatterplot"      ,& ! plot title
    ctitle2=" "      ,& ! plot title
    ctitle3=" "      ,& ! plot title
    ctitle4=" "         ! plot title
  CHARACTER(LEN=40)      :: &
    ctext(maxcolsel)=" " ,& ! plot title
    ctext_zz=" " ,&     ! title of field that's being plotted
    unit_yx(2)=" "   ,& ! unit for both axes
    title_yx(2)=" "  ,& !
    titlep_yx(2)=" " ,& ! title for data on both axes
    titlem_yx(2)=" "    ! title for subtracted data on both axes
  REAL                   :: &
    bin_min_yx(2)=(/0.,0./)     ,& ! min for x and y axis
    bin_max_yx(2)=(/100.,100./) ,& ! max for x and y axis
    bin_inc_yx(2)=(/1.,1./)     ,& ! inc for x and y axis
    bin_tic_yx(2)=(/10.,10./)   ,& ! tick frequency for x and y axis
    level(maxlev)

! 5. variables for statistics (part of Jean Bidlots original program)
!    and plotting subroutine
!---------------------------------------------------------------------
  REAL ::  &
    XMEAN, YMEAN, STDEVX, STDEVY, BIAS, RMSE, STDEVD, CORR ,&
    sumx,sumy,sumxx,sumyy,sumxy,sumxy2 ,&
    colp_dat_yx_min(2),colp_dat_yx_max(2)   ,& ! min, max of axis values
    colm_dat_yx_min(2),colm_dat_yx_max(2)    ! min, max of subtracted data values
 
  CHARACTER (LEN=80):: &
    txt1=" "        ! help string

  LOGICAL :: &
    l_rel =.false.   ,& ! switch to plot relative differences
    l_mean=.true.    ,& ! switch to get dots at mean y for each z bin
    l_corr=.false.   ,& ! switch to add additional text on stats
                        ! (e.g. for fg versus ana : bias,rms,corr coeff)
    l_level_list=.true. ! =false: interval used for plotting
                        ! = true: level list used for plotting

  INTEGER          :: &
    nlevels         ,& ! number of levels
    nbinx,nbiny     ,& ! numberof bins on y,x axis
    num_text        ,& ! numberof selection text entries in ctext
    ibin_x,ibin_y   ,& ! index bins on y,x axis
    i                  ! loop

  REAL, ALLOCATABLE:: &
    biny(:)         ,&
    binx(:)         ,&
    array(:,:)      ,&
    array_zz(:,:) 

  CHARACTER (LEN=10):: &
    cmin,cmax   

! 6. Namelist input
!--------------------
  NAMELIST /data/file_in,colp_dat_yx,fac,titlep_yx,colm_dat_yx,titlem_yx,unit_yx, &
                 col_zz,fac_zz,ctext_zz
  NAMELIST /select/date_start,date_end,l_hour,hour,col_sel,col_sel_min,col_sel_max
  NAMELIST /bins/bin_min_yx,bin_max_yx,bin_inc_yx,bin_tic_yx
  NAMELIST /plot/l_level_list,nlevels,level,l_rel,l_corr,l_mean, &
                 ctitle1,ctitle2,ctitle3,ctext

!-------------------------------------------------------------------------------
! Begin program sat_scat_plot
!-------------------------------------------------------------------------------
 PRINT*,'BEGIN of sat_scat_plot'
 
!-------------------------------------------------------------------------------
! Section 0: set up defaults
!-------------------------------------------------------------------------------
  file_in='dummy'
  
  nlevels=2
  level(1)=1.
  level(2)=100.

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

! number of columns to read
!----------------------------
  n1=MAXVAL(col_sel(:))
  n2=MAXVAL(colp_dat_yx(:))
  n3=MAXVAL(colm_dat_yx(:))
  n4=MAXVAL(col_zz(:))
  ncolinp=MAX(n1,n2,n3,n4)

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

  title_yx(1)=TRIM(titlep_yx(1))
  title_yx(2)=TRIM(titlep_yx(2))
  IF ( LEN_TRIM(titlem_yx(1)) > 0) &
       title_yx(1)=TRIM(titlep_yx(1))//'-'//TRIM(titlem_yx(1))
  IF (LEN_TRIM(unit_yx(1)) > 0 .AND. l_rel) &
      title_yx(1)='('//TRIM(title_yx(1))//')/'//TRIM(titlem_yx(1))
  IF ( LEN_TRIM(titlem_yx(2)) > 0) &
       title_yx(2)=TRIM(titlep_yx(2))//'-'//TRIM(titlem_yx(2))
  IF (LEN_TRIM(unit_yx(1)) > 0) &
      title_yx(1)=TRIM(title_yx(1))//'  [ '//TRIM(unit_yx(1))//' ]'
  IF (LEN_TRIM(unit_yx(2)) > 0) &
      title_yx(2)=TRIM(title_yx(2))//'  [ '//TRIM(unit_yx(2))//' ]'

!-------------------------------------------------------------------------------
! Section 2: Open input file
!            Set up bins and titles
!-------------------------------------------------------------------------------

  OPEN(unit_in,file=file_in,FORM='formatted',STATUS='OLD',ERR=200)
  PRINT*,'Opened file_in ',TRIM(file_in)

! In case of McIdas file skip first header line
!----------------------------------------------
  IF (file_in(1:6) == 'mcidas') READ(unit_in,*,ERR=200) 

! y and x bins
!--------------
  nbiny=INT( (bin_max_yx(1)-bin_min_yx(1))/REAL(bin_inc_yx(1)) )
  nbinx=INT( (bin_max_yx(2)-bin_min_yx(2))/REAL(bin_inc_yx(2)) )
  ALLOCATE(biny(0:nbiny))
  ALLOCATE(binx(0:nbinx))
  ALLOCATE(array(nbinx,nbiny))   ; array = 0.
  ALLOCATE(array_zz(nbinx,nbiny))   ; array_zz = 0.

  biny(0) = bin_min_yx(1)
  binx(0) = bin_min_yx(2)
  DO i=1,nbiny
    biny(i) = biny(i - 1) + bin_inc_yx(1)
  enddo
  DO i=1,nbinx
    binx(i) = binx(i - 1) + bin_inc_yx(2)
  enddo

  print*,'x-ax ',nbinx, binx, bin_inc_yx(2)
  print*
  print*,'y-ax ',nbiny, biny, bin_inc_yx(1)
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

  colp_dat_yx_max=-1.e20
  colp_dat_yx_min=1.e20
  colm_dat_yx_max=-1.e20
  colm_dat_yx_min=1.e20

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
    zy=data_in(colp_dat_yx(1))
    zx=data_in(colp_dat_yx(2))


    IF ( zx >= miss_nc .or. zy >= miss_nc ) CYCLE read_loop

! check if y or x axis need plotting of a difference field and fill in
!---------------------------------------------------------------------
    zxp = zx ; zyp = zy
    zxm = 0. ; zym = 0. 
    IF (colm_dat_yx(1) > 0 ) THEN
       zym=data_in(colm_dat_yx(1))
       IF ( zym >= miss_nc ) CYCLE read_loop
       zy = zy - zym
       IF(l_rel) zy = zy/(zy+zym)*100.
    ENDIF
    IF (colm_dat_yx(2) > 0 ) THEN
       zxm=data_in(colm_dat_yx(2))
       IF ( zxm >= miss_nc ) CYCLE read_loop
       zx = zx - zxm
    ENDIF
    zy = zy*fac(1)    ;  zyp = zyp*fac(1)    ;  zym = zym*fac(1)
    zx = zx*fac(2)    ;  zxp = zxp*fac(2)    ;  zxm = zxm*fac(2)

! Fill in z field if requested and scale
!-----------------------------------------
    IF(col_zz(1) > 0)  THEN
       zz=data_in(col_zz(1)) ; zzm=0.
       IF ( col_zz(2) > 0 ) zzm=data_in(col_zz(2))
       IF ( zz >= miss_nc .or. zzm >= miss_nc ) CYCLE read_loop
       zz = zz - zzm
    ELSE
       zz = 0.
    ENDIF
    zz = zz*fac_zz

! Check if data within binning limits
!---------------------------------------------------------------------
    IF(zx < bin_min_yx(2) .or. zx > bin_max_yx(2) .or. &
       zy < bin_min_yx(1) .or. zy > bin_max_yx(1)   ) CYCLE read_loop

!-------------------------------------------------------------------------------
! Section 4.3: Bin the data
!-------------------------------------------------------------------------------
    ibin_x = int((zx - binx(0))/bin_inc_yx(2)) + 1
!   ibin_x = int((zx - binx(0))/bin_inc_yx(2))
    ibin_x = MAX(1,min(nbinx,ibin_x))
    ibin_y = int((zy - biny(0))/bin_inc_yx(1)) + 1
!   ibin_y = int((zy - biny(0))/bin_inc_yx(1)) 
    ibin_y = MAX(1,min(nbiny,ibin_y))

    array(ibin_x,ibin_y) = array(ibin_x,ibin_y) + 1.
    array_zz(ibin_x,ibin_y) = array_zz(ibin_x,ibin_y) + zz

!-------------------------------------------------------------------------------
! Section 4.3: Calculate max and min and sums for statistics
!-------------------------------------------------------------------------------
    colp_dat_yx_max(1) = MAX(colp_dat_yx_max(1),zyp)
    colp_dat_yx_min(1) = MIN(colp_dat_yx_min(1),zyp)
    colp_dat_yx_max(2) = MAX(colp_dat_yx_max(2),zxp)
    colp_dat_yx_min(2) = MIN(colp_dat_yx_min(2),zxp)

    colm_dat_yx_max(1) = MAX(colm_dat_yx_max(1),zym)
    colm_dat_yx_min(1) = MIN(colm_dat_yx_min(1),zym)
    colm_dat_yx_max(2) = MAX(colm_dat_yx_max(2),zxm)
    colm_dat_yx_min(2) = MIN(colm_dat_yx_min(2),zxm)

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

  IF(col_zz(1) > 0) THEN
    WHERE(array /= 0) 
      array(:,:) = array_zz(:,:)/array(:,:)
    ELSEWHERE
      array(:,:) = miss_nc
    END WHERE
  ELSEIF (col_zz(1) == -9) THEN
    WHERE(array /= 0) 
      array(:,:) = array(:,:) * 100. * 100. / FLOAT(nobs)  ! percent * 100.
    ELSEWHERE
      array(:,:) = miss_nc
    END WHERE
  ENDIF

  PRINT*,'Total number of data : ',ntot
  PRINT*,'Number of valid data : ',nobs
  PRINT*,'Minimum y-fields: ',TRIM(titlep_yx(1)),colp_dat_yx_min(1),&
                              TRIM(titlem_yx(1)),colm_dat_yx_min(1)
  PRINT*,'Maximum y-fields: ',TRIM(titlep_yx(1)),colp_dat_yx_max(1),&
                              TRIM(titlem_yx(1)),colm_dat_yx_max(1)
  PRINT*
  PRINT*,'Minimum x-fields: ',TRIM(titlep_yx(2)),colp_dat_yx_min(2),&
                              TRIM(titlem_yx(2)),colm_dat_yx_min(2)
  PRINT*,'Maximum x-fields: ',TRIM(titlep_yx(2)),colp_dat_yx_max(2),&
                              TRIM(titlem_yx(2)),colm_dat_yx_max(2)

!-------------------------------------------------------------------------------
! Section 3: Magics plot              
!-------------------------------------------------------------------------------
  PRINT*,'Now produce scatter plot'
  
  CALL POPEN

  CALL mag_scatter(array, &
                   nbiny,biny,bin_inc_yx(1),bin_tic_yx(1),&
                   bin_min_yx(1),bin_max_yx(1)           ,&
                   nbinx,binx,bin_inc_yx(2),bin_tic_yx(2),&
                   bin_min_yx(2),bin_max_yx(2)           ,&
                   l_level_list,nlevels,level            ,&
                   XMEAN, YMEAN, STDEVX, STDEVY, BIAS, RMSE, STDEVD, CORR)

  CALL PCLOSE

STOP 'Finished sat_scat_plot'

200 CONTINUE
STOP 'INPUT FILE NOT FOUND '

CONTAINS

!-------------------------------------------------------------------------------
SUBROUTINE mag_scatter(array_plot,nbiny,biny,inc,inc_axis,bin_min,bin_max,&
                       nbinx,binx,incx,inc_axisx,bin_minx,bin_maxx           ,&
                       l_level_list,nlevels,level, &
                       XMEAN, YMEAN, STDEVX, STDEVY, BIAS, RMSE, STDEVD, CORR)

!-------------------------------------------------------------------------------
!
! Description:
! plots a scatter plot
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
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:
!-------------------------------------------------------------------------------
!===============================================================================

IMPLICIT NONE

  INTEGER, INTENT(IN) :: &
    nbinx,nbiny

  INTEGER, INTENT(INOUT) :: &
    nlevels

  REAL, INTENT(IN) :: &
    biny(0:nbiny),inc,bin_min,bin_max ,&
    binx(0:nbinx),incx,bin_minx,bin_maxx 

  REAL, INTENT(INOUT) :: &
    inc_axis  ,&
    inc_axisx  ,&
    level(nlevels) ,&
    array_plot(nbinx,nbiny)
  
  LOGICAL, INTENT(INOUT) :: &
    l_level_list
  
  INTEGER ::  icontlev,jx,jy,isymbol

  REAL :: zxx(nbinx),zyy(nbinx),zmx
  REAL :: zbnx,zbn,zmn,zbny,zymxmn,zymxsd,zxmn,zymn,zxsd,zysd,zxypc
  REAL :: zmax,znum,zlvl1
  REAL :: XHELP,XPT,XPTD, YHELP, &
    XMEAN, YMEAN, STDEVX, STDEVY, BIAS, RMSE, STDEVD, CORR, rv, sid
  LOGICAL :: mask(nbinx,nbiny)

  CHARACTER (LEN=80) :: cline=" "
  CHARACTER (LEN=2) :: chelp1=" ",chelp2=" ",chelp3=" "

!-------------------------------------------------------------------------------
! Begin Subroutine mag_scatter
!-------------------------------------------------------------------------------
  PRINT*,'Begin mag_scatter.f90'

!-------------------------------------------------------------------------------
! Section 0: Set up super_page layout
!-------------------------------------------------------------------------------
  CALL defsp(4,'H',1,1)

!-------------------------------------------------------------------------------
! Section 1: First page = scatter diagram on left
!-------------------------------------------------------------------------------
  CALL psetc('PAGE_ID_LINE','ON')
  call psetr('PAGE_X_LENGTH',20.0)
  call psetr('PAGE_Y_LENGTH',21.0)
  call psetr('PAGE_X_POSITION',0.0)
  call psetr('PAGE_Y_POSITION',0.0)
  CALL PSETC ('PAGE_FRAME' ,'off')
  CALL PSETC ('PAGE_FRAME_COLOUR' ,'BLACK')

  call psetr('SUBPAGE_X_LENGTH',15.0)
  call psetr('SUBPAGE_Y_LENGTH',14.0)
  call psetr('SUBPAGE_X_POSITION',3.0)
  call psetr('SUBPAGE_Y_POSITION',3.0)
  CALL PSETC ('SUBPAGE_FRAME' ,'on')
  CALL PSETC ('SUBPAGE_FRAME_COLOUR' ,'BLACK')
  CALL PSETC('PAGE_ID_LINE','OFF')
  CALL PSETC('PAGE_ID_LINE_SYSTEM_PLOT','OFF')
  CALL PSETC('PAGE_ID_LINE_DATE_PLOT','OFF')
  CALL PSETC('PAGE_ID_LINE_ERRORS_PLOT','OFF')
  CALL PSETC('PAGE_ID_LINE_LOGO_PLOT','OFF')

  call psetc('SUBPAGE_MAP_PROJECTION','NONE')

!-------------------------------------------------------------------------------
! Section 1.1: Plot scatter diagram
!-------------------------------------------------------------------------------
  CALL pltcnt(array_plot,nbinx,nbiny,l_level_list,nlevels,level)

!-------------------------------------------------------------------------------
! Section 1.2: Plot axis
!-------------------------------------------------------------------------------
  CALL susqpl( bin_minx,bin_maxx, inc_axisx, TRIM(title_yx(2)) &
             , bin_min, bin_max,  inc_axis,  TRIM(title_yx(1)) )

!-------------------------------------------------------------------------------
! Section 1.3: Plot title 
!-------------------------------------------------------------------------------
  CALL pseti('text_line_count',4)
  call psetc('text_line_1',TRIM(ctitle1))
  call psetc('text_line_2',TRIM(ctitle2))
  call psetc('text_line_3',TRIM(ctitle3))
  call psetc('text_line_4',TRIM(ctitle4))

  call ptext

!-------------------------------------------------------------------------------
! Section 1.4: Plot 0 or 45 degree line (depending on y-scale min/max values)
!-------------------------------------------------------------------------------
  zxx(1) = bin_minx
  zyy(1) = 0.
  zxx(2) = bin_maxx
  zyy(2) = 0.
  IF ( l_corr ) THEN
     zyy(1) = bin_min
     zyy(2) = bin_max
  ENDIF
  CALL curvef( zxx, zyy, 2, 2, 1 )

!-------------------------------------------------------------------------------
! Section 1.5: Plot symbols for mean Y at every X
!-------------------------------------------------------------------------------
  IF(l_mean) THEN
     zmx = real(nbinx)
     DO jx=1,nbinx
       zbnx= binx(0) + real(jx-.5)*incx
       zyy(jx) = 0.
       zxx(jx) = zbnx
       zbn = 0.
       zmn = 0.
       DO jy=1,nbiny
         zbn = zbn + array_plot(jx,jy)
         zbny= biny(0) + real(jy-.5)*inc
         zmn = zmn + array_plot(jx,jy)*zbny
       ENDDO
       IF( zbn.gt.0.5 )zyy(jx) = zmn/zbn
     ENDDO

     isymbol = 15
     CALL pltsym( zxx, zyy, nbinx , isymbol, "black                           " )
  ENDIF
!-------------------------------------------------------------------------------
! Section 2: Plot statistics on a new page left to the scatter plot
!-------------------------------------------------------------------------------
! Section 2.1: Calculate statistics (based on Jean Bidlot's program)     
!-------------------------------------------------------------------------------

  mask=.false.
  WHERE (array_plot(:,:) < miss_nc ) mask=.true.
  zmax = maxval(array_plot,MASK=mask)
  print*,'minval(array_plot) ',minval(array_plot)
  print*,'maxval(array_plot) ',maxval(array_plot)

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

  YMEAN = SUMY*XPTD
  XMEAN = SUMX*XPTD
  BIAS = YMEAN-XMEAN
  RMSE = SQRT(SUMXY2*XPTD)

  IF (nobs.GT.1) THEN
    XHELP = XPT*SUMXX-SUMX*SUMX
    YHELP = XPT*SUMYY-SUMY*SUMY

    STDEVX = ABS(XHELP/(XPT*(XPT-1.)))
    STDEVX = SQRT(STDEVX)
    STDEVY = ABS(YHELP/(XPT*(XPT-1.)))
    STDEVY = SQRT(STDEVY)

    IF (XMEAN.NE.0.) SID    = STDEVD/XMEAN
    IF (XHELP.GT.0.) RV     = 1. - XPT*SUMXY2/XHELP
    IF (STDEVX.NE.0. .AND. STDEVY.NE.0.) &
        CORR   = (SUMXY-XPT*XMEAN*YMEAN)/(STDEVX*STDEVY*(XPT-1.))

  ENDIF      
!-------------------------------------------------------------------------------
! Section 2.2: Plot statistics
!-------------------------------------------------------------------------------
! Section 2.2a: Set up new page and textbox
!-------------------------------------------------------------------------------
  PRINT*,'plotting stats'
  CALL PNEW('PAGE')
  CALL PSETR ('PAGE_X_GAP' ,0.)
  CALL PSETR ('PAGE_Y_GAP' ,0.)

  CALL PSETR ('PAGE_X_POSITION' ,19.)
  CALL PSETR ('PAGE_Y_POSITION' ,3.)
  CALL PSETR ('PAGE_X_LENGTH' ,9.)
  CALL PSETR ('PAGE_Y_LENGTH' ,17.)

  CALL PSETC ('PAGE_FRAME' ,'off')
  CALL PSETC ('PAGE_FRAME_COLOUR' ,'BLACK')
  CALL PSETC ('PAGE_ID_LINE', 'off')
  CALL PSETR ('PAGE_ID_LINE_HEIGHT' ,.2)

  CALL PSETR ('SUBPAGE_X_POSITION' ,0.)
  CALL PSETR ('SUBPAGE_Y_POSITION' ,0.)
  CALL PSETR ('SUBPAGE_X_LENGTH' ,9.)
  CALL PSETR ('SUBPAGE_Y_LENGTH' ,17.)
  CALL PSETC ('SUBPAGE_FRAME' ,'off')
  CALL PSETC ('SUBPAGE_FRAME_COLOUR' ,'BLACK')

  CALL PSETC ('TEXT_COLOUR', 'BLACK')
  CALL PSETC ('TEXT_MODE', 'POSITIONAL')
  CALL PSETC ('TEXT_JUSTIFICATION', 'LEFT')
  CALL PSETC ('TEXT_BORDER', 'OFF')

!-------------------------------------------------------------------------------
! Section 2.2b: Write text
!-------------------------------------------------------------------------------

! First box
!------------
  CALL PSETR ('TEXT_BOX_Y_POSITION', 3.5)
  CALL PSETR ('TEXT_BOX_X_POSITION', 1.0)
  CALL PSETR ('TEXT_BOX_X_LENGTH', 8.)
  CALL PSETR ('TEXT_BOX_Y_LENGTH', 12.0)

  WRITE(TXT1,'(''Total number = '',I7)') nobs
  CALL PSETC ('TEXT_LINE_1', TRIM(TXT1))
  IF(col_zz(1) <= 0) THEN
     WRITE(TXT1,'(''Maximum number per bin = '',I7)') nint(zmax)
  ELSE  
     WRITE(TXT1,'(''z max = '',I7)') nint(zmax)
  ENDIF

  CALL PSETC ('TEXT_LINE_2', TRIM(TXT1))
  TXT1=' '
  CALL PSETC ('TEXT_LINE_3', TRIM(TXT1))

  WRITE(TXT1,'(a,''  min ='',F6.1,'' max = '',F9.1)') &
        TRIM(titlep_yx(1)),colp_dat_yx_min(1),colp_dat_yx_max(1)
  CALL PSETC ('TEXT_LINE_4', TRIM(TXT1))
  IF ( LEN_TRIM(titlem_yx(1)) > 0 ) THEN
     WRITE(TXT1,'(a,''  min ='',F6.1,'' max = '',F9.1)') TRIM(titlem_yx(1)),colm_dat_yx_min(1),colm_dat_yx_max(1)
     CALL PSETC ('TEXT_LINE_5', TRIM(TXT1))
  ELSE
     TXT1=' '
     CALL PSETC ('TEXT_LINE_5', TRIM(TXT1))
  ENDIF

  WRITE(TXT1,'(a,''  min ='',F6.1,'' max = '',F6.1)') TRIM(titlep_yx(2)),colp_dat_yx_min(2),colp_dat_yx_max(2)
  CALL PSETC ('TEXT_LINE_6', TRIM(TXT1))
  IF ( LEN_TRIM(titlem_yx(2)) > 0 ) THEN
     WRITE(TXT1,'(a,''  min ='',F6.1,'' max = '',F6.1)') TRIM(titlem_yx(2)),colm_dat_yx_min(2),colm_dat_yx_max(2)
     CALL PSETC ('TEXT_LINE_7', TRIM(TXT1))
  ELSE
     TXT1=' '
     CALL PSETC ('TEXT_LINE_7', TRIM(TXT1))
  ENDIF

  TXT1=' '
  CALL PSETC ('TEXT_LINE_8', TRIM(TXT1))

  IF (.not.l_corr) THEN
     IF (col_zz(1) == -1 ) THEN
        WRITE(TXT1,'(''y mean = '',F9.1,''     y stdev = '',F9.1)') YMEAN, STDEVY
        CALL PSETC ('TEXT_LINE_9', TRIM(TXT1))
        CALL PSETI ('TEXT_LINE_COUNT', 9)
     ELSE
        CALL PSETI ('TEXT_LINE_COUNT', 8)
     ENDIF
  ELSE
     CALL PSETI ('TEXT_LINE_COUNT', 8)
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
  CALL PSETR ('TEXT_LINE_HEIGHT_RATIO_8', 1.5)
  CALL PSETR ('TEXT_LINE_HEIGHT_RATIO_9', 1.5)
  CALL PTEXT

! Second box
!------------
  IF (l_corr) THEN
     CALL PSETC('TEXT_BORDER', 'OFF')
     CALL PSETR ('TEXT_BOX_Y_POSITION', 1.)
     CALL PSETR ('TEXT_BOX_X_POSITION', 1.)
     CALL PSETR ('TEXT_BOX_X_LENGTH', 8.)
     CALL PSETR ('TEXT_BOX_Y_LENGTH', 3.0)
     CALL PSETI ('TEXT_LINE_COUNT', 5)
     WRITE(TXT1,'(''y mean = '',F6.1,''     y stdev = '',F6.1)') YMEAN, STDEVY
     CALL PSETC ('TEXT_LINE_1', TRIM(TXT1))
     WRITE(TXT1,'(''x mean = '',F6.1,''     x stdev = '',F6.1)') XMEAN, STDEVX
     CALL PSETC ('TEXT_LINE_2', TRIM(TXT1))
     WRITE(TXT1,'(''BIAS (y-x) = '',F6.2)') BIAS
     CALL PSETC ('TEXT_LINE_3', TRIM(TXT1))
     WRITE(TXT1,'(''RMS = '',F6.2)') RMSE
     CALL PSETC ('TEXT_LINE_4', TRIM(TXT1))
     WRITE(TXT1,'(''corr. coef. = '',F6.3)') CORR
     CALL PSETC ('TEXT_LINE_5', TRIM(TXT1))
   
     CALL PSETR ('TEXT_REFERENCE_CHARACTER_HEIGHT', 5.0)
     CALL PSETC ('TEXT_QUALITY', 'MEDIUM')
     CALL PSETR ('TEXT_LINE_HEIGHT_RATIO_1', 1.0)
     CALL PSETR ('TEXT_LINE_HEIGHT_RATIO_2', 1.0)
     CALL PSETR ('TEXT_LINE_HEIGHT_RATIO_3', 1.0)
     CALL PSETR ('TEXT_LINE_HEIGHT_RATIO_4', 1.0)
     CALL PSETR ('TEXT_LINE_HEIGHT_RATIO_5', 1.0)
     CALL PTEXT
  ENDIF
   
! Third (top) box (if field is plotted instead of number per bin)
!----------------
  IF (col_zz(1) /= -1 ) THEN
     CALL PSETC('TEXT_BORDER', 'OFF')
     CALL PSETR ('TEXT_BOX_Y_POSITION', 13.5)
     CALL PSETR ('TEXT_BOX_X_POSITION', 1.)
     CALL PSETR ('TEXT_BOX_X_LENGTH', 8.)
     CALL PSETR ('TEXT_BOX_Y_LENGTH', 2.0)
     CALL PSETI ('TEXT_LINE_COUNT', 1)
     CALL PSETC ('TEXT_LINE_1', TRIM(ctext_zz))
     CALL PSETR ('TEXT_REFERENCE_CHARACTER_HEIGHT', 1.0)
     CALL PSETC ('TEXT_QUALITY', 'MEDIUM')
     CALL PSETR ('TEXT_LINE_HEIGHT_RATIO_1', 0.5)
     CALL PTEXT
  ENDIF
RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE mag_scatter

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

      CALL PSETC('ps_device','ps_oa_c') 
!      call psetc('WORKSTATION_1','PS_A4_VERTICAL')   !! for black and white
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
      call psetc ('AXIS_GRID','ON')
      call pseti ('AXIS_GRID_THICKNESS',1)
      call psetc ('AXIS_GRID_LINE_STYLE','DASH')
      call paxis

!     Vertical axis

      call psetc ('AXIS_ORIENTATION','VERTICAL')
      call psetr ('AXIS_MIN_VALUE',pyn)
      call psetr ('AXIS_MAX_VALUE',pyx)
      call psetr ('AXIS_TICK_INTERVAL',pyt)
      CALL PSETI('AXIS_TICK_LABEL_FREQUENCY',1)
      call psetc ('AXIS_TITLE_TEXT',cdhtitly)
      call psetc ('AXIS_POSITION','LEFT')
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

SUBROUTINE pltcnt(pfld,kx,ky,l_level_list,nlevels,level)
!-------------------------------------------------------------------------------

!     Contours field PFLD at levels level; 

!     Ad Stoffelen  ECMWF  02-09-1991
!     Lars Isaksen  ECMWF  02-04-1999  Recoded
!     Antje Dethof  ECMWF  23-04-2001  Recoded

IMPLICIT NONE

  INTEGER, INTENT(IN):: &
    kx,ky,nlevels

  REAL, INTENT(IN):: &
    pfld(kx,ky),level(nlevels)

  LOGICAL, INTENT(IN):: &
    l_level_list

  REAL zxx,zyy

  IF (.not. l_level_list) THEN
    PRINT*,'Option l_level_list=.false. not realised yet.'
    PRINT*,'STOP'
    STOP
  ENDIF

!     Define projection

      call psetc('SUBPAGE_MAP_PROJECTION','CYLINDRICAL')
      call psetc('INPUT_FIELD_SUBPAGE_MAPPING','LOWER_LEFT')

      call psetr('SUBPAGE_LOWER_LEFT_LONGITUDE',0.)
      call psetr('SUBPAGE_LOWER_LEFT_LATITUDE',0.)
      zxx=float(kx)
!      call psetr('SUBPAGE_UPPER_RIGHT_LONGITUDE',zxx)
      call psetr('SUBPAGE_UPPER_RIGHT_LONGITUDE',90.)
      zyy=float(ky)
!      call psetr('SUBPAGE_UPPER_RIGHT_LATITUDE',zyy)
      call psetr('SUBPAGE_UPPER_RIGHT_LATITUDE',90.)

!     Plot field

      call pset2r ('INPUT_FIELD',pfld,kx,ky)
      call psetc ('INPUT_FIELD_ORGANIZATION','FITTED')

!     Plot contours

      call psetc ('CONTOUR_SHADE','ON')
      call psetc ('CONTOUR_HILO','OFF')
      CALL PSETC('CONTOUR','OFF')
      call psetc ('CONTOUR_LABEL','OFF')
      CALL PSETC('CONTOUR_SHADE_TECHNIQUE','CELL_SHADING')

      call psetc ('CONTOUR_LEVEL_SELECTION_TYPE','LEVEL_LIST')
      call pset1r('CONTOUR_LEVEL_LIST',level,nlevels)

      CALL PSETC('CONTOUR_SHADE_MIN_LEVEL_COLOUR','BLUE')
      CALL PSETC('CONTOUR_SHADE_MAX_LEVEL_COLOUR','RED')
      CALL PSETC('CONTOUR_SHADE_COLOUR_DIRECTION','CLOCKWISE')

      call psetc ('LEGEND','ON')
      CALL PSETI('LEGEND_COLUMN_COUNT',10)
      CALL PSETR('LEGEND_TEXT_MAXIMUM_HEIGHT',0.5)
      CALL PSETR('LEGEND_BOX_Y_LENGTH',4.5)
      CALL PSETC('LEGEND_DISPLAY_TYPE','CONTINUOUS')
      CALL PSETC('LEGEND_TITLE','OFF')
!      IF(col_zz(1) /= -1 ) THEN     !Legend title if field is plotted instead of number per bin
!         CALL PSETC('LEGEND_TITLE','ON')
!         CALL PSETC('LEGEND_TEXT_COLOUR','BLACK')
!         CALL PSETC('LEGEND_TITLE_TEXT',TRIM(ctext_zz))
!      ENDIF
      call pcont

RETURN
!-------------------------------------------------------------------------------
END SUBROUTINE pltcnt

!-------------------------------------------------------------------------------
END PROGRAM sat_scat_plot

