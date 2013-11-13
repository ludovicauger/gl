subroutine plot_curves(yval,jpv,jpc,nv,nc,ntxt,&
                       format,picture,modpic,&
                       axmindate,axmaxdate,idates,datexval,&
                       ymin,ymax,yint,&
                       text,curcol,curshp,curthi,print,lulog,log_scale,pmissing)

!      general magics routine for X/Y-graphs.
!      x is the independent variable,
!      y is the dependent variable, e.g. we pixt y=f(x)
!      nc is the number of y-curves on the same graph.


!      POPEN and PCLOSE to be called outside

implicit none
character* 2 format
character* 12 curcol(nc),curshp(nc)
character(len=*),dimension(ntxt)::text
character*19 axmindate,axmaxdate,datexval(jpv)
character*4 pilut

integer k,j,i
integer jc,jv,nc,nv,ntxt,ip,picture,page,jpc,jpv,nlines
integer ierr,lulog,curthi(nc),modpic,idates,istart,inxt,inum
integer hmin, hmin1, my_hourdiff, iret

logical print,zero_line,log_scale
real    pmissing, datetick

real ymin,ymax,yint
     real, dimension(jpv,jpc)::yval
real xpos1,ypos1,xpos2(2),ypos2(2),xpos3(3),ypos3(3)
real xposA3(3),yposA3(3)
real             xpos4(4),ypos4(4),xpos6(6),ypos6(6)
real a1,a2,a3,a4

data xpos1/2.00/
data ypos1/2.00/
data xpos2/2.00, 2.00/
!     data ypos2/2.00,16.00/
data ypos2/12.00,1.70/
data xpos3/2.25, 2.25, 2.25/
!      data ypos3/2.00,11.00,20.00/
data ypos3/11.00,20.00,2.00/
data xposA3/2.00, 2.00, 2.00/
data yposA3/1.00,11.00,21.00/
data xpos4/2.00, 2.00, 2.00, 2.00/
!     data ypos4/1.00, 8.50,16.00,23.50/
data ypos4/23.50,16.00,8.50,1.00/
data xpos6/0.75, 0.75, 0.75, 0.75, 0.75, 0.75/
data ypos6/25.50,20.55,15.60,10.65,5.70,0.75/
!      data ypos6/0.75, 5.70,10.65,15.60,20.55,25.50/

ip=mod(picture,modpic)
if(ip.eq.0)ip=modpic

if(print)then
  do jv=1,nv
    write(lulog,'(i5,a20,5x,10g12.4)')&
    jv,datexval(jv),(yval(jv,jc),jc=1,nc)
  enddo
endif

! ------------------------------------------------------------------
!      DEFINE MAP AREA AND PROJECTION
!      ------------------------------
call psetc('layout','positional')
CALL PSETC ('TEXT_INSTRUCTION_SHIFT_CHARACTER',   '!')
!CALL PSETC ('PLOT_DIRECTION',            'HORIZONTAL')
if (format.eq.'A3') then
  CALL PSETR ('SUPER_PAGE_X_LENGTH',              42.00)
  CALL PSETR ('SUPER_PAGE_Y_LENGTH',              29.70)
  CALL PSETR ('PAGE_X_LENGTH',                    41.40)
  CALL PSETR ('PAGE_Y_LENGTH',                    29.10)
  CALL PSETR ('PAGE_X_POSITION',                  0.3)
  CALL PSETR ('PAGE_Y_POSITION',                  0.3)
else
  CALL PSETR ('SUPER_PAGE_X_LENGTH',              29.70)
  CALL PSETR ('SUPER_PAGE_Y_LENGTH',              21.00)
  CALL PSETR ('PAGE_X_LENGTH',                    29.1)
  CALL PSETR ('PAGE_Y_LENGTH',                    20.4)
  CALL PSETR ('PAGE_X_POSITION',                  0.3)
  CALL PSETR ('PAGE_Y_POSITION',                  0.3)
endif
CALL PSETC ('SUBPAGE_MAP_PROJECTION',          'NONE')
if(modpic.eq.1)then
  CALL PSETR ('SUBPAGE_X_LENGTH',              26.00)
  CALL PSETR ('SUBPAGE_Y_LENGTH',              21.00)
  call psetr ('SUBPAGE_X_POSITION',            xpos1+1)
  call psetr ('SUBPAGE_Y_POSITION',            ypos1)
else if(modpic.eq.2)then
  CALL PSETR ('SUBPAGE_X_LENGTH',              26.00)
  CALL PSETR ('SUBPAGE_Y_LENGTH',              6.25)
  call psetr ('SUBPAGE_X_POSITION',        xpos2(ip))
  call psetr ('SUBPAGE_Y_POSITION',        ypos2(ip))
else if(modpic.eq.3 .and. format.eq.'A3')then
  CALL PSETR ('SUBPAGE_X_LENGTH',              40.00)
  CALL PSETR ('SUBPAGE_Y_LENGTH',              06.50)
  call psetr ('SUBPAGE_X_POSITION',       xposA3(ip))
  call psetr ('SUBPAGE_Y_POSITION',       yposA3(ip))
else if(modpic.eq.3)then
  CALL PSETR ('SUBPAGE_X_LENGTH',              38.50)
  CALL PSETR ('SUBPAGE_Y_LENGTH',              05.50)
  call psetr ('SUBPAGE_X_POSITION',        xpos3(ip))
  call psetr ('SUBPAGE_Y_POSITION',        ypos3(ip))
else if(modpic.eq.4)then
  CALL PSETR ('SUBPAGE_X_LENGTH',              39.00)
  CALL PSETR ('SUBPAGE_Y_LENGTH',              04.50)
  call psetr ('SUBPAGE_X_POSITION',        xpos4(ip))
  call psetr ('SUBPAGE_Y_POSITION',        ypos4(ip))
else if(modpic.eq.6)then
  CALL PSETR ('SUBPAGE_X_LENGTH',              40.00)
  CALL PSETR ('SUBPAGE_Y_LENGTH',              03.15)
  call psetr ('SUBPAGE_X_POSITION',        xpos6(ip))
  call psetr ('SUBPAGE_Y_POSITION',        ypos6(ip))
endif

CALL PSETC ('PAGE_FRAME',                       'ON')
CALL PSETR ('PAGE_ID_LINE_HEIGHT',              0.20)
CALL PSETC ('PAGE_ID_LINE_SYSTEM_PLOT',         'ON')
CALL PSETC ('PAGE_ID_LINE_DATE_PLOT',           'ON')
CALL PSETC ('PAGE_ID_LINE_ERRORS_PLOT',        'OFF')
CALL PSETC ('PAGE_ID_LINE_LOGO_PLOT',           'ON')
CALL PSETC ('PAGE_ID_LINE',                     'ON')
CALL PSETC ('PAGE_ID_LINE_QUALITY',           'HIGH')

!      GENERATE TEXT FOR TITLE
!      -----------------------
if(print)then
  do jv=1,ntxt
    write(lulog,'(i4,2x,a64)')jv,text(jv)(1:64)
  enddo
endif

call psetc ('TEXT_MODE',                      'TITLE')
if(format.eq.'A3')then
  call psetr('text_font_size',0.3)
else if(modpic.eq.6)then
  call psetr('text_font_size',0.3)
else if(modpic.eq.4)then
  call psetr('text_font_size',0.4)
else
  call psetr('text_font_size',0.4)
endif
CALL PSETC  ('TEXT_HTML',  'on')
call psetc ('TEXT_JUSTIFICATION',              'LEFT')
call psetc ('TEXT_COLOUR',                    'BLACK')

CALL PSETC ('TEXT_LINE_1',                    text(1))
CALL PSETC ('TEXT_LINE_2',                    text(2))
if (ntxt>=3) CALL PSETC ('TEXT_LINE_3',             text(3))
if (ntxt>=4) CALL PSETC ('TEXT_LINE_4',             text(4))
if (ntxt>=5) CALL PSETC ('TEXT_LINE_5',             text(5))
if (ntxt>=6) CALL PSETC ('TEXT_LINE_6',             text(6))
CALL PSETI ('TEXT_LINE_COUNT',                   ntxt)

CALL PTEXT

!      the axes
!      --------
!      y-axis
call preset('AXIS_TYPE'                              )
call preset('AXIS_DATE_TYPE'                         )
call preset('AXIS_TICK_POSITIONING'                  )
call preset('AXIS_TICK_LABEL_TYPE'                   )
call preset('AXIS_TIP_TITLE_TEXT'                    )
call preset('AXIS_TICK_INTERVAL'                     )
call preset('AXIS_TICK_LABEL_POSITION'               )

if (log_scale) then
  call psetc ('AXIS_TYPE',                    'LOGARITHMIC')
  call psetr ('GRAPH_Y_SUPPRESS_BELOW',  pmissing*1.1)
  call psetc ('GRAPH_MISSING_DATA_MODE','IGNORE')
else
  call psetc ('AXIS_TYPE',                    'REGULAR')
  call psetr ('GRAPH_Y_SUPPRESS_BELOW', pmissing+0.1)
  !!!write(6,*) ' pmissing is ',pmissing
endif
call psetc ('AXIS_ORIENTATION',            'VERTICAL')
call psetc ('AXIS_POSITION',                   'LEFT')
call psetc ('AXIS_LINE_COLOUR',               'BLACK')
call psetc ('AXIS_TICK_POSITIONING',        'REGULAR')
call psetc ('AXIS_TICK_LABEL',                   'ON')
call psetc ('AXIS_TICK_LABEL_TYPE',          'NUMBER')
if(format.eq.'A3')then
  call psetr ('AXIS_TICK_LABEL_HEIGHT',         0.10)
else if(modpic.eq.6)then
  call psetr ('AXIS_TICK_LABEL_HEIGHT',         0.15)
else if(modpic.eq.4)then
  call psetr ('AXIS_TICK_LABEL_HEIGHT',         0.23)
else
  call psetr ('AXIS_TICK_LABEL_HEIGHT',         0.35)
endif

!      yint=(ymax-ymin)
!      if(yint .gt. 0.00099 .and. yint .le. 0.0099) then 
!           call psetc ('AXIS_TICK_LABEL_FORMAT', '(f7.4)')
!      elseif(yint .gt. 0.0099 .and. yint .le. 0.099) then 
!           call psetc ('AXIS_TICK_LABEL_FORMAT', '(f7.3)')
!      elseif(yint .gt. 0.099 .and. yint.le.2.) then 
!           call psetc ('AXIS_TICK_LABEL_FORMAT', '(f7.2)')
!     elseif(yint .gt. 2 .and. yint .le. 20. .and. ymin .gt. 950.) then
!           call psetc ('AXIS_TICK_LABEL_FORMAT', '(f7.2)')
!     elseif(yint .gt. 2 .and. yint .lt. 20.) then
!           call psetc ('AXIS_TICK_LABEL_FORMAT', '(f6.1)')
!     elseif(yint .gt. 10 .and. yint .lt. 100.) then
!           call psetc ('AXIS_TICK_LABEL_FORMAT', '(I4)')
!     elseif(yint .gt. 100 .and. yint .le. 9999.) then
!           call psetc ('AXIS_TICK_LABEL_FORMAT', '(I5)')
!     elseif(yint .gt. 9999.) then
!           call psetc ('AXIS_TICK_LABEL_FORMAT', '(I6)')
!      else
!          call psetc ('AXIS_TICK_LABEL_FORMAT',  'AUTOMATIC')
!      endif 

yint=(ymax-ymin)/10.
if(yint.gt.9999999. ) then
  call psetc ('AXIS_TICK_LABEL_FORMAT', '(I12)')
elseif(yint.gt.999999. .and. yint.lt.9999999.) then
  call psetc ('AXIS_TICK_LABEL_FORMAT', '(I10)')
elseif(yint.gt.99999. .and. yint.lt.999999.) then
  call psetc ('AXIS_TICK_LABEL_FORMAT', '(I9)')
elseif(yint.gt.9999. .and. yint.lt.99999.) then
  call psetc ('AXIS_TICK_LABEL_FORMAT', '(I8)')
elseif(yint.gt.1000. .and. yint.lt.9999.) then
  call psetc ('AXIS_TICK_LABEL_FORMAT', '(I7)')
  call psetr ('AXIS_TICK_INTERVAL',     2000.)
elseif(yint.gt.500. .and. yint.lt.1000.) then
  call psetc ('AXIS_TICK_LABEL_FORMAT', '(I6)')
  call psetr ('AXIS_TICK_INTERVAL',     600.)
elseif(yint.ge.200. .and. yint.lt.500.) then
  call psetc ('AXIS_TICK_LABEL_FORMAT', '(I5)')
  call psetr ('AXIS_TICK_INTERVAL',     500.)
elseif(yint.gt.100. .and. yint.lt.200.) then
  call psetc ('AXIS_TICK_LABEL_FORMAT', '(I5)')
  call psetr ('AXIS_TICK_INTERVAL',     200.)
elseif(yint.ge.10. .and. yint.lt.999.) then
  call psetc ('AXIS_TICK_LABEL_FORMAT', '(I4)')
elseif(yint.ge.2. .and. yint.lt.9.9) then
  call psetc ('AXIS_TICK_LABEL_FORMAT', '(I3)')
elseif(yint.ge.0.009 .and. yint.lt.2.) then
  if ( ymin .gt. 950.) then
    call psetc ('AXIS_TICK_LABEL_FORMAT', '(f7.2)')
  else
    call psetc ('AXIS_TICK_LABEL_FORMAT', '(f6.2)')
  endif
else
! call psetc ('AXIS_TICK_LABEL_FORMAT',  'AUTOMATIC')
  call psetc ('AXIS_TICK_LABEL_FORMAT',  '(f8.3)')
endif 
if (log_scale .and. ymin<1.0 ) call psetc ('AXIS_TICK_LABEL_FORMAT',  'AUTOMATIC')

call psetc ('AXIS_MINOR_TICK',                  'OFF')
call psetc ('AXIS_GRID',                         'ON')
call psetc ('AXIS_GRID_LINE_STYLE',             'DOT')
call psetc ('AXIS_GRID_COLOUR',                'GREY')
call psetr ('AXIS_MIN_VALUE',                    ymin)
call psetr ('AXIS_MAX_VALUE',                    ymax)
!call psetr ('AXIS_TICK_INTERVAL',                yint)
call psetc ('AXIS_TITLE',                        'OFF')
call psetc ('AXIS_TITLE_TEXT',  'Y-axis Title')

call paxis

!      x-axis 
call preset('AXIS_TICK_LABEL_FORMAT'                 )
call preset('AXIS_TYPE'                              )
call preset('AXIS_DATE_TYPE'                         )
call preset('AXIS_TICK_POSITIONING'                  )
call preset('AXIS_TICK_LABEL_TYPE'                   )
call preset('AXIS_TIP_TITLE_TEXT'                    )
call preset('AXIS_TICK_INTERVAL'                     )

call psetc ('AXIS_ORIENTATION',          'HORIZONTAL')
call psetc ('AXIS_POSITION',                 'BOTTOM')
call psetc ('AXIS_TYPE',                       'DATE')
call psetr ('AXIS_TICK_INTERVAL',                1.0) 
if (idates.gt.366*5) then
  call psetc ('AXIS_DATE_TYPE',    'YEARS')
  datetick=real(max(1,nint(idates/(11.*365.))))
  call psetr ('AXIS_TICK_INTERVAL',           datetick) 
elseif (idates.gt.550) then
  call psetc ('AXIS_DATE_TYPE',   'MONTHS')
  datetick=real(max(1,nint(idates/365.)))
  call psetr ('AXIS_TICK_INTERVAL',           datetick) 
else
  call psetc ('AXIS_DATE_TYPE',     'DAYS')
  datetick=real(max(1,nint(idates/35.)))
  call psetr ('AXIS_TICK_INTERVAL',                datetick) 
endif
call psetc ('AXIS_DATE_MIN_VALUE',          axmindate)
call psetc ('AXIS_DATE_MAX_VALUE',          axmaxdate)
call psetc ('AXIS_DAYS_LABEL',               'NUMBER')
call psetc ('AXIS_MINOR_TICK',                  'OFF')
!call psetc ('AXIS_TICK_LABEL_POSITION',  'INTER_TICK')
if(format.eq.'A3')then
  call psetr ('AXIS_DAYS_LABEL_HEIGHT',         0.10)
  call psetr ('AXIS_MONTHS_LABEL_HEIGHT',       0.10)
  call psetr ('AXIS_YEARS_LABEL_HEIGHT',        0.10)
else if(modpic.eq.1)then
  call psetr ('AXIS_DAYS_LABEL_HEIGHT',         0.30)
  call psetr ('AXIS_MONTHS_LABEL_HEIGHT',       0.35)
  call psetr ('AXIS_YEARS_LABEL_HEIGHT',        0.45)
else if(modpic.eq.2)then
  call psetr ('AXIS_DAYS_LABEL_HEIGHT',         0.25)
  call psetr ('AXIS_MONTHS_LABEL_HEIGHT',       0.30)
  call psetr ('AXIS_YEARS_LABEL_HEIGHT',        0.42)
else if(modpic.eq.3)then
  call psetr ('AXIS_DAYS_LABEL_HEIGHT',         0.20)
  call psetr ('AXIS_MONTHS_LABEL_HEIGHT',       0.30)
  call psetr ('AXIS_YEARS_LABEL_HEIGHT',        0.35)
else
  print*,'else modpic=',modpic
  call psetr ('AXIS_DAYS_LABEL_HEIGHT',         0.20)
  call psetr ('AXIS_MONTHS_LABEL_HEIGHT',       0.25)
  call psetr ('AXIS_YEARS_LABEL_HEIGHT',        0.30)
endif
call psetc ('AXIS_DAYS_LABEL_QUALITY',         'HIGH')
call psetc ('AXIS_MONTHS_LABEL_QUALITY',       'HIGH')
call psetc ('AXIS_YEARS_LABEL_QUALITY',        'HIGH')
call psetc ('AXIS_LINE_COLOUR',               'BLACK')
call psetc ('AXIS_GRID',                         'ON')
call psetc ('AXIS_GRID_LINE_STYLE',             'DOT')
call psetc ('AXIS_GRID_COLOUR',                'GREY')
call psetc ('AXIS_TITLE',                       'OFF')
call paxis

hmin=1000000
do i=1,nv-1
  hmin1=my_hourdiff(datexval(i),datexval(i+1),iret)
  if (hmin1>0) hmin=min(hmin1,hmin)
enddo
hmin=min(my_hourdiff(datexval(1),datexval(nv),iret),hmin)

if (hmin < 0) then
  write(6,*)'plot_curves: hmin < 0'
  call abort()
endif
 
istart=1 
do i=1,nv
  inxt=min(i+1,nv)
  if(i==nv .or. my_hourdiff(datexval(i),datexval(inxt),iret)>hmin) then
    inum=i-istart+1
    write(6,*) 'istart,i,inum,datexval(istart:i) ',istart,i,inum,datexval(istart:i)
    CALL PSET1C('GRAPH_CURVE_DATE_X_VALUES',  datexval(istart:i),inum)
    if (inum==1) then
      CALL PSETC('GRAPH_SYMBOL','ON')
    else
      CALL PSETC('GRAPH_SYMBOL','OFF')
    endif
    do jc=1,nc
      if(curthi(jc).gt.0)then
        CALL PSETC ('GRAPH_SYMBOL_COLOUR',      curcol(jc)) 
        CALL PSETI ('GRAPH_SYMBOL_MARKER_INDEX', jc) 
!       CALL PSETC ('GRAPH_MISSING_DATA_MODE',    'DROP')
!       CALL PSETC ('GRAPH_MISSING_DATA_COLOUR',  'yellow')
        CALL PSET1R('GRAPH_CURVE_Y_VALUES',  yval(istart:i,jc),inum) 
        CALL PSETI ('GRAPH_LINE_THICKNESS',     curthi(jc))
        CALL PSETC ('GRAPH_LINE_STYLE',         curshp(jc))
        CALL PSETC ('GRAPH_LINE_COLOUR',        curcol(jc))
!       CALL PSETR ('GRAPH_Y_SUPPRESS_BELOW',           0.)    
        CALL PSETC ('LEGEND','OFF')
        CALL pgraph
      endif
    enddo
    istart=inxt
  endif

enddo

zero_line=.true.
if(zero_line)then
  do jv=1,nv
    yval(jv,1)=0.
  enddo
  CALL PSET1R('GRAPH_CURVE_Y_VALUES',   yval(1,1),nv) 
  CALL PSETI ('GRAPH_LINE_THICKNESS',              1)
  CALL PSETC ('GRAPH_LINE_STYLE',            'SOLID')
  CALL PSETC ('GRAPH_LINE_COLOUR',           'BLACK')

  CALL PSETC ('LEGEND','OFF')
  CALL pgraph
endif

call pnew('SUBPAGE')

picture=picture+1
if(picture.gt.modpic)then
  call pnew('PAGE')
  picture=1
endif

end subroutine plot_curves 

integer function my_hourdiff(cfirst,clast,iret)

! Thanks to Hans Hersbach for this routine

implicit none

!  cfirst,clast   input: YYYY-MM-DD-HH:00:00 ( MAGIC-friendly strings )
character*19  :: cfirst, clast

integer       :: iyy(2),imm(2),idd(2),ihh(2),iret
character*11  :: cdum

read(cfirst,'(I4)')          iyy(1)
read(cfirst,'(a5,I2)')  cdum,imm(1)
read(cfirst,'(a8,I2)')  cdum,idd(1)
read(cfirst,'(a11,I2)') cdum,ihh(1)

read(clast,'(I4)')           iyy(2)
read(clast,'(a5,I2)')   cdum,imm(2)
read(clast,'(a8,I2)')   cdum,idd(2)
read(clast,'(a11,I2)')  cdum,ihh(2)

call hourdiff(iyy(2),imm(2),idd(2),ihh(2), &
     &        iyy(1),imm(1),idd(1),ihh(1),my_hourdiff,iret)

end function my_hourdiff
