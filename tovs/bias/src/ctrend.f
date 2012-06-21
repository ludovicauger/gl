cat > ctrend.f << EOF
      PROGRAM CTREND
      dimension Z1(5000),Z2(5000),Z3(5000),Z4(5000),RAD(5000,16),
     1 JDATE(5000),DATE(5000),ID(5000),INUM(5000,2),CSDV(5000,16)
      dimension ysize(16),DUM(5000,16),CRAD(5000,16),MI(12)
      dimension xpos(100),ypos(100),OBS(5000,16),temp(5000),indx(5000)
      character*11 cstat(16)*3
c
      INTEGER ISTART, IEND, IBSEL
      LOGICAL LMEAN
      CHARACTER*11 LPAP
c
      NAMELIST /INPUTS/ ISTART, IEND, LMEAN, LPAP, IBSEL
c
      data ysize/3*3.0,2.0,3.0,1.0,3.0,4.0,5.0,5.0,2*3.5,5.5,2*1.0,2.0/
      DATA MI/31,28,31,30,31,30,31,31,30,31,30,31/
      DATA cstat/'H1','H2','H3','H4','H5','H6','H7','H10','H11',
     1 'H12','H13','H14','H15','M2','M3','M4'/
      do 435 i=1,5000
      indx(i)=i
435   continue
      read(5,INPUTS,END=10)
 10   CONTINUE
      istart=istart/100
      iend=iend/100
c---- Start=base date
      IYY1=ISTART/10000
      IMM1=(ISTART-IYY1*10000)/100
      IDD1=ISTART-IYY1*10000-IMM1*100
      base=float(istart*100)
      IBASE=idd1
      IYY2=IEND/10000
      IMM2=(IEND-IYY2*10000)/100
      IDD2=IEND-IYY2*10000-IMM2*100
c------------------
      i=1
      write(6,*)istart,iend,' band=',ibsel
1     do jj=1,6
      read(10,*,end=9999)
      read(10,*,end=9999)idate
      read(10,*)IHH
      read(10,*)INUM(i,1),INUM(i,2)
      read(10,*)ID(I),IBAND
      if(iband.eq.ibsel)then
      print*,'band:',iband,' selected:'
      read(10,*)(OBS(i,j),j=1,16)
      read(10,*)(RAD(i,j),j=1,16)
      read(10,*)(CRAD(i,j),j=1,16)
      read(10,*)(CSDV(i,j),j=1,16)
      else
      read(10,*)(DUM(i,j),j=1,16)
      read(10,*)(DUM(i,j),j=1,16)
      read(10,*)(DUM(i,j),j=1,16)
      read(10,*)(DUM(i,j),j=1,16)
      endif
      enddo
      if(idate.lt.ISTART)go to 1
      if(IDATE.gt.IEND)go to 9999
      jdate(i)=IDATE*100+IHH   !float(IDATE*100+IHH)
      print*,i,idate,ihh,jdate(i)
      i=i+1
      go to 1
9999  continue
      nnn=i-1
C***
C     INITIALIZE PLOTTING
C***
      IF(LPAP(1:1).eq.'t'.or.LPAP(1:1).eq.'T')then
      LPAP='PS_COL'
      PX=29.7
      PY=21.0
      else if(LPAP(1:2).eq.'A4'.or.LPAP(1:2).eq.'a4')then
      LPAP='PS_COL'
      Py=29.7
      Px=21.0
      else if(LPAP(1:2).eq.'A3'.or.LPAP(1:2).eq.'a3')then
      LPAP='PS_COL_A3'
      PX=29.7
      PY=42.0
      else
      write(6,'('' Illegal plot option...abort'')')
      stop
      endif
c-----
      CALL POPEN
      CALL PSETI('WORKSTATION_COUNT',1)
      CALL PSETC('WORKSTATION_1',LPAP)
      CALL PSETC('LAYOUT','POSITIONAL')
      CALL PSETR('SUPER_PAGE_Y_LENGTH',PY)
      CALL PSETR('SUPER_PAGE_X_LENGTH',PX)
      CALL PSETC('PAGE_FRAME_COLOUR','BLACK')
      CALL PSETC('PAGE_ID_LINE','OFF')
      call psetc('SUBPAGE_MAP_PROJECTION','NONE')
c------
      CALL PSETR('PAGE_Y_LENGTH',PY)
      CALL PSETR('PAGE_X_LENGTH',PX)
c---- offset of each plot
      XOFFY=2.5
c     YOFFX=1.2
      YOFFX=0.6
c---- number of plots in the x and y directions
      NPLOTX=2
      NPLOTY=8
c---- y- length of legend at top of page
      YLEG=4.0
c---- That's all..now set the subpage size
c---------------------------------------------------------
      PSUBX=(PX/float(NPLOTX))-2.0*XOFFY
      PSUBY=((PY-YLEG)/float(NPLOTY))-2.0*YOFFX
      call psetr('SUBPAGE_X_LENGTH',PSUBX)
      call psetr('SUBPAGE_Y_LENGTH',PSUBY)
c---- Now calculate the subpage positions for each plot in
c----- arrays xpos,ypos
c----- Top -> Bottom, Top -> Bottom etc
      nplot=0
      do 666 i=1,NPLOTX
      do 666 j=1,NPLOTY
      nplot=nplot+1
      XPOS(nplot)=XOFFY+PX*(float(i-1)/float(NPLOTX))
      YPOS(nplot)=(PY-YLEG)-float(j)*(PSUBY+2.0*YOFFX)+YOFFX
666   continue
c***********************************************************************
C------- Sort by time first..then
c----------- sort by time
      na=1
      ne=nnn
      ierr=0
c     if(ne.gt.1)call fsortp(date,indx,na,ne,ierr)
      if(ierr.gt.0)stop 'sort err'
c--------------------------------------------------
c---------------------------------------------------
      do 987 i=1,nnn
      idate=jdate(i)
c--------Offsets for date axis
      IYOB=idate/1000000
      IMOB=(idate-IYOB*1000000)/10000
      IDOB=(idate-IYOB*1000000-IMOB*10000)/100
      ITOB=idate-(idate/100)*100
            if(IDOB.ge.IBASE)then
      IDIFD=IDOB-IBASE
      IDIFM=IMOB-IMM1+(IYOB-IYY1)*12
      else
      IDIFD=MI(IMM1)+IDOB-IBASE
      IF(IYY1-(IYY1/4)*4.eq.0.and.IMM1.eq.2)IDIFD=IDIFD+1
      IDIFM=IMOB-IMM1-1+(IYOB-IYY1)*12
      endif
      date(i)=float(IDIFM*10000+IDIFD*100+ITOB)
987   continue
            if(IDD2.ge.IBASE)then
      IDIFD=IDD2-IBASE
      IDIFM=IMM2-IMM1+(IYY2-IYY1)*12
      else
c     IDIFD=MI(IMM1)-IDD2+1+(IBASE-1)
      IDIFD=MI(IMM1)-IBASE+IDD2
      IF(IYY1-(IYY1/4)*4.eq.0.and.IMM1.eq.2)IDIFD=IDIFD+1
      IDIFM=IMM2-IMM1-1+(IYY2-IYY1)*12
      endif
      xmax=float(IDIFM*10000+IDIFD*100+18)
c--------- axes X (dates are now offsets)
       xmin=0.0
       do 825 jim=1,nnn
       if(date(jim).lt.xmin.or.date(jim).gt.xmax)
     1 write(6,'('' Out of range : '',3f10.1)')date(jim),xmax,xmin
825    continue
c-------- Plot 2x16 radiance curves for each satid
c---- legend for whole page
      call psetc('SUBPAGE_FRAME','OFF')
      call psetc('TEXT_MODE','POSITIONAL')
      CALL PSETR('TEXT_BOX_X_POSITION',XOFFY)
      CALL PSETR('TEXT_BOX_Y_POSITION',PY-2.0)
      CALL PSETR('TEXT_BOX_X_LENGTH',PX-2.0*XOFFY)
      CALL PSETR('TEXT_BOX_Y_LENGTH',0.7)
      call psetc('TEXT_BORDER','OFF')
      CALL PSETI('TEXT_LINE_COUNT',1)
      if(ID(1).eq.206)then
      if (ibsel.eq.1) then
      CALL PSETC('TEXT_LINE_1',
     1'(>70N) MEASURED-FG RADIANCE (K) FOR NOAA-14 (clear/sea/qc)')
      else if(ibsel.eq.2) then
      CALL PSETC('TEXT_LINE_1',
     1'(20N-70N) MEASURED-FG RADIANCE (K) FOR NOAA-14 (clear/sea/qc)')
      else if(ibsel.eq.3) then
      CALL PSETC('TEXT_LINE_1',
     1'(20N-20S) MEASURED-FG RADIANCE (K) FOR NOAA-14 (clear/sea/qc)')
      else if(ibsel.eq.4) then
      CALL PSETC('TEXT_LINE_1',
     1'(20S-70S) MEASURED-FG RADIANCE (K) FOR NOAA-14 (clear/sea/qc)')
      else if(ibsel.eq.5) then
      CALL PSETC('TEXT_LINE_1',
     1'(70S-90S) MEASURED-FG RADIANCE (K) FOR NOAA-14 (clear/sea/qc)')
      else if(ibsel.eq.6) then
      CALL PSETC('TEXT_LINE_1',
     1'GLOBAL MEASURED-FG RADIANCE (K) FOR NOAA-14 (clear/sea/qc)')
      endif
         else if(ID(1).eq.202)then
      if (ibsel.eq.1) then
      CALL PSETC('TEXT_LINE_1',
     1'(>70N) MEASURED-FG RADIANCE (K) FOR NOAA-12 (clear/sea/qc)')
      else if(ibsel.eq.2) then
      CALL PSETC('TEXT_LINE_1',
     1'(20N-70N) MEASURED-FG RADIANCE (K) FOR NOAA-12 (clear/sea/qc)')
      else if(ibsel.eq.3) then
      CALL PSETC('TEXT_LINE_1',
     1'(20N-20S) MEASURED-FG RADIANCE (K) FOR NOAA-12 (clear/sea/qc)')
      else if(ibsel.eq.4) then
      CALL PSETC('TEXT_LINE_1',
     1'(20S-70S) MEASURED-FG RADIANCE (K) FOR NOAA-12 (clear/sea/qc)')
      else if(ibsel.eq.5) then
      CALL PSETC('TEXT_LINE_1',
     1'(70S-90S) MEASURED-FG RADIANCE (K) FOR NOAA-12 (clear/sea/qc)')
      else if(ibsel.eq.6) then
      CALL PSETC('TEXT_LINE_1',
     1'GLOBAL MEASURED-FG RADIANCE (K) FOR NOAA-12 (clear/sea/qc)')
      endif
      endif
      call psetc('TEXT_COLOUR','BLACK')
      call ptext
      CALL PSETR('TEXT_BOX_Y_LENGTH',.50)
      CALL PSETR('TEXT_BOX_Y_POSITION',PY-3.0)
      CALL PSETC('TEXT_LINE_1','---- UNCORRECTED')
      call psetc('TEXT_COLOUR','BLUE')
      call ptext
      CALL PSETR('TEXT_BOX_Y_LENGTH',.50)
      CALL PSETR('TEXT_BOX_Y_POSITION',PY-4.0)
      CALL PSETC('TEXT_LINE_1','---- CORRECTED
     * .... CORRECTED MEAN +/- ONE STD. DEV.')
      call psetc('TEXT_COLOUR','RED')
      call ptext
c-----------------------------------------
c-----------------------------------------
C      call psetc('SUBPAGE_FRAME','ON')
      call preset('TEXT_MODE')
        call pnew('SUBPAGE')
c-------
        nplot=0
        do 222 k=1,16
        nplot=nplot+1
       ymax=ysize(k)
       ymin=-ymax
c---------------------------------------------------------------
        do 111 jj=1,nnn
        j=indx(jj)
              z1(jj)=RAD(j,k)
              z2(jj)=CRAD(j,k)
              z3(jj)=CRAD(j,k)+CSDV(j,k)
              z4(jj)=CRAD(j,k)-CSDV(j,k)
        if(z1(jj).lt.ymin.or.z1(jj).gt.ymax)write(6,'('' OUT'')')
        if(z2(jj).lt.ymin.or.z2(jj).gt.ymax)write(6,'('' OUT'')')
        if(z3(jj).lt.ymin.or.z3(jj).gt.ymax)write(6,'('' OUT'')')
        if(z4(jj).lt.ymin.or.z4(jj).gt.ymax)write(6,'('' OUT'')')
111             continue
      call psetr('SUBPAGE_X_POSITION',xpos(nplot))
      call psetr('SUBPAGE_Y_POSITION',ypos(nplot))
       call psetc('AXIS_TICK_POSITIONING','DAYS')
c      call psetc('AXIS_TITLE','OFF')
       call psetr('AXIS_BASE_DATE',base)
       call psetc('AXIS_HOURS_LABEL','OFF')
       call psetc('AXIS_YEARS_LABEL','OFF')
c      call psetc('AXIS_DAYS_LABEL','ON')
       call psetc('AXIS_DAYS_LABEL','NUMBER')
       call psetc('AXIS_GRID','OFF')
       call psetc('AXIS_ORIENTATION','HORIZONTAL')
       call psetc('AXIS_POSITION','BOTTOM')
       call psetr('AXIS_MIN_VALUE',xmin)
       call psetr('AXIS_MAX_VALUE',xmax)
       call psetc('AXIS_TICK','ON')
       call psetr('AXIS_TICK_INTERVAL',1.0)
c---
       call psetc('AXIS_LINE','ON')
       call pseti('AXIS_LINE_THICKNESS',4)
       call pseti('AXIS_TICK_THICKNESS',4)
       call psetc('AXIS_TITLE','OFF')
c------
       call PAXIS
c--------- axes Y
       tick=1.0
       if(ymax.eq.1.0)tick=0.5
       call preset('AXIS_TICK_LABEL_HEIGHT')
c--------------------------------------------
       call psetc('AXIS_ORIENTATION','VERTICAL')
       call psetc('AXIS_POSITION','LEFT')
       call psetr('AXIS_MIN_VALUE',YMIN)
       call psetr('AXIS_MAX_VALUE',YMAX)
       call psetc('AXIS_TICK_POSITIONING','REGULAR')
       call psetc('AXIS_TICK','ON')
       call psetr('AXIS_TICK_INTERVAL',tick)
       call psetc('AXIS_TICK_LABEL_TYPE','NUMBER')
       call psetc('AXIS_TICK_LABEL_POSITION','ON_TICK')
       call psetI('AXIS_TICK_LABEL_FREQUENCY',1)
       call psetc('AXIS_TICK_LABEL_QUALITY','HIGH')
       call psetc('AXIS_MINOR_TICK','OFF')
       call pseti('AXIS_MINOR_TICK_COUNT',1)
c---- gridding lines
       call psetc('AXIS_GRID','ON')
       call psetc('AXIS_GRID_COLOUR','BLACK')
       call pseti('AXIS_GRID_THICKNESS',1)
       call psetc('AXIS_GRID_LINE_STYLE','DASH')
c---
       call psetc('AXIS_LINE','ON')
       call pseti('AXIS_LINE_THICKNESS',4)
       call pseti('AXIS_TICK_THICKNESS',4)
       call psetc('AXIS_TITLE','ON')
       call psetc('AXIS_TITLE_ORIENTATION','HORIZONTAL')
c      call psetr('AXIS_TITLE_HEIGHT',0.4)
       call psetc('AXIS_TITLE_QUALITY','HIGH')
       call psetc('AXIS_TITLE_TEXT',cstat(k))
c------
       call PAXIS
       call psetr('AXIS_TICK_INTERVAL',1.0)
c$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$
      CALL PSETC('TEXT_QUALITY','HIGH')
      CALL PSETC('TEXT_COLOUR','BLACK')
c--------- LEGEND
      CALL PSETC('LEGEND','OFF')
c$$$$$$ GRAPH $$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$$
        call psetc('GRAPH_TYPE','CURVE')
      call psetc('GRAPH_LINE','ON')
      call psetc('GRAPH_LINE_COLOUR','RED')
      call psetc('GRAPH_TYPE','CURVE')
c-------------------curve
      call psetc('GRAPH_CURVE_METHOD','STRAIGHT')
      call psetc('GRAPH_LINE_STYLE','SOLID')
      call pset1r('GRAPH_CURVE_X_VALUES',date,nnn)
      call pset1r('GRAPH_CURVE_Y_VALUES',Z2,nnn)
      call pseti('GRAPH_LINE_THICKNESS',4)
      call psetc('GRAPH_SYMBOL','OFF')
      call pgraph
      call pset1r('GRAPH_CURVE_X_VALUES',date,nnn)
      call pset1r('GRAPH_CURVE_Y_VALUES',Z1,nnn)
      call pseti('GRAPH_LINE_THICKNESS',4)
      call psetc('GRAPH_LINE_COLOUR','BLUE')
      call pgraph
c-------------------curve
      call psetc('GRAPH_CURVE_METHOD','STRAIGHT')
      call psetc('GRAPH_LINE_STYLE','DOT')
      call pset1r('GRAPH_CURVE_X_VALUES',date,nnn)
      call pset1r('GRAPH_CURVE_Y_VALUES',Z3,nnn)
      call pseti('GRAPH_LINE_THICKNESS',4)
      call psetc('GRAPH_LINE_COLOUR','RED')
      call psetc('GRAPH_SYMBOL','OFF')
      call pgraph
c-------------------curve
      call psetc('GRAPH_CURVE_METHOD','STRAIGHT')
      call psetc('GRAPH_LINE_STYLE','DOT')
      call pset1r('GRAPH_CURVE_X_VALUES',date,nnn)
      call pset1r('GRAPH_CURVE_Y_VALUES',Z4,nnn)
      call pseti('GRAPH_LINE_THICKNESS',4)
      call psetc('GRAPH_LINE_COLOUR','RED')
      call psetc('GRAPH_SYMBOL','OFF')
      call pgraph
c---- Zero line
      z1(1)=0.0
      z1(2)=0.0
      z2(1)=xmin
      z2(2)=xmax
      call pset1r('GRAPH_CURVE_X_VALUES',Z2,2)
      call pset1r('GRAPH_CURVE_Y_VALUES',Z1,2)
      call pseti('GRAPH_LINE_THICKNESS',4)
      call psetc('GRAPH_LINE_COLOUR','BLACK')
      call pgraph
      call psetc('SUBPAGE_FRAME','ON')
      call pnew('SUBPAGE')
222   continue
      call pnew('PAGE')
c------

      call pclose
      stop
      END
