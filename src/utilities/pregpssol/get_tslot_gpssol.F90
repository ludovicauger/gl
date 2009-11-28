SUBROUTINE GET_TSLOT_GPSSOL(kmodel,tim0,nmax,n,hhmmss,tslot, &
  timediff,tslot_cent)
  USE parkind1, ONLY:JPRB,JPIM
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! History:
  !  Mar2006  Paul Poli, METEO FRANCE    Original code
  !  Jul2006  Paul Poli, METEO FRANCE    Added output timediff
  !  Nov2007  Paul Poli, METEO FRANCE    Allow for 3-hour windows
  !                      Change timeslot rules in accordance with 4DVAR rules
  !  Nov2009  F. Guillaume, METEO FRANCE check the memory allocations status
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  implicit none

  ! I/O variables
  integer(KIND=JPIM), intent(in)   :: kmodel,tim0,nmax,n
  integer(KIND=JPIM), dimension(nmax), intent(in)  :: hhmmss
  integer(KIND=JPIM), dimension(nmax), intent(out) :: tslot,timediff
  integer(KIND=JPIM), dimension(7),    intent(out) :: tslot_cent

  ! local variables
  integer(KIND=JPIM), dimension(8) :: tslots_00,tslots_06,tslots_12,tslots_18,&
                                      tslots_03,tslots_09,tslots_15,tslots_21,&
                                      tslots
  integer(KIND=JPIM) :: iretalloc
  integer(KIND=JPIM) :: i,j,obstime,centraltime
  integer(KIND=JPIM) :: iscreening_windows,iwindow,jwindow
  integer(KIND=JPIM) :: obstime_hh,obstime_mm !,obstime_ss
  integer(KIND=JPIM) :: centraltime_hh,centraltime_mm !,centraltime_ss
  integer(KIND=JPIM), allocatable :: iscreening_window_bounds(:)
  integer(KIND=JPIM), allocatable :: iscreening_window_centraltime(:)

  ! determines time window boundaries, given the model type
  IF (kmodel == 2_JPIM) THEN ! 3-hour AROME
     iscreening_windows=8
     allocate(iscreening_window_bounds(9),iscreening_window_centraltime(8),STAT=iretalloc)
     IF (iretalloc /= 0) THEN
        PRINT *, "** ERROR : cannot allocate memory for iscreening_window_bounds and iscreening_window_centraltime"
        STOP 1
     ENDIF
     iscreening_window_bounds(1:9)=     (/223000,013000,043000,073000,103000,133000,163000,193000,223000/)
     iscreening_window_centraltime(1:8)=(/000000,030000,060000,090000,120000,150000,180000,210000/)
     tslots_00=(/2230,2245,2315,2345,2415,2445,2515,2530/)
     tslots_03=(/0130,0145,0215,0245,0315,0345,0415,0430/)
     tslots_06=(/0430,0445,0515,0545,0615,0645,0715,0730/)
     tslots_09=(/0730,0745,0815,0845,0915,0945,1015,1030/)
     tslots_12=(/1030,1045,1115,1145,1215,1245,1315,1330/)
     tslots_15=(/1330,1345,1415,1445,1515,1545,1615,1630/)
     tslots_18=(/1630,1645,1715,1745,1815,1845,1915,1930/)
     tslots_21=(/1930,1945,2015,2045,2115,2145,2215,2230/)
     if (tim0 == 0) tslots=100*tslots_00
     if (tim0 == 3) tslots=100*tslots_03
     if (tim0 == 6) tslots=100*tslots_06
     if (tim0 == 9) tslots=100*tslots_09
     if (tim0 ==12) tslots=100*tslots_12
     if (tim0 ==15) tslots=100*tslots_15
     if (tim0 ==18) tslots=100*tslots_18
     if (tim0 ==21) tslots=100*tslots_21
     if (tim0 == 0) tslot_cent=(/2238,2300,2330,0000,0030,0100,0122/)
     if (tim0 == 3) tslot_cent=(/0138,0200,0230,0300,0330,0400,0422/)
     if (tim0 == 6) tslot_cent=(/0438,0500,0530,0600,0630,0700,0722/)
     if (tim0 == 9) tslot_cent=(/0738,0800,0830,0900,0930,1000,1022/)
     if (tim0 ==12) tslot_cent=(/1038,1100,1130,1200,1230,1300,1322/)
     if (tim0 ==15) tslot_cent=(/1338,1400,1430,1500,1530,1600,1622/)
     if (tim0 ==18) tslot_cent=(/1638,1700,1730,1800,1830,1900,1922/)
     if (tim0 ==21) tslot_cent=(/1938,2000,2030,2100,2130,2200,2222/)
  ELSE ! 6-hour ARPEGE or 6-hour ALADIN
     iscreening_windows=4
     allocate(iscreening_window_bounds(5),iscreening_window_centraltime(4),STAT=iretalloc)
     IF (iretalloc /= 0) THEN
       PRINT *, "** ERROR : cannot allocate memory for iscreening_window_bounds and iscreening_window_centraltime"
       STOP 1
     ENDIF
     iscreening_window_bounds(1:5)=     (/210000,030000,090000,150000,210000/)
     iscreening_window_centraltime(1:4)=(/000000,060000,120000,180000/)
     tslots_00=(/2100,2130,2230,2330,2430,2530,2630,2700/)
     tslots_06=(/0300,0330,0430,0530,0630,0730,0830,0900/)
     tslots_12=(/0900,0930,1030,1130,1230,1330,1430,1500/)
     tslots_18=(/1500,1530,1630,1730,1830,1930,2030,2100/)
     if (tim0 == 0) tslots=100*tslots_00
     if (tim0 == 6) tslots=100*tslots_06
     if (tim0 ==12) tslots=100*tslots_12
     if (tim0 ==18) tslots=100*tslots_18
     if (tim0 == 0) tslot_cent=(/2115,2200,2300,0,100,200,245/)
     if (tim0 == 6) tslot_cent=(/ 315, 400, 500,600,700,800,845/)
     if (tim0 ==12) tslot_cent=(/ 915,1000,1100,1200,1300,1400,1445/)
     if (tim0 ==18) tslot_cent=(/1515,1600,1700,1800,1900,2000,2045/)
  ENDIF
 
  tslot_cent=tslot_cent*100

  !print *,'get_tslots_gpssol: tslots=',tslots

  tslot(1:n)=-1
  timediff(1:n)=-1

  obsloop: DO i=1,n

     ! determines the time window
     jwindow=-1
     IF (hhmmss(i) >= iscreening_window_bounds(1) .or. &
       & hhmmss(i) <  iscreening_window_bounds(2)) THEN
        jwindow=1
     ELSE
        DO iwindow=2,iscreening_windows
           IF (hhmmss(i) >= iscreening_window_bounds(iwindow) .and. &
             & hhmmss(i) <  iscreening_window_bounds(iwindow+1)) THEN
              jwindow=iwindow
           ENDIF
        ENDDO
     ENDIF
     IF (jwindow == -1) THEN
        print *,'ERROR!!! could not find time difference for obs ', hhmmss(i)
        STOP
     ENDIF

     ! determines the difference with the assimilation window central time
     IF (jwindow == 1) THEN
        obstime=hhmmss(i)+240000_JPIM
        centraltime=iscreening_window_centraltime(jwindow)+240000_JPIM
     ELSE
        obstime=hhmmss(i)
        centraltime=iscreening_window_centraltime(jwindow)
     ENDIF
     obstime_hh=INT(obstime/10000_JPIM,JPIM)
     obstime_mm=INT((obstime-obstime_hh*10000_JPIM)/100_JPIM,JPIM)
     centraltime_hh=INT(centraltime/10000_JPIM,JPIM)
     centraltime_mm=INT((centraltime-centraltime_hh*10000_JPIM)/100_JPIM,JPIM)
     timediff(i)=abs((obstime_hh*60_JPIM+obstime_mm)-(centraltime_hh*60_JPIM+centraltime_mm))

     ! determines timeslot (only relevant for 4DVAR)
     IF (tim0 == 0 .and. hhmmss(i) < 30000) THEN
        obstime=hhmmss(i)+240000_JPIM
     ELSE
        obstime=hhmmss(i)
     ENDIF
     timloop: DO j=1,7
       IF (obstime >= tslots(j) .and. obstime < tslots(j+1)) tslot(i)=j
     ENDDO timloop

  ENDDO obsloop
  !print *,'get_tslots_gpssol: tslot=',tslot(1:n)
  
END SUBROUTINE GET_TSLOT_GPSSOL
