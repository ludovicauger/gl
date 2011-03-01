program aeolus_auxmet_flag_gaps
  !  #[ Description:

  ! to identify gaps in actual aeolus L1B locations and 
  !    flag predicted locations accordingly
  ! Method
  ! see: Aeolus L2BP software documentation (subroutine version)
  
  ! Current Code Owner: ECMWF/Aeolus L2BP Project
  
  !  Written by:  Anne Fouilloux/David Tan
  !  Created:     31-Dec-2008
  
  !  Modifications:
  !     31-Dec-2008 Fouilloux     Original "offline" code.
  !     28-Jan-2009 Tan           Rename program for "online" IFS use
  !     29-Jan-2009 Fouilloux/Tan ODB_Open(readonly), preamble lines in result_file
  !     04-Feb-2009 Fouilloux/Tan Fix treatment when no real locations.
  !     11-Feb-2009 Fouilloux/Tan Introduce DELTA_START, DELTA_END.
  !     11-Feb-2009 Tan           Convert radians to degrees for lat and lon
  !     15-Jun-2009 J. de Kloe    init aeolus_hdrflag to prevent warnings from g95/gfortran compilation
  
  !  #]
  !  #[ modules used
  use odb_module
  !  #]
  !  #[ variables
  implicit none

  real(8), parameter                           :: rad2deg_factor = 57.29577951308D0

  integer                                      :: DELTA, FALLBACK_DELTA
  integer                                      :: DELTA_START, DELTA_END
  integer                                      :: year,month, day, hour, minute, second
! not used
!  integer                                      :: year1,month1, day1, hour1, minute1, second1
!  integer                                      :: year2, month2, day2, hour2, minute2, second2
  integer                                      :: gap_sec
  integer                                      :: year_st, month_st, day_st, hour_st, minute_st, second_st
  integer                                      :: year_ft, month_ft, day_ft, hour_ft, minute_ft, second_ft
  character(len=255)                           :: st, ft

  character(len=255)                           :: result_file, list_time
  real(8), dimension(:,:), allocatable         :: data
  real(8)                                      :: zlat,zlon
  real(8)                                      :: zlat_auxmet,zlon_auxmet
  integer                                      :: myproc, nproc
  integer                                      :: iretcode, npools, ihandle, ios, ierr
  integer                                      :: j, nrows, ncols, ipoolno, nvalid
  integer                                      :: aeolus_hdrflag, time, date, time_gap, date_gap

! not used
!  integer, dimension(:), allocatable           :: date_aeolus, time_aeolus
!  integer, dimension(:), allocatable           :: date_offnadir, time_offnadir
!  integer, dimension(:), allocatable           :: date_nadir, time_nadir
  integer                                      :: start_window, end_window, start_obs, end_obs

  character(len=1)                             :: T='T'

  character(len=20)                            :: chdbname
  character(len=64)                            :: chviewname
!  character(len=8)                             :: cstatid ! not used
  logical, dimension(:), allocatable           :: write_result
! currently not used
!  logical                                      :: first, gap
  !  #]
  !  #[ program code
  NAMELIST/LISTE/        list_time, result_file, st, ft, DELTA, FALLBACK_DELTA ! starting time and finishing time
  external secdiff

  open( unit=1,               &
       file="namelist.in",    &
       form="formatted",      &
       access="sequential",   &
       status="old",          &
       action="read",         &
       position="rewind",     &
       iostat=ios )

  read ( unit=1, nml=LISTE )
  close(unit=1)

  DELTA_START = DELTA ! Not FALLBACK_DELTA
  DELTA_END   = DELTA ! Not FALLBACK_DELTA

  ! init to prevent warnings from g95/gfortran compilation
  aeolus_hdrflag = 0

  call split_date_and_time(st, year_st, month_st, day_st, hour_st,minute_st,second_st, ios)
  IF ( ios /= 0 ) STOP
  print*, st
  call split_date_and_time(ft, year_ft, month_ft, day_ft, hour_ft,minute_ft,second_ft, ios)
  IF ( ios /= 0 ) STOP
  print*, ft

  iretcode = ODB_init(myproc=myproc,nproc=nproc)
  ! should this kind of checks be added to all ODB calls?
  if (iretcode .ne. 0) then
     print *,"problem in call to ODB_init()"
     stop 1
  end if

  npools = 0
  chdbname = 'ECMA'
  ihandle = ODB_open(chdbname, 'READONLY', npools)
  
  chviewname='odb2ee_aeolus_auxmet'
  
  !-- once per run
  
  iretcode = ODB_addview(ihandle, chviewname)
  
  !-- (possibly) multiple times per run 
  !-- All pools : set poolno = -1
  !-- A particular pool only f.ex. poolno = 2
  
  ipoolno = -1
  iretcode = ODB_select(ihandle, chviewname, nrows, ncols, poolno=ipoolno)
  allocate(data(nrows, 0:ncols), stat=ierr)
  if (ierr /= 0) then
     print*, 'Error when allocating data array'
     STOP
  end if
  allocate(write_result(nrows), stat=ierr)
  if (ierr /= 0) then
     print*, 'Error when allocating write_result array'
     STOP
  end if
  
  iretcode = ODB_get(ihandle, chviewname, data, nrows, ncols, poolno=ipoolno)
     

! Find the first point inside the time window
  j = 1
  do while (j<=nrows) 
     date = int(data(j,21))
     time = int(data(j,22))
     
     year = date / 10000
     month = (date - year * 10000) / 100
     day = date - year * 10000 - month * 100
     
     hour = time / 10000
     minute = (time - hour * 10000) / 100
     second =  time - hour * 10000 - minute * 100
!*AF     print*, date, year, month, day
!*AF     print*, time, hour, minute, second
     gap_sec = -1
     call secdiff(year, month, day, hour, minute, second,                   &
                  year_st, month_st, day_st, hour_st, minute_st, second_st, &
                  gap_sec, ios)
!*AF print*, j, gap_sec
     if (gap_sec >= 0) exit
     
     write_result(j) = .false.        ! Do not write data outside time window
     j = j+1
  end do
  start_window = j

! Find the first "true" observation in the time window
  do while (j<=nrows) 
     aeolus_hdrflag = int(data(j,28))     
     if (aeolus_hdrflag == 0) exit
     j = j+1
  end do
  start_obs = j

! Find the last point inside the time window
  j = nrows
  do while (j>=1)
     
     date = int(data(j,21))
     time = int(data(j,22))
     
     year = date / 10000
     month = (date - year * 10000) / 100
     day = date - year * 10000 - month * 100
     
     hour = time / 10000
     minute = (time - hour * 10000) / 100
     second =  time - hour * 10000 - minute * 100
!*AF     print*, date, year, month, day
!*AF     print*, time, hour, minute, second
     call secdiff(year_ft, month_ft, day_ft, hour_ft, minute_ft, second_ft,  &
                  year, month, day, hour, minute, second,                    &
                  gap_sec, ios)

     if (gap_sec >= 0) exit
     
     write_result(j) = .false.           ! Do not write data outside time window
     j = j-1
  end do
  end_window = j

! Find the first "true" observation in the time window
  do while (j>=1) 
     aeolus_hdrflag = int(data(j,28))     
     if (aeolus_hdrflag == 0) exit
     j = j-1
  end do
  end_obs = j

  print*, "START_WINDOW = ", start_window, "START_OBS = ", start_obs, "ENDS_OBS = ", end_obs, "END_WINDOW" , end_window

  if (j <=0) then
    gap_sec = -1 ! No real observation found
  else
    ! compute gap between last observation and the end time window
    date = int(data(end_obs,21))
    time = int(data(end_obs,22))
    year = date / 10000
    month = (date - year * 10000) / 100
    day = date - year * 10000 - month * 100

    hour = time / 10000
    minute = (time - hour * 10000) / 100
    second =  time - hour * 10000 - minute * 100
    !*AF print*, date, year, month, day
    !*AF print*, time, hour, minute, second
    gap_sec = -1
    call secdiff(year_ft, month_ft, day_ft, hour_ft, minute_ft, second_ft,      &
         year, month, day, hour, minute, second,                                &
         gap_sec, ios)
  endif
 
  nvalid = 0 ! no valid row for now

  if (gap_sec < 0) then
! No products have been found in the given time window. This is the worst case where not even a single 
! valid geolocation observation has been found.
! In this case the time stamps are generated in order to cover the entire specified time window, 
! but using a different DELTA. 
! It uses FALLBACK_DELTA constant
     j = start_window
     aeolus_hdrflag = int(data(start_window,28))
     do while ( j <= end_window )
        write_result(j) = .false.                       ! Do not write anything by default
        date = int(data(j,21))
        time = int(data(j,22))
     
        if (aeolus_hdrflag == int(data(j,28))) then

           year = date / 10000
           month = (date - year*10000) / 100
           day = date - year*10000 - month*100
   
           hour = time / 10000
           minute = (time - hour * 10000) / 100
           second =  time - hour*10000 - minute*100
!*AF           print*, date, year, month, day
!*AF           print*, time, hour, minute, second
           call secdiff(year,month,day,hour,minute,second,year_st,month_st,day_st, hour_st,minute_st,second_st, gap_sec, ios)
           if (gap_sec >= FALLBACK_DELTA .and. gap_sec /= 0) then
              year_st = year
              month_st = month
              day_st = day
              hour_st = hour
              minute_st = minute
              second_st = second
              time_gap = time
              date_gap = date        
           end if
        end if
        if (time == time_gap .and. date == date_gap) then
           nvalid = nvalid + 1
           write_result(j) = .true.            
        end if
        j = j+1
     end do
  else
! compute gap between st and start_obs
     date = int(data(start_obs,21))
     time = int(data(start_obs,22))
     
     year = date / 10000
     month = (date - year * 10000) / 100
     day = date - year * 10000 - month * 100
     
     hour = time / 10000
     minute = (time - hour * 10000) / 100
     second =  time - hour * 10000 - minute * 100
!*AF     print*, date, year, month, day
!*AF     print*, time, hour, minute, second
     gap_sec = -1
     call secdiff(year, month, day, hour, minute, second,      &
          year_st, month_st, day_st, hour_st, minute_st, second_st,                                &
          gap_sec, ios)
     if (gap_sec > DELTA_START) then
        ! Gap from missing products at the beginning of given time window. In this case the time series will be generated 
        ! starting from the first valid observation timestamp and going backwards to the start of the time window
        j = start_obs 
        write_result(j) = .true.
        nvalid = nvalid + 1
        year_st = year
        month_st = month
        day_st = day
        hour_st = hour
        minute_st = minute
        second_st = second
        do while (j >= start_window)
           aeolus_hdrflag = int(data(j,28))
           if (aeolus_hdrflag /= 0 ) exit
           j = j-1
        end do
        time_gap = -1
        date_gap = -1
        do while (j >= start_window)
           write_result(j) = .false.                       ! Do not write anything by default
           date = int(data(j,21))
           time = int(data(j,22))
           
           if (aeolus_hdrflag == int(data(j,28))) then
              
              year = date / 10000
              month = (date - year*10000) / 100
              day = date - year*10000 - month*100
              
              hour = time / 10000
              minute = (time - hour * 10000) / 100
              second =  time - hour*10000 - minute*100
 !*AF             print*, date, year, month, day
 !*AF             print*, time, hour, minute, second
              call secdiff(year_st,month_st,day_st,hour_st,minute_st,second_st,year,month,day, hour,minute,second, gap_sec, ios)
              if (gap_sec >= DELTA_START .and. gap_sec /= 0) then              
                 year_st = year
                 month_st = month
                 day_st = day
                 hour_st = hour
                 minute_st = minute
                 second_st = second
                 time_gap = time
                 date_gap = date        
              end if
           end if
           if (time == time_gap .and. date == date_gap) then
              nvalid = nvalid + 1
              write_result(j) = .true.            
           end if
           j = j-1
        end do
     end if
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
     ! Fill gap over aeolus data
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
     j = start_obs 
     do while (j <= end_obs)
        aeolus_hdrflag = int(data(j,28))     
        if (aeolus_hdrflag /= 0) exit
        j = j+1
     end do
     time_gap = -1
     date_gap = -1
     j = start_obs 
     !gap = .false.
     do while (j <= end_obs)
        write_result(j) = .false.                     ! Do not write anything by default
    
        date = int(data(j,21))
        time = int(data(j,22))
        if (int(data(j,28)) == 0) then  
!*AF Does not seem to be possible? To check with David
!*AF           if (gap == .true. .and. gap_sec > DELTA) then
!*AF              ! We need to check that the last calculated time stamp coincide 
!*AF              ! with the upper end of the gap interval
!*AF              print*,"We need to check that the last calculated time stamp coincide"
!*AF           end if

! JK: the correct syntax is:
!           if ( (gap .eqv. .true.) .and. (gap_sec .gt. DELTA) ) then


           ! write all aeolus data from bufr ("real" observation)
           write_result(j) = .true.
           nvalid = nvalid + 1
           year_st = date / 10000
           month_st = (date - year_st * 10000) / 100
           day_st = date - year_st * 10000 - month_st * 100
           
           hour_st = time / 10000
           minute_st = (time - hour_st * 10000) / 100
           second_st =  time - hour_st * 10000 - minute_st * 100
           time_gap = -1
           date_gap = -1
           !gap = .false.
        else
           if (aeolus_hdrflag == int(data(j,28))) then
              
              year = date / 10000
              month = (date - year*10000) / 100
              day = date - year*10000 - month*100
              
              hour = time / 10000
              minute = (time - hour * 10000) / 100
              second =  time - hour * 10000 - minute * 100
!*AF              write(6,fmt='(i2,i2,i2)') hour_st, minute_st, second_st
!*AF              write(6,fmt='(i2,i2,i2)') hour, minute, second
 
              call secdiff(year,month,day,hour,minute,second,year_st,month_st,day_st, hour_st,minute_st,second_st, gap_sec, ios)
              if (gap_sec >= DELTA .and. gap_sec /= 0) then              
                 year_st = year
                 month_st = month
                 day_st = day
                 hour_st = hour
                 minute_st = minute
                 second_st = second
                 time_gap = time
                 date_gap = date   
                 !gap = .true.
              end if
           end if
           if (time == time_gap .and. date == date_gap) then
              nvalid = nvalid + 1
              write_result(j) = .true.            
           end if
        end if
        j = j+1
     end do
     ! Check if we need to fill gap between end_obs and ft
     ! Gap from missing products at the end of given time window. 
     ! In this case the time series will be generated starting from the last valid observation timestamp and going upwards to the end of the time window.
     date = int(data(end_obs,21))
     time = int(data(end_obs,22))
     write_result(end_obs) = .true.    
     nvalid = nvalid + 1
     year_st = date / 10000
     month_st = (date - year_st * 10000) / 100
     day_st = date - year_st * 10000 - month_st * 100
     
     hour_st = time / 10000
     minute_st = (time - hour_st * 10000) / 100
     second_st =  time - hour_st * 10000 - minute_st * 100
     j = end_obs+1
     do while (j <= end_window)
           write_result(j) = .false.                       ! Do not write anything by default
           date = int(data(j,21))
           time = int(data(j,22))
           
           if (aeolus_hdrflag == int(data(j,28))) then
              
              year = date / 10000
              month = (date - year*10000) / 100
              day = date - year*10000 - month*100
              
              hour = time / 10000
              minute = (time - hour * 10000) / 100
              second =  time - hour * 10000 - minute * 100
!*AF              write(6,fmt='(i2,i2,i2)') hour_st, minute_st, second_st
!*AF              write(6,fmt='(i2,i2,i2)') hour, minute, second
              call secdiff(year, month, day, hour, minute, second,                   &
                           year_st, month_st, day_st, hour_st, minute_st, second_st, &
                           gap_sec, ios)
              if (gap_sec >= DELTA_END .and. gap_sec /=0) then              
                 year_st = year
                 month_st = month
                 day_st = day
                 hour_st = hour
                 minute_st = minute
                 second_st = second
                 time_gap = time
                 date_gap = date        
              end if
           end if
           if (time == time_gap .and. date == date_gap) then
              nvalid = nvalid + 1
              write_result(j) = .true.            
           end if
        j = j+1
     end do
  end if

  open( unit=2,                     &
       file=result_file,            &
       form="formatted",            &
       access="sequential",         &
       status="unknown",            &
       action="write",              &
       position="rewind",           &
       iostat=ios )
  IF ( ios /= 0 ) STOP  

  open( unit=3,               &
       file=list_time,        &
       form="formatted",      &
       access="sequential",   &
       status="unknown",      &
       action="write",        &
       position="rewind",     &
       iostat=ios )
  IF ( ios /= 0 ) STOP

  ! write valid data 
  write(2,*) ': ', ncols, ' 1 ', nvalid
  write(2,*) ' dummy2'
  write(2,*) ' dummy3'
  write(2,*) ' dummy4'
  write(2,*) ' dummy5'
  write(2,*) ' dummy6'
  time_gap = -1
  date_gap = -1
  do j=1,nrows
     if (write_result(j)) then
        date = int(data(j,21))
        time = int(data(j,22))
        zlat=data(j,2)                                 ! Leave in radians for now
        zlon=data(j,3)                                 ! Leave in radians for now
        zlat=zlat*rad2deg_factor
        zlon=zlon*rad2deg_factor
        zlat_auxmet=data(j,4)                          ! Already in degrees in ODB
        zlon_auxmet=data(j,5)                          ! Already in degrees in ODB
        if (int(data(j,28)) /= 0 .and. (date /= date_gap .or. time /= time_gap)) then
           date_gap = date
           time_gap = time
           write(unit=3,fmt='(i8,a,i6.6)') date_gap,T,time_gap
        end if
        write(2,'(4X,I10,2F22.13,2F22.6,I22,4F22.13,8F22.8,I16,I13,I9,I7,I9,I7,3F22.8,1X,B32,7X,I6)') & 
             &    int(data(j,1)),zlat,zlon,zlat_auxmet,zlon_auxmet,int(data(j,6)), &
             &    data(j,7),data(j,8),data(j,9),data(j,10),&
             &    data(j,11),data(j,12),data(j,13),data(j,14),&
             &    data(j,15),data(j,16),data(j,17),data(j,18),&
             &    int(data(j,19)),int(data(j,20)),&
             &    int(data(j,21)),int(data(j,22)),&
             &    int(data(j,23)),int(data(j,24)),&
             &    data(j,25),data(j,26),data(j,27),&
             &     int(data(j,28)),int(data(j,29))
!*AF Does not work. Cannot write merged ODB database?
!*AF     else
!*AF        ! update aeolus_hdrflag i.e. int(data(j,28))
!*AF        data(j,28) = data(j,28) + 4 ;  ! set aeolus_hdrflag.omit_from_ee to 1
     end if
  end do
  
  deallocate(data)
  
  close(unit=2)
  close(unit=3)
!*AF  print*, '******************* AVANT ODB-put*********'
!*AF  iretcode = ODB_put(ihandle, chviewname, data, nrows, ncols, poolno=ipoolno)
!*AF  print*, '******************* APRES ODB-put*********'
  iretcode = ODB_cancel(ihandle, chviewname, poolno=ipoolno)
!*AF  iretcode = ODB_close(ihandle,save=.TRUE.)
  iretcode = ODB_close(ihandle,save=.FALSE.)
  iretcode = ODB_end()
  !  #]
contains
!**********************************************************
   subroutine split_date_and_time(char, year, month, day, hour, minute, second, ios)
!**********************************************************
     !  #[
     character(len=*), intent(in) :: char
     integer, intent(out)         :: year, month, day, hour, minute, second, ios
     
     character(len=15)            :: YYYYMMDDTHHMMSS
     character(len=1)             :: T
     
     if (verify(char," T0123456789") == 0 ) then
        YYYYMMDDTHHMMSS = adjustl(char)
        read(YYYYMMDDTHHMMSS,FMT='(i4, i2, i2,a1,i2,i2,i2)', iostat=ios ) year, month, day, T, hour,minute,second
     else
        print *,"error in split_date_and_time:"
        print *,"char = ",trim(char)
        ! this prevents "set but never used warnigns"
        T='T'
        print *,"T=",T
     end if
   end subroutine split_date_and_time
     !  #]
end program aeolus_auxmet_flag_gaps

   
