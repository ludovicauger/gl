program aeolus_auxmet_update_hdrflag
  !  #[ Description:
  ! to update aeolus_hdrflag, field omit_from_EE
  !
  ! Method
  ! see: Aeolus L2BP software documentation (subroutine version)
  
  ! Current Code Owner: ECMWF/Aeolus L2BP Project
  
  !  Written by:  Anne Fouilloux/David Tan
  !  Created:     31-Dec-2008
  
  !  Modifications:
  !     31-Dec-2008 Fouilloux Original "offline" code.
  !     28-Jan-2009 Tan       Renames for "online" IFS use
  !  #]
  !  #[ Modules used
  use odb_module
  !  #]
  !  #[ Variables
  implicit none
  
  integer                              :: DELTA, FALLBACK_DELTA
  real(8), dimension(:,:), allocatable :: data
  integer                              :: myproc, nproc
  integer                              :: iretcode, npools, ihandle, ios, ierr
  integer                              :: j, nrows, ncols, ipoolno, nvalid
  integer                              :: omit_from_ee, time, date, time_gap, date_gap
  character(len=15)                    :: YYYYMMDDTHHMMSS
  character(len=1)                     :: T
  
  character(len=20)                    :: chdbname
  character(len=64)                    :: chviewname
! not used
!  character(len=8)                     :: cstatid
  logical                              :: write_result
  character(len=255)                   :: result_file, list_time  
  character(len=255)                   :: st, ft
  integer                              :: start_date, end_date, start_time, end_time
  !  #]
  !  #[ Program code
  NAMELIST/LISTE/        list_time, result_file, st, ft, DELTA, FALLBACK_DELTA ! starting time and finishing time

  open( unit=1,               &
       file="namelist.in",    &
       form="formatted",      &
       access="sequential",   &
       status="old",          &
       action="read",         &
       position="rewind",     &
       iostat=ios )
  if (ios .ne. 0) goto 999
  
  read ( unit=1, nml=LISTE )
  close(unit=1)

  if (verify(st,  " T0123456789" ) == 0 ) then
     YYYYMMDDTHHMMSS = adjustl(st)
     read(YYYYMMDDTHHMMSS,FMT='(i8,a,i6)', iostat=ios ) start_date, T, start_time
  end if
   if (verify(ft,  " T0123456789" ) == 0 ) then
     YYYYMMDDTHHMMSS = adjustl(ft)
     read(YYYYMMDDTHHMMSS,FMT='(i8,a,i6)', iostat=ios ) end_date, T, end_time
  end if


  time_gap = 0
  open( unit=1,                     &
       file=list_time,              &
       form="formatted",            &
       access="sequential",         &
       status="old",                &
       action="read",               &
       position="rewind",           &
       iostat=ios )
  IF ( ios /= 0 )  time_gap = -1 ! no file to fill gap


  if (time_gap /= -1) then
! Read first time to fill gap
     read(unit=1,fmt=*, iostat=ios) YYYYMMDDTHHMMSS
     IF ( ios /= 0 ) then
        time_gap = -1          ! no data in the file

     else if (verify(YYYYMMDDTHHMMSS,  " T0123456789" ) == 0 ) then
        read(YYYYMMDDTHHMMSS,FMT='(i8, a, i6)', iostat=ios ) date_gap, T, time_gap
     end if
  end if

  if (time_gap /= -1) then
     iretcode = ODB_init(myproc=myproc,nproc=nproc)
     ! should this kind of checks be added to all ODB calls?
     if (iretcode .ne. 0) then
        print *,"problem in call to ODB_init()"
        stop 1
     end if

     npools = 0
     chdbname = 'ECMA'
     ihandle = ODB_open(chdbname, 'UNKNOWN', npools)
  
     chviewname='aeolus_auxmet_update_hdrflag'
     
     !-- once per run
     
     print*, 'After ODB-open***************************'
     iretcode = ODB_addview(ihandle, chviewname)
     
     print*, 'After ODB-addview***************************'
     !-- (possibly) multiple times per run 
     !-- All pools : set poolno = -1
     !-- A particular pool only f.ex. poolno = 2
     
     ipoolno = -1
     iretcode = ODB_select(ihandle, chviewname, nrows, ncols, poolno=ipoolno)
     print*, 'After ODB-select***************************'
     allocate(data(nrows, 0:ncols), stat=ierr)
     if (ierr /= 0) then
        print*, 'Error when allocating data array'
        STOP
     end if
    

     iretcode = ODB_get(ihandle, chviewname, data, nrows, ncols, poolno=ipoolno)
     
     print*, 'After ODB-GET***************************'
     j=1
     nvalid = 0 ! no valid row for now
! loop over data to decide whether we will write or not the corresponding row (update write_result array)
     data_loop: do while (j<=nrows) 
        write_result = .false.                     ! Do not write anything by default
        omit_from_ee = int(data(j,4))
        date = int(data(j,1))
        time = int(data(j,2))
        if (omit_from_ee == 0) then
           if (date >= start_date .and. time >= start_time .and. date <= end_date .and. time <= end_time) then
              write_result = .true.
              nvalid = nvalid + 1
           end if
        else if (time == time_gap .and. date == date_gap) then
           write_result = .true.
           nvalid = nvalid + 1
        else if (time_gap < time .or. date_gap < date) then ! it is now time to read the next one...
           ! Read next time for the gap
           read(unit=1,fmt=*, iostat=ios) YYYYMMDDTHHMMSS
           IF ( ios /= 0 ) then
              time_gap = -1          ! no more data in the file
           else if (verify(YYYYMMDDTHHMMSS,  " T0123456789" ) == 0 ) then
              read(YYYYMMDDTHHMMSS,FMT='(i8, a, i6)', iostat=ios ) date_gap, T, time_gap
           end if
        end if
     
        if (.not. write_result) then          
           ! update aeolus_hdrflag
           data(j,4) = data(j,4) + 4 ;  ! set aeolus_hdrflag.omit_from_ee to 1
        
        end if
        j = j+1
     enddo data_loop

print*, nvalid,nrows

     iretcode = ODB_put(ihandle, chviewname, data, nrows, ncols, poolno=ipoolno)
     iretcode = ODB_cancel(ihandle, chviewname, poolno=ipoolno)
     deallocate(data)
     
     iretcode = ODB_close(ihandle,save=.TRUE.)
     iretcode = ODB_end()
  end if
  close(unit=1)

  !  #]
  !  #[ Error handlers
  goto 111
  
999 print *,"could not open file: namelist.in"
  ! some prints to prevent "set but never used" warnings for some compilers
  print *,"result_file = "//trim(result_file)
  print *,"DELTA = ",DELTA
  print *,"FALLBACK_DELTA = ",FALLBACK_DELTA
  print *,"T = ",T

111 continue
  !  #]
end program aeolus_auxmet_update_hdrflag
   
