program main
#ifdef ODB_API_SUPPORT
  use dbase_view_mod
  use odb2_dbase_mod 
  use ifsobs_abort_mod

  implicit none
  type(odb2_dbase)                :: in_dbase
  type(dbase_view)                :: myview
  type(dbase_view)                :: outview
  type(dbase_view)                :: view_copy
  type(dbase_view), allocatable   :: viewarr(:)
  integer(kind=jpin)              :: rc
  logical                         :: llfail
  character(len=strlen)           :: filename
  integer(kind=jpin)              :: i_row
  integer(kind=jpin)              :: i_report
  integer(kind=jpin), parameter   :: expected_nrows = 5258    ! in gpsro_sample.odb
  integer(kind=jpin), parameter   :: expected_nreports = 490  ! in gpsro_sample.odb
  integer(kind=jpin), parameter   :: expected_max_chans = 11  ! in gpsro_sample.odb
  real(kind=jprl)                 :: coldata(expected_nrows)
  real(kind=jprl)                 :: coldata_2d(expected_nreports,expected_max_chans)
  real(kind=jprl)                 :: reportdata(expected_max_chans)
  integer(kind=jpin)              :: i_obsvals
  integer(kind=jpin)              :: old_ncols,old_nrows
  integer(kind=jpin)              :: i
  integer(kind=jpin)              :: idx
  real(kind=jprl), allocatable    :: zbuf(:)

  write(0,*) 'Starting : Unit tests for dbase_view'

  ! Open your test data
  in_dbase%procid = 1
  in_dbase%nproc  = 1

  filename = "gpsro_sample.odb"
  rc = in_dbase%open(trim(filename),"r",npools=1)
  rc = in_dbase%export(myview)

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !
  ! 1. Test nrows, ncols, %data dimensions are consistent
  !
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  llfail = .false.
  if (myview%nrows /= expected_nrows)                                                             llfail = .true.
  if((myview%nrows > 0).and.(myview%ncols > 0).and.(.not.allocated(myview%data)))                 llfail = .true.
  if (myview%nrows /= size(myview%data,dim=1))                                                    llfail = .true.
  if((size(myview%data,dim=2) /= myview%ncols).and.(size(myview%data,dim=2) /= myview%ncols + 1)) llfail = .true.

  if(llfail)then
    write(0,*) 'Test FAIL: dbase_view meta-data is not consistent with the %data array'
    write(0,*) '   Expected nrows : ',expected_nrows
    write(0,*) '   view%nrows : ',myview%nrows
    write(0,*) '   view%ncols : ',myview%ncols
    write(0,*) '   Dimensions view%data : ',size(myview%data,dim=1),size(myview%data,dim=2)
    call ifsobs_abort()
  else
    write(0,*) '      PASSED: dbase_view meta-data is consistent with the data dimensions.'
  endif


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !
  ! 2. Test report-related indices
  !
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  llfail = .false.

  call myview%setup_report_indices()

  if(myview%nreports /= expected_nreports)           llfail = .true.
  if(.not.allocated(myview%report_number))           llfail = .true.
  if(.not.allocated(myview%datum_number_in_report))  llfail = .true.
  if(.not.allocated(myview%report_start_row))        llfail = .true.
  if(.not.allocated(myview%report_end_row))          llfail = .true.

  if(llfail)then
    write(0,*) 'Test FAIL: dbase_view % report index related arrays not allocated as expected'
    call ifsobs_abort()
  endif

  if(maxval(myview%report_number) /= expected_nreports)then
    write(0,*) 'Test FAIL: dbase_view % Unexpected maximum value in report_index()'
    call ifsobs_abort()
  endif

  ! Check consistency of report_number and report_start_row
  do i_report=1,myview%nreports
    i_row = myview%report_start_row(i_report)  ! Which row does the data for the i'th report start
    if(myview%report_number(i_row) /= i_report)then
       write(0,*) 'Test FAIL: dbase_view : Inconsistent data stored in %report_index(:) and %body_index(:)'
       write(0,*) '  i_report = ',i_report
       write(0,*) '  i_row    = ',i_row
       write(0,*) '  view%report_number(i_row) = ',myview%report_number(i_row)
       call ifsobs_abort()
    endif
  enddo

  ! Check consistency of report_start_row and report_end_row
  if(maxval(myview%report_start_row) > myview%nrows)       llfail = .true.
  if(maxval(myview%report_end_row)   > myview%nrows)       llfail = .true.
  if(minval(myview%report_start_row) < 1)                  llfail = .true.
  if(minval(myview%report_end_row)   < 1)                  llfail = .true.
  if(any(myview%report_start_row > myview%report_end_row)) llfail = .true.
  if(llfail)then
     write(0,*) "Test FAIL: dbase_view : inconsistent data in view%report_start_row(:) and %report_end_row(:)"
     write(0,*) "  min,max report_start_row : ",minval(myview%report_start_row), maxval(myview%report_start_row)
     write(0,*) "  min,max report_end_row   : ",minval(myview%report_end_row), maxval(myview%report_end_row)
     write(0,*) "  view%nrows               : ",myview%nrows
     write(0,*) " any(report_start_row > report_end_row) : ",any(myview%report_start_row > myview%report_end_row)
     call ifsobs_abort()
  endif

  ! Check consistency of report_start_row and report_end_row
  do i_report=1,myview%nreports
    if(.not.all(myview%report_number(myview%report_start_row(i_report):myview%report_end_row(i_report)) &
             == myview%report_number(myview%report_start_row(i_report)))) llfail = .true.

    if(i_report < myview%nreports)then
       if(myview%report_number(myview%report_end_row(i_report)) == myview%report_number(myview%report_end_row(i_report+1))) llfail = .true.
    endif

    if(llfail)then
        write(0,*) "Test FAIL: dbase_view : Inconsistent data in report_number,report_start_row and report_end_row"
        write(0,*) "   view%nreports : ",myview%nreports
        write(0,*) "   i_report : ",i_report
        write(0,*) "   report_numbers : ",myview%report_number(myview%report_start_row(i_report):myview%report_end_row(i_report))
        write(0,*) "   report_start_row(i_report) : ",myview%report_start_row(i_report)
        write(0,*) "   report_end_row(i_report)   : ",myview%report_end_row(i_report)
        call ifsobs_abort()
    endif
  enddo

  ! Check consistency of max_datum_per_report and %datum_index
  if (maxval(myview%datum_number_in_report) /= myview%max_datum_per_report)then
     write(0,*) "Test FAIL: dbase_view : Inconsistent data stored in view%max_datum_per_report and view%datum_index"
     write(0,*) "      ",myview%max_datum_per_report,maxval(myview%datum_number_in_report)
     call ifsobs_abort()
  endif

  ! Check consistenct of report_start_row and datum_number_per_report
  do i_report=1,myview%nreports
     i_row = myview%report_start_row(i_report)
     if(myview%datum_number_in_report(i_row) /= 1)then
        write(0,*) "Test FAIL: dbase_view : Inconsistent data in view%report_index(:) and view%datum_number_in_report(:)"
        write(0,*) "     Expected datum_row == 1 at first row of each report (as indicated by view%report_number(i_report)"
        write(0,*) "     Report : ",i_report
        write(0,*) "     View row : ",i_row
        write(0,*) "     myview%datum_number_in_report(i_row) : ",myview%datum_number_in_report(i_row)
        call ifsobs_abort()
     endif
  enddo

  write(0,*) "      PASSED: dbase_view % setup_report_indices() producing consistent output."


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !
  ! 3. Test %cat()
  !
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! Create an array of views that you want to concatenate together (row-wise)
  allocate(viewarr(3))
  viewarr(1) = myview
  viewarr(2) = myview
  viewarr(3) = myview

  call outview%cat(viewarr)

  if(outview%nrows /= (myview%nrows * 3))then
     write(0,*) "Test FAIL : dbase_view % cat not working correctly."
     write(0,*) "Expected nrows : ",myview%nrows *3
     write(0,*) "Acutal nrows   : ",outview%nrows
     call ifsobs_abort()
  endif

  if(outview%ncols /= myview%ncols)then
     write(0,*) "Test FAIL : dbase_view % cat not working correctly."
     write(0,*) "Expected ncols : ",myview%ncols
     write(0,*) "Acutal ncols   : ",outview%ncols
     call ifsobs_abort()
  endif

  if(any(outview%data(myview%nrows+1,:) /= myview%data(1,:)))then
     write(0,*) "Test FAIL : dbase_view % cat not working correctly."
     write(0,*) "Data does not appear to have been copied across correctly."
     write(0,*) "Output view : ",outview%data(myview%nrows+1,:)
     write(0,*) "Input view  : ",myview%data(1,:)
     call ifsobs_abort()
  endif

  call outview%setup_report_indices()

  if(outview%nreports /= (myview%nreports * 3))then
     write(0,*) "Test FAIL : dbase_view % cat not working correctly."
     write(0,*) "Unexpected number of reports in output view."
     write(0,*) "Expected nreports : ",myview%nreports*3
     write(0,*) "Actual nreports   : ",outview%nreports
     call ifsobs_abort()
  endif

  write(0,*) "      PASSED: dbase_view % cat() working as expected."

  deallocate(viewarr)
  call outview%destroy()

  ! Test edge case with single report view
  view_copy = myview

  ! Artificially force single report
  idx = view_copy%get_column_index("seqno@hdr")
  view_copy%data(:,idx) = 1.0_jprl
 
  allocate(viewarr(3))
  viewarr(1) = view_copy
  viewarr(2) = view_copy
  viewarr(3) = view_copy
  call outview%cat(viewarr)
  call outview%setup_report_indices()

  if(outview%nreports /= 3)then
     write(0,*) "Test FAIL : dbase_view % cat is not working correctly with single report views."
     write(0,*) "Expected nreports : 3"
     write(0,*) "Actual nreports   : ",outview%nreports
     call ifsobs_abort()
  endif

  call outview%destroy()
  call view_copy%destroy()
  deallocate(viewarr)
  


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !
  ! 4. Test %get_values()
  !
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  ! Testing in 1d mode
  call myview%get_values("seqno@hdr",coldata)

  ! Use odb_api SQL engine as an independent way of comparing values from the requested column
  rc = in_dbase%select_data('select avg(seqno) from "'//trim(filename)//'";',outview)
  if((outview%ncols /= 1).and.(outview%nrows /= 1))then
     write(0,*) "Test FAIL: Something unexpected has happened when using odb_api SQL engine to calculate statistics of a column."
     write(0,*) "           Expected ncols = 1, but actually have : ",outview%ncols
     write(0,*) "           Expected nrows = 1, but actually have : ",outview%nrows
     call outview%print_summary()
     call ifsobs_abort()
  endif

  if(abs(outview%data(1,1) - (sum(coldata)/size(coldata)))>0.0001)then
     write(0,*) "Test FAIL: dbase_view%get_values() did not retrieve the correct data when passed one-dimensional array"
     write(0,*) "   avg(seqno) from odb_api SQL engine: ",outview%data(1,1)
     write(0,*) "   avg(seqno) calculated from output from %get_value() : ", sum(coldata)/size(coldata)
     call ifsobs_abort()
  endif

  write(0,*) "      PASSED: dbase_view % get_values() working as expected when passed 1d array."

  call myview%get_values("seqno@hdr",reportdata,report=2)  ! Get data from the 2nd report only
  if(all(reportdata(:) /= reportdata(1))) llfail = .true.
  if(all(reportdata(:) /= 169300.0_jprl)) llfail = .true.
  
  if(llfail)then
     write(0,*) "Test FAIL: dbase_view%get_values(,report=i) did not retrieve the data for that report correctly"
     write(0,*) " reportdata(:) : ",reportdata(:)
     write(0,*) " Expected seqno@hdr = 169300"
     call ifsobs_abort()
  endif

  write(0,*) "      PASSED: dbase_view % get_values(,report=i) correctly retrieved the data for the requested report."


  ! Testing in 2d mode
  call myview%get_values("seqno@hdr",coldata_2d)

  ! Should be reshaped by seqno, and so the following relationships should be true
  if(any(coldata_2d(1,:) /= coldata_2d(1,1))) llfail = .true.
  if(any(coldata_2d(:,1) /= coldata_2d(:,2))) llfail = .true.
  
  if(llfail)then
     write(0,*) "Test FAIL: dbase_view%get_values() did not retrieve or reshape the data correctly when passed a two-dimensional array"
     write(0,*) "  any(coldata_2d(1,:) /= coldata_2d(1,1)) : ",any(coldata_2d(1,:) /= coldata_2d(1,1))
     write(0,*) "  any(coldata_2d(:,1) /= coldata_2d(:,2)) : ",any(coldata_2d(:,1) /= coldata_2d(:,2))
     call ifsobs_abort()
  endif
  write(0,*) "      PASSED: dbase_view % get_values() working as expected when passed 2d array."


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !
  ! 5. Test %set_values()
  !
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  ! Testing in 1d mode
  coldata(:) = 999.0_jprl
  call myview%set_values("obsvalue@body",coldata)
  i_obsvals = myview%get_column_index("obsvalue@body")
  
  if(.not.all(myview%data(:,i_obsvals) == coldata(:)))then
     write(0,*) "Test FAIL: dbase_view%set_values() did not modify the data values as expected"
     write(0,*) "   myview%data(1:10,i_obsvals) : ", myview%data(1:10,i_obsvals)
     write(0,*) "   coldata(1:10)               : ",coldata(1:10)
     call ifsobs_abort()
  endif

  write(0,*) "      PASSED: dbase_view % set_values() working as expected when passed 1d array."

  ! Test modifying data for one report only
  call myview%get_values("seqno@hdr",reportdata,report=2)  ! Get data from the 2nd report only
  reportdata(:) = -999.0_jprl
  call myview%set_values("seqno@hdr",reportdata,report=2)  ! Get data from the 2nd report only
  reportdata(:) = 0.0_jprl
  call myview%get_values("seqno@hdr",reportdata,report=2)  ! Get data from the 2nd report only
  if(.not.all(reportdata(:) == -999.0_jprl))then
     write(0,*) "Test FAIL: dbase_view%set_values() did not modify the data values for the requested report as expected"
     write(0,*) "   reportdata(:) : ", reportdata(:)
     call ifsobs_abort()
  endif

  write(0,*) "      PASSED: dbase_view % set_values(,report=i) correctly updated column data for the requested report."

  ! Testing in 2d mode
  call myview%get_values("seqno@hdr",coldata_2d)
  coldata_2d(:,:) = -999.0_jprl

  call myview%set_values("seqno@hdr",coldata_2d)
  coldata(:) = 0.0
  call myview%get_values("seqno@hdr",coldata)

  if(.not.all(coldata(:) == -999.0_jprl))then
     write(0,*) "Test FAIL: dbase_view%set_values() did not modify the data values correctly when passed a 2d array"
     write(0,*) "   coldata(1:10) : ",coldata(1:10)
     write(0,*) "   Expected : -999.0"
     call ifsobs_abort()
  endif
  write(0,*) "      PASSED: dbase_view % set_values() working as expected when passed 2d array."

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! 6. Test %merge
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  old_ncols = myview%ncols
  old_nrows = myview%nrows
  view_copy = myview  

  call view_copy%merge(myview)

  if(view_copy%nrows /= old_nrows)     llfail = .true.
  if(view_copy%ncols /= (old_ncols*2)) llfail = .true.
  do i=1,old_ncols
    if(view_copy%columns(i)%name /= view_copy%columns(i+old_ncols)%name)           llfail = .true.
    if(view_copy%columns(i)%data_type /= view_copy%columns(i+old_ncols)%data_type) llfail = .true.
    if(.not.(all(view_copy%data(:,i) == view_copy%data(:,i+old_ncols))))           llfail = .true.

    if(llfail)then
       write(0,*) "Test FAIL: dbase_view%merge() did not return the expected result"
       write(0,*) "     Original ncols : ",old_ncols
       write(0,*) "     Merged ncols   : ",view_copy%ncols
       write(0,*) "     Original nrows : ",old_nrows
       write(0,*) "     Merged nrows   : ",view_copy%nrows
       write(0,*) "   Problem found in column : ",trim(view_copy%columns(i)%name)
       call ifsobs_abort()
    endif

  enddo
  write(0,*) "      PASSED: dbase_view % merge() working as expected - original ncols : ",old_ncols, " -> ",view_copy%ncols

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! 7. Test %serialize() and %deserialize()
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  call outview%destroy()

  zbuf = myview%serialize()
  rc = outview%deserialize(zbuf)

  if(.not.(outview == myview)) llfail = .true.
  if(llfail)then
     write(0,*) "Test FAIL: dbase_view%serialize() and dbase_view%deserialize did not return the same view"
     write(0,*) " Input view: before %serialize()"
     call myview%print_summary()
     write(0,*) " Output view: after %deserialize()"
     call outview%print_summary()
     call ifsobs_abort()
  endif

  write(0,*) "      PASSED: dbase_view % serialize() and %deserialize() working as expected"

  deallocate(zbuf)
  call outview%destroy()

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  ! 8. Test %copy_column_meta_from()
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  call outview%copy_column_meta_from(myview)

  if(outview%ncols /= myview%ncols) llfail = .true.
  do i=1,myview%ncols
    if(outview%columns(i)%name /= myview%columns(i)%name) llfail =.true.
    if(outview%columns(i)%data_type /= myview%columns(i)%data_type) llfail = .true.
    if(.not.(outview%columns(i)%bitfield_meta == myview%columns(i)%bitfield_meta)) llfail = .true.

    if(llfail)then
       write(0,*) "Test FAIL : dbase_view % copy_column_meta_from() not working correctly."
       write(0,*) "Difference in column : ",trim(myview%columns(i)%name)
       call ifsobs_abort()
    endif
  enddo

  if(llfail)then
     write(0,*) "Test FAIL : dbase_view % copy_column_meta_from() not working correctly."
     write(0,*) "Input view summary:"
     call myview%print_summary()
     write(0,*) "Output view summary:"
     call outview%print_summary()
     call ifsobs_abort()
  endif

  write(0,*) "      PASSED: dbase_view % copy_column_meta_from() working as expected."
  call outview%destroy()


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !
  ! -. TODO: tests for following
  ! % get_column_index
  ! % get_column_ptr
  ! % subset
  ! % create_subview_for_table
  ! % find_common_column_idx
  ! % copy_common_columns_from
  ! % trim_mdi
  ! % trim_links
  ! % fill_mdi
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !
  ! 9. Test destructor
  !
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  call myview%destroy()

  llfail = .false.

  if(allocated(myview%data))                     llfail = .true.
  if(allocated(myview%columns))                  llfail = .true.
  if(allocated(myview%tables))                   llfail = .true.
  if(allocated(myview%report_number))            llfail = .true.
  if(allocated(myview%datum_number_in_report))   llfail = .true.
  if(allocated(myview%report_start_row))         llfail = .true.
  if(allocated(myview%report_end_row))           llfail = .true.
  if((myview%nrows /= 0).or.(myview%ncols /= 0)) llfail = .true.
  
  if(llfail)then
     write(0,*) "Test FAIL: dbase_view % destroy() didn't work as expected."
     call ifsobs_abort()
  else
     write(0,*) "      PASSED: dbase_view % destroy successful"
  endif

  ! Tidy up
  call in_dbase%destroy()
  call myview%destroy()
  call outview%destroy()

  write(0,*) 'COMPLETE: All dbase_view unit tests completed successfully.'

#endif
end program main
