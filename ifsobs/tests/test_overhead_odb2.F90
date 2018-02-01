program main
#ifdef ODB_API_SUPPORT
 ! Calculates the overhead runtime cost of using ifsobs rather than odb_api directly to run SQL SELECTs.
 !
 ! Method:
 !     Run n queries in a row using raw odb_api function calls.
 !     Repeat using ifsobs interface.
 !     Calculate the difference in runtime.
 !
 ! Note:
 !     This overhead calculation is still a little subjective.
 !     ifsobs always retrieves all the information required to encapsulate the view (column names, types, full bit-field info etc).
 !     Using odb_api you might not always chose to retrieve all of this information if you don't intend to use it.
 !     This test provides timings of typical odb_api usage, which is not always directly equivalent to that done inside ifsobs.
 !     Here, the "raw odb_api" tests actually do less than the ifsobs equivalent:
 !             -it does not request column names (as you probably know these from the SQL your source code anyway), or column types, bitfields etc
 !             -also, it does not copy the data to a 2d-array, instead just iterating through the data row by row (as was intended by odb_api).
 !
 ! Peter Lean   June 2016.

 use, intrinsic :: iso_c_binding
 use odb_c_binding

 use dbase_view_mod
 use dbase_factory_mod
 use mpl_module
 use ll_mod

 implicit none

 integer(kind=jpin)                 :: rc
 character(len=strlen)              :: infile
 type(dbase_factory)                :: db_factory
 class(dbase), pointer              :: in_dbase => null()
 type(dbase_view)                   :: view
 integer(kind=jpin)                 :: npools,nrows,ncols
 integer(kind=jpin)                 :: i,j
 integer(kind=jpin)                 :: nloops
 character(len=strlen)              :: myview
 integer(kind=jpin)                 :: clock_rate,start_time,end_time
 real(kind=jprl)                    :: time1,time2
 real(kind=jprl), allocatable       :: one_row(:)
 type(ll)                           :: where_conds
 character(kind=C_CHAR, len=64)     :: config = C_NULL_CHAR
 character(kind=C_CHAR, len=4096)   :: c_sql
 integer(kind=C_INT)                :: cerr, newdataset
 type(C_PTR)                        :: h, odb_it

 ! Parse command line arguments
 call parse_user_arguments(infile,nloops)

 myview = 'robody'

 !----------------RAW ODB_API---------------------

! h = odb_select_new(config, cerr)

 c_sql = 'SELECT entryno, varno, datum_anflag, datum_event1@body, datum_status@body, an_depar, fg_depar, &
    & hires@update_1, lores@update_1, qc_a, qc_l, qc_pge,  obsvalue, final_obs_error,   fg_error, &
    & vertco_reference_1,   varbc_ix,   biascorr  FROM "'//trim(infile)//'" WHERE &
    & timeslot@index=10 AND kset=2107;'//achar(0)
 write(0,*) trim(c_sql)

 ! Start timer
 call system_clock(count_rate=clock_rate)
 call system_clock(count=start_time)

 call odb_start()

 do j = 1,nloops
   nrows    = odb_count(trim(infile)//achar(0))
   h = odb_select_new(config, cerr)
   odb_it   = odb_select_iterator_new(h, c_sql, cerr)
   cerr     = odb_select_get_no_of_columns(odb_it, ncols)

   allocate(one_row(0:ncols-1))
   i=1
   ! Fill the data array
   do
      one_row(:) = ODB_MDI
      cerr = odb_select_get_next_row(odb_it, ncols,  one_row, newdataset)
      if ( cerr /= 0) exit
   enddo
   cerr = odb_select_iterator_delete(odb_it)
   cerr = odb_select_delete(h)
   deallocate(one_row)
 enddo

 call system_clock(count=end_time)
 time1 = real(end_time-start_time,jprl)/real(clock_rate,jprl)
 write(0,*) 'Raw odb_api processing complete : ',nloops, ' queries completed in ',time1,' seconds == ',(time1/real(nloops,jprl))*1000.,' milliseconds per query.'

! cerr = odb_select_delete(h)

 !--------------- IFSOBS----------------------
 ! Use a factory to create different flavours of database objects; type depends on user input
 call db_factory%init("odb2")
 in_dbase => db_factory%create_dbase(1,1)
 
 ! Open the input and output databases
 rc = in_dbase%open(infile,"r",npools=npools)

 ! Loop over pools local to this MPI task
 myview = 'robody'
 call where_conds%append('$kset', 2107._jprl)
 call where_conds%append('$tslot', 10._jprl)

 ! Start timer
 call system_clock(count_rate=clock_rate)
 call system_clock(count=start_time)

 do i = 1, nloops
   ! Extract all the data from one pool of the input database into a view object
   rc = in_dbase%select(myview,view,poolno=1, params_ll=where_conds)

   call view%destroy()
 enddo

 ! Stop timer
 call system_clock(count=end_time)
 time2 = real(end_time-start_time,jprl)/real(clock_rate,jprl)

 ! Close both databases
 rc = in_dbase%close()

 call where_conds%destroy()

 write(0,*) 'ifsobs  processing complete : ',nloops, ' queries completed in ',time2,' seconds == ',(time2/real(nloops,jprl))*1000.,' milliseconds per query.'
 write(0,*) 'ifsobs overhead on odb2 : ', time2-time1,' seconds after ',nloops,' queries , ',((time2/time1)-1.0)*100.,'%'

 ! Tidy up
 call in_dbase%destroy()
 call db_factory%final()

contains

 subroutine parse_user_arguments(infile,nloops)
    implicit none
    character(len=strlen),intent(out)       :: infile
    integer(kind=jpin), intent(out)         :: nloops
    character(len=strlen)                   :: nloops_str
    character(len=strlen)                   :: arg
    integer(kind=jpin)                      :: i,nargs

    nargs = command_argument_count()
    if(nargs /= 4)then
        write(0,*) 'Usage : test_overhead_odb2 -i <input_dbase>  -n <number of iterations>'
        call mpl_abort()
    endif

    npools = 1 ! Default value (overridden if supplied by user)

    do i=1,nargs
        call get_command_argument((i*2)-1, arg)
        select case(trim(arg))
            case("-i")
                call get_command_argument((i*2),infile)
            case("-n")
                call get_command_argument((i*2),nloops_str)
                read(nloops_str,'(i6)') nloops
        end select
    enddo

    write(0,*) 'Input file: ',trim(infile)

 end subroutine parse_user_arguments

#endif
end program main
