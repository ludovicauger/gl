program main
 ! Calculates the overhead runtime cost of using ifsobs rather than ODB directly to run SQL SELECTs.
 !
 ! Method:
 !     Run n queries in a row using raw ODB function calls.
 !     Repeat using ifsobs interface.
 !     Calculate the difference in runtime.
 !
 ! Note:
 !     This overhead calculation is still a little subjective.
 !     ifsobs always retrieves all the information required to encapsulate the view (column names, types, full bit-field info etc).
 !     Using ODB you might not always chose to retrieve all of this information if you don't intend to use it.
 !     This test provides timings of typical ODB usage, which is not always directly equivalent to that done inside ifsobs.
 !     Here the assumption is made that, at a minimum, the column names will be required so that you know which column is which.
 !     And so, in this test the "raw ODB" tests actually do less than the ifsobs equivalent (which also request column types and bitfield info).
 !     
 ! Peter Lean   June 2016.

 use odb_module
 use dbase_view_mod
 use dbase_factory_mod
 use mpl_module
 use ll_mod

 implicit none

 integer(kind=jpin)                 :: rc, h
 character(len=strlen)              :: infile
 type(dbase_factory)                :: db_factory
 class(dbase), pointer              :: in_dbase => null()
 type(dbase_view)                   :: view
 integer(kind=jpin)                 :: npools,nrows,ncols
 integer(kind=jpin)                 :: i
 integer(kind=jpin)                 :: nloops
 character(len=strlen)              :: myview
 integer(kind=jpin)                 :: clock_rate,start_time,end_time
 real(kind=jprl)                    :: time1,time2
 real(kind=jprl), allocatable       :: data(:,:)
 character(len=strlen), allocatable :: colnames(:)
 type(ll)                           :: where_conds

 ! Parse command line arguments
 call parse_user_arguments(infile,nloops)

 myview = 'robody'

 !----------------RAW ODB---------------------

 h  = ODB_open(infile,"READONLY",npools)

 ! Start timer
 call system_clock(count_rate=clock_rate)
 call system_clock(count=start_time)

 rc = ODB_addview(h,myview)
 rc = ODB_setval(h,'$kset',2107._jprl, trim(myview))
 rc = ODB_setval(h,'$tslot',10._jprl, trim(myview))

 ncols = ODB_getnames(h, trim(myview), 'colname')
 allocate(colnames(1:ncols))
 ncols = ODB_getnames(h, trim(myview), 'colname', outnames=colnames)

 do i = 1,nloops
        rc = ODB_select(h, trim(myview), nrows, ncols, poolno=1)
        allocate(data(nrows, 0:ncols))
        rc = ODB_get(h, trim(myview), data(:,0:ncols), nrows=nrows, ncols=ncols, poolno=1)
        deallocate(data)
 enddo

 ! Stop timer
 call system_clock(count=end_time)
 time1 = real(end_time-start_time,jprl)/real(clock_rate,jprl)
 write(0,*) 'Raw ODB processing complete : ',nloops, ' queries completed in ',time1,' seconds == ',(time1/real(nloops,jprl))*1000.,' milliseconds per query.'

 rc = ODB_close(h)

 deallocate(colnames)

 !--------------- IFSOBS----------------------
 ! Use a factory to create different flavours of database objects; type depends on user input
 call db_factory%init("odb1")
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
 write(0,*) 'ifsobs overhead on odb1 : ', time2-time1,' seconds after ',nloops,' queries , ',((time2/time1)-1.0)*100.,'%'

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
        write(0,*) 'Usage : test_overhead_odb1 -i <input_dbase> -n <number of iterations>'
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

end program main
