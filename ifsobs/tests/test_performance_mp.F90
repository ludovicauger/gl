program main
 ! OpenMP parallel performance test
 use dbase_view_mod
 use dbase_factory_mod
 use mpl_module
 use ll_mod

 implicit none

 integer(kind=jpin)                :: rc
 character(len=strlen)             :: infile
 character(len=strlen)             :: informat
 type(dbase_factory)               :: db_factory
 class(dbase), pointer             :: in_dbase => null()
 integer(kind=jpin)                :: npools,poolid
 integer(kind=jpin)                :: i
 integer(kind=jpin)                :: nloops
 character(len=strlen)             :: myview
 integer(kind=jpin)                :: clock_rate,start_time,end_time
 real(kind=jprl)                   :: time
 type(ll)                          :: where_conds

 ! Parse command line arguments
 call parse_user_arguments(infile,informat,nloops)

 ! Use a factory to create different flavours of database objects; type depends on user input
 call db_factory%init(informat)
 in_dbase => db_factory%create_dbase(1,1)
 
 ! Open the input and output databases
 rc = in_dbase%open(infile,"r",npools=npools)

 ! Loop over pools local to this MPI task
 npools = 1
 poolid = 1
 myview = 'robody'
 call where_conds%append('$kset', 2107._jprl)
 call where_conds%append('$tslot', 10._jprl)

 ! Start timer
 call system_clock(count_rate=clock_rate)
 call system_clock(count=start_time)

 !$OMP PARALLEL DO
 do i = 1, nloops
   call run_the_sqls(in_dbase,where_conds)
 enddo
 !$OMP END PARALLEL DO

 ! Stop timer
 call system_clock(count=end_time)
 time = real(end_time-start_time,jprl)/real(clock_rate,jprl)

 ! Close both databases
 rc = in_dbase%close()

 call where_conds%destroy()

 write(0,*) 'Processing complete : ',nloops, ' queries completed in ',time,' seconds == ',(time/real(nloops,jprl))*1000.,' milliseconds per query.'

 ! Tidy up
 call in_dbase%destroy()
 call db_factory%final()

contains

 subroutine run_the_sqls(in_dbase, where_conds)
    implicit none
    class(dbase), intent(inout)        :: in_dbase
    type(ll), intent(in)               :: where_conds
    type(dbase_view)                   :: view

    ! OpenMP parallelization in IFS is such that the view is lways local to the thread.
    ! This test is representative of that parallelization strategy.

    ! Extract all the data from one pool of the input database into a view object
    rc = in_dbase%select(myview,view,poolno=poolid, params_ll=where_conds)
    call view%destroy()

 end subroutine run_the_sqls


 subroutine parse_user_arguments(infile,informat,nloops)
    implicit none
    character(len=strlen),intent(out)       :: infile
    character(len=strlen),intent(out)       :: informat
    integer(kind=jpin), intent(out)         :: nloops
    character(len=strlen)                   :: nloops_str
    character(len=strlen)                   :: arg
    integer(kind=jpin)                      :: i,nargs

    nargs = command_argument_count()
    if(nargs /= 6)then
        write(0,*) 'Usage : test_performance -i <input_dbase> -f odb1|odb2 -n <number of iterations>'
        call mpl_abort()
    endif

    npools = 1 ! Default value (overridden if supplied by user)

    do i=1,nargs
        call get_command_argument((i*2)-1, arg)
        select case(trim(arg))
            case("-i")
                call get_command_argument((i*2),infile)
            case("-f")
                call get_command_argument((i*2),informat)
            case("-n")
                call get_command_argument((i*2),nloops_str)
                read(nloops_str,'(i6)') nloops
        end select
    enddo

    write(0,*) 'Input file: ',trim(infile)

    select case(trim(informat))
        case("odb1","ODB1")
            write(0,*) 'Input format: odb1 - picking up path to ODB from ODB_SRCPATH_',trim(infile), ' , ODB_SRCPATH_',trim(infile),' and IOASSIGN environment variables.'
        case("odb2","ODB2")
            write(0,*) 'Input format: odb2'
        case default
            write(0,*) 'Error : format ',trim(informat),' is not supported.'
            call mpl_abort()
    end select

 end subroutine parse_user_arguments

end program main
