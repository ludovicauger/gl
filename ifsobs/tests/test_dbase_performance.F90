program main
#ifdef ODB_API_SUPPORT
 ! Performance test for dbase:
 !   Create some dummy data into a view
 !   Import the view into the dbase
 !   Close the dbase
 !   Open the dbase again
 !   Export the data into a view

 use dbase_view_mod
 use odb2_dbase_mod
 use dbase_factory_mod
 use ll_mod
 use ifsobs_abort_mod

 implicit none

 integer(kind=jpin)                :: rc
 character(len=strlen)             :: dbname
 character(len=strlen)             :: dbformat
 type(dbase_factory)               :: db_factory
 class(dbase), pointer             :: mydbase => null()
 type(dbase_view)                  :: view
 type(dbase_view)                  :: out_view
 integer(kind=jpin)                :: clock_rate,start_time,split_time,end_time
 real(kind=jprl)                   :: time
 real(kind=jprl)                   :: total_dbase_time

 total_dbase_time = 0.0_jprl

 ! Parse command line arguments
 call parse_user_arguments(dbname,dbformat)

 ! Use a factory to create different flavours of database objects; type depends on user input
 call db_factory%init(dbformat)
 mydbase => db_factory%create_dbase(1,1)

 ! Start timer
 call system_clock(count_rate=clock_rate)
 call system_clock(count=start_time)
 
 ! Open the dbase
 rc = mydbase%open(dbname,"n",npools=1)

 ! Split timer
 call system_clock(count=end_time)
 time = real(end_time-start_time,jprl)/real(clock_rate,jprl)
 write(0,*) "  %open   : ",time, "seconds"
 total_dbase_time = total_dbase_time + time

 ! Create some dummy data in a dbase_view
 call load_sample_data(view)

 ! Start timer
 call system_clock(count=split_time)

 ! Import the dbase_view
 rc = mydbase%import(view,poolno=1)

 ! Split timer
 call system_clock(count=end_time)
 time = real(end_time-split_time,jprl)/real(clock_rate,jprl)
 split_time = end_time
 write(0,*) "  %import : ",time, "seconds"
 total_dbase_time = total_dbase_time + time

 ! Close the database
 rc = mydbase%close(save=.true.)

 ! Split timer
 call system_clock(count=end_time)
 time = real(end_time-split_time,jprl)/real(clock_rate,jprl)
 split_time = end_time
 write(0,*) "  %close  : ",time, "seconds"
 total_dbase_time = total_dbase_time + time

 call mydbase%destroy()

 ! Re-open the database
 rc = mydbase%open(dbname,"r")

 ! Split timer
 call system_clock(count=end_time)
 time = real(end_time-split_time,jprl)/real(clock_rate,jprl)
 split_time = end_time
 write(0,*) "  %open   : ",time, "seconds"
 total_dbase_time = total_dbase_time + time

 ! Export the data into a new dbase_view
 rc = mydbase%export(out_view,poolno=1)

 ! Split timer
 call system_clock(count=end_time)
 time = real(end_time-split_time,jprl)/real(clock_rate,jprl)
 split_time = end_time
 write(0,*) "  %export : ",time, "seconds"
 total_dbase_time = total_dbase_time + time

 ! Stop timer
 time = real(end_time-start_time,jprl)/real(clock_rate,jprl)
 write(0,*) "Total time spent in ",trim(dbformat),"_dbase : ",total_dbase_time, " seconds"

 rc = mydbase%close()

 ! Tidy up
 call mydbase%destroy()
 call db_factory%final()
 call view%destroy()
 call out_view%destroy()

contains

 subroutine parse_user_arguments(outfile,informat)
    implicit none
    character(len=strlen),intent(out)       :: outfile
    character(len=strlen),intent(out)       :: informat
    character(len=strlen)                   :: arg
    integer(kind=jpin)                      :: i,nargs

    nargs = command_argument_count()
    if(nargs /= 4)then
        write(0,*) 'Usage : test_dbase_performance -o <input_dbase> -f odb1|odb2'
        call mpl_abort()
    endif

    do i=1,nargs
        call get_command_argument((i*2)-1, arg)
        select case(trim(arg))
            case("-o")
                call get_command_argument((i*2),outfile)
            case("-f")
                call get_command_argument((i*2),informat)
        end select
    enddo

    write(0,*) 'Output file: ',trim(outfile)
    write(0,*) 'Format : ',trim(informat)

 end subroutine parse_user_arguments

 subroutine load_sample_data(view)
    type(dbase_view), intent(out)   :: view
    type(odb2_dbase)                :: db
    integer(kind=jpin)              :: rc

    db%procid=1
    db%nproc=1

    rc = db%open("gpsro_sample.odb","r")
    rc = db%export(view)
    rc = db%close(save=.false.)

 end subroutine load_sample_data

 subroutine setup_dummy_view(dummy_view)
    ! TODO: NOT USED ANY MORE HERE, BUT MAY BE USEFUL SOMEWHERE
    type(dbase_view), intent(out)   :: dummy_view
    integer(kind=jpin), parameter   :: nbody_per_hdr = 10
    integer(kind=jpin), parameter   :: nhdr = 1000
    integer(kind=jpin), parameter   :: ncols = 50
    integer(kind=jpin), parameter   :: nrows = nhdr * nbody_per_hdr
    character(len=strlen)           :: colnames(ncols)
    integer(kind=jpin)              :: coltypes(ncols)
    integer(kind=jpin)              :: rc
    character(len=2)                :: i_str
    integer(kind=jpin)              :: icol,irow,ibody
    real(kind=jprl),allocatable     :: zrand(:)
    integer(kind=jpin)              :: ncol_hdr
    real(kind=jpin),allocatable     :: zlatests(:)

    ncol_hdr = 25

    colnames(1) = "seqno@hdr"
    do icol=2,ncols
       write (i_str, "(I2.2)") icol
       if(icol<=ncol_hdr)  colnames(icol) = "dummy"//i_str//"@hdr"
       if(icol>ncol_hdr)   colnames(icol) = "dummy"//i_str//"@body"
    enddo

    coltypes(1:12) = ODB_TYPE_INT
    coltypes(13:ncol_hdr) = ODB_TYPE_DOUBLE
    coltypes(ncol_hdr+1:38) = ODB_TYPE_INT
    coltypes(39:ncols) = ODB_TYPE_DOUBLE

    rc = dummy_view%set_colnames(colnames)
    rc = dummy_view%set_coltypes(coltypes)
    rc = dummy_view%set_nrows(nrows)
    call dummy_view%fill_mdi()

    ! Set some random data
    allocate(zrand(nrows))
    do icol=1,ncols
       select case(coltypes(icol))
           case(ODB_TYPE_INT)
              call random_number(zrand)
              dummy_view%data(:,icol) = real(floor(zrand(:)*10),jprl)
           case(ODB_TYPE_DOUBLE)
              call random_number(dummy_view%data(:,icol))
       end select
    enddo

    ! Adjust hdr level data so repeated for extra realism
    allocate(zlatests(ncol_hdr))
    ibody = 1
    do icol=1,ncol_hdr
       do while (ibody < nrows)
          zlatests(:) = dummy_view%data(ibody,1:ncol_hdr)
          do irow=ibody,ibody+nbody_per_hdr-1
              dummy_view%data(irow,1:ncol_hdr) = zlatests(1:ncol_hdr)
          enddo
          ibody = ibody + nbody_per_hdr 
       enddo
    enddo

    deallocate(zrand)
    deallocate(zlatests)

 end subroutine setup_dummy_view

#endif
end program main
