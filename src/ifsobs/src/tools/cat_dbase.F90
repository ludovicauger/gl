program cat_dbase
 !! A tool to append the contents from database1 onto the contents of database2.
 !!
 !! Usage:
 !!     cat_dbase -i1 <input_dbase1> -i2 <input_dbase2> -f1 odb1|odb2|ascii -f2 odb1|odb2|ascii
 !!
 !! Example:
 !!     cat_dbase -i1 iasi.nc -i new_iasi.nc -f1 nc -f2 nc
 !!
 !!   An odb1 example:
 !!
 !!     export IOASSIGN=ECMA.obs/IOASSIGN
 !!     export ODB_SRCPATH_ECMA=ECMA.obs
 !!     export ODB_DATAPATH_ECMA=ECMA.obs
 !!     export ODB_IO_METHOD=4
 !!     export ODB_IO_GRPSIZE=48
 !!
 !!     cat_dbase -i1 iasi.odb -i2 ECMA -f1 odb2 -f2 odb1

 use dbase_view_mod
 use dbase_factory_mod
 use mpl_module
 use ifsobs_abort_mod

 implicit none

 integer(kind=jpin)                :: rc
 character(len=strlen)             :: infile1,infile2
 character(len=strlen)             :: informat1,informat2
 character(len=strlen)             :: root
 type(dbase_factory)               :: db_factory
 class(dbase), pointer             :: in_dbase => null()
 class(dbase), pointer             :: out_dbase => null()
 type(dbase_view)                  :: views(2)  ! view%cat expects an array of views
 type(dbase_view)                  :: outview
 integer(kind=jpin)                :: in_npools, out_npools, poolid
 integer(kind=jpin)                :: nproc, procid
 integer(kind=jpin)                :: i
 integer(kind=jpin)                :: nrows_tot
 integer(kind=jpin)                :: appended_nrows_tot
 integer(kind=jpin)                :: original_nrows_tot

 call mpl_init()
 nproc  = mpl_nproc()
 procid = mpl_myrank()

 ! Parse command line arguments
 call parse_user_arguments(infile1,infile2,informat1,informat2,root,in_npools,out_npools)

 ! Use a factory to create different flavours of database objects; type depends on user input
 call db_factory%init(informat1)
 in_dbase => db_factory%create_dbase(nproc,procid)

 call db_factory%init(informat2)
 out_dbase => db_factory%create_dbase(nproc,procid)
 
 ! Open the input and output databases
 if(in_npools == INT_MDI) rc = in_dbase%open(infile1,"r")
 if(in_npools /= INT_MDI) rc = in_dbase%open(infile1,"r",npools=in_npools)
 rc = out_dbase%open(infile2,"w",npools=out_npools)

 ! Loop over pools local to this MPI task
 nrows_tot     = 0
 original_nrows_tot = 0
 appended_nrows_tot = 0

 do i=1,in_dbase%nlocal_pools
     poolid = in_dbase%local_pool_ids(i)

     ! Extract all the data from one pool of the input database into a view object
     rc = in_dbase%export(views(1),poolno=poolid,root=root)
     rc = out_dbase%export(views(2),poolno=poolid,root=root)

     appended_nrows_tot = appended_nrows_tot + views(1)%nrows
     original_nrows_tot = original_nrows_tot + views(2)%nrows

     ! Concatenate the data from database1 to database2
     call outview%cat(views) 

     ! Import subsetted-view into the output database
     rc = out_dbase%import(outview,poolno=poolid)
 
     nrows_tot = nrows_tot + outview%nrows

     call views(1)%destroy()
     call views(2)%destroy()
     call outview%destroy()

 enddo

 ! Close both databases
 rc = in_dbase%close()
 rc = out_dbase%close()

 write(0,*) 'PE ',procid,' : Processing complete - '
 write(0,*) '      Original nrows : ',original_nrows_tot
 write(0,*) '      Appended nrows : ',appended_nrows_tot
 write(0,*) '      Now output has : ',nrows_tot

 ! Tidy up
 call in_dbase%destroy()
 call out_dbase%destroy()
 call db_factory%final()

 call mpl_end()

contains

 subroutine parse_user_arguments(infile1,infile2,informat1,informat2,root,in_npools,out_npools)
    implicit none
    character(len=strlen),intent(out)       :: infile1,infile2
    character(len=strlen),intent(out)       :: informat1,informat2
    character(len=strlen),intent(out)       :: root
    integer(kind=jpin),   intent(out)       :: in_npools
    integer(kind=jpin),   intent(out)       :: out_npools
    character(len=strlen)                   :: arg
    character(len=strlen)                   :: npools_str
    integer(kind=jpin)                      :: i,nargs
    
    nargs = command_argument_count()
    if((nargs /=6).and.(nargs /= 8).and.(nargs /= 12))then
        write(0,*) 'Usage : cat_dbase -i1 <input_dbase> -i2 <output_dbase> -f1 odb1|odb2|ascii -f2 odb1|odb2|ascii -inp <npools> -outp <npools> '
        call ifsobs_abort()
    endif

    in_npools  = INT_MDI
    out_npools = 1

    root = "" ! Default not specified

    do i=1,nargs
        call get_command_argument((i*2)-1, arg)
        select case(trim(arg))
            case("-i1")
                call get_command_argument((i*2),infile1)
            case("-i2")
                call get_command_argument((i*2),infile2)
            case("-f1")
                call get_command_argument((i*2),informat1)
            case("-f2")
                call get_command_argument((i*2),informat2)
            case("-r")
                call get_command_argument((i*2),root)
            case("-inp")
                call get_command_argument((i*2),npools_str)
                read(npools_str,'(i6)') in_npools
           case("-outp")
                call get_command_argument((i*2),npools_str)
                read(npools_str,'(i6)') out_npools
        end select
    enddo

    write(0,*) 'Input file1: ',trim(infile1)
    write(0,*) 'Input file2: ',trim(infile2)

    select case(trim(informat1))
        case("odb1","ODB1")
            write(0,*) 'Input format: odb1 - picking up path to ODB from ODB_SRCPATH_',trim(infile1), ' , ODB_SRCPATH_',trim(infile1),' and IOASSIGN environment variables.'
        case("odb2","ODB2")
            write(0,*) 'Input format: odb2'
        case("ascii","ASCII","txt","TXT")
            write(0,*) 'Input format: ascii'
        case("nc","netcdf","NC","NETCDF")
            write(0,*) 'Input format: netcdf'
        case("h5","hdf","H5","HDF")
            write(0,*) 'Input format: hdf'
        case("ifsobs","iobs","IFSOBS","IOBS")
            write(0,*) 'Input format: ifsobs'
        case default
            write(0,*) 'Error : format ',trim(informat1),' is not supported.'
            call ifsobs_abort()
    end select

    select case(trim(informat2))
        case("odb1","ODB1")
            write(0,*) 'Ouput format: odb1 - picking up path to ODB from ODB_SRCPATH_',trim(infile2), ' , ODB_SRCPATH_',trim(infile2),' and IOASSIGN environment variables.'
        case("odb2","ODB2")
            write(0,*) 'Ouput format: odb2'
        case("ascii","ASCII","txt","TXT")
            write(0,*) 'Ouput format: ascii'
        case("nc","netcdf","NC","NETCDF")
            write(0,*) 'Output format: netcdf'
        case("h5","hdf","H5","HDF")
            write(0,*) 'Output format: hdf'
        case("ifsobs","iobs","IFSOBS","IOBS")
            write(0,*) 'Output format: ifsobs'
        case default
            write(0,*) 'Error : format ',trim(informat2),' is not supported.'
            call ifsobs_abort()
    end select

 end subroutine parse_user_arguments

end program cat_dbase
