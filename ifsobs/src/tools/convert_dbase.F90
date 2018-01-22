program convert_dbase
 !! A conversion tool to allow conversion of data from one file format to another (keeping the data model / schema the same).
 !!
 !! Usage:
 !!     convert_dbase -i <input_dbase> -o <output_dbase> -f1 odb1|odb2|ascii -f2 odb1|odb2|ascii {OPTIONAL -np <npools> -r <root_table>}'
 !!
 !! Example:
 !!     convert_dbase -i iasi.odb -o out.txt -f1 odb2 -f2 ascii
 !!
 !!     convert_dbase -i sample.nc -o sample.odb -f1 netcdf -f2 odb2
 !!
 !!   An odb1 example:
 !!
 !!     export IOASSIGN=ECMA.obs/IOASSIGN
 !!     export ODB_SRCPATH_ECMA=ECMA.obs
 !!     export ODB_DATAPATH_ECMA=ECMA.obs
 !!     export ODB_IO_METHOD=4
 !!     export ODB_IO_GRPSIZE=48
 !!
 !!     convert_dbase -i iasi.odb -o ECMA -f1 odb2 -f2 odb1 -np 48 -r @hdr

 use dbase_view_mod
 use dbase_factory_mod
 use convert_dbase_mod
 use mpl_module, only : mpl_init, mpl_end, mpl_nproc, mpl_myrank
 use ifsobs_abort_mod

 implicit none

 integer(kind=jpin)                :: rc
 character(len=strlen)             :: infile,outfile
 character(len=strlen)             :: informat,outformat
 character(len=strlen)             :: root
 type(dbase_factory)               :: db_factory
 class(dbase), pointer             :: in_dbase => null()
 class(dbase), pointer             :: out_dbase => null()
 integer(kind=jpin)                :: npools
 integer(kind=jpin)                :: nproc, procid
 integer(kind=jpin)                :: nrows_tot

 call mpl_init()
 nproc  = mpl_nproc()
 procid = mpl_myrank()

 ! Parse command line arguments
 call parse_user_arguments(infile,outfile,informat,outformat,npools,root)

 ! Use a factory to create different flavours of database objects; type depends on user input
 call db_factory%init(informat)
 in_dbase => db_factory%create_dbase(nproc,procid)

 call db_factory%init(outformat)
 out_dbase => db_factory%create_dbase(nproc,procid)
 
 ! Open the input and output database
 if(npools == INT_MDI) rc = in_dbase%open(infile,"r")
 if(npools /= INT_MDI) rc = in_dbase%open(infile,"r",npools=npools)
 rc = out_dbase%open(outfile,"new",npools=in_dbase%npools)

 ! Transfer data from input database to output databse
 nrows_tot = dbase_convert(in_dbase,out_dbase,root)

 ! Close both databases
 rc = in_dbase%close()
 rc = out_dbase%close()

 write(0,*) 'PE ',procid,' : Processing complete - ',nrows_tot, 'rows of data converted from ',trim(informat),' to ',trim(outformat),'.'

 ! Tidy up
 call in_dbase%destroy()
 call out_dbase%destroy()
 call db_factory%final()

 call mpl_end()

contains

 subroutine parse_user_arguments(infile,outfile,informat,outformat,npools,root)
    implicit none
    character(len=strlen),intent(out)       :: infile,outfile
    character(len=strlen),intent(out)       :: informat,outformat
    integer(kind=jpin),intent(out)          :: npools
    character(len=strlen), intent(out)      :: root
    character(len=strlen)                   :: npools_str
    character(len=strlen)                   :: arg
    integer(kind=jpin)                      :: i,nargs

    nargs = command_argument_count()
    if((nargs /= 6).and.(nargs /= 8).and.(nargs /= 10).and.(nargs /= 12))then
        write(0,*) 'Usage : convert_dbase -i <input_dbase> -o <output_dbase> -f1 odb1|odb2|ascii -f2 odb1|odb2|ascii {OPTIONAL -np <npools> -r <root_table>}'
        call ifsobs_abort()
    endif

    npools = INT_MDI
    root = "" ! Default not specified

    do i=1,nargs
        call get_command_argument((i*2)-1, arg)
        select case(trim(arg))
            case("-i")
                call get_command_argument((i*2),infile)
            case("-o")
                call get_command_argument((i*2),outfile)
            case("-f1")
                call get_command_argument((i*2),informat)
            case("-f2")
                call get_command_argument((i*2),outformat)
            case("-np")
                call get_command_argument((i*2),npools_str)
                read(npools_str,'(i6)') npools
            case("-r")
                call get_command_argument((i*2),root)
        end select
    enddo

    write(0,*) 'Input file: ',trim(infile)
    write(0,*) 'Output file: ',trim(outfile)

    select case(trim(informat))
        case("odb1","ODB1")
            write(0,*) 'Input format: odb1 - picking up path to ODB from ODB_SRCPATH_',trim(infile), ' , ODB_SRCPATH_',trim(infile),' and IOASSIGN environment variables.'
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
            write(0,*) 'Error : format ',trim(informat),' is not supported.'
            call ifsobs_abort()
    end select

    select case(trim(outformat))
        case("odb1","ODB1")
            write(0,*) 'Ouput format: odb1 - picking up path to ODB from ODB_SRCPATH_',trim(outfile), ' , ODB_SRCPATH_',trim(outfile),' and IOASSIGN environment variables.'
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
            write(0,*) 'Error : format ',trim(outformat),' is not supported.'
            call ifsobs_abort()
    end select

 end subroutine parse_user_arguments

end program convert_dbase
