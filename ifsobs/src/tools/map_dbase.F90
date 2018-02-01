program map_dbase
 !! Translates the schema of an input dataset according to the rules defined in the supplied configuration file. Output can be provided in any format supported by ifsobs.
 !!
 !! Usage:
 !!       map_dbase -i <input_file> -o <output_dbase> -f1 netcdf|hdf -f2 odb1|odb2|ascii -m <mapping_file>
 !! Example:
 !!           map_dbase -i gruan.nc -o newfile.odb -f1 netcdf -f2 odb2 -m my_mapping.dat

 use map_dbase_mod
 use dbase_view_mod
 use dbase_factory_mod
 use ll_mod
 use ifsobs_abort_mod
 use mpl_module

 implicit none

 integer(kind=jpin)                :: rc
 character(len=strlen),allocatable :: input_filenames(:)
 character(len=strlen)             :: outfile
 character(len=strlen)             :: informat,outformat
 character(len=strlen)             :: mapping_filename
 type(dbase_factory)               :: db_factory
 class(dbase), pointer             :: out_dbase => null()
 type(dbase_view)                  :: view

 ! Parse command line arguments
 call parse_user_arguments(input_filenames,outfile,informat,outformat,mapping_filename)

 ! Map data from the input data file, using the supplied mapping rules into a view object
 call dbase_map(mapping_filename,input_filenames,informat,view)

 ! Create output database object
 call db_factory%init(outformat)
 out_dbase => db_factory%create_dbase(1,1)
 
 ! Open the output databases
 rc = out_dbase%open(outfile,"new")

 ! Put the view data into the output database
 rc = out_dbase%import(view,poolno=1)
 
 ! Close output database
 rc = out_dbase%close()

 ! Tidy up
 call view%destroy()
 call out_dbase%destroy()
 call db_factory%final()
 if(allocated(input_filenames)) deallocate(input_filenames)

contains

 subroutine parse_user_arguments(infiles,outfile,informat,outformat,mappingfile)
    implicit none
    character(len=strlen),intent(out),allocatable  :: infiles(:)
    character(len=strlen),intent(out)              :: outfile
    character(len=strlen),intent(out)              :: informat,outformat
    character(len=strlen),intent(out)              :: mappingfile
    character(len=strlen)                          :: arg
    integer(kind=jpin)                             :: i,nargs
    integer(kind=jpin)                             :: n_input_files
    integer(kind=jpin)                             :: ifile

    outfile = ""

    nargs = command_argument_count()
    if(nargs < 10)then
        write(0,*) 'Usage : map_dbase -i <input_file> -o <output_dbase> -f1 netcdf|hdf -f2 odb1|odb2|ascii -m <mapping_file>'
        call ifsobs_abort()
    endif

    ! Count how many input data files
    n_input_files = 0
    do i=1,nargs
       call get_command_argument((i*2)-1,arg)
       if(trim(arg) == "-i") n_input_files = n_input_files + 1
    enddo
    allocate(infiles(n_input_files))

    ! Extract the arguments
    ifile = 1
    do i=1,nargs
        call get_command_argument((i*2)-1, arg)
        select case(trim(arg))
            case("-i")
                call get_command_argument((i*2),infiles(ifile))
                ifile = ifile + 1
            case("-o")
                call get_command_argument((i*2),outfile)
            case("-f1")
                call get_command_argument((i*2),informat)
            case("-f2")
                call get_command_argument((i*2),outformat)
            case("-m")
                call get_command_argument((i*2),mappingfile)
        end select
    enddo

    if(trim(outfile) == "")then
       write(0,*) "USER ERROR: you must provide an output filename using '-o <filename>'"
       call ifsobs_abort()
    endif

    ! Print summary of user arguments
    do i = 1,n_input_files
       write(0,*) 'Input file: ',trim(infiles(i))
    enddo
    write(0,*) 'Output file: ',trim(outfile)
    write(0,*) 'Mapping file: ',trim(mappingfile)

    select case(trim(informat))
        case("ascii","ASCII","txt","TXT")
            write(0,*) 'Input format: ascii'
        case("nc","netcdf","NC","NETCDF")
            write(0,*) 'Input format: netcdf'
        case("bufr","BUFR")
            write(0,*) 'Input format: bufr'
        case("h5","hdf","hdf5","H5","HDF","HDF5")
            write(0,*) 'Input format: hdf5'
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

end program map_dbase
