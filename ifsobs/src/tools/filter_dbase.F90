module comparator_mod
 use dbase_kinds_mod

 type where_expr_t
   character(len=strlen)           :: colname
   character(len=2)                :: comparator
   real(kind=jprl)                 :: value
 end type where_expr_t
 
 integer(kind=jpin),parameter      :: ncomparators = 7
 character(len=2),dimension(ncomparators), parameter  :: comparators = (/"==","!=",">=","<=","> ","< ","= "/)

end module comparator_mod

program filter_dbase
 !! A tool to subset the contents of a database using a simple where expressions.
 !!
 !! Usage:
 !!     filter_dbase -i <input_dbase> -o <output_dbase> -f1 odb1|odb2|ascii -f2 odb1|odb2|ascii -w <column><comparator><value>
 !!
 !! Example:
 !!     filter_dbase -i iasi.odb -w "seqno>=2145" -o out.txt -f1 odb2 -f2 ascii
 !!        Note: quotation marks around the -w expression are important to prevent command line redirection from ">"
 !!
 !!   An odb1 example:
 !!
 !!     export IOASSIGN=ECMA.obs/IOASSIGN
 !!     export ODB_SRCPATH_ECMA=ECMA.obs
 !!     export ODB_DATAPATH_ECMA=ECMA.obs
 !!     export ODB_IO_METHOD=4
 !!     export ODB_IO_GRPSIZE=48
 !!
 !!     filter_dbase -i ECMA -w "obsvalue>273.15" -o ECMA -f1 odb1 -f2 odb1

 use dbase_view_mod
 use dbase_factory_mod
 use mpl_module
 use comparator_mod
 use ifsobs_abort_mod

 implicit none

 integer(kind=jpin)                :: rc
 character(len=strlen)             :: infile,outfile
 character(len=strlen)             :: informat,outformat
 character(len=strlen)             :: root
 type(dbase_factory)               :: db_factory
 class(dbase), pointer             :: in_dbase => null()
 class(dbase), pointer             :: out_dbase => null()
 type(dbase_view)                  :: view
 type(dbase_view)                  :: subview
 integer(kind=jpin)                :: poolid
 integer(kind=jpin)                :: nproc, procid
 integer(kind=jpin)                :: i
 integer(kind=jpin)                :: nrows_tot
 integer(kind=jpin)                :: nrows_tot_out
 logical, allocatable              :: mask(:)
 type(where_expr_t)                :: where_expr

 call mpl_init()
 nproc  = mpl_nproc()
 procid = mpl_myrank()

 ! Parse command line arguments
 call parse_user_arguments(infile,outfile,informat,outformat,where_expr,root)

 ! Use a factory to create different flavours of database objects; type depends on user input
 call db_factory%init(informat)
 in_dbase => db_factory%create_dbase(nproc,procid)

 call db_factory%init(outformat)
 out_dbase => db_factory%create_dbase(nproc,procid)
 
 ! Open the input and output databases
 rc = in_dbase%open(infile,"r")
 rc = out_dbase%open(outfile,"new",npools=in_dbase%npools)

 ! Loop over pools local to this MPI task
 nrows_tot     = 0
 nrows_tot_out = 0 
 do i=1,in_dbase%nlocal_pools
     poolid = in_dbase%local_pool_ids(i)

     ! Extract all the data from one pool of the input database into a view object
     rc = in_dbase%export(view,poolno=poolid,root=root)

     ! Create a mask of the rows which satisfy the user supplied where condition
     allocate(mask(view%nrows))
     call define_mask(mask,view,where_expr)         

     ! Subset the view
     call view%subset(mask,subview)

     ! Import subsetted-view into the output database
     rc = out_dbase%import(subview,poolno=poolid)
 
     nrows_tot = nrows_tot + view%nrows
     nrows_tot_out = nrows_tot_out + subview%nrows

     call view%destroy()
     call subview%destroy()
     deallocate(mask)

 enddo

 ! Close both databases
 rc = in_dbase%close()
 rc = out_dbase%close()

 write(0,*) 'PE ',procid,' : Processing complete - '
 write(0,*) '      Input rows  : ',nrows_tot
 write(0,*) '      Output rows : ',nrows_tot_out

 ! Tidy up
 call in_dbase%destroy()
 call out_dbase%destroy()
 call db_factory%final()

 call mpl_end()

contains

 
 subroutine define_mask(mask,view,where_expr)
    implicit none
    logical, allocatable, intent(inout)     :: mask(:)
    type(dbase_view), intent(inout)         :: view
    type(where_expr_t), intent(in)          :: where_expr
    real(kind=jprl), pointer                :: col_pointer(:)

    col_pointer => null()
    col_pointer => view%get_column_ptr(where_expr%colname)
 
    if(.not.allocated(mask)) allocate(mask(view%nrows))

    mask(:) = .false.

    select case(trim(where_expr%comparator))
       case ("=","==")
          mask(:) = (col_pointer(:) == where_expr%value)
       case (">=")
          mask(:) = (col_pointer(:) >= where_expr%value)
       case (">")
          mask(:) = (col_pointer(:) > where_expr%value)
       case ("<=")
          mask(:) = (col_pointer(:) <= where_expr%value)
       case ("<")
          mask(:) = (col_pointer(:) < where_expr%value)
       case ("!=")
          mask(:) = (col_pointer(:) /= where_expr%value)
    end select

    col_pointer => null()    

 end subroutine define_mask

 subroutine parse_user_arguments(infile,outfile,informat,outformat,where_expr,root)
    implicit none
    character(len=strlen),intent(out)       :: infile,outfile
    character(len=strlen),intent(out)       :: informat,outformat
    type(where_expr_t), intent(out)         :: where_expr
    character(len=strlen), intent(out)      :: root
    character(len=strlen)                   :: where_str
    character(len=strlen)                   :: arg
    integer(kind=jpin)                      :: i,j,ix,nargs
    logical                                 :: comparator_found
    integer(kind=jpin)                      :: start_comparator
    integer(kind=jpin)                      :: end_comparator
    character(len=strlen)                   :: substring


    nargs = command_argument_count()
    if((nargs /= 8).and.(nargs /= 10))then
        write(0,*) 'Usage : filter_dbase -i <input_dbase> -o <output_dbase> -f1 odb1|odb2|ascii -f2 odb1|odb2|ascii -w <colname><comparator><value> -r <root_table>'
        call ifsobs_abort()
    endif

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
            case("-r")
                call get_command_argument((i*2),root)
            case("-w")
                call get_command_argument((i*2),where_str)

                ! Extract comparator
                comparator_found = .false.
                do j=1,ncomparators
                  ix = index(where_str,trim(comparators(j)))
                  if(ix /= 0)then
                     start_comparator = ix
                     end_comparator = ix + len_trim(comparators(j))
                     where_expr%comparator = trim(comparators(j))
                     comparator_found = .true.
                     exit
                  endif
                enddo

                if(.not.comparator_found)then
                   write(0,*) "ERROR : filter_dbase - no known comparator found in the -w argument."
                   write(0,*) "    Available comparators are : "
                   do j=1,ncomparators
                      write(0,*) "         ",trim(comparators(j))
                   enddo
                   call ifsobs_abort()
                endif
                ! Extract column name
                where_expr%colname = where_str(1:start_comparator-1)

                ! Extract value
                substring = trim(where_str(end_comparator:))
                read(substring,*) where_expr%value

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

end program filter_dbase
