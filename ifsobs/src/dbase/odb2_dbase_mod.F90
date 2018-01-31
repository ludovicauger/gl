module odb2_dbase_mod
#ifdef ODB_API_SUPPORT
    use, intrinsic :: iso_c_binding

    use odb_c_binding

    use dbase_kinds_mod
    use dbase_mod       ! Abstract class definition
    use dbase_view_mod
    use ifsobs_abort_mod
    use yomhook   , only : lhook, dr_hook
    use mpl_module, only : mpl_broadcast

    implicit none

    type, extends(dbase)    :: odb2_dbase
        type(C_PTR)                        :: handle_ptr        
        type(C_PTR)                        :: odb_it        
        integer(kind=jpin), allocatable    :: partition_nrows(:)
    contains
        procedure, pass(this)              :: open   => odb2_open
        procedure, pass(this)              :: close  => odb2_close
        procedure, pass(this)              :: export => odb2_export
        procedure, pass(this)              :: import => odb2_import
        procedure, pass(this)              :: select => odb2_select
        procedure, pass(this)              :: put    => odb2_put
        procedure                          :: select_data
        procedure, private                 :: get_column_names
        procedure, private                 :: get_column_types
        procedure, private                 :: find_bitfield_members
        procedure, private                 :: setup_columns
        procedure, private                 :: extract_nth_from_delimited_str
        procedure, private                 :: search_and_replace
        procedure, private                 :: read_sql_string_from_file
        procedure, private                 :: insert_filename_into_sql
        procedure, pass(this)              :: destroy => odb2_destroy
    end type odb2_dbase

contains

    function odb2_open(this,filename,rw,npools) result(rc)
        implicit none
        class(odb2_dbase), intent(inout)            :: this
        character(len=*), intent(in)                :: filename
        character(len=*), intent(in)                :: rw
        integer(kind=jpin), intent(in), optional    :: npools
        integer(kind=jpin)                          :: rc
        real(kind=jprl)                             :: zhook

        call dr_hook('odb2_dbase - open',0,zhook)

        this%filename = trim(filename)

        call this%setup_pe_info()
        call this%setup_partition_info(npools)

        ! Initialize odb_api
        call odb_start()
        select case(rw(1:1))
            case("r","R")
                this%readonly = .true.
            case("w","W","n","N")
                this%readonly = .false.
        end select

        ! TODO: provide a meaningful %handle (not %handle_ptr) for your dbase
        this%handle = 1

        this%inuse = .true.
        call this%calc_local_poolids()
        rc = 0

        call dr_hook('odb2_dbase - open',1,zhook)


    end function odb2_open

    function odb2_close(this, save) result(rc)
        implicit none
        class(odb2_dbase), intent(inout)   :: this
        logical, intent(in), optional      :: save  ! dummy
        integer(kind=jpin)                 :: rc

        this%filename   = ""
        this%inuse      = .false.
        this%odb_it     = C_NULL_PTR
        this%handle_ptr = C_NULL_PTR

        rc = 0

    end function odb2_close

    function odb2_export(this,view,poolno,root) result(rc)
        class(odb2_dbase),intent(inout)           :: this
        class(abstract_dbase_view),intent(inout)  :: view
        integer(kind=jpin), intent(in),optional   :: poolno
        character(len=*),intent(in),optional      :: root   ! dummy
        character(kind=C_CHAR, len=long_strlen)   :: c_filename, c_sql
        integer(kind=C_INT)                       :: cerr, c_nrows, newdataset
        character(kind=C_CHAR, len=64)            :: config = C_NULL_CHAR
        integer(kind=jpin)                        :: i,rc
        integer(kind=jpin)                        :: ipartition
        real(kind=C_DOUBLE), dimension(:), allocatable :: one_row
        real(kind=jprl)                           :: zhook
        real(kind=jprl)                           :: zhook_odb_api

        call dr_hook('odb2_dbase - export',0,zhook)

        ipartition = 1
        if(present(poolno)) ipartition = poolno

        if(ipartition > this%npools)then
           write(0,*) "ERROR : odb2_dbase % export"
           write(0,*) "        Requested pool      : ",ipartition
           write(0,*) "        N pools in dbase    : ",this%npools
           call ifsobs_abort()
        endif

        c_filename = trim(this%partition_info%filenames(ipartition))

        ! Insert filename into SQL query
        c_sql = 'select * from  "'//trim(c_filename)//'";'//achar(0)
        c_filename = trim(c_filename)//achar(0)

        if(.not.this%inuse)then
            write(0,*) 'ERROR : odb2_dbase_mod  %export : User error attempting to %export a view from a database which has not yet been opened.'
            write(0,*) '        Please check your code and make sure %open is called before %export.'
            call ifsobs_abort()
        endif

        ! Count the number of rows in the file
        c_nrows = odb_count(c_filename)  

        view%nrows = int(c_nrows)

        if(view%nrows>0)then
          ! Setup the odb iterator
          this%handle_ptr = odb_select_new(config, cerr)
          this%odb_it     = odb_select_iterator_new(this%handle_ptr, c_sql, cerr)

          if(int(cerr) /= 0)then
              write(0,*) 'Error : odb2_dbase_mod %export : error opening odb2 file : ',trim(c_filename),' return code : ',cerr
              call ifsobs_abort()
          endif

          ! Extract column info
          call this%get_column_names(view)
          call this%get_column_types(view)
          call view%postproc_columns()

          ! Fill the data array
          allocate(view%data(view%nrows,0:view%ncols))
          view%data(:,0) = 0.0_jprl                    ! initialize 0th column as this won't be set
          allocate(one_row(0:view%ncols-1))
          i=1
          call dr_hook('odb2_dbase - export::row-ingest',0,zhook_odb_api)
          do
            one_row(:) = ODB_MDI
            cerr = odb_select_get_next_row(this%odb_it, view%ncols,  one_row, newdataset)
            if ( cerr /= 0) exit
            view%data(i,1:view%ncols) = one_row(0:view%ncols-1)
            i = i + 1
          enddo
          call dr_hook('odb2_dbase - export::row-ingest',1,zhook_odb_api)
          deallocate(one_row)
          cerr = odb_select_iterator_delete(this%odb_it)
          cerr = odb_select_delete(this%handle_ptr)

        endif

        view%primary_key = this%primary_key

        rc = view%nrows
        call dr_hook('odb2_dbase - export',1,zhook)

    end function odb2_export


    function odb2_import(this,view,poolno) result(rc)
        class(odb2_dbase),intent(inout)         :: this
        class(abstract_dbase_view),intent(in)   :: view
        integer(kind=jpin), intent(in),optional :: poolno ! dummy
        integer(kind=jpin)                      :: rc
        integer(kind=jpin)                      :: ipartition
        real(kind=C_DOUBLE), allocatable        :: one_row(:)
        integer(kind=C_INT)                     :: cerr,cncols
        character(kind=C_CHAR, len=64)          :: config = C_NULL_CHAR
        character(kind=C_CHAR, len=strlen)      :: c_filename
        integer(kind=4)                         :: i
        real(kind=jprl)                         :: zhook

        call dr_hook('odb2_dbase - import',0,zhook)

        ipartition = 1
        if(present(poolno)) ipartition = poolno

        if(ipartition > this%npools)then
           write(0,*) "ERROR : odb2_dbase % export"
           write(0,*) "        Requested pool      : ",ipartition
           write(0,*) "        N pools in dbase    : ",this%npools
           call ifsobs_abort()
        endif

        c_filename = trim(this%partition_info%filenames(ipartition))//char(0)

        if(.not.this%inuse)then
            write(0,*) 'ERROR : odb2_dbase_mod  %import : User error attempting to %import a view into a database which has not yet been opened.'
            write(0,*) '        Please check your code and make sure %open is called before %import.'
            call ifsobs_abort()
        endif

        if(this%readonly)then
            write(0,*) 'ERROR: odb2_dbase_mod %import : attempting to modify data in an odb2 database that was opening as readonly'
            write(0,*) '   db file : ',trim(this%filename)
            call ifsobs_abort()
        endif

        this%handle_ptr = odb_write_new(config, cerr)
        this%odb_it     = odb_write_iterator_new(this%handle_ptr, trim(c_filename), cerr)

        if(int(cerr) /= 0)then
            write(0,*) 'Error : odb2_dbase_mod %import : error opening odb2 file :',trim(this%filename),' return code : ',cerr
            call ifsobs_abort()
        endif

        ! Setup odb2 header with column metadata
        call this%setup_columns(view)

        ! Iterate through rows, writing to disk
        allocate(one_row(view%ncols))
        cncols = view%ncols

        do i=1,view%nrows
             one_row(:) = view%data(i,1:)
             cerr = odb_write_set_next_row(this%odb_it, one_row, cncols)
        enddo

        ! Write the final file block
        cerr = odb_write_iterator_delete(this%odb_it)
        cerr = odb_write_delete(this%handle_ptr)

        rc = view%nrows

        ! Tidy up
        deallocate(one_row)
        call dr_hook('odb2_dbase - import',1,zhook)

    end function odb2_import

    function odb2_select(this,viewname,view,poolno,params_ll) result(rc)
        ! Reads SQL query from a file (viewname)
        ! Runs the SQL query on the database, returning the data in a dbase_view object.
        !
        ! Note : This is really just a placeholder function, until the odb_api fortran bindings have been extended to allow the filename and sql to be passed in separately.
        class(odb2_dbase),intent(inout)               :: this
        character(len=*), intent(in)                  :: viewname
        class(abstract_dbase_view), intent(out)       :: view
        integer(kind=jpin), intent(in), OPTIONAL      :: poolno
        class(ll),intent(in),OPTIONAL                 :: params_ll ! linked list of key value pairs for parameterised variables
        integer(kind=jpin)                            :: rc
        character(len=strlen)                         :: actual_filename
        integer(kind=jpin)                            :: ipartition
        character(len=strlen)                         :: sql_filename
        character(len=long_strlen)                    :: sql_str

        sql_filename = trim(viewname)//".sql"   ! implemented this way for consistency with odb1_dbase%select but this whole routine needs a re-think

        view%view_name = trim(viewname)

        ipartition = 1
        if(present(poolno)) ipartition = poolno

        if(ipartition > this%npools)then
           write(0,*) "ERROR : odb2_dbase % export"
           write(0,*) "        Requested pool      : ",ipartition
           write(0,*) "        N pools in dbase    : ",this%npools
           call ifsobs_abort()
        endif

        actual_filename = trim(this%partition_info%filenames(ipartition))

        ! Read SQL query from file
        sql_str = this%read_sql_string_from_file(trim(sql_filename))

        ! Insert filename into SQL statement (TODO: not need if upgrade to odb_select_iterator_new_from_file)
        call this%insert_filename_into_sql(sql_str,actual_filename)

        ! Run the SQL query
        rc = this%select_data(sql_str,view,poolno)

    end function odb2_select


    function select_data(this,sql,view,poolno) result(rc)
        class(odb2_dbase),intent(inout)          :: this
        character(len=*),intent(in)              :: sql
        class(abstract_dbase_view),intent(inout) :: view
        integer(kind=jpin), optional             :: poolno
        integer(kind=jpin)                       :: ipartition
        character(kind=C_CHAR, len=strlen)       :: c_filename
        character(kind=C_CHAR, len=long_strlen)  :: c_sql
        integer(kind=C_INT)                      :: cerr, c_nrows, newdataset
        character(kind=C_CHAR, len=64)           :: config = C_NULL_CHAR
        integer(kind=jpin)                       :: i,rc
        integer(kind=jpin)                       :: nrows_in_file
        real(kind=jprl),allocatable              :: tmp_data(:,:)
        real(kind=C_DOUBLE), dimension(:), allocatable :: one_row
        real(kind=jprl)                          :: zhook

        call dr_hook('odb2_dbase - select_data',0,zhook)

        if(.not.this%inuse)then
            write(0,*) 'ERROR : odb2_dbase_mod  %select_data : User error attempting to %select_data into a view from a database which has not yet been opened.'
            write(0,*) '        Please check your code and make sure %open is called before %select_data.'
            call ifsobs_abort()
        endif

        ipartition = 1
        if(present(poolno)) ipartition = poolno

        if(ipartition > this%npools)then
           write(0,*) "ERROR : odb2_dbase % export"
           write(0,*) "        Requested pool      : ",ipartition
           write(0,*) "        N pools in dbase    : ",this%npools
           call ifsobs_abort()
        endif

        c_filename = trim(this%partition_info%filenames(ipartition))//achar(0)

        ! Setup the odb handle and iterator
        c_sql = trim(sql)//achar(0)

        this%handle_ptr = odb_select_new(config, cerr)
        this%odb_it     = odb_select_iterator_new(this%handle_ptr, c_sql, cerr)

        if(int(cerr) /= 0)then
            write(0,*) 'Error : odb2_dbase_mod %select_data : error opening odb2 file :',trim(this%filename),' return code : ',cerr
            call ifsobs_abort()
        endif

        ! Count the number of rows in the file (this is the maximum number of rows that can be returned from the "select")
        c_nrows = odb_count(c_filename)

        nrows_in_file = int(c_nrows)

        ! Extract column info
        call this%get_column_names(view)
        call this%get_column_types(view)
        call view%postproc_columns()

        ! Allocate temporary data array with maximum number of rows possible from the query
        allocate(tmp_data(nrows_in_file,0:view%ncols))
        allocate(one_row(0:view%ncols-1))
        i=1
        ! Fill the data array
        do
          one_row(:) = ODB_MDI

          cerr = odb_select_get_next_row(this%odb_it, view%ncols,  one_row, newdataset)
          if ( cerr /= 0) exit
          tmp_data(i,1:view%ncols) = one_row(0:view%ncols-1)
          i = i + 1
        enddo

        view%nrows = i-1

        ! Copy the actual data returned (may be fewer rows than in the full temporary array) to the view
        allocate(view%data(view%nrows,0:view%ncols))
        view%data(1:view%nrows,0:view%ncols) = tmp_data(1:view%nrows,0:view%ncols)

        view%primary_key = this%primary_key

        ! Tidy up
        deallocate(one_row)
        deallocate(tmp_data)
        cerr = odb_select_iterator_delete(this%odb_it)
        cerr = odb_select_delete(this%handle_ptr)

        rc = view%nrows

        call dr_hook('odb2_dbase - select_data',1,zhook)

    end function select_data

    function odb2_put(this,view,poolno) result(rc)
        class(odb2_dbase),intent(inout)               :: this
        class(abstract_dbase_view),intent(inout)      :: view
        integer(kind=jpin), intent(in),OPTIONAL       :: poolno
        integer(kind=jpin)                            :: rc
        
        write(0,*) 'NOT IMPLEMENTED : odb2_dbase%put'
        rc = 1

    end function odb2_put

    subroutine setup_columns(this,view)
        ! Extracts column info (name and type) from view.
        ! Sets up equivalent odb2 columns in the odb_it iterator.

        class(odb2_dbase), intent(inout)               :: this
        class(abstract_dbase_view), intent(in)         :: view
        integer(kind=jpin)                             :: b,i,j               ! Some counters
        integer(kind=C_INT)                            :: cerr, ci
        character(kind=C_CHAR, len=long_strlen)        :: ccolname,cbitnames,cbitlens
        character(len=strlen)                          :: nbits

        cerr = odb_write_set_no_of_columns(this%odb_it, view%ncols)

        b = -1

        ! Loop over columns in view and create odb2 equivalents
        do i=1,view%ncols
            ci = i-1
            ccolname = trim(view%columns(i)%name)//achar(0)
            select case(view%columns(i)%data_type)
                case(ODB_TYPE_BITFIELD)

                    ! Construct bitfield info in string
                    cbitnames = ""
                    cbitlens  = ""
                    do j=1,size(view%columns(i)%bitfield_meta%members)
                        cbitnames = trim(cbitnames) // trim(view%columns(i)%bitfield_meta%members(j)%bitname)//":"
                        write(nbits, "(I2)") view%columns(i)%bitfield_meta%members(j)%nbits
                        cbitlens  = trim(cbitlens)  // trim(nbits)//":"
                    enddo
                    cbitnames = trim(cbitnames) //achar(0)
                    cbitlens  = trim(cbitlens)  //achar(0)
                    cerr = odb_write_set_bitfield(this%odb_it, ci, ODB_BITFIELD, ccolname,trim(cbitnames)//achar(0),trim(cbitlens)//achar(0))

                case(ODB_TYPE_INT,ODB_TYPE_YYYYMMDD,ODB_TYPE_HHMMSS)
                    cerr = odb_write_set_column(this%odb_it, ci, ODB_INTEGER, ccolname)
                    cerr = odb_write_set_missing_value(this%odb_it, ci, ODB_INT_MDI) 
                case(ODB_TYPE_REAL)
                    cerr = odb_write_set_column(this%odb_it, ci, ODB_REAL, ccolname)   ! TODO: allow precision to be specified by user
                    cerr = odb_write_set_missing_value(this%odb_it, ci, ODB_REAL_MDI) 
                case(ODB_TYPE_DOUBLE)
                    cerr = odb_write_set_column(this%odb_it, ci, ODB_DOUBLE, ccolname) ! TODO: allow precision to be specified by user
                    cerr = odb_write_set_missing_value(this%odb_it, ci, ODB_REAL_MDI) 
                case(ODB_TYPE_STR)
                    cerr = odb_write_set_column(this%odb_it, ci, ODB_STRING, ccolname)
                case default
                    cerr = odb_write_set_column(this%odb_it, ci, ODB_STRING, "other"//achar(0))
            end select
        enddo

        ! Write the column info to odb2
        cerr = odb_write_header(this%odb_it)

    end subroutine setup_columns

    subroutine get_column_names(this,view)
        class(odb2_dbase),intent(inout)           :: this
        class(abstract_dbase_view),intent(inout)  :: view
        integer(kind=C_INT)                       :: cerr, c_ncols
        integer(kind=jpin)                        :: i
        type(C_PTR)                               :: ptr_colname
        integer(kind=C_INT)                       :: size_name
        real(kind=jprl)                           :: zhook

        call dr_hook('odb2_dbase - get_column_names',0,zhook)

        if(view%ncols == 0)then
            cerr = odb_select_get_no_of_columns(this%odb_it, c_ncols)
            view%ncols = int(c_ncols)
        endif

        if(.not.allocated(view%columns)) allocate(view%columns(view%ncols))

        do i = 0,view%ncols-1
            cerr = odb_select_get_column_name(this%odb_it, i, ptr_colname, size_name)
            if (cerr /=0) stop 1
            view%columns(i+1)%name = c_to_f_string(ptr_colname,size_name)

            ! Special cases for MARS indexing columns which don't have a table specified
            !   TODO: put mapping of anonymous columns (i.e. without a table) into a configuration file
            if(trim(view%columns(i+1)%name) == 'type')       view%columns(i+1)%name = 'type@desc'
            if(trim(view%columns(i+1)%name) == 'expver')     view%columns(i+1)%name = 'expver@desc'
            if(trim(view%columns(i+1)%name) == 'class')      view%columns(i+1)%name = 'class@desc'
            if(trim(view%columns(i+1)%name) == 'stream')     view%columns(i+1)%name = 'stream@desc'
            if(trim(view%columns(i+1)%name) == 'andate')     view%columns(i+1)%name = 'andate@desc'
            if(trim(view%columns(i+1)%name) == 'antime')     view%columns(i+1)%name = 'antime@desc'
            if(trim(view%columns(i+1)%name) == 'reportype')  view%columns(i+1)%name = 'reportype@hdr'
        enddo

        call dr_hook('odb2_dbase - get_column_names',1,zhook)

    end subroutine get_column_names

    subroutine get_column_types(this,view)
        class(odb2_dbase),intent(inout)          :: this
        class(abstract_dbase_view),intent(inout) :: view
        integer(kind=C_INT)                      :: cerr, c_ncols, c_itype
        integer(kind=jpin)                       :: i
        real(kind=jprl)                          :: zhook

        call dr_hook('odb2_dbase - get_column_types',0,zhook)

        if(view%ncols == 0)then
            cerr = odb_select_get_no_of_columns(this%odb_it, c_ncols)
            view%ncols = int(c_ncols)
        endif
        if(.not.allocated(view%columns)) allocate(view%columns(view%ncols))

        do i = 0,view%ncols-1
            cerr = odb_select_get_column_type(this%odb_it, i, c_itype)
            if (cerr /=0) stop 1
            select case(c_itype)
                case(ODB_INTEGER)
                    view%columns(i+1)%data_type = ODB_TYPE_INT
                case(ODB_REAL)
                    view%columns(i+1)%data_type = ODB_TYPE_REAL
                case(ODB_DOUBLE)
                    view%columns(i+1)%data_type = ODB_TYPE_DOUBLE
                case(ODB_STRING)
                    view%columns(i+1)%data_type = ODB_TYPE_STR
                case(ODB_BITFIELD)
                    view%columns(i+1)%data_type = ODB_TYPE_BITFIELD
            end select

            if(view%columns(i+1)%data_type == ODB_TYPE_BITFIELD)then
                view%columns(i+1)%bitfield_meta%name = view%columns(i+1)%name
                call this%find_bitfield_members(i+1,view%columns(i+1)%bitfield_meta)
            endif

        enddo

        call dr_hook('odb2_dbase - get_column_types',1,zhook)

    end subroutine get_column_types

    subroutine find_bitfield_members(this,i,this_bitfield)

        class(odb2_dbase), intent(in)       :: this
        integer(kind=jpin),intent(in)       :: i
        class(bitfield),intent(inout)       :: this_bitfield
        type(C_PTR)                         :: ptr_bitfield_names, ptr_bitfield_sizes
        integer(kind=C_INT)                 :: bitfield_names_size,  bitfield_sizes_size
        character(len=long_strlen)          :: bitfield_names, bitfield_sizes
        character(len=strlen)               :: slen
        integer(kind=C_INT)                 :: cerr
        integer(kind=jpin)                  :: nmembers,ix,j1,j2

        cerr = odb_select_get_bitfield(this%odb_it, i-1, ptr_bitfield_names, ptr_bitfield_sizes, &
                                   &                   bitfield_names_size, bitfield_sizes_size)

        bitfield_names = c_to_f_string(ptr_bitfield_names,bitfield_names_size)
        bitfield_sizes = c_to_f_string(ptr_bitfield_sizes,bitfield_sizes_size)

        ! Count the number of bitfield members
        j1 = 0
        nmembers = 0
        do
            j2 = index(bitfield_names(j1+1:),":")
            if(j2 == 0) exit
            j1 = j1+j2
            nmembers = nmembers + 1
        enddo

        allocate(this_bitfield%members(nmembers))
        
        do ix=1,nmembers
            this_bitfield%members(ix)%bitname = this%extract_nth_from_delimited_str(bitfield_names,ix)
            slen = this%extract_nth_from_delimited_str(bitfield_sizes,ix)
            read (slen,'(I2)') this_bitfield%members(ix)%nbits
        enddo

    end subroutine find_bitfield_members

    function extract_nth_from_delimited_str(this,str,n) result(substr)
        class(odb2_dbase),intent(in)           :: this
        character(len=*),intent(in)            :: str
        integer(kind=jpin),intent(in)          :: n
        integer(kind=jpin)                     :: j1,j2,i
        character(len=strlen)                  :: substr

        j1 = 0
        i = 1
        do 
            j2 = index(str(j1+1:),":")
            if(j2 == 0) exit
            if(i==n)then
              substr = str(j1+1:j1+j2-1)
              exit
            endif
            j1 = j1+j2
            i = i+1
        enddo

    end function extract_nth_from_delimited_str

    function c_to_f_string(ptr_colname,size_name) result(string)
        type(C_PTR), intent(in)                             :: ptr_colname
        integer(kind=C_INT),intent(in)                      :: size_name
        character(len=long_strlen)                          :: f_colname
        character(kind=C_CHAR,len=1), dimension(:), pointer :: f_ptr_colname
        character(len=long_strlen)                          :: string
        integer(kind=jpin)                                  :: i

        call C_F_POINTER(CPTR=ptr_colname, FPTR=f_ptr_colname, shape=(/size_name/))
        do i=1, size_name
            f_colname(i:i)  = f_ptr_colname(i)
        enddo
        string = f_colname(1:i-1)
    end function c_to_f_string


    function search_and_replace(this,in_str,old,new) result(out_str)

        implicit none
        class(odb2_dbase), intent(inout)    :: this
        character(len=*), intent(in)        :: in_str
        character(len=*), intent(in)        :: old
        character(len=*), intent(in)        :: new
        character(len=long_strlen)          :: out_str
        integer(kind=jpin)                  :: i,len_old, len_new

        len_old = len_trim(old)
        len_new = len_trim(new)

        i = index(in_str,old(:len_old))
        out_str = in_str(:i-1) // new(:len_new) // in_str(i+len_old:)

    end function search_and_replace

    function read_sql_string_from_file(this,sql_filename) result(sql_str)
        ! A utility to read the contents of a file into a string
        ! Ideally, this will not be needed once odb_api interface allows you to pass in the SQL file path directly
        class(odb2_dbase), intent(in)       :: this
        character(len=*), intent(in)        :: sql_filename
        character(len=strlen)               :: sql_str
        integer(kind=jpin)                  :: file_unit
        integer(kind=jpin)                  :: rc
        integer(kind=jpin)                  :: i 

        open(newunit=file_unit,file=trim(sql_filename),iostat=rc,status="old")
        if(rc /= 0)then
          write(0,*) 'ERROR : opening SQL file : ',trim(sql_filename)
          call ifsobs_abort()
        endif
        read(file_unit,'(a)') sql_str
        close(file_unit)

        ! Trim off any trailing ';'
        i = index(sql_str,';')
        if(i == 0)then
            i = len_trim(sql_str)
        else
            i = i -1
        endif
        sql_str = sql_str(:i)

    end function read_sql_string_from_file

    subroutine insert_filename_into_sql(this,sql_str,filename)
        class(odb2_dbase), intent(in)       :: this
        character(len=*), intent(inout)     :: sql_str
        character(len=*), intent(in)        :: filename
        integer(kind=jpin)                  :: i

        i = index(sql_str,'where ')
        if(i==0) i = index(sql_str,'WHERE ') ! TODO: make robust to all changes of case
        if(i==0) i = len_trim(sql_str)+1
        sql_str = sql_str(:i-1) // ' from "'//trim(filename) // '" ' // sql_str(i:len_trim(sql_str)) // ';'

    end subroutine insert_filename_into_sql

    subroutine odb2_destroy(this)
        class(odb2_dbase), intent(inout)    :: this

        if(allocated(this%local_pool_ids))  deallocate(this%local_pool_ids)
        if(allocated(this%global_pool_map)) deallocate(this%global_pool_map)
        if(allocated(this%partition_nrows)) deallocate(this%partition_nrows)

        this%handle        = ODB_INT_MDI
        this%filename      = ""
        this%npools        = 1
        this%nlocal_pools  = 1

        call this%partition_info%finalize()

    end subroutine odb2_destroy

#endif
end module odb2_dbase_mod

