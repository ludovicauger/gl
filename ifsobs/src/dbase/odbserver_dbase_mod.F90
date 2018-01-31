module odbserver_dbase_mod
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

    type, extends(dbase)    :: odbserver_dbase
        type(C_PTR)                        :: handle_ptr        
        type(C_PTR)                        :: odb_it        
        integer(kind=jpin)                 :: nrows_in_file = 0
        integer(kind=jpin)                 :: ncols_in_file = 0
        integer(kind=jpin), allocatable    :: partition_nrows(:)
    contains
        procedure, pass(this)              :: open   => odbserver_open
        procedure, pass(this)              :: close  => odbserver_close
        procedure, pass(this)              :: export => odbserver_export
        procedure, pass(this)              :: import => odbserver_import
        procedure, pass(this)              :: select => odbserver_select
        procedure, pass(this)              :: put    => odbserver_put
        procedure                          :: select_data
        procedure, private                 :: get_column_names
        procedure, private                 :: get_column_types
        procedure, private                 :: find_bitfield_members
        procedure, private                 :: setup_columns
        procedure, private                 :: extract_nth_from_delimited_str
        procedure, private                 :: stage
        procedure, private                 :: is_server
        procedure, private                 :: server_side_count
        procedure, private                 :: search_and_replace
        procedure, pass(this)              :: destroy => odbserver_destroy
    end type odbserver_dbase

contains

    function odbserver_open(this,filename,rw,npools) result(rc)
        implicit none
        class(odbserver_dbase), intent(inout)            :: this
        character(len=*), intent(in)                :: filename
        character(len=*), intent(in)                :: rw
        integer(kind=jpin), intent(in), optional    :: npools
        integer(kind=jpin)                          :: rc
        character(kind=C_CHAR, len=strlen)          :: config = C_NULL_CHAR
        integer(kind=C_INT)                         :: cerr
        real(kind=jprl)                             :: zhook

        call dr_hook('odbserver_dbase - open',0,zhook)
        if(present(npools)) this%npools = npools

        write(0,*) "DEPRACATION WARNING: odbserver_dbase is deprecated."
        write(0,*) "  Please do not use in new developments."

        ! Initialize odb_api
        call odb_start()
        select case(rw(1:1))
            case("r","R")
                this%readonly = .true.
                this%handle_ptr = odb_read_new(config, cerr)
            case("w","W","n","N")
                this%readonly = .false.
                this%handle_ptr = odb_write_new(config, cerr)
        end select
        this%filename = trim(filename)

        ! If we are accessing odb server, then STAGE the data first
        if(this%is_server())then
           if(allocated(this%partition_nrows)) deallocate(this%partition_nrows)
           allocate(this%partition_nrows(this%npools))
           this%partition_nrows(:) = -1
           if(this%procid == 1)then
              ! Run the STAGE request on odb server
              rc = this%stage() 
           endif
           ! Broadcast number of rows in each partition... also acts as a barrier
           call mpl_broadcast(this%partition_nrows, kroot=1, ktag=5555, cdstring='ODB2_OPEN')

        endif

        ! TODO: provide a meaningful %handle (not %handle_ptr) for your dbase
        this%handle = 1

        this%inuse = .true.
        call this%calc_local_poolids()
        rc = cerr

        call dr_hook('odbserver_dbase - open',1,zhook)

    end function odbserver_open

    function odbserver_close(this, save) result(rc)
        implicit none
        class(odbserver_dbase), intent(inout)   :: this
        logical, intent(in), optional      :: save  ! dummy
        integer(kind=jpin)                 :: rc
        integer(kind=C_INT)                :: cerr

        select case(this%readonly)
            case(.true.)
                cerr = odb_read_delete(this%handle_ptr)
            case(.false.)
                cerr = odb_write_delete(this%handle_ptr)
        end select

        this%filename   = ""
        this%inuse      = .false.
        this%odb_it     = C_NULL_PTR
        this%handle_ptr = C_NULL_PTR

        rc = 0

    end function odbserver_close

    function odbserver_export(this,view,poolno,root) result(rc)
        class(odbserver_dbase),intent(inout)           :: this
        class(abstract_dbase_view),intent(inout)  :: view
        integer(kind=jpin), intent(in),optional   :: poolno
        character(len=*),intent(in),optional      :: root   ! dummy
        character(kind=C_CHAR, len=long_strlen)   :: c_filename, c_sql
        character(len=long_strlen)                :: filename_this_pool
        integer(kind=C_INT)                       :: cerr, c_nrows, newdataset
        integer(kind=jpin)                        :: i,rc
        real(kind=C_DOUBLE), dimension(:), allocatable :: one_row
        character(len=6)                          :: tmp_pool_str
        real(kind=jprl)                           :: zhook

        call dr_hook('odbserver_dbase - export',0,zhook)

        c_filename = trim(this%filename)

        ! Fill in pool number to filename if necessary
        if(present(poolno))then

            ! If using odb server then fill in verb and npools to the server request
            if(this%is_server())then
               c_filename = trim(this%filename)

               c_filename = this%search_and_replace(c_filename, "{verb}","retrieve")
               write(tmp_pool_str,'(I6)') this%npools
               c_filename = this%search_and_replace(c_filename, "{n_parts}",trim(tmp_pool_str))

               ! Add in part_number = poolid to the server request
               write(tmp_pool_str,'(I6)') poolno-1
               c_filename = trim(c_filename) // ",part_number=" // adjustl(tmp_pool_str)

            else
               if(this%npools>1)then
                  filename_this_pool = this%expand_filename_from_template(poolno)
                  c_filename = trim(filename_this_pool)
               else
                  c_filename = trim(this%filename)
               endif
            endif
        else
            if(this%npools>1)then
               write(0,*) "USER ERROR : odbserver_dbase_mod % odb2_export "
               write(0,*) "             Please specify poolno in call to %export()"
               call ifsobs_abort()
            else
               c_filename = trim(this%filename)
            endif
        endif

        ! Insert filename into SQL query
        c_sql = 'select * from  "'//trim(c_filename)//'";'//achar(0)
        c_filename = trim(c_filename)//achar(0)

        if(.not.this%inuse)then
            write(0,*) 'ERROR : odbserver_dbase_mod  %export : User error attempting to %export a view from a database which has not yet been opened.'
            write(0,*) '        Please check your code and make sure %open is called before %export.'
            call ifsobs_abort()
        endif

        ! Count the number of rows in the file
        if(this%is_server())then
            ! If this is a server based request, then nrows per partition should already be known from the STAGE request
            if(.not.allocated(this%partition_nrows))then
               write(0,*) 'ERROR: odbserver_dbase % export : something has gone wrong as nrows per partition has not been setup during the STAGE request.'
               call ifsobs_abort()
            endif
            c_nrows = this%partition_nrows(poolno)
        else
            c_nrows = odb_count(c_filename)  
        endif

        this%nrows_in_file = int(c_nrows)
        view%nrows = int(c_nrows)

        if(view%nrows>0)then
          ! Setup the odb iterator
          this%odb_it = odb_select_iterator_new(this%handle_ptr, c_sql, cerr)

          if(int(cerr) /= 0)then
              write(0,*) 'Error : odbserver_dbase_mod %export : error opening odb2 file : ',trim(c_filename),' return code : ',cerr
              call ifsobs_abort()
          endif

          ! Extract column info
          call this%get_column_names(view)
          call this%get_column_types(view)
          call view%postproc_columns()

          ! Fill the data array
          allocate(view%data(view%nrows,0:view%ncols))
          allocate(one_row(0:view%ncols-1))
          i=1
          do
            one_row(:) = ODB_MDI
            cerr = odb_select_get_next_row(this%odb_it, view%ncols,  one_row, newdataset)
            if ( cerr /= 0) exit
            view%data(i,1:view%ncols) = one_row(0:view%ncols-1)
            i = i + 1
          enddo
          deallocate(one_row)
          cerr = odb_select_iterator_delete(this%odb_it)

        endif

        view%primary_key = this%primary_key

        rc = view%nrows
        call dr_hook('odbserver_dbase - export',1,zhook)

    end function odbserver_export


    function odbserver_import(this,view,poolno) result(rc)
        class(odbserver_dbase),intent(inout)         :: this
        class(abstract_dbase_view),intent(in)   :: view
        integer(kind=jpin), intent(in),optional :: poolno ! dummy
        integer(kind=jpin)                      :: rc
        real(kind=C_DOUBLE), allocatable        :: one_row(:)
        integer(kind=C_INT)                     :: cerr,cncols
        character(kind=C_CHAR, len=strlen)      :: c_filename
        character(len=strlen)                   :: filename_this_pool
        integer(kind=4)                         :: i
        real(kind=jprl)                         :: zhook

        call dr_hook('odbserver_dbase - import',0,zhook)

        if(.not.this%inuse)then
            write(0,*) 'ERROR : odbserver_dbase_mod  %import : User error attempting to %import a view into a database which has not yet been opened.'
            write(0,*) '        Please check your code and make sure %open is called before %import.'
            call ifsobs_abort()
        endif

        if(this%readonly)then
            write(0,*) 'ERROR: odbserver_dbase_mod %import : attempting to modify data in an odb2 database that was opening as readonly'
            write(0,*) '   db file : ',trim(this%filename)
            call ifsobs_abort()
        endif

        if(present(poolno).and.(this%npools>1))then
            filename_this_pool = this%expand_filename_from_template(poolno)
            c_filename = trim(filename_this_pool)//achar(0)
        else
            c_filename = trim(this%filename)//achar(0)
        endif

        this%odb_it = odb_write_iterator_new(this%handle_ptr, trim(c_filename), cerr)

        if(int(cerr) /= 0)then
            write(0,*) 'Error : odbserver_dbase_mod %import : error opening odb2 file :',trim(this%filename),' return code : ',cerr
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

        rc = view%nrows

        ! Tidy up
        deallocate(one_row)
        call dr_hook('odbserver_dbase - import',1,zhook)

    end function odbserver_import

    function odbserver_select(this,viewname,view,poolno,params_ll) result(rc)
        ! Reads SQL query from a file (viewname)
        ! Runs the SQL query on the database, returning the data in a dbase_view object.
        !
        ! Note : This is really just a placeholder function, until the odb_api fortran bindings have been extended to allow the filename and sql to be passed in separately.
        class(odbserver_dbase),intent(inout)               :: this
        character(len=*), intent(in)                  :: viewname
        class(abstract_dbase_view), intent(out)       :: view
        integer(kind=jpin), intent(in), OPTIONAL      :: poolno
        class(ll),intent(in),OPTIONAL                 :: params_ll ! linked list of key value pairs for parameterised variables
        integer(kind=jpin)                            :: rc
        integer(kind=jpin)                            :: file_unit,i
        character(len=strlen)                         :: sql_filename
        character(len=strlen)                         :: actual_filename
        character(len=long_strlen)                    :: sql_str

        sql_filename = trim(viewname)//".sql"   ! implemented this way for consistency with odb1_dbase%select but this whole routine needs a re-think

        view%view_name = trim(viewname)

        ! Read SQL query from file (TODO: ideally use odb_api read sql from file if this gets added to Fortran bindings)
        open(newunit=file_unit,file=trim(sql_filename),iostat=rc,status="old")
        if(rc /= 0)then
          write(0,*) 'ERROR : opening SQL file : ',trim(sql_filename)
          call ifsobs_abort() 
        endif
        read(file_unit,'(a)') sql_str
        close(file_unit)

        ! Expand filename to inclulde poolno in template if required
        if(present(poolno).and.(this%npools>1))then
            actual_filename = this%expand_filename_from_template(poolno)
        else
            actual_filename = this%filename
        endif

        ! Trim off any trailing ';'
        i = index(sql_str,';')
        if(i == 0)then
            i = len_trim(sql_str)
        else
            i = i -1
        endif
        sql_str = sql_str(:i)

        ! Insert filename into SQL statement (TODO: only until we have another way of passing in filename through odb_api Fortran bindings)
        i = index(sql_str,'where ')
        if(i==0) i = index(sql_str,'WHERE ') ! TODO: make robust to all changes of case

        if(i==0) i = len_trim(sql_str)+1
        sql_str = sql_str(:i-1) // ' from "'//trim(actual_filename) // '" ' // sql_str(i:len_trim(sql_str)) // ';'

        ! Run the SQL query
        rc = this%select_data(sql_str,view,poolno)

    end function odbserver_select


    function select_data(this,sql,view,poolno) result(rc)
        class(odbserver_dbase),intent(inout)          :: this
        character(len=*),intent(in)              :: sql
        class(abstract_dbase_view),intent(inout) :: view
        integer(kind=jpin), optional             :: poolno
        character(kind=C_CHAR, len=strlen)       :: c_filename
        character(len=strlen)                    :: filename_this_pool
        character(kind=C_CHAR, len=long_strlen)  :: c_sql
        integer(kind=C_INT)                      :: cerr, c_nrows, newdataset
        integer(kind=jpin)                       :: i,rc
        real(kind=jprl),allocatable              :: tmp_data(:,:)
        real(kind=C_DOUBLE), dimension(:), allocatable :: one_row
        real(kind=jprl)                          :: zhook

        call dr_hook('odbserver_dbase - select_data',0,zhook)

        if(.not.this%inuse)then
            write(0,*) 'ERROR : odbserver_dbase_mod  %select_data : User error attempting to %select_data into a view from a database which has not yet been opened.'
            write(0,*) '        Please check your code and make sure %open is called before %select_data.'
            call ifsobs_abort()
        endif

        if(present(poolno).and.(this%npools>1))then
            filename_this_pool = this%expand_filename_from_template(poolno)
            c_filename = trim(filename_this_pool)//achar(0)
        else
            c_filename = trim(this%filename)//achar(0)
        endif

        ! Setup the odb handle and iterator
        c_sql = trim(sql)//achar(0)
        this%odb_it = odb_select_iterator_new(this%handle_ptr, c_sql, cerr)
        if(int(cerr) /= 0)then
            write(0,*) 'Error : odbserver_dbase_mod %select_data : error opening odb2 file :',trim(this%filename),' return code : ',cerr
            call ifsobs_abort()
        endif

        ! Count the number of rows in the file (this is the maximum number of rows that can be returned from the "select")
        if(this%is_server())then
!        if(c_filename(1:4) == "mars")then
            !TODO: Make this work with STAGE request output
            c_nrows = this%server_side_count(this%filename)
        else
            c_nrows = odb_count(c_filename)
        endif

        this%nrows_in_file = int(c_nrows)

        ! Extract column info
        call this%get_column_names(view)
        call this%get_column_types(view)
        call view%postproc_columns()

        ! Allocate temporary data array with maximum number of rows possible from the query
        allocate(tmp_data(this%nrows_in_file,0:view%ncols))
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

        rc = view%nrows

        call dr_hook('odbserver_dbase - select_data',1,zhook)

    end function select_data

    function odbserver_put(this,view,poolno) result(rc)
        class(odbserver_dbase),intent(inout)          :: this
        class(abstract_dbase_view),intent(inout)      :: view
        integer(kind=jpin), intent(in),OPTIONAL       :: poolno
        integer(kind=jpin)                            :: rc
        
        write(0,*) 'NOT IMPLEMENTED : odbserver_dbase%put'
        rc = 1

    end function odbserver_put

    subroutine setup_columns(this,view)
        ! Extracts column info (name and type) from ODB1 view.
        ! Sets up equivalent odb2 columns in the odb_it iterator.

        class(odbserver_dbase), intent(inout)          :: this
        class(abstract_dbase_view), intent(in)         :: view
        integer(kind=jpin)                             :: i,j               ! Some counters
        integer(kind=C_INT)                            :: cerr, ci
        character(kind=C_CHAR, len=long_strlen)        :: ccolname,cbitnames,cbitlens
        character(len=strlen)                          :: nbits

        cerr = odb_write_set_no_of_columns(this%odb_it, view%ncols)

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
        class(odbserver_dbase),intent(inout)      :: this
        class(abstract_dbase_view),intent(inout)  :: view
        integer(kind=C_INT)                       :: cerr, c_ncols
        integer(kind=jpin)                        :: i
        integer(kind=jpin)                        :: rc
        type(C_PTR)                               :: ptr_colname
        integer(kind=C_INT)                       :: size_name
        real(kind=jprl)                           :: zhook

        call dr_hook('odbserver_dbase - get_column_names',0,zhook)

        if(view%ncols == 0)then
            cerr = odb_select_get_no_of_columns(this%odb_it, c_ncols)
            view%ncols = int(c_ncols)
        endif
        rc = view%set_ncols(view%ncols)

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

        call dr_hook('odbserver_dbase - get_column_names',1,zhook)

    end subroutine get_column_names

    subroutine get_column_types(this,view)
        class(odbserver_dbase),intent(inout)     :: this
        class(abstract_dbase_view),intent(inout) :: view
        integer(kind=C_INT)                      :: cerr, c_ncols, c_itype
        integer(kind=jpin)                       :: i, rc
        real(kind=jprl)                          :: zhook

        call dr_hook('odbserver_dbase - get_column_types',0,zhook)

        if(view%ncols == 0)then
            cerr = odb_select_get_no_of_columns(this%odb_it, c_ncols)
            view%ncols = int(c_ncols)
        endif

        if(.not.allocated(view%columns)) rc = view%set_ncols(view%ncols)
        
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

            if (view%columns(i)%data_type == ODB_TYPE_BITFIELD)then
                view%columns(i)%bitfield_meta%name = view%columns(i)%name
                call this%find_bitfield_members(i,view%columns(i)%bitfield_meta)
            endif

        enddo

        call dr_hook('odbserver_dbase - get_column_types',1,zhook)

    end subroutine get_column_types

    subroutine find_bitfield_members(this,i,this_bitfield)

        class(odbserver_dbase), intent(in)  :: this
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
        class(odbserver_dbase),intent(in)           :: this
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

    function stage(this) result(i)
        class(odbserver_dbase), intent(inout)                    :: this
        integer(kind=jpin)                                  :: i
        character(len=long_strlen)                          :: filename
        character(kind=C_CHAR, len=long_strlen)             :: c_sql
        integer(kind=C_INT)                                 :: cerr
        type(C_PTR)                                         :: odb_it
        real(kind=C_DOUBLE), dimension(:), allocatable      :: one_row
        integer(kind=C_INT)                                 :: newdataset
        character(len=10)                                   :: npools_str

        ! Construct the STAGE request filling in {verb} and {n_parts}
        filename = this%search_and_replace(this%filename,"{verb}","stage")
        write(npools_str,'(I10)') this%npools
        filename = this%search_and_replace(filename,"{n_parts}",adjustl(npools_str))

        ! Construct SQL to run
        c_sql = 'select partition_number,number_of_rows from "'//trim(filename)//'";'//achar(0)

        odb_it = odb_select_iterator_new(this%handle_ptr, c_sql, cerr);

        if(int(cerr) /= 0)then
            write(0,*) 'Error : odbserver_dbase_mod %stage : error code : ',cerr
            call ifsobs_abort()
        endif

        ! Iterate through output from STAGE request
        allocate(one_row(2))
        cerr=0
        i=1
        do
           cerr = odb_select_get_next_row(odb_it, 2, one_row, newdataset)
           if ( cerr /= 0) exit
           ! Store how many rows in each partition
           this%partition_nrows(i) = one_row(2)
           i = i + 1
        enddo
        deallocate(one_row)
        cerr = odb_select_iterator_delete(odb_it)

    end function stage

    function is_server(this)
       class(odbserver_dbase), intent(in)                        :: this
       logical                                              :: is_server

       is_server = ((this%filename(1:4) == "mars").or.(this%filename(1:4) == "MARS").or.(this%filename(1:5) == "local").or.(this%filename(1:5) == "LOCAL"))

    end function is_server

    function server_side_count(this,filename) result(nrows)
        ! Asks odb server to count the number of rows
        class(odbserver_dbase), intent(in)                       :: this
        character(len=long_strlen), intent(in)              :: filename
        integer(kind=jpin)                                  :: nrows
        character(kind=C_CHAR, len=long_strlen)             :: c_sql
        integer(kind=C_INT)                                 :: cerr, c_ncolumns
        type(C_PTR)                                         :: odb_it
        real(kind=C_DOUBLE), dimension(:), allocatable      :: one_row
        integer(kind=C_INT)                                 :: newdataset

        ! Construct SQL to run
        c_sql = 'select * from "'//trim(filename)//', server_side=(function,of=source,_=(sql,filter=\"select count(*)\",target=(temporary_file)))";'//achar(0)
!         c_sql = 'select * from "'//trim(filename)//'";'//achar(0)

        odb_it = odb_select_iterator_new(this%handle_ptr, c_sql, cerr);

        if(int(cerr) /= 0)then
            write(0,*) 'Error : odbserver_dbase_mod %server_side_count : error code : ',cerr
            call ifsobs_abort()
        endif
        
        cerr = odb_select_get_no_of_columns(odb_it, c_ncolumns)
        if (cerr /=0) STOP 1

        nrows = -1 ! Unset
        allocate(one_row(1))
        cerr=0
        do 
           cerr = odb_select_get_next_row(odb_it, 1, one_row, newdataset)
           if ( cerr /= 0) exit
           nrows = one_row(1)
        enddo
        deallocate(one_row)
        cerr = odb_select_iterator_delete(odb_it)

    end function server_side_count

    function search_and_replace(this,in_str,old,new) result(out_str)

        implicit none
        class(odbserver_dbase), intent(inout)    :: this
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


    subroutine odbserver_destroy(this)
        class(odbserver_dbase), intent(inout)                    :: this

        if(allocated(this%local_pool_ids))  deallocate(this%local_pool_ids)
        if(allocated(this%global_pool_map)) deallocate(this%global_pool_map)
        if(allocated(this%partition_nrows)) deallocate(this%partition_nrows)

        this%handle        = ODB_INT_MDI
        this%nrows_in_file = 0
        this%ncols_in_file = 0
        this%filename      = ""
        this%npools        = 1
        this%nlocal_pools  = 1

        call this%partition_info%finalize()

    end subroutine odbserver_destroy

#endif
end module odbserver_dbase_mod

