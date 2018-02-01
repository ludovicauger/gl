module dbase_view_mod
    use ifsobs_abort_mod
    use dbase_kinds_mod
    use hash_map_mod
    use bitfield_mod
    use column_mod
    use yomhook   ,only : lhook, dr_hook
    use ll_mod, only : ll, ll_it, ll_node
 
    implicit none
    private

    type realptr
        ! Allows an array of pointers (used in schema specific dbase_view_ifs)
        real(kind=jprl), dimension(:), pointer :: p => null()
    end type realptr

    type ijxy_container !TODO: move to utilities_mod
        ! A useful container
        integer(kind=jpin)  :: i = INT_MDI
        integer(kind=jpin)  :: j = INT_MDI
        real(kind=jprl)     :: x = ODB_REAL_MDI
        real(kind=jprl)     :: y = ODB_REAL_MDI
    end type ijxy_container

    type allocatable_container ! move to utilities_mod
        ! A useful container for allocatable arrays
        integer(kind=jpin), allocatable :: intarr(:)
        real(kind=jprl), allocatable    :: realarr(:)
    end type allocatable_container

    type column_meta
        integer(kind=jpin)                  :: ncols
        character(len=strlen), allocatable  :: colnames(:)
        integer(kind=jpin), allocatable     :: coltypes(:)
        type(bitfield), allocatable         :: bitfields(:)
    end type column_meta

    type, abstract :: abstract_dbase_view
        !! Encapsulates observational data from a database assuming an ODB-like data model e.g. ODB-types and schema (<column_name>@<table_name>)
        integer(kind=jpin)                  :: handle       = -1            !! View handle
        character(len=strlen)               :: view_name    = ""            !! Name of the view e.g. name of the SQL query which generated it, or table name
        character(len=strlen)               :: primary_key  = "seqno@hdr"   !! Name of primary key column
        real(kind=jprl), allocatable        :: data(:,:)                    !! Data cast as floating point values [rows,columns]
        integer(kind=jpin)                  :: nrows        = 0             !! Number of rows
        integer(kind=jpin)                  :: ncols        = 0             !! Number of columns
        type(column), allocatable           :: columns(:)                   !! Array of column objects (containing column meta-data and potentially data)
        integer(kind=jpin)                  :: ntables      = 0             !! Number of distinct tables that have columns in this view
        character(len=strlen), allocatable  :: tables(:)                    !! Array of names of distinct tables, for which there are columns in this view
        type(hash_map),private              :: col_index_hash               !! Hash map to store column indices in view: e.g.  'obsvalue@body' => index 2
        integer(kind=jpin)                  :: nreports     = INT_MDI       !! Number of reports (as identified by primary_key)
        integer(kind=jpin)                  :: max_datum_per_report         !! Maximum number of datum in any single report
        integer(kind=jpin), allocatable     :: report_number(:)             !! Array containing which report any given row is associated with
        integer(kind=jpin), allocatable     :: datum_number_in_report(:)    !! Array containing the number of rows since the start of the current report
        integer(kind=jpin), allocatable     :: report_start_row(:)          !! Array containing starting row for a specified report
        integer(kind=jpin), allocatable     :: report_end_row(:)            !! Array containing ending row for a specified report
    contains
        procedure, public                   :: get_nrows
        procedure, public                   :: set_nrows
        procedure, public                   :: get_ncols
        procedure, public                   :: set_ncols
        procedure, public                   :: get_value
        procedure, public                   :: set_value
        procedure, public                   :: set_colnames
        procedure, public                   :: get_colnames
        procedure, public                   :: set_coltypes
        procedure, public                   :: get_coltypes
        procedure, public                   :: copy_column_int
        procedure, public                   :: copy_column_real
        procedure, public                   :: get_column_index
        procedure, public                   :: get_column_ptr
        procedure, public                   :: postproc_columns
        procedure, public                   :: fill_2d_int
        procedure, public                   :: fill_2d_real
        generic,   public                   :: fill_2d => fill_2d_int, fill_2d_real
        procedure, public                   :: get_values_1d
        procedure, public                   :: get_values_2d
        generic,   public                   :: get_values => get_values_1d, get_values_2d
        procedure, public                   :: set_values_1d
        procedure, public                   :: set_values_2d
        generic,   public                   :: set_values => set_values_1d, set_values_2d
        procedure, public                   :: subset
        procedure, public                   :: cat
        procedure, public                   :: merge
        procedure, public                   :: create_subview_for_table
        procedure, public                   :: find_common_column_idx
        procedure, public                   :: copy_common_columns_from
        procedure, public                   :: copy_rows_from
        procedure, public                   :: trim_mdi
        procedure, public                   :: trim_links
        procedure, public                   :: fill_mdi
        procedure, public                   :: print_summary
        procedure, public                   :: setup_report_indices
        procedure, private                  :: setup_distinct_table_info
        procedure, private                  :: setup_colid_hashmap
        procedure, private                  :: setup_column_tables
        procedure, public                   :: transfer_data_to_columns
        procedure, public                   :: transfer_data_from_columns
        procedure, public                   :: compress => compress_dbase_view
        procedure, public                   :: decompress => decompress_dbase_view
        procedure, public                   :: serialize => serialize_dbase_view
        procedure, public                   :: deserialize => deserialize_dbase_view
        procedure, public                   :: copy_column_meta_from
        procedure, public                   :: reset_pk
        procedure, public                   :: dbase_view_equal
        generic,   public                   :: operator(==) => dbase_view_equal
        procedure, public                   :: copy_dbase_view
        generic,   public                   :: assignment(=) => copy_dbase_view
        procedure, public                   :: destroy => destroy_dbase_view ! or final :: ?
    end type abstract_dbase_view

    type, extends(abstract_dbase_view) ::  dbase_view
      ! Vanilla dbase_view while still allowing application specific extensibility via abstract_dbase_view
    end type dbase_view
     
   public :: dbase_view, abstract_dbase_view, bitfield, bit, column_meta, pack_string_into_real, unpack_string_from_real, column_data_container, column

contains

    function get_nrows(this) result(nrows)
        !! Return the number of rows in the view
        !! Example:
        !!   n = myview%get_nrows()
        class(abstract_dbase_view), intent(in)              :: this
        integer(kind=jpin)                                  :: nrows  !! Number of rows

        nrows = this%nrows
    end function get_nrows

    function get_ncols(this) result(ncols)
        !! Return the number of columns in the view
        !! Example:
        !!   n = myview%get_ncols()
        class(abstract_dbase_view), intent(in)              :: this
        integer(kind=jpin)                                  :: ncols  !! Number of columns

        ncols = this%ncols
    end function get_ncols

    function set_nrows(this,nrows) result(rc)
        !! Set the number of rows in the view.
        !! Example:
        !!   rc = myview%set_nrows(25)
        !!
        !!  Note: If the %data array has previously been allocated then it is deallocated so that it is not inconsistent with the nrows description. 
        !!        If number of columns has already been specified then the data array is allocated with [nrows,ncols].
        class(abstract_dbase_view), intent(inout)           :: this
        integer(kind=jpin), intent(in)                      :: nrows  !! Number of rows
        integer(kind=jpin)                                  :: rc     !! Return code

        rc = 0
        this%nrows = nrows

        if(allocated(this%data)) deallocate(this%data)

        if((this%nrows /= 0).and.(this%ncols /= 0)) allocate(this%data(this%nrows,this%ncols))
     
    end function set_nrows

    function set_ncols(this,ncols) result(rc)
        !! Set the number of columns in the view.
        !! Example:
        !!
        !!   rc = myview%set_ncols(25)
        !!
        !!  Note: If the %data array has previously been allocated then it is deallocated so that it is not inconsistent with the ncols description. 
        !!        If number of rows has already been specified then the data array is allocated with [nrows,ncols].
        !!

        class(abstract_dbase_view), intent(inout)           :: this
        integer(kind=jpin), intent(in)                      :: ncols  !! Number of columns
        integer(kind=jpin)                                  :: rc     !! Return code

        rc = 0
        this%ncols = ncols

        if(allocated(this%columns))then
           write(0,*) "ERROR : dbase_view_mod % set_ncols()"
           write(0,*) "        User has requested to set ncols : ",ncols
           write(0,*) "        But this view already has ncols : ",this%ncols
           write(0,*) "        Please check your code."
           call ifsobs_abort()
        endif
        allocate(this%columns(ncols))

    end function set_ncols


    function get_value(this,colname,row,icol) result(value)
        !! Extracts single value from %data array for the requested column, at the specified row index.
        !! Example:
        !!
        !!   Using column name:   ! WARNING: this method can be slow so don't use in performance critical loops
        !!      myval = myview%get_value("obsvalue@body",3)
        !!
        !!   Using column index:  ! This method is much faster than using the column name example above.
        !!      idx = myview%get_column_index("obsvalue@body")   ! Get column index outside loop
        !!      do i=1,myview%get_nrows()
        !!        myval = myview%get_value("",3,icol=idx)        ! Get value of obsvalue@body using column index
        !!      enddo                                            ! Note: colname is ignored if icol is specified.
        class(abstract_dbase_view), intent(in)              :: this
        character(len=*), intent(in)               :: colname    !! Name of column
        integer(kind=jpin), intent(in)             :: row        !! Row index
        integer(kind=jpin), intent(in),optional    :: icol       !! Column index (if already known)
        real(kind=jprl)                            :: value      !! Returned data value at requested row and column
        integer(kind=jpin)                         :: col_idx

        value = ODB_REAL_MDI

        if(present(icol))then
            col_idx = icol
        else
            col_idx = this%get_column_index(colname)
        endif

        value = this%data(row,col_idx)

    end function get_value

    function set_value(this,colname,row,value,icol) result(rc)
        !! Sets single value in the %data array for the requested row and column.
        !! Example:
        !!   rc = myview%set_value("obsvalue@body",3,myval)
        !!     or
        !!   rc = myview%set_value("",3,myval,icol=2)
        class(abstract_dbase_view), intent(inout)           :: this
        character(len=*), intent(in)               :: colname   !! Name of column
        integer(kind=jpin), intent(in)             :: row       !! Row index
        real(kind=jprl), intent(in)                :: value     !! Data value
        integer(kind=jpin), intent(in),optional    :: icol      !! Column index (if already known)
        integer(kind=jpin)                         :: rc        !! Return code
        integer(kind=jpin)                         :: col_idx
    
        if(present(icol))then
            col_idx = icol
        else
            col_idx = this%get_column_index(colname)
        endif
        this%data(row,col_idx) = value

        rc = 1

    end function set_value

    subroutine get_colnames(this, out_colnames)
        !! Get array containing names of all columns in the view.
        !! Example:
        !!   call myview%get_colnames(names)
        class(abstract_dbase_view), intent(in)           :: this
        character(len=strlen), allocatable, intent(out)  :: out_colnames(:)  !! Array of column names
        integer(kind=jpin)                               :: i

        if(this%ncols == 0) return

        if(.not.allocated(this%columns))then
           write(0,*) 'ERROR: dbase_view_mod %get_colnames()'
           write(0,*) '       Columns have not yet been initialized in this view.'
           write(0,*) '       Please check your code.'
           call ifsobs_abort()
        endif

        if(size(this%columns,dim=1) /= this%ncols)then
           write(0,*) 'ERROR: dbase_view_mod %get_coltypes()'
           write(0,*) '       Inconsistency between view %ncols and size of columns(:) array'
           write(0,*) '       Please check your code.'
           call ifsobs_abort()
        endif

        allocate(out_colnames(this%ncols))
        do i=1,this%ncols
          out_colnames(i) = this%columns(i)%name
        enddo
        
    end subroutine get_colnames

    subroutine get_coltypes(this,out_coltypes)
        !! Get array describing types of all columns in the view. Types are specified using the parameters in dbase_kinds_mod.
        !! Example:
        !!   types(:) = myview%get_coltypes()
        class(abstract_dbase_view), intent(in)        :: this
        integer(kind=jpin), allocatable, intent(out)  :: out_coltypes(:)  !! Array describing column types
        integer(kind=jpin)                            :: i

        if(this%ncols == 0) return

        allocate(out_coltypes(this%ncols))
        if(.not.allocated(this%columns))then
           write(0,*) 'ERROR: dbase_view_mod %get_coltypes()'
           write(0,*) '       Columns have not yet been initialized in this view.'
           write(0,*) '       Please check your code.'
           call ifsobs_abort()
        endif

        if(size(this%columns,dim=1) /= this%ncols)then
           write(0,*) 'ERROR: dbase_view_mod %get_coltypes()'
           write(0,*) '       Inconsistency between view %ncols and size of columns(:) array'
           write(0,*) '       Please check your code.'
           call ifsobs_abort()
        endif

        do i=1,this%ncols
           out_coltypes(i) = this%columns(i)%data_type
        enddo

    end subroutine get_coltypes


    function set_colnames(this,in_colnames) result(rc)
        !! Set the names of all columns in the view.
        !! Example:
        !!  Note: If %ncols has previously been set and is inconsistent with the input column names, it will abort.
        !!        If %ncols has not been set, then it will be set here for consistency.
        !! 
        !!  allocate(colnames(4))
        !!  colnames(1) = "seqno@hdr"
        !!  colnames(2) = "lat@hdr"
        !!  colnames(3) = "lon@hdr"
        !!  colnames(4) = "obsvalue@body"
        !!
        !!  rc = myview%set_colnames(colnames)
        class(abstract_dbase_view), intent(inout)  :: this
        character(len=*), intent(in)               :: in_colnames(:)   !! Array of column names
        integer(kind=jpin)                         :: rc               !! Return code (number of columns in view)
        integer(kind=jpin)                         :: ncols
        integer(kind=jpin)                         :: i

        ncols = size(in_colnames,dim=1)

        ! Consistency check
        if((this%ncols /= 0).and.(this%ncols /= ncols))then
           write(0,*) 'ERROR: dbase_view_mod %set_colnames()'
           write(0,*) '       The dimension of the colnames array provided to set_colnames()'
           write(0,*) '       was different to the number of columns already set in the view.'
           write(0,*) '       view %ncols       : ',this%ncols
           write(0,*) '       size(in_colnames) : ',ncols
           call ifsobs_abort()
        endif

        if(allocated(this%columns) .and. size(this%columns,dim=1) /= ncols)then
           write(0,*) 'ERROR: dbase_view_mod %set_colnames()'
           write(0,*) '       dbase_view%columns has previously been allocated to size      : ',size(this%columns,dim=1)
           write(0,*) '       This is inconsistent with the number of column names provided : ',ncols
           call ifsobs_abort()
        endif
        
        ! Set this%ncols if not yet set
        if(.not.allocated(this%columns)) rc = this%set_ncols(ncols)

        ! Copy the colnames into the view
        do i=1,ncols
           this%columns(i)%name = trim(in_colnames(i))
        enddo

        ! Post-process column metadata
        call this%postproc_columns()

        rc = this%ncols

    end function set_colnames


    function set_coltypes(this,in_coltypes) result(rc)
        !! Set the types of all columns in the view (using type parameters in dbase_kinds_mod).
        !! Example:
        !!
        !!   allocate(types(4))
        !!
        !!   types(1) = ODB_TYPE_INT
        !!   types(2) = ODB_TYPE_DOUBLE
        !!   types(3) = ODB_TYPE_DOUBLE
        !!   types(4) = ODB_TYPE_DOUBLE
        !! 
        !!   rc = myview%set_coltypes(types)
        class(abstract_dbase_view), intent(inout)    :: this
        integer(kind=jpin), intent(in)               :: in_coltypes(:)  !! Array describing types of all columns
        integer(kind=jpin)                           :: rc              !! Return code (number of columns in the view)
        integer(kind=jpin)                           :: ncols
        integer(kind=jpin)                           :: i

        ncols = size(in_coltypes,dim=1)

        ! Consistency check
        if((this%ncols /= 0).and.(this%ncols /= ncols))then
           write(0,*) 'ERROR: dbase_view_mod %set_coltypes()'
           write(0,*) '       The dimension of the coltypes array provided to set_coltypes()'
           write(0,*) '       was different to the number of columns already set in the view.'
           write(0,*) '       view %ncols       : ',this%ncols
           write(0,*) '       size(in_coltypes) : ',ncols
           call ifsobs_abort()
        endif

        if(allocated(this%columns) .and. size(this%columns,dim=1) /= ncols)then
           write(0,*) 'ERROR: dbase_view_mod %set_coltypes()'
           write(0,*) '       dbase_view%columns has previously been allocated to size      : ',size(this%columns,dim=1)
           write(0,*) '       This is inconsistent with the number of column names provided : ',ncols
           call ifsobs_abort()
        endif

        ! Set this%ncols if not yet set
        if(this%ncols == 0) rc = this%set_ncols(ncols)

        ! Copy the coltypes into the view
        do i=1,this%ncols
           this%columns(i)%data_type = in_coltypes(i)
        enddo

        rc = this%ncols

    end function set_coltypes


    function get_column_ptr(this,colname) result(col_array)
        !! Returns a pointer to the values in the column specified by colname.
        !! Example:
        !!   myvals => myview%get_column_ptr("fg_depar@body")
        !!   print*, myvals(:)
        class(abstract_dbase_view), intent(inout),target  :: this
        character(len=*), intent(in)                      :: colname      !! Name of column to which you want a pointer
        real(kind=jprl), pointer                          :: col_array(:) !! Output pointer to the array of values in the column.
        integer(kind=jpin)                                :: i

        if ((.not.allocated(this%columns)).or.(size(this%columns,dim=1) == 0))then
             write(0,*) "Error : dbase_view_mod % get_column_ptr"
             write(0,*) "        Column objects have not been initialized for this view : ",trim(this%view_name)
             write(0,*) "        Please check your code."
             call ifsobs_abort()
        endif

        i = this%get_column_index(colname)

        col_array => this%data(:,i)
               
    end function get_column_ptr

    function copy_column_int(this,colname) result(col_array)
        !! Copies the data values from the specified column into a 1-dimensional array of integers.
        !! Example:
        !!    my_int_vals(:) = myview%copy_column_int("seqno@hdr")
        class(abstract_dbase_view), intent(inout)   :: this
        character(len=*), intent(in)                :: colname               !! Name of column that you want to copy the values from
        integer(kind=jpin)                          :: col_array(this%nrows) !! Output array of values from the column (cast to integers)
        real(kind=jprl), pointer                    :: col_array_ptr(:)

        col_array_ptr => this%get_column_ptr(colname)
        col_array = nint(col_array_ptr(:))
        nullify(col_array_ptr)

    end function copy_column_int

    function copy_column_real(this,colname) result(col_array)
        !! Copies the data values from the specified column into a 1-dimensional array of real numbers.
        !! Example:
        !!    my_real_vals(:) = myview%copy_column_real("obsvalue@body")
        class(abstract_dbase_view), intent(inout)   :: this
        character(len=*), intent(in)                :: colname               !! Name of column that you want to copy the values from
        real(kind=jprl)                             :: col_array(this%nrows) !! Output array of values from the column (cast to reals)
        real(kind=jprl), pointer                    :: col_array_ptr(:) 

        col_array_ptr => this%get_column_ptr(colname)
        col_array = col_array_ptr(:)
        nullify(col_array_ptr)

    end function copy_column_real

    subroutine setup_report_indices(this)
        !! Sets up various indices related to observation reports (as identified by the primary_key)
        !! Specifically, the following attributes are set:
        !!   %nreports
        !!   %report_number(:)
        !!   %datum_number_in_report(:)
        !!   %report_start_row(:)
        !!   %report_end_row(:)
        !!   %max_datum_per_report
        !!
        !! Example:
        !!   call myview%setup_report_indicies()
        !!   ! Now you can use myview%nreports , %datum_number_in_report(:), %report_number(:), %report_start_row(:), %report_end_row(:)
        class(abstract_dbase_view), intent(inout) :: this
        integer(kind=jpin)                        :: i_report
        integer(kind=jpin)                        :: i_datum
        integer(kind=jpin)                        :: i_row
        integer(kind=jpin)                        :: prev_pk
        integer(kind=jpin), allocatable           :: tmp_report_starts(:)
        integer(kind=jpin), allocatable           :: tmp_report_ends(:)
        real(kind=jprl), pointer                  :: pk_ptr(:)

        if((this%nrows> 0).and.(allocated(this%data)))then
            
            pk_ptr => this%get_column_ptr(this%primary_key)

            ! Allocate arrays to store the indices
            if(allocated(this%datum_number_in_report))  deallocate(this%datum_number_in_report)
            if(allocated(this%report_number))           deallocate(this%report_number)

            allocate(this%datum_number_in_report(this%nrows))
            allocate(this%report_number(this%nrows))
            allocate(tmp_report_starts(this%nrows))
            allocate(tmp_report_ends(this%nrows))

            ! Initialise to missing
            this%datum_number_in_report(:)  = ODB_INT_MDI
            this%report_number(:)           = ODB_INT_MDI
            tmp_report_starts(:)            = ODB_INT_MDI
            tmp_report_ends(:)              = ODB_INT_MDI

            ! Calculate report-related indices
            prev_pk = pk_ptr(1)
            i_report = 1
            i_datum = 1
            this%max_datum_per_report = 1
            tmp_report_starts(i_report) = 1
            do i_row=1,this%nrows
                if (pk_ptr(i_row) /= prev_pk) then
                    i_report = i_report + 1
                    i_datum = 1
                    prev_pk = pk_ptr(i_row)
                    tmp_report_starts(i_report) = i_row
                    tmp_report_ends(i_report-1) = i_row - 1
                end if
                if(i_datum > this%max_datum_per_report) this%max_datum_per_report = i_datum
                this%report_number(i_row) = i_report
                this%datum_number_in_report(i_row)  = i_datum
                i_datum = i_datum + 1
            enddo
            tmp_report_ends(i_report) = i_row-1

            this%nreports = i_report
            
            ! Copy report start,end row arrays into place
            allocate(this%report_start_row(this%nreports))
            this%report_start_row(:) = ODB_INT_MDI
            this%report_start_row(1:this%nreports) = tmp_report_starts(1:this%nreports)
            deallocate(tmp_report_starts)

            allocate(this%report_end_row(this%nreports))
            this%report_end_row(:) = ODB_INT_MDI
            this%report_end_row(1:this%nreports) = tmp_report_ends(1:this%nreports)
            deallocate(tmp_report_ends)

        endif

        nullify(pk_ptr)

    end subroutine setup_report_indices

    function get_column_index(this,required_col_name) result(i)
        !! Returns the index of the requested column.
        !! Example:
        !!   idx = myview%get_column_index("obsvalue@body")
        class(abstract_dbase_view),intent(in)    :: this
        character(len=*), intent(in)    :: required_col_name  !! Name of column that you want the index of
        integer(kind=jpin)              :: i                  !! Index of requested column
        logical                         :: found

        found = .false.

        ! Note: previously a hashmap was used for the column index lookups
        !       However, the cost of creating and copying the hashmaps turned out to be as large as the savings they produce
        !       So, for now, reverted to linear scan through the array.
        !        i = this%col_index_hash%get(trim(required_col_name))
        !        if(i /= INT_MDI) found = .true.
        do i=1,this%ncols
            if(trim(this%columns(i)%name) == trim(required_col_name))then
                found = .true.
                exit
            endif
        enddo

        if(.not.found) then 
            write(0,*) 'ERROR : dbase_view_mod %get_column_index'
            write(0,*) '        Column : "',trim(required_col_name),'" not found in view: "',trim(this%view_name),'"'
            write(0,*) '        Please consider adding it to the query that created this view. e.g. add this column to the sql file.'
            call ifsobs_abort()
        endif

    end function get_column_index



    subroutine postproc_columns(this)
        !! Performs several post-processing tasks to populate all required members of the view with metadata about the columns.
        !! Example:
        !!   call myview%postproc_columns()
        !!
        !!   For example, the table names are extracted from the columns names and a column index hashmap may be created for faster lookups.
        !!   This should always be run after the columns have been defined when constructing a view object.
        implicit none
        class(abstract_dbase_view),intent(inout) :: this
        real(kind=jprl)                 :: zhook_handle

        if (lhook) call dr_hook('dbase_view: postproc_columns',0,zhook_handle)

        call this%setup_column_tables()
!        call this%setup_colid_hashmap()   ! Note: for now, the hashmap column id lookup has been disabled

        if (lhook) call dr_hook('dbase_view: postproc_columns',1,zhook_handle)

    end subroutine postproc_columns

    subroutine setup_colid_hashmap(this)
        !! Creates a hashmap for the column indices; intended to allow faster column index lookups.
        class(abstract_dbase_view),intent(inout) :: this
        integer(kind=jpin)              :: i,rc
        real(kind=jprl)                 :: zhook_handle

        if (lhook) call dr_hook('dbase_view: setup_colid_hashmap',0,zhook_handle)

        if(this%ncols > 0)then
            if(.not.allocated(this%columns))then
                write(0,*) "Error : dbase_mod % setup_colid_hashmap"
                write(0,*) "        Column names not yet set up. Something has gone wrong."
                call ifsobs_abort()
            endif

            call this%col_index_hash%init()

            do i=1,this%ncols
                rc = this%col_index_hash%put(trim(this%columns(i)%name),i)
            enddo
        endif

        if (lhook) call dr_hook('dbase_view: setup_colid_hashmap',1,zhook_handle)

    end subroutine setup_colid_hashmap


    subroutine setup_column_tables(this)
        !! Fills an array of table names which describe which table each column in the view belongs to.
        class(abstract_dbase_view),intent(inout) :: this
        integer(kind=jpin)              :: i,ic

        if(this%ncols > 0)then
            if(.not.allocated(this%columns))then
                write(0,*) "Error : dbase_view_mod % setup_column_tables"
                write(0,*) "        Columns have not yet set up. Something has gone wrong."
                call ifsobs_abort()
            endif
            
            do i=1,this%ncols
                ic = index(this%columns(i)%name,"@")
                if(ic /= 0)then
                   this%columns(i)%table = this%columns(i)%name(ic+1:)
                else
                   this%columns(i)%table = ""
                endif
            enddo
        endif

        call this%setup_distinct_table_info()

    end subroutine setup_column_tables


    subroutine fill_2d_real(this,rarray,required_col_name,rmdi)
        !! Populates a two-dimensional real array with values from a single specified column, normalizled by a normalization key.
        !! Example:
        !!   call myview%fill_2d(my_real_array(:,:),"obsvalue@body")
        !!  
        !!   For example, obsvalue@body may contain brightness temperatures from a satellite for nreports * nchannels.
        !!   This routine will return an array dimensioned [nreports,nchannels]. 
        !!   Note: this procedure can be accessed using the generic %fill_2d() procedure which works for both integer and real arrays.
        class(abstract_dbase_view),intent(in)                    :: this
        real(kind=jprl),dimension(:,:),intent(inout)    :: rarray                  !! Array to be filled with values from the requested column
        character(len=*),intent(in)                     :: required_col_name       !! Name of column from which you want to copy values
        real(kind=jprl),intent(in),optional             :: rmdi                    !! Missing data value (if provided, overrides default)
        integer(kind=jpin)                              :: nhdr_rows,max_body_rows 
        real(kind=jprl)                                 :: mdi
        integer(kind=jpin)                              :: i_required_col
        integer(kind=jpin)                              :: i_seqno
        integer(kind=jpin)                              :: i, ihdr, ibody
        integer(kind=jpin)                              :: seqno, prev_seqno
        real(kind=jprl)                                 :: zhook_handle

        if (lhook) call dr_hook('ODB:FILL_2D_REAL',0,zhook_handle)

        if(present(rmdi))then
            mdi = rmdi
        else
            mdi = ODB_REAL_MDI
        endif
            
        i_required_col = this%get_column_index(required_col_name)
        i_seqno = this%get_column_index(this%primary_key)

        nhdr_rows = size(rarray,dim=1)
        max_body_rows = size(rarray,dim=2)

        ! Fill output_array with data
        rarray(:,:) = mdi
        prev_seqno  = -1
        ihdr        = 0
        ibody       = 0
        if(this%nrows > 0)then
          do i=1,this%nrows
            seqno = nint(this%data(i,i_seqno))
            if(seqno == prev_seqno)then
                ibody = ibody + 1
            else
                ibody = 1
                ihdr  = ihdr + 1
                prev_seqno = seqno
            endif
            rarray(ihdr,ibody) = this%data(i,i_required_col)
          enddo
        endif

        if (lhook) call dr_hook('ODB:FILL_2D_REAL',1,zhook_handle)

    end subroutine fill_2d_real

    subroutine fill_2d_int(this,iarray,required_col_name,kmdi)
        !! Populates a two-dimensional array with values from a single specified column (cast as integers), normalizled by a normalization key.
        !! Example:
        !!   
        !!   call myview%fill_2d(my_int_array(:,:),"vertco_reference_1@body")
        !! 
        !!   For example, vertco_reference_1@body may contain channel numbers from a satellite with nreports * nchannels.
        !!   This routine will return an array dimensioned [nreports,nchannels]. 
        !!   Note: this procedure can be accessed using the generic %fill_2d() procedure which works for both integer and real arrays.
        class(abstract_dbase_view),intent(in)                    :: this
        integer(kind=jpin),dimension(:,:),intent(inout) :: iarray                  !! Array to be filled with values from specified column (cast as integers) 
        character(len=*),intent(in)                     :: required_col_name       !! Name of column from which you want to copy values
        integer(kind=jpin),intent(in),OPTIONAL          :: kmdi                    !! Missing data value (if provided, overrides default)
        integer(kind=jpin)                              :: nhdr_rows,max_body_rows
        integer(kind=jpin)                              :: mdi
        integer(kind=jpin)                              :: i_required_col
        integer(kind=jpin)                              :: i_seqno
        integer(kind=jpin)                              :: i, ihdr, ibody
        integer(kind=jpin)                              :: seqno, prev_seqno
        real(kind=jprl)                                 :: zhook_handle

        if (lhook) call dr_hook('ODB:FILL_2D_INT',0,zhook_handle)

        if(present(kmdi))then
            mdi = kmdi
        else
            mdi = INT_MDI
        endif
            
        i_required_col = this%get_column_index(required_col_name)
        i_seqno = this%get_column_index(this%primary_key)

        nhdr_rows     = size(iarray,dim=1)
        max_body_rows = size(iarray,dim=2)

        ! Fill output_array with data
        iarray(:,:) = mdi
        prev_seqno  = -1
        ihdr        = 0
        ibody       = 0
        if(this%nrows > 0)then
          do i=1,this%nrows
            seqno = nint(this%data(i,i_seqno))
            if(seqno == prev_seqno)then
                ibody = ibody + 1
            else
                ibody = 1
                ihdr  = ihdr + 1
                prev_seqno = seqno
            endif
            iarray(ihdr,ibody) = nint(this%data(i,i_required_col))
          enddo
        endif

        if (lhook) call dr_hook('ODB:FILL_2D_INT',1,zhook_handle)

    end subroutine fill_2d_int

    subroutine get_values_1d(this,colname,outarr,report)
        !! Copies values from a specific column of the view into an array.
        !! If optional report is specified then only the data for the i'th report will be returned
        !! Note: generic procedure accessed via %get_values()
        !! Example:
        !!    real(kind=jprl)       :: lats(view%nrows)
        !!    call view%get_values("lat@hdr",lats)
        class(abstract_dbase_view), intent(inout)  :: this
        character(len=*), intent(in)               :: colname           !! Name of the column that you want to copy values from
        real(kind=jprl), intent(inout)             :: outarr(:)         !! Array to be filled with data
        integer(kind=jpin), intent(in),optional    :: report            !! Optional index of the report that you want
        integer(kind=jpin)                         :: ireport
        real(kind=jprl), pointer                   :: col_array_ptr(:)
        integer(kind=jpin)                         :: expected_size
        integer(kind=jpin)                         :: i

        expected_size = 0
           
        if(present(report))then
           ireport = report
           if(.not.allocated(this%report_number)) call this%setup_report_indices()
           expected_size = this%max_datum_per_report
        else
           expected_size = this%nrows
        endif
 
        ! Ensure outarr is the expected size
        if(size(outarr) /= expected_size)then
           write(0,*) "ERROR: dbase_view_mod % get_values()"
           write(0,*) "     Dimensions of array to be filled does not match view%nrows."
           write(0,*) "     view%nrows   : ",this%nrows
           write(0,*) "     size(outarr) : ",size(outarr)
           write(0,*) " Please modify your code to provide outarr(:) with the correct dimensions."
           call ifsobs_abort()
        endif

        ! Initialize to missing
        outarr(:) = ODB_REAL_MDI

        ! Get a pointer to the requested column (this will abort if it can't find it)
        col_array_ptr => this%get_column_ptr(colname)

        if(present(report))then
           do i = 1,this%nrows
              if(this%report_number(i) == ireport) outarr(this%datum_number_in_report(i)) = col_array_ptr(i)
           enddo
        else
           outarr(:) = col_array_ptr(:)
        endif

        nullify(col_array_ptr)

    end subroutine get_values_1d

    subroutine set_values_1d(this,colname,inarr,report)
        !! Copies values from the supplied array into the specific column of the view.
        !! If optional report is specified then data will be copied into rows associated with the i'th report only
        !! Note: generic procedure accessed via %set_values()
        !! Example:
        !!    real(kind=jprl)       :: lats(view%nrows)
        !!    call view%get_values("lat@hdr",lats)
        !!    lats(3) = 999.0  ! modify the data
        !!    call view%set_values("lat@hdr",lats)
        class(abstract_dbase_view), intent(inout)        :: this
        character(len=*), intent(in)                     :: colname           !! Name of the column that you want to copy values to
        real(kind=jprl), intent(in)                      :: inarr(:)          !! Array that you want to copy values from
        integer(kind=jpin), intent(in),optional          :: report            !! Optional index of the report that you want to modify
        integer(kind=jpin)                               :: ireport
        real(kind=jprl), pointer                         :: col_array_ptr(:)
        integer(kind=jpin)                               :: expected_size
        integer(kind=jpin)                               :: i

        expected_size = 0

        if(present(report))then
           ireport = report
           if(.not.allocated(this%report_number)) call this%setup_report_indices()
           expected_size = this%max_datum_per_report
        else
           expected_size = this%nrows
        endif

        ! Ensure outarr is the expected size
        if(size(inarr) /= expected_size)then
           write(0,*) "ERROR: dbase_view_mod % set_values()"
           write(0,*) "     Dimensions of input array do not match view%nrows."
           write(0,*) "     view%nrows   : ",this%nrows
           write(0,*) "     size(inarr) : ",size(inarr)
           write(0,*) " Please modify your code to provide inarr(:) with the correct dimensions."
           call ifsobs_abort()
        endif

        ! Get a pointer to the requested column (this will abort if it can't find it)
        col_array_ptr => this%get_column_ptr(colname)

        if(present(report))then
           do i = 1,this%nrows
              if(this%report_number(i) == ireport) col_array_ptr(i) = inarr(this%datum_number_in_report(i))
           enddo
        else
           col_array_ptr(:) = inarr(:)
        endif

        nullify(col_array_ptr)

    end subroutine set_values_1d


    subroutine get_values_2d(this,colname,outarr)
        !! Copies values from a specific column into an a 2d array, reshaped according to reports.
        !! Note: generic procedure accessed via %get_values()
        !! Example:
        !!    real(kind=jprl)       :: lats_2d(view%nreports,view%max_datum_per_report)
        !!    call view%get_values("lat@hdr",lats_2d)

        class(abstract_dbase_view), intent(inout)  :: this
        character(len=*), intent(in)               :: colname           !! Name of the column that you want to copy values from
        real(kind=jprl), intent(inout)             :: outarr(:,:)       !! Array to be filled with data
        real(kind=jprl), pointer                   :: col_array_ptr(:)
        integer(kind=jpin)                         :: i

        if(.not.allocated(this%report_number)) call this%setup_report_indices()

        ! Ensure outarr is the expected size
        if((size(outarr,dim=1) /= this%nreports).or.(size(outarr,dim=2) /= this%max_datum_per_report))then
           write(0,*) "ERROR: dbase_view_mod % get_values_2d()"
           write(0,*) "     Dimensions of input array do not match expected :"
           write(0,*) "     Expected dimension 1 = view%nreports             : ",this%nreports
           write(0,*) "     Expected dimension 2 = view%max_datum_per_report : ",this%max_datum_per_report
           write(0,*) "     size(outarr,dim=1) = ",size(outarr,dim=1)
           write(0,*) "     size(outarr,dim=2) = ",size(outarr,dim=2)
           write(0,*) " Please modify your code to provide outarr(:,:) with the correct dimensions."
           call ifsobs_abort()
        endif

        ! Initialize to missing
        outarr(:,:) = ODB_REAL_MDI

        ! Get a pointer to the requested column (this will abort if it can't find it)
        col_array_ptr => this%get_column_ptr(colname)

        ! Fill the data from the column, into the 2d array based on report, based on the pre-calculated reports
        do i=1,this%nrows
           outarr(this%report_number(i),this%datum_number_in_report(i)) = col_array_ptr(i)
        enddo

        nullify(col_array_ptr)

    end subroutine get_values_2d

    subroutine set_values_2d(this,colname,inarr)
        !! Copies values from supplied 2d array into the requested column in the view. Reshaping is applied based upon report/datum.
        !! Note: generic procedure accessed via %set_values()
        !! Example:
        !!    real(kind=jprl)       :: lats_2d(view%nreports,view%max_datum_per_report)
        !!    call view%get_values("lat@hdr",lats_2d)

        class(abstract_dbase_view), intent(inout)   :: this
        character(len=*), intent(in)                :: colname           !! Name of the column that you want to copy values to
        real(kind=jprl), intent(in)                 :: inarr(:,:)        !! Array that you want to copy values from
        real(kind=jprl), pointer                    :: col_array_ptr(:)
        integer(kind=jpin)                          :: i

        if(.not.allocated(this%report_number)) call this%setup_report_indices()

        ! Ensure inarr is the expected size
        if((size(inarr,dim=1) /= this%nreports).or.(size(inarr,dim=2) /= this%max_datum_per_report))then
           write(0,*) "ERROR: dbase_view_mod % get_values_2d()"
           write(0,*) "     Dimensions of array to be filled do not match expected :"
           write(0,*) "     Expected dimension 1 = view%nreports             : ",this%nreports
           write(0,*) "     Expected dimension 2 = view%max_datum_per_report : ",this%max_datum_per_report
           write(0,*) "     size(inarr,dim=1) = ",size(inarr,dim=1)
           write(0,*) "     size(inarr,dim=2) = ",size(inarr,dim=2)
           write(0,*) " Please modify your code to provide inarr(:,:) with the correct dimensions."
           call ifsobs_abort()
        endif

        ! Get a pointer to the requested column (this will abort if it can't find it)
        col_array_ptr => this%get_column_ptr(colname)

        ! Fill the data from the column, into the 2d array based on report, based on the pre-calculated reports
        do i=1,this%nrows
           col_array_ptr(i) = inarr(this%report_number(i),this%datum_number_in_report(i))
        enddo

        nullify(col_array_ptr)

    end subroutine set_values_2d


    subroutine subset(this,mask,subview)
        !! Creates a new view composed of a subset of rows from the original view, defined by the suppied mask.
        !! Example:
        !!
        !!   lats => view%get_column_ptr("lat@hdr")
        !!   mask = WHERE(lats > 35.0)
        !!   call myview%subset(mask,outview)
        !! 
        !!     ! outview now only contains rows where the latitude is greater than 35.0
        class(abstract_dbase_view), intent(in)   :: this
        logical, intent(in)                      :: mask(:)           !! Mask describing which rows to keep (must be dimensioned 1:nrows)
        class(abstract_dbase_view), intent(out)  :: subview           !! Output view consisting of subset of rows from the original view
        integer(kind=jpin)                       :: rc
        integer(kind=jpin)                       :: i
        integer(kind=jpin)                       :: ikeep
        integer(kind=jpin)                       :: data_lbound
        integer(kind=jpin)                       :: nrows_to_copy
        real(kind=jprl)                          :: zhook

        call dr_hook('dbase_view : subset',0,zhook)

        ! Check that the mask is the correct size
        if(size(mask,dim=1) /= this%nrows)then
           write(0,*) "ERROR: dbase_view_mod % subest  - user programming error."
           write(0,*) "       The provided mask(:) was not of the expected size."
           write(0,*) "       Size of mask : ",size(mask,dim=1)
           write(0,*) "       view%nrows   : ",this%nrows
           call ifsobs_abort()
        endif

        ! Set up output subview
        subview%view_name   = this%view_name
        subview%primary_key = this%primary_key

        ! Copy column meta-data into output view
        call subview%copy_column_meta_from(this)

        data_lbound = lbound(this%data,dim=2)
        nrows_to_copy = count(mask)
        subview%nrows = nrows_to_copy

        allocate(subview%data(nrows_to_copy,data_lbound:subview%ncols))
        ikeep = 1
        do i=1,this%nrows
           if(mask(i))then
              subview%data(ikeep,:) = this%data(i,:)
              ikeep = ikeep + 1
           endif
        enddo

        if(ikeep /= nrows_to_copy + 1)then
           write(0,*) "ERROR: dbase_view_mod % subest  - something unexpected has happened."
           call ifsobs_abort()
        endif

        call subview%postproc_columns()

        rc = subview%nrows

        call dr_hook('dbase_view : subset',1,zhook)

    end subroutine subset

    subroutine cat(this,viewarr)
        !! Concatenates data from an array of view objects into this view.
        !! If columns are not consistent, then extra columns are created as required (filled with MDI)
        !! If primary_key values are the same at the end of one view and at the beginning of the next view 
        !! then the primary_key value of the 2nd view is altered for the first report of that view.
        !! This ensures that reports can be distinguished when concatenating single report views.
        !!
        !! Note - any previous contents of the original view are destroyed.
        !!
        !! Example:
        !!   call view%cat(myviewarr)
        !!
        class(abstract_dbase_view), intent(inout)  :: this
        type(dbase_view), intent(inout)            :: viewarr(:)   !! An array of dbase_views which you want to concatenate together
        integer(kind=jpin)                         :: lbound_data
        integer(kind=jpin)                         :: iview
        integer(kind=jpin)                         :: icol
        integer(kind=jpin)                         :: irow
        integer(kind=jpin)                         :: nrows_out
        integer(kind=jpin)                         :: n_to_copy
        type(ll)                                   :: col_list
        type(ll_it)                                :: col_it       ! iterator through list of columns
        type(ll_node), pointer                     :: this_node
        class(*), pointer                          :: poly_index      
        type(ijxy_container)                       :: this_index
        integer(kind=jpin),allocatable             :: indices_copy_from(:),indices_copy_to(:)
        integer(kind=jpin)                         :: idx_pk
        integer(kind=jpin)                         :: idx_pk_prev
        integer(kind=jpin)                         :: iv
        integer(kind=jpin)                         :: iv_prev
        real(kind=jprl)                            :: zhook
        call dr_hook('dbase_view:cat',0,zhook)

        ! If the array is empty then return
        if(size(viewarr,dim=1) == 0) return

        this%primary_key = viewarr(1)%primary_key

        ! Find columns needed in output view (and also how many rows)
        nrows_out = 0
        lbound_data = 1
        do iview=1,size(viewarr,dim=1)
            do icol=1,viewarr(iview)%ncols
                if(.not.col_list%has_key(trim(viewarr(iview)%columns(icol)%name)))then
                    this_index%i = iview
                    this_index%j = icol
                    call col_list%append(trim(viewarr(iview)%columns(icol)%name),this_index)
                endif
            enddo
            nrows_out = nrows_out + viewarr(iview)%nrows
            if(allocated(viewarr(iview)%data)) lbound_data = lbound(viewarr(iview)%data,dim=2)
        enddo

        ! Set up output view column metadata
        this%nrows = nrows_out
        this%ncols = col_list%n
        allocate(this%data(this%nrows,lbound_data:this%ncols))

        if(allocated(this%columns)) deallocate(this%columns)
        allocate(this%columns(this%ncols))

        ! Construct output columns
        col_it = col_list%begin()
        icol = 0
        do while(col_it%has_next())
           this_node => col_it%next()

           nullify(poly_index)
           call this_node%get_generic(poly_index)

           icol = icol + 1
           select type (poly_index)
                type is (ijxy_container)
                   call this%columns(icol)%copy_meta_from(viewarr(poly_index%i)%columns(poly_index%j))
           end select
        enddo

        call this%postproc_columns()

        ! Fill with missing data values
        call this%fill_mdi()

        ! Copy the data across into the relavent locations
        idx_pk_prev = ODB_INT_MDI
        iv = 1                 ! Counter of views containing data
        iv_prev = ODB_INT_MDI  ! Index of previous view that contained data
        irow = 1
        do iview = 1, size(viewarr,dim=1)

            if(viewarr(iview)%nrows > 0)then
               ! Check that primary key at end of previous view is not same as that at start of this view
               idx_pk = viewarr(iview)%get_column_index(viewarr(iview)%primary_key)
               if(iv > 1)then
                  if(viewarr(iview)%data(1,idx_pk) == viewarr(iv_prev)%data(viewarr(iv_prev)%nrows,idx_pk_prev))then
                      ! Matching primary key: modify primary key for first report of this view
                      where(viewarr(iview)%data(:,idx_pk) == viewarr(iview)%data(1,idx_pk)) viewarr(iview)%data(:,idx_pk) = - viewarr(iview)%data(:,idx_pk)  ! set negative
                  endif
               endif
   
               ! Copy the data
               call this%find_common_column_idx(viewarr(iview),n_to_copy,indices_copy_from,indices_copy_to)
               this%data(irow:irow+viewarr(iview)%nrows-1,indices_copy_to) = viewarr(iview)%data(1:viewarr(iview)%nrows,indices_copy_from)
               irow = irow + viewarr(iview)%nrows
               
               idx_pk_prev = idx_pk
               iv = iv + 1
               iv_prev = iview   ! index of previous view containing data
            endif

        enddo

        ! Tidy up
        call col_list%destroy()
        if(allocated(indices_copy_from)) deallocate(indices_copy_from)
        if(allocated(indices_copy_to))   deallocate(indices_copy_to)

        call dr_hook('dbase_view:cat',1,zhook)
    
    end subroutine cat

    subroutine merge(this,other_view)
        !! Column-wise merge of columns from "other_view" into this view.
        !! Example:
        !!
        !!   call view_a%merge(view_b)
        !!  
        !!   view_a now also contains columns from view_b. Note; No duplication checks are performed.
        class(abstract_dbase_view), intent(inout)  :: this
        type(dbase_view), intent(in)               :: other_view   !! View from which you want to copy the columns
        type(dbase_view)                           :: tmp_view
        integer(kind=jpin)                         :: lbound_data
        integer(kind=jpin)                         :: i
        integer(kind=jpin)                         :: icol
        integer(kind=jpin)                         :: rc

        ! Safety check that both views have the same number of rows
        if(this%nrows /= other_view%nrows)then
           write(0,*) "ERROR: dbase_view_mod % merge"
           write(0,*) "       Both input views must have the same number of rows."
           write(0,*) "       nrows in this view  : ",this%nrows
           write(0,*) "       nrows in other view : ",other_view%nrows
           call ifsobs_abort()
        endif

        tmp_view%view_name   = this%view_name
        tmp_view%primary_key = this%primary_key
        tmp_view%handle      = this%handle

        ! Prepare output columns
        tmp_view%view_name = this%view_name
        tmp_view%nrows     = this%nrows
        rc = tmp_view%set_ncols(this%ncols + other_view%ncols)

        icol = 1
        do i=1,this%ncols
            call tmp_view%columns(icol)%copy_meta_from(this%columns(i))              
            icol = icol + 1
        enddo
        do i=1,other_view%ncols
            call tmp_view%columns(icol)%copy_meta_from(other_view%columns(i))
            icol = icol + 1
        enddo

        ! Copy the data
        lbound_data = lbound(this%data,dim=2)
        allocate(tmp_view%data(1:this%nrows,lbound_data:tmp_view%ncols))
        tmp_view%data(:,lbound_data:this%ncols) = this%data(:,lbound_data:this%ncols)
        tmp_view%data(:,this%ncols+1:) = other_view%data(:,1:other_view%ncols)

        ! Copy tmp_view into this view
        call this%destroy()
        this%view_name = tmp_view%view_name
        this%nrows = tmp_view%nrows
        call this%copy_column_meta_from(tmp_view)
        allocate(this%data(this%nrows,lbound_data:this%ncols))
        this%data(:,lbound_data:) = tmp_view%data(:,lbound_data:)

        ! Ensure all column metadata is consistent
        call this%postproc_columns()

        ! Tidy up
        call tmp_view%destroy()
    end subroutine merge

    function create_subview_for_table(this,tablename,subview,normalise) result(rc)
        !! Creates a new view object composed only of columns (and their data values) which belong to the requested table.
        !! Example:
        !!
        !!    Suppose view_a has the following columns:   seqno@hdr,lat@hdr,lon@hdr,obsvalue@body,vertco_reference_1@body
        !!
        !!      rc = view_a%create_subview_for_table("@body",view_b)
        !! 
        !!    view_b now contains the following columns (and their data values):  obsvalue@body, vertco_reference_1@body
        class(abstract_dbase_view),intent(in)     :: this
        character(len=*),intent(in)               :: tablename         !! Name of table from which you want to copy columns
        class(abstract_dbase_view),intent(inout)  :: subview           !! New view composed of columns and data from the requested table
        character(len=*),intent(in),optional      :: normalise         !! Name of column used as normalization key. If provided, view is normalized.
        integer(kind=jpin)                        :: rc                !! Return code : number of columns in the newly created view
        integer(kind=jpin)                        :: i,j,ic
        integer(kind=jpin)                        :: ncols_to_be_copied
        integer(kind=jpin),allocatable            :: col_indices_to_copy(:)
        integer(kind=jpin)                        :: norm_index,  prev_pk, nhdr_aligned
        logical                                   :: do_normalisation

        if(present(normalise))then
            do_normalisation = .true.
        else
            do_normalisation = .false.
        endif

        ! Count how many columns there are for tablename (loop through coltables)
        ncols_to_be_copied = 0
        do i=1,this%ncols
            if(trim(this%columns(i)%table) == trim(tablename)) ncols_to_be_copied = ncols_to_be_copied + 1
        enddo

        ! Setup index array of columns needed to be extracted
        allocate(col_indices_to_copy(ncols_to_be_copied))
        col_indices_to_copy(:) = -1
        ic = 0
        do i=1,this%ncols
            if(trim(this%columns(i)%table) == trim(tablename))then
                 ic = ic + 1
                 col_indices_to_copy(ic) = i
            endif
        enddo

        ! Set up subview
        subview%ncols     = ncols_to_be_copied
        subview%view_name = tablename
        subview%handle    = this%handle

        if(.not.do_normalisation)then
            subview%nrows     = this%nrows
        else
            ! Find index of normalisation key
            norm_index = this%get_column_index(normalise)

            ! Loop through rows and count how many hdr-aligned rows there will be
            prev_pk=-1
            nhdr_aligned = 0
            do i=1,this%nrows
                if(this%data(i,norm_index) /= prev_pk)then
                    nhdr_aligned = nhdr_aligned + 1
                    prev_pk = this%data(i,norm_index)
                endif
            enddo
            subview%nrows = nhdr_aligned
        endif

        
        if(allocated(subview%data)) deallocate(subview%data)
        allocate(subview%data(subview%nrows,subview%ncols))

        if(allocated(subview%columns)) deallocate(subview%columns)
        allocate(subview%columns(subview%ncols))

        ! Copy columns needing to be extracted into subview%data
        do i=1,ncols_to_be_copied
            if(.not.do_normalisation)then
                subview%data(:,i) = this%data(:,col_indices_to_copy(i))
            else
                ! normalise the data based on the supplied normalisation key
                prev_pk=-1
                nhdr_aligned = 0
                do j=1,this%nrows
                    if(this%data(j,norm_index) /= prev_pk)then
                        nhdr_aligned = nhdr_aligned + 1
                        subview%data(nhdr_aligned,i) = this%data(j,col_indices_to_copy(i))
                        prev_pk = this%data(j,norm_index)
                    endif
                enddo
            endif
            subview%columns(i)%name       = this%columns(col_indices_to_copy(i))%name
            subview%columns(i)%data_type  = this%columns(col_indices_to_copy(i))%data_type
            subview%columns(i)%table      = this%columns(col_indices_to_copy(i))%table
        enddo

        deallocate(col_indices_to_copy)

        rc = subview%ncols
        
    end function create_subview_for_table

    subroutine find_common_column_idx(this_view,from_view,n_to_copy,indices_copy_from,indices_copy_to)
        !! Given two views, this routine returns the indices of columns that are in both views.
        !! Example:
        !! 
        !!   Suppose:
        !!       view_a contains:  seqno@hdr,lat@hdr,lon@hdr,obsvalue@body
        !!       view_b contains:  lat@hdr,lon@hdr,fg_depar@body
        !!
        !!       The common columns are: lat@hdr and lon@hdr
        !!
        !!       call view_a%find_common_columns_idx(view_b,n,idx_b,idx_a)
        !!       
        !!       Note: two arrays of indices are returned, one for each view.
        !!       In this case, the following will be returned:
        !!            n     = 2
        !!            idx_a = (1,2)
        !!            idx_b = (2,3)
        !!
        class(abstract_dbase_view), intent(inout)       :: this_view     
        class(abstract_dbase_view), intent(in)          :: from_view            !! View that you want to compare against
        integer(kind=jpin), intent(out)                 :: n_to_copy            !! Number of columns that are in both views
        integer(kind=jpin), allocatable, intent(out)    :: indices_copy_from(:) !! Indices of matching columns in from_view
        integer(kind=jpin), allocatable, intent(out)    :: indices_copy_to(:)   !! Indices of matching columns in this_view
        integer(kind=jpin)                              :: i, j, ifrom, ito
        character(len=strlen), allocatable              :: this_view_colnames(:)
        character(len=strlen), allocatable              :: from_view_colnames(:)

        ! Count how many columns from from_view are in this_view
        n_to_copy = 0

        call this_view%get_colnames(this_view_colnames)
        call from_view%get_colnames(from_view_colnames)

        do i=1,from_view%ncols
            if(any(this_view_colnames == from_view_colnames(i))) n_to_copy = n_to_copy + 1
        enddo

        allocate(indices_copy_from(n_to_copy))
        allocate(indices_copy_to(n_to_copy))

        ! Store column indices
        ifrom = 1
        ito   = 1
        do j=1,this_view%ncols
            do i=1,from_view%ncols
                if(this_view_colnames(j) == from_view_colnames(i))then
                    indices_copy_from(ifrom) = i
                    ifrom = ifrom + 1
                    indices_copy_to(ito) = j
                    ito = ito + 1 
                    exit
                endif
            enddo
        enddo

        if(allocated(this_view_colnames)) deallocate(this_view_colnames)
        if(allocated(from_view_colnames)) deallocate(from_view_colnames)

    end subroutine find_common_column_idx

    function copy_common_columns_from(this_view,from_view,offset,nrows) result(ncols)
        !! Copies values from supplied view into this view, for columns that are common to both views.
        !! Example:
        !!    ncols_copied = myview%copy_common_columns_from(other_view)
        class(abstract_dbase_view), intent(inout)       :: this_view   !! View to which you are copying values
        class(abstract_dbase_view), intent(in)          :: from_view   !! View from which you want to copy values
        integer(kind=jpin), intent(in), optional        :: offset      !! Optionally, only values from offset are copied
        integer(kind=jpin), intent(in), optional        :: nrows       !! Optionally, only nrows (from offset) are copied
        integer(kind=jpin)                              :: ncols       !! Number of columns that are in both views
        logical                                         :: do_nrows
        integer(kind=jpin)                              :: n_to_copy
        integer(kind=jpin)                              :: i
        integer(kind=jpin),allocatable                  :: indices_copy_from(:),indices_copy_to(:)
        real(kind=jprl)                                 :: zhook
        call dr_hook('dbase_view:copy_common_columns',0,zhook)

        if(present(nrows))then
            do_nrows = .true.
        else
            do_nrows = .false.
        endif

        if((do_nrows).and.(.not.present(offset)))then
            write(0,*) 'Coding Error: "copy_common_columns_from" optional arguments nrows and offset must be used together'
            call ifsobs_abort()
        endif

        if(.not.do_nrows)then
            if(this_view%nrows /= from_view%nrows)then  
                write(0,*) 'Error: "copy_common_columns_from" number of rows in two views do not match; coding error?'
                call ifsobs_abort()
            endif
        endif

        ! Count how mnay columns from from_view are in this_view and the correpsonding column indices for each one
        call this_view%find_common_column_idx(from_view,n_to_copy,indices_copy_from,indices_copy_to)

        do i=1,n_to_copy
            if(do_nrows)then
                this_view%data(1:nrows,indices_copy_to(i)) = from_view%data(offset:offset+nrows-1,indices_copy_from(i))
            else
                this_view%data(:,indices_copy_to(i)) = from_view%data(:,indices_copy_from(i))
            endif
        enddo

        deallocate(indices_copy_from)
        deallocate(indices_copy_to)
        ncols = n_to_copy
        call dr_hook('dbase_view:copy_common_columns',1,zhook)
    end function copy_common_columns_from

    function copy_rows_from(this,otherview,mask) result(rc)
        !! Copies all rows from another view into rows in this view (defined by the supplied row mask).
        !! Provides the opposite of the functionality of %subset().
        !!
        !! Example:
        !!    nrows_copied = myview%copy_rows_from(view_b,mask)
        !!
        class(abstract_dbase_view), intent(inout)  :: this
        class(abstract_dbase_view), intent(in)     :: otherview    !! View from which you want to copy the rows
        logical, intent(in)                        :: mask(:)      !! Mask saying which rows in this view you want to copy to 
        integer(kind=jpin)                         :: rc           !! Number of copied rows 
        integer(kind=jpin), allocatable            :: idx_rows_to_copy_into(:)
        integer(kind=jpin)                         :: ikeep
        integer(kind=jpin)                         :: i
        logical                                    :: llsame

        ! Check that the supplied data are consistent
        if(size(mask,dim=1) /= this%nrows)then
           write(0,*) "USER ERROR: dbase_view_mod % copy_rows_from"
           write(0,*) "  The supplied mask did not have the expected number of elements."
           write(0,*) "  nrows in view : ",this%nrows
           write(0,*) "  size of mask  : ",size(mask,dim=1)
           write(0,*) " Please check your code."
           call ifsobs_abort()
        endif

        if(count(mask) /= otherview%nrows)then
           write(0,*) "USER ERROR: dbase_view_mod % copy_rows_from"
           write(0,*) "  The number of masked elements does not match the number of rows in the provided view."
           write(0,*) "  nrows in provided view : ",otherview%nrows
           write(0,*) "  count(mask)            : ",count(mask)
           write(0,*) " Please check your code."
           call ifsobs_abort()
        endif

        ! Check column metadata of the two views are the same
        llsame = .true.
        do i=1,this%ncols
           if(this%columns(i)%name /= otherview%columns(i)%name) llsame = .false.
           if(this%columns(i)%data_type /= otherview%columns(i)%data_type) llsame = .false.
        enddo

        if(.not.llsame)then
           write(0,*) "USER ERROR: dbase_view_mod % copy_rows_from"
           write(0,*) "  The supplied view does not have the same columns as this view."
           write(0,*) "  ncols in this view  : ",this%ncols
           write(0,*) "  ncols in otherview  : ",otherview%ncols
           write(0,*) " Please check your code."
           call ifsobs_abort()
        endif

        ! Calculate indicies of rows that you want to copy the data into
        allocate(idx_rows_to_copy_into(otherview%nrows))
        ikeep = 1
        do i=1,this%nrows
           if(mask(i))then
              idx_rows_to_copy_into(ikeep) = i
              ikeep = ikeep + 1
           endif
        enddo

        ! Now copy the data
        this%data(idx_rows_to_copy_into,:) = otherview%data(1:otherview%nrows,:)

        rc = otherview%nrows
    
    end function copy_rows_from


    subroutine trim_mdi(this,outview)
        !! Creates a new view, with all columns that contained only missing data values removed.
        !!
        !! Example:
        !!    call myview%fill_mdi()
        !!    obsvalues => myview%get_colummn_ptr("obsvalue@body")
        !!    obsvalues(:) = 273.15
        !!
        !!    call myview%trim_mdi(new_view)
        !!    ! new_view only contains a single column (as this was the only one that contained data)
        class(abstract_dbase_view),intent(inout) :: this
        class(abstract_dbase_view),intent(out)   :: outview   !! Output view containing data for columns that were not MDI
        real(kind=jprl)                          :: mdi
        logical,allocatable                      :: keepcol(:)
        integer(kind=jpin)                       :: i,icol
        integer(kind=jpin)                       :: n_to_keep
        real(kind=jprl)                          :: zhook

        call dr_hook('dbase_view:trim_mdi',0,zhook)

        allocate(keepcol(this%ncols))
        keepcol(:) = .true.
        n_to_keep = this%ncols

        ! Loop over view columns
        do i=1,this%ncols
            ! Find MDI for this column
            select case(this%columns(i)%data_type)
                case(ODB_TYPE_DOUBLE)
                    mdi = ODB_REAL_MDI
                case(ODB_TYPE_REAL)
                    mdi = ODB_REAL_MDI
                case(ODB_TYPE_INT)
                    mdi = ODB_INT_MDI
                case(ODB_TYPE_YYYYMMDD)
                    mdi = ODB_INT_MDI
                case(ODB_TYPE_HHMMSS)
                    mdi = ODB_INT_MDI
                case(ODB_TYPE_STR)
                    mdi = ODB_REAL_MDI
                case(ODB_TYPE_BITFIELD)
                    mdi = ODB_BIT_MDI
                case(ODB_TYPE_LINKOFF)
                    mdi = ODB_LINKOFF_MDI
                case(ODB_TYPE_LINKLEN)
                    mdi = ODB_LINKLEN_MDI
            end select

            ! If column is entirely mdi then forget that column
            if((MAXVAL(this%data(:,i)) == mdi).and.(MINVAL(this%data(:,i)) == mdi))then
                n_to_keep = n_to_keep - 1
                keepcol(i) = .false.
            endif
        enddo

        ! Construct the output view
        outview%nrows = this%nrows
        outview%ncols = n_to_keep

        outview%view_name = this%view_name
        
        allocate(outview%columns(outview%ncols))
        allocate(outview%data(outview%nrows,outview%ncols))

        ! Copy required columns across
        icol = 0
        do i=1,this%ncols

            if(.not.keepcol(i)) cycle
            icol = icol + 1

            outview%data(:,icol) = this%data(:,i)
            call outview%columns(icol)%copy_meta_from(this%columns(i))

        enddo

        deallocate(keepcol)
        call dr_hook('dbase_view:trim_mdi',1,zhook)

    end subroutine trim_mdi

    subroutine trim_links(this,outview)
        !! Creates a new view, identical to this view, but with link columns (ODB_TYPE_LINKOFF, ODB_TYPE_LINKLEN) removed.
        !!
        !! Example:
        !!   call myview%trim_links(new_view)
        class(abstract_dbase_view),intent(inout) :: this
        class(abstract_dbase_view),intent(out)   :: outview   !! Output view containg all data from "this" except link columns
        logical,allocatable                      :: keepcol(:)
        integer(kind=jpin)                       :: i,icol
        integer(kind=jpin)                       :: n_to_keep
        real(kind=jprl)                          :: zhook

        call dr_hook('dbase_view:trim_links',0,zhook)

        allocate(keepcol(this%ncols))
        keepcol(:) = .true.
        n_to_keep = this%ncols

        ! Loop over view columns
        do i=1,this%ncols
            ! If column is a link collumn then forget that column
            if((this%columns(i)%data_type == ODB_TYPE_LINKLEN).or.(this%columns(i)%data_type == ODB_TYPE_LINKOFF))then
                n_to_keep = n_to_keep - 1
                keepcol(i) = .false.
            endif
        enddo

        ! Construct the output view
        outview%nrows = this%nrows
        outview%ncols = n_to_keep

        outview%view_name = this%view_name

        if(allocated(outview%columns))    deallocate(outview%columns)
        if(allocated(outview%data))       deallocate(outview%data)

        allocate(outview%columns(outview%ncols))
        allocate(outview%data(outview%nrows,outview%ncols))

        ! Copy required columns across
        icol = 0
        do i=1,this%ncols
            if(keepcol(i))then
                icol = icol + 1
                outview%data(:,icol) = this%data(:,i)
                call outview%columns(icol)%copy_meta_from(this%columns(i))
            endif
        enddo

        deallocate(keepcol)
        call dr_hook('dbase_view:trim_links',1,zhook)
    
    end subroutine trim_links

    subroutine fill_mdi(this)
        !! Fills a view with missing data values (appropriate to the column type)
        !!
        !! Example:
        !!   call myview%fill_mdi()
        class(abstract_dbase_view), intent(inout)  :: this
        integer(kind=jpin)                :: i
        real(kind=jprl)                   :: zhook
        call dr_hook('dbase_view:fill_mdi',0,zhook)

        if(allocated(this%data))then

            ! Deal with 0:ncols data arrays as well (if necessary)
            if(lbound(this%data,dim=2) == 0)then
               this%data(:,0) = 0._JPRL
            endif

            ! Set appropriate missing data value for each column
            do i=1,this%ncols
                select case(this%columns(i)%data_type)
                    case(ODB_TYPE_DOUBLE)
                        this%data(:,i) = ODB_REAL_MDI
                    case(ODB_TYPE_REAL)
                        this%data(:,i) = ODB_REAL_MDI
                    case(ODB_TYPE_INT)
                        this%data(:,i) = ODB_INT_MDI
                    case(ODB_TYPE_YYYYMMDD)
                        this%data(:,i) = ODB_INT_MDI
                    case(ODB_TYPE_HHMMSS)
                        this%data(:,i) = ODB_INT_MDI
                    case(ODB_TYPE_STR)
                        this%data(:,i) = ODB_REAL_MDI
                    case(ODB_TYPE_BITFIELD)
                        this%data(:,i) = ODB_BIT_MDI
                    case(ODB_TYPE_LINKOFF)
                        this%data(:,i) = ODB_LINKOFF_MDI
                    case(ODB_TYPE_LINKLEN)
                        this%data(:,i) = ODB_LINKLEN_MDI
                end select
            enddo
        endif
        call dr_hook('dbase_view:fill_mdi',1,zhook)

    end subroutine fill_mdi

    subroutine reset_pk(this, min_pk)
        !! Resets the values in the primary_key column sequentially, starting at min_pk (default 1)
        !!
        !! Example:
        !!    call myview%reset_pk()
        !!     or
        !!    call myview%reset_pk(min_pk=200)
        implicit none
        class(abstract_dbase_view), intent(inout)    :: this
        integer(kind=jpin), intent(in), optional     :: min_pk
        integer(kind=jpin)                           :: new_pk
        integer(kind=jpin)                           :: i
        real(kind=jprl), pointer                     :: pk_vals(:)

        if(present(min_pk))then
           new_pk = min_pk
        else
           new_pk = 1
        endif

        if(this%nreports == INT_MDI) call this%setup_report_indices()
     
        pk_vals => this%get_column_ptr(this%primary_key)

        do i=1,this%nreports
           pk_vals(this%report_start_row(i):this%report_end_row(i)) = new_pk
           new_pk = new_pk + 1
        enddo

        nullify(pk_vals)

    end subroutine reset_pk


    subroutine print_summary(this, only_header)
        !! Print a human-readable summary of the view, including column names, types and data statistics.
        !!
        !! Example:
        !!   call myview%print_summary()
        implicit none
        class(abstract_dbase_view), intent(in)       :: this
        logical, optional, intent(in)                :: only_header
        integer(kind=jpin)                           :: i,j,ifew
        real(kind=jprl)                              :: mean
        character(len=short_strlen)                  :: coltype_str
        logical                                      :: llonly_header

        llonly_header = .false.
        if(present(only_header)) llonly_header = only_header

        write(0,*) 'dbase_view summary:'
        write(0,*) '   --'
        write(0,*) '   view_name   : ',trim(this%view_name)
        write(0,*) '   primary_key : ',trim(this%primary_key)
        write(0,*) '   nrows       : ',this%nrows
        write(0,*) '   ncols       : ',this%ncols
        write(0,*) '   --'
        write(0,*) '   Columns:'

        do i = 1,this%ncols
           if(allocated(this%columns))then
              write(0,*) '      "',trim(this%columns(i)%name),'"'
              select case (this%columns(i)%data_type)
                 case(ODB_TYPE_INT)
                   coltype_str = "<integer>"
                 case(ODB_TYPE_REAL)
                   coltype_str = "<real>"
                 case(ODB_TYPE_DOUBLE)
                   coltype_str = "<double>"
                 case(ODB_TYPE_STR)
                   coltype_str = "<string>"
                 case(ODB_TYPE_YYYYMMDD)
                   coltype_str = "<yyyymmdd>"
                 case(ODB_TYPE_HHMMSS)
                   coltype_str = "<hhmmss>"
                 case(ODB_TYPE_BITFIELD)
                   coltype_str = "<bitfield>"
                 case(ODB_TYPE_LINKOFF)
                   coltype_str = "<link_offset>"
                 case(ODB_TYPE_LINKLEN)
                   coltype_str = "<link_len>"
                 case default
                   coltype_str = "<UNRECOGNIZED TYPE>"
              end select
              write(0,*) '      ',trim(coltype_str)

              if(.not.llonly_header)then
                 ifew = min(4,this%nrows)
                 if(this%columns(i)%data_type == ODB_TYPE_STR)then
                    do j = 1, ifew
                       write(0,*) '         Value on row ',j,' : ',transfer(this%data(j,i),"12345678")  ! Assumption that 8 bytes
                    enddo
                 else
                    if(this%nrows > 0)then
                       write(0,*) '         First few values : ',this%data(1:ifew,i)
                       write(0,*) '         Min              : ',minval(this%data(:,i))
                       write(0,*) '         Max              : ',maxval(this%data(:,i))
                       mean = sum(this%data(:,i)) / this%nrows
                       write(0,*) '         Mean             : ',mean
                       write(0,*) '         Stdev            : ',sqrt(sum((this%data(:,i)-mean)**2) / this%nrows) 
                    else
                       write(0,*) '         *** no rows of data ***'
                    endif
                 endif
              endif
           else
              write(0,*) "   *** columns not yet set up *** "
           endif
        enddo

        write(0,*) '   ---'

    end subroutine print_summary

    subroutine setup_distinct_table_info(this)
        class(abstract_dbase_view), intent(inout)    :: this
        character(len=strlen), allocatable  :: tmp_tablenames(:)
        integer(kind=jpin)                  :: i, idistinct

        ! Store distinct table names in odb2 object

        ! Setup a temporary working array of table names
        allocate(tmp_tablenames(this%ncols))
        do i = 1,this%ncols
            tmp_tablenames = ""
        enddo

        ! Count number of distinct tables
        idistinct = 0
        do i = 1,this%ncols
            if(.not.any(tmp_tablenames == trim(this%columns(i)%table)))then
                idistinct = idistinct + 1
                tmp_tablenames(idistinct) = trim(this%columns(i)%table)
            endif
        enddo        

        ! Fill in distinct table names to odb2 object
        if(allocated(this%tables)) deallocate(this%tables)
        allocate(this%tables(idistinct))

        this%tables(1:idistinct) = tmp_tablenames(1:idistinct)
        this%ntables = idistinct

        deallocate(tmp_tablenames)

    end subroutine setup_distinct_table_info

    function dbase_view_equal(this,other)
        class(abstract_dbase_view), intent(in)   :: this
        class(abstract_dbase_view), intent(in)   :: other
        logical                                  :: dbase_view_equal
        integer(kind=jpin)                       :: i

        dbase_view_equal = .true.

        ! Check view_name is equal
        dbase_view_equal = (dbase_view_equal .and. (trim(this%view_name) == trim(other%view_name)))

        ! Check primary_key is equal
        dbase_view_equal = (dbase_view_equal .and. (trim(this%primary_key) == trim(other%primary_key)))

        ! Check nrows are equal
        dbase_view_equal = (dbase_view_equal .and. (this%nrows == other%nrows))

        ! Check ncols are equal
        dbase_view_equal = (dbase_view_equal .and. (this%ncols == other%ncols))

        if(allocated(this%columns).and.(size(this%columns,dim=1)==size(other%columns,dim=1)))then
            do i=1,this%ncols
                dbase_view_equal = (dbase_view_equal .and. (this%columns(i)%name == other%columns(i)%name))                   ! Column names
                dbase_view_equal = (dbase_view_equal .and. (this%columns(i)%data_type == other%columns(i)%data_type))         ! Column types
                if(this%columns(i)%data_type == ODB_TYPE_BITFIELD)then
                   dbase_view_equal = (dbase_view_equal .and. (this%columns(i)%bitfield_meta == other%columns(i)%bitfield_meta)) ! Bitfield_meta
                endif
            enddo 
        else
            dbase_view_equal = .false.
        endif

        ! Check data is equal
        if((allocated(this%data).and.allocated(other%data)).and.(size(this%data)==size(other%data)))then
           dbase_view_equal = (dbase_view_equal .and. (all(this%data == other%data)))
        else
           dbase_view_equal = .false.
        endif

    end function dbase_view_equal

    subroutine transfer_data_to_columns(this)
      !! Transfers data to column object data containers from the %data(:,:) array
      class(abstract_dbase_view), intent(inout)   :: this
      integer(kind=jpin)                          :: i
      real(kind=jprl), allocatable                :: realarr(:)
      integer(kind=jpin), allocatable             :: intarr(:)

      allocate(realarr(this%nrows))
      allocate(intarr(this%nrows))

      if(allocated(this%data))then
         do i=1,this%ncols
            select case(this%columns(i)%data_type)
               case(ODB_TYPE_REAL,ODB_TYPE_DOUBLE,ODB_TYPE_STR)
                  realarr(:) = this%data(:,i)            ! TODO: avoid this unnecessary copy
                  call this%columns(i)%data%set_data_real(realarr)
               case(ODB_TYPE_INT,ODB_TYPE_YYYYMMDD,ODB_TYPE_HHMMSS,ODB_TYPE_BITFIELD)
                  intarr(:) = nint(this%data(:,i),jpin)  ! TODO: avoid this unnecessary copy
                  call this%columns(i)%data%set_data_int(intarr)
               case default
                  realarr(:) = this%data(:,i)            ! TODO: avoid this unnecessary copy
                  call this%columns(i)%data%set_data_real(realarr)
            end select
         enddo
         deallocate(this%data)
      endif

      deallocate(realarr)
      deallocate(intarr)

    end subroutine transfer_data_to_columns

    subroutine transfer_data_from_columns(this)
      !! Transfers data from the column object data containers to the view %data(:,:) array
      class(abstract_dbase_view), intent(inout)   :: this
      integer(kind=jpin)                          :: i
      real(kind=jprl), allocatable                :: realarr(:)

      if(allocated(this%data)) deallocate(this%data)
      allocate(this%data(this%nrows,0:this%ncols))
      this%data(:,0) = 0.0_jprl

      do i=1,this%ncols

         ! Decompress if necessary
         if(this%columns(i)%data%is_compressed) call this%columns(i)%data%decompress()

         ! Get the data
         call this%columns(i)%data%get_data_real(realarr)
         this%data(:,i) = realarr(:) ! TODO: avoid this unnecessary copy
         deallocate(realarr)

         call this%columns(i)%data%final()

      enddo

    end subroutine transfer_data_from_columns


    subroutine compress_dbase_view(this)
      !! Compresses the data stored in this view.
      !! Note: this is only effective if data is stored within the column objects and not within the %data(:,:) array.
      !!
      !! Example:
      !!    call myview%compress()
      !!
      class(abstract_dbase_view), intent(inout)   :: this
      integer(kind=jpin)                          :: i

      do i=1,this%ncols
         call this%columns(i)%compress()
      enddo

   end subroutine compress_dbase_view

   subroutine decompress_dbase_view(this)
      !! Decompresses the data stored in this view.
      !!
      !! Example:
      !!    call myview%decompress()
      !!
      class(abstract_dbase_view), intent(inout)   :: this
      integer(kind=jpin)                          :: i

      do i=1,this%ncols
         call this%columns(i)%decompress()
      enddo

   end subroutine decompress_dbase_view

   function serialize_dbase_view(this) result(zbuf)
     !! Serializes the view data into an array of reals. e.g. Useful for message passing.
     !! Example:
     !!    myarr = myview%serialize()
     implicit none
     class(abstract_dbase_view), intent(in)      :: this
     real(kind=jprl), allocatable                :: zbuf(:)           !! View data packed into an array of reals
     integer(kind=jpin)                          :: required_len
     real(kind=jprl), allocatable                :: view_name_zbuf(:)
     real(kind=jprl), allocatable                :: pk_zbuf(:)
     integer(kind=jpin)                          :: len_view_name_zbuf
     integer(kind=jpin)                          :: len_pk_zbuf
     integer(kind=jpin)                          :: len_col_zbuf
     integer(kind=jpin)                          :: len_data
     type(allocatable_container), allocatable    :: col_zbufs(:)
     integer(kind=jpin)                          :: icursor
     integer(kind=jpin)                          :: i
     real(kind=jprl)                             :: zhook

     call dr_hook('dbase_view:serialize',0,zhook)

     required_len = 0

     !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
     ! Section 1. Determine required zbuf(:) length
     !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

     ! len msg
     required_len = required_len + 1

     ! %ncols
     required_len = required_len + 1

     ! %nrows
     required_len = required_len + 1
     
     ! %view_name
     view_name_zbuf = serialize_str_into_real(trim(this%view_name))
     len_view_name_zbuf = size(view_name_zbuf,dim=1)
     required_len = required_len + len_view_name_zbuf + 1

     ! %primary_key
     pk_zbuf = serialize_str_into_real(trim(this%primary_key))
     len_pk_zbuf = size(pk_zbuf,dim=1)
     required_len = required_len + len_pk_zbuf + 1

     ! %columns(:)  ! store buffers in a linked list
     allocate(col_zbufs(this%ncols))
     do i=1,this%ncols
        col_zbufs(i)%realarr = this%columns(i)%serialize()
        required_len = required_len + size(col_zbufs(i)%realarr,dim=1) + 1
     enddo

     ! %data(:,:)
     if(allocated(this%data))then
        len_data = size(this%data,dim=1) * size(this%data,dim=2)
        required_len = required_len + len_data + 2  ! "2" since +1 for lbound and +1 for len_data
     else
        len_data = 0
        required_len = required_len + len_data + 2  !        "      
     endif

     ! end of message
     required_len = required_len + 1

     ! Allocate the buffer
     if(allocated(zbuf)) deallocate(zbuf)
     allocate(zbuf(required_len))

     !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
     ! Secion 2. Put the data into zbuf(:)
     !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
     icursor = 1  

     ! length of the serialized data buffer
     zbuf(icursor) = real(required_len,jprl)
     icursor = icursor + 1
     
     ! %ncols
     zbuf(icursor) = real(this%ncols,jprl)
     icursor = icursor + 1

     ! %nrows
     zbuf(icursor) = real(this%nrows,jprl)
     icursor = icursor + 1

     ! %view_name
     zbuf(icursor) = real(len_view_name_zbuf,jprl)
     icursor = icursor + 1

     zbuf(icursor:icursor+len_view_name_zbuf-1) = view_name_zbuf(:)
     icursor = icursor + len_view_name_zbuf

     ! %primary_key
     zbuf(icursor) = real(len_pk_zbuf,jprl)
     icursor = icursor + 1

     zbuf(icursor:icursor+len_pk_zbuf-1) = pk_zbuf(:)
     icursor = icursor + len_pk_zbuf

     ! %columns(:)
     do i=1,this%ncols
        len_col_zbuf = size(col_zbufs(i)%realarr,dim=1)

        zbuf(icursor) = real(len_col_zbuf,jprl)
        icursor = icursor + 1

        zbuf(icursor:icursor+len_col_zbuf-1) = col_zbufs(i)%realarr(:)
        icursor = icursor + len_col_zbuf

        deallocate(col_zbufs(i)%realarr)
     enddo
 
     ! %data(:,:)
     zbuf(icursor) = real(len_data,jprl)
     icursor = icursor + 1

     if(allocated(this%data))then
        zbuf(icursor) = real(lbound(this%data,dim=2),jprl)
        icursor = icursor + 1

        ! Now put the actual data into the buffer
        zbuf(icursor:icursor+len_data-1) = reshape(this%data,(/ len_data /))
        icursor = icursor + len_data
     else
        zbuf(icursor) = 1   ! lbound (not used in this case)
        icursor = icursor + 1
     endif

     ! End of message
     zbuf(icursor) = -1.0_jprl

     if(icursor /= required_len)then
        write(0,*) "ERROR: dbase_view_mod % serialize_dbase_view()"
        write(0,*) "       Something unexpected has happened..."
        write(0,*) "       After serializing view into buffer, "
        write(0,*) "       expected length = ",required_len
        write(0,*) "       actual length   = ",icursor
        call ifsobs_abort()
     endif

     ! Tidy up
     if(allocated(col_zbufs))      deallocate(col_zbufs)
     if(allocated(pk_zbuf))        deallocate(pk_zbuf)
     if(allocated(view_name_zbuf)) deallocate(view_name_zbuf)   

     call dr_hook('dbase_view:serialize',1,zhook)

   end function serialize_dbase_view

   function deserialize_dbase_view(this,zbuf,only_header) result(rc)
      !! Unpacks data from a real array buffer containing data produced by dbase_view%serialize() into this dbase_view object.
      !! Example:
      !!   z = input_view%serialize()
      !!   nrows = output_view%deserialize(z)
      !!     ! output_view is now a copy of input_view
      class(abstract_dbase_view), intent(inout)   :: this
      real(kind=jprl), allocatable, intent(in)    :: zbuf(:)       !! Array of reals that contain packed view data
      logical, optional, intent(in)               :: only_header   !! If True does not unpack data sections 
      integer(kind=jpin)                          :: rc            !! Return code (nrows in view)
      integer(kind=jpin)                          :: len_buf
      real(kind=jprl), allocatable                :: tmp_zbuf(:)
      integer(kind=jpin)                          :: icursor
      integer(kind=jpin)                          :: i
      integer(kind=jpin)                          :: data_lbound
      integer(kind=jpin)                          :: nj
      integer(kind=jpin)                          :: iend_of_message
      logical                                     :: llonly_header
      real(kind=jprl)                             :: zhook

      call dr_hook('dbase_view:deserialize',0,zhook)

      llonly_header = .false.
      if(present(only_header)) llonly_header = only_header

      rc = 0
      icursor = 1

      ! length of buffer
      len_buf = nint(zbuf(icursor),jpin)
      icursor = icursor + 1

!      if(size(zbuf,dim=1) /= len_buf)then
!         write(0,*) "ERROR: dbase_view_mod % deserialize_dbase_view()"
!         write(0,*) "       Inconsitency between message length encoded in the buffer : ",len_buf
!         write(0,*) "       and the length of the provided buffer                     : ",size(zbuf,dim=1)
!         call ifsobs_abort()
!      endif

      ! %ncols
      this%ncols = nint(zbuf(icursor),jpin)
      icursor = icursor + 1

      ! %nrows
      this%nrows = nint(zbuf(icursor),jpin)
      icursor = icursor + 1

      ! %view_name
      len_buf = nint(zbuf(icursor),jpin)
      icursor = icursor + 1

      allocate(tmp_zbuf(len_buf))
      tmp_zbuf(1:len_buf) = zbuf(icursor:icursor+len_buf-1)
      icursor = icursor + len_buf
      this%view_name = deserialize_str_from_real(tmp_zbuf)
      if(allocated(tmp_zbuf)) deallocate(tmp_zbuf) 

      ! %primary_key
      len_buf = nint(zbuf(icursor),jpin)
      icursor = icursor + 1

      allocate(tmp_zbuf(len_buf))
      tmp_zbuf(1:len_buf) = zbuf(icursor:icursor+len_buf-1)
      icursor = icursor + len_buf
      this%primary_key = deserialize_str_from_real(tmp_zbuf)
      if(allocated(tmp_zbuf)) deallocate(tmp_zbuf) 

      ! %columns(:)
      allocate(this%columns(this%ncols))

      do i=1,this%ncols
          len_buf = nint(zbuf(icursor),jpin)
          icursor = icursor + 1

          allocate(tmp_zbuf(len_buf))
          tmp_zbuf(1:len_buf) = zbuf(icursor:icursor+len_buf-1)
          icursor = icursor + len_buf

          call this%columns(i)%deserialize(tmp_zbuf,llonly_header)

          if(allocated(tmp_zbuf)) deallocate(tmp_zbuf)

      enddo

      
      ! %data(:,:)
      ! Determine if 0:ncols or 1:ncols
      len_buf = zbuf(icursor)
      icursor = icursor + 1

      if(.not.llonly_header)then
         data_lbound = nint(zbuf(icursor),jpin)
         icursor = icursor + 1
   
         select case(data_lbound)
            case(0)
              nj = this%ncols+1
            case(1)
              nj = this%ncols
            case default
              write(0,*) "ERROR: dbase_view_mod % deserialize()"
              write(0,*) "       Unexpected value in packed dbase_view message."
              write(0,*) "       Something has gone wrong."
              call ifsobs_abort()
         end select
         
         if(len_buf > 0)then
            allocate(this%data(this%nrows,data_lbound:this%ncols))
            this%data = reshape(zbuf(icursor:icursor+len_buf-1),shape(this%data))
            icursor = icursor + len_buf
         endif
      else
         icursor = icursor + 1 + len_buf
      endif

      ! End of message
      iend_of_message = nint(zbuf(icursor),jpin)

      if(iend_of_message /= -1_jpin)then
         write(0,*) "ERROR: dbase_view_mod % deserialize()"
         write(0,*) "       Corrupt input message."
         write(0,*) "       Expected to find end of message indicator : -1"
         write(0,*) "       But found                                 : ",iend_of_message
         call ifsobs_abort() 
      endif

      call dr_hook('dbase_view:deserialize',1,zhook)      

   end function deserialize_dbase_view


   subroutine copy_column_meta_from(this,other_view)
        !! Copies column meta data from other_view into this view.
        !! If this view already has columns setup then it will abort.
        !! Example:
        !!      call new_view%copy_column_meta_from(old_view)
        class(abstract_dbase_view), intent(inout)           :: this
        class(abstract_dbase_view), intent(in)              :: other_view
        integer(kind=jpin)                                  :: n_columns
        integer(kind=jpin)                                  :: i

        if(allocated(this%columns))then
            write(0,*) "ERROR: dbase_view_mod % copy_column_meta_from()"
            write(0,*) "       Columns have already been setup in the view you are copying to."
            write(0,*) "       Please check your code."
            call ifsobs_abort()
        endif

        this%ncols = other_view%ncols
        n_columns = size(other_view%columns,dim=1)

        if(n_columns /= this%ncols)then
           write(0,*) "ERROR : dbase_view_mod % copy_column_meta_from()"
           write(0,*) "        Corrupt view."
           write(0,*) "        Inconsistent column metadata in input view : ",trim(other_view%view_name)
           write(0,*) "        %ncols = ",other_view%ncols
           write(0,*) "        But number of columns actually allocated : ",size(other_view%columns,dim=1)
           call ifsobs_abort()
        endif

        allocate(this%columns(n_columns))
        do i=1,n_columns
            call this%columns(i)%copy_meta_from(other_view%columns(i))
        enddo

    end subroutine copy_column_meta_from

    subroutine copy_dbase_view(copy_to_this,this)
       class(abstract_dbase_view), intent(out)                    :: copy_to_this
       class(abstract_dbase_view), intent(in)                     :: this
       integer(kind=jpin)                                         :: data_lbound
       integer(kind=jpin)                                         :: i

       copy_to_this%handle               = this%handle
       copy_to_this%view_name            = this%view_name
       copy_to_this%primary_key          = this%primary_key
       copy_to_this%nrows                = this%nrows
       copy_to_this%ncols                = this%ncols
       copy_to_this%ntables              = this%ntables
       copy_to_this%col_index_hash       = this%col_index_hash
       copy_to_this%nreports             = this%nreports
       copy_to_this%max_datum_per_report = this%max_datum_per_report

       if(allocated(this%data))then
          data_lbound = lbound(this%data,dim=2)
          
          allocate(copy_to_this%data(size(this%data,dim=1),data_lbound:this%ncols))
          copy_to_this%data = this%data

       endif

       if(allocated(this%columns))then
          allocate(copy_to_this%columns(size(this%columns,dim=1)))
          do i=1,size(this%columns,dim=1)
            copy_to_this%columns(i) = this%columns(i)
          enddo
       endif

       if(allocated(this%tables))then
          allocate(copy_to_this%tables(size(this%tables,dim=1)))
          copy_to_this%tables = this%tables
       endif

       if(allocated(this%report_number))then
          allocate(copy_to_this%report_number(size(this%report_number,dim=1)))
          copy_to_this%report_number = this%report_number
       endif

       if(allocated(this%datum_number_in_report))then
          allocate(copy_to_this%datum_number_in_report(size(this%datum_number_in_report,dim=1)))
          copy_to_this%datum_number_in_report = this%datum_number_in_report
       endif

       if(allocated(this%report_start_row))then
          allocate(copy_to_this%report_start_row(size(this%report_start_row,dim=1)))
          copy_to_this%report_start_row = this%report_start_row
       endif

       if(allocated(this%report_end_row))then
          allocate(copy_to_this%report_end_row(size(this%report_end_row,dim=1)))
          copy_to_this%report_end_row = this%report_end_row
       endif


    end subroutine copy_dbase_view    

    subroutine destroy_dbase_view(this)
        !! Destructor: free up memory used by the view
        !! Example:
        !!      call myview%destroy()
        class(abstract_dbase_view),intent(inout) :: this
        integer(kind=jpin)                       :: i

        call this%col_index_hash%final()

        if (allocated(this%columns))then
            do i=1,size(this%columns,dim=1)
                call this%columns(i)%final()
            enddo
            deallocate(this%columns)
        endif

        if (allocated(this%data))                    deallocate(this%data)
        if (allocated(this%tables))                  deallocate(this%tables)
        if (allocated(this%report_number))           deallocate(this%report_number)
        if (allocated(this%datum_number_in_report))  deallocate(this%datum_number_in_report)
        if (allocated(this%report_start_row))        deallocate(this%report_start_row)
        if (allocated(this%report_end_row))          deallocate(this%report_end_row)

        this%nrows   = 0
        this%ncols   = 0
        this%ntables = 0
        this%nreports = 0
        this%max_datum_per_report = 0

   end subroutine destroy_dbase_view

end module dbase_view_mod

