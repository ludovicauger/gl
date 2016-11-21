module dbase_view_mod
    use dbase_kinds_mod
    use hash_map_mod
    use yomhook   ,only : lhook, dr_hook
    

    implicit none
    private

    type realptr
        ! Allows an array of pointers (used in schema specific dbase_view_ifs)
        real(kind=jprl), dimension(:), pointer :: p => null()
    end type realptr

    type bit
        character(len=strlen)               :: bitname = ""
        integer(kind=jpin)                  :: nbits = 0
    end type bit

    type bitfield
        character(len=strlen)               :: name
        type(bit), allocatable              :: members(:)
    end type bitfield

    type column_meta
        integer(kind=jpin)                  :: ncols
        character(len=strlen), allocatable  :: colnames(:)
        integer(kind=jpin), allocatable     :: coltypes(:)
        type(bitfield), allocatable         :: bitfields(:)
    end type column_meta

    type dbase_view
        !! Encapsulates observational data from a database assuming an ODB-like data model e.g. ODB-types and schema (<column_name>@<table_name>)
        integer(kind=jpin)                  :: handle       = -1   !! View handle
        character(len=strlen)               :: view_name    = ""   !! Name of the view e.g. name of the SQL query which generated it, or table name.
        real(kind=jprl), allocatable        :: data(:,:)           !! Data cast as floating point values [rows,columns]
        integer(kind=jpin)                  :: nrows        = 0    !! Number of rows
        integer(kind=jpin)                  :: ncols        = 0    !! Number of columns
        character(len=strlen), allocatable  :: colnames(:)         !! Array of column names
        integer(kind=jpin), allocatable     :: coltypes(:)         !! Array of column types (using types defined in dbase_kinds_mod)
        character(len=strlen), allocatable  :: coltables(:)        !! Array describing which table each column belongs to
        type(bitfield), allocatable         :: bitfields(:)        !! Bitfield information (linked list)
        integer(kind=jpin)                  :: ntables      = 0    !! Number of distinct tables that have columns in this view
        character(len=strlen), allocatable  :: tables(:)           !! Array of names of distinct tables, for which there are columns in this view
        type(hash_map),private              :: col_index_hash      !! Hash map to store column indexes in view: e.g.  'obsvalue@body' => index 2

! For compatibility mode only
        integer(kind=jpin), allocatable     :: mlnkh2b(:)          !! Array describing index of first body row for each header row [Compatibility mode:  reproduces old cma2odb functionality]
        integer(kind=jpin), allocatable     :: mbodyjobs(:)        !! Array describing index of header row that a given body row belongs to [Compatibilitt mode: reproduces old cma2odb functionality]
#include"compat_mdb_members.h"
#include"compat_mdb_col_array_members.h"
#include"compat_mdb_table_array_members.h"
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
        procedure, public                   :: fill_2d_real4
        procedure, public                   :: fill_2d_real8
        generic,   public                   :: fill_2d => fill_2d_int, fill_2d_real4, fill_2d_real8
        procedure, public                   :: create_subview_for_table
        procedure, public                   :: find_common_column_idx
        procedure, public                   :: copy_common_columns_from
        procedure, public                   :: trim_mdi
        procedure, public                   :: trim_links
        procedure, public                   :: fill_mdi
        procedure, public                   :: print_summary
        procedure, public                   :: compatibility_mode
        procedure, private                  :: setup_distinct_table_info
        procedure, private                  :: setup_colid_hashmap
        procedure, private                  :: setup_column_tables
        procedure, public                   :: destroy  ! or final :: ?
    end type dbase_view
 
   public :: dbase_view, bitfield, bit, column_meta

contains

    function get_nrows(this) result(nrows)
        !! Return the number of rows in the view
        !! Example:
        !!   n = myview%get_nrows()
        class(dbase_view), intent(in)              :: this
        integer(kind=jpin)                         :: nrows  !! Number of rows

        nrows = this%nrows
    end function get_nrows

    function get_ncols(this) result(ncols)
        !! Return the number of columns in the view
        !! Example:
        !!   n = myview%get_ncols()
        class(dbase_view), intent(in)              :: this
        integer(kind=jpin)                         :: ncols  !! Number of columns

        ncols = this%ncols
    end function get_ncols

    function set_nrows(this,nrows) result(rc)
        !! Set the number of rows in the view.
        !! Example:
        !!   rc = myview%set_nrows(25)
        !!
        !!  Note: If the %data array has previously been allocated then it is deallocated so that it is not inconsistent with the nrows description. 
        !!        If number of columns has already been specified then the data array is allocated with [nrows,ncols].
        class(dbase_view), intent(inout)           :: this
        integer(kind=jpin), intent(in)             :: nrows  !! Number of rows
        integer(kind=jpin)                         :: rc     !! Return code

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

        class(dbase_view), intent(inout)           :: this
        integer(kind=jpin), intent(in)             :: ncols  !! Number of columns
        integer(kind=jpin)                         :: rc     !! Return code

        rc = 0
        this%ncols = ncols

        if(allocated(this%data)) deallocate(this%data)
        if((this%nrows /= 0).and.(this%ncols /= 0)) allocate(this%data(this%nrows,this%ncols))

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
        class(dbase_view), intent(in)              :: this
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
        class(dbase_view), intent(inout)           :: this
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

    function get_colnames(this) result(out_colnames)
        !! Get array containing names of all columns in the view.
        !! Example:
        !!   names(:) = myview%get_colnames()
        class(dbase_view), intent(in)              :: this
        character(len=strlen), allocatable         :: out_colnames(:)  !! Array of column names

        if(this%ncols == 0) return

        allocate(out_colnames(this%ncols))
        if(size(this%colnames,dim=1) /= this%ncols)then
           write(0,*) 'ERROR: dbase_view_mod %get_colnames()'
           write(0,*) '       Inconsistency between view %ncols and size of colnames(:) array'
           write(0,*) '       Please check your code.'
           write(0,*) 'ABORTING.'
           call exit(1)
        endif

        out_colnames(:) = this%colnames(:)
        
    end function get_colnames

    function get_coltypes(this) result(out_coltypes)
        !! Get array describing types of all columns in the view. Types are specified using the parameters in dbase_kinds_mod.
        !! Example:
        !!   types(:) = myview%get_coltypes()
        class(dbase_view), intent(in)              :: this
        integer(kind=jpin), allocatable            :: out_coltypes(:)  !! Array describing column types

        if(this%ncols == 0) return

        allocate(out_coltypes(this%ncols))
        if(size(this%coltypes,dim=1) /= this%ncols)then
           write(0,*) 'ERROR: dbase_view_mod %get_coltypes()'
           write(0,*) '       Inconsistency between view %ncols and size of coltypes(:) array'
           write(0,*) '       Please check your code.'
           write(0,*) 'ABORTING.'
           call exit(1)
        endif

        out_coltypes(:) = this%coltypes(:)

    end function get_coltypes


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
        class(dbase_view), intent(inout)           :: this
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
           write(0,*) '       view %ncols : ',this%ncols
           write(0,*) '       size(in_colnames) : ',ncols
           write(0,*) 'ABORTING.'
           call exit(1)
        endif

        ! Set this%ncols if not yet set
        if(this%ncols == 0) rc = this%set_ncols(ncols)

        ! Allocate the colnames array
        if(allocated(this%colnames)) deallocate(this%colnames)
        allocate(this%colnames(ncols))

        ! Copy the colnames into the view
        do i=1,ncols
           this%colnames(i) = trim(in_colnames(i))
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
        class(dbase_view), intent(inout)             :: this
        integer(kind=jpin), intent(in)               :: in_coltypes(:)  !! Array describing types of all columns
        integer(kind=jpin)                           :: rc              !! Return code (number of columns in the view)
        integer(kind=jpin)                           :: ncols

        ncols = size(in_coltypes,dim=1)

        ! Consistency check
        if((this%ncols /= 0).and.(this%ncols /= ncols))then
           write(0,*) 'ERROR: dbase_view_mod %set_coltypes()'
           write(0,*) '       The dimension of the coltypes array provided to set_coltypes()'
           write(0,*) '       was different to the number of columns already set in the view.'
           write(0,*) '       view %ncols : ',this%ncols
           write(0,*) '       size(in_coltypes) : ',ncols
           write(0,*) 'ABORTING.'
           call exit(1)
        endif

        ! Set this%ncols if not yet set
        if(this%ncols == 0) rc = this%set_ncols(ncols)

        ! Allocate the coltypes array
        if(allocated(this%coltypes)) deallocate(this%coltypes)
        allocate(this%coltypes(ncols))

        ! Copy the coltypes into the view
        this%coltypes(:) = in_coltypes(:)

        rc = this%ncols

    end function set_coltypes


    function get_column_ptr(this,colname) result(col_array)
        !! Returns a pointer to the values in the column specified by colname.
        !! Example:
        !!   myvals => myview%get_column_ptr("fg_depar@body")
        !!   print*, myvals(:)
        class(dbase_view), intent(inout),target    :: this
        character(len=*), intent(in)               :: colname      !! Name of column to which you want a pointer
        real(kind=jprl), pointer                   :: col_array(:) !! Output pointer to the array of values in the column.
        integer(kind=jpin)                         :: i, ncols

        if (size(this%colnames)==0)then
             write(0,*) "Error : column names not filled for this view... something has gone wrong."
             call exit(1)
        endif

        i = this%get_column_index(colname)

        col_array => this%data(:,i)
               
    end function get_column_ptr

    function copy_column_int(this,colname) result(col_array)
        !! Copies the data values from the specified column into a 1-dimensional array of integers.
        !! Example:
        !!    my_int_vals(:) = myview%copy_column_int("seqno@hdr")
        class(dbase_view), intent(inout)        :: this
        character(len=*), intent(in)            :: colname               !! Name of column that you want to copy the values from
        integer(kind=jpin)                      :: col_array(this%nrows) !! Output array of values from the column (cast to integers)
        real(kind=jprl), pointer                :: col_array_ptr(:)

        col_array_ptr => this%get_column_ptr(colname)
        col_array = nint(col_array_ptr(:))
        nullify(col_array_ptr)

    end function copy_column_int

    function copy_column_real(this,colname) result(col_array)
        !! Copies the data values from the specified column into a 1-dimensional array of real numbers.
        !! Example:
        !!    my_real_vals(:) = myview%copy_column_real("obsvalue@body")
        class(dbase_view), intent(inout)        :: this
        character(len=*), intent(in)            :: colname               !! Name of column that you want to copy the values from
        real(kind=jprl)                         :: col_array(this%nrows) !! Output array of values from the column (cast to reals)
        real(kind=jprl), pointer                :: col_array_ptr(:)

        col_array_ptr => this%get_column_ptr(colname)
        col_array = col_array_ptr(:)
        nullify(col_array_ptr)

    end function copy_column_real

    subroutine compatibility_mode(this)
        !! Activate "compatibility mode".
        !! Example:
        !!   For compatibility with the old "cma2odb" interface to ODB in IFS, certain functionality (MLNKH2B, MBODYJOBS, MDB column indexes) is replicated here in ifsobs.
        !!   This is only intended for use during the transitionary period and should eventually be removed.
        !!
        !!   call myview%compatibility_mode()   ! Turns compatibility mode on
        class(dbase_view), intent(inout)        :: this
        real(kind=jprl), pointer                :: seqno_ptr(:)
        integer(kind=jpin)                      :: i_body
        integer(kind=jpin)                      :: i_hdr
        integer(kind=jpin)                      :: i
        integer(kind=jpin)                      :: prev_seqno
        integer(kind=jpin)                      :: i_tindex ! table array index using in .h file

        if((this%nrows> 0).and.(allocated(this%data)))then
            seqno_ptr => this%get_column_ptr('seqno@hdr')

            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            ! Set up MLNKH2B
            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

            ! First pass through data; 
            !  count how many hdr rows there are 
            !  so that you can allocate your mlnkh2b array to the required dimensions.
            prev_seqno = seqno_ptr(1)
            i_hdr = 1
            do i_body=2,this%nrows
                if (seqno_ptr(i_body) /= prev_seqno) then
                    i_hdr = i_hdr + 1
                    prev_seqno = seqno_ptr(i_body)
                end if
            enddo

            allocate(this%mlnkh2b(i_hdr+1))
            allocate(this%mbodyjobs(this%nrows))

            ! Second pass through data;
            !  fill the mlnkh2b array
            this%mlnkh2b(1) = 1
            this%mbodyjobs(1) = 1
            i_hdr = 1
            prev_seqno = seqno_ptr(1)
            do i_body=2,this%nrows
                if (seqno_ptr(i_body) /= prev_seqno) then
                    i_hdr = i_hdr + 1
                    this%mlnkh2b(i_hdr) = i_body
                    prev_seqno = seqno_ptr(i_body)
                end if
                this%mbodyjobs(i_body) = i_hdr
            enddo
            this%mlnkh2b(i_hdr+1) = i_body

            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
            ! Fill MDB column pointer values
            !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

            do i=1,this%ncols
#include"compat_fill_mdb_table_array_members.h"
                select case (trim(this%colnames(i)))
#include"compat_fill_mdb_members.h"
#include"compat_fill_mdb_col_array_members.h"
                end select
            enddo

            nullify(seqno_ptr)
        endif
    end subroutine compatibility_mode

    function get_column_index(this,required_col_name) result(i)
        !! Returns the index of the requested column.
        !! Example:
        !!   idx = myview%get_column_index("obsvalue@body")
        class(dbase_view),intent(in)    :: this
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
            if(trim(this%colnames(i)) == trim(required_col_name))then
                found = .true.
                exit
            endif
        enddo


        if(.not.found) then 
            write(0,*) 'Aborting: get_column_index ',trim(required_col_name),' not found in view: ',trim(this%view_name)
            write(0,*) '            Please consider adding it to the query that created this view. e.g. add this column to the sql file.'
            call exit(1)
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
        class(dbase_view),intent(inout) :: this
        real(kind=jprl)                 :: zhook_handle

        if (lhook) call dr_hook('dbase_view: postproc_columns',0,zhook_handle)

        call this%setup_column_tables()
!        call this%setup_colid_hashmap()   ! Note: for now, the hashmap column id lookup has been disabled

        if (lhook) call dr_hook('dbase_view: postproc_columns',1,zhook_handle)

    end subroutine postproc_columns

    subroutine setup_colid_hashmap(this)
        !! Creates a hashmap for the column indexes; intended to allow faster column index lookups.
        class(dbase_view),intent(inout) :: this
        integer(kind=jpin)              :: i,rc
        real(kind=jprl)                 :: zhook_handle

        if (lhook) call dr_hook('dbase_view: setup_colid_hashmap',0,zhook_handle)

        if(this%ncols > 0)then
            if(.not.allocated(this%colnames))then
                write(0,*) "Error : column names not yet set up. Something has gone wrong."
                call exit(1)
            endif

            call this%col_index_hash%init()

            do i=1,this%ncols
                rc = this%col_index_hash%put(trim(this%colnames(i)),i)
            enddo
        endif

        if (lhook) call dr_hook('dbase_view: setup_colid_hashmap',1,zhook_handle)

    end subroutine setup_colid_hashmap


    subroutine setup_column_tables(this)
        !! Fills an array of table names which describe which table each column in the view belongs to.
        class(dbase_view),intent(inout) :: this
        integer(kind=jpin)              :: i,ic

        if(this%ncols > 0)then
            if(.not.allocated(this%colnames))then
                write(0,*) "Error : column names not yet set up. Something has gone wrong."
                call exit(1)
            endif
            
            if(allocated(this%coltables)) deallocate(this%coltables)
            allocate(this%coltables(this%ncols))

            do i=1,this%ncols
                ic = index(this%colnames(i),"@")
                if(ic /= 0) this%coltables(i) = this%colnames(i)(ic+1:)
            enddo
        endif

        call this%setup_distinct_table_info()

    end subroutine setup_column_tables


    subroutine fill_2d_real8(this,rarray,required_col_name,rmdi)
        !! Populates a two-dimensional real array with values from a single specified column, normalizled by a normalization key.
        !! Example:
        !!   call myview%fill_2d(my_real_array(:,:),"obsvalue@body")
        !!  
        !!   For example, obsvalue@body may contain brightness temperatures from a satellite for nreports * nchannels.
        !!   This routine will return an array dimensioned [nreports,nchannels]. 
        !!   Note: this procedure can be accessed using the generic %fill_2d() procedure which works for both integer and real arrays.
        class(dbase_view),intent(in)                    :: this
        real(kind=jprl),dimension(:,:),intent(inout)    :: rarray                  !! Array to be filled with values from the requested column
        character(len=*),intent(in)                     :: required_col_name       !! Name of column from which you want to copy values
        real(kind=jprl),intent(in),optional             :: rmdi                    !! Missing data value (if provided, overrides default)
        integer(kind=jpin)                              :: nhdr_rows,max_body_rows
        real(kind=jprl)                                 :: mdi
        integer(kind=jpin)                              :: i_required_col
        integer(kind=jpin)                              :: i_seqno
        integer(kind=jpin)                              :: i, ihdr, ibody, nbody_rows
        integer(kind=jpin)                              :: seqno, prev_seqno
        real(kind=jprl)                                 :: zhook_handle

        if (lhook) call dr_hook('ODB:FILL_2D_REAL',0,zhook_handle)

        if(present(rmdi))then
            mdi = rmdi
        else
            mdi = ODB_REAL_MDI
        endif
            
        i_required_col = this%get_column_index(required_col_name)
        i_seqno = this%get_column_index('seqno@hdr')   ! TODO: remove hard-wire to seqno@hdr and use dbase%normalization_key instead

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

    end subroutine fill_2d_real8

    subroutine fill_2d_real4(this,rarray,required_col_name,rmdi)
        ! Uses 'seqno@hdr' to determine hdr/body level relationships
        ! Assumed that usually will be called with body level views, although hdr level views will work fine too.

        class(dbase_view),intent(in)                    :: this
        real(kind=jprk),dimension(:,:),intent(inout)    :: rarray
        character(len=*),intent(in)                     :: required_col_name
        real(kind=jprk),intent(in),OPTIONAL             :: rmdi
        integer(kind=jpin)                              :: nhdr_rows,max_body_rows
        real(kind=jprk)                                 :: mdi
        integer(kind=jpin)                              :: i_required_col
        integer(kind=jpin)                              :: i_seqno
        integer(kind=jpin)                              :: i, ihdr, ibody, nbody_rows
        integer(kind=jpin)                              :: seqno, prev_seqno
        real(kind=jprl)                                 :: zhook_handle

        if (lhook) call dr_hook('ODB:FILL_2D_REAL',0,zhook_handle)

        if(present(rmdi))then
            mdi = rmdi
        else
            mdi = real(ODB_REAL_MDI,jprk)
        endif
            
        i_required_col = this%get_column_index(required_col_name)
        i_seqno = this%get_column_index('seqno@hdr')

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
            rarray(ihdr,ibody) = real(this%data(i,i_required_col),jprk)
          enddo
        endif

        if (lhook) call dr_hook('ODB:FILL_2D_REAL',1,zhook_handle)

    end subroutine fill_2d_real4

    subroutine fill_2d_int(this,iarray,required_col_name,kmdi)
        !! Populates a two-dimensional array with values from a single specified column (cast as integers), normalizled by a normalization key.
        !! Example:
        !!   
        !!   call myview%fill_2d(my_int_array(:,:),"vertco_reference_1@body")
        !! 
        !!   For example, vertco_reference_1@body may contain channel numbers from a satellite with nreports * nchannels.
        !!   This routine will return an array dimensioned [nreports,nchannels]. 
        !!   Note: this procedure can be accessed using the generic %fill_2d() procedure which works for both integer and real arrays.
        class(dbase_view),intent(in)                    :: this
        integer(kind=jpin),dimension(:,:),intent(inout) :: iarray                  !! Array to be filled with values from specified column (cast as integers) 
        character(len=*),intent(in)                     :: required_col_name       !! Name of column from which you want to copy values
        integer(kind=jpin),intent(in),OPTIONAL          :: kmdi                    !! Missing data value (if provided, overrides default)
        integer(kind=jpin)                              :: nhdr_rows,max_body_rows
        integer(kind=jpin)                              :: mdi
        integer(kind=jpin)                              :: i_required_col
        integer(kind=jpin)                              :: i_seqno
        integer(kind=jpin)                              :: i, ihdr, ibody, nbody_rows
        integer(kind=jpin)                              :: seqno, prev_seqno
        real(kind=jprl)                                 :: zhook_handle

        if (lhook) call dr_hook('ODB:FILL_2D_INT',0,zhook_handle)

        if(present(kmdi))then
            mdi = kmdi
        else
            mdi = INT_MDI
        endif
            
        i_required_col = this%get_column_index(required_col_name)
        i_seqno = this%get_column_index('seqno@hdr')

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

    function create_subview_for_table(this,tablename,subview,normalise) result(rc)
        !! Creates a new view object composed only of columns (and their data values) which belong to the requested table.
        !! Example:
        !!
        !!    Suppose view_a has the following columns:   seqno@hdr,lat@hdr,lon@hdr,obsvalue@body,vertco_reference_1@body
        !!
        !!      rc = view_a%create_subview_for_table("@body",view_b)
        !! 
        !!    view_b now contains the following columns (and their data values):  obsvalue@body, vertco_reference_1@body
        class(dbase_view),intent(in)          :: this
        character(len=*),intent(in)           :: tablename         !! Name of table from which you want to copy columns
        class(dbase_view),intent(inout)       :: subview           !! New view composed of columns and data from the requested table
        character(len=*),intent(in),optional  :: normalise         !! Name of column used as normalization key. If provided, view is normalized.
        integer(kind=jpin)                    :: rc                !! Return code : number of columns in the newly created view
        integer(kind=jpin)                    :: i,j,ic
        integer(kind=jpin)                    :: ncols_to_be_copied
        integer(kind=jpin),allocatable        :: col_indices_to_copy(:)
        integer(kind=jpin)                    :: norm_index,  prev_pk, nhdr_aligned
        logical                               :: do_normalisation

        if(present(normalise))then
            do_normalisation = .true.
        else
            do_normalisation = .false.
        endif

        ! Count how many columns there are for tablename (loop through coltables)
        ncols_to_be_copied = 0
        do i=1,this%ncols
            if(trim(this%coltables(i)) == trim(tablename)) ncols_to_be_copied = ncols_to_be_copied + 1
        enddo

        ! Setup index array of columns needed to be extracted
        allocate(col_indices_to_copy(ncols_to_be_copied))
        col_indices_to_copy(:) = -1
        ic = 0
        do i=1,this%ncols
            if(trim(this%coltables(i)) == trim(tablename))then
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

        if(allocated(subview%colnames)) deallocate(subview%colnames)
        allocate(subview%colnames(subview%ncols))

        if(allocated(subview%coltypes)) deallocate(subview%coltypes)
        allocate(subview%coltypes(subview%ncols))

        if(allocated(subview%coltables)) deallocate(subview%coltables)
        allocate(subview%coltables(subview%ncols))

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
            subview%colnames(i) = this%colnames(col_indices_to_copy(i))
            subview%coltypes(i) = this%coltypes(col_indices_to_copy(i))
            subview%coltables(i) = this%coltables(col_indices_to_copy(i))
        enddo

        deallocate(col_indices_to_copy)

        rc = subview%ncols
        
    end function create_subview_for_table

    subroutine find_common_column_idx(this_view,from_view,n_to_copy,indices_copy_from,indices_copy_to)
        !! Given two views, this routine returns the indexes of columns that are in both views.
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
        class(dbase_view), intent(inout)                :: this_view
        class(dbase_view), intent(in)                   :: from_view            !! View that you want to compare against
        integer(kind=jpin), intent(out)                 :: n_to_copy            !! Number of columns that are in both views
        integer(kind=jpin),allocatable, intent(out)     :: indices_copy_from(:) !! Indices of matching columns in from_view
        integer(kind=jpin),allocatable, intent(out)     :: indices_copy_to(:)   !! Indices of matching columns in this_view
        integer(kind=jpin)                              :: i, j, ifrom, ito
        
        ! Count how many columns from from_view are in this_view
        n_to_copy = 0
        do i=1,from_view%ncols
            if(any(this_view%colnames == from_view%colnames(i))) n_to_copy = n_to_copy + 1
        enddo

        allocate(indices_copy_from(n_to_copy))
        allocate(indices_copy_to(n_to_copy))

        ! Store column indices
        ifrom = 1
        ito   = 1
        do j=1,this_view%ncols
            do i=1,from_view%ncols
                if(this_view%colnames(j) == from_view%colnames(i))then
                    indices_copy_from(ifrom) = i
                    ifrom = ifrom + 1
                    indices_copy_to(ito) = j
                    ito = ito + 1 
                    exit
                endif
            enddo
        enddo

    end subroutine find_common_column_idx

    function copy_common_columns_from(this_view,from_view,offset,nrows) result(ncols)
        !! Copies values from supplied view into this view, for columns that are common to both views.
        !! Example:
        !!    ncols_copied = myview%copy_common_columns_from(other_view)
        class(dbase_view), intent(inout)                :: this_view   !! View to which you are copying values
        class(dbase_view), intent(in)                   :: from_view   !! View from which you want to copy values
        integer(kind=jpin), intent(in), optional        :: offset      !! Optionally, only values from offset are copied
        integer(kind=jpin), intent(in), optional        :: nrows       !! Optionally, only nrows (from offset) are copied
        integer(kind=jpin)                              :: ncols       !! Number of columns that are in both views
        logical                                         :: do_nrows
        integer(kind=jpin)                              :: n_to_copy
        integer(kind=jpin)                              :: i, j, ifrom, ito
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
            call exit(1)
        endif

        if(.not.do_nrows)then
            if(this_view%nrows /= from_view%nrows)then  
                write(0,*) 'Error: "copy_common_columns_from" number of rows in two views do not match; coding error?'
                call exit(1)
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
        class(dbase_view),intent(inout) :: this
        class(dbase_view),intent(out)   :: outview   !! Output view containing data for columns that were not MDI
        real(kind=jprl)                 :: mdi
        logical,allocatable             :: keepcol(:)
        integer(kind=jpin)              :: i,icol,ibit,j,k
        integer(kind=jpin)              :: n_to_keep, n_bitfields_to_keep
        real(kind=jprl)                 :: zhook

        call dr_hook('dbase_view:trim_mdi',0,zhook)

        allocate(keepcol(this%ncols))
        keepcol(:) = .true.
        n_to_keep = this%ncols
        n_bitfields_to_keep = size(this%bitfields,dim=1)

        ! Loop over view columns
        do i=1,this%ncols
            ! Find MDI for this column
            select case(this%coltypes(i))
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
                if(this%coltypes(i) == ODB_TYPE_BITFIELD) n_bitfields_to_keep = n_bitfields_to_keep - 1
            endif
        enddo

        ! Construct the output view
        outview%nrows = this%nrows
        outview%ncols = n_to_keep

        outview%view_name = this%view_name
        
        allocate(outview%colnames(outview%ncols))
        allocate(outview%coltypes(outview%ncols))
        allocate(outview%coltables(outview%ncols))
        allocate(outview%bitfields(n_bitfields_to_keep))
        allocate(outview%data(outview%nrows,outview%ncols))

        ! Copy required columns across
        icol = 0
        ibit = 0
        do i=1,this%ncols
            if(.not.keepcol(i)) cycle

            icol = icol + 1
            outview%data(:,icol)    = this%data(:,i)
            outview%colnames(icol)  = this%colnames(i)
            outview%coltypes(icol)  = this%coltypes(i)
            outview%coltables(icol) = this%coltables(i)
            
            ! Copy required bitfields across
            if(this%coltypes(i) == ODB_TYPE_BITFIELD)then
                do j=1,size(this%bitfields,dim=1)
                    if(trim(this%bitfields(j)%name) == trim(this%colnames(i)))then
                        ibit = ibit + 1
                        outview%bitfields(ibit)%name = this%bitfields(j)%name
                        allocate(outview%bitfields(ibit)%members(size(this%bitfields(j)%members,dim=1)))
                        do k=1,size(this%bitfields(j)%members,dim=1)
                            outview%bitfields(ibit)%members(k) = this%bitfields(j)%members(k)
                        enddo
                    endif
                enddo
            endif
        enddo

        deallocate(keepcol)
        call dr_hook('dbase_view:trim_mdi',1,zhook)

    end subroutine trim_mdi

    subroutine trim_links(this,outview)
        !! Creates a new view, identical to this view, but with link columns (ODB_TYPE_LINKOFF, ODB_TYPE_LINKLEN) removed.
        !!
        !! Example:
        !!   call myview%trim_links(new_view)
        class(dbase_view),intent(inout) :: this
        class(dbase_view),intent(out)   :: outview   !! Output view containg all data from "this" except link columns
        logical,allocatable             :: keepcol(:)
        integer(kind=jpin)              :: i,icol,ibit,j,k
        integer(kind=jpin)              :: n_to_keep, n_bitfields_to_keep
        real(kind=jprl)                 :: zhook
        call dr_hook('dbase_view:trim_links',0,zhook)

        allocate(keepcol(this%ncols))
        keepcol(:) = .true.
        n_to_keep = this%ncols
        n_bitfields_to_keep = size(this%bitfields,dim=1)

        ! Loop over view columns
        do i=1,this%ncols
            ! If column is a link collumn then forget that column
            if((this%coltypes(i) == ODB_TYPE_LINKLEN).or.(this%coltypes(i) == ODB_TYPE_LINKOFF))then
                n_to_keep = n_to_keep - 1
                keepcol(i) = .false.
            endif
        enddo
    
        ! Construct the output view
        outview%nrows = this%nrows
        outview%ncols = n_to_keep

        outview%view_name = this%view_name

        if(allocated(outview%colnames))   deallocate(outview%colnames)
        if(allocated(outview%coltypes))   deallocate(outview%coltypes)
        if(allocated(outview%coltables))  deallocate(outview%coltables)
        if(allocated(outview%bitfields))  deallocate(outview%bitfields)
        if(allocated(outview%data))       deallocate(outview%data)

        allocate(outview%colnames(outview%ncols))
        allocate(outview%coltypes(outview%ncols))
        allocate(outview%coltables(outview%ncols))
        allocate(outview%bitfields(n_bitfields_to_keep))
        allocate(outview%data(outview%nrows,outview%ncols))

        ! Copy required columns across
        icol = 0
        ibit = 0
        do i=1,this%ncols
            if(keepcol(i))then
                icol = icol + 1
                outview%data(:,icol)    = this%data(:,i)
                outview%colnames(icol)  = this%colnames(i)
                outview%coltypes(icol)  = this%coltypes(i)
                outview%coltables(icol) = this%coltables(i)
            endif
            
            ! Copy required bitfields across
            if(this%coltypes(i) == ODB_TYPE_BITFIELD)then
                do j=1,size(this%bitfields,dim=1)
                    if(trim(this%bitfields(j)%name) == trim(this%colnames(i)))then
                        ibit = ibit + 1
                        outview%bitfields(ibit)%name = this%bitfields(j)%name
                        allocate(outview%bitfields(ibit)%members(size(this%bitfields(j)%members,dim=1)))
                        do k=1,size(this%bitfields(j)%members,dim=1)
                            outview%bitfields(ibit)%members(k) = this%bitfields(j)%members(k)
                        enddo
                    endif
                enddo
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
        class(dbase_view), intent(inout)  :: this
        integer(kind=jpin)                :: i
        real(kind=jprl)                   :: zhook
        call dr_hook('dbase_view:fill_mdi',0,zhook)

        if(allocated(this%data))then
            do i=1,this%ncols
                select case(this%coltypes(i))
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

    subroutine print_summary(this)
        !! Print a human-readable summary of the view, including column names, types and data statistics.
        !!
        !! Example:
        !!   call myview%print_summary()
        implicit none
        class(dbase_view), intent(in)       :: this
        integer(kind=jpin)                  :: i,ifew
        real(kind=jprl)                     :: mean
        character(len=short_strlen)         :: coltype_str

        write(0,*) 'dbase_view summary:'
        write(0,*) '   --'
        write(0,*) '   view_name : ',trim(this%view_name)
        write(0,*) '   nrows     : ',this%nrows
        write(0,*) '   ncols     : ',this%ncols
        write(0,*) '   --'
        write(0,*) '   Columns:'

        do i = 1,this%ncols
           write(0,*) '      "',trim(this%colnames(i)),'"'
           select case (this%coltypes(i))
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
           ifew = min(4,this%nrows)
           write(0,*) '         First few values : ',this%data(1:ifew,i)
           write(0,*) '         Min              : ',minval(this%data(:,i))
           write(0,*) '         Max              : ',maxval(this%data(:,i))
           mean = sum(this%data(:,i)) / this%nrows
           write(0,*) '         Mean             : ',mean
           write(0,*) '         Stdev            : ',sqrt(sum((this%data(:,i)-mean)**2) / this%nrows) 
       
        enddo
        write(0,*) '   ---'

    end subroutine print_summary

    subroutine setup_distinct_table_info(this)
        class(dbase_view), intent(inout)    :: this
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
            if(.not.any(tmp_tablenames == trim(this%coltables(i))))then
                idistinct = idistinct + 1
                tmp_tablenames(idistinct) = trim(this%coltables(i))
            endif
        enddo        

        ! Fill in distinct table names to odb2 object
        if(allocated(this%tables)) deallocate(this%tables)
        allocate(this%tables(idistinct))

        this%tables(1:idistinct) = tmp_tablenames(1:idistinct)
        this%ntables = idistinct

        deallocate(tmp_tablenames)

    end subroutine setup_distinct_table_info

    subroutine destroy(this)
        !! Destructor: free up memory used by the view
        !! Example:
        !!      call myview%destroy()
        class(dbase_view),intent(inout) :: this
        integer(kind=jpin)              :: i

        ! Deallocate bitfields
        if(allocated(this%bitfields))then
           do i=1,size(this%bitfields(:))
              if(allocated(this%bitfields(i)%members))then
                 deallocate(this%bitfields(i)%members)          
              endif
           enddo
        endif

        call this%col_index_hash%final()
        if (allocated(this%data))               deallocate(this%data)
        if (allocated(this%colnames))           deallocate(this%colnames)
        if (allocated(this%coltypes))           deallocate(this%coltypes)
        if (allocated(this%coltables))          deallocate(this%coltables)
        if (allocated(this%mlnkh2b))            deallocate(this%mlnkh2b)
        if (allocated(this%mbodyjobs))          deallocate(this%mbodyjobs)
        if (allocated(this%bitfields))          deallocate(this%bitfields)
        if (allocated(this%tables))             deallocate(this%tables)

        this%nrows   = 0
        this%ncols   = 0
        this%ntables = 0

    end subroutine destroy

end module dbase_view_mod

