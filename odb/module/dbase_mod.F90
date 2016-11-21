module dbase_mod

    use dbase_kinds_mod
    use dbase_view_mod
    use ll_mod          ! linked list

    implicit none

    type, abstract, public  :: dbase
        !! Abstract DBase class:
        !!   This class provides access to database libraries and uses dbase_view objects as input/output.
        !!   Following odb1 convention, the data may (optionally) be partitioned into pools.
        !!   Other derived types (e.g. odb1_dbase, ascii_dbase, netcdf_dbase etc) implement the functions
        character(len=long_strlen)         :: filename      = ""            !! Location of database 
        integer(kind=jpin)                 :: handle        = ODB_INT_MDI   !! Database handle
        logical                            :: readonly      = .true.        !! Is this database in readonly mode?
        logical                            :: inuse         = .false.       !! Is this database currently being used?
        integer(kind=jpin)                 :: npools        = 1             !! Number of pools/partitions in the database
        integer(kind=jpin)                 :: nlocal_pools  = 1             !! Number of pools owned by local processor
        integer(kind=jpin), allocatable    :: local_pool_ids(:)             !! ids of pools owned by this processor
        integer(kind=jpin)                 :: procid        = ODB_INT_MDI   !! id of this processor
        integer(kind=jpin)                 :: nproc         = ODB_INT_MDI   !! Number of processors in total across the parallel application
        type(ll)                           :: column_meta_cache             !! Cache of column metadata (used as an optimisation) DO NOT DOCUMENT
    contains
        procedure(generic_open),    deferred, pass(this)  :: open
        procedure(generic_close),   deferred, pass(this)  :: close
        procedure(generic_import),  deferred, pass(this)  :: import
        procedure(generic_export),  deferred, pass(this)  :: export
        procedure(generic_select),  deferred, pass(this)  :: select
        procedure(generic_put),     deferred, pass(this)  :: put
        procedure(generic_destroy), deferred, pass(this)  :: destroy
        procedure                                         :: calc_local_poolids               !! DO NOT DOCUMENT
        procedure                                         :: expand_filename_from_template    !! DO NOT DOCUMENT
    end type dbase

    abstract interface
        function generic_open(this,filename,rw,npools) result(rc)
            !! Opens the dbase specified in filename
            !! Example:
            !!   rc = mydb%open("myfile.odb","r")
            !!
            import :: dbase
            import :: jpin
            class(dbase), intent(inout)                 :: this   
            character(len=*), intent(in)                :: filename    !! Name of the database you want to open
            character(len=*), intent(in)                :: rw          !! Re/Write Mode - can be "r", "w", or "new"
            integer(kind=jpin), intent(in), optional    :: npools      !! How many pools does this database have (if pooled)
            integer(kind=jpin)                          :: rc          !! Return code provided from lower level library
        end function generic_open

        function generic_close(this,save) result(rc)
            !! Closes the dbase object, optionally saving any modifications.
            !! Example:
            !!   rc = mydb%close()
            !! 
            import :: dbase
            import :: jpin
            class(dbase), intent(inout)                 :: this
            logical, intent(in), optional               :: save        !! Do you wish to save any modifications to the database?
            integer(kind=jpin)                          :: rc          !! Return code provided from lower level library
        end function generic_close

        function generic_import(this,view,poolno) result(rc)
            !! Imports data from a dbase_view object into (a single pool of) the dbase object.
            !! If the database is hierarchical then the flat view of the data provided by dbase_view object is normalized using a specified normalization key (e.g. "seqno@hdr").
            !! Example:
            !!   rc = mydb%import(myview,poolno=3)
            !!
            import :: dbase
            import :: dbase_view
            import :: jpin
            class(dbase), intent(inout)                 :: this
            class(dbase_view), intent(in)               :: view        !! Data to be inserted into the dbase
            integer(kind=jpin), intent(in),optional     :: poolno      !! Pool/partition id into which to insert the data
            integer(kind=jpin)                          :: rc          !! Return code
        end function generic_import

        function generic_export(this,view,poolno,root) result(rc)
            !! Exports all data from a dbase (or a pool of a database if poolno argument is provided), into a dbase_view object.
            !! If the underlying database is hierarchical, then the returned dbase_view provides a normalized view of the data.
            !! Example:
            !!   rc = mydb%export(myview,poolno=3)
            import :: dbase
            import :: dbase_view
            import :: jpin
            import :: strlen
            class(dbase), intent(inout)                 :: this
            class(dbase_view), intent(inout)            :: view        !! Data output from the dbase
            integer(kind=jpin), intent(in),optional     :: poolno      !! Pool/partition id from which you want to take the data
            character(len=strlen),intent(in),optional   :: root        !! Name of table below which you want to copy the data (for hierarchical databases)
            integer(kind=jpin)                          :: rc          !! Return code
        end function generic_export

        function generic_select(this,viewname,view,poolno,params_ll) result(rc)
            !! Runs an SQL query on the database, returning the results as a dbase_view object.
            !! Example:
            !!   rc = mydb%select("robody.sql",myview)
            import :: dbase
            import :: dbase_view
            import :: jpin
            import :: ll
            class(dbase),intent(inout)                  :: this
            character(len=*), intent(in)                :: viewname   !! Name of the SQL query that you want to run
            class(dbase_view), intent(out)              :: view       !! Output data object containing the results from the query
            integer(kind=jpin), intent(in),optional     :: poolno     !! Pool/parition id on which you want to run the query
            class(ll),intent(in),optional               :: params_ll  !! Linked list of key value pairs containing optional arguments specific to certain database types
            integer(kind=jpin)                          :: rc         !! Return code supplied from lower level library
        end function generic_select

        function generic_put(this,view,poolno) result(rc)
            !! Inserts data from the supplied dbase_view object into the database in the rows selected by the dbase_view%view_name SQL query.
            !! Following the select(),get(),put() access pattern used in ODB.
            !! Example:
            !!   rc = mydb%select("robody.sql",myview)
            !!   call myview%fill_mdi()
            !!   rc = mydb%put(myview)
            import :: dbase
            import :: dbase_view
            import :: jpin
            class(dbase), intent(inout)                   :: this
            class(dbase_view), intent(inout)              :: view     !! Data to be inserted into the database (the view still remembers which SQL view it represents)
            integer(kind=jpin), intent(in),optional       :: poolno   !! Pool/partition id into which you want to put the data
            integer(kind=jpin)                            :: rc       !! Return code supplied from lower level library
        end function generic_put

        subroutine generic_destroy(this)
            !! Destructor: frees up memory used by the dbase object.
            !! Example:
            !!   call mydb%destroy()
            import :: dbase
            import :: jpin
            class(dbase), intent(inout)                   :: this
        end subroutine generic_destroy

    end interface
contains

    subroutine calc_local_poolids(this)
        !! Calculate the ids of pools belonging to this process.
        !! The ids are stored in the local_pool_ids array within the dbase derived type.
        class(dbase), intent(inout)                       :: this     !! Database object
        integer(kind=jpin)                                :: i,ix

        this%nlocal_pools = 0

        ! Check required MPI proc info is set up
        if((this%nproc == ODB_INT_MDI).or.(this%procid == ODB_INT_MDI))then
            write(0,*) 'ERROR: dbase_mod %calc_local_poolids - MPI processor information not set when when running multi-pooled.'
            write(0,*) '       Please check your code'
            call exit(1)
        endif

        do i = this%procid,this%npools,this%nproc
            this%nlocal_pools = this%nlocal_pools + 1
        enddo

        if(allocated(this%local_pool_ids)) deallocate(this%local_pool_ids)
        allocate(this%local_pool_ids(this%nlocal_pools))
        ix=1
        do i = this%procid,this%npools,this%nproc
            this%local_pool_ids(ix) = i
            ix = ix + 1
        enddo
    end subroutine calc_local_poolids

    function expand_filename_from_template(this,poolno) result(filename_this_pool)
        !! Fills in pool number into a filename template of the form : "myfile_{poolno}.txt"
        class(dbase), intent(in)                      :: this
        integer(kind=jpin), intent(in)                :: poolno          !! Pool number
        character(len=strlen)                         :: filename_this_pool, var, poolno_str, format
        integer(kind=jpin)                            :: i, len_var, len_poolno, nchar
        character(len=1)                              :: nchar_str

        var = "{poolno}"
        len_var = len_trim(var)

        ! Construct format statement such that pool numbers are padded with required number of zeros (depending on npools)
        nchar = floor(log10(real(this%npools))) + 1
        write (nchar_str, "(I1)") nchar
        format = "(I0."//nchar_str//")"

        ! Construct pool number string padded with zeros
        write (poolno_str, format) poolno
        len_poolno = len_trim(poolno_str)

        i = index(this%filename,var(:len_var))
        if(i ==0)then
            write(0,*) 'ERROR : dbase_mod %expand_filename_from_template  - filename provided did not include the {poolno} template as required when working with multi-pooled data'
            write(0,*) '        Filename provided : ',trim(this%filename)
            write(0,*) '        Please check your code and provide a valid filename template, or instead work with a single pool of data.'
            call exit(1)
        endif

        filename_this_pool = this%filename(:i-1) // poolno_str(:len_poolno) // this%filename(i+len_var:)

    end function expand_filename_from_template

end module dbase_mod

