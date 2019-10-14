module dbase_mod

    use ifsobs_abort_mod
    use dbase_kinds_mod
    use dbase_view_mod
    use ascii_file_mod
    use ll_mod          ! linked list
    use mpl_module, only : mpl_myrank, mpl_nproc, mpl_broadcast

    implicit none

    type, private :: partition_info_t
       integer(kind=jpin),allocatable     :: partition_ids(:)
       character(len=strlen),allocatable  :: filenames(:)
    contains
       procedure                          :: serialise
       procedure                          :: deserialise
       procedure                          :: finalize
    end type partition_info_t

    type, abstract, public  :: dbase
        !! Abstract DBase class:
        !!   This class provides access to database libraries and uses dbase_view objects as input/output.
        !!   Following odb1 convention, the data may (optionally) be partitioned into pools.
        !!   Other derived types (e.g. odb1_dbase, ascii_dbase, netcdf_dbase etc) implement the functions
        character(len=long_strlen)         :: filename      = ""            !! Location of database 
        integer(kind=jpin)                 :: handle        = ODB_INT_MDI   !! Database handle
        logical                            :: readonly      = .true.        !! Is this database in readonly mode?
        character(len=strlen)              :: primary_key   = "seqno@hdr"   !! Name of column used as primary key
        logical                            :: inuse         = .false.       !! Is this database currently being used?
        integer(kind=jpin)                 :: npools        = 1             !! Number of pools/partitions in the database
        integer(kind=jpin)                 :: nlocal_pools  = 1             !! Number of pools owned by local processor
        integer(kind=jpin), allocatable    :: local_pool_ids(:)             !! ids of pools owned by this processor
        integer(kind=jpin), allocatable    :: global_pool_map(:)            !! Describes which processor owns each pool in the database
        integer(kind=jpin)                 :: procid        = ODB_INT_MDI   !! id of this processor
        integer(kind=jpin)                 :: nproc         = ODB_INT_MDI   !! Number of processors in total across the parallel application
        type(ll)                           :: column_meta_cache             !! Cache of column metadata (used as an optimisation) DO NOT DOCUMENT
        type(partition_info_t)             :: partition_info                !! Info on the filenames associated with each partition DO NOT DOCUMENT
    contains
        procedure(generic_open),    deferred, pass(this)  :: open
        procedure(generic_close),   deferred, pass(this)  :: close
        procedure(generic_import),  deferred, pass(this)  :: import
        procedure(generic_export),  deferred, pass(this)  :: export
        procedure(generic_select),  deferred, pass(this)  :: select
        procedure(generic_put),     deferred, pass(this)  :: put
        procedure(generic_destroy), deferred, pass(this)  :: destroy
        procedure                                         :: set_npools
        procedure                                         :: calc_local_poolids                          !! DO NOT DOCUMENT
        procedure                                         :: expand_filename_from_template               !! DO NOT DOCUMENT
        procedure                                         :: setup_pe_info                               !! DO NOT DOCUMENT
        procedure                                         :: setup_partition_info                        !! DO NOT DOCUMENT
        procedure                                         :: setup_partition_info_template               !! DO NOT DOCUMENT
        procedure                                         :: setup_partition_info_filelist               !! DO NOT DOCUMENT
        procedure                                         :: read_filenames_from_file_list               !! DO NOT DOCUMENT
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
            import :: abstract_dbase_view
            import :: jpin
            class(dbase), intent(inout)                 :: this
            class(abstract_dbase_view), intent(in)      :: view        !! Data to be inserted into the dbase
            integer(kind=jpin), intent(in),optional     :: poolno      !! Pool/partition id into which to insert the data
            integer(kind=jpin)                          :: rc          !! Return code
        end function generic_import

        function generic_export(this,view,poolno,root) result(rc)
            !! Exports all data from a dbase (or a pool of a database if poolno argument is provided), into a dbase_view object.
            !! If the underlying database is hierarchical, then the returned dbase_view provides a normalized view of the data.
            !! Example:
            !!   rc = mydb%export(myview,poolno=3)
            import :: dbase
            import :: abstract_dbase_view
            import :: jpin
            import :: strlen
            class(dbase), intent(inout)                 :: this
            class(abstract_dbase_view), intent(inout)   :: view        !! Data output from the dbase
            integer(kind=jpin), intent(in),optional     :: poolno      !! Pool/partition id from which you want to take the data
            character(len=*),intent(in),optional        :: root        !! Name of table below which you want to copy the data (for hierarchical databases)
            integer(kind=jpin)                          :: rc          !! Return code
        end function generic_export

        function generic_select(this,viewname,view,poolno,params_ll) result(rc)
            !! Runs an SQL query on the database, returning the results as a dbase_view object.
            !! Example:
            !!   rc = mydb%select("robody.sql",myview)
            import :: dbase
            import :: abstract_dbase_view
            import :: jpin
            import :: ll
            class(dbase),intent(inout)                  :: this
            character(len=*), intent(in)                :: viewname   !! Name of the SQL query that you want to run
            class(abstract_dbase_view), intent(out)     :: view       !! Output data object containing the results from the query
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
            import :: abstract_dbase_view
            import :: jpin
            class(dbase), intent(inout)                   :: this
            class(abstract_dbase_view), intent(inout)     :: view     !! Data to be inserted into the database (the view still remembers which SQL view it represents)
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

    subroutine set_npools(this,npools)
        class(dbase), intent(inout)                       :: this
        integer(kind=jpin), intent(in)                    :: npools
        integer(kind=jpin)                                :: i

        if(npools < 0)then
           write(0,*) "ERROR: dbase_mod % set_npools()"
           write(0,*) "       npools must be greater than 0"
           write(0,*) "       but requested : ",npools
           call ifsobs_abort()
        endif

        this%npools = npools

        call this%partition_info%finalize()
        allocate(this%partition_info%partition_ids(npools))
        allocate(this%partition_info%filenames(npools))

        do i=1,npools
           this%partition_info%partition_ids(i) = i
        enddo
   
        this%partition_info%filenames(:) = ""

    end subroutine set_npools

    subroutine calc_local_poolids(this)
        !! Calculate the ids of pools belonging to this process.
        !! The ids are stored in the local_pool_ids array within the dbase derived type.
        !! Also calculates the global pool map describing which PE owns each pool globally.
        class(dbase), intent(inout)                       :: this     !! Database object
        integer(kind=jpin)                                :: i,ix,j

        this%nlocal_pools = 0

        ! Check required MPI proc info is set up
        if((this%nproc == ODB_INT_MDI).or.(this%procid == ODB_INT_MDI))then
            write(0,*) 'ERROR: dbase_mod %calc_local_poolids - MPI processor information not set when when running multi-pooled.'
            write(0,*) '       Please check your code'
            call ifsobs_abort()
        endif

        ! Calculate pools owned by this processor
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

        ! Calculate global pool map
        allocate(this%global_pool_map(this%npools))
        do j = 1,this%nproc
           do i = j,this%npools,this%nproc
              this%global_pool_map(i) = j
           enddo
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
            call ifsobs_abort()
        endif

        filename_this_pool = this%filename(:i-1) // poolno_str(:len_poolno) // this%filename(i+len_var:)

    end function expand_filename_from_template

    subroutine setup_pe_info(this)
        class(dbase), intent(inout)               :: this

        if(this%procid == ODB_INT_MDI) this%procid = mpl_myrank()
        if(this%nproc  == ODB_INT_MDI) this%nproc  = mpl_nproc()
 
    end subroutine setup_pe_info

    subroutine setup_partition_info(this,in_npartitions)
        class(dbase), intent(inout)               :: this
        integer(kind=jpin), optional, intent(in)  :: in_npartitions
        integer(kind=jpin)                        :: npartitions
        logical                                   :: is_file_list
        logical                                   :: is_filename_template

        npartitions = -1
        if(present(in_npartitions)) npartitions = in_npartitions
 
        ! Set up filenames associated with each partition
        ! Can be provided by:
        !    i) a file list configuration file ; specified using {mylist.txt} syntax
        !    ii) a filename template ; specified using myfile_{poolno}.nc syntax
        ! Or, if this is a single partition database and no file list was specified then the provided filename passed in directly.

        is_file_list = .false.
        is_filename_template = .false.

        ! Detect if filename template
        is_filename_template = (index(trim(this%filename),"{poolno}") /= 0)

        ! Detect if file list
        if(.not.is_filename_template) is_file_list = (index(trim(this%filename),"{") /= 0)

        if(is_filename_template) call this%setup_partition_info_template(in_npartitions)
        if(is_file_list)         call this%setup_partition_info_filelist()

        ! Standard input filename
        if((.not.is_file_list).and.(.not.is_filename_template))then
           if(present(in_npartitions).and. in_npartitions > 1)then
              write(0,*) "ERROR: dbase % setup_partition_info"
              write(0,*) "       npools   : ", in_npartitions
              write(0,*) "       filename : ", trim(this%filename)
              write(0,*) "  Expected to get a filename template (e.g. myfile_{poolno}.odb) or a file list {mylist.txt}"
              call ifsobs_abort()
           endif

           call this%set_npools(1)
           this%partition_info%filenames(1) = trim(this%filename)

        endif

    end subroutine setup_partition_info


    subroutine setup_partition_info_template(this,npartitions)
        class(dbase), intent(inout)               :: this
        integer(kind=jpin), intent(in), optional  :: npartitions
        integer(kind=jpin)                        :: i

        if(.not.present(npartitions))then
           write(0,*) "ERROR: dbase % setup_partition_info_template"
           write(0,*) "       npools must be specified when using a filename template."
           write(0,*) "       filename : ", trim(this%filename)
           call ifsobs_abort()
        endif

        call this%set_npools(npartitions)

        ! Filename template expansion
        do i = 1,npartitions
           this%partition_info%filenames(i) = trim(this%expand_filename_from_template(i))
        enddo

    end subroutine setup_partition_info_template

    subroutine setup_partition_info_filelist(this)
        class(dbase), intent(inout)               :: this
        real(kind=jprl), allocatable              :: zbuf(:)
        integer(kind=jpin)                        :: itag
        integer(kind=jpin)                        :: isize

        ! Master task reads the file list
        if(mpl_myrank() == 1)then
           call this%read_filenames_from_file_list()

           ! Serialise partition_info ready for message passing
           if(mpl_nproc() > 1) zbuf = this%partition_info%serialise()

        endif

        ! Broadcast of results to all other PEs
        if(mpl_nproc() > 1)then
           itag=5555

           isize = size(zbuf)

           ! Broadcast buffer size
           call mpl_broadcast(   &
              &   isize,  &
              &   kroot=1,        &
              &   ktag=itag)

           ! Allocate buffer ready to receive
           if(mpl_myrank() /= 1) allocate(zbuf(isize))

           ! Broadcast buffer to all PEs
           call mpl_broadcast(   &
              &   zbuf,  &
              &   kroot=1,        &
              &   ktag=itag)

           if(mpl_myrank() /= 1)then
              call this%partition_info%deserialise(zbuf)
              if(allocated(this%partition_info%filenames)) this%npools = size(this%partition_info%filenames)
           endif
 
        endif   

        if(allocated(zbuf)) deallocate(zbuf)

    end subroutine setup_partition_info_filelist

    subroutine read_filenames_from_file_list(this)    
        class(dbase), intent(inout)               :: this
        character(len=strlen)                     :: file_list_filename
        integer(kind=jpin)                        :: i,j
        type(ascii_file)                          :: fl
        integer(kind=jpin)                        :: rc
        integer(kind=jpin)                        :: ncontent_lines
        integer(kind=jpin)                        :: ipartition
        character(len=strlen)                     :: line_str
        logical                                   :: eof

        ! Extract file list filename from {filename.txt}
        i = index(this%filename,"{")
        j = index(this%filename,"}")
        file_list_filename = this%filename(i+1:j-1)

        ! Open the specified file list
        rc = fl%open(file_list_filename,status="old")

        ncontent_lines = fl%count_lines(comment="#",only_content=.true.)

        call this%set_npools(ncontent_lines)

        ! Loop over content lines in file list file
        ipartition = 0
        eof = .false.
        do while (.not.eof)
            line_str = fl%readline(comment="#",ignore_leading=.true.,eof=eof)
            if(trim(line_str) == "") cycle  ! Skip empty lines
            ipartition = ipartition + 1

            ! Safety check
            if(ipartition > this%npools)then
               write(0,*) "ERROR: dbase_mod % populate_partition_filenames_from_file_list"
               write(0,*) "       Something has gone wrong."
               write(0,*) "       Trying to fill filename for partition : ",ipartition
               write(0,*) "       npools in dbase : ",this%npools
               call ifsobs_abort()
            endif

            ! Fill in the partition filename
            this%partition_info%filenames(ipartition) = trim(line_str)

        enddo

        rc = fl%close()

    end subroutine read_filenames_from_file_list

    function serialise(this) result(z)
        class(partition_info_t),intent(in)        :: this
        real(kind=jprl), allocatable              :: z(:)
        integer(kind=jpin)                        :: i
        integer(kind=jpin)                        :: npartitions
        integer(kind=jpin)                        :: iz
        integer(kind=jpin)                        :: len_z_for_str
        integer(kind=jpin)                        :: required_len
        real(kind=jprl), allocatable              :: zstr(:)

        npartitions = size(this%filenames,dim=1)
        if(npartitions ==0) return

        ! Pick up dimensions required to store string
        call pack_string_into_real(this%filenames(1),zstr)
        len_z_for_str = size(zstr,dim=1)

        ! Calculate size required to store entire structure
        required_len = 2 + npartitions * (len_z_for_str + 1)  ! 2 header items + npartitions * (filenames + ids)
        allocate(z(required_len))

        z(1) = npartitions
        z(2) = len_z_for_str
        iz = 2 

        ! Partition_ids
        do i = 1, npartitions
           z(iz+1) = real(this%partition_ids(i),jprl)
           iz = iz + 1
        enddo

        ! Filenames
        do i= 1, npartitions
           call pack_string_into_real(this%filenames(i),zstr)
           z(iz+1:iz+len_z_for_str) = zstr(1:len_z_for_str)
           if(allocated(zstr)) deallocate(zstr)
           iz = iz + len_z_for_str
        enddo

    end function serialise

    subroutine deserialise(this,z)
        class(partition_info_t), intent(inout)    :: this
        real(kind=jprl), allocatable, intent(in)  :: z(:)
        real(kind=jprl), allocatable              :: zstr(:)
        integer(kind=jpin)                        :: npartitions
        integer(kind=jpin)                        :: i,iz
        integer(kind=jpin)                        :: len_z_for_str

        if(allocated(z))then

           npartitions   = z(1)
           len_z_for_str = z(2)
           iz = 2

           if(allocated(this%partition_ids).and.(size(this%partition_ids) /= npartitions))then
              write(0,*) "ERROR: dbase_mod % partition_info_t % deserialize"
              write(0,*) "       Something unexpected has happened."
              write(0,*) "       Attempting to allocate partition_ids with ",npartitions, " partitions"
              write(0,*) "       but it is already allocated with ", size(this%partition_ids), " partitions."
              call ifsobs_abort() 
           endif

           if(.not.allocated(this%partition_ids)) allocate(this%partition_ids(npartitions))
           if(.not.allocated(this%filenames))     allocate(this%filenames(npartitions))

           ! Partition_ids
           do i = 1,npartitions
              this%partition_ids(i) = nint(z(iz+1),jpin)
              iz = iz + 1
           enddo

           ! Filenames
           allocate(zstr(len_z_for_str))
           do i = 1,npartitions
              zstr(1:len_z_for_str) = z(iz+1:iz+len_z_for_str)
              call unpack_string_from_real(zstr(1:len_z_for_str),this%filenames(i)(1:strlen))
              iz = iz + len_z_for_str
           enddo
           deallocate(zstr)

        endif

    end subroutine deserialise

    subroutine finalize(this)
        class(partition_info_t), intent(inout)    :: this
        
        if(allocated(this%partition_ids)) deallocate(this%partition_ids)
        if(allocated(this%filenames))     deallocate(this%filenames)

    end subroutine finalize

end module dbase_mod

