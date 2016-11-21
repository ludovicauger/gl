module odb1_dbase_mod

    use dbase_kinds_mod
    use dbase_mod       ! Abstract class definition
    use dbase_view_mod
    use dbase_view_tree_mod
    use ll_mod          ! Linked list
    use odb_module
    use oml_mod   ,only : oml_set_lock, oml_unset_lock
    use yomhook   ,only : lhook, dr_hook
    use mpl_module,only : mpl_barrier

    implicit none
    private

    type, extends(dbase)    :: odb1_dbase
        integer(kind=jpin)                 :: nactive_views = 0
        character(len=strlen), allocatable :: active_views(:)
        integer(kind=jpin)                 :: ntables       = 0
        character(len=strlen), allocatable :: tables(:)
    contains
        procedure, pass(this)              :: open   => odb1_open
        procedure, pass(this)              :: close  => odb1_close
        procedure, pass(this)              :: export => odb1_export
        procedure, pass(this)              :: import => odb1_import
        procedure, pass(this)              :: select => odb1_select
        procedure                          :: put    => odb1_put
        procedure, private                 :: setup_column_meta
        procedure, private                 :: get_column_names
        procedure, private                 :: get_column_types
        procedure, private                 :: get_table_names
        procedure, private                 :: get_nrows_in_table
        procedure, private                 :: append_active_view
        procedure, private                 :: is_table_hdr_aligned
        procedure, private                 :: find_bitfield_members
        procedure, private                 :: create_empty_view
        procedure                          :: fill_with_mdi
        procedure, private                 :: calc_links
        procedure, private                 :: extract_table_from_colname
        procedure, private                 :: extract_child_table_from_link
        procedure                          :: use_existing_dbhandle ! Temporary (for compatibility mode only)
        procedure                          :: construct_view_tree
        procedure, private                 :: insert_tree_node
        procedure, pass(this)              :: destroy => odb1_destroy
    end type odb1_dbase


    type link
        character(len=strlen)              :: child        = ""
        character(len=strlen)              :: parent       = ""
        integer(kind=4)                    :: index_offset = -1
        integer(kind=4)                    :: index_len    = -1
        integer(kind=4),allocatable        :: offsets(:)
        integer(kind=4),allocatable        :: lens(:)
    end type link


    public :: odb1_dbase, link

contains
    function use_existing_dbhandle(this,h,filename,rw) result(rc)
        ! Temporary function, just to allow new interface to run side by side with OPENDB within IFS
        ! while the new interface it is rolled out
        class(odb1_dbase), intent(inout)              :: this
        integer(kind=jpin), intent(in)                :: h
        character(len=*), intent(in)                  :: filename
        character(len=*), intent(in)                  :: rw
        integer(kind=jpin)                            :: rc
        
        if(.not.this%inuse)then
            this%filename = filename

            select case(rw(1:1))
               case("r")
                  this%readonly = .true.
               case("w")
                  this%readonly = .false.
            end select
            this%handle = h
            this%inuse = .true.
            this%npools = -1  ! TODO: pick this up
            rc = 0
        else
            write(0,*) 'ABORT: This DB object is already in use'
            write(0,*) ' Previously opened dbname: ',trim(this%filename)
            write(0,*) ' Name of database attempting to open : ',trim(filename)
            write(0,*) ' Please check your code for multiple calls to %use_existing_dbhandle for the same db object'
            call exit(1)
        endif        
    end function use_existing_dbhandle

    function odb1_open(this,filename,rw,npools) result(rc)
        class(odb1_dbase),intent(inout)               :: this
        character(len=*), intent(in)                  :: filename ! Actually, db schema here (but needed constant interface across all dbase classes)
        character(len=*), intent(in)                  :: rw
        integer(kind=jpin), intent(in), optional      :: npools
        character(len=8)                              :: odbrw
        integer(kind=jpin)                            :: h
        integer(kind=jpin)                            :: rc
        integer(kind=jpin)                            :: myproc,nproc,pid,tid,numthreads
        real(kind=jprl)                               :: zhook_handle

        if (lhook) call dr_hook('odb1_dbase - open',0,zhook_handle)

        if(present(npools).and.((rw(1:1)/="n").and.(rw(1:1)/="N")))then
           write(0,*) "WARNING: npools specified in call to open with an existing database."
           write(0,*) "         npools may be overwritten by value from database."
        endif

        if (.not.this%inuse)then
            this%filename = filename

            select case(rw(1:1))
               case("r","R")
                  this%readonly = .true.
                  odbrw = "READONLY"
               case("w","W")
                  this%readonly = .false.
                  odbrw = "WRITE"
               case("n","N")
                  odbrw = "NEW"
                  this%readonly = .false.
                  if(present(npools))then
                     this%npools = npools
                  else
                     write(0,*) "WARNING: open called requesting to open a NEW database, but npools was not specified."
                     write(0,*) "         Will assume that npools = nprocs."
                     this%npools = ODBMP_nproc
                  endif
            end select

            rc = ODB_init(myproc=myproc,nproc=nproc,pid=pid,tid=tid,ntid=numthreads)
            h  = ODB_open(trim(filename), trim(odbrw), this%npools)
            this%nproc  = nproc
            this%procid = myproc

            this%handle = h
            this%inuse = .true.

            call this%get_table_names()
        else
            write(0,*) 'ABORT: This DB object is already in use'
            write(0,*) ' Previously opened dbname: ',trim(this%filename)
            write(0,*) ' Name of database attempting to open : ',trim(filename)
            write(0,*) ' Please check your code for multiple calls to %open for the same db object'
            call exit(1)
        endif

        call this%calc_local_poolids()

        if (lhook) call dr_hook('odb1_dbase - open',1,zhook_handle)

    end function odb1_open

    function odb1_close(this,save) result(rc)
        class(odb1_dbase),intent(inout)               :: this
        logical, intent(in), optional                 :: save
        logical                                       :: llsave
        integer(kind=jpin)                            :: rc
        real(kind=jprl)                               :: zhook_handle

        if (lhook) call dr_hook('odb1_dbase - close',0,zhook_handle)

        if(present(save))then
         llsave = save
        else
         if(this%readonly)then
             llsave = .false.
         else
             llsave = .true.
         endif
        endif

        if((llsave).and.(this%readonly)) then
            write(0,*) "WARNING: ODB :",trim(this%filename), " was opened READ-ONLY,"
            write(0,*) " but was asked to save data at close. No data will be written to disk."
        endif

        rc = ODB_close(this%handle,save=llsave)        

        this%inuse = .false.

        if (lhook) call dr_hook('odb1_dbase - close',1,zhook_handle)

    end function odb1_close

    function odb1_select(this,viewname,view,poolno,params_ll) result(rc)
        ! Fill the data array from odb
        class(odb1_dbase),intent(inout)               :: this
        character(len=*), intent(in)                  :: viewname
        class(dbase_view), intent(out)                :: view
        integer(kind=jpin), intent(in), OPTIONAL      :: poolno
        class(ll),intent(in),OPTIONAL                 :: params_ll       ! linked list of key value pairs for parameterised variables
        type(ll_it)                                   :: list_iterator
        type(ll_node),pointer                         :: kv              ! node of linked list containing key/value pairs of variable name / value
        integer(kind=jpin)                            :: nrows, ncols, jp, rc, i
        logical                                       :: view_found_in_db
        real(kind=jprl)                               :: value
        integer(kind=jpin)                            :: ireplicate_PE
        real(kind=jprl)                               :: zhook_handle

        if (lhook) call dr_hook('odb1_dbase - select:'//trim(viewname),0,zhook_handle)

        ! First check if this view is already active for this database
        !$ CALL OML_SET_LOCK
        !$OMP FLUSH (this)
        view_found_in_db = .false.

        do i=1,this%nactive_views
            if(trim(this%active_views(i)) == trim(viewname))then
                view_found_in_db = .true.
                exit
            endif
        enddo

        if (.not. view_found_in_db)then
            rc = ODB_addview(this%handle,trim(viewname))
            !if(ODBMP_myproc ==1) write(0,*) 'ODB interface: activating view "',trim(viewname),'" in database : ',trim(this%filename)
            call this%append_active_view(viewname)
        endif
        !$OMP FLUSH (this)
        !$ CALL OML_UNSET_LOCK

        view%view_name = viewname
        view%handle = this%handle

        ireplicate_PE = 0 ! Default; ODB_select only involves local pools; no MPI involved

        if(present(poolno)) then
            jp = poolno
        else
            jp = -1
        endif

        kv => null()

        ! Set optional parameterized query variables provided by (optional argument) linked list
        if(present(params_ll))then
            ! Loop over key/value pairs
            list_iterator = params_ll%begin()
            do while(list_iterator%has_next())
                kv => list_iterator%next()
                call kv%get(value)

                if(trim(kv%key) == "replicate_PE")then
                    ! Special case for replicate_PE
                    ireplicate_PE = int(value,jpin)
                else
                    ! All other arguments are assumed to be parameterised SQL variables
                    rc = ODB_setval(this%handle,trim(kv%key),value, trim(viewname))
                endif
            enddo
        endif

        rc = ODB_select(this%handle, trim(viewname), view%nrows, view%ncols, poolno=jp, replicate_PE=ireplicate_PE)

        allocate(view%data(view%nrows, 0:view%ncols))

        rc = ODB_get(this%handle, trim(viewname), view%data(:,0:view%ncols), nrows=view%nrows, ncols=view%ncols, poolno=jp)

        call this%setup_column_meta(view)

        rc = view%nrows

        if (lhook) call dr_hook('odb1_dbase - select:'//trim(viewname),1,zhook_handle)

    end function odb1_select


    function odb1_put(this,view,poolno) result(rc)
        class(odb1_dbase),intent(inout)               :: this
        class(dbase_view),intent(inout)               :: view
        integer(kind=jpin), intent(in),OPTIONAL       :: poolno
        integer(kind=jpin)                            :: rc
        integer(kind=jpin)                            :: jp
        real(kind=jprl)                               :: zhook_handle

        if (lhook) call dr_hook('odb1_dbase - put:'//trim(view%view_name),0,zhook_handle)

        if(present(poolno)) then
            jp = poolno
        else
            jp = -1
        endif

        if (this%handle /= view%handle)then
            write(0,*) "ABORT: You cannot odb1_dbase%put back into a different database from the one you got it from"
            write(0,*) "    From db handle: ",view%handle
            write(0,*) "    Trying to put it back into : ",this%handle
            call exit(1)
        endif
        rc = ODB_put(this%handle, trim(view%view_name), view%data(:,0:view%ncols), nrows=view%nrows, ncols=view%ncols, poolno=jp)
        rc = ODB_cancel(this%handle, trim(view%view_name),poolno=jp)

        ! TODO: Remove view from list of active views (in a threadsafe way)
        
        ! Call destructor for view object
        call view%destroy()

        if (lhook) call dr_hook('odb1_dbase - put:'//trim(view%view_name),1,zhook_handle)

    end function odb1_put

    subroutine setup_column_meta(this,view)
        class(odb1_dbase), intent(inout)              :: this
        class(dbase_view), intent(inout)              :: view
        type(column_meta)                             :: column_meta_this_view
        class(*),pointer                              :: column_meta_from_cache
        real(kind=jprl)                               :: zhook_handle

        if (lhook) call dr_hook('odb1_dbase - setup_column_meta',0,zhook_handle)

        !$ CALL OML_SET_LOCK
        !$OMP FLUSH (this)
        if(this%column_meta_cache%has_key(trim(view%view_name)))then

            ! Retrieve the column meta data from the cache
            call this%column_meta_cache%find_generic(trim(view%view_name),column_meta_from_cache)

            select type (column_meta_from_cache)
                type is (column_meta)
                    ! Copy the cached values into the view
                    view%ncols          = column_meta_from_cache%ncols
                    view%colnames       = column_meta_from_cache%colnames
                    view%coltypes       = column_meta_from_cache%coltypes
                    view%bitfields      = column_meta_from_cache%bitfields
                class default
                    write(0,*) 'ERROR : odb1_dbase_mod % setup_column_meta -'
                    write(0,*) '        There was a problem retrieving the column meta data from the dbase cache'
                    write(0,*) '        The returned data from the linked list was not of type "column_meta"'
                    write(0,*) ' Aborting.'
                    call exit(1)
            end select
            nullify(column_meta_from_cache)

            
        else
            ! Get column names and types from odb1
            call this%get_column_names(view)
            call this%get_column_types(view)

            ! Add to column meta data to cache (so no need to repeat again later)
            column_meta_this_view%colnames  = view%colnames
            column_meta_this_view%coltypes  = view%coltypes
            column_meta_this_view%bitfields = view%bitfields
            column_meta_this_view%ncols     = view%ncols 

            call this%column_meta_cache%append(trim(view%view_name),column_meta_this_view)

        endif

        !$OMP FLUSH (this)
        !$ CALL OML_UNSET_LOCK

        ! Set up distinct table info and column id hashmap
        call view%postproc_columns()

        if (lhook) call dr_hook('odb1_dbase - setup_column_meta',1,zhook_handle)

    end subroutine setup_column_meta

    subroutine get_column_names(this,view)
        class(odb1_dbase),intent(inout)               :: this
        class(dbase_view),intent(inout)               :: view
        integer(kind=jpin)                            :: ncols
        real(kind=jprl)                               :: zhook_handle

        if (lhook) call dr_hook('odb1_dbase - get_column_names',0,zhook_handle)

        ! Get column names 
        ncols = ODB_getnames(this%handle, trim(view%view_name), 'colname')
        allocate(view%colnames(1:ncols))
        ncols = ODB_getnames(this%handle, trim(view%view_name), 'colname', outnames=view%colnames)

        if (lhook) call dr_hook('odb1_dbase - get_column_names',1,zhook_handle)

    end subroutine get_column_names

    subroutine get_column_types(this,view)

        class(odb1_dbase),intent(inout)               :: this
        class(dbase_view),intent(inout)               :: view
        integer(kind=jpin)                            :: i,j,ncols,ibitfield,nbitfields
        real(kind=jprl)                               :: zhook_handle,zhook_handle2
        character(len=strlen),allocatable             :: out_coltypes(:)

        if (lhook) call dr_hook('odb1_dbase - get_column_types',0,zhook_handle)

        ! Get column types
        ncols = ODB_getnames(this%handle, trim(view%view_name), 'type')
        allocate(out_coltypes(1:ncols))
        allocate(view%coltypes(1:ncols))
        view%coltypes(:) = -1

        ncols = ODB_getnames(this%handle, trim(view%view_name), 'type', outnames=out_coltypes)

        nbitfields = 0
        do i=1,ncols
            select case(trim(out_coltypes(i)))
                case('pk1int')
                    view%coltypes(i) = ODB_TYPE_INT
                case('pk3int')
                    view%coltypes(i) = ODB_TYPE_INT
                case('pk9int')
                    view%coltypes(i) = ODB_TYPE_INT
                case('pk9real')
                    view%coltypes(i) = ODB_TYPE_DOUBLE
                case('yyyymmdd')
                    view%coltypes(i) = ODB_TYPE_YYYYMMDD
                case('hhmmss')
                    view%coltypes(i) = ODB_TYPE_HHMMSS
                case('string')
                    view%coltypes(i) = ODB_TYPE_STR
                case('Bitfield')
                    view%coltypes(i) = ODB_TYPE_BITFIELD
                    nbitfields = nbitfields + 1
                case('linkoffset_t')
                    view%coltypes(i) = ODB_TYPE_LINKOFF
                case('linklen_t')
                    view%coltypes(i) = ODB_TYPE_LINKLEN
                case('Formula')
                    view%coltypes(i) = ODB_TYPE_DOUBLE
            end select
        enddo
        
        ! Extract and store bitfield info
        ibitfield = 0

        allocate(view%bitfields(nbitfields))

        if (lhook) call dr_hook('odb1_dbase - get_column_types ALLOC',0,zhook_handle2)

        if(nbitfields > 0)then
            do i=1,ncols
                if (trim(out_coltypes(i))=='Bitfield')then
                    ibitfield = ibitfield + 1
                    call this%find_bitfield_members(view%colnames(i),view%bitfields(ibitfield))
                endif
            enddo
        endif
        if (lhook) call dr_hook('odb1_dbase - get_column_types ALLOC',1,zhook_handle2)

        if (lhook) call dr_hook('odb1_dbase - get_column_types',1,zhook_handle)

    end subroutine get_column_types

    subroutine get_table_names(this)
        class(odb1_dbase),intent(inout)               :: this
        real(kind=jprl)                               :: zhook_handle

        if (lhook) call dr_hook('odb1_dbase - get_table_names',0,zhook_handle)

        ! Get table names 
        this%ntables = ODB_getnames(this%handle, '*', 'table')
        if(allocated(this%tables)) deallocate(this%tables)
        allocate(this%tables(1:this%ntables))
        this%ntables = ODB_getnames(this%handle, '*', 'table', outnames=this%tables)

        if (lhook) call dr_hook('odb1_dbase - get_table_names',1,zhook_handle)

    end subroutine get_table_names

    function get_nrows_in_table(this,tablename,poolno) result(nrows)
        class(odb1_dbase),intent(in)                  :: this
        character(len=*),intent(in)                   :: tablename
        integer(kind=jpin),intent(in),optional        :: poolno
        integer(kind=jpin)                            :: nrows,ncols
        integer(kind=jpin)                            :: rc,ipoolno

        if(present(poolno))then
            ipoolno = poolno
        else
            ipoolno = -1
        endif
        !$ CALL OML_SET_LOCK
        !$OMP FLUSH (this)
        rc = ODB_getsize(this%handle,tablename,nrows,ncols,poolno=ipoolno)
        !$OMP FLUSH (this)
        !$ CALL OML_UNSET_LOCK

    end function get_nrows_in_table

    subroutine append_active_view(this,view)
        class(odb1_dbase),intent(inout)               :: this
        character(len=strlen), allocatable            :: views_tmp(:)
        character(len=*), intent(in)                  :: view
        integer(kind=jpin)                            :: nviews_old
        integer(kind=jpin)                            :: i,nviews

        if(allocated(this%active_views))then
            nviews_old = size(this%active_views)
            allocate(views_tmp(nviews_old))
            views_tmp = this%active_views
            deallocate(this%active_views)
            nviews = nviews_old +1
            allocate(this%active_views(nviews))
            do i=1,nviews_old
                this%active_views(i) = trim(views_tmp(i))
            enddo
            this%active_views(nviews) = trim(view)
            if(allocated(views_tmp)) deallocate(views_tmp)
        else
            allocate(this%active_views(1))
            this%active_views(1) = trim(view)
        endif
        this%nactive_views = this%nactive_views + 1
    end subroutine


    subroutine append_view(views,view)
        type(dbase_view), allocatable                   :: views_tmp(:)
        type(dbase_view), intent(inout), allocatable    :: views(:)
        Type(dbase_view), intent(in)                    :: view
        integer(kind=jpin)                              :: nviews_old
        integer(kind=jpin)                              :: i,nviews

        if(allocated(views))then
            nviews_old = SIZE(views)
            allocate(views_tmp(nviews_old))
            views_tmp = views
            deallocate(views)
            nviews = nviews_old +1
            allocate(views(nviews))
            do i=1,nviews_old
                views(i) = views_tmp(i)
            enddo
            views(nviews) = view
            if(allocated(views_tmp)) deallocate(views_tmp)
        else
            allocate(views(1))
            views(1) = view
        endif

    end subroutine

    function is_table_hdr_aligned(this,tablename) result(LL_hdr_aligned)
        implicit none
        class(odb1_dbase),intent(in)        :: this
        character(len=*),intent(in)         :: tablename
        logical                             :: LL_hdr_aligned

        LL_hdr_aligned = .false.

        select case(trim(tablename))
#include"hdr_aligned_tables.h"
            case DEFAULT
                write(0,*) 'ERROR : no alignment information available for table : ',trim(tablename)
                call exit(1)
        end select

    end function is_table_hdr_aligned


    subroutine find_bitfield_members(this,colname,this_bitfield)
        ! Given the name of a bitfield column (colname), it finds the bitfield members and number of bits.
        !
        ! Method:
        !   ODB_getnames called in the "extname" and "exttype" modes returns info on bitfield members, 
        !   but only for tables (not views). So, the table name is extracted from the column name,
        !   and the table is then searched until the required bitfield column is found. The bitfield member info is then extracted.

        implicit none

        class(odb1_dbase), intent(in)                          :: this
        character(len=*), intent(in)                           :: colname
        class(bitfield), intent(inout)                         :: this_bitfield
        character(len=strlen)                                  :: bitfieldname,bitname, tablename
        character(len=strlen),allocatable                      :: bitypes(:), bitnames(:)
        character(len=strlen)                                  :: first_part,second_part
        integer(kind=jpin)                                     :: n,i,j,ibit                   ! Some counters
        integer(kind=jpin)                                     :: bitlen, nmembers
        real(kind=jprl)                                        :: zhook_handle

        if (lhook) call dr_hook('odb1_dbase - find_bitfield_members',0,zhook_handle)

        ! Extract column name and table name from colname  e.g. datum_status@body  -> @body
        j = index(colname,"@")
        if (j/=0) then
            bitfieldname = colname(1:j-1)
            tablename  = colname(j:)
        else
            write(0,*) 'Error : bitfield detected without @<table> so cannot find members. ABORTING'
            call exit(1)
        endif

        ! Get expanded column names and types for all columns in that table
        n = ODB_getnames(this%handle,trim(tablename),"extname")
        allocate(bitnames(n))
        n = ODB_getnames(this%handle,trim(tablename),"extname",bitnames)

        allocate(bitypes(n))
        n = ODB_getnames(this%handle,trim(tablename),"exttype",bitypes)

        ! Count how many members this bitfield has
        nmembers = 0
        do i=1,n
            ! Find the requested bitfield column
            if (bitypes(i)(1:3) /= "bit") cycle  ! If not a bitfield then carry on looking
            ! bitfield members info is provided as e.g. datum_status.active@hdr
            ! First extract the column name e.g. datum_status.active@hdr -> datum_status
            j = index(bitnames(i),".")
            first_part = bitnames(i)(1:j-1)

            ! If this is the requested column then...
            if (trim(first_part) == trim(bitfieldname)) nmembers = nmembers + 1
        enddo

        if(nmembers > 0) allocate(this_bitfield%members(nmembers))

        ! Special case for when bitfield is undefined (e.g. datum_event2, report_event2)
        if(nmembers == 0)then
           this_bitfield%name = trim(colname)
           allocate(this_bitfield%members(1))
           this_bitfield%members(1)%bitname = "UNDEFINED"
           this_bitfield%members(1)%nbits = 1
        endif

        ! Search for the required bitfield column out of the list of all columns
        ibit = 0
        do i=1,n
            if (bitypes(i)(1:3) /= "bit") cycle  ! If not a bitfield then carry on looking

            ! bitfield members info is provided as e.g. datum_status.active@hdr
            ! First extract the column name e.g. datum_status.active@hdr -> datum_status
            j = index(bitnames(i),".")
            first_part = bitnames(i)(1:j-1)

            if (trim(first_part) == trim(bitfieldname)) then  ! is this the column we are looking for?

                ibit = ibit+1
                ! Extract the bitfield member name  e.g. datum_status.active@hdr -> active
                second_part = bitnames(i)(j+1:)
                j = index(second_part,"@")
                second_part = second_part(1:j-1)

                this_bitfield%name = trim(colname)
                this_bitfield%members(ibit)%bitname = second_part
                 
                ! Extract bit length of this member from type. e.g. bit3 -> 3
                j = index(bitypes(i),"t")
                second_part = bitypes(i)(j+1:)
                read (second_part,'(I2)') bitlen
                this_bitfield%members(ibit)%nbits = bitlen

            endif
        enddo

        if (lhook) call dr_hook('odb1_dbase - find_bitfield_members',1,zhook_handle)

    end subroutine find_bitfield_members

    function create_empty_view(this,viewname,view,nrows) result(rc)

        class(odb1_dbase),intent(inout)               :: this
        character(len=*),intent(in)                   :: viewname
        class(dbase_view),intent(inout)               :: view
        integer(kind=jpin),intent(in),optional        :: nrows
        integer(kind=jpin)                            :: rc

        view%view_name = viewname
        view%handle = this%handle

        call this%setup_column_meta(view)
 
        ! Set column tables
        allocate(view%coltables(nrows))
        view%coltables(:) = viewname(2:)

        view%ncols = size(view%colnames,dim=1)

        if(present(nrows))then
            view%nrows = nrows
            if(allocated(view%data)) deallocate(view%data)
            allocate(view%data(view%nrows,0:view%ncols))
            call this%fill_with_mdi(view)
            ! TODO: TEST call view%fill_mdi()
        else
            view%nrows = 0
        endif
        
        rc = view%ncols

    end function create_empty_view

    subroutine fill_with_mdi(this,view)
        ! DEPRECATED::: should use dbase_view%fill_mdi instead
        class(odb1_dbase),intent(in)                  :: this
        class(dbase_view),intent(inout)               :: view
        integer(kind=jpin)                            :: i

        if(allocated(view%data))then
            do i=1,view%ncols
                select case(view%coltypes(i))
                    case(ODB_TYPE_INT)
                        view%data(:,i) = ODB_INT_MDI
                    case(ODB_TYPE_REAL, ODB_TYPE_DOUBLE)
                        view%data(:,i) = ODB_REAL_MDI
                    case(ODB_TYPE_YYYYMMDD)
                        view%data(:,i) = ODB_INT_MDI
                    case(ODB_TYPE_HHMMSS)
                        view%data(:,i) = ODB_INT_MDI
                    case(ODB_TYPE_BITFIELD)
                        view%data(:,i) = ODB_BIT_MDI
                    case(ODB_TYPE_STR)
                        view%data(:,i) = ODB_REAL_MDI
                    case(ODB_TYPE_LINKOFF)
                        view%data(:,i) = ODB_INT_MDI
                    case(ODB_TYPE_LINKLEN)
                        view%data(:,i) = ODB_INT_MDI
                end select
            enddo
        endif
    end subroutine fill_with_mdi

    subroutine calc_links(this,tableview,sourceview,norm_key)
        class(odb1_dbase), intent(in)               :: this
        class(dbase_view), intent(inout)            :: tableview
        class(dbase_view), intent(in)               :: sourceview
        character(len=*), intent(in),optional       :: norm_key

        type(Link),allocatable                      :: links(:)
        integer(kind=jpin)                          :: i,j,k,k2,nlinks, ilink, pk_index
        integer(kind=jpin)                          :: nbody_rows_this_hdr, cur_hdr_row
        real(kind=jprl)                             :: prev_pk
        logical                                     :: data_for_this_link
        character(len=strlen)                       :: child_table

        if(present(norm_key))then
            pk_index = sourceview%get_column_index(norm_key)
        else
            pk_index = sourceview%get_column_index("seqno@hdr")  ! default to seqno@hdr as normalization key
        endif

        nlinks = 0
        do i=1,tableview%ncols
            if(tableview%coltypes(i) == ODB_TYPE_LINKLEN) nlinks = nlinks + 1
        enddo
 
        if(allocated(links)) deallocate(links)
        allocate(links(nlinks))

        ! Construct the link objects
        ilink = 0
        do j=1,tableview%ncols
           if(tableview%coltypes(j)==ODB_TYPE_LINKOFF)then
                ilink = ilink + 1

                ! Extract child table from string
                child_table = this%extract_child_table_from_link(tableview%colnames(j))
                links(ilink)%child = trim(child_table)
                links(ilink)%parent = trim(tableview%view_name(2:))
                links(ilink)%index_offset = j
           endif

           if(tableview%coltypes(j)==ODB_TYPE_LINKLEN)then
                ! Extract child table from string
                child_table = this%extract_child_table_from_link(tableview%colnames(j))
                if(trim(links(ilink)%child) /= trim(child_table))then
                    write(0,*) "ERROR : Link offset and link len do not appear in order as expected. Aborting"
                    call exit(1)
                endif
                links(ilink)%index_len = j
           endif
        enddo

        ! For each link, calculate offset and lengths
        do j=1,nlinks
            data_for_this_link = .false.
            do k=1,sourceview%ncols
                if(trim(sourceview%coltables(k)) == trim(links(j)%child)) data_for_this_link = .true.
            enddo

            ! If data in child table, and link has not already been set up
            if(data_for_this_link)then

                allocate(links(j)%lens(sourceview%nrows))
                allocate(links(j)%offsets(sourceview%nrows))  ! note that nrows in odb2 file are always used to dimension odb1 table
                                                              ! even if only some of them are used for normalized tables

                ! hdr-hdr aligned links or body-body aligned links
                if((this%is_table_hdr_aligned(links(j)%parent)).and.(this%is_table_hdr_aligned(links(j)%child)))then         ! hdr-hdr

                    links(j)%lens(:) = 1

                    ! calculate offsets
                    do k2=1,sourceview%nrows
                        links(j)%offsets(k2) = k2-1
                    enddo

                elseif((.not.this%is_table_hdr_aligned(links(j)%parent)).and.(.not.this%is_table_hdr_aligned(links(j)%child)))then ! body-body

                    links(j)%lens(:) = 1

                    ! calculate offsets                
                    do k2=1,sourceview%nrows
                        links(j)%offsets(k2) = k2-1
                    enddo

                elseif(this%is_table_hdr_aligned(links(j)%parent).and.(.not.this%is_table_hdr_aligned(links(j)%child)))then  ! hdr-body

                    prev_pk = sourceview%data(1,pk_index)
                    cur_hdr_row = 1
                    nbody_rows_this_hdr = 0
                    links(j)%offsets(1) = 0
                    do k2=1,sourceview%nrows
                        if(sourceview%data(k2,pk_index) /= prev_pk)then
                            links(j)%offsets(cur_hdr_row+1) = k2-1
                            links(j)%lens(cur_hdr_row) = nbody_rows_this_hdr
                            nbody_rows_this_hdr = 1
                            cur_hdr_row = cur_hdr_row + 1
                            prev_pk = sourceview%data(k2,pk_index)
                        else
                            nbody_rows_this_hdr = nbody_rows_this_hdr + 1
                        endif
                    enddo
                    links(j)%lens(cur_hdr_row) = nbody_rows_this_hdr

                    if(cur_hdr_row /= tableview%nrows)then
                        write(0,*) "Error : odb link generation failed: the number of rows after normalization is not consistent"
                        write(0,*) "        with number of rows in incoming table view : ",cur_hdr_row,tableview%nrows
                        call exit(1)
                    endif
                endif
                ! Fill in the link data to the odb1 table
                tableview%data(:,links(j)%index_offset) = links(j)%offsets(1:tableview%nrows)
                tableview%data(:,links(j)%index_len)    = links(j)%lens(1:tableview%nrows)
            endif

        enddo

    end subroutine calc_links

    function extract_table_from_colname(this,full_colname) result(tablename)
        class(odb1_dbase),intent(in)    :: this
        character(len=*),intent(in)     :: full_colname
        character(len=strlen)           :: tablename
        integer(kind=jpin)              :: i
    
        i = index(full_colname,"@")
        tablename = trim(full_colname(i+1:))
        
    end function extract_table_from_colname

    function extract_child_table_from_link(this,linkstr) result(child_table)
        class(odb1_dbase),intent(in)            :: this
        character(len=*),intent(in)             :: linkstr
        character(len=maxvarlen)                :: child_table
        integer(kind=jpin)                      :: k,k2

        k  = index(linkstr,"(")
        k2 = index(linkstr,")")
        child_table = linkstr(k+1:k2-1)
        
    end function extract_child_table_from_link

    subroutine construct_view_tree(this,tree,root,poolno,ignore_branch) 
        class(odb1_dbase), intent(inout)                    :: this
        class(tree_node),intent(inout),pointer              :: tree
        character(len=*), intent(in), optional              :: root
        integer(kind=jpin), intent(in), optional            :: poolno
        character(len=*), intent(in),optional               :: ignore_branch        
        integer(kind=jpin)                                  :: ipoolno
        character(len=strlen)                               :: current_table, root_table
        logical                                             :: llignore
        character(len=strlen)                               :: ignore
        real(kind=jprl)                                     :: zhook
        call dr_hook('odb1_dbase - construct_view_tree',0,zhook)

        if(present(poolno))then
            ipoolno = poolno
        else
            ipoolno = -1
        endif

        if(present(root))then
            root_table = trim(root)
        else
            root_table = trim(this%tables(1)) !TODO: find first table in hierarchy which contains data
        endif
        
        if(present(ignore_branch))then
            llignore = .true.
            ! Remove leading @ if used (for user friendliness)  
            !  Note: we need seperate "ignore" string since it might change from the input ignore_branch, and we want to allow users to pass in string literals
            if(ignore_branch(1:1) == "@")then
                ignore = trim(ignore_branch(2:))   
            else
                ignore = ignore_branch
            endif
        else
            llignore = .false.
        endif

        ! Loop over tables, fetching the data and constructing the tree
        current_table = trim(root_table)

        if(llignore)then
            call this%insert_tree_node(tree,current_table,ipoolno,ignore=trim(ignore))
        else
            call this%insert_tree_node(tree,current_table,ipoolno)
        endif

        call dr_hook('odb1_dbase - construct_view_tree',1,zhook)

    end subroutine construct_view_tree


    recursive subroutine insert_tree_node(this, tree, current_table, ipoolno, ignore)
        class(odb1_dbase), intent(inout)        :: this
        class(tree_node),intent(inout),pointer  :: tree
        character(len=*), intent(in)            :: current_table
        integer(kind=jpin), intent(in)          :: ipoolno
        character(len=*), intent(in), optional  :: ignore
        integer(kind=jpin)                      :: nrows, nrows_child, rc, j, iview, ichild
        type(dbase_view)                        :: tmp_view
        character(len=strlen)                   :: child_table
        character(len=strlen)                   :: next_table
        logical                                 :: llignore

!        if(.not.associated(tree)) allocate(tree)
        allocate(tree)                            !TODO: check this is correct... not reliable to use .not.associated()

        if(present(ignore))then
            llignore = .true.
        else
            llignore = .false.
        endif

        nrows = this%get_nrows_in_table(current_table,ipoolno)

        if(nrows > 0)then
            ! Get the data from odb
            rc = this%select(trim(current_table),tmp_view,poolno=ipoolno)

            ! Trim view and store in views container
            call tmp_view%trim_mdi(tree%view)

            ! Count how many child tables this table has
            ichild = 0
            do j=1,tmp_view%ncols
                if(tmp_view%coltypes(j) == ODB_TYPE_LINKOFF)then
                    child_table = this%extract_child_table_from_link(tmp_view%colnames(j))
                    nrows_child = this%get_nrows_in_table("@"//child_table,ipoolno)
                    if((llignore).and.(trim(child_table) == trim(ignore))) cycle   ! Don't follow child branch if requested to ignore it

                    if(nrows_child > 0) ichild = ichild + 1
                endif
            enddo

            if(ichild > 0)then
                allocate(tree%children(ichild))
                allocate(tree%i_offset(ichild))
                allocate(tree%i_len(ichild))
                tree%i_offset(:) = -1
                tree%i_len(:) = -1
            endif

            tree%nchildren = ichild
            
            ichild = 0
            do j=1,tmp_view%ncols
                if(tmp_view%coltypes(j) == ODB_TYPE_LINKOFF)then
                    child_table = this%extract_child_table_from_link(tmp_view%colnames(j))
                    nrows_child = this%get_nrows_in_table("@"//child_table,ipoolno)

                    if((llignore).and.(trim(child_table) == trim(ignore))) cycle   ! Don't follow child branch if requested to ignore it

                    if(nrows_child > 0)then
                        ichild = ichild + 1
                        allocate(tree%children(ichild)%node)

                        next_table = "@"//trim(child_table)
                        tree%children(ichild)%node%parent_node => tree

                        if(llignore)then
                            call this%insert_tree_node(tree%children(ichild)%node,next_table,ipoolno,ignore)
                        else
                            call this%insert_tree_node(tree%children(ichild)%node,next_table,ipoolno)
                        endif

                    endif
                endif
            enddo

            ! Fill in link column indexes
            ichild = 0
            do j=1,tree%view%ncols
                if(tree%view%coltypes(j) == ODB_TYPE_LINKOFF)then
                    child_table = this%extract_child_table_from_link(tree%view%colnames(j))
                    nrows_child = this%get_nrows_in_table("@"//child_table,ipoolno)
                    if((llignore).and.(trim(child_table) == trim(ignore))) cycle   ! Don't follow child branch if requested to ignore it

                    if(nrows_child > 0)then
                        ichild = ichild + 1
                        tree%i_offset(ichild) = j
                        tree%i_len(ichild) = j+1  ! TODO: make more robust, but should be safe to assume that linklen always directly follows offset
                    endif
                endif
            enddo
            call tmp_view%destroy()
        endif

    end subroutine insert_tree_node

    function odb1_import(this,view,poolno) result(rc)
        ! Puts data from a dbase_view object (which must use odb schema) into odb1 tables
        ! -automatically finds out which tables given columns are in and deals with data normalization etc
        class(odb1_dbase), intent(inout)        :: this
        class(dbase_view), intent(in)           :: view
        integer(kind=jpin), intent(in),optional :: poolno
        type(dbase_view)                        :: tableview,subview
        integer(kind=jpin)                      :: ipoolno
        integer(kind=jpin)                      :: i, rc
        real(kind=jprl)                         :: zhook

        call dr_hook('odb1_dbase - import',0,zhook)

        if(present(poolno))then
            ipoolno = poolno
        else
            ipoolno = ODBMP_myproc
        endif

        ! Loop through the distinct tables which contain data
        do i=1,view%ntables
            
            ! Create subviews for all columns from the same table, normalizing if necesary
            if(this%is_table_hdr_aligned(view%tables(i)))then
                rc = view%create_subview_for_table(view%tables(i),subview,normalise="seqno@hdr")
            else
                rc = view%create_subview_for_table(view%tables(i),subview)
            endif

            ! Create empty odb1 table view and copy the data from the odb2 subview across
            rc = this%create_empty_view("@"//view%tables(i),tableview,nrows=subview%nrows)
            rc = tableview%copy_common_columns_from(subview)
            call this%calc_links(tableview,view)

            ! Store data (in-memory) in odb1
            rc = this%put(tableview,poolno=ipoolno)

            call subview%destroy()
            call tableview%destroy()

        enddo

        call dr_hook('odb1_dbase - import',1,zhook)

    end function odb1_import

    function odb1_export(this,view,poolno,root) result(rc)
        ! Exports all data in odb1 database into a flat view
        class(odb1_dbase), intent(inout)          :: this
        class(dbase_view), intent(inout)          :: view
        integer(kind=jpin), intent(in),optional   :: poolno
        character(len=*),intent(in),optional      :: root
        integer(kind=jpin)                        :: rc
        integer(kind=jpin)                        :: ipoolno
        class(tree_node),pointer                  :: tree
        real(kind=jprl)                           :: zhook

        call dr_hook('odb1_dbase - export',0,zhook)

        if(present(poolno))then
           ipoolno = poolno
        else
           ipoolno = -1
        endif

        ! Construct tree of views
        if(present(root))then
            call this%construct_view_tree(tree,root=trim(root),ignore_branch="@poolmask",poolno=ipoolno)
        else
            call this%construct_view_tree(tree,ignore_branch="@poolmask",poolno=ipoolno)
        endif

        ! Create a flat view of the data
        call tree%flatten(view)
        call tree%finalize()
        deallocate(tree)

!        call view%setup_distinct_table_info()
        call view%postproc_columns()

        rc = 0 ! TODO: provide a meaningful return code

        call dr_hook('odb1_dbase - export',1,zhook)

    end function odb1_export

    subroutine odb1_destroy(this)
        class(odb1_dbase),intent(inout)               :: this

        if(allocated(this%active_views))   deallocate(this%active_views)
        if(allocated(this%tables))         deallocate(this%tables)
        if(allocated(this%local_pool_ids)) deallocate(this%local_pool_ids)

        this%inuse         = .false.
        this%filename        = ""
        this%npools        = 1
        this%nactive_views = 0
        this%handle        = ODB_INT_MDI
        this%ntables       = 0
        this%nlocal_pools  = 1

        if(this%column_meta_cache%n > 0) call this%column_meta_cache%destroy()

    end subroutine odb1_destroy

end module odb1_dbase_mod

