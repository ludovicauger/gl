module odb_interface
    use odb_module
    use oml_mod   ,only : oml_set_lock, oml_unset_lock
    use yomhook   ,only : lhook, dr_hook
    use parkind1  ,only : jpim, jprb, jprd

    implicit none
    private

    type dbase
        integer(kind=jpim)              :: handle
        character(len=255)              :: dbname
        logical                         :: readonly
        logical                         :: inuse
        integer(kind=jpim)              :: npools
        integer(kind=jpim)              :: nactive_views
        character(len=255), allocatable :: active_views(:)
    contains
        procedure                       :: initialize
        procedure                       :: open_db
        procedure                       :: close_db
        procedure                       :: use_existing_dbhandle
        procedure                       :: get_data
        procedure                       :: put_data
        procedure                       :: append_active_view
    end type dbase

    type aview
        real(kind=jprd), allocatable    :: data(:,:)
        character(len=255)              :: view_name
        integer(kind=jpim)              :: handle
        integer(kind=jpim)              :: nrows
        integer(kind=jpim)              :: ncols
        integer(kind=jpim), allocatable :: mlnkh2b(:)
        integer(kind=jpim), allocatable :: mbodyjobs(:)
        character(len=90), allocatable  :: colnames(:)
#include"compat_mdb_members.h"
#include"compat_mdb_col_array_members.h"
#include"compat_mdb_table_array_members.h"
    contains
        procedure                       :: compatibility_mode
        procedure                       :: get_column_names
        procedure                       :: get_column_ptr
        procedure                       :: get_column_int
        procedure                       :: get_column_real
        procedure                       :: get_column_index
        procedure                       :: get_2d_array
        procedure                       :: fill_2d_array_int
        procedure                       :: fill_2d_array_real
        generic, public                 :: fill_2d_array => fill_2d_array_int, fill_2d_array_real
        procedure                       :: destroy  ! or final :: ?
    end type aview


    type ViewsAtLevel
        ! A container for an array of view objects ; all at the same hierarchical level
        type(aview), allocatable :: Views(:)
        integer(kind=jpim) :: nrows
        integer(kind=jpim) :: irow             ! Current iterator row number for views at this hierarchical level
        integer(kind=jpim) :: current_seqno    ! Current seqno for views at the hierarchical level
    end type

    type Hierarchy
        ! A container for view containers at different hierarchical levels
        !  e.g. one container has all the hdr-level views
        !       another container has all the body-level views
        Type(ViewsAtLevel), allocatable :: Levels(:)
        integer(kind=jpim)              :: nlevels   ! how many hierarchical levels are there
        integer(kind=jpim), allocatable :: order(:)  ! provides indices of levels array
                                          ! When iterating you want to start at the body level and work up
                                          ! This array tells you which order to work in.
                                          !   i.e. order(1) contains index in levels for body level views
                                          !   i.e. order(2) contains index in levels for hdr level views
    end type

    type iterator
        type(Hierarchy)                 :: view_hierarchy   ! contains your view objects sorted by hierarchical level
        ! Pointers to column values
#include"odb_it_members.h"
        logical                         :: finished
    contains
        procedure                       :: next
        procedure                       :: update_iterator_values
        procedure                       :: register_view
        procedure                       :: find_order_in_hierarchy
    end type iterator

   type where_condition
        integer(kind=jpim) :: poolno 
        integer(kind=jpim) :: kset
        integer(kind=jpim) :: tslot 
        integer(kind=jpim) :: obstype
        integer(kind=jpim) :: codetype
        integer(kind=jpim) :: sensor 
   end type where_condition
 
   public :: dbase, aview, iterator, where_condition

contains
    subroutine initialize(this)
        class(dbase), intent(inout)              :: this
        this%inuse = .false.
        this%dbname = ""
        this%npools = -1
        this%nactive_views = 0
    end subroutine initialize

    function use_existing_dbhandle(this,h,db_name,rw) result(rc)
        ! Temporary function, just to allow new interface to run side by side with OPENDB within IFS
        ! while the new interface it is rolled out
        class(dbase), intent(inout)              :: this
        integer(kind=jpim), intent(in)           :: h
        character(len=*), intent(in)             :: db_name
        character(len=*), intent(in)             :: rw
        integer(kind=jpim)                       :: rc
        
        if(.not.this%inuse)then
            this%dbname = db_name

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
            write(0,*) ' Previously opened dbname: ',trim(this%dbname)
            write(0,*) ' Name of database attempting to open : ',trim(db_name)
            write(0,*) ' Please check your code for multiple calls to %use_existing_dbhandle for the same db object'
            call exit(1)
        endif        
    end function use_existing_dbhandle

    function open_db(this,db_name,rw) result(rc)
        class(dbase),intent(inout)               :: this
        character(len=*), intent(in)             :: db_name
        character(len=*), intent(in)             :: rw
        character(len=8)                         :: odbrw
        integer(kind=jpim)                       :: h
        integer(kind=jpim)                       :: rc
        integer(kind=jpim)                       :: myproc,nproc,pid,tid,numthreads
        real(kind=jprb)                          :: zhook_handle

        if (lhook) call dr_hook('OPEN_DB',0,zhook_handle)

        if (.not.this%inuse)then
            this%dbname = db_name

            select case(rw(1:1))
               case("r")
                  this%readonly = .true.
                  odbrw = "READONLY"
               case("w")
                  this%readonly = .false.
                  odbrw = "WRITE"
            end select

            rc = ODB_init(myproc=myproc,nproc=nproc,pid=pid,tid=tid,ntid=numthreads)
            h  = ODB_open(trim(db_name), trim(odbrw), this%npools)
            this%handle = h
            this%inuse = .true.
        else
            write(0,*) 'ABORT: This DB object is already in use'
            write(0,*) ' Previously opened dbname: ',trim(this%dbname)
            write(0,*) ' Name of database attempting to open : ',trim(db_name)
            write(0,*) ' Please check your code for multiple calls to %open_db for the same db object'
            call exit(1)
        endif

        if (lhook) call dr_hook('OPEN_DB',1,zhook_handle)

    end function open_db

    function close_db(this,save) result(rc)
        class(dbase),intent(inout)               :: this
        logical, intent(in), OPTIONAL            :: save
        logical                                  :: llsave
        integer(kind=jpim)                       :: rc
        real(kind=jprb)                          :: zhook_handle

        if (lhook) call dr_hook('CLOSE_DB',0,zhook_handle)

        if(present(save))then
         llsave = save
        else
         llsave = .true.
        endif

        if((llsave).and.(this%readonly)) then
            write(0,*) "WARNING: ODB :",trim(this%dbname), " was opened READ-ONLY,"
            write(0,*) " but was asked to save data at close_db. No data will be written to disk."
        endif

        rc = ODB_close(this%handle,save=llsave)        

        if (lhook) call dr_hook('CLOSE_DB',1,zhook_handle)

    end function close_db

    subroutine get_data(this,viewname,view,poolno,tslot,kset,obstype,codetype,sensor,setnames,setvals,where_conditions) 
        ! Fill the data array from odb
        class(dbase),intent(inout)               :: this
        character(len=*), intent(in)             :: viewname
        type(aview), intent(out)                 :: view
        ! Optional arguments
        integer(kind=jpim), intent(in),OPTIONAL  :: poolno
        integer(kind=jpim), intent(in),OPTIONAL  :: tslot
        integer(kind=jpim), intent(in),OPTIONAL  :: kset
        integer(kind=jpim), intent(in),OPTIONAL  :: obstype
        integer(kind=jpim), intent(in),OPTIONAL  :: codetype
        integer(kind=jpim), intent(in),OPTIONAL  :: sensor
        character(len=*), intent(in),OPTIONAL    :: setnames(:)
        real(kind=jprd), intent(in),OPTIONAL     :: setvals(:)
        type(where_condition),OPTIONAL           :: where_conditions
        integer(kind=jpim)                       :: nrows, ncols, jp, rc, i
        logical                                  :: view_found_in_db
        real(kind=jprb)                          :: zhook_handle

        if (lhook) call dr_hook('ODB:GET_DATA:'//trim(viewname),0,zhook_handle)

        ! First check if this view is already active for this database
        !$ CALL OML_SET_LOCK
        !$OMP FLUSH (this)
        view_found_in_db = .false.

        do i=1,this%nactive_views
            if(trim(this%active_views(i)) == trim(viewname))then
                write(0,*) 'View already registered for this database'
                view_found_in_db = .true.
                exit
            endif
        enddo

        if (.not. view_found_in_db)then
            rc = ODB_addview(this%handle,trim(viewname))
            !write(0,*) 'ODB interface: activating view "',trim(viewname),'" in database : ',trim(this%dbname)
            call this%append_active_view(viewname)
        endif
        !$OMP FLUSH (this)
        !$ CALL OML_UNSET_LOCK

        view%view_name = viewname
        view%handle = this%handle

        if(present(poolno)) then
            jp = poolno
        else
            jp = -1
        endif

        ! Set optional parameterized query variables
        if(present(kset))     rc = ODB_setval(this%handle,'$kset',kset, trim(viewname))
        if(present(tslot))    rc = ODB_setval(this%handle,'$tslot',tslot, trim(viewname))
        if(present(obstype))  rc = ODB_setval(this%handle,'$obstype',obstype, trim(viewname))
        if(present(codetype)) rc = ODB_setval(this%handle,'$codetype',codetype, trim(viewname))
        if(present(sensor))   rc = ODB_setval(this%handle,'$sensor',sensor, trim(viewname))

        ! optional where_conditions package up common where condition parameters to make get_data calls more concise
        !  -set these if they are passed in
        if(present(where_conditions))then
           rc = ODB_setval(this%handle,'$kset',where_conditions%kset, trim(viewname))
           rc = ODB_setval(this%handle,'$tslot',where_conditions%tslot, trim(viewname))
           rc = ODB_setval(this%handle,'$obstype',where_conditions%obstype, trim(viewname))
           rc = ODB_setval(this%handle,'$codetype',where_conditions%codetype, trim(viewname))
           rc = ODB_setval(this%handle,'$sensor',where_conditions%sensor, trim(viewname))
           jp = where_conditions%poolno
        endif

        ! User can pass in an optional array of variables names 
        !   e.g. (/'$tslot','$codetype'/)) and corresponding values (/10.0,210.0/)
        if(present(setvals))then
          rc = ODB_select(this%handle, trim(viewname), view%nrows, view%ncols, poolno=jp,setvars=setnames,values=setvals)
        else
          rc = ODB_select(this%handle, trim(viewname), view%nrows, view%ncols, poolno=jp)
        endif

        allocate(view%data(view%nrows, 0:view%ncols))
        rc = ODB_get(this%handle, trim(viewname), view%data(:,0:view%ncols), nrows=view%nrows, ncols=view%ncols, poolno=jp)

        !$ CALL OML_SET_LOCK
        call view%get_column_names()
        !$ CALL OML_UNSET_LOCK

        if (lhook) call dr_hook('ODB:GET_DATA:'//trim(viewname),1,zhook_handle)

    end subroutine get_data

    function put_data(this,view,poolno) result(rc)
        class(dbase),intent(inout)               :: this
        type(aview),intent(inout)                :: view
        integer(kind=jpim), intent(in),OPTIONAL  :: poolno
        integer(kind=jpim)                       :: rc
        integer(kind=jpim)                       :: jp
        real(kind=jprb)                          :: zhook_handle

        if (lhook) call dr_hook('ODB:PUT_DATA:'//trim(view%view_name),0,zhook_handle)

        if(present(poolno)) then
            jp = poolno
        else
            jp = -1
        endif

        if (this%handle /= view%handle)then
            write(0,*) "ABORT: You cannot %put_data back into a different database from the one you got it from"
            write(0,*) "    From db handle: ",view%handle
            write(0,*) "    Trying to put it back into : ",this%handle
            call exit(1)
        endif
        rc = ODB_put(this%handle, trim(view%view_name), view%data(:,0:view%ncols), nrows=view%nrows, ncols=view%ncols, poolno=jp)
        rc = ODB_cancel(this%handle, trim(view%view_name),poolno=jp)

        ! TODO: Remove view from list of active views (in a threadsafe way)
        
        ! Call destructor for view object
        call view%destroy()

        if (lhook) call dr_hook('ODB:PUT_DATA:'//trim(view%view_name),1,zhook_handle)

    end function put_data

    subroutine append_active_view(this,view)
        class(dbase),intent(inout)                       :: this
        character(len=255), allocatable                  :: views_tmp(:)
        character(len=*), intent(in)                     :: view
        integer(kind=jpim)                               :: nviews_old
        integer(kind=jpim)                               :: i,nviews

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

    function get_column_ptr(this,colname) result(col_array)
        class(aview), intent(inout),target      :: this
        character(len=*), intent(in)            :: colname
        real(kind=jprd), pointer                :: col_array(:)
        integer(kind=jpim)                      :: i, ncols
        logical                                 :: found_column = .false.

        if (size(this%colnames)==0) call this%get_column_names()

        ! search view for requested column
        ncols = size(this%colnames)
        do i=1,ncols
            if (trim(this%colnames(i)) == trim(colname))then
                col_array => this%data(:,i)
                found_column = .true.
                exit
            endif
        enddo
        
        if(.not.found_column) then 
            write(0,*) 'Aborting: get_column_ptr ',trim(colname),' not found in view:',trim(this%view_name)
            write(0,*) '          Please consider adding it to the sql file for this view.'
            call exit(1)
        endif
               
    end function get_column_ptr

    function get_column_int(this,colname) result(col_array)
        class(aview), intent(inout)             :: this
        character(len=*), intent(in)            :: colname
        real(kind=jprd), pointer                :: col_array_ptr(:)
        integer(kind=jpim)                      :: col_array(this%nrows)

        col_array_ptr => this%get_column_ptr(colname)
        col_array = nint(col_array_ptr(:))
        nullify(col_array_ptr)

    end function get_column_int

    function get_column_real(this,colname) result(col_array)
        class(aview), intent(inout)             :: this
        character(len=*), intent(in)            :: colname
        real(kind=jprd), pointer                :: col_array_ptr(:)
        real(kind=jprd)                         :: col_array(this%nrows)

        col_array_ptr => this%get_column_ptr(colname)
        col_array = col_array_ptr(:)
        nullify(col_array_ptr)

    end function get_column_real

    subroutine compatibility_mode(this)
        ! For compatibility with old odb interface during transition period
        ! setup MLNKH2B and MBODYJOBS arrays and MDB column indices as used in old interface.
        ! Can be removed once old interface is fully retired.
        !
        ! Note: filled for all views although results only used for body level views in IFS

        class(aview), intent(inout)             :: this
        real(kind=jprd), pointer                :: seqno_ptr(:)
        integer(kind=jpim)                      :: i_body
        integer(kind=jpim)                      :: i_hdr
        integer(kind=jpim)                      :: i
        integer(kind=jpim)                      :: prev_seqno
        integer(kind=jpim)                      :: i_tindex ! table array index using in .h file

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

    subroutine get_column_names(this)
        class(aview),intent(inout)      :: this
        integer(kind=jpim)                 :: ncols
        real(kind=jprb)                          :: zhook_handle

        if (lhook) call dr_hook('ODB:GET_COLUMN_NAMES',0,zhook_handle)

        ! Get column names 
        ncols = ODB_getnames(this%handle, trim(this%view_name), 'colname')
        allocate(this%colnames(1:ncols))
        ncols = ODB_getnames(this%handle, trim(this%view_name), 'colname', outnames=this%colnames)

        if (lhook) call dr_hook('ODB:GET_COLUMN_NAMES',1,zhook_handle)

    end subroutine get_column_names

    function get_column_index(this,required_col_name) result(i)
        class(aview),intent(in)         :: this
        character(len=*), intent(in)    :: required_col_name
        integer(kind=jpim)              :: i
        logical                         :: found = .false.

        do i=1,this%ncols
            if (trim(this%colnames(i))==trim(required_col_name))then
                found = .true.
                exit
            endif
        enddo

        if(.not.found) then 
            write(0,*) 'Aborting: get_column_index ',trim(required_col_name),' not found in view:',trim(this%view_name)
            write(0,*) '            Please consider adding it to the sql file for this view.'
            call exit(1)
        endif

    end function get_column_index


    function get_2d_array(this,required_col_name,rmdi) result(output_array)
        ! Uses 'seqno@hdr' to determine hdr/body level relationships
        ! Assumed that usually will be called with body level views, although hdr level views will work fine too.

        class(aview),intent(in)                         :: this
        character(len=*), intent(in)                   :: required_col_name
        real(kind=jprb),intent(in),OPTIONAL             :: rmdi
        real(kind=jprb),allocatable                     :: output_array(:,:)
        integer(kind=jpim)                              :: nhdr_rows,max_body_rows
        real(kind=jprb)                                 :: mdi
        integer(kind=jpim)                              :: i_required_col
        integer(kind=jpim)                              :: i_seqno
        integer(kind=jpim)                              :: i, ihdr, ibody, nbody_rows
        integer(kind=jpim)                              :: seqno, prev_seqno
        real(kind=jprb)                                 :: zhook_handle

        if (lhook) call dr_hook('ODB:GET_2D_ARRAY',0,zhook_handle)

        if(present(rmdi))then
            mdi = rmdi
        else
            mdi = -2147483647.0_jprb
        endif
            
        i_required_col = this%get_column_index(required_col_name)
        i_seqno = this%get_column_index('seqno@hdr')

        if(.not.allocated(output_array))then
            ! Find required array dimensions only
            nhdr_rows = 0
            nbody_rows = 0
            max_body_rows = 0 
            prev_seqno = -1
            do i=1,this%nrows
                seqno = this%data(i,i_seqno)
                if(seqno == prev_seqno)then
                    nbody_rows = nbody_rows + 1
                else
                    if (nbody_rows > max_body_rows) max_body_rows = nbody_rows
                    nbody_rows = 1
                    nhdr_rows = nhdr_rows + 1
                    prev_seqno = seqno
                endif
            enddo
            allocate(output_array(nhdr_rows,max_body_rows))
        else
            nhdr_rows = size(output_array,dim=1)
            max_body_rows = size(output_array,dim=2)
        endif

        ! Fill output_array with data
        output_array(:,:) = mdi
        prev_seqno = -1
        ihdr = 0
        ibody = 0
        if(this%nrows > 0)then
          do i=1,this%nrows
            seqno = this%data(i,i_seqno)
            if(seqno == prev_seqno)then
                ibody = ibody + 1
            else
                ibody = 1
                ihdr = ihdr + 1
                prev_seqno = seqno
            endif
            output_array(ihdr,ibody) = this%data(i,i_required_col)
          enddo
        endif

        if (lhook) call dr_hook('ODB:GET_2D_ARRAY',1,zhook_handle)

    end function get_2d_array

    subroutine fill_2d_array_real(this,rarray,required_col_name,rmdi)
        ! Uses 'seqno@hdr' to determine hdr/body level relationships
        ! Assumed that usually will be called with body level views, although hdr level views will work fine too.

        class(aview),intent(in)                         :: this
        real(kind=jprd),dimension(:,:),intent(inout)    :: rarray
        character(len=*),intent(in)                     :: required_col_name
        real(kind=jprd),intent(in),OPTIONAL             :: rmdi
        integer(kind=jpim)                              :: nhdr_rows,max_body_rows
        real(kind=jprd)                                 :: mdi
        integer(kind=jpim)                              :: i_required_col
        integer(kind=jpim)                              :: i_seqno
        integer(kind=jpim)                              :: i, ihdr, ibody, nbody_rows
        integer(kind=jpim)                              :: seqno, prev_seqno
        real(kind=jprb)                                 :: zhook_handle

        if (lhook) call dr_hook('ODB:FILL_2D_ARRAY_REAL',0,zhook_handle)

        if(present(rmdi))then
            mdi = rmdi
        else
            mdi = -2147483647.0_jprd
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
            rarray(ihdr,ibody) = this%data(i,i_required_col)
          enddo
        endif

        if (lhook) call dr_hook('ODB:FILL_2D_ARRAY_REAL',1,zhook_handle)

    end subroutine fill_2d_array_real

    subroutine fill_2d_array_int(this,iarray,required_col_name,kmdi)
        ! Uses 'seqno@hdr' to determine hdr/body level relationships
        ! Assumed that usually will be called with body level views, although hdr level views will work fine too.

        class(aview),intent(in)                         :: this
        integer(kind=jpim),dimension(:,:),intent(inout) :: iarray
        character(len=*),intent(in)                     :: required_col_name
        integer(kind=jpim),intent(in),OPTIONAL          :: kmdi
        integer(kind=jpim)                              :: nhdr_rows,max_body_rows
        integer(kind=jpim)                              :: mdi
        integer(kind=jpim)                              :: i_required_col
        integer(kind=jpim)                              :: i_seqno
        integer(kind=jpim)                              :: i, ihdr, ibody, nbody_rows
        integer(kind=jpim)                              :: seqno, prev_seqno
        real(kind=jprb)                                 :: zhook_handle

        if (lhook) call dr_hook('ODB:FILL_2D_ARRAY_INT',0,zhook_handle)

        if(present(kmdi))then
            mdi = kmdi
        else
            mdi = 2147483647_jpim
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

        if (lhook) call dr_hook('ODB:FILL_2D_ARRAY_INT',1,zhook_handle)

    end subroutine fill_2d_array_int


    subroutine associate_column(this,colname,data_array,irow,icol)
        class(iterator),intent(inout)                      :: this
        character(len=*),intent(in)                       :: colname
        real(kind=jprd),allocatable,target,intent(in)      :: data_array(:,:)
        integer(kind=jpim),intent(in)                      :: irow,icol

        select case (trim(colname))
#include"odb_assoc_cols.h"
        end select
    end subroutine

    subroutine update_iterator_values(this,level_index)
        class(iterator),intent(inout)     :: this
        integer(kind=jpim)                :: i, j, ncols,nviews
        integer(kind=jpim),intent(in)     :: level_index
        integer(kind=jpim)                :: seqno, prev_seqno

        prev_seqno = -999

        ! Loop over all views at this level
        nviews = size(this%view_hierarchy%levels(level_index)%views(:))
        do j=1,nviews
            ncols = size(this%view_hierarchy%levels(level_index)%views(j)%colnames)
            do i=1,ncols
                 ! Loop over columns filling appropriate part of derived type
                 call associate_column(this,this%view_hierarchy%levels(level_index)%views(j)%colnames(i),this%view_hierarchy%levels(level_index)%views(j)%data,this%view_hierarchy%levels(level_index)%irow,i+1)
                 ! Fill current seqno for this view
                 if(trim(this%view_hierarchy%levels(level_index)%views(j)%colnames(i))=='seqno@hdr')then
                     seqno = this%view_hierarchy%levels(level_index)%views(j)%data(this%view_hierarchy%levels(level_index)%irow,i)
                     this%view_hierarchy%levels(level_index)%current_seqno = seqno
                     if((prev_seqno /= -999).and.(prev_seqno /= seqno))then
                        write(0,*) 'ABORT : seqno in different views do not match.'
                        write(0,*) '        Please check your SQL WHERE clause matches for both views:'
                        write(0,*) '          View 1: ',trim(this%view_hierarchy%levels(level_index)%views(j)%view_name)
                        write(0,*) '          View 2: ',trim(this%view_hierarchy%levels(level_index)%views(j-1)%view_name)
                        call exit(1)
                     endif
                     prev_seqno = seqno
                 endif
            enddo
        enddo

     end subroutine update_iterator_values

    logical function next(this) result(more)
       class(iterator),intent(inout)  :: this
       integer(kind=jpim)             :: i,j,nrows_max,nrows, level_index

       more = .true.

       level_index = this%view_hierarchy%order(1)
       this%view_hierarchy%levels(level_index)%irow = this%view_hierarchy%levels(level_index)%irow + 1

       ! update iterator column values 
       call this%update_iterator_values(level_index)

       ! If necessary, increment higher level views as well
       if (this%view_hierarchy%nlevels > 1)then
           level_index = this%view_hierarchy%order(2)

           ! First iteration need to setup the values so can compare
           if( this%view_hierarchy%levels(level_index)%irow == 0) call this%update_iterator_values(level_index)

           if (this%view_hierarchy%levels(1)%current_seqno /= this%view_hierarchy%levels(2)%current_seqno)then
               ! increment row number of next hierarchical level as well
               this%view_hierarchy%levels(level_index)%irow = this%view_hierarchy%levels(level_index)%irow + 1
               call this%update_iterator_values(level_index)
           endif
       endif


       if(this%view_hierarchy%levels(level_index)%irow > this%view_hierarchy%levels(level_index)%nrows)then
         this%finished = .true.
         more = .not.this%finished
       endif

       ! Safety check
       if(.not.this%finished)then
           if (this%view_hierarchy%nlevels > 1)then
             if (this%view_hierarchy%levels(1)%current_seqno /= this%view_hierarchy%levels(2)%current_seqno)then
                write(0,*) 'ABORT : seqno in hdr/body level views do not match'
                write(0,*) '        Please check your SQL WHERE clause matches for both views'
                call exit(1)
             endif
           endif
       endif

       return
    end function next

    subroutine find_order_in_hierarchy(this)
       class(iterator),intent(inout)  :: this
       integer(kind=jpim)             :: lowest_level, i, nrows, nrows_max

       if(allocated(this%view_hierarchy%order)) deallocate(this%view_hierarchy%order)
       allocate(this%view_hierarchy%order(this%view_hierarchy%nlevels))

       if (this%view_hierarchy%nlevels == 1)then
         this%view_hierarchy%order(1) = 1
       elseif (this%view_hierarchy%nlevels == 2)then
         ! fill order array with indexes of levels array
         if (this%view_hierarchy%levels(1)%nrows > this%view_hierarchy%levels(2)%nrows)then
             this%view_hierarchy%order(1) = 1
             this%view_hierarchy%order(2) = 2
         else
             this%view_hierarchy%order(1) = 2
             this%view_hierarchy%order(2) = 1
         endif
       endif

    end subroutine find_order_in_hierarchy


    subroutine register_view(this,this_view) 
       class(iterator),intent(inout)    :: this
       type(aview),intent(in)           :: this_view
       type(ViewsAtLevel)               :: level
       integer(kind=jpim)               :: i,nlevels
       logical                          :: found_required_level

       this%finished = .false.

       ! view_hierarchy
       !    ViewsAtLevel
       !        hdr
       !        sat
       !    ViewAtLevel
       !        body
       !        radiance_body
       !
       level%nrows = this_view%nrows
       if(.not.allocated(this%view_hierarchy%levels))then
         ! If hierarchy not yet initialized then initialize it with this level
         call append_view(level%Views,this_view)
         call append_level(this%view_hierarchy%levels,level)
         this%view_hierarchy%nlevels = 1
         call this%find_order_in_hierarchy()
       else
         ! This is not the first view registered with this iterator
         ! Need to find which level it needs to be added to
         nlevels =size(this%view_hierarchy%levels)
         found_required_level = .false.
         do i = 1, nlevels
            if (this%view_hierarchy%levels(i)%nrows == this_view%nrows)then
                call append_view(this%view_hierarchy%levels(i)%Views,this_view)
                found_required_level = .true.
            endif
         enddo
         if (.not.found_required_level) then
             call append_view(level%Views,this_view)
             call append_level(this%view_hierarchy%levels,level)
             this%view_hierarchy%nlevels = this%view_hierarchy%nlevels + 1
             call this%find_order_in_hierarchy()
         endif
       endif

       ! initialize iterator row
       this%view_hierarchy%levels(:)%irow = 0

    end subroutine register_view

    subroutine append_level(levels,level)
        Type(ViewsAtLevel), allocatable                :: levels_tmp(:)
        Type(ViewsAtLevel), intent(inout), allocatable :: levels(:)
        Type(ViewsAtLevel), intent(in)                 :: level
        integer(kind=jpim)                             :: i,nlevels_old
        integer(kind=jpim)                             :: nlevels

        if(allocated(levels))then
            nlevels_old = SIZE(levels)
            allocate(levels_tmp(nlevels_old))
            levels_tmp = levels
            deallocate(levels)
            nlevels = nlevels_old + 1
            allocate(levels(nlevels))
            do i = 1,nlevels_old
                levels(i) = levels_tmp(i)
            enddo
            levels(nlevels) = level
            if(allocated(levels_tmp)) deallocate(levels_tmp)
        else
            allocate(levels(1))
            levels(1) = level
        endif


    end subroutine

    subroutine append_view(views,view)
        type(aview), allocatable                    :: views_tmp(:)
        type(aview), intent(inout), allocatable     :: views(:)
        Type(aview), intent(in)                     :: view
        integer(kind=jpim)                          :: nviews_old
        integer(kind=jpim)                          :: i,nviews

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



    subroutine destroy(this)
        class(aview),intent(inout)  :: this

        deallocate(this%data)

        if (allocated(this%colnames)) deallocate(this%colnames)
        if (allocated(this%mlnkh2b)) deallocate(this%mlnkh2b)
        if (allocated(this%mbodyjobs)) deallocate(this%mbodyjobs)

    end subroutine destroy


end module odb_interface
