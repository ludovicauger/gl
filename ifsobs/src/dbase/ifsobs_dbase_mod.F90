module ifsobs_dbase_mod

    use dbase_kinds_mod
    use dbase_mod       ! Abstract class definition
    use dbase_view_mod
    use ifsobs_abort_mod
    use yomhook   ,only : lhook, dr_hook

    implicit none
    private

    type, extends(dbase)    ::  ifsobs_dbase
        type(dbase_view), allocatable            :: incore_views(:)
        character(len=3)                         :: magic_word = "ODC"
        character(len=3)                         :: eof = "999"
        logical                                  :: only_header = .false.
    contains
        procedure, pass(this)                    :: open   => ifsobs_open
        procedure, pass(this)                    :: close  => ifsobs_close
        procedure, pass(this)                    :: export => ifsobs_export
        procedure, pass(this)                    :: import => ifsobs_import
        procedure, pass(this)                    :: select => ifsobs_select
        procedure, pass(this)                    :: put    => ifsobs_put
        procedure, pass(this)                    :: destroy => ifsobs_destroy
        procedure, pass(this), private           :: read_ifsobs_file
        procedure, pass(this)                    :: index_ifsobs_file
        procedure, pass(this), private           :: file_abort
    end type ifsobs_dbase

    public  :: ifsobs_dbase

contains

    function ifsobs_open(this,filename,rw,npools) result(rc)
        implicit none
        class(ifsobs_dbase), intent(inout)          :: this
        character(len=*), intent(in)                :: filename
        character(len=*), intent(in)                :: rw
        integer(kind=jpin), intent(in), optional    :: npools
        integer(kind=jpin)                          :: rc
        logical                                     :: ll_exists
        integer(kind=jpin)                          :: npartitions
        integer(kind=jpin)                          :: i
        integer(kind=jpin), allocatable             :: lens(:)
        integer(kind=8)                             :: ioffset  ! kind=8 to avoid integer overflow with long files

        if(this%handle /= ODB_INT_MDI)then
            write(0,*) 'Error in ifsobs_dbase_mod : %open - User error: requesting to open an ifsobs file, when another file has already been associated with this ifsobs_dbase object.'
            write(0,*) '  File already open:  ',trim(this%filename)
            write(0,*) '  File requested to be opened : ',trim(filename)
            call ifsobs_abort()
        endif

        this%filename = trim(filename)

        select case(rw(1:1))
            case("r","R")
                this%readonly = .true.
            case("w","W","n","N")
                this%readonly = .false.
        end select

        call this%setup_pe_info()
        this%inuse = .true.

        ! Find out if the supplied filename already exists
        inquire(file=this%filename, exist=ll_exists)

        if(ll_exists)then
           call this%index_ifsobs_file(this%filename,npartitions,lens)
        else
           if(present(npools))then
              npartitions = npools
           else
              npartitions = 1
           endif
        endif

        if(present(npools))then
           if(npools /= npartitions)then
              write(0,*) "ERROR : ifsobs_dbase_mod %open()"
              write(0,*) "        Inconsistent number of pools."
              write(0,*) "        Open was called expected : ",npools
              write(0,*) "        But the file contained   : ",npartitions
              write(0,*) "        Filename : ",trim(this%filename)
              call ifsobs_abort()
           endif
        endif

        this%npools = npartitions
        call this%calc_local_poolids()

        ! Allocate space to store the views incore
        allocate(this%incore_views(this%nlocal_pools))

        ! Load data into memory, pool by pool (if it already exists)
        if(ll_exists)then
           open(newunit=this%handle,file=filename,access="stream",form="unformatted",convert="little_endian")

           ioffset = 1
           do i=1,this%nlocal_pools
 
               ! Read the contents into memory
               if(ll_exists) call this%read_ifsobs_file(this%filename,i,ioffset, only_header=this%only_header)  !TODO: only_header = .true. option
 
               ioffset = ioffset + lens(i)

           enddo
           close(this%handle)
        endif

        rc = 0  ! TODO: provide a meaningful return code
        if(allocated(lens)) deallocate(lens)

    end function ifsobs_open

    function ifsobs_close(this, save) result(rc)
        implicit none
        class(ifsobs_dbase), intent(inout) :: this
        logical, intent(in), optional      :: save
        integer(kind=jpin)                 :: rc
        integer(kind=jpin)                 :: i
        logical                            :: llsave

        ! Variables used within the file itself (kinds are hard-wired)
        real(kind=4), parameter            :: file_format_version = 0.1
        real(kind=8), allocatable          :: zbuf(:)
        integer(kind=4)                    :: message_len
        integer(kind=2)                    :: pk_len

        if(present(save))then
           llsave = save
        else
           if(this%readonly)then
              llsave = .false.
           else
              llsave = .true.
           endif
        endif

        if(llsave)then
           open(newunit=this%handle,file=this%filename,access="stream",form="unformatted",iostat=rc,status="replace",convert="little_endian")
           if(rc /=0)then
              write(0,*) "ERROR: ifsobs_dbase_mod % close()"
              write(0,*) "       There was a problem creating the file : ",trim(this%filename)
              write(0,*) "       iostat return code : ",rc
              call ifsobs_abort()
           endif

           do i=1,this%nlocal_pools
  
              ! TODO: compress the data if not already compressed
 
              ! Serialize the view into a buffer
              zbuf = this%incore_views(i)%serialize()
              pk_len = int(len_trim(this%primary_key),2)
              message_len = size(zbuf,dim=1)*8 + 20 + pk_len

              ! Write to disk
              write(this%handle) this%magic_word                   ! 3 bytes
              write(this%handle) file_format_version               ! 4 bytes
              write(this%handle) message_len                       ! 4 bytes  (length of message)
              write(this%handle) pk_len                            ! 2 bytes
              write(this%handle) trim(this%primary_key)            ! n bytes (as defined in previous entry)
              write(this%handle) int(size(zbuf,dim=1),4)           ! 4 bytes
              write(this%handle) zbuf                              ! n x 8 bytes as required to serialize the view
              if(allocated(zbuf)) deallocate(zbuf)
    
              write(this%handle) this%eof                          ! 3 bytes

              ! Free up the memory
              call this%incore_views(i)%destroy()
   
           enddo

           ! Close the file
           close(this%handle)

        endif

        this%filename = ""
        this%handle   = ODB_INT_MDI 

        this%inuse    = .false.

        rc = 0      ! TODO provide a meaningful return code

    end function ifsobs_close

    subroutine read_ifsobs_file(this,filename,i,ioffset,only_header)
        implicit none

        class(ifsobs_dbase), intent(inout)      :: this
        character(len=*), intent(in)            :: filename
        integer(kind=jpin), intent(in)          :: i
        integer(kind=8), intent(in)             :: ioffset ! kind=8 to avoid integer overflow for long files
        logical, optional, intent(in)           :: only_header
        integer(kind=jpin)                      :: rc
        integer(kind=8)                         :: icur    ! kind=8 to avoid integer overflow for long files

        ! Variables used within the file (kinds are hard-wired)
        character(len=3)                        :: magic_word_in
        real(kind=4)                            :: file_format_version
        integer(kind=2)                         :: len_str
        character(len=:), allocatable           :: tmp_str
        integer(kind=4)                         :: size_buf
        real(kind=8), allocatable               :: zbuf(:)
        integer(kind=4)                         :: message_len
        character(len=3)                        :: eof_in
        logical                                 :: llonly_header

        llonly_header = .false.
        if(present(only_header)) llonly_header = only_header

        icur = ioffset

        ! Check for magic word at beginning of file
        read(this%handle,iostat=rc,pos=icur) magic_word_in
        icur = icur + 3

        if((rc /= 0).or.(magic_word_in /= this%magic_word))then
           write(0,*) "ERROR: ifsobs_dbase_mod % read_ifsobs_file()"
           write(0,*) "       Problem reading file : ",trim(this%filename)
           write(0,*) "       This does not appear to be a valid ifsobs file."
           write(0,*) "       First 3 bytes expected to be ",this%magic_word
           call ifsobs_abort()
        endif

        read(this%handle,iostat=rc,pos=icur) file_format_version
        if(rc /= 0) call this%file_abort(rc,filename)
        icur = icur + 4

        read(this%handle,iostat=rc,pos=icur) message_len
        if(rc /= 0) call this%file_abort(rc,filename)
        icur = icur + 4

        read(this%handle,iostat=rc,pos=icur) len_str ! Length of primary_key string in next entry
        if(rc /= 0) call this%file_abort(rc,filename)
        icur = icur + 2

        allocate(character(len=len_str) :: tmp_str)
        read(this%handle,iostat=rc,pos=icur) tmp_str
        if(rc /= 0) call this%file_abort(rc,filename)
        icur = icur + int(len_str,8)

        this%primary_key = trim(tmp_str)

        read(this%handle,iostat=rc,pos=icur) size_buf
        if(rc /= 0) call this%file_abort(rc,filename)
        icur = icur + 4

        allocate(zbuf(size_buf))
        read(this%handle,iostat=rc,pos=icur) zbuf
        if(rc /= 0) call this%file_abort(rc,filename)
        icur = icur + int(size_buf*8,8)

        if(i>size(this%incore_views,dim=1))then
            write(0,*) "ERROR : ifsobs_dbase_mod % read_ifsobs_file"
            write(0,*) "        Something has gone wrong - was about to write outside array bounds."
            write(0,*) "        Allocated size of %incore_views : ",size(this%incore_views,dim=1)
            write(0,*) "        Trying to write to view         : ",i
            call ifsobs_abort()
        endif

        rc = this%incore_views(i)%deserialize(zbuf,llonly_header)
        deallocate(zbuf)

        read(this%handle,iostat=rc,pos=icur) eof_in
        if((rc /= 0).or.(eof_in /= this%eof))then
           write(0,*) "ERROR: ifsobs_dbase_mod % read_ifsobs_file()"
           write(0,*) "       Problem reading file : ",trim(this%filename)
           write(0,*) "       This does not appear to be a valid ifsobs file."
           write(0,*) "       Final 3 bytes expected to be ",this%eof
           call ifsobs_abort()
        endif

    end subroutine read_ifsobs_file

    subroutine index_ifsobs_file(this,filename,nviews,lens)
        implicit none
        class(ifsobs_dbase), intent(inout)           :: this
        character(len=*), intent(in)                 :: filename
        integer(kind=jpin), intent(out)              :: nviews
        integer(kind=jpin), allocatable, intent(out) :: lens(:)
        integer(kind=jpin)                           :: rc
        integer(kind=8)                              :: message_start  ! kind=8 to avoid integer overflow above 2G
        type(ll)                                     :: lens_ll
        integer(kind=8)                              :: required_pos

        ! Variables used within the file (kinds are hard-wired)
        character(len=3)                             :: magic_word_in
        real(kind=4)                                 :: file_format_version
        integer(kind=4)                              :: message_len
        character(len=3)                             :: eof_in

        open(newunit=this%handle,file=filename,access="stream",form="unformatted",convert="little_endian")

        nviews = 0
        message_start = 1

        do

           ! Check for magic word at beginning of file
           read(this%handle,iostat=rc,pos=message_start) magic_word_in

           if(rc < 0) exit  ! eof = no more messages
 
           if((rc /= 0).or.(magic_word_in /= this%magic_word))then
              write(0,*) "ERROR: ifsobs_dbase_mod % index_ifsobs_file()"
              write(0,*) "       Problem reading file : ",trim(this%filename)
              write(0,*) "       This does not appear to be a valid ifsobs file."
              write(0,*) "       First 3 bytes expected to be : ",this%magic_word
              call ifsobs_abort()
           endif
   
           read(this%handle,iostat=rc,pos=message_start+3) file_format_version
           if(rc /= 0) call this%file_abort(rc,filename)

           read(this%handle,iostat=rc,pos=message_start+7) message_len
           if(rc /= 0) call this%file_abort(rc,filename)

           ! Store message lengths
           call lens_ll%append("",message_len)

           ! Skip forward to the end of message
           required_pos = message_start+int(message_len,8) - 3_8
           read(this%handle,iostat=rc,pos=required_pos) eof_in

           if((rc /= 0).or.(eof_in /= this%eof))then
              write(0,*) "ERROR: ifsobs_dbase_mod % index_ifsobs_file()"
              write(0,*) "       Problem reading file : ",trim(this%filename)
              write(0,*) "       This does not appear to be a valid ifsobs file."
              write(0,*) "       Final 3 bytes expected to be ",this%eof
              call ifsobs_abort()
           endif

           message_start = message_start + message_len 
           nviews = nviews + 1

        enddo

        close(this%handle)

        ! Copy index of file from offsets_ll into offsets
        call lens_ll%to_int_arr(lens)

        ! Tidy up
        call lens_ll%destroy()

    end subroutine index_ifsobs_file

    subroutine file_abort(this,err,filename)

        implicit none

        class(ifsobs_dbase), intent(inout)    :: this
        integer(kind=jpin), intent(in)        :: err
        character(len=*), intent(in)          :: filename
 
        write(0,*) "ERROR : ifsobs_dbase_mod % file_abort()"
        write(0,*) "        There was a problem reading from file : ",trim(filename)
        write(0,*) "        iostat return code : ",err
        call ifsobs_abort()

    end subroutine file_abort

    function ifsobs_import(this,view,poolno) result(rc)
        implicit none
        
        class(ifsobs_dbase), intent(inout)      :: this
        class(abstract_dbase_view), intent(in)  :: view
        integer(kind=jpin), intent(in),optional :: poolno
        integer(kind=jpin)                      :: ipool
        integer(kind=jpin)                      :: rc
        real(kind=jprl)                         :: zhook_handle

        if (lhook) call dr_hook('ifsobs_dbase: import',0,zhook_handle)

        if(.not.this%inuse)then
            write(0,*) 'ERROR : ifsobs_dbase_mod  %import : User error attempting to %import a view to an netcdf file which has not yet been opened.'
            write(0,*) '        Please check your code and make sure %open is called before %import.'
            call ifsobs_abort()
        endif

        if(this%readonly)then
            write(0,*) "USER ERROR : ifsobs_dbase_mod %import."
            write(0,*) "             User requesting to import data to ifsobs file (',trim(this%filename),')that was opened in READONLY mode - please check your code."
            call ifsobs_abort()
        endif

        ipool = 1
        if(present(poolno)) ipool = poolno
            
        if(ipool > this%npools)then
            write(0,*) "ERROR: ifsobs_dbase_mod % import()"
            write(0,*) "       Database npools                           : ",this%npools
            write(0,*) "       Requested to import view into pool number : ",ipool
            call ifsobs_abort()
        endif

        if(ipool > size(this%incore_views,dim=1))then
            write(0,*) "ERROR: ifsobs_dbase_mod % import()"
            write(0,*) "       %incore_views allocated size              : ",size(this%incore_views,dim=1)
            write(0,*) "       Requested to import view into pool number : ",ipool
            call ifsobs_abort()
        endif 

        ! Import the supplied view into the requested pool of %incore_views(:)
        select type(view)
          type is (dbase_view)

             this%incore_views(ipool) = view

             ! Transfer the data from %data(:,:) array into column objects
             call this%incore_views(ipool)%transfer_data_to_columns()

             ! Compress the data
             call this%incore_views(ipool)%compress()

          class default
             write(0,*) "ERROR : ifsobs_dbase_mod % import()"
             write(0,*) "        Not implemented yet: support for views of classes other than type(dbase_view)"
             call ifsobs_abort()
        end select

        rc = view%nrows

        if (lhook) call dr_hook('ifsobs_dbase: import',1,zhook_handle)

    end function ifsobs_import

    function ifsobs_select(this,viewname,view,poolno,params_ll) result(rc)
        implicit none
        class(ifsobs_dbase),intent(inout)             :: this
        character(len=*), intent(in)                  :: viewname
        class(abstract_dbase_view), intent(out)       :: view
        integer(kind=jpin), intent(in), OPTIONAL      :: poolno
        class(ll),intent(in),OPTIONAL                 :: params_ll ! linked list of key value pairs for parameterised variables
        integer(kind=jpin)                            :: rc

        write(0,*) 'NOT IMPLEMENTED : ifsobs_dbase % select'

        rc = 1

    end function ifsobs_select

    function ifsobs_put(this,view,poolno) result(rc)
        class(ifsobs_dbase),intent(inout)             :: this
        class(abstract_dbase_view),intent(inout)      :: view
        integer(kind=jpin), intent(in),OPTIONAL       :: poolno
        integer(kind=jpin)                            :: rc
        
        write(0,*) 'NOT IMPLEMENTED : ifsobs_dbase %put'
        rc = 1

    end function ifsobs_put



    function ifsobs_export(this,view,poolno,root) result(rc)
        implicit none

        class(ifsobs_dbase), intent(inout)          :: this
        class(abstract_dbase_view), intent(inout)   :: view
        integer(kind=jpin), intent(in),optional     :: poolno
        character(len=*),intent(in),optional        :: root    ! dummy
        integer(kind=jpin)                          :: rc
        integer(kind=jpin)                          :: ipool

        if(.not.this%inuse)then
            write(0,*) 'ERROR : ifsobs_dbase_mod  %export : User error attempting to %export a view from an ifsobs database which has not yet been opened.'
            write(0,*) '        Please check your code and make sure %open is called before %export.'
            call ifsobs_abort()
        endif

        ipool = 1
        if(present(poolno)) ipool = poolno

        if(ipool > this%npools)then
            write(0,*) "ERROR: ifsobs_dbase_mod % export()"
            write(0,*) "       Database npools                           : ",this%npools
            write(0,*) "       Requested to export view from pool number : ",ipool
            call ifsobs_abort()
        endif

        if(ipool > size(this%incore_views,dim=1))then
            write(0,*) "ERROR: ifsobs_dbase_mod % export()"
            write(0,*) "       %incore_views allocated size              : ",size(this%incore_views,dim=1)
            write(0,*) "       Requested to export view from pool number : ",ipool
            call ifsobs_abort()
        endif

        ! Extract the view from the incore store
        select type(view)
            type is (dbase_view)
               view = this%incore_views(ipool)
               call view%transfer_data_from_columns()

            class default
               write(0,*) "ERROR : ifsobs_dbase_mod % export()"
               write(0,*) "        Not implemented yet: support for views of classes other than type(dbase_view)"
               call ifsobs_abort()
        end select

        rc = 0 ! TODO: provide a meaningful return code

    end function ifsobs_export

    subroutine ifsobs_destroy(this)
        class(ifsobs_dbase), intent(inout)                    :: this
        integer(kind=jpin)                                    :: i

        if(allocated(this%local_pool_ids))  deallocate(this%local_pool_ids)
        if(allocated(this%global_pool_map)) deallocate(this%global_pool_map)

        do i=1,size(this%incore_views,dim=1)
            call this%incore_views(i)%destroy()
        enddo
        if(allocated(this%incore_views))    deallocate(this%incore_views)

        if(this%handle /= ODB_INT_MDI) close(this%handle)
        this%handle        = ODB_INT_MDI
        this%filename      = ""
        this%npools        = 1
        this%nlocal_pools  = 1

    end subroutine ifsobs_destroy

end module ifsobs_dbase_mod

