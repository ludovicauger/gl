module bufr_file_mod
    
    use dbase_kinds_mod
    use eccodes
    use data_container_mod
    use abstract_data_file_mod
    use ifsobs_abort_mod

    implicit none

    type, extends(abstract_data_file) ::  bufr_file
    contains
        procedure, pass(this)           :: open     => bufr_open
        procedure, pass(this)           :: get      => bufr_get
        procedure, pass(this)           :: get_vars => bufr_get_vars
        procedure, pass(this)           :: close    => bufr_close
        procedure, pass(this)           :: bufr_get_single
    end type bufr_file

contains

    function bufr_open(this,filename) result(rc)
        implicit none

        class(bufr_file), intent(inout)               :: this
        character(len=*), intent(in)                  :: filename
        integer(kind=jpin)                            :: rc

        this%filename = trim(filename)
        call codes_open_file(this%handle, trim(filename), 'r', rc)

        if(rc /= 0)then
            write(0,*) 'ERROR opening bufr file : ',trim(filename)
            write(0,*) '  Return code = ',rc
            call ifsobs_abort()
        endif

    end function bufr_open

    function bufr_get(this,varname_in,data,scaleoff)  result(found)
        implicit none
        class(bufr_file), intent(in)                    :: this
        character(len=*), intent(in)                    :: varname_in
        type(data_container),intent(out),target         :: data
        logical, intent(in), optional                   :: scaleoff  !! Apply scale_factor, add_offset unpacking
        logical                                         :: found
        integer(kind=jpin)                              :: ibufr
        real(kind=jprl), allocatable                    :: tmp_data(:)
        type(data_container), allocatable               :: data_store(:)
        integer(kind=jpin)                              :: rc
        integer(kind=jpin)                              :: n_messages
        integer(kind=jpin)                              :: imsg
        integer(kind=jpin)                              :: icount
        integer(kind=jpin)                              :: n

        found = .false.

        ! Special case for <!fname> : data is the input filename
        if(trim(varname_in) == "!fname")then
           call this%put_filename_in_data_container(data)
           found = .true.
           return
        endif

        ! Get id for required variable
        write(0,*) ' bufr_file_mod %get : ',trim(varname_in), " from : ",trim(this%filename)

        data%name = trim(varname_in)

        data%is_real = .true.
        data%ndims   = 1

        ! Count the number of messages in the file
        call codes_count_in_file(this%handle,n_messages)
        allocate(data_store(n_messages))

        ! Loop over messages
        imsg = 1
        icount = 0
        call codes_bufr_new_from_file(this%handle,ibufr,rc)
        do
           call codes_set(ibufr,"unpack",1,rc)
           if(rc /= 0)then
              write(0,*) "ERROR : bufr_file_mod %get()"
              write(0,*) "        There was a problem unpacking message : ",imsg
              write(0,*) "        Return code                 : ",rc
              call ifsobs_abort()
           endif

           found = this%bufr_get_single(ibufr,varname_in,tmp_data)

           icount = icount + size(tmp_data)
           allocate(data_store(imsg)%data_r1d(size(tmp_data)))
           data_store(imsg)%data_r1d(:) = tmp_data(:)

           if(allocated(tmp_data)) deallocate(tmp_data)
           call codes_release(ibufr)
           call codes_bufr_new_from_file(this%handle,ibufr,rc)
           if(rc /= 0) exit
           imsg = imsg + 1

        enddo
 
        ! Sanity check
        if(imsg /= n_messages)then
           write(0,*) "ERROR: bufr_file_mod %get()"
           write(0,*) "       Something unexpected has happened."
           write(0,*) "       The number of messages expected from codes_count_in_file was ",n_messages
           write(0,*) "       yet found ",imsg, " messsages in the file."
           call ifsobs_abort()
        endif
 
        ! Concatenate data from all messages into single array/data container
        data%sizes(1) = icount
        allocate(data%data_r1d(icount))
        icount = 1
        do imsg=1,n_messages
             n = size(data_store(imsg)%data_r1d)
             data%data_r1d(icount:icount+n-1) = data_store(imsg)%data_r1d(1:n)
             icount = icount + n
        enddo

        if(all(data%sizes == 0))then
            write(0,*) " ERROR: bufr_file_mod % get"
            write(0,*) "       Something has gone wrong extracting data from bufr variable ",trim(varname_in)
            write(0,*) "         ndims = ",data%ndims
            write(0,*) "         dimensions = ",data%sizes
            call ifsobs_abort()
        endif

        ! Tidy up
        do imsg=1,n_messages
           call data_store(imsg)%final()
        enddo
        if(allocated(data_store)) deallocate(data_store)
        call codes_release(ibufr)

    end function bufr_get
 
    function bufr_get_vars(this,varnames_in,data_arr,scaleoff) result(found)
        implicit none
        class(bufr_file), intent(in)                           :: this
        character(len=*), allocatable, intent(in)              :: varnames_in(:)
        type(data_container),intent(out), allocatable, target  :: data_arr(:)
        logical, intent(in), optional                          :: scaleoff  !! Apply scale_factor, add_offset unpacking
        logical, allocatable                                   :: found(:)
        type(data_container), allocatable                      :: data_store(:,:)
        integer(kind=jpin)                                     :: nvars
        integer(kind=jpin)                                     :: ivar
        integer(kind=jpin)                                     :: imsg
        integer(kind=jpin),allocatable                         :: icount_var(:)
        integer(kind=jpin)                                     :: icount
        integer(kind=jpin)                                     :: ibufr
        integer(kind=jpin)                                     :: rc
        real(kind=jprl), allocatable                           :: tmp_data(:)
        integer(kind=jpin)                                     :: n
        integer(kind=jpin)                                     :: n_messages
        
        ! Count the number of messages in the file
        call codes_count_in_file(this%handle,n_messages)

        ! Count the number of variables that have been requested
        nvars = size(varnames_in,dim=1)
      
        allocate(found(nvars))
        found(:) = .false.

        allocate(icount_var(nvars))
        allocate(data_store(n_messages,nvars))  ! Used prior to aggregation of all messages
        allocate(data_arr(nvars))               ! Output array of data containers

        ! Loop over messages
        imsg = 1
        icount_var(:) = 0

        call codes_bufr_new_from_file(this%handle,ibufr,rc)
        do
           call codes_set(ibufr,"unpack",1,rc)
           if(rc /= 0)then
              write(0,*) "ERROR : bufr_file_mod %get()"
              write(0,*) "        There was a problem unpacking message : ",imsg
              write(0,*) "        Return code                 : ",rc
              call ifsobs_abort()
           endif

           do ivar=1,nvars

              ! Special case for <!fname> : data is the input filename
              if(trim(varnames_in(ivar)) == "!fname")then
                 call this%put_filename_in_data_container(data_arr(ivar))
                 found(ivar) = .true.
                 cycle
              endif

             ! First message only
             if(imsg == 1)then
                write(0,*) ' bufr_file_mod %get_vars : ',trim(varnames_in(ivar)), " from : ",trim(this%filename)
                data_arr(ivar)%name = trim(varnames_in(ivar))
                data_arr(ivar)%is_real = .true.
                data_arr(ivar)%ndims   = 1
             endif

             ! Get the data for this variable
             found(ivar) = this%bufr_get_single(ibufr,varnames_in(ivar),tmp_data)

             if(found(ivar))then
                icount_var(ivar) = icount_var(ivar) + size(tmp_data)
                allocate(data_store(imsg,ivar)%data_r1d(size(tmp_data)))
                data_store(imsg,ivar)%data_r1d(:) = tmp_data(:)
             endif

             if(allocated(tmp_data)) deallocate(tmp_data)

           enddo

           call codes_release(ibufr)
           call codes_bufr_new_from_file(this%handle,ibufr,rc)
           if(rc /= 0) exit
           imsg = imsg + 1

        enddo
 
        ! Concatenate data from all messages into single array/data container
        do ivar=1,nvars
           data_arr(ivar)%sizes(1) = icount_var(ivar)
           allocate(data_arr(ivar)%data_r1d(icount_var(ivar)))
           icount = 1
           do imsg=1,n_messages
             n = size(data_store(imsg,ivar)%data_r1d)
             data_arr(ivar)%data_r1d(icount:icount+n-1) = data_store(imsg,ivar)%data_r1d(1:n)
             icount = icount + n
           enddo

        enddo

        ! Tidy up
        do imsg=1,n_messages
           do ivar=1,nvars
              call data_store(imsg,ivar)%final()
           enddo
        enddo
        if(allocated(data_store)) deallocate(data_store)
        call codes_release(ibufr)

    end function bufr_get_vars

    function bufr_close(this) result(rc)
        implicit none
        class(bufr_file), intent(inout)               :: this
        integer(kind=jpin)                            :: rc

        call codes_close_file(this%handle)
        rc = 0

    end function bufr_close


    function bufr_get_single(this,ibufr,varname_in,tmp_data) result(found)
        ! Gets data for a single variable for the given bufr message.
        ! Used by both bufr_get() and bufr_get_vars().
        implicit none
        class(bufr_file), intent(in)              :: this
        integer(kind=jpin), intent(in)            :: ibufr   ! Handle for bufr message in eccodes
        character(len=*), intent(in)              :: varname_in
        real(kind=jprl), allocatable, intent(out) :: tmp_data(:)
        logical                                   :: found
        integer(kind=jpin)                        :: rc
 
        found = .false.

        call codes_get(ibufr,trim(varname_in),tmp_data,rc)
        
        if(rc == 0)then
           found = .true.
           where(tmp_data == CODES_MISSING_DOUBLE) tmp_data = ODB_REAL_MDI
        endif

    end function bufr_get_single

end module bufr_file_mod
