module hash_map_mod
    use dbase_kinds_mod
    use ifsobs_abort_mod
    use yomhook   ,only : lhook, dr_hook

    implicit none
    
    integer(kind=jpin), parameter          :: MAX_HASH_SIZE = 20000

    type kv
        character(len=short_strlen)        :: key     != ''                ! NOTE: do not initialize with values as adds significant cost
        integer(kind=jpin)                 :: value   != INT_MDI           !       instead, use the set logical to store whether the kvs are set 
    end type kv

    type hash_map
        !! Simple hash map implementation. Stores values hashed by supplied key.
        integer(kind=jpin)                 :: hash_size = 15000            !! Size of hash (must be less than MAX_HASH_SIZE parameter)
        integer(kind=jpin)                 :: max_consec_collisions = 10   !! Default number of maximum hash collisions that are allowed
        type(kv), allocatable              :: kvs(:)                       !! Array of key/value objects
        logical(kind=1)                    :: set(MAX_HASH_SIZE) = .false. !! Array of logicals; True if a hash_map entry has already been filled (an optimization to avoid costly initialization)
    contains
        procedure, public                  :: init
        procedure, public                  :: get
        procedure, public                  :: put
        procedure, private                 :: simple_hash
        procedure, public                  :: final
    end type hash_map

contains

    subroutine init(this, hash_size, max_consec_collisions)
        !! Initialize a hash_map object.
        !! Example:
        !!  call my_hm%init()
        !!   or
        !!  call my_hm%init(hash_size=18000)
        implicit none
        class(hash_map), intent(inout)           :: this
        integer(kind=jpin), intent(in), optional :: hash_size             !! Size of hash_map (if supplied, overrides default value)
        integer(kind=jpin), intent(in), optional :: max_consec_collisions !! Maximum number of consective collisions allowed (if supplied, overrides default)
        real(kind=jprl)                          :: zhook_handle

        if (lhook) call dr_hook('hash_map: init',0,zhook_handle)

        if(present(hash_size))             this%hash_size = hash_size
        if(present(max_consec_collisions)) this%max_consec_collisions = max_consec_collisions

        if(this%hash_size > MAX_HASH_SIZE)then
           write(0,*) 'ABORT : hash_map_mod - requested hash_size is larger than MAX_HASH_SIZE'
           write(0,*) '         ',hash_size,' > ',MAX_HASH_SIZE
           write(0,*) '        Please either reduce hash_size, or increase MAX_HASH_SIZE in hash_map_mod.F90'
           call ifsobs_abort()
        endif

        if(.not.allocated(this%kvs)) allocate(this%kvs(this%hash_size))
        this%set(:) = .false.

        if (lhook) call dr_hook('hash_map: init',1,zhook_handle)

    end subroutine init

    function get(this,key) result(value)
        !! Get value associated with supplied key from hash_map.
        !!
        !! Example:
        !!   call my_hm%init()
        !!   rc = my_hm%put("a",1)
        !!   my_int_val = my_hm%get("a")
        implicit none
        class(hash_map), intent(in)        :: this
        character(len=*), intent(in)       :: key               !! Key for which you want to extract value
        integer(kind=jpin)                 :: value             !! Output value copied from hash_map
        integer(kind=jpin)                 :: hashed
        integer(kind=jpin)                 :: iconsec_collisions
        logical                            :: no_result

        hashed = this%simple_hash(key)

        no_result = .false.

        ! Resolve hash collision, if necessary
        iconsec_collisions = 0
        if(this%set(hashed))then   ! something has been put in this location
            if(trim(this%kvs(hashed)%key) /= trim(key))then   ! must be a collision
               do while(trim(this%kvs(hashed)%key) /= trim(key)) ! move on until you find the requested key
                  hashed = hashed + 1
                  if(hashed > this%hash_size) hashed = hashed - this%hash_size
                  iconsec_collisions = iconsec_collisions + 1
                  if(iconsec_collisions > this%max_consec_collisions)then
                     no_result = .true.
                     exit
                  endif
               enddo
           endif
        else
            no_result = .true.
        endif

        ! Get the value
        if(no_result)then
            value = INT_MDI
        else
            value = this%kvs(hashed)%value
        endif

    end function get

    function put(this,key, value) result(rc)
        !! Put value into the hash_map using supplied key.
        !!
        !! Example:
        !!   call my_hm%init()
        !!   rc = my_hm%put("a",1)
        !!
        implicit none
        class(hash_map), intent(inout)     :: this
        character(len=*), intent(in)       :: key            !! Key used for hashing
        integer(kind=jpin), intent(in)     :: value          !! Value to be put into the hash_map
        integer(kind=jpin)                 :: rc             !! Return code
        integer(kind=jpin)                 :: hashed
        integer(kind=jpin)                 :: iconsec_collisions
        real(kind=jprl)                    :: zhook_handle

        if (lhook) call dr_hook('hash_map: put',0,zhook_handle)

        rc = 0
        hashed = this%simple_hash(key)

        ! Resolve hash collision if necessary
        iconsec_collisions = 0

        do while((this%set(hashed)).and.(this%kvs(hashed)%key /= trim(key)))
            hashed = hashed + 1
            if(hashed > this%hash_size) hashed = hashed - this%hash_size
            iconsec_collisions = iconsec_collisions + 1
            if(iconsec_collisions > this%max_consec_collisions)then
             write(0,*) 'ABORT: hash_map_mod.F90  : maximum number of consecutive collisions &
                             &  reached for hash map: consider increasing hash_size.'
             call ifsobs_abort()
            endif
        enddo

        ! Set key and value
        this%kvs(hashed)%value = value
        this%kvs(hashed)%key   = trim(key)
        this%set(hashed)       = .true.

        if (lhook) call dr_hook('hash_map: put',1,zhook_handle)

    end function put

    function simple_hash(this,text) result(hashed)
        !! Hashing function
        implicit none
        class(hash_map), intent(in)       :: this
        character(len=*), intent(in)      :: text      !! String to be hashed
        integer(kind=jpin)                :: hashed    !! Output (hashed) value
        integer(kind=jpin), parameter     :: magic_number = Z'5D7A9F43'
        integer(kind=jpin)                :: i, j
        real(kind=jprl)                   :: zhook_handle

        if (lhook) call dr_hook('hash_map: simple_hash',0,zhook_handle)

        hashed = 0
        do i = 1, len_trim(text)
          j = mod(i-1, 4) * 8
          hashed = ieor( hashed, ishft(ichar(text(i:i)),j))
        enddo
        
        hashed = ieor(hashed,magic_number)
        hashed = mod(hashed,this%hash_size)

        if (lhook) call dr_hook('hash_map: simple_hash',1,zhook_handle)

    end function simple_hash
    
    subroutine final(this)
        !! Destructor: frees up memory used by hash_map
        !! Example:
        !!     call my_hm%final()
        implicit none
        class(hash_map)             :: this

        if(allocated(this%kvs)) deallocate(this%kvs)

    end subroutine final

end module hash_map_mod
