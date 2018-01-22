module bitfield_mod
    use dbase_kinds_mod
    use ll_mod
    use utilities_mod
    use ifsobs_abort_mod

    implicit none

    type bit
        character(len=strlen)               :: bitname = ""
        integer(kind=jpin)                  :: nbits = 0
    contains
         procedure                          :: bit_equal
         generic                            :: operator(==) => bit_equal
         procedure                          :: serialize => serialize_bit
         procedure                          :: deserialize => deserialize_bit
    end type bit

    type bitfield
        character(len=strlen)               :: name = ""
        type(bit), allocatable              :: members(:)
    contains
         procedure                          :: bitfield_equal
         generic                            :: operator(==) => bitfield_equal
         procedure                          :: serialize => serialize_bitfield
         procedure                          :: deserialize => deserialize_bitfield
         procedure                          :: final => bitfield_final
    end type bitfield

contains

  ! bit type-bound procedures

    function bit_equal(this,other)
        class(bit), intent(in)         :: this
        class(bit), intent(in)         :: other
        logical                        :: bit_equal

        bit_equal = .false.

        bit_equal = ((trim(this%bitname) == trim(other%bitname)).and. &
                 &   (this%nbits == other%nbits))

    end function bit_equal

    function serialize_bit(this) result(zbuf)
        class(bit), intent(in)         :: this
        real(kind=jprl), allocatable   :: zbuf(:)
        integer(kind=jpin)             :: required_len
        integer(kind=jpin)             :: len_bitname_zbuf
        real(kind=jprl), allocatable   :: bitname_zbuf(:)
        integer(kind=jpin)             :: icursor

        bitname_zbuf = serialize_str_into_real(trim(this%bitname))
        len_bitname_zbuf = size(bitname_zbuf,dim=1)

        required_len = 2 + len_bitname_zbuf  ! +2 = +1 for length of bitname and +1 for %nbits

        allocate(zbuf(required_len))

        ! %bitname
        icursor = 1
        zbuf(icursor) = len_bitname_zbuf
        icursor = icursor + 1

        zbuf(icursor:icursor+len_bitname_zbuf-1) = bitname_zbuf
        icursor = icursor + len_bitname_zbuf

        ! %nbits
        zbuf(icursor) = this%nbits

        if(icursor /= required_len)then
           write(0,*) "ERROR : dbase_view_mod - bit % serialize()"
           write(0,*) "        Something has gone wrong with serialization."
           write(0,*) "        After created buffer icursor = ",icursor
           write(0,*) "        But expected it to be        = ",required_len
           call ifsobs_abort()
        endif

        if(allocated(bitname_zbuf)) deallocate(bitname_zbuf)

    end function serialize_bit

    subroutine deserialize_bit(this,zbuf)
       class(bit), intent(inout)                :: this
       real(kind=jprl), allocatable, intent(in) :: zbuf(:)
       integer(kind=jpin)                       :: len_bitname
       real(kind=jprl), allocatable             :: tmp_zbuf(:)
       integer(kind=jpin)                       :: icursor

       icursor = 1
       len_bitname = nint(zbuf(icursor),jpin)
       icursor = icursor + 1

       allocate(tmp_zbuf(len_bitname))
       tmp_zbuf = zbuf(icursor:icursor+len_bitname-1)
       icursor = icursor + len_bitname

       this%bitname = deserialize_str_from_real(tmp_zbuf)
       deallocate(tmp_zbuf)

       this%nbits = nint(zbuf(icursor),jpin)

       if(icursor /= size(zbuf,dim=1))then
          write(0,*) "ERROR : dbase_view_mod - bit % deserialize()"
          write(0,*) "        Problem deserializing zbuf into type bit data structure."
          write(0,*) "        icursor            = ",icursor
          write(0,*) "        But expected to be = ",size(zbuf,dim=1)
          call ifsobs_abort()
        endif

    end subroutine deserialize_bit

 ! bitfield type-bound procedures
 
    function bitfield_equal(this,other)
        class(bitfield), intent(in)    :: this
        class(bitfield), intent(in)    :: other
        logical                        :: bitfield_equal
        integer(kind=jpin)             :: i

        bitfield_equal = .false.

        ! Check name is equal
        bitfield_equal = (trim(this%name) == trim(other%name))

        ! Check members are equal (note.. compiler didn't like using overloaded == for array of type(bit) here)
        if(allocated(this%members).or.allocated(other%members))then
           bitfield_equal = (bitfield_equal .and. (size(this%members,dim=1) == size(other%members,dim=1)))

           if(bitfield_equal)then
              do i=1,size(this%members,dim=1)
                 bitfield_equal = (bitfield_equal .and. (this%members(i) == other%members(i)))
              enddo
           endif
        endif

    end function bitfield_equal


    function serialize_bitfield(this) result(zbuf)
        class(bitfield), intent(in)   :: this
        real(kind=jprl), allocatable  :: zbuf(:)
        integer(kind=jpin)            :: required_len
        integer(kind=jpin)            :: len_name_zbuf
        real(kind=jprl), allocatable  :: name_zbuf(:)
        real(kind=jprl), allocatable  :: member_zbuf(:)
        integer(kind=jpin)            :: i
        integer(kind=jpin)            :: jbuf
        integer(kind=jpin)            :: icursor
        type(ll),allocatable          :: buf_ll(:)
        integer(kind=jpin)            :: n_members
        real(kind=jprl)               :: val
        type(ll_node),pointer         :: this_node
        type(ll_it)                   :: iterator

        ! Calculate required length of buffer
        ! %name
        name_zbuf = serialize_str_into_real(trim(this%name))
        len_name_zbuf = size(name_zbuf,dim=1)
        required_len = 1 + len_name_zbuf

        ! %members(:)
        required_len = required_len + 1
        n_members = 0
        if(allocated(this%members)) n_members = size(this%members, dim=1)

        allocate(buf_ll(n_members))  ! Avoid 2 calls to serialize by storing buffers in array of linked lists (one list per member)
        do i=1,n_members
           member_zbuf = this%members(i)%serialize()
           required_len = required_len + 1 + size(member_zbuf,dim=1)
           do jbuf=1,size(member_zbuf,dim=1)
              call buf_ll(i)%append("",member_zbuf(jbuf))
           enddo
           deallocate(member_zbuf)
        enddo

        allocate(zbuf(required_len))

        ! %name
        icursor = 1
        zbuf(icursor) = len_name_zbuf
        icursor = icursor + 1

        zbuf(icursor:icursor+len_name_zbuf-1) = name_zbuf
        icursor = icursor + len_name_zbuf

        ! %members(:)
        zbuf(icursor) = real(n_members,jprl)
        icursor = icursor + 1
        do i=1,n_members
           zbuf(icursor) = real(buf_ll(i)%n,jprl)
           icursor = icursor + 1

           iterator = buf_ll(i)%begin()
           do while(iterator%has_next())
              this_node => iterator%next()
              call this_node%get(val)
              zbuf(icursor) = val
              icursor = icursor + 1
           enddo
           call buf_ll(i)%destroy()
        enddo

        if(allocated(name_zbuf)) deallocate(name_zbuf)

    end function serialize_bitfield

    subroutine deserialize_bitfield(this,zbuf)
        class(bitfield), intent(inout)           :: this
        real(kind=jprl), allocatable, intent(in) :: zbuf(:)
        integer(kind=jpin)                       :: icursor
        integer(kind=jpin)                       :: len_buf
        real(kind=jprl), allocatable             :: tmp_zbuf(:)
        type(bit)                                :: this_bit
        integer(kind=jpin)                       :: n_members
        integer(kind=jpin)                       :: i

        ! %name
        icursor = 1
        len_buf = nint(zbuf(icursor),jpin)
        icursor = icursor + 1

        allocate(tmp_zbuf(len_buf))
        tmp_zbuf(1:len_buf) = zbuf(icursor:icursor+len_buf-1)
        icursor = icursor + len_buf

        this%name = deserialize_str_from_real(tmp_zbuf)
        deallocate(tmp_zbuf)

        ! %members
        n_members = nint(zbuf(icursor),jpin)
        icursor = icursor + 1

        allocate(this%members(n_members))

        do i=1,n_members
           len_buf = nint(zbuf(icursor),jpin)
           icursor = icursor + 1

           allocate(tmp_zbuf(len_buf))
           tmp_zbuf(1:len_buf) = zbuf(icursor:icursor+len_buf-1)
           icursor = icursor + len_buf

           call this_bit%deserialize(tmp_zbuf)
           this%members(i)%bitname = this_bit%bitname
           this%members(i)%nbits   = this_bit%nbits

           deallocate(tmp_zbuf)

        enddo

    end subroutine deserialize_bitfield

    subroutine bitfield_final(this)
       class(bitfield), intent(inout)    :: this

       this%name = ""
       if(allocated(this%members)) deallocate(this%members)
 
    end subroutine bitfield_final

end module bitfield_mod
