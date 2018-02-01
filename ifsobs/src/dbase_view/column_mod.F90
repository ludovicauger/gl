module column_mod
   use dbase_kinds_mod
   use bitfield_mod
   use ll_mod
   use utilities_mod
   use rle_compression_mod
   use ifsobs_abort_mod

   implicit none

    type column_data_container
        ! Container to store data inside column object (data can be real, integer or character and can be compressed or uncompressed)
        real(kind=jprl), allocatable        :: data_real(:)
        integer(kind=jpin), allocatable     :: data_int(:)
        type(rle_data)                      :: compressed_data
        logical                             :: is_compressed = .false.
        integer(kind=jpin)                  :: data_type     = INT_MDI
    contains
        procedure                           :: set_data_real
        procedure                           :: set_data_int
        generic                             :: set_data => set_data_real, set_data_int
        procedure                           :: get_data_real
        procedure                           :: get_data_int
        generic                             :: get_data => get_data_real, get_data_int
        procedure                           :: compress => compress_coldata
        procedure                           :: decompress => decompress_coldata
        procedure                           :: serialize => serialize_coldata
        procedure                           :: deserialize => deserialize_coldata
        procedure                           :: copy_coldata
        generic                             :: assignment(=) => copy_coldata
        procedure                           :: final => final_coldata
    end type column_data_container

    type column
        !! Encapsulates column meta-data (and optionally data as well)
        character(len=strlen)               :: name = ""              !! Column name e.g. "obsvalue@body"
        integer(kind=jpin)                  :: data_type = INT_MDI    !! Column type (as defined by types in dbase_kinds_mod.F90)
        character(len=strlen)               :: table = ""             !! Table with which this column is associated
        type(bitfield)                      :: bitfield_meta          !! Bitfield meta-data (if column is of Bitfield type)
        type(column_data_container)         :: data                   !! Data container (can be compressed or uncompressed). Not always used.
    contains
        procedure                           :: compress => compress_column
        procedure                           :: decompress => decompress_column
        procedure                           :: serialize => serialize_column
        procedure                           :: deserialize => deserialize_column
        procedure                           :: copy_meta_from
        procedure                           :: copy_column
        generic                             :: assignment(=) => copy_column
        procedure                           :: final => final_column
    end type column

contains

 ! column_data_container type-bound procedures

    subroutine set_data_real(this,realarr)
       class(column_data_container), intent(inout)   :: this
       real(kind=jprl), allocatable, intent(in)      :: realarr(:)

       if(allocated(this%data_real))then
          write(0,*) "USER ERROR : dbase_view_mod : column_data_container % set_data_real()"
          write(0,*) "             User attempted to set_data() but the data container already contains data."
          write(0,*) "             Please check your code."
          call ifsobs_abort()
       endif

       allocate(this%data_real(size(realarr,dim=1)))
       this%data_real = realarr

       this%data_type     = ODB_TYPE_DOUBLE
       this%is_compressed = .false.

    end subroutine set_data_real

    subroutine set_data_int(this,intarr)
       class(column_data_container), intent(inout)   :: this
       integer(kind=jpin), allocatable, intent(in)   :: intarr(:)

       if(allocated(this%data_int))then
          write(0,*) "USER ERROR : dbase_view_mod : column_data_container % set_data_int()"
          write(0,*) "             User attempted to set_data() but the data container already contains data."
          write(0,*) "             Please check your code."
          call ifsobs_abort()
       endif

       allocate(this%data_int(size(intarr,dim=1)))
       this%data_int = intarr

       this%data_type     = ODB_TYPE_INT
       this%is_compressed = .false.

    end subroutine set_data_int


    subroutine get_data_real(this,realarr)
       class(column_data_container), intent(inout)   :: this
       real(kind=jprl), allocatable, intent(out)     :: realarr(:)

       if(this%is_compressed)then
          write(0,*) "ERROR: dbase_view_mod : column_data_container % get_data_real()"
          write(0,*) "       Data container contains compressed data."
          write(0,*) "       Please decompress the data first."
          call ifsobs_abort()
       endif


       if(this%data_type == INT_MDI)then
          write(0,*) "ERROR: dbase_view_mod : column_data_container % get_data_real()"
          write(0,*) "       The data container has not been initialized correctly"
          write(0,*) "       this%data_type : ",this%data_type
          call ifsobs_abort()
       endif

       if(allocated(realarr)) deallocate(realarr)

       ! Copy the data out of the container into the output array
       select case(this%data_type)
          case (ODB_TYPE_DOUBLE, ODB_TYPE_REAL)

             if(.not.allocated(this%data_real))then
                write(0,*) "ERROR : dbase_view_mod : column_data_container % get_data_real()"
                write(0,*) "        Data container type : ",this%data_type
                write(0,*) "        But the %data_real(:) array has not been allocated."
                call ifsobs_abort()
             endif

             allocate(realarr(size(this%data_real,dim=1)))
             realarr = this%data_real

          case (ODB_TYPE_INT)
             ! If user has supplied a real array and this container contains integer data, then cast to real

             if(.not.allocated(this%data_int))then
                write(0,*) "ERROR : dbase_view_mod : column_data_container % get_data_real()"
                write(0,*) "        Data container type : ",this%data_type
                write(0,*) "        But the %data_int(:) array has not been allocated."
                call ifsobs_abort()
             endif

             allocate(realarr(size(this%data_int,dim=1)))
             realarr = real(this%data_int,jprl)

          case default
             write(0,*) "ERROR : dbase_view_mod - column_data_container %get_data_real()"
             write(0,*) "        Unexpected type in the data container : ",this%data_type
             call ifsobs_abort()

       end select

    end subroutine get_data_real

    subroutine get_data_int(this,intarr)
       class(column_data_container), intent(inout)   :: this
       integer(kind=jpin), allocatable, intent(out)  :: intarr(:)

       if(this%is_compressed)then
          write(0,*) "ERROR: dbase_view_mod : column_data_container % get_data_real()"
          write(0,*) "       Data container contains compressed data."
          write(0,*) "       Please decompress the data first."
          call ifsobs_abort()
       endif

       if(this%data_type == INT_MDI)then
          write(0,*) "ERROR: dbase_view_mod : column_data_container % get_data_int()"
          write(0,*) "       The data container has not been initialized correctly"
          write(0,*) "       this%data_type : ",this%data_type
          call ifsobs_abort()
       endif

       if(allocated(intarr)) deallocate(intarr)

       ! Copy the data out of the container into the output array
       select case(this%data_type)
          case (ODB_TYPE_DOUBLE, ODB_TYPE_REAL)

             if(.not.allocated(this%data_real))then
                write(0,*) "ERROR : dbase_view_mod : column_data_container % get_data_int()"
                write(0,*) "        Data container type : ",this%data_type
                write(0,*) "        But the %data_real(:) array has not been allocated."
                call ifsobs_abort()
             endif

             allocate(intarr(size(this%data_real,dim=1)))
             intarr = nint(this%data_real,jpin)

          case (ODB_TYPE_INT)
             ! If user has supplied a real array and this container contains integer data, then cast to real

             if(.not.allocated(this%data_int))then
                write(0,*) "ERROR : dbase_view_mod : column_data_container % get_data_int()"
                write(0,*) "        Data container type : ",this%data_type
                write(0,*) "        But the %data_int(:) array has not been allocated."
                call ifsobs_abort()
             endif

             allocate(intarr(size(this%data_int,dim=1)))
             intarr = this%data_int

          case default
             write(0,*) "ERROR : dbase_view_mod - column_data_container %get_data_int()"
             write(0,*) "        Unexpected type in the data container : ",this%data_type
             call ifsobs_abort()

       end select

    end subroutine get_data_int

    subroutine compress_coldata(this)
       ! Attempts to compress the data in a column using run length encoding
       ! If the run length encoding is not effective (and takes up more space than the original)
       ! then the data is left in an uncompressed state.

       class(column_data_container), intent(inout)    :: this
       integer(kind=jpin)                             :: size_compressed

       if(this%is_compressed)then
          write(0,*) "ERROR : dbase_view_mod - column_data_container % compress()"
          write(0,*) "        Attempting to compress data for a column which is already compressed."
          call ifsobs_abort()
       endif

       select case (this%data_type)
          case (ODB_TYPE_INT)

             call this%compressed_data%compress(this%data_int)

             ! If compression is effective then save it, otherwise keep the column uncompressed
             ! e.g. run length encoding can result in output much larger than the original
             size_compressed = size(this%compressed_data%repeats,dim=1)
             if((size_compressed * 2) < size(this%data_int,dim=1))then
                deallocate(this%data_int)
                this%is_compressed = .true.
             else
                call this%compressed_data%final()
             endif

          case (ODB_TYPE_DOUBLE,ODB_TYPE_REAL)

             call this%compressed_data%compress(this%data_real)

             ! If compression is effective then save it, otherwise keep the column uncompressed
             ! e.g. run length encoding can result in output much larger than the original
             size_compressed = size(this%compressed_data%repeats,dim=1)
             if(nint(size_compressed * 1.5,jpin) < size(this%data_real,dim=1))then
                deallocate(this%data_real)
                this%is_compressed = .true.
             else
                call this%compressed_data%final()
             endif

          case (INT_MDI)

             write(0,*) "ERROR : dbase_view_mod - column_data_container %compress()"
             write(0,*) "        Attempting to compress the data in a column, but the column data has not been initialized."
             call ifsobs_abort()

          case default

             write(0,*) "ERROR : dbase_view_mod - column_data_container %compress()"
             write(0,*) "        Unexpected type in the data container : ",this%data_type
             call ifsobs_abort()

       end select

    end subroutine compress_coldata

    subroutine decompress_coldata(this)
       class(column_data_container), intent(inout)   :: this

       ! Decompress can be run on data that is already uncompressed
       if(this%is_compressed)then

          select case (this%data_type)
             case (ODB_TYPE_INT)
                if(allocated(this%data_int)) deallocate(this%data_int)
                call this%compressed_data%decompress(this%data_int)
                call this%compressed_data%final()

             case (ODB_TYPE_DOUBLE,ODB_TYPE_REAL)
                if(allocated(this%data_real)) deallocate(this%data_real)
                call this%compressed_data%decompress(this%data_real)
                call this%compressed_data%final()

             case (INT_MDI)
                write(0,*) "ERROR : dbase_view_mod - column_data_container %decompress()"
                write(0,*) "        Attempting to compress the data in a column, but the column data has not been initialized."
                call ifsobs_abort()

             case default
                write(0,*) "ERROR : dbase_view_mod - column_data_container %decompress()"
                write(0,*) "        Unexpected type in the data container : ",this%data_type
                call ifsobs_abort()
          end select

          this%is_compressed = .false.

       endif

    end subroutine decompress_coldata

    function serialize_coldata(this) result(zbuf)
       class(column_data_container), intent(in)      :: this
       real(kind=jprl), allocatable                  :: zbuf(:)
       integer(kind=jpin)                            :: required_len
       real(kind=jprl), allocatable                  :: compressed_data_zbuf(:)
       real(kind=jprl), allocatable                  :: tmp_zbuf(:)

       required_len = 2 ! this%data_type + this%is_compressed

       if(this%is_compressed)then

            ! Serialize the compressed data so that you know the required len
            call this%compressed_data%serialize(compressed_data_zbuf)
            required_len = required_len + size(compressed_data_zbuf,dim=1)
            allocate(zbuf(required_len))
            zbuf(1) = real(this%data_type,jprl)
            select case (this%is_compressed)
               case (.true.)
                  zbuf(2) = 1.0_jprl
               case (.false.)
                  zbuf(2) = 0.0_jprl
            end select
            zbuf(3:3+size(compressed_data_zbuf,dim=1)-1) = compressed_data_zbuf(:)

       else

          ! Pre-calculate the required length of output buffer
          select case(this%data_type)
             case (ODB_TYPE_REAL, ODB_TYPE_DOUBLE)
                required_len = required_len + size(this%data_real,dim=1)
             case (ODB_TYPE_INT)
                call serialize_intarr_into_real(this%data_int,tmp_zbuf)
                required_len = required_len + size(tmp_zbuf)
          end select
          allocate(zbuf(required_len))
          zbuf(1) = real(this%data_type,jprl)
          select case (this%is_compressed)
             case (.true.)
                zbuf(2) = 1.0_jprl
             case (.false.)
                zbuf(2) = 0.0_jprl
          end select

          select case(this%data_type)
             case (ODB_TYPE_REAL, ODB_TYPE_DOUBLE)
                zbuf(3:3+size(this%data_real,dim=1)-1) = this%data_real(:)
             case (ODB_TYPE_INT)
                zbuf(3:3+size(tmp_zbuf)-1)  = tmp_zbuf
          end select

       endif

       if(allocated(tmp_zbuf)) deallocate(tmp_zbuf)
       if(allocated(compressed_data_zbuf)) deallocate(compressed_data_zbuf)

    end function serialize_coldata


    subroutine deserialize_coldata(this,zbuf)
       class(column_data_container), intent(inout)   :: this
       real(kind=jprl), allocatable, intent(in)      :: zbuf(:)
       integer(kind=jpin)                            :: data_len
       real(kind=jprl), allocatable                  :: tmp_zbuf(:)

       ! Make sure everything is in a clean state before beginning
       call this%final()

       ! data type
       this%data_type = nint(zbuf(1),jpin)

       ! is_compressed
       if(zbuf(2) == 1.0_jprl)then
          this%is_compressed = .true.
       else if (zbuf(2) == 0.0_jprl) then
          this%is_compressed = .false.
       else
             write(0,*) "ERROR : dbase_view_mod - column_data_container % deserialize_coldata()"
             write(0,*) "        Unexpected data in provided zbuf"
             write(0,*) "        Had expected either 1.0 or 0.0, but instead have : ",zbuf(2)
             call ifsobs_abort()
       endif

       if(this%is_compressed)then
          allocate(tmp_zbuf(size(zbuf,dim=1)-2))
          tmp_zbuf(:) = zbuf(3:)
          call this%compressed_data%deserialize(tmp_zbuf)
       else
          data_len = size(zbuf,dim=1)-2
          select case (this%data_type)
             case (ODB_TYPE_REAL, ODB_TYPE_DOUBLE)
                allocate(this%data_real(data_len))
                this%data_real(1:data_len) = zbuf(3:)
             case (ODB_TYPE_INT)
                allocate(tmp_zbuf(size(zbuf)-2))  ! TODO: avoid this copy
                tmp_zbuf = zbuf(3:) 
                call deserialize_intarr_from_real(tmp_zbuf,this%data_int)
             case default
                if(allocated(this%data_int).or.allocated(this%data_real))then
                   write(0,*) "ERROR : dbase_view_mod - column_data_container % deserialize_coldata()"
                   write(0,*) "        Unsupport column type : ",this%data_type
                   call ifsobs_abort()
                endif
          end select
       endif

       if(allocated(tmp_zbuf)) deallocate(tmp_zbuf)
   
    end subroutine deserialize_coldata

    subroutine copy_coldata(copy_to_this,this)
       class(column_data_container), intent(out)                    :: copy_to_this
       class(column_data_container), intent(in)                     :: this

       if(allocated(this%data_real))then
          allocate(copy_to_this%data_real(size(this%data_real)))
          copy_to_this%data_real = this%data_real
       endif

       if(allocated(this%data_int))then
          allocate(copy_to_this%data_int(size(this%data_int)))
          copy_to_this%data_int = this%data_int
       endif

       copy_to_this%compressed_data = this%compressed_data
       copy_to_this%is_compressed   = this%is_compressed
       copy_to_this%data_type       = this%data_type

    end subroutine copy_coldata


    subroutine final_coldata(this)
       class(column_data_container), intent(inout)   :: this

       if(allocated(this%data_real)) deallocate(this%data_real)
       if(allocated(this%data_int))  deallocate(this%data_int)

       call this%compressed_data%final()

       this%is_compressed = .false.
       this%data_type     = INT_MDI

    end subroutine final_coldata

 ! column type-bound procedures

    subroutine compress_column(this)
       !! Compress the data stored in the data container of this column object
       class(column), intent(inout)                 :: this

       call this%data%compress()
 
    end subroutine compress_column

    subroutine decompress_column(this)
       !! Decompress the data stored in the data container of this column object
       class(column), intent(inout)                 :: this

       call this%data%decompress()

    end subroutine decompress_column


    function serialize_column(this) result(zbuf)
       !! Serializes column object into a real array buffer
       !! Example:
       !!    z = mycol%serialize()
       class(column), intent(in)                     :: this
       real(kind=jprl), allocatable                  :: zbuf(:)             !! Output buffer
       real(kind=jprl), allocatable                  :: name_zbuf(:)        
       real(kind=jprl), allocatable                  :: table_zbuf(:)
       real(kind=jprl), allocatable                  :: bitfield_zbuf(:)
       real(kind=jprl), allocatable                  :: data_zbuf(:)
       integer(kind=jpin)                            :: required_len
       integer(kind=jpin)                            :: icursor
       integer(kind=jpin)                            :: len_name_zbuf
       integer(kind=jpin)                            :: len_table_zbuf
       integer(kind=jpin)                            :: len_bitfield_zbuf
       integer(kind=jpin)                            :: len_data_zbuf

       !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
       ! 1. Calculate required length of buffer
       !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
       required_len = 0

       ! Name
       name_zbuf = serialize_str_into_real(trim(this%name))
       len_name_zbuf = size(name_zbuf,dim=1)
       required_len = required_len + len_name_zbuf + 1    ! +1 to store string length

       ! data_type  
       required_len = required_len + 1

       ! Table
       table_zbuf = serialize_str_into_real(trim(this%table))
       len_table_zbuf = size(table_zbuf,dim=1)
       required_len = required_len + len_table_zbuf + 1   ! +1 to store string length

       ! bitfield
       bitfield_zbuf = this%bitfield_meta%serialize()
       len_bitfield_zbuf = size(bitfield_zbuf,dim=1)
       required_len = required_len + len_bitfield_zbuf +1 ! +1 to store length of bitfield buffer

       ! data
       data_zbuf = this%data%serialize()
       len_data_zbuf = size(data_zbuf,dim=1)
       required_len = required_len + len_data_zbuf + 1    ! +1 to store length of data buffer


       !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
       ! 2. Store data in buffer
       !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

       allocate(zbuf(required_len))
       icursor = 1

       ! %name
       zbuf(icursor) = len_name_zbuf  ! String length for %name
       icursor = icursor + 1

       zbuf(icursor:icursor+len_name_zbuf-1) = name_zbuf
       icursor = icursor + len_name_zbuf

       ! %data_type
       zbuf(icursor) = this%data_type
       icursor = icursor + 1

       ! %bitfield
       zbuf(icursor) = len_bitfield_zbuf
       icursor = icursor + 1

       zbuf(icursor:icursor+len_bitfield_zbuf-1) = bitfield_zbuf
       icursor = icursor + len_bitfield_zbuf

       ! %table
       zbuf(icursor) = len_table_zbuf
       icursor = icursor + 1

       zbuf(icursor:icursor+len_table_zbuf-1) = table_zbuf
       icursor = icursor + len_table_zbuf

       ! %data 
       zbuf(icursor) = len_data_zbuf
       icursor = icursor + 1

       zbuf(icursor:icursor+len_data_zbuf-1) = data_zbuf
       icursor = icursor + len_data_zbuf

       if(icursor /= (required_len + 1))then
          write(0,*) "ERROR: dbase_view_mod - column % serialize()"
          write(0,*) "       Something has gone wrong during the serialization."
          write(0,*) "       At end of putting data in buffer icursor : ",icursor
          write(0,*) "       But expected to be                       : ",required_len+1
          call ifsobs_abort()
       endif

       if(allocated(name_zbuf))     deallocate(name_zbuf)
       if(allocated(table_zbuf))    deallocate(table_zbuf)
       if(allocated(bitfield_zbuf)) deallocate(bitfield_zbuf)
       if(allocated(data_zbuf))     deallocate(data_zbuf)

    end function serialize_column

    subroutine deserialize_column(this,zbuf,only_header)
       !! Deserializes data from real array buffer into this column object.
       !! Example:
       !!   z = oldcol%serialize()
       !!   call mycol%deserialize(z)
       !!      ! "mycol" is now a copy olf "oldcol"
       class(column), intent(inout)             :: this
       real(kind=jprl), allocatable, intent(in) :: zbuf(:)       !! Input buffer containing serialized data
       logical, optional, intent(in)            :: only_header
       real(kind=jprl), allocatable             :: tmp_zbuf(:)
       integer(kind=jpin)                       :: icursor
       integer(kind=jpin)                       :: len_buf
       logical                                  :: llonly_header

       llonly_header = .false.
       if(present(only_header)) llonly_header = only_header
        
       icursor = 1

       ! %name
       len_buf = nint(zbuf(icursor),jpin)
       icursor = icursor + 1

       allocate(tmp_zbuf(len_buf))
       tmp_zbuf(1:len_buf) = zbuf(icursor:icursor+len_buf-1)
       icursor = icursor + len_buf
       this%name = deserialize_str_from_real(tmp_zbuf)
       if(allocated(tmp_zbuf)) deallocate(tmp_zbuf)

       ! %data_type
       this%data_type = nint(zbuf(icursor),jpin)
       icursor = icursor + 1

       ! %bitfield
       len_buf = nint(zbuf(icursor),jpin)
       icursor = icursor + 1

       allocate(tmp_zbuf(len_buf))
       tmp_zbuf(1:len_buf) = zbuf(icursor:icursor+len_buf-1)
       icursor = icursor + len_buf

       call this%bitfield_meta%deserialize(tmp_zbuf)
       deallocate(tmp_zbuf)

       ! %table
       len_buf = nint(zbuf(icursor),jpin)
       icursor = icursor + 1

       allocate(tmp_zbuf(len_buf))
       tmp_zbuf(1:len_buf) = zbuf(icursor:icursor+len_buf-1)
       icursor = icursor + len_buf
       this%table = deserialize_str_from_real(tmp_zbuf)
       if(allocated(tmp_zbuf)) deallocate(tmp_zbuf)

       ! %data
       len_buf = nint(zbuf(icursor),jpin)
       icursor = icursor + 1

       if(.not.llonly_header)then
          allocate(tmp_zbuf(len_buf))
          tmp_zbuf(1:len_buf) = zbuf(icursor:icursor+len_buf-1)
          icursor = icursor + len_buf
   
          call this%data%deserialize(tmp_zbuf)
          if(allocated(tmp_zbuf)) deallocate(tmp_zbuf)
   
          if(icursor /= (size(zbuf,dim=1)+1))then
             write(0,*) "ERROR : dbase_view_mod - column % deserialize()"
             write(0,*) "        There was a problem deserializing from zbuf into the column data structure"
             write(0,*) "        icursor            = ",icursor
             write(0,*) "        But expected to be = ",size(zbuf,dim=1)
             call ifsobs_abort()
          endif
       endif

    end subroutine deserialize_column

    subroutine copy_meta_from(this,other_col)
       !! Copy column metadata from other_col into this column
       class(column), intent(inout)        :: this
       type(column), intent(in)            :: other_col  !! Column object from which you want to copy the meta-data
       integer(kind=jpin)                  :: n_members

       this%name      = other_col%name
       this%data_type = other_col%data_type
       this%table     = other_col%table

       this%bitfield_meta%name = other_col%bitfield_meta%name

       if(allocated(this%bitfield_meta%members)) deallocate(this%bitfield_meta%members)

       if(allocated(other_col%bitfield_meta%members))then
          n_members = size(other_col%bitfield_meta%members,dim=1)
          allocate(this%bitfield_meta%members(n_members))
          this%bitfield_meta%members = other_col%bitfield_meta%members
       endif

    end subroutine copy_meta_from

    subroutine copy_column(copy_to_this,this)
       class(column), intent(out)                    :: copy_to_this
       class(column), intent(in)                     :: this

       copy_to_this%name          = this%name
       copy_to_this%data_type     = this%data_type
       copy_to_this%table         = this%table
       copy_to_this%bitfield_meta = this%bitfield_meta
       copy_to_this%data          = this%data

    end subroutine copy_column

    subroutine final_column(this)
       !! Destructor for column object
       class(column), intent(inout)     :: this

       this%name = ""
       this%data_type = INT_MDI
       this%table = ""
       call this%bitfield_meta%final()
       call this%data%final()

    end subroutine final_column

end module column_mod
