module rle_compression_mod
   ! Run-length encoding compression

   use dbase_kinds_mod
   use ll_mod
   use ifsobs_abort_mod

   implicit none

   type rle_data
      integer(kind=jpin)               :: n_uncompressed = 0_jpin
      integer(kind=jpin)               :: data_type      = INT_MDI
      real(kind=jprl), allocatable     :: vals_real(:)
      integer(kind=jpin), allocatable  :: vals_int(:)
      integer(kind=jpin), allocatable  :: repeats(:)
   contains
      procedure          :: compress_real
      procedure          :: decompress_real
      procedure          :: compress_int
      procedure          :: decompress_int
      generic            :: compress => compress_real, compress_int
      generic            :: decompress => decompress_real, decompress_int
      procedure          :: serialize => serialize_rle
      procedure          :: deserialize => deserialize_rle
      procedure          :: copy_rle
      generic            :: assignment(=) => copy_rle
      procedure          :: final => final_rle
   end type rle_data

contains

   subroutine compress_real(this,realarr)

      ! Compresses the provided array using run length encoding
      class(rle_data), intent(inout)               :: this         ! the structure that will contain the compressed data
      real(kind=jprl), allocatable, intent(in)     :: realarr(:)   ! input array that you want to compress
      real(kind=jprl), allocatable                 :: diffs(:)
      integer(kind=jpin), allocatable              :: indices(:)
      integer(kind=jpin), allocatable              :: idx_vals(:)
      integer(kind=jpin)                           :: i
      integer(kind=jpin)                           :: ilast
      real(kind=jprl), allocatable                 :: tmparr(:)

      this%n_uncompressed = size(realarr,dim=1)
      this%data_type = ODB_TYPE_DOUBLE

      ! Calculate differences to allow repeated elements to be identified
      diffs = realarr-eoshift(realarr,-1)
      diffs(1) = 1._jprl ! Force first value to always be stored (even if zero)
 
      ! Extract unique values from the input array
      tmparr = pack(realarr,(diffs /= 0.0_jprl))   ! Use tmparr to avoid valgrind warnings on use of uninitialized data
      allocate(this%vals_real(size(tmparr)))
      this%vals_real = tmparr
      deallocate(tmparr)

      ! Calcualte how many times each value is repeated
      allocate(indices(this%n_uncompressed))
      do i=1,this%n_uncompressed
         indices(i) = i
      enddo
      idx_vals = pack(indices,diffs /= 0.0_jprl)
      this%repeats = eoshift(idx_vals,1) - idx_vals

      ! Deal with last element explicitly
      ilast = size(this%repeats,dim=1)
      this%repeats(ilast) = this%n_uncompressed - idx_vals(ilast) + 1

      ! Consistency check
      if(sum(this%repeats) /= this%n_uncompressed)then
          write(0,*) "ERROR : rle_compression_mod % compress"
          write(0,*) "        Something has gone wrong with the compression algorithm."
          write(0,*) "        sum(repeats)       = ",sum(this%repeats)
          write(0,*) "        But expected to be = ",this%n_uncompressed
          call ifsobs_abort()
      endif

      deallocate(indices)
      deallocate(idx_vals)
      deallocate(diffs)

   end subroutine compress_real

   subroutine compress_int(this,intarr)

      ! Compresses the provided array using run length encoding
      class(rle_data), intent(inout)               :: this         ! the structure that will contain the compressed data
      integer(kind=jpin), allocatable, intent(in)  :: intarr(:)    ! input array that you want to compress
      integer(kind=jpin), allocatable              :: diffs(:)
      integer(kind=jpin), allocatable              :: indices(:)
      integer(kind=jpin), allocatable              :: idx_vals(:)
      integer(kind=jpin)                           :: i
      integer(kind=jpin)                           :: ilast
      integer(kind=jpin), allocatable              :: tmparr(:)

      this%n_uncompressed = size(intarr,dim=1)
      this%data_type = ODB_TYPE_INT

      ! Calculate differences to allow repeated elements to be identified
      diffs = intarr-eoshift(intarr,-1)
      diffs(1) = 1_jpin ! Force first value to always be stored (even if zero)

      ! Extract unique values from the input array
      tmparr = pack(intarr,(diffs /= 0_jpin))   ! Use tmparr to avoid valgrind warnings on use of uninitialized data
                                                ! Probably safe to do this%vals_int = pack(intarr.....)
      allocate(this%vals_int(size(tmparr)))
      this%vals_int = tmparr
      deallocate(tmparr)

      ! Calcualte how many times each value is repeated
      allocate(indices(this%n_uncompressed))
      do i=1,this%n_uncompressed
         indices(i) = i
      enddo
      idx_vals = pack(indices,diffs /= 0_jpin)
      this%repeats = eoshift(idx_vals,1) - idx_vals

      ! Deal with last element explicitly
      ilast = size(this%repeats,dim=1)
      this%repeats(ilast) = this%n_uncompressed - idx_vals(ilast) + 1

      ! Consistency check
      if(sum(this%repeats) /= this%n_uncompressed)then
          write(0,*) "ERROR : rle_compression_mod % compress"
          write(0,*) "        Something has gone wrong with the compression algorithm."
          write(0,*) "        sum(repeats)       = ",sum(this%repeats)
          write(0,*) "        But expected to be = ",this%n_uncompressed
          call ifsobs_abort()
      endif

      deallocate(indices)
      deallocate(idx_vals)
      deallocate(diffs)

   end subroutine compress_int


   subroutine decompress_real(this, realarr)

      ! Decompresses the compressed data within this data structure and returns a real array of data
      class(rle_data), intent(in)                  :: this         ! the structure that contains the compressed data
      real(kind=jprl), allocatable, intent(out)    :: realarr(:)   ! output array of uncompressed data
      integer(kind=jpin)                           :: i
      integer(kind=jpin)                           :: j
      integer(kind=jpin)                           :: k

      if(this%data_type /= ODB_TYPE_DOUBLE)then
         write(0,*) "ERROR : rle_compression_mod % decompress_real()"
         write(0,*) "        %decompress() was passed a real array to expand the data into,"
         write(0,*) "        but this rle_data contains data of another type : ",this%data_type
         call ifsobs_abort()
      endif
      allocate(realarr(this%n_uncompressed))

      k=1
      do i=1,size(this%vals_real)
         do j=1,this%repeats(i)
            realarr(k) = this%vals_real(i)
            k = k + 1
         enddo
      enddo

   end subroutine decompress_real


   subroutine decompress_int(this, intarr)

      ! Decompresses the compressed data within this data structure and returns an integer array of data
      class(rle_data), intent(in)                  :: this         ! the structure that contains the compressed data
      integer(kind=jpin), allocatable, intent(out) :: intarr(:)    ! output array of uncompressed data
      integer(kind=jpin)                           :: i
      integer(kind=jpin)                           :: j
      integer(kind=jpin)                           :: k

      if(this%data_type /= ODB_TYPE_INT)then
         write(0,*) "ERROR : rle_compression_mod % decompress_int()"
         write(0,*) "        %decompress() was passed an integer array to expand the data into,"
         write(0,*) "        but this rle_data contains data of another type : ",this%data_type
         call ifsobs_abort()
      endif
      allocate(intarr(this%n_uncompressed))

      k=1
      do i=1,size(this%vals_int)
         do j=1,this%repeats(i)
            intarr(k) = this%vals_int(i)
            k = k + 1
         enddo
      enddo

   end subroutine decompress_int


   subroutine serialize_rle(this,zbuf)
      class(rle_data), intent(in)                     :: this
      real(kind=jprl), allocatable, intent(out)       :: zbuf(:)
      integer(kind=jpin)                              :: required_len
      integer(kind=jpin)                              :: i
      integer(kind=jpin)                              :: i_node
      integer(kind=jpin)                              :: n
      integer(kind=jpin)                              :: n_compressed
      real(kind=jprl)                                 :: val

      n_compressed = size(this%repeats,dim=1)
      required_len = ( n_compressed * 2 ) + 2

      allocate(zbuf(required_len))
      zbuf(:) = ODB_REAL_MDI
 
      zbuf(1) = real(n_compressed,jprl)
      zbuf(2) = real(this%data_type,jprl)

      i=3

      do i_node=1,n_compressed
            n = this%repeats(i_node)

            select case(this%data_type)
               case(ODB_TYPE_DOUBLE, ODB_TYPE_REAL)
                  val = this%vals_real(i_node)
               case(ODB_TYPE_INT)
                  val = real(this%vals_int(i_node),jprl)
               case default
                  write(0,*) "ERROR : rle_compression_mod % serialize_rle()"
                  write(0,*) "        Unsupported data type stored within this rle_data."
                  write(0,*) "        Unable to serialize this data."
                  call ifsobs_abort()
            end select

         zbuf(i) = val
         zbuf(i+1) = n
         i = i + 2

     enddo
 
     if(i /= (required_len + 1))then
         write(0,*) "ERROR : rle_compression_mod % serialize()"
         write(0,*) "        Something unexpected has happened;"
         write(0,*) "        i = ",i
         write(0,*) "        required_len = ",required_len
         call ifsobs_abort()
     endif

   end subroutine serialize_rle

   subroutine deserialize_rle(this,zbuf)
      class(rle_data), intent(inout)                  :: this
      real(kind=jprl), allocatable, intent(in)        :: zbuf(:)
      integer(kind=jpin)                              :: n
      integer(kind=jpin)                              :: i
      integer(kind=jpin)                              :: i_node

      this%n_uncompressed = 0
       
      n = zbuf(1)
      this%data_type = int(zbuf(2),jpin)

      ! Allocate storage arrays as required
      allocate(this%repeats(n))
      select case (this%data_type)
         case (ODB_TYPE_REAL,ODB_TYPE_DOUBLE)
            allocate(this%vals_real(n))
         case (ODB_TYPE_INT)
            allocate(this%vals_int(n))
         case default
            write(0,*) "ERROR : rle_compression_mod % deserialize_rle()"
            write(0,*) "        Unsupported data type stored in this%data_type : ",this%data_type
            write(0,*) "        Unable to deserialize this data."
            call ifsobs_abort()
      end select

      i = 3
      do i_node=1,n
         if((i > size(zbuf)).or.(i+1 > size(zbuf)))then
            write(0,*) "ERROR: rle_compression_mod % deserialilze()"
            write(0,*) "       Something has gone wrong;"
            write(0,*) "       was about to try to read outside array bounds."
            write(0,*) "       size(zbuf) : ",size(zbuf)
            write(0,*) "       i,i+1      : ",i,i+1
            call ifsobs_abort()
         endif
         
         select case (this%data_type)
            case (ODB_TYPE_REAL,ODB_TYPE_DOUBLE)
               this%vals_real(i_node) = zbuf(i)
            case (ODB_TYPE_INT)
               this%vals_int(i_node)  = nint(zbuf(i),jpin)
         end select

         this%repeats(i_node) = zbuf(i+1)
         this%n_uncompressed = this%n_uncompressed + this%repeats(i_node)

         i = i + 2
      enddo

   end subroutine deserialize_rle

   subroutine copy_rle(copy_to_this,this)
      class(rle_data), intent(out)                    :: copy_to_this
      class(rle_data), intent(in)                     :: this

      if(allocated(this%repeats))then
         allocate(copy_to_this%repeats(size(this%repeats)))
         copy_to_this%repeats        = this%repeats
      endif

      if(allocated(this%vals_int))then
         allocate(copy_to_this%vals_int(size(this%vals_int)))
         copy_to_this%vals_int       = this%vals_int
      endif

      if(allocated(this%vals_real))then
         allocate(copy_to_this%vals_real(size(this%vals_real)))
         copy_to_this%vals_real      = this%vals_real
      endif

      copy_to_this%data_type      = this%data_type
      copy_to_this%n_uncompressed = this%n_uncompressed

   end subroutine copy_rle


   subroutine final_rle(this)
      class(rle_data), intent(inout)                  :: this

      this%n_uncompressed = 0_jpin
      this%data_type      = INT_MDI

      if(allocated(this%repeats))   deallocate(this%repeats)
      if(allocated(this%vals_real)) deallocate(this%vals_real)
      if(allocated(this%vals_int))  deallocate(this%vals_int)


   end subroutine final_rle

end module rle_compression_mod
