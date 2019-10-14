module data_container_mod
    use dbase_kinds_mod
    use ifsobs_abort_mod

    implicit none 

    type data_container
        character(len=strlen)                   :: name       = ""
        integer(kind=jpin)                      :: ndims      = -1
        integer(kind=jpin)                      :: sizes(3)   = 0 
        logical                                 :: is_real    = .false.
        logical                                 :: is_integer = .false.
        logical                                 :: is_string  = .false.
        real(kind=jprl),allocatable             :: data_r1d(:)
        real(kind=jprl),allocatable             :: data_r2d(:,:)
        real(kind=jprl),allocatable             :: data_r3d(:,:,:)
        integer(kind=jpin),allocatable          :: data_i1d(:)
        integer(kind=jpin),allocatable          :: data_i2d(:,:)
        integer(kind=jpin),allocatable          :: data_i3d(:,:,:)
        character(len=short_strlen),allocatable :: data_s1d(:)
        character(len=short_strlen),allocatable :: data_s2d(:,:)
        character(len=short_strlen),allocatable :: data_s3d(:,:,:)

    contains
        procedure                               :: flip_dims
        procedure                               :: final
    end type data_container

contains

    subroutine flip_dims(this)
        ! Transpose the data (or more generally reverse the order of the dimensions)
        implicit none
        class(data_container),intent(inout)      :: this
        real(kind=jprl), allocatable             :: tmp_data_r2d(:,:)
        real(kind=jprl), allocatable             :: tmp_data_r3d(:,:,:)
        integer(kind=jpin), allocatable          :: tmp_data_i2d(:,:)
        integer(kind=jpin), allocatable          :: tmp_data_i3d(:,:,:)
        character(len=short_strlen), allocatable :: tmp_data_s2d(:,:)
        character(len=short_strlen), allocatable :: tmp_data_s3d(:,:,:)
        integer(kind=jpin)                       :: i
        integer(kind=jpin)                       :: j
        integer(kind=jpin)                       :: k

        select case(this%ndims)
           case (1)
              ! No transposition possible for one-dimensional data; do nothing

           case (2)
              if(this%is_real)then

                  ! Transpose the data
                  allocate(tmp_data_r2d(this%sizes(2),this%sizes(1)))
                  tmp_data_r2d = transpose(this%data_r2d)
                  deallocate(this%data_r2d)

                  this%data_r2d = tmp_data_r2d  ! automatic allocation upon copy
                  deallocate(tmp_data_r2d)

                  ! Make sure %sizes array is consistent
                  this%sizes(1) = size(this%data_r2d,dim=1)
                  this%sizes(2) = size(this%data_r2d,dim=2)

              elseif(this%is_integer)then

                  ! Transpose the data
                  allocate(tmp_data_i2d(this%sizes(2),this%sizes(1)))
                  tmp_data_i2d = transpose(this%data_i2d)
                  deallocate(this%data_i2d)

                  this%data_i2d = tmp_data_i2d  ! automatic allocation upon copy
                  deallocate(tmp_data_i2d)

                  ! Make sure %sizes array is consistent
                  this%sizes(1) = size(this%data_i2d,dim=1)
                  this%sizes(2) = size(this%data_i2d,dim=2)


              elseif(this%is_string)then

                  ! Transpose the data
                  allocate(tmp_data_s2d(this%sizes(2),this%sizes(1)))
                  tmp_data_s2d = transpose(this%data_s2d)
                  deallocate(this%data_s2d)

                  this%data_s2d = tmp_data_s2d  ! automatic allocation upon copy
                  deallocate(tmp_data_s2d)

                  ! Make sure %sizes array is consistent
                  this%sizes(1) = size(this%data_s2d,dim=1)
                  this%sizes(2) = size(this%data_s2d,dim=2)

              endif

           case (3)

              if(this%is_real)then

                  ! Reverse the order of the dimensions
                  allocate(tmp_data_r3d(this%sizes(3),this%sizes(2),this%sizes(1)))
                  do i=1,size(this%data_r3d,dim=1)
                     do j=1,size(this%data_r3d,dim=2)
                        do k=1,size(this%data_r3d,dim=3)
                           tmp_data_r3d(k,j,i) = this%data_r3d(i,j,k)
                        enddo
                     enddo
                  enddo

                  ! Copy the data back into the data container
                  deallocate(this%data_r3d)
                  this%data_r3d = tmp_data_r3d   ! automatic allocation upon copy
                  deallocate(tmp_data_r3d)

                  ! Make sure %sizes array is consistent
                  this%sizes(1) = size(this%data_r3d,dim=1)
                  this%sizes(2) = size(this%data_r3d,dim=2)
                  this%sizes(3) = size(this%data_r3d,dim=3)

              elseif(this%is_integer)then

                  ! Reverse the order of the dimensions
                  allocate(tmp_data_i3d(this%sizes(3),this%sizes(2),this%sizes(1)))
                  do i=1,size(this%data_i3d,dim=1)
                     do j=1,size(this%data_i3d,dim=2)
                        do k=1,size(this%data_i3d,dim=3)
                           tmp_data_i3d(k,j,i) = this%data_i3d(i,j,k)
                        enddo
                     enddo
                  enddo

                  ! Copy the data back into the data container
                  deallocate(this%data_i3d)
                  this%data_i3d = tmp_data_i3d   ! automatic allocation upon copy
                  deallocate(tmp_data_i3d)

                  ! Make sure %sizes array is consistent
                  this%sizes(1) = size(this%data_i3d,dim=1)
                  this%sizes(2) = size(this%data_i3d,dim=2)
                  this%sizes(3) = size(this%data_i3d,dim=3)


              elseif(this%is_string)then

                  ! Reverse the order of the dimensions
                  allocate(tmp_data_s3d(this%sizes(3),this%sizes(2),this%sizes(1)))
                  do i=1,size(this%data_s3d,dim=1)
                     do j=1,size(this%data_s3d,dim=2)
                        do k=1,size(this%data_s3d,dim=3)
                           tmp_data_s3d(k,j,i) = this%data_s3d(i,j,k)
                        enddo
                     enddo
                  enddo

                  ! Copy the data back into the data container
                  deallocate(this%data_s3d)
                  this%data_s3d = tmp_data_s3d   ! automatic allocation upon copy
                  deallocate(tmp_data_s3d)

                  ! Make sure %sizes array is consistent
                  this%sizes(1) = size(this%data_s3d,dim=1)
                  this%sizes(2) = size(this%data_s3d,dim=2)
                  this%sizes(3) = size(this%data_s3d,dim=3)

              endif

           case default
              write(0,*) "ERROR : data_container_mod % flip_dims()"
              write(0,*) "        A call was made to %flip_dims()"
              write(0,*) "        but the data_container does not yet appear to contain data"
              write(0,*) "        %name  : ",trim(this%name)
              write(0,*) "        %ndims : ",this%ndims
              write(0,*) "        %sizes : ",this%sizes
              call ifsobs_abort()
        end select

    end subroutine flip_dims

    subroutine final(this)
        implicit none
        class(data_container),intent(inout)     :: this

        this%name       = ""
        this%ndims      = -1
        this%is_real    = .false.
        this%is_integer = .false.
        this%is_string  = .false.
        if(allocated(this%data_r1d)) deallocate(this%data_r1d)
        if(allocated(this%data_r2d)) deallocate(this%data_r2d)
        if(allocated(this%data_r3d)) deallocate(this%data_r3d)
        if(allocated(this%data_i1d)) deallocate(this%data_i1d)
        if(allocated(this%data_i2d)) deallocate(this%data_i2d)
        if(allocated(this%data_i3d)) deallocate(this%data_i3d)
        if(allocated(this%data_s1d)) deallocate(this%data_s1d)
        if(allocated(this%data_s2d)) deallocate(this%data_s2d)
        if(allocated(this%data_s3d)) deallocate(this%data_s3d)

    end subroutine final
end module data_container_mod

