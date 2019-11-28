module hdf5_file_mod

    use iso_c_binding 
    use hdf5
    use dbase_kinds_mod
    use abstract_data_file_mod
    use data_container_mod
    use ifsobs_abort_mod

    implicit none

    type, extends(abstract_data_file) :: hdf5_file
    contains
        procedure, pass(this)           :: open     => hdf5_open
        procedure, pass(this)           :: get      => hdf5_get
        procedure, pass(this)           :: get_vars => hdf5_get_vars
        procedure, pass(this)           :: close    => hdf5_close
    end type hdf5_file

contains

    function hdf5_open(this,filename) result(rc)
        implicit none

        class(hdf5_file),   intent(inout)              :: this
        character(len=*), intent(in)                  :: filename
        integer(kind=jpin)                            :: rc
        integer(HID_T)                                :: fh_hdf5

        this%filename = trim(filename)
        call h5open_f(rc)
        fh_hdf5 = this%handle
        call h5fopen_f(this%filename, H5F_ACC_RDONLY_F, fh_hdf5, rc)

        if(rc /= 0)then
            write(0,*) 'ERROR opening hdf file : ',trim(filename)
            write(0,*) '  Return code = ',rc
            call ifsobs_abort()
        endif

    end function hdf5_open

    function hdf5_get(this,varname_in,data,scaleoff)  result(found)
        implicit none
        class(hdf5_file), intent(in)                     :: this
        character(len=*), intent(in)                    :: varname_in
        type(data_container),intent(out),target         :: data
        logical, intent(in), optional                   :: scaleoff  !! Apply scale_factor, add_offset unpacking
        logical                                         :: found
        character(len=short_strlen)                     :: varname
        character(len=short_strlen)                     :: attname
        logical                                         :: is_att
        logical                                         :: is_group_att
        integer(kind=jpin)                              :: i
        integer(kind=jpin)                              :: rc
        integer(HID_T)                                  :: fh_hdf5
        integer(HID_T)                                  :: dset_id
        integer(HID_T)                                  :: attr_id
        integer(HID_T)                                  :: dspace_id
        integer(HID_T)                                  :: datatype_id
        integer(HSIZE_T),allocatable                    :: dims(:)
        integer(HSIZE_T),allocatable                    :: maxdims(:)
        integer(kind=jpin)                              :: ndims
        integer(kind=jpin)                              :: nelements_required
        integer(kind=jpin)                              :: itype
        integer(HSIZE_T)                                :: iprecision
        integer(HSIZE_T)                                :: lenstr
        integer(kind=4)                                 :: data_i4_s
        real(kind=8)                                    :: data_r8_s
        real(kind=4)                                    :: data_r4_s
        real(kind=4), allocatable                       :: data_r4_1d(:)
        real(kind=4), allocatable                       :: data_r4_2d(:,:)
        real(kind=4), allocatable                       :: data_r4_3d(:,:,:)
        integer(kind=jpin), allocatable                 :: data_i4_1d(:)
        integer(kind=2),    allocatable                 :: data_i2_1d(:)
        integer(kind=1),    allocatable                 :: data_i1_1d(:)
        character(len=:),   allocatable                 :: str_buffer
        integer(HSIZE_T)                                :: storage
        integer(kind=jpin)                              :: icur
        logical                                         :: is_variable_str

        found = .false.
        attr_id = 0

        ! Special case for <!fname> : data is the input filename
        if(trim(varname_in) == "!fname")then
           call this%put_filename_in_data_container(data)
           found = .true.
           return
        endif

        ! Identify if requesting a variable, or an attribute associated with a variable
        call identify_attribute_from_str(trim(varname_in),varname,attname,is_att,is_group_att)

        ! Open the dataset
        fh_hdf5 = this%handle
        if(.not.is_group_att)then
           call h5dopen_f(fh_hdf5, varname, dset_id, rc)
        else
           call h5gopen_f(fh_hdf5, varname, dset_id, rc)
        endif

        if(rc /= 0)then
            found = .false.
            return
        endif
        found = .true.

        write(0,*) ' hdf5_file_mod %get : ',trim(varname_in), " from : ",trim(this%filename)

        data%name = trim(varname_in)

        ! If attribute
        if(is_att)then

            ! Open the attribute
            call h5aopen_f(dset_id, attname, attr_id, rc)
            if(rc /= 0)then
               write(0,*) "ERROR: hdf5_file_mod % get()"
               write(0,*) "       Problem loading attribute : ",trim(attname)
               write(0,*) "       From dataset              : ",trim(varname)
               write(0,*) "       As requested to get       : ",trim(varname_in)
               write(0,*) "       Return code from hdf5 library : ",rc
               call ifsobs_abort()
            endif

            ! Extract attribute type
            call h5aget_type_f(attr_id, datatype_id, rc)

            ! Extract atrribute data space
            call h5aget_space_f(attr_id, dspace_id, rc)
        else
            ! Extract dataset type
            call h5dget_type_f(dset_id, datatype_id, rc)

            ! Extract dataset data space
            call h5dget_space_f(dset_id, dspace_id, rc)
        endif

        ! Get data type
        call h5tget_class_f(datatype_id,itype,rc)
        call h5tget_precision_f(datatype_id, iprecision, rc)

        ! Determine if variable length string
        is_variable_str = .false.
        if(itype == H5T_STRING_F) call h5tis_variable_str_f(datatype_id, is_variable_str, rc)
 
        ! Get dimensions
        call h5sget_simple_extent_ndims_f(dspace_id, ndims, rc)
        allocate(dims(ndims))
        allocate(maxdims(ndims))
        call h5sget_simple_extent_dims_f(dspace_id, dims, maxdims, rc)
        data%ndims = ndims

        ! Get the data
        select case(ndims)

               ! Scalar
               case(0)
                  data%ndims = 1  ! Override the zero
                  data%sizes(1) = 1

                  ! real 4
                  if((itype == H5T_FLOAT_F).and.(iprecision == 32))then
                      data%is_real = .true.
                      allocate(data%data_r1d(1))
                      if(is_att)then
                         call h5aread_f(attr_id, datatype_id, data_r4_s, dims, rc)
                      else
                         call h5dread_f(dset_id, datatype_id, data_r4_s, dims, rc)
                      endif
                      data%data_r1d(:) = real(data_r4_s,jprl)

                  ! real 8
                  elseif((itype == H5T_FLOAT_F).and.(iprecision == 64))then
                      data%is_real = .true.
                      allocate(data%data_r1d(1))
                      if(is_att)then
                         call h5aread_f(attr_id, datatype_id, data_r8_s, dims, rc)
                      else
                         call h5dread_f(dset_id, datatype_id, data_r8_s, dims, rc)
                      endif
                      data%data_r1d(:) = data_r8_s

                  ! integer
                  elseif(itype == H5T_INTEGER_F)then
                      data%is_integer = .true.
                      allocate(data%data_i1d(1))
                      if(is_att)then
                         call h5aread_f(attr_id, datatype_id, data_i4_s, dims, rc)
                      else
                         call h5dread_f(dset_id, datatype_id, data_i4_s, dims, rc)
                      endif
                      data%data_i1d(:) = data_i4_s

                  ! string
                  elseif(itype == H5T_STRING_F)then
                      data%is_string = .true.
 
                      call h5tget_size_f(datatype_id, lenstr, rc)
                      if(lenstr > short_strlen)then
                         write(0,*) "ERROR: hdf5_file_mod % get()"
                         write(0,*) "       Strings longer than ",short_strlen," are not currently supported."
                         write(0,*) "       Please pester your ifsobs developer to include support for these within data_container_mod."
                         write(0,*) "       Dataset          : ",trim(varname_in)
                         call ifsobs_abort()
                      endif

                      allocate(character(len=lenstr) :: str_buffer)
                      allocate(data%data_s1d(1))

                      if(is_att)then
                          if(is_variable_str)then
                             write(0,*) "ERROR : hdf5_file_mod %get()"
                             write(0,*) "        Variable length string attributes not yet supported in HDF5 Fortran API."
                             write(0,*) "        Please check if F2003 HDF5 libraries have been built yet."
                             write(0,*) "        Dataset   : ",trim(varname_in)
                             call ifsobs_abort()
                          endif
                          call h5aread_f(attr_id,datatype_id, str_buffer, dims, rc)
                      else
                          call h5dread_f(dset_id,datatype_id, str_buffer, dims, rc)
                      endif
                      data%data_s1d(1)(1:lenstr) = str_buffer(1:lenstr)
                      do i=lenstr+1,short_strlen
                         data%data_s1d(1)(i:i) = " "
                      enddo
                      deallocate(str_buffer)

                  else
                      write(0,*) "ERROR : hdf5_file_mod % get()"
                      write(0,*) "        Datatype not yet support (type/precision) : ",itype,iprecision
                      write(0,*) "        Dataset                                   : ",trim(varname_in)
                      call ifsobs_abort()
                  endif

               ! One dimensional dataset
               case(1)
                  data%sizes(1) = dims(1)
                  ! real 4
                  if((itype == H5T_FLOAT_F).and.(iprecision == 32))then
                      data%is_real = .true.
                      allocate(data%data_r1d(dims(1)))
                      allocate(data_r4_1d(dims(1)))
                      if(is_att)then
                         call h5aread_f(attr_id, datatype_id, data_r4_1d, dims, rc)
                      else
                         call h5dread_f(dset_id, datatype_id, data_r4_1d, dims, rc)
                      endif
                      data%data_r1d(:) = real(data_r4_1d(:),jprl)
                      deallocate(data_r4_1d)
                  ! real 8
                  elseif((itype == H5T_FLOAT_F).and.(iprecision == 64))then
                      data%is_real = .true.
                      allocate(data%data_r1d(dims(1)))
                      data%data_r1d(:) = ODB_REAL_MDI
                      if(is_att)then
                         call h5aread_f(attr_id, datatype_id, data%data_r1d, dims, rc)
                      else
                         call h5dread_f(dset_id, datatype_id, data%data_r1d, dims, rc)
                      endif

                  ! integer 1
                  elseif((itype == H5T_INTEGER_F).and.(iprecision == 8))then
                      ! Note: until the hdf5 Fortran API supports 1 byte integers,
                      !       we have to do some manual memory transfers
                      data%is_integer = .true.
                      nelements_required = dims(1) * (real(iprecision) / real(jpin * 8))
                      allocate(data_i4_1d(nelements_required))
                      allocate(data_i1_1d(dims(1)))
                      allocate(data%data_i1d(dims(1)))
                      data%data_i1d(:) = INT_MDI
                      if(is_att)then
                         call h5aread_f(attr_id, datatype_id, data%data_i1d, dims, rc)
                      else
                         call h5dread_f(dset_id, datatype_id, data_i4_1d, dims, rc)
                         data_i1_1d(:) = transfer(data_i4_1d(:),data_i1_1d)
                         data%data_i1d = int(data_i1_1d,jpin)
                      endif
                      deallocate(data_i4_1d)
                      deallocate(data_i1_1d)

                  ! integer 2
                  elseif((itype == H5T_INTEGER_F).and.(iprecision == 16))then
                      ! Note: until the hdf5 Fortran API supports 2 byte integers,
                      !       we have to do some manual memory transfers
                      data%is_integer = .true.
                      nelements_required = dims(1) * (real(iprecision) / real(jpin * 8))
                      allocate(data_i4_1d(nelements_required))
                      allocate(data_i2_1d(dims(1)))
                      allocate(data%data_i1d(dims(1)))
                      data%data_i1d(:) = INT_MDI
                      if(is_att)then
                         call h5aread_f(attr_id, datatype_id, data%data_i1d, dims, rc)
                      else
                         call h5dread_f(dset_id, datatype_id, data_i4_1d, dims, rc)
                         data_i2_1d(:) = transfer(data_i4_1d(:),data_i2_1d)
                         data%data_i1d = int(data_i2_1d,jpin)
                      endif
                      deallocate(data_i4_1d)
                      deallocate(data_i2_1d)

                 ! integer 4
                 elseif((itype == H5T_INTEGER_F).and.(iprecision == 32))then
                      data%is_integer = .true.
                      allocate(data%data_i1d(dims(1)))
                      data%data_i1d(:) = INT_MDI
                      if(is_att)then
                         call h5aread_f(attr_id, datatype_id, data%data_i1d, dims, rc)
                      else
                         call h5dread_f(dset_id, datatype_id, data%data_i1d, dims, rc)
                      endif

                  ! string
                  elseif((itype == H5T_STRING_F))then
                      ! Note: hdf5 api for strings in fortran is difficult to use
                      !       Could not get it to work with arrays of allocatable length character strings.
                      !       The only way I could get it to work was by using a scalar string buffer of allocatable length.
                      !       Then unpack the contents of the scalar buffer into an array.

                      call h5tget_size_f(datatype_id, lenstr, rc)

                      if(lenstr > short_strlen)then
                         write(0,*) "ERROR: hdf5_file_mod % get()"
                         write(0,*) "       Strings longer than ",short_strlen," are not currently supported."
                         write(0,*) "       Dataset             : ",trim(varname_in)
                         write(0,*) "       Please pester your ifsobs developer to include support for these within data_container_mod."
                         call ifsobs_abort()
                      endif


                      if(is_att)then
                         call h5aget_storage_size_f(attr_id, storage, rc)
                      else
                         if(is_variable_str)then
                            call h5dvlen_get_max_len_f(dset_id, datatype_id, dspace_id, lenstr, rc)
                            storage = lenstr * dims(1)
                         endif
                         call h5dget_storage_size_f(dset_id, storage, rc)
                      endif
                      allocate(character(len=storage) :: str_buffer)

                      data%is_string = .true.
                      allocate(data%data_s1d(dims(1)))

                      if(is_att)then
                          call h5aread_f(attr_id,datatype_id, str_buffer, dims, rc)
                      else
                          if(is_variable_str)then
!                             allocate(lens(dims(1)))
!                             call h5dread_vl_f(dset_id,datatype_id, str_buffer, dims, lens, rc)
                             write(0,*) "ERROR : hdf5_file_mod % get()"
                             write(0,*) "        Variable length string datasets not yet supported."
                             write(0,*) "        Dataset     : ",trim(varname_in)
                             call ifsobs_abort()
                          else
                             call h5dread_f(dset_id,datatype_id, str_buffer, dims, rc)
                          endif
                      endif
                      icur = 1
                      do i=1,dims(1)
                          data%data_s1d(i) = str_buffer(icur:icur+lenstr-1)
                          icur = icur + lenstr
                      enddo
                      deallocate(str_buffer)
                  else
                      write(0,*) "ERROR : hdf5_file_mod % get()"
                      write(0,*) "        Datatype not yet support (type/precision) : ",itype,iprecision
                      write(0,*) "        Dataset                                   : ",trim(varname_in)
                      call ifsobs_abort()
                  endif

               ! Two dimensional dataset
               case(2)
                  data%sizes(1:2) = dims(1:2)

                  ! real 4
                  if((itype == H5T_FLOAT_F).and.(iprecision == 32))then
                      data%is_real = .true.
                      allocate(data%data_r2d(dims(1),dims(2)))
                      allocate(data_r4_2d(dims(1),dims(2)))
                      call h5dread_f(dset_id, datatype_id, data_r4_2d, dims, rc)
                      data%data_r2d(:,:) = real(data_r4_2d(:,:),jprl)
                      deallocate(data_r4_2d)
                  ! real 8
                  elseif((itype == H5T_FLOAT_F).and.(iprecision == 64))then
                      data%is_real = .true.
                      allocate(data%data_r2d(dims(1),dims(2)))
                      data%data_r2d(:,:) = ODB_REAL_MDI
                      call h5dread_f(dset_id, datatype_id, data%data_r2d, dims, rc)
                  ! integer 4
                  elseif((itype == H5T_INTEGER_F).and.(iprecision == 32))then
                      data%is_integer = .true.
                      allocate(data%data_i2d(dims(1),dims(2)))
                      data%data_i2d(:,:) = INT_MDI
                      call h5dread_f(dset_id, datatype_id, data%data_i2d, dims, rc)
                  else
                      write(0,*) "ERROR : hdf5_file_mod % get()"
                      write(0,*) "        Datatype not yet support (type/precision) : ",itype,iprecision
                      write(0,*) "        Dataset                                   : ",trim(varname_in)
                      call ifsobs_abort()
                  endif

               ! Three dimensional dataset
               case(3)
                  data%sizes(1:3) = dims(1:3)
                  ! real 4
                  if((itype == H5T_FLOAT_F).and.(iprecision == 32))then
                      data%is_real = .true.
                      allocate(data%data_r3d(dims(1),dims(2),dims(3)))
                      allocate(data_r4_3d(dims(1),dims(2),dims(3)))
                      call h5dread_f(dset_id, datatype_id, data_r4_3d, dims, rc)
                      data%data_r3d(:,:,:) = real(data_r4_3d(:,:,:),jprl)
                      deallocate(data_r4_3d)
                  ! real 8
                  elseif((itype == H5T_FLOAT_F).and.(iprecision == 64))then
                      data%is_real = .true.
                      allocate(data%data_r3d(dims(1),dims(2),dims(3)))
                      data%data_r3d(:,:,:) = ODB_REAL_MDI
                      call h5dread_f(dset_id, datatype_id, data%data_r3d, dims, rc)
                  ! integer 4
                  elseif((itype == H5T_INTEGER_F).and.(iprecision == 32))then
                      data%is_integer = .true.
                      allocate(data%data_i3d(dims(1),dims(2),dims(3)))
                      data%data_i3d(:,:,:) = INT_MDI
                      call h5dread_f(dset_id, datatype_id, data%data_i3d, dims, rc)
                  else
                      write(0,*) "ERROR : hdf5_file_mod % get()"
                      write(0,*) "        Datatype not yet support (type/precision) : ",itype,iprecision
                      write(0,*) "        Dataset                                   : ",trim(varname_in)
                      call ifsobs_abort()
                  endif
              case default
                  write(0,*) "ERROR : hdf5_file_mod % get()"
                  write(0,*) "        n-dimensions not supported yet : ",ndims
                  write(0,*) "        Dataset                        : ",trim(varname_in)
                  call ifsobs_abort()
        end select 

        if(all(data%sizes == 0))then
            write(0,*) " ERROR: hdf5_file_mod % get"
            write(0,*) "       Something has gone wrong extracting data from hdf variable ",trim(varname)
            write(0,*) "         ndims      = ",data%ndims
            write(0,*) "         dimensions = ",data%sizes
            call ifsobs_abort()
        endif

        ! Tidy up
        if(allocated(dims))      deallocate(dims)
        if(allocated(maxdims))   deallocate(maxdims)
        
        call h5tclose_f(datatype_id,rc)
        if(attr_id /= 0)  call h5aclose_f(attr_id,rc)

        if(.not.is_group_att)then
           call h5dclose_f(dset_id,rc)
        else
           call h5gclose_f(dset_id,rc)
        endif

        ! Transpose the data arrays (row major -> column major)
        call data%flip_dims()

    end function hdf5_get

    function hdf5_get_vars(this,varnames_in,data_arr,scaleoff) result(found)
        implicit none
        class(hdf5_file), intent(in)                            :: this
        character(len=*), allocatable, intent(in)              :: varnames_in(:)
        type(data_container),intent(out), allocatable, target  :: data_arr(:)
        logical, intent(in), optional                          :: scaleoff  !! Apply scale_factor, add_offset unpacking
        logical, allocatable                                   :: found(:)
        integer(kind=jpin)                                     :: nvars
        integer(kind=jpin)                                     :: ivar
        
        nvars = size(varnames_in,dim=1)
        allocate(data_arr(nvars))
        allocate(found(nvars))

        found(:) = .false.

        do ivar=1,nvars
           found(ivar) = this%get(varnames_in(ivar),data_arr(ivar))
        enddo

    end function hdf5_get_vars

    subroutine identify_attribute_from_str(user_varname,varname,attname,contains_att,group_att)
        implicit none
        character(len=*), intent(in)                    :: user_varname
        character(len=short_strlen), intent(out)        :: varname
        character(len=short_strlen), intent(out)        :: attname
        logical, intent(out)                            :: contains_att
        logical, intent(out)                            :: group_att
        integer(kind=jpin)                              :: i
        integer(kind=jpin)                              :: len_str

        varname = ""
        attname = ""
        contains_att = .false.
        group_att    = .false.

        ! Syntax to request an attribute using hdf5_file_mod%get is %get(<varname>:<attname>)
        i = index(user_varname,":")
        if(i == 0)then
            varname = trim(user_varname)        ! No attribute requested
        else
            varname = user_varname(1:i-1)
            attname = user_varname(i+1:)
            contains_att = .true.
            len_str = len_trim(varname)
            if(varname(len_str:len_str) == "/") group_att = .true.   ! Attribute tied to a group rather than a dataset
        endif

    end subroutine identify_attribute_from_str

    function hdf5_close(this) result(rc)
        implicit none
        class(hdf5_file), intent(inout)                  :: this
        integer(kind=jpin)                              :: rc
        integer(HID_T)                                  :: fh_hdf5

        fh_hdf5 = this%handle
        call h5fclose_f(fh_hdf5,rc)

    end function hdf5_close

end module hdf5_file_mod
