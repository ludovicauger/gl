module hdf_dbase_mod

    use iso_c_binding
    use dbase_kinds_mod
    use dbase_mod       ! Abstract class definition
    use dbase_view_mod
    use hdf5
    use yomhook   ,only : lhook, dr_hook

    implicit none
    private

    type, extends(dbase)    ::  hdf_dbase
    contains
        procedure, pass(this)              :: open   => hdf_open
        procedure, pass(this)              :: close  => hdf_close
        procedure, pass(this)              :: export => hdf_export
        procedure, pass(this)              :: import => hdf_import
        procedure, pass(this)              :: select => hdf_select
        procedure, pass(this)              :: put    => hdf_put
        procedure, pass(this)              :: destroy => hdf_destroy
    end type hdf_dbase

    public  :: hdf_dbase

contains
    function hdf_open(this,filename,rw,npools) result(rc)
        implicit none
        class(hdf_dbase), intent(inout)             :: this
        character(len=*), intent(in)                :: filename
        character(len=*), intent(in)                :: rw
        integer(kind=jpin), intent(in), optional    :: npools
        integer(kind=jpin)                          :: rc

        this%filename = trim(filename)

        call this%setup_pe_info()
        call this%setup_partition_info(npools)

        if(this%handle /= ODB_INT_MDI)then
            write(0,*) 'Error in hdf_dbase_mod : %open - User error: requesting to open an hdf file, when another file has already been associated with this hdf_dbase object.'
            write(0,*) '  File already open:  ',trim(this%filename)
            write(0,*) '  File requested to be opened : ',trim(filename)
            call ifsobs_abort()
        endif

        select case(rw(1:1))
            case("r","R")
                this%readonly = .true.
            case("w","W","n","N")
                this%readonly = .false.
        end select

        this%inuse = .true.
        call this%calc_local_poolids()

        ! Initialize the hdf5 fortran interface
        call h5open_f(rc)

    end function hdf_open

    function hdf_close(this, save) result(rc)
        implicit none
        class(hdf_dbase), intent(inout)  :: this
        logical, intent(in), optional      :: save
        integer(kind=jpin)                 :: rc

        this%filename = ""
        this%handle   = ODB_INT_MDI 

        this%inuse    = .false.
        rc = 0      ! TODO provide a meaningful return code

    end function hdf_close



    function hdf_import(this,view,poolno) result(rc)
        implicit none
        
        class(hdf_dbase), intent(inout)         :: this
        class(abstract_dbase_view), intent(in)  :: view
        integer(kind=jpin), intent(in),optional :: poolno
        integer(kind=jpin)                      :: rc
        integer(kind=jpin)                      :: ipartition
        integer(kind=HID_T)                     :: itype, strtype
        integer(kind=jpin)                      :: i,j
        character(len=strlen)                   :: actual_filename
        character(len=1)                        :: delimiter
        character(len=jprl), allocatable        :: data_str(:)
        integer(kind=jpin)                      :: strlen_dimid
        real(kind=jprl)                         :: zhook_handle
        character(len=strlen), allocatable      :: coltype_str(:)
        integer(kind=jpin)                      :: nmembers
        integer(HID_T)                          :: file_handle, dataspace_handle
        integer(HID_T)                          :: scalarspace_handle
        integer(HID_T)                          :: dset_properties_handle, dataset_handle, attr_handle
        integer(HSIZE_T), dimension(1:1)        :: dims, scalar_space, chunk_sizes
        integer(kind=jpin), parameter           :: MAX_ROWS_IN_CHUNK = 10000

        if (lhook) call dr_hook('hdf_dbase: import',0,zhook_handle)
        
        delimiter = " "

        if(.not.this%inuse)then
            write(0,*) 'ERROR : hdf_dbase_mod  %import : User error attempting to %import a view to an hdf file which has not yet been opened.'
            write(0,*) '        Please check your code and make sure %open is called before %import.'
            call ifsobs_abort()
        endif

        if(this%readonly)then
            write(0,*) 'hdf_dbase_mod %import. User error : Requesting to write data to hdf file (',trim(this%filename),')that was opened in READONLY mode - please check your code.'
            call ifsobs_abort()
        endif

        ipartition = 1
        if(present(poolno)) ipartition = poolno
        actual_filename = this%partition_info%filenames(ipartition)

        ! Open the file
        call h5fcreate_f(actual_filename, H5F_ACC_TRUNC_F, file_handle, rc)

        if(rc /= 0)then
            write(0,*) 'hdf_dase_mod: open - Error opening hdf file : ',trim(this%filename), ' return code: ',rc
            call ifsobs_abort()
        endif

        allocate(coltype_str(view%ncols))
        allocate(data_str(view%nrows))
        
        strlen_dimid = INT_MDI

        ! Define dataspace i.e. dimensions of the datasets
        dims(1) = view%nrows
        call h5screate_simple_f(1, dims, dataspace_handle, rc)
        scalar_space(1) = 1
        call h5screate_simple_f(1, scalar_space, scalarspace_handle, rc)

        ! Create the hdf dimensions (one per column)
        do i=1,view%ncols

            select case (view%columns(i)%data_type)
                case(ODB_TYPE_INT)
                    itype = H5T_NATIVE_INTEGER
                    coltype_str(i) = "integer"
                case(ODB_TYPE_REAL)
                    itype = H5T_NATIVE_REAL            ! TODO: allow precision to be specified by user
                    coltype_str(i) = "real"
                case(ODB_TYPE_DOUBLE)
                    itype = H5T_NATIVE_DOUBLE            ! TODO: allow precision to be specified by user
                    coltype_str(i) = "double"
                case(ODB_TYPE_YYYYMMDD)
                    itype = H5T_NATIVE_INTEGER
                    coltype_str(i) = "yyyymmdd"
                case(ODB_TYPE_HHMMSS)
                    itype = H5T_NATIVE_INTEGER
                    coltype_str(i) = "hhmmss"
                case(ODB_TYPE_STR)
                    ! Set up fixed length string type (len=jprl)
                    call h5tcopy_f(H5T_NATIVE_CHARACTER, itype, rc)
                    call h5tset_size_f(itype, int(jprl,8), rc)
                    coltype_str(i) = "string"
                case(ODB_TYPE_LINKLEN)
                    itype = H5T_NATIVE_INTEGER
                    coltype_str(i) = "linklen"
                case(ODB_TYPE_LINKOFF)
                    itype = H5T_NATIVE_INTEGER
                    coltype_str(i) = "linkoff"
                case(ODB_TYPE_BITFIELD)
                    itype = H5T_NATIVE_INTEGER
                    coltype_str(i) = "bitfield"
                case default
                    itype = H5T_NATIVE_DOUBLE
                    coltype_str(i) = "real"
            end select

            ! Define the properties on the dataset
            call h5pcreate_f(H5P_DATASET_CREATE_F, dset_properties_handle, rc)

            ! Define compression settings
            chunk_sizes(1) = min(MAX_ROWS_IN_CHUNK,view%nrows)
            call h5pset_chunk_f(dset_properties_handle, 1, chunk_sizes, rc)           ! "chunk" size for compression
            call h5pset_deflate_f(dset_properties_handle, 6, rc)                      ! "deflate" compression level 6

            ! Add _FillValue attribute
            call h5pset_alloc_time_f(dset_properties_handle, H5D_ALLOC_TIME_EARLY_F, rc)    ! Early alloc time; ensures fill value always picked up
            select case (view%columns(i)%data_type)
                case(ODB_TYPE_INT)
                    call h5pset_fill_value_f(dset_properties_handle, itype, INT_MDI, rc)
                case(ODB_TYPE_REAL)
                    call h5pset_fill_value_f(dset_properties_handle, itype, ODB_REAL_MDI, rc)
                case(ODB_TYPE_DOUBLE)
                    call h5pset_fill_value_f(dset_properties_handle, itype, ODB_REAL_MDI, rc)
                case(ODB_TYPE_YYYYMMDD)
                    call h5pset_fill_value_f(dset_properties_handle, itype, INT_MDI, rc)
                case(ODB_TYPE_HHMMSS)
                    call h5pset_fill_value_f(dset_properties_handle, itype, INT_MDI, rc)
                case(ODB_TYPE_STR)
                    call h5pset_fill_value_f(dset_properties_handle, itype, "", rc) ! TODO: provide consistent fill value for string columns
                case(ODB_TYPE_LINKLEN)
                    call h5pset_fill_value_f(dset_properties_handle, itype, INT_MDI, rc)
                case(ODB_TYPE_LINKOFF)
                    call h5pset_fill_value_f(dset_properties_handle, itype, INT_MDI, rc)
                case(ODB_TYPE_BITFIELD)
                    call h5pset_fill_value_f(dset_properties_handle, itype, BIT_MDI, rc)
                case default
                    call h5pset_fill_value_f(dset_properties_handle, itype, ODB_REAL_MDI, rc)
            end select

            ! Create the dataset
            call h5dcreate_f(file_handle, trim(view%columns(i)%name), itype, dataspace_handle, dataset_handle, rc, dset_properties_handle)
 
            ! Add "type" attribute to dataset
            !    First setup a string of the required length
            call h5tcopy_f(H5T_NATIVE_CHARACTER, strtype, rc)
            call h5tset_size_f(strtype, int(len_trim(coltype_str(i)),8), rc)
            !    Create the attribute
            call h5acreate_f(dataset_handle, "type", strtype, scalarspace_handle, attr_handle, rc)
            scalar_space(1) = len_trim(coltype_str(i))
            call h5awrite_f(attr_handle, strtype, coltype_str(i), scalar_space, rc)
            call h5aclose_f(attr_handle, rc)

            ! Add "order" attribute ; used to ensure that when %export reads the hdf file, the column order is preserved
            call h5acreate_f(dataset_handle, "order", H5T_NATIVE_INTEGER, scalarspace_handle, attr_handle, rc)
            call h5awrite_f(attr_handle, H5T_NATIVE_INTEGER, i, scalar_space, rc)
            call h5aclose_f(attr_handle, rc)

            ! bitfield info: store as attribute
            if(view%columns(i)%data_type == ODB_TYPE_BITFIELD)then

                nmembers = size(view%columns(i)%bitfield_meta%members)

                ! Loop through bit-members
                do j=1,nmembers
                    ! Add attribute for each bit member ! TODO: consider putting inside a GROUP
                    scalar_space(1) = 1
                    call h5acreate_f(dataset_handle, "bitfield-"//trim(view%columns(i)%bitfield_meta%members(j)%bitname), H5T_NATIVE_INTEGER, scalarspace_handle, attr_handle, rc)
                    call h5awrite_f(attr_handle, H5T_NATIVE_INTEGER, view%columns(i)%bitfield_meta%members(j)%nbits, scalar_space, rc)
                    call h5aclose_f(attr_handle, rc)
                enddo
            endif

            ! Write the data
            select case(view%columns(i)%data_type)
                case(ODB_TYPE_STR)
                    data_str(:) = transfer(view%data(:,i),data_str(:))
                    call h5dwrite_f(dataset_handle, itype, data_str(:), dims,rc)
                case(ODB_TYPE_INT , ODB_TYPE_YYYYMMDD , ODB_TYPE_HHMMSS , ODB_TYPE_LINKLEN , ODB_TYPE_LINKOFF , ODB_TYPE_BITFIELD)
                    call h5dwrite_f(dataset_handle, itype, nint(view%data(:,i)), dims, rc, file_space_id=dataspace_handle)
                case(ODB_TYPE_REAL)
                    call h5dwrite_f(dataset_handle, itype, view%data(:,i), dims, rc)
                case(ODB_TYPE_DOUBLE)
                    call h5dwrite_f(dataset_handle, itype, view%data(:,i), dims, rc)
                case default
                    call h5dwrite_f(dataset_handle, itype, view%data(:,i), dims, rc)
            end select

            if(rc /= 0)then
                write(0,*) ' ERROR: hdf_dbase_mod  - problem writing data to hdf file.'
                write(0,*) '        filename : ',trim(actual_filename)
                write(0,*) '        return code from h5dwrite_f() = ',rc
                call ifsobs_abort()
            endif

            ! Close this dataset
            call h5pclose_f(dset_properties_handle, rc)
            call h5dclose_f(dataset_handle, rc)

        enddo


        if(rc /= 0)then
            write(0,*) ' ERROR: hdf_dbase_mod  - problem writing variables to hdf file.'
            write(0,*) '        filename : ',trim(actual_filename)
            write(0,*) '        return code from h5dcreate_f() = ',rc
            call ifsobs_abort()
        endif

        deallocate(coltype_str)
        deallocate(data_str)

        ! Close the file
        call h5sclose_f(dataspace_handle, rc)
        call h5sclose_f(scalarspace_handle, rc)
        call h5fclose_f(file_handle, rc)

        if(rc /= 0)then
            write(0,*) ' ERROR: hdf_dbase_mod  - problem finalizing hdf file.'
            write(0,*) '        filename : ',trim(actual_filename)
            write(0,*) '        return code from h5fclose_f() = ',rc
            call ifsobs_abort()
        endif

        rc = view%nrows

        if (lhook) call dr_hook('hdf_dbase: import',1,zhook_handle)

    end function hdf_import

    function hdf_select(this,viewname,view,poolno,params_ll) result(rc)
        implicit none
        class(hdf_dbase),intent(inout)                :: this
        character(len=*), intent(in)                  :: viewname
        class(abstract_dbase_view), intent(out)       :: view
        integer(kind=jpin), intent(in), OPTIONAL      :: poolno
        class(ll),intent(in),OPTIONAL                 :: params_ll ! linked list of key value pairs for parameterised variables
        integer(kind=jpin)                            :: rc

        write(0,*) 'NOT IMPLEMENTED : hdf_select'

        rc = 1

    end function hdf_select

    function hdf_put(this,view,poolno) result(rc)
        class(hdf_dbase),intent(inout)                :: this
        class(abstract_dbase_view),intent(inout)      :: view
        integer(kind=jpin), intent(in),OPTIONAL       :: poolno
        integer(kind=jpin)                            :: rc
        
        write(0,*) 'NOT IMPLEMENTED : hdf_dbase%put'
        rc = 1

    end function hdf_put



    function hdf_export(this,view,poolno,root) result(rc)
        implicit none

        class(hdf_dbase), intent(inout)             :: this
        class(abstract_dbase_view), intent(inout)   :: view
        integer(kind=jpin), intent(in),optional     :: poolno
        character(len=*),intent(in),optional        :: root    ! dummy
        integer(kind=jpin)                          :: rc
        integer(kind=jpin)                          :: ipartition
        integer(kind=jpin)                          :: i, j, jbit
        character(len=strlen)                       :: actual_filename
        integer(kind=jpin)                          :: attval
        integer(kind=jpin)                          :: nmembers
        integer(HID_T)                              :: file_handle, dataset_handle, datatype_id, dataspace_id
        integer(HID_T)                              :: attr_id, type_id
        integer(HSIZE_T)                            :: len_str, nbits
        character(len=strlen)                       :: name_buffer
        integer(kind=jpin)                          :: type
        integer(HSIZE_T), dimension(1:1)            :: scalar_space, dims, maxdims
        integer(kind=jpin), allocatable             :: int_buf(:)
        real(kind=jprl),    allocatable             :: double_buf(:)
        real(kind=jpin),    allocatable             :: real_buf(:)
        character(len=jprl), allocatable            :: str_buf(:)
        character(len=strlen)                       :: colname_tmp
        integer(kind=jpin)                          :: idx

        if(.not.this%inuse)then
            write(0,*) 'ERROR : hdf_dbase_mod  %export : User error attempting to %export a view from an hdf file which has not yet been opened.'
            write(0,*) '        Please check your code and make sure %open is called before %export.'
            call ifsobs_abort()
        endif

        ipartition = 1
        if(present(poolno)) ipartition = poolno

        actual_filename = this%partition_info%filenames(ipartition)

        ! Open the file
        call h5fopen_f(actual_filename, H5F_ACC_RDONLY_F, file_handle, rc)

        if(rc /= 0)then
            write(0,*) 'hdf_dase_mod: open - Error opening hdf file : ',trim(this%filename), ' iostat return code: ',rc
            call ifsobs_abort()
        endif

        ! Count the number of columns 
        !  -each column is an hdf5 dataset
        !  -root group only contains dataset objects.
        call h5gn_members_f(file_handle, "/", view%ncols, rc)

        if(allocated(view%columns) .and. (size(view%columns,dim=1) /= view%ncols))then
           write(0,*) "ERROR : hdf_dbase_mod % export"
           write(0,*) "        Attempting to export data from hdf into a view,"
           write(0,*) "        but the provided view already has columns setup."
           write(0,*) "        n columns in hdf          : ",view%ncols
           write(0,*) "        Number of columns in view : ",size(view%columns,dim=1)
           call ifsobs_abort()
        endif

        if(.not.allocated(view%columns)) rc = view%set_ncols(view%ncols)

        scalar_space(1) = 1

        ! Extract column names and types
        do i = 0, view%ncols - 1

           call h5gget_obj_info_idx_f(file_handle, "/", i, colname_tmp, type, rc)

           !    Open the dataset
           call h5dopen_f(file_handle, trim(colname_tmp), dataset_handle, rc)

           !    -open the attribute "order" -used to ensure ordering of columns is reproducible when converting
           call h5aopen_by_name_f(dataset_handle, ".", "order", attr_id, rc)
           !    -read the order attribute value
           call h5aread_f(attr_id, H5T_NATIVE_INTEGER , idx, scalar_space, rc)
           call h5aclose_f(attr_id, rc)

           view%columns(idx)%name = trim(colname_tmp)

           !    -open the attribute "type"
           call h5aopen_by_name_f(dataset_handle, ".", "type", attr_id, rc)
           !    -get data type of attribute (needed later)
           call h5aget_type_f(attr_id, type_id, rc)
           !    -get storgae size i.e. string length
           call h5aget_storage_size_f(attr_id, len_str, rc)
           !    -read the attribute value
           call h5aread_f(attr_id, type_id , name_buffer, (/ len_str /), rc)
           call h5aclose_f(attr_id, rc)

           select case(name_buffer(1:len_str))
                case("integer")
                    view%columns(idx)%data_type = ODB_TYPE_INT
                case("real")
                    view%columns(idx)%data_type = ODB_TYPE_REAL
                case("double")
                    view%columns(idx)%data_type = ODB_TYPE_DOUBLE
                case("string")
                    view%columns(idx)%data_type = ODB_TYPE_STR
                case("bitfield")
                    view%columns(idx)%data_type = ODB_TYPE_BITFIELD
                case("yyyymmdd")
                    view%columns(idx)%data_type = ODB_TYPE_YYYYMMDD
                case("hhmmss")
                    view%columns(idx)%data_type = ODB_TYPE_HHMMSS
                case("linklen")
                    view%columns(idx)%data_type = ODB_TYPE_LINKLEN
                case("linkoff")
                    view%columns(idx)%data_type = ODB_TYPE_LINKOFF
           end select

           call h5dclose_f(dataset_handle, rc)

        end do


        ! Extract bitfield info
        do i = 1, view%ncols
           if(view%columns(i)%data_type == ODB_TYPE_BITFIELD)then
               view%columns(i)%bitfield_meta%name = trim(view%columns(i)%name)

               call h5dopen_f(file_handle, trim(view%columns(i)%name), dataset_handle, rc)

               ! Extract bitfield members when required
               call h5aget_num_attrs_f(dataset_handle, nmembers, rc) 

               nbits = nmembers - 2 ! TODO: fragile; if other attributes are added to a dataset then this will break
               allocate(view%columns(i)%bitfield_meta%members(nbits)) 

               jbit = 1
               do j=0,nmembers-1
                    call h5aopen_by_idx_f(dataset_handle, ".", H5_INDEX_CRT_ORDER_F, H5_ITER_INC_F, int(j,8), attr_id, rc)
                    call h5aget_name_f(attr_id, int(strlen,8), name_buffer, rc)
                    if(name_buffer(1:8) == "bitfield")then
                        view%columns(i)%bitfield_meta%members(jbit)%bitname = trim(name_buffer(10:))

                        call h5aread_f(attr_id, H5T_NATIVE_INTEGER, attval, scalar_space, rc)
                        view%columns(i)%bitfield_meta%members(jbit)%nbits   = attval
                        jbit = jbit + 1
                    endif
                    call h5aclose_f(attr_id, rc)
               enddo 
               call h5dclose_f(dataset_handle, rc)
           endif
        enddo

        ! Set up other required info for columns
        call view%postproc_columns()

        ! Find out how many rows there are

        ! Fill data arrays
        do i = 1, view%ncols
            call h5dopen_f(file_handle, trim(view%columns(i)%name), dataset_handle, rc)
            
            ! Pick up datatype and dimensions (required to read the data from the dataset)
            call h5dget_type_f(dataset_handle, datatype_id, rc) 
            if(rc/=0)then
                write(0,*) 'ERROR : hdf_dbase_mod % export. Problem reading dataset metadata'
                write(0,*) '     return code from h5dget_type_f rc = ',rc
                call ifsobs_abort()
            endif

            call h5dget_space_f(dataset_handle, dataspace_id, rc) 
            if(rc/=0)then
                write(0,*) 'ERROR : hdf_dbase_mod % export. Problem reading dataset metadata'
                write(0,*) '     return code from h5dget_space_f rc = ',rc
                call ifsobs_abort()
            endif

            call h5sget_simple_extent_dims_f(dataspace_id, dims, maxdims, rc)

            if(rc==-1)then ! non-standard return code from this subroutine
                write(0,*) 'ERROR : hdf_dbase_mod % export. Problem reading dataset metadata'
                write(0,*) '     return code from h5sget_simple_extent_dims_f rc = ',rc
                call ifsobs_abort()
            endif

            ! If first time then setup nrows and allocate data array
            if(i==1)then
                view%nrows = dims(1)
                allocate(view%data(view%nrows,0:view%ncols))
                view%data(:,0) = 0.0_jprl                    ! initialize the 0th column
            else
                if(dims(1) /= view%nrows)then
                    write(0,*) 'ERROR: hdf_dbase_mod % export : something has gone wrong'
                    write(0,*) '       nrows in dataset does not match that in previous datasets'
                    call ifsobs_abort()
                endif
            endif

            ! Read data from the dataset
            select case(view%columns(i)%data_type)
                case(ODB_TYPE_REAL)
                    if(.not.allocated(real_buf)) allocate(real_buf(view%nrows))
                    call h5dread_f(dataset_handle, datatype_id, real_buf, dims, rc)
                    view%data(1:view%nrows,i) = real(real_buf,jprl)
                case(ODB_TYPE_DOUBLE)
                    if(.not.allocated(double_buf)) allocate(double_buf(view%nrows))
                    call h5dread_f(dataset_handle, datatype_id, double_buf, dims, rc)
                    view%data(1:view%nrows,i) = double_buf
                case(ODB_TYPE_INT, ODB_TYPE_YYYYMMDD, ODB_TYPE_HHMMSS, ODB_TYPE_BITFIELD, ODB_TYPE_LINKLEN, ODB_TYPE_LINKOFF)
                    if(.not.allocated(int_buf)) allocate(int_buf(view%nrows))
                    call h5dread_f(dataset_handle, datatype_id, int_buf, dims, rc)
                    view%data(1:view%nrows,i) = real(int_buf,jprl)
                case(ODB_TYPE_STR)
                    if(.not.allocated(str_buf)) allocate(str_buf(view%nrows))
                    call h5dread_f(dataset_handle, datatype_id, str_buf, dims, rc)
                    view%data(1:view%nrows,i) = transfer(str_buf(1:view%nrows),view%data(1:view%nrows,i))
                case default
                    if(.not.allocated(double_buf)) allocate(double_buf(view%nrows))
                    call h5dread_f(dataset_handle, datatype_id, double_buf, dims, rc)
                    view%data(1:view%nrows,i) = double_buf
            end select
            if(rc /= 0)then
                write(0,*) 'ERROR : hdf_dbase_mod % export. Problem reading data from dataset'
                write(0,*) '     return code from h5dread_f rc = ',rc
                call ifsobs_abort()
            endif
            call h5dclose_f(dataset_handle, rc)

        enddo

        ! Close the file
        call h5fclose_f(file_handle, rc)
      
        view%primary_key = this%primary_key

        rc = view%nrows

        ! Tidy up
        if(allocated(real_buf))   deallocate(real_buf)
        if(allocated(double_buf)) deallocate(double_buf)
        if(allocated(str_buf))    deallocate(str_buf)

    end function hdf_export

    subroutine hdf_destroy(this)
        class(hdf_dbase), intent(inout)                    :: this

        if(allocated(this%local_pool_ids))  deallocate(this%local_pool_ids)
        if(allocated(this%global_pool_map)) deallocate(this%global_pool_map)

        if(this%handle /= ODB_INT_MDI) close(this%handle)
        this%handle        = ODB_INT_MDI
        this%filename      = ""
        this%npools        = 1
        this%nlocal_pools  = 1

        call this%partition_info%finalize()

    end subroutine hdf_destroy

end module hdf_dbase_mod

