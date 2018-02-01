module netcdf_file_mod
    
    use dbase_kinds_mod
    use netcdf
    use abstract_data_file_mod
    use data_container_mod
    use ifsobs_abort_mod

    implicit none

    type, extends(abstract_data_file) :: netcdf_file
    contains
        procedure, pass(this)           :: open     => netcdf_open
        procedure, pass(this)           :: get      => netcdf_get
        procedure, pass(this)           :: get_vars => netcdf_get_vars
        procedure, pass(this)           :: close    => netcdf_close
    end type netcdf_file

contains

    function netcdf_open(this,filename) result(rc)
        implicit none

        class(netcdf_file),   intent(inout)           :: this
        character(len=*), intent(in)                  :: filename
        integer(kind=jpin)                            :: rc

        this%filename = trim(filename)
        rc = nf90_open(filename, nf90_nowrite, this%handle)

        if(rc /= 0)then
            write(0,*) 'ERROR opening netcdf file : ',trim(filename)
            write(0,*) '  Return code = ',rc
            call ifsobs_abort()
        endif

    end function netcdf_open

    function netcdf_get(this,varname_in,data,scaleoff)  result(found)
        implicit none
        class(netcdf_file), intent(in)                  :: this
        character(len=*), intent(in)                    :: varname_in
        type(data_container),intent(out),target         :: data
        logical, intent(in), optional                   :: scaleoff  !! Apply scale_factor, add_offset unpacking
        logical                                         :: found
        character(len=short_strlen)                     :: varname
        character(len=short_strlen)                     :: attname
        logical                                         :: contains_att
        integer(kind=jpin)                              :: varid
        integer(kind=jpin)                              :: ndims
        integer(kind=jpin), allocatable                 :: dimids(:)
        integer(kind=jpin), allocatable                 :: dim_sizes(:)
        integer(kind=jpin)                              :: i
        real(kind=jprl)                                 :: mdi
        integer(kind=jpin)                              :: rc
        integer(kind=jpin)                              :: nctype
        integer(kind=jpin)                              :: str_att_len
        character(len=short_strlen),pointer             :: char_data_ptr(:)
        character(len=short_strlen),allocatable         :: char_vals(:)
        logical                                         :: do_scaleoff_unpack
        real(kind=jprl)                                 :: scale_factor
        real(kind=jprl)                                 :: add_offset
        logical                                         :: global_att

        do_scaleoff_unpack = .false.
        if(present(scaleoff)) do_scaleoff_unpack = scaleoff
        scale_factor = 1.0_jprl
        add_offset   = 0.0_jprl

        found = .false.

        ! Special case for <!fname> : data is the input filename
        if(trim(varname_in) == "!fname")then
           call this%put_filename_in_data_container(data)
           found = .true.
           return
        endif

        ! Identify if requesting a variable, or an attribute associated with a variable
        call identify_attribute_from_str(trim(varname_in),varname,attname,contains_att,global_att)

        if(.not.global_att)then
           ! Get id for required variable
           rc = nf90_inq_varid(this%handle, trim(varname), varid)
           if(rc /= 0)then
               !write(0,*) '     WARNING : Requested variable NOT found : ',trim(varname)
               found = .false.
               return
           endif
           found = .true.
        else
           varid = NF90_GLOBAL
           varname = ""
        endif

        write(0,*) ' netcdf_file_mod %get : ',trim(varname_in), " from : ",trim(this%filename)

        data%name = trim(varname_in)

        ! If attribute
        if(contains_att)then

            ! Get attribute type
            nctype = -1
            rc = nf90_inquire_attribute(this%handle, varid,trim(attname), xtype=nctype)

            if(rc /= 0)then
               found = .false.
               return
            endif
            found = .true.

            ! Trap errors
            if(rc /= 0)then
                write(0,*) 'ERROR : netcdf_file_mod % get .Problem loading attribute data.'
                write(0,*) '   Requested variable name : ',trim(varname)
                write(0,*) '   Requested attribute name : ',trim(attname)
                write(0,*) '   Return code from nf90_inquire_attribute : ',rc
                call ifsobs_abort()
            endif

            data%ndims    = 1
            data%sizes(1) = 1

            select case (nctype)
                case(NF90_FLOAT,NF90_DOUBLE)
                   data%is_real = .true.
                   allocate(data%data_r1d(1))
                   data%data_r1d(:) = ODB_REAL_MDI
                   rc = nf90_get_att(this%handle, varid, trim(attname),data%data_r1d(:))
                case(NF90_INT,NF90_SHORT)
                   data%is_integer = .true.
                   allocate(data%data_i1d(1))
                   data%data_i1d(:) = ODB_INT_MDI
                   rc = nf90_get_att(this%handle, varid, trim(attname),data%data_i1d(:))
                case(NF90_CHAR)
                   data%is_string = .true.
                   allocate(data%data_s1d(1))
                   data%data_s1d(:) = ""
                   rc = nf90_inquire_attribute(this%handle, varid,trim(attname), len=str_att_len)
                   char_data_ptr => data%data_s1d(:)
                   rc = nf90_get_att(this%handle, varid, trim(attname),char_data_ptr(1)(1:str_att_len))
                   nullify(char_data_ptr)
            end select

        else  ! this is a variable

            ! Get number of dimensions associated with this varid
            rc = nf90_inquire_variable(this%handle, varid, ndims=ndims)

            ! Pick up missing data value
            rc = nf90_get_att(this%handle, varid, "_Fillvalue", mdi)
            if(rc /= 0)  mdi = ODB_INT_MDI

            allocate(dimids(ndims))
            allocate(dim_sizes(ndims))
    
            data%ndims = ndims

            ! Get dimension ids associated with this variable
            rc = nf90_inquire_variable(this%handle, varid, dimids=dimids,xtype=nctype)
    
            ! Get sizes of dimensions associated with this variable
            do i = 1,ndims
               rc = nf90_inquire_dimension(this%handle, dimids(i), len=dim_sizes(i))
            enddo

            ! Allocate output array
            select case (ndims)
                case(1)
                    data%sizes(1) = dim_sizes(1)
                    select case (nctype)
                        case(NF90_FLOAT,NF90_DOUBLE)
                            data%is_real = .true.
                            allocate(data%data_r1d(dim_sizes(1)))
                            data%data_r1d(:) = ODB_REAL_MDI
                            rc = nf90_get_var(this%handle, varid, data%data_r1d(:))
                            where(data%data_r1d == mdi) data%data_r1d = ODB_REAL_MDI

                            if(do_scaleoff_unpack)then
                                call get_scale_factor_offset(this%handle,varid,scale_factor,add_offset)
                                data%data_r1d = (data%data_r1d * scale_factor) + add_offset
                            endif

                        case(NF90_INT,NF90_UINT,NF90_SHORT,NF90_USHORT)
                            data%is_integer = .true.
                            allocate(data%data_i1d(dim_sizes(1)))
                            data%data_i1d(:) = INT_MDI
                            rc = nf90_get_var(this%handle, varid, data%data_i1d(:))
                            where(data%data_i1d == mdi) data%data_i1d = INT_MDI

                            if(do_scaleoff_unpack)then
                                call get_scale_factor_offset(this%handle,varid,scale_factor,add_offset)
                                data%data_r1d = (data%data_i1d * scale_factor) + add_offset
                                ! Change from integer to real
                                data%is_integer = .false.
                                data%is_real    = .true.
                                if(allocated(data%data_i1d)) deallocate(data%data_i1d)
                            endif

                        case(NF90_CHAR)
                            data%ndims = 1
                            data%sizes(1) = 1      ! Scalar
                            data%is_string = .true.
                            allocate(data%data_s1d(1))
                            data%data_s1d(:) = ""
                            char_data_ptr => data%data_s1d(:) ! nf90 doesn't like it if you pass in data%data_s1d(:) directly
                            rc = nf90_get_var(this%handle, varid, char_data_ptr(1)(1:dim_sizes(1)))
                            nullify(char_data_ptr)
                    end select
                case(2)
                    data%sizes(1:2) = dim_sizes(1:2)
                    select case (nctype)
                        case(NF90_FLOAT,NF90_DOUBLE)
                            data%is_real = .true.
                            allocate(data%data_r2d(dim_sizes(1),dim_sizes(2)))
                            data%data_r2d(:,:) = ODB_REAL_MDI
                            rc = nf90_get_var(this%handle, varid, data%data_r2d(:,:))
                            where(data%data_r2d == mdi) data%data_r2d = ODB_REAL_MDI

                            if(do_scaleoff_unpack)then
                                call get_scale_factor_offset(this%handle,varid,scale_factor,add_offset)
                                data%data_r2d = (data%data_r2d * scale_factor) + add_offset
                            endif

                        case(NF90_INT,NF90_UINT,NF90_SHORT,NF90_USHORT)
                            data%is_integer = .true.
                            allocate(data%data_i2d(dim_sizes(1),dim_sizes(2)))
                            data%data_i2d(:,:) = INT_MDI
                            rc = nf90_get_var(this%handle, varid, data%data_i2d(:,:))
                            where(data%data_i2d == mdi) data%data_i2d = INT_MDI

                            if(do_scaleoff_unpack)then
                                call get_scale_factor_offset(this%handle,varid,scale_factor,add_offset)
                                allocate(data%data_r2d(dim_sizes(1),dim_sizes(2)))
                                data%data_r2d = (data%data_i2d * scale_factor) + add_offset
                               ! Change from integer to real
                                data%is_integer = .false.
                                data%is_real    = .true.
                                if(allocated(data%data_i2d)) deallocate(data%data_i2d)
                            endif

                        case(NF90_CHAR)
                            ! Character variables have one less dimension than ndims
                            ! Since one dimension describes the string length
                            data%ndims = ndims - 1
                            data%sizes(:) = 0
                            data%sizes(1) = dim_sizes(2)
                            data%is_string = .true.
                            allocate(data%data_s1d(dim_sizes(2)))
                            data%data_s1d(:) = ""
                            char_data_ptr => data%data_s1d(:) ! nf90 doesn't like it if you pass in data%data_s1d(:) directly

                            allocate(char_vals(dim_sizes(2)))
                            char_vals(:) = ""
                            rc = nf90_get_var(this%handle, varid, char_vals(:)(1:dim_sizes(1)))

                            ! Workaround issue with some compilers (if problem detected)
                            if(len_trim(char_vals(1)) > dim_sizes(1))then
                               call fix_char_arrays(char_vals,char_data_ptr,dim_sizes(1),dim_sizes(2))
                            else
                               data%data_s1d(:) = char_vals(:)
                            endif

                            nullify(char_data_ptr)
                            if(allocated(char_vals)) deallocate(char_vals)
                    end select

                case(3)
                    data%sizes(1:3) = dim_sizes(1:3)

                    select case (nctype)
                        case(NF90_FLOAT,NF90_DOUBLE)
                            data%is_real = .true.
                            allocate(data%data_r3d(dim_sizes(1),dim_sizes(2),dim_sizes(3)))
                            data%data_r3d(:,:,:) = ODB_REAL_MDI
                            rc = nf90_get_var(this%handle, varid, data%data_r3d(:,:,:))
                            where(data%data_r3d == mdi) data%data_r3d = ODB_REAL_MDI

                            if(do_scaleoff_unpack)then
                                call get_scale_factor_offset(this%handle,varid,scale_factor,add_offset)
                                data%data_r3d = (data%data_r3d * scale_factor) + add_offset
                            endif

                        case(NF90_INT,NF90_UINT,NF90_SHORT,NF90_USHORT)
                            data%is_integer = .true.
                            allocate(data%data_i3d(dim_sizes(1),dim_sizes(2),dim_sizes(3)))
                            data%data_i3d(:,:,:) = INT_MDI
                            rc = nf90_get_var(this%handle, varid, data%data_i3d(:,:,:))
                            where(data%data_i3d == mdi) data%data_i3d = INT_MDI

                            if(do_scaleoff_unpack)then
                                call get_scale_factor_offset(this%handle,varid,scale_factor,add_offset)
                                allocate(data%data_r3d(dim_sizes(1),dim_sizes(2),dim_sizes(3)))
                                data%data_r3d = (data%data_i3d * scale_factor) + add_offset
                                ! Change from integer to real
                                data%is_integer = .false.
                                data%is_real    = .true.
                                if(allocated(data%data_i3d)) deallocate(data%data_i3d)
                            endif
                    end select
            end select
        endif

        if(all(data%sizes == 0))then
            write(0,*) " ERROR: netcdf_file_mod % get"
            write(0,*) "       Something has gone wrong extracting data from netcdf variable ",trim(varname)
            write(0,*) "         ndims = ",data%ndims
            write(0,*) "         dimensions = ",data%sizes
            call ifsobs_abort()
        endif

        ! Transpose the data arrays (row major -> column major)
        call data%flip_dims()

        if(allocated(dimids))    deallocate(dimids)
        if(allocated(dim_sizes)) deallocate(dim_sizes)

    end function netcdf_get

    function netcdf_get_vars(this,varnames_in,data_arr,scaleoff) result(found)
        implicit none
        class(netcdf_file), intent(in)                         :: this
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
           found(ivar) = this%get(varnames_in(ivar),data_arr(ivar),scaleoff)
        enddo

    end function netcdf_get_vars


    subroutine get_scale_factor_offset(handle,varid,scale_factor,add_offset)
       integer(kind=jpin), intent(in)        :: handle
       integer(kind=jpin), intent(in)        :: varid
       real(kind=jprl), intent(out)          :: scale_factor
       real(kind=jprl), intent(out)          :: add_offset
       integer(kind=jpin)                    :: rc
       logical                               :: att_not_found
     
       att_not_found = .false.
       rc = nf90_get_att(handle, varid, "scale_factor", scale_factor)
       if(rc /= NF90_NOERR) att_not_found = .true.
       rc = nf90_get_att(handle, varid, "add_offset", add_offset)
       if(rc /= NF90_NOERR) att_not_found = .true.
       if(att_not_found)then
          scale_factor = 1.0_jprl
          add_offset   = 0.0_jprl
       endif

    end subroutine get_scale_factor_offset

    subroutine fix_char_arrays(in_str,out_str,len_str,nentries)
        ! Fix character array output from nf90_get_var
        ! Issue was discovered when using Cray compiler
        ! All array entries were coming out within the same array element
        !  e.g. in_str(1) = "a1a2a3a4a5"
        !   When really we want:
        !       out_str(1) = "a1"
        !       out_str(2) = "a2"
        !       out_str(3) = "a3"
        !    etc
        ! It may be related to nf90_get_var(..,my_str(:)(1:n),..) syntax.
        ! This workaround resolves the problem.

        implicit none
        character(len=*),allocatable, intent(in)                :: in_str(:)
        character(len=short_strlen),pointer, intent(inout)      :: out_str(:)
        integer(kind=jpin), intent(in)                          :: len_str
        integer(kind=jpin), intent(in)                          :: nentries
        integer(kind=jpin)                                      :: ibegin
        integer(kind=jpin)                                      :: iend
        integer(kind=jpin)                                      :: iremainder
        integer(kind=jpin)                                      :: ientry
        integer(kind=jpin)                                      :: i

        ibegin = 1
        ientry = 1
        iremainder = 0

        do i =1,nentries
                if(iremainder /= 0)then
                   iend = iremainder
                   out_str(i-1) = trim(out_str(i-1)) // in_str(ientry)(ibegin:iend)
                   iremainder = 0
                   ibegin = iend + 1
                endif
                iend = ibegin + len_str-1

                if(iend > len(out_str(ientry)))then
                    iend = len(out_str(ientry))
                    iremainder = len_str - (iend - ibegin) -1 ! How much still left of this string
                    out_str(i) = in_str(ientry)(ibegin:iend)
                    ibegin = 1
                    ientry = ientry + 1
                else
                    out_str(i) = in_str(ientry)(ibegin:iend)
                    ibegin = iend + 1
                endif
        enddo

    end subroutine fix_char_arrays

    subroutine identify_attribute_from_str(user_varname,varname,attname,contains_att,global_att)
        implicit none
        character(len=*), intent(in)                    :: user_varname
        character(len=short_strlen), intent(out)        :: varname
        character(len=short_strlen), intent(out)        :: attname
        logical, intent(out)                            :: contains_att
        logical, intent(out)                            :: global_att
        integer(kind=jpin)                              :: i

        varname = ""
        attname = ""
        contains_att = .false.
        global_att   = .false.

        ! Syntax to request an attribute using netcdf_file_mod%get is %get(<varname>:<attname>)
        i = index(user_varname,":")
        if(i == 0)then
            varname = trim(user_varname)        ! No attribute requested
        else
            varname = user_varname(1:i-1)
            attname = user_varname(i+1:)
            contains_att = .true.
            if(varname == "") global_att = .true.
        endif

    end subroutine identify_attribute_from_str

    function netcdf_close(this) result(rc)
        implicit none
        class(netcdf_file), intent(inout)               :: this
        integer(kind=jpin)                              :: rc

        rc = nf90_close(this%handle)

    end function netcdf_close

end module netcdf_file_mod
