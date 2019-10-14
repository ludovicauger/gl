module netcdf_dbase_mod

    use dbase_kinds_mod
    use dbase_mod       ! Abstract class definition
    use dbase_view_mod
    use ifsobs_abort_mod
    use netcdf
    use yomhook   ,only : lhook, dr_hook

    implicit none
    private

    type, extends(dbase)    ::  netcdf_dbase
        integer(kind=jpin)                 :: nrows_in_file = 0
        integer(kind=jpin)                 :: ncols_in_file = 0
    contains
        procedure, pass(this)              :: open   => netcdf_open
        procedure, pass(this)              :: close  => netcdf_close
        procedure, pass(this)              :: export => netcdf_export
        procedure, pass(this)              :: import => netcdf_import
        procedure, pass(this)              :: select => netcdf_select
        procedure, pass(this)              :: put    => netcdf_put
        procedure, pass(this)              :: destroy => netcdf_destroy
    end type netcdf_dbase

    public  :: netcdf_dbase

contains
    function netcdf_open(this,filename,rw,npools) result(rc)
        implicit none
        class(netcdf_dbase), intent(inout)          :: this
        character(len=*), intent(in)                :: filename
        character(len=*), intent(in)                :: rw
        integer(kind=jpin), intent(in), optional    :: npools
        integer(kind=jpin)                          :: rc

        this%filename = trim(filename)

        call this%setup_pe_info()
        call this%setup_partition_info(npools)

        if(this%handle /= ODB_INT_MDI)then
            write(0,*) 'Error in netcdf_dbase_mod : %open - User error: requesting to open an netcdf file, when another file has already been associated with this netcdf_dbase object.'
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

        rc = 0  ! TODO: provide a meaningful return code

    end function netcdf_open

    function netcdf_close(this, save) result(rc)
        implicit none
        class(netcdf_dbase), intent(inout)  :: this
        logical, intent(in), optional      :: save
        integer(kind=jpin)                 :: rc

        this%filename = ""
        this%handle   = ODB_INT_MDI 

        this%inuse    = .false.
        rc = 0      ! TODO provide a meaningful return code

    end function netcdf_close



    function netcdf_import(this,view,poolno) result(rc)
        implicit none
        
        class(netcdf_dbase), intent(inout)      :: this
        class(abstract_dbase_view), intent(in)  :: view
        integer(kind=jpin), intent(in),optional :: poolno
        integer(kind=jpin)                      :: rc
        integer(kind=jpin)                      :: ipartition
        integer(kind=jpin)                      :: file_unit, itype
        integer(kind=jpin)                      :: i,j
        character(len=strlen)                   :: actual_filename
        character(len=1)                        :: delimiter
        character(len=jprl), allocatable        :: data_str(:)
        integer(kind=jpin)                      :: rows_dimid, strlen_dimid
        integer(kind=jpin), allocatable         :: varids(:)
        real(kind=jprl)                         :: zhook_handle
        character(len=strlen), allocatable      :: coltype_str(:)
        integer(kind=jpin)                      :: nmembers

        if (lhook) call dr_hook('netcdf_dbase: import',0,zhook_handle)
        
        delimiter = " "

        if(.not.this%inuse)then
            write(0,*) 'ERROR : netcdf_dbase_mod  %import : User error attempting to %import a view to an netcdf file which has not yet been opened.'
            write(0,*) '        Please check your code and make sure %open is called before %import.'
            call ifsobs_abort()
        endif

        if(this%readonly)then
            write(0,*) 'netcdf_dbase_mod %import. User error : Requesting to write data to netcdf file (',trim(this%filename),')that was opened in READONLY mode - please check your code.'
            call ifsobs_abort()
        endif

        ipartition = 1
        if(present(poolno)) ipartition = poolno

        if(ipartition > this%npools)then
           write(0,*) "ERROR : netcdf_dbase % import"
           write(0,*) "        Requested pool      : ",ipartition
           write(0,*) "        N pools in dbase    : ",this%npools
           call ifsobs_abort()
        endif

        actual_filename = this%partition_info%filenames(ipartition)

        ! Open the file
        rc = nf90_create(actual_filename, nf90_hdf5, file_unit)

        if(rc /= 0)then
            write(0,*) 'netcdf_dase_mod: open - Error opening netcdf file : ',trim(this%filename), ' return code: ',rc
            call ifsobs_abort()
        endif

        allocate(varids(view%ncols))
        allocate(coltype_str(view%ncols))
        allocate(data_str(view%nrows))
        
        strlen_dimid = INT_MDI

        ! Define rows dimension
        rc = nf90_def_dim(file_unit, "nrows", view%nrows , rows_dimid)

        ! Create the netcdf dimensions (one per column)
        do i=1,view%ncols

            ! If first string column then define string length dimension
            if(view%columns(i)%data_type == ODB_TYPE_STR)then
                if(strlen_dimid == ODB_INT_MDI) rc = nf90_def_dim(file_unit, "strlen_dim", jprl, strlen_dimid)
            endif

            select case (view%columns(i)%data_type)
                case(ODB_TYPE_INT)
                    itype = NF90_INT
                    coltype_str(i) = "integer"
                case(ODB_TYPE_REAL)
                    itype = NF90_REAL             ! TODO: allow precision to be specified by user
                    coltype_str(i) = "real"
                case(ODB_TYPE_DOUBLE)
                    itype = NF90_DOUBLE             ! TODO: allow precision to be specified by user
                    coltype_str(i) = "double"
                case(ODB_TYPE_YYYYMMDD)
                    itype = NF90_INT
                    coltype_str(i) = "yyyymmdd"
                case(ODB_TYPE_HHMMSS)
                    itype = NF90_INT
                    coltype_str(i) = "hhmmss"
                case(ODB_TYPE_STR)
                    itype = NF90_CHAR
                    coltype_str(i) = "string"
                case(ODB_TYPE_LINKLEN)
                    itype = NF90_INT
                    coltype_str(i) = "linklen"
                case(ODB_TYPE_LINKOFF)
                    itype = NF90_INT
                    coltype_str(i) = "linkoff"
                case(ODB_TYPE_BITFIELD)
                    itype = NF90_INT
                    coltype_str(i) = "bitfield"
                case default
                    itype = NF90_DOUBLE
                    coltype_str(i) = "real"
            end select

            if(view%columns(i)%data_type == ODB_TYPE_STR)then
                rc = nf90_def_var(file_unit, view%columns(i)%name, itype, (/ strlen_dimid, rows_dimid /), varids(i))
                ! Set netcdf4 compression settings for this variable
                rc = nf90_def_var_chunking(file_unit,varids(i),0,(/jprl,view%nrows/))
                rc = nf90_def_var_deflate(file_unit,varids(i),0,1,1)
            else
                rc = nf90_def_var(file_unit, view%columns(i)%name, itype, rows_dimid, varids(i))
                ! Set netcdf4 compression settings for this variable
                rc = nf90_def_var_chunking(file_unit,varids(i),0,(/view%nrows/))
                rc = nf90_def_var_deflate(file_unit,varids(i),0,1,1)
            endif

            ! Add column type attribute
            rc = nf90_put_att(file_unit, varids(i), "type", coltype_str(i))

            ! Add _FillValue attribute
            select case (view%columns(i)%data_type)
                case(ODB_TYPE_INT)
                    rc = nf90_put_att(file_unit, varids(i), "_FillValue", INT_MDI)
                case(ODB_TYPE_REAL)
                    rc = nf90_put_att(file_unit, varids(i), "_FillValue", ODB_REAL_MDI)
                case(ODB_TYPE_YYYYMMDD)
                    rc = nf90_put_att(file_unit, varids(i), "_FillValue", INT_MDI)
                case(ODB_TYPE_HHMMSS)
                    rc = nf90_put_att(file_unit, varids(i), "_FillValue", INT_MDI)
                case(ODB_TYPE_STR)
                    rc = nf90_put_att(file_unit, varids(i), "_FillValue", NF90_FILL_CHAR) ! TODO: provide consistent fill value for string columns
                case(ODB_TYPE_LINKLEN)
                    rc = nf90_put_att(file_unit, varids(i), "_FillValue", INT_MDI)
                case(ODB_TYPE_LINKOFF)
                    rc = nf90_put_att(file_unit, varids(i), "_FillValue", INT_MDI)
                case(ODB_TYPE_BITFIELD)
                    rc = nf90_put_att(file_unit, varids(i), "_FillValue", BIT_MDI)
                case default
                    rc = nf90_put_att(file_unit, varids(i), "_FillValue", ODB_REAL_MDI)
            end select

            ! bitfield info: store as attribute
            if(view%columns(i)%data_type == ODB_TYPE_BITFIELD)then

                nmembers = size(view%columns(i)%bitfield_meta%members)
                ! Loop through bit-members
                do j=1,nmembers
                    ! Add attribute for each bit member
                    rc = nf90_put_att(file_unit, varids(i), "bitfield-"//trim(view%columns(i)%bitfield_meta%members(j)%bitname), view%columns(i)%bitfield_meta%members(j)%nbits)
                enddo

            endif
        enddo

        ! End define mode
        rc = nf90_enddef(file_unit)
        if(rc /= 0)then
            write(0,*) ' ERROR: netcdf_dbase_mod  - problem writing variables to netcdf file.'
            write(0,*) '        filename : ',trim(actual_filename)
            write(0,*) '        return code from nf90_enddef() = ',rc
            call ifsobs_abort()
        endif

        ! Write the data
        do i=1,view%ncols
            if(view%columns(i)%data_type == ODB_TYPE_STR)then
                data_str(:) = transfer(view%data(:,i),data_str(:))
                rc = nf90_put_var(file_unit, varids(i), data_str(:))
            else
                rc = nf90_put_var(file_unit, varids(i), view%data(:,i))
            endif
        enddo

        deallocate(varids)
        deallocate(coltype_str)
        deallocate(data_str)

        ! Close the file
        rc = nf90_close(file_unit)
        if(rc /= 0)then
            write(0,*) ' ERROR: netcdf_dbase_mod  - problem finalizing netcdf file.'
            write(0,*) '        filename : ',trim(actual_filename)
            write(0,*) '        return code from nf90_close() = ',rc
            call ifsobs_abort()
        endif


        rc = view%nrows

        if (lhook) call dr_hook('netcdf_dbase: import',1,zhook_handle)

    end function netcdf_import

    function netcdf_select(this,viewname,view,poolno,params_ll) result(rc)
        implicit none
        class(netcdf_dbase),intent(inout)             :: this
        character(len=*), intent(in)                  :: viewname
        class(abstract_dbase_view), intent(out)       :: view
        integer(kind=jpin), intent(in), OPTIONAL      :: poolno
        class(ll),intent(in),OPTIONAL                 :: params_ll ! linked list of key value pairs for parameterised variables
        integer(kind=jpin)                            :: rc

        write(0,*) 'NOT IMPLEMENTED : netcdf_select'

        rc = 1

    end function netcdf_select

    function netcdf_put(this,view,poolno) result(rc)
        class(netcdf_dbase),intent(inout)             :: this
        class(abstract_dbase_view),intent(inout)      :: view
        integer(kind=jpin), intent(in),OPTIONAL       :: poolno
        integer(kind=jpin)                            :: rc
        
        write(0,*) 'NOT IMPLEMENTED : netcdf_dbase%put'
        rc = 1

    end function netcdf_put



    function netcdf_export(this,view,poolno,root) result(rc)
        implicit none

        class(netcdf_dbase), intent(inout)          :: this
        class(abstract_dbase_view), intent(inout)   :: view
        integer(kind=jpin), intent(in),optional     :: poolno
        character(len=*),intent(in),optional        :: root    ! dummy
        integer(kind=jpin)                          :: rc
        integer(kind=jpin)                          :: i
        integer(kind=jpin)                          :: j
        integer(kind=jpin)                          :: jbit
        integer(kind=jpin)                          :: file_unit
        integer(kind=jpin)                          :: ipartition
        character(len=strlen)                       :: actual_filename
        character(len=strlen)                       :: dimname
        integer(kind=jpin)                          :: dimid,nvars,natts,nbits,attval
        integer(kind=jpin), allocatable             :: varids(:)
        character(len=strlen)                       :: coltype,attname
        character(len=jprl), allocatable            :: cvalues(:)

        if(.not.this%inuse)then
            write(0,*) 'ERROR : netcdf_dbase_mod  %export : User error attempting to %export a view from an netcdf file which has not yet been opened.'
            write(0,*) '        Please check your code and make sure %open is called before %export.'
            call ifsobs_abort()
        endif

        ipartition = 1
        if(present(poolno)) ipartition = poolno

        if(ipartition > this%npools)then
           write(0,*) "ERROR : netcdf_dbase % export"
           write(0,*) "        Requested pool      : ",ipartition
           write(0,*) "        N pools in dbase    : ",this%npools
           call ifsobs_abort()
        endif

        actual_filename = this%partition_info%filenames(ipartition)

        ! Open the file
        rc = nf90_open(actual_filename, nf90_nowrite, file_unit)

        if(rc /= 0)then
            write(0,*) 'netcdf_dase_mod: open - Error opening netcdf file : ',trim(this%filename), ' iostat return code: ',rc
            call ifsobs_abort()
        endif

        ! Count the number of rows
        rc = nf90_inq_dimid(file_unit, "nrows", dimid)
        rc = nf90_inquire_dimension(file_unit, dimid, dimname, this%nrows_in_file)

        view%nrows = this%nrows_in_file

        ! Find out how many columns there are
        rc = nf90_inquire(file_unit,nvariables = nvars)
        allocate(varids(nvars))

        rc = nf90_inq_varids(file_unit, nvars, varids)
        view%ncols = nvars

        if(allocated(view%columns) .and. (size(view%columns,dim=1) /= view%ncols))then
           write(0,*) "ERROR : netcdf_dbase_mod % export"
           write(0,*) "        Attempting to export data from netcdf into a view,"
           write(0,*) "        but the provided view already has columns setup."
           write(0,*) "        n columns in netcdf       : ",view%ncols
           write(0,*) "        Number of columns in view : ",size(view%columns,dim=1)
           call ifsobs_abort()
        endif

        if(.not.allocated(view%columns)) rc = view%set_ncols(view%ncols)

        if(allocated(view%data))     deallocate(view%data)
        allocate(view%data(view%nrows,0:view%ncols))
        view%data(:,0) = 0.0_jprl                    ! initialize the 0th column

        allocate(cvalues(view%nrows))

        ! Extract column info
        do i=1,nvars
            ! Get column name
            natts = 0
            rc = nf90_inquire_variable(file_unit, varids(i), name = view%columns(i)%name)

            ! Get column type
            rc = nf90_get_att(file_unit, varids(i), "type", coltype)
            select case(trim(coltype))
                case("integer")
                    view%columns(i)%data_type = ODB_TYPE_INT
                case("real")
                    view%columns(i)%data_type = ODB_TYPE_REAL
                case("double")
                    view%columns(i)%data_type = ODB_TYPE_DOUBLE
                case("string")
                    view%columns(i)%data_type = ODB_TYPE_STR
                case("yyyymmdd")
                    view%columns(i)%data_type = ODB_TYPE_YYYYMMDD
                case("hhmmss")
                    view%columns(i)%data_type = ODB_TYPE_HHMMSS
                case("bitfield")
                    view%columns(i)%data_type = ODB_TYPE_BITFIELD
                case("linklen")
                    view%columns(i)%data_type = ODB_TYPE_LINKLEN
                case("linkoff")
                    view%columns(i)%data_type = ODB_TYPE_LINKOFF
                case default
                    view%columns(i)%data_type = ODB_TYPE_DOUBLE
            end select

        enddo        

        ! If bitfield: pickup bitfield info
        do i=1,nvars
            if(view%columns(i)%data_type == ODB_TYPE_BITFIELD)then
                rc = nf90_inquire_variable(file_unit, varids(i), natts = natts)
                nbits = natts -2 ! TODO: this is fragile, if extra attributes are added

                view%columns(i)%bitfield_meta%name = trim(view%columns(i)%name)
                allocate(view%columns(i)%bitfield_meta%members(nbits))

                jbit = 0
                do j=1,natts
                    rc = nf90_inq_attname(file_unit, varids(i), j, attname)
                    rc = nf90_get_att(file_unit, varids(i), attname, attval)
                    if(attname(1:9) == "bitfield-")then
                        jbit = jbit + 1
                        view%columns(i)%bitfield_meta%members(jbit)%bitname = attname(10:)
                        view%columns(i)%bitfield_meta%members(jbit)%nbits   = attval
                    endif
                enddo

            endif
        enddo

        ! Fill data arrays
        do i=1,nvars
            select case(view%columns(i)%data_type)
                case(ODB_TYPE_STR)
                    rc = nf90_get_var(file_unit, varids(i), cvalues)
                    view%data(1:view%nrows,i) = transfer(cvalues(1:view%nrows),view%data(1:view%nrows,i))
                case default
                    rc = nf90_get_var(file_unit, varids(i), view%data(:,i))
            end select
        enddo

        ! Close the file
        rc = nf90_close(file_unit)

        rc = this%nrows_in_file

        view%primary_key = this%primary_key

        ! Set up other required info for columns
        call view%postproc_columns()

        if(allocated(varids))  deallocate(varids)
        if(allocated(cvalues)) deallocate(cvalues)

    end function netcdf_export

    subroutine netcdf_destroy(this)
        class(netcdf_dbase), intent(inout)                    :: this

        if(allocated(this%local_pool_ids))  deallocate(this%local_pool_ids)
        if(allocated(this%global_pool_map)) deallocate(this%global_pool_map)

        if(this%handle /= ODB_INT_MDI) close(this%handle)
        this%handle        = ODB_INT_MDI
        this%nrows_in_file = 0
        this%ncols_in_file = 0
        this%filename      = ""
        this%npools        = 1
        this%nlocal_pools  = 1

        call this%partition_info%finalize()

    end subroutine netcdf_destroy

end module netcdf_dbase_mod

