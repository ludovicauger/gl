module abstract_data_file_mod

    use dbase_kinds_mod
    use data_container_mod

    type, abstract, public  :: abstract_data_file
        !! Abstract file class:
        character(len=long_strlen)         :: filename      = ""            !! Name of file
        integer(kind=jpin)                 :: handle        = ODB_INT_MDI   !! File handle
    contains
        procedure(generic_open),    deferred, pass(this)  :: open
        procedure(generic_close),   deferred, pass(this)  :: close
        procedure(generic_get),  deferred, pass(this)     :: get
        procedure(generic_get_vars), deferred, pass(this) :: get_vars
        procedure                                         :: put_filename_in_data_container
    end type abstract_data_file

    abstract interface
        function generic_open(this,filename) result(rc)
            !! Opens the specified file
            !! Example:
            !!   rc = myfile%open("myfile.odb")
            !!
            import :: abstract_data_file
            import :: jpin
            class(abstract_data_file), intent(inout)    :: this
            character(len=*), intent(in)                :: filename    !! Name of the file you want to open
            integer(kind=jpin)                          :: rc          !! Return code provided from lower level library
        end function generic_open


        function generic_close(this) result(rc)
            !! Closes the file associated with this object
            !! Example:
            !!   rc = myfile%close()
            !!
            import :: abstract_data_file
            import :: jpin
            class(abstract_data_file), intent(inout)    :: this
            integer(kind=jpin)                          :: rc          !! Return code provided from lower level library
        end function generic_close


        function generic_get(this,varname_in,data,scaleoff)  result(found)
            !! Gets data from the file as specific in the provided variable name
            !! Example:
            !!   rc = myfile%get("latitude",data)
            !!
            import :: abstract_data_file
            import :: jpin
            import :: data_container
            class(abstract_data_file), intent(in)           :: this
            character(len=*), intent(in)                    :: varname_in  !! Name of variable that you want to retrieve
            type(data_container),intent(out),target         :: data        !! Output data container
            logical, intent(in), optional                   :: scaleoff    !! Apply scale_factor, add_offset unpacking
            logical                                         :: found       !! Return True if the variable was found in the file
        end function generic_get

        function generic_get_vars(this,varnames_in,data_arr,scaleoff)  result(found)
            !! Gets data from the file as specific in the provided variable name
            !! Example:
            !!   rc = myfile%get("latitude",data)
            !!
            import :: abstract_data_file
            import :: jpin
            import :: data_container
            class(abstract_data_file), intent(in)                 :: this
            character(len=*), allocatable, intent(in)             :: varnames_in(:)  !! Array of names of variables that you want to retrieve
            type(data_container),intent(out),allocatable, target  :: data_arr(:)     !! Output data container array
            logical, intent(in), optional                         :: scaleoff        !! Apply scale_factor, add_offset unpacking
            logical, allocatable                                  :: found(:)        !! Return array of logicals saying if each variable was found
        end function generic_get_vars

    end interface

contains

    subroutine put_filename_in_data_container(this,data_out)
        class(abstract_data_file), intent(in)     :: this
        type(data_container), intent(inout)       :: data_out

        data_out%is_string = .true.
        allocate(data_out%data_s1d(1))
        data_out%data_s1d(1) = trim(this%filename)
        data_out%ndims = 1
        data_out%sizes(1) = 1

    end subroutine put_filename_in_data_container

end module abstract_data_file_mod
